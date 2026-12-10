//! Uploaded-input HTTP processing with bounded transport and retained run status.

use std::{collections::BTreeMap, error::Error as StdError, future::IntoFuture, io, sync::Arc};

use deacon::Index;
use serde::Deserialize;
use thiserror::Error;

use crate::{
    config::{ProcessingContext, ProcessingSettings},
    control::RunControl,
    error::RunError,
    filter::minimizer::MinimizerFilter,
    output::OutputSettings,
    report::RunLayout,
};

mod bridge;
mod config;
mod http;
mod input;
mod runtime;
mod status;
mod worker;

pub(crate) use config::ServerArgs;
use status::ApiError;

/// Failure to configure, start, or shut down the HTTP service.
#[derive(Debug, Error)]
pub(crate) enum ServerError {
    /// Invalid or unreadable startup configuration.
    #[error(transparent)]
    Configuration(#[from] config::ConfigError),

    /// A configured immutable index could not be loaded.
    #[error("cannot load configured index {label}: {source}")]
    Index {
        /// Operator-supplied index label.
        label: String,

        /// Typed loading failure.
        source: Box<RunError>,
    },

    /// Runtime, listener, or signal failure.
    #[error("HTTP server I/O failed: {0}")]
    Io(#[from] io::Error),

    /// Active work could not be shut down cleanly.
    #[error("HTTP server shutdown failed: {0}")]
    Shutdown(Box<dyn StdError + Send + Sync>),
}

/// Load configured indexes before listening, then serve until shutdown completes.
pub(crate) fn run(args: &ServerArgs) -> Result<(), ServerError> {
    let config = config::ServerConfig::resolve(args.clone(), &std::env::current_dir()?)?;
    let indexes = config
        .indexes
        .iter()
        .map(|(label, path)| {
            MinimizerFilter::load_shared(path)
                .map(|index| (label.clone(), index))
                .map_err(|source| ServerError::Index {
                    label: label.clone(),
                    source: Box::new(source),
                })
        })
        .collect::<Result<BTreeMap<_, _>, _>>()?;

    let runtime = tokio::runtime::Builder::new_multi_thread()
        .enable_all()
        .build()?;

    runtime.block_on(serve(config, indexes))
}

async fn serve(
    config: config::ServerConfig,
    indexes: BTreeMap<String, Arc<Index>>,
) -> Result<(), ServerError> {
    let listener = tokio::net::TcpListener::bind(config.listen).await?;
    let app = http::App::new(config, indexes);
    let stop = RunControl::cancellable();
    let stopped = stop.clone();

    let serving = axum::serve(listener, http::router(Arc::clone(&app)))
        .with_graceful_shutdown(async move { stopped.cancelled().await })
        .into_future();
    tokio::pin!(serving);

    tokio::select! {
        result = &mut serving => {
            let cleanup = app.shutdown().await;
            result?;
            cleanup.map_err(|error| ServerError::Shutdown(Box::new(error)))?;
        }
        signal = shutdown_signal() => {
            stop.cancel();
            let cleanup = app.shutdown().await;
            let result = serving.await;

            cleanup.map_err(|error| ServerError::Shutdown(Box::new(error)))?;
            result?;
            signal?;
        }
    }

    Ok(())
}

async fn shutdown_signal() -> io::Result<()> {
    #[cfg(unix)]
    {
        let mut terminate =
            tokio::signal::unix::signal(tokio::signal::unix::SignalKind::terminate())?;

        tokio::select! {
            result = tokio::signal::ctrl_c() => result,
            _ = terminate.recv() => Ok(()),
        }
    }

    #[cfg(not(unix))]
    tokio::signal::ctrl_c().await
}

struct PreparedRun {
    request: RunRequest,
    selection: Option<MinimizerFilter>,
}

/// A strict request separates scientific choices from uploaded data and index labels.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RunRequest {
    #[serde(default)]
    processing: ProcessingSettings,

    input: InputLayout,

    #[serde(default)]
    output: OutputSettings,

    enrich: Option<String>,

    deplete: Option<String>,
}

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
enum InputLayout {
    Single,

    InterleavedPaired,
}

impl InputLayout {
    fn layout(self) -> RunLayout {
        match self {
            Self::Single => RunLayout::Single,
            Self::InterleavedPaired => RunLayout::Paired,
        }
    }
}

impl RunRequest {
    fn prepare_selection(
        &self,
        indexes: &BTreeMap<String, Arc<Index>>,
    ) -> Result<Option<MinimizerFilter>, String> {
        self.processing
            .validate(ProcessingContext {
                enrichment: self.enrich.is_some(),
                depletion: self.deplete.is_some(),
                invalid_input_report: false,
            })
            .map_err(|error| error.to_string())?;

        self.processing
            .validate_layout(self.input.layout())
            .map_err(|error| error.to_string())?;

        let lookup = |name: &String| {
            indexes
                .get(name)
                .cloned()
                .ok_or_else(|| format!("unknown index label: {name}"))
        };

        MinimizerFilter::from_shared(
            self.enrich.as_ref().map(lookup).transpose()?,
            self.deplete.as_ref().map(lookup).transpose()?,
            self.processing.enrich_min_hits,
            self.processing.deplete_min_hits,
            self.processing.selection_policy,
        )
        .map_err(|error| error.to_string())
    }
}

#[cfg(test)]
mod tests {
    use std::{collections::BTreeMap, path::Path};

    use crate::{
        config::ProcessingSettings,
        filter::minimizer::MinimizerFilter,
        observer::RunObserver,
        output::{OutputEncoding, OutputFormat},
        pipeline::build_plan,
        plan::{ActiveUnit, Execute, ExecutionOutcome},
        record::RecordView,
        report::RunLayout,
    };

    use super::RunRequest;

    #[test]
    fn requests_prepare_independent_selection_from_shared_indexes() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/deacon-0.19.1/exact-k7-w3.idx");
        let indexes = BTreeMap::from([(
            "reference".to_owned(),
            MinimizerFilter::load_shared(&path).expect("prebuilt fixture"),
        )]);

        for (threshold, expected) in [(1, 1), (2, 0), (1, 1)] {
            let request: RunRequest = serde_json::from_value(serde_json::json!({
                "input": "single",
                "enrich": "reference",
                "processing": {"min_length": 0, "enrich_min_hits": threshold}
            }))
            .expect("request");

            let selection = request.prepare_selection(&indexes).expect("selection");
            let mut plan = build_plan(
                &request.processing,
                RunLayout::Single,
                selection.as_ref(),
                None,
            )
            .expect("independent plan");
            let mut observer = RunObserver::new("upload".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should bind to an unused observer");
            let mut emitted = 0;

            plan.execute(
                ActiveUnit::Single(RecordView::new(b"hit", b"AAAAAAAAA", b"IIIIIIIII")),
                &mut observer,
                &mut |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                    emitted += outcome.emitted().count();
                    Ok(())
                },
            )
            .expect("execute");

            assert_eq!(emitted, expected);
        }
    }

    #[test]
    fn request_defaults_and_nested_strictness() {
        let request: RunRequest =
            serde_json::from_str(r#"{"input":"single"}"#).expect("minimal request");

        assert_eq!(request.processing, ProcessingSettings::default());
        assert_eq!(request.input.layout(), RunLayout::Single);
        assert_eq!(request.output.format, OutputFormat::Fastq);
        assert_eq!(request.output.encoding, OutputEncoding::Plain);
        assert!(request.prepare_selection(&BTreeMap::new()).is_ok());

        for json in [
            "{}",
            r#"{"input":"reads.fastq"}"#,
            r#"{"input":"single","min_length":75}"#,
            r#"{"input":"single","processing":{"input":"reads.fastq"}}"#,
            r#"{"input":"single","output":{"path":"out.fastq"}}"#,
            r#"{"input":"single","output":{"encoding":"brotli"}}"#,
        ] {
            assert!(serde_json::from_str::<RunRequest>(json).is_err(), "{json}");
        }
    }

    #[test]
    fn request_rejects_unsupported_capabilities_before_input() {
        for json in [
            r#"{"input":"single","processing":{"on_invalid_input":"skip"}}"#,
            r#"{"input":"single","processing":{"merge_pairs":true}}"#,
            r#"{"input":"single","processing":{"enrich_min_hits":1}}"#,
            r#"{"input":"single","enrich":"unknown"}"#,
        ] {
            let request: RunRequest = serde_json::from_str(json).expect("typed request");

            assert!(
                request.prepare_selection(&BTreeMap::new()).is_err(),
                "{json}"
            );
        }
    }
}
