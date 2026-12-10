//! Bounded HTTP diagnostics and status snapshots, independent of CLI report formats.

use std::{fmt, io};

use axum::body::Bytes;
use serde::Serialize;

use crate::report::RunSummary;

const MESSAGE_BYTES: usize = 4096;
const STATUS_BYTES: usize = 65_536;

#[derive(Clone, Debug, Serialize, thiserror::Error)]
#[error("{code}: {message}")]
pub(super) struct ApiError {
    pub code: &'static str,
    pub message: String,
}

impl ApiError {
    pub(super) fn new(code: &'static str, message: impl fmt::Display) -> Self {
        let mut bounded = Message(String::new());
        let _ = fmt::write(&mut bounded, format_args!("{message}"));

        Self {
            code,
            message: bounded.0,
        }
    }
}

struct Message(String);

impl fmt::Write for Message {
    fn write_str(&mut self, text: &str) -> fmt::Result {
        let remaining = MESSAGE_BYTES - self.0.len();
        let end = text.floor_char_boundary(remaining.min(text.len()));
        self.0.push_str(&text[..end]);

        if end < text.len() {
            return Err(fmt::Error);
        }

        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub(super) enum Phase {
    Waiting,

    Running,

    Completed,

    Failed,

    Cancelled,
}

#[derive(Serialize)]
pub(super) struct ProcessingReport {
    pub complete: bool,
    pub summary: RunSummary,
}

#[derive(Serialize)]
pub(super) struct RunStatus {
    pub id: String,
    pub state: Phase,
    pub report: Option<ProcessingReport>,
    pub error: Option<ApiError>,
    pub cleanup_error: Option<ApiError>,
}

impl RunStatus {
    /// Bound the encoded bytes, including JSON escaping, rather than only source strings.
    pub(super) fn encode(&mut self) -> Result<Bytes, serde_json::Error> {
        let first = self.serialize_bounded();

        if first
            .as_ref()
            .is_err_and(|error| error.io_error_kind() == Some(io::ErrorKind::FileTooLarge))
            && let Some(report) = &mut self.report
            && !report.summary.invalid_input_samples.is_empty()
        {
            report.summary.invalid_input_samples.clear();
            report.summary.invalid_input_samples_truncated = true;
            return self.serialize_bounded();
        }

        first
    }

    fn serialize_bounded(&self) -> Result<Bytes, serde_json::Error> {
        let mut writer = StatusBytes(Vec::new());
        serde_json::to_writer(&mut writer, self)?;

        Ok(Bytes::from(writer.0))
    }
}

struct StatusBytes(Vec<u8>);

impl io::Write for StatusBytes {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if bytes.len() > STATUS_BYTES - self.0.len() {
            return Err(io::Error::new(
                io::ErrorKind::FileTooLarge,
                "serialized run status exceeds its byte limit",
            ));
        }

        self.0.extend_from_slice(bytes);

        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::time::Duration;

    use crate::{
        config::ProcessingSettings,
        filter::minimizer::MinimizerFilter,
        observer::{InvalidInputEvent, RunObserver, StageId},
        pipeline::build_plan,
        plan::Execute,
        record::RecordCounts,
        report::{IngressMode, RunContext, RunLayout, RunSummary},
        sort::SortConfig,
    };

    use super::{ApiError, MESSAGE_BYTES, Phase, ProcessingReport, RunStatus, STATUS_BYTES};

    fn status() -> RunStatus {
        let mut observer = RunObserver::new("upload".to_owned());
        observer.reads_seen = 17;

        let summary = RunSummary::from_observer(
            RunContext {
                ingress_mode: IngressMode::Uploaded,
                layout: RunLayout::Single,
                accession: None,
                input1: None,
                input2: None,
            },
            &observer,
            Duration::from_secs(1),
        );

        RunStatus {
            id: "test".to_owned(),
            state: Phase::Failed,
            report: Some(ProcessingReport {
                complete: false,
                summary,
            }),
            error: Some(ApiError::new("malformed_input", "invalid FASTQ")),
            cleanup_error: None,
        }
    }

    #[test]
    fn messages_are_bounded_on_utf8_boundaries() {
        let error = ApiError::new("test", "🧬".repeat(MESSAGE_BYTES));

        assert_eq!(error.message.len(), MESSAGE_BYTES);
        assert!(error.message.ends_with('🧬'));
    }

    #[test]
    fn escaping_is_counted_and_samples_are_explicitly_truncated() {
        let mut status = status();
        let report = status.report.as_mut().expect("report");
        report.summary.invalid_input_samples.push(
            InvalidInputEvent::SequenceQualityLengthMismatch {
                source: "upload".to_owned(),
                mate: None,
                header: "\0".repeat(STATUS_BYTES / 2),
                sequence_len: 1,
                quality_len: 0,
                reads_seen: 17,
                pairs_seen: None,
                continued: false,
            },
        );

        let bytes = status.encode().expect("bounded status");
        let json: serde_json::Value = serde_json::from_slice(&bytes).expect("JSON");

        assert!(bytes.len() <= STATUS_BYTES);
        assert_eq!(json["report"]["complete"], false);
        assert_eq!(json["report"]["summary"]["reads_seen"], 17);
        assert_eq!(
            json["report"]["summary"]["admission_samples"],
            serde_json::json!([])
        );
        assert_eq!(
            json["report"]["summary"]["admission_samples_truncated"],
            true
        );
        assert_eq!(json["error"]["code"], "malformed_input");
    }

    #[test]
    fn never_started_status_has_no_processing_report() {
        let mut status = status();
        status.state = Phase::Cancelled;
        status.report = None;
        status.error = Some(ApiError::new("cancelled", "run expired before processing"));

        let bytes = status.encode().expect("status");
        let json: serde_json::Value = serde_json::from_slice(&bytes).expect("JSON");

        assert!(json["report"].is_null());
    }

    #[test]
    fn cleanup_diagnostic_does_not_replace_primary_error() {
        let mut status = status();
        status.cleanup_error = Some(ApiError::new("cleanup_failed", "scratch removal failed"));

        let bytes = status.encode().expect("status");
        let json: serde_json::Value = serde_json::from_slice(&bytes).expect("JSON");

        assert_eq!(json["error"]["code"], "malformed_input");
        assert_eq!(json["cleanup_error"]["code"], "cleanup_failed");
    }

    fn register_maximal_plan(observer: &mut RunObserver) {
        let settings: ProcessingSettings = serde_json::from_value(serde_json::json!({
            "merge_pairs": true, "adapter_preset": "illumina-truseq",
            "bin_qualities": 5, "dedup": true, "enrich_min_hits": 1
        }))
        .expect("maximal settings");
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/deacon-0.19.1/exact-k7-w3.idx");
        let selection = MinimizerFilter::builder()
            .enrich_index(path.as_path())
            .enrich_min_hits(1)
            .build(&[])
            .expect("selection")
            .expect("enabled selection");
        let sorting = SortConfig {
            paired: true,
            memory_budget: 1024 * 1024,
            temp_dir: None,
            dedup: true,
        };
        let mut plan = build_plan(
            &settings,
            RunLayout::Paired,
            Some(&selection),
            Some(&sorting),
        )
        .expect("maximal plan");
        plan.bind(observer)
            .expect("the maximal test plan should bind every stage to its observer");
        assert_eq!(
            observer
                .plan()
                .expect("a maximal plan should initialize every stage")
                .stages()
                .len(),
            10,
        );

        for index in 0..10 {
            let maximum = RecordCounts::for_test(u64::MAX, u64::MAX, u64::MAX);
            observer
                .set_stage_counts_for_test(StageId::new(index), maximum, maximum)
                .expect("every registered stage should accept maximum serialization-test counts");
        }
    }

    #[test]
    fn paired_status_preserves_counters_and_both_maximum_escaped_diagnostics() {
        let mut observer = RunObserver::new("upload".to_owned());
        observer.reads_seen = 34;
        observer.pairs_seen = 17;

        register_maximal_plan(&mut observer);

        let mut summary = RunSummary::from_observer(
            RunContext {
                ingress_mode: IngressMode::Uploaded,
                layout: RunLayout::Paired,
                accession: None,
                input1: None,
                input2: None,
            },
            &observer,
            Duration::from_secs(1),
        );

        summary.invalid_input_samples = vec![
            InvalidInputEvent::SequenceQualityLengthMismatch {
                source: "upload".to_owned(),
                mate: None,
                header: "\0".repeat(256),
                sequence_len: 1,
                quality_len: 0,
                reads_seen: 34,
                pairs_seen: Some(17),
                continued: false,
            };
            20
        ];

        let message = "\0".repeat(MESSAGE_BYTES);
        let mut status = RunStatus {
            id: "paired".to_owned(),
            state: Phase::Failed,
            report: Some(ProcessingReport {
                complete: false,
                summary,
            }),
            error: Some(ApiError::new("malformed_input", &message)),
            cleanup_error: Some(ApiError::new("cleanup_failed", &message)),
        };
        let expected_plan =
            serde_json::to_value(&status.report.as_ref().expect("report").summary.plan)
                .expect("serialize plan");

        let bytes = status
            .encode()
            .expect("bounded status with both diagnostics");
        let json: serde_json::Value = serde_json::from_slice(&bytes).expect("JSON");

        assert!(bytes.len() <= STATUS_BYTES);
        assert_eq!(json["report"]["complete"], false);
        assert_eq!(json["report"]["summary"]["reads_seen"], 34);
        assert_eq!(json["report"]["summary"]["pairs_seen"], 17);
        assert_eq!(json["report"]["summary"]["plan"], expected_plan);
        assert_eq!(
            json["report"]["summary"]["plan"]["stages"]
                .as_array()
                .expect("stages")
                .len(),
            10
        );
        assert_eq!(
            json["report"]["summary"]["plan"]["stages"][0]["entered"]["units"],
            u64::MAX
        );
        assert_eq!(json["error"]["code"], "malformed_input");
        assert_eq!(json["cleanup_error"]["code"], "cleanup_failed");
        assert_eq!(
            json["report"]["summary"]["admission_samples_truncated"],
            true
        );
        assert_eq!(json["error"]["message"], message);
        assert_eq!(json["cleanup_error"]["message"], message);
    }
}
