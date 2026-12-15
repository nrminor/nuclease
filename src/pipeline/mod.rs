//! Top-level ingress, parsing, and output orchestration.

mod paired;
mod single;

use needletail::{errors::ParseError, parse_fastx_reader, parser::FastxReader};

#[cfg(feature = "server")]
use needletail::parser::FastqReader;

use std::{fs::File, path::PathBuf, time::Instant};

#[cfg(feature = "server")]
use std::mem::DropGuard;

use crate::{
    adapter::TrimAdaptersTransform,
    cli::{Cli, Ingress, SplitArgs, UiPolicy},
    config::{ProcessingContext, ProcessingSettings},
    control::RunControl,
    ena::{Accession, EnaClient, EnaInput},
    error::{
        InputOrigin, InternalError, PairedInputLayout, Result, UnavailableInputError, UsageError,
    },
    filter::{
        MaxNsFilter, MinEntropyFilter, MinLengthFilter, MinMeanQualityFilter,
        minimizer::MinimizerFilter,
    },
    observer::{InvalidInputReport, RunObserver},
    output::{OutputArgs, PairedOutputHandle, SingleOutputHandle},
    pair_merge::MergePairsTransform,
    plan::{
        ActiveUnit, BuildPlan, ExecutablePlan, Execute, OrphanPolicy, Plan, ReadSetStats,
        UnitOutput,
    },
    progress::ProgressReporter,
    quality::{QualityBinTransform, QualityTrimTransform},
    record::InputSource,
    report::{self, RunContext as RunSummaryContext, RunLayout},
    sort::SortConfig,
};

enum SingleSource {
    #[cfg(feature = "server")]
    Uploaded,

    Ena {
        accession: Accession,
    },

    Local {
        input: PathBuf,
    },
}

enum PairedSource {
    #[cfg(feature = "server")]
    Uploaded,

    Ena {
        accession: Accession,
    },

    LocalInterleaved {
        input: PathBuf,
    },

    LocalSplit {
        input1: PathBuf,
        input2: PathBuf,
    },
}

enum PairedReaders {
    Files {
        left: File,
        right: File,
    },
    Interleaved(Box<dyn std::io::Read + Send>),

    Split {
        left: Box<dyn std::io::Read + Send>,
        right: Box<dyn std::io::Read + Send>,
    },
}

impl SingleSource {
    fn input_label(&self) -> String {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => "upload".to_owned(),
            Self::Ena { accession } => format!("ena:{accession}"),
            Self::Local { input } => format!("local:{}", input.display()),
        }
    }

    fn summary_context(&self) -> RunSummaryContext {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => RunSummaryContext {
                ingress_mode: report::IngressMode::Uploaded,
                layout: RunLayout::Single,
                accession: None,
                input1: None,
                input2: None,
            },
            Self::Ena { accession } => RunSummaryContext {
                ingress_mode: report::IngressMode::Ena,
                layout: RunLayout::Single,
                accession: Some(accession.to_string()),
                input1: None,
                input2: None,
            },
            Self::Local { input } => RunSummaryContext {
                ingress_mode: report::IngressMode::Local,
                layout: RunLayout::Single,
                accession: None,
                input1: Some(input.display().to_string()),
                input2: None,
            },
        }
    }

    fn input_origin(&self) -> InputOrigin<'_> {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => InputOrigin::Uploaded,
            Self::Ena { accession } => InputOrigin::Ena(accession),
            Self::Local { input } => InputOrigin::Local(input),
        }
    }

    fn input_source(&self) -> InputSource<'_> {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => InputSource::UploadedSingle,
            Self::Ena { accession } => InputSource::Ena {
                accession: accession.as_str(),
            },
            Self::Local { input } => InputSource::LocalSingle { input },
        }
    }
}

impl PairedSource {
    fn input_label(&self) -> String {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => "upload".to_owned(),
            Self::Ena { accession } => format!("ena:{accession}"),
            Self::LocalInterleaved { input } => format!("local-interleaved:{}", input.display()),
            Self::LocalSplit { input1, input2 } => {
                format!("local-paired:{}|{}", input1.display(), input2.display())
            }
        }
    }

    fn summary_context(&self) -> RunSummaryContext {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => RunSummaryContext {
                ingress_mode: report::IngressMode::Uploaded,
                layout: RunLayout::Paired,
                accession: None,
                input1: None,
                input2: None,
            },
            Self::Ena { accession } => RunSummaryContext {
                ingress_mode: report::IngressMode::Ena,
                layout: RunLayout::Paired,
                accession: Some(accession.to_string()),
                input1: None,
                input2: None,
            },
            Self::LocalInterleaved { input } => RunSummaryContext {
                ingress_mode: report::IngressMode::Local,
                layout: RunLayout::Paired,
                accession: None,
                input1: Some(input.display().to_string()),
                input2: None,
            },
            Self::LocalSplit { input1, input2 } => RunSummaryContext {
                ingress_mode: report::IngressMode::Local,
                layout: RunLayout::Paired,
                accession: None,
                input1: Some(input1.display().to_string()),
                input2: Some(input2.display().to_string()),
            },
        }
    }

    fn left_input_origin(&self) -> InputOrigin<'_> {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => InputOrigin::Uploaded,
            Self::Ena { accession } => InputOrigin::Ena(accession),
            Self::LocalInterleaved { input } => InputOrigin::Local(input),
            Self::LocalSplit { input1, .. } => InputOrigin::Local(input1),
        }
    }

    fn right_input_origin(&self) -> InputOrigin<'_> {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => InputOrigin::Uploaded,
            Self::Ena { accession } => InputOrigin::Ena(accession),
            Self::LocalInterleaved { input } => InputOrigin::Local(input),
            Self::LocalSplit { input2, .. } => InputOrigin::Local(input2),
        }
    }

    const fn input_layout(&self) -> PairedInputLayout {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => PairedInputLayout::Interleaved,
            Self::LocalInterleaved { .. } => PairedInputLayout::Interleaved,
            Self::Ena { .. } | Self::LocalSplit { .. } => PairedInputLayout::Split,
        }
    }

    fn input_source(&self) -> InputSource<'_> {
        match self {
            #[cfg(feature = "server")]
            Self::Uploaded => InputSource::UploadedInterleavedPaired,
            Self::Ena { accession } => InputSource::Ena {
                accession: accession.as_str(),
            },
            Self::LocalInterleaved { input } => InputSource::LocalInterleavedPaired { input },
            Self::LocalSplit { input1, input2 } => InputSource::LocalPaired { input1, input2 },
        }
    }
}

struct SingleEndContext {
    source: SingleSource,
    readers: Box<dyn std::io::Read + Send>,
    output: SingleOutputHandle,
}

struct PairedEndContext {
    source: PairedSource,
    readers: PairedReaders,
    output: PairedOutputHandle,
}

struct RunConfig {
    processing: ProcessingSettings,
    selection: Option<MinimizerFilter>,
    sorting: Option<SortConfig>,
    split: SplitArgs,
    progress_every: u64,
    summary: Option<PathBuf>,
    invalid_input_report: Option<PathBuf>,
}

impl TryFrom<&Cli> for RunConfig {
    type Error = crate::error::RunError;

    fn try_from(cli: &Cli) -> Result<Self> {
        cli.processing.validate(ProcessingContext {
            enrichment: cli.enrich_index.is_some(),
            depletion: cli.deplete_index.is_some(),
            invalid_input_report: cli.invalid_input_report.is_some(),
        })?;

        let sorting = cli.processing.sort || cli.processing.dedup;
        if !sorting
            && (cli.sorting.sort_memory_mib.is_some() || cli.sorting.sort_temp_dir.is_some())
        {
            return Err(UsageError::SortResourcesWithoutOperation.into());
        }

        let sort_memory_bytes = cli
            .sorting
            .sort_memory_mib
            .unwrap_or(1024)
            .checked_mul(1024 * 1024)
            .filter(|bytes| *bytes > 0)
            .ok_or(UsageError::SortMemoryBudget)?;

        Ok(Self {
            processing: cli.processing.clone(),
            selection: MinimizerFilter::builder()
                .enrich_index(cli.enrich_index.as_deref())
                .enrich_min_hits(cli.processing.enrich_min_hits)
                .deplete_index(cli.deplete_index.as_deref())
                .deplete_min_hits(cli.processing.deplete_min_hits)
                .policy(cli.processing.selection_policy)
                .construction_parameters(cli.index_kmer_length, cli.index_window_size)
                .save_enrich_index(
                    cli.save_enrich_index
                        .as_ref()
                        .map(|path| path.as_deref().into()),
                )
                .save_deplete_index(
                    cli.save_deplete_index
                        .as_ref()
                        .map(|path| path.as_deref().into()),
                )
                .build(&[
                    cli.out.as_deref(),
                    cli.out1.as_deref(),
                    cli.out2.as_deref(),
                    cli.summary.as_deref(),
                    cli.invalid_input_report.as_deref(),
                ])?,
            split: cli.split,
            sorting: sorting.then(|| SortConfig {
                paired: false,
                memory_budget: sort_memory_bytes,
                temp_dir: cli.sorting.sort_temp_dir.clone(),
                dedup: cli.processing.dedup,
            }),
            progress_every: cli.progress_every,
            summary: cli.summary.clone(),
            invalid_input_report: cli.invalid_input_report.clone(),
        })
    }
}

impl RunConfig {
    fn validate_layout(&self, layout: RunLayout) -> Result<()> {
        self.processing.validate_layout(layout)
    }

    fn run_for<'a>(&'a self, layout: RunLayout, control: &'a RunControl) -> Result<Run<'a>> {
        let plan = build_plan(
            &self.processing,
            layout,
            self.selection.as_ref(),
            self.sorting.as_ref(),
        )?;

        Ok(Run::new(plan, &self.processing, control, layout))
    }
}

fn record_sort_completion(
    set_enabled: bool,
    dedup: bool,
    counts: &[ReadSetStats],
    paired: bool,
    observer: &mut RunObserver,
) -> Result<()> {
    if !set_enabled {
        if counts.is_empty() {
            return Ok(());
        }

        return Err(InternalError::PlanInvariant {
            detail: "unexpected read-set statistics in an ordinary CLI plan".to_owned(),
        }
        .into());
    }

    // This plan installs exactly one combined sorting/optional-dedup stage.
    // Boundary counts are not a rejection protocol for arbitrary set operations.
    let [counts] = counts else {
        return Err(InternalError::PlanInvariant {
            detail: "sorting plan must complete exactly one read-set stage".to_owned(),
        }
        .into());
    };

    let removed = counts.ingested.checked_sub(counts.emitted).ok_or_else(|| {
        InternalError::PlanInvariant {
            detail: "sorting emitted more units than it received".to_owned(),
        }
    })?;
    let removed_reads = counts
        .ingested_reads
        .checked_sub(counts.emitted_reads)
        .ok_or_else(|| InternalError::PlanInvariant {
            detail: "sorting emitted more reads than it received".to_owned(),
        })?;

    if dedup {
        observer.record_duplicates(removed, removed_reads, paired)?;
    } else if removed != 0 || removed_reads != 0 {
        return Err(InternalError::PlanInvariant {
            detail: "sorting without deduplication removed units".to_owned(),
        }
        .into());
    }

    Ok(())
}

/// Build the shared scientific plan from settings and already-prepared resources.
///
/// Source/report prerequisites are validated before resource preparation. Layout is
/// checked here again because it may only become known after resolving an input.
/// Prepared selection must match these settings, including defaults for omissions.
/// Sorting contributes only memory and scratch resources; settings choose deduplication
/// and the resolved layout chooses whether the sorter accepts pairs.
pub(crate) fn build_plan(
    settings: &ProcessingSettings,
    layout: RunLayout,
    selection: Option<&MinimizerFilter>,
    sorting: Option<&SortConfig>,
) -> Result<ExecutablePlan> {
    settings.validate_layout(layout)?;

    let selection_matches = match selection {
        Some(selection) => {
            !settings.passthrough
                && selection.matches_settings(
                    settings.enrich_min_hits,
                    settings.deplete_min_hits,
                    settings.selection_policy,
                )
        }
        None => {
            settings.enrich_min_hits.is_none()
                && settings.deplete_min_hits.is_none()
                && settings.selection_policy.is_none()
        }
    };

    if !selection_matches {
        return Err(InternalError::PlanInvariant {
            detail: "prepared selection does not match processing settings".to_owned(),
        }
        .into());
    }

    let plan = Plan::new();
    let plan = if settings.passthrough {
        plan
    } else {
        let plan = match selection {
            Some(selection) => plan.step(selection.clone()),
            None => plan,
        };

        let plan = if settings.merge_pairs && layout == RunLayout::Paired {
            plan.merge_pairs(crate::pair_merge::MergePairsConfig {
                min_overlap: settings.merge_min_overlap,
                max_mismatch_rate: settings.merge_max_mismatch_rate,
                min_correction_delta_q: settings.merge_min_correction_delta_q,
            })
        } else {
            plan
        };

        let plan = plan.max_ns(settings.max_ns);
        let plan = match settings.adapter_preset.catalog() {
            Some(catalog) => plan.trim_adapters(catalog),
            None => plan,
        };

        let plan = plan
            .quality_trim(settings.trim_min_q)
            .min_length(settings.min_length)
            .min_mean_q(settings.min_mean_q)
            .min_entropy(settings.min_entropy);

        match settings.bin_qualities {
            Some(count) => plan.quality_bin(count),
            None => plan,
        }
    };

    let plan = if settings.sort || settings.dedup {
        let sorting = sorting.ok_or_else(|| InternalError::PlanInvariant {
            detail: "sorting requested without prepared resources".to_owned(),
        })?;

        plan.read_set_transform(SortConfig {
            paired: layout == RunLayout::Paired,
            memory_budget: sorting.memory_budget,
            temp_dir: sorting.temp_dir.clone(),
            dedup: settings.dedup,
        })
    } else {
        plan
    };

    plan.orphan_policy(OrphanPolicy::DropPair).build()
}

/// Run the CLI-selected ingress path to completion.
///
/// # Errors
///
/// Returns an error when ingress resolution, reader construction, parsing, writing, or output
/// finalization fails.
pub(crate) fn run(cli: &Cli) -> Result<()> {
    cli.init_tracing()?;
    tracing::info!(version = env!("CARGO_PKG_VERSION"), "starting nuclease");
    let config = RunConfig::try_from(cli)?;
    let ui = cli.ui_policy();

    match cli.ingress()? {
        Ingress::LocalSingle { fastq } => {
            config.validate_layout(RunLayout::Single)?;
            SingleEndContext::open_local(fastq, cli.output_args())?.run(&config, &ui)
        }
        Ingress::LocalInterleavedPaired { fastq } => {
            config.validate_layout(RunLayout::Paired)?;
            PairedEndContext::open_local_interleaved(fastq, cli.output_args())?.run(&config, &ui)
        }
        Ingress::LocalSplitPaired { r1, r2 } => {
            config.validate_layout(RunLayout::Paired)?;
            PairedEndContext::open_local_split(r1, r2, cli.output_args())?.run(&config, &ui)
        }
        Ingress::Ena { accession } => run_ena(&accession, cli.output_args(), &config, &ui),
    }
}

fn run_ena(
    accession: &Accession,
    output_args: OutputArgs,
    config: &RunConfig,
    ui: &UiPolicy,
) -> Result<()> {
    let client = EnaClient::new()?;
    let input = client.resolve(accession)?;

    match input {
        EnaInput::Single(fastq) => {
            config.validate_layout(RunLayout::Single)?;
            let stream = client.stream(fastq)?;
            SingleEndContext::open_ena(accession, stream, output_args)?.run(config, ui)
        }
        EnaInput::Paired { left, right } => {
            config.validate_layout(RunLayout::Paired)?;
            let left = client.stream(left)?;
            let right = client.stream(right)?;
            PairedEndContext::open_ena(accession, left, right, output_args)?.run(config, ui)
        }
    }
}

impl SingleEndContext {
    fn open_local(fastq: PathBuf, output_args: OutputArgs) -> Result<Self> {
        let reader =
            File::open(&fastq).map_err(|source| UnavailableInputError::OpenLocalFastq {
                path: fastq.clone(),
                source,
            })?;

        let output = output_args.resolve_single()?;

        Ok(Self {
            source: SingleSource::Local { input: fastq },
            readers: Box::new(reader),
            output,
        })
    }

    fn open_ena(
        accession: &Accession,
        reader: impl std::io::Read + Send + 'static,
        output_args: OutputArgs,
    ) -> Result<Self> {
        let output = output_args.resolve_single()?;

        Ok(Self {
            source: SingleSource::Ena {
                accession: accession.clone(),
            },
            readers: Box::new(reader),
            output,
        })
    }

    fn run(self, config: &RunConfig, ui: &UiPolicy) -> Result<()> {
        let Self {
            source,
            readers: reader,
            mut output,
        } = self;

        let mut observer = run_observer(config, source.input_label())?;
        let mut progress = ProgressReporter::new(ui.progress_mode, config.progress_every);
        let started_at = Instant::now();

        let control = RunControl::default();
        let input = Input::Single(single::Input::new(reader, &source));

        config
            .run_for(input.layout(), &control)?
            .with_progress(&mut progress)
            .process(input, &mut observer, &mut output)?;

        progress.finish();

        let output_result = output.finish();
        let report_result = observer.finish_invalid_input_report();

        output_result?;
        report_result?;

        let summary = report::RunSummary::from_observer(
            source.summary_context(),
            &observer,
            started_at.elapsed(),
        );

        if ui.show_summary {
            report::print_summary(&summary);
        }

        if let Some(path) = &config.summary {
            report::write_summary_json(path, &summary)?;
        }

        Ok(())
    }
}

impl PairedEndContext {
    fn open_local_interleaved(fastq: PathBuf, output_args: OutputArgs) -> Result<Self> {
        let reader =
            File::open(&fastq).map_err(|source| UnavailableInputError::OpenLocalFastq {
                path: fastq.clone(),
                source,
            })?;

        let output = output_args.resolve_paired()?;

        Ok(Self {
            source: PairedSource::LocalInterleaved { input: fastq },
            readers: PairedReaders::Interleaved(Box::new(reader)),
            output,
        })
    }

    fn open_local_split(r1: PathBuf, r2: PathBuf, output_args: OutputArgs) -> Result<Self> {
        let reader1 = File::open(&r1).map_err(|source| UnavailableInputError::OpenLocalFastq {
            path: r1.clone(),
            source,
        })?;

        let reader2 = File::open(&r2).map_err(|source| UnavailableInputError::OpenLocalFastq {
            path: r2.clone(),
            source,
        })?;

        let output = output_args.resolve_paired()?;

        Ok(Self {
            source: PairedSource::LocalSplit {
                input1: r1,
                input2: r2,
            },
            readers: PairedReaders::Files {
                left: reader1,
                right: reader2,
            },
            output,
        })
    }

    fn open_ena(
        accession: &Accession,
        r1: impl std::io::Read + Send + 'static,
        r2: impl std::io::Read + Send + 'static,
        output_args: OutputArgs,
    ) -> Result<Self> {
        let output = output_args.resolve_paired()?;

        Ok(Self {
            source: PairedSource::Ena {
                accession: accession.clone(),
            },
            readers: PairedReaders::Split {
                left: Box::new(r1),
                right: Box::new(r2),
            },
            output,
        })
    }

    fn run(self, config: &RunConfig, ui: &UiPolicy) -> Result<()> {
        let Self {
            source,
            readers,
            mut output,
        } = self;

        let mut observer = run_observer(config, source.input_label())?;
        let mut progress = ProgressReporter::new(ui.progress_mode, config.progress_every);
        let started_at = Instant::now();

        let input = match readers {
            PairedReaders::Files { left, right } => {
                let available = std::thread::available_parallelism().map_or(1, usize::from);
                let limits = paired::Limits::resolve(config.split, available);
                Input::Paired(paired::Input::files(left, right, &source, limits)?)
            }
            PairedReaders::Interleaved(reader) => {
                Input::Paired(paired::Input::interleaved(reader, &source)?)
            }
            PairedReaders::Split { left, right } => {
                Input::Paired(paired::Input::split(left, right, &source)?)
            }
        };

        let control = RunControl::default();
        config
            .run_for(input.layout(), &control)?
            .with_progress(&mut progress)
            .process(input, &mut observer, &mut output)?;

        progress.finish();

        let output_result = output.finish();
        let report_result = observer.finish_invalid_input_report();

        output_result?;
        report_result?;

        let summary = report::RunSummary::from_observer(
            source.summary_context(),
            &observer,
            started_at.elapsed(),
        );

        if ui.show_summary {
            report::print_summary(&summary);
        }

        if let Some(path) = &config.summary {
            report::write_summary_json(path, &summary)?;
        }

        Ok(())
    }
}

// Upload readers are decoded and have already been checked for empty/non-FASTQ input.
fn open_parser(
    reader: Box<dyn std::io::Read + Send>,
    origin: InputOrigin<'_>,
) -> std::result::Result<Box<dyn FastxReader>, ParseError> {
    #[cfg(feature = "server")]
    if matches!(origin, InputOrigin::Uploaded) {
        return Ok(Box::new(FastqReader::new(reader)));
    }

    let _ = origin;
    parse_fastx_reader(reader)
}

enum Input<'a> {
    Single(single::Input<'a>),

    Paired(paired::Input<'a>),
}

impl Input<'_> {
    fn layout(&self) -> RunLayout {
        match self {
            Self::Single(_) => RunLayout::Single,
            Self::Paired(_) => RunLayout::Paired,
        }
    }
}

/// Own the scientific plan and the controls that govern its entire lifetime.
pub(crate) struct Run<'a> {
    plan: ExecutablePlan,
    settings: &'a ProcessingSettings,
    control: &'a RunControl,
    progress: Option<&'a mut ProgressReporter>,
    layout: RunLayout,
}

impl<'a> Run<'a> {
    pub(crate) fn new(
        plan: ExecutablePlan,
        settings: &'a ProcessingSettings,
        control: &'a RunControl,
        layout: RunLayout,
    ) -> Self {
        Self {
            plan: plan.with_control(control),
            settings,
            control,
            progress: None,
            layout,
        }
    }

    fn with_progress(mut self, progress: &'a mut ProgressReporter) -> Self {
        self.progress = Some(progress);

        self
    }

    fn process(
        mut self,
        input: Input<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()> {
        if self.layout != input.layout() {
            return Err(InternalError::PlanInvariant {
                detail: "run layout disagrees with input".to_owned(),
            }
            .into());
        }

        self.plan.bind(observer)?;

        match input {
            Input::Single(input) => single::run(input, &mut self, observer, output)?,
            Input::Paired(input) => paired::run(input, &mut self, observer, output)?,
        }

        self.finish_at_eof(observer, output)
    }

    /// Process a validated, decoded upload. The caller owns output finalization.
    #[cfg(feature = "server")]
    pub(crate) fn process_uploaded(
        self,
        reader: Box<dyn std::io::Read + Send>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()> {
        let guard = DropGuard::new(self.control, RunControl::cancel);

        if self.settings.on_invalid_input != crate::config::AdmissionPolicy::Error {
            return Err(UsageError::UploadedSkipUnsupported.into());
        }

        let result = match self.layout {
            RunLayout::Single => {
                let source = SingleSource::Uploaded;
                let input = Input::Single(single::Input::new(reader, &source));

                self.process(input, observer, output)
            }
            RunLayout::Paired => {
                let source = PairedSource::Uploaded;
                let input = Input::Paired(paired::Input::interleaved(reader, &source)?);

                self.process(input, observer, output)
            }
        };

        if result.is_ok() {
            DropGuard::dismiss(guard);
        }

        result
    }

    fn execute(
        &mut self,
        unit: ActiveUnit<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()> {
        self.plan.execute(unit, observer, output)?;

        if let Some(progress) = self.progress.as_deref_mut() {
            progress.maybe_report(observer);
        }

        Ok(())
    }

    fn finish_at_eof(self, observer: &mut RunObserver, output: &mut dyn UnitOutput) -> Result<()> {
        self.control.check()?;

        let layout = self.layout;
        let counts = self.plan.finish(observer, output)?;

        record_sort_completion(
            self.settings.sort || self.settings.dedup,
            self.settings.dedup,
            &counts,
            layout == RunLayout::Paired,
            observer,
        )
    }
}

fn run_observer(config: &RunConfig, source_label: String) -> Result<RunObserver> {
    let mut observer = RunObserver::new(source_label);

    if let Some(path) = &config.invalid_input_report {
        observer.set_invalid_input_report(InvalidInputReport::create(path)?);
    }

    Ok(observer)
}

#[cfg(test)]
mod tests;
