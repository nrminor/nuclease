//! Top-level ingress, parsing, and output orchestration.

use needletail::{errors::ParseError, parse_fastx_reader, parser::FastxReader};

#[cfg(feature = "server")]
use needletail::parser::FastqReader;

use std::{fs::File, path::PathBuf, time::Instant};

#[cfg(feature = "server")]
use std::mem::DropGuard;

use crate::{
    adapter::TrimAdaptersTransform,
    cli::{Cli, Ingress, UiPolicy},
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
            readers: PairedReaders::Split {
                left: Box::new(reader1),
                right: Box::new(reader2),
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
            Input::Single(input) => single::process(input, &mut self, observer, output)?,
            Input::Paired(input) => paired::process(input, &mut self, observer, output)?,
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

mod single {
    use needletail::{
        errors::{ParseError, ParseErrorKind},
        parser::{FastxReader, Format, SequenceRecord},
    };

    use crate::{
        config::AdmissionPolicy,
        error::{self, Result},
        observer::{InvalidInputEvent, RunObserver},
        pipeline::{Run, SingleSource, open_parser},
        plan::{ActiveUnit, UnitOutput},
        record::RecordView,
    };

    pub(super) struct Admission<'a> {
        source: &'a SingleSource,
        policy: AdmissionPolicy,
    }

    impl<'source> Admission<'source> {
        pub(super) fn new(source: &'source SingleSource, policy: AdmissionPolicy) -> Self {
            Self { source, policy }
        }

        fn open(
            &self,
            reader: Box<dyn std::io::Read + Send>,
            observer: &RunObserver,
        ) -> Result<Box<dyn FastxReader>> {
            open_parser(reader, self.source.input_origin()).map_err(|error| {
                error::constructors::single_parser_error(
                    self.source.input_origin(),
                    self.source.input_label(),
                    &self.policy,
                    observer,
                    error,
                )
            })
        }

        pub(super) fn admit_record<'record>(
            &self,
            record: RecordView<'record>,
            observer: &mut RunObserver,
        ) -> Result<Option<RecordView<'record>>> {
            if record.sequence().len() == record.quality().len() {
                return Ok(Some(record));
            }

            self.record_length_mismatch(record, observer)?;

            match self.policy {
                AdmissionPolicy::Error => {
                    Err(error::constructors::record_length_error(record, None))
                }

                AdmissionPolicy::Skip => {
                    Self::warn_length_mismatch(record, observer);

                    Ok(None)
                }
            }
        }

        fn record_length_mismatch(
            &self,
            record: RecordView<'_>,
            observer: &mut RunObserver,
        ) -> Result<()> {
            observer.invalid_reads += 1;
            observer.record_invalid_input(InvalidInputEvent::SequenceQualityLengthMismatch {
                source: record.source_display(),
                mate: None,
                header: String::from_utf8_lossy(record.header()).into_owned(),
                sequence_len: record.sequence().len(),
                quality_len: record.quality().len(),
                reads_seen: observer.reads_seen,
                pairs_seen: None,
                continued: self.policy == AdmissionPolicy::Skip,
            })?;

            Ok(())
        }

        fn warn_length_mismatch(record: RecordView<'_>, observer: &mut RunObserver) {
            if observer.should_emit_invalid_input_warning() {
                tracing::warn!(
                    source = %record.source_display(),
                    mate = "single",
                    header = %String::from_utf8_lossy(record.header()),
                    sequence_len = record.sequence().len(),
                    quality_len = record.quality().len(),
                    "skipping input record with mismatched sequence and quality lengths"
                );
            } else if observer.should_emit_invalid_input_suppressed_notice() {
                tracing::warn!("further invalid-input warnings suppressed");
            }
        }
    }

    impl Admission<'_> {
        pub(super) fn single<'record>(
            &'record self,
            parsed_record: &'record SequenceRecord<'_>,
            observer: &mut RunObserver,
        ) -> Result<Option<RecordView<'record>>> {
            let sequence = parsed_record.raw_seq();
            let quality = parsed_record.qual().ok_or_else(|| {
                error::constructors::missing_single_quality_error(
                    self.source.input_origin(),
                    self.source.input_label(),
                    observer,
                )
            })?;

            let record = RecordView::new(parsed_record.id(), sequence, quality)
                .with_source(self.source.input_source());

            observer.record_seen(sequence.len());

            self.admit_record(record, observer)
        }
    }

    pub(super) fn single_parser_failure<T>(
        source: &SingleSource,
        policy: AdmissionPolicy,
        observer: &mut RunObserver,
        error: ParseError,
    ) -> Result<T> {
        let source_label = source.input_label();

        if matches!(
            &error.kind,
            ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
        ) {
            return Err(error::constructors::single_parser_error(
                source.input_origin(),
                source_label,
                &policy,
                observer,
                error,
            ));
        }

        observer.record_unparsed_seen();
        observer.terminal_single_parser_failure(&error, policy)?;

        Err(error::constructors::single_parser_error(
            source.input_origin(),
            source_label,
            &policy,
            observer,
            error,
        ))
    }

    pub(super) struct Input<'a> {
        source: &'a SingleSource,
        reader: Box<dyn std::io::Read + Send>,
    }

    impl<'a> Input<'a> {
        pub(super) fn new(reader: Box<dyn std::io::Read + Send>, source: &'a SingleSource) -> Self {
            Self { source, reader }
        }
    }

    pub(super) fn process(
        input: Input<'_>,
        run: &mut Run<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()> {
        let Input { source, reader } = input;

        let admission = Admission::new(source, run.settings.on_invalid_input);

        run.control.check()?;

        let mut parser = admission.open(reader, observer)?;

        loop {
            run.control.check()?;

            let Some(next_record) = parser.next() else {
                return Ok(());
            };

            let parsed = match next_record {
                Ok(record) if record.format() == Format::Fastq => record,
                Ok(record) => {
                    return Err(error::constructors::single_unsupported_format_error(
                        source.input_origin(),
                        source.input_label(),
                        record.format(),
                    ));
                }
                Err(error) => {
                    return single_parser_failure(
                        source,
                        run.settings.on_invalid_input,
                        observer,
                        error,
                    );
                }
            };

            let Some(record) = admission.single(&parsed, observer)? else {
                continue;
            };

            run.execute(ActiveUnit::Single(record), observer, output)?;
        }
    }
}

mod paired {
    use std::io::Read;

    use crate::{
        error::{InternalError, PairedInputLayout, Result},
        observer::RunObserver,
        pipeline::{PairedSource, Run},
        plan::UnitOutput,
    };

    pub(super) use self::admission::Admission;

    /// Constructors establish that reader layout agrees with input provenance.
    pub(super) struct Input<'a> {
        source: &'a PairedSource,
        readers: Readers,
    }

    enum Readers {
        Split {
            left: Box<dyn Read + Send>,
            right: Box<dyn Read + Send>,
        },

        Interleaved(Box<dyn Read + Send>),
    }

    impl<'a> Input<'a> {
        pub(super) fn interleaved(
            reader: Box<dyn Read + Send>,
            source: &'a PairedSource,
        ) -> Result<Self> {
            Self::check_layout(source, PairedInputLayout::Interleaved)?;

            Ok(Self {
                source,
                readers: Readers::Interleaved(reader),
            })
        }

        pub(super) fn split(
            left: Box<dyn Read + Send>,
            right: Box<dyn Read + Send>,
            source: &'a PairedSource,
        ) -> Result<Self> {
            Self::check_layout(source, PairedInputLayout::Split)?;

            Ok(Self {
                source,
                readers: Readers::Split { left, right },
            })
        }

        fn check_layout(source: &PairedSource, expected: PairedInputLayout) -> Result<()> {
            if !matches!(
                (source.input_layout(), expected),
                (PairedInputLayout::Split, PairedInputLayout::Split)
                    | (
                        PairedInputLayout::Interleaved,
                        PairedInputLayout::Interleaved
                    )
            ) {
                return Err(InternalError::PlanInvariant {
                    detail: "paired reader layout disagrees with input provenance".to_owned(),
                }
                .into());
            }

            Ok(())
        }
    }

    /// A skipped physical slot is not end-of-input.
    enum Step {
        Continue,

        Eof,
    }

    pub(super) fn process(
        input: Input<'_>,
        run: &mut Run<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()> {
        let admission = Admission::new(input.source, run.settings.on_invalid_input);

        run.control.check()?;

        match input.readers {
            Readers::Split { left, right } => {
                let mut reader =
                    split::Reader::open(left, right, &admission, run.control, observer)?;

                while let Step::Continue = reader.step(&admission, run, observer, output)? {}
            }
            Readers::Interleaved(input) => {
                let mut reader = interleaved::Reader::open(input, &admission, observer)?;

                while let Step::Continue = reader.step(&admission, run, observer, output)? {}
            }
        }

        Ok(())
    }

    mod admission {
        use needletail::{
            errors::{ParseError, ParseErrorKind},
            parser::{FastxReader, Format, SequenceRecord},
        };
        use std::io::Read;

        use crate::{
            config::AdmissionPolicy,
            error::{self, PairConstructionError, Result},
            observer::{InvalidInputEvent, RunObserver},
            pipeline::{PairedSource, open_parser, paired::interleaved::LeftBuffer},
            record::{LeftMate, MateRecord, MateSide, RecordPair, RecordView, RightMate},
        };

        /// Length failures retain their physical slot until both mates are classified.
        enum MateSlot<'a> {
            Fastq(SequenceRecord<'a>),

            UnequalLengths(ParseError),
        }

        pub(in crate::pipeline) struct Admission<'a> {
            source: &'a PairedSource,
            policy: AdmissionPolicy,
        }

        impl<'source> Admission<'source> {
            pub(in crate::pipeline) fn left_record<'record>(
                &'record self,
                parsed_record: &'record SequenceRecord<'_>,
                observer: &RunObserver,
            ) -> Result<MateRecord<'record, LeftMate>> {
                let sequence = parsed_record.raw_seq();
                let quality = parsed_record.qual().ok_or_else(|| {
                    error::constructors::missing_left_quality_error(
                        self.source.left_input_origin(),
                        self.source.input_label(),
                        observer,
                    )
                })?;

                Ok(RecordView::new(parsed_record.id(), sequence, quality)
                    .with_source(self.source.input_source())
                    .into())
            }

            pub(in crate::pipeline) fn right_record<'record>(
                &'record self,
                parsed_record: &'record SequenceRecord<'_>,
                observer: &RunObserver,
            ) -> Result<MateRecord<'record, RightMate>> {
                let sequence = parsed_record.raw_seq();
                let quality = parsed_record.qual().ok_or_else(|| {
                    error::constructors::missing_right_quality_error(
                        self.source.right_input_origin(),
                        self.source.input_label(),
                        observer,
                    )
                })?;

                Ok(RecordView::new(parsed_record.id(), sequence, quality)
                    .with_source(self.source.input_source())
                    .into())
            }

            pub(in crate::pipeline) fn missing_right(
                &self,
                parsed_record: &SequenceRecord<'_>,
                observer: &mut RunObserver,
            ) -> Result<()> {
                let record = self.left_record(parsed_record, observer)?;

                observer.record_seen(record.into_record().sequence().len());

                self.missing_right_record(record, observer)
            }

            pub(in crate::pipeline) fn missing_left(
                &self,
                parsed_record: &SequenceRecord<'_>,
                observer: &mut RunObserver,
            ) -> Result<()> {
                let record = self.right_record(parsed_record, observer)?;

                observer.record_seen(record.into_record().sequence().len());

                self.missing_left_record(record, observer)
            }

            pub(in crate::pipeline) fn missing_right_record(
                &self,
                left: MateRecord<'_, LeftMate>,
                observer: &mut RunObserver,
            ) -> Result<()> {
                let record = left.into_record();
                let source = record.source_display();
                let header = String::from_utf8_lossy(record.header()).into_owned();
                let continued = self.policy == AdmissionPolicy::Skip;

                observer.record_invalid_input(InvalidInputEvent::MissingMate {
                    source: source.clone(),
                    present_mate: MateSide::Left,
                    header: header.clone(),
                    reads_seen: observer.reads_seen,
                    pairs_seen: observer.pairs_seen,
                    continued,
                })?;

                match self.policy {
                    AdmissionPolicy::Error => Err(error::constructors::left_record_count_error(
                        self.source.left_input_origin(),
                        self.source.input_layout(),
                        source,
                        header,
                        observer,
                    )),

                    AdmissionPolicy::Skip => {
                        if observer.should_emit_invalid_input_warning() {
                            tracing::warn!(
                                source,
                                header,
                                "skipping left record without a right mate"
                            );
                        } else if observer.should_emit_invalid_input_suppressed_notice() {
                            tracing::warn!("further invalid-input warnings suppressed");
                        }

                        Ok(())
                    }
                }
            }

            pub(in crate::pipeline) fn missing_left_record(
                &self,
                right: MateRecord<'_, RightMate>,
                observer: &mut RunObserver,
            ) -> Result<()> {
                let record = right.into_record();
                let source = record.source_display();
                let header = String::from_utf8_lossy(record.header()).into_owned();
                let continued = self.policy == AdmissionPolicy::Skip;

                observer.record_invalid_input(InvalidInputEvent::MissingMate {
                    source: source.clone(),
                    present_mate: MateSide::Right,
                    header: header.clone(),
                    reads_seen: observer.reads_seen,
                    pairs_seen: observer.pairs_seen,
                    continued,
                })?;

                match self.policy {
                    AdmissionPolicy::Error => Err(error::constructors::right_record_count_error(
                        self.source.right_input_origin(),
                        self.source.input_layout(),
                        source,
                        header,
                        observer,
                    )),

                    AdmissionPolicy::Skip => {
                        if observer.should_emit_invalid_input_warning() {
                            tracing::warn!(
                                source,
                                header,
                                "skipping right record without a left mate"
                            );
                        } else if observer.should_emit_invalid_input_suppressed_notice() {
                            tracing::warn!("further invalid-input warnings suppressed");
                        }

                        Ok(())
                    }
                }
            }

            pub(super) fn buffered_left_record<'record>(
                &'record self,
                parsed_record: &SequenceRecord<'_>,
                observer: &RunObserver,
                buffer: &'record mut LeftBuffer,
            ) -> Result<MateRecord<'record, LeftMate>>
            where
                'source: 'record,
            {
                let sequence = parsed_record.raw_seq();
                let quality = parsed_record.qual().ok_or_else(|| {
                    error::constructors::missing_left_quality_error(
                        self.source.left_input_origin(),
                        self.source.input_label(),
                        observer,
                    )
                })?;

                Ok(buffer
                    .copy_from(parsed_record.id(), sequence, quality)
                    .with_source(self.source.input_source())
                    .into())
            }

            pub(in crate::pipeline) fn admit_pair<'record>(
                &self,
                left: impl Into<MateRecord<'record, LeftMate>>,
                right: impl Into<MateRecord<'record, RightMate>>,
                observer: &mut RunObserver,
            ) -> Result<Option<RecordPair<'record>>> {
                let error = match RecordPair::try_new(left.into(), right.into()) {
                    Ok(pair) => return Ok(Some(pair)),
                    Err(error) => error,
                };

                observer.invalid_pairs += 1;

                let continued = self.policy == AdmissionPolicy::Skip;
                let source = self.source.input_label();

                match error {
                    PairConstructionError::LeftRecordLength { .. }
                    | PairConstructionError::RightRecordLength { .. } => {
                        observer.invalid_reads += 1;
                    }
                    PairConstructionError::BothRecordLengths { .. } => observer.invalid_reads += 2,
                    PairConstructionError::LeftHeaderClaimsRight { .. }
                    | PairConstructionError::RightHeaderClaimsLeft { .. }
                    | PairConstructionError::BothHeadersContradictPositions { .. }
                    | PairConstructionError::IdentifierMismatch { .. } => {}
                }

                observer.record_invalid_input(InvalidInputEvent::PairConstructionFailure {
                    source: source.clone(),
                    error,
                    reads_seen: observer.reads_seen,
                    pairs_seen: observer.pairs_seen,
                    continued,
                })?;

                match self.policy {
                    AdmissionPolicy::Skip => {
                        if observer.should_emit_invalid_input_warning() {
                            tracing::warn!(
                                source,
                                pair_error = %error,
                                "skipping paired input that failed construction"
                            );
                        } else if observer.should_emit_invalid_input_suppressed_notice() {
                            tracing::warn!("further invalid-input warnings suppressed");
                        }

                        Ok(None)
                    }

                    AdmissionPolicy::Error => Err(error::constructors::pair_construction_error(
                        self.source.left_input_origin(),
                        source,
                        error,
                    )),
                }
            }
        }

        fn left_parser_failure<T>(
            source: &PairedSource,
            policy: AdmissionPolicy,
            observer: &mut RunObserver,
            error: ParseError,
        ) -> Result<T> {
            let source_label = source.input_label();

            if matches!(
                &error.kind,
                ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
            ) {
                return Err(error::constructors::left_parser_error(
                    source.left_input_origin(),
                    source_label,
                    &policy,
                    observer,
                    error,
                ));
            }

            observer.record_unparsed_seen();
            observer.terminal_paired_parser_failure(MateSide::Left, &error, policy)?;

            Err(error::constructors::left_parser_error(
                source.left_input_origin(),
                source_label,
                &policy,
                observer,
                error,
            ))
        }

        fn right_parser_failure<T>(
            source: &PairedSource,
            policy: AdmissionPolicy,
            observer: &mut RunObserver,
            error: ParseError,
        ) -> Result<T> {
            if parser_failure_has_record_slot(&error) {
                observer.record_unparsed_seen();
            }

            finish_right_parser_failure(source, policy, observer, error)
        }

        fn finish_right_parser_failure<T>(
            source: &PairedSource,
            policy: AdmissionPolicy,
            observer: &mut RunObserver,
            error: ParseError,
        ) -> Result<T> {
            let source_label = source.input_label();

            if matches!(
                &error.kind,
                ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
            ) {
                return Err(error::constructors::right_parser_error(
                    source.right_input_origin(),
                    source_label,
                    &policy,
                    observer,
                    error,
                ));
            }

            observer.terminal_paired_parser_failure(MateSide::Right, &error, policy)?;

            Err(error::constructors::right_parser_error(
                source.right_input_origin(),
                source_label,
                &policy,
                observer,
                error,
            ))
        }

        fn parser_failure_has_record_slot(error: &ParseError) -> bool {
            !matches!(
                &error.kind,
                ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
            )
        }

        impl<'a> Admission<'a> {
            pub(in crate::pipeline) fn new(
                source: &'a PairedSource,
                policy: AdmissionPolicy,
            ) -> Self {
                Self { source, policy }
            }

            pub(super) fn open(
                &self,
                reader: Box<dyn Read + Send>,
                mate: MateSide,
                observer: &RunObserver,
            ) -> Result<Box<dyn FastxReader>> {
                let source = self.source;
                let origin = match mate {
                    MateSide::Left => source.left_input_origin(),
                    MateSide::Right => source.right_input_origin(),
                };

                open_parser(reader, origin)
                    .map_err(|error| self.parser_error(mate, observer, error))
            }

            fn parser_error(
                &self,
                mate: MateSide,
                observer: &RunObserver,
                error: ParseError,
            ) -> crate::error::RunError {
                let source = self.source;
                let policy = &self.policy;

                match mate {
                    MateSide::Left => error::constructors::left_parser_error(
                        source.left_input_origin(),
                        source.input_label(),
                        policy,
                        observer,
                        error,
                    ),

                    MateSide::Right => error::constructors::right_parser_error(
                        source.right_input_origin(),
                        source.input_label(),
                        policy,
                        observer,
                        error,
                    ),
                }
            }

            fn unsupported(&self, mate: MateSide, format: Format) -> crate::error::RunError {
                let source = self.source;

                match mate {
                    MateSide::Left => error::constructors::left_unsupported_format_error(
                        source.left_input_origin(),
                        source.input_label(),
                        format,
                    ),

                    MateSide::Right => error::constructors::right_unsupported_format_error(
                        source.right_input_origin(),
                        source.input_label(),
                        format,
                    ),
                }
            }

            pub(super) fn parsed_slot<'record>(
                &self,
                slot: std::result::Result<SequenceRecord<'record>, ParseError>,
                mate: MateSide,
                observer: &mut RunObserver,
                interleaved: bool,
            ) -> Result<SequenceRecord<'record>> {
                match slot {
                    Ok(record) if record.format() == Format::Fastq => Ok(record),

                    Ok(record) => Err(self.unsupported(mate, record.format())),

                    Err(error) => {
                        if interleaved && parser_failure_has_record_slot(&error) {
                            observer.invalid_pairs += 1;
                        }

                        match mate {
                            MateSide::Left => {
                                left_parser_failure(self.source, self.policy, observer, error)
                            }

                            MateSide::Right => {
                                right_parser_failure(self.source, self.policy, observer, error)
                            }
                        }
                    }
                }
            }

            /// Both wrappers stay alive in the reader step until execution returns.
            pub(super) fn split_slots<'left, 'right>(
                &self,
                left: std::result::Result<SequenceRecord<'left>, ParseError>,
                right: std::result::Result<SequenceRecord<'right>, ParseError>,
                observer: &mut RunObserver,
            ) -> Result<(SequenceRecord<'left>, SequenceRecord<'right>)> {
                observer.pairs_seen += 1;

                let (left, right) = match (left, right) {
                    (Ok(record), Err(error)) if record.format() != Format::Fastq => {
                        if parser_failure_has_record_slot(&error) {
                            observer.invalid_pairs += 1;
                        }

                        return right_parser_failure(self.source, self.policy, observer, error);
                    }

                    slots => slots,
                };

                let left = self.classify_left(left, observer)?;
                let (left, right) = match (left, right) {
                    (MateSlot::UnequalLengths(error), Ok(record))
                        if record.format() != Format::Fastq =>
                    {
                        observer.invalid_pairs += 1;
                        observer.terminal_paired_parser_failure(
                            MateSide::Left,
                            &error,
                            self.policy,
                        )?;

                        return Err(self.parser_error(MateSide::Left, observer, error));
                    }

                    slots => slots,
                };

                let right = self.classify_right(right, &left, observer)?;

                if matches!(left, MateSlot::UnequalLengths(_))
                    || matches!(right, MateSlot::UnequalLengths(_))
                {
                    observer.invalid_pairs += 1;
                }

                let left = match left {
                    MateSlot::Fastq(record) => record,

                    MateSlot::UnequalLengths(error) => {
                        observer.terminal_paired_parser_failure(
                            MateSide::Left,
                            &error,
                            self.policy,
                        )?;

                        if let MateSlot::UnequalLengths(error) = &right {
                            observer.terminal_paired_parser_failure(
                                MateSide::Right,
                                error,
                                self.policy,
                            )?;
                        }

                        return Err(self.parser_error(MateSide::Left, observer, error));
                    }
                };

                let right = match right {
                    MateSlot::Fastq(record) => record,

                    MateSlot::UnequalLengths(error) => {
                        return finish_right_parser_failure(
                            self.source,
                            self.policy,
                            observer,
                            error,
                        );
                    }
                };

                Ok((left, right))
            }

            fn classify_left<'record>(
                &self,
                left: std::result::Result<SequenceRecord<'record>, ParseError>,
                observer: &mut RunObserver,
            ) -> Result<MateSlot<'record>> {
                match left {
                    Ok(record) if record.format() == Format::Fastq => {
                        observer.record_seen(record.raw_seq().len());

                        Ok(MateSlot::Fastq(record))
                    }

                    Ok(record) => Err(self.unsupported(MateSide::Left, record.format())),

                    Err(error) if error.kind == ParseErrorKind::UnequalLengths => {
                        observer.record_unparsed_seen();

                        Ok(MateSlot::UnequalLengths(error))
                    }

                    Err(error) => left_parser_failure(self.source, self.policy, observer, error),
                }
            }

            fn classify_right<'record>(
                &self,
                right: std::result::Result<SequenceRecord<'record>, ParseError>,
                left: &MateSlot<'_>,
                observer: &mut RunObserver,
            ) -> Result<MateSlot<'record>> {
                match right {
                    Ok(record) if record.format() == Format::Fastq => {
                        observer.record_seen(record.raw_seq().len());

                        Ok(MateSlot::Fastq(record))
                    }

                    Ok(record) => Err(self.unsupported(MateSide::Right, record.format())),

                    Err(error) if error.kind == ParseErrorKind::UnequalLengths => {
                        observer.record_unparsed_seen();

                        Ok(MateSlot::UnequalLengths(error))
                    }

                    Err(error) => {
                        let has_slot = parser_failure_has_record_slot(&error);

                        if matches!(left, MateSlot::UnequalLengths(_)) || has_slot {
                            observer.invalid_pairs += 1;
                        }

                        if has_slot {
                            observer.record_unparsed_seen();
                        }

                        if let MateSlot::UnequalLengths(error) = left {
                            observer.terminal_paired_parser_failure(
                                MateSide::Left,
                                error,
                                self.policy,
                            )?;
                        }

                        finish_right_parser_failure(self.source, self.policy, observer, error)
                    }
                }
            }
        }
    }

    mod split {
        use std::io::Read;

        use needletail::parser::FastxReader;

        use crate::{
            control::RunControl,
            error::Result,
            observer::RunObserver,
            pipeline::{
                Run,
                paired::{Step, admission::Admission},
            },
            plan::{ActiveUnit, UnitOutput},
            record::MateSide,
        };

        pub(super) struct Reader {
            left: Box<dyn FastxReader>,
            right: Box<dyn FastxReader>,
        }

        impl Reader {
            pub(super) fn open(
                left: Box<dyn Read + Send>,
                right: Box<dyn Read + Send>,
                admission: &Admission<'_>,
                control: &RunControl,
                observer: &RunObserver,
            ) -> Result<Self> {
                let left = admission.open(left, MateSide::Left, observer)?;

                control.check()?;

                let right = admission.open(right, MateSide::Right, observer)?;

                Ok(Self { left, right })
            }

            pub(super) fn step(
                &mut self,
                admission: &Admission<'_>,
                run: &mut Run<'_>,
                observer: &mut RunObserver,
                output: &mut dyn UnitOutput,
            ) -> Result<Step> {
                run.control.check()?;

                let left = self.left.next();

                if !matches!(&left, Some(Err(_))) {
                    run.control.check()?;
                }

                let right = self.right.next();

                match (left, right) {
                    (None, None) => Ok(Step::Eof),

                    (Some(left), None) => {
                        let parsed =
                            admission.parsed_slot(left, MateSide::Left, observer, false)?;
                        admission.missing_right(&parsed, observer)?;

                        Ok(Step::Continue)
                    }

                    (None, Some(right)) => {
                        let parsed =
                            admission.parsed_slot(right, MateSide::Right, observer, false)?;
                        admission.missing_left(&parsed, observer)?;

                        Ok(Step::Continue)
                    }

                    (Some(left), Some(right)) => {
                        let (left, right) = admission.split_slots(left, right, observer)?;
                        let left = admission.left_record(&left, observer)?;
                        let right = admission.right_record(&right, observer)?;

                        let Some(pair) = admission.admit_pair(left, right, observer)? else {
                            return Ok(Step::Continue);
                        };

                        run.execute(ActiveUnit::Pair(pair), observer, output)?;

                        Ok(Step::Continue)
                    }
                }
            }
        }
    }

    mod interleaved {
        use std::io::Read;

        use needletail::parser::FastxReader;

        use crate::{
            error::Result,
            observer::RunObserver,
            pipeline::{
                Run,
                paired::{Step, admission::Admission},
            },
            plan::{ActiveUnit, UnitOutput},
            record::{MateSide, RecordView},
        };

        #[derive(Default)]
        pub(super) struct LeftBuffer {
            header: Vec<u8>,
            sequence: Vec<u8>,
            quality: Vec<u8>,
        }

        impl LeftBuffer {
            pub(super) fn copy_from<'buffer>(
                &'buffer mut self,
                header: &[u8],
                sequence: &[u8],
                quality: &[u8],
            ) -> RecordView<'buffer> {
                self.header.clear();
                self.sequence.clear();
                self.quality.clear();

                self.header.extend_from_slice(header);
                self.sequence.extend_from_slice(sequence);
                self.quality.extend_from_slice(quality);

                RecordView::new(&self.header, &self.sequence, &self.quality)
            }
        }

        pub(super) struct Reader {
            parser: Box<dyn FastxReader>,
            left_buffer: LeftBuffer,
        }

        impl Reader {
            pub(super) fn open(
                input: Box<dyn Read + Send>,
                admission: &Admission<'_>,
                observer: &RunObserver,
            ) -> Result<Self> {
                let parser = admission.open(input, MateSide::Left, observer)?;

                Ok(Self {
                    parser,
                    left_buffer: LeftBuffer::default(),
                })
            }

            pub(super) fn step(
                &mut self,
                admission: &Admission<'_>,
                run: &mut Run<'_>,
                observer: &mut RunObserver,
                output: &mut dyn UnitOutput,
            ) -> Result<Step> {
                run.control.check()?;

                let Some(left) = self.parser.next() else {
                    return Ok(Step::Eof);
                };

                let parsed_left = admission.parsed_slot(left, MateSide::Left, observer, true)?;
                let left = admission.buffered_left_record(
                    &parsed_left,
                    observer,
                    &mut self.left_buffer,
                )?;

                observer.record_seen(left.into_record().sequence().len());
                run.control.check()?;

                let Some(right) = self.parser.next() else {
                    admission.missing_right_record(left, observer)?;

                    return Ok(Step::Eof);
                };

                observer.pairs_seen += 1;

                let parsed_right = admission.parsed_slot(right, MateSide::Right, observer, true)?;
                observer.record_seen(parsed_right.raw_seq().len());

                let right = admission.right_record(&parsed_right, observer)?;

                let Some(pair) = admission.admit_pair(left, right, observer)? else {
                    return Ok(Step::Continue);
                };

                run.execute(ActiveUnit::Pair(pair), observer, output)?;

                Ok(Step::Continue)
            }
        }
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
mod tests {
    use std::{
        error::Error as _,
        fs::{self, File},
        io::{self, Cursor, Read, Write as _},
        path::{Path, PathBuf},
        process::ExitCode,
    };

    use clap::Parser;
    use color_eyre::{Result, eyre::bail};
    use needletail::{
        errors::{ErrorPosition, ParseError, ParseErrorKind},
        parse_fastx_reader,
        parser::Format,
    };
    use tempfile::tempdir;

    #[cfg(feature = "server")]
    use crate::{
        output::{OutputSettings, OutputStream},
        pipeline::Run,
    };

    use crate::{
        cli::Cli,
        config::{AdmissionPolicy, ProcessingContext, ProcessingSettings},
        control::RunControl,
        ena::Accession,
        error::{
            EnaContentProblem, IndeterminateInputError, IoError, MalformedInputError, RunError,
        },
        filter::{
            MinLengthFilter,
            minimizer::{MinimizerFilter, SelectionPolicy},
        },
        observer::{InvalidInputEvent, InvalidInputReport, RunObserver},
        output::{OutputArgs, OutputEncoding, OutputFormat},
        pipeline::{
            Input, InputOrigin, PairedEndContext, PairedSource, RunConfig, SingleEndContext,
            SingleSource, build_plan, paired, record_sort_completion,
            single::{self, single_parser_failure},
        },
        plan::{
            ActiveUnit, BuildPlan, ExecutablePlan, Execute, ExecutionOutcome, Plan, ReadSetStats,
        },
        record::{MateSide, RecordPair, RecordView},
        report::RunLayout,
        sort::SortConfig,
    };

    #[test]
    fn paired_input_construction_checks_layout_without_opening_parsers() {
        let interleaved = PairedSource::LocalInterleaved {
            input: PathBuf::from("interleaved.fastq"),
        };
        let split = PairedSource::LocalSplit {
            input1: PathBuf::from("left.fastq"),
            input2: PathBuf::from("right.fastq"),
        };
        let reader = || Box::new(Cursor::new(Vec::<u8>::new()));

        assert!(paired::Input::interleaved(reader(), &interleaved).is_ok());
        assert!(paired::Input::split(reader(), reader(), &split).is_ok());

        assert!(matches!(
            paired::Input::interleaved(reader(), &split),
            Err(RunError::Internal(_))
        ));
        assert!(matches!(
            paired::Input::split(reader(), reader(), &interleaved),
            Err(RunError::Internal(_))
        ));
    }

    #[test]
    fn run_rejects_mismatched_layout_before_reading() -> Result<()> {
        let config = RunConfig::try_from(&test_cli())?;
        let control = RunControl::default();
        let source = SingleSource::Local {
            input: PathBuf::from("missing.fastq"),
        };
        let input = Input::Single(single::Input::new(
            Box::new(Cursor::new(Vec::<u8>::new())),
            &source,
        ));
        let mut observer = RunObserver::new("test".to_owned());
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());

        let result =
            config
                .run_for(RunLayout::Paired, &control)?
                .process(input, &mut observer, &mut output);

        assert!(matches!(result, Err(RunError::Internal(_))));
        assert_eq!(observer.reads_seen, 0);

        Ok(())
    }

    fn test_cli() -> Cli {
        Cli {
            #[cfg(feature = "server")]
            command: None,
            index_kmer_length: None,
            index_window_size: None,
            save_enrich_index: None,
            save_deplete_index: None,
            enrich_index: None,
            deplete_index: None,
            ena: None,
            input: None,
            paired: false,
            in1: None,
            in2: None,
            processing: ProcessingSettings::default(),
            sorting: crate::cli::SortArgs::default(),
            output_format: OutputFormat::Fastq,
            output_encoding: None,
            out: None,
            out1: None,
            out2: None,
            progress_every: 1_234,
            summary: None,
            invalid_input_report: None,
            verbose: 0,
            quiet: 0,
        }
    }

    fn execute_configured_plan(
        mut plan: ExecutablePlan,
        units: &[ActiveUnit<'_>],
    ) -> Result<(Vec<u8>, Vec<ReadSetStats>, u64)> {
        let mut observer = RunObserver::new("configuration parity".to_owned());
        plan.bind(&mut observer)?;
        let mut output = Vec::new();

        let mut sink = |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
            for record in outcome.emitted() {
                output.push(b'@');
                output.extend_from_slice(record.header());
                output.push(b'\n');
                output.extend_from_slice(record.sequence());
                output.extend_from_slice(b"\n+\n");
                output.extend_from_slice(record.quality());
                output.push(b'\n');
                observer.record_emitted(record.sequence().len());
            }

            Ok(())
        };

        for &unit in units {
            plan.execute(unit, &mut observer, &mut sink)?;
        }

        let counts = plan.finish(&mut observer, &mut sink)?;

        Ok((output, counts, observer.reads_rejected))
    }

    #[test]
    fn scientific_sorting_settings_require_resources() -> Result<()> {
        let settings: ProcessingSettings = serde_json::from_str(r#"{"dedup":true}"#)?;
        assert!(build_plan(&settings, RunLayout::Single, None, None).is_err());

        Ok(())
    }

    #[test]
    fn prepared_selection_must_match_independent_json_settings() -> Result<()> {
        let index = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/deacon-0.19.1/exact-k7-w3.idx");
        let selection =
            MinimizerFilter::load(Some(&index), 1, None, 2, SelectionPolicy::DepletionVeto)?;

        for json in [
            "{}",
            r#"{"enrich_min_hits":2}"#,
            r#"{"deplete_min_hits":1}"#,
            r#"{"enrich_min_hits":1,"selection_policy":"enrichment-rescue"}"#,
            r#"{"enrich_min_hits":1,"passthrough":true}"#,
        ] {
            let settings: ProcessingSettings = serde_json::from_str(json)?;
            assert!(
                build_plan(&settings, RunLayout::Single, selection.as_ref(), None).is_err(),
                "{json}"
            );
        }

        let settings: ProcessingSettings =
            serde_json::from_str(r#"{"enrich_min_hits":1,"min_length":0}"#)?;
        assert!(build_plan(&settings, RunLayout::Single, None, None).is_err());

        let plan = build_plan(&settings, RunLayout::Single, selection.as_ref(), None)?;
        let units = [
            ActiveUnit::Single(RecordView::new(b"hit", b"AAAAAAAAA", b"IIIIIIIII")),
            ActiveUnit::Single(RecordView::new(b"miss", b"CCCCCCCCC", b"IIIIIIIII")),
        ];
        let actual = execute_configured_plan(plan, &units)?;

        assert_eq!(actual.0, b"@hit\nAAAAAAAAA\n+\nIIIIIIIII\n");
        assert_eq!(actual.2, 1);

        let defaults = MinimizerFilter::builder()
            .enrich_index(index.as_path())
            .build(&[])?;
        assert!(
            build_plan(
                &ProcessingSettings::default(),
                RunLayout::Single,
                defaults.as_ref(),
                None
            )
            .is_ok()
        );

        Ok(())
    }

    #[test]
    fn prepared_selection_must_match_two_index_policy() -> Result<()> {
        let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/deacon-0.19.1");
        let selection = MinimizerFilter::load(
            Some(&fixtures.join("exact-k7-w3.idx")),
            2,
            Some(&fixtures.join("exact-k33-w3.idx")),
            2,
            SelectionPolicy::EnrichmentRescue,
        )?;

        for json in ["{}", r#"{"selection_policy":"depletion-veto"}"#] {
            let settings: ProcessingSettings = serde_json::from_str(json)?;
            assert!(
                build_plan(&settings, RunLayout::Single, selection.as_ref(), None).is_err(),
                "{json}"
            );
        }

        let settings: ProcessingSettings =
            serde_json::from_str(r#"{"selection_policy":"enrichment-rescue"}"#)?;
        assert!(build_plan(&settings, RunLayout::Single, selection.as_ref(), None).is_ok());

        Ok(())
    }

    #[test]
    fn cli_and_json_build_equivalent_single_read_plans() -> Result<()> {
        let units = [
            ActiveUnit::Single(RecordView::new(b"trimmed", b"ACGT", b"II!!")),
            ActiveUnit::Single(RecordView::new(b"good", b"TGCA", b"IIII")),
            ActiveUnit::Single(RecordView::new(b"good", b"TGCA", b"IIII")),
        ];
        let cases: &[(&[&str], &str, &[u8])] = &[
            (&[], "{}", b""),
            (
                &["--passthrough"],
                r#"{"passthrough":true}"#,
                b"@trimmed\nACGT\n+\nII!!\n@good\nTGCA\n+\nIIII\n@good\nTGCA\n+\nIIII\n",
            ),
            (
                &["--min-length", "3"],
                r#"{"min_length":3}"#,
                b"@good\nTGCA\n+\nIIII\n@good\nTGCA\n+\nIIII\n",
            ),
            (
                &["--min-length", "3", "--bin-qualities"],
                r#"{"min_length":3,"bin_qualities":5}"#,
                b"@good\nTGCA\n+\nEEEE\n@good\nTGCA\n+\nEEEE\n",
            ),
            (
                &["--min-length", "3", "--sort"],
                r#"{"min_length":3,"sort":true}"#,
                b"@good\nTGCA\n+\nIIII\n@good\nTGCA\n+\nIIII\n",
            ),
            (
                &["--min-length", "3", "--dedup"],
                r#"{"min_length":3,"dedup":true}"#,
                b"@good\nTGCA\n+\nIIII\n",
            ),
        ];
        let resources = SortConfig {
            paired: false,
            memory_budget: 1_048_576,
            temp_dir: None,
            dedup: false,
        };

        for &(flags, json, expected) in cases {
            let cli = Cli::try_parse_from(
                ["nuclease", "--in", "unused.fastq"]
                    .into_iter()
                    .chain(flags.iter().copied()),
            )?;
            let config = RunConfig::try_from(&cli)?;
            let settings: ProcessingSettings = serde_json::from_str(json)?;
            settings.validate(ProcessingContext::default())?;

            let cli_plan = build_plan(
                &config.processing,
                RunLayout::Single,
                config.selection.as_ref(),
                config.sorting.as_ref(),
            )?;
            let json_plan = build_plan(&settings, RunLayout::Single, None, Some(&resources))?;
            let actual = execute_configured_plan(json_plan, &units)?;

            assert_eq!(actual, execute_configured_plan(cli_plan, &units)?, "{json}");
            assert_eq!(actual.0, expected, "{json}");
        }

        Ok(())
    }

    #[test]
    fn cli_and_json_build_equivalent_pair_merge_and_dedup_plans() -> Result<()> {
        let cli = Cli::try_parse_from([
            "nuclease",
            "--in",
            "unused.fastq",
            "--paired",
            "--merge-pairs",
            "--merge-min-overlap",
            "4",
            "--min-length",
            "1",
            "--dedup",
        ])?;
        let config = RunConfig::try_from(&cli)?;
        let settings: ProcessingSettings = serde_json::from_str(
            r#"{"merge_pairs":true,"merge_min_overlap":4,"min_length":1,"dedup":true}"#,
        )?;
        settings.validate(ProcessingContext::default())?;

        let pair = ActiveUnit::Pair(RecordPair::from_preserved_mates(
            RecordView::new(
                b"pair/1",
                b"ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC",
                b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
            ),
            RecordView::new(
                b"pair/2",
                b"GATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT",
                b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
            ),
        ));

        let cli_plan = build_plan(
            &config.processing,
            RunLayout::Paired,
            config.selection.as_ref(),
            config.sorting.as_ref(),
        )?;
        let json_plan = build_plan(&settings, RunLayout::Paired, None, config.sorting.as_ref())?;
        let actual = execute_configured_plan(json_plan, &[pair, pair])?;

        assert_eq!(actual, execute_configured_plan(cli_plan, &[pair, pair])?);
        assert_eq!(
            actual.1,
            [ReadSetStats {
                ingested: 2,
                ingested_reads: 2,
                emitted: 1,
                emitted_reads: 1,
            }]
        );

        let mut parser = parse_fastx_reader(Cursor::new(actual.0))?;
        assert_eq!(
            parser.next().expect("merged record")?.raw_seq(),
            b"ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC"
        );
        assert!(parser.next().is_none());

        Ok(())
    }

    #[test]
    fn cli_and_json_share_prepared_selection_resources() -> Result<()> {
        let index = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/deacon-0.19.1/exact-k7-w3.idx");
        let cli = Cli::try_parse_from([
            "nuclease",
            "--in",
            "unused.fastq",
            "--enrich-index",
            index.to_str().expect("fixture path is UTF-8"),
            "--enrich-min-hits",
            "1",
            "--min-length",
            "0",
        ])?;
        let config = RunConfig::try_from(&cli)?;
        let settings: ProcessingSettings =
            serde_json::from_str(r#"{"enrich_min_hits":1,"min_length":0}"#)?;
        settings.validate(ProcessingContext {
            enrichment: true,
            ..ProcessingContext::default()
        })?;

        let units = [
            ActiveUnit::Single(RecordView::new(b"hit", b"AAAAAAAAA", b"IIIIIIIII")),
            ActiveUnit::Single(RecordView::new(b"miss", b"CCCCCCCCC", b"IIIIIIIII")),
        ];
        let cli_plan = build_plan(
            &config.processing,
            RunLayout::Single,
            config.selection.as_ref(),
            None,
        )?;
        let json_plan = build_plan(
            &settings,
            RunLayout::Single,
            config.selection.as_ref(),
            None,
        )?;
        let actual = execute_configured_plan(json_plan, &units)?;

        assert_eq!(actual, execute_configured_plan(cli_plan, &units)?);
        assert_eq!(actual.0, b"@hit\nAAAAAAAAA\n+\nIIIIIIIII\n");
        assert_eq!(actual.2, 1);

        Ok(())
    }

    #[test]
    fn single_end_passthrough_preserves_fastq_bytes() -> Result<()> {
        let temp = tempdir()?;
        let input = temp.path().join("reads.fastq");
        let expected = b"@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nJJJJ\n";
        write_fixture(&input, expected)?;

        let reader = File::open(&input)?;
        let path = temp.path().join("output.fastq");
        let mut output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(path.clone()),
            None,
            None,
        )
        .resolve_single()?;
        let mut parser = parse_fastx_reader(reader)?;
        while let Some(parsed_record) = parser.next() {
            let parsed_record = parsed_record?;
            let record = RecordView::new(
                parsed_record.id(),
                parsed_record.raw_seq(),
                parsed_record
                    .qual()
                    .expect("FASTQ parser must provide quality scores"),
            );
            output.write_record(record)?;
        }

        output.finish()?;
        assert_eq!(std::fs::read(path)?, expected);
        Ok(())
    }

    #[test]
    fn single_end_passthrough_preserves_rich_header_content() -> Result<()> {
        let temp = tempdir()?;
        let input = temp.path().join("reads.fastq");
        let expected = concat!(
            "@read1 sample=alpha lane=3 umi:ACGT-TGCA extra text\n",
            "ACGTN\n",
            "+\n",
            "IIIII\n",
            "@instrument:1:FCID:2:2104:15343:197393 1:N:0:NTTGTA\n",
            "TGCA\n",
            "+\n",
            "!~AB\n"
        )
        .as_bytes();
        write_fixture(&input, expected)?;

        let reader = File::open(&input)?;
        let path = temp.path().join("output.fastq");
        let mut output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(path.clone()),
            None,
            None,
        )
        .resolve_single()?;
        let mut parser = parse_fastx_reader(reader)?;
        while let Some(parsed_record) = parser.next() {
            let parsed_record = parsed_record?;
            let record = RecordView::new(
                parsed_record.id(),
                parsed_record.raw_seq(),
                parsed_record
                    .qual()
                    .expect("FASTQ parser must provide quality scores"),
            );
            output.write_record(record)?;
        }

        output.finish()?;
        assert_eq!(std::fs::read(path)?, expected);
        Ok(())
    }

    #[test]
    fn single_end_passthrough_can_emit_fasta() -> Result<()> {
        let temp = tempdir()?;
        let input = temp.path().join("reads.fastq");
        write_fixture(
            &input,
            b"@read1 sample=alpha\nACGT\n+\nIIII\n@read2 sample=beta\nTGCA\n+\nJJJJ\n",
        )?;

        let reader = File::open(&input)?;
        let path = temp.path().join("output.fasta");
        let mut output = OutputArgs::new(
            OutputFormat::Fasta,
            Some(OutputEncoding::Plain),
            Some(path.clone()),
            None,
            None,
        )
        .resolve_single()?;
        let mut parser = parse_fastx_reader(reader)?;
        while let Some(parsed_record) = parser.next() {
            let parsed_record = parsed_record?;
            let record = RecordView::new(
                parsed_record.id(),
                parsed_record.raw_seq(),
                parsed_record
                    .qual()
                    .expect("FASTQ parser must provide quality scores"),
            );
            output.write_record(record)?;
        }

        output.finish()?;
        assert_eq!(
            std::fs::read(path)?,
            b">read1 sample=alpha\nACGT\n>read2 sample=beta\nTGCA\n"
        );
        Ok(())
    }

    #[test]
    fn paired_passthrough_emits_interleaved_fastq() -> Result<()> {
        let r1 = Cursor::new(b"@r1/1\nAAAA\n+\nIIII\n@r2/1\nCCCC\n+\nJJJJ\n".as_slice());
        let r2 = Cursor::new(b"@r1/2\nTTTT\n+\nKKKK\n@r2/2\nGGGG\n+\nLLLL\n".as_slice());
        let temp = tempdir()?;
        let path = temp.path().join("interleaved.fastq");
        let mut output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(path.clone()),
            None,
            None,
        )
        .resolve_paired()?;
        let mut parser_r1 = parse_fastx_reader(r1)?;
        let mut parser_r2 = parse_fastx_reader(r2)?;
        loop {
            match (parser_r1.next(), parser_r2.next()) {
                (Some(parsed_r1), Some(parsed_r2)) => {
                    let parsed_r1 = parsed_r1?;
                    let parsed_r2 = parsed_r2?;
                    output.write_pair(
                        RecordView::new(
                            parsed_r1.id(),
                            parsed_r1.raw_seq(),
                            parsed_r1
                                .qual()
                                .expect("FASTQ parser must provide quality scores"),
                        ),
                        RecordView::new(
                            parsed_r2.id(),
                            parsed_r2.raw_seq(),
                            parsed_r2
                                .qual()
                                .expect("FASTQ parser must provide quality scores"),
                        ),
                    )?;
                }
                (None, None) => break,
                _ => {
                    bail!("paired FASTQ inputs have different record counts");
                }
            }
        }

        output.finish()?;
        assert_eq!(
            std::fs::read(path)?,
            b"@r1/1\nAAAA\n+\nIIII\n@r1/2\nTTTT\n+\nKKKK\n@r2/1\nCCCC\n+\nJJJJ\n@r2/2\nGGGG\n+\nLLLL\n"
        );
        Ok(())
    }

    #[test]
    fn paired_passthrough_fails_when_record_counts_differ() -> Result<()> {
        let temp = tempdir()?;
        let out = temp.path().join("interleaved.fastq");
        let r1 = Cursor::new(b"@r1/1\nAAAA\n+\nIIII\n@r2/1\nCCCC\n+\nJJJJ\n".as_slice());
        let r2 = Cursor::new(b"@r1/2\nTTTT\n+\nKKKK\n".as_slice());

        let output_args = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(out),
            None,
            None,
        );
        let output = output_args.resolve_paired()?;
        let cli = test_cli();
        let ui = cli.ui_policy();
        let config = RunConfig::try_from(&cli)?;
        let error = PairedEndContext {
            source: PairedSource::LocalSplit {
                input1: "reads_1.fastq.gz".into(),
                input2: "reads_2.fastq.gz".into(),
            },
            readers: super::PairedReaders::Split {
                left: Box::new(r1),
                right: Box::new(r2),
            },
            output,
        }
        .run(&config, &ui)
        .expect_err("mismatched paired inputs should fail");

        let RunError::MalformedInput(error) = error else {
            panic!("local count mismatch should be malformed input");
        };
        assert!(matches!(
            *error,
            MalformedInputError::PairedRecordCount {
                complete_pairs_seen: 1,
                reads_seen: 3,
                ..
            }
        ));
        Ok(())
    }

    #[test]
    fn missing_local_input_retains_not_found_source() -> Result<()> {
        let temp = tempdir()?;
        let missing = temp.path().join("missing.fastq");
        let output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            None,
            None,
            None,
        );
        let Err(error) = PairedEndContext::open_local_interleaved(missing, output) else {
            panic!("missing local input should fail before output opens");
        };
        assert!(
            error.source().is_some(),
            "typed root should preserve the filesystem source"
        );

        let RunError::UnavailableInput(crate::error::UnavailableInputError::OpenLocalFastq {
            source,
            ..
        }) = error
        else {
            panic!("missing path should retain its typed unavailable-input cause");
        };
        assert_eq!(source.kind(), io::ErrorKind::NotFound);
        Ok(())
    }

    #[test]
    fn parser_errors_are_classified_by_origin_and_typed_kind() -> Result<()> {
        let accession = Accession::new("SRR35939766")?;
        let mut observer = RunObserver::new(format!("ena:{accession}"));
        observer.reads_seen = 7;
        observer.pairs_seen = 3;

        let parser_errors = [
            ParseError::from(io::Error::other("remote read failed")),
            ParseError::new_unknown_format(b'!'),
            ParseError::new_invalid_start(b'!', ErrorPosition::default(), Format::Fastq),
            ParseError::new_invalid_separator(b'!', ErrorPosition::default()),
            ParseError::new_unequal_length(4, 1, ErrorPosition::default()),
            ParseError::new_unexpected_end(ErrorPosition::default(), Format::Fastq),
            ParseError::new_empty_file(),
        ];

        for source in parser_errors.iter().cloned() {
            let expected_kind = source.kind.clone();
            let error = crate::error::constructors::single_parser_error(
                InputOrigin::Ena(&accession),
                format!("ena:{accession}"),
                &AdmissionPolicy::Error,
                &observer,
                source,
            );
            let RunError::IndeterminateInput(IndeterminateInputError::Parser {
                accession: observed_accession,
                mate,
                reads_seen,
                pairs_seen,
                source,
            }) = error
            else {
                panic!("all ENA parser errors should remain indeterminate");
            };
            assert_eq!(observed_accession, accession);
            assert_eq!(mate, None);
            assert_eq!(reads_seen, 7);
            assert_eq!(pairs_seen, 3);
            assert_eq!(source.kind, expected_kind);
        }

        let local_path = Path::new("reads.fastq");
        let error = crate::error::constructors::single_parser_error(
            InputOrigin::Local(local_path),
            "local:reads.fastq".to_owned(),
            &AdmissionPolicy::Error,
            &observer,
            ParseError::from(io::Error::other("local read failed")),
        );
        let RunError::Io(IoError::LocalFastqRead { source, .. }) = error else {
            panic!("local parser I/O should retain the I/O category");
        };
        assert_eq!(source.kind, ParseErrorKind::Io);

        for source in parser_errors.into_iter().filter(|source| {
            !matches!(
                &source.kind,
                ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
            )
        }) {
            let expected_kind = source.kind.clone();
            let error = crate::error::constructors::single_parser_error(
                InputOrigin::Local(local_path),
                "local:reads.fastq".to_owned(),
                &AdmissionPolicy::Error,
                &observer,
                source,
            );
            assert!(
                error.source().is_some(),
                "typed root should preserve the parser source"
            );
            let RunError::MalformedInput(error) = error else {
                panic!("local structural parser error should be malformed input");
            };
            assert!(matches!(
                *error,
                MalformedInputError::LocalParser { source, .. }
                    if source.kind == expected_kind
            ));
        }

        Ok(())
    }

    #[test]
    fn local_parser_source_classification_preserves_typed_source() {
        let mut observer = RunObserver::new("local:reads.fastq".to_owned());
        observer.reads_seen = 7;
        observer.pairs_seen = 3;
        let local_path = Path::new("reads.fastq");

        for source in [
            ParseError::new_unknown_format(b'!'),
            ParseError::new_empty_file(),
        ] {
            let expected_kind = source.kind.clone();
            let error = crate::error::constructors::single_parser_error(
                InputOrigin::Local(local_path),
                "local:reads.fastq".to_owned(),
                &AdmissionPolicy::Error,
                &observer,
                source,
            );
            assert!(
                error.source().is_some(),
                "source-classification failures should retain the parser source"
            );
            assert!(matches!(
                error,
                RunError::MalformedInput(error)
                    if matches!(
                        &*error,
                        MalformedInputError::UnreadableFastq { source, .. }
                            if source.kind == expected_kind
                    )
            ));
        }
    }

    #[test]
    fn record_count_errors_preserve_origin_and_local_layout() -> Result<()> {
        let mut observer = RunObserver::new("test".to_owned());
        observer.reads_seen = 3;
        observer.pairs_seen = 1;
        let accession = Accession::new("SRR35939766")?;
        let ena_source = PairedSource::Ena { accession };
        let interleaved_source = PairedSource::LocalInterleaved {
            input: "reads.fastq".into(),
        };
        let split_source = PairedSource::LocalSplit {
            input1: "reads_1.fastq".into(),
            input2: "reads_2.fastq".into(),
        };

        assert!(matches!(
            crate::error::constructors::left_record_count_error(
                ena_source.left_input_origin(),
                ena_source.input_layout(),
                ena_source.input_label(),
                "read2/1".to_owned(),
                &observer,
            ),
            RunError::IndeterminateInput(IndeterminateInputError::Content {
                problem: EnaContentProblem::RecordCount {
                    complete_pairs_seen: 1,
                    present_mate: MateSide::Left,
                    ref header,
                },
                ..
            }) if header == "read2/1"
        ));
        assert!(matches!(
            crate::error::constructors::left_record_count_error(
                interleaved_source.left_input_origin(),
                interleaved_source.input_layout(),
                interleaved_source.input_label(),
                "read2/1".to_owned(),
                &observer,
            ),
            RunError::MalformedInput(error)
                if matches!(*error, MalformedInputError::InterleavedRecordCount { .. })
        ));
        assert!(matches!(
            crate::error::constructors::right_record_count_error(
                split_source.right_input_origin(),
                split_source.input_layout(),
                split_source.input_label(),
                "read2/2".to_owned(),
                &observer,
            ),
            RunError::MalformedInput(error)
                if matches!(*error, MalformedInputError::PairedRecordCount { .. })
        ));
        Ok(())
    }

    #[test]
    fn missing_quality_errors_preserve_input_origin() -> Result<()> {
        let mut observer = RunObserver::new("test".to_owned());
        observer.reads_seen = 7;
        observer.pairs_seen = 3;
        let accession = Accession::new("SRR35939766")?;
        let ena_source = SingleSource::Ena { accession };
        let local_source = SingleSource::Local {
            input: "reads.fastq".into(),
        };

        assert!(matches!(
            crate::error::constructors::missing_single_quality_error(
                ena_source.input_origin(),
                ena_source.input_label(),
                &observer,
            ),
            RunError::IndeterminateInput(IndeterminateInputError::Content {
                problem: EnaContentProblem::MissingQuality { mate: "single", .. },
                ..
            })
        ));
        assert!(matches!(
            crate::error::constructors::missing_single_quality_error(
                local_source.input_origin(),
                local_source.input_label(),
                &observer,
            ),
            RunError::MalformedInput(error)
                if matches!(*error, MalformedInputError::MissingQuality { .. })
        ));
        Ok(())
    }

    #[test]
    fn record_length_errors_preserve_input_origin() -> Result<()> {
        let local_source = SingleSource::Local {
            input: PathBuf::from("reads.fastq"),
        };
        let local_admission = single::Admission::new(&local_source, AdmissionPolicy::Error);
        let local_record =
            RecordView::new(b"read1", b"ACGT", b"I").with_source(local_source.input_source());
        let mut local_observer = RunObserver::new(local_source.input_label());
        local_observer.record_seen(local_record.sequence().len());

        let Err(local_error) = local_admission.admit_record(local_record, &mut local_observer)
        else {
            panic!("local length mismatch should fail admission");
        };
        assert!(matches!(
            local_error,
            RunError::MalformedInput(error)
                if matches!(*error, MalformedInputError::RecordLength { .. })
        ));
        assert_eq!(local_observer.invalid_reads, 1);
        assert_eq!(
            local_observer
                .invalid_input_event_counts()
                .get("sequence_quality_length_mismatch"),
            Some(&1)
        );

        let ena_source = SingleSource::Ena {
            accession: Accession::new("SRR35939766")?,
        };
        let ena_admission = single::Admission::new(&ena_source, AdmissionPolicy::Error);
        let ena_record =
            RecordView::new(b"read1", b"ACGT", b"I").with_source(ena_source.input_source());
        let mut ena_observer = RunObserver::new(ena_source.input_label());
        ena_observer.record_seen(ena_record.sequence().len());

        let Err(ena_error) = ena_admission.admit_record(ena_record, &mut ena_observer) else {
            panic!("ENA length mismatch should fail admission");
        };
        assert!(matches!(
            ena_error,
            RunError::IndeterminateInput(IndeterminateInputError::Content {
                problem: EnaContentProblem::RecordLength { .. },
                ..
            })
        ));
        assert_eq!(ena_observer.invalid_reads, 1);
        Ok(())
    }

    #[test]
    fn pair_identifier_errors_preserve_input_origin() -> Result<()> {
        let local_source = PairedSource::LocalInterleaved {
            input: PathBuf::from("reads.fastq"),
        };
        let local_admission = paired::Admission::new(&local_source, AdmissionPolicy::Error);
        let local_left =
            RecordView::new(b"read1/1", b"A", b"I").with_source(local_source.input_source());
        let local_right =
            RecordView::new(b"read2/2", b"T", b"I").with_source(local_source.input_source());
        let mut local_observer = RunObserver::new(local_source.input_label());
        local_observer.record_seen(1);
        local_observer.record_seen(1);

        let Err(local_error) =
            local_admission.admit_pair(local_left, local_right, &mut local_observer)
        else {
            panic!("local mate mismatch should fail admission");
        };
        assert!(matches!(
            local_error,
            RunError::MalformedInput(error)
                if matches!(*error, MalformedInputError::PairConstruction { .. })
        ));
        assert_eq!(local_observer.invalid_pairs, 1);

        let ena_source = PairedSource::Ena {
            accession: Accession::new("SRR35939766")?,
        };
        let ena_admission = paired::Admission::new(&ena_source, AdmissionPolicy::Error);
        let ena_left =
            RecordView::new(b"read1/1", b"A", b"I").with_source(ena_source.input_source());
        let ena_right =
            RecordView::new(b"read2/2", b"T", b"I").with_source(ena_source.input_source());
        let mut ena_observer = RunObserver::new(ena_source.input_label());
        ena_observer.record_seen(1);
        ena_observer.record_seen(1);

        let Err(ena_error) = ena_admission.admit_pair(ena_left, ena_right, &mut ena_observer)
        else {
            panic!("ENA mate mismatch should fail admission");
        };
        assert!(matches!(
            ena_error,
            RunError::IndeterminateInput(IndeterminateInputError::Content {
                problem: EnaContentProblem::PairConstruction { .. },
                ..
            })
        ));
        assert_eq!(ena_observer.invalid_pairs, 1);
        Ok(())
    }

    #[test]
    fn parser_io_failure_is_not_an_invalid_input_event() -> Result<()> {
        let temp = tempdir()?;
        let report_path = temp.path().join("invalid-input.jsonl");
        let source = SingleSource::Local {
            input: PathBuf::from("reads.fastq"),
        };
        let mut observer = RunObserver::new(source.input_label());
        observer.set_invalid_input_report(InvalidInputReport::create(&report_path)?);

        let error = single_parser_failure::<()>(
            &source,
            AdmissionPolicy::Skip,
            &mut observer,
            ParseError::from(io::Error::other("synthetic read failure")),
        )
        .expect_err("I/O failure should remain fatal");

        assert!(
            matches!(error, RunError::Io(IoError::LocalFastqRead { .. })),
            "I/O parser failure should be classified as local read I/O"
        );
        assert_eq!(observer.invalid_reads, 0);
        assert!(observer.invalid_input_event_counts().is_empty());
        assert_eq!(std::fs::read_to_string(report_path)?, "");
        Ok(())
    }

    #[test]
    fn parser_source_classification_failures_are_not_invalid_input_events() -> Result<()> {
        let temp = tempdir()?;
        let report_path = temp.path().join("invalid-input.jsonl");
        let source = SingleSource::Local {
            input: PathBuf::from("reads.fastq"),
        };
        let mut observer = RunObserver::new(source.input_label());
        observer.set_invalid_input_report(InvalidInputReport::create(&report_path)?);

        for parse_error in [
            ParseError::new_unknown_format(b'!'),
            ParseError::new_empty_file(),
        ] {
            let error = single_parser_failure::<()>(
                &source,
                AdmissionPolicy::Skip,
                &mut observer,
                parse_error,
            )
            .expect_err("source classification failure should remain fatal");
            assert!(
                error
                    .to_string()
                    .contains("input source did not provide a readable FASTQ stream")
            );
        }

        assert_eq!(observer.invalid_reads, 0);
        assert!(observer.invalid_input_event_counts().is_empty());
        assert_eq!(std::fs::read_to_string(report_path)?, "");
        Ok(())
    }

    #[test]
    fn malformed_pair_handling_is_atomic_for_each_invalid_mate() -> Result<()> {
        for (invalid_mate, left_quality, right_quality) in [
            ("left", b"I".as_slice(), b"KKKK".as_slice()),
            ("right", b"IIII".as_slice(), b"K".as_slice()),
        ] {
            for policy in [AdmissionPolicy::Error, AdmissionPolicy::Skip] {
                let source = PairedSource::LocalSplit {
                    input1: PathBuf::from("reads_1.fastq"),
                    input2: PathBuf::from("reads_2.fastq"),
                };
                let admission = paired::Admission::new(&source, policy);
                let left = RecordView::new(b"read1/1", b"AAAA", left_quality)
                    .with_source(source.input_source());
                let right = RecordView::new(b"read1/2", b"TTTT", right_quality)
                    .with_source(source.input_source());
                let mut observer = RunObserver::new(source.input_label());
                observer.pairs_seen = 1;
                observer.record_seen(left.sequence().len());
                observer.record_seen(right.sequence().len());

                let result = admission.admit_pair(left, right, &mut observer);
                match policy {
                    AdmissionPolicy::Error => {
                        assert!(
                            result.is_err(),
                            "Error should halt on an invalid {invalid_mate} mate"
                        );
                    }
                    AdmissionPolicy::Skip => {
                        assert!(
                            result?.is_none(),
                            "Skip should discard the pair when its {invalid_mate} mate is invalid"
                        );
                    }
                }

                assert_eq!(observer.pairs_seen, 1);
                assert_eq!(observer.invalid_pairs, 1);
                assert_eq!(observer.invalid_reads, 1);
                let expected_code = "sequence_quality_length_mismatch";
                assert_eq!(
                    observer.invalid_input_event_counts().get(expected_code),
                    Some(&1)
                );
                let [
                    InvalidInputEvent::PairConstructionFailure {
                        error, continued, ..
                    },
                ] = observer.invalid_input_samples()
                else {
                    panic!("exactly one length-mismatch event should identify the invalid mate");
                };
                assert_eq!(error.code(), expected_code);
                assert_eq!(*continued, policy == AdmissionPolicy::Skip);
            }
        }
        Ok(())
    }

    #[test]
    fn malformed_pair_classification_does_not_depend_on_policy() -> Result<()> {
        for policy in [AdmissionPolicy::Error, AdmissionPolicy::Skip] {
            let source = PairedSource::LocalSplit {
                input1: PathBuf::from("reads_1.fastq"),
                input2: PathBuf::from("reads_2.fastq"),
            };
            let admission = paired::Admission::new(&source, policy);
            let left =
                RecordView::new(b"read1/1", b"AAAA", b"I").with_source(source.input_source());
            let right =
                RecordView::new(b"read1/2", b"TTTT", b"K").with_source(source.input_source());
            let mut observer = RunObserver::new(source.input_label());
            observer.pairs_seen = 1;
            observer.record_seen(left.sequence().len());
            observer.record_seen(right.sequence().len());

            let result = admission.admit_pair(left, right, &mut observer);
            match policy {
                AdmissionPolicy::Error => {
                    assert!(
                        result.is_err(),
                        "Error policy should halt on the malformed pair"
                    );
                }
                AdmissionPolicy::Skip => {
                    assert!(result?.is_none(), "Skip should discard the malformed pair");
                }
            }

            assert_eq!(observer.pairs_seen, 1);
            assert_eq!(observer.invalid_pairs, 1);
            assert_eq!(observer.invalid_reads, 2);
            assert_eq!(
                observer
                    .invalid_input_event_counts()
                    .get("sequence_quality_length_mismatch"),
                Some(&1)
            );
        }
        Ok(())
    }

    #[test]
    fn mixed_duplicate_completion_uses_actual_read_counts() -> Result<()> {
        let mut cli = test_cli();
        cli.processing.dedup = true;
        let config = RunConfig::try_from(&cli)?;
        let mut observer = RunObserver::new("mixed".to_owned());
        record_sort_completion(
            config.sorting.is_some(),
            config.processing.dedup,
            &[ReadSetStats {
                ingested: 5,
                ingested_reads: 7,
                emitted: 2,
                emitted_reads: 3,
            }],
            true,
            &mut observer,
        )?;
        assert_eq!(observer.reads_rejected, 4);
        assert_eq!(observer.pairs_rejected, 3);
        assert_eq!(observer.rejection_counts["duplicate"], 4);
        Ok(())
    }

    #[test]
    fn dedup_boundary_counts_exclude_downstream_single_read_rejections() -> Result<()> {
        let mut cli = test_cli();
        cli.processing.dedup = true;
        let config = RunConfig::try_from(&cli)?;
        let mut plan = Plan::new()
            .min_length(1)
            .read_set_transform(SortConfig {
                paired: false,
                dedup: true,
                memory_budget: 1_048_576,
                temp_dir: None,
            })
            .min_length(3)
            .build()?;
        let mut observer = RunObserver::new("boundary test".to_owned());
        plan.bind(&mut observer)?;
        let mut emitted = Vec::new();
        let mut terminal = |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
            for record in outcome.emitted() {
                observer.record_emitted(record.sequence().len());
                emitted.push(record.sequence().to_vec());
            }
            Ok(())
        };
        for sequence in [b"AAA".as_slice(), b"AAA", b"CCC", b"G"] {
            observer.record_seen(sequence.len());
            let quality = vec![b'I'; sequence.len()];
            plan.execute(
                ActiveUnit::Single(RecordView::new(b"read", sequence, &quality)),
                &mut observer,
                &mut terminal,
            )?;
        }
        let counts = plan.finish(&mut observer, &mut terminal)?;
        assert_eq!(
            counts,
            [ReadSetStats {
                ingested: 4,
                ingested_reads: 4,
                emitted: 3,
                emitted_reads: 3,
            }]
        );
        assert_eq!(emitted, [b"AAA".to_vec(), b"CCC".to_vec()]);
        assert_eq!(observer.reads_rejected, 1);
        record_sort_completion(
            config.sorting.is_some(),
            config.processing.dedup,
            &counts,
            false,
            &mut observer,
        )?;
        assert_eq!(observer.reads_seen, 4);
        assert_eq!(observer.reads_emitted, 2);
        assert_eq!(observer.reads_rejected, 2);
        assert_eq!(observer.rejection_counts["too_short"], 1);
        assert_eq!(observer.rejection_counts["duplicate"], 1);
        Ok(())
    }

    #[test]
    fn dedup_boundary_counts_exclude_downstream_pair_rejections() -> Result<()> {
        let temp = tempdir()?;
        let output_path = temp.path().join("pairs.fastq");
        let mut output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(output_path.clone()),
            None,
            None,
        )
        .resolve_paired()?;
        let mut cli = test_cli();
        cli.processing.dedup = true;
        let config = RunConfig::try_from(&cli)?;
        let mut plan = Plan::new()
            .min_length(1)
            .read_set_transform(SortConfig {
                paired: true,
                dedup: true,
                memory_budget: 1_048_576,
                temp_dir: None,
            })
            .min_length(3)
            .build()?;
        let mut observer = RunObserver::new("pair boundary test".to_owned());
        plan.bind(&mut observer)?;
        for (left, right) in [("AAA", "CCC"), ("AAA", "CCC"), ("CCC", "GGG"), ("A", "C")] {
            let quality = vec![b'I'; left.len()];
            let pair = RecordPair::from_preserved_mates(
                RecordView::new(b"read/1", left.as_bytes(), &quality),
                RecordView::new(b"read/2", right.as_bytes(), &quality),
            );
            observer.pairs_seen += 1;
            observer.record_seen(left.len());
            observer.record_seen(right.len());
            plan.execute(ActiveUnit::Pair(pair), &mut observer, &mut output)?;
        }
        let counts = plan.finish(&mut observer, &mut output)?;
        assert_eq!(
            counts,
            [ReadSetStats {
                ingested: 4,
                ingested_reads: 8,
                emitted: 3,
                emitted_reads: 6,
            }]
        );
        assert_eq!(observer.pairs_rejected, 1);
        record_sort_completion(
            config.sorting.is_some(),
            config.processing.dedup,
            &counts,
            true,
            &mut observer,
        )?;
        assert_eq!(observer.reads_seen, 8);
        assert_eq!(observer.reads_emitted, 4);
        assert_eq!(observer.reads_rejected, 4);
        assert_eq!(observer.reads_suppressed, 0);
        assert_eq!(observer.pairs_emitted, 2);
        assert_eq!(observer.pairs_rejected, 2);
        assert_eq!(observer.rejection_counts["too_short"], 2);
        assert_eq!(observer.rejection_counts["duplicate"], 2);
        output.finish()?;
        assert_eq!(fs::read(output_path)?, b"@read/1\nAAA\n+\nIII\n@read/2\nCCC\n+\nIII\n@read/1\nCCC\n+\nIII\n@read/2\nGGG\n+\nIII\n");
        Ok(())
    }

    struct SimulatedLateEnaFailure {
        prefix: Cursor<Vec<u8>>,
        spill_dir: PathBuf,
    }

    impl Read for SimulatedLateEnaFailure {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            if buffer.is_empty() {
                return Ok(0);
            }
            let count = self.prefix.read(buffer)?;
            if count != 0 {
                return Ok(count);
            }
            assert!(
                fs::read_dir(&self.spill_dir)?.next().is_some(),
                "the simulated late failure must happen after an actual spill"
            );
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "ENA compressed MD5 mismatch",
            ))
        }
    }

    #[test]
    fn simulated_late_ena_reader_failure_aborts_sort_without_draining_or_summary() -> Result<()> {
        // This is a pipeline abort test, not a network or checksum-verification test.
        let temp = tempdir()?;
        let spill_dir = temp.path().join("spill");
        let output_path = temp.path().join("output.fastq");
        let summary_path = temp.path().join("summary.json");
        fs::create_dir(&spill_dir)?;
        let sequence = "A".repeat(2048);
        let quality = "I".repeat(2048);
        let mut prefix = Vec::new();
        for index in 0..600 {
            writeln!(prefix, "@read-{index}\n{sequence}\n+\n{quality}")?;
        }
        let mut cli = test_cli();
        cli.processing.passthrough = true;
        cli.processing.sort = true;
        cli.sorting.sort_memory_mib = Some(1);
        cli.sorting.sort_temp_dir = Some(spill_dir.clone());
        cli.summary = Some(summary_path.clone());
        let config = RunConfig::try_from(&cli)?;
        let output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(output_path.clone()),
            None,
            None,
        )
        .resolve_single()?;
        let error = SingleEndContext {
            source: SingleSource::Ena {
                accession: Accession::new("SRR35939766")?,
            },
            readers: Box::new(SimulatedLateEnaFailure {
                prefix: Cursor::new(prefix),
                spill_dir: spill_dir.clone(),
            }),
            output,
        }
        .run(&config, &cli.ui_policy())
        .expect_err("simulated integrity failure must abort");
        assert_eq!(error.exit_code(), ExitCode::from(75));
        assert!(
            matches!(&error, RunError::IndeterminateInput(IndeterminateInputError::Parser { reads_seen, .. }) if *reads_seen > 0)
        );
        assert!(format!("{error:?}").contains("ENA compressed MD5 mismatch"));
        assert_eq!(fs::metadata(output_path)?.len(), 0);
        assert!(!summary_path.exists());
        assert_eq!(fs::read_dir(spill_dir)?.count(), 0);
        Ok(())
    }

    #[cfg(feature = "server")]
    #[derive(Clone, Default)]
    struct UploadBytes(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

    #[cfg(feature = "server")]
    impl io::Write for UploadBytes {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.0
                .lock()
                .expect("upload byte fixture mutex must not be poisoned")
                .extend_from_slice(bytes);

            Ok(bytes.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[cfg(feature = "server")]
    #[test]
    fn uploaded_single_reuses_pipeline_and_keeps_partial_counts_on_error() -> Result<()> {
        let settings = ProcessingSettings {
            passthrough: true,
            ..ProcessingSettings::default()
        };
        let bytes = UploadBytes::default();
        let control = RunControl::cancellable();
        let mut output =
            OutputStream::http_response(bytes.clone(), OutputSettings::default(), control.clone())
                .single();
        let plan = build_plan(&settings, RunLayout::Single, None, None)?;
        let mut observer = RunObserver::new("upload".to_owned());
        let input = b"@first\nACGT\n+\nIIII\n@bad\nACGT\n+\nII\n";

        let error = Run::new(plan, &settings, &control, RunLayout::Single)
            .process_uploaded(Box::new(Cursor::new(input)), &mut observer, &mut output)
            .expect_err("late malformed record must fail");

        drop(output);

        assert!(matches!(error, RunError::MalformedInput(_)));
        assert_eq!(observer.reads_emitted, 1);
        assert!(observer.reads_seen >= 1);
        assert!(control.check().is_err());
        assert_eq!(
            bytes
                .0
                .lock()
                .expect("upload byte fixture mutex must not be poisoned")
                .as_slice(),
            b"@first\nACGT\n+\nIIII\n"
        );

        Ok(())
    }

    #[cfg(feature = "server")]
    #[test]
    fn uploaded_paired_reuses_pipeline_and_counts_output() -> Result<()> {
        let settings = ProcessingSettings {
            passthrough: true,
            ..ProcessingSettings::default()
        };
        let bytes = UploadBytes::default();
        let control = RunControl::cancellable();
        let mut output =
            OutputStream::http_response(bytes.clone(), OutputSettings::default(), control.clone())
                .interleaved();
        let plan = build_plan(&settings, RunLayout::Paired, None, None)?;
        let mut observer = RunObserver::new("upload".to_owned());
        let input = b"@pair/1\nACGT\n+\nIIII\n@pair/2\nTGCA\n+\nIIII\n";

        Run::new(plan, &settings, &control, RunLayout::Paired).process_uploaded(
            Box::new(Cursor::new(input)),
            &mut observer,
            &mut output,
        )?;
        output.finish()?;

        assert_eq!(observer.reads_seen, 2);
        assert_eq!(observer.reads_emitted, 2);
        assert_eq!(observer.pairs_emitted, 1);
        assert_eq!(
            bytes
                .0
                .lock()
                .expect("upload byte fixture mutex must not be poisoned")
                .as_slice(),
            &input[..]
        );

        Ok(())
    }

    #[cfg(feature = "server")]
    #[test]
    fn uploaded_run_cancels_on_unwind() -> Result<()> {
        let settings = ProcessingSettings {
            passthrough: true,
            ..ProcessingSettings::default()
        };
        let control = RunControl::cancellable();
        let plan = build_plan(&settings, RunLayout::Single, None, None)?;
        let mut observer = RunObserver::new("upload".to_owned());
        let mut output = |_: &ExecutionOutcome<'_>,
                          _: &mut RunObserver|
         -> crate::error::Result<()> { panic!("output panic") };

        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            Run::new(plan, &settings, &control, RunLayout::Single).process_uploaded(
                Box::new(Cursor::new(b"@r\nACGT\n+\nIIII\n")),
                &mut observer,
                &mut output,
            )
        }));

        assert!(result.is_err());
        assert!(control.check().is_err());

        Ok(())
    }

    fn write_fixture(path: &Path, bytes: &[u8]) -> Result<()> {
        let mut file = File::create(path)?;
        file.write_all(bytes)?;
        Ok(())
    }
}
