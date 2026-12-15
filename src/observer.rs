//! Run observation, invalid-input reporting, and bounded diagnostic sampling.

use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

use needletail::errors::ParseError;
use serde::{Serialize, Serializer, ser::SerializeStruct};

use crate::{
    config::AdmissionPolicy,
    error::{self, InternalError, IoError, PairConstructionError, ReportWriteError, Result},
    record::{MateSide, RecordCounts},
};

const INVALID_INPUT_SAMPLE_LIMIT: usize = 20;
const INVALID_INPUT_WARNING_LIMIT: u64 = 5;
const INVALID_INPUT_REPORT_KIND: &str = "invalid-input JSONL";

/// Parser-owned evidence captured from one failed physical FASTQ slot.
#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct RecordParseFailure {
    /// Stable parser error kind.
    pub parser_kind: String,
    /// Parser diagnostic.
    pub message: String,
    /// Parser-reported input line.
    pub line: Option<u64>,
}

impl From<&ParseError> for RecordParseFailure {
    fn from(error: &ParseError) -> Self {
        Self {
            parser_kind: error::constructors::parse_error_kind_name(&error.kind).to_owned(),
            message: error.to_string(),
            line: (error.position.line > 0).then_some(error.position.line),
        }
    }
}

/// Bounded, owned trace information about one invalid-input event.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum InvalidInputEvent {
    /// A complete record whose sequence and quality lengths differ.
    SequenceQualityLengthMismatch {
        /// Source label such as `ena:SRR...` or a local path label.
        source: String,
        /// Runtime mate identity for paired input; absent for single input.
        mate: Option<MateSide>,
        /// Record header.
        header: String,
        /// Sequence length.
        sequence_len: usize,
        /// Quality length.
        quality_len: usize,
        /// Total records observed when the event was detected.
        reads_seen: u64,
        /// Total complete pairs observed for paired input.
        pairs_seen: Option<u64>,
        /// Whether processing continued beyond this event.
        continued: bool,
    },
    /// A typed failure to establish a pair from two positional mate claims.
    PairConstructionFailure {
        /// Source label.
        source: String,
        /// Authoritative pair-domain failure.
        error: PairConstructionError,
        /// Total records observed when the event was detected.
        reads_seen: u64,
        /// Total complete pairs observed when the event was detected.
        pairs_seen: u64,
        /// Whether processing continued beyond this event.
        continued: bool,
    },
    /// A complete record whose corresponding input mate is absent.
    MissingMate {
        /// Source label.
        source: String,
        /// Which mate was present.
        present_mate: MateSide,
        /// Present record's header.
        header: String,
        /// Total records observed when the event was detected.
        reads_seen: u64,
        /// Total complete pairs observed when the event was detected.
        pairs_seen: u64,
        /// Whether processing continued beyond this event.
        continued: bool,
    },
    /// A parser failure while attempting the next single-end record.
    SingleRecordParseFailure {
        /// Source label.
        source: String,
        /// Parser-owned failure evidence.
        failure: RecordParseFailure,
        /// Total records observed when the event was detected.
        reads_seen: u64,
        /// Whether processing continued beyond this event.
        continued: bool,
    },
    /// A parser failure while attempting one mate of the next pair.
    PairedRecordParseFailure {
        /// Source label.
        source: String,
        /// Runtime mate identity.
        mate: MateSide,
        /// Parser-owned failure evidence.
        failure: RecordParseFailure,
        /// Total records observed when the event was detected.
        reads_seen: u64,
        /// Total complete pairs observed when the event was detected.
        pairs_seen: u64,
        /// Whether processing continued beyond this event.
        continued: bool,
    },
}

impl Serialize for InvalidInputEvent {
    fn serialize<S>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        match self {
            Self::SequenceQualityLengthMismatch {
                source,
                mate,
                header,
                sequence_len,
                quality_len,
                reads_seen,
                pairs_seen,
                continued,
            } => {
                let field_count =
                    7 + usize::from(mate.is_some()) + usize::from(pairs_seen.is_some());
                let mut event = serializer.serialize_struct("InvalidInputEvent", field_count)?;
                event.serialize_field("kind", self.kind())?;
                event.serialize_field("source", source)?;
                if let Some(mate) = mate {
                    event.serialize_field("mate", mate)?;
                }
                event.serialize_field("header", header)?;
                event.serialize_field("sequence_len", sequence_len)?;
                event.serialize_field("quality_len", quality_len)?;
                event.serialize_field("reads_seen", reads_seen)?;
                if let Some(pairs_seen) = pairs_seen {
                    event.serialize_field("pairs_seen", pairs_seen)?;
                }
                event.serialize_field("continued", continued)?;
                event.end()
            }
            Self::PairConstructionFailure {
                source,
                error,
                reads_seen,
                pairs_seen,
                continued,
            } => {
                let mut event = serializer.serialize_struct("InvalidInputEvent", 6)?;
                event.serialize_field("kind", self.kind())?;
                event.serialize_field("source", source)?;
                event.serialize_field("error", error)?;
                event.serialize_field("reads_seen", reads_seen)?;
                event.serialize_field("pairs_seen", pairs_seen)?;
                event.serialize_field("continued", continued)?;
                event.end()
            }
            Self::MissingMate {
                source,
                present_mate,
                header,
                reads_seen,
                pairs_seen,
                continued,
            } => {
                let mut event = serializer.serialize_struct("InvalidInputEvent", 7)?;
                event.serialize_field("kind", self.kind())?;
                event.serialize_field("source", source)?;
                event.serialize_field("present_mate", present_mate)?;
                event.serialize_field("header", header)?;
                event.serialize_field("reads_seen", reads_seen)?;
                event.serialize_field("pairs_seen", pairs_seen)?;
                event.serialize_field("continued", continued)?;
                event.end()
            }
            Self::SingleRecordParseFailure {
                source,
                failure,
                reads_seen,
                continued,
            } => {
                let mut event = serializer.serialize_struct("InvalidInputEvent", 5)?;
                event.serialize_field("kind", self.kind())?;
                event.serialize_field("source", source)?;
                event.serialize_field("failure", failure)?;
                event.serialize_field("reads_seen", reads_seen)?;
                event.serialize_field("continued", continued)?;
                event.end()
            }
            Self::PairedRecordParseFailure {
                source,
                mate,
                failure,
                reads_seen,
                pairs_seen,
                continued,
            } => {
                let mut event = serializer.serialize_struct("InvalidInputEvent", 7)?;
                event.serialize_field("kind", self.kind())?;
                event.serialize_field("source", source)?;
                event.serialize_field("mate", mate)?;
                event.serialize_field("failure", failure)?;
                event.serialize_field("reads_seen", reads_seen)?;
                event.serialize_field("pairs_seen", pairs_seen)?;
                event.serialize_field("continued", continued)?;
                event.end()
            }
        }
    }
}

impl InvalidInputEvent {
    pub(crate) fn kind(&self) -> &'static str {
        match self {
            Self::SequenceQualityLengthMismatch { .. } => "sequence_quality_length_mismatch",
            Self::PairConstructionFailure { error, .. } => error.code(),
            Self::MissingMate { .. } => "missing_mate",
            Self::SingleRecordParseFailure { .. } | Self::PairedRecordParseFailure { .. } => {
                "record_parse_failure"
            }
        }
    }
}

/// Newline-delimited JSON writer for invalid-input events.
#[derive(Debug)]
pub struct InvalidInputReport<W: Write = BufWriter<File>> {
    path: PathBuf,
    writer: W,
}

impl InvalidInputReport<BufWriter<File>> {
    /// Create a JSONL report at `path`.
    pub fn create(path: &Path) -> Result<Self> {
        let writer = File::create(path).map_err(|source| IoError::CreateReport {
            report_kind: INVALID_INPUT_REPORT_KIND,
            path: path.to_path_buf(),
            source,
        })?;
        Ok(Self {
            path: path.to_path_buf(),
            writer: BufWriter::new(writer),
        })
    }
}

impl<W: Write> InvalidInputReport<W> {
    #[cfg(test)]
    fn from_writer(path: impl Into<PathBuf>, writer: W) -> Self {
        Self {
            path: path.into(),
            writer,
        }
    }

    fn write_event(&mut self, event: &InvalidInputEvent) -> Result<()> {
        write_invalid_input_event_to(&mut self.writer, &self.path, event)
    }

    fn finish(&mut self) -> Result<()> {
        finalize_invalid_input_report(&mut self.writer, &self.path)
    }
}

fn write_invalid_input_event_to(
    writer: &mut impl Write,
    path: &Path,
    event: &InvalidInputEvent,
) -> Result<()> {
    serde_json::to_writer(&mut *writer, event).map_err(|source| {
        error::constructors::json_report_error(INVALID_INPUT_REPORT_KIND, path, source)
    })?;
    writer
        .write_all(b"\n")
        .map_err(|source| IoError::WriteReport {
            report_kind: INVALID_INPUT_REPORT_KIND,
            path: path.to_path_buf(),
            source: ReportWriteError::Bytes(source),
        })?;
    writer.flush().map_err(|source| IoError::FinalizeReport {
        report_kind: INVALID_INPUT_REPORT_KIND,
        path: path.to_path_buf(),
        source,
    })?;
    Ok(())
}

fn finalize_invalid_input_report(writer: &mut impl Write, path: &Path) -> Result<()> {
    writer.flush().map_err(|source| {
        IoError::FinalizeReport {
            report_kind: INVALID_INPUT_REPORT_KIND,
            path: path.to_path_buf(),
            source,
        }
        .into()
    })
}

#[derive(Debug, Default)]
struct InvalidInputLog {
    event_counts: BTreeMap<&'static str, u64>,
    warnings_emitted: u64,
    warnings_suppressed: bool,
    samples: Vec<InvalidInputEvent>,
    samples_truncated: bool,
    report: Option<InvalidInputReport>,
}

impl InvalidInputLog {
    fn install_report(&mut self, report: InvalidInputReport) {
        self.report = Some(report);
    }

    fn record(&mut self, event: InvalidInputEvent) -> Result<()> {
        *self.event_counts.entry(event.kind()).or_default() += 1;

        if let Some(report) = &mut self.report {
            report.write_event(&event)?;
        }

        if self.samples.len() < INVALID_INPUT_SAMPLE_LIMIT {
            self.samples.push(event);
        } else {
            self.samples_truncated = true;
        }

        Ok(())
    }

    fn finish(&mut self) -> Result<()> {
        if let Some(report) = &mut self.report {
            report.finish()?;
        }
        Ok(())
    }

    fn should_emit_warning(&mut self) -> bool {
        if self.warnings_emitted < INVALID_INPUT_WARNING_LIMIT {
            self.warnings_emitted += 1;
            true
        } else {
            false
        }
    }

    fn should_emit_suppressed_notice(&mut self) -> bool {
        if self.warnings_suppressed {
            false
        } else {
            self.warnings_suppressed = true;
            true
        }
    }

    fn samples(&self) -> &[InvalidInputEvent] {
        &self.samples
    }

    fn samples_truncated(&self) -> bool {
        self.samples_truncated
    }

    fn event_counts(&self) -> &BTreeMap<&'static str, u64> {
        &self.event_counts
    }
}

/// One operation occurrence in logical plan order, independent of its code.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct StageId(usize);

impl StageId {
    /// Identify a stage by its zero-based logical position.
    pub(crate) fn new(index: usize) -> Self {
        Self(index)
    }
}

/// Structural observations for one logical plan stage.
#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub(crate) struct StageSummary {
    index: usize,
    code: &'static str,
    entered: RecordCounts,
    emitted: RecordCounts,
}

impl StageSummary {
    /// Start a stage with zero observed traffic.
    pub(crate) fn new(id: StageId, code: &'static str) -> Self {
        Self {
            index: id.0,
            code,
            entered: RecordCounts::default(),
            emitted: RecordCounts::default(),
        }
    }

    /// Zero-based position in the logical plan.
    pub(crate) fn index(&self) -> usize {
        self.index
    }

    /// Stable operation code supplied by the prepared worker.
    pub(crate) fn code(&self) -> &'static str {
        self.code
    }

    /// Counts observed immediately before invoking this stage.
    pub(crate) fn entered(&self) -> RecordCounts {
        self.entered
    }

    /// Counts observed before forwarding this stage's outputs.
    pub(crate) fn emitted(&self) -> RecordCounts {
        self.emitted
    }

    fn record_entry(&mut self, counts: RecordCounts) -> Result<()> {
        let next =
            self.entered
                .checked_add(counts)
                .ok_or_else(|| InternalError::PlanInvariant {
                    detail: format!(
                        "stage {} ({}) entered-count overflow: current={:?}, adding={counts:?}",
                        self.index, self.code, self.entered,
                    ),
                })?;

        self.entered = next;
        Ok(())
    }

    fn record_emission(&mut self, counts: RecordCounts) -> Result<()> {
        let next =
            self.emitted
                .checked_add(counts)
                .ok_or_else(|| InternalError::PlanInvariant {
                    detail: format!(
                        "stage {} ({}) emitted-count overflow: current={:?}, adding={counts:?}",
                        self.index, self.code, self.emitted,
                    ),
                })?;

        self.emitted = next;
        Ok(())
    }

    /// Construct a snapshot containing artificial counts for report tests.
    #[cfg(test)]
    pub(crate) fn for_test(
        index: usize,
        code: &'static str,
        entered: RecordCounts,
        emitted: RecordCounts,
    ) -> Self {
        Self {
            index,
            code,
            entered,
            emitted,
        }
    }
}

/// Snapshot of observed stage traffic, separate from output finalization.
#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub(crate) struct PlanSummary {
    drained: bool,
    stages: Vec<StageSummary>,
}

impl PlanSummary {
    /// Whether every stage finished successfully at verified EOF.
    pub(crate) fn drained(&self) -> bool {
        self.drained
    }

    /// Stage snapshots in logical order, including stages never reached.
    pub(crate) fn stages(&self) -> &[StageSummary] {
        &self.stages
    }

    /// Construct an independent snapshot for report presentation tests.
    #[cfg(test)]
    pub(crate) fn for_test(drained: bool, stages: Vec<StageSummary>) -> Self {
        Self { drained, stages }
    }
}

#[derive(Debug)]
struct PlanObservation {
    observer_id: Arc<()>,
    summary: PlanSummary,
}

/// Mutable observation state for one preprocessing run.
#[derive(Debug)]
pub struct RunObserver {
    source_label: String,
    plan: Option<PlanObservation>,
    /// Number of records observed from ingress.
    pub reads_seen: u64,
    /// Number of records emitted to the configured output.
    pub reads_emitted: u64,
    /// Number of records rejected by preprocessing.
    pub reads_rejected: u64,
    /// Passing mates discarded by the drop-pair policy.
    pub reads_suppressed: u64,
    /// Number of bases observed from ingress.
    pub bases_seen: u64,
    /// Number of bases emitted to the configured output.
    pub bases_emitted: u64,
    /// Number of paired record groups observed.
    pub pairs_seen: u64,
    /// Number of paired record groups emitted.
    pub pairs_emitted: u64,
    /// Number of paired record groups rejected.
    pub pairs_rejected: u64,
    /// Number of records dropped at ingress because the FASTQ record was malformed.
    pub invalid_reads: u64,
    /// Number of paired record groups dropped because one or both mates were malformed.
    pub invalid_pairs: u64,
    /// Per-reason rejection counts keyed by stable rejection code.
    pub rejection_counts: BTreeMap<&'static str, u64>,
    /// Per-transform counts keyed by stable transform code.
    pub transform_counts: BTreeMap<&'static str, u64>,
    invalid_input: InvalidInputLog,
}

impl RunObserver {
    /// Start observing a run from one stable source label.
    pub fn new(source_label: String) -> Self {
        Self {
            source_label,
            plan: None,
            reads_seen: 0,
            reads_emitted: 0,
            reads_rejected: 0,
            reads_suppressed: 0,
            bases_seen: 0,
            bases_emitted: 0,
            pairs_seen: 0,
            pairs_emitted: 0,
            pairs_rejected: 0,
            invalid_reads: 0,
            invalid_pairs: 0,
            rejection_counts: BTreeMap::new(),
            transform_counts: BTreeMap::new(),
            invalid_input: InvalidInputLog::default(),
        }
    }

    /// Initialize all stages once, without overwriting earlier observations.
    pub(crate) fn start_plan(&mut self, stages: Vec<StageSummary>) -> Result<Arc<()>> {
        if self.plan.is_some() {
            return Err(InternalError::PlanInvariant {
                detail: "cannot initialize stage accounting: this observer already contains a plan"
                    .to_owned(),
            }
            .into());
        }

        for (index, stage) in stages.iter().enumerate() {
            if stage.index != index {
                return Err(InternalError::PlanInvariant {
                    detail: format!(
                        "cannot initialize stage accounting: position {index} contains stage {} ({})",
                        stage.index, stage.code,
                    ),
                }.into());
            }
        }

        let observer_id = Arc::new(());
        self.plan = Some(PlanObservation {
            observer_id: Arc::clone(&observer_id),
            summary: PlanSummary {
                drained: false,
                stages,
            },
        });

        Ok(observer_id)
    }

    /// Verify the observer association before a root execution or drain.
    pub(crate) fn check_plan(&self, expected: &Arc<()>) -> Result<()> {
        let observation = self.plan_observation()?;

        if !Arc::ptr_eq(expected, &observation.observer_id) {
            return Err(InternalError::PlanInvariant {
                detail:
                    "cannot execute plan with a different observer: use the observer passed to bind"
                        .to_owned(),
            }
            .into());
        }

        Ok(())
    }

    /// Record traffic before invoking a logical stage.
    pub(crate) fn stage_entered(&mut self, stage: StageId, counts: RecordCounts) -> Result<()> {
        self.stage_mut(stage)?.record_entry(counts)
    }

    /// Record traffic before forwarding a logical stage's output.
    pub(crate) fn stage_emitted(&mut self, stage: StageId, counts: RecordCounts) -> Result<()> {
        self.stage_mut(stage)?.record_emission(counts)
    }

    /// Return a read-only snapshot view, or no observation for an uninitialized executor.
    pub(crate) fn plan(&self) -> Option<&PlanSummary> {
        self.plan.as_ref().map(|plan| &plan.summary)
    }

    /// Retrieve one stage without assuming that an index is valid.
    pub(crate) fn stage(&self, stage: StageId) -> Result<&StageSummary> {
        let observation = self.plan_observation()?;
        let stage_count = observation.summary.stages.len();

        observation.summary.stages.get(stage.0).ok_or_else(|| {
            InternalError::PlanInvariant {
                detail: format!(
                    "unknown stage {}: this observer contains {stage_count} stages",
                    stage.0,
                ),
            }
            .into()
        })
    }

    /// Mark successful processing completion, independently of output finalization.
    pub(crate) fn mark_drained(&mut self) -> Result<()> {
        self.plan_observation_mut()?.summary.drained = true;
        Ok(())
    }

    fn plan_observation(&self) -> Result<&PlanObservation> {
        self.plan.as_ref().ok_or_else(|| {
            InternalError::PlanInvariant {
                detail: "stage accounting is unavailable: initialize the observer before executing the plan"
                    .to_owned(),
            }.into()
        })
    }

    fn plan_observation_mut(&mut self) -> Result<&mut PlanObservation> {
        self.plan.as_mut().ok_or_else(|| {
            InternalError::PlanInvariant {
                detail: "stage accounting is unavailable: initialize the observer before executing the plan"
                    .to_owned(),
            }.into()
        })
    }

    fn stage_mut(&mut self, stage: StageId) -> Result<&mut StageSummary> {
        let observation = self.plan_observation_mut()?;
        let stage_count = observation.summary.stages.len();

        observation.summary.stages.get_mut(stage.0).ok_or_else(|| {
            InternalError::PlanInvariant {
                detail: format!(
                    "unknown stage {}: this observer contains {stage_count} stages",
                    stage.0,
                ),
            }
            .into()
        })
    }

    /// Seed otherwise unreachable counter values for overflow and serialization-limit tests.
    #[cfg(test)]
    pub(crate) fn set_stage_counts_for_test(
        &mut self,
        stage: StageId,
        entered: RecordCounts,
        emitted: RecordCounts,
    ) -> Result<()> {
        let summary = self.stage_mut(stage)?;
        summary.entered = entered;
        summary.emitted = emitted;
        Ok(())
    }

    /// Install a JSONL report writer for invalid-input events.
    pub fn set_invalid_input_report(&mut self, report: InvalidInputReport) {
        self.invalid_input.install_report(report);
    }

    /// A complete physical pair, whether or not it passes validation.
    pub(crate) fn record_pair(&mut self, left_bases: usize, right_bases: usize) {
        self.pairs_seen += 1;
        self.record_seen(left_bases);
        self.record_seen(right_bases);
    }

    /// Increment counters for one observed record of `bases` length.
    pub fn record_seen(&mut self, bases: usize) {
        self.reads_seen += 1;
        self.bases_seen += bases as u64;
    }

    /// Count one malformed parser slot whose base count is unavailable.
    pub fn record_unparsed_seen(&mut self) {
        self.reads_seen += 1;
        self.invalid_reads += 1;
    }

    /// Increment counters for one emitted record of `bases` length.
    pub fn record_emitted(&mut self, bases: usize) {
        self.reads_emitted += 1;
        self.bases_emitted += bases as u64;
    }

    /// Increment the rejected-record counter for one stable rejection code.
    pub fn record_rejected(&mut self, code: &'static str) {
        self.reads_rejected += 1;
        *self.rejection_counts.entry(code).or_default() += 1;
    }

    /// Increment the emitted paired-record counter.
    pub fn record_pair_emitted(&mut self) {
        self.pairs_emitted += 1;
    }

    /// Increment the rejected paired-record counter.
    pub fn record_pair_rejected(&mut self) {
        self.pairs_rejected += 1;
    }

    /// Commit duplicate removals after a successful, fully drained deduplication stage.
    pub(crate) fn record_duplicates(&mut self, units: u64, reads: u64, paired: bool) -> Result<()> {
        if reads < units || reads - units > units {
            return Err(InternalError::PlanInvariant {
                detail: "invalid duplicate removal counts".to_owned(),
            }
            .into());
        }
        if units == 0 {
            return Ok(());
        }
        let overflow = || InternalError::PlanInvariant {
            detail: "duplicate rejection count overflow".to_owned(),
        };
        let reads_rejected = self
            .reads_rejected
            .checked_add(reads)
            .ok_or_else(overflow)?;
        let pairs_rejected = self
            .pairs_rejected
            .checked_add(if paired { units } else { 0 })
            .ok_or_else(overflow)?;
        let reason_count = self
            .rejection_counts
            .get("duplicate")
            .copied()
            .unwrap_or(0)
            .checked_add(reads)
            .ok_or_else(overflow)?;
        self.reads_rejected = reads_rejected;
        self.pairs_rejected = pairs_rejected;
        self.rejection_counts.insert("duplicate", reason_count);
        Ok(())
    }

    /// Increment the application count for one transform.
    pub fn record_transform(&mut self, code: &'static str) {
        *self.transform_counts.entry(code).or_default() += 1;
    }

    /// Record one invalid-input event in counters, the detailed report, and bounded samples.
    pub fn record_invalid_input(&mut self, event: InvalidInputEvent) -> Result<()> {
        self.invalid_input.record(event)
    }

    /// Record and present a terminal single-end parser failure.
    pub fn terminal_single_parser_failure(
        &mut self,
        error: &ParseError,
        policy: AdmissionPolicy,
    ) -> Result<()> {
        self.record_invalid_input(InvalidInputEvent::SingleRecordParseFailure {
            source: self.source_label.clone(),
            failure: error.into(),
            reads_seen: self.reads_seen,
            continued: false,
        })?;
        self.warn_terminal_parser_failure(None, error, policy);
        Ok(())
    }

    /// Record and present a terminal paired parser failure.
    pub fn terminal_paired_parser_failure(
        &mut self,
        mate: MateSide,
        error: &ParseError,
        policy: AdmissionPolicy,
    ) -> Result<()> {
        self.record_invalid_input(InvalidInputEvent::PairedRecordParseFailure {
            source: self.source_label.clone(),
            mate,
            failure: error.into(),
            reads_seen: self.reads_seen,
            pairs_seen: self.pairs_seen,
            continued: false,
        })?;
        self.warn_terminal_parser_failure(Some(mate), error, policy);
        Ok(())
    }

    fn warn_terminal_parser_failure(
        &self,
        mate: Option<MateSide>,
        error: &ParseError,
        policy: AdmissionPolicy,
    ) {
        if policy == AdmissionPolicy::Skip {
            if let Some(mate) = mate {
                tracing::warn!(
                    source = %self.source_label,
                    mate = %mate,
                    parser_kind = error::constructors::parse_error_kind_name(&error.kind),
                    parser_error = %error,
                    "record parser error is not recoverable; stopping instead of skipping and continuing"
                );
            } else {
                tracing::warn!(
                    source = %self.source_label,
                    parser_kind = error::constructors::parse_error_kind_name(&error.kind),
                    parser_error = %error,
                    "record parser error is not recoverable; stopping instead of skipping and continuing"
                );
            }
        }
    }

    /// Return `true` when another invalid-input warning may be emitted.
    pub fn should_emit_invalid_input_warning(&mut self) -> bool {
        self.invalid_input.should_emit_warning()
    }

    /// Return `true` once when invalid-input warning suppression should be announced.
    pub fn should_emit_invalid_input_suppressed_notice(&mut self) -> bool {
        self.invalid_input.should_emit_suppressed_notice()
    }

    /// Flush the invalid-input report on successful completion.
    pub fn finish_invalid_input_report(&mut self) -> Result<()> {
        self.invalid_input.finish()
    }

    /// Return the bounded invalid-input samples captured for the run summary.
    pub fn invalid_input_samples(&self) -> &[InvalidInputEvent] {
        self.invalid_input.samples()
    }

    /// Return whether invalid-input samples exceeded their in-memory bound.
    pub fn invalid_input_samples_truncated(&self) -> bool {
        self.invalid_input.samples_truncated()
    }

    /// Return invalid-input event counts keyed by stable event code.
    pub fn invalid_input_event_counts(&self) -> &BTreeMap<&'static str, u64> {
        self.invalid_input.event_counts()
    }
}

#[cfg(test)]
mod tests {
    use std::{
        fs, io,
        io::Write,
        path::{Path, PathBuf},
    };

    use tempfile::tempdir;

    use super::{
        InvalidInputEvent, InvalidInputLog, InvalidInputReport, MateSide, RecordParseFailure,
        RunObserver, StageId, StageSummary, finalize_invalid_input_report,
        write_invalid_input_event_to,
    };
    use crate::{
        error::{self, InternalError, IoError, ReportWriteError, RunError},
        record::RecordCounts,
    };

    #[test]
    fn stage_observations_reject_missing_or_invalid_stages_without_panicking() -> error::Result<()>
    {
        let mut observer = RunObserver::new("stage error test".to_owned());
        let counts = RecordCounts::single(7)?;
        let missing = observer
            .stage_entered(StageId::new(0), counts)
            .expect_err("an uninitialized observer cannot accept stage traffic");
        assert!(
            matches!(missing, RunError::Internal(InternalError::PlanInvariant { detail })
            if detail.contains("initialize the observer"))
        );

        assert!(
            observer
                .start_plan(vec![StageSummary::new(StageId::new(1), "filter")])
                .is_err()
        );
        assert!(observer.plan().is_none());

        observer.start_plan(vec![StageSummary::new(StageId::new(0), "filter")])?;
        let before = observer.plan().cloned();
        let missing = observer
            .stage_emitted(StageId::new(1), counts)
            .expect_err("a one-stage plan cannot accept traffic for stage one");
        assert!(
            matches!(missing, RunError::Internal(InternalError::PlanInvariant { detail })
            if detail.contains("unknown stage 1") && detail.contains("1 stages"))
        );
        assert_eq!(observer.plan(), before.as_ref());

        Ok(())
    }

    #[test]
    fn stage_overflow_identifies_the_operation_direction_and_attempted_counts() -> error::Result<()>
    {
        let mut observer = RunObserver::new("stage overflow test".to_owned());
        let stage = StageId::new(0);
        observer.start_plan(vec![StageSummary::new(stage, "merge_pairs")])?;
        let maximum = RecordCounts::for_test(0, 0, u64::MAX);
        observer.set_stage_counts_for_test(stage, maximum, maximum)?;
        let delta = RecordCounts::pair(7, 11)?;

        for (error, direction) in [
            (observer.stage_entered(stage, delta), "entered"),
            (observer.stage_emitted(stage, delta), "emitted"),
        ] {
            let error = error.expect_err("adding bases to a maximum counter must fail atomically");
            assert!(
                matches!(error, RunError::Internal(InternalError::PlanInvariant { detail })
                if detail.contains("stage 0 (merge_pairs)")
                    && detail.contains(direction)
                    && detail.contains("18446744073709551615")
                    && detail.contains("adding=RecordCounts { units: 1, records: 2, bases: 18 }"))
            );
        }

        let summary = observer.stage(stage)?;
        assert_eq!(summary.entered(), maximum);
        assert_eq!(summary.emitted(), maximum);
        Ok(())
    }

    #[test]
    fn duplicate_accounting_counts_units_without_suppressing_mates() {
        let mut observer = RunObserver::new("test".to_owned());
        observer
            .record_duplicates(0, 0, true)
            .expect("zero removals");
        assert!(observer.rejection_counts.is_empty());
        observer
            .record_duplicates(2, 2, false)
            .expect("two singles");
        observer.record_duplicates(3, 6, true).expect("three pairs");
        assert_eq!(observer.reads_rejected, 8);
        assert_eq!(observer.pairs_rejected, 3);
        assert_eq!(observer.rejection_counts["duplicate"], 8);
        assert_eq!(observer.reads_suppressed, 0);
    }

    #[test]
    fn duplicate_accounting_overflow_leaves_all_counters_unchanged() {
        let mut observer = RunObserver::new("test".to_owned());
        observer
            .record_duplicates(1, 1, false)
            .expect("initial removal");
        observer.pairs_rejected = u64::MAX;
        assert!(observer.record_duplicates(1, 2, true).is_err());
        assert_eq!(observer.reads_rejected, 1);
        assert_eq!(observer.pairs_rejected, u64::MAX);
        assert_eq!(observer.rejection_counts["duplicate"], 1);
        assert!(
            observer
                .record_duplicates(u64::MAX, u64::MAX, true)
                .is_err()
        );
        assert_eq!(observer.reads_rejected, 1);
        assert_eq!(observer.rejection_counts["duplicate"], 1);
    }

    #[test]
    fn duplicate_accounting_validates_counts_without_overflow() {
        let mut observer = RunObserver::new("test".to_owned());
        assert!(observer.record_duplicates(0, 1, true).is_err());
        assert!(observer.record_duplicates(2, 1, true).is_err());
        assert!(observer.record_duplicates(2, 5, true).is_err());
        assert!(observer.rejection_counts.is_empty());
        observer
            .record_duplicates(u64::MAX, u64::MAX, false)
            .expect("maximum singles");
        assert_eq!(observer.reads_rejected, u64::MAX);
    }

    #[derive(Debug)]
    struct FailingWriter {
        fail_write: bool,
        fail_flush: bool,
    }

    #[derive(Debug)]
    struct NewlineFailingWriter;

    impl Write for FailingWriter {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            if self.fail_write {
                Err(io::Error::new(
                    io::ErrorKind::StorageFull,
                    "test write failure",
                ))
            } else {
                Ok(bytes.len())
            }
        }

        fn flush(&mut self) -> io::Result<()> {
            if self.fail_flush {
                Err(io::Error::new(
                    io::ErrorKind::StorageFull,
                    "test flush failure",
                ))
            } else {
                Ok(())
            }
        }
    }

    impl Write for NewlineFailingWriter {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            if bytes == b"\n" {
                Err(io::Error::new(
                    io::ErrorKind::StorageFull,
                    "test newline failure",
                ))
            } else {
                Ok(bytes.len())
            }
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    fn terminal_event() -> InvalidInputEvent {
        InvalidInputEvent::SingleRecordParseFailure {
            source: "local:reads.fastq".to_owned(),
            failure: RecordParseFailure {
                parser_kind: "unequal_lengths".to_owned(),
                message: "sequence and quality lengths differ".to_owned(),
                line: Some(1),
            },
            reads_seen: 1,
            continued: false,
        }
    }

    #[test]
    fn invalid_input_report_flushes_terminal_events_before_drop() {
        let temp = tempdir().expect("tempdir should be created");
        let path = temp.path().join("invalid-input.jsonl");
        let mut observer = RunObserver::new("ena:SRR000001".to_owned());
        observer.set_invalid_input_report(
            InvalidInputReport::create(&path).expect("invalid-input report should be created"),
        );

        observer
            .record_invalid_input(InvalidInputEvent::SingleRecordParseFailure {
                source: "ena:SRR000001".to_owned(),
                failure: RecordParseFailure {
                    parser_kind: "unequal_lengths".to_owned(),
                    message: "Sequence length is 4 but quality length is 1".to_owned(),
                    line: Some(1),
                },
                reads_seen: 0,
                continued: false,
            })
            .expect("terminal invalid-input event should be reported");

        let report = fs::read_to_string(path)
            .expect("terminal invalid-input report should be readable before observer is dropped");
        assert!(report.contains("\"kind\":\"record_parse_failure\""));
        assert!(report.contains("\"continued\":false"));
        assert!(report.ends_with('\n'));
    }

    #[test]
    fn invalid_input_report_flushes_nonterminal_events_immediately() {
        let temp = tempdir().expect("tempdir should be created");
        let path = temp.path().join("invalid-input.jsonl");
        let mut observer = RunObserver::new("local:reads.fastq".to_owned());
        observer.set_invalid_input_report(
            InvalidInputReport::create(&path).expect("invalid-input report should be created"),
        );

        observer
            .record_invalid_input(InvalidInputEvent::SequenceQualityLengthMismatch {
                source: "local:reads.fastq".to_owned(),
                mate: None,
                header: "bad".to_owned(),
                sequence_len: 4,
                quality_len: 1,
                reads_seen: 1,
                pairs_seen: None,
                continued: true,
            })
            .expect("nonterminal invalid-input event should be reported");

        let report = fs::read_to_string(path)
            .expect("nonterminal invalid-input report should be readable before finish");
        assert!(report.contains("\"kind\":\"sequence_quality_length_mismatch\""));
        assert!(report.ends_with('\n'));
    }

    #[test]
    fn invalid_input_report_write_failure_retains_path_and_json_source() {
        let path = Path::new("invalid-input.jsonl");
        let mut writer = FailingWriter {
            fail_write: true,
            fail_flush: false,
        };

        let error = write_invalid_input_event_to(&mut writer, path, &terminal_event())
            .expect_err("requested report write failure should be required I/O");
        assert!(matches!(
            error,
            RunError::Io(IoError::WriteReport {
                report_kind: "invalid-input JSONL",
                path: observed_path,
                source: ReportWriteError::Json(source),
            }) if observed_path == path && source.io_error_kind() == Some(io::ErrorKind::StorageFull)
        ));
    }

    #[test]
    fn invalid_input_report_newline_failure_retains_io_source() {
        let path = Path::new("invalid-input.jsonl");
        let mut writer = NewlineFailingWriter;

        let error = write_invalid_input_event_to(&mut writer, path, &terminal_event())
            .expect_err("JSONL newline failure should be required I/O");
        assert!(matches!(
            error,
            RunError::Io(IoError::WriteReport {
                report_kind: "invalid-input JSONL",
                path: observed_path,
                source: ReportWriteError::Bytes(source),
            }) if observed_path == path && source.kind() == io::ErrorKind::StorageFull
        ));
    }

    #[test]
    fn invalid_input_report_event_flush_failure_is_finalization() {
        let path = Path::new("invalid-input.jsonl");
        let mut writer = FailingWriter {
            fail_write: false,
            fail_flush: true,
        };

        let error = write_invalid_input_event_to(&mut writer, path, &terminal_event())
            .expect_err("event flush failure should be required I/O");
        assert!(matches!(
            error,
            RunError::Io(IoError::FinalizeReport {
                report_kind: "invalid-input JSONL",
                path: observed_path,
                source,
            }) if observed_path == path && source.kind() == io::ErrorKind::StorageFull
        ));
    }

    #[test]
    fn invalid_input_report_final_flush_failure_is_finalization() {
        let path = Path::new("invalid-input.jsonl");
        let mut writer = FailingWriter {
            fail_write: false,
            fail_flush: true,
        };

        let error = finalize_invalid_input_report(&mut writer, path)
            .expect_err("requested report flush failure should be required I/O");
        assert!(matches!(
            error,
            RunError::Io(IoError::FinalizeReport {
                report_kind: "invalid-input JSONL",
                path: observed_path,
                source,
            }) if observed_path == path && source.kind() == io::ErrorKind::StorageFull
        ));
    }

    #[test]
    fn invalid_input_report_create_failure_retains_requested_path() {
        let temp = tempdir().expect("tempdir should be created");
        let path = temp
            .path()
            .join("missing-parent")
            .join("invalid-input.jsonl");

        let error = InvalidInputReport::create(&path)
            .expect_err("report under missing parent should fail to open");
        assert!(matches!(
            error,
            RunError::Io(IoError::CreateReport {
                report_kind: "invalid-input JSONL",
                path: observed_path,
                source,
            }) if observed_path == path && source.kind() == io::ErrorKind::NotFound
        ));
    }

    #[test]
    fn invalid_input_report_from_writer_uses_fixture_path_for_typed_errors() {
        let path = PathBuf::from("fixture-invalid-input.jsonl");
        let mut report = InvalidInputReport::from_writer(
            path.clone(),
            FailingWriter {
                fail_write: false,
                fail_flush: true,
            },
        );

        let error = report
            .write_event(&terminal_event())
            .expect_err("fixture writer flush failure should retain fixture path");
        assert!(matches!(
            error,
            RunError::Io(IoError::FinalizeReport {
                report_kind: "invalid-input JSONL",
                path: observed_path,
                source,
            }) if observed_path == path && source.kind() == io::ErrorKind::StorageFull
        ));
    }

    #[test]
    fn non_io_serialization_defect_is_internal() {
        let source = serde_json::from_str::<serde_json::Value>("{")
            .expect_err("truncated JSON should produce a non-I/O serde_json error");
        let error = error::constructors::json_report_error(
            "invalid-input JSONL",
            Path::new("invalid-input.jsonl"),
            source,
        );

        assert!(matches!(error, RunError::Internal(_)));
    }

    #[test]
    fn invalid_input_log_bounds_samples_and_counts_all_events() {
        let mut log = InvalidInputLog::default();

        for index in 0..25 {
            log.record(InvalidInputEvent::MissingMate {
                source: "local-paired:left.fastq|right.fastq".to_owned(),
                present_mate: MateSide::Left,
                header: format!("read{index}"),
                reads_seen: index + 1,
                pairs_seen: index,
                continued: true,
            })
            .expect("invalid-input event should be recorded");
        }

        assert_eq!(log.samples().len(), 20);
        assert!(log.samples_truncated());
        assert_eq!(log.event_counts()["missing_mate"], 25);
    }

    #[test]
    fn invalid_input_log_limits_warnings_and_emits_one_suppression_notice() {
        let mut log = InvalidInputLog::default();

        for _ in 0..5 {
            assert!(log.should_emit_warning());
        }
        assert!(!log.should_emit_warning());
        assert!(log.should_emit_suppressed_notice());
        assert!(!log.should_emit_suppressed_notice());
    }
}
