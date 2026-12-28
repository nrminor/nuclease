//! Logical authoring and execution substrate for streaming preprocessing plans.

mod batch;
mod step;
mod worker;

use std::sync::{Arc, OnceLock};

use bumpalo::Bump;

pub(crate) use self::step::{FilterStep, PairTransformStep, TransformStep};
use self::worker::{Reporting, Worker};

use crate::{
    control::RunControl,
    error::{InternalError, Result},
    observer::{RunObserver, StageId, StageSummary},
    record::{RecordCounts, RecordPair, RecordView},
};

/// Policy for handling paired reads when exactly one mate survives per-read execution.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) enum OrphanPolicy {
    /// Drop the entire pair when either mate fails.
    #[default]
    DropPair,
    /// Emit the surviving mate as an orphan.
    #[allow(
        dead_code,
        reason = "orphan emission is supported by the plan model even though the current CLI keeps paired output conservative"
    )]
    EmitOrphan,
}

/// Scratch for one serial unit or a contiguous group of independent units.
/// Reset only after every borrowed outcome has been consumed or discarded.
pub(crate) struct TransformArena {
    bump: Bump,
}

impl TransformArena {
    /// Construct an empty reusable transform arena.
    pub fn new() -> Self {
        Self { bump: Bump::new() }
    }

    /// Reuse the storage once no borrowed views remain.
    pub fn reset(&mut self) {
        self.bump.reset();
    }

    /// Copy one byte slice into the arena and return a view of the copied bytes.
    pub fn alloc_slice_copy<'a>(&'a self, bytes: &[u8]) -> &'a [u8] {
        self.bump.alloc_slice_copy(bytes)
    }

    /// Copy one byte slice into the arena and return a mutable view of the copied bytes.
    pub fn alloc_slice_copy_mut<'a>(&'a self, bytes: &[u8]) -> &'a mut [u8] {
        self.bump.alloc_slice_copy(bytes)
    }
}

/// Typed rejection reason emitted by a read filter.
pub(crate) trait RejectionReason: std::fmt::Debug + Send + Sync + 'static {
    /// Stable machine-readable reason code suitable for aggregation.
    fn code(&self) -> &'static str;
}

/// Contract for zero-copy read filtering operations.
pub(crate) trait ReadFilter: Send + 'static {
    /// Stable operation code, distinct from rejection reason codes.
    fn code(&self) -> &'static str;
    /// Typed rejection reason returned when this filter rejects a record.
    type Reason: RejectionReason;

    /// Evaluate the filter on one borrowed record view.
    fn evaluate(&mut self, record: &RecordView<'_>) -> std::result::Result<(), Self::Reason>;

    /// Evaluate a pair, independently by default.
    fn evaluate_pair(&mut self, pair: &RecordPair<'_>) -> PairRelation<Self::Reason> {
        PairRelation::PerMate {
            left: self.evaluate(&pair.left()),
            right: self.evaluate(&pair.right()),
        }
    }
}

/// A pair decision, either per mate or atomic for the whole pair.
pub(crate) enum PairRelation<R> {
    /// Independent decisions for each mate.
    PerMate {
        left: std::result::Result<(), R>,
        right: std::result::Result<(), R>,
    },
    /// One decision covering both mates.
    #[allow(dead_code, reason = "whole-pair filters are an extension point")]
    WholePair(std::result::Result<(), R>),
}

/// Contract for read transforms that may rewrite one record using the transform arena.
pub(crate) trait ReadTransform: Send + Sync + 'static {
    /// Stable machine-readable transform code suitable for aggregation.
    fn code(&self) -> &'static str;

    /// Apply the transform, propagating execution errors rather than scientific rejections.
    fn apply<'a>(
        &self,
        record: RecordView<'a>,
        arena: &'a TransformArena,
    ) -> Result<TransformResult<'a>>;
}

/// Active execution unit carried between plan steps.
#[derive(Clone, Copy)]
pub(crate) enum ActiveUnit<'a> {
    /// One single-end record, or one paired record that has become a single record.
    Single(RecordView<'a>),
    /// One paired-end execution unit.
    Pair(RecordPair<'a>),
}

impl<'record> From<RecordPair<'record>> for ActiveUnit<'record> {
    fn from(pair: RecordPair<'record>) -> Self {
        Self::Pair(pair)
    }
}

impl<'record> ActiveUnit<'record> {
    fn counts(self) -> Result<RecordCounts> {
        match self {
            Self::Single(record) => RecordCounts::single(record.sequence().len()),
            Self::Pair(pair) => {
                RecordCounts::pair(pair.left().sequence().len(), pair.right().sequence().len())
            }
        }
    }

    fn try_map_records(
        self,
        mut map: impl FnMut(RecordView<'record>) -> Result<RecordView<'record>>,
    ) -> Result<Self> {
        match self {
            Self::Single(record) => Ok(Self::Single(map(record)?)),
            Self::Pair(pair) => {
                let left = map(pair.left())?;
                let right = map(pair.right())?;

                Ok(Self::Pair(pair.with_records(left, right)))
            }
        }
    }
}

/// Emitted unit produced by an execution plan.
#[derive(Clone, Copy)]
pub(crate) enum EmittedUnit<'a> {
    /// Emit no records.
    None,
    /// Emit one record.
    Single(RecordView<'a>),
    /// Emit a paired record group.
    Pair(RecordPair<'a>),
}

impl EmittedUnit<'_> {
    fn counts(self) -> Result<RecordCounts> {
        match self {
            Self::None => Ok(RecordCounts::default()),
            Self::Single(record) => ActiveUnit::Single(record).counts(),
            Self::Pair(pair) => ActiveUnit::Pair(pair).counts(),
        }
    }
}

/// Result of a pair-aware transform.
pub(crate) enum PairTransformResult<'a> {
    /// Continue as a pair.
    Pair {
        /// Pair after transformation.
        pair: RecordPair<'a>,
        /// Whether the transform materially changed the unit.
        applied: bool,
    },
    /// Continue as one record.
    Single {
        /// Record after transformation.
        record: RecordView<'a>,
        /// Whether the transform materially changed the unit.
        applied: bool,
    },
    /// Drop the entire unit with a stable rejection reason.
    #[allow(
        dead_code,
        reason = "pair-aware extension points may reject whole units even though merge-pairs currently keeps unmerged pairs"
    )]
    Drop {
        /// Stable rejection reason code.
        reason: &'static str,
    },
}

/// Contract for transforms that operate on a paired unit and may change output cardinality.
pub(crate) trait PairTransform: Send {
    /// Stable machine-readable transform code suitable for aggregation.
    fn code(&self) -> &'static str;

    /// Apply this transform to a paired unit.
    fn apply_pair<'a>(
        &mut self,
        pair: RecordPair<'a>,
        arena: &'a TransformArena,
    ) -> Result<PairTransformResult<'a>>;

    /// Apply this transform to a single unit.
    fn apply_single<'a>(
        &mut self,
        record: RecordView<'a>,
        _arena: &'a TransformArena,
    ) -> Result<PairTransformResult<'a>> {
        Ok(PairTransformResult::Single {
            record,
            applied: false,
        })
    }
}

/// Result of applying one transform.
pub(crate) struct TransformResult<'a> {
    /// The resulting record view.
    pub record: RecordView<'a>,
    /// Whether the transform materially changed the record.
    pub applied: bool,
}

/// Outcome of applying one execution step to an active unit.
pub(crate) enum StepOutcome<'a> {
    /// Continue execution with the returned unit.
    Continue(ActiveUnit<'a>),
    /// Stop execution and return the terminal outcome.
    Stop(ExecutionOutcome<'a>),
}

/// Execution state for one input. Only the coordinator can publish observations.
pub(crate) struct StepContext<'a, 'observer> {
    arena: &'a TransformArena,
    reporting: Reporting<'observer>,
    orphan_policy: OrphanPolicy,
    rejection_count: usize,
}

impl StepContext<'_, '_> {
    fn record(&mut self, observation: Observation) -> Result<()> {
        self.reporting.record(observation)
    }

    fn record_rejection(&mut self, code: &'static str) -> Result<()> {
        self.record_rejection_for(code, 1)
    }

    fn record_rejection_for(&mut self, code: &'static str, records: u64) -> Result<()> {
        self.record(Observation::Rejected(code, records))?;
        self.rejection_count += 1;
        Ok(())
    }

    fn record_transform(&mut self, code: &'static str) -> Result<()> {
        self.record(Observation::Transformed(code))
    }

    fn outcome<'a>(&self, emitted: EmittedUnit<'a>) -> ExecutionOutcome<'a> {
        ExecutionOutcome {
            emitted,
            rejection_count: self.rejection_count,
        }
    }
}

/// Internal step stored by executable plans.
pub(crate) trait ExecutionStep: Send {
    /// Stable operation code.
    fn code(&self) -> &'static str;
    /// Apply this step to an active execution unit.
    fn apply<'a>(
        &mut self,
        unit: ActiveUnit<'a>,
        context: &mut StepContext<'a, '_>,
    ) -> Result<StepOutcome<'a>>;
}

/// Sink for units emitted synchronously by a read-set worker.
pub(crate) trait ActiveUnitSink {
    /// Process a unit before its borrowed storage can be reused.
    fn emit_unit(&mut self, unit: ActiveUnit<'_>) -> Result<()>;
}

/// A prepared, one-shot read-set worker. Retained units must be owned by the worker.
/// Workers must propagate downstream errors. Definitions are reusable; building a plan creates
/// independent workers. Emissions continue through the remaining plan, both during ingestion
/// and successful EOF finalization. Cleanup on error must not emit more units.
pub(crate) trait ReadSetTransform: Send + 'static {
    /// Stable operation code.
    fn code(&self) -> &'static str;
    /// Consume a borrowed input, owning any data retained after this call.
    fn ingest(&mut self, unit: ActiveUnit<'_>, downstream: &mut dyn ActiveUnitSink) -> Result<()>;
    /// Finish at verified EOF, checking control at cooperative deferred-work boundaries.
    /// On failure the remaining workers are dropped, not finished.
    fn finish(
        self: Box<Self>,
        downstream: &mut dyn ActiveUnitSink,
        control: &RunControl,
    ) -> Result<()>;
}

enum LogicalPlanItem {
    PerUnit(Arc<dyn PrepareExecutionStep>),
    ReadSet(Box<dyn PrepareExecutionStep<dyn ReadSetTransform>>),
}

/// Execution-unit counts returned only after the complete plan drains successfully.
///
/// A single or an intact pair each counts as one unit. These counts do not classify rejections;
/// arbitrary operations may expand or change the cardinality of their units.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct ReadSetStats {
    /// Units successfully accepted by this worker.
    pub ingested: u64,
    /// Reads successfully accepted by this worker.
    pub ingested_reads: u64,
    /// Units emitted before downstream filtering or transformation.
    pub emitted: u64,
    /// Reads emitted before downstream processing.
    pub emitted_reads: u64,
}

/// Bridge from reusable operation definitions to owned execution state.
///
/// Each preparation creates fresh mutable state. Immutable resources may be shared, but the
/// returned worker must not borrow this definition. Preparation must leave the definition reusable
/// on both success and failure. Workers need only be `Send`, not `Sync`.
pub(crate) trait PrepareExecutionStep<T: ?Sized = dyn ExecutionStep>:
    Send + Sync + 'static
{
    /// Prepare one independent execution instance, releasing partial resources on failure.
    fn prepare(&self) -> Result<Box<T>>;

    /// Opt in only if fresh workers preserve decisions and errors across any
    /// partition. Preparation and evaluation must have no external effects,
    /// even if the caller discards a speculative result.
    fn independent(&self) -> bool {
        false
    }
}

/// Reusable preprocessing plan definitions.
pub(crate) struct Plan {
    definitions: Vec<LogicalPlanItem>,
    policy: OrphanPolicy,
}

impl Plan {
    /// Construct an empty plan.
    pub fn new() -> Self {
        Self {
            definitions: Vec::new(),
            policy: OrphanPolicy::default(),
        }
    }
}

/// Fluent composition and building of reusable plan definitions.
pub(crate) trait BuildPlan: Sized {
    /// Executable plan produced by this builder.
    type Plan: Execute;

    /// Append one operation to the plan.
    fn step<O>(self, op: O) -> Self
    where
        O: PrepareExecutionStep;

    /// Append one whole-read-set transform to the plan.
    fn read_set_transform<T>(self, transform: T) -> Self
    where
        T: PrepareExecutionStep<dyn ReadSetTransform>;

    /// Set the orphan policy used by paired execution.
    fn orphan_policy(self, policy: OrphanPolicy) -> Self;

    /// Build an independent executable plan without consuming its definition.
    fn build(&self) -> Result<Self::Plan>;
}

impl BuildPlan for Plan {
    type Plan = ExecutablePlan;

    fn step<O: PrepareExecutionStep>(mut self, op: O) -> Self {
        self.definitions
            .push(LogicalPlanItem::PerUnit(Arc::new(op)));
        self
    }

    fn read_set_transform<T: PrepareExecutionStep<dyn ReadSetTransform>>(
        mut self,
        transform: T,
    ) -> Self {
        self.definitions
            .push(LogicalPlanItem::ReadSet(Box::new(transform)));
        self
    }

    fn orphan_policy(mut self, policy: OrphanPolicy) -> Self {
        self.policy = policy;
        self
    }

    fn build(&self) -> Result<ExecutablePlan> {
        let mut plan = ExecutablePlan::new(self.policy);
        let mut tail = &mut plan;

        for (index, definition) in self.definitions.iter().enumerate() {
            let id = StageId::new(index);

            match definition {
                LogicalPlanItem::PerUnit(definition) => {
                    let step = PreparedStep::new(id, definition.as_ref())?;
                    tail.worker.steps.push(step);
                }
                LogicalPlanItem::ReadSet(definition) => {
                    let boundary = tail.boundary.insert(Box::new(ReadSetStage {
                        id,
                        worker: definition.prepare()?,
                        downstream: ExecutablePlan::new(self.policy),
                    }));

                    tail = &mut boundary.downstream;
                }
            }
        }

        // Only the initial segment receives independent input. Later steps
        // always run as part of an ordered read-set continuation.
        let initial = self.definitions.iter().map_while(|item| match item {
            LogicalPlanItem::PerUnit(definition) => Some(definition),
            LogicalPlanItem::ReadSet(_) => None,
        });
        if initial.clone().all(|definition| definition.independent()) {
            plan.factories = plan
                .worker
                .steps
                .iter()
                .zip(initial)
                .map(|(step, definition)| (step.id, Arc::clone(definition)))
                .collect();
        }
        Ok(plan)
    }
}

/// Shared final execution result for single-read and paired-read execution.
pub(crate) struct ExecutionOutcome<'a> {
    emitted: EmittedUnit<'a>,
    rejection_count: usize,
}

impl<'a> ExecutionOutcome<'a> {
    /// Return the emitted unit.
    pub fn emitted_unit(&self) -> EmittedUnit<'a> {
        self.emitted
    }

    /// Iterate over records that should be emitted.
    pub fn emitted(&self) -> impl Iterator<Item = RecordView<'a>> {
        let records = match self.emitted {
            EmittedUnit::None => [None, None],
            EmittedUnit::Single(record) => [Some(record), None],
            EmittedUnit::Pair(pair) => [Some(pair.left()), Some(pair.right())],
        };
        records.into_iter().flatten()
    }

    /// Count retained rejection reasons.
    pub fn rejection_count(&self) -> usize {
        self.rejection_count
    }
}

/// Trait for outputs that can consume a full plan execution outcome.
pub(crate) trait UnitOutput {
    /// Write the emitted records in one outcome and update output counters.
    fn write_outcome(
        &mut self,
        outcome: &ExecutionOutcome<'_>,
        observer: &mut RunObserver,
    ) -> Result<()>;
}

/// Execute borrowed units through a plan and finish its deferred work.
///
/// Implementations must consume output views synchronously and own any input retained between
/// calls. Observer-association errors occur before execution and permit correcting the caller.
/// Once execution starts, an error permanently prevents further work, including semantic finishing.
/// Dropping a plan releases resources without emitting buffered units.
pub(crate) trait Execute {
    /// Bind this execution to an observer once before reading input.
    /// Built-in plans initialize stage observations; custom executors may leave them unavailable.
    fn bind(&mut self, _observer: &mut RunObserver) -> Result<()> {
        Ok(())
    }

    /// Execute one unit, synchronously delivering zero or more completed outcomes.
    fn execute(
        &mut self,
        unit: ActiveUnit<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()>;

    /// Finish deferred work after verified EOF, returning boundary counts only on success.
    fn finish(
        self,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<Vec<ReadSetStats>>;

    /// Execute a batch in order, stopping at its first error without finishing the plan.
    #[allow(
        dead_code,
        reason = "provided for batch callers; CLI parsers lend one unit at a time"
    )]
    fn execute_batch<'unit, I>(
        &mut self,
        units: I,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()>
    where
        Self: Sized,
        I: IntoIterator<Item = ActiveUnit<'unit>>,
    {
        for unit in units {
            self.execute(unit, observer, output)?;
        }
        Ok(())
    }
}

/// Storage is prepared before split-file startup and can outlive batch evaluation.
pub(crate) type RunPool = Arc<OnceLock<Arc<rayon::ThreadPool>>>;

/// The built-in executable plan, owning ordinary steps, scratch, and set boundaries.
pub(crate) struct ExecutablePlan {
    pub(crate) sort_pool: Option<RunPool>,
    worker: Worker,
    factories: Vec<(StageId, Arc<dyn PrepareExecutionStep>)>,
    arena: TransformArena,
    failed: bool,
    boundary: Option<Box<ReadSetStage>>,
    observer_id: Option<Arc<()>>,
}

struct PreparedStep {
    id: StageId,
    operation: Box<dyn ExecutionStep>,
}

impl PreparedStep {
    fn new(id: StageId, definition: &dyn PrepareExecutionStep) -> Result<Self> {
        Ok(Self {
            id,
            operation: definition.prepare()?,
        })
    }
}

struct ReadSetStage {
    id: StageId,
    worker: Box<dyn ReadSetTransform>,
    downstream: ExecutablePlan,
}

impl ExecutablePlan {
    fn new(policy: OrphanPolicy) -> Self {
        Self {
            worker: Worker {
                steps: Vec::new(),
                policy,
                control: RunControl::default(),
            },
            sort_pool: None,
            factories: Vec::new(),
            arena: TransformArena::new(),
            failed: false,
            boundary: None,
            observer_id: None,
        }
    }

    /// Install one shared cancellation control across every downstream continuation.
    pub(crate) fn with_control(mut self, control: &RunControl) -> Self {
        let mut tail = &mut self;

        loop {
            tail.worker.control = control.clone();

            let Some(stage) = &mut tail.boundary else {
                break;
            };

            tail = &mut stage.downstream;
        }

        self
    }

    fn ensure_healthy(&self) -> Result<()> {
        if self.failed {
            return Err(InternalError::PlanInvariant {
                detail: "execution already failed".to_owned(),
            }
            .into());
        }
        Ok(())
    }

    fn ensure_observer(&self, observer: &RunObserver) -> Result<()> {
        let observer_id =
            self.observer_id
                .as_ref()
                .ok_or_else(|| InternalError::PlanInvariant {
                    detail:
                        "cannot execute an uninitialized plan: call bind before processing input"
                            .to_owned(),
                })?;

        observer.check_plan(observer_id)
    }
}

impl Execute for ExecutablePlan {
    fn bind(&mut self, observer: &mut RunObserver) -> Result<()> {
        self.ensure_healthy()?;

        if self.observer_id.is_some() {
            return Err(InternalError::PlanInvariant {
                detail: "cannot initialize this execution twice: build a fresh execution for another run"
                    .to_owned(),
            }.into());
        }

        let mut stages = Vec::new();
        let mut tail = &*self;

        loop {
            stages.extend(
                tail.worker
                    .steps
                    .iter()
                    .map(|step| StageSummary::new(step.id, step.operation.code())),
            );

            let Some(boundary) = &tail.boundary else {
                break;
            };

            stages.push(StageSummary::new(boundary.id, boundary.worker.code()));
            tail = &boundary.downstream;
        }

        self.observer_id = Some(observer.start_plan(stages)?);
        Ok(())
    }
    fn execute(
        &mut self,
        unit: ActiveUnit<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()> {
        self.ensure_healthy()?;
        self.ensure_observer(observer)?;
        self.execute_bound(unit, observer, output)
    }

    fn finish(
        mut self,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<Vec<ReadSetStats>> {
        self.ensure_healthy()?;
        self.ensure_observer(observer)?;
        let mut counts = Vec::new();
        loop {
            self.ensure_healthy()?;
            self.failed = true;
            self.worker.control.check()?;

            let Some(boundary) = self.boundary.take() else {
                observer.mark_drained()?;
                return Ok(counts);
            };
            let ReadSetStage {
                id,
                worker,
                mut downstream,
            } = *boundary;
            let mut sink = ReadSetOutput {
                stage: id,
                downstream: &mut downstream,
                observer,
                output,
            };
            worker.finish(&mut sink, &self.worker.control)?;
            self.worker.control.check()?;

            let stage = observer.stage(id)?;
            counts.push(ReadSetStats {
                ingested: stage.entered().units(),
                ingested_reads: stage.entered().records(),
                emitted: stage.emitted().units(),
                emitted_reads: stage.emitted().records(),
            });
            self = downstream;
        }
    }
}

/// One ordered change to the run. Entry and emission are separately fallible:
/// e.g. a transform can fail after changing its first mate but before emission.
#[derive(Clone, Copy)]
enum Observation {
    Entered(StageId, RecordCounts),
    Emitted(StageId, RecordCounts),
    Rejected(&'static str, u64),
    Transformed(&'static str),
    Suppressed,
}

impl Observation {
    fn apply(self, observer: &mut RunObserver) -> Result<()> {
        match self {
            Self::Entered(id, counts) => observer.stage_entered(id, counts)?,
            Self::Emitted(id, counts) => observer.stage_emitted(id, counts)?,
            Self::Rejected(code, records) => observer.record_rejected(code, records)?,
            Self::Transformed(code) => observer.record_transform(code),
            Self::Suppressed => observer.reads_suppressed += 1,
        }
        Ok(())
    }
}

enum Decision<'a> {
    Stop(ExecutionOutcome<'a>),
    Forward(ActiveUnit<'a>, usize),
}

/// Only ordered execution has access to the observer and output.
struct Destination<'a> {
    boundary: Option<&'a mut ReadSetStage>,
    observer: &'a mut RunObserver,
    output: &'a mut dyn UnitOutput,
    control: &'a RunControl,
}

impl Destination<'_> {
    fn deliver(&mut self, decision: Decision<'_>) -> Result<()> {
        self.control.check()?;
        let outcome = match (decision, self.boundary.as_deref_mut()) {
            (Decision::Stop(outcome), _) => outcome,
            (Decision::Forward(unit, _), Some(stage)) => {
                self.observer.stage_entered(stage.id, unit.counts()?)?;
                let mut sink = ReadSetOutput {
                    stage: stage.id,
                    downstream: &mut stage.downstream,
                    observer: self.observer,
                    output: self.output,
                };
                stage.worker.ingest(unit, &mut sink)?;
                return self.control.check();
            }
            (Decision::Forward(unit, rejection_count), None) => {
                let emitted = match unit {
                    ActiveUnit::Single(record) => EmittedUnit::Single(record),
                    ActiveUnit::Pair(pair) => EmittedUnit::Pair(pair),
                };
                ExecutionOutcome {
                    emitted,
                    rejection_count,
                }
            }
        };
        self.output.write_outcome(&outcome, self.observer)
    }
}

impl ExecutablePlan {
    fn execute_bound(
        &mut self,
        unit: ActiveUnit<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()> {
        self.ensure_healthy()?;
        self.failed = true;
        self.worker.control.check()?;
        self.arena.reset();
        let decision = self
            .worker
            .evaluate(unit, &self.arena, Reporting::Immediate(observer))?;
        let mut destination = Destination {
            boundary: self.boundary.as_deref_mut(),
            observer,
            output,
            control: &self.worker.control,
        };
        destination.deliver(decision)?;
        self.failed = false;
        Ok(())
    }
}

/// Counts a worker's emissions before executing its downstream continuation.
struct ReadSetOutput<'a> {
    stage: StageId,
    downstream: &'a mut ExecutablePlan,
    observer: &'a mut RunObserver,
    output: &'a mut dyn UnitOutput,
}

impl ActiveUnitSink for ReadSetOutput<'_> {
    fn emit_unit(&mut self, unit: ActiveUnit<'_>) -> Result<()> {
        self.observer.stage_emitted(self.stage, unit.counts()?)?;
        self.downstream
            .execute_bound(unit, self.observer, self.output)
    }
}

impl Drop for ExecutablePlan {
    fn drop(&mut self) {
        // Detach descendants before dropping each boundary; never drain workers during cleanup.
        while let Some(mut boundary) = self.boundary.take() {
            self.boundary = boundary.downstream.boundary.take();
        }
    }
}

#[cfg(test)]
mod tests;
