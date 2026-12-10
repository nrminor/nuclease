//! Logical authoring and execution substrate for streaming preprocessing plans.

use std::sync::Arc;

use bumpalo::Bump;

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

/// Scratch arena reused across execution of one single record or one pair.
///
/// The same arena is reset after an execution unit has been fully processed and emitted or
/// rejected.
pub(crate) struct TransformArena {
    bump: Bump,
}

impl TransformArena {
    /// Construct an empty reusable transform arena.
    pub fn new() -> Self {
        Self { bump: Bump::new() }
    }

    /// Reset the arena after an execution unit has been fully processed.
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

/// Mutable execution context shared by runtime steps for one execution unit.
pub(crate) struct StepContext<'a, 'observer> {
    arena: &'a TransformArena,
    observer: &'observer mut RunObserver,
    orphan_policy: OrphanPolicy,
    rejection_count: usize,
}

impl StepContext<'_, '_> {
    fn record_rejection(&mut self, code: &'static str) {
        self.record_rejection_for(code, 1);
    }

    fn record_rejection_for(&mut self, code: &'static str, records: usize) {
        for _ in 0..records {
            self.observer.record_rejected(code);
        }
        self.rejection_count += 1;
    }

    fn record_transform(&mut self, code: &'static str) {
        self.observer.record_transform(code);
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
    PerUnit(Box<dyn PrepareExecutionStep>),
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

/// Internal wrapper that turns a filter operation into a runtime step.
pub(crate) struct FilterStep<F>(pub(crate) F);

impl<F> ExecutionStep for FilterStep<F>
where
    F: ReadFilter,
{
    fn code(&self) -> &'static str {
        self.0.code()
    }

    fn apply<'a>(
        &mut self,
        unit: ActiveUnit<'a>,
        context: &mut StepContext<'a, '_>,
    ) -> Result<StepOutcome<'a>> {
        Ok(match unit {
            ActiveUnit::Single(record) => match self.0.evaluate(&record) {
                Ok(()) => StepOutcome::Continue(ActiveUnit::Single(record)),
                Err(reason) => {
                    context.record_rejection(reason.code());
                    StepOutcome::Stop(context.outcome(EmittedUnit::None))
                }
            },
            ActiveUnit::Pair(pair) => apply_filter_to_pair(&mut self.0, pair, context),
        })
    }
}

fn apply_filter_to_pair<'a, F>(
    filter: &mut F,
    pair: RecordPair<'a>,
    context: &mut StepContext<'a, '_>,
) -> StepOutcome<'a>
where
    F: ReadFilter,
{
    let (left, right) = match filter.evaluate_pair(&pair) {
        PairRelation::WholePair(Ok(())) => return StepOutcome::Continue(ActiveUnit::Pair(pair)),
        PairRelation::WholePair(Err(reason)) => {
            context.record_rejection_for(reason.code(), 2);
            return StepOutcome::Stop(context.outcome(EmittedUnit::None));
        }
        PairRelation::PerMate { left, right } => {
            (left.map_err(|r| r.code()), right.map_err(|r| r.code()))
        }
    };

    match (left, right) {
        (Ok(()), Ok(())) => StepOutcome::Continue(ActiveUnit::Pair(pair)),
        (Err(left_reason), Ok(())) => {
            context.record_rejection(left_reason);
            match context.orphan_policy {
                OrphanPolicy::DropPair => {
                    context.observer.reads_suppressed += 1;
                    StepOutcome::Stop(context.outcome(EmittedUnit::None))
                }
                OrphanPolicy::EmitOrphan => StepOutcome::Continue(ActiveUnit::Single(pair.right())),
            }
        }
        (Ok(()), Err(right_reason)) => {
            context.record_rejection(right_reason);
            match context.orphan_policy {
                OrphanPolicy::DropPair => {
                    context.observer.reads_suppressed += 1;
                    StepOutcome::Stop(context.outcome(EmittedUnit::None))
                }
                OrphanPolicy::EmitOrphan => StepOutcome::Continue(ActiveUnit::Single(pair.left())),
            }
        }
        (Err(left_reason), Err(right_reason)) => {
            context.record_rejection(left_reason);
            context.record_rejection(right_reason);
            StepOutcome::Stop(context.outcome(EmittedUnit::None))
        }
    }
}

/// Internal wrapper that turns a transform operation into a runtime step.
pub(crate) struct TransformStep<T>(pub(crate) T);

impl<T> ExecutionStep for TransformStep<T>
where
    T: ReadTransform,
{
    fn code(&self) -> &'static str {
        self.0.code()
    }

    fn apply<'a>(
        &mut self,
        unit: ActiveUnit<'a>,
        context: &mut StepContext<'a, '_>,
    ) -> Result<StepOutcome<'a>> {
        let code = self.0.code();
        let mut map_one = |record| {
            let result = self.0.apply(record, context.arena)?;
            if result.applied {
                context.record_transform(code);
            }
            Ok(result.record)
        };

        Ok(StepOutcome::Continue(unit.try_map_records(&mut map_one)?))
    }
}

/// Internal wrapper that turns a pair-aware transform into a runtime step.
pub(crate) struct PairTransformStep<T>(pub(crate) T);

impl<T> ExecutionStep for PairTransformStep<T>
where
    T: PairTransform,
{
    fn code(&self) -> &'static str {
        self.0.code()
    }

    fn apply<'a>(
        &mut self,
        unit: ActiveUnit<'a>,
        context: &mut StepContext<'a, '_>,
    ) -> Result<StepOutcome<'a>> {
        let cardinality = match unit {
            ActiveUnit::Single(_) => 1,
            ActiveUnit::Pair(_) => 2,
        };
        let result = match unit {
            ActiveUnit::Single(record) => self.0.apply_single(record, context.arena)?,
            ActiveUnit::Pair(pair) => self.0.apply_pair(pair, context.arena)?,
        };

        Ok(match result {
            PairTransformResult::Pair { pair, applied } => {
                if applied {
                    context.record_transform(self.0.code());
                }
                StepOutcome::Continue(ActiveUnit::Pair(pair))
            }
            PairTransformResult::Single { record, applied } => {
                if applied {
                    context.record_transform(self.0.code());
                }
                StepOutcome::Continue(ActiveUnit::Single(record))
            }
            PairTransformResult::Drop { reason } => {
                context.record_rejection_for(reason, cardinality);
                StepOutcome::Stop(context.outcome(EmittedUnit::None))
            }
        })
    }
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
            .push(LogicalPlanItem::PerUnit(Box::new(op)));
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
                    tail.steps.push(PreparedStep {
                        id,
                        worker: definition.prepare()?,
                    });
                }
                LogicalPlanItem::ReadSet(definition) => {
                    let boundary = tail.boundary.insert(Box::new(ReadSetStage {
                        id,
                        worker: definition.prepare()?,
                        downstream: ExecutablePlan::new(tail.policy),
                    }));

                    tail = &mut boundary.downstream;
                }
            }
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

/// The built-in executable plan, owning ordinary steps, scratch, and set boundaries.
pub(crate) struct ExecutablePlan {
    steps: Vec<PreparedStep>,
    arena: TransformArena,
    policy: OrphanPolicy,
    failed: bool,
    control: RunControl,
    boundary: Option<Box<ReadSetStage>>,
    observer_id: Option<Arc<()>>,
}

struct PreparedStep {
    id: StageId,
    worker: Box<dyn ExecutionStep>,
}

struct ReadSetStage {
    id: StageId,
    worker: Box<dyn ReadSetTransform>,
    downstream: ExecutablePlan,
}

impl ExecutablePlan {
    fn new(policy: OrphanPolicy) -> Self {
        Self {
            steps: Vec::new(),
            arena: TransformArena::new(),
            policy,
            failed: false,
            control: RunControl::default(),
            boundary: None,
            observer_id: None,
        }
    }

    /// Install one shared cancellation control across every downstream continuation.
    pub(crate) fn with_control(mut self, control: &RunControl) -> Self {
        let mut tail = &mut self;

        loop {
            tail.control = control.clone();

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
                tail.steps
                    .iter()
                    .map(|step| StageSummary::new(step.id, step.worker.code())),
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
            self.control.check()?;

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
            worker.finish(&mut sink, &self.control)?;
            self.control.check()?;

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

impl ExecutablePlan {
    fn execute_bound(
        &mut self,
        unit: ActiveUnit<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<()> {
        self.ensure_healthy()?;
        self.failed = true; // Every early error or unwind leaves execution poisoned.
        self.control.check()?;

        self.arena.reset();
        let mut context = StepContext {
            arena: &self.arena,
            observer,
            orphan_policy: self.policy,
            rejection_count: 0,
        };
        let mut unit = unit;
        for step in &mut self.steps {
            self.control.check()?;

            context.observer.stage_entered(step.id, unit.counts()?)?;
            match step.worker.apply(unit, &mut context)? {
                StepOutcome::Continue(next) => {
                    context.observer.stage_emitted(step.id, next.counts()?)?;
                    unit = next;
                }
                StepOutcome::Stop(outcome) => {
                    context
                        .observer
                        .stage_emitted(step.id, outcome.emitted_unit().counts()?)?;
                    self.control.check()?;
                    output.write_outcome(&outcome, context.observer)?;
                    self.failed = false;
                    return Ok(());
                }
            }
        }

        self.control.check()?;

        if let Some(stage) = &mut self.boundary {
            context.observer.stage_entered(stage.id, unit.counts()?)?;
            let mut sink = ReadSetOutput {
                stage: stage.id,
                downstream: &mut stage.downstream,
                observer: context.observer,
                output,
            };
            stage.worker.ingest(unit, &mut sink)?;
            self.control.check()?;
        } else {
            let emitted = match unit {
                ActiveUnit::Single(record) => EmittedUnit::Single(record),
                ActiveUnit::Pair(pair) => EmittedUnit::Pair(pair),
            };
            output.write_outcome(&context.outcome(emitted), context.observer)?;
        }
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
mod tests {
    use super::{
        ActiveUnitSink, BuildPlan, ExecutablePlan, Execute, ExecutionOutcome, FilterStep,
        OrphanPolicy, PairRelation, Plan, PrepareExecutionStep, ReadFilter, ReadSetTransform,
        ReadTransform, RecordPair, RejectionReason, RunControl, TransformArena, TransformResult,
        TransformStep, UnitOutput,
    };
    use crate::{
        error::{InternalError, RunError},
        filter::MinLengthFilter,
        observer::{RunObserver, StageId},
        quality::QualityTrim,
        record::{RecordCounts, RecordView},
    };
    use color_eyre::eyre::Result;
    use std::{
        cell::Cell,
        sync::{
            Arc, Mutex,
            atomic::{AtomicUsize, Ordering},
        },
    };

    // Test callbacks implement the same completed-outcome contract as production outputs.
    impl<F> UnitOutput for F
    where
        F: FnMut(&ExecutionOutcome<'_>, &mut RunObserver) -> crate::error::Result<()>,
    {
        fn write_outcome(
            &mut self,
            outcome: &ExecutionOutcome<'_>,
            observer: &mut RunObserver,
        ) -> crate::error::Result<()> {
            self(outcome, observer)
        }
    }

    #[test]
    fn transform_errors_preserve_entries_without_emitting_or_counting_rejections()
    -> crate::error::Result<()> {
        let mut plan = Plan::new().step(QualityTrim::new(20)).build()?;
        let mut observer = RunObserver::new("transform failure test".to_owned());
        plan.bind(&mut observer)?;
        let outputs = Cell::new(0);
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            outputs.set(outputs.get() + 1);
            Ok(())
        };

        let error = plan
            .execute(
                super::ActiveUnit::Single(RecordView::new(b"malformed", b"ACGT", b"I")),
                &mut observer,
                &mut output,
            )
            .expect_err("a transform must propagate unequal record lengths as an execution error");
        assert!(matches!(
            error,
            RunError::Internal(InternalError::ReplacementLength {
                sequence_len: 4,
                quality_len: 1,
                ..
            })
        ));
        assert_eq!(outputs.get(), 0);
        assert_eq!(observer.reads_rejected, 0);
        assert!(observer.transform_counts.is_empty());
        let stage = observer.stage(StageId::new(0))?;
        assert_eq!(stage.entered(), RecordCounts::single(4)?);
        assert_eq!(stage.emitted(), RecordCounts::default());
        assert!(plan.finish(&mut observer, &mut output).is_err());
        assert!(
            !observer
                .plan()
                .expect("failed execution must retain its initialized observations")
                .drained()
        );

        Ok(())
    }

    #[derive(Debug)]
    struct TooShort;

    impl RejectionReason for TooShort {
        fn code(&self) -> &'static str {
            "too_short"
        }
    }

    struct MinLength {
        min_length: usize,
    }

    impl MinLength {
        fn new(min_length: usize) -> Self {
            Self { min_length }
        }
    }

    impl ReadFilter for MinLength {
        fn code(&self) -> &'static str {
            "min_length"
        }

        type Reason = TooShort;

        fn evaluate(&mut self, record: &RecordView<'_>) -> Result<(), Self::Reason> {
            if record.sequence().len() < self.min_length {
                Err(TooShort)
            } else {
                Ok(())
            }
        }
    }

    impl PrepareExecutionStep for MinLength {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(FilterStep(Self::new(self.min_length))))
        }
    }

    struct TrimPrefix {
        amount: usize,
    }

    impl TrimPrefix {
        fn new(amount: usize) -> Self {
            Self { amount }
        }
    }

    impl ReadTransform for TrimPrefix {
        fn code(&self) -> &'static str {
            "trim_prefix"
        }

        fn apply<'a>(
            &self,
            record: RecordView<'a>,
            _arena: &'a TransformArena,
        ) -> crate::error::Result<TransformResult<'a>> {
            Ok(TransformResult {
                record: record.with_sequence_and_quality(
                    &record.sequence()[self.amount..],
                    &record.quality()[self.amount..],
                )?,
                applied: true,
            })
        }
    }

    impl PrepareExecutionStep for TrimPrefix {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(TransformStep(Self::new(self.amount))))
        }
    }

    struct FakeReadSetTransform;

    impl PrepareExecutionStep<dyn ReadSetTransform> for FakeReadSetTransform {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(Self))
        }
    }

    impl ReadSetTransform for FakeReadSetTransform {
        fn code(&self) -> &'static str {
            "fake_read_set"
        }

        fn ingest(
            &mut self,
            _unit: super::ActiveUnit<'_>,
            _output: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            Ok(())
        }
        fn finish(
            self: Box<Self>,
            _output: &mut dyn ActiveUnitSink,
            _control: &RunControl,
        ) -> crate::error::Result<()> {
            Ok(())
        }
    }

    fn record(sequence: &'static [u8]) -> RecordView<'static> {
        let quality = match sequence.len() {
            6 => b"IIIIII".as_slice(),
            _ => b"IIII".as_slice(),
        };
        RecordView::new(b"read1", sequence, quality)
    }

    fn pair(left: &'static [u8], right: &'static [u8]) -> RecordPair<'static> {
        RecordPair::try_new(record(left).into(), record(right).into())
            .expect("test records should form a valid pair")
    }

    struct TrackedWorker(Arc<AtomicUsize>);
    impl Drop for TrackedWorker {
        fn drop(&mut self) {
            self.0.fetch_add(1, Ordering::SeqCst);
        }
    }
    impl super::ExecutionStep for TrackedWorker {
        fn code(&self) -> &'static str {
            "tracked_worker"
        }

        fn apply<'a>(
            &mut self,
            unit: super::ActiveUnit<'a>,
            _context: &mut super::StepContext<'a, '_>,
        ) -> crate::error::Result<super::StepOutcome<'a>> {
            Ok(super::StepOutcome::Continue(unit))
        }
    }
    impl ReadSetTransform for TrackedWorker {
        fn code(&self) -> &'static str {
            "tracked"
        }
        fn ingest(
            &mut self,
            _unit: super::ActiveUnit<'_>,
            _output: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            Ok(())
        }
        fn finish(
            self: Box<Self>,
            _output: &mut dyn ActiveUnitSink,
            _control: &RunControl,
        ) -> crate::error::Result<()> {
            Ok(())
        }
    }
    struct TrackedDefinition {
        drops: Arc<AtomicUsize>,
        fail: bool,
    }
    impl TrackedDefinition {
        fn worker(&self) -> crate::error::Result<TrackedWorker> {
            let worker = TrackedWorker(Arc::clone(&self.drops));
            if self.fail {
                return Err(InternalError::PlanInvariant {
                    detail: "prepare failure".to_owned(),
                }
                .into());
            }
            Ok(worker)
        }
    }
    impl PrepareExecutionStep for TrackedDefinition {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(self.worker()?))
        }
    }
    impl PrepareExecutionStep<dyn ReadSetTransform> for TrackedDefinition {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(self.worker()?))
        }
    }

    #[test]
    fn repeated_preparation_failures_clean_up_both_stage_kinds() {
        for fail_read_set in [false, true] {
            let drops = Arc::new(AtomicUsize::new(0));
            let definition = |fail| TrackedDefinition {
                drops: Arc::clone(&drops),
                fail,
            };
            let plan = if fail_read_set {
                Plan::new()
                    .step(definition(false))
                    .read_set_transform(definition(true))
                    .step(definition(false))
            } else {
                Plan::new()
                    .read_set_transform(definition(false))
                    .step(definition(true))
                    .read_set_transform(definition(false))
            };
            for attempt in 1..=2 {
                assert!(
                    matches!(plan.build(), Err(RunError::Internal(InternalError::PlanInvariant { detail })) if detail == "prepare failure")
                );
                assert_eq!(drops.load(Ordering::SeqCst), attempt * 2);
            }
        }
    }

    #[test]
    fn plan_accumulates_steps_and_builds() {
        let _plan = Plan::new()
            .step(MinLength::new(4))
            .step(TrimPrefix::new(1))
            .build()
            .expect("logical operations should prepare");
    }

    #[test]
    fn built_executable_plans_outlive_the_reusable_logical_plan() {
        let recipe = Plan::new().step(TrimPrefix::new(1)).step(MinLength::new(3));
        let mut first = recipe.build().expect("first execution should prepare");
        let mut second = recipe.build().expect("second execution should prepare");
        drop(recipe);

        for execution in [&mut first, &mut second] {
            let mut observer = RunObserver::new("test".to_owned());
            execution
                .bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let calls = Cell::new(0);
            execution
                .execute(
                    super::ActiveUnit::Single(record(b"ACGT")),
                    &mut observer,
                    &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                        calls.set(calls.get() + 1);
                        let sequences = outcome
                            .emitted()
                            .map(|record| record.sequence())
                            .collect::<Vec<_>>();
                        assert_eq!(sequences, [b"CGT".as_slice()]);
                        assert_eq!(observer.reads_rejected, 0);
                        assert_eq!(observer.transform_counts["trim_prefix"], 1);
                        Ok(())
                    },
                )
                .expect("ingest");
            assert_eq!(calls.get(), 1);
        }
    }

    #[test]
    fn build_groups_adjacent_per_unit_steps_around_read_set_transforms() {
        let plan = Plan::new()
            .step(MinLength::new(4))
            .step(TrimPrefix::new(1))
            .read_set_transform(FakeReadSetTransform)
            .step(MinLength::new(3))
            .build()
            .expect("all stages should prepare");

        assert_eq!(plan.steps.len(), 2);
        let downstream = &plan.boundary.as_ref().expect("boundary").downstream;
        assert_eq!(downstream.steps.len(), 1);
        assert!(downstream.boundary.is_none());
    }

    #[test]
    fn ordinary_steps_share_one_execution() {
        let plan = Plan::new()
            .step(MinLength::new(4))
            .step(TrimPrefix::new(1))
            .build()
            .expect("streaming operations should prepare");

        assert_eq!(plan.steps.len(), 2);
        assert!(plan.boundary.is_none());
    }

    #[test]
    fn unified_execution_accepts_read_set_transforms() {
        let mut plan = Plan::new()
            .read_set_transform(FakeReadSetTransform)
            .build()
            .expect("prepare");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut terminal = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
        plan.execute(
            super::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut terminal,
        )
        .expect("ingest");
        assert_eq!(
            plan.finish(&mut observer, &mut terminal).expect("finish"),
            [super::ReadSetStats {
                ingested: 1,
                ingested_reads: 1,
                emitted: 0,
                emitted_reads: 0,
            }]
        );
    }

    #[test]
    fn single_execution_rejects_record_when_filter_fails() {
        let mut plan = Plan::new()
            .step(MinLength::new(6))
            .build()
            .expect("filter should prepare");

        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let calls = Cell::new(0);
        plan.execute(
            super::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                calls.set(calls.get() + 1);
                assert_eq!(outcome.emitted().count(), 0);
                assert_eq!(outcome.rejection_count(), 1);
                assert_eq!(observer.rejection_counts.get("too_short"), Some(&1));
                Ok(())
            },
        )
        .expect("ingest");
        assert_eq!(calls.get(), 1);
    }

    #[test]
    fn single_execution_applies_transform_in_order() {
        let mut plan = Plan::new()
            .step(TrimPrefix::new(1))
            .build()
            .expect("transform should prepare");

        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let calls = Cell::new(0);
        plan.execute(
            super::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut |outcome: &ExecutionOutcome<'_>, _observer: &mut RunObserver| {
                calls.set(calls.get() + 1);
                assert_eq!(outcome.emitted().count(), 1);
                assert_eq!(
                    outcome
                        .emitted()
                        .next()
                        .expect("record should emit")
                        .sequence(),
                    b"CGT"
                );
                Ok(())
            },
        )
        .expect("ingest");
        assert_eq!(calls.get(), 1);
    }

    #[test]
    fn paired_execution_drops_orphan_by_default() {
        let mut plan = Plan::new()
            .step(MinLength::new(6))
            .build()
            .expect("filter should prepare");

        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let calls = Cell::new(0);
        plan.execute(
            super::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
            &mut observer,
            &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                calls.set(calls.get() + 1);
                assert_eq!(outcome.emitted().count(), 0);
                assert_eq!(outcome.rejection_count(), 1);
                assert_eq!(observer.reads_rejected, 1);
                assert_eq!(observer.reads_suppressed, 1);
                Ok(())
            },
        )
        .expect("ingest");
        assert_eq!(calls.get(), 1);
    }

    #[test]
    fn paired_execution_can_emit_orphan_when_policy_allows() {
        let mut plan = Plan::new()
            .step(MinLength::new(6))
            .orphan_policy(OrphanPolicy::EmitOrphan)
            .build()
            .expect("filter should prepare");

        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let calls = Cell::new(0);
        plan.execute(
            super::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
            &mut observer,
            &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                calls.set(calls.get() + 1);
                assert_eq!(outcome.emitted().count(), 1);
                assert_eq!(outcome.rejection_count(), 1);
                assert_eq!(observer.reads_suppressed, 0);
                Ok(())
            },
        )
        .expect("ingest");
        assert_eq!(calls.get(), 1);
    }

    #[test]
    fn default_pair_filter_evaluates_both_mates_under_both_policies() {
        for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
            for (left, right) in [
                (b"ACGT".as_slice(), b"ACGT".as_slice()),
                (b"ACGT".as_slice(), b"ACGTAC".as_slice()),
                (b"ACGTAC".as_slice(), b"ACGT".as_slice()),
                (b"ACGTAC".as_slice(), b"ACGTAC".as_slice()),
            ] {
                let mut plan = Plan::new()
                    .step(MinLength::new(6))
                    .orphan_policy(policy)
                    .build()
                    .expect("prepare");
                let mut observer = RunObserver::new("test".to_owned());
                plan.bind(&mut observer)
                    .expect("a fresh execution should initialize an unused observer");

                let calls = Cell::new(0);
                plan.execute(
                    super::ActiveUnit::Pair(pair(left, right)),
                    &mut observer,
                    &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                        calls.set(calls.get() + 1);
                        let failures = usize::from(left.len() < 6) + usize::from(right.len() < 6);
                        let emitted = if failures == 0 {
                            2
                        } else {
                            usize::from(failures == 1 && policy == OrphanPolicy::EmitOrphan)
                        };
                        let records: Vec<_> = outcome.emitted().map(|r| r.sequence()).collect();
                        assert_eq!(records.len(), emitted);
                        if emitted == 1 {
                            assert_eq!(records[0], if left.len() == 6 { left } else { right });
                        }
                        assert_eq!(outcome.rejection_count(), failures);
                        assert_eq!(observer.reads_rejected, failures as u64);
                        assert_eq!(
                            observer
                                .rejection_counts
                                .get("too_short")
                                .copied()
                                .unwrap_or(0),
                            failures as u64
                        );
                        assert_eq!(
                            observer.reads_suppressed,
                            u64::from(failures == 1 && policy == OrphanPolicy::DropPair)
                        );
                        Ok(())
                    },
                )
                .expect("ingest");
                assert_eq!(calls.get(), 1);
            }
        }
    }

    struct CollapsePair;
    impl super::PairTransform for CollapsePair {
        fn code(&self) -> &'static str {
            "collapse"
        }
        fn apply_pair<'a>(
            &mut self,
            pair: RecordPair<'a>,
            _arena: &'a TransformArena,
        ) -> crate::error::Result<super::PairTransformResult<'a>> {
            Ok(super::PairTransformResult::Single {
                record: pair.left(),
                applied: true,
            })
        }
    }
    impl PrepareExecutionStep for CollapsePair {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(super::PairTransformStep(Self)))
        }
    }
    struct DropUnit;
    impl super::PairTransform for DropUnit {
        fn code(&self) -> &'static str {
            "drop"
        }
        fn apply_pair<'a>(
            &mut self,
            _pair: RecordPair<'a>,
            _arena: &'a TransformArena,
        ) -> crate::error::Result<super::PairTransformResult<'a>> {
            Ok(super::PairTransformResult::Drop { reason: "dropped" })
        }
        fn apply_single<'a>(
            &mut self,
            _record: RecordView<'a>,
            _arena: &'a TransformArena,
        ) -> crate::error::Result<super::PairTransformResult<'a>> {
            Ok(super::PairTransformResult::Drop { reason: "dropped" })
        }
    }
    impl PrepareExecutionStep for DropUnit {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(super::PairTransformStep(Self)))
        }
    }

    #[test]
    fn merged_single_rejection_counts_only_current_record() {
        let mut plan = Plan::new()
            .step(CollapsePair)
            .step(MinLength::new(6))
            .step(TrimPrefix::new(1))
            .build()
            .expect("prepare");

        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let calls = Cell::new(0);
        plan.execute(
            super::ActiveUnit::Pair(pair(b"ACGT", b"ACGTAC")),
            &mut observer,
            &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                calls.set(calls.get() + 1);
                assert_eq!(outcome.emitted().count(), 0);
                assert_eq!(outcome.rejection_count(), 1);
                assert_eq!(observer.reads_rejected, 1);
                assert_eq!(observer.rejection_counts["too_short"], 1);
                assert_eq!(observer.reads_suppressed, 0);
                assert!(!observer.transform_counts.contains_key("trim_prefix"));
                Ok(())
            },
        )
        .expect("ingest");
        assert_eq!(calls.get(), 1);
    }

    #[test]
    fn pair_transform_drop_counts_current_unit_cardinality() {
        for single in [false, true] {
            let recipe = Plan::new().step(DropUnit).step(TrimPrefix::new(1));
            let mut plan = recipe.build().expect("prepare");

            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let unit = if single {
                super::ActiveUnit::Single(record(b"ACGT"))
            } else {
                super::ActiveUnit::Pair(pair(b"ACGT", b"ACGT"))
            };
            let calls = Cell::new(0);
            plan.execute(
                unit,
                &mut observer,
                &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                    calls.set(calls.get() + 1);
                    assert_eq!(outcome.emitted().count(), 0);
                    assert_eq!(outcome.rejection_count(), 1);
                    let expected = if single { 1 } else { 2 };
                    assert_eq!(observer.reads_rejected, expected);
                    assert_eq!(observer.rejection_counts["dropped"], expected);
                    assert_eq!(observer.reads_suppressed, 0);
                    assert!(observer.transform_counts.is_empty());
                    Ok(())
                },
            )
            .expect("ingest");
            assert_eq!(calls.get(), 1);
        }
    }

    struct AtomicFilter(bool);

    impl ReadFilter for AtomicFilter {
        fn code(&self) -> &'static str {
            "atomic_filter"
        }

        type Reason = TooShort;

        fn evaluate(&mut self, _record: &RecordView<'_>) -> Result<(), Self::Reason> {
            panic!("pair hook must be used")
        }

        fn evaluate_pair(&mut self, _pair: &RecordPair<'_>) -> PairRelation<Self::Reason> {
            PairRelation::WholePair(if self.0 { Ok(()) } else { Err(TooShort) })
        }
    }

    impl PrepareExecutionStep for AtomicFilter {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(FilterStep(Self(self.0))))
        }
    }

    #[test]
    fn whole_pair_rejection_is_atomic_under_both_orphan_policies() {
        for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
            let mut plan = Plan::new()
                .step(AtomicFilter(false))
                .step(TrimPrefix::new(1))
                .orphan_policy(policy)
                .build()
                .expect("prepare");

            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let calls = Cell::new(0);
            plan.execute(
                super::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
                &mut observer,
                &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                    calls.set(calls.get() + 1);
                    assert_eq!(outcome.emitted().count(), 0);
                    assert_eq!(outcome.rejection_count(), 1);
                    assert_eq!(observer.reads_rejected, 2);
                    assert_eq!(observer.rejection_counts["too_short"], 2);
                    assert_eq!(observer.reads_suppressed, 0);
                    assert!(observer.transform_counts.is_empty());
                    Ok(())
                },
            )
            .expect("ingest");
            assert_eq!(calls.get(), 1);
        }
    }

    #[test]
    fn whole_pair_acceptance_preserves_both_mates() {
        for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
            let mut plan = Plan::new()
                .step(AtomicFilter(true))
                .orphan_policy(policy)
                .build()
                .expect("prepare");

            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let calls = Cell::new(0);
            plan.execute(
                super::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
                &mut observer,
                &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                    calls.set(calls.get() + 1);
                    assert_eq!(
                        outcome.emitted().map(|r| r.sequence()).collect::<Vec<_>>(),
                        [b"ACGTAC".as_slice(), b"ACGT".as_slice()]
                    );
                    assert_eq!(outcome.rejection_count(), 0);
                    assert_eq!(observer.reads_rejected, 0);
                    assert_eq!(observer.reads_suppressed, 0);
                    Ok(())
                },
            )
            .expect("ingest");
            assert_eq!(calls.get(), 1);
        }
    }

    struct FirstRecordOnly {
        seen_record: Cell<bool>,
    }

    impl ReadFilter for FirstRecordOnly {
        fn code(&self) -> &'static str {
            "first_record_only"
        }

        type Reason = TooShort;
        fn evaluate(&mut self, _record: &RecordView<'_>) -> Result<(), Self::Reason> {
            if self.seen_record.replace(true) {
                Err(TooShort)
            } else {
                Ok(())
            }
        }
    }

    struct FirstRecordOnlyDefinition;
    impl PrepareExecutionStep for FirstRecordOnlyDefinition {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(FilterStep(FirstRecordOnly {
                seen_record: Cell::new(false),
            })))
        }
    }

    #[test]
    fn prepared_non_sync_workers_have_independent_state_and_accept_borrowed_records() {
        let recipe = Plan::new().step(FirstRecordOnlyDefinition);
        let mut first = recipe.build().expect("prepare");
        let mut second = recipe.build().expect("prepare");
        let sequence = Vec::from(&b"ACGT"[..]);
        let quality = Vec::from(&b"IIII"[..]);
        let record = RecordView::new(b"read", &sequence, &quality);
        for plan in [&mut first, &mut second] {
            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");

            for expected in [1, 0] {
                let calls = Cell::new(0);
                plan.execute(
                    super::ActiveUnit::Single(record),
                    &mut observer,
                    &mut |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                        calls.set(calls.get() + 1);
                        assert_eq!(outcome.emitted().count(), expected);
                        Ok(())
                    },
                )
                .expect("ingest");
                assert_eq!(calls.get(), 1);
            }
        }
    }

    #[test]
    fn emitted_iterator_preserves_slot_order() {
        let outcome = ExecutionOutcome {
            emitted: super::EmittedUnit::Pair(pair(b"AAAAAA", b"CCCCCC")),
            rejection_count: 0,
        };

        let emitted = outcome
            .emitted()
            .map(|record| record.sequence())
            .collect::<Vec<_>>();
        assert_eq!(emitted, vec![b"AAAAAA".as_slice(), b"CCCCCC".as_slice()]);
    }
    struct AlternateBuilder(Plan);

    impl BuildPlan for AlternateBuilder {
        type Plan = AlternateExecutor;

        fn step<O: PrepareExecutionStep>(self, op: O) -> Self {
            Self(self.0.step(op))
        }

        fn read_set_transform<T: PrepareExecutionStep<dyn ReadSetTransform>>(
            self,
            transform: T,
        ) -> Self {
            Self(self.0.read_set_transform(transform))
        }

        fn orphan_policy(self, policy: OrphanPolicy) -> Self {
            Self(self.0.orphan_policy(policy))
        }

        fn build(&self) -> crate::error::Result<Self::Plan> {
            Ok(AlternateExecutor {
                inner: self.0.build()?,
                calls: 0,
                finishes: Arc::new(AtomicUsize::new(0)),
            })
        }
    }

    struct AlternateExecutor {
        inner: ExecutablePlan,
        calls: usize,
        finishes: Arc<AtomicUsize>,
    }

    // Deliberately inherit execute_batch: the default must support non-built-in executors.
    impl Execute for AlternateExecutor {
        fn bind(&mut self, observer: &mut RunObserver) -> crate::error::Result<()> {
            self.inner.bind(observer)
        }

        fn execute(
            &mut self,
            unit: super::ActiveUnit<'_>,
            observer: &mut RunObserver,
            output: &mut dyn UnitOutput,
        ) -> crate::error::Result<()> {
            self.calls += 1;
            self.inner.execute(unit, observer, output)
        }

        fn finish(
            self,
            observer: &mut RunObserver,
            output: &mut dyn UnitOutput,
        ) -> crate::error::Result<Vec<super::ReadSetStats>> {
            self.finishes.fetch_add(1, Ordering::SeqCst);
            self.inner.finish(observer, output)
        }
    }

    #[test]
    fn empty_batch_neither_executes_nor_finishes_a_custom_executor() {
        let mut plan = AlternateBuilder(Plan::new()).build().expect("build");
        let finishes = Arc::clone(&plan.finishes);
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            panic!("an empty batch must not produce outcomes")
        };

        plan.execute_batch([], &mut observer, &mut output)
            .expect("empty batch");

        assert_eq!(plan.calls, 0);
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
        assert_eq!(plan.finish(&mut observer, &mut output).expect("finish"), []);
        assert_eq!(finishes.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn default_batch_preserves_order_and_continues_after_rejection_on_custom_executor() {
        let mut plan = AlternateBuilder(Plan::new())
            .min_length(5)
            .build()
            .expect("blanket filter extension builds a custom executor");
        let finishes = Arc::clone(&plan.finishes);
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let callbacks = Cell::new(0);
        let mut output = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            match callbacks.get() {
                0 => {
                    assert_eq!(outcome.rejection_count(), 0);
                    assert_eq!(
                        outcome.emitted().map(|r| r.sequence()).collect::<Vec<_>>(),
                        [b"AAAAAA"]
                    );
                }
                1 => {
                    assert_eq!(outcome.rejection_count(), 1);
                    assert_eq!(outcome.emitted().count(), 0);
                }
                2 => {
                    assert_eq!(outcome.rejection_count(), 0);
                    assert_eq!(
                        outcome.emitted().map(|r| r.sequence()).collect::<Vec<_>>(),
                        [b"CCCCCC"]
                    );
                }
                _ => panic!("unexpected extra outcome"),
            }
            callbacks.set(callbacks.get() + 1);
            Ok(())
        };

        plan.execute_batch(
            [b"AAAAAA".as_slice(), b"ACGT", b"CCCCCC"]
                .map(|sequence| super::ActiveUnit::Single(record(sequence))),
            &mut observer,
            &mut output,
        )
        .expect("rejection is not an execution error");

        assert_eq!(plan.calls, 3);
        assert_eq!(callbacks.get(), 3);
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
        assert_eq!(plan.finish(&mut observer, &mut output).expect("finish"), []);
        assert_eq!(callbacks.get(), 3);
        assert_eq!(finishes.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn batch_feeds_buffered_stages_without_implicitly_draining_them() {
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .build()
            .expect("build");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let callbacks = Cell::new(0);
        let mut output = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            let expected = match callbacks.get() {
                0 => b"CCCC",
                1 => b"GGGG",
                2 => b"AAAA",
                _ => panic!("unexpected extra outcome"),
            };
            assert_eq!(outcome.rejection_count(), 0);
            assert_eq!(
                outcome.emitted().map(|r| r.sequence()).collect::<Vec<_>>(),
                [expected]
            );
            callbacks.set(callbacks.get() + 1);
            Ok(())
        };

        plan.execute_batch(
            [b"AAAA", b"CCCC", b"GGGG"].map(|sequence| super::ActiveUnit::Single(record(sequence))),
            &mut observer,
            &mut output,
        )
        .expect("batch");

        assert_eq!(callbacks.get(), 2);
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
        assert_eq!(
            plan.finish(&mut observer, &mut output).expect("finish"),
            [super::ReadSetStats {
                ingested: 3,
                ingested_reads: 3,
                emitted: 3,
                emitted_reads: 3,
            }]
        );
        assert_eq!(callbacks.get(), 3);
        assert_eq!(finishes.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn batch_error_leaves_later_inputs_unconsumed_and_poisoned_plan_inert() {
        let work = Arc::new(AtomicUsize::new(0));
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(CountingForward(Arc::clone(&work)))
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .build()
            .expect("build");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let callbacks = Cell::new(0);
        let mut output = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            assert_eq!(
                outcome.emitted().map(|r| r.sequence()).collect::<Vec<_>>(),
                [b"CCCC"]
            );
            callbacks.set(callbacks.get() + 1);
            Err(InternalError::PlanInvariant {
                detail: "batch output failure".to_owned(),
            }
            .into())
        };
        let consumed = Cell::new(0);
        let mut units = [b"AAAA", b"CCCC", b"GGGG"]
            .map(|sequence| super::ActiveUnit::Single(record(sequence)))
            .into_iter()
            .inspect(|_| consumed.set(consumed.get() + 1));

        assert!(matches!(
            plan.execute_batch(&mut units, &mut observer, &mut output),
            Err(RunError::Internal(InternalError::PlanInvariant { detail }))
                if detail == "batch output failure"
        ));
        assert_eq!(consumed.get(), 2);
        assert_eq!(work.load(Ordering::SeqCst), 2);
        assert_eq!(callbacks.get(), 1);
        assert!(matches!(
            units.next(),
            Some(super::ActiveUnit::Single(r)) if r.sequence() == b"GGGG"
        ));

        assert!(
            plan.execute_batch(
                [super::ActiveUnit::Single(record(b"TTTT"))],
                &mut observer,
                &mut output,
            )
            .is_err()
        );
        assert!(plan.finish(&mut observer, &mut output).is_err());
        assert_eq!(work.load(Ordering::SeqCst), 2);
        assert_eq!(callbacks.get(), 1);
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
    }

    struct BufferSet {
        held: Vec<Vec<u8>>,
        finishes: Arc<AtomicUsize>,
    }
    struct BufferDefinition(Arc<AtomicUsize>);
    impl PrepareExecutionStep<dyn ReadSetTransform> for BufferDefinition {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(BufferSet {
                held: Vec::new(),
                finishes: Arc::clone(&self.0),
            }))
        }
    }
    impl ReadSetTransform for BufferSet {
        fn code(&self) -> &'static str {
            "buffer"
        }
        fn ingest(
            &mut self,
            unit: super::ActiveUnit<'_>,
            sink: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            let super::ActiveUnit::Single(record) = unit else {
                panic!("single expected")
            };
            if self.held.is_empty() {
                self.held.push(record.sequence().to_vec());
                Ok(())
            } else {
                sink.emit_unit(unit)
            }
        }
        fn finish(
            self: Box<Self>,
            sink: &mut dyn ActiveUnitSink,
            _control: &RunControl,
        ) -> crate::error::Result<()> {
            self.finishes.fetch_add(1, Ordering::SeqCst);
            for sequence in &self.held {
                let quality = vec![b'I'; sequence.len()];
                sink.emit_unit(super::ActiveUnit::Single(RecordView::new(
                    b"held", sequence, &quality,
                )))?;
            }
            Ok(())
        }
    }
    struct ArenaCopy;
    impl ReadTransform for ArenaCopy {
        fn code(&self) -> &'static str {
            "copy"
        }
        fn apply<'a>(
            &self,
            record: RecordView<'a>,
            arena: &'a TransformArena,
        ) -> crate::error::Result<TransformResult<'a>> {
            Ok(TransformResult {
                record: record.with_sequence_and_quality(
                    arena.alloc_slice_copy(record.sequence()),
                    arena.alloc_slice_copy(record.quality()),
                )?,
                applied: true,
            })
        }
    }
    impl PrepareExecutionStep for ArenaCopy {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(TransformStep(Self)))
        }
    }

    #[test]
    fn read_set_runner_composes_owned_delayed_and_immediate_units() {
        let finishes = Arc::new(AtomicUsize::new(0));
        for separated in [false, true] {
            let recipe = Plan::new()
                .step(ArenaCopy)
                .read_set_transform(BufferDefinition(Arc::clone(&finishes)));
            let recipe = if separated {
                recipe.step(ArenaCopy)
            } else {
                recipe
            };
            let recipe = recipe
                .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
                .step(ArenaCopy);
            for _ in 0..2 {
                let mut plan = recipe.build().expect("prepare");
                let mut observer = RunObserver::new("test".to_owned());
                plan.bind(&mut observer)
                    .expect("a fresh execution should initialize an unused observer");
                let mut emitted = Vec::new();
                let mut terminal = |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                    for record in outcome.emitted() {
                        observer.record_emitted(record.sequence().len());
                        emitted.push(record.sequence().to_vec());
                    }
                    Ok(())
                };
                let mut input = b"AAAA".to_vec();
                let quality = b"IIII";
                plan.execute(
                    super::ActiveUnit::Single(RecordView::new(b"x", &input, quality)),
                    &mut observer,
                    &mut terminal,
                )
                .expect("first");
                input.copy_from_slice(b"CCCC");
                plan.execute(
                    super::ActiveUnit::Single(RecordView::new(b"x", &input, quality)),
                    &mut observer,
                    &mut terminal,
                )
                .expect("second");
                input.copy_from_slice(b"GGGG");
                plan.execute(
                    super::ActiveUnit::Single(RecordView::new(b"x", &input, quality)),
                    &mut observer,
                    &mut terminal,
                )
                .expect("third");
                assert_eq!(observer.reads_emitted, 1);
                let partial = observer
                    .plan()
                    .expect("the initialized observer should retain its plan summary");
                assert!(!partial.drained());
                let buffered = partial
                    .stages()
                    .iter()
                    .find(|stage| stage.code() == "buffer")
                    .expect("buffer stage");
                assert_eq!(buffered.entered().units(), 3);
                assert_eq!(buffered.emitted().units(), 2);
                let stats = plan.finish(&mut observer, &mut terminal).expect("finish");
                assert!(
                    observer
                        .plan()
                        .expect("the initialized observer should retain its plan summary")
                        .drained()
                );
                assert_eq!(
                    stats,
                    vec![
                        super::ReadSetStats {
                            ingested: 3,
                            ingested_reads: 3,
                            emitted: 3,
                            emitted_reads: 3,
                        };
                        2
                    ]
                );
                assert_eq!(
                    emitted,
                    [b"GGGG".to_vec(), b"AAAA".to_vec(), b"CCCC".to_vec()]
                );
                assert_eq!(
                    observer.transform_counts["copy"],
                    if separated { 9 } else { 6 }
                );
            }
        }
        assert_eq!(finishes.load(Ordering::SeqCst), 8);
    }

    #[test]
    fn read_set_empty_finish_and_pair_rejection_reach_terminal() {
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .step(MinLength::new(6))
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .build()
            .expect("prepare");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut rejections = 0;
        let mut terminal = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            rejections += outcome.rejection_count();
            Ok(())
        };
        plan.execute(
            super::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
            &mut observer,
            &mut terminal,
        )
        .expect("rejected");
        let stats = plan.finish(&mut observer, &mut terminal).expect("finish");
        assert_eq!(rejections, 1);
        assert_eq!(stats, [super::ReadSetStats::default()]);
        assert_eq!(finishes.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn read_set_error_poisoning_skips_all_finalization() {
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .build()
            .expect("prepare");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut terminal =
            |_: &ExecutionOutcome<'_>, _: &mut RunObserver| -> crate::error::Result<()> {
                Err(InternalError::PlanInvariant {
                    detail: "sink failure".to_owned(),
                }
                .into())
            };
        for _ in 0..2 {
            plan.execute(
                super::ActiveUnit::Single(record(b"ACGT")),
                &mut observer,
                &mut terminal,
            )
            .expect("ingest");
        }
        assert!(
            plan.execute(
                super::ActiveUnit::Single(record(b"ACGT")),
                &mut observer,
                &mut terminal
            )
            .is_err()
        );
        assert!(plan.finish(&mut observer, &mut terminal).is_err());
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
    }
    struct FailingFinish;
    impl PrepareExecutionStep<dyn ReadSetTransform> for FailingFinish {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(Self))
        }
    }
    impl ReadSetTransform for FailingFinish {
        fn code(&self) -> &'static str {
            "failing_finish"
        }
        fn ingest(
            &mut self,
            _: super::ActiveUnit<'_>,
            _: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            Ok(())
        }
        fn finish(
            self: Box<Self>,
            _: &mut dyn ActiveUnitSink,
            _control: &RunControl,
        ) -> crate::error::Result<()> {
            Err(InternalError::PlanInvariant {
                detail: "finish failure".to_owned(),
            }
            .into())
        }
    }
    #[test]
    fn read_set_finish_failure_does_not_finish_downstream() {
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(FailingFinish)
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .build()
            .expect("prepare");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut terminal = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
        assert!(plan.finish(&mut observer, &mut terminal).is_err());
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
    }
    #[test]
    fn read_set_runner_preserves_stream_only_orphan_outcome() {
        let mut plan = Plan::new()
            .step(MinLength::new(6))
            .orphan_policy(OrphanPolicy::EmitOrphan)
            .build()
            .expect("prepare");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut seen = None;
        let mut terminal = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            seen = Some((outcome.rejection_count(), outcome.emitted().count()));
            Ok(())
        };
        plan.execute(
            super::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
            &mut observer,
            &mut terminal,
        )
        .expect("ingest");
        plan.finish(&mut observer, &mut terminal).expect("finish");
        assert_eq!(seen, Some((1, 1)));
    }
    struct ForwardSet;
    impl PrepareExecutionStep<dyn ReadSetTransform> for ForwardSet {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(Self))
        }
    }
    impl ReadSetTransform for ForwardSet {
        fn code(&self) -> &'static str {
            "forward"
        }
        fn ingest(
            &mut self,
            unit: super::ActiveUnit<'_>,
            sink: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            sink.emit_unit(unit)
        }
        fn finish(
            self: Box<Self>,
            _: &mut dyn ActiveUnitSink,
            _control: &RunControl,
        ) -> crate::error::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn mixed_boundary_counts_precede_downstream_orphan_filtering() {
        let mut plan = Plan::new()
            .read_set_transform(ForwardSet)
            .step(MinLength::new(6))
            .step(ArenaCopy)
            .read_set_transform(ForwardSet)
            .orphan_policy(OrphanPolicy::EmitOrphan)
            .build()
            .expect("prepare");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
        plan.execute(
            super::ActiveUnit::Single(record(b"ACGTAC")),
            &mut observer,
            &mut output,
        )
        .expect("single");
        plan.execute(
            super::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
            &mut observer,
            &mut output,
        )
        .expect("pair");
        let counts = plan.finish(&mut observer, &mut output).expect("finish");
        assert_eq!(
            counts,
            [
                super::ReadSetStats {
                    ingested: 2,
                    ingested_reads: 3,
                    emitted: 2,
                    emitted_reads: 3
                },
                super::ReadSetStats {
                    ingested: 2,
                    ingested_reads: 2,
                    emitted: 2,
                    emitted_reads: 2
                },
            ]
        );
        assert_eq!(observer.reads_rejected, 1);
        assert_eq!(observer.rejection_counts["too_short"], 1);
    }

    #[test]
    fn stage_accounting_tracks_logical_order_and_drain() {
        let mut plan = Plan::new()
            .step(MinLength::new(4))
            .read_set_transform(ForwardSet)
            .step(MinLength::new(4))
            .build()
            .expect("prepare");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());

        plan.execute(
            super::ActiveUnit::Pair(pair(b"ACGT", b"ACGTAC")),
            &mut observer,
            &mut output,
        )
        .expect("execute");
        plan.finish(&mut observer, &mut output).expect("finish");

        let summary = observer.plan().expect("stage accounting");
        assert!(summary.drained());
        assert_eq!(
            summary
                .stages()
                .iter()
                .map(|stage| (stage.index(), stage.code()))
                .collect::<Vec<_>>(),
            [(0, "min_length"), (1, "forward"), (2, "min_length")]
        );
        for stage in summary.stages() {
            assert_eq!(stage.entered(), RecordCounts::for_test(1, 2, 10));
            assert_eq!(stage.emitted(), stage.entered());
        }
    }

    #[test]
    fn observer_initialization_rejects_reuse_and_wrong_observer() -> crate::error::Result<()> {
        let mut first = Plan::new().step(MinLength::new(1)).build()?;
        let mut second = Plan::new().build()?;
        let mut observer = RunObserver::new("first".to_owned());
        let mut wrong = RunObserver::new("wrong".to_owned());
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
        first
            .bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        assert!(first.bind(&mut observer).is_err());
        assert!(first.bind(&mut wrong).is_err());
        assert!(second.bind(&mut observer).is_err());
        assert!(
            first
                .execute(
                    super::ActiveUnit::Single(record(b"AC")),
                    &mut wrong,
                    &mut output
                )
                .is_err()
        );
        first
            .execute(
                super::ActiveUnit::Single(record(b"AC")),
                &mut observer,
                &mut output,
            )
            .expect("association errors before execution must not poison the plan");
        first.finish(&mut observer, &mut output)?;
        assert!(
            observer
                .plan()
                .expect("the initialized observer should retain its plan summary")
                .drained()
        );
        Ok(())
    }

    #[test]
    fn structural_overflow_is_atomic_and_never_invokes_worker() {
        let calls = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(CountingForward(Arc::clone(&calls)))
            .build()
            .expect("build");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        observer
            .set_stage_counts_for_test(
                StageId::new(0),
                RecordCounts::for_test(0, 0, u64::MAX),
                RecordCounts::default(),
            )
            .expect("the initialized first stage should accept overflow-test counts");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
        assert!(
            plan.execute(
                super::ActiveUnit::Single(record(b"AC")),
                &mut observer,
                &mut output
            )
            .is_err()
        );
        assert_eq!(calls.load(Ordering::SeqCst), 0);
        let summary = observer
            .plan()
            .expect("the initialized observer should retain its plan summary");
        assert!(!summary.drained());
        assert_eq!(
            summary.stages()[0].entered(),
            RecordCounts::for_test(0, 0, u64::MAX)
        );
    }

    struct ExpandingSet;

    impl PrepareExecutionStep<dyn ReadSetTransform> for ExpandingSet {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(Self))
        }
    }

    impl ReadSetTransform for ExpandingSet {
        fn code(&self) -> &'static str {
            "expanding"
        }

        fn ingest(
            &mut self,
            unit: super::ActiveUnit<'_>,
            sink: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            for _ in 0..10 {
                sink.emit_unit(unit)?;
            }
            Ok(())
        }

        fn finish(
            self: Box<Self>,
            sink: &mut dyn ActiveUnitSink,
            _: &RunControl,
        ) -> crate::error::Result<()> {
            sink.emit_unit(super::ActiveUnit::Single(record(b"AC")))
        }
    }

    #[test]
    fn expansion_and_zero_input_finish_are_accounted_without_author_reporting() {
        for inputs in [0, 100] {
            let mut plan = Plan::new()
                .read_set_transform(ExpandingSet)
                .step(MinLength::new(1))
                .build()
                .expect("build");
            let mut observer = RunObserver::new("test".to_owned());
            let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            for _ in 0..inputs {
                plan.execute(
                    super::ActiveUnit::Single(record(b"AC")),
                    &mut observer,
                    &mut output,
                )
                .expect("execute");
            }
            let stats = plan.finish(&mut observer, &mut output).expect("finish");
            let summary = observer
                .plan()
                .expect("the initialized observer should retain its plan summary");
            assert!(summary.drained());
            assert_eq!(summary.stages()[0].entered().units(), inputs);
            assert_eq!(summary.stages()[0].emitted().units(), inputs * 10 + 1);
            assert_eq!(summary.stages()[1].entered(), summary.stages()[0].emitted());
            assert_eq!(stats[0].emitted, inputs * 10 + 1);
        }
    }

    struct StopWithUnit;

    impl PrepareExecutionStep for StopWithUnit {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(Self))
        }
    }

    impl super::ExecutionStep for StopWithUnit {
        fn code(&self) -> &'static str {
            "stop_with_unit"
        }

        fn apply<'a>(
            &mut self,
            unit: super::ActiveUnit<'a>,
            context: &mut super::StepContext<'a, '_>,
        ) -> crate::error::Result<super::StepOutcome<'a>> {
            let emitted = match unit {
                super::ActiveUnit::Single(record) => super::EmittedUnit::Single(record),
                super::ActiveUnit::Pair(pair) => super::EmittedUnit::Pair(pair),
            };
            Ok(super::StepOutcome::Stop(context.outcome(emitted)))
        }
    }

    #[test]
    fn stop_with_payload_is_emitted_without_entering_next_stage() {
        let mut plan = Plan::new()
            .step(StopWithUnit)
            .step(MinLength::new(1))
            .build()
            .expect("build");
        let mut observer = RunObserver::new("test".to_owned());
        let mut output = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            assert_eq!(outcome.emitted().count(), 1);
            Ok(())
        };
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        plan.execute(
            super::ActiveUnit::Single(record(b"AC")),
            &mut observer,
            &mut output,
        )
        .expect("execute");
        plan.finish(&mut observer, &mut output).expect("finish");
        let summary = observer
            .plan()
            .expect("the initialized observer should retain its plan summary");
        assert_eq!(summary.stages()[0].emitted().units(), 1);
        assert_eq!(summary.stages()[1].entered().units(), 0);
    }

    struct PanicStep;

    impl PrepareExecutionStep for PanicStep {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(Self))
        }
    }

    impl super::ExecutionStep for PanicStep {
        fn code(&self) -> &'static str {
            "panic_step"
        }

        fn apply<'a>(
            &mut self,
            _: super::ActiveUnit<'a>,
            _: &mut super::StepContext<'a, '_>,
        ) -> crate::error::Result<super::StepOutcome<'a>> {
            panic!("injected worker panic")
        }
    }

    #[test]
    fn worker_panic_keeps_entry_in_observer_after_plan_drop() -> crate::error::Result<()> {
        let mut plan = Plan::new().step(PanicStep).build()?;
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            plan.execute(
                super::ActiveUnit::Single(record(b"ACGT")),
                &mut observer,
                &mut output,
            )
        }));
        assert!(result.is_err());
        let before = observer
            .plan()
            .cloned()
            .expect("the initialized observer should retain its plan summary");
        let error = plan
            .execute(
                super::ActiveUnit::Single(record(b"ACGT")),
                &mut observer,
                &mut output,
            )
            .expect_err("panicked worker poisons the plan");
        assert!(
            matches!(error, RunError::Internal(InternalError::PlanInvariant { detail }) if detail == "execution already failed")
        );
        assert_eq!(observer.plan(), Some(&before));
        drop(plan);
        let summary = observer
            .plan()
            .expect("the initialized observer should retain its plan summary");
        assert!(!summary.drained());
        assert_eq!(summary.stages()[0].entered().bases(), 4);
        assert_eq!(summary.stages()[0].emitted().units(), 0);
        Ok(())
    }

    struct PanicAfterEmission;

    impl PrepareExecutionStep<dyn ReadSetTransform> for PanicAfterEmission {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(Self))
        }
    }

    impl ReadSetTransform for PanicAfterEmission {
        fn code(&self) -> &'static str {
            "panic_after_emission"
        }

        fn ingest(
            &mut self,
            _: super::ActiveUnit<'_>,
            _: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            Ok(())
        }

        fn finish(
            self: Box<Self>,
            sink: &mut dyn ActiveUnitSink,
            _: &RunControl,
        ) -> crate::error::Result<()> {
            sink.emit_unit(super::ActiveUnit::Single(record(b"ACGT")))?;
            panic!("injected finish panic")
        }
    }

    struct DropTrackedBuffer {
        drops: Arc<AtomicUsize>,
        finishes: Arc<AtomicUsize>,
        held: Vec<Vec<u8>>,
    }

    impl Drop for DropTrackedBuffer {
        fn drop(&mut self) {
            self.drops.fetch_add(1, Ordering::SeqCst);
        }
    }

    impl PrepareExecutionStep<dyn ReadSetTransform> for DropTrackedBuffer {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(Self {
                drops: Arc::clone(&self.drops),
                finishes: Arc::clone(&self.finishes),
                held: Vec::new(),
            }))
        }
    }

    impl ReadSetTransform for DropTrackedBuffer {
        fn code(&self) -> &'static str {
            "drop_tracked_buffer"
        }

        fn ingest(
            &mut self,
            unit: super::ActiveUnit<'_>,
            _: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            let super::ActiveUnit::Single(record) = unit else {
                panic!("single expected")
            };
            self.held.push(record.sequence().to_vec());
            Ok(())
        }

        fn finish(
            self: Box<Self>,
            _: &mut dyn ActiveUnitSink,
            _: &RunControl,
        ) -> crate::error::Result<()> {
            self.finishes.fetch_add(1, Ordering::SeqCst);
            Ok(())
        }
    }

    #[test]
    fn finish_panic_preserves_emission_and_drops_downstream_buffer() {
        let drops = Arc::new(AtomicUsize::new(0));
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(PanicAfterEmission)
            .step(MinLength::new(1))
            .read_set_transform(DropTrackedBuffer {
                drops: Arc::clone(&drops),
                finishes: Arc::clone(&finishes),
                held: Vec::new(),
            })
            .build()
            .expect("build");
        let drops_before = drops.load(Ordering::SeqCst);
        let mut observer = RunObserver::new("test".to_owned());
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            panic!("buffered unit must not be emitted")
        };
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        plan.execute(
            super::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut output,
        )
        .expect("ingest");

        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            plan.finish(&mut observer, &mut output)
        }));
        assert!(result.is_err());
        let summary = observer
            .plan()
            .expect("the initialized observer should retain its plan summary");
        assert!(!summary.drained());
        let population = RecordCounts::for_test(1, 1, 4);
        assert_eq!(summary.stages()[0].entered(), population);
        assert_eq!(summary.stages()[0].emitted(), population);
        assert_eq!(summary.stages()[1].entered(), population);
        assert_eq!(summary.stages()[1].emitted(), population);
        assert_eq!(summary.stages()[2].entered(), population);
        assert_eq!(summary.stages()[2].emitted(), RecordCounts::default());
        assert_eq!(drops.load(Ordering::SeqCst), drops_before + 1);
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn orphan_rejection_survives_forward_and_buffer_boundaries() {
        let mut plan = Plan::new()
            .step(MinLength::new(6))
            .read_set_transform(ForwardSet)
            .read_set_transform(BufferDefinition(Arc::new(AtomicUsize::new(0))))
            .orphan_policy(OrphanPolicy::EmitOrphan)
            .build()
            .expect("prepare");
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
        plan.execute(
            super::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
            &mut observer,
            &mut output,
        )
        .expect("pair");
        let counts = plan.finish(&mut observer, &mut output).expect("finish");
        assert_eq!(
            counts,
            [super::ReadSetStats {
                ingested: 1,
                ingested_reads: 1,
                emitted: 1,
                emitted_reads: 1
            }; 2]
        );
        assert_eq!(observer.reads_rejected, 1);
        assert_eq!(observer.rejection_counts["too_short"], 1);
    }

    #[test]
    fn boundary_shapes_and_successful_stop() {
        let empty = Plan::new().build().expect("empty");
        assert!(empty.steps.is_empty() && empty.boundary.is_none());
        let plan = Plan::new()
            .read_set_transform(ForwardSet)
            .read_set_transform(ForwardSet)
            .step(MinLength::new(6))
            .read_set_transform(ForwardSet)
            .build()
            .expect("prepare");
        assert!(plan.steps.is_empty());
        let first = &plan.boundary.as_ref().expect("leading").downstream;
        assert!(first.steps.is_empty());
        let second = &first.boundary.as_ref().expect("consecutive").downstream;
        assert_eq!(second.steps.len(), 1);
        let last = &second.boundary.as_ref().expect("trailing").downstream;
        assert!(last.steps.is_empty() && last.boundary.is_none());
        let mut plan = plan;
        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut seen = Vec::new();
        let mut output = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            seen.push((outcome.rejection_count(), outcome.emitted().count()));
            Ok(())
        };
        plan.execute(
            super::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut output,
        )
        .expect("stop");
        plan.execute(
            super::ActiveUnit::Single(record(b"ACGTAC")),
            &mut observer,
            &mut output,
        )
        .expect("continue");
        let counts = plan.finish(&mut observer, &mut output).expect("finish");
        assert_eq!(seen, [(1, 0), (0, 1)]);
        assert_eq!(
            counts,
            [
                super::ReadSetStats {
                    ingested: 2,
                    ingested_reads: 2,
                    emitted: 2,
                    emitted_reads: 2,
                },
                super::ReadSetStats {
                    ingested: 2,
                    ingested_reads: 2,
                    emitted: 2,
                    emitted_reads: 2,
                },
                super::ReadSetStats {
                    ingested: 1,
                    ingested_reads: 1,
                    emitted: 1,
                    emitted_reads: 1,
                }
            ]
        );
    }

    #[test]
    fn long_chains_drop_iteratively_on_abandonment_and_prepare_failure() {
        const N: usize = 20000;
        for fail in [false, true] {
            let drops = Arc::new(AtomicUsize::new(0));
            let mut plan = Plan::new();
            for _ in 0..N {
                plan = plan.read_set_transform(TrackedDefinition {
                    drops: Arc::clone(&drops),
                    fail: false,
                });
            }
            if fail {
                plan = plan.step(TrackedDefinition {
                    drops: Arc::clone(&drops),
                    fail: true,
                });
            }
            if fail {
                assert!(plan.build().is_err());
            } else {
                drop(
                    plan.build()
                        .expect("prepare")
                        .with_control(&RunControl::default()),
                );
            }
            assert_eq!(drops.load(Ordering::SeqCst), N + usize::from(fail));
        }
    }

    struct CountingForward(Arc<AtomicUsize>);
    impl PrepareExecutionStep<dyn ReadSetTransform> for CountingForward {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(Self(Arc::clone(&self.0))))
        }
    }
    impl ReadSetTransform for CountingForward {
        fn code(&self) -> &'static str {
            "counting_forward"
        }
        fn ingest(
            &mut self,
            unit: super::ActiveUnit<'_>,
            sink: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            self.0.fetch_add(1, Ordering::SeqCst);
            sink.emit_unit(unit)
        }
        fn finish(
            self: Box<Self>,
            _: &mut dyn ActiveUnitSink,
            _control: &RunControl,
        ) -> crate::error::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn counter_overflow_poisoning_preserves_boundary_order() {
        for (emission, field) in [
            (false, 0),
            (false, 1),
            (false, 2),
            (true, 0),
            (true, 1),
            (true, 2),
        ] {
            let calls = Arc::new(AtomicUsize::new(0));
            let mut plan = Plan::new()
                .read_set_transform(CountingForward(Arc::clone(&calls)))
                .build()
                .expect("prepare");
            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let expected = match field {
                0 => RecordCounts::for_test(u64::MAX, 0, 0),
                1 => RecordCounts::for_test(0, u64::MAX, 0),
                _ => RecordCounts::for_test(0, 0, u64::MAX),
            };
            let (entered, emitted) = if emission {
                (RecordCounts::default(), expected)
            } else {
                (expected, RecordCounts::default())
            };
            observer
                .set_stage_counts_for_test(StageId::new(0), entered, emitted)
                .expect("the initialized first stage should accept overflow-test counts");

            let outputs = Cell::new(0);
            let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                outputs.set(outputs.get() + 1);
                Ok(())
            };
            assert!(
                plan.execute(
                    super::ActiveUnit::Single(record(b"ACGT")),
                    &mut observer,
                    &mut output
                )
                .is_err()
            );
            assert_eq!(calls.load(Ordering::SeqCst), usize::from(emission));
            assert_eq!(outputs.get(), 0);
            let stage = &observer
                .plan()
                .expect("the initialized observer should retain its plan summary")
                .stages()[0];
            assert_eq!(
                if emission {
                    stage.emitted()
                } else {
                    stage.entered()
                },
                expected
            );
            assert!(
                plan.execute(
                    super::ActiveUnit::Single(record(b"ACGT")),
                    &mut observer,
                    &mut output
                )
                .is_err()
            );
            assert!(plan.finish(&mut observer, &mut output).is_err());
        }
    }

    struct FailingIngest(Arc<AtomicUsize>);
    impl PrepareExecutionStep for FailingIngest {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(Self(Arc::clone(&self.0))))
        }
    }
    impl super::ExecutionStep for FailingIngest {
        fn code(&self) -> &'static str {
            "failing_ingest"
        }

        fn apply<'a>(
            &mut self,
            _: super::ActiveUnit<'a>,
            _: &mut super::StepContext<'a, '_>,
        ) -> crate::error::Result<super::StepOutcome<'a>> {
            self.0.fetch_add(1, Ordering::SeqCst);
            Err(InternalError::PlanInvariant {
                detail: "step failure".to_owned(),
            }
            .into())
        }
    }
    impl PrepareExecutionStep<dyn ReadSetTransform> for FailingIngest {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(Self(Arc::clone(&self.0))))
        }
    }
    impl ReadSetTransform for FailingIngest {
        fn code(&self) -> &'static str {
            "failing_ingest"
        }
        fn ingest(
            &mut self,
            _: super::ActiveUnit<'_>,
            _: &mut dyn ActiveUnitSink,
        ) -> crate::error::Result<()> {
            self.0.fetch_add(1, Ordering::SeqCst);
            Err(InternalError::PlanInvariant {
                detail: "worker failure".to_owned(),
            }
            .into())
        }
        fn finish(
            self: Box<Self>,
            _: &mut dyn ActiveUnitSink,
            _control: &RunControl,
        ) -> crate::error::Result<()> {
            panic!("failed worker must not finish")
        }
    }
    #[test]
    fn step_worker_and_output_errors_poison_execution() {
        for kind in 0..5 {
            let calls = Arc::new(AtomicUsize::new(0));
            let finishes = Arc::new(AtomicUsize::new(0));
            let recipe = match kind {
                0 => Plan::new().step(FailingIngest(Arc::clone(&calls))),
                1 => Plan::new()
                    .read_set_transform(ForwardSet)
                    .step(FailingIngest(Arc::clone(&calls))),
                2 => Plan::new().read_set_transform(FailingIngest(Arc::clone(&calls))),
                3 => Plan::new(),
                _ => Plan::new()
                    .step(MinLength::new(6))
                    .read_set_transform(BufferDefinition(Arc::clone(&finishes))),
            };
            let mut plan = recipe.build().expect("prepare");
            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let outputs = Cell::new(0);
            let mut output =
                |_: &ExecutionOutcome<'_>, _: &mut RunObserver| -> crate::error::Result<()> {
                    outputs.set(outputs.get() + 1);
                    Err(InternalError::PlanInvariant {
                        detail: "output failure".to_owned(),
                    }
                    .into())
                };
            let error = plan
                .execute(
                    super::ActiveUnit::Single(record(b"ACGT")),
                    &mut observer,
                    &mut output,
                )
                .expect_err("first failure");
            let expected = match kind {
                0 | 1 => "step failure",
                2 => "worker failure",
                _ => "output failure",
            };
            assert!(
                matches!(error, RunError::Internal(InternalError::PlanInvariant { detail }) if detail == expected)
            );
            assert_eq!(calls.load(Ordering::SeqCst), usize::from(kind < 3));
            assert_eq!(outputs.get(), usize::from(kind >= 3));
            let summary = observer
                .plan()
                .expect("the initialized observer should retain its plan summary");
            assert!(!summary.drained());
            if kind < 3 {
                let failed_stage = &summary.stages()[usize::from(kind == 1)];
                assert_eq!(failed_stage.entered().units(), 1);
                assert_eq!(failed_stage.emitted().units(), 0);
            }
            let error = plan
                .execute(
                    super::ActiveUnit::Single(record(b"ACGT")),
                    &mut observer,
                    &mut output,
                )
                .expect_err("poisoned");
            assert!(
                matches!(error, RunError::Internal(InternalError::PlanInvariant { detail }) if detail == "execution already failed")
            );
            assert_eq!(calls.load(Ordering::SeqCst), usize::from(kind < 3));
            assert_eq!(outputs.get(), usize::from(kind >= 3));
            assert!(plan.finish(&mut observer, &mut output).is_err());
            assert_eq!(finishes.load(Ordering::SeqCst), 0);
        }
    }
    #[test]
    fn finish_emission_failure_drops_remaining_workers_without_finishing() {
        for fail_step in [false, true] {
            let upstream_finishes = Arc::new(AtomicUsize::new(0));
            let downstream_finishes = Arc::new(AtomicUsize::new(0));
            let step_calls = Arc::new(AtomicUsize::new(0));
            let drops = Arc::new(AtomicUsize::new(0));
            let recipe =
                Plan::new().read_set_transform(BufferDefinition(Arc::clone(&upstream_finishes)));
            let recipe = if fail_step {
                recipe.step(FailingIngest(Arc::clone(&step_calls)))
            } else {
                recipe.step(MinLength::new(6))
            };
            let mut execution = recipe
                .read_set_transform(BufferDefinition(Arc::clone(&downstream_finishes)))
                .step(TrackedDefinition {
                    drops: Arc::clone(&drops),
                    fail: false,
                })
                .build()
                .expect("prepare");
            let mut observer = RunObserver::new("test".to_owned());
            execution
                .bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let outputs = Cell::new(0);
            let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                outputs.set(outputs.get() + 1);
                Err(InternalError::PlanInvariant {
                    detail: "finish output failure".to_owned(),
                }
                .into())
            };
            execution
                .execute(
                    super::ActiveUnit::Single(record(b"ACGT")),
                    &mut observer,
                    &mut output,
                )
                .expect("buffered without downstream work");
            assert_eq!(outputs.get(), 0);
            assert_eq!(step_calls.load(Ordering::SeqCst), 0);

            let error = execution
                .finish(&mut observer, &mut output)
                .expect_err("finish emission fails");
            let expected = if fail_step {
                "step failure"
            } else {
                "finish output failure"
            };
            assert!(
                matches!(error, RunError::Internal(InternalError::PlanInvariant { detail }) if detail == expected)
            );
            assert_eq!(upstream_finishes.load(Ordering::SeqCst), 1);
            assert_eq!(downstream_finishes.load(Ordering::SeqCst), 0);
            assert_eq!(step_calls.load(Ordering::SeqCst), usize::from(fail_step));
            assert_eq!(outputs.get(), usize::from(!fail_step));
            assert_eq!(drops.load(Ordering::SeqCst), 1);
        }
    }

    struct OrderedDefinition {
        index: usize,
        order: Arc<Mutex<Vec<usize>>>,
        drops: Arc<AtomicUsize>,
        fail: bool,
    }
    impl OrderedDefinition {
        fn worker(&self) -> crate::error::Result<TrackedWorker> {
            self.order.lock().expect("lock").push(self.index);
            let worker = TrackedWorker(Arc::clone(&self.drops));
            if self.fail {
                return Err(InternalError::PlanInvariant {
                    detail: "prepare failure".to_owned(),
                }
                .into());
            }
            Ok(worker)
        }
    }
    impl PrepareExecutionStep for OrderedDefinition {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(self.worker()?))
        }
    }
    impl PrepareExecutionStep<dyn ReadSetTransform> for OrderedDefinition {
        fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
            Ok(Box::new(self.worker()?))
        }
    }
    #[test]
    fn preparation_follows_source_order_and_cleans_up_on_failure() {
        let order = Arc::new(Mutex::new(Vec::new()));
        let drops = Arc::new(AtomicUsize::new(0));
        let definition = |index, fail| OrderedDefinition {
            index,
            fail,
            order: Arc::clone(&order),
            drops: Arc::clone(&drops),
        };
        let plan = Plan::new()
            .step(definition(0, false))
            .read_set_transform(definition(1, false))
            .step(definition(2, true))
            .read_set_transform(definition(3, false));
        assert!(plan.build().is_err());
        assert_eq!(*order.lock().expect("lock"), [0, 1, 2]);
        assert_eq!(drops.load(Ordering::SeqCst), 3);
    }

    struct CancelStep {
        control: RunControl,
        fail: bool,
    }

    impl PrepareExecutionStep for CancelStep {
        fn prepare(&self) -> crate::error::Result<Box<dyn super::ExecutionStep>> {
            Ok(Box::new(Self {
                control: self.control.clone(),
                fail: self.fail,
            }))
        }
    }

    impl super::ExecutionStep for CancelStep {
        fn code(&self) -> &'static str {
            "cancel_step"
        }

        fn apply<'a>(
            &mut self,
            unit: super::ActiveUnit<'a>,
            _: &mut super::StepContext<'a, '_>,
        ) -> crate::error::Result<super::StepOutcome<'a>> {
            self.control.cancel();

            if self.fail {
                return Err(InternalError::PlanInvariant {
                    detail: "first step failure".to_owned(),
                }
                .into());
            }

            Ok(super::StepOutcome::Continue(unit))
        }
    }

    #[test]
    fn precancelled_execution_is_poisoned_and_never_finishes_workers() {
        let control = RunControl::cancellable();
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .build()
            .expect("prepare")
            .with_control(&control);
        let mut observer = RunObserver::new("cancel".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            panic!("cancelled execution must not emit")
        };

        control.cancel();

        assert!(matches!(
            plan.execute(
                super::ActiveUnit::Single(record(b"ACGT")),
                &mut observer,
                &mut output
            ),
            Err(RunError::Cancelled)
        ));

        assert!(matches!(
            plan.finish(&mut observer, &mut output),
            Err(RunError::Internal(InternalError::PlanInvariant { detail }))
                if detail == "execution already failed"
        ));
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn precancelled_finish_drops_deferred_workers_without_finishing() {
        let control = RunControl::cancellable();
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .build()
            .expect("prepare")
            .with_control(&control);
        let mut observer = RunObserver::new("cancel".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());

        control.cancel();

        assert!(matches!(
            plan.finish(&mut observer, &mut output),
            Err(RunError::Cancelled)
        ));
        assert_eq!(finishes.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn cancellation_between_steps_stops_work_but_preserves_a_step_failure() {
        for fail in [false, true] {
            let control = RunControl::cancellable();
            let calls = Arc::new(AtomicUsize::new(0));
            let mut plan = Plan::new()
                .step(CancelStep {
                    control: control.clone(),
                    fail,
                })
                .step(FailingIngest(Arc::clone(&calls)))
                .build()
                .expect("prepare")
                .with_control(&control);
            let mut observer = RunObserver::new("cancel".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                panic!("cancelled execution must not emit")
            };

            let error = plan
                .execute(
                    super::ActiveUnit::Single(record(b"ACGT")),
                    &mut observer,
                    &mut output,
                )
                .expect_err("cancel or first failure");

            if fail {
                assert!(matches!(error,
                    RunError::Internal(InternalError::PlanInvariant { detail })
                        if detail == "first step failure"
                ));
            } else {
                assert!(matches!(error, RunError::Cancelled));
            }

            assert_eq!(calls.load(Ordering::SeqCst), 0);
        }
    }

    #[test]
    fn deferred_downstream_chain_observes_the_installed_control() {
        let control = RunControl::cancellable();
        let finishes = Arc::new(AtomicUsize::new(0));
        let calls = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .step(CancelStep {
                control: control.clone(),
                fail: false,
            })
            .step(FailingIngest(Arc::clone(&calls)))
            .build()
            .expect("prepare")
            .with_control(&control);
        let mut observer = RunObserver::new("cancel".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            panic!("cancelled downstream must not emit")
        };

        plan.execute(
            super::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut output,
        )
        .expect("deferred input");

        assert!(matches!(
            plan.finish(&mut observer, &mut output),
            Err(RunError::Cancelled)
        ));
        assert_eq!(finishes.load(Ordering::SeqCst), 2);
        assert_eq!(calls.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn sink_failure_wins_over_cancellation_during_deferred_output() {
        let control = RunControl::cancellable();
        let finishes = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new()
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .build()
            .expect("prepare")
            .with_control(&control);
        let mut observer = RunObserver::new("cancel".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            control.cancel();
            Err(InternalError::PlanInvariant {
                detail: "first sink failure".to_owned(),
            }
            .into())
        };

        plan.execute(
            super::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut output,
        )
        .expect("deferred input");

        assert!(matches!(plan.finish(&mut observer, &mut output),
            Err(RunError::Internal(InternalError::PlanInvariant { detail }))
                if detail == "first sink failure"
        ));
        assert_eq!(finishes.load(Ordering::SeqCst), 1);
    }
}
