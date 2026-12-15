mod batch;
mod cancellation;
mod failures;
mod observations;
mod operations;
mod preparation;
mod read_set;

use super::{
    ActiveUnitSink, BuildPlan, ExecutablePlan, Execute, ExecutionOutcome, FilterStep, OrphanPolicy,
    PairRelation, Plan, PrepareExecutionStep, ReadFilter, ReadSetTransform, ReadTransform,
    RecordPair, RejectionReason, RunControl, TransformArena, TransformResult, TransformStep,
    UnitOutput,
};
use crate::plan;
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
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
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
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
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
        _unit: plan::ActiveUnit<'_>,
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
impl plan::ExecutionStep for TrackedWorker {
    fn code(&self) -> &'static str {
        "tracked_worker"
    }

    fn apply<'a>(
        &mut self,
        unit: plan::ActiveUnit<'a>,
        _context: &mut plan::StepContext<'a, '_>,
    ) -> crate::error::Result<plan::StepOutcome<'a>> {
        Ok(plan::StepOutcome::Continue(unit))
    }
}
impl ReadSetTransform for TrackedWorker {
    fn code(&self) -> &'static str {
        "tracked"
    }
    fn ingest(
        &mut self,
        _unit: plan::ActiveUnit<'_>,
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
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(self.worker()?))
    }
}
impl PrepareExecutionStep<dyn ReadSetTransform> for TrackedDefinition {
    fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
        Ok(Box::new(self.worker()?))
    }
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
        unit: plan::ActiveUnit<'_>,
        sink: &mut dyn ActiveUnitSink,
    ) -> crate::error::Result<()> {
        let plan::ActiveUnit::Single(record) = unit else {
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
            sink.emit_unit(plan::ActiveUnit::Single(RecordView::new(
                b"held", sequence, &quality,
            )))?;
        }
        Ok(())
    }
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
        unit: plan::ActiveUnit<'_>,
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
        unit: plan::ActiveUnit<'_>,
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

struct FailingIngest(Arc<AtomicUsize>);
impl PrepareExecutionStep for FailingIngest {
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(Self(Arc::clone(&self.0))))
    }
}
impl plan::ExecutionStep for FailingIngest {
    fn code(&self) -> &'static str {
        "failing_ingest"
    }

    fn apply<'a>(
        &mut self,
        _: plan::ActiveUnit<'a>,
        _: &mut plan::StepContext<'a, '_>,
    ) -> crate::error::Result<plan::StepOutcome<'a>> {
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
        _: plan::ActiveUnit<'_>,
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
