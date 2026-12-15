//! Adapt authored operations to one internal execution contract.

use super::{
    ActiveUnit, EmittedUnit, ExecutionStep, Observation, OrphanPolicy, PairRelation, PairTransform,
    PairTransformResult, ReadFilter, ReadTransform, RecordPair, RejectionReason, StepContext,
    StepOutcome,
};
use crate::error::Result;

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
                    context.record_rejection(reason.code())?;
                    StepOutcome::Stop(context.outcome(EmittedUnit::None))
                }
            },
            ActiveUnit::Pair(pair) => apply_filter_to_pair(&mut self.0, pair, context)?,
        })
    }
}

fn apply_filter_to_pair<'a, F>(
    filter: &mut F,
    pair: RecordPair<'a>,
    context: &mut StepContext<'a, '_>,
) -> Result<StepOutcome<'a>>
where
    F: ReadFilter,
{
    let (left, right) = match filter.evaluate_pair(&pair) {
        PairRelation::WholePair(Ok(())) => {
            return Ok(StepOutcome::Continue(ActiveUnit::Pair(pair)));
        }
        PairRelation::WholePair(Err(reason)) => {
            context.record_rejection_for(reason.code(), 2)?;
            return Ok(StepOutcome::Stop(context.outcome(EmittedUnit::None)));
        }
        PairRelation::PerMate { left, right } => {
            (left.map_err(|r| r.code()), right.map_err(|r| r.code()))
        }
    };

    Ok(match (left, right) {
        (Ok(()), Ok(())) => StepOutcome::Continue(ActiveUnit::Pair(pair)),
        (Err(left_reason), Ok(())) => {
            context.record_rejection(left_reason)?;
            match context.orphan_policy {
                OrphanPolicy::DropPair => {
                    context.record(Observation::Suppressed)?;
                    StepOutcome::Stop(context.outcome(EmittedUnit::None))
                }
                OrphanPolicy::EmitOrphan => StepOutcome::Continue(ActiveUnit::Single(pair.right())),
            }
        }
        (Ok(()), Err(right_reason)) => {
            context.record_rejection(right_reason)?;
            match context.orphan_policy {
                OrphanPolicy::DropPair => {
                    context.record(Observation::Suppressed)?;
                    StepOutcome::Stop(context.outcome(EmittedUnit::None))
                }
                OrphanPolicy::EmitOrphan => StepOutcome::Continue(ActiveUnit::Single(pair.left())),
            }
        }
        (Err(left_reason), Err(right_reason)) => {
            context.record_rejection(left_reason)?;
            context.record_rejection(right_reason)?;
            StepOutcome::Stop(context.outcome(EmittedUnit::None))
        }
    })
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
                context.record_transform(code)?;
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
                    context.record_transform(self.0.code())?;
                }
                StepOutcome::Continue(ActiveUnit::Pair(pair))
            }
            PairTransformResult::Single { record, applied } => {
                if applied {
                    context.record_transform(self.0.code())?;
                }
                StepOutcome::Continue(ActiveUnit::Single(record))
            }
            PairTransformResult::Drop { reason } => {
                context.record_rejection_for(reason, cardinality)?;
                StepOutcome::Stop(context.outcome(EmittedUnit::None))
            }
        })
    }
}
