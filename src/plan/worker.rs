//! A worker runs one unit to its first stop or to the end of the current segment.
//! Outcomes borrow the arena, not the worker, so a slice can share one arena.

use super::{
    ActiveUnit, Decision, Observation, OrphanPolicy, PreparedStep, RunControl, RunObserver,
    StepContext, StepOutcome, TransformArena,
};
use crate::error::Result;

pub(super) struct Worker {
    pub(super) steps: Vec<PreparedStep>,
    pub(super) policy: OrphanPolicy,
    pub(super) control: RunControl,
}

impl Worker {
    pub(super) fn evaluate<'a>(
        &mut self,
        mut unit: ActiveUnit<'a>,
        arena: &'a TransformArena,
        observer: &mut RunObserver,
    ) -> Result<Decision<'a>> {
        let mut context = StepContext {
            arena,
            observer,
            orphan_policy: self.policy,
            rejection_count: 0,
        };
        for step in &mut self.steps {
            self.control.check()?;
            match step.apply(unit, &mut context)? {
                StepOutcome::Continue(next) => unit = next,
                StepOutcome::Stop(outcome) => return Ok(Decision::Stop(outcome)),
            }
        }
        Ok(Decision::Forward(unit, context.rejection_count))
    }
}

impl PreparedStep {
    fn apply<'a>(
        &mut self,
        unit: ActiveUnit<'a>,
        context: &mut StepContext<'a, '_>,
    ) -> Result<StepOutcome<'a>> {
        context.record(Observation::Entered(self.id, unit.counts()?))?;
        let outcome = self.operation.apply(unit, context)?;
        let counts = match &outcome {
            StepOutcome::Continue(next) => next.counts()?,
            StepOutcome::Stop(done) => done.emitted_unit().counts()?,
        };
        context.record(Observation::Emitted(self.id, counts))?;
        Ok(outcome)
    }
}
