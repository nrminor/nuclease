//! Run independent steps on contiguous slices. Only this module handles
//! speculative results; a slice never escapes the call that borrowed it.

use std::{
    panic::{self, AssertUnwindSafe},
    thread,
};

use rayon::{ThreadPool, ThreadPoolBuilder, prelude::*};

use super::{
    ActiveUnit, Decision, Destination, ExecutablePlan, Observation, PreparedStep, Reporting,
    RunObserver, TransformArena, UnitOutput, Worker,
};
use crate::{
    error::{Result, RunError},
    record::RecordPair,
};

const MIN_PAIRS: usize = 128;

/// Borrows the original worker and the only ordered continuation.
pub(crate) struct Parallel<'plan> {
    plan: &'plan mut ExecutablePlan,
    additional: Vec<Worker>,
    scratch: Vec<Scratch>,
    pool: ThreadPool,
}

struct Scratch {
    arena: TransformArena,
    observations: Vec<Observation>,
}

type Evaluation<'a> = std::result::Result<Decision<'a>, Box<RunError>>;

struct Pending<'a> {
    observations: &'a [Observation],
    result: thread::Result<Evaluation<'a>>,
}

impl ExecutablePlan {
    /// Prepare additional workers once, before advancing either parser.
    /// A stateful operation anywhere before the read-set stage keeps this run serial.
    pub(crate) fn parallel(&mut self, workers: usize) -> Result<Option<Parallel<'_>>> {
        self.ensure_healthy()?;
        if workers == 0 || self.factories.is_empty() {
            return Ok(None);
        }

        let Ok(pool) = ThreadPoolBuilder::new().num_threads(workers).build() else {
            return Ok(None);
        };
        let additional = (1..workers)
            .map(|_| {
                let steps = self
                    .factories
                    .iter()
                    .map(|(id, definition)| PreparedStep::new(*id, definition.as_ref()))
                    .collect::<Result<Vec<_>>>()?;
                Ok(Worker {
                    steps,
                    policy: self.worker.policy,
                    control: self.worker.control.clone(),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let scratch = (0..workers)
            .map(|_| Scratch {
                arena: TransformArena::new(),
                observations: Vec::new(),
            })
            .collect();
        Ok(Some(Parallel {
            plan: self,
            additional,
            scratch,
            pool,
        }))
    }
}

impl Scratch {
    fn evaluate<'a>(
        &'a mut self,
        worker: &mut Worker,
        pairs: &[RecordPair<'a>],
    ) -> impl Iterator<Item = Pending<'a>> + use<'a> {
        self.arena.reset();
        self.observations.clear();
        let mut rows = Vec::with_capacity(pairs.len());
        for &pair in pairs {
            // An unwind must not hide a preceding sink error. Never reuse a
            // worker after an unwind, including for the rest of this slice.
            let result = panic::catch_unwind(AssertUnwindSafe(|| {
                worker
                    .evaluate(
                        ActiveUnit::Pair(pair),
                        &self.arena,
                        Reporting::Deferred(&mut self.observations),
                    )
                    .map_err(Box::new)
            }));
            let failed = !matches!(result, Ok(Ok(_)));
            rows.push((self.observations.len(), result));
            if failed {
                break;
            }
        }

        let events = self.observations.as_slice();
        let mut start = 0;
        rows.into_iter().map(move |(end, result)| {
            let observations = &events[start..end];
            start = end;
            Pending {
                observations,
                result,
            }
        })
    }
}

impl<'a> Pending<'a> {
    fn replay(self, observer: &mut RunObserver) -> Result<Decision<'a>> {
        for &observation in self.observations {
            observation.apply(observer)?;
        }
        match self.result {
            Ok(result) => result.map_err(|error| *error),
            Err(payload) => panic::resume_unwind(payload),
        }
    }
}

impl Parallel<'_> {
    /// Admit and execute prevalidated pairs in order, notifying progress only
    /// after delivery. This is deliberately not the caller-owned iterator path.
    pub(crate) fn execute(
        &mut self,
        pairs: &[RecordPair<'_>],
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
        mut progress: impl FnMut(&RunObserver),
    ) -> Result<()> {
        let plan = &mut *self.plan;
        plan.ensure_healthy()?;
        plan.ensure_observer(observer)?;
        if pairs.is_empty() {
            return Ok(());
        }
        plan.failed = true;
        plan.worker.control.check()?;

        let count = self.scratch.len().min(pairs.len().div_ceil(MIN_PAIRS));
        let width = pairs.len().div_ceil(count);
        let workers = rayon::iter::once(&mut plan.worker).chain(self.additional.par_iter_mut());
        let slices = self.pool.install(|| {
            workers
                .zip(self.scratch.par_iter_mut())
                .zip(pairs.par_chunks(width))
                .map(|((worker, scratch), chunk)| scratch.evaluate(worker, chunk))
                .collect::<Vec<_>>()
        });

        let mut destination = Destination {
            boundary: plan.boundary.as_deref_mut(),
            observer,
            output,
            control: &plan.worker.control,
        };
        for (&pair, pending) in pairs.iter().zip(slices.into_iter().flatten()) {
            destination.control.check()?;
            let left_bases = pair.left().sequence().len();
            let right_bases = pair.right().sequence().len();
            destination.observer.record_pair(left_bases, right_bases);
            let decision = pending.replay(destination.observer)?;
            destination.deliver(decision)?;
            progress(destination.observer);
        }
        plan.failed = false;
        Ok(())
    }
}
