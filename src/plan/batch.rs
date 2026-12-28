//! Run independent steps on contiguous slices. Only this module handles
//! speculative results; a slice never escapes the call that borrowed it.

use std::{
    panic::{self, AssertUnwindSafe},
    sync::Arc,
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
    pool: Arc<ThreadPool>,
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
            pool: Arc::new(pool),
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

        // Only a nonempty batch proves both readers started. Until then the
        // original lockstep loop can still take over without a sort pool.
        if let Some(slot) = plan.sort_pool.take()
            && self.pool.current_num_threads() > 1
        {
            slot.get_or_init(|| Arc::clone(&self.pool));
        }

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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        config::ProcessingSettings,
        pipeline::build_plan,
        plan::{Execute, ExecutionOutcome},
        record::RecordView,
        report::RunLayout,
        sort::SortResources,
    };

    #[test]
    fn paired_sort_retains_the_evaluation_pool_through_finish() -> color_eyre::Result<()> {
        let settings = ProcessingSettings {
            sort: true,
            min_length: 1,
            ..ProcessingSettings::default()
        };
        let dir = tempfile::tempdir()?;
        let sorting = SortResources::new(140_000, Some(dir.path().to_owned()));
        let record = RecordView::new(b"read", b"ACGT", b"IIII");
        let pair = RecordPair::try_new(record.into(), record.into())?;
        let caller = thread::current().id();

        for workers in [1, 2] {
            let mut plan = build_plan(&settings, RunLayout::Paired, None, Some(&sorting))?;
            let slot = Arc::downgrade(plan.sort_pool.as_ref().expect("paired sorter"));
            let mut observer = RunObserver::new("paired".into());
            plan.bind(&mut observer)?;
            let mut sink = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                assert_eq!(thread::current().id(), caller);
                Ok(())
            };

            // Reader startup can still fail after the pool has been built.
            assert!(plan.parallel(0)?.is_none());
            drop(plan.parallel(2)?.expect("eligible plan"));
            assert!(slot.upgrade().expect("prepared").get().is_none());

            let mut batch = plan.parallel(workers)?.expect("eligible plan");
            let evaluation = Arc::downgrade(&batch.pool);
            batch.execute(&vec![pair; 4096], &mut observer, &mut sink, |_| {})?;
            let spills = std::fs::read_dir(dir.path())?.count();
            assert!(spills > 0);
            // Leave a nonempty tail for finish, not just already-written runs.
            batch.execute(&[pair; 2], &mut observer, &mut sink, |_| {})?;
            assert_eq!(std::fs::read_dir(dir.path())?.count(), spills);
            drop(batch);

            // Only the sorter owns the handle during the final partial spill.
            let retained = slot.upgrade().expect("sorter alive");
            if workers == 1 {
                assert!(retained.get().is_none());
                assert!(evaluation.upgrade().is_none());
            } else {
                let pool = retained.get().expect("shared pool");
                assert!(Arc::ptr_eq(pool, &evaluation.upgrade().expect("retained")));
                assert_eq!(pool.current_num_threads(), workers);
            }
            drop(retained);
            let counts = plan.finish(&mut observer, &mut sink)?;
            assert_eq!(counts[0].emitted, 4098);
            assert!(slot.upgrade().is_none());
            assert!(std::fs::read_dir(dir.path())?.next().is_none());
        }
        Ok(())
    }
}
