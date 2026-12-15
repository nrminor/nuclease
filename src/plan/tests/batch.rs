use super::*;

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
        unit: plan::ActiveUnit<'_>,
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
    ) -> crate::error::Result<Vec<plan::ReadSetStats>> {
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
            .map(|sequence| plan::ActiveUnit::Single(record(sequence))),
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
        [b"AAAA", b"CCCC", b"GGGG"].map(|sequence| plan::ActiveUnit::Single(record(sequence))),
        &mut observer,
        &mut output,
    )
    .expect("batch");

    assert_eq!(callbacks.get(), 2);
    assert_eq!(finishes.load(Ordering::SeqCst), 0);
    assert_eq!(
        plan.finish(&mut observer, &mut output).expect("finish"),
        [plan::ReadSetStats {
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
        .map(|sequence| plan::ActiveUnit::Single(record(sequence)))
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
        Some(plan::ActiveUnit::Single(r)) if r.sequence() == b"GGGG"
    ));

    assert!(
        plan.execute_batch(
            [plan::ActiveUnit::Single(record(b"TTTT"))],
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
