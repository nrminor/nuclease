use super::*;

struct PanicStep;

impl PrepareExecutionStep for PanicStep {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(Self))
    }
}

impl plan::ExecutionStep for PanicStep {
    fn code(&self) -> &'static str {
        "panic_step"
    }

    fn apply<'a>(
        &mut self,
        _: plan::ActiveUnit<'a>,
        _: &mut plan::StepContext<'a, '_>,
    ) -> crate::error::Result<plan::StepOutcome<'a>> {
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
            plan::ActiveUnit::Single(record(b"ACGT")),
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
            plan::ActiveUnit::Single(record(b"ACGT")),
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

#[test]
fn speculative_panic_only_reaches_the_caller_at_its_input_position() -> crate::error::Result<()> {
    let pairs = [pair(b"ACGT", b"ACGT"), pair(b"ACGTAC", b"ACGTAC")];
    let recipe = Plan::new().min_length(5).step(PanicStep);
    for fail_sink in [true, false] {
        let mut plan = recipe.build()?;
        let mut observer = RunObserver::new("split".into());
        plan.bind(&mut observer)?;
        let mut calls = 0;
        let mut sink = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            calls += 1;
            if fail_sink {
                return Err(InternalError::PlanInvariant {
                    detail: "sink failed".into(),
                }
                .into());
            }
            Ok(())
        };
        let mut parallel = plan.parallel(2)?.expect("independent steps");
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            parallel.execute(&pairs, &mut observer, &mut sink, |_| {})
        }));
        drop(parallel);

        let summary = observer.plan().expect("bound plan");
        if fail_sink {
            assert!(matches!(result, Ok(Err(RunError::Internal(
                InternalError::PlanInvariant { detail }
            ))) if detail == "sink failed"));
            assert_eq!(observer.pairs_seen, 1);
            assert_eq!(summary.stages()[1].entered().units(), 0);
        } else {
            let payload = result.expect_err("second pair must unwind");
            assert_eq!(
                payload.downcast_ref::<&str>(),
                Some(&"injected worker panic")
            );
            assert_eq!(observer.pairs_seen, 2);
            assert_eq!(summary.stages()[1].entered().units(), 1);
        }
        assert_eq!(summary.stages()[1].emitted().units(), 0);
        assert!(!summary.drained());
        assert!(plan.finish(&mut observer, &mut sink).is_err());
        assert_eq!(calls, 1);
    }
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
        _: plan::ActiveUnit<'_>,
        _: &mut dyn ActiveUnitSink,
    ) -> crate::error::Result<()> {
        Ok(())
    }

    fn finish(
        self: Box<Self>,
        sink: &mut dyn ActiveUnitSink,
        _: &RunControl,
    ) -> crate::error::Result<()> {
        sink.emit_unit(plan::ActiveUnit::Single(record(b"ACGT")))?;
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
        unit: plan::ActiveUnit<'_>,
        _: &mut dyn ActiveUnitSink,
    ) -> crate::error::Result<()> {
        let plan::ActiveUnit::Single(record) = unit else {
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
    let mut output =
        |_: &ExecutionOutcome<'_>, _: &mut RunObserver| panic!("buffered unit must not be emitted");
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    plan.execute(
        plan::ActiveUnit::Single(record(b"ACGT")),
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
                plan::ActiveUnit::Single(record(b"ACGT")),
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
                plan::ActiveUnit::Single(record(b"ACGT")),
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
                plan::ActiveUnit::Single(record(b"ACGT")),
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
