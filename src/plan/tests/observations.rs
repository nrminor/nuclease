use super::*;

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
        plan::ActiveUnit::Pair(pair(b"ACGT", b"ACGTAC")),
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
                plan::ActiveUnit::Single(record(b"AC")),
                &mut wrong,
                &mut output
            )
            .is_err()
    );
    first
        .execute(
            plan::ActiveUnit::Single(record(b"AC")),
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
            plan::ActiveUnit::Single(record(b"AC")),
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
        unit: plan::ActiveUnit<'_>,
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
        sink.emit_unit(plan::ActiveUnit::Single(record(b"AC")))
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
                plan::ActiveUnit::Single(record(b"AC")),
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
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(Self))
    }
}

impl plan::ExecutionStep for StopWithUnit {
    fn code(&self) -> &'static str {
        "stop_with_unit"
    }

    fn apply<'a>(
        &mut self,
        unit: plan::ActiveUnit<'a>,
        context: &mut plan::StepContext<'a, '_>,
    ) -> crate::error::Result<plan::StepOutcome<'a>> {
        let emitted = match unit {
            plan::ActiveUnit::Single(record) => plan::EmittedUnit::Single(record),
            plan::ActiveUnit::Pair(pair) => plan::EmittedUnit::Pair(pair),
        };
        Ok(plan::StepOutcome::Stop(context.outcome(emitted)))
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
        plan::ActiveUnit::Single(record(b"AC")),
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
                plan::ActiveUnit::Single(record(b"ACGT")),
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
                plan::ActiveUnit::Single(record(b"ACGT")),
                &mut observer,
                &mut output
            )
            .is_err()
        );
        assert!(plan.finish(&mut observer, &mut output).is_err());
    }
}

#[test]
fn deferred_overflow_commits_only_the_preceding_pair() -> crate::error::Result<()> {
    let mut plan = Plan::new().min_length(1).build()?;
    let mut observer = RunObserver::new("split".into());
    plan.bind(&mut observer)?;
    observer.set_stage_counts_for_test(
        StageId::new(0),
        RecordCounts::for_test(0, 0, u64::MAX - 8),
        RecordCounts::default(),
    )?;
    let mut calls = 0;
    let mut sink = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
        calls += 1;
        Ok(())
    };
    let pairs = [pair(b"ACGT", b"TGCA"); 3];
    let error = plan
        .parallel(2)?
        .expect("independent filter")
        .execute(&pairs, &mut observer, &mut sink, |_| {})
        .expect_err("the second pair overflows entered bases");
    assert!(
        matches!(error, RunError::Internal(InternalError::PlanInvariant { detail })
        if detail.contains("entered-count overflow"))
    );
    let stage = observer.stage(StageId::new(0))?;
    assert_eq!(stage.entered(), RecordCounts::for_test(1, 2, u64::MAX));
    assert_eq!(stage.emitted(), RecordCounts::for_test(1, 2, 8));
    assert_eq!(observer.pairs_seen, 2);
    assert!(plan.finish(&mut observer, &mut sink).is_err());
    assert_eq!(calls, 1);
    Ok(())
}
