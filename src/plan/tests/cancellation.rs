use super::*;

struct CancelStep {
    control: RunControl,
    fail: bool,
}

impl PrepareExecutionStep for CancelStep {
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(Self {
            control: self.control.clone(),
            fail: self.fail,
        }))
    }
}

impl plan::ExecutionStep for CancelStep {
    fn code(&self) -> &'static str {
        "cancel_step"
    }

    fn apply<'a>(
        &mut self,
        unit: plan::ActiveUnit<'a>,
        _: &mut plan::StepContext<'a, '_>,
    ) -> crate::error::Result<plan::StepOutcome<'a>> {
        self.control.cancel();

        if self.fail {
            return Err(InternalError::PlanInvariant {
                detail: "first step failure".to_owned(),
            }
            .into());
        }

        Ok(plan::StepOutcome::Continue(unit))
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
    let mut output =
        |_: &ExecutionOutcome<'_>, _: &mut RunObserver| panic!("cancelled execution must not emit");

    control.cancel();

    assert!(matches!(
        plan.execute(
            plan::ActiveUnit::Single(record(b"ACGT")),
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
                plan::ActiveUnit::Single(record(b"ACGT")),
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
        plan::ActiveUnit::Single(record(b"ACGT")),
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
        plan::ActiveUnit::Single(record(b"ACGT")),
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
