use super::*;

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
                plan::ActiveUnit::Single(record(b"ACGT")),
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

    assert_eq!(plan.worker.steps.len(), 2);
    let downstream = &plan.boundary.as_ref().expect("boundary").downstream;
    assert_eq!(downstream.worker.steps.len(), 1);
    assert!(downstream.boundary.is_none());
}

#[test]
fn ordinary_steps_share_one_execution() {
    let plan = Plan::new()
        .step(MinLength::new(4))
        .step(TrimPrefix::new(1))
        .build()
        .expect("streaming operations should prepare");

    assert_eq!(plan.worker.steps.len(), 2);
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
        plan::ActiveUnit::Single(record(b"ACGT")),
        &mut observer,
        &mut terminal,
    )
    .expect("ingest");
    assert_eq!(
        plan.finish(&mut observer, &mut terminal).expect("finish"),
        [plan::ReadSetStats {
            ingested: 1,
            ingested_reads: 1,
            emitted: 0,
            emitted_reads: 0,
        }]
    );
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
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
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
                plan::ActiveUnit::Single(record),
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
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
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

#[test]
fn a_stateful_step_prevents_partitioning_only_before_the_read_set() -> crate::error::Result<()> {
    let mut mixed = Plan::new()
        .min_length(1)
        .step(FirstRecordOnlyDefinition)
        .build()?;
    assert!(
        mixed.parallel(2)?.is_none(),
        "a separate first-record decision per partition would change the result"
    );

    let mut bounded = Plan::new()
        .min_length(1)
        .read_set_transform(ForwardSet)
        .step(FirstRecordOnlyDefinition)
        .orphan_policy(OrphanPolicy::EmitOrphan)
        .build()?;
    let mut observer = RunObserver::new("ordered".into());
    bounded.bind(&mut observer)?;
    let mut emitted = Vec::new();
    let mut sink = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
        emitted.extend(outcome.emitted().map(|r| r.sequence().to_vec()));
        Ok(())
    };
    let pairs = vec![pair(b"AAAA", b"CCCC"); 256];
    bounded
        .parallel(2)?
        .expect("independent initial segment")
        .execute(&pairs, &mut observer, &mut sink, |_| {})?;
    let stats = bounded.finish(&mut observer, &mut sink)?;
    assert_eq!(stats[0].ingested, 256);
    assert_eq!(emitted, [b"AAAA"]);
    Ok(())
}
