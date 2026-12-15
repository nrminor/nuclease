use super::*;

#[test]
fn transform_errors_preserve_entries_without_emitting_or_counting_rejections()
-> crate::error::Result<()> {
    let mut plan = Plan::new().step(QualityTrim::new(20)).build()?;
    let mut observer = RunObserver::new("transform failure test".to_owned());
    plan.bind(&mut observer)?;
    let outputs = Cell::new(0);
    let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| {
        outputs.set(outputs.get() + 1);
        Ok(())
    };

    let error = plan
        .execute(
            plan::ActiveUnit::Single(RecordView::new(b"malformed", b"ACGT", b"I")),
            &mut observer,
            &mut output,
        )
        .expect_err("a transform must propagate unequal record lengths as an execution error");
    assert!(matches!(
        error,
        RunError::Internal(InternalError::ReplacementLength {
            sequence_len: 4,
            quality_len: 1,
            ..
        })
    ));
    assert_eq!(outputs.get(), 0);
    assert_eq!(observer.reads_rejected, 0);
    assert!(observer.transform_counts.is_empty());
    let stage = observer.stage(StageId::new(0))?;
    assert_eq!(stage.entered(), RecordCounts::single(4)?);
    assert_eq!(stage.emitted(), RecordCounts::default());
    assert!(plan.finish(&mut observer, &mut output).is_err());
    assert!(
        !observer
            .plan()
            .expect("failed execution must retain its initialized observations")
            .drained()
    );

    Ok(())
}

#[test]
fn single_execution_rejects_record_when_filter_fails() {
    let mut plan = Plan::new()
        .step(MinLength::new(6))
        .build()
        .expect("filter should prepare");

    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let calls = Cell::new(0);
    plan.execute(
        plan::ActiveUnit::Single(record(b"ACGT")),
        &mut observer,
        &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
            calls.set(calls.get() + 1);
            assert_eq!(outcome.emitted().count(), 0);
            assert_eq!(outcome.rejection_count(), 1);
            assert_eq!(observer.rejection_counts.get("too_short"), Some(&1));
            Ok(())
        },
    )
    .expect("ingest");
    assert_eq!(calls.get(), 1);
}

#[test]
fn single_execution_applies_transform_in_order() {
    let mut plan = Plan::new()
        .step(TrimPrefix::new(1))
        .build()
        .expect("transform should prepare");

    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let calls = Cell::new(0);
    plan.execute(
        plan::ActiveUnit::Single(record(b"ACGT")),
        &mut observer,
        &mut |outcome: &ExecutionOutcome<'_>, _observer: &mut RunObserver| {
            calls.set(calls.get() + 1);
            assert_eq!(outcome.emitted().count(), 1);
            assert_eq!(
                outcome
                    .emitted()
                    .next()
                    .expect("record should emit")
                    .sequence(),
                b"CGT"
            );
            Ok(())
        },
    )
    .expect("ingest");
    assert_eq!(calls.get(), 1);
}

#[test]
fn paired_execution_drops_orphan_by_default() {
    let mut plan = Plan::new()
        .step(MinLength::new(6))
        .build()
        .expect("filter should prepare");

    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let calls = Cell::new(0);
    plan.execute(
        plan::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
        &mut observer,
        &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
            calls.set(calls.get() + 1);
            assert_eq!(outcome.emitted().count(), 0);
            assert_eq!(outcome.rejection_count(), 1);
            assert_eq!(observer.reads_rejected, 1);
            assert_eq!(observer.reads_suppressed, 1);
            Ok(())
        },
    )
    .expect("ingest");
    assert_eq!(calls.get(), 1);
}

#[test]
fn paired_execution_can_emit_orphan_when_policy_allows() {
    let mut plan = Plan::new()
        .step(MinLength::new(6))
        .orphan_policy(OrphanPolicy::EmitOrphan)
        .build()
        .expect("filter should prepare");

    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let calls = Cell::new(0);
    plan.execute(
        plan::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
        &mut observer,
        &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
            calls.set(calls.get() + 1);
            assert_eq!(outcome.emitted().count(), 1);
            assert_eq!(outcome.rejection_count(), 1);
            assert_eq!(observer.reads_suppressed, 0);
            Ok(())
        },
    )
    .expect("ingest");
    assert_eq!(calls.get(), 1);
}

#[test]
fn default_pair_filter_evaluates_both_mates_under_both_policies() {
    for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
        for (left, right) in [
            (b"ACGT".as_slice(), b"ACGT".as_slice()),
            (b"ACGT".as_slice(), b"ACGTAC".as_slice()),
            (b"ACGTAC".as_slice(), b"ACGT".as_slice()),
            (b"ACGTAC".as_slice(), b"ACGTAC".as_slice()),
        ] {
            let mut plan = Plan::new()
                .step(MinLength::new(6))
                .orphan_policy(policy)
                .build()
                .expect("prepare");
            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");

            let calls = Cell::new(0);
            plan.execute(
                plan::ActiveUnit::Pair(pair(left, right)),
                &mut observer,
                &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                    calls.set(calls.get() + 1);
                    let failures = usize::from(left.len() < 6) + usize::from(right.len() < 6);
                    let emitted = if failures == 0 {
                        2
                    } else {
                        usize::from(failures == 1 && policy == OrphanPolicy::EmitOrphan)
                    };
                    let records: Vec<_> = outcome.emitted().map(|r| r.sequence()).collect();
                    assert_eq!(records.len(), emitted);
                    if emitted == 1 {
                        assert_eq!(records[0], if left.len() == 6 { left } else { right });
                    }
                    assert_eq!(outcome.rejection_count(), failures);
                    assert_eq!(observer.reads_rejected, failures as u64);
                    assert_eq!(
                        observer
                            .rejection_counts
                            .get("too_short")
                            .copied()
                            .unwrap_or(0),
                        failures as u64
                    );
                    assert_eq!(
                        observer.reads_suppressed,
                        u64::from(failures == 1 && policy == OrphanPolicy::DropPair)
                    );
                    Ok(())
                },
            )
            .expect("ingest");
            assert_eq!(calls.get(), 1);
        }
    }
}

struct CollapsePair;
impl plan::PairTransform for CollapsePair {
    fn code(&self) -> &'static str {
        "collapse"
    }
    fn apply_pair<'a>(
        &mut self,
        pair: RecordPair<'a>,
        _arena: &'a TransformArena,
    ) -> crate::error::Result<plan::PairTransformResult<'a>> {
        Ok(plan::PairTransformResult::Single {
            record: pair.left(),
            applied: true,
        })
    }
}
impl PrepareExecutionStep for CollapsePair {
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(plan::PairTransformStep(Self)))
    }
}
struct DropUnit;
impl plan::PairTransform for DropUnit {
    fn code(&self) -> &'static str {
        "drop"
    }
    fn apply_pair<'a>(
        &mut self,
        _pair: RecordPair<'a>,
        _arena: &'a TransformArena,
    ) -> crate::error::Result<plan::PairTransformResult<'a>> {
        Ok(plan::PairTransformResult::Drop { reason: "dropped" })
    }
    fn apply_single<'a>(
        &mut self,
        _record: RecordView<'a>,
        _arena: &'a TransformArena,
    ) -> crate::error::Result<plan::PairTransformResult<'a>> {
        Ok(plan::PairTransformResult::Drop { reason: "dropped" })
    }
}
impl PrepareExecutionStep for DropUnit {
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(plan::PairTransformStep(Self)))
    }
}

#[test]
fn merged_single_rejection_counts_only_current_record() {
    let mut plan = Plan::new()
        .step(CollapsePair)
        .step(MinLength::new(6))
        .step(TrimPrefix::new(1))
        .build()
        .expect("prepare");

    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let calls = Cell::new(0);
    plan.execute(
        plan::ActiveUnit::Pair(pair(b"ACGT", b"ACGTAC")),
        &mut observer,
        &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
            calls.set(calls.get() + 1);
            assert_eq!(outcome.emitted().count(), 0);
            assert_eq!(outcome.rejection_count(), 1);
            assert_eq!(observer.reads_rejected, 1);
            assert_eq!(observer.rejection_counts["too_short"], 1);
            assert_eq!(observer.reads_suppressed, 0);
            assert!(!observer.transform_counts.contains_key("trim_prefix"));
            Ok(())
        },
    )
    .expect("ingest");
    assert_eq!(calls.get(), 1);
}

#[test]
fn pair_transform_drop_counts_current_unit_cardinality() {
    for single in [false, true] {
        let recipe = Plan::new().step(DropUnit).step(TrimPrefix::new(1));
        let mut plan = recipe.build().expect("prepare");

        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let unit = if single {
            plan::ActiveUnit::Single(record(b"ACGT"))
        } else {
            plan::ActiveUnit::Pair(pair(b"ACGT", b"ACGT"))
        };
        let calls = Cell::new(0);
        plan.execute(
            unit,
            &mut observer,
            &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                calls.set(calls.get() + 1);
                assert_eq!(outcome.emitted().count(), 0);
                assert_eq!(outcome.rejection_count(), 1);
                let expected = if single { 1 } else { 2 };
                assert_eq!(observer.reads_rejected, expected);
                assert_eq!(observer.rejection_counts["dropped"], expected);
                assert_eq!(observer.reads_suppressed, 0);
                assert!(observer.transform_counts.is_empty());
                Ok(())
            },
        )
        .expect("ingest");
        assert_eq!(calls.get(), 1);
    }
}

struct AtomicFilter(bool);

impl ReadFilter for AtomicFilter {
    fn code(&self) -> &'static str {
        "atomic_filter"
    }

    type Reason = TooShort;

    fn evaluate(&mut self, _record: &RecordView<'_>) -> Result<(), Self::Reason> {
        panic!("pair hook must be used")
    }

    fn evaluate_pair(&mut self, _pair: &RecordPair<'_>) -> PairRelation<Self::Reason> {
        PairRelation::WholePair(if self.0 { Ok(()) } else { Err(TooShort) })
    }
}

impl PrepareExecutionStep for AtomicFilter {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(FilterStep(Self(self.0))))
    }
}

#[test]
fn whole_pair_rejection_is_atomic_under_both_orphan_policies() {
    for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
        let mut plan = Plan::new()
            .step(AtomicFilter(false))
            .step(TrimPrefix::new(1))
            .orphan_policy(policy)
            .build()
            .expect("prepare");

        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let calls = Cell::new(0);
        plan.execute(
            plan::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
            &mut observer,
            &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                calls.set(calls.get() + 1);
                assert_eq!(outcome.emitted().count(), 0);
                assert_eq!(outcome.rejection_count(), 1);
                assert_eq!(observer.reads_rejected, 2);
                assert_eq!(observer.rejection_counts["too_short"], 2);
                assert_eq!(observer.reads_suppressed, 0);
                assert!(observer.transform_counts.is_empty());
                Ok(())
            },
        )
        .expect("ingest");
        assert_eq!(calls.get(), 1);
    }
}

#[test]
fn whole_pair_rejection_overflow_preserves_only_completed_decisions() -> crate::error::Result<()> {
    let pairs = [pair(b"ACGT", b"ACGT"); 3];
    for parallel in [false, true] {
        let mut plan = Plan::new().step(AtomicFilter(false)).build()?;
        let mut observer = RunObserver::new("test".into());
        plan.bind(&mut observer)?;
        observer.reads_rejected = u64::MAX - 3;
        let mut events = Vec::new();
        let mut sink = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            events.push(outcome.rejection_count());
            Ok(())
        };

        let result = if parallel {
            let mut batch = plan.parallel(2)?.expect("independent filter");
            batch.execute(&pairs, &mut observer, &mut sink, |_| {})
        } else {
            plan.execute_batch(pairs.map(plan::ActiveUnit::Pair), &mut observer, &mut sink)
        };

        assert!(matches!(
            result,
            Err(RunError::Internal(InternalError::PlanInvariant { .. }))
        ));
        assert!(plan.finish(&mut observer, &mut sink).is_err());
        assert_eq!(events, [1]);
        assert_eq!(observer.reads_rejected, u64::MAX - 1);
        assert_eq!(observer.rejection_counts["too_short"], 2);
        let stage = observer.stage(StageId::new(0))?;
        assert_eq!(stage.entered().units(), 2);
    }
    Ok(())
}

#[test]
fn whole_pair_acceptance_preserves_both_mates() {
    for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
        let mut plan = Plan::new()
            .step(AtomicFilter(true))
            .orphan_policy(policy)
            .build()
            .expect("prepare");

        let mut observer = RunObserver::new("test".to_owned());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let calls = Cell::new(0);
        plan.execute(
            plan::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
            &mut observer,
            &mut |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                calls.set(calls.get() + 1);
                assert_eq!(
                    outcome.emitted().map(|r| r.sequence()).collect::<Vec<_>>(),
                    [b"ACGTAC".as_slice(), b"ACGT".as_slice()]
                );
                assert_eq!(outcome.rejection_count(), 0);
                assert_eq!(observer.reads_rejected, 0);
                assert_eq!(observer.reads_suppressed, 0);
                Ok(())
            },
        )
        .expect("ingest");
        assert_eq!(calls.get(), 1);
    }
}

#[test]
fn emitted_iterator_preserves_slot_order() {
    let outcome = ExecutionOutcome {
        emitted: plan::EmittedUnit::Pair(pair(b"AAAAAA", b"CCCCCC")),
        rejection_count: 0,
    };

    let emitted = outcome
        .emitted()
        .map(|record| record.sequence())
        .collect::<Vec<_>>();
    assert_eq!(emitted, vec![b"AAAAAA".as_slice(), b"CCCCCC".as_slice()]);
}
