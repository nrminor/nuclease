use super::*;

struct ArenaCopy;
impl ReadTransform for ArenaCopy {
    fn code(&self) -> &'static str {
        "copy"
    }
    fn apply<'a>(
        &self,
        record: RecordView<'a>,
        arena: &'a TransformArena,
    ) -> crate::error::Result<TransformResult<'a>> {
        Ok(TransformResult {
            record: record.with_sequence_and_quality(
                arena.alloc_slice_copy(record.sequence()),
                arena.alloc_slice_copy(record.quality()),
            )?,
            applied: true,
        })
    }
}
impl PrepareExecutionStep for ArenaCopy {
    fn prepare(&self) -> crate::error::Result<Box<dyn plan::ExecutionStep>> {
        Ok(Box::new(TransformStep(Self)))
    }
}

#[test]
fn read_set_runner_composes_owned_delayed_and_immediate_units() {
    let finishes = Arc::new(AtomicUsize::new(0));
    for separated in [false, true] {
        let recipe = Plan::new()
            .step(ArenaCopy)
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)));
        let recipe = if separated {
            recipe.step(ArenaCopy)
        } else {
            recipe
        };
        let recipe = recipe
            .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
            .step(ArenaCopy);
        for _ in 0..2 {
            let mut plan = recipe.build().expect("prepare");
            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let mut emitted = Vec::new();
            let mut terminal = |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
                for record in outcome.emitted() {
                    observer.record_emitted(record.sequence().len());
                    emitted.push(record.sequence().to_vec());
                }
                Ok(())
            };
            let mut input = b"AAAA".to_vec();
            let quality = b"IIII";
            plan.execute(
                plan::ActiveUnit::Single(RecordView::new(b"x", &input, quality)),
                &mut observer,
                &mut terminal,
            )
            .expect("first");
            input.copy_from_slice(b"CCCC");
            plan.execute(
                plan::ActiveUnit::Single(RecordView::new(b"x", &input, quality)),
                &mut observer,
                &mut terminal,
            )
            .expect("second");
            input.copy_from_slice(b"GGGG");
            plan.execute(
                plan::ActiveUnit::Single(RecordView::new(b"x", &input, quality)),
                &mut observer,
                &mut terminal,
            )
            .expect("third");
            assert_eq!(observer.reads_emitted, 1);
            let partial = observer
                .plan()
                .expect("the initialized observer should retain its plan summary");
            assert!(!partial.drained());
            let buffered = partial
                .stages()
                .iter()
                .find(|stage| stage.code() == "buffer")
                .expect("buffer stage");
            assert_eq!(buffered.entered().units(), 3);
            assert_eq!(buffered.emitted().units(), 2);
            let stats = plan.finish(&mut observer, &mut terminal).expect("finish");
            assert!(
                observer
                    .plan()
                    .expect("the initialized observer should retain its plan summary")
                    .drained()
            );
            assert_eq!(
                stats,
                vec![
                    plan::ReadSetStats {
                        ingested: 3,
                        ingested_reads: 3,
                        emitted: 3,
                        emitted_reads: 3,
                    };
                    2
                ]
            );
            assert_eq!(
                emitted,
                [b"GGGG".to_vec(), b"AAAA".to_vec(), b"CCCC".to_vec()]
            );
            assert_eq!(
                observer.transform_counts["copy"],
                if separated { 9 } else { 6 }
            );
        }
    }
    assert_eq!(finishes.load(Ordering::SeqCst), 8);
}

#[test]
fn read_set_empty_finish_and_pair_rejection_reach_terminal() {
    let finishes = Arc::new(AtomicUsize::new(0));
    let mut plan = Plan::new()
        .step(MinLength::new(6))
        .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
        .build()
        .expect("prepare");
    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let mut rejections = 0;
    let mut terminal = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
        rejections += outcome.rejection_count();
        Ok(())
    };
    plan.execute(
        plan::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
        &mut observer,
        &mut terminal,
    )
    .expect("rejected");
    let stats = plan.finish(&mut observer, &mut terminal).expect("finish");
    assert_eq!(rejections, 1);
    assert_eq!(stats, [plan::ReadSetStats::default()]);
    assert_eq!(finishes.load(Ordering::SeqCst), 1);
}

#[test]
fn read_set_error_poisoning_skips_all_finalization() {
    let finishes = Arc::new(AtomicUsize::new(0));
    let mut plan = Plan::new()
        .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
        .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
        .build()
        .expect("prepare");
    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let mut terminal =
        |_: &ExecutionOutcome<'_>, _: &mut RunObserver| -> crate::error::Result<()> {
            Err(InternalError::PlanInvariant {
                detail: "sink failure".to_owned(),
            }
            .into())
        };
    for _ in 0..2 {
        plan.execute(
            plan::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut terminal,
        )
        .expect("ingest");
    }
    assert!(
        plan.execute(
            plan::ActiveUnit::Single(record(b"ACGT")),
            &mut observer,
            &mut terminal
        )
        .is_err()
    );
    assert!(plan.finish(&mut observer, &mut terminal).is_err());
    assert_eq!(finishes.load(Ordering::SeqCst), 0);
}
struct FailingFinish;
impl PrepareExecutionStep<dyn ReadSetTransform> for FailingFinish {
    fn prepare(&self) -> crate::error::Result<Box<dyn ReadSetTransform>> {
        Ok(Box::new(Self))
    }
}
impl ReadSetTransform for FailingFinish {
    fn code(&self) -> &'static str {
        "failing_finish"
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
        _: &mut dyn ActiveUnitSink,
        _control: &RunControl,
    ) -> crate::error::Result<()> {
        Err(InternalError::PlanInvariant {
            detail: "finish failure".to_owned(),
        }
        .into())
    }
}
#[test]
fn read_set_finish_failure_does_not_finish_downstream() {
    let finishes = Arc::new(AtomicUsize::new(0));
    let mut plan = Plan::new()
        .read_set_transform(FailingFinish)
        .read_set_transform(BufferDefinition(Arc::clone(&finishes)))
        .build()
        .expect("prepare");
    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let mut terminal = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
    assert!(plan.finish(&mut observer, &mut terminal).is_err());
    assert_eq!(finishes.load(Ordering::SeqCst), 0);
}
#[test]
fn read_set_runner_preserves_stream_only_orphan_outcome() {
    let mut plan = Plan::new()
        .step(MinLength::new(6))
        .orphan_policy(OrphanPolicy::EmitOrphan)
        .build()
        .expect("prepare");
    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let mut seen = None;
    let mut terminal = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
        seen = Some((outcome.rejection_count(), outcome.emitted().count()));
        Ok(())
    };
    plan.execute(
        plan::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
        &mut observer,
        &mut terminal,
    )
    .expect("ingest");
    plan.finish(&mut observer, &mut terminal).expect("finish");
    assert_eq!(seen, Some((1, 1)));
}

#[test]
fn mixed_boundary_counts_precede_downstream_orphan_filtering() {
    let mut plan = Plan::new()
        .read_set_transform(ForwardSet)
        .step(MinLength::new(6))
        .step(ArenaCopy)
        .read_set_transform(ForwardSet)
        .orphan_policy(OrphanPolicy::EmitOrphan)
        .build()
        .expect("prepare");
    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
    plan.execute(
        plan::ActiveUnit::Single(record(b"ACGTAC")),
        &mut observer,
        &mut output,
    )
    .expect("single");
    plan.execute(
        plan::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
        &mut observer,
        &mut output,
    )
    .expect("pair");
    let counts = plan.finish(&mut observer, &mut output).expect("finish");
    assert_eq!(
        counts,
        [
            plan::ReadSetStats {
                ingested: 2,
                ingested_reads: 3,
                emitted: 2,
                emitted_reads: 3
            },
            plan::ReadSetStats {
                ingested: 2,
                ingested_reads: 2,
                emitted: 2,
                emitted_reads: 2
            },
        ]
    );
    assert_eq!(observer.reads_rejected, 1);
    assert_eq!(observer.rejection_counts["too_short"], 1);
}

#[test]
fn orphan_rejection_survives_forward_and_buffer_boundaries() {
    let mut plan = Plan::new()
        .step(MinLength::new(6))
        .read_set_transform(ForwardSet)
        .read_set_transform(BufferDefinition(Arc::new(AtomicUsize::new(0))))
        .orphan_policy(OrphanPolicy::EmitOrphan)
        .build()
        .expect("prepare");
    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
    plan.execute(
        plan::ActiveUnit::Pair(pair(b"ACGTAC", b"ACGT")),
        &mut observer,
        &mut output,
    )
    .expect("pair");
    let counts = plan.finish(&mut observer, &mut output).expect("finish");
    assert_eq!(
        counts,
        [plan::ReadSetStats {
            ingested: 1,
            ingested_reads: 1,
            emitted: 1,
            emitted_reads: 1
        }; 2]
    );
    assert_eq!(observer.reads_rejected, 1);
    assert_eq!(observer.rejection_counts["too_short"], 1);
}

#[test]
fn boundary_shapes_and_successful_stop() {
    let empty = Plan::new().build().expect("empty");
    assert!(empty.worker.steps.is_empty() && empty.boundary.is_none());
    let plan = Plan::new()
        .read_set_transform(ForwardSet)
        .read_set_transform(ForwardSet)
        .step(MinLength::new(6))
        .read_set_transform(ForwardSet)
        .build()
        .expect("prepare");
    assert!(plan.worker.steps.is_empty());
    let first = &plan.boundary.as_ref().expect("leading").downstream;
    assert!(first.worker.steps.is_empty());
    let second = &first.boundary.as_ref().expect("consecutive").downstream;
    assert_eq!(second.worker.steps.len(), 1);
    let last = &second.boundary.as_ref().expect("trailing").downstream;
    assert!(last.worker.steps.is_empty() && last.boundary.is_none());
    let mut plan = plan;
    let mut observer = RunObserver::new("test".to_owned());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let mut seen = Vec::new();
    let mut output = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
        seen.push((outcome.rejection_count(), outcome.emitted().count()));
        Ok(())
    };
    plan.execute(
        plan::ActiveUnit::Single(record(b"ACGT")),
        &mut observer,
        &mut output,
    )
    .expect("stop");
    plan.execute(
        plan::ActiveUnit::Single(record(b"ACGTAC")),
        &mut observer,
        &mut output,
    )
    .expect("continue");
    let counts = plan.finish(&mut observer, &mut output).expect("finish");
    assert_eq!(seen, [(1, 0), (0, 1)]);
    assert_eq!(
        counts,
        [
            plan::ReadSetStats {
                ingested: 2,
                ingested_reads: 2,
                emitted: 2,
                emitted_reads: 2,
            },
            plan::ReadSetStats {
                ingested: 2,
                ingested_reads: 2,
                emitted: 2,
                emitted_reads: 2,
            },
            plan::ReadSetStats {
                ingested: 1,
                ingested_reads: 1,
                emitted: 1,
                emitted_reads: 1,
            }
        ]
    );
}

#[test]
fn long_chains_drop_iteratively_on_abandonment_and_prepare_failure() {
    const N: usize = 20000;
    for fail in [false, true] {
        let drops = Arc::new(AtomicUsize::new(0));
        let mut plan = Plan::new();
        for _ in 0..N {
            plan = plan.read_set_transform(TrackedDefinition {
                drops: Arc::clone(&drops),
                fail: false,
            });
        }
        if fail {
            plan = plan.step(TrackedDefinition {
                drops: Arc::clone(&drops),
                fail: true,
            });
        }
        if fail {
            assert!(plan.build().is_err());
        } else {
            drop(
                plan.build()
                    .expect("prepare")
                    .with_control(&RunControl::default()),
            );
        }
        assert_eq!(drops.load(Ordering::SeqCst), N + usize::from(fail));
    }
}
