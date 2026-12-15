use super::*;

/// Emits one unique value followed by duplicates, cancelling inside the otherwise invisible tail.
struct DuplicateTail<'a> {
    control: &'a RunControl,
    visited: &'a std::cell::Cell<usize>,
}

impl VisitSortedItems for DuplicateTail<'_> {
    type Record = u32;
    type Error = std::convert::Infallible;

    fn visit_items<F, E>(
        self,
        mut sink: F,
    ) -> std::result::Result<(), SortedItemsError<Self::Error, E>>
    where
        F: FnMut(&u32) -> std::result::Result<(), E>,
    {
        for index in 0..10_000 {
            self.visited.set(index + 1);

            if index == 512 {
                self.control.cancel();
            }

            sink(&7).map_err(SortedItemsError::Sink)?;
        }

        Ok(())
    }
}

#[test]
fn cancellation_checks_every_raw_item_before_deduplication() {
    let control = RunControl::cancellable();
    let visited = std::cell::Cell::new(0);
    let source = CheckedItems {
        source: DuplicateTail {
            control: &control,
            visited: &visited,
        },
        control: &control,
    };
    let mut emitted = Vec::new();

    let result = Deduplicated::new(source, Some(AdjacentDedup::new(|a: &u32, b: &u32| a == b)))
        .visit_items(|record| {
            emitted.push(*record);
            Ok::<(), RunError>(())
        });

    assert!(matches!(
        result,
        Err(SortedItemsError::Source(RunError::Cancelled))
    ));
    assert_eq!(emitted, [7]);
    assert_eq!(visited.get(), 513);
}

struct CancelSink<'a> {
    control: &'a RunControl,
    calls: usize,
    fail: bool,
}

impl ActiveUnitSink for CancelSink<'_> {
    fn emit_unit(&mut self, _: ActiveUnit<'_>) -> Result<()> {
        self.calls += 1;
        self.control.cancel();

        if self.fail {
            return Err(invariant("first sink failure"));
        }

        Ok(())
    }
}

#[test]
fn precancelled_sort_finish_releases_spills_without_emitting() {
    for paired in [false, true] {
        let dir = tempfile::tempdir().expect("temporary directory");
        let mut cfg = config(paired, true);
        cfg.memory_budget = 1;
        cfg.temp_dir = Some(dir.path().to_owned());
        let mut worker = cfg.prepare().expect("prepare");
        let mut output = Collect::default();

        for _ in 0..4 {
            worker
                .ingest(
                    ActiveUnit::Single(RecordView::new(b"x", b"AA", b"II")),
                    &mut output,
                )
                .expect("ingest");
        }

        assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 0);

        let control = RunControl::cancellable();
        control.cancel();

        assert!(matches!(
            worker.finish(&mut output, &control),
            Err(RunError::Cancelled)
        ));
        assert!(
            output.units.is_empty(),
            "unexpected units: {:?}",
            output.units
        );
        assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
    }
}

#[test]
fn spilled_duplicate_tail_cancels_and_preserves_first_sink_failure() {
    for paired in [false, true] {
        for fail in [false, true] {
            let dir = tempfile::tempdir().expect("temporary directory");
            let mut cfg = config(paired, true);
            cfg.memory_budget = 1;
            cfg.temp_dir = Some(dir.path().to_owned());
            let mut worker = cfg.prepare().expect("prepare");
            let control = RunControl::cancellable();
            let mut output = CancelSink {
                control: &control,
                calls: 0,
                fail,
            };

            for _ in 0..16 {
                worker
                    .ingest(
                        ActiveUnit::Single(RecordView::new(b"x", b"AA", b"II")),
                        &mut output,
                    )
                    .expect("ingest");
            }

            assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 1);

            let error = worker
                .finish(&mut output, &control)
                .expect_err("cancel or sink failure");

            if fail {
                assert!(matches!(error,
                    RunError::Internal(InternalError::PlanInvariant { detail })
                        if detail == "first sink failure"
                ));
            } else {
                assert!(matches!(error, RunError::Cancelled));
            }

            assert_eq!(output.calls, 1);
            assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
        }
    }
}

struct FailingSource<'a>(&'a RunControl);

impl VisitSortedItems for FailingSource<'_> {
    type Record = u32;
    type Error = std::io::Error;

    fn visit_items<F, E>(self, _: F) -> std::result::Result<(), SortedItemsError<Self::Error, E>>
    where
        F: FnMut(&u32) -> std::result::Result<(), E>,
    {
        self.0.cancel();

        Err(SortedItemsError::Source(std::io::Error::other(
            "first drain failure",
        )))
    }
}

#[test]
fn source_drain_failure_wins_over_concurrent_cancellation() {
    let control = RunControl::cancellable();

    let result = CheckedItems {
        source: FailingSource(&control),
        control: &control,
    }
    .visit_items(|_| Ok::<(), RunError>(()))
    .map_err(map_visit);

    assert!(matches!(result,
        Err(RunError::Io(crate::error::IoError::Sort { operation: "drain", source }))
            if source.to_string() == "first drain failure"
    ));
}
