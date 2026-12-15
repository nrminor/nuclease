//! Deliver sorted records, checking cancellation before any duplicate is skipped.

use std::error::Error;

use spillover::{AdjacentDedup, SortedItemsError, dedup::Deduplicated, sorter::VisitSortedItems};
use spillover_bio::{QualityPart, ReadPair, SeqRecord, sort::RecordDedup};

use super::{SortWorker, sort_error, storage::Storage};
use crate::{
    control::RunControl,
    error::{Result, RunError},
    plan::{ActiveUnit, ActiveUnitSink},
    record::{InputSource, RecordPair, RecordView},
};

type StoredPair = ReadPair<SeqRecord, Option<SeqRecord>>;

pub(super) fn run(
    worker: SortWorker,
    downstream: &mut dyn ActiveUnitSink,
    control: &RunControl,
) -> Result<()> {
    control.check()?;
    let provenance = worker.provenance.view();

    match worker.storage {
        Storage::Single(sorter) => {
            let source = sorter
                .finish()
                .map_err(|error| sort_error("finish", error))?;
            let items = CheckedItems { source, control };
            let algorithm = worker.dedup.then(RecordDedup::by_sequence);

            Deduplicated::new(items, algorithm)
                .visit_items(|record| {
                    downstream.emit_unit(ActiveUnit::Single(view(record, provenance)))
                })
                .map_err(map_visit)
        }
        Storage::Pair(sorter) => {
            let source = sorter
                .finish()
                .map_err(|error| sort_error("finish", error))?;
            let items = CheckedItems { source, control };
            let algorithm = worker.dedup.then(|| AdjacentDedup::new(same_sequences));

            Deduplicated::new(items, algorithm)
                .visit_items(|pair| {
                    let left = view(pair.r1(), provenance);
                    let unit = match pair.r2().as_ref() {
                        Some(right) => ActiveUnit::Pair(RecordPair::from_preserved_mates(
                            left,
                            view(right, provenance),
                        )),
                        None => ActiveUnit::Single(left),
                    };

                    downstream.emit_unit(unit)
                })
                .map_err(map_visit)
        }
    }
}

fn same_sequences(a: &StoredPair, b: &StoredPair) -> bool {
    let a2 = a.r2().as_ref().map(SeqRecord::sequence);
    let b2 = b.r2().as_ref().map(SeqRecord::sequence);
    a.r1().sequence() == b.r1().sequence() && a2 == b2
}

fn view<'a>(record: &'a impl QualityPart, source: Option<InputSource<'a>>) -> RecordView<'a> {
    let record = RecordView::new(record.name(), record.sequence(), record.quality());
    match source {
        Some(source) => record.with_source(source),
        None => record,
    }
}

pub(super) fn map_visit(error: SortedItemsError<RunError, RunError>) -> RunError {
    match error {
        SortedItemsError::Source(error) | SortedItemsError::Sink(error) => error,
    }
}

/// Checks every raw item before deduplication, including duplicate-only tails.
pub(super) struct CheckedItems<'a, S> {
    pub(super) source: S,
    pub(super) control: &'a RunControl,
}

enum VisitFailure<E> {
    /// Cancellation detected before passing a raw item to the next visitor.
    Cancelled,

    /// The next visitor failed; preserve that error without checking cancellation again.
    Sink(E),
}

impl<S> VisitSortedItems for CheckedItems<'_, S>
where
    S: VisitSortedItems,
    S::Error: Error + Send + Sync + 'static,
{
    type Record = S::Record;
    type Error = RunError;

    fn visit_items<F, E>(
        self,
        mut sink: F,
    ) -> std::result::Result<(), SortedItemsError<RunError, E>>
    where
        F: FnMut(&Self::Record) -> std::result::Result<(), E>,
    {
        self.source
            .visit_items(|record| {
                self.control.check().map_err(|_| VisitFailure::Cancelled)?;

                sink(record).map_err(VisitFailure::Sink)
            })
            .map_err(|error| match error {
                SortedItemsError::Source(source) => {
                    SortedItemsError::Source(sort_error("drain", source))
                }

                SortedItemsError::Sink(VisitFailure::Cancelled) => {
                    SortedItemsError::Source(RunError::Cancelled)
                }

                SortedItemsError::Sink(VisitFailure::Sink(error)) => SortedItemsError::Sink(error),
            })
    }
}
