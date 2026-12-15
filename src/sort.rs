//! Spill-backed whole-read-set sorting and exact sequence deduplication.

use std::{error::Error, path::PathBuf};

use spillover::{
    AdjacentDedup, SortedItemsError,
    dedup::{Deduplicated, NoDedup},
    merge::MergeConfig,
    sorter::VisitSortedItems,
};
use spillover_bio::{
    Builder, DryIceCodec, QualityPart, ReadPair, SeqRecord, SeqRecordView,
    codec::OrphanPairCodec,
    radix::RadixThenRefine,
    sort::{
        ILLUMINA_ORPHAN_PAIR_ORDER, KeyedArenaSorter, OrphanPairSequenceOrder, RecordDedup,
        SequenceOrder, ThenName, ThenQuality,
    },
};

use crate::{
    control::RunControl,
    error::{InternalError, IoError, Result, RunError},
    plan::{ActiveUnit, ActiveUnitSink, PrepareExecutionStep, ReadSetTransform},
    record::{InputSource, RecordPair, RecordView},
};

type SingleSorter =
    KeyedArenaSorter<ThenQuality<SequenceOrder<38>>, DryIceCodec, NoDedup, RadixThenRefine<38>>;
type StoredPair = ReadPair<SeqRecord, Option<SeqRecord>>;
type PairOrder = ThenName<ThenQuality<OrphanPairSequenceOrder<38>>>;
type PairSorter = KeyedArenaSorter<PairOrder, OrphanPairCodec<DryIceCodec>>;

/// Reusable sorting and optional deduplication stage for singles or paired-stream units.
///
/// Every admitted record must have the same provenance, including both mates;
/// a stream with no provenance is also supported.
pub(crate) struct SortConfig {
    pub(crate) paired: bool,
    pub(crate) memory_budget: usize,
    pub(crate) temp_dir: Option<PathBuf>,
    pub(crate) dedup: bool,
}

enum SortStorage {
    Single(SingleSorter),
    Pair(PairSorter),
}

#[derive(PartialEq, Eq)]
enum OwnedSource {
    #[cfg(feature = "server")]
    UploadedSingle,

    #[cfg(feature = "server")]
    UploadedInterleavedPaired,

    Ena(String),
    LocalSingle(PathBuf),
    LocalInterleavedPaired(PathBuf),
    LocalPaired(PathBuf, PathBuf),
}

impl OwnedSource {
    fn capture(source: InputSource<'_>) -> Self {
        match source {
            #[cfg(feature = "server")]
            InputSource::UploadedSingle => Self::UploadedSingle,

            #[cfg(feature = "server")]
            InputSource::UploadedInterleavedPaired => Self::UploadedInterleavedPaired,

            InputSource::Ena { accession } => Self::Ena(accession.to_owned()),
            InputSource::LocalSingle { input } => Self::LocalSingle(input.to_owned()),
            InputSource::LocalInterleavedPaired { input } => {
                Self::LocalInterleavedPaired(input.to_owned())
            }
            InputSource::LocalPaired { input1, input2 } => {
                Self::LocalPaired(input1.to_owned(), input2.to_owned())
            }
        }
    }

    fn view(&self) -> InputSource<'_> {
        match self {
            #[cfg(feature = "server")]
            Self::UploadedSingle => InputSource::UploadedSingle,

            #[cfg(feature = "server")]
            Self::UploadedInterleavedPaired => InputSource::UploadedInterleavedPaired,

            Self::Ena(accession) => InputSource::Ena { accession },
            Self::LocalSingle(input) => InputSource::LocalSingle { input },
            Self::LocalInterleavedPaired(input) => InputSource::LocalInterleavedPaired { input },
            Self::LocalPaired(input1, input2) => InputSource::LocalPaired { input1, input2 },
        }
    }
}

enum SourceState {
    Unseen,
    Absent,
    Known(OwnedSource),
}

struct SortWorker {
    storage: SortStorage,
    source: SourceState,
    dedup: bool,
}

impl PrepareExecutionStep<dyn ReadSetTransform> for SortConfig {
    fn prepare(&self) -> Result<Box<dyn ReadSetTransform>> {
        let mut merge = MergeConfig::default();
        merge.temp_dir.clone_from(&self.temp_dir);
        let storage = if self.paired {
            SortStorage::Pair(
                Builder::new()
                    .sort_by(ILLUMINA_ORPHAN_PAIR_ORDER.then_by_quality().then_by_name())
                    .codec(DryIceCodec::new().orphan_pairs())
                    .measured_budget(self.memory_budget)
                    .merge_config(merge)
                    .build(),
            )
        } else {
            SortStorage::Single(
                Builder::new()
                    .sort_by_illumina_and_quality()
                    .measured_budget(self.memory_budget)
                    .merge_config(merge)
                    .build(),
            )
        };
        Ok(Box::new(SortWorker {
            storage,
            source: SourceState::Unseen,
            dedup: self.dedup,
        }))
    }
}

fn sort_error(operation: &'static str, source: impl Error + Send + Sync + 'static) -> RunError {
    IoError::Sort {
        operation,
        source: Box::new(source),
    }
    .into()
}

fn invariant(detail: &str) -> RunError {
    InternalError::PlanInvariant {
        detail: detail.to_owned(),
    }
    .into()
}

fn borrowed(record: RecordView<'_>) -> SeqRecordView<'_> {
    SeqRecordView::new(record.header(), record.sequence(), record.quality())
}

fn view<'a>(record: &'a impl QualityPart, source: Option<&'a OwnedSource>) -> RecordView<'a> {
    let record = RecordView::new(record.name(), record.sequence(), record.quality());
    match source {
        Some(source) => record.with_source(source.view()),
        None => record,
    }
}

fn map_visit(error: SortedItemsError<RunError, RunError>) -> RunError {
    match error {
        SortedItemsError::Source(error) | SortedItemsError::Sink(error) => error,
    }
}

/// Checks every raw item before deduplication, including duplicate-only tails.
struct CheckedItems<'a, S> {
    source: S,
    control: &'a RunControl,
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

impl SortWorker {
    fn check_source(&mut self, source: Option<InputSource<'_>>) -> Result<()> {
        match &self.source {
            SourceState::Unseen => {
                self.source = source.map_or(SourceState::Absent, |value| {
                    SourceState::Known(OwnedSource::capture(value))
                });
            }
            SourceState::Absent if source.is_none() => {}
            SourceState::Known(existing) if Some(existing.view()) == source => {}
            _ => {
                return Err(invariant(
                    "sort received records with differing input provenance",
                ));
            }
        }
        Ok(())
    }
}

impl ReadSetTransform for SortWorker {
    fn code(&self) -> &'static str {
        if self.dedup { "dedup" } else { "sort" }
    }

    fn ingest(&mut self, unit: ActiveUnit<'_>, _downstream: &mut dyn ActiveUnitSink) -> Result<()> {
        let (first, second) = match unit {
            ActiveUnit::Single(record) => (record, None),
            ActiveUnit::Pair(pair) => (pair.left(), Some(pair.right())),
        };
        if second.is_some() && matches!(self.storage, SortStorage::Single(_)) {
            return Err(invariant("sort received a pair in a single stream"));
        }
        self.check_source(first.source())?;
        if let Some(second) = second {
            self.check_source(second.source())?;
        }

        match &mut self.storage {
            SortStorage::Single(sorter) => sorter
                .push(&borrowed(first))
                .map_err(|error| sort_error("ingest", error)),
            SortStorage::Pair(sorter) => {
                let stored =
                    ReadPair::from_optional_mates(Some(borrowed(first)), second.map(borrowed))
                        .ok_or_else(|| invariant("nonempty execution unit became empty"))?;
                sorter
                    .push(&stored)
                    .map_err(|error| sort_error("ingest", error))
            }
        }
    }

    fn finish(
        self: Box<Self>,
        downstream: &mut dyn ActiveUnitSink,
        control: &RunControl,
    ) -> Result<()> {
        control.check()?;

        let Self {
            storage,
            source,
            dedup,
        } = *self;
        let source = match &source {
            SourceState::Known(source) => Some(source),
            SourceState::Unseen | SourceState::Absent => None,
        };
        match storage {
            SortStorage::Single(sorter) => {
                let output = sorter
                    .finish()
                    .map_err(|error| sort_error("finish", error))?;
                let algorithm = dedup.then(RecordDedup::by_sequence);

                Deduplicated::new(
                    CheckedItems {
                        source: output,
                        control,
                    },
                    algorithm,
                )
                .visit_items(|record| {
                    downstream.emit_unit(ActiveUnit::Single(view(record, source)))
                })
                .map_err(map_visit)
            }
            SortStorage::Pair(sorter) => {
                let output = sorter
                    .finish()
                    .map_err(|error| sort_error("finish", error))?;
                let algorithm = dedup.then(|| {
                    AdjacentDedup::new(|a: &StoredPair, b: &StoredPair| {
                        a.r1().sequence() == b.r1().sequence()
                            && a.r2().as_ref().map(SeqRecord::sequence)
                                == b.r2().as_ref().map(SeqRecord::sequence)
                    })
                });
                Deduplicated::new(
                    CheckedItems {
                        source: output,
                        control,
                    },
                    algorithm,
                )
                .visit_items(|pair| {
                    let left = view(pair.r1(), source);
                    let unit = match pair.r2().as_ref() {
                        Some(right) => ActiveUnit::Pair(RecordPair::from_preserved_mates(
                            left,
                            view(right, source),
                        )),
                        None => ActiveUnit::Single(left),
                    };

                    downstream.emit_unit(unit)
                })
                .map_err(map_visit)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::{path::Path, process::ExitCode};

    use super::{CheckedItems, SortConfig};
    use crate::control::RunControl;
    use crate::{
        error::{InternalError, Result, RunError},
        filter::MinLengthFilter,
        observer::RunObserver,
        plan::{
            ActiveUnit, ActiveUnitSink, BuildPlan, Execute, OrphanPolicy, Plan,
            PrepareExecutionStep,
        },
        record::{InputSource, RecordPair, RecordView},
    };
    use spillover::{
        AdjacentDedup, SortedItemsError, dedup::Deduplicated, sorter::VisitSortedItems,
    };

    type CollectedRecord = (Vec<u8>, Vec<u8>, Vec<u8>);

    #[derive(Default)]
    struct Collect {
        units: Vec<Vec<CollectedRecord>>,
        sources: Vec<Option<String>>,
        fail: bool,
    }

    impl ActiveUnitSink for Collect {
        fn emit_unit(&mut self, unit: ActiveUnit<'_>) -> Result<()> {
            if self.fail {
                return Err(InternalError::PlanInvariant {
                    detail: "sink failure".into(),
                }
                .into());
            }
            let mut records = Vec::new();
            let mut add = |record: RecordView<'_>| {
                self.sources
                    .push(record.source().map(|source| format!("{source:?}")));
                records.push((
                    record.header().to_vec(),
                    record.sequence().to_vec(),
                    record.quality().to_vec(),
                ));
            };
            match unit {
                ActiveUnit::Single(record) => add(record),
                ActiveUnit::Pair(pair) => {
                    add(pair.left());
                    add(pair.right());
                }
            }
            self.units.push(records);
            Ok(())
        }
    }

    fn config(paired: bool, dedup: bool) -> SortConfig {
        SortConfig {
            paired,
            dedup,
            memory_budget: 140_000,
            temp_dir: None,
        }
    }

    #[test]
    fn mixed_units_deduplicate_atomically_and_distinguish_absent_mates() {
        for dedup in [false, true] {
            let dir = tempfile::tempdir().expect("temporary directory");
            let mut cfg = config(true, dedup);
            cfg.memory_budget = 1;
            cfg.temp_dir = Some(dir.path().to_owned());
            let mut worker = cfg.prepare().expect("prepare");
            let mut output = Collect::default();
            for (name, first, second) in [
                ("pair", b"AA".as_slice(), Some(b"CC".as_slice())),
                ("single", b"AA", None),
                ("empty", b"AA", Some(b"")),
                ("reverse", b"CC", Some(b"AA")),
                ("pair-copy", b"AA", Some(b"CC")),
                ("single-copy", b"AA", None),
            ] {
                let first = RecordView::new(name.as_bytes(), first, b"II");
                let unit = match second {
                    Some(sequence) => ActiveUnit::Pair(RecordPair::from_preserved_mates(
                        first,
                        RecordView::new(name.as_bytes(), sequence, &b"II"[..sequence.len()]),
                    )),
                    None => ActiveUnit::Single(first),
                };
                worker.ingest(unit, &mut output).expect("mixed ingest");
            }
            assert!(output.units.is_empty(), "sorting defers output");
            assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 1);
            worker.finish(&mut output, &RunControl::default()).expect(
                "finishing the mixed-unit fixture should drain every accepted single and pair",
            );
            let shapes: Vec<_> = output
                .units
                .iter()
                .map(|unit| {
                    (
                        unit[0].1.as_slice(),
                        unit.get(1).map(|read| read.1.as_slice()),
                    )
                })
                .collect();
            let single = (b"AA".as_slice(), None);
            let empty = (b"AA".as_slice(), Some(b"".as_slice()));
            let pair = (b"AA".as_slice(), Some(b"CC".as_slice()));
            let reverse = (b"CC".as_slice(), Some(b"AA".as_slice()));
            if dedup {
                assert_eq!(shapes, [single, empty, pair, reverse]);
            } else {
                assert_eq!(shapes, [single, single, empty, pair, pair, reverse]);
            }
            assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
        }
    }

    #[test]
    fn mixed_spills_preserve_payloads_sources_and_first_sorted_representatives() {
        let mut previous = None;
        for memory_budget in [1, 8 * 1024 * 1024] {
            let dir = tempfile::tempdir().expect("temporary directory");
            let mut cfg = config(true, true);
            cfg.memory_budget = memory_budget;
            cfg.temp_dir = Some(dir.path().to_owned());
            let mut worker = cfg.prepare().expect("prepare");
            let mut output = Collect::default();
            let source = InputSource::LocalInterleavedPaired {
                input: Path::new("paired.fastq"),
            };
            for (name, mate, base, quality) in [
                ("single-loser", None, b'A', b'I'),
                ("pair-loser/1", Some("pair-loser/2"), b'A', b'I'),
                ("orphan/2", None, b'T', b'J'),
                ("pair-winner/1", Some("pair-winner/2"), b'A', b'!'),
                ("single-winner", None, b'A', b'!'),
            ] {
                let sequence = vec![base; 40_000];
                let qualities = vec![quality; sequence.len()];
                let second_sequence = vec![b'C'; sequence.len()];
                let first =
                    RecordView::new(name.as_bytes(), &sequence, &qualities).with_source(source);
                let unit = match mate {
                    Some(name) => ActiveUnit::Pair(RecordPair::from_preserved_mates(
                        first,
                        RecordView::new(name.as_bytes(), &second_sequence, &qualities)
                            .with_source(source),
                    )),
                    None => ActiveUnit::Single(first),
                };
                worker.ingest(unit, &mut output).expect("mixed ingest");
            }
            if memory_budget == 1 {
                assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 1);
            }
            assert!(
                output.units.is_empty(),
                "unexpected units: {:?}",
                output.units
            );
            worker
                .finish(&mut output, &RunControl::default())
                .expect("finish");
            let names: Vec<_> = output
                .units
                .iter()
                .flatten()
                .map(|r| r.0.as_slice())
                .collect();
            assert_eq!(
                names,
                [
                    b"single-winner".as_slice(),
                    b"pair-winner/1",
                    b"pair-winner/2",
                    b"orphan/2"
                ]
            );
            let fields: Vec<_> = output
                .units
                .iter()
                .flatten()
                .map(|r| (&r.1, &r.2))
                .collect();
            for ((sequence, quality), (base, score)) in
                fields
                    .into_iter()
                    .zip([(b'A', b'!'), (b'A', b'!'), (b'C', b'!'), (b'T', b'J')])
            {
                assert_eq!(sequence, &vec![base; 40_000]);
                assert_eq!(quality, &vec![score; 40_000]);
            }
            assert_eq!(output.sources, vec![Some(format!("{source:?}")); 4]);
            assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
            if let Some(expected) = previous {
                assert_eq!(output.units, expected);
            }
            previous = Some(output.units);
        }
    }

    #[test]
    fn filter_survivors_cross_spilled_sorting_with_the_existing_orphan_policy() {
        for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
            let dir = tempfile::tempdir().expect("temporary directory");
            let mut cfg = config(true, true);
            cfg.memory_budget = 1;
            cfg.temp_dir = Some(dir.path().to_owned());
            let mut plan = Plan::new()
                .min_length(2)
                .orphan_policy(policy)
                .read_set_transform(cfg)
                .build()
                .expect("plan");
            let mut observer = RunObserver::new("orphan-test".into());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let mut sequences = Vec::new();
            let mut output = |outcome: &crate::plan::ExecutionOutcome<'_>, _: &mut RunObserver| {
                sequences.extend(outcome.emitted().map(|r| r.sequence().to_vec()));
                Ok(())
            };
            for (left, right) in [(b"AA".as_slice(), b"C".as_slice()), (b"A", b"TT")] {
                // Bare identifiers do not encode mate side; both survivor paths must work.
                let pair = RecordPair::try_new(
                    RecordView::new(b"read", left, &b"II"[..left.len()]).into(),
                    RecordView::new(b"read", right, &b"II"[..right.len()]).into(),
                )
                .expect("pair");
                plan.execute(ActiveUnit::Pair(pair), &mut observer, &mut output)
                    .expect("filter and sort");
            }
            let counts = plan.finish(&mut observer, &mut output).expect("finish");
            assert_eq!(counts.len(), 1);
            assert_eq!(observer.reads_rejected, 2);
            if policy == OrphanPolicy::EmitOrphan {
                assert_eq!(sequences, [b"AA".to_vec(), b"TT".to_vec()]);
                assert_eq!(counts[0].ingested_reads, 2);
                assert_eq!(counts[0].emitted_reads, 2);
                assert_eq!(observer.reads_suppressed, 0);
            } else {
                assert!(sequences.is_empty(), "unexpected sequences: {sequences:?}");
                assert_eq!(counts[0].ingested_reads, 0);
                assert_eq!(counts[0].emitted_reads, 0);
                assert_eq!(observer.reads_suppressed, 2);
            }
            assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
        }
    }

    #[test]
    fn singles_sort_and_deduplicate_across_spills() {
        let dir = tempfile::tempdir().expect("temporary directory");
        let mut cfg = config(false, true);
        cfg.temp_dir = Some(dir.path().to_owned());
        let mut worker = cfg.prepare().expect("prepare");
        let mut output = Collect::default();
        // Long fields force several spill runs, while case and ambiguity collide in packed keys.
        for (name, byte, quality) in [
            (b"z".as_slice(), b'N', b'I'),
            (b"a", b'A', b'J'),
            (b"b", b'N', b'!'),
            (b"c", b'a', b'I'),
            (b"d", b'A', b'!'),
        ] {
            let seq = vec![byte; 40_000];
            let qual = vec![quality; seq.len()];
            let record = RecordView::new(name, &seq, &qual).with_source(InputSource::LocalSingle {
                input: Path::new("reads.fastq"),
            });
            worker
                .ingest(ActiveUnit::Single(record), &mut output)
                .expect("ingest");
        }
        worker
            .finish(&mut output, &RunControl::default())
            .expect("finish");
        assert_eq!(output.units.len(), 3);
        let mut names: Vec<_> = output.units.iter().map(|unit| unit[0].0.clone()).collect();
        names.sort();
        assert_eq!(names, [b"b".to_vec(), b"c".to_vec(), b"d".to_vec()]);
        assert!(output.sources.iter().all(|source| {
            source
                .as_ref()
                .is_some_and(|text| text.contains("reads.fastq"))
        }));
    }

    #[test]
    fn pair_dedup_preserves_membership_and_roles() {
        let mut worker = config(true, true).prepare().expect("prepare");
        let mut output = Collect::default();
        for (name1, name2, s1, s2) in [
            (
                b"one/1".as_slice(),
                b"one/2".as_slice(),
                b"AC".as_slice(),
                b"GT".as_slice(),
            ),
            (b"two/1", b"two/2", b"AC", b"GT"),
            (b"three/1", b"three/2", b"GT", b"AC"),
        ] {
            let left = RecordView::new(name1, s1, b"II");
            let right = RecordView::new(name2, s2, b"II");
            let pair = RecordPair::try_new(left.into(), right.into()).expect("valid pair");
            worker
                .ingest(ActiveUnit::Pair(pair), &mut output)
                .expect("ingest");
        }
        worker
            .finish(&mut output, &RunControl::default())
            .expect("finish");
        assert_eq!(output.units.len(), 2);
        for pair in output.units {
            assert_eq!(pair.len(), 2);
            assert!(pair[0].0.ends_with(b"/1"));
            assert!(pair[1].0.ends_with(b"/2"));
            assert_eq!(
                &pair[0].0[..pair[0].0.len() - 2],
                &pair[1].0[..pair[1].0.len() - 2]
            );
        }
    }

    #[test]
    fn pair_dedup_across_spilled_runs() {
        let dir = tempfile::tempdir().expect("temporary directory");
        let mut cfg = config(true, true);
        cfg.temp_dir = Some(dir.path().to_owned());
        let mut worker = cfg.prepare().expect("prepare");
        let mut output = Collect::default();
        for (left_name, right_name, base) in [
            (b"one/1".as_slice(), b"one/2".as_slice(), b'A'),
            (b"two/1", b"two/2", b'N'),
            (b"three/1", b"three/2", b'A'),
        ] {
            let left_seq = vec![base; 40_000];
            let right_seq = vec![b'T'; 40_000];
            let quality = vec![b'I'; 40_000];
            let left = RecordView::new(left_name, &left_seq, &quality);
            let right = RecordView::new(right_name, &right_seq, &quality);
            let pair = RecordPair::try_new(left.into(), right.into()).expect("pair");
            worker
                .ingest(ActiveUnit::Pair(pair), &mut output)
                .expect("ingest");
        }
        worker
            .finish(&mut output, &RunControl::default())
            .expect("finish");
        assert_eq!(output.units.len(), 2);
        for pair in &output.units {
            assert_eq!(
                &pair[0].0[..pair[0].0.len() - 2],
                &pair[1].0[..pair[1].0.len() - 2]
            );
        }
        assert_eq!(
            std::fs::read_dir(dir.path())
                .expect("read temp dir")
                .count(),
            0
        );
    }

    #[test]
    fn empty_and_sink_errors() {
        let worker = config(false, true).prepare().expect("prepare");
        let mut output = Collect::default();
        worker
            .finish(&mut output, &RunControl::default())
            .expect("empty");
        assert!(
            output.units.is_empty(),
            "unexpected units: {:?}",
            output.units
        );
        let mut worker = config(false, false).prepare().expect("prepare");
        worker
            .ingest(
                ActiveUnit::Single(RecordView::new(b"x", b"A", b"I")),
                &mut output,
            )
            .expect("ingest");
        output.fail = true;
        let error = worker
            .finish(&mut output, &RunControl::default())
            .expect_err("sink error");
        assert!(
            matches!(error, RunError::Internal(InternalError::PlanInvariant { detail }) if detail == "sink failure")
        );
    }

    #[test]
    fn sort_without_dedup_retains_duplicates() {
        let mut worker = config(false, false).prepare().expect("prepare");
        let mut output = Collect::default();
        for name in [b"a", b"b"] {
            worker
                .ingest(
                    ActiveUnit::Single(RecordView::new(name, b"AC", b"II")),
                    &mut output,
                )
                .expect("ingest");
        }
        worker
            .finish(&mut output, &RunControl::default())
            .expect("finish");
        assert_eq!(output.units.len(), 2);
    }

    #[test]
    fn reject_shape_and_source_mismatches() {
        let mut worker = config(false, false).prepare().expect("prepare");
        let mut output = Collect::default();
        let a = RecordView::new(b"a", b"A", b"I").with_source(InputSource::LocalSingle {
            input: Path::new("a"),
        });
        let b = RecordView::new(b"b", b"A", b"I").with_source(InputSource::LocalSingle {
            input: Path::new("b"),
        });
        worker
            .ingest(ActiveUnit::Single(a), &mut output)
            .expect("first");
        assert!(worker.ingest(ActiveUnit::Single(b), &mut output).is_err());
        let pair = RecordPair::try_new(
            RecordView::new(b"x/1", b"A", b"I").into(),
            RecordView::new(b"x/2", b"T", b"I").into(),
        )
        .expect("pair");
        assert!(worker.ingest(ActiveUnit::Pair(pair), &mut output).is_err());
    }

    #[test]
    fn mixed_spill_drain_stops_at_the_first_sink_error_and_cleans_up() {
        let dir = tempfile::tempdir().expect("temporary directory");
        let mut cfg = config(true, true);
        cfg.memory_budget = 1;
        cfg.temp_dir = Some(dir.path().to_owned());
        let mut plan = Plan::new().read_set_transform(cfg).build().expect("plan");
        let mut observer = RunObserver::new("sink-error".into());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut calls = 0;
        let mut accepted = Vec::new();
        let mut output = |outcome: &crate::plan::ExecutionOutcome<'_>, _: &mut RunObserver| {
            calls += 1;
            if calls == 2 {
                return Err(super::invariant("mixed sink failure"));
            }
            accepted.extend(outcome.emitted().map(|r| r.sequence().to_vec()));
            Ok(())
        };
        for unit in [
            ActiveUnit::Single(RecordView::new(b"first", b"AA", b"II")),
            ActiveUnit::Pair(RecordPair::from_preserved_mates(
                RecordView::new(b"pair/1", b"CC", b"II"),
                RecordView::new(b"pair/2", b"GG", b"II"),
            )),
            ActiveUnit::Single(RecordView::new(b"last", b"TT", b"II")),
        ] {
            plan.execute(unit, &mut observer, &mut output)
                .expect("execute");
        }
        assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 1);
        let error = plan
            .finish(&mut observer, &mut output)
            .expect_err("sink failure");
        assert!(matches!(error,
            RunError::Internal(InternalError::PlanInvariant { detail })
                if detail == "mixed sink failure"
        ));
        assert_eq!(calls, 2);
        assert_eq!(accepted, [b"AA".to_vec()]);
        assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
    }

    #[test]
    fn mixed_storage_rejects_source_changes_and_differing_mate_sources() {
        let absent = RecordView::new(b"read", b"AA", b"II");
        let a = absent.with_source(InputSource::LocalInterleavedPaired {
            input: Path::new("a.fastq"),
        });
        let b = absent.with_source(InputSource::LocalInterleavedPaired {
            input: Path::new("b.fastq"),
        });
        let pair = |left, right| ActiveUnit::Pair(RecordPair::from_preserved_mates(left, right));
        for (first, next) in [
            (ActiveUnit::Single(a), pair(b, b)),
            (pair(a, a), ActiveUnit::Single(b)),
            (ActiveUnit::Single(absent), pair(a, a)),
            (pair(a, a), ActiveUnit::Single(absent)),
            (pair(absent, absent), ActiveUnit::Single(a)),
            (ActiveUnit::Single(a), pair(absent, absent)),
            (ActiveUnit::Single(a), pair(a, b)),
            (ActiveUnit::Single(absent), pair(absent, a)),
        ] {
            let mut worker = config(true, false).prepare().expect("prepare");
            let mut output = Collect::default();
            worker.ingest(first, &mut output).expect("initial source");
            let error = worker
                .ingest(next, &mut output)
                .expect_err("source changed");
            assert!(matches!(error,
                RunError::Internal(InternalError::PlanInvariant { detail })
                    if detail == "sort received records with differing input provenance"
            ));
            assert!(
                output.units.is_empty(),
                "unexpected units: {:?}",
                output.units
            );
        }
    }

    #[test]
    fn spill_io_failure_is_not_an_internal_error() {
        let mut cfg = config(false, false);
        cfg.temp_dir = Some(Path::new("/definitely-nonexistent-nuclease-dir").to_owned());
        let mut worker = cfg.prepare().expect("prepare");
        let mut output = Collect::default();
        let seq = vec![b'A'; 100_000];
        let qual = vec![b'I'; seq.len()];
        let error = worker
            .ingest(
                ActiveUnit::Single(RecordView::new(b"x", &seq, &qual)),
                &mut output,
            )
            .err()
            .or_else(|| worker.finish(&mut output, &RunControl::default()).err())
            .expect("spill must fail");
        assert_eq!(error.exit_code(), ExitCode::from(74));
    }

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
                return Err(super::invariant("first sink failure"));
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

        fn visit_items<F, E>(
            self,
            _: F,
        ) -> std::result::Result<(), SortedItemsError<Self::Error, E>>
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
        .map_err(super::map_visit);

        assert!(matches!(result,
            Err(RunError::Io(crate::error::IoError::Sort { operation: "drain", source }))
                if source.to_string() == "first drain failure"
        ));
    }
}
