//! Spill-backed whole-read-set sorting and exact sequence deduplication.

use std::{error::Error, path::PathBuf};

use spillover::{
    AdjacentDedup, SortedItemsError,
    chunk::Sequential,
    dedup::{Deduplicated, NoDedup},
    merge::MergeConfig,
    sorter::{ByteLimit, Keyed, Sorter, VisitSortedItems},
};
use spillover_bio::{
    Builder, ReadPair, SeqRecord, SeqRecordParts,
    codec::{KeyedDryIceCodec, PairCodec},
    key::PackedSequenceKey,
    radix::RadixThenRefine,
    sort::{PairSequenceOrder, RecordDedup, SequenceOrder},
};

use crate::{
    error::{InternalError, IoError, Result, RunError},
    plan::{ActiveUnit, ActiveUnitSink, PrepareExecutionStep, ReadSetTransform},
    record::{InputSource, RecordPair, RecordView},
};

type KeyCodec = KeyedDryIceCodec<PackedSequenceKey<38>>;
type SingleSorter = Sorter<
    SeqRecord,
    SequenceOrder<38>,
    KeyCodec,
    (),
    NoDedup,
    RadixThenRefine<38>,
    Keyed,
    ByteLimit,
>;
type PairSorter = Sorter<
    ReadPair<SeqRecord>,
    PairSequenceOrder<38>,
    PairCodec<KeyCodec>,
    (),
    NoDedup,
    Sequential,
    Keyed,
    ByteLimit,
>;

/// Reusable definition of one homogeneous sort and optional deduplication stage.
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
    Ena(String),
    LocalSingle(PathBuf),
    LocalInterleavedPaired(PathBuf),
    LocalPaired(PathBuf, PathBuf),
}

impl OwnedSource {
    fn capture(source: InputSource<'_>) -> Self {
        match source {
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
                    .sort_by_illumina_pairs()
                    .measured_budget(self.memory_budget)
                    .merge_config(merge)
                    .build(),
            )
        } else {
            SortStorage::Single(
                Builder::new()
                    .sort_by_illumina()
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

fn owned(record: RecordView<'_>) -> SeqRecord {
    SeqRecord::new(record.header(), record.sequence(), record.quality())
}

fn view<'a>(record: &'a impl SeqRecordParts, source: Option<&'a OwnedSource>) -> RecordView<'a> {
    let record = RecordView::new(record.name(), record.sequence(), record.quality());
    match source {
        Some(source) => record.with_source(source.view()),
        None => record,
    }
}

fn map_visit<E: Error + Send + Sync + 'static>(error: SortedItemsError<E, RunError>) -> RunError {
    match error {
        SortedItemsError::Source(source) => sort_error("drain", source),
        SortedItemsError::Sink(error) => error,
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
        match unit {
            ActiveUnit::Single(record) => {
                if !matches!(self.storage, SortStorage::Single(_)) {
                    return Err(invariant(
                        "sort received a single record in a paired stream",
                    ));
                }
                self.check_source(record.source())?;
                let SortStorage::Single(sorter) = &mut self.storage else {
                    unreachable!()
                };
                sorter
                    .push(owned(record))
                    .map_err(|error| sort_error("ingest", error))
            }
            ActiveUnit::Pair(pair) => {
                if !matches!(self.storage, SortStorage::Pair(_)) {
                    return Err(invariant("sort received a pair in a single stream"));
                }
                self.check_source(pair.left().source())?;
                self.check_source(pair.right().source())?;
                let SortStorage::Pair(sorter) = &mut self.storage else {
                    unreachable!()
                };
                sorter
                    .push(ReadPair::from_mates(
                        owned(pair.left()),
                        owned(pair.right()),
                    ))
                    .map_err(|error| sort_error("ingest", error))
            }
        }
    }

    fn finish(self: Box<Self>, downstream: &mut dyn ActiveUnitSink) -> Result<()> {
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
                Deduplicated::new(output, algorithm)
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
                    AdjacentDedup::new(|a: &ReadPair<SeqRecord>, b: &ReadPair<SeqRecord>| {
                        a.r1().sequence() == b.r1().sequence()
                            && a.r2().sequence() == b.r2().sequence()
                    })
                });
                Deduplicated::new(output, algorithm)
                    .visit_items(|pair| {
                        let left = view(pair.r1(), source);
                        let right = view(pair.r2(), source);
                        downstream.emit_unit(ActiveUnit::Pair(RecordPair::from_preserved_mates(
                            left, right,
                        )))
                    })
                    .map_err(map_visit)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::{path::Path, process::ExitCode};

    use super::SortConfig;
    use crate::{
        error::{InternalError, Result, RunError},
        plan::{ActiveUnit, ActiveUnitSink, PrepareExecutionStep},
        record::{InputSource, RecordPair, RecordView},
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
        worker.finish(&mut output).expect("finish");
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
        worker.finish(&mut output).expect("finish");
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
        worker.finish(&mut output).expect("finish");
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
        worker.finish(&mut output).expect("empty");
        assert!(output.units.is_empty());
        let mut worker = config(false, false).prepare().expect("prepare");
        worker
            .ingest(
                ActiveUnit::Single(RecordView::new(b"x", b"A", b"I")),
                &mut output,
            )
            .expect("ingest");
        output.fail = true;
        let error = worker.finish(&mut output).expect_err("sink error");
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
        worker.finish(&mut output).expect("finish");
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
            .or_else(|| worker.finish(&mut output).err())
            .expect("spill must fail");
        assert_eq!(error.exit_code(), ExitCode::from(74));
    }
}
