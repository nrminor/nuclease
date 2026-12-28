//! Build the arena sorters and borrow records for synchronous insertion.

use rayon::slice::ParallelSliceMut;
use spillover::{
    chunk::{ChunkSorter, EstimateSortMemory, Sequential, SortMemory},
    compare::Compare,
    dedup::NoDedup,
    merge::MergeConfig,
};
use spillover_bio::{
    Builder, DryIceCodec, ReadPair, SeqRecordView,
    codec::{Compression, OrphanPairCodec},
    radix::RadixThenRefine,
    sort::{
        ILLUMINA_ORPHAN_PAIR_ORDER, KeyedArenaSorter, OrphanPairSequenceOrder, SequenceOrder,
        StoredPrefix, ThenName, ThenQuality,
    },
};

use super::{SortConfig, SpillCompression, invariant, sort_error};
use crate::{error::Result, plan::RunPool, record::RecordView};

type SingleSorter =
    KeyedArenaSorter<ThenQuality<SequenceOrder<38>>, DryIceCodec, NoDedup, RadixThenRefine<38>>;
type PairOrder = ThenName<ThenQuality<StoredPrefix<OrphanPairSequenceOrder<38>, 8>>>;
type PairSorter = KeyedArenaSorter<PairOrder, OrphanPairCodec<DryIceCodec>, NoDedup, PairChunks>;

pub(super) struct PairChunks(Option<RunPool>);

impl<T: Send, C: Compare<T> + Sync + ?Sized> ChunkSorter<T, C> for PairChunks {
    fn sort(&self, chunk: &mut [T], cmp: &C) {
        match self.0.as_ref().and_then(|slot| slot.get()) {
            Some(pool) => pool.install(|| chunk.par_sort_unstable_by(|a, b| cmp.compare(a, b))),
            None => Sequential.sort(chunk, cmp),
        }
    }
}

impl<T> EstimateSortMemory<T> for PairChunks {
    fn sort_memory(&self, _: usize, (): &()) -> SortMemory {
        // Both unstable sorts permute the existing keyed entries in place.
        SortMemory::NONE
    }
}

// A fixed record count can exceed DryIce's block limit when long reads
// accumulate during a merge. Flush by logical bytes, between whole records.
const BLOCK_TARGET_BYTES: usize = 1024 * 1024;

impl SpillCompression {
    fn codec(self) -> DryIceCodec {
        let compression = match self {
            Self::Zstd => Compression::Zstd,
            Self::Lz4 => Compression::Lz4,
            Self::Snappy => Compression::Snappy,
            Self::None => Compression::None,
        };
        DryIceCodec::new()
            .with_block_bytes(BLOCK_TARGET_BYTES)
            .compression(compression)
    }
}

pub(super) enum Storage {
    Single(SingleSorter),
    Pair(PairSorter),
}

impl Storage {
    pub(super) fn new(config: &SortConfig) -> Self {
        let resources = &config.resources;
        let mut merge = MergeConfig::default();
        merge.temp_dir.clone_from(&resources.temp_dir);
        let codec = resources.compression.codec();
        let builder = Builder::new()
            .measured_budget(resources.memory_budget)
            .merge_config(merge);

        // Preserve the original tie-breaks: dedup keeps the first sorted unit.
        if config.paired {
            let order: PairOrder = ILLUMINA_ORPHAN_PAIR_ORDER
                .stored_prefix()
                .then_by_quality()
                .then_by_name();
            Self::Pair(
                builder
                    .sort_by(order)
                    .codec(codec.orphan_pairs())
                    .chunk_sort(PairChunks(config.pool.clone()))
                    .build(),
            )
        } else {
            Self::Single(builder.sort_by_illumina_and_quality().codec(codec).build())
        }
    }

    pub(super) fn push(
        &mut self,
        first: RecordView<'_>,
        second: Option<RecordView<'_>>,
    ) -> Result<()> {
        match self {
            Self::Single(sorter) => sorter
                .push(&borrowed(first))
                .map_err(|error| sort_error("ingest", error)),
            Self::Pair(sorter) => {
                let stored =
                    ReadPair::from_optional_mates(Some(borrowed(first)), second.map(borrowed))
                        .ok_or_else(|| invariant("nonempty execution unit became empty"))?;
                sorter
                    .push(&stored)
                    .map_err(|error| sort_error("ingest", error))
            }
        }
    }
}

fn borrowed(record: RecordView<'_>) -> SeqRecordView<'_> {
    SeqRecordView::new(record.header(), record.sequence(), record.quality())
}

#[cfg(test)]
mod tests {
    use std::{cmp::Ordering, thread};

    use rayon::ThreadPoolBuilder;

    use super::*;

    struct CheckThread<'a>(&'a RunPool, thread::ThreadId);

    impl Compare<u32> for CheckThread<'_> {
        fn compare(&self, left: &u32, right: &u32) -> Ordering {
            match self.0.get() {
                Some(pool) => assert!(pool.current_thread_index().is_some()),
                None => assert_eq!(thread::current().id(), self.1),
            }
            left.cmp(right)
        }
    }

    #[test]
    fn paired_chunks_compare_on_the_caller_or_the_published_pool_only() {
        let slot = RunPool::default();
        let chunks = PairChunks(Some(slot.clone()));
        let order = CheckThread(&slot, thread::current().id());
        let mut items = [3, 1, 2];
        chunks.sort(&mut items, &order);
        assert_eq!(items, [1, 2, 3]);

        let pool = ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .expect("pool");
        slot.set(pool.into()).expect("fresh run");
        items.reverse();
        chunks.sort(&mut items, &order);
        assert_eq!(items, [1, 2, 3]);
    }
}
