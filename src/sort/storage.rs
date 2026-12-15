//! Build the arena sorters and borrow records for synchronous insertion.

use spillover::{dedup::NoDedup, merge::MergeConfig};
use spillover_bio::{
    Builder, DryIceCodec, ReadPair, SeqRecordView,
    codec::{Compression, OrphanPairCodec},
    radix::RadixThenRefine,
    sort::{
        ILLUMINA_ORPHAN_PAIR_ORDER, KeyedArenaSorter, OrphanPairSequenceOrder, SequenceOrder,
        ThenName, ThenQuality,
    },
};

use super::{SortConfig, SpillCompression, invariant, sort_error};
use crate::{error::Result, record::RecordView};

type SingleSorter =
    KeyedArenaSorter<ThenQuality<SequenceOrder<38>>, DryIceCodec, NoDedup, RadixThenRefine<38>>;
type PairOrder = ThenName<ThenQuality<OrphanPairSequenceOrder<38>>>;
type PairSorter = KeyedArenaSorter<PairOrder, OrphanPairCodec<DryIceCodec>>;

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
            let order = ILLUMINA_ORPHAN_PAIR_ORDER.then_by_quality().then_by_name();
            Self::Pair(builder.sort_by(order).codec(codec.orphan_pairs()).build())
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
