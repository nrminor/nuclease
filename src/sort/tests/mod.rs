mod cancellation;
mod ordering;
mod spilling;

use std::{path::Path, process::ExitCode};

use spillover::{AdjacentDedup, SortedItemsError, dedup::Deduplicated, sorter::VisitSortedItems};

use super::{
    SortConfig, SortResources,
    drain::{CheckedItems, map_visit},
    invariant,
};
use crate::{
    control::RunControl,
    error::{InternalError, Result, RunError},
    filter::MinLengthFilter,
    observer::RunObserver,
    plan::{
        ActiveUnit, ActiveUnitSink, BuildPlan, Execute, OrphanPolicy, Plan, PrepareExecutionStep,
    },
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
        pool: None,
        paired,
        dedup,
        resources: SortResources::new(140_000, None),
    }
}

fn spill_dedup(paired: bool, dir: &Path, memory_budget: usize) -> SortConfig {
    SortConfig {
        pool: None,
        paired,
        dedup: true,
        resources: SortResources::new(memory_budget, Some(dir.to_owned())),
    }
}
