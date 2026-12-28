//! Spill-backed whole-read-set sorting and exact sequence deduplication.

mod drain;
mod provenance;
mod storage;
#[cfg(test)]
mod tests;

use std::{error::Error, path::PathBuf};

use self::{provenance::Provenance, storage::Storage};
use crate::{
    control::RunControl,
    error::{InternalError, IoError, Result, RunError},
    plan::{ActiveUnit, ActiveUnitSink, PrepareExecutionStep, ReadSetTransform, RunPool},
};

/// Compression for temporary runs, independent of the final output.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, clap::ValueEnum)]
pub(crate) enum SpillCompression {
    #[default]
    Zstd,
    Lz4,
    Snappy,
    None,
}

/// Storage policy supplied by the CLI or server, not by the processing plan.
#[derive(Clone)]
pub(crate) struct SortResources {
    pub(crate) memory_budget: usize,
    pub(crate) temp_dir: Option<PathBuf>,
    pub(crate) compression: SpillCompression,
}

impl SortResources {
    pub(crate) fn new(memory_budget: usize, temp_dir: Option<PathBuf>) -> Self {
        Self {
            memory_budget,
            temp_dir,
            compression: SpillCompression::default(),
        }
    }
}

/// Reusable sorting and optional deduplication stage for singles or paired-stream units.
///
/// Every admitted record must have the same provenance, including both mates;
/// a stream with no provenance is also supported.
pub(crate) struct SortConfig {
    pub(crate) pool: Option<RunPool>,
    pub(crate) paired: bool,
    pub(crate) dedup: bool,
    pub(crate) resources: SortResources,
}

struct SortWorker {
    storage: Storage,
    provenance: Provenance,
    dedup: bool,
}

impl PrepareExecutionStep<dyn ReadSetTransform> for SortConfig {
    fn prepare(&self) -> Result<Box<dyn ReadSetTransform>> {
        Ok(Box::new(SortWorker {
            storage: Storage::new(self),
            provenance: Provenance::Unseen,
            dedup: self.dedup,
        }))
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
        if second.is_some() && matches!(self.storage, Storage::Single(_)) {
            return Err(invariant("sort received a pair in a single stream"));
        }
        self.provenance.check(first.source())?;
        if let Some(second) = second {
            self.provenance.check(second.source())?;
        }

        self.storage.push(first, second)
    }

    fn finish(
        self: Box<Self>,
        downstream: &mut dyn ActiveUnitSink,
        control: &RunControl,
    ) -> Result<()> {
        drain::run(*self, downstream, control)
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
