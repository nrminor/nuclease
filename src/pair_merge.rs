//! Paired-read merging backed by `libpairassembly`.

use std::str;

use libpairassembly::{Assembler, CorrectionParams, OverlapParams, PairInput, SeqRecordView};

use crate::{
    error::{self, InternalError, Result},
    plan::{
        BuildPlan, PairTransform, PairTransformResult, PairTransformStep, PrepareExecutionStep,
        TransformArena,
    },
    record::{RecordPair, RecordView},
};

/// Pair-aware transform that attempts to merge paired-end reads.
pub(crate) struct MergePairs {
    config: MergePairsConfig,
}

struct MergePairsWorker {
    assembler: Assembler,
}

/// User-facing paired-read merge tuning carried from the CLI into the assembler.
#[derive(Clone, Copy, Debug)]
pub(crate) struct MergePairsConfig {
    pub(crate) min_overlap: usize,
    pub(crate) max_mismatch_rate: f32,
    pub(crate) min_correction_delta_q: u8,
}

impl Default for MergePairsConfig {
    fn default() -> Self {
        let overlap = OverlapParams::default();
        let correction = CorrectionParams::default();
        Self {
            min_overlap: overlap.min_overlap(),
            max_mismatch_rate: overlap.diff_percent_max(),
            min_correction_delta_q: correction.min_base_correction_delta_q,
        }
    }
}

struct AssemblyRecordView<'a> {
    id: &'a str,
    sequence: &'a str,
    quality: &'a str,
}

impl MergePairs {
    /// Construct a merge transform with the provided merge settings.
    pub(crate) const fn new(config: MergePairsConfig) -> Self {
        Self { config }
    }
}

impl MergePairsWorker {
    fn new(config: MergePairsConfig) -> Result<Self> {
        let overlap_params = OverlapParams::default()
            .with_min_overlap(config.min_overlap)
            .with_diff_percent_max(config.max_mismatch_rate);
        let correction_params = CorrectionParams::default()
            .with_min_base_correction_delta_q(config.min_correction_delta_q);
        let assembler = Assembler::builder()
            .with_overlap_params(overlap_params)
            .with_correction_params(correction_params)
            .build()
            .map_err(|source| InternalError::PairAssembly { source })?;
        Ok(Self { assembler })
    }
}

impl PairTransform for MergePairsWorker {
    fn code(&self) -> &'static str {
        "merge_pairs"
    }

    fn apply_pair<'a>(
        &mut self,
        pair: RecordPair<'a>,
        arena: &'a TransformArena,
    ) -> Result<PairTransformResult<'a>> {
        let input = PairInput::new(
            AssemblyRecordView::try_from_record(pair.left())?,
            AssemblyRecordView::try_from_record(pair.right())?,
        );

        let Some(merged) = self
            .assembler
            .process_pair(&input)
            .map_err(|source| InternalError::PairAssembly { source })?
        else {
            return Ok(PairTransformResult::Pair {
                pair,
                applied: false,
            });
        };

        let record = RecordView::new(
            arena.alloc_slice_copy(merged.id().as_bytes()),
            arena.alloc_slice_copy(merged.sequence_bytes()),
            arena.alloc_slice_copy(merged.quality_bytes()),
        )
        .inherit_source(pair.left());

        Ok(PairTransformResult::Single {
            record,
            applied: true,
        })
    }
}

impl PrepareExecutionStep for MergePairs {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> Result<Box<dyn crate::plan::ExecutionStep>> {
        Ok(Box::new(PairTransformStep(MergePairsWorker::new(
            self.config,
        )?)))
    }
}

/// Fluent extension trait adding the `.merge_pairs(...)` transform combinator to plans.
pub(crate) trait MergePairsTransform: BuildPlan {
    /// Attempt to merge paired reads before downstream per-record filtering.
    fn merge_pairs(self, config: MergePairsConfig) -> Self {
        self.step(MergePairs::new(config))
    }
}

impl<T> MergePairsTransform for T where T: BuildPlan {}

impl<'a> AssemblyRecordView<'a> {
    fn try_from_record(record: RecordView<'a>) -> Result<Self> {
        Ok(Self {
            id: str::from_utf8(record.pair_key()).map_err(|source| {
                error::constructors::invalid_utf8_error(record, "read identifier", source)
            })?,
            sequence: str::from_utf8(record.sequence()).map_err(|source| {
                error::constructors::invalid_utf8_error(record, "read sequence", source)
            })?,
            quality: str::from_utf8(record.quality()).map_err(|source| {
                error::constructors::invalid_utf8_error(record, "read quality", source)
            })?,
        })
    }
}

impl SeqRecordView for AssemblyRecordView<'_> {
    fn id(&self) -> &str {
        self.id
    }

    fn seq(&self) -> &str {
        self.sequence
    }

    fn qual(&self) -> &str {
        self.quality
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        error::{IndeterminateInputError, MalformedInputError, RunError},
        observer::RunObserver,
        plan::{ActiveUnit, EmittedUnit, Execute, ExecutionOutcome, Plan},
        record::InputSource,
    };

    use super::*;

    fn pair() -> RecordPair<'static> {
        let left = RecordView::new(
            b"read-1/1\tcomment/2",
            b"ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC",
            b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        );
        let right = RecordView::new(
            b"read-1/2 comment/1",
            b"GATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT",
            b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        );
        RecordPair::try_new(left.into(), right.into()).expect("fixture pair should be valid")
    }

    #[test]
    fn merge_pairs_returns_single_merged_record() {
        let definition = Plan::new().merge_pairs(MergePairsConfig::default());
        let mut merge = definition
            .build()
            .expect("default libpairassembly configuration should build");
        let mut observer = RunObserver::new("test".to_owned());
        merge
            .bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut seen = false;
        merge
            .execute(
                ActiveUnit::Pair(pair()),
                &mut observer,
                &mut |result: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                    seen = true;
                    let EmittedUnit::Single(record) = result.emitted_unit() else {
                        panic!("overlapping paired-end fixture should merge into one record");
                    };
                    assert_eq!(record.header(), b"read-1");
                    assert_eq!(record.sequence().len(), record.quality().len());
                    Ok(())
                },
            )
            .expect("fixture pair should be valid libpairassembly input");
        assert!(seen);
    }

    #[test]
    fn invalid_utf8_classification_respects_record_origin() {
        let local = RecordView::new(&[0xff], b"ACGT", b"IIII");
        let Err(local_error) = AssemblyRecordView::try_from_record(local) else {
            panic!("invalid local identifier should fail UTF-8 conversion");
        };
        assert!(matches!(
            local_error,
            RunError::MalformedInput(error)
                if matches!(*error, MalformedInputError::InvalidUtf8 { .. })
        ));

        let ena = RecordView::new(&[0xff], b"ACGT", b"IIII").with_source(InputSource::Ena {
            accession: "SRR35939766",
        });
        let Err(ena_error) = AssemblyRecordView::try_from_record(ena) else {
            panic!("invalid ENA identifier should fail UTF-8 conversion");
        };
        assert!(matches!(
            ena_error,
            RunError::IndeterminateInput(IndeterminateInputError::InvalidUtf8 { .. })
        ));
    }
}
