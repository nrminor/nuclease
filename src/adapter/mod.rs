//! Adapter trimming transforms and curated adapter catalogs.

use wide::u8x16;

use crate::{
    plan::{
        BuildPlan, PrepareExecutionStep, ReadTransform, TransformArena, TransformResult,
        TransformStep,
    },
    record::RecordView,
};

pub(crate) mod catalog;
mod catalogs;

pub use catalog::AdapterPreset;
use catalog::{AdapterCatalog, AdapterEntry};

/// SIMD chunk width used by the bytewise adapter mismatch counter.
const SIMD_LANES: usize = 16;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct AdapterMatch {
    trim_end: usize,
    overlap: usize,
    mismatches: usize,
}

impl AdapterMatch {
    fn is_better_than(&self, other: &Self) -> bool {
        self.overlap > other.overlap
            || (self.overlap == other.overlap && self.mismatches < other.mismatches)
    }
}

struct AdapterMatcher<'a> {
    catalog: &'a AdapterCatalog,
    min_overlap: usize,
    max_mismatch_numerator: usize,
    max_mismatch_denominator: usize,
}

impl AdapterMatcher<'_> {
    /// Return the exclusive trim end chosen by the best valid adapter overlap, if any.
    fn find_trim_end(&self, read: &[u8]) -> Option<usize> {
        self.best_match(read).map(|candidate| candidate.trim_end)
    }

    /// Return the best valid adapter overlap across all adapters in this matcher.
    fn best_match(&self, read: &[u8]) -> Option<AdapterMatch> {
        let mut best: Option<AdapterMatch> = None;

        for entry in self.catalog.current_suffix_trim_entries() {
            let Some(candidate) = self.best_match_for_adapter(read, entry) else {
                continue;
            };

            if best
                .as_ref()
                .is_none_or(|current| candidate.is_better_than(current))
            {
                best = Some(candidate);
            }
        }

        best
    }

    /// Return the best valid overlap between one read and one adapter sequence.
    fn best_match_for_adapter(&self, read: &[u8], entry: &AdapterEntry) -> Option<AdapterMatch> {
        let adapter = entry.sequence.as_bytes();
        let max_overlap = read.len().min(adapter.len());
        let mut best: Option<AdapterMatch> = None;

        for overlap in self.min_overlap..=max_overlap {
            let read_suffix = &read[read.len() - overlap..];
            let adapter_prefix = &adapter[..overlap];
            let max_mismatches = self.max_mismatches(overlap);

            let Some(mismatches) =
                Self::mismatch_count_bounded(read_suffix, adapter_prefix, max_mismatches)
            else {
                continue;
            };

            let candidate = AdapterMatch {
                trim_end: read.len() - overlap,
                overlap,
                mismatches,
            };

            if best
                .as_ref()
                .is_none_or(|current| candidate.is_better_than(current))
            {
                best = Some(candidate);
            }
        }

        best
    }

    /// Convert the configured mismatch ratio into an absolute mismatch budget for one overlap.
    fn max_mismatches(&self, overlap: usize) -> usize {
        overlap.saturating_mul(self.max_mismatch_numerator) / self.max_mismatch_denominator
    }

    /// Count mismatches up to a fixed budget, dispatching to SIMD when the overlap is wide enough.
    fn mismatch_count_bounded(left: &[u8], right: &[u8], max_mismatches: usize) -> Option<usize> {
        debug_assert_eq!(left.len(), right.len());

        if left.len() >= 16 {
            Self::mismatch_count_bounded_simd(left, right, max_mismatches)
        } else {
            Self::mismatch_count_bounded_scalar(left, right, max_mismatches)
        }
    }

    /// Scalar mismatch counter used for short overlaps and as the SIMD tail fallback.
    fn mismatch_count_bounded_scalar(
        left: &[u8],
        right: &[u8],
        max_mismatches: usize,
    ) -> Option<usize> {
        let mut mismatches = 0_usize;

        for (&lhs, &rhs) in left.iter().zip(right) {
            if lhs != rhs {
                mismatches += 1;
                if mismatches > max_mismatches {
                    return None;
                }
            }
        }

        Some(mismatches)
    }

    /// SIMD-accelerated mismatch counter used for adapter overlap scoring.
    fn mismatch_count_bounded_simd(
        left: &[u8],
        right: &[u8],
        max_mismatches: usize,
    ) -> Option<usize> {
        let mut mismatches = 0_usize;
        let chunks = left.len() / SIMD_LANES;
        let tail_start = chunks * SIMD_LANES;

        for chunk_idx in 0..chunks {
            let start = chunk_idx * SIMD_LANES;
            let lhs = u8x16::from([
                left[start],
                left[start + 1],
                left[start + 2],
                left[start + 3],
                left[start + 4],
                left[start + 5],
                left[start + 6],
                left[start + 7],
                left[start + 8],
                left[start + 9],
                left[start + 10],
                left[start + 11],
                left[start + 12],
                left[start + 13],
                left[start + 14],
                left[start + 15],
            ]);
            let rhs = u8x16::from([
                right[start],
                right[start + 1],
                right[start + 2],
                right[start + 3],
                right[start + 4],
                right[start + 5],
                right[start + 6],
                right[start + 7],
                right[start + 8],
                right[start + 9],
                right[start + 10],
                right[start + 11],
                right[start + 12],
                right[start + 13],
                right[start + 14],
                right[start + 15],
            ]);

            let eq = lhs.simd_eq(rhs).to_array();
            let equal_count = eq.into_iter().filter(|lane| *lane == u8::MAX).count();
            mismatches += SIMD_LANES - equal_count;

            if mismatches > max_mismatches {
                return None;
            }
        }

        let tail_mismatches = Self::mismatch_count_bounded_scalar(
            &left[tail_start..],
            &right[tail_start..],
            max_mismatches.saturating_sub(mismatches),
        )?;

        Some(mismatches + tail_mismatches)
    }
}

/// Read transform that trims known adapter sequence from the end of a read.
pub(crate) struct AdapterTrim {
    catalog: &'static AdapterCatalog,
}

impl AdapterTrim {
    /// Construct a new adapter trimmer backed by the provided curated catalog.
    pub(crate) const fn new(catalog: &'static AdapterCatalog) -> Self {
        Self { catalog }
    }

    fn default_matcher(&self) -> AdapterMatcher<'_> {
        AdapterMatcher {
            catalog: self.catalog,
            min_overlap: 8,
            max_mismatch_numerator: 1,
            max_mismatch_denominator: 8,
        }
    }
}

impl ReadTransform for AdapterTrim {
    fn code(&self) -> &'static str {
        "trim_adapters"
    }

    fn apply<'a>(
        &self,
        record: RecordView<'a>,
        _arena: &'a TransformArena,
    ) -> crate::error::Result<TransformResult<'a>> {
        record.validate_lengths()?;

        let matcher = self.default_matcher();
        let Some(trim_end) = matcher.find_trim_end(record.sequence()) else {
            return Ok(TransformResult {
                record,
                applied: false,
            });
        };

        Ok(TransformResult {
            record: record.with_sequence_and_quality(
                &record.sequence()[..trim_end],
                &record.quality()[..trim_end],
            )?,
            applied: true,
        })
    }
}

impl PrepareExecutionStep for AdapterTrim {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn crate::plan::ExecutionStep>> {
        Ok(Box::new(TransformStep(Self::new(self.catalog))))
    }
}

/// Fluent extension trait adding the `.trim_adapters(...)` transform combinator to plans.
pub(crate) trait TrimAdaptersTransform: BuildPlan {
    /// Trim adapter overlap using the matching strategy associated with the selected catalog.
    fn trim_adapters(self, catalog: &'static AdapterCatalog) -> Self {
        self.step(AdapterTrim::new(catalog))
    }
}

impl<T> TrimAdaptersTransform for T where T: BuildPlan {}

#[cfg(test)]
mod tests {
    use super::{AdapterMatcher, AdapterTrim, catalogs};
    use crate::{
        error::{InternalError, RunError},
        plan::{ReadTransform, TransformArena},
        record::RecordView,
    };

    #[test]
    fn adapter_trim_reports_mismatched_lengths() {
        let trim = AdapterTrim::new(&catalogs::illumina::ILLUMINA_TRUSEQ);
        let arena = TransformArena::new();
        let malformed = RecordView::new(b"read1", b"ACGT", b"III");
        assert!(matches!(
            trim.apply(malformed, &arena),
            Err(RunError::Internal(InternalError::ReplacementLength {
                sequence_len: 4,
                quality_len: 3,
                ..
            }))
        ));
    }

    #[test]
    fn overlap_match_prefers_longest_valid_candidate() {
        let matcher = AdapterMatcher {
            catalog: &catalogs::illumina::ILLUMINA_TRUSEQ,
            min_overlap: 4,
            max_mismatch_numerator: 1,
            max_mismatch_denominator: 8,
        };
        let candidate = matcher
            .best_match(b"TTTTAGATCGGA")
            .expect("overlap match should be found");

        assert_eq!(candidate.overlap, 8);
        assert_eq!(candidate.trim_end, 4);
    }

    #[test]
    fn overlap_match_rejects_short_overlap() {
        let matcher = AdapterMatcher {
            catalog: &catalogs::illumina::ILLUMINA_TRUSEQ,
            min_overlap: 8,
            max_mismatch_numerator: 1,
            max_mismatch_denominator: 8,
        };
        assert!(matcher.best_match(b"TTTTAGAT").is_none());
    }

    #[test]
    fn overlap_match_accepts_bounded_mismatches() {
        let matcher = AdapterMatcher {
            catalog: &catalogs::illumina::ILLUMINA_TRUSEQ,
            min_overlap: 8,
            max_mismatch_numerator: 1,
            max_mismatch_denominator: 4,
        };
        let candidate = matcher
            .best_match(b"TTTTAGATCGTA")
            .expect("bounded mismatch overlap should be found");

        assert_eq!(candidate.trim_end, 4);
        assert_eq!(candidate.mismatches, 1);
    }

    #[test]
    fn illumina_catalog_exposes_matcher() {
        let trim_end = AdapterMatcher {
            catalog: &catalogs::illumina::ILLUMINA_TRUSEQ,
            min_overlap: 8,
            max_mismatch_numerator: 1,
            max_mismatch_denominator: 8,
        }
        .find_trim_end(b"ACGTAGATCGGAAG");
        assert_eq!(trim_end, Some(4));
    }
}
