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

use catalog::AdapterCatalog;
pub use catalog::AdapterPreset;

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
            let Some(candidate) = self.best_match_for_adapter(read, entry.sequence.as_bytes())
            else {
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
    fn best_match_for_adapter(&self, read: &[u8], adapter: &[u8]) -> Option<AdapterMatch> {
        let max_overlap = read.len().min(adapter.len());

        // Length ranks ahead of mismatch count, so the first valid overlap wins.
        for overlap in (self.min_overlap..=max_overlap).rev() {
            let read_suffix = &read[read.len() - overlap..];
            let adapter_prefix = &adapter[..overlap];
            let max_mismatches = self.max_mismatches(overlap);

            let Some(mismatches) =
                Self::mismatch_count_bounded(read_suffix, adapter_prefix, max_mismatches)
            else {
                continue;
            };

            return Some(AdapterMatch {
                trim_end: read.len() - overlap,
                overlap,
                mismatches,
            });
        }

        None
    }

    /// Convert the configured mismatch ratio into an absolute mismatch budget for one overlap.
    fn max_mismatches(&self, overlap: usize) -> usize {
        overlap.saturating_mul(self.max_mismatch_numerator) / self.max_mismatch_denominator
    }

    /// Count mismatches, stopping as soon as the overlap exceeds its budget.
    fn mismatch_count_bounded(left: &[u8], right: &[u8], max_mismatches: usize) -> Option<usize> {
        debug_assert_eq!(left.len(), right.len());
        let (left_chunks, left_tail) = left.as_chunks::<SIMD_LANES>();
        let (right_chunks, right_tail) = right.as_chunks::<SIMD_LANES>();
        let mut mismatches = 0;

        for (&lhs, &rhs) in left_chunks.iter().zip(right_chunks) {
            // Turn each mismatch mask into a one so the sum fits in a byte.
            let unequal = u8x16::from(lhs).simd_ne(u8x16::from(rhs)) & u8x16::splat(1);
            mismatches += usize::from(unequal.to_array().into_iter().sum::<u8>());
            if mismatches > max_mismatches {
                return None;
            }
        }

        for (&lhs, &rhs) in left_tail.iter().zip(right_tail) {
            mismatches += usize::from(lhs != rhs);
            if mismatches > max_mismatches {
                return None;
            }
        }

        Some(mismatches)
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
    use super::{AdapterMatch, AdapterMatcher, AdapterTrim, catalogs};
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
    fn mismatch_budget_spans_vectors_and_tail() {
        let left = [b'A'; 49];
        let mut right = left;
        for index in [0, 15, 16, 31, 32, 48] {
            right[index] = b'C';
        }

        for len in 0..=left.len() {
            let expected = bytecount::count(&right[..len], b'C');
            for budget in 0..=expected + 1 {
                assert_eq!(
                    AdapterMatcher::mismatch_count_bounded(&left[..len], &right[..len], budget),
                    (expected <= budget).then_some(expected),
                    "length {len}, budget {budget}"
                );
            }
        }
    }

    #[test]
    fn longer_overlap_beats_a_shorter_exact_match() {
        let trim = AdapterTrim::new(&catalogs::illumina::ILLUMINA_TRUSEQ);
        let mut read = [b'A'; 17];
        read[0] = b'C';
        assert_eq!(
            trim.default_matcher()
                .best_match_for_adapter(&read, &[b'A'; 17]),
            Some(AdapterMatch {
                trim_end: 0,
                overlap: 17,
                mismatches: 1,
            })
        );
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
