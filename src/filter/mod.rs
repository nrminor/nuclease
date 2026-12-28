//! Core read filtering operations and their fluent plan extensions.

pub(crate) mod minimizer;

use bytecount::count;
use std::f64::consts::LN_2;

use crate::{
    plan::{BuildPlan, FilterStep, PrepareExecutionStep, ReadFilter, RejectionReason},
    record::RecordView,
};

/// Rejection reason emitted when a record contains too many ambiguous `N` bases.
#[derive(Debug)]
pub(crate) struct TooManyNs {}

impl RejectionReason for TooManyNs {
    fn code(&self) -> &'static str {
        "too_many_ns"
    }
}

/// Zero-copy filter that rejects records containing more than `max_ns` ambiguous bases.
pub(crate) struct MaxNs {
    max_ns: usize,
}

impl MaxNs {
    pub(crate) const fn new(max_ns: usize) -> Self {
        Self { max_ns }
    }
}

impl ReadFilter for MaxNs {
    fn code(&self) -> &'static str {
        "max_ns"
    }

    type Reason = TooManyNs;

    fn evaluate(&mut self, record: &RecordView<'_>) -> Result<(), Self::Reason> {
        let observed = count(record.sequence(), b'N');
        if observed > self.max_ns {
            Err(TooManyNs {})
        } else {
            Ok(())
        }
    }
}

impl PrepareExecutionStep for MaxNs {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn crate::plan::ExecutionStep>> {
        Ok(Box::new(FilterStep(Self::new(self.max_ns))))
    }
}

/// Fluent extension trait adding the `.max_ns(...)` filter combinator to plans.
pub(crate) trait MaxNsFilter: BuildPlan {
    fn max_ns(self, max_ns: usize) -> Self {
        self.step(MaxNs::new(max_ns))
    }
}

impl<T> MaxNsFilter for T where T: BuildPlan {}

/// Rejection reason emitted when a record is shorter than the configured minimum length.
#[derive(Debug)]
pub(crate) struct TooShort {}

impl RejectionReason for TooShort {
    fn code(&self) -> &'static str {
        "too_short"
    }
}

/// Zero-copy filter that rejects records shorter than `min_length`.
pub(crate) struct MinLength {
    min_length: usize,
}

impl MinLength {
    pub(crate) const fn new(min_length: usize) -> Self {
        Self { min_length }
    }
}

impl ReadFilter for MinLength {
    fn code(&self) -> &'static str {
        "min_length"
    }

    type Reason = TooShort;

    fn evaluate(&mut self, record: &RecordView<'_>) -> Result<(), Self::Reason> {
        let observed = record.sequence().len();
        if observed < self.min_length {
            Err(TooShort {})
        } else {
            Ok(())
        }
    }
}

impl PrepareExecutionStep for MinLength {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn crate::plan::ExecutionStep>> {
        Ok(Box::new(FilterStep(Self::new(self.min_length))))
    }
}

/// Fluent extension trait adding the `.min_length(...)` filter combinator to plans.
pub(crate) trait MinLengthFilter: BuildPlan {
    fn min_length(self, min_length: usize) -> Self {
        self.step(MinLength::new(min_length))
    }
}

impl<T> MinLengthFilter for T where T: BuildPlan {}

/// Rejection reason emitted when a record's mean quality falls below the threshold.
#[derive(Debug)]
pub(crate) struct LowMeanQuality {}

impl RejectionReason for LowMeanQuality {
    fn code(&self) -> &'static str {
        "low_mean_quality"
    }
}

/// Zero-copy filter that rejects records whose mean Phred quality is too low.
pub(crate) struct MinMeanQuality {
    min_mean_q: f64,
}

impl MinMeanQuality {
    pub(crate) const fn new(min_mean_q: f64) -> Self {
        Self { min_mean_q }
    }
}

/// Sum Phred+33 scores without converting each byte to floating point.
#[allow(
    clippy::cast_precision_loss,
    reason = "the length guard bounds the integer sum by 2^53"
)]
fn phred_sum(quality: &[u8]) -> f64 {
    // Preserve the original rounding order if the total could exceed 2^53.
    let max_exact_len = (1_u64 << f64::MANTISSA_DIGITS) / u64::from(u8::MAX - 33);
    if quality.len() as u64 > max_exact_len {
        return quality
            .iter()
            .map(|q| f64::from(q.saturating_sub(33)))
            .sum();
    }

    // Narrow subtotals let LLVM vectorize the reduction. Even 256 × 222 fits in u16.
    quality
        .chunks(256)
        .map(|chunk| {
            let subtotal: u16 = chunk.iter().map(|q| u16::from(q.saturating_sub(33))).sum();
            u64::from(subtotal)
        })
        .sum::<u64>() as f64
}

impl ReadFilter for MinMeanQuality {
    fn code(&self) -> &'static str {
        "min_mean_quality"
    }

    type Reason = LowMeanQuality;

    fn evaluate(&mut self, record: &RecordView<'_>) -> Result<(), Self::Reason> {
        let quality = record.quality();
        #[allow(
            clippy::cast_precision_loss,
            reason = "quality lengths may exceed exact f64 integer precision"
        )]
        let observed = phred_sum(quality) / quality.len() as f64;

        if observed < self.min_mean_q {
            Err(LowMeanQuality {})
        } else {
            Ok(())
        }
    }
}

impl PrepareExecutionStep for MinMeanQuality {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn crate::plan::ExecutionStep>> {
        Ok(Box::new(FilterStep(Self::new(self.min_mean_q))))
    }
}

/// Fluent extension trait adding the `.min_mean_q(...)` filter combinator to plans.
pub(crate) trait MinMeanQualityFilter: BuildPlan {
    fn min_mean_q(self, min_mean_q: f64) -> Self {
        self.step(MinMeanQuality::new(min_mean_q))
    }
}

impl<T> MinMeanQualityFilter for T where T: BuildPlan {}

/// Rejection reason emitted when a record's nucleotide composition is too low-entropy.
#[derive(Debug)]
pub(crate) struct LowEntropy {}

impl RejectionReason for LowEntropy {
    fn code(&self) -> &'static str {
        "low_entropy"
    }
}

/// Zero-copy filter that rejects records whose Shannon entropy is below the threshold.
pub(crate) struct MinEntropy {
    min_entropy: f64,
}

impl MinEntropy {
    /// Construct a new entropy filter with the provided minimum Shannon entropy.
    pub(crate) const fn new(min_entropy: f64) -> Self {
        Self { min_entropy }
    }
}

impl ReadFilter for MinEntropy {
    fn code(&self) -> &'static str {
        "min_entropy"
    }

    type Reason = LowEntropy;

    fn evaluate(&mut self, record: &RecordView<'_>) -> Result<(), Self::Reason> {
        if self.min_entropy > 0.0 && shannon_entropy(record.sequence()) < self.min_entropy {
            Err(LowEntropy {})
        } else {
            Ok(())
        }
    }
}

impl PrepareExecutionStep for MinEntropy {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn crate::plan::ExecutionStep>> {
        Ok(Box::new(FilterStep(Self::new(self.min_entropy))))
    }
}

/// Fluent extension trait adding the `.min_entropy(...)` filter combinator to plans.
pub(crate) trait MinEntropyFilter: BuildPlan {
    /// Reject reads whose post-transform Shannon entropy falls below `min_entropy`.
    fn min_entropy(self, min_entropy: f64) -> Self {
        self.step(MinEntropy::new(min_entropy))
    }
}

impl<T> MinEntropyFilter for T where T: BuildPlan {}

/// Compute Shannon entropy over the canonical DNA alphabet `A/C/G/T`, ignoring other symbols.
fn shannon_entropy(sequence: &[u8]) -> f64 {
    let mut counts = [0_u32; 4];

    for &base in sequence {
        match base.to_ascii_uppercase() {
            b'A' => counts[0] += 1,
            b'C' => counts[1] += 1,
            b'G' => counts[2] += 1,
            b'T' => counts[3] += 1,
            _ => {}
        }
    }

    let total = counts.iter().sum::<u32>();
    if total == 0 {
        return 0.0;
    }

    counts
        .into_iter()
        .filter(|count| *count > 0)
        .map(|count| {
            let p = f64::from(count) / f64::from(total);
            -(p * (p.ln() / LN_2))
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::{MinMeanQuality, shannon_entropy};
    use crate::{plan::ReadFilter, record::RecordView};

    #[test]
    fn mean_quality_matches_integer_calculation_at_adjacent_thresholds() {
        let mut scores = [u8::MAX; 257];
        scores[256] = b'5';
        for quality in [
            &b"!5I"[..],
            &b"IIII"[..],
            &b"\0!~"[..],
            &b"5"[..],
            &scores[..255],
            &scores[..256],
            &scores[..],
        ] {
            let total: u32 = quality
                .iter()
                .map(|q| u32::from(q.saturating_sub(33)))
                .sum();
            let length = u32::try_from(quality.len()).expect("fixture length fits u32");
            let mean = f64::from(total) / f64::from(length);
            let record = RecordView::new(b"read", b"", quality);
            for threshold in [
                f64::from_bits(mean.to_bits() - 1),
                mean,
                f64::from_bits(mean.to_bits() + 1),
            ] {
                assert_eq!(
                    MinMeanQuality::new(threshold).evaluate(&record).is_ok(),
                    mean >= threshold,
                    "quality {quality:?}, threshold {threshold}"
                );
            }
        }
    }

    #[test]
    fn mean_quality_empty_input_retains_nan_comparison_behavior() {
        let record = RecordView::new(b"read", b"", b"");
        for threshold in [0.0, 100.0, f64::INFINITY] {
            assert!(MinMeanQuality::new(threshold).evaluate(&record).is_ok());
        }
    }

    #[test]
    fn mean_quality_zero_is_accepted_only_at_or_below_zero() {
        let record = RecordView::new(b"read", b"", b"!!!");
        assert!(MinMeanQuality::new(0.0).evaluate(&record).is_ok());
        assert!(
            MinMeanQuality::new(f64::from_bits(1))
                .evaluate(&record)
                .is_err()
        );
    }

    #[test]
    fn mean_quality_handles_sum_above_u32_maximum() {
        // 19,346,700 scores of 222 total 4,294,967,400, just above u32::MAX.
        let quality = vec![u8::MAX; 19_346_700];
        let record = RecordView::new(b"read", b"", &quality);
        assert!(MinMeanQuality::new(222.0).evaluate(&record).is_ok());
        assert!(MinMeanQuality::new(222.5).evaluate(&record).is_err());
    }

    #[test]
    fn entropy_is_zero_for_homopolymer() {
        assert!((shannon_entropy(b"AAAAAA") - 0.0).abs() < f64::EPSILON);
    }

    #[test]
    fn entropy_is_two_for_balanced_bases() {
        let observed = shannon_entropy(b"ACGT");
        assert!((observed - 2.0).abs() < f64::EPSILON);
    }

    #[test]
    fn entropy_ignores_non_acgt_symbols() {
        let observed = shannon_entropy(b"AANNCC");
        assert!((observed - 1.0).abs() < f64::EPSILON);
    }
}
