//! Quality-based trimming and quality-score binning transforms.

use std::{fmt, str::FromStr};

use serde::Deserialize;

use crate::{
    error::InternalError,
    plan::{
        BuildPlan, PrepareExecutionStep, ReadTransform, TransformArena, TransformResult,
        TransformStep,
    },
    record::RecordView,
};

/// Supported numbers of quality-score bins for lossy FASTQ quality quantization.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq)]
#[serde(try_from = "u8")]
pub(crate) enum QualityBinCount {
    /// Collapse quality scores into two bins.
    Two,

    /// Collapse quality scores into three bins.
    Three,

    /// Collapse quality scores into five bins.
    Five,
}

const QUALITY_BIN_COUNT_ERROR: &str = "quality bin count must be one of 2, 3, or 5";

impl TryFrom<u8> for QualityBinCount {
    type Error = String;

    fn try_from(value: u8) -> Result<Self, Self::Error> {
        match value {
            2 => Ok(Self::Two),
            3 => Ok(Self::Three),
            5 => Ok(Self::Five),
            _ => Err(QUALITY_BIN_COUNT_ERROR.to_owned()),
        }
    }
}

impl fmt::Display for QualityBinCount {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Two => "2",
            Self::Three => "3",
            Self::Five => "5",
        })
    }
}

impl FromStr for QualityBinCount {
    type Err = String;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value.as_bytes() {
            [digit @ b'0'..=b'9'] => Self::try_from(*digit - b'0'),
            _ => Err(QUALITY_BIN_COUNT_ERROR.to_owned()),
        }
    }
}

/// Read transform that lossily remaps Phred+33 quality bytes into fewer bins.
pub(crate) struct QualityBin {
    count: QualityBinCount,
}

impl QualityBin {
    /// Construct a quality binner using platform-neutral Phred+33 bins.
    pub(crate) const fn new(count: QualityBinCount) -> Self {
        Self { count }
    }
}

/// Map decoded Phred scores in place and report whether any byte changed.
fn bin_scores(quality: &mut [u8], representative: impl Fn(u8) -> u8) -> bool {
    let mut changed = false;
    for byte in quality {
        let binned = 33 + representative(byte.saturating_sub(33));
        changed |= binned != *byte;
        *byte = binned;
    }
    changed
}

impl ReadTransform for QualityBin {
    fn code(&self) -> &'static str {
        "quality_bin"
    }

    fn apply<'a>(
        &self,
        record: RecordView<'a>,
        arena: &'a TransformArena,
    ) -> crate::error::Result<TransformResult<'a>> {
        record.validate_lengths()?;

        let binned_quality = arena.alloc_slice_copy_mut(record.quality());

        // Select the mapping once per read so LLVM can vectorize each loop.
        let changed = match self.count {
            QualityBinCount::Two => bin_scores(binned_quality, |q| if q < 20 { 10 } else { 30 }),
            QualityBinCount::Three => bin_scores(binned_quality, |q| match q {
                0..=12 => 6,
                13..=26 => 20,
                _ => 33,
            }),
            // Eight scores per bin; Q32 and above share the final representative.
            QualityBinCount::Five => bin_scores(binned_quality, |q| 4 + 8 * (q / 8).min(4)),
        };

        if !changed {
            return Ok(TransformResult {
                record,
                applied: false,
            });
        }

        Ok(TransformResult {
            record: record.with_sequence_and_quality(record.sequence(), binned_quality)?,
            applied: true,
        })
    }
}

impl PrepareExecutionStep for QualityBin {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn crate::plan::ExecutionStep>> {
        Ok(Box::new(TransformStep(Self::new(self.count))))
    }
}

/// Read transform that applies 3' quality trimming using a Phred cutoff.
pub(crate) struct QualityTrim {
    cutoff: u8,
}

impl QualityTrim {
    /// Construct a new quality trimmer with the provided Phred cutoff.
    pub(crate) const fn new(cutoff: u8) -> Self {
        Self { cutoff }
    }

    /// Return the exclusive trim end selected by the 3' quality-trimming algorithm.
    fn quality_trim_end(&self, quality: &[u8]) -> crate::error::Result<usize> {
        let mut best_sum = 0_i64;
        let mut running_sum = 0_i64;
        let mut trim_end = quality.len();

        for (idx, &ascii_q) in quality.iter().enumerate().rev() {
            let q = i64::from(ascii_q.saturating_sub(33));
            let score = i64::from(self.cutoff) - q;
            running_sum = running_sum.checked_add(score).ok_or_else(|| {
                InternalError::PlanInvariant {
                    detail: format!(
                        "quality_trim score overflow at quality offset {idx}: current={running_sum}, adding={score}, cutoff={}",
                        self.cutoff,
                    ),
                }
            })?;

            if running_sum < 0 {
                break;
            } else if running_sum > best_sum {
                best_sum = running_sum;
                trim_end = idx;
            }
        }

        Ok(trim_end)
    }
}

impl ReadTransform for QualityTrim {
    fn code(&self) -> &'static str {
        "quality_trim"
    }

    fn apply<'a>(
        &self,
        record: RecordView<'a>,
        _arena: &'a TransformArena,
    ) -> crate::error::Result<TransformResult<'a>> {
        record.validate_lengths()?;

        let trim_end = self.quality_trim_end(record.quality())?;

        if trim_end == record.sequence().len() {
            return Ok(TransformResult {
                record,
                applied: false,
            });
        }

        Ok(TransformResult {
            record: record.with_sequence_and_quality(
                &record.sequence()[..trim_end],
                &record.quality()[..trim_end],
            )?,
            applied: true,
        })
    }
}

impl PrepareExecutionStep for QualityTrim {
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> crate::error::Result<Box<dyn crate::plan::ExecutionStep>> {
        Ok(Box::new(TransformStep(Self::new(self.cutoff))))
    }
}

/// Fluent extension trait adding the `.quality_trim(...)` transform combinator to plans.
pub(crate) trait QualityTrimTransform: BuildPlan {
    /// Trim low-quality 3' sequence using the configured Phred cutoff.
    fn quality_trim(self, cutoff: u8) -> Self {
        self.step(QualityTrim::new(cutoff))
    }
}

impl<T> QualityTrimTransform for T where T: BuildPlan {}

/// Fluent extension trait adding the `.quality_bin(...)` transform combinator to plans.
pub(crate) trait QualityBinTransform: BuildPlan {
    /// Lossily remap Phred+33 quality bytes into the configured number of bins.
    fn quality_bin(self, count: QualityBinCount) -> Self {
        self.step(QualityBin::new(count))
    }
}

impl<T> QualityBinTransform for T where T: BuildPlan {}

#[cfg(test)]
mod tests {
    use crate::{
        error::{InternalError, RunError},
        plan::{ReadTransform, TransformArena},
        record::RecordView,
    };

    use super::{QualityBin, QualityBinCount, QualityTrim};

    #[test]
    fn quality_trim_scores_can_exceed_i32_without_overflow() -> crate::error::Result<()> {
        let cutoff = u8::MAX;
        let length = usize::try_from(i32::MAX)
            .expect("supported targets can address the i32 score-boundary fixture")
            / usize::from(cutoff)
            + 1;
        let quality = vec![b'!'; length];

        assert_eq!(QualityTrim::new(cutoff).quality_trim_end(&quality)?, 0);
        Ok(())
    }

    #[test]
    fn quality_bin_count_json_requires_supported_integers() {
        for (input, expected) in [
            ("2", QualityBinCount::Two),
            ("3", QualityBinCount::Three),
            ("5", QualityBinCount::Five),
        ] {
            assert_eq!(
                serde_json::from_str::<QualityBinCount>(input)
                    .expect("supported numeric count should deserialize"),
                expected
            );
        }

        for input in ["4", "0", "256", "-1", "2.0", "\"2\"", "null"] {
            assert!(
                serde_json::from_str::<QualityBinCount>(input).is_err(),
                "{input}"
            );
        }

        assert_eq!(
            serde_json::from_str::<Option<QualityBinCount>>("null")
                .expect("null should deserialize as no count"),
            None
        );
    }

    fn record(sequence: &'static [u8], quality: &'static [u8]) -> RecordView<'static> {
        RecordView::new(b"read1", sequence, quality)
    }

    #[test]
    fn quality_transforms_report_mismatched_lengths() {
        let arena = TransformArena::new();
        let malformed = record(b"ACGT", b"III");
        let bin = QualityBin::new(QualityBinCount::Two);
        let trim = QualityTrim::new(20);
        for transform in [&bin as &dyn ReadTransform, &trim] {
            assert!(matches!(
                transform.apply(malformed, &arena),
                Err(RunError::Internal(InternalError::ReplacementLength {
                    sequence_len: 4,
                    quality_len: 3,
                    ..
                }))
            ));
        }
    }

    #[test]
    fn quality_trim_leaves_high_quality_read_unchanged() {
        let trimmer = QualityTrim::new(20);
        let arena = TransformArena::new();
        let result = trimmer
            .apply(record(b"ACGT", b"IIII"), &arena)
            .expect("valid quality transform should succeed");

        assert!(!result.applied);
        assert_eq!(result.record.sequence(), b"ACGT");
    }

    #[test]
    fn quality_trim_removes_low_quality_suffix() {
        let trimmer = QualityTrim::new(20);
        let arena = TransformArena::new();
        let result = trimmer
            .apply(record(b"ACGTAC", b"IIIII!"), &arena)
            .expect("valid quality transform should succeed");

        assert!(result.applied);
        assert_eq!(result.record.sequence(), b"ACGTA");
        assert_eq!(result.record.quality(), b"IIIII");
    }

    #[test]
    fn quality_trim_preserves_recovered_high_quality_tail() {
        let trimmer = QualityTrim::new(20);
        let arena = TransformArena::new();
        let result = trimmer
            .apply(record(b"ACGT", b"I!II"), &arena)
            .expect("valid quality transform should succeed");

        assert!(!result.applied);
        assert_eq!(result.record.sequence(), b"ACGT");
        assert_eq!(result.record.quality(), b"I!II");
    }

    #[test]
    fn quality_trim_can_trim_entire_read_without_rejecting() {
        let trimmer = QualityTrim::new(20);
        let arena = TransformArena::new();
        let result = trimmer
            .apply(record(b"ACGT", b"!!!!"), &arena)
            .expect("valid quality transform should succeed");

        assert!(result.applied);
        assert_eq!(result.record.sequence(), b"");
        assert_eq!(result.record.quality(), b"");
    }

    #[test]
    fn quality_bins_match_the_phred_boundaries_for_every_byte() -> crate::error::Result<()> {
        let arena = TransformArena::new();
        let quality: Vec<_> = (u8::MIN..=u8::MAX).collect();
        let input = RecordView::new(b"read", &[b'A'; 256], &quality);

        for (count, boundaries, representatives) in [
            (QualityBinCount::Two, &[20][..], &[10, 30][..]),
            (QualityBinCount::Three, &[13, 27][..], &[6, 20, 33][..]),
            (
                QualityBinCount::Five,
                &[8, 16, 24, 32][..],
                &[4, 12, 20, 28, 36][..],
            ),
        ] {
            let binner = QualityBin::new(count);
            let result = binner.apply(input, &arena)?;
            assert!(result.applied);
            for (&byte, &binned) in quality.iter().zip(result.record.quality()) {
                let bin = boundaries.partition_point(|&q| byte >= 33 + q);
                assert_eq!(
                    binned,
                    33 + representatives[bin],
                    "{count} bins, byte {byte}"
                );
            }
            assert!(!binner.apply(result.record, &arena)?.applied);
        }
        Ok(())
    }

    #[test]
    fn quality_bin_two_bins_maps_exact_boundary_to_upper_bin() {
        let binner = QualityBin::new(QualityBinCount::Two);
        let arena = TransformArena::new();
        let result = binner
            .apply(record(b"ACG", b"!5I"), &arena)
            .expect("valid quality transform should succeed");

        assert!(result.applied);
        assert_eq!(result.record.sequence(), b"ACG");
        assert_eq!(result.record.quality(), b"+??");
    }

    #[test]
    fn quality_bin_three_bins_uses_platform_neutral_boundaries() {
        let binner = QualityBin::new(QualityBinCount::Three);
        let arena = TransformArena::new();
        let result = binner
            .apply(record(b"ACG", b"!5I"), &arena)
            .expect("valid quality transform should succeed");

        assert!(result.applied);
        assert_eq!(result.record.quality(), b"'5B");
    }

    #[test]
    fn quality_bin_five_bins_preserves_already_representative_quality() {
        let binner = QualityBin::new(QualityBinCount::Five);
        let arena = TransformArena::new();
        let result = binner
            .apply(record(b"ACGTA", b"%-5=E"), &arena)
            .expect("valid quality transform should succeed");

        assert!(!result.applied);
        assert_eq!(result.record.quality(), b"%-5=E");
    }

    #[test]
    fn quality_bin_count_rejects_unsupported_counts() {
        assert_eq!("2".parse(), Ok(QualityBinCount::Two));
        assert_eq!("3".parse(), Ok(QualityBinCount::Three));
        assert_eq!("5".parse(), Ok(QualityBinCount::Five));
        assert!("4".parse::<QualityBinCount>().is_err());

        for input in ["+2", "02", "2 ", "", "4"] {
            assert_eq!(
                input
                    .parse::<QualityBinCount>()
                    .expect_err("invalid count should fail"),
                "quality bin count must be one of 2, 3, or 5"
            );
        }
    }
}
