//! Core record and accounting types shared across ingress, parsing, and output layers.

use std::{fmt, marker::PhantomData, path::Path};

use serde::Serialize;

use crate::error::{HeaderExcerpt, InternalError, PairConstructionError, Result};

const RECORD_DEBUG_HEADER_BYTES: usize = 96;
const RECORD_DEBUG_CONTENT_BYTES: usize = 32;

/// Counts of current execution units, records, and sequence bases.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize)]
pub(crate) struct RecordCounts {
    units: u64,
    records: u64,
    bases: u64,
}

impl RecordCounts {
    /// Count one single record without inspecting its contents or qualities.
    pub(crate) fn single(bases: usize) -> Result<Self> {
        Ok(Self {
            units: 1,
            records: 1,
            bases: u64::try_from(bases).map_err(|_| InternalError::PlanInvariant {
                detail: "single-record base count exceeds u64".to_owned(),
            })?,
        })
    }

    /// Count a pair as one unit containing two records.
    pub(crate) fn pair(left_bases: usize, right_bases: usize) -> Result<Self> {
        let left = Self::single(left_bases)?;
        let right = Self::single(right_bases)?;
        let bases =
            left.bases
                .checked_add(right.bases)
                .ok_or_else(|| InternalError::PlanInvariant {
                    detail: format!(
                        "paired-record base count overflow: {} + {}",
                        left.bases, right.bases,
                    ),
                })?;

        Ok(Self {
            units: 1,
            records: 2,
            bases,
        })
    }

    /// Compute all new counts before allowing any caller to update its state.
    pub(crate) fn checked_add(self, other: Self) -> Option<Self> {
        Some(Self {
            units: self.units.checked_add(other.units)?,
            records: self.records.checked_add(other.records)?,
            bases: self.bases.checked_add(other.bases)?,
        })
    }

    /// Number of single-record or paired-record execution units.
    pub(crate) fn units(self) -> u64 {
        self.units
    }

    /// Number of current records, not original-read ancestry.
    pub(crate) fn records(self) -> u64 {
        self.records
    }

    /// Sum of current sequence lengths.
    pub(crate) fn bases(self) -> u64 {
        self.bases
    }

    /// Construct artificial counts for overflow and report-size tests.
    #[cfg(test)]
    pub(crate) fn for_test(units: u64, records: u64, bases: u64) -> Self {
        Self {
            units,
            records,
            bases,
        }
    }
}
/// Borrowed view of a biological sequence record.
///
/// Implementors expose header, sequence, and optional quality bytes without forcing ownership.
pub trait SequenceRecordRef {
    /// Return the raw record header bytes without the leading `@` or `>` marker.
    fn header(&self) -> &[u8];

    /// Return the raw sequence bytes for the record.
    fn sequence(&self) -> &[u8];

    /// Return quality bytes when the record format carries them.
    fn quality(&self) -> Option<&[u8]>;
}

/// Upstream source information attached to one borrowed record.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum InputSource<'a> {
    /// Record from a single-end HTTP upload.
    #[cfg(feature = "server")]
    UploadedSingle,

    /// Record from an interleaved paired HTTP upload.
    #[cfg(feature = "server")]
    UploadedInterleavedPaired,

    /// Record streamed directly from ENA.
    Ena { accession: &'a str },
    /// Record loaded from one local FASTQ file.
    LocalSingle { input: &'a Path },
    /// Record loaded from one interleaved local paired FASTQ file.
    LocalInterleavedPaired { input: &'a Path },
    /// Record loaded from one of two local paired FASTQ files.
    LocalPaired { input1: &'a Path, input2: &'a Path },
}

/// Mate identity for records originating from paired-end ingress.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MateSide {
    /// First mate in a pair.
    Left,
    /// Second mate in a pair.
    Right,
}

impl fmt::Display for MateSide {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Left => formatter.write_str("left"),
            Self::Right => formatter.write_str("right"),
        }
    }
}

/// Canonical borrowed record view used by preprocessing plans.
#[derive(Clone, Copy)]
pub struct RecordView<'a> {
    header: &'a [u8],
    sequence: &'a [u8],
    quality: &'a [u8],
    source: Option<InputSource<'a>>,
}

mod debug {
    use std::fmt::{self, Write as _};

    pub(super) struct BytesPreview<'bytes> {
        bytes: &'bytes [u8],
        limit: usize,
    }

    impl<'bytes> BytesPreview<'bytes> {
        pub(super) const fn new(bytes: &'bytes [u8], limit: usize) -> Self {
            Self { bytes, limit }
        }
    }

    impl fmt::Debug for BytesPreview<'_> {
        fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
            formatter.write_char('"')?;
            for byte in self.bytes.iter().take(self.limit) {
                for escaped in std::ascii::escape_default(*byte) {
                    formatter.write_char(char::from(escaped))?;
                }
            }
            if self.bytes.len() > self.limit {
                formatter.write_str("…")?;
            }
            formatter.write_char('"')
        }
    }
}

impl fmt::Debug for RecordView<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("RecordView")
            .field(
                "header",
                &debug::BytesPreview::new(self.header, RECORD_DEBUG_HEADER_BYTES),
            )
            .field(
                "sequence",
                &debug::BytesPreview::new(self.sequence, RECORD_DEBUG_CONTENT_BYTES),
            )
            .field("sequence_len", &self.sequence.len())
            .field(
                "quality",
                &debug::BytesPreview::new(self.quality, RECORD_DEBUG_CONTENT_BYTES),
            )
            .field("quality_len", &self.quality.len())
            .field("source", &self.source)
            .finish()
    }
}

/// Positional claim that a record is the left mate of a pair.
#[derive(Clone, Copy, Debug)]
pub(crate) struct LeftMate;

/// Positional claim that a record is the right mate of a pair.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RightMate;

/// Borrowed record carrying one typed positional mate claim.
#[repr(transparent)]
#[derive(Clone, Copy, Debug)]
pub(crate) struct MateRecord<'record, Mate> {
    record: RecordView<'record>,
    _mate: PhantomData<Mate>,
}

impl<'record> From<RecordView<'record>> for MateRecord<'record, LeftMate> {
    fn from(record: RecordView<'record>) -> Self {
        Self {
            record,
            _mate: PhantomData,
        }
    }
}

impl<'record> From<RecordView<'record>> for MateRecord<'record, RightMate> {
    fn from(record: RecordView<'record>) -> Self {
        Self {
            record,
            _mate: PhantomData,
        }
    }
}

impl<'record, Mate> MateRecord<'record, Mate> {
    /// Return the claimed record without its positional marker.
    pub(crate) fn into_record(self) -> RecordView<'record> {
        self.record
    }
}

/// Two borrowed records whose mate relationship was established at ingress.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RecordPair<'record> {
    left: RecordView<'record>,
    right: RecordView<'record>,
}

impl<'record> RecordPair<'record> {
    /// Validate two positional mate claims and establish their pair relationship.
    ///
    /// Successful construction performs no heap allocation. Diagnostic evidence for a rejected
    /// pair is copied into bounded inline storage.
    #[allow(
        clippy::result_large_err,
        reason = "rare pair failures retain bounded inline evidence without heap allocation"
    )]
    pub(crate) fn try_new(
        left: MateRecord<'record, LeftMate>,
        right: MateRecord<'record, RightMate>,
    ) -> std::result::Result<Self, PairConstructionError> {
        let left = left.into_record();
        let right = right.into_record();

        let left_sequence_len = left.sequence().len();
        let left_quality_len = left.quality().len();
        let right_sequence_len = right.sequence().len();
        let right_quality_len = right.quality().len();

        match (
            left_sequence_len != left_quality_len,
            right_sequence_len != right_quality_len,
        ) {
            (true, true) => {
                return Err(PairConstructionError::BothRecordLengths {
                    left_header: HeaderExcerpt::capture(left.header()),
                    left_sequence_len,
                    left_quality_len,
                    right_header: HeaderExcerpt::capture(right.header()),
                    right_sequence_len,
                    right_quality_len,
                });
            }
            (true, false) => {
                return Err(PairConstructionError::LeftRecordLength {
                    header: HeaderExcerpt::capture(left.header()),
                    sequence_len: left_sequence_len,
                    quality_len: left_quality_len,
                });
            }
            (false, true) => {
                return Err(PairConstructionError::RightRecordLength {
                    header: HeaderExcerpt::capture(right.header()),
                    sequence_len: right_sequence_len,
                    quality_len: right_quality_len,
                });
            }
            (false, false) => {}
        }

        let (left_key, left_side) = left.pair_key_and_side();
        let (right_key, right_side) = right.pair_key_and_side();
        match (left_side, right_side) {
            (Some(MateSide::Right), Some(MateSide::Left)) => {
                return Err(PairConstructionError::BothHeadersContradictPositions {
                    left_header: HeaderExcerpt::capture(left.header()),
                    right_header: HeaderExcerpt::capture(right.header()),
                });
            }
            (Some(MateSide::Right), _) => {
                return Err(PairConstructionError::LeftHeaderClaimsRight {
                    header: HeaderExcerpt::capture(left.header()),
                });
            }
            (_, Some(MateSide::Left)) => {
                return Err(PairConstructionError::RightHeaderClaimsLeft {
                    header: HeaderExcerpt::capture(right.header()),
                });
            }
            _ => {}
        }

        if left_key != right_key {
            return Err(PairConstructionError::IdentifierMismatch {
                left_header: HeaderExcerpt::capture(left.header()),
                right_header: HeaderExcerpt::capture(right.header()),
            });
        }

        Ok(Self { left, right })
    }

    /// Return the left record.
    pub(crate) fn left(self) -> RecordView<'record> {
        self.left
    }

    /// Return the right record.
    pub(crate) fn right(self) -> RecordView<'record> {
        self.right
    }

    /// Reconstruct a previously validated pair after atomic owned storage or spilling.
    ///
    /// Both records must come from the same stored pair, in their original mate roles.
    /// This is not an ingress constructor: it neither matches names nor repeats admission.
    pub(crate) fn from_preserved_mates(
        left: RecordView<'record>,
        right: RecordView<'record>,
    ) -> Self {
        debug_assert_eq!(left.sequence().len(), left.quality().len());
        debug_assert_eq!(right.sequence().len(), right.quality().len());
        Self { left, right }
    }

    /// Replace both records while preserving their established ingress relationship.
    #[allow(
        clippy::unused_self,
        reason = "consuming an established pair proves replacement preserves its ingress relationship"
    )]
    pub(crate) const fn with_records(
        self,
        left: RecordView<'record>,
        right: RecordView<'record>,
    ) -> Self {
        Self { left, right }
    }
}

impl SequenceRecordRef for RecordView<'_> {
    fn header(&self) -> &[u8] {
        self.header
    }

    fn sequence(&self) -> &[u8] {
        self.sequence
    }

    fn quality(&self) -> Option<&[u8]> {
        Some(self.quality)
    }
}

impl<'a> RecordView<'a> {
    /// Construct a new borrowed FASTQ record view with no attached provenance.
    pub fn new(header: &'a [u8], sequence: &'a [u8], quality: &'a [u8]) -> Self {
        Self {
            header,
            sequence,
            quality,
            source: None,
        }
    }

    /// Attach the upstream input source to this record view.
    pub fn with_source(mut self, source: InputSource<'a>) -> Self {
        self.source = Some(source);
        self
    }

    /// Inherit the upstream input source from another record.
    pub fn inherit_source(mut self, record: Self) -> Self {
        self.source = record.source;
        self
    }

    /// Return the raw record header bytes without the leading `@` marker.
    pub fn header(&self) -> &'a [u8] {
        self.header
    }

    /// Return the sequence bytes.
    pub fn sequence(&self) -> &'a [u8] {
        self.sequence
    }

    /// Return the quality bytes.
    pub fn quality(&self) -> &'a [u8] {
        self.quality
    }

    /// Return the upstream input source when available.
    pub fn source(&self) -> Option<InputSource<'a>> {
        self.source
    }

    /// Return a new record view with updated sequence and quality slices while preserving metadata.
    ///
    /// # Errors
    ///
    /// Returns an error when the provided sequence and quality slices are not the same length.
    pub fn with_sequence_and_quality(self, sequence: &'a [u8], quality: &'a [u8]) -> Result<Self> {
        let replacement = Self {
            header: self.header,
            sequence,
            quality,
            source: self.source,
        };
        replacement.validate_lengths()?;
        Ok(replacement)
    }

    /// Check FASTQ length equality before a transform slices or rewrites a record.
    pub(crate) fn validate_lengths(&self) -> Result<()> {
        if self.sequence.len() != self.quality.len() {
            return Err(InternalError::ReplacementLength {
                header: String::from_utf8_lossy(self.header).into_owned(),
                sequence_len: self.sequence.len(),
                quality_len: self.quality.len(),
            }
            .into());
        }

        Ok(())
    }

    pub(crate) fn pair_key(&self) -> &'a [u8] {
        self.pair_key_and_side().0
    }

    fn pair_key_and_side(&self) -> (&'a [u8], Option<MateSide>) {
        let first_token = self
            .header()
            .split(u8::is_ascii_whitespace)
            .next()
            .unwrap_or(self.header());
        match first_token {
            [prefix @ .., b'/', b'1'] => (prefix, Some(MateSide::Left)),
            [prefix @ .., b'/', b'2'] => (prefix, Some(MateSide::Right)),
            _ => (first_token, None),
        }
    }

    pub(crate) fn source_display(&self) -> String {
        match self.source() {
            #[cfg(feature = "server")]
            Some(InputSource::UploadedSingle | InputSource::UploadedInterleavedPaired) => {
                "upload".to_owned()
            }
            Some(InputSource::Ena { accession }) => format!("ena:{accession}"),
            Some(InputSource::LocalSingle { input }) => format!("local:{}", input.display()),
            Some(InputSource::LocalInterleavedPaired { input }) => {
                format!("local-interleaved:{}", input.display())
            }
            Some(InputSource::LocalPaired { input1, input2 }) => {
                format!("local-paired:{}|{}", input1.display(), input2.display())
            }
            None => "unknown".to_owned(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        InputSource, LeftMate, MateRecord, RecordCounts, RecordPair, RecordView, RightMate,
    };
    use crate::error::PairConstructionError;

    #[test]
    fn record_counts_preserve_unit_shapes_and_checked_addition() -> crate::error::Result<()> {
        let single = RecordCounts::single(7)?;
        let pair = RecordCounts::pair(11, 13)?;

        assert_eq!(
            (single.units(), single.records(), single.bases()),
            (1, 1, 7)
        );
        assert_eq!((pair.units(), pair.records(), pair.bases()), (1, 2, 24));
        assert_eq!(RecordCounts::default().checked_add(single), Some(single));
        assert_eq!(
            single.checked_add(pair),
            Some(RecordCounts {
                units: 2,
                records: 3,
                bases: 31,
            })
        );

        for maximum in [
            RecordCounts {
                units: u64::MAX,
                ..single
            },
            RecordCounts {
                records: u64::MAX,
                ..single
            },
            RecordCounts {
                bases: u64::MAX,
                ..single
            },
        ] {
            assert_eq!(maximum.checked_add(single), None);
        }

        Ok(())
    }

    #[test]
    fn pair_key_strips_slash_mate_suffix() {
        let left = RecordView::new(b"read123/1", b"A", b"I");
        let right = RecordView::new(b"read123/2", b"A", b"I");
        let bare = RecordView::new(b"read123", b"A", b"I");

        assert_eq!(left.pair_key(), b"read123");
        assert_eq!(right.pair_key(), b"read123");
        assert_eq!(bare.pair_key(), b"read123");
    }

    fn pair_error(
        left_header: &'static [u8],
        left_sequence: &'static [u8],
        left_quality: &'static [u8],
        right_header: &'static [u8],
        right_sequence: &'static [u8],
        right_quality: &'static [u8],
    ) -> PairConstructionError {
        RecordPair::try_new(
            RecordView::new(left_header, left_sequence, left_quality).into(),
            RecordView::new(right_header, right_sequence, right_quality).into(),
        )
        .expect_err("fixture should fail pair construction")
    }

    #[test]
    fn pair_construction_rejects_left_record_length() {
        assert!(matches!(
            pair_error(b"read/1", b"AA", b"I", b"read/2", b"TT", b"II"),
            PairConstructionError::LeftRecordLength { .. }
        ));
    }

    #[test]
    fn pair_construction_rejects_right_record_length() {
        assert!(matches!(
            pair_error(b"read/1", b"AA", b"II", b"read/2", b"TT", b"I"),
            PairConstructionError::RightRecordLength { .. }
        ));
    }

    #[test]
    fn pair_construction_rejects_both_record_lengths() {
        assert!(matches!(
            pair_error(b"read/1", b"AA", b"I", b"read/2", b"TT", b"I"),
            PairConstructionError::BothRecordLengths { .. }
        ));
    }

    #[test]
    fn pair_construction_rejects_left_header_claiming_right() {
        assert!(matches!(
            pair_error(b"read/2", b"A", b"I", b"read/2", b"T", b"I"),
            PairConstructionError::LeftHeaderClaimsRight { .. }
        ));
    }

    #[test]
    fn pair_construction_rejects_right_header_claiming_left() {
        assert!(matches!(
            pair_error(b"read/1", b"A", b"I", b"read/1", b"T", b"I"),
            PairConstructionError::RightHeaderClaimsLeft { .. }
        ));
    }

    #[test]
    fn pair_construction_rejects_both_headers_contradicting_positions() {
        assert!(matches!(
            pair_error(b"read/2", b"A", b"I", b"read/1", b"T", b"I"),
            PairConstructionError::BothHeadersContradictPositions { .. }
        ));
    }

    #[test]
    fn pair_construction_rejects_identifier_mismatch() {
        assert!(matches!(
            pair_error(b"left/1", b"A", b"I", b"right/2", b"T", b"I"),
            PairConstructionError::IdentifierMismatch { .. }
        ));
    }

    #[test]
    fn pair_construction_validates_lengths_before_headers_and_identifiers() {
        assert!(matches!(
            pair_error(b"left/2", b"AA", b"I", b"right/1", b"TT", b"II"),
            PairConstructionError::LeftRecordLength { .. }
        ));
    }

    #[test]
    fn pair_construction_validates_headers_before_identifiers() {
        assert!(matches!(
            pair_error(b"left/2 comment/1", b"A", b"I", b"right/2", b"T", b"I"),
            PairConstructionError::LeftHeaderClaimsRight { .. }
        ));
    }

    #[test]
    fn typed_mate_claims_add_no_storage_or_drop_requirement() {
        assert_eq!(
            std::mem::size_of::<MateRecord<'_, LeftMate>>(),
            std::mem::size_of::<RecordView<'_>>()
        );
        assert_eq!(
            std::mem::size_of::<MateRecord<'_, RightMate>>(),
            std::mem::size_of::<RecordView<'_>>()
        );
        assert!(!std::mem::needs_drop::<MateRecord<'_, LeftMate>>());
        assert!(!std::mem::needs_drop::<MateRecord<'_, RightMate>>());
    }

    #[test]
    fn with_sequence_and_quality_preserves_source() {
        let record =
            RecordView::new(b"read123/1", b"ACGT", b"IIII").with_source(InputSource::Ena {
                accession: "ERR000002",
            });

        let rewritten = record
            .with_sequence_and_quality(b"AC", b"II")
            .expect("replacement slices should be valid");

        assert_eq!(rewritten.source(), record.source());
    }
}
