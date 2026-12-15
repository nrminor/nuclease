//! Classify physical mate slots and apply the invalid-input policy.

use needletail::{
    errors::{ParseError, ParseErrorKind},
    parser::{FastxReader, Format, SequenceRecord},
};
use std::io::Read;

use crate::{
    config::AdmissionPolicy,
    error::{self, PairConstructionError, Result},
    observer::{InvalidInputEvent, RunObserver},
    pipeline::{PairedSource, open_parser, paired::interleaved::LeftBuffer},
    record::{LeftMate, MateRecord, MateSide, RecordPair, RecordView, RightMate},
};

pub(super) trait SlotRecord {
    fn format(&self) -> Format;
    fn sequence_len(&self) -> usize;
}

impl SlotRecord for SequenceRecord<'_> {
    fn format(&self) -> Format {
        self.format()
    }
    fn sequence_len(&self) -> usize {
        self.raw_seq().len()
    }
}

/// Length failures retain their physical slot until both mates are classified.
enum MateSlot<R> {
    Fastq(R),

    UnequalLengths(ParseError),
}

pub(in crate::pipeline) struct Admission<'a> {
    pub(super) source: &'a PairedSource,
    policy: AdmissionPolicy,
}

impl<'source> Admission<'source> {
    pub(in crate::pipeline) fn left_record<'record>(
        &'record self,
        parsed_record: &'record SequenceRecord<'_>,
        observer: &RunObserver,
    ) -> Result<MateRecord<'record, LeftMate>> {
        let sequence = parsed_record.raw_seq();
        let quality = parsed_record.qual().ok_or_else(|| {
            error::constructors::missing_left_quality_error(
                self.source.left_input_origin(),
                self.source.input_label(),
                observer,
            )
        })?;

        Ok(RecordView::new(parsed_record.id(), sequence, quality)
            .with_source(self.source.input_source())
            .into())
    }

    pub(in crate::pipeline) fn right_record<'record>(
        &'record self,
        parsed_record: &'record SequenceRecord<'_>,
        observer: &RunObserver,
    ) -> Result<MateRecord<'record, RightMate>> {
        let sequence = parsed_record.raw_seq();
        let quality = parsed_record.qual().ok_or_else(|| {
            error::constructors::missing_right_quality_error(
                self.source.right_input_origin(),
                self.source.input_label(),
                observer,
            )
        })?;

        Ok(RecordView::new(parsed_record.id(), sequence, quality)
            .with_source(self.source.input_source())
            .into())
    }

    pub(in crate::pipeline) fn missing_right(
        &self,
        parsed_record: &SequenceRecord<'_>,
        observer: &mut RunObserver,
    ) -> Result<()> {
        let record = self.left_record(parsed_record, observer)?;

        observer.record_seen(record.into_record().sequence().len());

        self.missing_right_record(record, observer)
    }

    pub(in crate::pipeline) fn missing_left(
        &self,
        parsed_record: &SequenceRecord<'_>,
        observer: &mut RunObserver,
    ) -> Result<()> {
        let record = self.right_record(parsed_record, observer)?;

        observer.record_seen(record.into_record().sequence().len());

        self.missing_left_record(record, observer)
    }

    pub(in crate::pipeline) fn missing_right_record(
        &self,
        left: MateRecord<'_, LeftMate>,
        observer: &mut RunObserver,
    ) -> Result<()> {
        let record = left.into_record();
        let source = record.source_display();
        let header = String::from_utf8_lossy(record.header()).into_owned();
        let continued = self.policy == AdmissionPolicy::Skip;

        observer.record_invalid_input(InvalidInputEvent::MissingMate {
            source: source.clone(),
            present_mate: MateSide::Left,
            header: header.clone(),
            reads_seen: observer.reads_seen,
            pairs_seen: observer.pairs_seen,
            continued,
        })?;

        match self.policy {
            AdmissionPolicy::Error => Err(error::constructors::left_record_count_error(
                self.source.left_input_origin(),
                self.source.input_layout(),
                source,
                header,
                observer,
            )),

            AdmissionPolicy::Skip => {
                if observer.should_emit_invalid_input_warning() {
                    tracing::warn!(source, header, "skipping left record without a right mate");
                } else if observer.should_emit_invalid_input_suppressed_notice() {
                    tracing::warn!("further invalid-input warnings suppressed");
                }

                Ok(())
            }
        }
    }

    pub(in crate::pipeline) fn missing_left_record(
        &self,
        right: MateRecord<'_, RightMate>,
        observer: &mut RunObserver,
    ) -> Result<()> {
        let record = right.into_record();
        let source = record.source_display();
        let header = String::from_utf8_lossy(record.header()).into_owned();
        let continued = self.policy == AdmissionPolicy::Skip;

        observer.record_invalid_input(InvalidInputEvent::MissingMate {
            source: source.clone(),
            present_mate: MateSide::Right,
            header: header.clone(),
            reads_seen: observer.reads_seen,
            pairs_seen: observer.pairs_seen,
            continued,
        })?;

        match self.policy {
            AdmissionPolicy::Error => Err(error::constructors::right_record_count_error(
                self.source.right_input_origin(),
                self.source.input_layout(),
                source,
                header,
                observer,
            )),

            AdmissionPolicy::Skip => {
                if observer.should_emit_invalid_input_warning() {
                    tracing::warn!(source, header, "skipping right record without a left mate");
                } else if observer.should_emit_invalid_input_suppressed_notice() {
                    tracing::warn!("further invalid-input warnings suppressed");
                }

                Ok(())
            }
        }
    }

    pub(super) fn buffered_left_record<'record>(
        &'record self,
        parsed_record: &SequenceRecord<'_>,
        observer: &RunObserver,
        buffer: &'record mut LeftBuffer,
    ) -> Result<MateRecord<'record, LeftMate>>
    where
        'source: 'record,
    {
        let sequence = parsed_record.raw_seq();
        let quality = parsed_record.qual().ok_or_else(|| {
            error::constructors::missing_left_quality_error(
                self.source.left_input_origin(),
                self.source.input_label(),
                observer,
            )
        })?;

        Ok(buffer
            .copy_from(parsed_record.id(), sequence, quality)
            .with_source(self.source.input_source())
            .into())
    }

    pub(in crate::pipeline) fn admit_pair<'record>(
        &self,
        left: impl Into<MateRecord<'record, LeftMate>>,
        right: impl Into<MateRecord<'record, RightMate>>,
        observer: &mut RunObserver,
    ) -> Result<Option<RecordPair<'record>>> {
        let error = match RecordPair::try_new(left.into(), right.into()) {
            Ok(pair) => return Ok(Some(pair)),
            Err(error) => error,
        };

        self.invalid_pair(error, observer)?;
        Ok(None)
    }

    pub(super) fn invalid_pair(
        &self,
        error: PairConstructionError,
        observer: &mut RunObserver,
    ) -> Result<()> {
        observer.invalid_pairs += 1;

        let continued = self.policy == AdmissionPolicy::Skip;
        let source = self.source.input_label();

        match error {
            PairConstructionError::LeftRecordLength { .. }
            | PairConstructionError::RightRecordLength { .. } => {
                observer.invalid_reads += 1;
            }
            PairConstructionError::BothRecordLengths { .. } => observer.invalid_reads += 2,
            PairConstructionError::LeftHeaderClaimsRight { .. }
            | PairConstructionError::RightHeaderClaimsLeft { .. }
            | PairConstructionError::BothHeadersContradictPositions { .. }
            | PairConstructionError::IdentifierMismatch { .. } => {}
        }

        observer.record_invalid_input(InvalidInputEvent::PairConstructionFailure {
            source: source.clone(),
            error,
            reads_seen: observer.reads_seen,
            pairs_seen: observer.pairs_seen,
            continued,
        })?;

        match self.policy {
            AdmissionPolicy::Skip => {
                if observer.should_emit_invalid_input_warning() {
                    tracing::warn!(
                        source,
                        pair_error = %error,
                        "skipping paired input that failed construction"
                    );
                } else if observer.should_emit_invalid_input_suppressed_notice() {
                    tracing::warn!("further invalid-input warnings suppressed");
                }

                Ok(())
            }

            AdmissionPolicy::Error => Err(error::constructors::pair_construction_error(
                self.source.left_input_origin(),
                source,
                error,
            )),
        }
    }
}

fn left_parser_failure<T>(
    source: &PairedSource,
    policy: AdmissionPolicy,
    observer: &mut RunObserver,
    error: ParseError,
) -> Result<T> {
    let source_label = source.input_label();

    if matches!(
        &error.kind,
        ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
    ) {
        return Err(error::constructors::left_parser_error(
            source.left_input_origin(),
            source_label,
            &policy,
            observer,
            error,
        ));
    }

    observer.record_unparsed_seen();
    observer.terminal_paired_parser_failure(MateSide::Left, &error, policy)?;

    Err(error::constructors::left_parser_error(
        source.left_input_origin(),
        source_label,
        &policy,
        observer,
        error,
    ))
}

fn right_parser_failure<T>(
    source: &PairedSource,
    policy: AdmissionPolicy,
    observer: &mut RunObserver,
    error: ParseError,
) -> Result<T> {
    if parser_failure_has_record_slot(&error) {
        observer.record_unparsed_seen();
    }

    finish_right_parser_failure(source, policy, observer, error)
}

fn finish_right_parser_failure<T>(
    source: &PairedSource,
    policy: AdmissionPolicy,
    observer: &mut RunObserver,
    error: ParseError,
) -> Result<T> {
    let source_label = source.input_label();

    if matches!(
        &error.kind,
        ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
    ) {
        return Err(error::constructors::right_parser_error(
            source.right_input_origin(),
            source_label,
            &policy,
            observer,
            error,
        ));
    }

    observer.terminal_paired_parser_failure(MateSide::Right, &error, policy)?;

    Err(error::constructors::right_parser_error(
        source.right_input_origin(),
        source_label,
        &policy,
        observer,
        error,
    ))
}

fn parser_failure_has_record_slot(error: &ParseError) -> bool {
    !matches!(
        &error.kind,
        ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
    )
}

impl<'a> Admission<'a> {
    pub(in crate::pipeline) fn new(source: &'a PairedSource, policy: AdmissionPolicy) -> Self {
        Self { source, policy }
    }

    pub(super) fn open(
        &self,
        reader: Box<dyn Read + Send>,
        mate: MateSide,
        observer: &RunObserver,
    ) -> Result<Box<dyn FastxReader>> {
        let source = self.source;
        let origin = match mate {
            MateSide::Left => source.left_input_origin(),
            MateSide::Right => source.right_input_origin(),
        };

        open_parser(reader, origin).map_err(|error| self.parser_error(mate, observer, error))
    }

    fn parser_error(
        &self,
        mate: MateSide,
        observer: &RunObserver,
        error: ParseError,
    ) -> crate::error::RunError {
        let source = self.source;
        let policy = &self.policy;

        match mate {
            MateSide::Left => error::constructors::left_parser_error(
                source.left_input_origin(),
                source.input_label(),
                policy,
                observer,
                error,
            ),

            MateSide::Right => error::constructors::right_parser_error(
                source.right_input_origin(),
                source.input_label(),
                policy,
                observer,
                error,
            ),
        }
    }

    fn unsupported(&self, mate: MateSide, format: Format) -> crate::error::RunError {
        let source = self.source;

        match mate {
            MateSide::Left => error::constructors::left_unsupported_format_error(
                source.left_input_origin(),
                source.input_label(),
                format,
            ),

            MateSide::Right => error::constructors::right_unsupported_format_error(
                source.right_input_origin(),
                source.input_label(),
                format,
            ),
        }
    }

    pub(super) fn parsed_slot<R: SlotRecord>(
        &self,
        slot: std::result::Result<R, ParseError>,
        mate: MateSide,
        observer: &mut RunObserver,
        interleaved: bool,
    ) -> Result<R> {
        match slot {
            Ok(record) if record.format() == Format::Fastq => Ok(record),

            Ok(record) => Err(self.unsupported(mate, record.format())),

            Err(error) => {
                if interleaved && parser_failure_has_record_slot(&error) {
                    observer.invalid_pairs += 1;
                }

                match mate {
                    MateSide::Left => {
                        left_parser_failure(self.source, self.policy, observer, error)
                    }

                    MateSide::Right => {
                        right_parser_failure(self.source, self.policy, observer, error)
                    }
                }
            }
        }
    }

    pub(super) fn split_slots<L: SlotRecord, R: SlotRecord>(
        &self,
        left: std::result::Result<L, ParseError>,
        right: std::result::Result<R, ParseError>,
        observer: &mut RunObserver,
    ) -> Result<(L, R)> {
        let (left, right) = match (left, right) {
            (Ok(l), Ok(r)) if l.format() == Format::Fastq && r.format() == Format::Fastq => {
                observer.record_pair(l.sequence_len(), r.sequence_len());
                return Ok((l, r));
            }
            slots => slots,
        };
        observer.pairs_seen += 1;

        let (left, right) = match (left, right) {
            (Ok(record), Err(error)) if record.format() != Format::Fastq => {
                if parser_failure_has_record_slot(&error) {
                    observer.invalid_pairs += 1;
                }

                return right_parser_failure(self.source, self.policy, observer, error);
            }

            slots => slots,
        };

        let left = self.classify_left(left, observer)?;
        let (left, right) = match (left, right) {
            (MateSlot::UnequalLengths(error), Ok(record)) if record.format() != Format::Fastq => {
                observer.invalid_pairs += 1;
                observer.terminal_paired_parser_failure(MateSide::Left, &error, self.policy)?;

                return Err(self.parser_error(MateSide::Left, observer, error));
            }

            slots => slots,
        };

        let right = self.classify_right(right, &left, observer)?;

        if matches!(left, MateSlot::UnequalLengths(_))
            || matches!(right, MateSlot::UnequalLengths(_))
        {
            observer.invalid_pairs += 1;
        }

        let left = match left {
            MateSlot::Fastq(record) => record,

            MateSlot::UnequalLengths(error) => {
                observer.terminal_paired_parser_failure(MateSide::Left, &error, self.policy)?;

                if let MateSlot::UnequalLengths(error) = &right {
                    observer.terminal_paired_parser_failure(MateSide::Right, error, self.policy)?;
                }

                return Err(self.parser_error(MateSide::Left, observer, error));
            }
        };

        let right = match right {
            MateSlot::Fastq(record) => record,

            MateSlot::UnequalLengths(error) => {
                return finish_right_parser_failure(self.source, self.policy, observer, error);
            }
        };

        Ok((left, right))
    }

    fn classify_left<R: SlotRecord>(
        &self,
        left: std::result::Result<R, ParseError>,
        observer: &mut RunObserver,
    ) -> Result<MateSlot<R>> {
        match left {
            Ok(record) if record.format() == Format::Fastq => {
                observer.record_seen(record.sequence_len());

                Ok(MateSlot::Fastq(record))
            }

            Ok(record) => Err(self.unsupported(MateSide::Left, record.format())),

            Err(error) if error.kind == ParseErrorKind::UnequalLengths => {
                observer.record_unparsed_seen();

                Ok(MateSlot::UnequalLengths(error))
            }

            Err(error) => left_parser_failure(self.source, self.policy, observer, error),
        }
    }

    fn classify_right<R: SlotRecord>(
        &self,
        right: std::result::Result<R, ParseError>,
        left: &MateSlot<impl SlotRecord>,
        observer: &mut RunObserver,
    ) -> Result<MateSlot<R>> {
        match right {
            Ok(record) if record.format() == Format::Fastq => {
                observer.record_seen(record.sequence_len());

                Ok(MateSlot::Fastq(record))
            }

            Ok(record) => Err(self.unsupported(MateSide::Right, record.format())),

            Err(error) if error.kind == ParseErrorKind::UnequalLengths => {
                observer.record_unparsed_seen();

                Ok(MateSlot::UnequalLengths(error))
            }

            Err(error) => {
                let has_slot = parser_failure_has_record_slot(&error);

                if matches!(left, MateSlot::UnequalLengths(_)) || has_slot {
                    observer.invalid_pairs += 1;
                }

                if has_slot {
                    observer.record_unparsed_seen();
                }

                if let MateSlot::UnequalLengths(error) = left {
                    observer.terminal_paired_parser_failure(MateSide::Left, error, self.policy)?;
                }

                finish_right_parser_failure(self.source, self.policy, observer, error)
            }
        }
    }
}
