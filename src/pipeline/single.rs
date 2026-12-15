//! Admission and processing for a single input stream.

use needletail::{
    errors::{ParseError, ParseErrorKind},
    parser::{FastxReader, Format, SequenceRecord},
};

use crate::{
    config::AdmissionPolicy,
    error::{self, Result},
    observer::{InvalidInputEvent, RunObserver},
    pipeline::{Run, SingleSource, open_parser},
    plan::{ActiveUnit, UnitOutput},
    record::RecordView,
};

pub(super) struct Admission<'a> {
    source: &'a SingleSource,
    policy: AdmissionPolicy,
}

impl<'source> Admission<'source> {
    pub(super) fn new(source: &'source SingleSource, policy: AdmissionPolicy) -> Self {
        Self { source, policy }
    }

    fn open(
        &self,
        reader: Box<dyn std::io::Read + Send>,
        observer: &RunObserver,
    ) -> Result<Box<dyn FastxReader>> {
        open_parser(reader, self.source.input_origin()).map_err(|error| {
            error::constructors::single_parser_error(
                self.source.input_origin(),
                self.source.input_label(),
                &self.policy,
                observer,
                error,
            )
        })
    }

    pub(super) fn admit_record<'record>(
        &self,
        record: RecordView<'record>,
        observer: &mut RunObserver,
    ) -> Result<Option<RecordView<'record>>> {
        if record.sequence().len() == record.quality().len() {
            return Ok(Some(record));
        }

        self.record_length_mismatch(record, observer)?;

        match self.policy {
            AdmissionPolicy::Error => Err(error::constructors::record_length_error(record, None)),

            AdmissionPolicy::Skip => {
                Self::warn_length_mismatch(record, observer);

                Ok(None)
            }
        }
    }

    fn record_length_mismatch(
        &self,
        record: RecordView<'_>,
        observer: &mut RunObserver,
    ) -> Result<()> {
        observer.invalid_reads += 1;
        observer.record_invalid_input(InvalidInputEvent::SequenceQualityLengthMismatch {
            source: record.source_display(),
            mate: None,
            header: String::from_utf8_lossy(record.header()).into_owned(),
            sequence_len: record.sequence().len(),
            quality_len: record.quality().len(),
            reads_seen: observer.reads_seen,
            pairs_seen: None,
            continued: self.policy == AdmissionPolicy::Skip,
        })?;

        Ok(())
    }

    fn warn_length_mismatch(record: RecordView<'_>, observer: &mut RunObserver) {
        if observer.should_emit_invalid_input_warning() {
            tracing::warn!(
                source = %record.source_display(),
                mate = "single",
                header = %String::from_utf8_lossy(record.header()),
                sequence_len = record.sequence().len(),
                quality_len = record.quality().len(),
                "skipping input record with mismatched sequence and quality lengths"
            );
        } else if observer.should_emit_invalid_input_suppressed_notice() {
            tracing::warn!("further invalid-input warnings suppressed");
        }
    }
}

impl Admission<'_> {
    pub(super) fn single<'record>(
        &'record self,
        parsed_record: &'record SequenceRecord<'_>,
        observer: &mut RunObserver,
    ) -> Result<Option<RecordView<'record>>> {
        let sequence = parsed_record.raw_seq();
        let quality = parsed_record.qual().ok_or_else(|| {
            error::constructors::missing_single_quality_error(
                self.source.input_origin(),
                self.source.input_label(),
                observer,
            )
        })?;

        let record = RecordView::new(parsed_record.id(), sequence, quality)
            .with_source(self.source.input_source());

        observer.record_seen(sequence.len());

        self.admit_record(record, observer)
    }
}

pub(super) fn single_parser_failure<T>(
    source: &SingleSource,
    policy: AdmissionPolicy,
    observer: &mut RunObserver,
    error: ParseError,
) -> Result<T> {
    let source_label = source.input_label();

    if matches!(
        &error.kind,
        ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
    ) {
        return Err(error::constructors::single_parser_error(
            source.input_origin(),
            source_label,
            &policy,
            observer,
            error,
        ));
    }

    observer.record_unparsed_seen();
    observer.terminal_single_parser_failure(&error, policy)?;

    Err(error::constructors::single_parser_error(
        source.input_origin(),
        source_label,
        &policy,
        observer,
        error,
    ))
}

pub(super) struct Input<'a> {
    source: &'a SingleSource,
    reader: Box<dyn std::io::Read + Send>,
}

impl<'a> Input<'a> {
    pub(super) fn new(reader: Box<dyn std::io::Read + Send>, source: &'a SingleSource) -> Self {
        Self { source, reader }
    }
}

pub(super) fn run(
    input: Input<'_>,
    run: &mut Run<'_>,
    observer: &mut RunObserver,
    output: &mut dyn UnitOutput,
) -> Result<()> {
    let Input { source, reader } = input;

    let admission = Admission::new(source, run.settings.on_invalid_input);

    run.control.check()?;

    let mut parser = admission.open(reader, observer)?;

    loop {
        run.control.check()?;

        let Some(next_record) = parser.next() else {
            return Ok(());
        };

        let parsed = match next_record {
            Ok(record) if record.format() == Format::Fastq => record,
            Ok(record) => {
                return Err(error::constructors::single_unsupported_format_error(
                    source.input_origin(),
                    source.input_label(),
                    record.format(),
                ));
            }
            Err(error) => {
                return single_parser_failure(
                    source,
                    run.settings.on_invalid_input,
                    observer,
                    error,
                );
            }
        };

        let Some(record) = admission.single(&parsed, observer)? else {
            continue;
        };

        run.execute(ActiveUnit::Single(record), observer, output)?;
    }
}
