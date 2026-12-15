//! Keep the left mate alive while borrowing the right from the same parser.

use std::io::Read;

use needletail::parser::FastxReader;

use crate::{
    error::Result,
    observer::RunObserver,
    pipeline::{
        Run,
        paired::{Step, admission::Admission},
    },
    plan::{ActiveUnit, UnitOutput},
    record::{MateSide, RecordView},
};

#[derive(Default)]
pub(super) struct LeftBuffer {
    header: Vec<u8>,
    sequence: Vec<u8>,
    quality: Vec<u8>,
}

impl LeftBuffer {
    pub(super) fn copy_from<'buffer>(
        &'buffer mut self,
        header: &[u8],
        sequence: &[u8],
        quality: &[u8],
    ) -> RecordView<'buffer> {
        self.header.clear();
        self.sequence.clear();
        self.quality.clear();

        self.header.extend_from_slice(header);
        self.sequence.extend_from_slice(sequence);
        self.quality.extend_from_slice(quality);

        RecordView::new(&self.header, &self.sequence, &self.quality)
    }
}

pub(super) struct Reader {
    parser: Box<dyn FastxReader>,
    left_buffer: LeftBuffer,
}

impl Reader {
    pub(super) fn open(
        input: Box<dyn Read + Send>,
        admission: &Admission<'_>,
        observer: &RunObserver,
    ) -> Result<Self> {
        let parser = admission.open(input, MateSide::Left, observer)?;

        Ok(Self {
            parser,
            left_buffer: LeftBuffer::default(),
        })
    }

    pub(super) fn step(
        &mut self,
        admission: &Admission<'_>,
        run: &mut Run<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<Step> {
        run.control.check()?;

        let Some(left) = self.parser.next() else {
            return Ok(Step::Eof);
        };

        let parsed_left = admission.parsed_slot(left, MateSide::Left, observer, true)?;
        let left = admission.buffered_left_record(&parsed_left, observer, &mut self.left_buffer)?;

        observer.record_seen(left.into_record().sequence().len());
        run.control.check()?;

        let Some(right) = self.parser.next() else {
            admission.missing_right_record(left, observer)?;

            return Ok(Step::Eof);
        };

        observer.pairs_seen += 1;

        let parsed_right = admission.parsed_slot(right, MateSide::Right, observer, true)?;
        observer.record_seen(parsed_right.raw_seq().len());

        let right = admission.right_record(&parsed_right, observer)?;

        let Some(pair) = admission.admit_pair(left, right, observer)? else {
            return Ok(Step::Continue);
        };

        run.execute(ActiveUnit::Pair(pair), observer, output)?;

        Ok(Step::Continue)
    }
}
