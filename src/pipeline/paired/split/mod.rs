//! Lockstep admission for borrowed streams and concurrently parsed files.

mod parsed;

use std::io::Read;

use needletail::{
    errors::ParseError,
    parser::{FastxReader, Format, SequenceRecord},
};

use spillover_bio::SeqRecordView;

use self::parsed::Part;
use crate::{
    control::RunControl,
    error::Result,
    observer::RunObserver,
    pipeline::{
        Run,
        paired::{
            Limits, Step,
            admission::{Admission, SlotRecord},
        },
    },
    plan::{ActiveUnit, UnitOutput},
    record::{InputSource, MateSide, RecordPair, RecordView},
};

type Slot<R> = Option<std::result::Result<R, ParseError>>;
type InputSlots<'a> = (Slot<SequenceRecord<'a>>, Slot<SequenceRecord<'a>>);

fn record<'a>(input: &SeqRecordView<'a>, source: InputSource<'a>) -> RecordView<'a> {
    RecordView::new(input.name(), input.sequence(), input.quality()).with_source(source)
}

enum Edge<'a> {
    Present(RecordView<'a>),
    Unsupported(Format),
}

impl SlotRecord for Edge<'_> {
    fn format(&self) -> Format {
        match self {
            Self::Present(_) => Format::Fastq,
            Self::Unsupported(format) => *format,
        }
    }

    fn sequence_len(&self) -> usize {
        match self {
            Self::Present(record) => record.sequence().len(),
            Self::Unsupported(_) => 0,
        }
    }
}

fn edge<'a>(part: Part<'a>, source: InputSource<'a>) -> Result<Slot<Edge<'a>>> {
    Ok(match part {
        Part::Eof => None,
        Part::Error(error) => Some(Err(error)),
        Part::Unsupported(format) => Some(Ok(Edge::Unsupported(format))),
        Part::Records(rows) => Some(Ok(Edge::Present(record(&rows.get(0)?, source)))),
    })
}

impl Admission<'_> {
    fn finish_slot(
        &self,
        left: Part<'_>,
        right: Part<'_>,
        observer: &mut RunObserver,
    ) -> Result<()> {
        let source = self.source.input_source();
        let (slot, mate) = match (edge(left, source)?, edge(right, source)?) {
            (Some(l), Some(r)) => {
                return self.split_slots(l, r, observer).map(|_| ());
            }
            (Some(l), None) => (l, MateSide::Left),
            (None, Some(r)) => (r, MateSide::Right),
            (None, None) => return Ok(()),
        };
        let Edge::Present(view) = self.parsed_slot(slot, mate, observer, false)? else {
            return Err(crate::error::InternalError::PlanInvariant {
                detail: "unsupported mate passed admission".into(),
            }
            .into());
        };
        observer.record_seen(view.sequence().len());
        match mate {
            MateSide::Left => self.missing_right_record(view.into(), observer),
            MateSide::Right => self.missing_left_record(view.into(), observer),
        }
    }
}

pub(super) struct Reader<'a> {
    left: Box<dyn FastxReader>,
    right: Box<dyn FastxReader>,
    admission: &'a Admission<'a>,
}

impl<'a> Reader<'a> {
    pub(super) fn open(
        (left, right): (Box<dyn Read + Send>, Box<dyn Read + Send>),
        admission: &'a Admission<'a>,
        control: &RunControl,
        observer: &RunObserver,
    ) -> Result<Self> {
        let left = admission.open(left, MateSide::Left, observer)?;

        control.check()?;

        let right = admission.open(right, MateSide::Right, observer)?;

        Ok(Self {
            left,
            right,
            admission,
        })
    }

    pub(super) fn step(
        &mut self,
        run: &mut Run<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<Step> {
        let admission = self.admission;
        let slots = self.next_slots(run.control)?;
        admission.handle(slots, run, observer, output)
    }

    /// If setup fails before either parser advances, use the original serial loop.
    pub(super) fn try_parallel(
        &mut self,
        limits: &Limits,
        run: &mut Run<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<bool> {
        let Some(mut parallel) = run.plan.parallel(limits.workers)? else {
            return Ok(false);
        };
        let admission = self.admission;
        let source = admission.source.input_source();
        let control = run.control;
        let progress = &mut run.progress;
        let mut report = |observer: &RunObserver| {
            if let Some(progress) = progress.as_deref_mut() {
                progress.maybe_report(observer);
            }
        };
        parsed::read(
            limits.buffers,
            self.left.as_mut(),
            self.right.as_mut(),
            |l, r| {
                control.check()?;
                let (Part::Records(r1), Part::Records(r2)) = (&l, &r) else {
                    return admission.finish_slot(l, r, observer);
                };

                let mut pairs = Vec::with_capacity(r1.len());
                for index in 0..r1.len() {
                    let left = record(&r1.get(index)?, source);
                    let right = record(&r2.get(index)?, source);
                    match RecordPair::try_new(left.into(), right.into()) {
                        Ok(pair) => pairs.push(pair),
                        Err(error) => {
                            parallel.execute(&pairs, observer, output, &mut report)?;
                            pairs.clear();
                            control.check()?;
                            observer.record_pair(left.sequence().len(), right.sequence().len());
                            admission.invalid_pair(error, observer)?;
                        }
                    }
                }
                parallel.execute(&pairs, observer, output, &mut report)
            },
        )
    }

    fn next_slots(&mut self, control: &RunControl) -> Result<InputSlots<'_>> {
        control.check()?;

        let left = self.left.next();

        if !matches!(&left, Some(Err(_))) {
            control.check()?;
        }

        Ok((left, self.right.next()))
    }
}

impl Admission<'_> {
    fn handle(
        &self,
        (left, right): InputSlots<'_>,
        run: &mut Run<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<Step> {
        match (left, right) {
            (None, None) => Ok(Step::Eof),

            (Some(left), None) => {
                let parsed = self.parsed_slot(left, MateSide::Left, observer, false)?;
                self.missing_right(&parsed, observer)?;

                Ok(Step::Continue)
            }

            (None, Some(right)) => {
                let parsed = self.parsed_slot(right, MateSide::Right, observer, false)?;
                self.missing_left(&parsed, observer)?;

                Ok(Step::Continue)
            }

            (Some(left), Some(right)) => {
                let (left, right) = self.split_slots(left, right, observer)?;
                let left = self.left_record(&left, observer)?;
                let right = self.right_record(&right, observer)?;

                let Some(pair) = self.admit_pair(left, right, observer)? else {
                    return Ok(Step::Continue);
                };

                run.execute(ActiveUnit::Pair(pair), observer, output)?;

                Ok(Step::Continue)
            }
        }
    }
}
