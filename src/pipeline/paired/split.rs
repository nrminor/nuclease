//! Read split streams in lockstep.

use std::io::Read;

use needletail::parser::FastxReader;

use crate::{
    control::RunControl,
    error::Result,
    observer::RunObserver,
    pipeline::{
        Run,
        paired::{Step, admission::Admission},
    },
    plan::{ActiveUnit, UnitOutput},
    record::MateSide,
};

pub(super) struct Reader {
    left: Box<dyn FastxReader>,
    right: Box<dyn FastxReader>,
}

impl Reader {
    pub(super) fn open(
        left: Box<dyn Read + Send>,
        right: Box<dyn Read + Send>,
        admission: &Admission<'_>,
        control: &RunControl,
        observer: &RunObserver,
    ) -> Result<Self> {
        let left = admission.open(left, MateSide::Left, observer)?;

        control.check()?;

        let right = admission.open(right, MateSide::Right, observer)?;

        Ok(Self { left, right })
    }

    pub(super) fn step(
        &mut self,
        admission: &Admission<'_>,
        run: &mut Run<'_>,
        observer: &mut RunObserver,
        output: &mut dyn UnitOutput,
    ) -> Result<Step> {
        run.control.check()?;

        let left = self.left.next();

        if !matches!(&left, Some(Err(_))) {
            run.control.check()?;
        }

        let right = self.right.next();

        match (left, right) {
            (None, None) => Ok(Step::Eof),

            (Some(left), None) => {
                let parsed = admission.parsed_slot(left, MateSide::Left, observer, false)?;
                admission.missing_right(&parsed, observer)?;

                Ok(Step::Continue)
            }

            (None, Some(right)) => {
                let parsed = admission.parsed_slot(right, MateSide::Right, observer, false)?;
                admission.missing_left(&parsed, observer)?;

                Ok(Step::Continue)
            }

            (Some(left), Some(right)) => {
                let (left, right) = admission.split_slots(left, right, observer)?;
                let left = admission.left_record(&left, observer)?;
                let right = admission.right_record(&right, observer)?;

                let Some(pair) = admission.admit_pair(left, right, observer)? else {
                    return Ok(Step::Continue);
                };

                run.execute(ActiveUnit::Pair(pair), observer, output)?;

                Ok(Step::Continue)
            }
        }
    }
}
