//! Paired input layout, admission and dispatch.

mod admission;
mod interleaved;
mod split;

use std::io::Read;

use crate::{
    error::{InternalError, PairedInputLayout, Result},
    observer::RunObserver,
    pipeline::{PairedSource, Run},
    plan::UnitOutput,
};

pub(super) use self::admission::Admission;

/// Constructors establish that reader layout agrees with input provenance.
pub(super) struct Input<'a> {
    source: &'a PairedSource,
    readers: Readers,
}

enum Readers {
    Split {
        left: Box<dyn Read + Send>,
        right: Box<dyn Read + Send>,
    },

    Interleaved(Box<dyn Read + Send>),
}

impl<'a> Input<'a> {
    pub(super) fn interleaved(
        reader: Box<dyn Read + Send>,
        source: &'a PairedSource,
    ) -> Result<Self> {
        Self::check_layout(source, PairedInputLayout::Interleaved)?;

        Ok(Self {
            source,
            readers: Readers::Interleaved(reader),
        })
    }

    pub(super) fn split(
        left: Box<dyn Read + Send>,
        right: Box<dyn Read + Send>,
        source: &'a PairedSource,
    ) -> Result<Self> {
        Self::check_layout(source, PairedInputLayout::Split)?;

        Ok(Self {
            source,
            readers: Readers::Split { left, right },
        })
    }

    fn check_layout(source: &PairedSource, expected: PairedInputLayout) -> Result<()> {
        if !matches!(
            (source.input_layout(), expected),
            (PairedInputLayout::Split, PairedInputLayout::Split)
                | (
                    PairedInputLayout::Interleaved,
                    PairedInputLayout::Interleaved
                )
        ) {
            return Err(InternalError::PlanInvariant {
                detail: "paired reader layout disagrees with input provenance".to_owned(),
            }
            .into());
        }

        Ok(())
    }
}

/// A skipped physical slot is not end-of-input.
enum Step {
    Continue,

    Eof,
}

pub(super) fn run(
    input: Input<'_>,
    run: &mut Run<'_>,
    observer: &mut RunObserver,
    output: &mut dyn UnitOutput,
) -> Result<()> {
    let admission = Admission::new(input.source, run.settings.on_invalid_input);

    run.control.check()?;

    match input.readers {
        Readers::Split { left, right } => {
            let mut reader = split::Reader::open(left, right, &admission, run.control, observer)?;

            while let Step::Continue = reader.step(&admission, run, observer, output)? {}
        }
        Readers::Interleaved(input) => {
            let mut reader = interleaved::Reader::open(input, &admission, observer)?;

            while let Step::Continue = reader.step(&admission, run, observer, output)? {}
        }
    }

    Ok(())
}
