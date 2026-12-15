//! Paired input layout, admission and dispatch.

mod admission;
mod interleaved;
mod split;

use std::{fs::File, io::Read};

use crate::{
    cli::SplitArgs,
    error::{InternalError, PairedInputLayout, Result},
    observer::RunObserver,
    pipeline::{PairedSource, Run},
    plan::UnitOutput,
};

pub(super) use self::admission::Admission;

/// Split-file resources. Zero workers requests ordinary lockstep execution.
pub(super) struct Limits {
    pub(super) workers: usize,
    buffers: Buffers,
}

#[derive(Clone, Copy)]
struct Buffers {
    depth: usize,
    bytes: usize,
    records: usize,
}

impl Limits {
    pub(super) fn resolve(args: SplitArgs, available: usize) -> Self {
        // Count both scoped readers and the caller in the pipeline ceiling.
        let threads = args.pipeline_threads.map_or_else(
            || (available / 2).min(7),
            |limit| limit.get().min(available),
        );
        Self {
            workers: threads.saturating_sub(3),
            buffers: Buffers {
                depth: args.read_buffers.map_or(2, usize::from),
                bytes: args.read_buffer_mib.map_or(2, usize::from) * 1024 * 1024,
                records: args.read_buffer_records.map_or(4096, usize::from),
            },
        }
    }
}

/// Constructors establish that reader layout agrees with input provenance.
pub(super) struct Input<'a> {
    source: &'a PairedSource,
    readers: Readers,
}

enum Readers {
    Split {
        limits: Option<Limits>,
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
            readers: Readers::Split {
                left,
                right,
                limits: None,
            },
        })
    }

    pub(super) fn files(
        left: File,
        right: File,
        source: &'a PairedSource,
        limits: Limits,
    ) -> Result<Self> {
        Self::check_layout(source, PairedInputLayout::Split)?;
        let regular_files = left.metadata().is_ok_and(|m| m.is_file())
            && right.metadata().is_ok_and(|m| m.is_file());
        Ok(Self {
            source,
            readers: Readers::Split {
                left: Box::new(left),
                right: Box::new(right),
                limits: (regular_files && limits.workers > 0).then_some(limits),
            },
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
        Readers::Split {
            left,
            right,
            limits,
        } => {
            let mut reader = split::Reader::open((left, right), &admission, run.control, observer)?;
            if let Some(limits) = limits
                && reader.try_parallel(&limits, run, observer, output)?
            {
                return Ok(());
            }

            while let Step::Continue = reader.step(run, observer, output)? {}
        }
        Readers::Interleaved(input) => {
            let mut reader = interleaved::Reader::open(input, &admission, observer)?;

            while let Step::Continue = reader.step(&admission, run, observer, output)? {}
        }
    }

    Ok(())
}
