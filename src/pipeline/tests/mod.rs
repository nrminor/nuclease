mod admission;
mod completion;
mod input;
mod planning;
mod split;
#[cfg(feature = "server")]
mod uploads;

use std::{
    error::Error as _,
    fs::{self, File},
    io::{self, Cursor, Read, Write as _},
    path::{Path, PathBuf},
    process::ExitCode,
};

use clap::Parser;
use color_eyre::{Result, eyre::bail};
use needletail::{
    errors::{ErrorPosition, ParseError, ParseErrorKind},
    parse_fastx_reader,
    parser::Format,
};
use tempfile::tempdir;

#[cfg(feature = "server")]
use crate::output::{OutputSettings, OutputStream};

use crate::{
    cli::Cli,
    config::{AdmissionPolicy, ProcessingContext, ProcessingSettings},
    control::RunControl,
    ena::Accession,
    error::{EnaContentProblem, IndeterminateInputError, IoError, MalformedInputError, RunError},
    filter::{
        MinLengthFilter,
        minimizer::{MinimizerFilter, SelectionPolicy},
    },
    observer::{InvalidInputEvent, InvalidInputReport, RunObserver},
    output::{OutputArgs, OutputEncoding, OutputFormat},
    pipeline::{
        Input, InputOrigin, PairedEndContext, PairedSource, Run, RunConfig, SingleEndContext,
        SingleSource, build_plan, paired, record_sort_completion,
        single::{self, single_parser_failure},
    },
    plan::{ActiveUnit, BuildPlan, ExecutablePlan, Execute, ExecutionOutcome, Plan, ReadSetStats},
    record::{MateSide, RecordPair, RecordView},
    report::RunLayout,
    sort::{SortConfig, SortResources},
};

fn test_cli() -> Cli {
    Cli {
        #[cfg(feature = "server")]
        command: None,
        index_kmer_length: None,
        index_window_size: None,
        save_enrich_index: None,
        save_deplete_index: None,
        enrich_index: None,
        deplete_index: None,
        ena: None,
        input: None,
        paired: false,
        in1: None,
        in2: None,
        processing: ProcessingSettings::default(),
        sorting: crate::cli::SortArgs::default(),
        split: crate::cli::SplitArgs::default(),
        output_format: OutputFormat::Fastq,
        output_encoding: None,
        out: None,
        out1: None,
        out2: None,
        progress_every: 1_234,
        summary: None,
        invalid_input_report: None,
        verbose: 0,
        quiet: 0,
    }
}

fn write_fixture(path: &Path, bytes: &[u8]) -> Result<()> {
    let mut file = File::create(path)?;
    file.write_all(bytes)?;
    Ok(())
}
