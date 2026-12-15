//! Reproducible local Nuclease CLI comparisons.
// Adapted from pairasm-benches (MIT), copyright (c) 2025 Nicholas Minor.

mod data;
mod report;
mod run;

use std::{num::NonZeroU32, path::PathBuf};

use clap::{Parser, Subcommand};
use color_eyre::eyre::{Result, WrapErr, ensure};

use crate::run::Run;

const EXAMPLES: &str = "\
From the repository root:
  mise run bench -- fetch
  mise run build-release
  mise run bench -- run --before target/release/nuclease
  mise run bench -- run --before <old> --after <new> --out benches/runs/comparison.json
  mise run bench -- report benches/runs/comparison.json

Only fetch needs curl and ENA access (about 114 MB on a fresh cache).
Benchmark data and results in benches/data and benches/runs are ignored.";

/// Benchmark Nuclease with verified local FASTQ pairs.
#[derive(Parser)]
#[command(after_help = EXAMPLES)]
struct Cli {
    /// Location of raw/ and subset/ caches.
    #[arg(long, global = true, default_value = "benches/data")]
    data_root: PathBuf,
    #[command(subcommand)]
    command: Action,
}

#[derive(Subcommand)]
enum Action {
    /// Download missing ENA inputs over HTTPS, verify them, then prepare subsets.
    Fetch,
    /// Prepare or check the subsets offline using the existing cache.
    Prepare,
    /// Time merging with default filters and plain output. Check every run, including warm-ups.
    ///
    /// Use matching release builds with the v0.12.0 stage report and output semantics.
    /// Each process must reproduce the pinned FASTQ and the baseline's non-timing summary.
    /// Compare binaries in one invocation so both read identical compressed bytes.
    Run {
        /// Baseline Nuclease executable (release build).
        #[arg(long)]
        before: PathBuf,
        /// Candidate executable. When present, alternate the order of each measured round.
        #[arg(long)]
        after: Option<PathBuf>,
        /// Timed runs per binary and dataset after one warm-up.
        #[arg(long, default_value = "3")]
        repetitions: NonZeroU32,
        /// New result file (default: benches/runs/<unix-seconds>.json). Never overwrites.
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Reprint a saved comparison offline, without executables or FASTQs.
    Report { path: PathBuf },
}

fn main() -> Result<()> {
    color_eyre::install()?;
    let cli = Cli::parse();
    match cli.command {
        Action::Fetch | Action::Prepare => {
            for dataset in data::datasets()? {
                dataset
                    .prepare(&cli.data_root, matches!(cli.command, Action::Fetch))
                    .wrap_err_with(|| format!("preparing {}", dataset.name))?;
                println!("{}: {} verified pairs", dataset.name, dataset.pairs);
            }
        }
        Action::Run {
            before,
            after,
            repetitions,
            out,
        } => {
            if let Some(path) = &out {
                ensure!(
                    !path.try_exists()?,
                    "result already exists: {}",
                    path.display()
                );
            }
            let run = Run::collect(&cli.data_root, &before, after.as_deref(), repetitions)?;
            let path = out.unwrap_or_else(|| {
                PathBuf::from(format!("benches/runs/{}.json", run.started_unix_s))
            });
            let text = report::render(&run)?;
            let temp = data::staging_file(&path)?;
            serde_json::to_writer_pretty(temp.as_file(), &run)?;
            temp.persist_noclobber(&path)
                .wrap_err_with(|| format!("saving {}", path.display()))?;
            eprintln!("Saved {}", path.display());
            print!("{text}");
        }
        Action::Report { path } => print!("{}", report::replay(&path)?),
    }
    Ok(())
}
