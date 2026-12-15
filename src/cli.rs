//! Command-line interface and ingress selection types.

use std::{
    io::{self, IsTerminal},
    num::NonZeroUsize,
    path::PathBuf,
};

use clap::{
    ArgAction, ArgGroup, Args, Parser,
    builder::{
        Styles,
        styling::{AnsiColor, Effects},
    },
};
use tracing::level_filters::LevelFilter;
use tracing_subscriber::EnvFilter;

use crate::{
    config::ProcessingSettings,
    ena::Accession,
    error::{InternalError, Result, UsageError},
    output::{OutputArgs, OutputEncoding, OutputFormat},
    progress::ProgressMode,
    sort::{SortResources, SpillCompression},
};

pub const INFO: &str = r"
   ▄     ▄   ▄█▄    █     ▄███▄   ██      ▄▄▄▄▄   ▄███▄   
    █     █  █▀ ▀▄  █     █▀   ▀  █ █    █     ▀▄ █▀   ▀  
██   █ █   █ █   ▀  █     ██▄▄    █▄▄█ ▄  ▀▀▀▀▄   ██▄▄    
█ █  █ █   █ █▄  ▄▀ ███▄  █▄   ▄▀ █  █  ▀▄▄▄▄▀    █▄   ▄▀ 
█  █ █ █▄ ▄█ ▀███▀      ▀ ▀███▀      █            ▀███▀   
█   ██  ▀▀▀                         █                     
                                   ▀                      
=========================================================

`nuclease` is a fast and resource-frugal sequencing read preprocessor. It streams local or ENA FASTQ through a processing plan and emits cleaned FASTQ/FASTA for downstream tools. It starts with sensible defaults that users can override with additional flags when stricter filtering or transformation is needed.
";

const AFTER_HELP: &str = "\
Examples:
  nuclease --in reads.fastq.gz > cleaned.fastq

  nuclease --in reads.fastq.gz --passthrough > validated.fastq

  nuclease --in1 reads_1.fastq.gz --in2 reads_2.fastq.gz \
    --out1 cleaned_1.fastq.gz --out2 cleaned_2.fastq.gz

  nuclease --in reads.interleaved.fastq.gz --paired --out cleaned.interleaved.fastq.gz

  nuclease --ena SRR35939766 --summary run-summary.json > cleaned.fastq

  nuclease --in reads.fastq.gz --trim-min-q 20 --min-length 75 --min-entropy 1.2 \
    > stricter.fastq

  nuclease --in reads.fastq.gz | sourmash scripts singlesketch - --output reads.sig
";

pub const STYLES: Styles = Styles::styled()
    .header(AnsiColor::Blue.on_default().effects(Effects::BOLD))
    .usage(AnsiColor::Blue.on_default().effects(Effects::BOLD))
    .literal(AnsiColor::Cyan.on_default().effects(Effects::BOLD))
    .placeholder(AnsiColor::Cyan.on_default())
    .error(AnsiColor::Red.on_default().effects(Effects::BOLD))
    .valid(AnsiColor::Green.on_default().effects(Effects::BOLD))
    .invalid(AnsiColor::Yellow.on_default().effects(Effects::BOLD));

/// Optional commands available in a server-enabled build.
#[cfg(feature = "server")]
#[derive(Clone, Debug, clap::Subcommand)]
pub(crate) enum Command {
    /// Serve uploaded FASTQ over HTTP; authentication and TLS belong at the reverse proxy.
    Server(crate::server::ServerArgs),
}

/// Rendering and logging policy derived from `-v`/`-q` flags and terminal capabilities.
pub(crate) struct UiPolicy {
    /// Maximum tracing level to emit, or `None` when tracing should stay disabled.
    pub log_level: Option<LevelFilter>,
    /// Whether to print the final human-readable summary.
    pub show_summary: bool,
    /// Progress rendering mode to use during long-running work.
    pub progress_mode: ProgressMode,
}

/// Top-level CLI arguments for `nuclease`.
#[derive(Clone, Debug, Parser)]
#[command(
    name = "nuclease",
    version,
    about = INFO,
    styles = STYLES,
    after_help = AFTER_HELP,
    arg_required_else_help = true,
    override_usage = "nuclease [OPTIONS] (--ena <ENA> | --in <INPUT> | --in1 <IN1>)",
)]
#[command(group(
    ArgGroup::new("ingress")
        .required(true)
        .args(["ena", "input", "in1"])
))]
#[command(group(ArgGroup::new("set_operations").multiple(true).args(["sort", "dedup"]))) ]
#[cfg_attr(
    feature = "server",
    command(subcommand_negates_reqs = true, args_conflicts_with_subcommands = true)
)]
pub struct Cli {
    /// Run an optional service instead of ordinary command-line processing.
    #[cfg(feature = "server")]
    #[command(subcommand)]
    pub(crate) command: Option<Command>,

    /// Enrichment source: a Deacon index or FASTA/FASTQ reference (optionally compressed).
    #[arg(long, conflicts_with = "passthrough", help_heading = "Selection")]
    pub enrich_index: Option<PathBuf>,
    /// Depletion source: a Deacon index or FASTA/FASTQ reference (optionally compressed).
    #[arg(long, conflicts_with = "passthrough", help_heading = "Selection")]
    pub deplete_index: Option<PathBuf>,
    /// K-mer length for reference construction (default 31; prebuilt indexes keep their settings).
    #[arg(long, help_heading = "Index construction")]
    pub index_kmer_length: Option<u8>,
    /// Minimizer window size for reference construction (default 15).
    #[arg(long, help_heading = "Index construction")]
    pub index_window_size: Option<u8>,
    /// Save the constructed enrichment index; without PATH, append `.k<K>.w<W>.idx` to the reference path.
    #[arg(
        long,
        requires = "enrich_index",
        value_name = "PATH",
        help_heading = "Index construction"
    )]
    #[expect(
        clippy::option_option,
        reason = "Clap distinguishes absent, bare, and valued save flags"
    )]
    pub save_enrich_index: Option<Option<PathBuf>>,
    /// Save the constructed depletion index; without PATH, append `.k<K>.w<W>.idx` to the reference path.
    #[arg(
        long,
        requires = "deplete_index",
        value_name = "PATH",
        help_heading = "Index construction"
    )]
    #[expect(
        clippy::option_option,
        reason = "Clap distinguishes absent, bare, and valued save flags"
    )]
    pub save_deplete_index: Option<Option<PathBuf>>,
    /// ENA run accession to resolve and stream.
    #[arg(
        long,
        conflicts_with_all = ["input", "in1", "in2", "paired"],
        help_heading = "Inputs",
        help = "ENA run accession to resolve and stream",
        long_help = "\
Stream the FASTQ files for an ENA run accession without downloading them first. \
Nuclease validates the files against ENA's catalogue, resumes interrupted transfers when safe, \
and verifies files that are read to completion. Use -v to show reconnects."
    )]
    pub ena: Option<Accession>,

    /// Local FASTQ input. Treated as single-end unless `--paired` is also passed.
    #[arg(
        long = "in",
        conflicts_with_all = ["ena", "in1", "in2"],
        help_heading = "Inputs",
        help = "Local FASTQ input"
    )]
    pub input: Option<PathBuf>,

    /// Treat `--in` as interleaved paired-end FASTQ.
    #[arg(
        long,
        requires = "input",
        conflicts_with_all = ["ena", "in1", "in2"],
        help_heading = "Inputs",
        help = "Treat --in as interleaved paired-end FASTQ"
    )]
    pub paired: bool,

    /// Local FASTQ input for split paired read 1.
    #[arg(
        long,
        requires = "in2",
        conflicts_with_all = ["ena", "input"],
        help_heading = "Inputs",
        help = "Local FASTQ input for split paired read 1"
    )]
    pub in1: Option<PathBuf>,

    /// Local FASTQ input for split paired read 2.
    #[arg(
        long,
        requires = "in1",
        conflicts_with_all = ["ena", "input"],
        help_heading = "Inputs",
        help = "Local FASTQ input for split paired read 2"
    )]
    pub in2: Option<PathBuf>,

    /// Scientific processing settings.
    #[command(flatten)]
    pub processing: ProcessingSettings,

    /// Whole-read-set sorting resource controls.
    #[command(flatten)]
    pub sorting: SortArgs,

    /// Split-file pipeline resources.
    #[command(flatten)]
    pub split: SplitArgs,

    /// Output record format.
    #[arg(
        long,
        value_enum,
        default_value_t = OutputFormat::Fastq,
        help_heading = "Outputs",
        help = "Output record format"
    )]
    pub output_format: OutputFormat,

    /// Output encoding.
    #[arg(
        long,
        value_enum,
        help_heading = "Outputs",
        help = "Output encoding (defaults to gzip for .gz outputs, otherwise plain)"
    )]
    pub output_encoding: Option<OutputEncoding>,

    /// Write the run's natural single output stream to this path.
    #[arg(
        long,
        conflicts_with_all = ["out1", "out2"],
        help_heading = "Outputs",
        help = "Write the natural single output stream to this file"
    )]
    pub out: Option<PathBuf>,

    /// First output path for split paired output.
    #[arg(
        long,
        requires = "out2",
        conflicts_with = "out",
        help_heading = "Outputs",
        help = "Write paired read 1 output to this file"
    )]
    pub out1: Option<PathBuf>,

    /// Second output path for split paired output.
    #[arg(
        long,
        requires = "out1",
        conflicts_with = "out",
        help_heading = "Outputs",
        help = "Write paired read 2 output to this file"
    )]
    pub out2: Option<PathBuf>,

    /// Number of records between progress log updates.
    #[arg(
        long,
        default_value_t = 1_234,
        help_heading = "Reporting",
        help = "Reads between progress log updates"
    )]
    pub progress_every: u64,

    /// Write a JSON run summary to this path.
    #[arg(
        long,
        help_heading = "Reporting",
        help = "Write a JSON run summary to this path"
    )]
    pub summary: Option<PathBuf>,

    /// Write every record-admission failure as newline-delimited JSON to this path.
    #[arg(
        long = "invalid-input-report",
        required_if_eq("on_invalid_input", "skip"),
        help_heading = "Reporting",
        help = "Write all record-admission failures to this JSONL path; required when --on-invalid-input=skip"
    )]
    pub invalid_input_report: Option<PathBuf>,

    /// Increase tracing verbosity (`-v` = INFO, `-vv` = DEBUG, `-vvv` = TRACE).
    #[arg(short = 'v', long = "verbose", action = ArgAction::Count, help_heading = "Execution")]
    pub verbose: u8,

    /// Reduce logs and reporting (`-q` = ERROR only, `-qq` = no logs or summary, `-qqq` = fully silent).
    #[arg(short = 'q', long = "quiet", action = ArgAction::Count, help_heading = "Execution")]
    pub quiet: u8,
}

/// Per-run ceilings for the split-file pipeline, not scientific settings.
#[derive(Clone, Copy, Debug, Default, Args)]
#[group(requires = "in1", conflicts_with_all = ["input", "ena"])]
pub struct SplitArgs {
    /// Pipeline thread ceiling, including readers and caller. Defaults to half the available
    /// CPUs rounded down, capped at 7. Never exceeds available CPUs. Below 4 runs serially.
    ///
    /// Only regular split files and independent plans can run in parallel.
    /// Use 1 to disable parallel read-ahead. A reader parsing a large record
    /// can delay cancellation until it finishes that record.
    #[arg(long, help_heading = "Split files", value_name = "N")]
    pub pipeline_threads: Option<NonZeroUsize>,

    /// Parallel input only: recycled buffers per file (1–8, default 2).
    #[arg(long, help_heading = "Split files", value_name = "N",
        value_parser = clap::value_parser!(u8).range(1..=8))]
    pub read_buffers: Option<u8>,

    /// Parallel input only: ordinary payload per buffer in MiB (1–64, default 2).
    ///
    /// This is not a memory limit. Parser storage, temporary copies of oversized
    /// records and computation scratch are separate.
    #[arg(long, help_heading = "Split files", value_name = "MIB",
        value_parser = clap::value_parser!(u8).range(1..=64))]
    pub read_buffer_mib: Option<u8>,

    /// Parallel input only: records per buffer (1–65535, default 4096).
    #[arg(long, help_heading = "Split files", value_name = "N",
        value_parser = clap::value_parser!(u16).range(1..))]
    pub read_buffer_records: Option<u16>,
}

/// Resource overrides for explicitly requested whole-read-set operations.
#[derive(Clone, Debug, Default, Eq, PartialEq, Args)]
pub struct SortArgs {
    /// Modeled sorting memory budget in MiB (default 1024), not a process-RSS cap.
    #[arg(long = "sort-memory-mib", requires = "set_operations", value_parser = parse_sort_memory_mib,
        help_heading = "Sorting", value_name = "MIB")]
    pub memory_mib: Option<usize>,

    /// Directory for sorting spill files (default: upstream temporary directory).
    #[arg(
        long = "sort-temp-dir",
        requires = "set_operations",
        help_heading = "Sorting",
        value_name = "PATH"
    )]
    pub temp_dir: Option<PathBuf>,

    /// Compression for temporary sort runs only (default: zstd). Does not affect output encoding.
    #[arg(
        long = "sort-spill-compression",
        requires = "set_operations",
        value_enum,
        help_heading = "Sorting",
        value_name = "CODEC"
    )]
    pub spill_compression: Option<SpillCompression>,
}

fn parse_sort_memory_mib(value: &str) -> std::result::Result<usize, String> {
    let mib = value
        .parse::<usize>()
        .map_err(|_| "sorting memory must be a positive integer in MiB".to_owned())?;
    if mib == 0 || mib.checked_mul(1024 * 1024).is_none() {
        return Err(
            "sorting memory must be positive and fit in the platform byte limit".to_owned(),
        );
    }
    Ok(mib)
}

/// Abstract ingress choice selected by the user before opening concrete readers.
#[derive(Clone, Debug)]
pub enum Ingress {
    /// ENA-backed ingress driven by a validated run accession.
    Ena { accession: Accession },
    /// Local single-end FASTQ ingress.
    LocalSingle { fastq: PathBuf },
    /// Local interleaved paired-end FASTQ ingress.
    LocalInterleavedPaired { fastq: PathBuf },
    /// Local split paired-end FASTQ ingress.
    LocalSplitPaired { r1: PathBuf, r2: PathBuf },
}

impl Cli {
    /// Initialize stderr-backed tracing using the selected verbosity and any `RUST_LOG` override.
    pub fn init_tracing(&self) -> Result<()> {
        let Some(level) = self.ui_policy().log_level else {
            return Ok(());
        };

        let filter = EnvFilter::builder()
            .with_default_directive(level.into())
            .from_env_lossy();

        tracing_subscriber::fmt()
            .with_env_filter(filter)
            .with_writer(io::stderr)
            .log_internal_errors(false)
            .try_init()
            .map_err(|source| InternalError::Tracing { source }.into())
    }

    /// Derive logging, summary, and progress behavior from quiet/verbose flags and terminal state.
    pub fn ui_policy(&self) -> UiPolicy {
        let stderr_is_tty = io::stderr().is_terminal();

        let (log_level, show_summary, show_progress) = match self.quiet {
            0 => (
                Some(match self.verbose {
                    0 => LevelFilter::WARN,
                    1 => LevelFilter::INFO,
                    2 => LevelFilter::DEBUG,
                    _ => LevelFilter::TRACE,
                }),
                true,
                true,
            ),
            1 => (Some(LevelFilter::ERROR), true, true),
            2 => (None, false, true),
            _ => (None, false, false),
        };

        let progress_mode = if !show_progress {
            ProgressMode::Off
        } else if stderr_is_tty {
            ProgressMode::Live
        } else {
            ProgressMode::Plain
        };

        UiPolicy {
            log_level,
            show_summary,
            progress_mode,
        }
    }

    /// Resolve mutually exclusive ingress arguments into a typed ingress choice.
    ///
    /// # Errors
    ///
    /// Returns an error when the CLI-selected ingress arguments do not describe a supported
    /// combination.
    pub fn ingress(&self) -> Result<Ingress> {
        match (&self.ena, &self.input, &self.in1, &self.in2, self.paired) {
            (Some(accession), None, None, None, false) => Ok(Ingress::Ena {
                accession: accession.clone(),
            }),
            (None, Some(input), None, None, true) => Ok(Ingress::LocalInterleavedPaired {
                fastq: input.clone(),
            }),
            (None, Some(input), None, None, false) => Ok(Ingress::LocalSingle {
                fastq: input.clone(),
            }),
            (None, None, Some(in1), Some(in2), _) => Ok(Ingress::LocalSplitPaired {
                r1: in1.clone(),
                r2: in2.clone(),
            }),
            _ => Err(InternalError::CliInvariant {
                detail: "ingress arguments violated Clap's requires/conflicts contract".to_owned(),
            }
            .into()),
        }
    }

    /// Resolve storage overrides only when the plan calls for a sort.
    pub(crate) fn sort_resources(&self) -> Result<Option<SortResources>> {
        if !self.processing.sort && !self.processing.dedup {
            return if self.sorting == SortArgs::default() {
                Ok(None)
            } else {
                Err(UsageError::SortResourcesWithoutOperation.into())
            };
        }

        let memory_budget = self
            .sorting
            .memory_mib
            .unwrap_or(1024)
            .checked_mul(1024 * 1024)
            .filter(|bytes| *bytes > 0)
            .ok_or(UsageError::SortMemoryBudget)?;
        let mut resources = SortResources::new(memory_budget, self.sorting.temp_dir.clone());
        if let Some(compression) = self.sorting.spill_compression {
            resources.compression = compression;
        }
        Ok(Some(resources))
    }

    /// Convert CLI output flags into raw output arguments for typestate resolution.
    pub fn output_args(&self) -> OutputArgs {
        OutputArgs::new(
            self.output_format,
            self.output_encoding,
            self.out.clone(),
            self.out1.clone(),
            self.out2.clone(),
        )
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use clap::{Parser, error::ErrorKind};
    use color_eyre::Result;
    use tracing::level_filters::LevelFilter;

    use super::{Cli, Ingress, UiPolicy};
    use crate::{
        config::ProcessingSettings,
        ena::Accession,
        output::{OutputEncoding, OutputFormat},
        progress::ProgressMode,
        sort::SpillCompression,
    };

    fn base_cli() -> Cli {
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
            input: Some(PathBuf::from("reads.fastq.gz")),
            paired: false,
            in1: None,
            in2: None,
            processing: ProcessingSettings::default(),
            sorting: super::SortArgs::default(),
            split: super::SplitArgs::default(),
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

    fn live_policy(cli: &Cli) -> UiPolicy {
        let mut policy = cli.ui_policy();
        policy.progress_mode = ProgressMode::Live;
        policy
    }

    #[test]
    fn progress_interval_defaults_to_rapid_feedback() {
        let cli = Cli::try_parse_from(["nuclease", "--in", "reads.fastq.gz"])
            .expect("minimal local input should parse");

        assert_eq!(cli.progress_every, 1_234);
    }

    #[cfg(feature = "server")]
    #[test]
    fn server_command_does_not_require_processing_input() {
        let cli = Cli::try_parse_from(["nuclease", "server", "--listen", "127.0.0.1:9000"])
            .expect("server arguments without read inputs");

        let Some(super::Command::Server(args)) = cli.command else {
            panic!("server command was not selected");
        };

        assert_eq!(args.listen.map(|address| address.port()), Some(9000));
    }

    #[cfg(feature = "server")]
    #[test]
    fn server_command_does_not_silently_ignore_processing_flags() {
        for arguments in [
            vec!["nuclease", "--in", "reads.fastq", "server"],
            vec!["nuclease", "--min-length", "100", "server"],
            vec!["nuclease", "server", "--in", "reads.fastq"],
        ] {
            assert!(Cli::try_parse_from(arguments).is_err());
        }

        assert!(Cli::try_parse_from(["nuclease", "--min-length", "100"]).is_err());
    }

    #[cfg(not(feature = "server"))]
    #[test]
    fn cli_only_build_has_no_server_command() {
        assert!(Cli::try_parse_from(["nuclease", "server"]).is_err());
    }

    #[test]
    fn pipeline_controls_require_split_inputs_and_positive_bounded_values() {
        let split = ["nuclease", "--in1", "left.fq", "--in2", "right.fq"];
        for (flag, valid, invalid) in [
            ("--pipeline-threads", "1", "-1"),
            ("--read-buffers", "8", "9"),
            ("--read-buffer-mib", "64", "65"),
            ("--read-buffer-records", "65535", "65536"),
        ] {
            let parse = |n| Cli::try_parse_from(split.into_iter().chain([flag, n]));
            assert!(parse(valid).is_ok(), "{flag} {valid}");
            assert!(parse("0").is_err(), "{flag} 0");
            assert!(parse(invalid).is_err(), "{flag} {invalid}");
            for input in [["--in", "reads.fq"], ["--ena", "SRR35939766"]] {
                let args = ["nuclease", input[0], input[1], flag, valid];
                assert!(Cli::try_parse_from(args).is_err(), "{args:?}");
            }
        }
    }

    #[test]
    fn sorting_flags_are_explicit_and_resource_overrides_require_them() {
        let ordinary = Cli::try_parse_from(["nuclease", "--in", "reads.fastq"])
            .expect("ordinary invocation parses");
        assert!(!ordinary.processing.sort && !ordinary.processing.dedup);
        assert_eq!(ordinary.sorting.memory_mib, None);

        for flag in ["--sort", "--dedup"] {
            let cli = Cli::try_parse_from([
                "nuclease",
                "--in",
                "reads.fastq",
                flag,
                "--sort-memory-mib",
                "2048",
                "--sort-temp-dir",
                "/scratch",
            ])
            .expect("either set operation permits resource overrides");
            assert_eq!(cli.sorting.memory_mib, Some(2048));
        }
        assert!(
            Cli::try_parse_from(["nuclease", "--in", "reads.fastq", "--sort", "--dedup",]).is_ok()
        );
        for args in [
            ["--sort-memory-mib", "1024"],
            ["--sort-temp-dir", "/scratch"],
        ] {
            assert!(
                Cli::try_parse_from(["nuclease", "--in", "reads.fastq", args[0], args[1],])
                    .is_err()
            );
        }
    }

    #[test]
    fn sorting_defaults_to_zstd_and_honors_explicit_spill_codecs() -> Result<()> {
        for (flag, expected) in [
            (None, SpillCompression::Zstd),
            (Some("zstd"), SpillCompression::Zstd),
            (Some("lz4"), SpillCompression::Lz4),
            (Some("snappy"), SpillCompression::Snappy),
            (Some("none"), SpillCompression::None),
        ] {
            let mut args = vec!["nuclease", "--in", "reads.fastq", "--sort"];
            if let Some(value) = flag {
                args.extend(["--sort-spill-compression", value]);
            }
            let resources = Cli::try_parse_from(args)?
                .sort_resources()?
                .expect("sort requested");
            assert_eq!(resources.compression, expected);
        }
        Ok(())
    }

    #[test]
    fn sorting_rejects_invalid_budgets() {
        for budget in ["0", "-1", "1.5", "1GiB", "18446744073709551615"] {
            assert!(
                Cli::try_parse_from([
                    "nuclease",
                    "--in",
                    "reads.fastq",
                    "--sort",
                    "--sort-memory-mib",
                    budget,
                ])
                .is_err()
            );
        }
    }

    #[test]
    fn sorting_allows_merging_but_not_split_merge_output() {
        for flag in ["--sort", "--dedup"] {
            assert!(
                Cli::try_parse_from([
                    "nuclease",
                    "--in",
                    "reads.fastq",
                    "--paired",
                    "--merge-pairs",
                    flag,
                ])
                .is_ok()
            );
            assert!(
                Cli::try_parse_from([
                    "nuclease",
                    "--in",
                    "reads.fastq",
                    "--paired",
                    "--merge-pairs",
                    flag,
                    "--out1",
                    "r1.fastq",
                    "--out2",
                    "r2.fastq",
                ])
                .is_err()
            );
        }
    }

    #[test]
    fn ingress_returns_ena_variant_for_accession_input() -> Result<()> {
        let cli = Cli {
            #[cfg(feature = "server")]
            command: None,

            index_kmer_length: None,
            index_window_size: None,
            save_enrich_index: None,
            save_deplete_index: None,
            enrich_index: None,
            deplete_index: None,
            ena: Some(Accession::new("SRR35939766")?),
            input: None,
            paired: false,
            in1: None,
            in2: None,
            processing: ProcessingSettings::default(),
            sorting: super::SortArgs::default(),
            split: super::SplitArgs::default(),
            output_format: OutputFormat::Fastq,
            output_encoding: Some(OutputEncoding::Plain),
            out: None,
            out1: None,
            out2: None,
            progress_every: 1_234,
            summary: None,
            invalid_input_report: None,
            verbose: 0,
            quiet: 0,
        };

        let ingress = cli.ingress()?;
        assert!(matches!(ingress, Ingress::Ena { .. }));
        Ok(())
    }

    #[test]
    fn ingress_returns_local_paired_variant_when_both_fastqs_are_present() -> Result<()> {
        let cli = Cli {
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
            in1: Some(PathBuf::from("reads_1.fastq.gz")),
            in2: Some(PathBuf::from("reads_2.fastq.gz")),
            processing: ProcessingSettings::default(),
            sorting: super::SortArgs::default(),
            split: super::SplitArgs::default(),
            output_format: OutputFormat::Fastq,
            output_encoding: Some(OutputEncoding::Plain),
            out: None,
            out1: None,
            out2: None,
            progress_every: 1_234,
            summary: None,
            invalid_input_report: None,
            verbose: 0,
            quiet: 0,
        };

        let ingress = cli.ingress()?;
        assert!(matches!(ingress, Ingress::LocalSplitPaired { .. }));
        Ok(())
    }

    #[test]
    fn ingress_returns_local_single_variant_for_in_without_paired() -> Result<()> {
        let ingress = base_cli().ingress()?;
        assert!(matches!(ingress, Ingress::LocalSingle { .. }));
        Ok(())
    }

    #[test]
    fn ingress_returns_interleaved_paired_variant_for_in_with_paired() -> Result<()> {
        let mut cli = base_cli();
        cli.paired = true;

        let ingress = cli.ingress()?;
        assert!(matches!(ingress, Ingress::LocalInterleavedPaired { .. }));
        Ok(())
    }

    #[test]
    fn clap_rejects_statically_invalid_ingress_relationships() {
        for arguments in [
            vec!["nuclease"],
            vec!["nuclease", "--in1", "reads_1.fastq.gz"],
            vec!["nuclease", "--in2", "reads_2.fastq.gz"],
            vec!["nuclease", "--ena", "SRR35939766", "--in", "reads.fastq.gz"],
            vec![
                "nuclease",
                "--ena",
                "SRR35939766",
                "--in1",
                "reads_1.fastq.gz",
                "--in2",
                "reads_2.fastq.gz",
            ],
            vec![
                "nuclease",
                "--in",
                "reads.fastq.gz",
                "--in1",
                "reads_1.fastq.gz",
                "--in2",
                "reads_2.fastq.gz",
            ],
            vec!["nuclease", "--ena", "SRR35939766", "--paired"],
            vec![
                "nuclease",
                "--in1",
                "reads_1.fastq.gz",
                "--in2",
                "reads_2.fastq.gz",
                "--paired",
            ],
            vec![
                "nuclease",
                "--in1",
                "reads_1.fastq.gz",
                "--in2",
                "reads_2.fastq.gz",
                "--out",
                "clean.fastq",
                "--out1",
                "clean_1.fastq",
                "--out2",
                "clean_2.fastq",
            ],
            vec![
                "nuclease",
                "--in1",
                "reads_1.fastq.gz",
                "--in2",
                "reads_2.fastq.gz",
                "--merge-pairs",
                "--out1",
                "clean_1.fastq",
                "--out2",
                "clean_2.fastq",
            ],
        ] {
            assert!(Cli::try_parse_from(arguments).is_err());
        }
    }

    #[test]
    fn clap_accepts_each_supported_ingress_shape() {
        for arguments in [
            vec!["nuclease", "--ena", "SRR35939766"],
            vec!["nuclease", "--in", "reads.fastq.gz"],
            vec!["nuclease", "--in", "reads.fastq.gz", "--paired"],
            vec![
                "nuclease",
                "--in1",
                "reads_1.fastq.gz",
                "--in2",
                "reads_2.fastq.gz",
            ],
        ] {
            assert!(Cli::try_parse_from(arguments).is_ok());
        }
    }

    #[test]
    fn clap_rejects_invalid_accession_syntax_as_a_value_error() {
        for accession in ["SRR", "XYZ123", "SRRabc", "PRJNA1247874"] {
            let error = Cli::try_parse_from(["nuclease", "--ena", accession])
                .expect_err("invalid run accession should fail during Clap parsing");

            assert_eq!(error.kind(), ErrorKind::ValueValidation);
            assert!(
                error
                    .to_string()
                    .contains("use an SRR, ERR, or DRR run accession followed by digits")
            );
        }
    }

    #[test]
    fn ui_policy_defaults_to_warn_logs_with_live_progress() {
        let cli = base_cli();
        let policy = live_policy(&cli);

        assert_eq!(policy.log_level, Some(LevelFilter::WARN));
        assert!(policy.show_summary);
        assert_eq!(policy.progress_mode, ProgressMode::Live);
    }

    #[test]
    fn ui_policy_maps_verbose_flags_upward() {
        let mut cli = base_cli();
        cli.verbose = 2;
        let policy = live_policy(&cli);

        assert_eq!(policy.log_level, Some(LevelFilter::DEBUG));
        assert!(policy.show_summary);
    }

    #[test]
    fn ui_policy_maps_single_quiet_to_error_only() {
        let mut cli = base_cli();
        cli.quiet = 1;
        let policy = live_policy(&cli);

        assert_eq!(policy.log_level, Some(LevelFilter::ERROR));
        assert!(policy.show_summary);
        assert_eq!(policy.progress_mode, ProgressMode::Live);
    }

    #[test]
    fn ui_policy_maps_double_quiet_to_progress_only() {
        let mut cli = base_cli();
        cli.quiet = 2;
        let policy = live_policy(&cli);

        assert_eq!(policy.log_level, None);
        assert!(!policy.show_summary);
        assert_eq!(policy.progress_mode, ProgressMode::Live);
    }

    #[test]
    fn ui_policy_maps_triple_quiet_to_full_silence() {
        let mut cli = base_cli();
        cli.quiet = 3;
        let policy = cli.ui_policy();

        assert_eq!(policy.log_level, None);
        assert!(!policy.show_summary);
        assert_eq!(policy.progress_mode, ProgressMode::Off);
    }
}
