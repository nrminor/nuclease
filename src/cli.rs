//! Command-line interface and ingress selection types.

use std::{
    fmt,
    io::{self, IsTerminal},
    path::PathBuf,
};

use clap::{
    ArgAction, ArgGroup, Args, Parser, ValueEnum,
    builder::{
        RangedU64ValueParser, Styles,
        styling::{AnsiColor, Effects},
    },
};
use tracing::level_filters::LevelFilter;
use tracing_subscriber::EnvFilter;

use crate::{
    adapter::AdapterPreset,
    ena::Accession,
    error::{InternalError, Result},
    filter::minimizer::SelectionPolicy,
    output::{OutputArgs, OutputEncoding, OutputFormat},
    progress::ProgressMode,
    quality::QualityBinCount,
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

/// Rendering and logging policy derived from `-v`/`-q` flags and terminal capabilities.
pub(crate) struct UiPolicy {
    /// Maximum tracing level to emit, or `None` when tracing should stay disabled.
    pub log_level: Option<LevelFilter>,
    /// Whether to print the final human-readable summary.
    pub show_summary: bool,
    /// Progress rendering mode to use during long-running work.
    pub progress_mode: ProgressMode,
}

/// Policy for handling record-admission failures.
#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum)]
pub enum AdmissionPolicy {
    /// Fail immediately when a record fails admission checks.
    Error,
    /// Report and skip the current record when recovery is safe.
    Skip,
}

impl ValueEnum for SelectionPolicy {
    fn value_variants<'a>() -> &'a [Self] {
        &[Self::DepletionVeto, Self::EnrichmentRescue]
    }

    fn to_possible_value(&self) -> Option<clap::builder::PossibleValue> {
        Some(match self {
            Self::DepletionVeto => clap::builder::PossibleValue::new("depletion-veto")
                .help("Require enrichment and reject depletion"),
            Self::EnrichmentRescue => clap::builder::PossibleValue::new("enrichment-rescue")
                .help("Keep enrichment hits or reads without depletion hits"),
        })
    }
}

impl fmt::Display for AdmissionPolicy {
    /// Format the policy as its stable machine-readable token.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Error => "error",
            Self::Skip => "skip",
        })
    }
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
pub struct Cli {
    /// Enrichment source: a Deacon index or FASTA/FASTQ reference (optionally compressed).
    #[arg(long, conflicts_with = "passthrough", help_heading = "Selection")]
    pub enrich_index: Option<PathBuf>,
    /// Depletion source: a Deacon index or FASTA/FASTQ reference (optionally compressed).
    #[arg(long, conflicts_with = "passthrough", help_heading = "Selection")]
    pub deplete_index: Option<PathBuf>,
    /// Minimum distinct enrichment hits (default 2).
    #[arg(long, requires = "enrich_index", value_parser = RangedU64ValueParser::<usize>::new().range(1..), help_heading = "Selection")]
    pub enrich_min_hits: Option<usize>,
    /// Minimum distinct depletion hits (default 2).
    #[arg(long, requires = "deplete_index", value_parser = RangedU64ValueParser::<usize>::new().range(1..), help_heading = "Selection")]
    pub deplete_min_hits: Option<usize>,
    /// Combination policy when both indexes are present.
    #[arg(long, value_enum, requires_all = ["enrich_index", "deplete_index"], help_heading = "Selection")]
    pub selection_policy: Option<SelectionPolicy>,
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

    /// Minimum post-trim read length.
    #[arg(
        long,
        default_value_t = 50,
        help_heading = "Preprocessing",
        help = "Minimum read length after trimming"
    )]
    pub min_length: usize,

    /// Maximum number of ambiguous `N` bases allowed per record.
    #[arg(
        long,
        default_value_t = 4,
        help_heading = "Preprocessing",
        help = "Maximum number of Ns allowed per read"
    )]
    pub max_ns: usize,

    /// Minimum mean Phred quality allowed per record.
    #[arg(
        long,
        default_value_t = 20.0,
        help_heading = "Preprocessing",
        help = "Minimum mean Phred quality after trimming"
    )]
    pub min_mean_q: f64,

    /// Minimum post-transform Shannon entropy allowed per record.
    #[arg(
        long,
        default_value_t = 0.0,
        help_heading = "Preprocessing",
        help = "Minimum Shannon entropy of A/C/G/T composition; 0 disables",
        long_help = "Reject reads below the minimum Shannon entropy of their A/C/G/T frequencies. Scores are 0 for a homopolymer, 1 for the diversity of two equally frequent bases, and 2 for balanced A/C/G/T. Values around 0.7-1.0 target strongly composition-biased reads. Base order and non-ACGT symbols are ignored."
    )]
    pub min_entropy: f64,

    /// 3' quality trimming cutoff in Phred units.
    #[arg(
        long = "trim-min-q",
        default_value_t = 20,
        help_heading = "Preprocessing",
        help = "3' quality trimming cutoff in Phred units"
    )]
    pub trim_min_q: u8,

    /// Lossily bin FASTQ quality scores after quality-sensitive preprocessing.
    #[arg(
        long = "bin-qualities",
        num_args = 0..=1,
        default_missing_value = "5",
        value_parser = clap::value_parser!(QualityBinCount),
        help_heading = "Preprocessing",
        help = "Lossily bin Phred+33 quality scores; defaults to 5 bins when no value is supplied"
    )]
    pub bin_qualities: Option<QualityBinCount>,

    /// Adapter trimming preset to apply.
    #[arg(
        long,
        value_enum,
        default_value_t = AdapterPreset::None,
        help_heading = "Preprocessing",
        help = "Curated adapter preset to trim; defaults to no adapter trimming"
    )]
    pub adapter_preset: AdapterPreset,

    /// Attempt to merge paired-end reads before per-record filters.
    #[arg(
        long,
        conflicts_with_all = ["passthrough", "out1", "out2"],
        help_heading = "Preprocessing",
        help = "Attempt to merge paired-end reads before trimming and filtering; requires paired input and single-stream output"
    )]
    pub merge_pairs: bool,

    /// Emit validated reads without running preprocessing filters or transforms.
    #[arg(
        short = 'p',
        long,
        action = ArgAction::SetTrue,
        help_heading = "Preprocessing",
        help = "Emit validated input reads without running preprocessing filters or transforms"
    )]
    pub passthrough: bool,

    /// Whole-read-set sorting and resource controls.
    #[command(flatten)]
    pub sorting: SortArgs,

    /// Minimum overlap length required before paired reads can merge.
    #[arg(
        long,
        default_value_t = 10,
        help_heading = "Preprocessing",
        help = "Minimum overlap length required before paired reads can merge"
    )]
    pub merge_min_overlap: usize,

    /// Maximum mismatch fraction allowed in candidate paired-read overlaps.
    #[arg(
        long,
        default_value_t = 0.2,
        help_heading = "Preprocessing",
        help = "Maximum mismatch fraction allowed in candidate paired-read overlaps"
    )]
    pub merge_max_mismatch_rate: f32,

    /// Minimum Phred-quality gap required before overlap correction rewrites disagreeing bases.
    #[arg(
        long,
        default_value_t = 0,
        help_heading = "Preprocessing",
        help = "Minimum Phred-quality gap required before overlap correction rewrites disagreeing bases"
    )]
    pub merge_min_correction_delta_q: u8,

    /// How to handle records that fail admission checks, e.g., that sequence length and quality
    /// length match.
    #[arg(
        long = "on-invalid-input",
        value_enum,
        default_value_t = AdmissionPolicy::Error,
        help_heading = "Preprocessing",
        help = "Error or skip when a single read or a pair fails input validation"
    )]
    pub on_invalid_input: AdmissionPolicy,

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

/// Explicit whole-read-set operations and their resource overrides.
#[derive(Clone, Debug, Default, Args)]
pub struct SortArgs {
    /// Sort sequences after preprocessing without removing duplicates.
    #[arg(
        long,
        help_heading = "Sorting",
        long_help = "Sort post-preprocessing reads using Spillover's accelerated sequence order, keeping complete pairs together. Preserves duplicates. This is not a read-name, coordinate, or raw-byte lexicographic sort. With --passthrough, skip ordinary preprocessing but still sort."
    )]
    pub sort: bool,

    /// Sort and remove exact-sequence duplicates, retaining the first sorted representative.
    #[arg(
        long,
        help_heading = "Sorting",
        long_help = "Sort and remove exact sequence-byte duplicates after preprocessing. Pair identity uses the ordered R1 and R2 sequences. Names and qualities do not define duplicates. Retains the first sorted complete representative, not necessarily the first input or highest quality. Implies sorting; combining with --sort adds no extra pass. With --passthrough, skip ordinary preprocessing but still deduplicate."
    )]
    pub dedup: bool,

    /// Modeled sorting memory budget in MiB (default 1024), not a process-RSS cap.
    #[arg(long, requires = "set_operations", value_parser = parse_sort_memory_mib,
        help_heading = "Sorting", value_name = "MIB")]
    pub sort_memory_mib: Option<usize>,

    /// Directory for sorting spill files (default: upstream temporary directory).
    #[arg(
        long,
        requires = "set_operations",
        help_heading = "Sorting",
        value_name = "PATH"
    )]
    pub sort_temp_dir: Option<PathBuf>,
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

    use super::{AdmissionPolicy, Cli, Ingress, UiPolicy};
    use crate::{
        adapter::AdapterPreset,
        ena::Accession,
        output::{OutputEncoding, OutputFormat},
        progress::ProgressMode,
    };

    fn base_cli() -> Cli {
        Cli {
            index_kmer_length: None,
            index_window_size: None,
            save_enrich_index: None,
            save_deplete_index: None,
            enrich_index: None,
            deplete_index: None,
            enrich_min_hits: None,
            deplete_min_hits: None,
            selection_policy: None,
            ena: None,
            input: Some(PathBuf::from("reads.fastq.gz")),
            paired: false,
            in1: None,
            in2: None,
            min_length: 50,
            max_ns: 4,
            min_mean_q: 20.0,
            min_entropy: 0.0,
            trim_min_q: 20,
            bin_qualities: None,
            adapter_preset: AdapterPreset::None,
            merge_pairs: false,
            passthrough: false,
            sorting: super::SortArgs::default(),
            merge_min_overlap: 10,
            merge_max_mismatch_rate: 0.2,
            merge_min_correction_delta_q: 0,
            on_invalid_input: AdmissionPolicy::Error,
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

    #[test]
    fn sorting_flags_are_explicit_and_resource_overrides_require_them() {
        let ordinary = Cli::try_parse_from(["nuclease", "--in", "reads.fastq"])
            .expect("ordinary invocation parses");
        assert!(!ordinary.sorting.sort && !ordinary.sorting.dedup);
        assert_eq!(ordinary.sorting.sort_memory_mib, None);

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
            assert_eq!(cli.sorting.sort_memory_mib, Some(2048));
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
            index_kmer_length: None,
            index_window_size: None,
            save_enrich_index: None,
            save_deplete_index: None,
            enrich_index: None,
            deplete_index: None,
            enrich_min_hits: None,
            deplete_min_hits: None,
            selection_policy: None,
            ena: Some(Accession::new("SRR35939766")?),
            input: None,
            paired: false,
            in1: None,
            in2: None,
            min_length: 50,
            max_ns: 4,
            min_mean_q: 20.0,
            trim_min_q: 20,
            min_entropy: 0.0,
            bin_qualities: None,
            adapter_preset: AdapterPreset::None,
            merge_pairs: false,
            passthrough: false,
            sorting: super::SortArgs::default(),
            merge_min_overlap: 10,
            merge_max_mismatch_rate: 0.2,
            merge_min_correction_delta_q: 0,
            on_invalid_input: AdmissionPolicy::Error,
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
            index_kmer_length: None,
            index_window_size: None,
            save_enrich_index: None,
            save_deplete_index: None,
            enrich_index: None,
            deplete_index: None,
            enrich_min_hits: None,
            deplete_min_hits: None,
            selection_policy: None,
            ena: None,
            input: None,
            paired: false,
            in1: Some(PathBuf::from("reads_1.fastq.gz")),
            in2: Some(PathBuf::from("reads_2.fastq.gz")),
            min_length: 50,
            max_ns: 4,
            min_mean_q: 20.0,
            trim_min_q: 20,
            min_entropy: 0.0,
            bin_qualities: None,
            adapter_preset: AdapterPreset::None,
            merge_pairs: false,
            passthrough: false,
            sorting: super::SortArgs::default(),
            merge_min_overlap: 10,
            merge_max_mismatch_rate: 0.2,
            merge_min_correction_delta_q: 0,
            on_invalid_input: AdmissionPolicy::Error,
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
