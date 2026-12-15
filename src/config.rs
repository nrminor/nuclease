//! Shared scientific settings, defaults, and validation.

use std::fmt;

#[cfg(feature = "cli")]
use clap::{ArgAction, builder::RangedU64ValueParser};
use serde::Deserialize;

use crate::{
    adapter::AdapterPreset,
    error::{Result, UsageError},
    filter::minimizer::SelectionPolicy,
    quality::QualityBinCount,
    report::RunLayout,
};

/// Policy for handling record-admission failures.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Deserialize)]
#[serde(rename_all = "kebab-case")]
#[cfg_attr(feature = "cli", derive(clap::ValueEnum))]
pub enum AdmissionPolicy {
    /// Fail immediately when a record fails admission checks.
    Error,

    /// Report and skip the current record when recovery is safe.
    Skip,
}

#[cfg(feature = "cli")]
impl clap::ValueEnum for SelectionPolicy {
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

/// Scientific processing options shared by command-line and structured inputs.
#[derive(Clone, Debug, PartialEq, Deserialize)]
#[serde(default, deny_unknown_fields)]
#[cfg_attr(feature = "cli", derive(clap::Args))]
#[expect(
    clippy::struct_excessive_bools,
    reason = "Independent CLI/JSON switches retain their established representation and combinations"
)]
pub(crate) struct ProcessingSettings {
    /// Minimum distinct enrichment hits (default 2).
    #[cfg_attr(feature = "cli", arg(long, requires = "enrich_index", value_parser = RangedU64ValueParser::<usize>::new().range(1..), help_heading = "Selection"))]
    pub(crate) enrich_min_hits: Option<usize>,

    /// Minimum distinct depletion hits (default 2).
    #[cfg_attr(feature = "cli", arg(long, requires = "deplete_index", value_parser = RangedU64ValueParser::<usize>::new().range(1..), help_heading = "Selection"))]
    pub(crate) deplete_min_hits: Option<usize>,

    /// Combination policy when both indexes are present.
    #[cfg_attr(feature = "cli", arg(long, value_enum, requires_all = ["enrich_index", "deplete_index"], help_heading = "Selection"))]
    pub(crate) selection_policy: Option<SelectionPolicy>,

    /// Minimum post-trim read length.
    #[cfg_attr(feature = "cli", arg(
        long,
        default_value_t = ProcessingSettings::default().min_length,
        help_heading = "Preprocessing",
        help = "Minimum read length after trimming"
    ))]
    pub(crate) min_length: usize,

    /// Maximum number of ambiguous `N` bases allowed per record.
    #[cfg_attr(feature = "cli", arg(
        long,
        default_value_t = ProcessingSettings::default().max_ns,
        help_heading = "Preprocessing",
        help = "Maximum number of Ns allowed per read"
    ))]
    pub(crate) max_ns: usize,

    /// Minimum mean Phred quality allowed per record.
    #[cfg_attr(feature = "cli", arg(
        long,
        default_value_t = ProcessingSettings::default().min_mean_q,
        help_heading = "Preprocessing",
        help = "Minimum mean Phred quality after trimming"
    ))]
    pub(crate) min_mean_q: f64,

    /// Minimum post-transform Shannon entropy allowed per record.
    #[cfg_attr(feature = "cli", arg(
        long,
        default_value_t = ProcessingSettings::default().min_entropy,
        help_heading = "Preprocessing",
        help = "Minimum Shannon entropy of A/C/G/T composition; 0 disables",
        long_help = "Reject reads below the minimum Shannon entropy of their A/C/G/T frequencies. Scores are 0 for a homopolymer, 1 for the diversity of two equally frequent bases, and 2 for balanced A/C/G/T. Values around 0.7-1.0 target strongly composition-biased reads. Base order and non-ACGT symbols are ignored."
    ))]
    pub(crate) min_entropy: f64,

    /// 3' quality trimming cutoff in Phred units.
    #[cfg_attr(feature = "cli", arg(
        long = "trim-min-q",
        default_value_t = ProcessingSettings::default().trim_min_q,
        help_heading = "Preprocessing",
        help = "3' quality trimming cutoff in Phred units"
    ))]
    pub(crate) trim_min_q: u8,

    /// Lossily bin FASTQ quality scores after quality-sensitive preprocessing.
    #[cfg_attr(feature = "cli", arg(
        long = "bin-qualities",
        num_args = 0..=1,
        default_missing_value = "5",
        value_parser = clap::value_parser!(QualityBinCount),
        help_heading = "Preprocessing",
        help = "Lossily bin Phred+33 quality scores; defaults to 5 bins when no value is supplied"
    ))]
    pub(crate) bin_qualities: Option<QualityBinCount>,

    /// Adapter trimming preset to apply.
    #[cfg_attr(feature = "cli", arg(
        long,
        value_enum,
        default_value_t = ProcessingSettings::default().adapter_preset,
        help_heading = "Preprocessing",
        help = "Curated adapter preset to trim; defaults to no adapter trimming"
    ))]
    pub(crate) adapter_preset: AdapterPreset,

    /// Attempt to merge paired-end reads before per-record filters.
    #[cfg_attr(feature = "cli", arg(
        long,
        conflicts_with_all = ["passthrough", "out1", "out2"],
        default_value_t = ProcessingSettings::default().merge_pairs,
        help_heading = "Preprocessing",
        help = "Attempt to merge paired-end reads before trimming and filtering; requires paired input and single-stream output"
    ))]
    pub(crate) merge_pairs: bool,

    /// Emit validated reads without running preprocessing filters or transforms.
    #[cfg_attr(feature = "cli", arg(
        short = 'p',
        long,
        action = ArgAction::SetTrue,
        default_value_t = ProcessingSettings::default().passthrough,
        help_heading = "Preprocessing",
        help = "Emit validated input reads without running preprocessing filters or transforms"
    ))]
    pub(crate) passthrough: bool,

    /// Sort sequences after preprocessing without removing duplicates.
    #[cfg_attr(
        feature = "cli",
        arg(
            long,
            help_heading = "Sorting",
            default_value_t = ProcessingSettings::default().sort,
            long_help = "Sort post-preprocessing reads using Spillover's accelerated sequence order, keeping complete pairs together. Preserves duplicates. This is not a read-name, coordinate, or raw-byte lexicographic sort. With --passthrough, skip ordinary preprocessing but still sort."
        )
    )]
    pub(crate) sort: bool,

    /// Sort and remove exact-sequence duplicates, retaining the first sorted representative.
    #[cfg_attr(
        feature = "cli",
        arg(
            long,
            help_heading = "Sorting",
            default_value_t = ProcessingSettings::default().dedup,
            long_help = "Sort and remove exact sequence-byte duplicates after preprocessing. Pair identity uses the ordered R1 and R2 sequences. Names and qualities do not define duplicates. Retains the first sorted complete representative, not necessarily the first input or highest quality. Implies sorting; combining with --sort adds no extra pass. With --passthrough, skip ordinary preprocessing but still deduplicate."
        )
    )]
    pub(crate) dedup: bool,

    /// Minimum overlap length required before paired reads can merge.
    #[cfg_attr(feature = "cli", arg(
        long,
        default_value_t = ProcessingSettings::default().merge_min_overlap,
        help_heading = "Preprocessing",
        help = "Minimum overlap length required before paired reads can merge"
    ))]
    pub(crate) merge_min_overlap: usize,

    /// Maximum mismatch fraction allowed in candidate paired-read overlaps.
    #[cfg_attr(feature = "cli", arg(
        long,
        default_value_t = ProcessingSettings::default().merge_max_mismatch_rate,
        help_heading = "Preprocessing",
        help = "Maximum mismatch fraction allowed in candidate paired-read overlaps"
    ))]
    pub(crate) merge_max_mismatch_rate: f32,

    /// Minimum Phred-quality gap required before overlap correction rewrites disagreeing bases.
    #[cfg_attr(feature = "cli", arg(
        long,
        default_value_t = ProcessingSettings::default().merge_min_correction_delta_q,
        help_heading = "Preprocessing",
        help = "Minimum Phred-quality gap required before overlap correction rewrites disagreeing bases"
    ))]
    pub(crate) merge_min_correction_delta_q: u8,

    /// How to handle records that fail admission checks, e.g., that sequence length and quality
    /// length match.
    #[cfg_attr(feature = "cli", arg(
        long = "on-invalid-input",
        value_enum,
        default_value_t = ProcessingSettings::default().on_invalid_input,
        help_heading = "Preprocessing",
        help = "Error or skip when a single read or a pair fails input validation"
    ))]
    pub(crate) on_invalid_input: AdmissionPolicy,
}

impl Default for ProcessingSettings {
    fn default() -> Self {
        Self {
            enrich_min_hits: None,
            deplete_min_hits: None,
            selection_policy: None,
            min_length: 50,
            max_ns: 4,
            min_mean_q: 20.0,
            min_entropy: 0.0,
            trim_min_q: 20,
            bin_qualities: None,
            adapter_preset: AdapterPreset::None,
            merge_pairs: false,
            passthrough: false,
            sort: false,
            dedup: false,
            merge_min_overlap: 10,
            merge_max_mismatch_rate: 0.2,
            merge_min_correction_delta_q: 0,
            on_invalid_input: AdmissionPolicy::Error,
        }
    }
}

/// Resources available to a processing run, independent of their transport.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct ProcessingContext {
    /// Whether an enrichment source is selected.
    pub enrichment: bool,

    /// Whether a depletion source is selected.
    pub depletion: bool,

    /// Whether every admission failure can be written to a required report.
    pub invalid_input_report: bool,
}

impl ProcessingSettings {
    /// Validate scientific options against the resources supplied by an adapter.
    pub(crate) fn validate(&self, context: ProcessingContext) -> Result<()> {
        for (hits, present, role) in [
            (self.enrich_min_hits, context.enrichment, "enrichment"),
            (self.deplete_min_hits, context.depletion, "depletion"),
        ] {
            if hits == Some(0) {
                return Err(UsageError::ZeroSelectionThreshold { role }.into());
            }

            if hits.is_some() && !present {
                return Err(UsageError::SelectionThresholdRequiresSource { role }.into());
            }
        }

        if self.selection_policy.is_some() && !(context.enrichment && context.depletion) {
            return Err(UsageError::SelectionPolicyRequiresSources.into());
        }

        if self.passthrough {
            if context.enrichment || context.depletion {
                return Err(UsageError::PassthroughConflict {
                    operation: "read selection",
                }
                .into());
            }

            if self.merge_pairs {
                return Err(UsageError::PassthroughConflict {
                    operation: "pair merging",
                }
                .into());
            }
        }

        if self.on_invalid_input == AdmissionPolicy::Skip && !context.invalid_input_report {
            return Err(UsageError::SkipRequiresReport.into());
        }

        Ok(())
    }

    /// Validate constraints that depend on the resolved read layout.
    pub(crate) fn validate_layout(&self, layout: RunLayout) -> Result<()> {
        if self.merge_pairs && layout == RunLayout::Single {
            return Err(UsageError::MergeRequiresPairedInput.into());
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #[cfg(feature = "cli")]
    use clap::{CommandFactory, Parser, error::ErrorKind};

    use super::{AdmissionPolicy, ProcessingContext, ProcessingSettings};
    use crate::{
        adapter::AdapterPreset,
        error::{RunError, UsageError},
        report::RunLayout,
    };

    #[cfg(feature = "cli")]
    use crate::{cli::Cli, quality::QualityBinCount};

    #[test]
    fn omitted_json_settings_use_scientific_defaults() {
        let settings: ProcessingSettings = serde_json::from_str("{}").expect("default settings");
        let expected = ProcessingSettings {
            enrich_min_hits: None,
            deplete_min_hits: None,
            selection_policy: None,
            min_length: 50,
            max_ns: 4,
            min_mean_q: 20.0,
            min_entropy: 0.0,
            trim_min_q: 20,
            bin_qualities: None,
            adapter_preset: AdapterPreset::None,
            merge_pairs: false,
            passthrough: false,
            sort: false,
            dedup: false,
            merge_min_overlap: 10,
            merge_max_mismatch_rate: 0.2,
            merge_min_correction_delta_q: 0,
            on_invalid_input: AdmissionPolicy::Error,
        };

        assert_eq!(settings, expected);
        assert_eq!(ProcessingSettings::default(), expected);
        assert!(settings.validate(ProcessingContext::default()).is_ok());
    }

    #[test]
    fn explicit_selection_threshold_requires_its_source() {
        for (field, role) in [
            ("enrich_min_hits", "enrichment"),
            ("deplete_min_hits", "depletion"),
        ] {
            for (hits, present) in [
                (0, false),
                (0, true),
                (1, false),
                (1, true),
                (2, false),
                (2, true),
            ] {
                let json = format!(r#"{{"{field}": {hits}}}"#);
                let settings: ProcessingSettings = serde_json::from_str(&json).expect("settings");
                let context = ProcessingContext {
                    enrichment: role == "enrichment" && present,
                    depletion: role == "depletion" && present,
                    invalid_input_report: false,
                };

                let result = settings.validate(context);

                match (hits, present) {
                    (0, _) => assert!(
                        matches!(result,
                        Err(RunError::Usage(UsageError::ZeroSelectionThreshold { role: actual }))
                        if actual == role),
                        "{json}, source={present}"
                    ),
                    (_, false) => assert!(
                        matches!(result,
                        Err(RunError::Usage(UsageError::SelectionThresholdRequiresSource { role: actual }))
                        if actual == role),
                        "{json}"
                    ),
                    (_, true) => assert!(result.is_ok(), "{json}: {result:?}"),
                }
            }
        }
    }

    #[test]
    fn policy_requires_both_sources_but_omission_does_not() {
        for policy in ["null", "\"depletion-veto\"", "\"enrichment-rescue\""] {
            let settings: ProcessingSettings =
                serde_json::from_str(&format!(r#"{{"selection_policy": {policy}}}"#))
                    .expect("policy");

            for (enrichment, depletion) in
                [(false, false), (true, false), (false, true), (true, true)]
            {
                let result = settings.validate(ProcessingContext {
                    enrichment,
                    depletion,
                    invalid_input_report: false,
                });

                if policy == "null" || (enrichment && depletion) {
                    assert!(
                        result.is_ok(),
                        "{policy}, {enrichment}, {depletion}: {result:?}"
                    );
                } else {
                    assert!(matches!(
                        result,
                        Err(RunError::Usage(UsageError::SelectionPolicyRequiresSources))
                    ));
                }
            }
        }
    }

    #[test]
    fn skipping_requires_a_complete_report_even_without_selection() {
        for policy in [AdmissionPolicy::Error, AdmissionPolicy::Skip] {
            let settings = ProcessingSettings {
                on_invalid_input: policy,
                ..ProcessingSettings::default()
            };

            for invalid_input_report in [false, true] {
                let result = settings.validate(ProcessingContext {
                    invalid_input_report,
                    ..ProcessingContext::default()
                });

                if policy == AdmissionPolicy::Skip && !invalid_input_report {
                    assert!(matches!(
                        result,
                        Err(RunError::Usage(UsageError::SkipRequiresReport))
                    ));
                } else {
                    assert!(
                        result.is_ok(),
                        "{policy}, report={invalid_input_report}: {result:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn passthrough_rejects_selection_and_merging_but_allows_set_operations() {
        for (enrichment, depletion, merge_pairs, conflict) in [
            (true, false, false, Some("read selection")),
            (false, true, false, Some("read selection")),
            (true, true, false, Some("read selection")),
            (false, false, true, Some("pair merging")),
            (false, false, false, None),
        ] {
            let settings = ProcessingSettings {
                passthrough: true,
                merge_pairs,
                sort: true,
                dedup: true,
                ..ProcessingSettings::default()
            };

            let result = settings.validate(ProcessingContext {
                enrichment,
                depletion,
                invalid_input_report: false,
            });

            if let Some(expected) = conflict {
                assert!(matches!(result,
                    Err(RunError::Usage(UsageError::PassthroughConflict { operation }))
                    if operation == expected));
            } else {
                assert!(result.is_ok(), "{result:?}");
            }
        }
    }

    #[test]
    fn merging_checks_layout_separately_from_resource_context() {
        for merge_pairs in [false, true] {
            let settings = ProcessingSettings {
                merge_pairs,
                ..ProcessingSettings::default()
            };

            assert!(settings.validate(ProcessingContext::default()).is_ok());

            for layout in [RunLayout::Single, RunLayout::Paired] {
                let result = settings.validate_layout(layout);

                if merge_pairs && layout == RunLayout::Single {
                    assert!(matches!(
                        result,
                        Err(RunError::Usage(UsageError::MergeRequiresPairedInput))
                    ));
                } else {
                    assert!(
                        result.is_ok(),
                        "{layout:?}, merge={merge_pairs}: {result:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn json_rejects_unknown_transport_resources_and_invalid_typed_values() {
        for json in [
            r#"{"min_lenght": 75}"#,
            r#"{"input": "reads.fastq"}"#,
            r#"{"enrich_index": "reference.fa"}"#,
            r#"{"invalid_input_report": "errors.jsonl"}"#,
            r#"{"sort_memory_mib": 1024}"#,
            r#"{"sort_temp_dir": "/scratch"}"#,
            r#"{"sort": true, "sort_spill_compression": "none"}"#,
            r#"{"bin_qualities": 4}"#,
            r#"{"bin_qualities": "5"}"#,
            r#"{"bin_qualities": 2.5}"#,
            r#"{"bin_qualities": -1}"#,
            r#"{"adapter_preset": "unknown"}"#,
            r#"{"selection_policy": "unknown"}"#,
            r#"{"on_invalid_input": "unknown"}"#,
        ] {
            assert!(
                serde_json::from_str::<ProcessingSettings>(json).is_err(),
                "{json}"
            );
        }
    }

    #[test]
    fn json_null_preserves_absent_optional_settings() {
        let settings: ProcessingSettings = serde_json::from_str(
            r#"{"enrich_min_hits": null, "deplete_min_hits": null,
                "selection_policy": null, "bin_qualities": null}"#,
        )
        .expect("null optional settings");

        assert_eq!(settings, ProcessingSettings::default());
    }

    #[cfg(feature = "cli")]
    #[test]
    fn flattened_cli_settings_match_json_defaults_and_explicit_overrides() {
        Cli::command().debug_assert();

        for (flags, json) in [
            (vec![], "{}"),
            (
                vec![
                    "--enrich-index",
                    "e.fa",
                    "--deplete-index",
                    "d.fa",
                    "--enrich-min-hits",
                    "2",
                    "--deplete-min-hits",
                    "3",
                    "--selection-policy",
                    "enrichment-rescue",
                    "--min-length",
                    "75",
                    "--max-ns",
                    "0",
                    "--min-mean-q",
                    "25",
                    "--min-entropy",
                    "1.2",
                    "--trim-min-q",
                    "15",
                    "--bin-qualities",
                    "3",
                    "--adapter-preset",
                    "illumina-truseq",
                    "--merge-pairs",
                    "--merge-min-overlap",
                    "18",
                    "--merge-max-mismatch-rate",
                    "0.1",
                    "--merge-min-correction-delta-q",
                    "7",
                    "--sort",
                    "--dedup",
                    "--on-invalid-input",
                    "skip",
                    "--invalid-input-report",
                    "errors.jsonl",
                ],
                r#"{"enrich_min_hits":2,"deplete_min_hits":3,"selection_policy":"enrichment-rescue",
                "min_length":75,"max_ns":0,"min_mean_q":25,"min_entropy":1.2,"trim_min_q":15,
                "bin_qualities":3,"adapter_preset":"illumina-truseq","merge_pairs":true,
                "merge_min_overlap":18,"merge_max_mismatch_rate":0.1,"merge_min_correction_delta_q":7,
                "sort":true,"dedup":true,"on_invalid_input":"skip"}"#,
            ),
            (
                vec!["--passthrough", "--sort", "--dedup"],
                r#"{"passthrough":true,"sort":true,"dedup":true}"#,
            ),
        ] {
            let cli =
                Cli::try_parse_from(["nuclease", "--in", "reads.fastq"].into_iter().chain(flags))
                    .expect("full CLI");
            let settings: ProcessingSettings = serde_json::from_str(json).expect("JSON settings");

            assert_eq!(cli.processing, settings, "{json}");

            let context = ProcessingContext {
                enrichment: cli.enrich_index.is_some(),
                depletion: cli.deplete_index.is_some(),
                invalid_input_report: cli.invalid_input_report.is_some(),
            };

            assert!(cli.processing.validate(context).is_ok(), "{json}");
            assert!(settings.validate(context).is_ok(), "{json}");
        }
    }

    #[cfg(feature = "cli")]
    #[test]
    fn quality_bin_cli_shorthand_and_numeric_json_agree() {
        for (flags, json, expected) in [
            (vec![], "null", None),
            (vec!["--bin-qualities"], "5", Some(QualityBinCount::Five)),
            (
                vec!["--bin-qualities", "2"],
                "2",
                Some(QualityBinCount::Two),
            ),
            (
                vec!["--bin-qualities", "3"],
                "3",
                Some(QualityBinCount::Three),
            ),
            (
                vec!["--bin-qualities", "5"],
                "5",
                Some(QualityBinCount::Five),
            ),
        ] {
            let cli =
                Cli::try_parse_from(["nuclease", "--in", "reads.fastq"].into_iter().chain(flags))
                    .expect("quality CLI");
            let settings: ProcessingSettings =
                serde_json::from_str(&format!(r#"{{"bin_qualities":{json}}}"#))
                    .expect("quality JSON");

            assert_eq!(cli.processing.bin_qualities, expected);
            assert_eq!(cli.processing, settings);
        }
    }

    #[cfg(feature = "cli")]
    #[test]
    fn cli_rejects_cross_flatten_dependencies_and_invalid_values() {
        for (flags, kind) in [
            (
                vec!["--enrich-min-hits", "2"],
                ErrorKind::MissingRequiredArgument,
            ),
            (
                vec!["--deplete-min-hits", "2"],
                ErrorKind::MissingRequiredArgument,
            ),
            (
                vec![
                    "--selection-policy",
                    "depletion-veto",
                    "--enrich-index",
                    "e.fa",
                ],
                ErrorKind::MissingRequiredArgument,
            ),
            (
                vec!["--on-invalid-input", "skip"],
                ErrorKind::MissingRequiredArgument,
            ),
            (
                vec!["--passthrough", "--enrich-index", "e.fa"],
                ErrorKind::ArgumentConflict,
            ),
            (
                vec!["--passthrough", "--deplete-index", "d.fa"],
                ErrorKind::ArgumentConflict,
            ),
            (
                vec!["--passthrough", "--merge-pairs"],
                ErrorKind::ArgumentConflict,
            ),
            (
                vec!["--enrich-index", "e.fa", "--enrich-min-hits", "0"],
                ErrorKind::ValueValidation,
            ),
            (vec!["--bin-qualities", "4"], ErrorKind::ValueValidation),
            (vec!["--adapter-preset", "unknown"], ErrorKind::InvalidValue),
            (
                vec!["--selection-policy", "unknown"],
                ErrorKind::InvalidValue,
            ),
            (
                vec!["--on-invalid-input", "unknown"],
                ErrorKind::InvalidValue,
            ),
        ] {
            let error = Cli::try_parse_from(
                ["nuclease", "--in", "reads.fastq"]
                    .into_iter()
                    .chain(flags.iter().copied()),
            )
            .expect_err("invalid processing CLI");

            assert_eq!(error.kind(), kind, "{flags:?}: {error}");
        }
    }
}
