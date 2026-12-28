//! Black-box contracts for whole-stream sorting and exact sequence deduplication.

use std::{
    fmt::Write as _,
    fs,
    io::Read as _,
    path::Path,
    process::{Command, Output, Stdio},
};

use flate2::read::GzDecoder;
use serde_json::Value;
use tempfile::tempdir;

fn nuclease() -> Command {
    Command::new(env!("CARGO_BIN_EXE_nuclease"))
}

fn run(input: &Path, args: &[&str]) -> Output {
    nuclease()
        .arg("--in")
        .arg(input)
        .args(["--passthrough", "-qqq"])
        .args(args)
        .output()
        .expect("nuclease should start")
}

fn successful_stdout(output: Output) -> Vec<u8> {
    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

fn records(bytes: &[u8]) -> Vec<String> {
    let text = std::str::from_utf8(bytes).expect("ASCII FASTQ");
    let lines: Vec<_> = text.lines().collect();
    assert_eq!(lines.len() % 4, 0, "complete FASTQ records: {text}");
    lines
        .as_chunks::<4>()
        .0
        .iter()
        .map(|record| {
            assert!(record[0].starts_with('@'), "FASTQ header");
            assert!(record[2].starts_with('+'), "FASTQ separator");
            assert_eq!(record[1].len(), record[3].len(), "sequence/quality lengths");
            format!("{}\n", record.join("\n"))
        })
        .collect()
}

fn payload_multiset(bytes: &[u8]) -> Vec<String> {
    let mut result = records(bytes);
    result.sort();
    result
}

fn sequence(record: &str) -> &str {
    record.lines().nth(1).expect("FASTQ sequence")
}

fn summary(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).expect("read summary")).expect("summary JSON")
}

#[test]
fn sort_reorders_fastq_without_removing_duplicates_or_changing_payloads() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let fixture =
        b"@last description\nTTTT\n+\nIJKL\n@first\nAAAA\n+\n!#$%\n@duplicate\nAAAA\n+\nHHHH\n";
    fs::write(&input, fixture).expect("input");

    let output = successful_stdout(run(&input, &["--sort"]));

    assert_ne!(output, fixture, "sorting must not be silently ignored");
    assert_eq!(payload_multiset(&output), payload_multiset(fixture));
    assert_eq!(sequence(&records(&output)[0]), "AAAA");
    fs::write(&input, &output).expect("sorted input");
    assert_eq!(successful_stdout(run(&input, &["--sort"])), output);
}

#[test]
fn sort_fasta_output_preserves_names_sequences_and_duplicate_records() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    fs::write(
        &input,
        b"@t\nTTT\n+\nIII\n@a\nAAA\n+\n!!!\n@a2\nAAA\n+\nHHH\n",
    )
    .expect("input");

    let output = successful_stdout(run(&input, &["--sort", "--output-format", "fasta"]));

    let text = std::str::from_utf8(&output).expect("FASTA");
    // Compare whole FASTA records independently of the equal-key tie order.
    let mut actual: Vec<_> = text
        .split('>')
        .filter(|record| !record.is_empty())
        .collect();
    actual.sort_unstable();
    assert_eq!(actual, ["a\nAAA\n", "a2\nAAA\n", "t\nTTT\n"]);
    assert!(text.starts_with(">a"));
}

#[test]
fn dedup_fasta_output_retains_one_complete_representative_per_sequence() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    fs::write(
        &input,
        b"@t\nTTT\n+\nIII\n@a\nAAA\n+\n!!!\n@a\nAAA\n+\n!!!\n",
    )
    .expect("input");

    let output = successful_stdout(run(&input, &["--dedup", "--output-format", "fasta"]));

    assert_eq!(output, b">a\nAAA\n>t\nTTT\n");
}

#[test]
fn dedup_keeps_the_first_complete_sorted_representative_ignoring_name_and_quality() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    fs::write(
        &input,
        b"@z-high\nACGT\n+\nIIII\n@a-low\nACGT\n+\n!!!!\n@other\nTTTT\n+\nJJJJ\n",
    )
    .expect("input");
    let sorted = records(&successful_stdout(run(&input, &["--sort"])));
    let representative = sorted
        .iter()
        .find(|record| sequence(record) == "ACGT")
        .expect("ACGT");
    assert_eq!(representative, "@a-low\nACGT\n+\n!!!!\n");
    let other = sorted
        .iter()
        .find(|record| sequence(record) == "TTTT")
        .expect("TTTT");

    let deduplicated = records(&successful_stdout(run(&input, &["--dedup"])));

    assert_eq!(deduplicated, [representative.clone(), other.clone()]);
}

#[test]
fn dedup_implies_sort_and_explicit_sort_does_not_change_results_or_counts() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let dedup_report = temp.path().join("dedup.json");
    let both_report = temp.path().join("both.json");
    fs::write(
        &input,
        b"@t\nTTT\n+\nIII\n@a\nAAA\n+\nIII\n@a2\nAAA\n+\nHHH\n",
    )
    .expect("input");
    let dedup = successful_stdout(run(
        &input,
        &["--dedup", "--summary", dedup_report.to_str().expect("path")],
    ));
    let both = successful_stdout(run(
        &input,
        &[
            "--sort",
            "--dedup",
            "--summary",
            both_report.to_str().expect("path"),
        ],
    ));

    assert_eq!(both, dedup);
    assert_eq!(sequence(&records(&dedup)[0]), "AAA");
    for report in [summary(&dedup_report), summary(&both_report)] {
        assert_eq!(report["reads_seen"], 3);
        assert_eq!(report["reads_emitted"], 2);
        assert_eq!(report["reads_rejected"], 1);
        assert_eq!(report["reads_suppressed"], 0);
        assert_eq!(report["rejection_breakdown"][0]["code"], "duplicate");
        assert_eq!(report["rejection_breakdown"][0]["count"], 1);
    }
}

#[test]
fn dedup_uses_exact_raw_sequence_not_case_reverse_complement_or_ambiguity_equivalence() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let fixture = b"@upper\nAACG\n+\nIIII\n@lower\naacg\n+\nHHHH\n@reverse-complement\nCGTT\n+\nJJJJ\n@ambiguous-r\nAARA\n+\nIIII\n@ambiguous-n\nAANA\n+\nIIII\n";
    fs::write(&input, fixture).expect("input");

    let output = successful_stdout(run(&input, &["--dedup"]));

    assert_eq!(payload_multiset(&output), payload_multiset(fixture));
}

#[test]
fn sort_refines_sequences_that_share_a_long_packed_prefix() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    // The pinned upstream packed prefix stores 152 bases (38 bytes).
    let prefix = "A".repeat(256);
    let quality = "I".repeat(257);
    fs::write(
        &input,
        format!("@t\n{prefix}T\n+\n{quality}\n@a\n{prefix}A\n+\n{quality}\n"),
    )
    .expect("input");

    let output = records(&successful_stdout(run(&input, &["--sort"])));

    assert_eq!(output.len(), 2);
    assert_eq!(sequence(&output[0]), format!("{prefix}A"));
    assert_eq!(sequence(&output[1]), format!("{prefix}T"));
}

#[test]
fn paired_dedup_treats_ordered_mates_as_one_atomic_key_and_counts_two_rejected_reads() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("pairs.fastq");
    let report = temp.path().join("summary.json");
    fs::write(&input, b"@ab/1\nAAA\n+\nIII\n@ab/2\nCCC\n+\nHHH\n@ba/1\nCCC\n+\nJJJ\n@ba/2\nAAA\n+\nKKK\n@ac/1\nAAA\n+\nLLL\n@ac/2\nGGG\n+\nMMM\n@duplicate/1\nAAA\n+\n!!!\n@duplicate/2\nCCC\n+\n###\n")
        .expect("input");

    let output = records(&successful_stdout(run(
        &input,
        &[
            "--paired",
            "--dedup",
            "--summary",
            report.to_str().expect("path"),
        ],
    )));

    assert_eq!(output.len(), 6);
    let mut keys: Vec<_> = output
        .as_chunks::<2>()
        .0
        .iter()
        .map(|pair| {
            let r1_name = pair[0]
                .lines()
                .next()
                .expect("R1 name")
                .trim_end_matches("/1");
            let r2_name = pair[1]
                .lines()
                .next()
                .expect("R2 name")
                .trim_end_matches("/2");
            assert_eq!(r1_name, r2_name, "representatives cannot mix mates");
            (sequence(&pair[0]), sequence(&pair[1]))
        })
        .collect();
    keys.sort_unstable();
    assert_eq!(keys, [("AAA", "CCC"), ("AAA", "GGG"), ("CCC", "AAA")]);
    let report = summary(&report);
    assert_eq!(report["reads_seen"], 8);
    assert_eq!(report["reads_emitted"], 6);
    assert_eq!(report["reads_rejected"], 2);
    assert_eq!(report["reads_suppressed"], 0);
    assert_eq!(report["pairs_seen"], 4);
    assert_eq!(report["pairs_emitted"], 3);
    assert_eq!(report["pairs_rejected"], 1);
    assert_eq!(report["rejection_breakdown"][0]["code"], "duplicate");
    assert_eq!(report["rejection_breakdown"][0]["count"], 2);
}

#[test]
fn split_pair_sort_and_dedup_stay_synchronized_with_interleaved_output() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("pairs.fastq");
    let in1 = temp.path().join("r1.fastq");
    let in2 = temp.path().join("r2.fastq");
    let out1 = temp.path().join("out1.fastq");
    let out2 = temp.path().join("out2.fastq");
    let fixture = b"@t/1\nTTT\n+\nIII\n@t/2\nCCC\n+\nHHH\n@a/1\nAAA\n+\nJJJ\n@a/2\nGGG\n+\nKKK\n@a2/1\nAAA\n+\n!!!\n@a2/2\nGGG\n+\n###\n";
    fs::write(&input, fixture).expect("input");
    let input_records = records(fixture);
    fs::write(
        &in1,
        input_records.iter().step_by(2).cloned().collect::<String>(),
    )
    .expect("R1");
    fs::write(
        &in2,
        input_records
            .iter()
            .skip(1)
            .step_by(2)
            .cloned()
            .collect::<String>(),
    )
    .expect("R2");

    for flag in ["--sort", "--dedup"] {
        let interleaved = records(&successful_stdout(run(&input, &["--paired", flag])));
        successful_stdout(
            nuclease()
                .arg("--in1")
                .arg(&in1)
                .arg("--in2")
                .arg(&in2)
                .arg("--out1")
                .arg(&out1)
                .arg("--out2")
                .arg(&out2)
                .args(["--passthrough", "-qqq", flag])
                .output()
                .expect("run split pairs"),
        );
        let r1 = records(&fs::read(&out1).expect("R1 output"));
        let r2 = records(&fs::read(&out2).expect("R2 output"));
        assert_eq!(r1.len(), r2.len());
        let restored: Vec<_> = r1.into_iter().zip(r2).flat_map(|(a, b)| [a, b]).collect();
        assert_eq!(
            restored, interleaved,
            "{flag} split/interleaved equivalence"
        );
    }
}

#[test]
fn trimming_creates_duplicates_before_deduplication() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("summary.json");
    fs::write(
        &input,
        b"@trimmed\nACGTTT\n+\nIII!!!\n@already-short\nACG\n+\nIII\n",
    )
    .expect("input");

    let output = successful_stdout(
        nuclease()
            .arg("--in")
            .arg(&input)
            .args([
                "--dedup",
                "--min-length",
                "0",
                "--min-mean-q",
                "0",
                "--trim-min-q",
                "20",
                "-qqq",
            ])
            .arg("--summary")
            .arg(&report)
            .output()
            .expect("run"),
    );

    let output = records(&output);
    assert_eq!(output.len(), 1);
    assert_eq!(sequence(&output[0]), "ACG");
    assert_eq!(output[0].lines().nth(3), Some("III"));
    let report = summary(&report);
    assert_eq!(report["reads_seen"], 2);
    assert_eq!(report["reads_emitted"], 1);
    assert_eq!(report["reads_rejected"], 1);
    assert_eq!(report["rejection_breakdown"][0]["code"], "duplicate");
}

#[test]
fn filtered_reads_never_enter_the_duplicate_set() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("summary.json");
    fs::write(
        &input,
        b"@bad1\nAAA\n+\n!!!\n@bad2\nAAA\n+\n!!!\n@good\nAAA\n+\nIII\n",
    )
    .expect("input");

    let output = successful_stdout(
        nuclease()
            .arg("--in")
            .arg(&input)
            .args([
                "--dedup",
                "--min-length",
                "0",
                "--min-mean-q",
                "20",
                "--trim-min-q",
                "0",
                "-qqq",
            ])
            .arg("--summary")
            .arg(&report)
            .output()
            .expect("run"),
    );

    assert_eq!(output, b"@good\nAAA\n+\nIII\n");
    let report = summary(&report);
    assert_eq!(report["reads_rejected"], 2);
    assert_eq!(
        report["rejection_breakdown"]
            .as_array()
            .expect("breakdown")
            .len(),
        1
    );
    assert_eq!(report["rejection_breakdown"][0]["code"], "low_mean_quality");
    assert_eq!(report["rejection_breakdown"][0]["count"], 2);
}

#[test]
fn sort_memory_requires_a_positive_integer_before_any_output_is_opened() {
    let temp = tempdir().expect("tempdir");
    let output_path = temp.path().join("output.fastq");
    for value in ["0", "-1", "1.5", "invalid", "184467440737095516160"] {
        fs::write(&output_path, b"sentinel").expect("sentinel");
        let output = nuclease()
            .args(["--in", "missing.fastq", "--sort"])
            .arg(format!("--sort-memory-mib={value}"))
            .arg("--out")
            .arg(&output_path)
            .output()
            .expect("run");
        assert_eq!(
            output.status.code(),
            Some(2),
            "value {value}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(fs::read(&output_path).expect("output"), b"sentinel");
    }
}

#[test]
fn invalid_sort_resource_combinations_fail_before_opening_output() {
    let temp = tempdir().expect("tempdir");
    let output_path = temp.path().join("output.fastq");
    for args in [
        vec!["--sort-memory-mib", "1"],
        vec!["--sort-temp-dir", temp.path().to_str().expect("path")],
        vec!["--sort-spill-compression", "none"],
        vec!["--dedup", "--sort-spill-compression", "gzip"],
    ] {
        fs::write(&output_path, b"sentinel").expect("sentinel");
        let output = nuclease()
            .args(["--in", "missing.fastq"])
            .args(args)
            .arg("--out")
            .arg(&output_path)
            .output()
            .expect("run");
        assert_eq!(
            output.status.code(),
            Some(2),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(fs::read(&output_path).expect("output"), b"sentinel");
    }
}

#[test]
fn merge_and_sort_keep_merged_singles_and_complete_unmerged_pairs() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("pairs.fastq");
    let report = temp.path().join("summary.json");
    fs::write(&input, mixed_merge_fixture()).expect("input");

    let output = records(&successful_stdout(run_merge(
        &input,
        &["--sort", "--summary", report.to_str().expect("path")],
    )));

    assert_eq!(output.len(), 6);
    assert_eq!(sequence(&output[0]), "AAAAAAAAAAAA");
    assert_eq!(sequence(&output[1]), "CCCCCCCCCCCC");
    assert_eq!(sequence(&output[2]), "AAAAAAAAAAAA");
    assert_eq!(sequence(&output[3]), "CCCCCCCCCCCC");
    assert_eq!(
        sequence(&output[4]),
        "ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC"
    );
    assert_eq!(sequence(&output[5]), sequence(&output[4]));
    for pair in output[..4].as_chunks::<2>().0 {
        assert_eq!(
            pair[0].lines().next().expect("R1").trim_end_matches("/1"),
            pair[1].lines().next().expect("R2").trim_end_matches("/2"),
            "sorting cannot mix mates between equal-sequence pairs"
        );
        assert_eq!(pair[0].lines().nth(3), Some("IIIIIIIIIIII"));
        assert_eq!(pair[1].lines().nth(3), Some("JJJJJJJJJJJJ"));
    }
    let mut merged_names: Vec<_> = output[4..]
        .iter()
        .map(|record| record.lines().next().expect("merged header"))
        .collect();
    merged_names.sort_unstable();
    assert_eq!(merged_names, ["@merged-a", "@merged-z"]);
    assert_mixed_merge_counts(&summary(&report), false);
}

#[test]
fn merge_and_dedup_remove_one_merged_read_and_one_whole_pair_once() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("pairs.fastq");
    let report = temp.path().join("summary.json");
    fs::write(&input, mixed_merge_fixture()).expect("input");
    let mut dedup_output = None;

    for flags in [vec!["--dedup"], vec!["--sort", "--dedup"]] {
        let mut args = flags;
        args.extend(["--summary", report.to_str().expect("path")]);
        let output = successful_stdout(run_merge(&input, &args));
        let actual = records(&output);
        assert_eq!(actual.len(), 3);
        assert_eq!(actual[0], "@pair-a/1\nAAAAAAAAAAAA\n+\nIIIIIIIIIIII\n");
        assert_eq!(actual[1], "@pair-a/2\nCCCCCCCCCCCC\n+\nJJJJJJJJJJJJ\n");
        assert_eq!(actual[2].lines().next(), Some("@merged-a"));
        assert_eq!(
            sequence(&actual[2]),
            "ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC"
        );
        assert_mixed_merge_counts(&summary(&report), true);
        if let Some(expected) = &dedup_output {
            assert_eq!(&output, expected, "both flags must not add a second pass");
        }
        dedup_output = Some(output);
    }
}

fn assert_mixed_merge_counts(report: &Value, dedup: bool) {
    assert_eq!(report["reads_seen"], 8);
    assert_eq!(report["reads_emitted"], if dedup { 3 } else { 6 });
    assert_eq!(report["reads_rejected"], if dedup { 3 } else { 0 });
    assert_eq!(report["reads_suppressed"], 0);
    assert_eq!(report["pairs_seen"], 4);
    // A successfully merged single is still one emitted pair group.
    assert_eq!(report["pairs_emitted"], if dedup { 2 } else { 4 });
    assert_eq!(report["pairs_rejected"], if dedup { 2 } else { 0 });
    let breakdown = report["rejection_breakdown"].as_array().expect("breakdown");
    assert_eq!(breakdown.len(), usize::from(dedup));
    if dedup {
        assert_eq!(breakdown[0]["code"], "duplicate");
        assert_eq!(breakdown[0]["count"], 3);
    }
}

#[test]
fn merge_with_set_operations_reports_missing_input_without_a_success_summary() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("missing.fastq");
    let report = temp.path().join("summary.json");
    for flag in ["--sort", "--dedup"] {
        let output = run_merge(&input, &[flag, "--summary", report.to_str().expect("path")]);
        assert_eq!(
            output.status.code(),
            Some(66),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, b"");
        assert!(!report.exists());
    }
}

#[test]
fn invalid_pair_after_mixed_merge_units_never_drains_buffered_output_or_writes_summary() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("pairs.fastq");
    let report = temp.path().join("summary.json");
    let invalid_report = temp.path().join("invalid.jsonl");
    let spill = temp.path().join("spill");
    fs::create_dir(&spill).expect("spill directory");
    for suffix in [
        "@orphan/1\nAAAA\n+\nIIII\n",
        "@left/1\nAAAA\n+\nIIII\n@wrong/2\nCCCC\n+\nIIII\n",
    ] {
        fs::write(&input, format!("{}{suffix}", mixed_merge_fixture())).expect("input");
        for flag in ["--sort", "--dedup"] {
            let output = run_merge(
                &input,
                &[
                    flag,
                    "--summary",
                    report.to_str().expect("path"),
                    "--invalid-input-report",
                    invalid_report.to_str().expect("path"),
                    "--sort-temp-dir",
                    spill.to_str().expect("path"),
                ],
            );
            assert_eq!(
                output.status.code(),
                Some(65),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            assert!(
                output.stdout.is_empty(),
                "failed admission cannot drain valid mixed units"
            );
            assert!(
                !report.exists(),
                "failed admission cannot publish a success summary"
            );
            let event: Value = serde_json::from_str(
                fs::read_to_string(&invalid_report)
                    .expect("invalid report")
                    .trim(),
            )
            .expect("event");
            assert_eq!(event["continued"], false);
            assert_eq!(
                event["kind"],
                if suffix.starts_with("@orphan") {
                    "missing_mate"
                } else {
                    "pair_identifier_mismatch"
                }
            );
            assert_eq!(fs::read_dir(&spill).expect("spill directory").count(), 0);
        }
    }
}

fn mixed_merge_fixture() -> String {
    // Mergeable reverse-complement and unmergeable homopolymer fixtures from tests/cli.rs.
    let mut fixture = String::new();
    for name in ["merged-z", "merged-a"] {
        writeln!(fixture, "@{name}/1\nACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@{name}/2\nGATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII").expect("merged fixture");
    }
    for name in ["pair-z", "pair-a"] {
        writeln!(
            fixture,
            "@{name}/1\nAAAAAAAAAAAA\n+\nIIIIIIIIIIII\n@{name}/2\nCCCCCCCCCCCC\n+\nJJJJJJJJJJJJ"
        )
        .expect("unmerged fixture");
    }
    fixture
}

fn run_merge(input: &Path, args: &[&str]) -> Output {
    nuclease()
        .arg("--in")
        .arg(input)
        .args([
            "--paired",
            "--merge-pairs",
            "--adapter-preset",
            "none",
            "--min-length",
            "1",
            "--min-mean-q",
            "0",
            "--trim-min-q",
            "0",
            "-qqq",
        ])
        .args(args)
        .output()
        .expect("run merging")
}

fn spill_fixture() -> String {
    // More than 1 MiB of sequence/quality payload, but bounded to a few MiB.
    let mut fixture = String::new();
    for index in (0..600).rev() {
        let base = if index % 2 == 0 { 'A' } else { 'T' };
        let sequence = base.to_string().repeat(2048);
        // Unique lowest-quality representatives, plus many genuine comparator ties.
        let quality = match index {
            0 => "!",
            1 => "#",
            _ => "I",
        }
        .repeat(2048);
        writeln!(fixture, "@read-{index:04}\n{sequence}\n+\n{quality}").expect("format fixture");
    }
    fixture
}

#[test]
fn forced_spills_match_default_budget_for_sort_and_dedup_and_leave_no_temp_files() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let spill = temp.path().join("spill");
    fs::create_dir(&spill).expect("spill directory");
    fs::write(&input, spill_fixture()).expect("input");
    for flag in ["--sort", "--dedup"] {
        let expected = successful_stdout(run(&input, &[flag]));
        let output = successful_stdout(run(
            &input,
            &[
                flag,
                "--sort-memory-mib",
                "1",
                "--sort-temp-dir",
                spill.to_str().expect("path"),
            ],
        ));
        let actual_records = records(&output);
        if flag == "--sort" {
            // Singles compare sequence and quality, not names: tied names may reorder.
            assert!(
                payload_multiset(&output) == payload_multiset(&expected),
                "spilling must preserve the complete record multiset"
            );
            assert!(
                actual_records.windows(2).all(|pair| {
                    (sequence(&pair[0]), pair[0].lines().nth(3))
                        <= (sequence(&pair[1]), pair[1].lines().nth(3))
                }),
                "homopolymer fixture must be monotonic by sequence then quality"
            );
        } else {
            assert!(
                output == expected,
                "unique minimum-quality representatives must match across budgets"
            );
            assert_eq!(actual_records[0].lines().next(), Some("@read-0000"));
            assert_eq!(actual_records[1].lines().next(), Some("@read-0001"));
        }
        assert_eq!(actual_records.len(), if flag == "--sort" { 600 } else { 2 });
        assert_eq!(
            fs::read_dir(&spill).expect("spill directory").count(),
            0,
            "{flag}: temporary runs cleaned up"
        );
    }
}

#[test]
fn spill_compression_preserves_representatives_counts_and_gzip_fasta_output() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("summary.json");
    let spill = temp.path().join("spill");
    fs::create_dir(&spill).expect("spill directory");
    fs::write(&input, spill_fixture()).expect("input");
    let expected = format!(
        ">read-0000\n{}\n>read-0001\n{}\n",
        "A".repeat(2048),
        "T".repeat(2048)
    );

    for codec in [
        None,
        Some("zstd"),
        Some("lz4"),
        Some("snappy"),
        Some("none"),
    ] {
        let mut args = vec![
            "--dedup",
            "--sort-memory-mib",
            "1",
            "--sort-temp-dir",
            spill.to_str().expect("path"),
            "--summary",
            report.to_str().expect("path"),
            "--output-format",
            "fasta",
            "--output-encoding",
            "gzip",
        ];
        if let Some(codec) = codec {
            args.extend(["--sort-spill-compression", codec]);
        }
        let bytes = successful_stdout(run(&input, &args));
        let mut fasta = String::new();
        GzDecoder::new(&bytes[..])
            .read_to_string(&mut fasta)
            .expect("valid gzip output");
        assert_eq!(fasta, expected, "{codec:?}");

        let counts = summary(&report);
        assert_eq!(counts["reads_emitted"], 2);
        assert_eq!(counts["reads_rejected"], 598);
        assert_eq!(counts["rejection_breakdown"][0]["code"], "duplicate");
        assert_eq!(fs::read_dir(&spill).expect("spill directory").count(), 0);
    }
}

#[test]
fn malformed_input_after_spilling_fails_and_cleans_temporary_runs() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let spill = temp.path().join("spill");
    let report = temp.path().join("summary.json");
    fs::create_dir(&spill).expect("spill directory");
    let fixture = format!("{}@truncated\nACGT\n+\n", spill_fixture());
    fs::write(&input, fixture).expect("input");

    let output = run(
        &input,
        &[
            "--sort",
            "--sort-memory-mib",
            "1",
            "--sort-temp-dir",
            spill.to_str().expect("path"),
            "--summary",
            report.to_str().expect("path"),
        ],
    );

    assert!(
        !output.status.success(),
        "truncated FASTQ cannot report success"
    );
    assert!(
        output.stdout.is_empty(),
        "a failed ingress must not drain sorted records"
    );
    assert!(
        !report.exists(),
        "failed ingress must not write a success summary"
    );
    assert_eq!(fs::read_dir(&spill).expect("spill directory").count(), 0);
}

#[test]
fn paired_spills_preserve_whole_pairs_and_the_same_dedup_representatives() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("pairs.fastq");
    let spill = temp.path().join("spill");
    fs::create_dir(&spill).expect("spill directory");
    let mut fixture = String::new();
    let quality = "I".repeat(2048);
    let prefix = "A".repeat(32);
    for index in (0..300).rev() {
        // The stored eight bytes tie. The full packed order puts N before C
        // at base 33, whereas comparing raw bytes here would reverse them.
        let base = if index % 2 == 0 { "N" } else { "C" };
        let r1 = format!("{prefix}{}", base.repeat(quality.len() - prefix.len()));
        let r2 = if index % 3 == 0 { "C" } else { "G" }.repeat(2048);
        writeln!(
            fixture,
            "@pair-{index:04}/1\n{r1}\n+\n{quality}\n@pair-{index:04}/2\n{r2}\n+\n{quality}"
        )
        .expect("format pair");
    }
    fs::write(&input, fixture).expect("input");

    for flag in ["--sort", "--dedup"] {
        let expected = successful_stdout(run(&input, &["--paired", flag]));
        let output = successful_stdout(run(
            &input,
            &[
                "--paired",
                flag,
                "--sort-spill-compression",
                "none",
                "--sort-memory-mib",
                "1",
                "--sort-temp-dir",
                spill.to_str().expect("path"),
            ],
        ));
        assert!(output == expected, "{flag}: whole-pair spill equivalence");
        let rows = records(&output);
        if flag == "--dedup" {
            // The input is reversed and all qualities tie. Full names decide
            // which complete pair survives each of (N,C), (N,G), (C,C), (C,G).
            let names: Vec<_> = rows.iter().filter_map(|row| row.lines().next()).collect();
            assert_eq!(
                names,
                [
                    "@pair-0000/1",
                    "@pair-0000/2",
                    "@pair-0002/1",
                    "@pair-0002/2",
                    "@pair-0003/1",
                    "@pair-0003/2",
                    "@pair-0001/1",
                    "@pair-0001/2",
                ]
            );
        } else {
            assert_eq!(rows.len(), 600);
        }
        assert_eq!(fs::read_dir(&spill).expect("spill directory").count(), 0);
    }
}

#[test]
fn unusable_sort_temp_directory_cannot_report_success() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let not_directory = temp.path().join("file");
    let missing_directory = temp.path().join("missing");
    fs::write(&input, spill_fixture()).expect("input");
    fs::write(&not_directory, b"not a directory").expect("file");

    for directory in [&not_directory, &missing_directory] {
        let output = run(
            &input,
            &[
                "--sort",
                "--sort-memory-mib",
                "1",
                "--sort-temp-dir",
                directory.to_str().expect("path"),
            ],
        );
        assert!(
            !output.status.success(),
            "an unusable spill directory must fail: {}",
            directory.display()
        );
    }
    assert_eq!(
        fs::read(&not_directory).expect("original file"),
        b"not a directory"
    );
}

#[test]
fn adapter_trimming_creates_duplicates_before_the_set_stage() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("summary.json");
    let insert = "ACGTTGCACGTA";
    let with_adapter = format!("{insert}AGATCGGAAGAGCACACGTCTGAACTCCAGTCA");
    fs::write(
        &input,
        format!(
            "@adapter\n{with_adapter}\n+\n{}\n@clean\n{insert}\n+\n{}\n",
            "I".repeat(with_adapter.len()),
            "H".repeat(insert.len())
        ),
    )
    .expect("input");

    let output = successful_stdout(
        nuclease()
            .arg("--in")
            .arg(&input)
            .args([
                "--dedup",
                "--adapter-preset",
                "illumina-truseq",
                "--min-length",
                "0",
                "--min-mean-q",
                "0",
                "--trim-min-q",
                "0",
                "-qqq",
            ])
            .arg("--summary")
            .arg(&report)
            .output()
            .expect("run"),
    );

    assert_eq!(
        output,
        format!("@clean\n{insert}\n+\n{}\n", "H".repeat(insert.len())).as_bytes()
    );
    let report = summary(&report);
    assert_eq!(report["reads_seen"], 2);
    assert_eq!(report["reads_emitted"], 1);
    assert_eq!(report["reads_rejected"], 1);
    assert_eq!(report["rejection_breakdown"][0]["code"], "duplicate");
    assert!(
        report["transform_breakdown"]
            .as_array()
            .expect("transforms")
            .iter()
            .any(|entry| entry["code"] == "trim_adapters" && entry["count"] == 1)
    );
}

#[test]
fn dedup_counts_only_surviving_pairs_after_quality_rejection_and_mate_suppression() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("pairs.fastq");
    let report = temp.path().join("summary.json");
    fs::write(&input, b"@bad/1\nAAA\n+\n!!!\n@bad/2\nCCC\n+\nIII\n@good/1\nAAA\n+\nIII\n@good/2\nCCC\n+\nIII\n@duplicate/1\nAAA\n+\nHHH\n@duplicate/2\nCCC\n+\nHHH\n").expect("input");

    let output = successful_stdout(
        nuclease()
            .arg("--in")
            .arg(&input)
            .args([
                "--paired",
                "--dedup",
                "--min-length",
                "0",
                "--min-mean-q",
                "20",
                "--trim-min-q",
                "0",
                "-qqq",
            ])
            .arg("--summary")
            .arg(&report)
            .output()
            .expect("run"),
    );

    assert_eq!(
        output,
        b"@duplicate/1\nAAA\n+\nHHH\n@duplicate/2\nCCC\n+\nHHH\n"
    );
    let report = summary(&report);
    assert_eq!(report["reads_seen"], 6);
    assert_eq!(report["reads_emitted"], 2);
    assert_eq!(report["reads_rejected"], 3);
    assert_eq!(report["reads_suppressed"], 1);
    assert_eq!(report["pairs_seen"], 3);
    assert_eq!(report["pairs_emitted"], 1);
    assert_eq!(report["pairs_rejected"], 2);
    let breakdown = report["rejection_breakdown"].as_array().expect("breakdown");
    assert_eq!(breakdown.len(), 2);
    assert!(
        breakdown
            .iter()
            .any(|entry| entry["code"] == "duplicate" && entry["count"] == 2)
    );
    assert!(
        breakdown
            .iter()
            .any(|entry| entry["code"] == "low_mean_quality" && entry["count"] == 1)
    );
}

#[test]
fn an_empty_postfilter_set_finishes_successfully_without_duplicate_rejections() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("summary.json");
    fs::write(&input, b"@short/1\nAAA\n+\nIII\n@short/2\nAAA\n+\nIII\n").expect("input");

    for paired in [false, true] {
        for flag in ["--sort", "--dedup"] {
            let mut command = nuclease();
            command
                .arg("--in")
                .arg(&input)
                .args([flag, "--min-length", "10", "-qqq"])
                .arg("--summary")
                .arg(&report);
            if paired {
                command.arg("--paired");
            }
            let output = successful_stdout(command.output().expect("run"));
            assert_eq!(output, b"");
            let report = summary(&report);
            assert_eq!(report["reads_seen"], 2);
            assert_eq!(report["reads_emitted"], 0);
            assert_eq!(report["reads_rejected"], 2);
            assert_eq!(report["reads_suppressed"], 0);
            assert_eq!(
                report["rejection_breakdown"]
                    .as_array()
                    .expect("breakdown")
                    .len(),
                1
            );
            assert_eq!(report["rejection_breakdown"][0]["code"], "too_short");
            if paired {
                assert_eq!(report["pairs_seen"], 1);
                assert_eq!(report["pairs_emitted"], 0);
                assert_eq!(report["pairs_rejected"], 1);
            }
        }
    }
}

#[test]
fn both_set_flags_accept_resource_overrides_without_a_second_observable_pass() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let spill = temp.path().join("spill");
    let report = temp.path().join("summary.json");
    fs::create_dir(&spill).expect("spill directory");
    fs::write(&input, b"@high\nAAA\n+\nIII\n@low\nAAA\n+\n!!!\n").expect("input");

    let output = successful_stdout(run(
        &input,
        &[
            "--sort",
            "--dedup",
            "--sort-memory-mib",
            "1",
            "--sort-temp-dir",
            spill.to_str().expect("path"),
            "--summary",
            report.to_str().expect("path"),
        ],
    ));

    assert_eq!(output, b"@low\nAAA\n+\n!!!\n");
    let report = summary(&report);
    assert_eq!(report["reads_seen"], 2);
    assert_eq!(report["reads_emitted"], 1);
    assert_eq!(report["reads_rejected"], 1);
    assert_eq!(report["rejection_breakdown"][0]["count"], 1);
    assert_eq!(fs::read_dir(&spill).expect("spill directory").count(), 0);
}

#[cfg(unix)]
#[test]
fn closed_downstream_pipe_during_sorted_drain_fails_and_cleans_spills_without_summary() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let spill = temp.path().join("spill");
    let report = temp.path().join("summary.json");
    fs::create_dir(&spill).expect("spill directory");
    let mut fixture = String::new();
    let suffix = "A".repeat(2038);
    let quality = "I".repeat(2048);
    for index in 0..600 {
        // Unique raw sequences ensure dedup still fills the output writer.
        let prefix: String = (0..10)
            .map(|bit| if index & (1 << bit) == 0 { 'A' } else { 'T' })
            .collect();
        writeln!(fixture, "@read-{index}\n{prefix}{suffix}\n+\n{quality}").expect("fixture");
    }
    fs::write(&input, fixture).expect("input");

    for flag in ["--sort", "--dedup"] {
        let mut child = nuclease()
            .arg("--in")
            .arg(&input)
            .args(["--passthrough", flag, "--sort-memory-mib", "1", "-qqq"])
            .arg("--sort-temp-dir")
            .arg(&spill)
            .arg("--summary")
            .arg(&report)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("start");
        drop(child.stdout.take().expect("piped stdout"));
        let output = child.wait_with_output().expect("wait for output error");

        assert_eq!(
            output.status.code(),
            Some(74),
            "{flag}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains("required output stdout was closed before nuclease finished writing"),
            "{stderr}"
        );
        assert!(
            !report.exists(),
            "failed drain cannot publish a success summary"
        );
        assert_eq!(fs::read_dir(&spill).expect("spill directory").count(), 0);
    }
}
