//! CLI contract tests for `nuclease`.

use std::{
    fmt::Write as _,
    fs,
    process::{Command, Stdio},
};

use deacon::{Index, MinimizerVec};
use serde_json::Value;
use tempfile::tempdir;

fn nuclease() -> Command {
    Command::new(env!("CARGO_BIN_EXE_nuclease"))
}

fn run_stage_summary(fixture: &[u8], args: &[&str]) -> (Value, Vec<u8>) {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("summary.json");
    fs::write(&input, fixture).expect("write input");
    let output = nuclease()
        .arg("--in")
        .arg(&input)
        .args(args)
        .arg("--summary")
        .arg(&report)
        .arg("-qqq")
        .output()
        .expect("run nuclease");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let summary =
        serde_json::from_slice(&fs::read(report).expect("read summary")).expect("summary JSON");
    (summary, output.stdout)
}

fn drained_stages(summary: &Value) -> &[Value] {
    let plan = summary["plan"].as_object().expect("registered plan object");
    assert_eq!(plan["drained"], true);
    let stages = plan["stages"].as_array().expect("logical stages");
    for (index, stage) in stages.iter().enumerate() {
        assert_eq!(stage["index"], index, "stage indexes follow logical order");
        assert_ne!(stage["code"].as_str().expect("operation code"), "");
        for boundary in ["entered", "emitted"] {
            for counter in ["units", "records", "bases"] {
                assert!(
                    stage[boundary][counter].as_u64().is_some(),
                    "stage {index} {boundary}.{counter} must be a u64: {stage}"
                );
            }
        }
    }
    for adjacent in stages.windows(2) {
        assert_eq!(
            adjacent[0]["emitted"], adjacent[1]["entered"],
            "all outputs reach the next logical stage, including buffered drains"
        );
    }
    stages
}

fn assert_stage_traffic(actual: &Value, units: u64, records: u64, bases: u64) {
    assert_eq!(actual["units"], units, "unit traffic: {actual}");
    assert_eq!(actual["records"], records, "record traffic: {actual}");
    assert_eq!(actual["bases"], bases, "base traffic: {actual}");
}

#[test]
fn stage_summary_tracks_pair_merging_filtering_and_buffered_deduplication() {
    let mut fixture = String::new();
    for name in ["a", "b"] {
        writeln!(fixture, "@{name}/1\nACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@{name}/2\nGATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII")
            .expect("mergeable pair fixture");
    }
    fixture.push_str("@short/1\nAA\n+\nII\n@short/2\nAA\n+\nII\n");
    let (summary, output) = run_stage_summary(
        fixture.as_bytes(),
        &[
            "--paired",
            "--merge-pairs",
            "--merge-min-overlap",
            "4",
            "--min-length",
            "3",
            "--min-mean-q",
            "0",
            "--min-entropy",
            "0",
            "--sort",
            "--dedup",
        ],
    );
    let stages = drained_stages(&summary);
    let merge = stages.first().expect("merge stage");
    assert_eq!(merge["code"], "merge_pairs");
    assert_stage_traffic(&merge["entered"], 3, 6, 228);
    assert_stage_traffic(&merge["emitted"], 3, 4, 116);
    let dedup = stages.last().expect("dedup stage");
    assert_eq!(dedup["code"], "dedup");
    assert_stage_traffic(&dedup["entered"], 2, 2, 112);
    assert_stage_traffic(&dedup["emitted"], 1, 1, 56);
    let filtering: Vec<_> = stages[1..stages.len() - 1]
        .iter()
        .filter(|stage| stage["entered"] != stage["emitted"])
        .collect();
    assert_eq!(filtering.len(), 1, "only length filtering removes traffic");
    assert_stage_traffic(&filtering[0]["entered"], 3, 4, 116);
    assert_stage_traffic(&filtering[0]["emitted"], 2, 2, 112);
    assert_ne!(filtering[0]["code"], "too_short");
    assert_eq!(summary["reads_seen"], 6);
    assert_eq!(summary["reads_emitted"], 1);
    assert_eq!(summary["reads_rejected"], 3);
    assert_eq!(summary["reads_suppressed"], 0);
    assert_eq!(summary["pairs_seen"], 3);
    assert_eq!(summary["pairs_emitted"], 1);
    assert_eq!(summary["pairs_rejected"], 2);
    assert_eq!(summary["transform_breakdown"][0]["code"], "merge_pairs");
    assert_eq!(summary["transform_breakdown"][0]["count"], 2);
    for (code, count) in [("too_short", 2), ("duplicate", 1)] {
        let rejection = summary["rejection_breakdown"]
            .as_array()
            .expect("rejections")
            .iter()
            .find(|entry| entry["code"] == code)
            .expect("rejection reason");
        assert_eq!(rejection["count"], count);
    }
    assert_eq!(output.split(|&byte| byte == b'\n').count(), 5);
    assert_eq!(
        output.split(|&byte| byte == b'\n').nth(1),
        Some(&b"ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC"[..])
    );
}

#[test]
fn stage_summary_distinguishes_disabled_steps_from_enabled_unreached_steps() {
    let (summary, output) = run_stage_summary(
        b"@short\nAC\n+\nII\n",
        &["--min-length", "3", "--bin-qualities", "--sort"],
    );
    assert_eq!(output, b"");
    let stages = drained_stages(&summary);
    assert!(!stages.iter().any(|stage| stage["code"] == "merge_pairs"));
    assert!(!stages.iter().any(|stage| stage["code"] == "trim_adapters"));
    assert!(stages.iter().any(|stage| stage["code"] == "quality_bin"));
    let rejection_index = stages
        .iter()
        .position(|stage| stage["entered"]["units"] == 1 && stage["emitted"]["units"] == 0)
        .expect("length filter rejects input");
    assert_stage_traffic(&stages[rejection_index]["entered"], 1, 1, 2);
    assert!(
        rejection_index + 1 < stages.len(),
        "enabled stages remain after rejection"
    );
    for stage in &stages[rejection_index + 1..] {
        assert_stage_traffic(&stage["entered"], 0, 0, 0);
        assert_stage_traffic(&stage["emitted"], 0, 0, 0);
    }
    assert_eq!(stages.last().expect("sort stage")["code"], "sort");
    assert_eq!(summary["reads_seen"], 1);
    assert_eq!(summary["reads_rejected"], 1);
    assert_eq!(summary["reads_emitted"], 0);
    assert_eq!(summary["transform_breakdown"], serde_json::json!([]));
}

#[test]
fn stage_summary_registers_an_empty_passthrough_plan() {
    let fixture = b"@read\nACGT\n+\nIIII\n";
    let (summary, output) = run_stage_summary(fixture, &["--passthrough"]);
    assert_eq!(output, fixture);
    assert_eq!(drained_stages(&summary).len(), 0);
    assert_eq!(summary["reads_seen"], 1);
    assert_eq!(summary["reads_emitted"], 1);
}

#[test]
fn selection_options_require_indexes_and_conflict_with_passthrough() {
    let configured = nuclease()
        .args(["--in", "reads.fastq", "--enrich-index", "missing.index"])
        .output()
        .expect("run");
    assert_eq!(configured.status.code(), Some(66));
    for args in [
        vec!["--enrich-min-hits", "2"],
        vec!["--deplete-min-hits", "2"],
        vec!["--selection-policy", "depletion-veto"],
        vec!["--enrich-index", "index", "--passthrough"],
        vec!["--deplete-index", "index", "--deplete-min-hits", "0"],
    ] {
        let output = nuclease()
            .args(["--in", "reads.fastq"])
            .args(args)
            .output()
            .expect("run");
        assert_eq!(output.status.code(), Some(2));
    }
}

#[test]
fn selection_hit_thresholds_accept_positive_usize_values() {
    let temp = tempdir().expect("tempdir should exist");
    let missing_index = temp.path().join("missing.index");
    let maximum = usize::MAX.to_string();
    let overflow = format!("{maximum}0");

    for (index_flag, threshold_flag) in [
        ("--enrich-index", "--enrich-min-hits"),
        ("--deplete-index", "--deplete-min-hits"),
    ] {
        for (value, expected_status) in [
            ("0", 2),
            ("-1", 2),
            ("invalid", 2),
            (overflow.as_str(), 2),
            ("1", 66),
            (maximum.as_str(), 66),
        ] {
            // Valid values proceed to index loading; invalid values stop at CLI parsing.
            let output = nuclease()
                .args(["--in", "reads.fastq", index_flag])
                .arg(&missing_index)
                .arg(format!("{threshold_flag}={value}"))
                .output()
                .expect("nuclease should run");
            assert_eq!(
                output.status.code(),
                Some(expected_status),
                "{threshold_flag}={value}: {}",
                String::from_utf8_lossy(&output.stderr),
            );
        }
    }
}

#[test]
fn selection_reports_atomic_pair_rejections_and_uses_pooled_hits() {
    let temp = tempdir().expect("tempdir");
    let index = temp.path().join("enrich.idx");
    // Produced with the pinned library, not an independently versioned Deacon producer.
    let fixture = Index::from_minimizers(3, 1, MinimizerVec::U64(vec![0, 21])).expect("index");
    deacon::write_index_to_path(&fixture, &index).expect("write index");
    let input = temp.path().join("reads.fastq");
    let summary = temp.path().join("summary.json");
    fs::write(
        &input,
        b"@a/1\nAAA\n+\nIII\n@a/2\nCCC\n+\nIII\n@b/1\nAAA\n+\nIII\n@b/2\nAAA\n+\nIII\n",
    )
    .expect("input");
    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("path"),
            "--paired",
            "--enrich-index",
            index.to_str().expect("path"),
            "--min-length",
            "0",
            "--min-mean-q",
            "0",
            "--summary",
            summary.to_str().expect("path"),
            "-qqq",
        ])
        .output()
        .expect("run");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"@a/1\nAAA\n+\nIII\n@a/2\nCCC\n+\nIII\n");
    let summary: Value =
        serde_json::from_slice(&fs::read(summary).expect("summary")).expect("JSON");
    assert_eq!(summary["reads_rejected"], 2);
    assert_eq!(summary["reads_suppressed"], 0);
    assert_eq!(summary["rejection_breakdown"][0]["code"], "not_selected");
    assert_eq!(summary["rejection_breakdown"][0]["count"], 2);
}

#[test]
fn corrupt_index_is_malformed_before_input_or_output_open() {
    let temp = tempdir().expect("tempdir");
    let index = temp.path().join("bad.idx");
    let output_path = temp.path().join("output.fastq");
    fs::write(&index, b"bad").expect("index");
    let output = nuclease()
        .args([
            "--in",
            "missing.fastq",
            "--enrich-index",
            index.to_str().expect("path"),
            "--out",
            output_path.to_str().expect("path"),
        ])
        .output()
        .expect("run");
    assert_eq!(output.status.code(), Some(65));
    assert!(String::from_utf8_lossy(&output.stderr).contains("enrichment"));
    assert!(!output_path.exists());
}

#[test]
fn truncated_indexes_are_malformed_before_input_or_output_open() {
    let temp = tempdir().expect("tempdir");
    let index_path = temp.path().join("truncated.idx");
    let output_path = temp.path().join("output.fastq");
    let fixture = Index::from_minimizers(3, 1, MinimizerVec::U64(vec![0, 21])).expect("index");
    let mut bytes = Vec::new();
    deacon::write_index(&fixture, &mut bytes).expect("serialize index");

    for length in 0..bytes.len() {
        fs::write(&index_path, &bytes[..length]).expect("truncated index");
        let output = nuclease()
            .args(["--in", "missing.fastq", "--deplete-index"])
            .arg(&index_path)
            .arg("--out")
            .arg(&output_path)
            .output()
            .expect("run");
        assert_eq!(output.status.code(), Some(65), "prefix length {length}");
        assert!(String::from_utf8_lossy(&output.stderr).contains("depletion"));
        assert_eq!(output.stdout, b"");
        assert!(!output_path.exists());
    }
}

#[test]
fn selection_rejects_pair_before_merge() {
    let temp = tempdir().expect("tempdir");
    let index = temp.path().join("empty.idx");
    let fixture = Index::from_minimizers(3, 1, MinimizerVec::U64(vec![])).expect("index");
    deacon::write_index_to_path(&fixture, &index).expect("write index");
    let input = temp.path().join("reads.fastq");
    let summary = temp.path().join("summary.json");
    fs::write(&input, b"@read/1\nACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@read/2\nGATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n").expect("input");
    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("path"),
            "--paired",
            "--merge-pairs",
            "--enrich-index",
            index.to_str().expect("path"),
            "--summary",
            summary.to_str().expect("path"),
            "-qqq",
        ])
        .output()
        .expect("run");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"");
    let summary: Value =
        serde_json::from_slice(&fs::read(summary).expect("summary")).expect("JSON");
    assert_eq!(summary["reads_rejected"], 2);
    assert_eq!(summary["reads_suppressed"], 0);
}

#[test]
fn selection_cli_combines_independent_index_thresholds() {
    let temp = tempdir().expect("tempdir");
    let enrich = temp.path().join("enrich.idx");
    let deplete = temp.path().join("deplete.idx");
    deacon::write_index_to_path(
        &Index::from_minimizers(3, 1, MinimizerVec::U64(vec![0])).expect("index"),
        &enrich,
    )
    .expect("write");
    deacon::write_index_to_path(
        &Index::from_minimizers(3, 1, MinimizerVec::U64(vec![21])).expect("index"),
        &deplete,
    )
    .expect("write");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@neither\nNNN\n+\nIII\n@enrich\nAAA\n+\nIII\n@deplete\nCCC\n+\nIII\n@both\nAAANCCC\n+\nIIIIIII\n").expect("input");
    for (policy, enrich_hits, deplete_hits, expected) in [
        ("depletion-veto", "1", "1", b"@enrich\nAAA\n+\nIII\n".as_slice()),
        (
            "enrichment-rescue",
            "1",
            "1",
            b"@neither\nNNN\n+\nIII\n@enrich\nAAA\n+\nIII\n@both\nAAANCCC\n+\nIIIIIII\n".as_slice(),
        ),
        ("depletion-veto", "2", "1", b"".as_slice()),
        (
            "enrichment-rescue",
            "2",
            "1",
            b"@neither\nNNN\n+\nIII\n@enrich\nAAA\n+\nIII\n".as_slice(),
        ),
        (
            "depletion-veto",
            "1",
            "2",
            b"@enrich\nAAA\n+\nIII\n@both\nAAANCCC\n+\nIIIIIII\n".as_slice(),
        ),
        (
            "enrichment-rescue",
            "1",
            "2",
            b"@neither\nNNN\n+\nIII\n@enrich\nAAA\n+\nIII\n@deplete\nCCC\n+\nIII\n@both\nAAANCCC\n+\nIIIIIII\n".as_slice(),
        ),
    ] {
        let output = nuclease()
            .args([
                "--in",
                input.to_str().expect("path"),
                "--enrich-index",
                enrich.to_str().expect("path"),
                "--deplete-index",
                deplete.to_str().expect("path"),
                "--enrich-min-hits",
                enrich_hits,
                "--deplete-min-hits",
                deplete_hits,
                "--selection-policy",
                policy,
                "--min-length",
                "0",
                "--min-mean-q",
                "0",
                "-qqq",
            ])
            .output()
            .expect("run");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, expected, "{policy}: E={enrich_hits}, D={deplete_hits}");
    }
}

#[test]
fn selection_uses_evidence_before_quality_trimming() {
    let temp = tempdir().expect("tempdir");
    let index = temp.path().join("index");
    let fixture = Index::from_minimizers(3, 1, MinimizerVec::U64(vec![0])).expect("index");
    deacon::write_index_to_path(&fixture, &index).expect("write index");
    let input = temp.path().join("reads.fastq");
    // Only the low-quality suffix contains indexed evidence. Selection must see it
    // before trimming removes it and leaves the nonmatching, high-quality prefix.
    fs::write(&input, b"@read\nCCCAAA\n+\nIII!!!\n").expect("input");
    for (index_flag, threshold_flag, expected) in [
        (
            "--enrich-index",
            "--enrich-min-hits",
            b"@read\nCCC\n+\nIII\n".as_slice(),
        ),
        ("--deplete-index", "--deplete-min-hits", b"".as_slice()),
    ] {
        let output = nuclease()
            .arg("--in")
            .arg(&input)
            .arg(index_flag)
            .arg(&index)
            .args([
                threshold_flag,
                "1",
                "--min-length",
                "0",
                "--min-mean-q",
                "0",
                "--trim-min-q",
                "20",
                "-qqq",
            ])
            .output()
            .expect("run");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, expected, "{index_flag}");
    }
}

#[cfg(unix)]
#[test]
fn index_read_failure_is_io_error() {
    let temp = tempdir().expect("tempdir");
    let output = nuclease()
        .args([
            "--in",
            "missing.fastq",
            "--deplete-index",
            temp.path().to_str().expect("path"),
        ])
        .output()
        .expect("run");
    assert_eq!(output.status.code(), Some(74));
    assert!(String::from_utf8_lossy(&output.stderr).contains("depletion"));
}

#[cfg(unix)]
fn nuclease_with_closed_stderr() -> Command {
    let mut command = Command::new("/bin/sh");
    command
        .args(["-c", "exec 2>&-; exec \"$@\"", "nuclease-shell"])
        .arg(env!("CARGO_BIN_EXE_nuclease"));
    command
}

#[test]
fn local_single_fastq_streams_cleaned_reads_and_writes_summary() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let summary = temp.path().join("summary.json");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nJJJJ\n")
        .expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--min-length",
            "4",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        output.stdout,
        b"@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nJJJJ\n"
    );

    let summary_json = fs::read_to_string(summary).expect("summary should be readable");
    let summary: Value = serde_json::from_str(&summary_json).expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 2);
    assert_eq!(summary["reads_emitted"], 2);
    assert_eq!(summary["reads_rejected"], 0);
    assert_eq!(summary["invalid_reads"], 0);
}

#[test]
fn recovered_quality_tail_avoids_default_minimum_length_rejection() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let summary = temp.path().join("summary.json");
    let sequence = "ACGT".repeat(15);
    let mut quality = vec![b'I'; sequence.len()];
    quality[10] = b'!';
    let fastq = format!(
        "@recovered-tail\n{sequence}\n+\n{}\n",
        String::from_utf8(quality).expect("quality fixture should be UTF-8")
    );
    fs::write(&input, &fastq).expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, fastq.as_bytes());

    let summary_json = fs::read_to_string(summary).expect("summary should be readable");
    let summary: Value = serde_json::from_str(&summary_json).expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 1);
    assert_eq!(summary["reads_emitted"], 1);
    assert_eq!(summary["reads_rejected"], 0);
}

#[test]
fn missing_local_input_exits_unavailable() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("missing.fastq");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert_eq!(output.status.code(), Some(66));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("failed to open local FASTQ input"));
    assert!(stderr.contains(input.to_str().expect("fixture path should be UTF-8")));
    assert!(stderr.contains("check that the path exists and is readable"));
}

#[test]
fn required_output_create_failure_exits_io() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let output_path = temp.path().join("missing-parent").join("clean.fastq");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--out",
            output_path.to_str().expect("output path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert_eq!(output.status.code(), Some(74));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("failed to create required output"));
    assert!(stderr.contains(output_path.to_str().expect("output path should be UTF-8")));
    assert!(stderr.contains("check that the parent directory exists and is writable"));
}

#[test]
fn required_invalid_input_report_create_failure_exits_io() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let report = temp
        .path()
        .join("missing-parent")
        .join("invalid-input.jsonl");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert_eq!(output.status.code(), Some(74));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("failed to create requested invalid-input JSONL report"));
    assert!(stderr.contains(report.to_str().expect("report path should be UTF-8")));
}

#[cfg(unix)]
#[test]
fn closed_downstream_pipe_exits_io_with_destination_context() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let reads = b"@read1\nACGT\n+\nIIII\n".repeat(100_000);
    fs::write(&input, reads).expect("fixture FASTQ should be writable");

    let mut child = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "-qqq",
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("nuclease should start");
    drop(
        child
            .stdout
            .take()
            .expect("nuclease stdout should be piped"),
    );

    let output = child
        .wait_with_output()
        .expect("nuclease should report its process status");

    assert_eq!(output.status.code(), Some(74));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("required output stdout was closed before nuclease finished writing"));
    assert!(stderr.contains("ensure the downstream process consumes the complete output"));
}

#[cfg(unix)]
#[test]
fn closed_stderr_does_not_change_selected_error_status() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("malformed.fastq");
    fs::write(&input, b"@bad\nACGT\n+\nI\n").expect("fixture FASTQ should be writable");

    let status = nuclease_with_closed_stderr()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "-qqq",
        ])
        .stdout(Stdio::null())
        .status()
        .expect("nuclease should run with closed stderr");

    assert_eq!(status.code(), Some(65));
}

#[cfg(unix)]
#[test]
fn plain_progress_is_best_effort_when_stderr_is_closed() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let output = temp.path().join("clean.fastq");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let status = nuclease_with_closed_stderr()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--out",
            output.to_str().expect("output path should be UTF-8"),
            "--progress-every",
            "1",
            "-qq",
        ])
        .stdout(Stdio::null())
        .status()
        .expect("nuclease should run with closed stderr");

    assert!(status.success());
    assert_eq!(
        fs::read(output).expect("output should be readable"),
        fs::read(input).expect("input should be readable")
    );
}

#[cfg(unix)]
#[test]
fn human_summary_is_best_effort_when_stderr_is_closed() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let output = temp.path().join("clean.fastq");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let status = nuclease_with_closed_stderr()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--out",
            output.to_str().expect("output path should be UTF-8"),
            "--progress-every",
            "0",
        ])
        .stdout(Stdio::null())
        .status()
        .expect("nuclease should run with closed stderr");

    assert!(status.success());
    assert!(output.exists());
}

#[cfg(unix)]
#[test]
fn tracing_is_best_effort_when_stderr_is_closed() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let output = temp.path().join("clean.fastq");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let status = nuclease_with_closed_stderr()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--out",
            output.to_str().expect("output path should be UTF-8"),
            "--progress-every",
            "0",
            "-v",
        ])
        .stdout(Stdio::null())
        .status()
        .expect("nuclease should run with closed stderr");

    assert!(status.success());
    assert!(output.exists());
}

#[test]
fn adapter_preset_defaults_to_no_adapter_trimming() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let fixture = b"@read1\nACGTAGATCGGAAG\n+\nIIIIIIIIIIIIII\n";
    fs::write(&input, fixture).expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, fixture);
}

#[test]
fn illumina_truseq_adapter_preset_trims_suffix_overlap() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACGTAGATCGGAAG\n+\nIIIIIIIIIIIIII\n")
        .expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--adapter-preset",
            "illumina-truseq",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"@read1\nACGT\n+\nIIII\n");
}

#[test]
fn adapter_preset_none_skips_adapter_trimming() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let fixture = b"@read1\nACGTAGATCGGAAG\n+\nIIIIIIIIIIIIII\n";
    fs::write(&input, fixture).expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--adapter-preset",
            "none",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, fixture);
}

#[test]
fn mgi_dnbseq_adapter_preset_trims_suffix_overlap() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACGTAAGTCGGAGG\n+\nIIIIIIIIIIIIII\n")
        .expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--adapter-preset",
            "mgi-dnbseq",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"@read1\nACGT\n+\nIIII\n");
}

#[test]
fn bin_qualities_without_value_defaults_to_five_bins() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACG\n+\n!5I\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--bin-qualities",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"@read1\nACG\n+\n%5E\n");
}

#[test]
fn bin_qualities_accepts_explicit_count_values() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACG\n+\n!5I\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--bin-qualities",
            "2",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"@read1\nACG\n+\n+??\n");
}

#[test]
fn bin_qualities_accepts_equals_form() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACG\n+\n!5I\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--bin-qualities=3",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"@read1\nACG\n+\n'5B\n");
}

#[test]
fn bin_qualities_rejects_unsupported_count_at_parse_time() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--bin-qualities",
            "4",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        !output.status.success(),
        "unsupported bin count should fail"
    );
    assert!(
        String::from_utf8_lossy(&output.stderr)
            .contains("quality bin count must be one of 2, 3, or 5"),
        "stderr should explain supported bin counts: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn bin_qualities_runs_after_mean_quality_filtering() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACGT\n+\n!!!!\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--bin-qualities",
            "2",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "10",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"");
}

#[test]
fn inert_long_read_catalogs_are_not_cli_adapter_presets() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let fixture = b"@read1\nACGTAAGAAAGTTGTC\n+\nIIIIIIIIIIIIIIII\n";
    fs::write(&input, fixture).expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--adapter-preset",
            "ont-native-barcoding-v14",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        !output.status.success(),
        "inert preset should not be accepted"
    );
}

#[test]
fn passthrough_emits_validated_reads_without_preprocessing() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let summary = temp.path().join("summary.json");
    let fixture = b"@short-adapter\nACGTAGATCGGAAG\n+\nIIIIIIIIIIIIII\n";

    fs::write(&input, fixture).expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, fixture);

    let summary_json = fs::read_to_string(summary).expect("summary should be readable");
    let summary: Value = serde_json::from_str(&summary_json).expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 1);
    assert_eq!(summary["reads_emitted"], 1);
    assert_eq!(summary["reads_rejected"], 0);
    assert_eq!(
        summary["transform_breakdown"].as_array().map(Vec::len),
        Some(0)
    );
}

#[test]
fn passthrough_rejects_merge_pairs() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--merge-pairs",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        !output.status.success(),
        "passthrough and merge-pairs should conflict"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("cannot be used with"),
        "stderr did not explain argument conflict: {stderr}"
    );
}

#[test]
fn skip_invalid_input_requires_a_durable_report() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--on-invalid-input",
            "skip",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        !output.status.success(),
        "skip without a report should fail"
    );
    assert_eq!(
        output.status.code(),
        Some(2),
        "Clap should own the missing required report relationship"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("--invalid-input-report"),
        "stderr did not require a durable invalid-input report: {stderr}"
    );
}

#[test]
fn single_parser_length_mismatch_is_terminal_under_both_policies() {
    for policy in ["error", "skip"] {
        for quality in ["I", "IIIII"] {
            let temp = tempdir().expect("tempdir should be created");
            let input = temp.path().join("reads.fastq");
            let report = temp.path().join("invalid-input.jsonl");
            let summary = temp.path().join("summary.json");
            fs::write(
                &input,
                format!("@good1\nACGT\n+\nIIII\n@bad\nAAAA\n+\n{quality}\n@good2\nTGCA\n+\nJJJJ\n"),
            )
            .expect("fixture FASTQ should be writable");

            let output = nuclease()
                .args([
                    "--in",
                    input.to_str().expect("fixture path should be UTF-8"),
                    "--passthrough",
                    "--on-invalid-input",
                    policy,
                    "--invalid-input-report",
                    report.to_str().expect("report path should be UTF-8"),
                    "--summary",
                    summary.to_str().expect("summary path should be UTF-8"),
                    "-qqq",
                ])
                .output()
                .expect("nuclease should run");

            assert_eq!(output.status.code(), Some(65), "{policy}, {quality}");
            assert_eq!(output.stdout, b"@good1\nACGT\n+\nIIII\n");
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(stderr.contains("parser_error_kind=unequal_lengths"));
            assert!(stderr.contains("reads_seen=2 pairs_seen=0 invalid_reads=1 invalid_pairs=0"));

            let report =
                fs::read_to_string(report).expect("invalid-input report should be readable");
            let event: Value = serde_json::from_str(report.trim()).expect("event should be JSON");
            assert_eq!(event["kind"], "record_parse_failure");
            assert!(event.get("mate").is_none());
            assert_eq!(event["failure"]["parser_kind"], "unequal_lengths");
            assert_eq!(event["continued"], false);
            assert_eq!(event["reads_seen"], 2);
            assert_eq!(event["failure"]["line"], 5);
            assert!(
                !summary.exists(),
                "terminal failure must not publish a success summary"
            );
        }
    }
}

#[test]
fn error_policy_reports_terminal_unequal_lengths_failure() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("invalid-input.jsonl");
    fs::write(&input, b"@bad1\nAAAA\n+\nI\n@good\nTGCA\n+\nJJJJ\n")
        .expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        !output.status.success(),
        "parser-level FASTQ errors should be fatal: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.status.code(), Some(65));

    let report = fs::read_to_string(report).expect("invalid-input report should be readable");
    let events = report
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).expect("event should be JSON"))
        .collect::<Vec<_>>();
    assert_eq!(events.len(), 1);
    assert_eq!(events[0]["kind"], "record_parse_failure");
    assert!(events[0].get("mate").is_none());
    assert_eq!(events[0]["continued"], false);
    assert_eq!(events[0]["failure"]["parser_kind"], "unequal_lengths");
    assert_eq!(events[0]["failure"]["line"], 1);
    assert!(
        events[0]["failure"]["message"]
            .as_str()
            .is_some_and(|message| message.contains("quality length is 1")),
        "event did not preserve parser error message: {:?}",
        events[0]
    );
}

#[test]
fn parser_stops_at_length_mismatch_before_later_invalid_start() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("malformed.fastq");
    let report = temp.path().join("invalid-input.jsonl");
    fs::write(
        &input,
        b"@padding\nA\n+\nI\n@bad\nACGT\n+\nI\n\n@after\nACGT\n+\nIIII\n",
    )
    .expect("malformed FASTQ fixture should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--passthrough",
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        !stderr.contains("slice index starts"),
        "raw parser slice panic leaked to stderr: {stderr}"
    );
    assert!(
        !stderr.contains("The application panicked"),
        "raw parser panic banner leaked to stderr: {stderr}"
    );
    assert!(
        !output.status.success(),
        "terminal parser error should fail"
    );
    assert_eq!(output.status.code(), Some(65));
    assert!(
        stderr.contains("record parser rejected malformed input"),
        "malformed input should fail with controlled parser diagnostics: {stderr}"
    );
    assert!(
        stderr.contains("parser_error_kind=unequal_lengths"),
        "the first parser failure should be preserved: {stderr}"
    );
    assert_eq!(output.stdout, b"@padding\nA\n+\nI\n");

    let events = fs::read_to_string(report)
        .expect("invalid-input report should be readable")
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).expect("event should be JSON"))
        .collect::<Vec<_>>();
    assert_eq!(events.len(), 1);
    assert_eq!(events[0]["failure"]["parser_kind"], "unequal_lengths");
    assert_eq!(events[0]["continued"], false);
}

#[test]
fn split_parser_length_mismatch_is_terminal_under_both_policies() {
    for policy in ["error", "skip"] {
        for quality in ["I", "IIIII"] {
            for invalid_mates in [&["left"][..], &["right"][..], &["left", "right"][..]] {
                let temp = tempdir().expect("tempdir should be created");
                let input1 = temp.path().join("reads_1.fastq");
                let input2 = temp.path().join("reads_2.fastq");
                let report = temp.path().join("invalid-input.jsonl");
                let summary = temp.path().join("summary.json");
                let left_quality = if invalid_mates.contains(&"left") {
                    quality
                } else {
                    "IIII"
                };
                let right_quality = if invalid_mates.contains(&"right") {
                    quality
                } else {
                    "KKKK"
                };
                fs::write(&input1, format!("@first/1\nAAAA\n+\nIIII\n@bad/1\nCCCC\n+\n{left_quality}\n@later/1\nGGGG\n+\nJJJJ\n"))
            .expect("left fixture should be writable");
                fs::write(&input2, format!("@first/2\nTTTT\n+\nKKKK\n@bad/2\nGGGG\n+\n{right_quality}\n@later/2\nCCCC\n+\nLLLL\n"))
            .expect("right fixture should be writable");

                let output = nuclease()
                    .args([
                        "--in1",
                        input1.to_str().expect("left path should be UTF-8"),
                        "--in2",
                        input2.to_str().expect("right path should be UTF-8"),
                        "--passthrough",
                        "--on-invalid-input",
                        policy,
                        "--invalid-input-report",
                        report.to_str().expect("report path should be UTF-8"),
                        "--summary",
                        summary.to_str().expect("summary path should be UTF-8"),
                        "-qqq",
                    ])
                    .output()
                    .expect("nuclease should run");

                assert_eq!(
                    output.status.code(),
                    Some(65),
                    "{policy}, {quality}, {invalid_mates:?}"
                );
                assert_eq!(
                    output.stdout, b"@first/1\nAAAA\n+\nIIII\n@first/2\nTTTT\n+\nKKKK\n",
                    "a malformed pair must not emit either mate or later pairs"
                );

                let events = fs::read_to_string(report)
                    .expect("report should be readable")
                    .lines()
                    .map(|line| serde_json::from_str::<Value>(line).expect("event should be JSON"))
                    .collect::<Vec<_>>();
                assert_eq!(events.len(), invalid_mates.len());
                for (event, mate) in events.iter().zip(invalid_mates) {
                    assert_eq!(event["kind"], "record_parse_failure");
                    assert_eq!(event["mate"], *mate);
                    assert_eq!(event["continued"], false);
                    assert_eq!(event["failure"]["parser_kind"], "unequal_lengths");
                    assert_eq!(event["reads_seen"], 4);
                    assert_eq!(event["pairs_seen"], 2);
                }
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert!(stderr.contains(&format!(
                    "invalid_reads={} invalid_pairs=1",
                    invalid_mates.len()
                )));
                assert!(!summary.exists());
            }
        }
    }
}

#[test]
fn unmatched_parser_length_mismatch_is_terminal_under_both_policies() {
    for policy in ["error", "skip"] {
        for quality in ["I", "IIIII"] {
            for mate in ["left", "right"] {
                let temp = tempdir().expect("tempdir should be created");
                let input1 = temp.path().join("reads_1.fastq");
                let input2 = temp.path().join("reads_2.fastq");
                let report = temp.path().join("invalid-input.jsonl");
                let mut left = "@first/1\nAAAA\n+\nIIII\n".to_owned();
                let mut right = "@first/2\nTTTT\n+\nKKKK\n".to_owned();
                let unmatched = format!("@bad\nCCCC\n+\n{quality}\n@later\nGGGG\n+\nJJJJ\n");
                if mate == "left" {
                    left.push_str(&unmatched);
                } else {
                    right.push_str(&unmatched);
                }
                fs::write(&input1, left).expect("left fixture should be writable");
                fs::write(&input2, right).expect("right fixture should be writable");

                let output = nuclease()
                    .args([
                        "--in1",
                        input1.to_str().expect("left path should be UTF-8"),
                        "--in2",
                        input2.to_str().expect("right path should be UTF-8"),
                        "--passthrough",
                        "--on-invalid-input",
                        policy,
                        "--invalid-input-report",
                        report.to_str().expect("report path should be UTF-8"),
                        "-qqq",
                    ])
                    .output()
                    .expect("nuclease should run");

                assert_eq!(
                    output.status.code(),
                    Some(65),
                    "{policy}, {quality}, {mate}"
                );
                assert_eq!(
                    output.stdout,
                    b"@first/1\nAAAA\n+\nIIII\n@first/2\nTTTT\n+\nKKKK\n"
                );
                let event: Value = serde_json::from_str(
                    fs::read_to_string(report)
                        .expect("report should be readable")
                        .trim(),
                )
                .expect("one terminal event should be JSON");
                assert_eq!(event["mate"], mate);
                assert_eq!(event["continued"], false);
                assert_eq!(event["failure"]["parser_kind"], "unequal_lengths");
                assert_eq!(event["reads_seen"], 3);
                assert_eq!(event["pairs_seen"], 1);
            }
        }
    }
}

#[test]
fn split_length_mismatch_is_reported_before_unsupported_mate_format() {
    for policy in ["error", "skip"] {
        for mate in ["left", "right"] {
            let temp = tempdir().expect("tempdir should be created");
            let input1 = temp.path().join("reads_1");
            let input2 = temp.path().join("reads_2");
            let report = temp.path().join("invalid-input.jsonl");
            let malformed = b"@bad\nACGT\n+\nI\n@later\nACGT\n+\nIIII\n".as_slice();
            let fasta = b">bad\nACGT\n".as_slice();
            let (left, right) = if mate == "left" {
                (malformed, fasta)
            } else {
                (fasta, malformed)
            };
            fs::write(&input1, left).expect("left fixture should be writable");
            fs::write(&input2, right).expect("right fixture should be writable");

            let output = nuclease()
                .args([
                    "--in1",
                    input1.to_str().expect("left path should be UTF-8"),
                    "--in2",
                    input2.to_str().expect("right path should be UTF-8"),
                    "--passthrough",
                    "--on-invalid-input",
                    policy,
                    "--invalid-input-report",
                    report.to_str().expect("report path should be UTF-8"),
                    "-qqq",
                ])
                .output()
                .expect("nuclease should run");

            assert_eq!(output.status.code(), Some(65));
            assert_eq!(output.stdout, b"");
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(
                stderr.contains("parser_error_kind=unequal_lengths"),
                "{stderr}"
            );
            assert!(stderr.contains("invalid_reads=1 invalid_pairs=1"));
            let event: Value = serde_json::from_str(
                fs::read_to_string(report)
                    .expect("report should be readable")
                    .trim(),
            )
            .expect("the consumed parser failure must not be lost");
            assert_eq!(event["mate"], mate);
            assert_eq!(event["failure"]["parser_kind"], "unequal_lengths");
            assert_eq!(event["continued"], false);
            assert_eq!(event["reads_seen"], 1);
            assert_eq!(event["pairs_seen"], 1);
        }
    }
}

#[test]
fn split_parser_failures_report_both_consumed_mates_without_continuation() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let report = temp.path().join("invalid-input.jsonl");
    fs::write(&input1, b"@first/1\nAAAA\n+\nIIII\n@bad/1\nCCCC\n+\nJ\n")
        .expect("left fixture should be writable");
    fs::write(
        &input2,
        b"@first/2\nTTTT\n+\nKKKK\n\n@after/2\nGGGG\n+\nLLLL\n",
    )
    .expect("right fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("left path should be UTF-8"),
            "--in2",
            input2.to_str().expect("right path should be UTF-8"),
            "--passthrough",
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        !output.status.success(),
        "fatal right error should stop the run"
    );
    assert_eq!(output.status.code(), Some(65));
    assert_eq!(
        output.stdout,
        b"@first/1\nAAAA\n+\nIIII\n@first/2\nTTTT\n+\nKKKK\n"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("parser_error_kind=invalid_start"));
    assert!(stderr.contains("invalid_reads=2 invalid_pairs=1"));

    let events = fs::read_to_string(report)
        .expect("report should be readable")
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).expect("event should be JSON"))
        .collect::<Vec<_>>();
    assert_eq!(events.len(), 2);
    assert_eq!(events[0]["mate"], "left");
    assert_eq!(events[0]["failure"]["parser_kind"], "unequal_lengths");
    assert_eq!(events[0]["continued"], false);
    assert_eq!(events[0]["reads_seen"], 4);
    assert_eq!(events[1]["mate"], "right");
    assert_eq!(events[1]["failure"]["parser_kind"], "invalid_start");
    assert_eq!(events[1]["continued"], false);
    assert_eq!(events[1]["reads_seen"], 4);
}

#[test]
fn interleaved_parser_length_mismatch_is_terminal_under_both_policies() {
    for policy in ["error", "skip"] {
        for quality in ["I", "IIIII"] {
            for (mate, reads_seen, pairs_seen) in [("left", 3, 1), ("right", 4, 2)] {
                let temp = tempdir().expect("tempdir should be created");
                let input = temp.path().join("reads.fastq");
                let report = temp.path().join("invalid-input.jsonl");
                let summary = temp.path().join("summary.json");
                let left_quality = if mate == "left" { quality } else { "IIII" };
                let right_quality = if mate == "right" { quality } else { "KKKK" };
                fs::write(&input, format!("@first/1\nAAAA\n+\nIIII\n@first/2\nTTTT\n+\nKKKK\n@bad/1\nCCCC\n+\n{left_quality}\n@bad/2\nGGGG\n+\n{right_quality}\n@later/1\nGGGG\n+\nJJJJ\n@later/2\nCCCC\n+\nLLLL\n"))
            .expect("interleaved fixture should be writable");

                let output = nuclease()
                    .args([
                        "--in",
                        input.to_str().expect("input path should be UTF-8"),
                        "--paired",
                        "--passthrough",
                        "--on-invalid-input",
                        policy,
                        "--invalid-input-report",
                        report.to_str().expect("report path should be UTF-8"),
                        "--summary",
                        summary.to_str().expect("summary path should be UTF-8"),
                        "-qqq",
                    ])
                    .output()
                    .expect("nuclease should run");

                assert_eq!(
                    output.status.code(),
                    Some(65),
                    "{policy}, {quality}, {mate}"
                );
                assert_eq!(
                    output.stdout, b"@first/1\nAAAA\n+\nIIII\n@first/2\nTTTT\n+\nKKKK\n",
                    "a malformed pair must not emit either mate or later pairs"
                );

                let events = fs::read_to_string(report)
                    .expect("report should be readable")
                    .lines()
                    .map(|line| serde_json::from_str::<Value>(line).expect("event should be JSON"))
                    .collect::<Vec<_>>();
                assert_eq!(events.len(), 1);
                assert_eq!(events[0]["kind"], "record_parse_failure");
                assert_eq!(events[0]["mate"], mate);
                assert_eq!(events[0]["continued"], false);
                assert_eq!(events[0]["failure"]["parser_kind"], "unequal_lengths");
                assert_eq!(events[0]["reads_seen"], reads_seen);
                assert_eq!(events[0]["pairs_seen"], pairs_seen);
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert!(stderr.contains("invalid_reads=1 invalid_pairs=1"));
                assert!(!summary.exists());
            }
        }
    }
}

#[test]
fn unsupported_fasta_is_not_an_invalid_input_event() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("sequences.fasta");
    let report = temp.path().join("invalid-input.jsonl");
    fs::write(&input, b">sequence-1\nACGT\n").expect("FASTA fixture should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("fixture path should be UTF-8"),
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(!output.status.success(), "unsupported FASTA should fail");
    assert_eq!(output.status.code(), Some(65));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("unsupported input format"),
        "stderr did not classify the source format: {stderr}"
    );
    assert!(
        !stderr.contains("did not provide quality scores"),
        "FASTA should fail before quality extraction: {stderr}"
    );
    assert_eq!(
        fs::read_to_string(report).expect("invalid-input report should be readable"),
        "",
        "source-format failures must not become admission events"
    );
}

#[test]
fn paired_filter_reports_suppressed_passing_mate() {
    let temp = tempdir().expect("tempdir");
    let input = temp.path().join("reads.fastq");
    let summary = temp.path().join("summary.json");
    fs::write(&input, b"@read1/1\nAAAA\n+\nIIII\n@read1/2\nAAA\n+\nIII\n").expect("fixture");
    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("path"),
            "--paired",
            "--min-length",
            "4",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--summary",
            summary.to_str().expect("path"),
        ])
        .output()
        .expect("run");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"");
    let summary: Value =
        serde_json::from_str(&fs::read_to_string(summary).expect("summary")).expect("JSON");
    assert_eq!(summary["reads_rejected"], 1);
    assert_eq!(summary["reads_suppressed"], 1);
    assert_eq!(summary["pairs_rejected"], 1);
    assert!(String::from_utf8_lossy(&output.stderr).contains("reads suppressed:    1"));
}

#[test]
fn paired_fastq_streams_interleaved_reads_and_writes_summary() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let summary = temp.path().join("summary.json");
    fs::write(
        &input1,
        b"@read1/1\nAAAA\n+\nIIII\n@read2/1\nCCCC\n+\nJJJJ\n",
    )
    .expect("read 1 fixture should be writable");
    fs::write(
        &input2,
        b"@read1/2\nTTTT\n+\nKKKK\n@read2/2\nGGGG\n+\nLLLL\n",
    )
    .expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--min-length",
            "4",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        output.stdout,
        b"@read1/1\nAAAA\n+\nIIII\n@read1/2\nTTTT\n+\nKKKK\n@read2/1\nCCCC\n+\nJJJJ\n@read2/2\nGGGG\n+\nLLLL\n"
    );

    let summary_json = fs::read_to_string(summary).expect("summary should be readable");
    let summary: Value = serde_json::from_str(&summary_json).expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 4);
    assert_eq!(summary["reads_emitted"], 4);
    assert_eq!(summary["pairs_seen"], 2);
    assert_eq!(summary["pairs_emitted"], 2);
}

#[test]
fn interleaved_paired_input_streams_pairs_and_writes_summary() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads_interleaved.fastq");
    let summary = temp.path().join("summary.json");
    fs::write(
        &input,
        b"@read1/1\nAAAA\n+\nIIII\n@read1/2\nTTTT\n+\nKKKK\n@read2/1\nCCCC\n+\nJJJJ\n@read2/2\nGGGG\n+\nLLLL\n",
    )
    .expect("interleaved fixture should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("input path should be UTF-8"),
            "--paired",
            "--min-length",
            "4",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        output.stdout,
        b"@read1/1\nAAAA\n+\nIIII\n@read1/2\nTTTT\n+\nKKKK\n@read2/1\nCCCC\n+\nJJJJ\n@read2/2\nGGGG\n+\nLLLL\n"
    );

    let summary_json = fs::read_to_string(summary).expect("summary should be readable");
    let summary: Value = serde_json::from_str(&summary_json).expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 4);
    assert_eq!(summary["reads_emitted"], 4);
    assert_eq!(summary["pairs_seen"], 2);
    assert_eq!(summary["pairs_emitted"], 2);
}

#[test]
fn paired_fastq_merge_pairs_emits_merged_record() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let summary = temp.path().join("summary.json");
    fs::write(
        &input1,
        b"@read-1/1\nACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .expect("read 1 fixture should be writable");
    fs::write(
        &input2,
        b"@read-1/2\nGATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--merge-pairs",
            "--adapter-preset",
            "none",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8(output.stdout).expect("FASTQ output should be UTF-8");
    assert!(
        stdout.starts_with("@read-1\n"),
        "merged read should use normalized pair id as header: {stdout}"
    );
    assert_eq!(
        stdout.matches('\n').count(),
        4,
        "merged pair should emit one FASTQ record: {stdout}"
    );

    let summary_json = fs::read_to_string(summary).expect("summary should be readable");
    let summary: Value = serde_json::from_str(&summary_json).expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 2);
    assert_eq!(summary["reads_emitted"], 1);
    assert_eq!(summary["pairs_seen"], 1);
    assert_eq!(summary["pairs_emitted"], 1);
}

#[test]
fn interleaved_paired_input_can_merge_pairs() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads_interleaved.fastq");
    fs::write(
        &input,
        concat!(
            "@read-1/1\n",
            "ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC\n",
            "+\n",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
            "@read-1/2\n",
            "GATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT\n",
            "+\n",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
        ),
    )
    .expect("interleaved fixture should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("input path should be UTF-8"),
            "--paired",
            "--merge-pairs",
            "--adapter-preset",
            "none",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8(output.stdout).expect("FASTQ output should be UTF-8");
    assert!(
        stdout.starts_with("@read-1\n"),
        "merged read should use normalized pair id as header: {stdout}"
    );
    assert_eq!(
        stdout.matches('\n').count(),
        4,
        "merged interleaved pair should emit one FASTQ record: {stdout}"
    );
}

#[test]
fn paired_fastq_merge_pairs_keeps_unmerged_pair() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let summary = temp.path().join("summary.json");
    fs::write(&input1, b"@read1/1\nAAAAAAAAAAAA\n+\nIIIIIIIIIIII\n")
        .expect("read 1 fixture should be writable");
    fs::write(&input2, b"@read1/2\nCCCCCCCCCCCC\n+\nJJJJJJJJJJJJ\n")
        .expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--merge-pairs",
            "--adapter-preset",
            "none",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        output.stdout,
        b"@read1/1\nAAAAAAAAAAAA\n+\nIIIIIIIIIIII\n@read1/2\nCCCCCCCCCCCC\n+\nJJJJJJJJJJJJ\n"
    );

    let summary_json = fs::read_to_string(summary).expect("summary should be readable");
    let summary: Value = serde_json::from_str(&summary_json).expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 2);
    assert_eq!(summary["reads_emitted"], 2);
    assert_eq!(summary["pairs_seen"], 1);
    assert_eq!(summary["pairs_emitted"], 1);
}

#[test]
fn paired_fastq_merge_pairs_keeps_validation_rejected_pair() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    fs::write(
        &input1,
        b"@read1/1\nACGTTGCAGATCTGACCTGAATCGTACGAGTCTAGCGTAT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .expect("read 1 fixture should be writable");
    fs::write(
        &input2,
        b"@read1/2\nGTACGCTAGACTCGTACGATTCAGGTCAGATCTGCAATGA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--merge-pairs",
            "--bin-qualities",
            "--adapter-preset",
            "none",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "validation-rejected overlap should remain an ordinary pair: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        output.stdout,
        b"@read1/1\nACGTTGCAGATCTGACCTGAATCGTACGAGTCTAGCGTAT\n+\nEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE\n@read1/2\nGTACGCTAGACTCGTACGATTCAGGTCAGATCTGCAATGA\n+\nEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE\n",
        "both mates should continue through quality binning"
    );
}

#[test]
fn paired_fastq_merge_min_overlap_can_reject_shorter_overlap() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    fs::write(
        &input1,
        b"@read-1/1\nACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .expect("read 1 fixture should be writable");
    fs::write(
        &input2,
        b"@read-1/2\nGATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--merge-pairs",
            "--merge-min-overlap",
            "80",
            "--adapter-preset",
            "none",
            "--min-length",
            "1",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "nuclease failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        bytecount::count(&output.stdout, b'@'),
        2,
        "high merge-min-overlap should preserve the original pair: {}",
        String::from_utf8_lossy(&output.stdout)
    );
}

#[test]
fn merge_pairs_rejects_single_end_input() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    fs::write(&input, b"@read1\nACGT\n+\nIIII\n").expect("fixture FASTQ should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("input path should be UTF-8"),
            "--merge-pairs",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        !output.status.success(),
        "single-end merge-pairs input should fail"
    );
    assert_eq!(
        output.status.code(),
        Some(2),
        "post-resolution semantic usage should match Clap usage status"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("--merge-pairs requires paired-end input"),
        "stderr did not explain paired-input requirement: {stderr}"
    );
}

#[test]
fn merge_pairs_rejects_split_paired_output() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let out1 = temp.path().join("out_1.fastq");
    let out2 = temp.path().join("out_2.fastq");
    fs::write(&input1, b"@read1/1\nAAAA\n+\nIIII\n").expect("read 1 fixture should be writable");
    fs::write(&input2, b"@read1/2\nTTTT\n+\nIIII\n").expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--merge-pairs",
            "--out1",
            out1.to_str().expect("out1 path should be UTF-8"),
            "--out2",
            out2.to_str().expect("out2 path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        !output.status.success(),
        "split output should fail when merge-pairs is enabled"
    );
    assert_eq!(
        output.status.code(),
        Some(2),
        "Clap should own statically expressible output conflicts"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("--merge-pairs")
            && stderr.contains("cannot be used with")
            && stderr.contains("--out1")
            && stderr.contains("--out2"),
        "stderr did not explain merge-pairs output constraint: {stderr}"
    );
}

#[test]
fn invalid_ena_accession_is_a_clap_value_error() {
    let output = nuclease()
        .args(["--ena", "PRJNA1247874"])
        .output()
        .expect("nuclease should run");

    assert_eq!(output.status.code(), Some(2));
    assert!(
        String::from_utf8_lossy(&output.stderr)
            .contains("use an SRR, ERR, or DRR run accession followed by digits")
    );
}

#[test]
fn paired_fastq_count_mismatch_reports_source_and_progress() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    fs::write(
        &input1,
        b"@read1/1\nAAAA\n+\nIIII\n@read2/1\nCCCC\n+\nJJJJ\n",
    )
    .expect("read 1 fixture should be writable");
    fs::write(&input2, b"@read1/2\nTTTT\n+\nKKKK\n").expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--min-length",
            "4",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(!output.status.success(), "mismatched inputs should fail");
    assert_eq!(output.status.code(), Some(65));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("paired FASTQ inputs have different record counts"),
        "stderr did not explain count mismatch: {stderr}"
    );
    assert!(
        stderr.contains("complete_pairs_seen: 1"),
        "stderr did not include completed pair count: {stderr}"
    );
    assert!(
        stderr.contains("present_mate: left") && stderr.contains("header: read2/1"),
        "stderr did not identify the unmatched record: {stderr}"
    );
    assert!(
        stderr.contains("local-paired:"),
        "stderr did not include input source label: {stderr}"
    );
}

#[test]
fn skip_drains_and_reports_every_unmatched_left_record() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let report = temp.path().join("invalid-input.jsonl");
    let summary = temp.path().join("summary.json");
    fs::write(
        &input1,
        b"@read1/1\nAAAA\n+\nIIII\n@read2/1\nCCCC\n+\nJJJJ\n@read3/1\nGGGG\n+\nLLLL\n",
    )
    .expect("read 1 fixture should be writable");
    fs::write(&input2, b"@read1/2\nTTTT\n+\nKKKK\n").expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--min-length",
            "4",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "skip should drain the longer input: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stderr, b"", "quiet mode should suppress warnings");
    assert_eq!(
        output.stdout,
        b"@read1/1\nAAAA\n+\nIIII\n@read1/2\nTTTT\n+\nKKKK\n"
    );

    let events = fs::read_to_string(report)
        .expect("invalid-input report should be readable")
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).expect("event should be JSON"))
        .collect::<Vec<_>>();
    assert_eq!(events.len(), 2);
    assert_eq!(events[0]["kind"], "missing_mate");
    assert_eq!(events[0]["present_mate"], "left");
    assert_eq!(events[0]["header"], "read2/1");
    assert_eq!(events[1]["header"], "read3/1");
    assert!(events.iter().all(|event| event["continued"] == true));

    let summary: Value =
        serde_json::from_str(&fs::read_to_string(summary).expect("summary should be readable"))
            .expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 4);
    assert_eq!(summary["bases_seen"], 16);
    assert_eq!(summary["pairs_seen"], 1);
    assert_eq!(summary["invalid_pairs"], 0);
    assert_eq!(
        summary["admission_event_breakdown"][0]["code"],
        "missing_mate"
    );
    assert_eq!(summary["admission_event_breakdown"][0]["count"], 2);
}

#[test]
fn skip_drains_and_reports_every_unmatched_right_record() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let report = temp.path().join("invalid-input.jsonl");
    fs::write(&input1, b"@read1/1\nAAAA\n+\nIIII\n").expect("read 1 fixture should be writable");
    fs::write(
        &input2,
        b"@read1/2\nTTTT\n+\nKKKK\n@read2/2\nCCCC\n+\nJJJJ\n@read3/2\nGGGG\n+\nLLLL\n",
    )
    .expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--passthrough",
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "skip should drain the longer right input: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let events = fs::read_to_string(report)
        .expect("invalid-input report should be readable")
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).expect("event should be JSON"))
        .collect::<Vec<_>>();
    assert_eq!(events.len(), 2);
    assert!(events.iter().all(|event| event["present_mate"] == "right"));
    assert_eq!(events[0]["header"], "read2/2");
    assert_eq!(events[1]["header"], "read3/2");
}

#[test]
fn skip_reports_a_trailing_interleaved_record() {
    let temp = tempdir().expect("tempdir should be created");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("invalid-input.jsonl");
    let summary = temp.path().join("summary.json");
    fs::write(&input, b"@read1/1\nAAAA\n+\nIIII\n")
        .expect("interleaved fixture should be writable");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("input path should be UTF-8"),
            "--paired",
            "--passthrough",
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "skip should accept one trailing interleaved record: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"");

    let event: Value = serde_json::from_str(
        fs::read_to_string(report)
            .expect("invalid-input report should be readable")
            .trim(),
    )
    .expect("event should be JSON");
    assert_eq!(event["kind"], "missing_mate");
    assert_eq!(event["present_mate"], "left");
    assert_eq!(event["header"], "read1/1");
    assert_eq!(event["pairs_seen"], 0);
    assert_eq!(event["continued"], true);

    let summary: Value =
        serde_json::from_str(&fs::read_to_string(summary).expect("summary should be readable"))
            .expect("summary should be JSON");
    assert_eq!(summary["reads_seen"], 1);
    assert_eq!(summary["pairs_seen"], 0);
    assert_eq!(summary["pairs_emitted"], 0);
    assert_eq!(summary["pairs_rejected"], 0);
    assert_eq!(summary["invalid_pairs"], 0);
}

#[test]
fn paired_fastq_mate_id_mismatch_errors_by_default() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let report = temp.path().join("invalid-input.jsonl");
    fs::write(&input1, b"@read1/1\nAAAA\n+\nIIII\n").expect("read 1 fixture should be writable");
    fs::write(&input2, b"@other/2\nTTTT\n+\nKKKK\n").expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--min-length",
            "4",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "-qqq",
        ])
        .output()
        .expect("nuclease should run");

    assert!(!output.status.success(), "mismatched mate IDs should fail");
    assert_eq!(output.status.code(), Some(65));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("paired record identifiers do not agree"),
        "stderr did not explain mate mismatch: {stderr}"
    );
    assert!(
        stderr.contains("read1/1"),
        "stderr missed left header: {stderr}"
    );
    assert!(
        stderr.contains("other/2"),
        "stderr missed right header: {stderr}"
    );

    let event: Value = serde_json::from_str(
        fs::read_to_string(report)
            .expect("invalid-input report should be readable")
            .trim(),
    )
    .expect("event should be JSON");
    assert_eq!(event["kind"], "pair_identifier_mismatch");
    assert_eq!(event["continued"], false);
    assert_eq!(event["error"]["reason"], "identifier_mismatch");
    assert_eq!(event["error"]["left_header"], "read1/1");
    assert_eq!(event["error"]["right_header"], "other/2");
}

#[test]
fn paired_identifier_mismatch_skip_continues_with_later_pairs() {
    let temp = tempdir().expect("tempdir should be created");
    let input1 = temp.path().join("reads_1.fastq");
    let input2 = temp.path().join("reads_2.fastq");
    let summary = temp.path().join("summary.json");
    let report = temp.path().join("invalid-input.jsonl");
    fs::write(&input1, b"@bad1/1\nAAAA\n+\nIIII\n@good/1\nCCCC\n+\nJJJJ\n")
        .expect("read 1 fixture should be writable");
    fs::write(&input2, b"@bad2/2\nTTTT\n+\nKKKK\n@good/2\nGGGG\n+\nLLLL\n")
        .expect("read 2 fixture should be writable");

    let output = nuclease()
        .args([
            "--in1",
            input1.to_str().expect("read 1 path should be UTF-8"),
            "--in2",
            input2.to_str().expect("read 2 path should be UTF-8"),
            "--min-length",
            "4",
            "--trim-min-q",
            "0",
            "--min-mean-q",
            "0",
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("report path should be UTF-8"),
            "--summary",
            summary.to_str().expect("summary path should be UTF-8"),
        ])
        .output()
        .expect("nuclease should run");

    assert!(
        output.status.success(),
        "skip should continue after a pair identifier mismatch: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        output.stdout,
        b"@good/1\nCCCC\n+\nJJJJ\n@good/2\nGGGG\n+\nLLLL\n"
    );

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("skipping paired input that failed construction"),
        "stderr did not warn about invalid pair: {stderr}"
    );

    let summary_json = fs::read_to_string(summary).expect("summary should be readable");
    let summary: Value = serde_json::from_str(&summary_json).expect("summary should be JSON");
    assert_eq!(summary["pairs_seen"], 2);
    assert_eq!(summary["pairs_emitted"], 1);
    assert_eq!(summary["invalid_pairs"], 1);
    assert_eq!(
        summary["admission_samples"][0]["kind"],
        "pair_identifier_mismatch"
    );
    assert_eq!(
        summary["admission_samples"][0]["error"]["reason"],
        "identifier_mismatch"
    );
    assert_eq!(
        summary["admission_samples"][0]["error"]["left_header"],
        "bad1/1"
    );
    assert_eq!(
        summary["admission_samples"][0]["error"]["right_header"],
        "bad2/2"
    );
    assert_eq!(summary["admission_samples"][0]["pairs_seen"], 1);
    assert_eq!(
        summary["admission_event_breakdown"][0]["code"],
        "pair_identifier_mismatch"
    );

    let report = fs::read_to_string(report).expect("invalid-input report should be readable");
    let event: Value = serde_json::from_str(report.trim()).expect("event should be JSON");
    assert_eq!(event["kind"], "pair_identifier_mismatch");
    assert_eq!(event["continued"], true);
}

#[test]
fn split_parser_failures_preserve_asymmetric_precedence() {
    for policy in ["error", "skip"] {
        for unsupported_left in [false, true] {
            let temp = tempdir().expect("create precedence fixture");
            let input1 = temp.path().join("left");
            let input2 = temp.path().join("right");
            let report = temp.path().join("invalid.jsonl");
            let summary = temp.path().join("summary.json");

            let (left, right, mate, reads_seen, pairs_seen, expected_output) = if unsupported_left {
                (
                    b">left\nACGT\n".as_slice(),
                    b"@bad/2\nTTTT\n!\nKKKK\n".as_slice(),
                    "right",
                    1,
                    1,
                    b"".as_slice(),
                )
            } else {
                (
                    b"@first/1\nAAAA\n+\nIIII\n\n@later/1\nCCCC\n+\nJJJJ\n".as_slice(),
                    b"@first/2\nTTTT\n+\nKKKK\n@bad/2\nGGGG\n+\nL\n".as_slice(),
                    "left",
                    3,
                    2,
                    b"@first/1\nAAAA\n+\nIIII\n@first/2\nTTTT\n+\nKKKK\n".as_slice(),
                )
            };

            fs::write(&input1, left).expect("write left fixture");
            fs::write(&input2, right).expect("write right fixture");

            let output = nuclease()
                .args([
                    "--in1",
                    input1.to_str().expect("UTF-8 left path"),
                    "--in2",
                    input2.to_str().expect("UTF-8 right path"),
                    "--passthrough",
                    "--on-invalid-input",
                    policy,
                    "--invalid-input-report",
                    report.to_str().expect("UTF-8 report path"),
                    "--summary",
                    summary.to_str().expect("UTF-8 summary path"),
                    "-qqq",
                ])
                .output()
                .expect("run precedence fixture");

            assert_eq!(
                output.status.code(),
                Some(65),
                "{policy}, {unsupported_left}"
            );
            assert_eq!(output.stdout, expected_output);

            let stderr = String::from_utf8_lossy(&output.stderr);
            let kind = if unsupported_left {
                "invalid_separator"
            } else {
                "invalid_start"
            };

            assert!(
                stderr.contains(&format!("parser_error_kind={kind}")),
                "{stderr}"
            );
            assert!(
                stderr.contains(&format!(
                    "invalid_reads=1 invalid_pairs={}",
                    u8::from(unsupported_left)
                )),
                "{stderr}"
            );

            let events = fs::read_to_string(report)
                .expect("read precedence report")
                .lines()
                .map(|line| serde_json::from_str::<Value>(line).expect("parse event"))
                .collect::<Vec<_>>();

            assert_eq!(events.len(), 1);
            assert_eq!(events[0]["mate"], mate);
            assert_eq!(events[0]["failure"]["parser_kind"], kind);
            assert_eq!(events[0]["continued"], false);
            assert_eq!(events[0]["reads_seen"], reads_seen);
            assert_eq!(events[0]["pairs_seen"], pairs_seen);
            assert!(!summary.exists());
        }
    }
}

#[test]
fn interleaved_identifier_mismatch_skip_continues_with_later_pairs() {
    let temp = tempdir().expect("create interleaved fixture");
    let input = temp.path().join("reads.fastq");
    let report = temp.path().join("invalid.jsonl");
    let summary = temp.path().join("summary.json");

    fs::write(
        &input,
        b"@bad1/1\nAAAA\n+\nIIII\n@bad2/2\nTTTT\n+\nKKKK\n@good/1\nCCCC\n+\nJJJJ\n@good/2\nGGGG\n+\nLLLL\n",
    ).expect("write interleaved fixture");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("UTF-8 input path"),
            "--paired",
            "--passthrough",
            "--on-invalid-input",
            "skip",
            "--invalid-input-report",
            report.to_str().expect("UTF-8 report path"),
            "--summary",
            summary.to_str().expect("UTF-8 summary path"),
            "-qqq",
        ])
        .output()
        .expect("run interleaved fixture");

    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        output.stdout,
        b"@good/1\nCCCC\n+\nJJJJ\n@good/2\nGGGG\n+\nLLLL\n"
    );

    let event: Value =
        serde_json::from_str(fs::read_to_string(report).expect("read report").trim())
            .expect("exactly one event");

    assert_eq!(event["kind"], "pair_identifier_mismatch");
    assert_eq!(event["continued"], true);

    let summary: Value = serde_json::from_str(&fs::read_to_string(summary).expect("read summary"))
        .expect("parse summary");

    assert_eq!(summary["reads_seen"], 4);
    assert_eq!(summary["pairs_seen"], 2);
    assert_eq!(summary["invalid_pairs"], 1);
    assert_eq!(summary["pairs_emitted"], 1);
}

#[test]
fn interleaved_passthrough_preserves_variable_sized_mates_across_refills() {
    let temp = tempdir().expect("create variable-sized fixture");
    let input = temp.path().join("reads.fastq");
    let summary = temp.path().join("summary.json");
    let mut fixture = String::new();
    let mut bases = 0;

    for (index, left_len, right_len, header_len) in [
        (0, 131_073, 7, 257),
        (1, 1, 131_079, 1),
        (2, 262_147, 3, 513),
    ] {
        let name = format!("pair-{index}-{}", "x".repeat(header_len));
        let left = "A".repeat(left_len);
        let right = "T".repeat(right_len);
        let left_quality = "I".repeat(left_len);
        let right_quality = "K".repeat(right_len);

        write!(
            fixture,
            "@{name}/1\n{left}\n+\n{left_quality}\n@{name}/2\n{right}\n+\n{right_quality}\n"
        )
        .expect("write in-memory FASTQ fixture");

        bases += left_len + right_len;
    }

    fs::write(&input, &fixture).expect("write variable-sized fixture");

    let output = nuclease()
        .args([
            "--in",
            input.to_str().expect("UTF-8 input path"),
            "--paired",
            "--passthrough",
            "--summary",
            summary.to_str().expect("UTF-8 summary path"),
            "-qqq",
        ])
        .output()
        .expect("run variable-sized fixture");

    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, fixture.as_bytes());

    let summary: Value = serde_json::from_str(&fs::read_to_string(summary).expect("read summary"))
        .expect("parse summary");

    assert_eq!(summary["reads_seen"], 6);
    assert_eq!(summary["reads_emitted"], 6);
    assert_eq!(summary["pairs_seen"], 3);
    assert_eq!(summary["pairs_emitted"], 3);
    assert_eq!(summary["bases_seen"], bases);
}
