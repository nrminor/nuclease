use super::*;

#[test]
fn mixed_spills_preserve_payloads_sources_and_first_sorted_representatives() {
    let mut previous = None;
    for memory_budget in [1, 8 * 1024 * 1024] {
        let dir = tempfile::tempdir().expect("temporary directory");
        let mut cfg = config(true, true);
        cfg.memory_budget = memory_budget;
        cfg.temp_dir = Some(dir.path().to_owned());
        let mut worker = cfg.prepare().expect("prepare");
        let mut output = Collect::default();
        let source = InputSource::LocalInterleavedPaired {
            input: Path::new("paired.fastq"),
        };
        for (name, mate, base, quality) in [
            ("single-loser", None, b'A', b'I'),
            ("pair-loser/1", Some("pair-loser/2"), b'A', b'I'),
            ("orphan/2", None, b'T', b'J'),
            ("pair-winner/1", Some("pair-winner/2"), b'A', b'!'),
            ("single-winner", None, b'A', b'!'),
        ] {
            let sequence = vec![base; 40_000];
            let qualities = vec![quality; sequence.len()];
            let second_sequence = vec![b'C'; sequence.len()];
            let first = RecordView::new(name.as_bytes(), &sequence, &qualities).with_source(source);
            let unit = match mate {
                Some(name) => ActiveUnit::Pair(RecordPair::from_preserved_mates(
                    first,
                    RecordView::new(name.as_bytes(), &second_sequence, &qualities)
                        .with_source(source),
                )),
                None => ActiveUnit::Single(first),
            };
            worker.ingest(unit, &mut output).expect("mixed ingest");
        }
        if memory_budget == 1 {
            assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 1);
        }
        assert!(
            output.units.is_empty(),
            "unexpected units: {:?}",
            output.units
        );
        worker
            .finish(&mut output, &RunControl::default())
            .expect("finish");
        let names: Vec<_> = output
            .units
            .iter()
            .flatten()
            .map(|r| r.0.as_slice())
            .collect();
        assert_eq!(
            names,
            [
                b"single-winner".as_slice(),
                b"pair-winner/1",
                b"pair-winner/2",
                b"orphan/2"
            ]
        );
        let fields: Vec<_> = output
            .units
            .iter()
            .flatten()
            .map(|r| (&r.1, &r.2))
            .collect();
        for ((sequence, quality), (base, score)) in
            fields
                .into_iter()
                .zip([(b'A', b'!'), (b'A', b'!'), (b'C', b'!'), (b'T', b'J')])
        {
            assert_eq!(sequence, &vec![base; 40_000]);
            assert_eq!(quality, &vec![score; 40_000]);
        }
        assert_eq!(output.sources, vec![Some(format!("{source:?}")); 4]);
        assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
        if let Some(expected) = previous {
            assert_eq!(output.units, expected);
        }
        previous = Some(output.units);
    }
}

#[test]
fn filter_survivors_cross_spilled_sorting_with_the_existing_orphan_policy() {
    for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
        let dir = tempfile::tempdir().expect("temporary directory");
        let mut cfg = config(true, true);
        cfg.memory_budget = 1;
        cfg.temp_dir = Some(dir.path().to_owned());
        let mut plan = Plan::new()
            .min_length(2)
            .orphan_policy(policy)
            .read_set_transform(cfg)
            .build()
            .expect("plan");
        let mut observer = RunObserver::new("orphan-test".into());
        plan.bind(&mut observer)
            .expect("a fresh execution should initialize an unused observer");
        let mut sequences = Vec::new();
        let mut output = |outcome: &crate::plan::ExecutionOutcome<'_>, _: &mut RunObserver| {
            sequences.extend(outcome.emitted().map(|r| r.sequence().to_vec()));
            Ok(())
        };
        for (left, right) in [(b"AA".as_slice(), b"C".as_slice()), (b"A", b"TT")] {
            // Bare identifiers do not encode mate side; both survivor paths must work.
            let pair = RecordPair::try_new(
                RecordView::new(b"read", left, &b"II"[..left.len()]).into(),
                RecordView::new(b"read", right, &b"II"[..right.len()]).into(),
            )
            .expect("pair");
            plan.execute(ActiveUnit::Pair(pair), &mut observer, &mut output)
                .expect("filter and sort");
        }
        let counts = plan.finish(&mut observer, &mut output).expect("finish");
        assert_eq!(counts.len(), 1);
        assert_eq!(observer.reads_rejected, 2);
        if policy == OrphanPolicy::EmitOrphan {
            assert_eq!(sequences, [b"AA".to_vec(), b"TT".to_vec()]);
            assert_eq!(counts[0].ingested_reads, 2);
            assert_eq!(counts[0].emitted_reads, 2);
            assert_eq!(observer.reads_suppressed, 0);
        } else {
            assert!(sequences.is_empty(), "unexpected sequences: {sequences:?}");
            assert_eq!(counts[0].ingested_reads, 0);
            assert_eq!(counts[0].emitted_reads, 0);
            assert_eq!(observer.reads_suppressed, 2);
        }
        assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
    }
}

#[test]
fn singles_sort_and_deduplicate_across_spills() {
    let dir = tempfile::tempdir().expect("temporary directory");
    let mut cfg = config(false, true);
    cfg.temp_dir = Some(dir.path().to_owned());
    let mut worker = cfg.prepare().expect("prepare");
    let mut output = Collect::default();
    // Long fields force several spill runs, while case and ambiguity collide in packed keys.
    for (name, byte, quality) in [
        (b"z".as_slice(), b'N', b'I'),
        (b"a", b'A', b'J'),
        (b"b", b'N', b'!'),
        (b"c", b'a', b'I'),
        (b"d", b'A', b'!'),
    ] {
        let seq = vec![byte; 40_000];
        let qual = vec![quality; seq.len()];
        let record = RecordView::new(name, &seq, &qual).with_source(InputSource::LocalSingle {
            input: Path::new("reads.fastq"),
        });
        worker
            .ingest(ActiveUnit::Single(record), &mut output)
            .expect("ingest");
    }
    worker
        .finish(&mut output, &RunControl::default())
        .expect("finish");
    assert_eq!(output.units.len(), 3);
    let mut names: Vec<_> = output
        .units
        .iter()
        .map(|unit| unit[0].0.as_slice())
        .collect();
    names.sort_unstable();
    assert_eq!(names, [b"b", b"c", b"d"]);
    assert!(output.sources.iter().all(|source| {
        source
            .as_ref()
            .is_some_and(|text| text.contains("reads.fastq"))
    }));
}

#[test]
fn long_reads_survive_intermediate_merges_before_deduplication() {
    let dir = tempfile::tempdir().expect("temporary directory");
    let mut cfg = config(false, true);
    cfg.memory_budget = 1;
    cfg.temp_dir = Some(dir.path().to_owned());
    let mut worker = cfg.prepare().expect("prepare");
    let mut output = Collect::default();
    let sequence = vec![b'A'; 150_000];
    let quality = vec![b'I'; sequence.len()];

    // Exceed the default 128-way merge fan-in without a large fixture.
    let long = RecordView::new(b"long", &sequence, &quality);
    let short = RecordView::new(b"short", b"T", b"I");
    for record in std::iter::repeat_n(long, 8).chain(std::iter::repeat_n(short, 122)) {
        worker
            .ingest(ActiveUnit::Single(record), &mut output)
            .expect("ingest");
    }
    assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 128);

    worker
        .finish(&mut output, &RunControl::default())
        .expect("drain");

    assert_eq!(output.units.len(), 2);
    assert_eq!(output.units[0][0], (b"long".to_vec(), sequence, quality));
    assert_eq!(output.units[1][0].0, b"short");
    assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
}

#[test]
fn pair_dedup_across_spilled_runs() {
    let dir = tempfile::tempdir().expect("temporary directory");
    let mut cfg = config(true, true);
    cfg.temp_dir = Some(dir.path().to_owned());
    let mut worker = cfg.prepare().expect("prepare");
    let mut output = Collect::default();
    for (left_name, right_name, base) in [
        (b"one/1".as_slice(), b"one/2".as_slice(), b'A'),
        (b"two/1", b"two/2", b'N'),
        (b"three/1", b"three/2", b'A'),
    ] {
        let left_seq = vec![base; 40_000];
        let right_seq = vec![b'T'; 40_000];
        let quality = vec![b'I'; 40_000];
        let left = RecordView::new(left_name, &left_seq, &quality);
        let right = RecordView::new(right_name, &right_seq, &quality);
        let pair = RecordPair::try_new(left.into(), right.into()).expect("pair");
        worker
            .ingest(ActiveUnit::Pair(pair), &mut output)
            .expect("ingest");
    }
    worker
        .finish(&mut output, &RunControl::default())
        .expect("finish");
    assert_eq!(output.units.len(), 2);
    for pair in &output.units {
        assert_eq!(
            &pair[0].0[..pair[0].0.len() - 2],
            &pair[1].0[..pair[1].0.len() - 2]
        );
    }
    assert_eq!(
        std::fs::read_dir(dir.path())
            .expect("read temp dir")
            .count(),
        0
    );
}

#[test]
fn mixed_spill_drain_stops_at_the_first_sink_error_and_cleans_up() {
    let dir = tempfile::tempdir().expect("temporary directory");
    let mut cfg = config(true, true);
    cfg.memory_budget = 1;
    cfg.temp_dir = Some(dir.path().to_owned());
    let mut plan = Plan::new()
        .read_set_transform(cfg)
        .build()
        .expect("build mixed spill plan");
    let mut observer = RunObserver::new("sink-error".into());
    plan.bind(&mut observer)
        .expect("a fresh execution should initialize an unused observer");
    let mut calls = 0;
    let mut accepted = Vec::new();
    let mut output = |outcome: &crate::plan::ExecutionOutcome<'_>, _: &mut RunObserver| {
        calls += 1;
        if calls == 2 {
            return Err(invariant("mixed sink failure"));
        }
        accepted.extend(outcome.emitted().map(|r| r.sequence().to_vec()));
        Ok(())
    };
    for unit in [
        ActiveUnit::Single(RecordView::new(b"first", b"AA", b"II")),
        ActiveUnit::Pair(RecordPair::from_preserved_mates(
            RecordView::new(b"pair/1", b"CC", b"II"),
            RecordView::new(b"pair/2", b"GG", b"II"),
        )),
        ActiveUnit::Single(RecordView::new(b"last", b"TT", b"II")),
    ] {
        plan.execute(unit, &mut observer, &mut output)
            .expect("execute");
    }
    assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 1);
    let error = plan
        .finish(&mut observer, &mut output)
        .expect_err("sink failure");
    assert!(matches!(error,
        RunError::Internal(InternalError::PlanInvariant { detail })
            if detail == "mixed sink failure"
    ));
    assert_eq!(calls, 2);
    assert_eq!(accepted, [b"AA".to_vec()]);
    assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
}

#[test]
fn spill_io_failure_is_not_an_internal_error() {
    let mut cfg = config(false, false);
    cfg.temp_dir = Some(Path::new("/definitely-nonexistent-nuclease-dir").to_owned());
    let mut worker = cfg.prepare().expect("prepare");
    let mut output = Collect::default();
    let seq = vec![b'A'; 100_000];
    let qual = vec![b'I'; seq.len()];
    let error = worker
        .ingest(
            ActiveUnit::Single(RecordView::new(b"x", &seq, &qual)),
            &mut output,
        )
        .err()
        .or_else(|| worker.finish(&mut output, &RunControl::default()).err())
        .expect("spill must fail");
    assert_eq!(error.exit_code(), ExitCode::from(74));
}
