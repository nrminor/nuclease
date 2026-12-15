use super::*;

#[test]
fn mixed_units_deduplicate_atomically_and_distinguish_absent_mates() {
    for dedup in [false, true] {
        let dir = tempfile::tempdir().expect("temporary directory");
        let mut cfg = config(true, dedup);
        cfg.resources.memory_budget = 1;
        cfg.resources.temp_dir = Some(dir.path().to_owned());
        let mut worker = cfg.prepare().expect("prepare");
        let mut output = Collect::default();
        for (name, first, second) in [
            ("pair", b"AA".as_slice(), Some(b"CC".as_slice())),
            ("single", b"AA", None),
            ("empty", b"AA", Some(b"")),
            ("reverse", b"CC", Some(b"AA")),
            ("pair-copy", b"AA", Some(b"CC")),
            ("single-copy", b"AA", None),
        ] {
            let first = RecordView::new(name.as_bytes(), first, b"II");
            let unit = match second {
                Some(sequence) => ActiveUnit::Pair(RecordPair::from_preserved_mates(
                    first,
                    RecordView::new(name.as_bytes(), sequence, &b"II"[..sequence.len()]),
                )),
                None => ActiveUnit::Single(first),
            };
            worker.ingest(unit, &mut output).expect("mixed ingest");
        }
        assert!(output.units.is_empty(), "sorting defers output");
        assert!(std::fs::read_dir(dir.path()).expect("runs").count() > 1);
        worker
            .finish(&mut output, &RunControl::default())
            .expect("finishing the mixed-unit fixture should drain every accepted single and pair");
        let shapes: Vec<_> = output
            .units
            .iter()
            .map(|unit| {
                (
                    unit[0].1.as_slice(),
                    unit.get(1).map(|read| read.1.as_slice()),
                )
            })
            .collect();
        let single = (b"AA".as_slice(), None);
        let empty = (b"AA".as_slice(), Some(b"".as_slice()));
        let pair = (b"AA".as_slice(), Some(b"CC".as_slice()));
        let reverse = (b"CC".as_slice(), Some(b"AA".as_slice()));
        if dedup {
            assert_eq!(shapes, [single, empty, pair, reverse]);
        } else {
            assert_eq!(shapes, [single, single, empty, pair, pair, reverse]);
        }
        assert_eq!(std::fs::read_dir(dir.path()).expect("cleanup").count(), 0);
    }
}

#[test]
fn pair_dedup_preserves_membership_and_roles() {
    let mut worker = config(true, true).prepare().expect("prepare");
    let mut output = Collect::default();
    for (name1, name2, s1, s2) in [
        (
            b"one/1".as_slice(),
            b"one/2".as_slice(),
            b"AC".as_slice(),
            b"GT".as_slice(),
        ),
        (b"two/1", b"two/2", b"AC", b"GT"),
        (b"three/1", b"three/2", b"GT", b"AC"),
    ] {
        let left = RecordView::new(name1, s1, b"II");
        let right = RecordView::new(name2, s2, b"II");
        let pair = RecordPair::try_new(left.into(), right.into()).expect("valid pair");
        worker
            .ingest(ActiveUnit::Pair(pair), &mut output)
            .expect("ingest");
    }
    worker
        .finish(&mut output, &RunControl::default())
        .expect("finish");
    assert_eq!(output.units.len(), 2);
    for pair in output.units {
        assert_eq!(pair.len(), 2);
        assert!(pair[0].0.ends_with(b"/1"));
        assert!(pair[1].0.ends_with(b"/2"));
        assert_eq!(
            &pair[0].0[..pair[0].0.len() - 2],
            &pair[1].0[..pair[1].0.len() - 2]
        );
    }
}

#[test]
fn empty_and_sink_errors() {
    let worker = config(false, true).prepare().expect("prepare");
    let mut output = Collect::default();
    worker
        .finish(&mut output, &RunControl::default())
        .expect("empty");
    assert!(
        output.units.is_empty(),
        "unexpected units: {:?}",
        output.units
    );
    let mut worker = config(false, false).prepare().expect("prepare");
    worker
        .ingest(
            ActiveUnit::Single(RecordView::new(b"x", b"A", b"I")),
            &mut output,
        )
        .expect("ingest");
    output.fail = true;
    let error = worker
        .finish(&mut output, &RunControl::default())
        .expect_err("sink error");
    assert!(
        matches!(error, RunError::Internal(InternalError::PlanInvariant { detail }) if detail == "sink failure")
    );
}

#[test]
fn sort_without_dedup_retains_duplicates() {
    let mut worker = config(false, false).prepare().expect("prepare");
    let mut output = Collect::default();
    for name in [b"a", b"b"] {
        worker
            .ingest(
                ActiveUnit::Single(RecordView::new(name, b"AC", b"II")),
                &mut output,
            )
            .expect("ingest");
    }
    worker
        .finish(&mut output, &RunControl::default())
        .expect("finish");
    assert_eq!(output.units.len(), 2);
}

#[test]
fn reject_shape_and_source_mismatches() {
    let mut worker = config(false, false).prepare().expect("prepare");
    let mut output = Collect::default();
    let a = RecordView::new(b"a", b"A", b"I").with_source(InputSource::LocalSingle {
        input: Path::new("a"),
    });
    let b = RecordView::new(b"b", b"A", b"I").with_source(InputSource::LocalSingle {
        input: Path::new("b"),
    });
    worker
        .ingest(ActiveUnit::Single(a), &mut output)
        .expect("first");
    assert!(worker.ingest(ActiveUnit::Single(b), &mut output).is_err());
    let pair = RecordPair::try_new(
        RecordView::new(b"x/1", b"A", b"I").into(),
        RecordView::new(b"x/2", b"T", b"I").into(),
    )
    .expect("pair");
    assert!(worker.ingest(ActiveUnit::Pair(pair), &mut output).is_err());
}

#[test]
fn mixed_storage_rejects_source_changes_and_differing_mate_sources() {
    let absent = RecordView::new(b"read", b"AA", b"II");
    let a = absent.with_source(InputSource::LocalInterleavedPaired {
        input: Path::new("a.fastq"),
    });
    let b = absent.with_source(InputSource::LocalInterleavedPaired {
        input: Path::new("b.fastq"),
    });
    let pair = |left, right| ActiveUnit::Pair(RecordPair::from_preserved_mates(left, right));
    for (first, next) in [
        (ActiveUnit::Single(a), pair(b, b)),
        (pair(a, a), ActiveUnit::Single(b)),
        (ActiveUnit::Single(absent), pair(a, a)),
        (pair(a, a), ActiveUnit::Single(absent)),
        (pair(absent, absent), ActiveUnit::Single(a)),
        (ActiveUnit::Single(a), pair(absent, absent)),
        (ActiveUnit::Single(a), pair(a, b)),
        (ActiveUnit::Single(absent), pair(absent, a)),
    ] {
        let mut worker = config(true, false).prepare().expect("prepare");
        let mut output = Collect::default();
        worker.ingest(first, &mut output).expect("initial source");
        let error = worker
            .ingest(next, &mut output)
            .expect_err("source changed");
        assert!(matches!(error,
            RunError::Internal(InternalError::PlanInvariant { detail })
                if detail == "sort received records with differing input provenance"
        ));
        assert!(
            output.units.is_empty(),
            "unexpected units: {:?}",
            output.units
        );
    }
}
