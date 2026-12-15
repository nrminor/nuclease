use super::*;

#[test]
fn split_plan_runs_through_binning_but_stops_at_the_first_rejection() -> Result<()> {
    let settings = serde_json::from_str(
        r#"{"merge_pairs":true,"adapter_preset":"illumina-truseq","bin_qualities":3,"min_length":1}"#,
    )?;
    let mut plan = build_plan(&settings, RunLayout::Paired, None, None)?;
    let mut observer = RunObserver::new("split".into());
    plan.bind(&mut observer)?;
    let good = RecordView::new(b"a", b"ACGTAC", b"IIIIII");
    let bad = RecordView::new(b"b", b"NNNNNN", b"IIIIII");
    let pairs = [good, bad, good].map(|r| RecordPair::try_new(r.into(), r.into()).expect("mates"));
    let mut emitted = Vec::new();
    let mut sink = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
        emitted.push(outcome.emitted().count());
        Ok(())
    };
    plan.parallel(2)?
        .expect("all configured steps support independent execution")
        .execute(&pairs, &mut observer, &mut sink, |_| {})?;
    plan.finish(&mut observer, &mut sink)?;

    assert_eq!(emitted, [2, 0, 2]);
    let stages = observer.plan().expect("bound plan").stages();
    assert_eq!(stages[0].entered().units(), 3);
    let last = stages.last().expect("binning");
    assert_eq!(last.code(), "quality_bin");
    assert_eq!(last.entered().units(), 2);
    Ok(())
}

fn execute_configured_plan(
    mut plan: ExecutablePlan,
    units: &[ActiveUnit<'_>],
) -> Result<(Vec<u8>, Vec<ReadSetStats>, u64)> {
    let mut observer = RunObserver::new("configuration parity".to_owned());
    plan.bind(&mut observer)?;
    let mut output = Vec::new();

    let mut sink = |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
        for record in outcome.emitted() {
            output.push(b'@');
            output.extend_from_slice(record.header());
            output.push(b'\n');
            output.extend_from_slice(record.sequence());
            output.extend_from_slice(b"\n+\n");
            output.extend_from_slice(record.quality());
            output.push(b'\n');
            observer.record_emitted(record.sequence().len());
        }

        Ok(())
    };

    for &unit in units {
        plan.execute(unit, &mut observer, &mut sink)?;
    }

    let counts = plan.finish(&mut observer, &mut sink)?;

    Ok((output, counts, observer.reads_rejected))
}

#[test]
fn entropy_stage_reports_traffic_even_when_disabled() -> Result<()> {
    let read = RecordView::new(b"read", b"AAAA", b"IIII");
    for (threshold, kept) in [(0.0, 1), (0.01, 0)] {
        let settings = ProcessingSettings {
            min_length: 1,
            min_entropy: threshold,
            ..ProcessingSettings::default()
        };
        let mut plan = build_plan(&settings, RunLayout::Single, None, None)?;
        let mut observer = RunObserver::new("entropy".into());
        plan.bind(&mut observer)?;
        let mut sink = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());
        plan.execute(ActiveUnit::Single(read), &mut observer, &mut sink)?;
        plan.finish(&mut observer, &mut sink)?;

        let stages = observer.plan().expect("bound plan").stages();
        let entropy = stages
            .iter()
            .find(|stage| stage.code() == "min_entropy")
            .expect("entropy stage");
        assert_eq!(entropy.entered().records(), 1);
        assert_eq!(entropy.emitted().records(), kept);
        assert_eq!(observer.reads_rejected, 1 - kept);
    }
    Ok(())
}

#[test]
fn scientific_sorting_settings_require_resources() -> Result<()> {
    let settings: ProcessingSettings = serde_json::from_str(r#"{"dedup":true}"#)?;
    assert!(build_plan(&settings, RunLayout::Single, None, None).is_err());

    Ok(())
}

#[test]
fn prepared_selection_must_match_independent_json_settings() -> Result<()> {
    let index =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/deacon-0.19.1/exact-k7-w3.idx");
    let selection =
        MinimizerFilter::load(Some(&index), 1, None, 2, SelectionPolicy::DepletionVeto)?;

    for json in [
        "{}",
        r#"{"enrich_min_hits":2}"#,
        r#"{"deplete_min_hits":1}"#,
        r#"{"enrich_min_hits":1,"selection_policy":"enrichment-rescue"}"#,
        r#"{"enrich_min_hits":1,"passthrough":true}"#,
    ] {
        let settings: ProcessingSettings = serde_json::from_str(json)?;
        assert!(
            build_plan(&settings, RunLayout::Single, selection.as_ref(), None).is_err(),
            "{json}"
        );
    }

    let settings: ProcessingSettings =
        serde_json::from_str(r#"{"enrich_min_hits":1,"min_length":0}"#)?;
    assert!(build_plan(&settings, RunLayout::Single, None, None).is_err());

    let plan = build_plan(&settings, RunLayout::Single, selection.as_ref(), None)?;
    let units = [
        ActiveUnit::Single(RecordView::new(b"hit", b"AAAAAAAAA", b"IIIIIIIII")),
        ActiveUnit::Single(RecordView::new(b"miss", b"CCCCCCCCC", b"IIIIIIIII")),
    ];
    let actual = execute_configured_plan(plan, &units)?;

    assert_eq!(actual.0, b"@hit\nAAAAAAAAA\n+\nIIIIIIIII\n");
    assert_eq!(actual.2, 1);

    let defaults = MinimizerFilter::builder()
        .enrich_index(index.as_path())
        .build(&[])?;
    assert!(
        build_plan(
            &ProcessingSettings::default(),
            RunLayout::Single,
            defaults.as_ref(),
            None
        )
        .is_ok()
    );

    Ok(())
}

#[test]
fn repeated_split_batches_keep_selection_decisions_pair_atomic() -> Result<()> {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/deacon-0.19.1");
    let settings = serde_json::from_str(r#"{"enrich_min_hits":1,"min_length":1}"#)?;
    let hit = RecordView::new(b"pair", b"AAAAAAAAA", b"IIIIIIIII");
    let miss = RecordView::new(b"pair", b"CCCCCCCCC", b"IIIIIIIII");
    let pairs =
        [hit, miss, miss].map(|r| RecordPair::try_new(r.into(), miss.into()).expect("mates"));
    let batch = pairs.repeat(100);

    for name in ["exact-k7-w3.idx", "fuse32-k7-w3.pidx"] {
        let index = fixtures.join(name);
        let selection =
            MinimizerFilter::load(Some(&index), 1, None, 2, SelectionPolicy::DepletionVeto)?;
        let mut plan = build_plan(&settings, RunLayout::Paired, selection.as_ref(), None)?;
        let mut observer = RunObserver::new(name.into());
        plan.bind(&mut observer)?;
        let mut emitted = Vec::new();
        let mut sink = |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
            emitted.push(outcome.emitted().count());
            Ok(())
        };
        let mut parallel = plan.parallel(2)?.expect("independent selection");
        for _ in 0..2 {
            parallel.execute(&batch, &mut observer, &mut sink, |_| {})?;
        }
        drop(parallel);
        plan.finish(&mut observer, &mut sink)?;

        assert_eq!(emitted, [2, 0, 0].repeat(200), "{name}");
        let selection = &observer.plan().expect("bound plan").stages()[0];
        assert_eq!(selection.entered().units(), 600);
        assert_eq!(selection.emitted().units(), 200);
    }
    Ok(())
}

#[test]
fn prepared_selection_must_match_two_index_policy() -> Result<()> {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/deacon-0.19.1");
    let selection = MinimizerFilter::load(
        Some(&fixtures.join("exact-k7-w3.idx")),
        2,
        Some(&fixtures.join("exact-k33-w3.idx")),
        2,
        SelectionPolicy::EnrichmentRescue,
    )?;

    for json in ["{}", r#"{"selection_policy":"depletion-veto"}"#] {
        let settings: ProcessingSettings = serde_json::from_str(json)?;
        assert!(
            build_plan(&settings, RunLayout::Single, selection.as_ref(), None).is_err(),
            "{json}"
        );
    }

    let settings: ProcessingSettings =
        serde_json::from_str(r#"{"selection_policy":"enrichment-rescue"}"#)?;
    assert!(build_plan(&settings, RunLayout::Single, selection.as_ref(), None).is_ok());

    Ok(())
}

#[test]
fn cli_and_json_build_equivalent_single_read_plans() -> Result<()> {
    let units = [
        ActiveUnit::Single(RecordView::new(b"trimmed", b"ACGT", b"II!!")),
        ActiveUnit::Single(RecordView::new(b"good", b"TGCA", b"IIII")),
        ActiveUnit::Single(RecordView::new(b"good", b"TGCA", b"IIII")),
    ];
    let cases: &[(&[&str], &str, &[u8])] = &[
        (&[], "{}", b""),
        (
            &["--passthrough"],
            r#"{"passthrough":true}"#,
            b"@trimmed\nACGT\n+\nII!!\n@good\nTGCA\n+\nIIII\n@good\nTGCA\n+\nIIII\n",
        ),
        (
            &["--min-length", "3"],
            r#"{"min_length":3}"#,
            b"@good\nTGCA\n+\nIIII\n@good\nTGCA\n+\nIIII\n",
        ),
        (
            &["--min-length", "3", "--bin-qualities"],
            r#"{"min_length":3,"bin_qualities":5}"#,
            b"@good\nTGCA\n+\nEEEE\n@good\nTGCA\n+\nEEEE\n",
        ),
        (
            &["--min-length", "3", "--sort"],
            r#"{"min_length":3,"sort":true}"#,
            b"@good\nTGCA\n+\nIIII\n@good\nTGCA\n+\nIIII\n",
        ),
        (
            &["--min-length", "3", "--dedup"],
            r#"{"min_length":3,"dedup":true}"#,
            b"@good\nTGCA\n+\nIIII\n",
        ),
    ];
    let resources = SortResources::new(1_048_576, None);

    for &(flags, json, expected) in cases {
        let cli = Cli::try_parse_from(
            ["nuclease", "--in", "unused.fastq"]
                .into_iter()
                .chain(flags.iter().copied()),
        )?;
        let config = RunConfig::try_from(&cli)?;
        let settings: ProcessingSettings = serde_json::from_str(json)?;
        settings.validate(ProcessingContext::default())?;

        let cli_plan = build_plan(
            &config.processing,
            RunLayout::Single,
            config.selection.as_ref(),
            config.sorting.as_ref(),
        )?;
        let json_plan = build_plan(&settings, RunLayout::Single, None, Some(&resources))?;
        let actual = execute_configured_plan(json_plan, &units)?;

        assert_eq!(actual, execute_configured_plan(cli_plan, &units)?, "{json}");
        assert_eq!(actual.0, expected, "{json}");
    }

    Ok(())
}

#[test]
fn cli_and_json_build_equivalent_pair_merge_and_dedup_plans() -> Result<()> {
    let cli = Cli::try_parse_from([
        "nuclease",
        "--in",
        "unused.fastq",
        "--paired",
        "--merge-pairs",
        "--merge-min-overlap",
        "4",
        "--min-length",
        "1",
        "--dedup",
    ])?;
    let config = RunConfig::try_from(&cli)?;
    let settings: ProcessingSettings = serde_json::from_str(
        r#"{"merge_pairs":true,"merge_min_overlap":4,"min_length":1,"dedup":true}"#,
    )?;
    settings.validate(ProcessingContext::default())?;

    let pair = ActiveUnit::Pair(RecordPair::from_preserved_mates(
        RecordView::new(
            b"pair/1",
            b"ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC",
            b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        ),
        RecordView::new(
            b"pair/2",
            b"GATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT",
            b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        ),
    ));

    let cli_plan = build_plan(
        &config.processing,
        RunLayout::Paired,
        config.selection.as_ref(),
        config.sorting.as_ref(),
    )?;
    let json_plan = build_plan(&settings, RunLayout::Paired, None, config.sorting.as_ref())?;
    let actual = execute_configured_plan(json_plan, &[pair, pair])?;

    assert_eq!(actual, execute_configured_plan(cli_plan, &[pair, pair])?);
    assert_eq!(
        actual.1,
        [ReadSetStats {
            ingested: 2,
            ingested_reads: 2,
            emitted: 1,
            emitted_reads: 1,
        }]
    );

    let mut parser = parse_fastx_reader(Cursor::new(actual.0))?;
    assert_eq!(
        parser.next().expect("merged record")?.raw_seq(),
        b"ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC"
    );
    assert!(parser.next().is_none());

    Ok(())
}

#[test]
fn cli_and_json_share_prepared_selection_resources() -> Result<()> {
    let index =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/deacon-0.19.1/exact-k7-w3.idx");
    let cli = Cli::try_parse_from([
        "nuclease",
        "--in",
        "unused.fastq",
        "--enrich-index",
        index.to_str().expect("fixture path is UTF-8"),
        "--enrich-min-hits",
        "1",
        "--min-length",
        "0",
    ])?;
    let config = RunConfig::try_from(&cli)?;
    let settings: ProcessingSettings =
        serde_json::from_str(r#"{"enrich_min_hits":1,"min_length":0}"#)?;
    settings.validate(ProcessingContext {
        enrichment: true,
        ..ProcessingContext::default()
    })?;

    let units = [
        ActiveUnit::Single(RecordView::new(b"hit", b"AAAAAAAAA", b"IIIIIIIII")),
        ActiveUnit::Single(RecordView::new(b"miss", b"CCCCCCCCC", b"IIIIIIIII")),
    ];
    let cli_plan = build_plan(
        &config.processing,
        RunLayout::Single,
        config.selection.as_ref(),
        None,
    )?;
    let json_plan = build_plan(
        &settings,
        RunLayout::Single,
        config.selection.as_ref(),
        None,
    )?;
    let actual = execute_configured_plan(json_plan, &units)?;

    assert_eq!(actual, execute_configured_plan(cli_plan, &units)?);
    assert_eq!(actual.0, b"@hit\nAAAAAAAAA\n+\nIIIIIIIII\n");
    assert_eq!(actual.2, 1);

    Ok(())
}
