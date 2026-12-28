use super::*;

#[test]
fn mixed_duplicate_completion_uses_actual_read_counts() -> Result<()> {
    let mut cli = test_cli();
    cli.processing.dedup = true;
    let config = RunConfig::try_from(&cli)?;
    let mut observer = RunObserver::new("mixed".to_owned());
    record_sort_completion(
        config.sorting.is_some(),
        config.processing.dedup,
        &[ReadSetStats {
            ingested: 5,
            ingested_reads: 7,
            emitted: 2,
            emitted_reads: 3,
        }],
        true,
        &mut observer,
    )?;
    assert_eq!(observer.reads_rejected, 4);
    assert_eq!(observer.pairs_rejected, 3);
    assert_eq!(observer.rejection_counts["duplicate"], 4);
    Ok(())
}

#[test]
fn dedup_boundary_counts_exclude_downstream_single_read_rejections() -> Result<()> {
    let mut cli = test_cli();
    cli.processing.dedup = true;
    let config = RunConfig::try_from(&cli)?;
    let mut plan = Plan::new()
        .min_length(1)
        .read_set_transform(SortConfig {
            pool: None,
            paired: false,
            dedup: true,
            resources: SortResources::new(1_048_576, None),
        })
        .min_length(3)
        .build()?;
    let mut observer = RunObserver::new("boundary test".to_owned());
    plan.bind(&mut observer)?;
    let mut emitted = Vec::new();
    let mut terminal = |outcome: &ExecutionOutcome<'_>, observer: &mut RunObserver| {
        for record in outcome.emitted() {
            observer.record_emitted(record.sequence().len());
            emitted.push(record.sequence().to_vec());
        }
        Ok(())
    };
    for sequence in [b"AAA".as_slice(), b"AAA", b"CCC", b"G"] {
        observer.record_seen(sequence.len());
        let quality = vec![b'I'; sequence.len()];
        plan.execute(
            ActiveUnit::Single(RecordView::new(b"read", sequence, &quality)),
            &mut observer,
            &mut terminal,
        )?;
    }
    let counts = plan.finish(&mut observer, &mut terminal)?;
    assert_eq!(
        counts,
        [ReadSetStats {
            ingested: 4,
            ingested_reads: 4,
            emitted: 3,
            emitted_reads: 3,
        }]
    );
    assert_eq!(emitted, [b"AAA".to_vec(), b"CCC".to_vec()]);
    assert_eq!(observer.reads_rejected, 1);
    record_sort_completion(
        config.sorting.is_some(),
        config.processing.dedup,
        &counts,
        false,
        &mut observer,
    )?;
    assert_eq!(observer.reads_seen, 4);
    assert_eq!(observer.reads_emitted, 2);
    assert_eq!(observer.reads_rejected, 2);
    assert_eq!(observer.rejection_counts["too_short"], 1);
    assert_eq!(observer.rejection_counts["duplicate"], 1);
    Ok(())
}

#[test]
fn dedup_boundary_counts_exclude_downstream_pair_rejections() -> Result<()> {
    let temp = tempdir()?;
    let output_path = temp.path().join("pairs.fastq");
    let mut output = OutputArgs::new(
        OutputFormat::Fastq,
        Some(OutputEncoding::Plain),
        Some(output_path.clone()),
        None,
        None,
    )
    .resolve_paired()?;
    let mut cli = test_cli();
    cli.processing.dedup = true;
    let config = RunConfig::try_from(&cli)?;
    let mut plan = Plan::new()
        .min_length(1)
        .read_set_transform(SortConfig {
            pool: None,
            paired: true,
            dedup: true,
            resources: SortResources::new(1_048_576, None),
        })
        .min_length(3)
        .build()?;
    let mut observer = RunObserver::new("pair boundary test".to_owned());
    plan.bind(&mut observer)?;
    for (left, right) in [("AAA", "CCC"), ("AAA", "CCC"), ("CCC", "GGG"), ("A", "C")] {
        let quality = vec![b'I'; left.len()];
        let pair = RecordPair::from_preserved_mates(
            RecordView::new(b"read/1", left.as_bytes(), &quality),
            RecordView::new(b"read/2", right.as_bytes(), &quality),
        );
        observer.pairs_seen += 1;
        observer.record_seen(left.len());
        observer.record_seen(right.len());
        plan.execute(ActiveUnit::Pair(pair), &mut observer, &mut output)?;
    }
    let counts = plan.finish(&mut observer, &mut output)?;
    assert_eq!(
        counts,
        [ReadSetStats {
            ingested: 4,
            ingested_reads: 8,
            emitted: 3,
            emitted_reads: 6,
        }]
    );
    assert_eq!(observer.pairs_rejected, 1);
    record_sort_completion(
        config.sorting.is_some(),
        config.processing.dedup,
        &counts,
        true,
        &mut observer,
    )?;
    assert_eq!(observer.reads_seen, 8);
    assert_eq!(observer.reads_emitted, 4);
    assert_eq!(observer.reads_rejected, 4);
    assert_eq!(observer.reads_suppressed, 0);
    assert_eq!(observer.pairs_emitted, 2);
    assert_eq!(observer.pairs_rejected, 2);
    assert_eq!(observer.rejection_counts["too_short"], 2);
    assert_eq!(observer.rejection_counts["duplicate"], 2);
    output.finish()?;
    assert_eq!(
        fs::read(output_path)?,
        b"@read/1\nAAA\n+\nIII\n@read/2\nCCC\n+\nIII\n@read/1\nCCC\n+\nIII\n@read/2\nGGG\n+\nIII\n"
    );
    Ok(())
}

struct SimulatedLateEnaFailure {
    prefix: Cursor<Vec<u8>>,
    spill_dir: PathBuf,
}

impl Read for SimulatedLateEnaFailure {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() {
            return Ok(0);
        }
        let count = self.prefix.read(buffer)?;
        if count != 0 {
            return Ok(count);
        }
        assert!(
            fs::read_dir(&self.spill_dir)?.next().is_some(),
            "the simulated late failure must happen after an actual spill"
        );
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "ENA compressed MD5 mismatch",
        ))
    }
}

#[test]
fn simulated_late_ena_reader_failure_aborts_sort_without_draining_or_summary() -> Result<()> {
    // This is a pipeline abort test, not a network or checksum-verification test.
    let temp = tempdir()?;
    let spill_dir = temp.path().join("spill");
    let output_path = temp.path().join("output.fastq");
    let summary_path = temp.path().join("summary.json");
    fs::create_dir(&spill_dir)?;
    let sequence = "A".repeat(2048);
    let quality = "I".repeat(2048);
    let mut prefix = Vec::new();
    for index in 0..600 {
        writeln!(prefix, "@read-{index}\n{sequence}\n+\n{quality}")?;
    }
    let mut cli = test_cli();
    cli.processing.passthrough = true;
    cli.processing.sort = true;
    cli.sorting.memory_mib = Some(1);
    cli.sorting.temp_dir = Some(spill_dir.clone());
    cli.summary = Some(summary_path.clone());
    let config = RunConfig::try_from(&cli)?;
    let output = OutputArgs::new(
        OutputFormat::Fastq,
        Some(OutputEncoding::Plain),
        Some(output_path.clone()),
        None,
        None,
    )
    .resolve_single()?;
    let error = SingleEndContext {
        source: SingleSource::Ena {
            accession: Accession::new("SRR35939766")?,
        },
        readers: Box::new(SimulatedLateEnaFailure {
            prefix: Cursor::new(prefix),
            spill_dir: spill_dir.clone(),
        }),
        output,
    }
    .run(&config, &cli.ui_policy())
    .expect_err("simulated integrity failure must abort");
    assert_eq!(error.exit_code(), ExitCode::from(75));
    assert!(
        matches!(&error, RunError::IndeterminateInput(IndeterminateInputError::Parser { reads_seen, .. }) if *reads_seen > 0)
    );
    assert!(format!("{error:?}").contains("ENA compressed MD5 mismatch"));
    assert_eq!(fs::metadata(output_path)?.len(), 0);
    assert!(!summary_path.exists());
    assert_eq!(fs::read_dir(spill_dir)?.count(), 0);
    Ok(())
}
