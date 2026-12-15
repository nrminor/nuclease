use super::*;

#[test]
fn paired_input_construction_checks_layout_without_opening_parsers() {
    let interleaved = PairedSource::LocalInterleaved {
        input: PathBuf::from("interleaved.fastq"),
    };
    let split = PairedSource::LocalSplit {
        input1: PathBuf::from("left.fastq"),
        input2: PathBuf::from("right.fastq"),
    };
    let reader = || Box::new(Cursor::new(Vec::<u8>::new()));

    assert!(paired::Input::interleaved(reader(), &interleaved).is_ok());
    assert!(paired::Input::split(reader(), reader(), &split).is_ok());

    assert!(matches!(
        paired::Input::interleaved(reader(), &split),
        Err(RunError::Internal(_))
    ));
    assert!(matches!(
        paired::Input::split(reader(), reader(), &interleaved),
        Err(RunError::Internal(_))
    ));
}

#[test]
fn run_rejects_mismatched_layout_before_reading() -> Result<()> {
    let config = RunConfig::try_from(&test_cli())?;
    let control = RunControl::default();
    let source = SingleSource::Local {
        input: PathBuf::from("missing.fastq"),
    };
    let input = Input::Single(single::Input::new(
        Box::new(Cursor::new(Vec::<u8>::new())),
        &source,
    ));
    let mut observer = RunObserver::new("test".to_owned());
    let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| Ok(());

    let result =
        config
            .run_for(RunLayout::Paired, &control)?
            .process(input, &mut observer, &mut output);

    assert!(matches!(result, Err(RunError::Internal(_))));
    assert_eq!(observer.reads_seen, 0);

    Ok(())
}

#[test]
fn single_end_passthrough_preserves_fastq_bytes() -> Result<()> {
    let temp = tempdir()?;
    let input = temp.path().join("reads.fastq");
    let expected = b"@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nJJJJ\n";
    write_fixture(&input, expected)?;

    let reader = File::open(&input)?;
    let path = temp.path().join("output.fastq");
    let mut output = OutputArgs::new(
        OutputFormat::Fastq,
        Some(OutputEncoding::Plain),
        Some(path.clone()),
        None,
        None,
    )
    .resolve_single()?;
    let mut parser = parse_fastx_reader(reader)?;
    while let Some(parsed_record) = parser.next() {
        let parsed_record = parsed_record?;
        let record = RecordView::new(
            parsed_record.id(),
            parsed_record.raw_seq(),
            parsed_record
                .qual()
                .expect("FASTQ parser must provide quality scores"),
        );
        output.write_record(record)?;
    }

    output.finish()?;
    assert_eq!(std::fs::read(path)?, expected);
    Ok(())
}

#[test]
fn single_end_passthrough_preserves_rich_header_content() -> Result<()> {
    let temp = tempdir()?;
    let input = temp.path().join("reads.fastq");
    let expected = concat!(
        "@read1 sample=alpha lane=3 umi:ACGT-TGCA extra text\n",
        "ACGTN\n",
        "+\n",
        "IIIII\n",
        "@instrument:1:FCID:2:2104:15343:197393 1:N:0:NTTGTA\n",
        "TGCA\n",
        "+\n",
        "!~AB\n"
    )
    .as_bytes();
    write_fixture(&input, expected)?;

    let reader = File::open(&input)?;
    let path = temp.path().join("output.fastq");
    let mut output = OutputArgs::new(
        OutputFormat::Fastq,
        Some(OutputEncoding::Plain),
        Some(path.clone()),
        None,
        None,
    )
    .resolve_single()?;
    let mut parser = parse_fastx_reader(reader)?;
    while let Some(parsed_record) = parser.next() {
        let parsed_record = parsed_record?;
        let record = RecordView::new(
            parsed_record.id(),
            parsed_record.raw_seq(),
            parsed_record
                .qual()
                .expect("FASTQ parser must provide quality scores"),
        );
        output.write_record(record)?;
    }

    output.finish()?;
    assert_eq!(std::fs::read(path)?, expected);
    Ok(())
}

#[test]
fn single_end_passthrough_can_emit_fasta() -> Result<()> {
    let temp = tempdir()?;
    let input = temp.path().join("reads.fastq");
    write_fixture(
        &input,
        b"@read1 sample=alpha\nACGT\n+\nIIII\n@read2 sample=beta\nTGCA\n+\nJJJJ\n",
    )?;

    let reader = File::open(&input)?;
    let path = temp.path().join("output.fasta");
    let mut output = OutputArgs::new(
        OutputFormat::Fasta,
        Some(OutputEncoding::Plain),
        Some(path.clone()),
        None,
        None,
    )
    .resolve_single()?;
    let mut parser = parse_fastx_reader(reader)?;
    while let Some(parsed_record) = parser.next() {
        let parsed_record = parsed_record?;
        let record = RecordView::new(
            parsed_record.id(),
            parsed_record.raw_seq(),
            parsed_record
                .qual()
                .expect("FASTQ parser must provide quality scores"),
        );
        output.write_record(record)?;
    }

    output.finish()?;
    assert_eq!(
        std::fs::read(path)?,
        b">read1 sample=alpha\nACGT\n>read2 sample=beta\nTGCA\n"
    );
    Ok(())
}

#[test]
fn paired_passthrough_emits_interleaved_fastq() -> Result<()> {
    let r1 = Cursor::new(b"@r1/1\nAAAA\n+\nIIII\n@r2/1\nCCCC\n+\nJJJJ\n".as_slice());
    let r2 = Cursor::new(b"@r1/2\nTTTT\n+\nKKKK\n@r2/2\nGGGG\n+\nLLLL\n".as_slice());
    let temp = tempdir()?;
    let path = temp.path().join("interleaved.fastq");
    let mut output = OutputArgs::new(
        OutputFormat::Fastq,
        Some(OutputEncoding::Plain),
        Some(path.clone()),
        None,
        None,
    )
    .resolve_paired()?;
    let mut parser_r1 = parse_fastx_reader(r1)?;
    let mut parser_r2 = parse_fastx_reader(r2)?;
    loop {
        match (parser_r1.next(), parser_r2.next()) {
            (Some(parsed_r1), Some(parsed_r2)) => {
                let parsed_r1 = parsed_r1?;
                let parsed_r2 = parsed_r2?;
                output.write_pair(
                    RecordView::new(
                        parsed_r1.id(),
                        parsed_r1.raw_seq(),
                        parsed_r1
                            .qual()
                            .expect("FASTQ parser must provide quality scores"),
                    ),
                    RecordView::new(
                        parsed_r2.id(),
                        parsed_r2.raw_seq(),
                        parsed_r2
                            .qual()
                            .expect("FASTQ parser must provide quality scores"),
                    ),
                )?;
            }
            (None, None) => break,
            _ => {
                bail!("paired FASTQ inputs have different record counts");
            }
        }
    }

    output.finish()?;
    assert_eq!(
        std::fs::read(path)?,
        b"@r1/1\nAAAA\n+\nIIII\n@r1/2\nTTTT\n+\nKKKK\n@r2/1\nCCCC\n+\nJJJJ\n@r2/2\nGGGG\n+\nLLLL\n"
    );
    Ok(())
}

#[test]
fn paired_passthrough_fails_when_record_counts_differ() -> Result<()> {
    let temp = tempdir()?;
    let out = temp.path().join("interleaved.fastq");
    let r1 = Cursor::new(b"@r1/1\nAAAA\n+\nIIII\n@r2/1\nCCCC\n+\nJJJJ\n".as_slice());
    let r2 = Cursor::new(b"@r1/2\nTTTT\n+\nKKKK\n".as_slice());

    let output_args = OutputArgs::new(
        OutputFormat::Fastq,
        Some(OutputEncoding::Plain),
        Some(out),
        None,
        None,
    );
    let output = output_args.resolve_paired()?;
    let cli = test_cli();
    let ui = cli.ui_policy();
    let config = RunConfig::try_from(&cli)?;
    let error = PairedEndContext {
        source: PairedSource::LocalSplit {
            input1: "reads_1.fastq.gz".into(),
            input2: "reads_2.fastq.gz".into(),
        },
        readers: crate::pipeline::PairedReaders::Split {
            left: Box::new(r1),
            right: Box::new(r2),
        },
        output,
    }
    .run(&config, &ui)
    .expect_err("mismatched paired inputs should fail");

    let RunError::MalformedInput(error) = error else {
        panic!("local count mismatch should be malformed input");
    };
    assert!(matches!(
        *error,
        MalformedInputError::PairedRecordCount {
            complete_pairs_seen: 1,
            reads_seen: 3,
            ..
        }
    ));
    Ok(())
}

#[test]
fn missing_local_input_retains_not_found_source() -> Result<()> {
    let temp = tempdir()?;
    let missing = temp.path().join("missing.fastq");
    let output = OutputArgs::new(
        OutputFormat::Fastq,
        Some(OutputEncoding::Plain),
        None,
        None,
        None,
    );
    let Err(error) = PairedEndContext::open_local_interleaved(missing, output) else {
        panic!("missing local input should fail before output opens");
    };
    assert!(
        error.source().is_some(),
        "typed root should preserve the filesystem source"
    );

    let RunError::UnavailableInput(crate::error::UnavailableInputError::OpenLocalFastq {
        source,
        ..
    }) = error
    else {
        panic!("missing path should retain its typed unavailable-input cause");
    };
    assert_eq!(source.kind(), io::ErrorKind::NotFound);
    Ok(())
}
