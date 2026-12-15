use super::*;

#[test]
fn parser_errors_are_classified_by_origin_and_typed_kind() -> Result<()> {
    let accession = Accession::new("SRR35939766")?;
    let mut observer = RunObserver::new(format!("ena:{accession}"));
    observer.reads_seen = 7;
    observer.pairs_seen = 3;

    let parser_errors = [
        ParseError::from(io::Error::other("remote read failed")),
        ParseError::new_unknown_format(b'!'),
        ParseError::new_invalid_start(b'!', ErrorPosition::default(), Format::Fastq),
        ParseError::new_invalid_separator(b'!', ErrorPosition::default()),
        ParseError::new_unequal_length(4, 1, ErrorPosition::default()),
        ParseError::new_unexpected_end(ErrorPosition::default(), Format::Fastq),
        ParseError::new_empty_file(),
    ];

    for source in parser_errors.iter().cloned() {
        let expected_kind = source.kind.clone();
        let error = crate::error::constructors::single_parser_error(
            InputOrigin::Ena(&accession),
            format!("ena:{accession}"),
            &AdmissionPolicy::Error,
            &observer,
            source,
        );
        let RunError::IndeterminateInput(IndeterminateInputError::Parser {
            accession: observed_accession,
            mate,
            reads_seen,
            pairs_seen,
            source,
        }) = error
        else {
            panic!("all ENA parser errors should remain indeterminate");
        };
        assert_eq!(observed_accession, accession);
        assert_eq!(mate, None);
        assert_eq!(reads_seen, 7);
        assert_eq!(pairs_seen, 3);
        assert_eq!(source.kind, expected_kind);
    }

    let local_path = Path::new("reads.fastq");
    let error = crate::error::constructors::single_parser_error(
        InputOrigin::Local(local_path),
        "local:reads.fastq".to_owned(),
        &AdmissionPolicy::Error,
        &observer,
        ParseError::from(io::Error::other("local read failed")),
    );
    let RunError::Io(IoError::LocalFastqRead { source, .. }) = error else {
        panic!("local parser I/O should retain the I/O category");
    };
    assert_eq!(source.kind, ParseErrorKind::Io);

    for source in parser_errors.into_iter().filter(|source| {
        !matches!(
            &source.kind,
            ParseErrorKind::Io | ParseErrorKind::UnknownFormat | ParseErrorKind::EmptyFile
        )
    }) {
        let expected_kind = source.kind.clone();
        let error = crate::error::constructors::single_parser_error(
            InputOrigin::Local(local_path),
            "local:reads.fastq".to_owned(),
            &AdmissionPolicy::Error,
            &observer,
            source,
        );
        assert!(
            error.source().is_some(),
            "typed root should preserve the parser source"
        );
        let RunError::MalformedInput(error) = error else {
            panic!("local structural parser error should be malformed input");
        };
        assert!(matches!(
            *error,
            MalformedInputError::LocalParser { source, .. }
                if source.kind == expected_kind
        ));
    }

    Ok(())
}

#[test]
fn local_parser_source_classification_preserves_typed_source() {
    let mut observer = RunObserver::new("local:reads.fastq".to_owned());
    observer.reads_seen = 7;
    observer.pairs_seen = 3;
    let local_path = Path::new("reads.fastq");

    for source in [
        ParseError::new_unknown_format(b'!'),
        ParseError::new_empty_file(),
    ] {
        let expected_kind = source.kind.clone();
        let error = crate::error::constructors::single_parser_error(
            InputOrigin::Local(local_path),
            "local:reads.fastq".to_owned(),
            &AdmissionPolicy::Error,
            &observer,
            source,
        );
        assert!(
            error.source().is_some(),
            "source-classification failures should retain the parser source"
        );
        assert!(matches!(
            error,
            RunError::MalformedInput(error)
                if matches!(
                    &*error,
                    MalformedInputError::UnreadableFastq { source, .. }
                        if source.kind == expected_kind
                )
        ));
    }
}

#[test]
fn record_count_errors_preserve_origin_and_local_layout() -> Result<()> {
    let mut observer = RunObserver::new("test".to_owned());
    observer.reads_seen = 3;
    observer.pairs_seen = 1;
    let accession = Accession::new("SRR35939766")?;
    let ena_source = PairedSource::Ena { accession };
    let interleaved_source = PairedSource::LocalInterleaved {
        input: "reads.fastq".into(),
    };
    let split_source = PairedSource::LocalSplit {
        input1: "reads_1.fastq".into(),
        input2: "reads_2.fastq".into(),
    };

    assert!(matches!(
        crate::error::constructors::left_record_count_error(
            ena_source.left_input_origin(),
            ena_source.input_layout(),
            ena_source.input_label(),
            "read2/1".to_owned(),
            &observer,
        ),
        RunError::IndeterminateInput(IndeterminateInputError::Content {
            problem: EnaContentProblem::RecordCount {
                complete_pairs_seen: 1,
                present_mate: MateSide::Left,
                ref header,
            },
            ..
        }) if header == "read2/1"
    ));
    assert!(matches!(
        crate::error::constructors::left_record_count_error(
            interleaved_source.left_input_origin(),
            interleaved_source.input_layout(),
            interleaved_source.input_label(),
            "read2/1".to_owned(),
            &observer,
        ),
        RunError::MalformedInput(error)
            if matches!(*error, MalformedInputError::InterleavedRecordCount { .. })
    ));
    assert!(matches!(
        crate::error::constructors::right_record_count_error(
            split_source.right_input_origin(),
            split_source.input_layout(),
            split_source.input_label(),
            "read2/2".to_owned(),
            &observer,
        ),
        RunError::MalformedInput(error)
            if matches!(*error, MalformedInputError::PairedRecordCount { .. })
    ));
    Ok(())
}

#[test]
fn missing_quality_errors_preserve_input_origin() -> Result<()> {
    let mut observer = RunObserver::new("test".to_owned());
    observer.reads_seen = 7;
    observer.pairs_seen = 3;
    let accession = Accession::new("SRR35939766")?;
    let ena_source = SingleSource::Ena { accession };
    let local_source = SingleSource::Local {
        input: "reads.fastq".into(),
    };

    assert!(matches!(
        crate::error::constructors::missing_single_quality_error(
            ena_source.input_origin(),
            ena_source.input_label(),
            &observer,
        ),
        RunError::IndeterminateInput(IndeterminateInputError::Content {
            problem: EnaContentProblem::MissingQuality { mate: "single", .. },
            ..
        })
    ));
    assert!(matches!(
        crate::error::constructors::missing_single_quality_error(
            local_source.input_origin(),
            local_source.input_label(),
            &observer,
        ),
        RunError::MalformedInput(error)
            if matches!(*error, MalformedInputError::MissingQuality { .. })
    ));
    Ok(())
}

#[test]
fn record_length_errors_preserve_input_origin() -> Result<()> {
    let local_source = SingleSource::Local {
        input: PathBuf::from("reads.fastq"),
    };
    let local_admission = single::Admission::new(&local_source, AdmissionPolicy::Error);
    let local_record =
        RecordView::new(b"read1", b"ACGT", b"I").with_source(local_source.input_source());
    let mut local_observer = RunObserver::new(local_source.input_label());
    local_observer.record_seen(local_record.sequence().len());

    let Err(local_error) = local_admission.admit_record(local_record, &mut local_observer) else {
        panic!("local length mismatch should fail admission");
    };
    assert!(matches!(
        local_error,
        RunError::MalformedInput(error)
            if matches!(*error, MalformedInputError::RecordLength { .. })
    ));
    assert_eq!(local_observer.invalid_reads, 1);
    assert_eq!(
        local_observer
            .invalid_input_event_counts()
            .get("sequence_quality_length_mismatch"),
        Some(&1)
    );

    let ena_source = SingleSource::Ena {
        accession: Accession::new("SRR35939766")?,
    };
    let ena_admission = single::Admission::new(&ena_source, AdmissionPolicy::Error);
    let ena_record =
        RecordView::new(b"read1", b"ACGT", b"I").with_source(ena_source.input_source());
    let mut ena_observer = RunObserver::new(ena_source.input_label());
    ena_observer.record_seen(ena_record.sequence().len());

    let Err(ena_error) = ena_admission.admit_record(ena_record, &mut ena_observer) else {
        panic!("ENA length mismatch should fail admission");
    };
    assert!(matches!(
        ena_error,
        RunError::IndeterminateInput(IndeterminateInputError::Content {
            problem: EnaContentProblem::RecordLength { .. },
            ..
        })
    ));
    assert_eq!(ena_observer.invalid_reads, 1);
    Ok(())
}

#[test]
fn pair_identifier_errors_preserve_input_origin() -> Result<()> {
    let local_source = PairedSource::LocalInterleaved {
        input: PathBuf::from("reads.fastq"),
    };
    let local_admission = paired::Admission::new(&local_source, AdmissionPolicy::Error);
    let local_left =
        RecordView::new(b"read1/1", b"A", b"I").with_source(local_source.input_source());
    let local_right =
        RecordView::new(b"read2/2", b"T", b"I").with_source(local_source.input_source());
    let mut local_observer = RunObserver::new(local_source.input_label());
    local_observer.record_seen(1);
    local_observer.record_seen(1);

    let Err(local_error) = local_admission.admit_pair(local_left, local_right, &mut local_observer)
    else {
        panic!("local mate mismatch should fail admission");
    };
    assert!(matches!(
        local_error,
        RunError::MalformedInput(error)
            if matches!(*error, MalformedInputError::PairConstruction { .. })
    ));
    assert_eq!(local_observer.invalid_pairs, 1);

    let ena_source = PairedSource::Ena {
        accession: Accession::new("SRR35939766")?,
    };
    let ena_admission = paired::Admission::new(&ena_source, AdmissionPolicy::Error);
    let ena_left = RecordView::new(b"read1/1", b"A", b"I").with_source(ena_source.input_source());
    let ena_right = RecordView::new(b"read2/2", b"T", b"I").with_source(ena_source.input_source());
    let mut ena_observer = RunObserver::new(ena_source.input_label());
    ena_observer.record_seen(1);
    ena_observer.record_seen(1);

    let Err(ena_error) = ena_admission.admit_pair(ena_left, ena_right, &mut ena_observer) else {
        panic!("ENA mate mismatch should fail admission");
    };
    assert!(matches!(
        ena_error,
        RunError::IndeterminateInput(IndeterminateInputError::Content {
            problem: EnaContentProblem::PairConstruction { .. },
            ..
        })
    ));
    assert_eq!(ena_observer.invalid_pairs, 1);
    Ok(())
}

#[test]
fn parser_io_failure_is_not_an_invalid_input_event() -> Result<()> {
    let temp = tempdir()?;
    let report_path = temp.path().join("invalid-input.jsonl");
    let source = SingleSource::Local {
        input: PathBuf::from("reads.fastq"),
    };
    let mut observer = RunObserver::new(source.input_label());
    observer.set_invalid_input_report(InvalidInputReport::create(&report_path)?);

    let error = single_parser_failure::<()>(
        &source,
        AdmissionPolicy::Skip,
        &mut observer,
        ParseError::from(io::Error::other("synthetic read failure")),
    )
    .expect_err("I/O failure should remain fatal");

    assert!(
        matches!(error, RunError::Io(IoError::LocalFastqRead { .. })),
        "I/O parser failure should be classified as local read I/O"
    );
    assert_eq!(observer.invalid_reads, 0);
    assert!(observer.invalid_input_event_counts().is_empty());
    assert_eq!(std::fs::read_to_string(report_path)?, "");
    Ok(())
}

#[test]
fn parser_source_classification_failures_are_not_invalid_input_events() -> Result<()> {
    let temp = tempdir()?;
    let report_path = temp.path().join("invalid-input.jsonl");
    let source = SingleSource::Local {
        input: PathBuf::from("reads.fastq"),
    };
    let mut observer = RunObserver::new(source.input_label());
    observer.set_invalid_input_report(InvalidInputReport::create(&report_path)?);

    for parse_error in [
        ParseError::new_unknown_format(b'!'),
        ParseError::new_empty_file(),
    ] {
        let error =
            single_parser_failure::<()>(&source, AdmissionPolicy::Skip, &mut observer, parse_error)
                .expect_err("source classification failure should remain fatal");
        assert!(
            error
                .to_string()
                .contains("input source did not provide a readable FASTQ stream")
        );
    }

    assert_eq!(observer.invalid_reads, 0);
    assert!(observer.invalid_input_event_counts().is_empty());
    assert_eq!(std::fs::read_to_string(report_path)?, "");
    Ok(())
}

#[test]
fn malformed_pair_handling_is_atomic_for_each_invalid_mate() -> Result<()> {
    for (invalid_mate, left_quality, right_quality) in [
        ("left", b"I".as_slice(), b"KKKK".as_slice()),
        ("right", b"IIII".as_slice(), b"K".as_slice()),
    ] {
        for policy in [AdmissionPolicy::Error, AdmissionPolicy::Skip] {
            let source = PairedSource::LocalSplit {
                input1: PathBuf::from("reads_1.fastq"),
                input2: PathBuf::from("reads_2.fastq"),
            };
            let admission = paired::Admission::new(&source, policy);
            let left = RecordView::new(b"read1/1", b"AAAA", left_quality)
                .with_source(source.input_source());
            let right = RecordView::new(b"read1/2", b"TTTT", right_quality)
                .with_source(source.input_source());
            let mut observer = RunObserver::new(source.input_label());
            observer.pairs_seen = 1;
            observer.record_seen(left.sequence().len());
            observer.record_seen(right.sequence().len());

            let result = admission.admit_pair(left, right, &mut observer);
            match policy {
                AdmissionPolicy::Error => {
                    assert!(
                        result.is_err(),
                        "Error should halt on an invalid {invalid_mate} mate"
                    );
                }
                AdmissionPolicy::Skip => {
                    assert!(
                        result?.is_none(),
                        "Skip should discard the pair when its {invalid_mate} mate is invalid"
                    );
                }
            }

            assert_eq!(observer.pairs_seen, 1);
            assert_eq!(observer.invalid_pairs, 1);
            assert_eq!(observer.invalid_reads, 1);
            let expected_code = "sequence_quality_length_mismatch";
            assert_eq!(
                observer.invalid_input_event_counts().get(expected_code),
                Some(&1)
            );
            let [
                InvalidInputEvent::PairConstructionFailure {
                    error, continued, ..
                },
            ] = observer.invalid_input_samples()
            else {
                panic!("exactly one length-mismatch event should identify the invalid mate");
            };
            assert_eq!(error.code(), expected_code);
            assert_eq!(*continued, policy == AdmissionPolicy::Skip);
        }
    }
    Ok(())
}

#[test]
fn malformed_pair_classification_does_not_depend_on_policy() -> Result<()> {
    for policy in [AdmissionPolicy::Error, AdmissionPolicy::Skip] {
        let source = PairedSource::LocalSplit {
            input1: PathBuf::from("reads_1.fastq"),
            input2: PathBuf::from("reads_2.fastq"),
        };
        let admission = paired::Admission::new(&source, policy);
        let left = RecordView::new(b"read1/1", b"AAAA", b"I").with_source(source.input_source());
        let right = RecordView::new(b"read1/2", b"TTTT", b"K").with_source(source.input_source());
        let mut observer = RunObserver::new(source.input_label());
        observer.pairs_seen = 1;
        observer.record_seen(left.sequence().len());
        observer.record_seen(right.sequence().len());

        let result = admission.admit_pair(left, right, &mut observer);
        match policy {
            AdmissionPolicy::Error => {
                assert!(
                    result.is_err(),
                    "Error policy should halt on the malformed pair"
                );
            }
            AdmissionPolicy::Skip => {
                assert!(result?.is_none(), "Skip should discard the malformed pair");
            }
        }

        assert_eq!(observer.pairs_seen, 1);
        assert_eq!(observer.invalid_pairs, 1);
        assert_eq!(observer.invalid_reads, 2);
        assert_eq!(
            observer
                .invalid_input_event_counts()
                .get("sequence_quality_length_mismatch"),
            Some(&1)
        );
    }
    Ok(())
}
