use super::*;

#[derive(Clone, Default)]
struct UploadBytes(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl io::Write for UploadBytes {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0
            .lock()
            .expect("upload byte fixture mutex must not be poisoned")
            .extend_from_slice(bytes);

        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn uploaded_single_reuses_pipeline_and_keeps_partial_counts_on_error() -> Result<()> {
    let settings = ProcessingSettings {
        passthrough: true,
        ..ProcessingSettings::default()
    };
    let bytes = UploadBytes::default();
    let control = RunControl::cancellable();
    let mut output =
        OutputStream::http_response(bytes.clone(), OutputSettings::default(), control.clone())
            .single();
    let plan = build_plan(&settings, RunLayout::Single, None, None)?;
    let mut observer = RunObserver::new("upload".to_owned());
    let input = b"@first\nACGT\n+\nIIII\n@bad\nACGT\n+\nII\n";

    let error = Run::new(plan, &settings, &control, RunLayout::Single)
        .process_uploaded(Box::new(Cursor::new(input)), &mut observer, &mut output)
        .expect_err("late malformed record must fail");

    drop(output);

    assert!(matches!(error, RunError::MalformedInput(_)));
    assert_eq!(observer.reads_emitted, 1);
    assert!(observer.reads_seen >= 1);
    assert!(control.check().is_err());
    assert_eq!(
        bytes
            .0
            .lock()
            .expect("upload byte fixture mutex must not be poisoned")
            .as_slice(),
        b"@first\nACGT\n+\nIIII\n"
    );

    Ok(())
}

#[test]
fn uploaded_paired_reuses_pipeline_and_counts_output() -> Result<()> {
    let settings = ProcessingSettings {
        passthrough: true,
        ..ProcessingSettings::default()
    };
    let bytes = UploadBytes::default();
    let control = RunControl::cancellable();
    let mut output =
        OutputStream::http_response(bytes.clone(), OutputSettings::default(), control.clone())
            .interleaved();
    let plan = build_plan(&settings, RunLayout::Paired, None, None)?;
    let mut observer = RunObserver::new("upload".to_owned());
    let input = b"@pair/1\nACGT\n+\nIIII\n@pair/2\nTGCA\n+\nIIII\n";

    Run::new(plan, &settings, &control, RunLayout::Paired).process_uploaded(
        Box::new(Cursor::new(input)),
        &mut observer,
        &mut output,
    )?;
    output.finish()?;

    assert_eq!(observer.reads_seen, 2);
    assert_eq!(observer.reads_emitted, 2);
    assert_eq!(observer.pairs_emitted, 1);
    assert_eq!(
        bytes
            .0
            .lock()
            .expect("upload byte fixture mutex must not be poisoned")
            .as_slice(),
        &input[..]
    );

    Ok(())
}

#[test]
fn uploaded_run_cancels_on_unwind() -> Result<()> {
    let settings = ProcessingSettings {
        passthrough: true,
        ..ProcessingSettings::default()
    };
    let control = RunControl::cancellable();
    let plan = build_plan(&settings, RunLayout::Single, None, None)?;
    let mut observer = RunObserver::new("upload".to_owned());
    let mut output = |_: &ExecutionOutcome<'_>, _: &mut RunObserver| -> crate::error::Result<()> {
        panic!("output panic")
    };

    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        Run::new(plan, &settings, &control, RunLayout::Single).process_uploaded(
            Box::new(Cursor::new(b"@r\nACGT\n+\nIIII\n")),
            &mut observer,
            &mut output,
        )
    }));

    assert!(result.is_err());
    assert!(control.check().is_err());

    Ok(())
}
