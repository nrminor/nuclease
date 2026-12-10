//! Blocking upload worker. The monitor owns scratch cleanup and terminal status.

use std::{
    io::{self, Read, Write},
    mem::DropGuard,
    panic::{AssertUnwindSafe, catch_unwind},
    path::Path,
    time::Instant,
};

use tokio_util::io::SyncIoBridge;

use crate::{
    control::RunControl,
    error::{IoError, RunError},
    observer::RunObserver,
    output::OutputStream,
    pipeline,
    report::{IngressMode, RunContext, RunLayout, RunSummary},
    server::{
        ApiError, PreparedRun, RunRequest,
        bridge::WorkerBridge,
        config::ServerLimits,
        input::{self, InputFailure, InputFailureCapture},
        runtime::Work,
    },
    sort::SortConfig,
};

pub(super) struct WorkerOutcome {
    pub summary: Option<RunSummary>,
    pub error: Option<ApiError>,
}

// Retains diagnostics independently of processing state that may unwind.
struct UploadReport<'a> {
    observer: RunObserver,
    capture: InputFailureCapture,
    started: Instant,
    control: &'a RunControl,
}

impl<'a> UploadReport<'a> {
    fn new(control: &'a RunControl) -> Self {
        Self {
            observer: RunObserver::new("upload".to_owned()),
            capture: InputFailureCapture::default(),
            started: Instant::now(),
            control,
        }
    }

    fn process<W: Write + Send + 'static>(
        &mut self,
        run: pipeline::Run<'_>,
        reader: Box<dyn Read + Send>,
        writer: W,
        request: &RunRequest,
    ) -> WorkerOutcome {
        let guard = DropGuard::new(self.control, RunControl::cancel);
        let layout = request.input.layout();
        let result = catch_unwind(AssertUnwindSafe(|| {
            let output = OutputStream::http_response(writer, request.output, self.control.clone());

            match layout {
                RunLayout::Single => {
                    let mut output = output.single();

                    run.process_uploaded(reader, &mut self.observer, &mut output)?;

                    output.finish()
                }
                RunLayout::Paired => {
                    let mut output = output.interleaved();

                    run.process_uploaded(reader, &mut self.observer, &mut output)?;

                    output.finish()
                }
            }
        }));

        let summary = RunSummary::from_observer(
            RunContext {
                ingress_mode: IngressMode::Uploaded,
                layout,
                accession: None,
                input1: None,
                input2: None,
            },
            &self.observer,
            self.started.elapsed(),
        );

        let error = match result {
            Ok(result) => result.err().map(|error| run_error(error, &self.capture)),
            Err(_) => Some(ApiError::new("internal_error", "internal processing error")),
        };

        if error.is_none() {
            DropGuard::dismiss(guard);
        }

        WorkerOutcome {
            summary: Some(summary),
            error,
        }
    }
}

impl Work {
    pub(super) fn process(self, scratch: &Path, limits: &ServerLimits) -> WorkerOutcome {
        let Work {
            prepared,
            input,
            output,
            control,
        } = self;

        let guard = DropGuard::new(&control, RunControl::cancel);
        let mut report = UploadReport::new(&control);

        let input = WorkerBridge::new(input, control.clone(), limits.io_stall);
        let output = WorkerBridge::new(output, control.clone(), limits.io_stall);

        if let Err(error) = control.check() {
            return WorkerOutcome {
                summary: None,
                error: Some(run_error(error, &report.capture)),
            };
        }

        let reader = match input::prepare(
            SyncIoBridge::new(input),
            limits.max_decoded_bytes,
            limits.max_line_bytes,
            &report.capture,
        ) {
            Ok(reader) => reader,
            Err(error) => {
                let error = report
                    .capture
                    .take()
                    .map_or_else(|| ApiError::new("input_io", error), input_error);

                return WorkerOutcome {
                    summary: None,
                    error: Some(error),
                };
            }
        };

        let run = match prepared.run_for(scratch, limits, &control) {
            Ok(run) => run,
            Err(error) => {
                return WorkerOutcome {
                    summary: None,
                    error: Some(run_error(error, &report.capture)),
                };
            }
        };

        let writer = SyncIoBridge::new(output);
        let outcome = report.process(run, reader, writer, &prepared.request);

        if outcome.error.is_none() {
            DropGuard::dismiss(guard);
        }

        outcome
    }
}

impl PreparedRun {
    fn run_for<'a>(
        &'a self,
        scratch: &Path,
        limits: &ServerLimits,
        control: &'a RunControl,
    ) -> Result<pipeline::Run<'a>, RunError> {
        let request = &self.request;
        let layout = request.input.layout();

        let sorting = (request.processing.sort || request.processing.dedup).then(|| SortConfig {
            paired: layout == RunLayout::Paired,
            memory_budget: limits.sort_memory_bytes,
            temp_dir: Some(scratch.to_path_buf()),
            dedup: request.processing.dedup,
        });

        let plan = pipeline::build_plan(
            &request.processing,
            layout,
            self.selection.as_ref(),
            sorting.as_ref(),
        )?;

        Ok(pipeline::Run::new(
            plan,
            &request.processing,
            control,
            layout,
        ))
    }
}

fn input_error(failure: InputFailure) -> ApiError {
    match failure {
        InputFailure::Empty => ApiError::new("empty_input", "input is empty"),
        InputFailure::UnsupportedFormat => ApiError::new("unsupported_input", "input is not FASTQ"),
        InputFailure::DecodedLimit => {
            ApiError::new("input_limit", "decoded input exceeds the byte limit")
        }
        InputFailure::LineLimit => ApiError::new("line_limit", "input line exceeds the byte limit"),
        InputFailure::Gzip(error) => ApiError::new("invalid_gzip", error),
        InputFailure::Transport(error) => {
            let code = match error.kind() {
                io::ErrorKind::TimedOut => "io_stall",
                io::ErrorKind::ConnectionAborted => "cancelled",
                _ => "input_io",
            };

            ApiError::new(code, error)
        }
    }
}

fn run_error(error: RunError, capture: &InputFailureCapture) -> ApiError {
    match error {
        RunError::Cancelled => ApiError::new("cancelled", "processing cancelled"),
        RunError::MalformedInput(error) => ApiError::new("malformed_input", error),
        RunError::Usage(error) => ApiError::new("invalid_settings", error),
        RunError::Io(IoError::UploadedFastqRead { .. }) => capture.take().map_or_else(
            || ApiError::new("processing_io", "failed to read uploaded FASTQ"),
            input_error,
        ),
        RunError::Io(
            IoError::CreateOutput { source, .. }
            | IoError::BrokenPipe { source, .. }
            | IoError::WriteOutput { source, .. }
            | IoError::FinalizeOutput { source, .. },
        ) => {
            let code = match source.kind() {
                io::ErrorKind::TimedOut => "io_stall",
                io::ErrorKind::ConnectionAborted => "cancelled",
                _ => "output_io",
            };

            ApiError::new(code, source)
        }
        RunError::Io(_) => ApiError::new("processing_io", "processing I/O failed"),
        RunError::Internal(_) => ApiError::new("internal_error", "internal processing error"),
        RunError::UnavailableInput(_) | RunError::IndeterminateInput(_) => {
            ApiError::new("processing_io", "input processing failed")
        }
    }
}

#[cfg(test)]
mod tests {
    use std::{
        fs,
        io::{self, Cursor, Read, Write},
        sync::{
            Arc,
            atomic::{AtomicBool, AtomicUsize, Ordering},
        },
    };

    use flate2::{Compression, write::GzEncoder};
    use tokio::io::{AsyncReadExt, AsyncWriteExt, duplex};

    use crate::{
        control::RunControl,
        pipeline,
        server::{
            PreparedRun, RunRequest,
            config::ServerLimits,
            input,
            runtime::Work,
            worker::{UploadReport, WorkerOutcome},
        },
        sort::SortConfig,
    };

    const FASTQ: &[u8] = b"@a\nAC\n+\n!!\n";

    struct PanicAtEof(Cursor<Vec<u8>>);

    impl Read for PanicAtEof {
        fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
            let n = Read::read(&mut self.0, bytes)?;

            assert!(n != 0, "private injected reader panic");

            Ok(n)
        }
    }

    struct FailAfterPrefix {
        prefix: Cursor<Vec<u8>>,
        cancel: Option<RunControl>,
    }

    impl Read for FailAfterPrefix {
        fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
            if bytes.is_empty() {
                return Ok(0);
            }

            let count = Read::read(&mut self.prefix, bytes)?;

            if count != 0 {
                return Ok(count);
            }

            if let Some(control) = &self.cancel {
                control.cancel();

                return Err(io::ErrorKind::ConnectionAborted.into());
            }

            Err(io::Error::other("private injected late input failure"))
        }
    }

    #[test]
    fn paired_sort_is_not_drained_after_late_input_failure_or_cancellation() {
        let pair = b"@a/1\nAC\n+\n!!\n@a/2\nGT\n+\n!!\n";

        for cancel in [false, true] {
            let control = RunControl::cancellable();
            let evidence = Arc::new(OutputEvidence::default());
            let sorting = SortConfig {
                paired: true,
                memory_budget: 16 * 1024 * 1024,
                temp_dir: None,
                dedup: false,
            };

            let reader = FailAfterPrefix {
                prefix: Cursor::new(pair.repeat(10_000)),
                cancel: cancel.then(|| control.clone()),
            };

            let outcome = injected(
                r#"{"input":"interleaved-paired","processing":{"passthrough":true,"sort":true}}"#,
                reader,
                observed_writer(&control, &evidence, false, None),
                Some(&sorting),
                &control,
            );

            assert_eq!(
                outcome
                    .error
                    .expect("late input failure becomes API error")
                    .code,
                if cancel { "cancelled" } else { "input_io" },
            );

            let summary = outcome.summary.expect("retain paired partial summary");

            let pairs_seen = summary
                .pairs_seen
                .expect("paired summary has pair counters");

            assert!(pairs_seen > 0);

            // A terminal parser failure may count an attempted pair before its mate.
            assert!(summary.reads_seen >= pairs_seen.saturating_sub(1) * 2);
            assert_eq!(summary.bases_seen, summary.reads_seen * 2);
            assert_eq!(summary.pairs_emitted, Some(0));
            assert_eq!(summary.reads_emitted, 0);

            assert!(control.check().is_err());
            assert!(evidence.dropped_cancelled.load(Ordering::Relaxed));
            assert_eq!(evidence.flushes.load(Ordering::Relaxed), 0);
        }
    }

    #[derive(Default)]
    struct OutputEvidence {
        dropped_cancelled: AtomicBool,
        writes_cancelled: AtomicUsize,
        flushes: AtomicUsize,
    }

    struct ObservedWriter {
        control: RunControl,
        evidence: Arc<OutputEvidence>,
        panic_flush: bool,
        failure: Option<io::ErrorKind>,
    }

    impl Write for ObservedWriter {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            if self.control.check().is_err() {
                self.evidence
                    .writes_cancelled
                    .fetch_add(1, Ordering::Relaxed);
                return Err(io::ErrorKind::ConnectionAborted.into());
            }

            match self.failure {
                Some(kind) => Err(kind.into()),
                None => Ok(bytes.len()),
            }
        }

        fn flush(&mut self) -> io::Result<()> {
            self.evidence.flushes.fetch_add(1, Ordering::Relaxed);

            assert!(!self.panic_flush, "private injected finalization panic");

            Ok(())
        }
    }

    impl Drop for ObservedWriter {
        fn drop(&mut self) {
            self.evidence
                .dropped_cancelled
                .store(self.control.check().is_err(), Ordering::Relaxed);
        }
    }

    fn observed_writer(
        control: &RunControl,
        evidence: &Arc<OutputEvidence>,
        panic_flush: bool,
        failure: Option<io::ErrorKind>,
    ) -> Box<dyn Write + Send> {
        Box::new(ObservedWriter {
            control: control.clone(),
            evidence: Arc::clone(evidence),
            panic_flush,
            failure,
        })
    }

    fn injected(
        json: &str,
        reader: impl Read + Send + 'static,
        writer: Box<dyn Write + Send>,
        sorting: Option<&SortConfig>,
        control: &RunControl,
    ) -> WorkerOutcome {
        let request: RunRequest =
            serde_json::from_str(json).expect("parse injected worker request");
        let mut report = UploadReport::new(control);
        let reader = input::prepare(reader, 16 * 1024 * 1024, 1024, &report.capture)
            .expect("prepare injected FASTQ reader");
        let plan = pipeline::build_plan(&request.processing, request.input.layout(), None, sorting)
            .expect("prepare injected execution plan");

        let run = pipeline::Run::new(plan, &request.processing, control, request.input.layout());

        report.process(run, reader, writer, &request)
    }

    #[test]
    fn reader_panic_retains_observations_without_draining_or_finalizing() {
        for layout in ["single", "interleaved-paired"] {
            for sort in [false, true] {
                let control = RunControl::cancellable();
                let evidence = Arc::new(OutputEvidence::default());
                let sorting = SortConfig {
                    paired: layout == "interleaved-paired",
                    memory_budget: 16 * 1024 * 1024,
                    temp_dir: None,
                    dedup: false,
                };
                let json = format!(
                    r#"{{"input":"{layout}","processing":{{"passthrough":true,"sort":{sort}}}}}"#
                );

                let outcome = injected(
                    &json,
                    PanicAtEof(Cursor::new(
                        b"@a/1\nAC\n+\n!!\n@a/2\nGT\n+\n!!\n".repeat(50_000),
                    )),
                    observed_writer(&control, &evidence, false, None),
                    sort.then_some(&sorting),
                    &control,
                );

                let error = outcome.error.expect("reader panic becomes API error");

                assert_eq!(error.code, "internal_error");
                assert_eq!(error.message, "internal processing error");

                let summary = outcome
                    .summary
                    .expect("reader panic retains partial summary");

                assert!(summary.reads_seen > 0);
                assert_eq!(summary.bases_seen, summary.reads_seen * 2);
                let plan = summary.plan.as_ref().expect("registered plan");
                assert!(!plan.drained());
                if sort {
                    assert_eq!(plan.stages().len(), 1);
                    assert!(plan.stages()[0].entered().units() > 0);
                    assert_eq!(plan.stages()[0].emitted().units(), 0);
                }

                if layout == "interleaved-paired" {
                    let pairs_seen = summary
                        .pairs_seen
                        .expect("paired summary has pair counters");

                    assert!(pairs_seen > 0);
                    assert!(summary.reads_seen >= pairs_seen * 2);

                    if sort {
                        assert_eq!(summary.pairs_emitted, Some(0));
                    } else {
                        assert!(summary.pairs_emitted.expect("paired emission count") > 0);
                    }
                }

                if sort {
                    assert_eq!(summary.reads_emitted, 0, "failed sort must not be drained");
                } else {
                    assert!(summary.reads_emitted > 0);
                    assert!(
                        evidence.writes_cancelled.load(Ordering::Relaxed) > 0,
                        "buffer destruction must see cancellation"
                    );
                }

                assert!(control.check().is_err());
                assert!(evidence.dropped_cancelled.load(Ordering::Relaxed));
                assert_eq!(evidence.flushes.load(Ordering::Relaxed), 0);
            }
        }
    }

    #[test]
    fn finalization_panic_retains_complete_observations_and_cancels_before_drop() {
        for layout in ["single", "interleaved-paired"] {
            for encoding in ["plain", "gzip"] {
                let control = RunControl::cancellable();
                let evidence = Arc::new(OutputEvidence::default());
                let json = format!(
                    r#"{{"input":"{layout}","processing":{{"passthrough":true}},"output":{{"encoding":"{encoding}"}}}}"#
                );

                let outcome = injected(
                    &json,
                    Cursor::new(b"@a/1\nAC\n+\n!!\n@a/2\nGT\n+\n!!\n".to_vec()),
                    observed_writer(&control, &evidence, true, None),
                    None,
                    &control,
                );

                assert_eq!(
                    outcome
                        .error
                        .expect("finalization panic becomes API error")
                        .code,
                    "internal_error"
                );
                let summary = outcome.summary.expect("finalization panic retains summary");

                assert_eq!(summary.reads_seen, 2);
                assert_eq!(summary.reads_emitted, 2);
                assert_eq!(summary.bases_seen, 4);
                assert!(summary.plan.as_ref().expect("registered plan").drained());
                assert!(control.check().is_err());
                assert!(evidence.dropped_cancelled.load(Ordering::Relaxed));
                assert_eq!(evidence.flushes.load(Ordering::Relaxed), 1);
            }
        }
    }

    #[test]
    fn injected_output_failures_keep_original_mapping_and_partial_summary() {
        for (kind, code) in [
            (io::ErrorKind::BrokenPipe, "output_io"),
            (io::ErrorKind::StorageFull, "output_io"),
            (io::ErrorKind::TimedOut, "io_stall"),
            (io::ErrorKind::ConnectionAborted, "cancelled"),
        ] {
            for records in [2, 100_000] {
                let control = RunControl::cancellable();
                let evidence = Arc::new(OutputEvidence::default());

                let outcome = injected(
                    r#"{"input":"single","processing":{"passthrough":true}}"#,
                    Cursor::new(FASTQ.repeat(records)),
                    observed_writer(&control, &evidence, false, Some(kind)),
                    None,
                    &control,
                );

                assert_eq!(
                    outcome
                        .error
                        .expect("output failure becomes API error")
                        .code,
                    code
                );
                let summary = outcome
                    .summary
                    .expect("output failure retains partial summary");

                assert!(summary.reads_seen > 0);
                assert_eq!(summary.bases_seen, summary.reads_seen * 2);
                assert!(control.check().is_err());
                assert!(evidence.dropped_cancelled.load(Ordering::Relaxed));
            }
        }
    }

    #[test]
    fn spill_failure_preserves_processing_error_and_partial_summary() {
        let scratch = tempfile::tempdir().expect("create spill failure scratch directory");
        let not_directory = scratch.path().join("regular-file");
        fs::write(&not_directory, b"not a directory").expect("create invalid spill destination");
        let sorting = SortConfig {
            paired: false,
            memory_budget: 1,
            temp_dir: Some(not_directory),
            dedup: false,
        };
        let control = RunControl::cancellable();
        let evidence = Arc::new(OutputEvidence::default());

        let outcome = injected(
            r#"{"input":"single","processing":{"passthrough":true,"sort":true}}"#,
            Cursor::new(FASTQ.repeat(10_000)),
            observed_writer(&control, &evidence, false, None),
            Some(&sorting),
            &control,
        );

        assert_eq!(
            outcome.error.expect("spill failure becomes API error").code,
            "processing_io"
        );
        let summary = outcome
            .summary
            .expect("spill failure after ingress retains summary");

        assert!(summary.reads_seen > 0);
        assert_eq!(summary.reads_emitted, 0);
        assert!(control.check().is_err());
        assert!(evidence.dropped_cancelled.load(Ordering::Relaxed));
        assert_eq!(evidence.flushes.load(Ordering::Relaxed), 0);
    }

    async fn run(json: &str, bytes: Vec<u8>, limits: ServerLimits) -> (WorkerOutcome, Vec<u8>) {
        let request: RunRequest = serde_json::from_str(json).expect("parse test request");
        let prepared = PreparedRun {
            request,
            selection: None,
        };
        let control = RunControl::cancellable();
        let (input, mut upload) = duplex(32);
        let (output, mut download) = duplex(32);
        let scratch = tempfile::tempdir().expect("create worker scratch directory");

        let worker = tokio::task::spawn_blocking(move || {
            Work {
                prepared: Box::new(prepared),
                input,
                output,
                control,
            }
            .process(scratch.path(), &limits)
        });
        let feeder = tokio::spawn(async move {
            let _ = upload.write_all(&bytes).await;
            let _ = upload.shutdown().await;
        });
        let mut body = Vec::new();
        let _ = download.read_to_end(&mut body).await;
        feeder.await.expect("upload feeder task completes");

        (worker.await.expect("worker task completes"), body)
    }

    #[tokio::test]
    async fn plain_gzip_and_paired_uploads_finish_with_summary() {
        let single = b"@a\nAC\n+\n!!\n";
        let paired = b"@a/1\nAC\n+\n!!\n@a/2\nGT\n+\n!!\n";
        let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
        gzip.write_all(single).expect("compress single FASTQ");

        for (layout, data, reads) in [
            ("single", single.to_vec(), 1),
            ("single", gzip.finish().expect("finish gzip stream"), 1),
            ("interleaved-paired", paired.to_vec(), 2),
        ] {
            let json = format!(r#"{{"input":"{layout}","processing":{{"passthrough":true}}}}"#);

            let (outcome, body) = run(&json, data, ServerLimits::default()).await;

            assert!(outcome.error.is_none());
            assert_eq!(
                outcome.summary.expect("worker produces summary").reads_seen,
                reads
            );

            assert!(
                !body.is_empty(),
                "the valid upload prefix should produce output before the late input failure"
            );
        }
    }

    #[tokio::test]
    async fn bad_input_and_limits_report_worker_failure() {
        let limits = ServerLimits {
            max_decoded_bytes: 1,
            ..ServerLimits::default()
        };

        let (outcome, _) = run(r#"{"input":"single"}"#, b"@a\nAC\n+\n!!\n".to_vec(), limits).await;

        assert_eq!(
            outcome.error.expect("worker reports input error").code,
            "input_limit"
        );

        let (outcome, _) = run(r#"{"input":"single"}"#, Vec::new(), ServerLimits::default()).await;

        assert!(outcome.summary.is_none());
        assert_eq!(
            outcome.error.expect("worker reports input error").code,
            "empty_input"
        );

        let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
        gzip.write_all(b"@a\nAC\n+\n!!\n").expect("compress FASTQ");
        let mut bytes = gzip.finish().expect("finish gzip stream");
        let last = bytes.len() - 1;
        bytes[last] ^= 1;

        let (outcome, _) = run(r#"{"input":"single"}"#, bytes, ServerLimits::default()).await;

        assert_eq!(
            outcome.error.expect("worker reports input error").code,
            "invalid_gzip"
        );
    }

    #[tokio::test]
    async fn late_malformed_input_keeps_summary() {
        let mut bytes = Vec::new();
        for _ in 0..1000 {
            bytes.extend_from_slice(b"@a\nAC\n+\n!!\n");
        }

        bytes.extend_from_slice(b"@bad\nAC\n+\n!\n");

        let (outcome, _) = run(
            r#"{"input":"single","processing":{"passthrough":true}}"#,
            bytes,
            ServerLimits::default(),
        )
        .await;

        assert_eq!(
            outcome.error.expect("worker reports input error").code,
            "malformed_input"
        );

        assert!(outcome.summary.expect("worker produces summary").reads_seen > 0);
    }

    #[tokio::test]
    async fn late_corrupt_and_truncated_gzip_keep_partial_observations() {
        let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
        gzip.write_all(&FASTQ.repeat(100_000))
            .expect("compress many complete FASTQ records");
        let bytes = gzip.finish().expect("finish large gzip stream");
        let mut corrupt = bytes.clone();
        let last = corrupt.len() - 1;
        corrupt[last] ^= 1;
        let mut truncated = bytes;
        truncated.truncate(truncated.len() - 4);

        for bytes in [corrupt, truncated] {
            let (outcome, _) = run(
                r#"{"input":"single","processing":{"passthrough":true}}"#,
                bytes,
                ServerLimits::default(),
            )
            .await;

            assert_eq!(
                outcome
                    .error
                    .expect("late gzip failure becomes API error")
                    .code,
                "invalid_gzip"
            );
            let summary = outcome
                .summary
                .expect("late gzip failure retains partial summary");

            assert!(summary.reads_seen > 0);
            assert!(summary.reads_emitted > 0);
            assert!(summary.bases_seen > 0);
        }
    }

    #[tokio::test]
    async fn paired_sort_finishes_at_eof_with_sorted_pairs_and_complete_counts() {
        let (outcome, body) = run(
            r#"{"input":"interleaved-paired","processing":{"passthrough":true,"sort":true}}"#,
            b"@z/1\nTT\n+\nII\n@z/2\nGG\n+\nKK\n@a/1\nAA\n+\nJJ\n@a/2\nCC\n+\nLL\n".to_vec(),
            ServerLimits::default(),
        )
        .await;

        assert!(outcome.error.is_none(), "{:?}", outcome.error);
        assert_eq!(
            body,
            b"@a/1\nAA\n+\nJJ\n@a/2\nCC\n+\nLL\n@z/1\nTT\n+\nII\n@z/2\nGG\n+\nKK\n"
        );

        let summary = outcome
            .summary
            .expect("EOF retains complete paired summary");

        assert_eq!(summary.reads_seen, 4);
        assert_eq!(summary.bases_seen, 8);
        assert_eq!(summary.pairs_seen, Some(2));
        assert_eq!(summary.reads_emitted, 4);
        assert_eq!(summary.pairs_emitted, Some(2));
    }

    #[tokio::test]
    async fn sorting_uses_worker_scratch() {
        let limits = ServerLimits {
            sort_memory_bytes: 1024 * 1024,
            ..ServerLimits::default()
        };

        let (outcome, body) = run(
            r#"{"input":"single","processing":{"passthrough":true,"sort":true}}"#,
            b"@a\nTT\n+\n!!\n@b\nAA\n+\n!!\n".to_vec(),
            limits,
        )
        .await;

        assert!(outcome.error.is_none());
        assert_eq!(
            outcome.summary.expect("worker produces summary").reads_seen,
            2
        );

        assert!(body.starts_with(b"@b\n"));
    }
}
