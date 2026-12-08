//! Admission and stream-claim state. Callers serialize access and dispose returned values outside the lock.

use std::{
    collections::BTreeMap,
    time::{Duration, Instant},
};

use axum::body::Bytes;
use tokio::{
    io::{DuplexStream, duplex},
    sync::watch,
};

use super::{
    OutputSettings, PreparedRun,
    config::ServerLimits,
    status::{ApiError, Phase, ProcessingReport, RunStatus},
    worker::WorkerOutcome,
};
use crate::control::RunControl;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Rejection {
    Unknown,

    Conflict,

    Busy,

    Invalid,
}

#[derive(Clone)]
pub(super) struct Completion {
    pub phase: Phase,
    pub error: Option<ApiError>,
    pub cleanup_error: Option<ApiError>,
}

pub(super) type Notification = (watch::Sender<Option<Completion>>, Completion);

pub(super) struct RunWatch {
    pub control: RunControl,
    pub completion: watch::Receiver<Option<Completion>>,
    pub deadline: Instant,
    pub output: OutputSettings,
}

pub(super) enum UploadOutcome {
    Pending,

    Eof,

    Failed(ApiError),
}

pub(super) struct Work {
    pub prepared: Box<PreparedRun>,
    pub input: DuplexStream,
    pub output: DuplexStream,
    pub control: RunControl,
}

pub(super) struct WaitingResources {
    prepared: Box<PreparedRun>,
    input_worker: DuplexStream,
    output_worker: DuplexStream,
    input: Option<DuplexStream>,
    output: Option<DuplexStream>,
}

enum Lifecycle {
    // None marks cancellation in progress; the slot remains occupied until disposal.
    Waiting(Option<WaitingResources>),

    Running,

    Terminal { at: Instant, cleanup_failed: bool },
}

pub(super) struct RunRecord {
    control: RunControl,
    upload: UploadOutcome,
    completion: watch::Sender<Option<Completion>>,
    status: Bytes,
    deadline: Instant,
    output: OutputSettings,
    lifecycle: Lifecycle,
}

#[derive(Default)]
pub(super) struct Registry {
    records: BTreeMap<String, RunRecord>,
    occupied: Option<String>,
    shutting_down: bool,
}

impl RunRecord {
    fn expired(&self, now: Instant, retention: Duration) -> bool {
        match self.lifecycle {
            Lifecycle::Terminal { at, .. } => now
                .checked_duration_since(at)
                .is_some_and(|elapsed| elapsed >= retention),
            Lifecycle::Waiting(_) | Lifecycle::Running => false,
        }
    }

    fn watch(&self) -> RunWatch {
        RunWatch {
            control: self.control.clone(),
            completion: self.completion.subscribe(),
            deadline: self.deadline,
            output: self.output,
        }
    }
}

fn status(id: &str, phase: Phase, error: Option<ApiError>) -> Result<Bytes, Rejection> {
    RunStatus {
        id: id.to_owned(),
        state: phase,
        report: None,
        error,
        cleanup_error: None,
    }
    .encode()
    .map_err(|_| Rejection::Invalid)
}

impl Registry {
    // On rejection the caller retains the prepared run and can dispose it after unlocking.
    pub fn create(
        &mut self,
        id: String,
        prepared: Box<PreparedRun>,
        now: Instant,
        limits: &ServerLimits,
    ) -> Result<RunWatch, (Rejection, Box<PreparedRun>)> {
        if self.shutting_down
            || self.occupied.is_some()
            || self.records.len() >= limits.max_run_records
        {
            return Err((Rejection::Busy, prepared));
        }

        if id.is_empty()
            || id.len() > 128
            || !id
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_'))
            || self.records.contains_key(&id)
        {
            return Err((Rejection::Invalid, prepared));
        }

        let Some(deadline) = now.checked_add(limits.waiting) else {
            return Err((Rejection::Invalid, prepared));
        };

        let Ok(cached) = status(&id, Phase::Waiting, None) else {
            return Err((Rejection::Invalid, prepared));
        };

        if limits.input_buffer_bytes == 0 || limits.output_buffer_bytes == 0 {
            return Err((Rejection::Invalid, prepared));
        }

        let (input_worker, input) = duplex(limits.input_buffer_bytes);
        let (output_worker, output) = duplex(limits.output_buffer_bytes);
        let (completion, receiver) = watch::channel(None);
        let control = RunControl::cancellable();
        let output_settings = prepared.request.output;

        self.records.insert(
            id.clone(),
            RunRecord {
                control: control.clone(),
                upload: UploadOutcome::Pending,
                completion,
                status: cached,
                deadline,
                output: output_settings,
                lifecycle: Lifecycle::Waiting(Some(WaitingResources {
                    prepared,
                    input_worker,
                    output_worker,
                    input: Some(input),
                    output: Some(output),
                })),
            },
        );
        self.occupied = Some(id);

        Ok(RunWatch {
            control,
            completion: receiver,
            deadline,
            output: output_settings,
        })
    }

    pub fn status(&self, id: &str, now: Instant, retention: Duration) -> Result<Bytes, Rejection> {
        self.visible_record(id, now, retention)
            .map(|record| record.status.clone())
    }

    fn visible_record(
        &self,
        id: &str,
        now: Instant,
        retention: Duration,
    ) -> Result<&RunRecord, Rejection> {
        let record = self.records.get(id).ok_or(Rejection::Unknown)?;

        if record.expired(now, retention) {
            return Err(Rejection::Unknown);
        }

        Ok(record)
    }

    pub fn watch(
        &self,
        id: &str,
        now: Instant,
        retention: Duration,
    ) -> Result<RunWatch, Rejection> {
        self.visible_record(id, now, retention)
            .map(RunRecord::watch)
    }

    /// Extract expired records for disposal after releasing the registry lock.
    pub fn prune(&mut self, now: Instant, retention: Duration) -> Vec<RunRecord> {
        let expired: Vec<_> = self
            .records
            .iter()
            .filter(|(id, record)| {
                self.occupied.as_deref() != Some(id.as_str()) && record.expired(now, retention)
            })
            .map(|(id, _)| id.clone())
            .collect();

        expired
            .into_iter()
            .filter_map(|id| self.records.remove(&id))
            .collect()
    }

    /// Mark shutdown and return the occupied run, including a retained cleanup failure.
    /// Cancellation and waiting for the completion notification belong outside the lock.
    pub fn shutdown(&mut self) -> Option<(String, RunWatch)> {
        self.shutting_down = true;
        let id = self.occupied.as_ref()?;
        self.records
            .get(id)
            .map(|record| (id.clone(), record.watch()))
    }

    pub fn claim_input(
        &mut self,
        id: &str,
        now: Instant,
    ) -> Result<(DuplexStream, Option<Work>), Rejection> {
        self.claim(id, now, true)
    }

    pub fn claim_output(
        &mut self,
        id: &str,
        now: Instant,
    ) -> Result<(DuplexStream, Option<Work>), Rejection> {
        self.claim(id, now, false)
    }

    fn claim(
        &mut self,
        id: &str,
        now: Instant,
        input: bool,
    ) -> Result<(DuplexStream, Option<Work>), Rejection> {
        if self.shutting_down {
            return Err(Rejection::Busy);
        }

        let record = self.records.get_mut(id).ok_or(Rejection::Unknown)?;

        if record.control.check().is_err() || now >= record.deadline {
            return Err(Rejection::Conflict);
        }

        let Lifecycle::Waiting(Some(waiting)) = &mut record.lifecycle else {
            return Err(Rejection::Conflict);
        };

        let available = if input {
            &waiting.input
        } else {
            &waiting.output
        };

        if available.is_none() {
            return Err(Rejection::Conflict);
        }

        let second = if input {
            waiting.output.is_none()
        } else {
            waiting.input.is_none()
        };

        // Encode before taking any endpoints, so errors leave state untouched.
        let running = if second {
            Some(status(id, Phase::Running, None)?)
        } else {
            None
        };

        let endpoint = if input {
            waiting.input.take()
        } else {
            waiting.output.take()
        }
        .ok_or(Rejection::Conflict)?;

        if let Some(cached) = running {
            let Lifecycle::Waiting(Some(waiting)) =
                std::mem::replace(&mut record.lifecycle, Lifecycle::Running)
            else {
                unreachable!("waiting state checked above")
            };

            record.status = cached;
            return Ok((
                endpoint,
                Some(Work {
                    prepared: waiting.prepared,
                    input: waiting.input_worker,
                    output: waiting.output_worker,
                    control: record.control.clone(),
                }),
            ));
        }

        Ok((endpoint, None))
    }

    pub fn record_upload(&mut self, id: &str, outcome: UploadOutcome) -> Result<(), Rejection> {
        let record = self.records.get_mut(id).ok_or(Rejection::Unknown)?;

        if matches!(record.lifecycle, Lifecycle::Terminal { .. })
            || !matches!(record.upload, UploadOutcome::Pending)
            || matches!(outcome, UploadOutcome::Pending)
        {
            return Err(Rejection::Conflict);
        }

        record.upload = outcome;
        Ok(())
    }

    // Cancel is marked while serialized; the returned resources must be dropped before finish.
    pub fn begin_cancel(&mut self, id: &str) -> Result<WaitingResources, Rejection> {
        let record = self.records.get_mut(id).ok_or(Rejection::Unknown)?;
        let Lifecycle::Waiting(resources) = &mut record.lifecycle else {
            return Err(Rejection::Conflict);
        };

        if resources.is_none() {
            return Err(Rejection::Conflict);
        }

        record.control.cancel();
        resources.take().ok_or(Rejection::Conflict)
    }

    pub fn expire(&mut self, id: &str, now: Instant) -> Result<WaitingResources, Rejection> {
        let record = self.records.get(id).ok_or(Rejection::Unknown)?;

        if now < record.deadline || !matches!(record.lifecycle, Lifecycle::Waiting(Some(_))) {
            return Err(Rejection::Conflict);
        }

        self.begin_cancel(id)
    }

    pub fn finish_waiting_cancel(
        &mut self,
        id: &str,
        now: Instant,
    ) -> Result<Notification, Rejection> {
        if self.occupied.as_deref() != Some(id) {
            return Err(if self.records.contains_key(id) {
                Rejection::Conflict
            } else {
                Rejection::Unknown
            });
        }

        let record = self.records.get_mut(id).ok_or(Rejection::Unknown)?;

        if !matches!(record.lifecycle, Lifecycle::Waiting(None)) {
            return Err(Rejection::Conflict);
        }

        let (phase, error) = match &record.upload {
            UploadOutcome::Failed(error) => (Phase::Failed, Some(error.clone())),
            UploadOutcome::Pending | UploadOutcome::Eof => (
                Phase::Cancelled,
                Some(ApiError::new(
                    "cancelled",
                    "run cancelled before processing",
                )),
            ),
        };

        let cached = status(id, phase, error.clone())?;
        let completion = Completion {
            phase,
            error,
            cleanup_error: None,
        };

        record.status = cached;
        record.lifecycle = Lifecycle::Terminal {
            at: now,
            cleanup_failed: false,
        };

        Ok((record.completion.clone(), completion))
    }

    /// Call after sending the terminal notification, without awaiting in between.
    pub fn acknowledge_publication(&mut self, id: &str) -> Result<(), Rejection> {
        if self.occupied.as_deref() != Some(id) {
            return Err(Rejection::Conflict);
        }

        let Some(record) = self.records.get(id) else {
            return Err(Rejection::Conflict);
        };

        let Lifecycle::Terminal { cleanup_failed, .. } = record.lifecycle else {
            return Err(Rejection::Conflict);
        };

        if !cleanup_failed {
            self.occupied = None;
        }

        Ok(())
    }

    /// The caller must join the worker and attempt scratch cleanup before calling.
    /// Returned notifications must be sent after releasing the registry lock.
    pub fn complete(
        &mut self,
        id: &str,
        now: Instant,
        worker: WorkerOutcome,
        cleanup_error: Option<ApiError>,
    ) -> Result<Notification, Rejection> {
        if self.occupied.as_deref() != Some(id) {
            return Err(if self.records.contains_key(id) {
                Rejection::Conflict
            } else {
                Rejection::Unknown
            });
        }

        let record = self.records.get_mut(id).ok_or(Rejection::Unknown)?;

        if !matches!(record.lifecycle, Lifecycle::Running) {
            return Err(Rejection::Conflict);
        }

        // A scientific worker failure wins over an independent upload failure; this
        // is a deterministic priority, not a claim about their temporal ordering.
        // input_io can be a secondary effect of a failed upload body.
        let upload_error = match &record.upload {
            UploadOutcome::Failed(error) => Some(error.clone()),
            UploadOutcome::Pending | UploadOutcome::Eof => None,
        };

        let cancelled = record.control.check().is_err();
        let primary = match (worker.error, upload_error) {
            (Some(error), Some(upload)) if matches!(error.code, "cancelled" | "input_io") => {
                Some(upload)
            }
            (Some(error), _) => Some(error),
            (None, Some(upload)) => Some(upload),
            (None, None) if cancelled => Some(ApiError::new("cancelled", "processing cancelled")),
            (None, None) if !matches!(record.upload, UploadOutcome::Eof) => Some(ApiError::new(
                "input_incomplete",
                "upload did not reach EOF",
            )),
            (None, None) => None,
        };

        let phase = if cleanup_error.is_some() {
            Phase::Failed
        } else if let Some(error) = &primary {
            if error.code == "cancelled" {
                Phase::Cancelled
            } else {
                Phase::Failed
            }
        } else {
            Phase::Completed
        };

        let mut snapshot = RunStatus {
            id: id.to_owned(),
            state: phase,
            report: worker.summary.map(|summary| ProcessingReport {
                complete: phase == Phase::Completed,
                summary,
            }),
            error: primary,
            cleanup_error,
        };

        // A report encoding failure becomes an explicit terminal internal error.
        // The original primary error is replaced because it may itself be unencodable.
        let cached = if let Ok(bytes) = snapshot.encode() {
            bytes
        } else {
            snapshot.state = Phase::Failed;
            snapshot.report = None;
            snapshot.error = Some(ApiError::new(
                "internal_error",
                "failed to encode terminal processing report",
            ));

            if let Ok(bytes) = snapshot.encode() {
                bytes
            } else {
                // IDs are validated ASCII at admission. This last-resort JSON
                // avoids serializing any potentially oversized diagnostics.
                let cleanup_json = if snapshot.cleanup_error.is_some() {
                    snapshot.cleanup_error = Some(ApiError::new(
                        "cleanup_failed",
                        "cleanup failed; diagnostic could not be encoded",
                    ));
                    r#"{"code":"cleanup_failed","message":"cleanup failed; diagnostic could not be encoded"}"#
                } else {
                    "null"
                };
                Bytes::from(format!(
                    r#"{{"id":"{id}","state":"failed","report":null,"error":{{"code":"internal_error","message":"failed to encode terminal processing report"}},"cleanup_error":{cleanup_json}}}"#
                ))
            }
        };

        let completion = Completion {
            phase: snapshot.state,
            error: snapshot.error,
            cleanup_error: snapshot.cleanup_error,
        };

        let cleanup_failed = completion.cleanup_error.is_some();
        record.status = cached;
        record.lifecycle = Lifecycle::Terminal {
            at: now,
            cleanup_failed,
        };

        Ok((record.completion.clone(), completion))
    }
}

#[cfg(test)]
mod tests {
    use super::super::RunRequest;
    use super::{
        ApiError, Completion, Phase, PreparedRun, Registry, Rejection, ServerLimits, UploadOutcome,
        Work,
    };
    use crate::{
        observer::RunObserver,
        report::{IngressMode, RunContext, RunLayout, RunSummary},
        server::worker::WorkerOutcome,
    };
    use std::time::{Duration, Instant};
    use tokio::io::{AsyncReadExt, AsyncWriteExt};

    fn prepared() -> Box<PreparedRun> {
        Box::new(PreparedRun {
            request: serde_json::from_str::<RunRequest>(r#"{"input":"single"}"#)
                .expect("valid request"),
            selection: None,
        })
    }

    #[tokio::test]
    async fn real_duplex_claims_allow_eof_before_second_claim() {
        let mut registry = Registry::default();
        let limits = ServerLimits::default();
        let _receiver = registry
            .create("one".into(), prepared(), Instant::now(), &limits)
            .map_err(|(e, _)| e)
            .expect("create");

        let (mut upload, work) = registry
            .claim_input("one", Instant::now())
            .expect("claim input");

        assert!(work.is_none());
        assert!(matches!(
            registry.claim_input("one", Instant::now()),
            Err(Rejection::Conflict)
        ));

        upload.write_all(b"abc").await.expect("write");
        registry
            .record_upload("one", UploadOutcome::Eof)
            .expect("record EOF");
        upload.shutdown().await.expect("EOF");

        let (mut download, work) = registry
            .claim_output("one", Instant::now())
            .expect("claim output");
        let mut work = work.expect("second claim starts work");
        let mut bytes = Vec::new();
        work.input
            .read_to_end(&mut bytes)
            .await
            .expect("read input");

        assert_eq!(bytes, b"abc");

        work.output.write_all(b"ok").await.expect("write output");
        let mut output = [0; 2];
        download.read_exact(&mut output).await.expect("read output");
        assert_eq!(&output, b"ok");
        assert!(matches!(registry.records["one"].upload, UploadOutcome::Eof));
        assert!(matches!(
            registry.claim_output("one", Instant::now()),
            Err(Rejection::Conflict)
        ));
    }

    #[test]
    fn waiting_cancel_keeps_slot_until_resources_disposed_and_notification_is_external() {
        let mut registry = Registry::default();
        let limits = ServerLimits::default();
        let now = Instant::now();
        let receiver = registry
            .create("one".into(), prepared(), now, &limits)
            .map_err(|(e, _)| e)
            .expect("create")
            .completion;

        assert!(matches!(
            registry.records["one"].upload,
            UploadOutcome::Pending
        ));

        let resources = registry.begin_cancel("one").expect("begin cancel");
        assert!(matches!(
            registry.claim_input("one", Instant::now()),
            Err(Rejection::Conflict)
        ));
        assert!(matches!(
            registry.create("two".into(), prepared(), now, &limits),
            Err((Rejection::Busy, _))
        ));

        drop(resources);
        let (sender, completion) = registry
            .finish_waiting_cancel("one", now)
            .expect("finish cancel");

        assert!(receiver.borrow().is_none());
        sender.send_replace(Some(completion));

        assert!(matches!(
            registry.create(
                "two".into(),
                prepared(),
                Instant::now(),
                &ServerLimits::default()
            ),
            Err((Rejection::Busy, _))
        ));
        assert_eq!(
            receiver.borrow().as_ref().expect("notification").phase,
            Phase::Cancelled
        );

        registry
            .acknowledge_publication("one")
            .expect("acknowledge terminal publication");

        assert!(
            registry
                .create("two".into(), prepared(), now, &limits)
                .is_ok()
        );
    }

    fn running() -> (
        Registry,
        Work,
        tokio::sync::watch::Receiver<Option<Completion>>,
    ) {
        let mut registry = Registry::default();
        let receiver = registry
            .create(
                "one".into(),
                prepared(),
                Instant::now(),
                &ServerLimits::default(),
            )
            .map_err(|(error, _)| error)
            .expect("admit running test")
            .completion;

        let (_input, first) = registry
            .claim_input("one", Instant::now())
            .expect("claim input for running test");
        assert!(first.is_none());
        let (_output, work) = registry
            .claim_output("one", Instant::now())
            .expect("claim output for running test");

        (
            registry,
            work.expect("second claim supplies work"),
            receiver,
        )
    }

    fn summary() -> RunSummary {
        RunSummary::from_observer(
            RunContext {
                ingress_mode: IngressMode::Uploaded,
                layout: RunLayout::Single,
                accession: None,
                input1: None,
                input2: None,
            },
            &RunObserver::new("upload".to_owned()),
            Duration::ZERO,
        )
    }

    fn terminal_json(registry: &Registry) -> serde_json::Value {
        serde_json::from_slice(
            &registry
                .status("one", Instant::now(), Duration::from_hours(1))
                .expect("cached terminal status"),
        )
        .expect("terminal status is JSON")
    }

    #[test]
    fn completed_requires_eof_and_reports_complete_only_on_success() {
        for eof in [false, true] {
            let (mut registry, _work, receiver) = running();

            if eof {
                registry
                    .record_upload("one", UploadOutcome::Eof)
                    .expect("record upload EOF");
            }

            let (sender, completion) = registry
                .complete(
                    "one",
                    Instant::now(),
                    WorkerOutcome {
                        summary: Some(summary()),
                        error: None,
                    },
                    None,
                )
                .expect("publish simulated successful worker");

            let json = terminal_json(&registry);
            assert_eq!(json["report"]["complete"], eof);
            assert_eq!(
                completion.phase,
                if eof { Phase::Completed } else { Phase::Failed }
            );

            if !eof {
                assert_eq!(json["error"]["code"], "input_incomplete");
            }

            assert!(
                receiver.borrow().is_none(),
                "publication is outside the lock"
            );
            sender.send_replace(Some(completion));
            registry
                .acknowledge_publication("one")
                .expect("acknowledge terminal publication");
            assert!(receiver.borrow().is_some());
        }
    }

    #[test]
    fn worker_error_wins_cancellation_and_partial_report_is_preserved() {
        let (mut registry, work, _) = running();
        work.control.cancel();

        let (_, completion) = registry
            .complete(
                "one",
                Instant::now(),
                WorkerOutcome {
                    summary: Some(summary()),
                    error: Some(ApiError::new("malformed_input", "bad read")),
                },
                None,
            )
            .expect("publish simulated worker error");

        assert_eq!(completion.phase, Phase::Failed);
        assert_eq!(
            completion.error.as_ref().expect("primary error").code,
            "malformed_input"
        );

        let json = terminal_json(&registry);
        assert_eq!(json["report"]["complete"], false);
        assert_eq!(json["error"]["code"], "malformed_input");
    }

    #[test]
    fn upload_failure_wins_secondary_worker_errors_and_independent_science_wins_upload() {
        for (worker_code, expected) in [
            ("cancelled", "upload_body"),
            ("input_io", "upload_body"),
            ("malformed_input", "malformed_input"),
        ] {
            let (mut registry, _work, _) = running();
            registry
                .record_upload(
                    "one",
                    UploadOutcome::Failed(ApiError::new("upload_body", "body failed")),
                )
                .expect("record upload body failure");

            let (_, completion) = registry
                .complete(
                    "one",
                    Instant::now(),
                    WorkerOutcome {
                        summary: None,
                        error: Some(ApiError::new(worker_code, "worker failure")),
                    },
                    None,
                )
                .expect("publish simulated failures");

            assert_eq!(completion.error.expect("primary error").code, expected);
            assert!(terminal_json(&registry)["report"].is_null());
        }
    }

    #[test]
    fn cleanup_failure_retains_slot_and_completion_without_replacing_primary() {
        let (mut registry, _work, receiver) = running();
        registry
            .record_upload("one", UploadOutcome::Eof)
            .expect("record upload EOF");
        let (sender, completion) = registry
            .complete(
                "one",
                Instant::now(),
                WorkerOutcome {
                    summary: Some(summary()),
                    error: Some(ApiError::new("malformed_input", "bad read")),
                },
                Some(ApiError::new("cleanup_failed", "scratch remains")),
            )
            .expect("publish cleanup failure");
        assert_eq!(completion.phase, Phase::Failed);
        assert_eq!(
            completion.error.as_ref().expect("primary error").code,
            "malformed_input"
        );
        assert_eq!(
            completion
                .cleanup_error
                .as_ref()
                .expect("cleanup error")
                .code,
            "cleanup_failed"
        );
        assert_eq!(terminal_json(&registry)["report"]["complete"], false);
        assert!(matches!(
            registry.create(
                "two".into(),
                prepared(),
                Instant::now(),
                &ServerLimits::default()
            ),
            Err((Rejection::Busy, _))
        ));
        sender.send_replace(Some(completion));
        registry
            .acknowledge_publication("one")
            .expect("acknowledge terminal publication");
        assert_eq!(
            receiver
                .borrow()
                .as_ref()
                .expect("terminal notification")
                .phase,
            Phase::Failed
        );
    }

    #[test]
    fn terminal_state_is_immutable_after_late_upload_or_cancel() {
        let (mut registry, work, _) = running();
        registry
            .record_upload("one", UploadOutcome::Eof)
            .expect("record upload EOF");
        registry
            .complete(
                "one",
                Instant::now(),
                WorkerOutcome {
                    summary: None,
                    error: None,
                },
                None,
            )
            .expect("publish simulated completion");
        let before = registry
            .status("one", Instant::now(), Duration::from_hours(1))
            .expect("terminal snapshot");
        work.control.cancel();
        assert!(matches!(
            registry.record_upload(
                "one",
                UploadOutcome::Failed(ApiError::new("upload_body", "late"))
            ),
            Err(Rejection::Conflict)
        ));
        assert!(matches!(
            registry.complete(
                "one",
                Instant::now(),
                WorkerOutcome {
                    summary: None,
                    error: None
                },
                None
            ),
            Err(Rejection::Conflict)
        ));
        assert_eq!(
            registry
                .status("one", Instant::now(), Duration::from_hours(1))
                .expect("unchanged terminal snapshot"),
            before
        );
        assert!(terminal_json(&registry)["report"].is_null());
    }

    #[test]
    fn waiting_upload_failure_survives_cancellation() {
        let mut registry = Registry::default();
        registry
            .create(
                "one".into(),
                prepared(),
                Instant::now(),
                &ServerLimits::default(),
            )
            .map_err(|(error, _)| error)
            .expect("admit waiting run");
        let (_input, _) = registry
            .claim_input("one", Instant::now())
            .expect("claim upload before failure");
        registry
            .record_upload(
                "one",
                UploadOutcome::Failed(ApiError::new("upload_body", "disconnected")),
            )
            .expect("record waiting upload failure");
        let resources = registry
            .begin_cancel("one")
            .expect("begin waiting cancellation");
        drop(resources);
        let (_, completion) = registry
            .finish_waiting_cancel("one", Instant::now())
            .expect("finish waiting cancellation");
        assert_eq!(completion.phase, Phase::Failed);
        assert_eq!(completion.error.expect("upload error").code, "upload_body");
        assert_eq!(terminal_json(&registry)["error"]["code"], "upload_body");
    }

    #[test]
    fn cleanup_failure_alone_fails_a_successful_worker() {
        let (mut registry, _work, _) = running();
        registry
            .record_upload("one", UploadOutcome::Eof)
            .expect("record upload EOF");
        let (_, completion) = registry
            .complete(
                "one",
                Instant::now(),
                WorkerOutcome {
                    summary: Some(summary()),
                    error: None,
                },
                Some(ApiError::new("cleanup_failed", "scratch remains")),
            )
            .expect("publish cleanup-only failure");
        assert_eq!(completion.phase, Phase::Failed);
        assert!(completion.error.is_none());
        assert_eq!(terminal_json(&registry)["report"]["complete"], false);
        assert!(matches!(
            registry.create(
                "two".into(),
                prepared(),
                Instant::now(),
                &ServerLimits::default()
            ),
            Err((Rejection::Busy, _))
        ));
    }

    #[test]
    fn cancellation_with_missing_eof_is_cancelled() {
        let (mut registry, work, _) = running();
        work.control.cancel();
        let (_, completion) = registry
            .complete(
                "one",
                Instant::now(),
                WorkerOutcome {
                    summary: None,
                    error: None,
                },
                None,
            )
            .expect("publish cancelled worker");
        assert_eq!(completion.phase, Phase::Cancelled);
        assert_eq!(
            completion.error.expect("cancel diagnostic").code,
            "cancelled"
        );
    }

    #[test]
    fn terminal_encoding_failure_commits_bounded_internal_error() {
        let (mut registry, _work, _) = running();
        let oversized = ApiError {
            code: "malformed_input",
            message: "x".repeat(100_000),
        };

        let (sender, completion) = registry
            .complete(
                "one",
                Instant::now(),
                WorkerOutcome {
                    summary: Some(summary()),
                    error: Some(oversized),
                },
                None,
            )
            .expect("commit fallback after encoding failure");
        assert_eq!(completion.phase, Phase::Failed);
        assert_eq!(
            completion.error.as_ref().expect("fallback diagnostic").code,
            "internal_error"
        );
        let json = terminal_json(&registry);
        assert!(json["report"].is_null());
        assert_eq!(json["error"]["code"], "internal_error");
        sender.send_replace(Some(completion));
        registry
            .acknowledge_publication("one")
            .expect("acknowledge fallback publication");
        assert!(
            registry
                .create(
                    "two".into(),
                    prepared(),
                    Instant::now(),
                    &ServerLimits::default()
                )
                .is_ok()
        );
    }

    #[test]
    fn terminal_retention_and_pruning_free_capacity_only_at_deadline() {
        let limits = ServerLimits {
            max_run_records: 1,
            ..ServerLimits::default()
        };

        let mut registry = Registry::default();
        let now = Instant::now();
        let retention = Duration::from_secs(10);
        registry
            .create("one".into(), prepared(), now, &limits)
            .map_err(|(error, _)| error)
            .expect("admit waiting run");

        let resources = registry.begin_cancel("one").expect("begin cancellation");
        drop(resources);
        let (sender, completion) = registry
            .finish_waiting_cancel("one", now)
            .expect("finish cancellation");
        sender.send_replace(Some(completion));
        registry
            .acknowledge_publication("one")
            .expect("acknowledge terminal publication");

        let before = now + Duration::from_secs(9);
        assert!(registry.status("one", before, retention).is_ok());
        assert!(registry.prune(before, retention).is_empty());
        assert!(matches!(
            registry.create("two".into(), prepared(), before, &limits),
            Err((Rejection::Busy, _))
        ));

        let at_expiry = now + retention;
        assert!(matches!(
            registry.status("one", at_expiry, retention),
            Err(Rejection::Unknown)
        ));
        let removed = registry.prune(at_expiry, retention);
        assert_eq!(removed.len(), 1);
        drop(removed);
        assert!(
            registry
                .create("two".into(), prepared(), at_expiry, &limits)
                .is_ok()
        );
    }

    #[test]
    fn active_runs_never_expire_from_retention() {
        let mut registry = Registry::default();
        let now = Instant::now();
        registry
            .create("one".into(), prepared(), now, &ServerLimits::default())
            .map_err(|(error, _)| error)
            .expect("admit waiting run");
        let later = now + Duration::from_secs(100);
        assert!(
            registry
                .status("one", later, Duration::from_secs(1))
                .is_ok()
        );
        assert!(registry.prune(later, Duration::from_secs(1)).is_empty());

        let (_input, _) = registry
            .claim_input("one", Instant::now())
            .expect("claim input");
        let (_output, _work) = registry
            .claim_output("one", Instant::now())
            .expect("claim output");
        assert!(
            registry
                .status("one", later, Duration::from_secs(1))
                .is_ok()
        );
        assert!(registry.prune(later, Duration::from_secs(1)).is_empty());
    }

    #[test]
    fn shutdown_rejects_admission_and_second_claim_and_returns_active_watch() {
        let mut registry = Registry::default();
        let now = Instant::now();
        let created = registry
            .create("one".into(), prepared(), now, &ServerLimits::default())
            .map_err(|(error, _)| error)
            .expect("admit waiting run");
        let (_input, _) = registry
            .claim_input("one", Instant::now())
            .expect("claim first endpoint");
        let (id, watch) = registry
            .shutdown()
            .expect("occupied run returned on shutdown");

        assert_eq!(id, "one");
        assert_eq!(watch.deadline, created.deadline);
        assert!(watch.completion.borrow().is_none());
        assert!(matches!(
            registry.claim_output("one", Instant::now()),
            Err(Rejection::Busy)
        ));
        assert!(matches!(
            registry.create("two".into(), prepared(), now, &ServerLimits::default()),
            Err((Rejection::Busy, _))
        ));
        watch.control.cancel();
        assert!(created.control.check().is_err());
    }

    #[test]
    fn expired_cleanup_failure_stays_occupied_and_shutdown_can_await_deferred_notification() {
        let (mut registry, _work, _) = running();
        let now = Instant::now();
        registry
            .record_upload("one", UploadOutcome::Eof)
            .expect("record upload EOF");
        let (sender, completion) = registry
            .complete(
                "one",
                now,
                WorkerOutcome {
                    summary: None,
                    error: None,
                },
                Some(ApiError::new("cleanup_failed", "scratch remains")),
            )
            .expect("commit cleanup failure");
        let later = now + Duration::from_secs(10);
        let retention = Duration::from_secs(10);

        assert!(matches!(
            registry.status("one", later, retention),
            Err(Rejection::Unknown)
        ));
        assert!(matches!(
            registry.watch("one", later, retention),
            Err(Rejection::Unknown)
        ));
        assert!(registry.prune(later, retention).is_empty());
        assert!(matches!(
            registry.create("two".into(), prepared(), later, &ServerLimits::default()),
            Err((Rejection::Busy, _))
        ));
        let (id, watch) = registry
            .shutdown()
            .expect("shutdown observes occupied cleanup failure");
        assert_eq!(id, "one");
        assert!(watch.completion.borrow().is_none());
        sender.send_replace(Some(completion));
        registry
            .acknowledge_publication("one")
            .expect("acknowledge terminal publication");
        assert_eq!(
            watch
                .completion
                .borrow()
                .as_ref()
                .expect("deferred terminal notification")
                .phase,
            Phase::Failed
        );
    }

    #[test]
    fn late_subscriber_observes_retained_terminal_completion() {
        let (mut registry, _work, _) = running();
        let now = Instant::now();
        registry
            .record_upload("one", UploadOutcome::Eof)
            .expect("record upload EOF");
        let (sender, completion) = registry
            .complete(
                "one",
                now,
                WorkerOutcome {
                    summary: None,
                    error: None,
                },
                None,
            )
            .expect("commit terminal completion");
        sender.send_replace(Some(completion));
        registry
            .acknowledge_publication("one")
            .expect("acknowledge terminal publication");

        let late = registry
            .watch("one", now, Duration::from_secs(10))
            .expect("subscribe during retention");
        assert_eq!(
            late.completion
                .borrow()
                .as_ref()
                .expect("retained notification")
                .phase,
            Phase::Completed
        );
        assert!(registry.shutdown().is_none());
    }

    #[test]
    fn terminal_publication_keeps_shutdown_waitable_until_acknowledged() {
        for waiting in [false, true] {
            let mut registry = Registry::default();
            let now = Instant::now();
            registry
                .create("one".into(), prepared(), now, &ServerLimits::default())
                .map_err(|(error, _)| error)
                .expect("admit publication test");

            let (sender, completion) = if waiting {
                let resources = registry
                    .begin_cancel("one")
                    .expect("begin waiting cancellation");
                drop(resources);
                registry
                    .finish_waiting_cancel("one", now)
                    .expect("commit waiting cancellation")
            } else {
                let (_input, _) = registry.claim_input("one", now).expect("claim input");
                let (_output, work) = registry.claim_output("one", now).expect("claim output");
                assert!(work.is_some());
                registry
                    .record_upload("one", UploadOutcome::Eof)
                    .expect("record EOF");
                registry
                    .complete(
                        "one",
                        now,
                        WorkerOutcome {
                            summary: None,
                            error: None,
                        },
                        None,
                    )
                    .expect("commit worker completion")
            };

            assert!(matches!(
                registry.create("two".into(), prepared(), now, &ServerLimits::default()),
                Err((Rejection::Busy, _))
            ));
            assert!(
                registry
                    .prune(now + Duration::from_secs(1), Duration::from_secs(1))
                    .is_empty()
            );
            let (id, watch) = registry
                .shutdown()
                .expect("shutdown observes unpublished completion");
            assert_eq!(id, "one");
            assert!(watch.completion.borrow().is_none());
            sender.send_replace(Some(completion));
            registry
                .acknowledge_publication("one")
                .expect("acknowledge after sending");
            assert!(watch.completion.borrow().is_some());
            assert!(registry.occupied.is_none());
            assert!(matches!(
                registry.acknowledge_publication("one"),
                Err(Rejection::Conflict)
            ));
        }
    }

    #[test]
    fn publication_acknowledgement_controls_admission_and_rejects_invalid_ack() {
        for waiting in [false, true] {
            let mut registry = Registry::default();
            let now = Instant::now();
            registry
                .create("one".into(), prepared(), now, &ServerLimits::default())
                .map_err(|(error, _)| error)
                .expect("admit run");
            assert!(matches!(
                registry.acknowledge_publication("one"),
                Err(Rejection::Conflict)
            ));
            assert!(matches!(
                registry.acknowledge_publication("other"),
                Err(Rejection::Conflict)
            ));

            let (sender, completion) = if waiting {
                let resources = registry.begin_cancel("one").expect("begin cancellation");
                drop(resources);
                registry
                    .finish_waiting_cancel("one", now)
                    .expect("commit cancellation")
            } else {
                let (_input, _) = registry.claim_input("one", now).expect("claim input");
                let (_output, _) = registry.claim_output("one", now).expect("claim output");
                registry
                    .record_upload("one", UploadOutcome::Eof)
                    .expect("record EOF");
                registry
                    .complete(
                        "one",
                        now,
                        WorkerOutcome {
                            summary: None,
                            error: None,
                        },
                        None,
                    )
                    .expect("commit completion")
            };

            assert!(matches!(
                registry.create("two".into(), prepared(), now, &ServerLimits::default()),
                Err((Rejection::Busy, _))
            ));
            sender.send_replace(Some(completion));
            registry
                .acknowledge_publication("one")
                .expect("acknowledge sent notification");
            assert!(
                registry
                    .create("two".into(), prepared(), now, &ServerLimits::default())
                    .is_ok()
            );
        }
    }

    #[test]
    fn deadline_blocks_both_claims_without_taking_endpoints() {
        for first_is_input in [false, true] {
            let mut registry = Registry::default();
            let now = Instant::now();
            let watch = registry
                .create("one".into(), prepared(), now, &ServerLimits::default())
                .map_err(|(error, _)| error)
                .expect("admit deadline test");
            let deadline = watch.deadline;
            let before = deadline
                .checked_sub(Duration::from_nanos(1))
                .expect("waiting deadline permits a preceding instant");

            if first_is_input {
                assert!(matches!(
                    registry.claim_input("one", deadline),
                    Err(Rejection::Conflict)
                ));
                let (_endpoint, work) = registry
                    .claim_input("one", before)
                    .expect("first claim before deadline");
                assert!(work.is_none());
                assert!(matches!(
                    registry.claim_output("one", deadline),
                    Err(Rejection::Conflict)
                ));
                assert!(matches!(
                    registry.claim_output("one", deadline + Duration::from_nanos(1)),
                    Err(Rejection::Conflict)
                ));
            } else {
                assert!(matches!(
                    registry.claim_output("one", deadline),
                    Err(Rejection::Conflict)
                ));
                let (_endpoint, work) = registry
                    .claim_output("one", before)
                    .expect("first claim before deadline");
                assert!(work.is_none());
                assert!(matches!(
                    registry.claim_input("one", deadline),
                    Err(Rejection::Conflict)
                ));
                assert!(matches!(
                    registry.claim_input("one", deadline + Duration::from_nanos(1)),
                    Err(Rejection::Conflict)
                ));
            }

            let resources = registry
                .begin_cancel("one")
                .expect("waiting resources remain available");
            assert_eq!(resources.input.is_some(), !first_is_input);
            assert_eq!(resources.output.is_some(), first_is_input);
            drop(resources);
        }
    }

    #[test]
    fn both_claims_before_deadline_start_once() {
        let mut registry = Registry::default();
        let now = Instant::now();
        let watch = registry
            .create("one".into(), prepared(), now, &ServerLimits::default())
            .map_err(|(error, _)| error)
            .expect("admit deadline test");
        let before = watch
            .deadline
            .checked_sub(Duration::from_nanos(1))
            .expect("waiting deadline permits a preceding instant");
        let (_input, first) = registry
            .claim_input("one", before)
            .expect("claim input before deadline");
        assert!(first.is_none());
        let (_output, work) = registry
            .claim_output("one", before)
            .expect("claim output before deadline");
        assert!(work.is_some());
        assert!(matches!(
            registry.claim_input("one", before),
            Err(Rejection::Conflict)
        ));
    }
}
