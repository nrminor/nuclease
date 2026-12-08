//! HTTP application adapter for the bounded run registry.

use std::{
    collections::BTreeMap,
    error::Error as StdError,
    io::{self, Write as _},
    mem::DropGuard,
    sync::{Arc, Mutex, MutexGuard},
    time::Instant,
};

use axum::{
    Json, Router,
    body::{Body, to_bytes},
    extract::{Path, State},
    http::{HeaderMap, StatusCode, header},
    response::{IntoResponse, Response},
    routing::{get, post, put},
};
use deacon::Index;
use futures_util::StreamExt;
use http_body_util::LengthLimitError;
use tokio::{io::AsyncWriteExt, sync::watch};

use crate::{
    output::OutputEncoding,
    server::{
        PreparedRun, RunRequest,
        bridge::GuardedOutput,
        config::ServerConfig,
        runtime::{Completion, Notification, Registry, Rejection, RunWatch, UploadOutcome, Work},
        status::{ApiError, Phase},
        worker::WorkerOutcome,
    },
};

pub(super) struct App {
    config: ServerConfig,
    indexes: BTreeMap<String, Arc<Index>>,
    registry: Mutex<Registry>,
}

impl App {
    pub(super) fn new(config: ServerConfig, indexes: BTreeMap<String, Arc<Index>>) -> Arc<Self> {
        Arc::new(Self {
            config,
            indexes,
            registry: Mutex::new(Registry::default()),
        })
    }

    fn registry(&self) -> MutexGuard<'_, Registry> {
        self.registry.lock().unwrap_or_else(|_| {
            // A registry panic may interrupt a lifecycle transition. Never resume it.
            let _ = io::stderr()
                .write_all(b"fatal: run registry poisoned; aborting without scratch cleanup\n");

            std::process::abort()
        })
    }

    fn publish(&self, id: &str, notification: Notification) -> Result<(), ApiError> {
        let (sender, completion) = notification;
        sender.send_replace(Some(completion));

        self.registry()
            .acknowledge_publication(id)
            .map_err(|_| internal())
    }

    pub(super) async fn shutdown(&self) -> Result<(), ApiError> {
        let active = self.registry().shutdown();

        if let Some((id, mut watch)) = active {
            watch.control.cancel();
            retire_waiting(self, &id, false)?;

            let completion = completion(&mut watch.completion).await?;

            if let Some(error) = completion.cleanup_error {
                return Err(error);
            }
        }

        Ok(())
    }
}

pub(super) fn router(app: Arc<App>) -> Router {
    Router::new()
        .route("/runs", post(create))
        .route("/runs/{id}", get(status))
        .route("/runs/{id}/input", put(upload))
        .route(
            "/runs/{id}/output",
            get(output)
                .head(|| async { (StatusCode::METHOD_NOT_ALLOWED, [(header::ALLOW, "GET")]) }),
        )
        .with_state(app)
}

struct HttpError(StatusCode, ApiError);

impl IntoResponse for HttpError {
    fn into_response(self) -> Response {
        (self.0, [(header::CACHE_CONTROL, "no-store")], Json(self.1)).into_response()
    }
}

type HttpResult<T> = Result<T, HttpError>;

fn internal() -> ApiError {
    ApiError::new("internal_error", "run registry unavailable")
}

fn failure(status: StatusCode, code: &'static str, message: impl std::fmt::Display) -> HttpError {
    HttpError(status, ApiError::new(code, message))
}

fn rejection(error: Rejection) -> HttpError {
    match error {
        Rejection::Unknown => failure(StatusCode::NOT_FOUND, "not_found", "run not found"),
        Rejection::Conflict => failure(
            StatusCode::CONFLICT,
            "conflict",
            "stream already claimed or run is no longer waiting",
        ),
        Rejection::Busy => failure(
            StatusCode::SERVICE_UNAVAILABLE,
            "busy",
            "server is busy or shutting down",
        ),
        Rejection::Invalid => HttpError(StatusCode::INTERNAL_SERVER_ERROR, internal()),
    }
}

fn media_type(headers: &HeaderMap, expected: &str) -> HttpResult<()> {
    let valid = headers
        .get(header::CONTENT_TYPE)
        .and_then(|v| v.to_str().ok())
        .and_then(|v| v.split(';').next())
        .is_some_and(|v| v.trim().eq_ignore_ascii_case(expected));
    let identity = headers.get_all(header::CONTENT_ENCODING).iter().all(|v| {
        v.to_str()
            .is_ok_and(|v| v.trim().eq_ignore_ascii_case("identity"))
    });

    if !valid || !identity {
        return Err(failure(
            StatusCode::UNSUPPORTED_MEDIA_TYPE,
            "unsupported_media_type",
            "unsupported content type or content encoding",
        ));
    }

    Ok(())
}

async fn create(
    State(app): State<Arc<App>>,
    headers: HeaderMap,
    body: Body,
) -> HttpResult<Response> {
    media_type(&headers, "application/json")?;

    let bytes = to_bytes(body, app.config.limits.json_bytes)
        .await
        .map_err(|error| {
            if error
                .source()
                .is_some_and(<dyn StdError>::is::<LengthLimitError>)
            {
                failure(
                    StatusCode::PAYLOAD_TOO_LARGE,
                    "body_too_large",
                    "JSON body exceeds the configured limit",
                )
            } else {
                failure(
                    StatusCode::BAD_REQUEST,
                    "invalid_body",
                    "could not read JSON body",
                )
            }
        })?;

    let request: RunRequest = serde_json::from_slice(&bytes)
        .map_err(|error| failure(StatusCode::BAD_REQUEST, "invalid_json", error))?;
    let selection = request
        .prepare_selection(&app.indexes)
        .map_err(|error| failure(StatusCode::UNPROCESSABLE_ENTITY, "invalid_settings", error))?;
    let prepared = Box::new(PreparedRun { request, selection });
    let id = format!("{:016x}{:016x}", fastrand::u64(..), fastrand::u64(..));
    let now = Instant::now();

    let (pruned, result) = {
        let mut registry = app.registry();
        let pruned = registry.prune(now, app.config.limits.status_retention);
        let result = registry.create(id.clone(), prepared, now, &app.config.limits);

        (pruned, result)
    };

    drop(pruned);

    let watch = match result {
        Ok(watch) => watch,
        Err((error, prepared)) => {
            drop(prepared);
            return Err(rejection(error));
        }
    };

    tokio::spawn(waiting_watcher(Arc::downgrade(&app), id.clone(), watch));

    Ok((
        StatusCode::CREATED,
        [(header::LOCATION, format!("/runs/{id}"))],
        Json(serde_json::json!({"id": id, "state": "waiting"})),
    )
        .into_response())
}

async fn status(State(app): State<Arc<App>>, Path(id): Path<String>) -> HttpResult<Response> {
    let bytes = app
        .registry()
        .status(&id, Instant::now(), app.config.limits.status_retention)
        .map_err(rejection)?;

    Ok((
        [
            (header::CONTENT_TYPE, "application/json"),
            (header::CACHE_CONTROL, "no-store"),
        ],
        bytes,
    )
        .into_response())
}

async fn output(State(app): State<Arc<App>>, Path(id): Path<String>) -> HttpResult<Response> {
    let (stream, work, watch) = {
        let mut registry = app.registry();
        let watch = registry
            .watch(&id, Instant::now(), app.config.limits.status_retention)
            .map_err(rejection)?;
        let (stream, work) = registry
            .claim_output(&id, Instant::now())
            .map_err(rejection)?;

        (stream, work, watch)
    };

    let body = GuardedOutput::new(stream, watch.control);

    if let Some(work) = work {
        tokio::spawn(monitor(app, id, work));
    }

    let content_type = match watch.output.encoding {
        OutputEncoding::Gzip => "application/gzip",
        OutputEncoding::Plain => "application/octet-stream",
    };

    Ok((
        [
            (header::CONTENT_TYPE, content_type),
            (header::CACHE_CONTROL, "no-store"),
        ],
        Body::from_stream(body),
    )
        .into_response())
}

async fn upload(
    State(app): State<Arc<App>>,
    Path(id): Path<String>,
    headers: HeaderMap,
    body: Body,
) -> HttpResult<Response> {
    media_type(&headers, "application/octet-stream")?;

    // The transport writer must close before awaiting worker completion. Its scope
    // also keeps cancellation armed until clean upload EOF has been recorded.
    let (mut watch, eof) = {
        let (mut writer, work, watch) = {
            let mut registry = app.registry();
            let watch = registry
                .watch(&id, Instant::now(), app.config.limits.status_retention)
                .map_err(rejection)?;
            let (writer, work) = registry
                .claim_input(&id, Instant::now())
                .map_err(rejection)?;

            (writer, work, watch)
        };

        let guard = DropGuard::new(watch.control.clone(), |control| control.cancel());

        if let Some(work) = work {
            tokio::spawn(monitor(app.clone(), id.clone(), work));
        }

        let mut stream = body.into_data_stream();

        let eof = 'upload: loop {
            let frame = tokio::select! {
                () = watch.control.cancelled() => break false,
                frame = stream.next() => frame,
            };

            let bytes = match frame {
                None => {
                    app.registry()
                        .record_upload(&id, UploadOutcome::Eof)
                        .map_err(rejection)?;

                    break true;
                }
                Some(Err(error)) => {
                    let error = ApiError::new("input_io", error);
                    let _ = app
                        .registry()
                        .record_upload(&id, UploadOutcome::Failed(error));

                    break false;
                }
                Some(Ok(bytes)) => bytes,
            };

            for chunk in bytes.chunks(64 * 1024) {
                let result = tokio::select! {
                    () = watch.control.cancelled() => break 'upload false,
                    result = writer.write_all(chunk) => result,
                };

                if let Err(error) = result {
                    if watch.control.check().is_ok() {
                        let error = ApiError::new("input_io", error);
                        let _ = app
                            .registry()
                            .record_upload(&id, UploadOutcome::Failed(error));
                    }

                    break 'upload false;
                }
            }
        };

        if eof {
            DropGuard::dismiss(guard);
        }

        (watch, eof)
    };

    let result = completion(&mut watch.completion)
        .await
        .map_err(|error| HttpError(StatusCode::INTERNAL_SERVER_ERROR, error))?;

    if eof && result.phase == Phase::Completed {
        return Ok(StatusCode::NO_CONTENT.into_response());
    }

    Err(completion_error(result))
}
fn completion_error(completion: Completion) -> HttpError {
    let error = completion
        .error
        .or(completion.cleanup_error)
        .unwrap_or_else(|| ApiError::new("internal_error", "run did not complete"));
    let status = match error.code {
        "input_io" | "invalid_gzip" | "empty_input" | "unsupported_input" | "cancelled"
        | "input_incomplete" => StatusCode::BAD_REQUEST,
        "malformed_input" | "input_limit" | "line_limit" | "invalid_settings" => {
            StatusCode::UNPROCESSABLE_ENTITY
        }
        _ => StatusCode::INTERNAL_SERVER_ERROR,
    };

    HttpError(status, error)
}

async fn completion(
    receiver: &mut watch::Receiver<Option<Completion>>,
) -> Result<Completion, ApiError> {
    loop {
        if let Some(value) = receiver.borrow_and_update().clone() {
            return Ok(value);
        }

        receiver.changed().await.map_err(|_| internal())?;
    }
}

fn retire_waiting(app: &App, id: &str, expired: bool) -> Result<(), ApiError> {
    let resources = {
        let mut registry = app.registry();
        if expired {
            registry.expire(id, Instant::now())
        } else {
            registry.begin_cancel(id)
        }
    };

    let Ok(resources) = resources else {
        return Ok(());
    };

    drop(resources);

    let notification = app
        .registry()
        .finish_waiting_cancel(id, Instant::now())
        .map_err(|_| internal())?;

    app.publish(id, notification)
}

async fn waiting_watcher(app: std::sync::Weak<App>, id: String, mut watch: RunWatch) {
    if watch.completion.borrow().is_some() {
        return;
    }

    let expired = tokio::select! {
        () = watch.control.cancelled() => false,
        () = tokio::time::sleep_until(watch.deadline.into()) => true,
        _ = watch.completion.changed() => return,
    };

    if let Some(app) = app.upgrade() {
        let _ = retire_waiting(&app, &id, expired);
    }
}

fn worker_error(code: &'static str, message: impl std::fmt::Display) -> WorkerOutcome {
    WorkerOutcome {
        summary: None,
        error: Some(ApiError::new(code, message)),
    }
}

async fn monitor(app: Arc<App>, id: String, work: Work) {
    let (outcome, cleanup_error) = work.execute(&app).await;
    let notification = app
        .registry()
        .complete(&id, Instant::now(), outcome, cleanup_error);

    if let Ok(notification) = notification {
        let _ = app.publish(&id, notification);
    }
}

impl Work {
    /// Retain scratch outside the worker, including when its blocking task panics.
    async fn execute(self, app: &Arc<App>) -> (WorkerOutcome, Option<ApiError>) {
        if self.control.check().is_err() {
            return (worker_error("cancelled", "processing cancelled"), None);
        }

        let root = app.config.scratch_dir.clone();
        let scratch = tokio::task::spawn_blocking(move || {
            tempfile::Builder::new()
                .prefix("nuclease-")
                .tempdir_in(root)
        })
        .await;

        let scratch = match scratch {
            Ok(Ok(scratch)) => scratch,
            Ok(Err(error)) => {
                self.control.cancel();

                return (worker_error("processing_io", error), None);
            }
            Err(_) => {
                self.control.cancel();

                return (
                    worker_error("internal_error", "scratch preparation failed"),
                    None,
                );
            }
        };

        let path = scratch.path().to_owned();
        let control = self.control.clone();
        let worker_app = app.clone();
        let outcome =
            tokio::task::spawn_blocking(move || self.process(&path, &worker_app.config.limits))
                .await;

        let outcome = if let Ok(outcome) = outcome {
            outcome
        } else {
            control.cancel();

            worker_error("internal_error", "processing worker failed")
        };

        let cleanup_error = match tokio::task::spawn_blocking(move || scratch.close()).await {
            Ok(Ok(())) => None,
            Ok(Err(error)) => Some(ApiError::new("cleanup_failed", error)),
            Err(_) => Some(ApiError::new(
                "cleanup_failed",
                "scratch cleanup task failed",
            )),
        };

        (outcome, cleanup_error)
    }
}
#[cfg(test)]
mod tests {
    use std::{
        collections::BTreeMap,
        future::Future,
        io,
        net::SocketAddr,
        sync::Arc,
        time::{Duration, Instant},
    };

    use reqwest::{Client, Response};
    use serde_json::Value;
    use tempfile::TempDir;
    use tokio::{
        io::{AsyncBufReadExt, AsyncReadExt, AsyncWriteExt, BufReader},
        net::{TcpSocket, TcpStream},
        sync::oneshot,
        task::JoinHandle,
        time::timeout,
    };

    use crate::server::{
        config::{ServerConfig, ServerLimits},
        http::{App, completion, router},
        runtime::RunWatch,
        status::Phase,
    };

    const TEST_TIMEOUT: Duration = Duration::from_secs(20);
    const BACKPRESSURE_WINDOW: Duration = Duration::from_millis(100);
    const REQUEST: &str = r#"{"input":"single","processing":{"passthrough":true}}"#;
    const BLOCKS: usize = 128;

    struct Loopback {
        app: Arc<App>,
        client: Client,
        address: SocketAddr,
        base: String,
        scratch: TempDir,
        stop: oneshot::Sender<()>,
        server: JoinHandle<io::Result<()>>,
    }

    impl Loopback {
        fn start() -> Self {
            let scratch = tempfile::tempdir().expect("create HTTP scratch root");

            let socket = TcpSocket::new_v4().expect("create HTTP listener socket");
            socket
                .set_recv_buffer_size(64 * 1024)
                .expect("bound server TCP receive buffering");
            socket
                .set_send_buffer_size(64 * 1024)
                .expect("bound server TCP send buffering");
            socket
                .bind(SocketAddr::from(([127, 0, 0, 1], 0)))
                .expect("bind HTTP listener");

            let listener = socket.listen(128).expect("listen for HTTP requests");
            let address = listener.local_addr().expect("read listener address");

            let app = App::new(
                ServerConfig {
                    listen: address,
                    scratch_dir: scratch.path().to_owned(),
                    indexes: BTreeMap::new(),
                    limits: ServerLimits {
                        input_buffer_bytes: 1024,
                        output_buffer_bytes: 1024,
                        io_stall: Duration::from_secs(5),
                        waiting: TEST_TIMEOUT,
                        max_decoded_bytes: 16 * 1024 * 1024,
                        ..ServerLimits::default()
                    },
                },
                BTreeMap::new(),
            );

            let (stop, stopped) = oneshot::channel();
            let server = tokio::spawn(
                axum::serve(listener, router(app.clone()))
                    .with_graceful_shutdown(async {
                        let _ = stopped.await;
                    })
                    .into_future(),
            );

            let client = Client::builder()
                .timeout(TEST_TIMEOUT)
                .pool_max_idle_per_host(0)
                .build()
                .expect("build HTTP client");

            Self {
                app,
                client,
                address,
                base: format!("http://{address}"),
                scratch,
                stop,
                server,
            }
        }

        async fn create(&self) -> String {
            let response = self
                .client
                .post(format!("{}/runs", self.base))
                .header("content-type", "application/json")
                .body(REQUEST)
                .send()
                .await
                .expect("create HTTP run");

            assert_eq!(response.status(), 201);

            let value: Value =
                serde_json::from_slice(&response.bytes().await.expect("read creation response"))
                    .expect("parse creation response");

            value["id"].as_str().expect("created run ID").to_owned()
        }

        fn watch(&self, id: &str) -> RunWatch {
            self.app
                .registry()
                .watch(id, Instant::now(), TEST_TIMEOUT)
                .expect("watch HTTP run completion")
        }

        async fn busy(&self) {
            let response = self
                .client
                .post(format!("{}/runs", self.base))
                .header("content-type", "application/json")
                .body(REQUEST)
                .send()
                .await
                .expect("attempt admission while occupied");

            assert_eq!(response.status(), 503);
        }

        async fn status_bytes(&self, id: &str) -> Vec<u8> {
            let response = self
                .client
                .get(format!("{}/runs/{id}", self.base))
                .send()
                .await
                .expect("read HTTP run status");

            assert_eq!(response.status(), 200);
            assert_eq!(response.headers()["cache-control"], "no-store");

            response.bytes().await.expect("read status bytes").to_vec()
        }

        async fn terminal(&self, id: &str, state: &str, rejection: u16) -> Value {
            let mut watch = self.watch(id);

            let completed = completion(&mut watch.completion)
                .await
                .expect("published completion");

            assert!(completed.cleanup_error.is_none());
            assert_eq!(
                std::fs::read_dir(self.scratch.path())
                    .expect("inspect scratch root")
                    .count(),
                0
            );

            let first = self.status_bytes(id).await;
            let duplicate = self
                .client
                .get(format!("{}/runs/{id}/output", self.base))
                .send()
                .await
                .expect("reject terminal stream reclaim");

            assert_eq!(duplicate.status(), rejection);
            assert_eq!(
                self.status_bytes(id).await,
                first,
                "terminal status is immutable"
            );

            let value: Value = serde_json::from_slice(&first).expect("parse terminal status");

            assert_eq!(value["state"], state);
            assert!(value["cleanup_error"].is_null());

            value
        }

        async fn output(&self, id: &str) -> Response {
            let response = self
                .client
                .get(format!("{}/runs/{id}/output", self.base))
                .send()
                .await
                .expect("claim HTTP output");

            assert_eq!(response.status(), 200);
            assert_eq!(
                response.headers()["content-type"],
                "application/octet-stream"
            );

            response
        }

        async fn stop(self) {
            self.app
                .shutdown()
                .await
                .expect("shut down HTTP application");

            self.stop_listener().await;
        }

        async fn stop_listener(self) {
            let _ = self.stop.send(());

            self.server
                .await
                .expect("join HTTP server")
                .expect("serve HTTP requests");
        }
    }

    struct Upload {
        started: oneshot::Receiver<()>,
        submitted: oneshot::Receiver<()>,
        task: JoinHandle<io::Result<u16>>,
    }

    async fn bounded(test: impl Future<Output = ()>) {
        timeout(TEST_TIMEOUT, test)
            .await
            .expect("loopback lifecycle test must not hang");
    }

    fn block() -> Vec<u8> {
        format!("@read\n{}\n+\n{}\n", "ACGT".repeat(256), "I".repeat(1024))
            .repeat(16)
            .into_bytes()
    }

    async fn headers(stream: &mut BufReader<TcpStream>) -> io::Result<u16> {
        let mut line = String::new();

        if stream.read_line(&mut line).await? == 0 {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }

        let status = line
            .split_whitespace()
            .nth(1)
            .and_then(|code| code.parse().ok())
            .ok_or_else(|| io::Error::other("invalid HTTP response status"))?;

        for _ in 0..32 {
            line.clear();
            stream.read_line(&mut line).await?;

            if line == "\r\n" {
                return Ok(status);
            }
        }

        Err(io::Error::other("HTTP response headers exceed test bound"))
    }

    async fn connect(test: &Loopback) -> BufReader<TcpStream> {
        let socket = TcpSocket::new_v4().expect("create loopback socket");
        socket
            .set_send_buffer_size(16 * 1024)
            .expect("bound TCP send buffering");
        socket
            .set_recv_buffer_size(1024)
            .expect("bound TCP receive buffering");

        let stream = socket
            .connect(test.address)
            .await
            .expect("connect loopback TCP");
        stream.set_nodelay(true).expect("disable TCP coalescing");

        BufReader::with_capacity(1024, stream)
    }

    async fn input_first(test: &Loopback, id: &str) -> BufReader<TcpStream> {
        let mut stream = connect(test).await;
        let request = format!(
            "PUT /runs/{id}/input HTTP/1.1\r\nHost: {}\r\nContent-Type: application/octet-stream\r\nTransfer-Encoding: chunked\r\nExpect: 100-continue\r\nConnection: close\r\n\r\n",
            test.address,
        );

        stream
            .get_mut()
            .write_all(request.as_bytes())
            .await
            .expect("send input headers");

        // Hyper sends Continue when upload polls the body, after claiming input.
        assert_eq!(
            headers(&mut stream)
                .await
                .expect("input registration handshake"),
            100
        );

        stream
    }

    async fn raw_output(test: &Loopback, id: &str) -> BufReader<TcpStream> {
        let mut stream = connect(test).await;
        let request = format!(
            "GET /runs/{id}/output HTTP/1.1\r\nHost: {}\r\nConnection: close\r\n\r\n",
            test.address,
        );

        stream
            .get_mut()
            .write_all(request.as_bytes())
            .await
            .expect("send output request");

        assert_eq!(
            headers(&mut stream)
                .await
                .expect("immediate output headers"),
            200
        );

        stream
    }

    async fn write_chunk(stream: &mut BufReader<TcpStream>, bytes: &[u8]) -> io::Result<()> {
        let size = format!("{:x}\r\n", bytes.len());
        let writer = stream.get_mut();

        writer.write_all(size.as_bytes()).await?;
        writer.write_all(bytes).await?;

        writer.write_all(b"\r\n").await
    }

    fn upload(mut stream: BufReader<TcpStream>, blocks: usize, suffix: &'static [u8]) -> Upload {
        let (started, start) = oneshot::channel();
        let (submitted, submit) = oneshot::channel();

        let task = tokio::spawn(async move {
            let bytes = block();

            write_chunk(&mut stream, &bytes).await?;

            let _ = started.send(());

            for _ in 1..blocks {
                write_chunk(&mut stream, &bytes).await?;
            }

            if !suffix.is_empty() {
                write_chunk(&mut stream, suffix).await?;
            }

            let _ = submitted.send(());

            stream.get_mut().write_all(b"0\r\n\r\n").await?;

            headers(&mut stream).await
        });

        Upload {
            started: start,
            submitted: submit,
            task,
        }
    }

    async fn drain(mut response: Response, expected: usize, allow_failure: bool) -> usize {
        let pattern = block();
        let mut seen = 0;

        loop {
            let chunk = match response.chunk().await {
                Ok(Some(chunk)) => chunk,

                Ok(None) => break,

                Err(_) if allow_failure => break,

                Err(error) => panic!("successful output stream failed: {error}"),
            };

            assert!(
                seen + chunk.len() <= expected,
                "output exceeds submitted fixture"
            );

            for (offset, byte) in chunk.iter().enumerate() {
                assert_eq!(*byte, pattern[(seen + offset) % pattern.len()]);
            }

            seen += chunk.len();
        }

        seen
    }

    async fn blocked_run(test: &Loopback) -> (String, BufReader<TcpStream>, Upload) {
        let id = test.create().await;
        let input = input_first(test, &id).await;
        let mut output = raw_output(test, &id).await;

        let mut upload = upload(input, BLOCKS, b"");

        (&mut upload.started)
            .await
            .expect("producer submitted its first block");

        let mut first = [0];
        output
            .read_exact(&mut first)
            .await
            .expect("observe real output body data");

        assert!(
            timeout(BACKPRESSURE_WINDOW, &mut upload.submitted)
                .await
                .is_err(),
            "a non-reading output peer must backpressure the input producer",
        );
        assert!(test.watch(&id).completion.borrow().is_none());

        test.busy().await;

        assert_eq!(
            std::fs::read_dir(test.scratch.path())
                .expect("inspect active scratch")
                .count(),
            1
        );

        (id, output, upload)
    }

    async fn cancelled_upload(upload: Upload) {
        let result = upload.task.await.expect("join cancelled upload producer");

        match result {
            Ok(status) => assert_eq!(status, 400),

            Err(error) => assert!(
                matches!(
                    error.kind(),
                    io::ErrorKind::BrokenPipe
                        | io::ErrorKind::ConnectionReset
                        | io::ErrorKind::UnexpectedEof
                        | io::ErrorKind::ConnectionAborted
                ),
                "unexpected upload transport error: {error}",
            ),
        }
    }

    #[tokio::test]
    async fn loopback_output_head_does_not_claim_or_cancel_the_run() {
        bounded(async {
            let test = Loopback::start();
            let id = test.create().await;
            let waiting = test.status_bytes(&id).await;
            let response = test
                .client
                .head(format!("{}/runs/{id}/output", test.base))
                .send()
                .await
                .expect("probe output headers without claiming the stream");

            assert_eq!(response.status(), 405);
            assert_eq!(response.headers()["allow"], "GET");
            assert_eq!(test.status_bytes(&id).await, waiting);
            assert!(
                test.watch(&id).control.check().is_ok(),
                "a rejected header probe must not cancel the waiting run"
            );

            let output = test.output(&id).await;
            let response = test
                .client
                .put(format!("{}/runs/{id}/input", test.base))
                .header("content-type", "application/octet-stream")
                .body(block())
                .send()
                .await
                .expect("upload after rejected HEAD probe");

            assert_eq!(response.status(), 204);
            assert_eq!(drain(output, block().len(), false).await, block().len());

            let status = test.terminal(&id, "completed", 409).await;

            assert_eq!(status["report"]["complete"], true);

            test.stop().await;
        })
        .await;
    }

    #[tokio::test]
    async fn loopback_output_first_streams_and_completes() {
        bounded(async {
            let test = Loopback::start();
            let id = test.create().await;
            let output = test.output(&id).await;

            let duplicate = test
                .client
                .get(format!("{}/runs/{id}/output", test.base))
                .send()
                .await
                .expect("reject duplicate waiting output claim");

            assert_eq!(duplicate.status(), 409);

            test.busy().await;

            let response = test
                .client
                .put(format!("{}/runs/{id}/input", test.base))
                .header("content-type", "application/octet-stream")
                .body(block())
                .send()
                .await
                .expect("upload FASTQ");

            assert_eq!(response.status(), 204);
            assert_eq!(drain(output, block().len(), false).await, block().len());

            let status = test.terminal(&id, "completed", 409).await;

            assert_eq!(status["report"]["complete"], true);

            test.stop().await;
        })
        .await;
    }

    #[tokio::test]
    async fn loopback_input_first_backpressures_then_streams_concurrent_upload_and_download() {
        bounded(async {
            let test = Loopback::start();
            let id = test.create().await;
            let input = input_first(&test, &id).await;

            let mut upload = upload(input, BLOCKS, b"");

            upload
                .started
                .await
                .expect("producer submitted first block");

            assert!(
                timeout(BACKPRESSURE_WINDOW, &mut upload.submitted)
                    .await
                    .is_err()
            );

            test.busy().await;

            let output = test.output(&id).await;
            let expected = block().len() * BLOCKS;
            let (seen, response) = tokio::join!(drain(output, expected, false), upload.task);

            assert_eq!(seen, expected);
            assert_eq!(
                response
                    .expect("join upload")
                    .expect("upload HTTP response"),
                204
            );

            let status = test.terminal(&id, "completed", 409).await;

            assert_eq!(status["report"]["complete"], true);
            assert_eq!(status["report"]["summary"]["reads_seen"], 16 * BLOCKS);
            assert_eq!(status["report"]["summary"]["reads_emitted"], 16 * BLOCKS);

            let _next = test.create().await;

            test.stop().await;
        })
        .await;
    }

    #[tokio::test]
    async fn loopback_waiting_output_disconnect_cancels_and_releases_admission() {
        bounded(async {
            let test = Loopback::start();
            let id = test.create().await;
            let output = raw_output(&test, &id).await;
            let mut watch = test.watch(&id);

            test.busy().await;

            // Dropping the actual TCP connection, not the registry control, triggers cancellation.
            drop(output);

            let done = completion(&mut watch.completion)
                .await
                .expect("waiting disconnect completes");

            assert_eq!(done.phase, Phase::Cancelled);

            let status = test.terminal(&id, "cancelled", 409).await;

            assert_eq!(status["error"]["code"], "cancelled");
            assert!(status["report"].is_null());

            let _next = test.create().await;

            test.stop().await;
        })
        .await;
    }

    #[tokio::test]
    async fn loopback_running_blocked_output_disconnect_cancels_and_cleans_scratch() {
        bounded(async {
            let test = Loopback::start();
            let (id, output, upload) = blocked_run(&test).await;

            drop(output);

            let status = test.terminal(&id, "cancelled", 409).await;

            assert_eq!(status["error"]["code"], "cancelled");
            assert_eq!(status["report"]["complete"], false);

            cancelled_upload(upload).await;

            let _next = test.create().await;

            test.stop().await;
        })
        .await;
    }

    #[tokio::test]
    async fn loopback_late_malformed_input_retains_partial_report_and_terminal_status() {
        bounded(async {
            let test = Loopback::start();
            let id = test.create().await;
            let input = input_first(&test, &id).await;
            let output = test.output(&id).await;

            let upload = upload(input, 16, b"@bad\nACGT\n+\nI\n");

            let (seen, response) =
                tokio::join!(drain(output, block().len() * 16, true), upload.task);

            assert!(seen > 0);
            assert_eq!(
                response
                    .expect("join malformed upload")
                    .expect("read failure response"),
                422
            );

            let status = test.terminal(&id, "failed", 409).await;

            assert_eq!(status["error"]["code"], "malformed_input");
            assert_eq!(status["report"]["complete"], false);
            assert!(
                status["report"]["summary"]["reads_seen"]
                    .as_u64()
                    .expect("partial reads")
                    > 0
            );
            assert!(
                status["report"]["summary"]["reads_emitted"]
                    .as_u64()
                    .expect("partial output")
                    > 0
            );

            let _next = test.create().await;

            test.stop().await;
        })
        .await;
    }

    #[tokio::test]
    async fn loopback_cleanup_failure_pins_admission_and_retains_immutable_terminal_status() {
        bounded(async {
            let test = Loopback::start();
            let (id, output, upload) = blocked_run(&test).await;
            let mut watch = test.watch(&id);

            let original = std::fs::read_dir(test.scratch.path())
                .expect("inspect active scratch")
                .next()
                .expect("active scratch entry")
                .expect("read scratch entry")
                .path();
            let displaced = test.scratch.path().join("displaced-worker-scratch");

            // Replacing the owned scratch pathname with a file makes remove_dir_all
            // fail deterministically, without root-sensitive permission assumptions.
            std::fs::rename(&original, &displaced).expect("displace active scratch directory");
            std::fs::write(&original, b"not a directory").expect("replace scratch pathname");

            drop(output);

            let done = completion(&mut watch.completion)
                .await
                .expect("cleanup failure is published");

            assert_eq!(done.phase, Phase::Failed);
            assert_eq!(
                done.cleanup_error.expect("retain cleanup failure").code,
                "cleanup_failed"
            );
            assert!(original.is_file());
            assert!(displaced.is_dir());

            let first = test.status_bytes(&id).await;
            let status: Value =
                serde_json::from_slice(&first).expect("parse cleanup failure status");

            assert_eq!(status["state"], "failed");
            assert_eq!(status["cleanup_error"]["code"], "cleanup_failed");

            test.busy().await;

            cancelled_upload(upload).await;

            // Manual artifact repair is not a successful registry cleanup transition.
            std::fs::remove_file(&original).expect("remove substituted scratch file");
            std::fs::remove_dir_all(&displaced).expect("remove displaced scratch directory");

            test.busy().await;

            assert_eq!(test.status_bytes(&id).await, first);
            assert_eq!(
                test.app
                    .shutdown()
                    .await
                    .expect_err("shutdown reports retained cleanup failure")
                    .code,
                "cleanup_failed",
            );

            test.stop_listener().await;
        })
        .await;
    }

    #[tokio::test]
    async fn loopback_shutdown_waiting_publishes_completion_and_keeps_admission_closed() {
        bounded(async {
            let test = Loopback::start();
            let id = test.create().await;
            let output = raw_output(&test, &id).await;
            let mut watch = test.watch(&id);

            test.app.shutdown().await.expect("shutdown waiting run");

            let done = completion(&mut watch.completion)
                .await
                .expect("waiting shutdown completes");

            assert_eq!(done.phase, Phase::Cancelled);

            test.terminal(&id, "cancelled", 503).await;
            test.busy().await;

            drop(output);

            test.stop().await;
        })
        .await;
    }

    #[tokio::test]
    async fn loopback_shutdown_running_publishes_completion_after_scratch_cleanup() {
        bounded(async {
            let test = Loopback::start();
            let (id, output, upload) = blocked_run(&test).await;
            let mut watch = test.watch(&id);

            test.app
                .shutdown()
                .await
                .expect("shutdown blocked running run");

            let done = completion(&mut watch.completion)
                .await
                .expect("running shutdown completes");

            assert_eq!(done.phase, Phase::Cancelled);

            test.terminal(&id, "cancelled", 503).await;
            test.busy().await;

            drop(output);

            cancelled_upload(upload).await;

            test.stop().await;
        })
        .await;
    }
}
