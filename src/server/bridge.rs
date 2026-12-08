//! Bounded synchronous-worker transport and output disconnect tracking.

use std::{
    future::Future,
    io,
    pin::Pin,
    task::{Context, Poll},
    time::Duration,
};

use futures_util::Stream;
use tokio::{
    io::{AsyncRead, AsyncWrite, DuplexStream, ReadBuf},
    time::{Instant, Sleep},
};
use tokio_util::io::ReaderStream;

use crate::control::RunControl;

const OUTPUT_CHUNK_BYTES: usize = 64 * 1024;

type Cancellation = Pin<Box<dyn Future<Output = ()> + Send>>;

fn cancellation(control: &RunControl) -> Cancellation {
    let control = control.clone();
    Box::pin(async move { control.cancelled().await })
}

fn cancelled_error() -> io::Error {
    io::Error::new(io::ErrorKind::ConnectionAborted, "run cancelled")
}

/// A worker endpoint. Use one instance exclusively for input reads or output writes.
///
/// Construct inside a Tokio runtime, then wrap in `SyncIoBridge` on the worker.
/// The stall clock runs only while the current endpoint operation is pending.
/// The caller must not abandon a pending operation and reuse the endpoint later.
pub(super) struct WorkerBridge {
    inner: DuplexStream,
    control: RunControl,
    cancelled: Cancellation,
    timer: Pin<Box<Sleep>>,
    stall: Duration,
    armed: bool,
    failed: Option<(io::ErrorKind, String)>,
}

impl WorkerBridge {
    pub(super) fn new(inner: DuplexStream, control: RunControl, stall: Duration) -> Self {
        Self {
            inner,
            cancelled: cancellation(&control),
            control,
            timer: Box::pin(tokio::time::sleep(stall)),
            stall,
            armed: false,
            failed: None,
        }
    }

    fn fail(&mut self, error: io::Error) -> io::Error {
        self.armed = false;

        if error.kind() != io::ErrorKind::Interrupted && self.failed.is_none() {
            self.failed = Some((error.kind(), error.to_string()));
        }

        error
    }

    fn complete<T>(&mut self, result: io::Result<T>) -> Poll<io::Result<T>> {
        self.armed = false;
        Poll::Ready(result.map_err(|error| self.fail(error)))
    }

    fn check_cancelled(&mut self, cx: &mut Context<'_>) -> io::Result<()> {
        if let Some((kind, message)) = &self.failed {
            return Err(io::Error::new(*kind, message.clone()));
        }

        if self.control.check().is_err() || self.cancelled.as_mut().poll(cx).is_ready() {
            return Err(self.fail(cancelled_error()));
        }

        Ok(())
    }

    fn pending(&mut self, cx: &mut Context<'_>) -> Poll<io::Result<()>> {
        if !self.armed {
            self.timer.as_mut().reset(Instant::now() + self.stall);
            self.armed = true;
        }

        if self.timer.as_mut().poll(cx).is_ready() {
            let error = io::Error::new(io::ErrorKind::TimedOut, "I/O stalled");
            return Poll::Ready(Err(self.fail(error)));
        }

        Poll::Pending
    }
}

impl AsyncRead for WorkerBridge {
    fn poll_read(
        mut self: Pin<&mut Self>,
        cx: &mut Context<'_>,
        buf: &mut ReadBuf<'_>,
    ) -> Poll<io::Result<()>> {
        self.check_cancelled(cx)?;

        match Pin::new(&mut self.inner).poll_read(cx, buf) {
            Poll::Ready(result) => self.complete(result),
            Poll::Pending => self.pending(cx),
        }
    }
}

impl AsyncWrite for WorkerBridge {
    fn poll_write(
        mut self: Pin<&mut Self>,
        cx: &mut Context<'_>,
        buf: &[u8],
    ) -> Poll<io::Result<usize>> {
        self.check_cancelled(cx)?;

        match Pin::new(&mut self.inner).poll_write(cx, buf) {
            Poll::Ready(result) => self.complete(result),
            Poll::Pending => match self.pending(cx) {
                Poll::Pending => Poll::Pending,
                Poll::Ready(Err(error)) => Poll::Ready(Err(error)),
                Poll::Ready(Ok(())) => unreachable!("pending only returns a timeout or Pending"),
            },
        }
    }

    fn poll_flush(mut self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<io::Result<()>> {
        self.check_cancelled(cx)?;

        match Pin::new(&mut self.inner).poll_flush(cx) {
            Poll::Ready(result) => self.complete(result),
            Poll::Pending => self.pending(cx),
        }
    }

    fn poll_shutdown(mut self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<io::Result<()>> {
        self.check_cancelled(cx)?;

        match Pin::new(&mut self.inner).poll_shutdown(cx) {
            Poll::Ready(result) => self.complete(result),
            Poll::Pending => self.pending(cx),
        }
    }
}

/// Response stream that requests cancellation if it fails or is dropped before EOF.
pub(super) struct GuardedOutput {
    inner: ReaderStream<DuplexStream>,
    control: RunControl,
    cancelled: Cancellation,
    armed: bool,
    finished: bool,
}

impl GuardedOutput {
    pub(super) fn new(inner: DuplexStream, control: RunControl) -> Self {
        Self {
            inner: ReaderStream::with_capacity(inner, OUTPUT_CHUNK_BYTES),
            cancelled: cancellation(&control),
            control,
            armed: true,
            finished: false,
        }
    }
}

impl Stream for GuardedOutput {
    type Item = io::Result<axum::body::Bytes>;

    fn poll_next(mut self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<Option<Self::Item>> {
        if self.finished {
            return Poll::Ready(None);
        }

        if self.control.check().is_err() || self.cancelled.as_mut().poll(cx).is_ready() {
            self.finished = true;
            return Poll::Ready(Some(Err(cancelled_error())));
        }

        match Pin::new(&mut self.inner).poll_next(cx) {
            Poll::Ready(None) => {
                self.armed = false;
                self.finished = true;
                Poll::Ready(None)
            }
            Poll::Ready(Some(Err(error))) => {
                self.control.cancel();
                self.finished = true;
                Poll::Ready(Some(Err(error)))
            }
            other => other,
        }
    }
}

impl Drop for GuardedOutput {
    fn drop(&mut self) {
        if self.armed {
            self.control.cancel();
        }
    }
}

#[cfg(test)]
mod tests {
    use std::{io, task::Poll, time::Duration};

    use futures_util::{StreamExt, poll};
    use tokio::{
        io::{AsyncReadExt, AsyncWriteExt, duplex},
        time::{advance, pause},
    };

    use super::{GuardedOutput, WorkerBridge};
    use crate::control::RunControl;

    const STALL: Duration = Duration::from_secs(10);

    #[tokio::test]
    async fn cancellation_wakes_pending_read_without_peer_drop() -> io::Result<()> {
        pause();
        let (inner, _peer) = duplex(8);
        let control = RunControl::cancellable();
        let mut bridge = WorkerBridge::new(inner, control.clone(), STALL);
        let mut buf = [0; 1];
        let mut read = Box::pin(bridge.read(&mut buf));

        assert!(poll!(read.as_mut()).is_pending());
        control.cancel();

        assert_eq!(
            read.await.err().map(|error| error.kind()),
            Some(io::ErrorKind::ConnectionAborted)
        );
        Ok(())
    }

    #[tokio::test]
    async fn cancellation_wakes_pending_write_without_peer_drop() -> io::Result<()> {
        pause();
        let (inner, _peer) = duplex(1);
        let control = RunControl::cancellable();
        let mut bridge = WorkerBridge::new(inner, control.clone(), STALL);
        bridge.write_all(b"a").await?;
        let mut write = Box::pin(bridge.write(b"b"));

        assert!(poll!(write.as_mut()).is_pending());
        control.cancel();

        assert_eq!(
            write.await.err().map(|error| error.kind()),
            Some(io::ErrorKind::ConnectionAborted)
        );
        Ok(())
    }

    #[tokio::test]
    async fn stall_starts_only_with_pending_io_and_does_not_cancel() -> io::Result<()> {
        pause();
        let (inner, mut peer) = duplex(8);
        let control = RunControl::cancellable();
        let mut bridge = WorkerBridge::new(inner, control.clone(), STALL);

        advance(STALL * 2).await;
        peer.write_all(b"a").await?;
        let mut buf = [0; 1];
        assert_eq!(bridge.read(&mut buf).await?, 1);

        advance(STALL * 2).await;
        let mut read = Box::pin(bridge.read(&mut buf));
        assert!(poll!(read.as_mut()).is_pending());
        advance(STALL).await;
        assert_eq!(
            read.await.err().map(|error| error.kind()),
            Some(io::ErrorKind::TimedOut)
        );
        assert!(control.check().is_ok());

        Ok(())
    }

    #[tokio::test]
    async fn completed_pending_read_clears_stall_clock() -> io::Result<()> {
        pause();
        let (inner, mut peer) = duplex(8);
        let control = RunControl::cancellable();
        let mut bridge = WorkerBridge::new(inner, control, STALL);
        let mut buf = [0; 1];
        let mut first = Box::pin(bridge.read(&mut buf));

        assert!(poll!(first.as_mut()).is_pending());
        advance(STALL / 2).await;
        peer.write_all(b"a").await?;
        assert_eq!(first.await?, 1);

        advance(STALL * 2).await;
        let mut second = Box::pin(bridge.read(&mut buf));
        assert!(poll!(second.as_mut()).is_pending());
        advance(STALL / 2).await;
        peer.write_all(b"b").await?;
        assert_eq!(second.await?, 1);

        Ok(())
    }

    #[tokio::test]
    async fn stalled_write_times_out() -> io::Result<()> {
        pause();
        let (inner, _peer) = duplex(1);
        let control = RunControl::cancellable();
        let mut bridge = WorkerBridge::new(inner, control.clone(), STALL);
        bridge.write_all(b"a").await?;
        let mut write = Box::pin(bridge.write(b"b"));
        assert!(poll!(write.as_mut()).is_pending());
        advance(STALL).await;
        assert_eq!(
            write.await.err().map(|error| error.kind()),
            Some(io::ErrorKind::TimedOut)
        );
        assert!(control.check().is_ok());
        Ok(())
    }

    #[tokio::test]
    async fn timed_out_endpoints_fail_again_immediately() -> io::Result<()> {
        pause();
        let (inner, _peer) = duplex(1);
        let control = RunControl::cancellable();
        let mut writer = WorkerBridge::new(inner, control.clone(), STALL);
        writer.write_all(b"a").await?;
        let mut write = Box::pin(writer.write(b"b"));
        assert!(poll!(write.as_mut()).is_pending());
        advance(STALL).await;
        assert_eq!(
            write.await.err().map(|error| error.kind()),
            Some(io::ErrorKind::TimedOut)
        );

        let mut retry = Box::pin(writer.write(b"b"));
        assert!(
            matches!(poll!(retry.as_mut()), Poll::Ready(Err(error)) if error.kind() == io::ErrorKind::TimedOut)
        );
        drop(retry);
        let mut flush = Box::pin(writer.flush());
        assert!(
            matches!(poll!(flush.as_mut()), Poll::Ready(Err(error)) if error.kind() == io::ErrorKind::TimedOut)
        );
        assert!(control.check().is_ok());

        let (inner, _peer) = duplex(1);
        let mut reader = WorkerBridge::new(inner, control.clone(), STALL);
        let mut buf = [0; 1];
        let mut read = Box::pin(reader.read(&mut buf));
        assert!(poll!(read.as_mut()).is_pending());
        advance(STALL).await;
        assert_eq!(
            read.await.err().map(|error| error.kind()),
            Some(io::ErrorKind::TimedOut)
        );

        let mut retry = Box::pin(reader.read(&mut buf));
        assert!(
            matches!(poll!(retry.as_mut()), Poll::Ready(Err(error)) if error.kind() == io::ErrorKind::TimedOut)
        );
        assert!(control.check().is_ok());
        Ok(())
    }

    #[tokio::test]
    async fn peer_error_stays_primary_after_cancellation() {
        let (inner, peer) = duplex(1);
        let control = RunControl::cancellable();
        let mut writer = WorkerBridge::new(inner, control.clone(), STALL);
        drop(peer);
        assert_eq!(
            writer.write(b"a").await.err().map(|error| error.kind()),
            Some(io::ErrorKind::BrokenPipe)
        );
        control.cancel();
        assert_eq!(
            writer.write(b"b").await.err().map(|error| error.kind()),
            Some(io::ErrorKind::BrokenPipe)
        );
    }

    #[tokio::test]
    async fn output_guard_disarms_only_on_eof() {
        let (peer, inner) = duplex(8);
        let control = RunControl::cancellable();
        let mut output = GuardedOutput::new(inner, control.clone());

        drop(peer);
        assert!(output.next().await.is_none());
        drop(output);
        assert!(control.check().is_ok());
    }

    #[tokio::test]
    async fn never_polled_output_guard_cancels() {
        let (_peer, inner) = duplex(8);
        let control = RunControl::cancellable();
        drop(GuardedOutput::new(inner, control.clone()));
        assert!(control.check().is_err());
    }

    #[tokio::test]
    async fn cancellation_wakes_pending_output_stream() {
        let (_peer, inner) = duplex(8);
        let control = RunControl::cancellable();
        let mut output = GuardedOutput::new(inner, control.clone());
        let mut next = Box::pin(output.next());

        assert!(poll!(next.as_mut()).is_pending());
        control.cancel();
        let result = next.await;

        assert_eq!(
            result.and_then(Result::err).map(|error| error.kind()),
            Some(io::ErrorKind::ConnectionAborted)
        );
    }

    #[tokio::test]
    async fn output_wait_does_not_start_worker_stall_timer() -> io::Result<()> {
        pause();
        let (worker, reader) = duplex(8);
        let control = RunControl::cancellable();
        let mut worker = WorkerBridge::new(worker, control.clone(), STALL);
        let mut output = GuardedOutput::new(reader, control.clone());
        let mut next = Box::pin(output.next());
        assert!(poll!(next.as_mut()).is_pending());
        advance(STALL * 2).await;
        worker.write_all(b"a").await?;
        assert_eq!(next.await.transpose()?.as_deref(), Some(&b"a"[..]));
        drop(output);
        Ok(())
    }
}
