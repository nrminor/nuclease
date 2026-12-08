//! Cooperative execution cancellation, separate from scientific settings.

use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

#[cfg(feature = "server")]
use tokio_util::sync::CancellationToken;

use crate::error::{Result, RunError};

/// One execution's stop request; ordinary CLI runs need no shared allocation.
#[derive(Clone, Default)]
pub(crate) struct RunControl {
    state: Option<Arc<CancelState>>,
}

#[derive(Default)]
struct CancelState {
    requested: AtomicBool,

    #[cfg(feature = "server")]
    wake: CancellationToken,
}

impl RunControl {
    /// Create a control shared by a worker and its cancellation owner.
    #[cfg(any(feature = "server", test))]
    pub(crate) fn cancellable() -> Self {
        Self {
            state: Some(Arc::new(CancelState::default())),
        }
    }

    /// Request stopping and wake asynchronous I/O without publishing an error payload.
    #[cfg(any(feature = "server", test))]
    pub(crate) fn cancel(&self) {
        if let Some(state) = &self.state {
            state.requested.store(true, Ordering::Relaxed);

            #[cfg(feature = "server")]
            state.wake.cancel();
        }
    }

    /// Check at a cooperative boundary; never replace an already-returned failure.
    pub(crate) fn check(&self) -> Result<()> {
        if self
            .state
            .as_ref()
            .is_some_and(|state| state.requested.load(Ordering::Relaxed))
        {
            return Err(RunError::Cancelled);
        }

        Ok(())
    }

    /// Wait for cancellation without exposing an independently cancellable token.
    #[cfg(feature = "server")]
    pub(crate) async fn cancelled(&self) {
        match &self.state {
            Some(state) => state.wake.cancelled().await,
            None => std::future::pending().await,
        }
    }
}
