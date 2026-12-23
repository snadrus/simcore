// SPDX-License-Identifier: MIT OR Apache-2.0

//! Cooperative cancellation for long FEA, BVH, and sweep loops.
//!
//! A token is an `Arc<AtomicBool>`. Checking it does not change numeric
//! results: an uncancelled solve follows the same index order as before.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use crate::error::{SimError, SimResult};

/// Shared cancellation flag. Clone to observe the same token from another thread.
#[derive(Clone, Debug)]
pub struct CancelToken {
    flag: Arc<AtomicBool>,
}

impl Default for CancelToken {
    fn default() -> Self {
        Self::new()
    }
}

impl CancelToken {
    pub fn new() -> Self {
        Self {
            flag: Arc::new(AtomicBool::new(false)),
        }
    }

    /// Token that is never cancelled. Used by the uncancellable entry points.
    pub fn never() -> &'static CancelToken {
        static NEVER: OnceLock<CancelToken> = OnceLock::new();
        NEVER.get_or_init(CancelToken::new)
    }

    pub fn cancel(&self) {
        self.flag.store(true, Ordering::SeqCst);
    }

    pub fn is_canceled(&self) -> bool {
        self.flag.load(Ordering::SeqCst)
    }

    pub fn check(&self) -> SimResult<()> {
        if self.is_canceled() {
            Err(SimError::canceled())
        } else {
            Ok(())
        }
    }
}
