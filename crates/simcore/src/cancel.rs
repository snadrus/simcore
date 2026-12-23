// SPDX-License-Identifier: MIT OR Apache-2.0

//! Cooperative cancellation for long FEA, BVH, and sweep loops.
//!
//! A token is an `Arc<AtomicBool>`. Checking it does not change numeric
//! results: an uncancelled solve follows the same index order as before.

#[cfg(test)]
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use crate::error::{SimError, SimResult};

/// Shared cancellation flag. Clone to observe the same token from another thread.
#[derive(Clone, Debug)]
pub struct CancelToken {
    flag: Arc<AtomicBool>,
    /// Test-only countdown. After this many successful checks, later checks cancel.
    #[cfg(test)]
    checks_before_cancel: Option<Arc<AtomicUsize>>,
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
            #[cfg(test)]
            checks_before_cancel: None,
        }
    }

    /// Token that is never cancelled. Used by the uncancellable entry points.
    pub fn never() -> &'static CancelToken {
        static NEVER: OnceLock<CancelToken> = OnceLock::new();
        NEVER.get_or_init(CancelToken::new)
    }

    /// Cancel after `n` successful [`check`] calls. Used by mid-solve tests.
    #[cfg(test)]
    pub fn cancel_after_checks(n: usize) -> Self {
        Self {
            flag: Arc::new(AtomicBool::new(false)),
            checks_before_cancel: Some(Arc::new(AtomicUsize::new(n))),
        }
    }

    pub fn cancel(&self) {
        self.flag.store(true, Ordering::SeqCst);
    }

    pub fn is_canceled(&self) -> bool {
        self.flag.load(Ordering::SeqCst)
    }

    pub fn check(&self) -> SimResult<()> {
        #[cfg(test)]
        if let Some(counter) = &self.checks_before_cancel {
            loop {
                let current = counter.load(Ordering::SeqCst);
                if current == 0 {
                    self.cancel();
                    break;
                }
                if counter
                    .compare_exchange(current, current - 1, Ordering::SeqCst, Ordering::SeqCst)
                    .is_ok()
                {
                    break;
                }
            }
        }
        if self.is_canceled() {
            Err(SimError::canceled())
        } else {
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cancel_after_checks_trips_inside_the_loop() {
        let token = CancelToken::cancel_after_checks(3);
        assert!(token.check().is_ok());
        assert!(token.check().is_ok());
        assert!(token.check().is_ok());
        let err = token.check().unwrap_err();
        assert!(err.canceled);
        assert!(token.is_canceled());
        let clone = token.clone();
        assert!(clone.check().unwrap_err().canceled);
    }

    #[test]
    fn cancel_twice_stays_canceled() {
        let token = CancelToken::new();
        token.cancel();
        token.cancel();
        assert!(token.is_canceled());
        assert!(token.check().unwrap_err().canceled);
    }
}
