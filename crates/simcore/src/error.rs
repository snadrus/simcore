// SPDX-License-Identifier: MIT OR Apache-2.0

use std::fmt;

/// Recoverable simulation error. The message is deterministic for a given input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimError {
    pub message: String,
    pub canceled: bool,
}

impl SimError {
    pub fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
            canceled: false,
        }
    }

    pub fn canceled() -> Self {
        Self {
            message: "canceled".into(),
            canceled: true,
        }
    }
}

impl fmt::Display for SimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for SimError {}

pub type SimResult<T> = Result<T, SimError>;
