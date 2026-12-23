// SPDX-License-Identifier: MIT OR Apache-2.0

//! Deterministic mechanics core shared by SolidExpress and Millwright.
//!
//! Units are millimetres, newtons, and megapascals. JSON object keys are
//! sorted. Repeated solves on the same input are bit-identical.

#![forbid(unsafe_code)]

pub mod assembly;
pub mod cancel;
pub mod collision;
pub mod error;
pub mod fea;
pub mod jsonutil;
pub mod kinematics;
pub mod material;
pub mod oracle;
pub mod study;
pub mod units;

pub use cancel::CancelToken;
pub use error::{SimError, SimResult};
pub use units::{G_MM_S2, SCHEMA_VERSION, VERSION};
