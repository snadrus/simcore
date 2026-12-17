// SPDX-License-Identifier: MIT OR Apache-2.0

//! Canonical JSON. `serde_json::Map` is a `BTreeMap`, so object keys are sorted.

use serde_json::{Number, Value};

use crate::error::{SimError, SimResult};
use crate::units::nzero;

pub fn sanitize(value: &mut Value) -> SimResult<()> {
    match value {
        Value::Number(n) => {
            if let Some(f) = n.as_f64() {
                if !f.is_finite() {
                    return Err(SimError::new("JSON result contains a non-finite number"));
                }
                if f == 0.0 {
                    // Collapse 0.0 and -0.0. Integer zero stays `0`.
                    *value = Value::Number(Number::from(0));
                } else if n.is_f64() {
                    *n = Number::from_f64(nzero(f)).expect("finite f64");
                }
            }
        }
        Value::Array(items) => {
            for item in items {
                sanitize(item)?;
            }
        }
        Value::Object(map) => {
            for item in map.values_mut() {
                sanitize(item)?;
            }
        }
        _ => {}
    }
    Ok(())
}

pub fn to_canonical(value: &Value) -> SimResult<String> {
    let mut copy = value.clone();
    sanitize(&mut copy)?;
    serde_json::to_string(&copy).map_err(|err| SimError::new(format!("json serialize: {err}")))
}

pub fn to_pretty(value: &Value) -> SimResult<String> {
    let mut copy = value.clone();
    sanitize(&mut copy)?;
    serde_json::to_string_pretty(&copy)
        .map_err(|err| SimError::new(format!("json serialize: {err}")))
}
