// SPDX-License-Identifier: MIT OR Apache-2.0

//! Engineering units used everywhere in simcore.
//!
//! | Quantity | Unit | Notes |
//! | --- | --- | --- |
//! | length | mm | meshes, stick-out, clearance |
//! | force | N | |
//! | stress, modulus, specific cutting force | MPa = N/mm² | |
//! | moment | N·mm | |
//! | density | g/cm³ on material cards | converted with [`density_tonne_per_mm3`] |
//! | mass | tonne | `F_N = mass_tonne * a_mm_s2` |
//! | acceleration | mm/s² | standard gravity is [`G_MM_S2`] |
//! | angle | degree on JSON boundaries | radians inside geometric kernels |
//! | power | W | `P = F_N * v_m_per_min / 60` |
//! | time | s | |

use crate::error::{SimError, SimResult};

pub const SCHEMA_VERSION: &str = "1.0.0";
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Standard gravity. 9.810 m/s² = 9810 mm/s².
pub const G_MM_S2: f64 = 9810.0;

/// 1 g/cm³ = 1e-9 tonne/mm³.
pub const DENSITY_SCALE_G_CM3_TO_TONNE_MM3: f64 = 1.0e-9;

pub fn density_tonne_per_mm3(density_g_cm3: f64) -> f64 {
    density_g_cm3 * DENSITY_SCALE_G_CM3_TO_TONNE_MM3
}

/// Weight of a homogeneous volume. Returns newtons.
pub fn weight_n(density_g_cm3: f64, volume_mm3: f64) -> f64 {
    density_tonne_per_mm3(density_g_cm3) * volume_mm3 * G_MM_S2
}

pub fn deg_to_rad(deg: f64) -> f64 {
    deg * std::f64::consts::PI / 180.0
}

pub fn rad_to_deg(rad: f64) -> f64 {
    rad * 180.0 / std::f64::consts::PI
}

/// Collapse `-0.0` to `+0.0` so repeated runs serialize identically.
pub fn nzero(x: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else {
        x
    }
}

pub fn require_finite(name: &str, x: f64) -> SimResult<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(SimError::new(format!("{name} must be finite")))
    }
}

pub fn require_positive(name: &str, x: f64) -> SimResult<f64> {
    let x = require_finite(name, x)?;
    if x > 0.0 {
        Ok(x)
    } else {
        Err(SimError::new(format!("{name} must be > 0")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn water_millimetre_weight_matches_si() {
        // 1 mm³ of water is 1e-6 kg and weighs 9.81e-6 N at g = 9.810 m/s².
        let w = weight_n(1.0, 1.0);
        assert!((w - 9.81e-6).abs() < 1e-18);
    }

    #[test]
    fn negative_zero_collapses() {
        assert_eq!(nzero(-0.0).to_bits(), 0.0f64.to_bits());
    }
}
