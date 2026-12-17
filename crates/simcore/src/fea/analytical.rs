// SPDX-License-Identifier: MIT OR Apache-2.0

//! Closed-form beam, Lamé, and cutting-force models.
//!
//! Beam shear uses Cowper's coefficient k, with
//! `δ = P L³ / (3 E I) + P L / (k A G)`.

use serde::Serialize;

use crate::error::{SimError, SimResult};
use crate::units::{self, nzero};

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Section {
    pub area_mm2: f64,
    pub inertia_mm4: f64,
    pub outer_fiber_mm: f64,
    /// Cowper shear coefficient. Tip shear deflection is `P L / (k A G)`.
    pub shear_k: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Cantilever {
    pub deflection_bending_mm: f64,
    pub deflection_shear_mm: f64,
    pub deflection_mm: f64,
    pub root_bending_stress_mpa: f64,
    pub shear_modulus_mpa: f64,
}

pub fn rectangular_section(width_mm: f64, height_mm: f64, nu: f64) -> SimResult<Section> {
    let width_mm = units::require_positive("width_mm", width_mm)?;
    let height_mm = units::require_positive("height_mm", height_mm)?;
    let nu = poisson(nu)?;
    Ok(Section {
        area_mm2: width_mm * height_mm,
        inertia_mm4: width_mm * height_mm.powi(3) / 12.0,
        outer_fiber_mm: height_mm * 0.5,
        shear_k: 10.0 * (1.0 + nu) / (12.0 + 11.0 * nu),
    })
}

pub fn circular_section(diameter_mm: f64, nu: f64) -> SimResult<Section> {
    let diameter_mm = units::require_positive("diameter_mm", diameter_mm)?;
    let nu = poisson(nu)?;
    let radius = diameter_mm * 0.5;
    Ok(Section {
        area_mm2: std::f64::consts::PI * radius * radius,
        inertia_mm4: std::f64::consts::PI * diameter_mm.powi(4) / 64.0,
        outer_fiber_mm: radius,
        shear_k: 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu),
    })
}

pub fn cantilever_deflection(
    load_n: f64,
    length_mm: f64,
    youngs_mpa: f64,
    section: Section,
    nu: f64,
) -> SimResult<Cantilever> {
    let load_n = units::require_finite("load_n", load_n)?;
    let length_mm = units::require_positive("length_mm", length_mm)?;
    let youngs_mpa = units::require_positive("youngs_mpa", youngs_mpa)?;
    let nu = poisson(nu)?;
    if section.area_mm2 <= 0.0 || section.inertia_mm4 <= 0.0 || section.shear_k <= 0.0 {
        return Err(SimError::new("section properties must be positive"));
    }
    let g = youngs_mpa / (2.0 * (1.0 + nu));
    let bending = load_n * length_mm.powi(3) / (3.0 * youngs_mpa * section.inertia_mm4);
    let shear = load_n * length_mm / (section.shear_k * section.area_mm2 * g);
    let root = load_n * length_mm * section.outer_fiber_mm / section.inertia_mm4;
    Ok(Cantilever {
        deflection_bending_mm: nzero(bending),
        deflection_shear_mm: nzero(shear),
        deflection_mm: nzero(bending + shear),
        root_bending_stress_mpa: nzero(root.abs()),
        shear_modulus_mpa: nzero(g),
    })
}

/// Bending stress at `x_mm` from the built-in end and `y_mm` from the neutral axis.
pub fn bending_stress_mpa(
    load_n: f64,
    length_mm: f64,
    x_from_root_mm: f64,
    y_from_neutral_mm: f64,
    inertia_mm4: f64,
) -> SimResult<f64> {
    let load_n = units::require_finite("load_n", load_n)?;
    let length_mm = units::require_positive("length_mm", length_mm)?;
    let x = units::require_finite("x_from_root_mm", x_from_root_mm)?;
    let y = units::require_finite("y_from_neutral_mm", y_from_neutral_mm)?;
    let inertia = units::require_positive("inertia_mm4", inertia_mm4)?;
    if x < 0.0 || x > length_mm {
        return Err(SimError::new("x_from_root_mm is outside the beam"));
    }
    let moment = load_n * (length_mm - x);
    Ok(nzero(moment * y / inertia))
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct LameStress {
    pub radius_mm: f64,
    pub sigma_r_mpa: f64,
    pub sigma_theta_mpa: f64,
    pub sigma_z_open_mpa: f64,
    pub sigma_z_closed_mpa: f64,
    pub sigma_z_plane_strain_mpa: f64,
}

/// Internal pressure only. `sigma_r` is negative for positive pressure.
pub fn lame_stress(
    inner_r_mm: f64,
    outer_r_mm: f64,
    pressure_mpa: f64,
    radius_mm: f64,
    nu: f64,
) -> SimResult<LameStress> {
    let a = units::require_positive("inner_r_mm", inner_r_mm)?;
    let b = units::require_positive("outer_r_mm", outer_r_mm)?;
    let p = units::require_finite("pressure_mpa", pressure_mpa)?;
    let r = units::require_positive("radius_mm", radius_mm)?;
    let nu = poisson(nu)?;
    if b <= a {
        return Err(SimError::new("outer radius must exceed inner radius"));
    }
    if r + 1e-12 < a || r - 1e-12 > b {
        return Err(SimError::new("radius is outside the cylinder wall"));
    }
    let a2 = a * a;
    let b2 = b * b;
    let r2 = r * r;
    let factor = a2 * p / (b2 - a2);
    let sigma_r = factor * (1.0 - b2 / r2);
    let sigma_theta = factor * (1.0 + b2 / r2);
    Ok(LameStress {
        radius_mm: r,
        sigma_r_mpa: nzero(sigma_r),
        sigma_theta_mpa: nzero(sigma_theta),
        sigma_z_open_mpa: 0.0,
        sigma_z_closed_mpa: nzero(factor),
        sigma_z_plane_strain_mpa: nzero(nu * (sigma_r + sigma_theta)),
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct TurningCut {
    pub kc_mpa: f64,
    pub force_c_n: f64,
    pub power_w: f64,
    pub torque_n_mm: f64,
}

/// Kienzle turning cut at rake `rake_deg`. `kc = kc1.1 * h^(-mc) * (1 - 0.01 rake)`.
pub fn kienzle_turning(
    kc1_1_mpa: f64,
    mc: f64,
    chip_width_mm: f64,
    chip_thickness_mm: f64,
    rake_deg: f64,
    vc_m_per_min: f64,
    diameter_mm: f64,
) -> SimResult<TurningCut> {
    let kc1 = units::require_positive("kc1_1_mpa", kc1_1_mpa)?;
    let mc = units::require_finite("mc", mc)?;
    if mc <= 0.0 || mc >= 1.0 {
        return Err(SimError::new("mc must lie in (0, 1)"));
    }
    let b = units::require_positive("chip_width_mm", chip_width_mm)?;
    let h = units::require_positive("chip_thickness_mm", chip_thickness_mm)?;
    let rake = units::require_finite("rake_deg", rake_deg)?;
    let vc = units::require_positive("vc_m_per_min", vc_m_per_min)?;
    let diameter = units::require_positive("diameter_mm", diameter_mm)?;
    let rake_factor = 1.0 - 0.01 * rake;
    if rake_factor <= 0.0 {
        return Err(SimError::new("rake correction must stay positive"));
    }
    let kc = kc1 * h.powf(-mc) * rake_factor;
    let force = kc * b * h;
    Ok(TurningCut {
        kc_mpa: nzero(kc),
        force_c_n: nzero(force),
        power_w: nzero(force * vc / 60.0),
        torque_n_mm: nzero(force * diameter * 0.5),
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct MillingCut {
    pub mean_tangential_n: f64,
    pub mean_axial_n: f64,
    pub peak_lateral_n: f64,
    pub power_w: f64,
    pub torque_n_mm: f64,
    pub vc_m_per_min: f64,
    pub samples: u32,
}

/// Straight-tooth end mill, Altintas cutting coefficients, edge coefficients omitted.
///
/// Immersion is up-milling from φ = 0 to `acos(1 - 2 ae/D)`, or 0 to π for a slot.
/// φ follows the usual textbook transform:
/// `Fx = -Ft cos φ - Fr sin φ`, `Fy = Ft sin φ - Fr cos φ`.
/// The mean tangential force is the revolution average of the sum of tooth forces.
pub fn altintas_milling(
    kt_c_mpa: f64,
    kr_c_mpa: f64,
    ka_c_mpa: f64,
    diameter_mm: f64,
    flutes: u32,
    ap_mm: f64,
    ae_mm: f64,
    fz_mm: f64,
    rpm: f64,
    samples: u32,
) -> SimResult<MillingCut> {
    let kt = units::require_positive("kt_c_mpa", kt_c_mpa)?;
    let kr = units::require_finite("kr_c_mpa", kr_c_mpa)?;
    let ka = units::require_finite("ka_c_mpa", ka_c_mpa)?;
    let diameter = units::require_positive("diameter_mm", diameter_mm)?;
    if flutes == 0 {
        return Err(SimError::new("flutes must be >= 1"));
    }
    let ap = units::require_positive("ap_mm", ap_mm)?;
    let ae = units::require_positive("ae_mm", ae_mm)?;
    let fz = units::require_positive("fz_mm", fz_mm)?;
    let rpm = units::require_positive("rpm", rpm)?;
    if samples < 16 {
        return Err(SimError::new(
            "milling quadrature needs at least 16 samples",
        ));
    }
    if ae - diameter > 1e-9 {
        return Err(SimError::new(
            "radial depth cannot exceed the tool diameter",
        ));
    }
    let phi_ex = if diameter - ae <= 1e-9 {
        std::f64::consts::PI
    } else {
        let arg = (1.0 - 2.0 * ae / diameter).clamp(-1.0, 1.0);
        arg.acos()
    };
    let dphi = std::f64::consts::TAU / (samples as f64);
    let pitch = std::f64::consts::TAU / (flutes as f64);
    let mut sum_ft = 0.0;
    let mut sum_fa = 0.0;
    let mut peak: f64 = 0.0;
    for k in 0..samples {
        let phi0 = (k as f64 + 0.5) * dphi;
        let mut fx = 0.0;
        let mut fy = 0.0;
        let mut ft_sum = 0.0;
        let mut fa_sum = 0.0;
        for flute in 0..flutes {
            let phi = (phi0 + flute as f64 * pitch).rem_euclid(std::f64::consts::TAU);
            if phi > phi_ex {
                continue;
            }
            let h = fz * phi.sin();
            if h <= 0.0 {
                continue;
            }
            let ft = kt * ap * h;
            let fr = kr * ap * h;
            let fa = ka * ap * h;
            ft_sum += ft;
            fa_sum += fa;
            let (s, c) = phi.sin_cos();
            fx += -ft * c - fr * s;
            fy += ft * s - fr * c;
        }
        sum_ft += ft_sum;
        sum_fa += fa_sum;
        peak = peak.max((fx * fx + fy * fy).sqrt());
    }
    let mean_ft = sum_ft / (samples as f64);
    let mean_fa = sum_fa / (samples as f64);
    let vc = std::f64::consts::PI * diameter * rpm / 1000.0;
    Ok(MillingCut {
        mean_tangential_n: nzero(mean_ft),
        mean_axial_n: nzero(mean_fa),
        peak_lateral_n: nzero(peak),
        power_w: nzero(mean_ft * vc / 60.0),
        torque_n_mm: nzero(mean_ft * diameter * 0.5),
        vc_m_per_min: nzero(vc),
        samples,
    })
}

/// Closed-form revolution average of tangential force for a one-flute slot.
pub fn slot_one_flute_mean_tangential(kt_c_mpa: f64, ap_mm: f64, fz_mm: f64) -> SimResult<f64> {
    let kt = units::require_positive("kt_c_mpa", kt_c_mpa)?;
    let ap = units::require_positive("ap_mm", ap_mm)?;
    let fz = units::require_positive("fz_mm", fz_mm)?;
    Ok(kt * ap * fz / std::f64::consts::PI)
}

fn poisson(nu: f64) -> SimResult<f64> {
    let nu = units::require_finite("poissons_ratio", nu)?;
    if nu <= -1.0 || nu >= 0.5 {
        Err(SimError::new("poissons_ratio must lie in (-1, 0.5)"))
    } else {
        Ok(nu)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rectangular_cantilever_has_a_known_bending_value() {
        // I = 10 * 10^3 / 12 = 2500/3. δ_b = 100 * 100^3 / (3 * 200000 * 2500/3) = 0.2.
        let section = rectangular_section(10.0, 10.0, 0.0).unwrap();
        let beam = cantilever_deflection(100.0, 100.0, 200_000.0, section, 0.0).unwrap();
        assert!((beam.deflection_bending_mm - 0.2).abs() < 1e-12);
        assert!((beam.root_bending_stress_mpa - 60.0).abs() < 1e-9);
        // nu = 0 suppresses shear via infinite G? nu=0 gives G = E/2, shear is small but not zero.
        assert!(beam.deflection_shear_mm > 0.0);
        assert!(beam.deflection_shear_mm < 0.01 * beam.deflection_bending_mm);
    }

    #[test]
    fn kienzle_matches_the_combined_power_law() {
        let cut = kienzle_turning(800.0, 0.25, 2.0, 0.1, 0.0, 300.0, 10.0).unwrap();
        let expected = 800.0 * 0.1_f64.powf(0.75) * 2.0;
        assert!((cut.force_c_n - expected).abs() / expected < 1e-12);
        assert!((cut.power_w - expected * 300.0 / 60.0).abs() < 1e-9);
        assert!((cut.torque_n_mm - expected * 5.0).abs() < 1e-9);
    }

    #[test]
    fn slot_average_matches_the_integral() {
        let kt = 1000.0;
        let ap = 4.0;
        let fz = 0.08;
        let numerical =
            altintas_milling(kt, 300.0, 200.0, 10.0, 1, ap, 10.0, fz, 1000.0, 720).unwrap();
        let analytical = slot_one_flute_mean_tangential(kt, ap, fz).unwrap();
        let rel = (numerical.mean_tangential_n - analytical).abs() / analytical;
        assert!(
            rel < 1e-4,
            "rel {rel} num {} ana {analytical}",
            numerical.mean_tangential_n
        );
    }

    #[test]
    fn lame_inner_hoop_is_the_textbook_value() {
        // a=10, b=20, p=50 → σ_θ(a) = 50 * (100+400)/(400-100) = 83.333...
        let s = lame_stress(10.0, 20.0, 50.0, 10.0, 0.3).unwrap();
        assert!((s.sigma_theta_mpa - 50.0 * 500.0 / 300.0).abs() < 1e-9);
        assert!((s.sigma_r_mpa + 50.0).abs() < 1e-9);
        assert!(
            (s.sigma_z_plane_strain_mpa - 0.3 * (s.sigma_r_mpa + s.sigma_theta_mpa)).abs() < 1e-9
        );
    }
}
