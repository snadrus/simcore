// SPDX-License-Identifier: MIT OR Apache-2.0

//! Transversely isotropic 3D elasticity and Bond rotation.
//!
//! Voigt order matches [`super::solid`]: `[xx, yy, zz, xy, yz, zx]` with
//! engineering shear. Local Z is the print build normal. `R` maps local
//! print axes into world coordinates (`v_world = R * v_local`); column 2 is
//! the build normal in world space.
//!
//! Default transverse shear modulus, used when `g_xz_mpa` is omitted:
//! `G_xz = E_xy * E_z / (E_xy + E_z + 2 * nu_xz * E_z)`.
//! That expression recovers `E / (2 (1 + nu))` in the isotropic limit.
//!
//! Infill scaling (documented on every print-setup result):
//! `E_eff = E * phi^n` so the 6×6 stiffness scales by `phi^n`, and
//! `rho_eff = rho * phi`. Default `n = 1` is linear cellular scaling.
//! Gibson-Ashby open-cell foams use `n = 2`.

use serde_json::Value;

use crate::error::{SimError, SimResult};
use crate::units::{self, nzero};

/// Linear cellular / rule-of-mixtures exponent. Gibson-Ashby open-cell is 2.
pub const DEFAULT_INFILL_EXPONENT: f64 = 1.0;
/// Gibson-Ashby open-cell modulus exponent, `E / Es ~ (rho / rhos)^2`.
pub const GIBSON_ASHBY_OPEN_CELL_EXPONENT: f64 = 2.0;

const ORTHO_TOL: f64 = 1.0e-8;

/// Engineering constants of a transversely isotropic solid. Local Z is the
/// axis of rotational symmetry (the FDM build normal).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TransverseIso {
    pub e_xy_mpa: f64,
    pub e_z_mpa: f64,
    pub nu_xy: f64,
    pub nu_xz: f64,
    pub g_xy_mpa: f64,
    pub g_xz_mpa: f64,
}

impl TransverseIso {
    /// Poisson ratio `nu_zx` from reciprocity `nu_zx / E_z = nu_xz / E_xy`.
    pub fn nu_zx(self) -> f64 {
        self.nu_xz * self.e_z_mpa / self.e_xy_mpa
    }
}

/// Default `G_xz` used when the card and the study omit `g_xz_mpa`.
pub fn default_g_xz_mpa(e_xy_mpa: f64, e_z_mpa: f64, nu_xz: f64) -> SimResult<f64> {
    let denom = e_xy_mpa + e_z_mpa + 2.0 * nu_xz * e_z_mpa;
    if !(denom.is_finite() && denom > 0.0) {
        return Err(SimError::new(
            "default G_xz denominator E_xy + E_z + 2*nu_xz*E_z must be > 0",
        ));
    }
    Ok(e_xy_mpa * e_z_mpa / denom)
}

/// Validate TI constants and return a filled [`TransverseIso`].
pub fn transverse_iso(
    e_xy_mpa: f64,
    e_z_mpa: f64,
    nu_xy: f64,
    nu_xz: f64,
    g_xz_mpa: Option<f64>,
) -> SimResult<TransverseIso> {
    let e_xy_mpa = units::require_positive("E_xy", e_xy_mpa)?;
    let e_z_mpa = units::require_positive("E_z", e_z_mpa)?;
    let nu_xy = units::require_finite("nu_xy", nu_xy)?;
    let nu_xz = units::require_finite("nu_xz", nu_xz)?;
    if nu_xy.abs() >= 1.0 {
        return Err(SimError::new(
            "|nu_xy| must be < 1 for transversely isotropic elasticity",
        ));
    }
    let nu_zx = nu_xz * e_z_mpa / e_xy_mpa;
    let spd = 1.0 - nu_xy - 2.0 * nu_xz * nu_zx;
    if !(spd > 0.0) {
        return Err(SimError::new(
            "thermodynamically invalid Poisson ratios: 1 - nu_xy - 2*nu_xz*nu_zx must be > 0",
        ));
    }
    let g_xy_mpa = e_xy_mpa / (2.0 * (1.0 + nu_xy));
    if !(g_xy_mpa.is_finite() && g_xy_mpa > 0.0) {
        return Err(SimError::new("G_xy = E_xy / (2*(1+nu_xy)) must be > 0"));
    }
    let g_xz_mpa = match g_xz_mpa {
        Some(g) => units::require_positive("g_xz_mpa", g)?,
        None => default_g_xz_mpa(e_xy_mpa, e_z_mpa, nu_xz)?,
    };
    Ok(TransverseIso {
        e_xy_mpa,
        e_z_mpa,
        nu_xy,
        nu_xz,
        g_xy_mpa,
        g_xz_mpa,
    })
}

/// 6×6 compliance in local print coordinates, Voigt `[xx, yy, zz, xy, yz, zx]`.
pub fn compliance_local(ti: TransverseIso) -> [[f64; 6]; 6] {
    let mut c = [[0.0; 6]; 6];
    let inv_exy = 1.0 / ti.e_xy_mpa;
    let inv_ez = 1.0 / ti.e_z_mpa;
    c[0][0] = inv_exy;
    c[1][1] = inv_exy;
    c[2][2] = inv_ez;
    c[0][1] = -ti.nu_xy * inv_exy;
    c[1][0] = c[0][1];
    c[0][2] = -ti.nu_xz * inv_exy;
    c[2][0] = c[0][2];
    c[1][2] = -ti.nu_xz * inv_exy;
    c[2][1] = c[1][2];
    c[3][3] = 1.0 / ti.g_xy_mpa;
    c[4][4] = 1.0 / ti.g_xz_mpa;
    c[5][5] = 1.0 / ti.g_xz_mpa;
    c
}

/// 6×6 stiffness `D_local` from the TI compliance.
pub fn stiffness_local(ti: TransverseIso) -> SimResult<[[f64; 6]; 6]> {
    let c = compliance_local(ti);
    let d = invert_compliance(&c)?;
    require_spd(&d)?;
    Ok(d)
}

/// Isotropic Lamé stiffness, identical to the 0.3.0 `elastic_d` path.
pub fn stiffness_isotropic(e_mpa: f64, nu: f64) -> SimResult<[[f64; 6]; 6]> {
    let e = units::require_positive("youngs_modulus_mpa", e_mpa)?;
    let nu = units::require_finite("poissons_ratio", nu)?;
    if nu <= -1.0 || nu >= 0.5 {
        return Err(SimError::new("poissons_ratio must lie in (-1, 0.5)"));
    }
    let mu = e / (2.0 * (1.0 + nu));
    let lam = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mut d = [[0.0; 6]; 6];
    for i in 0..3 {
        for j in 0..3 {
            d[i][j] = lam;
        }
        d[i][i] += 2.0 * mu;
    }
    d[3][3] = mu;
    d[4][4] = mu;
    d[5][5] = mu;
    Ok(d)
}

/// Rotate `D_local` into world coordinates: `D_world = T_ε^T D_local T_ε`.
pub fn rotate_stiffness(d_local: &[[f64; 6]; 6], r: [[f64; 3]; 3]) -> [[f64; 6]; 6] {
    let t_eps = bond_strain(r);
    let mut dt = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            let mut s = 0.0;
            for k in 0..6 {
                s += d_local[i][k] * t_eps[k][j];
            }
            dt[i][j] = s;
        }
    }
    let mut d_world = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            let mut s = 0.0;
            for k in 0..6 {
                s += t_eps[k][i] * dt[k][j];
            }
            d_world[i][j] = nzero(s);
        }
    }
    d_world
}

/// Scale every stiffness entry by `phi^n`.
pub fn scale_stiffness(d: &[[f64; 6]; 6], phi: f64, exponent: f64) -> SimResult<[[f64; 6]; 6]> {
    let phi = require_phi(phi)?;
    let exponent = units::require_finite("infill_exponent", exponent)?;
    if exponent < 0.0 {
        return Err(SimError::new("infill_exponent must be >= 0"));
    }
    let factor = phi.powf(exponent);
    if !(factor.is_finite() && factor > 0.0) {
        return Err(SimError::new("infill scale phi^n must be finite and > 0"));
    }
    let mut out = *d;
    for row in &mut out {
        for v in row {
            *v = nzero(*v * factor);
        }
    }
    Ok(out)
}

pub fn require_phi(phi: f64) -> SimResult<f64> {
    let phi = units::require_finite("infill_fraction", phi)?;
    if phi > 0.0 && phi <= 1.0 {
        Ok(phi)
    } else {
        Err(SimError::new("infill fraction phi must lie in (0, 1]"))
    }
}

pub fn require_density_scale(phi: f64) -> SimResult<f64> {
    require_phi(phi)
}

/// Identity print orientation: local XYZ = world XYZ, build normal = +Z.
pub fn identity_rot() -> [[f64; 3]; 3] {
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
}

/// Parse `print_setup.rot` as a row-major 3×3 or a flat 9-vector.
pub fn parse_rot(value: &Value) -> SimResult<[[f64; 3]; 3]> {
    let r = if let Some(rows) = value.as_array() {
        if rows.len() == 9 && rows.iter().all(Value::is_number) {
            let mut flat = [0.0; 9];
            for (i, item) in rows.iter().enumerate() {
                flat[i] = item
                    .as_f64()
                    .ok_or_else(|| SimError::new("print_setup.rot entries must be numbers"))?;
            }
            [
                [flat[0], flat[1], flat[2]],
                [flat[3], flat[4], flat[5]],
                [flat[6], flat[7], flat[8]],
            ]
        } else if rows.len() == 3 {
            let mut r = [[0.0; 3]; 3];
            for i in 0..3 {
                let row = rows[i].as_array().ok_or_else(|| {
                    SimError::new("print_setup.rot must be a 3x3 matrix or a row-major 9-vector")
                })?;
                if row.len() != 3 {
                    return Err(SimError::new(
                        "print_setup.rot must be a 3x3 matrix or a row-major 9-vector",
                    ));
                }
                for j in 0..3 {
                    r[i][j] = row[j]
                        .as_f64()
                        .ok_or_else(|| SimError::new("print_setup.rot entries must be numbers"))?;
                }
            }
            r
        } else {
            return Err(SimError::new(
                "print_setup.rot must be a 3x3 matrix or a row-major 9-vector",
            ));
        }
    } else {
        return Err(SimError::new(
            "print_setup.rot must be a 3x3 matrix or a row-major 9-vector",
        ));
    };
    validate_rotation(r)?;
    Ok(r)
}

/// Require `R^T R ≈ I` and `det(R) ≈ +1`. Reflections are rejected.
pub fn validate_rotation(r: [[f64; 3]; 3]) -> SimResult<()> {
    for i in 0..3 {
        for j in 0..3 {
            units::require_finite("print_setup.rot", r[i][j])?;
        }
    }
    let mut rtr = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for k in 0..3 {
                s += r[k][i] * r[k][j];
            }
            rtr[i][j] = s;
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            let expect = if i == j { 1.0 } else { 0.0 };
            if (rtr[i][j] - expect).abs() > ORTHO_TOL {
                return Err(SimError::new(
                    "print_setup.rot must be orthonormal (R^T R ≈ I)",
                ));
            }
        }
    }
    let det = det3(r);
    if (det + 1.0).abs() <= 1.0e-6 {
        return Err(SimError::new(
            "print_setup.rot must be a proper rotation (det(R) ≈ +1); det(R) = -1 is a reflection",
        ));
    }
    if (det - 1.0).abs() > ORTHO_TOL {
        return Err(SimError::new(
            "print_setup.rot must be a proper rotation (det(R) ≈ +1)",
        ));
    }
    Ok(())
}

pub fn mat3_mul(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for k in 0..3 {
                s += a[i][k] * b[k][j];
            }
            c[i][j] = s;
        }
    }
    c
}

pub fn mat3_t(a: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    [
        [a[0][0], a[1][0], a[2][0]],
        [a[0][1], a[1][1], a[2][1]],
        [a[0][2], a[1][2], a[2][2]],
    ]
}

pub fn rotate_point(r: [[f64; 3]; 3], p: [f64; 3]) -> [f64; 3] {
    [
        r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2],
        r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2],
        r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2],
    ]
}

pub fn max_abs_diff(a: &[[f64; 6]; 6], b: &[[f64; 6]; 6]) -> f64 {
    let mut worst: f64 = 0.0;
    for i in 0..6 {
        for j in 0..6 {
            worst = worst.max((a[i][j] - b[i][j]).abs());
        }
    }
    worst
}

fn det3(r: [[f64; 3]; 3]) -> f64 {
    r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
}

/// Bond strain transformation `T_ε` with `ε_local = T_ε ε_world`.
/// Built from first principles so the Voigt order stays `[xx, yy, zz, xy, yz, zx]`.
fn bond_strain(r: [[f64; 3]; 3]) -> [[f64; 6]; 6] {
    let mut t = [[0.0; 6]; 6];
    for col in 0..6 {
        let mut eps_v = [0.0; 6];
        eps_v[col] = 1.0;
        let eps_w = voigt_to_strain(eps_v);
        let eps_l = rotate_strain_to_local(r, eps_w);
        let local = strain_to_voigt(eps_l);
        for row in 0..6 {
            t[row][col] = local[row];
        }
    }
    t
}

fn voigt_to_strain(v: [f64; 6]) -> [[f64; 3]; 3] {
    [
        [v[0], 0.5 * v[3], 0.5 * v[5]],
        [0.5 * v[3], v[1], 0.5 * v[4]],
        [0.5 * v[5], 0.5 * v[4], v[2]],
    ]
}

fn strain_to_voigt(e: [[f64; 3]; 3]) -> [f64; 6] {
    [
        e[0][0],
        e[1][1],
        e[2][2],
        2.0 * e[0][1],
        2.0 * e[1][2],
        2.0 * e[0][2],
    ]
}

fn rotate_strain_to_local(r: [[f64; 3]; 3], eps_world: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    // ε_local = R^T ε_world R
    mat3_mul(mat3_t(r), mat3_mul(eps_world, r))
}

fn invert_compliance(c: &[[f64; 6]; 6]) -> SimResult<[[f64; 6]; 6]> {
    let mut a = *c;
    let mut inv = [[0.0; 6]; 6];
    for i in 0..6 {
        inv[i][i] = 1.0;
    }
    for k in 0..6 {
        let mut pivot = k;
        let mut best = a[k][k].abs();
        for i in (k + 1)..6 {
            if a[i][k].abs() > best {
                best = a[i][k].abs();
                pivot = i;
            }
        }
        if best < 1.0e-18 {
            return Err(SimError::new(
                "transversely isotropic compliance is singular; check E, nu, and G",
            ));
        }
        if pivot != k {
            a.swap(k, pivot);
            inv.swap(k, pivot);
        }
        let diag = a[k][k];
        for j in 0..6 {
            a[k][j] /= diag;
            inv[k][j] /= diag;
        }
        for i in 0..6 {
            if i == k {
                continue;
            }
            let f = a[i][k];
            for j in 0..6 {
                a[i][j] -= f * a[k][j];
                inv[i][j] -= f * inv[k][j];
            }
        }
    }
    for row in &mut inv {
        for v in row {
            *v = nzero(*v);
        }
    }
    Ok(inv)
}

fn require_spd(d: &[[f64; 6]; 6]) -> SimResult<()> {
    // Cholesky: D must be symmetric positive-definite.
    let mut l = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..=i {
            let mut s = d[i][j];
            if (d[i][j] - d[j][i]).abs() > 1.0e-8 * d[i][j].abs().max(1.0) {
                return Err(SimError::new("stiffness matrix must be symmetric"));
            }
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if !(s > 0.0) {
                    return Err(SimError::new(
                        "stiffness matrix is not positive-definite; check E, nu, G, and phi",
                    ));
                }
                l[i][j] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Ok(())
}

/// Build world-frame D for one element.
pub fn world_stiffness(
    ti: TransverseIso,
    rot: [[f64; 3]; 3],
    phi: f64,
    exponent: f64,
) -> SimResult<[[f64; 6]; 6]> {
    let d_local = stiffness_local(ti)?;
    let d_world = rotate_stiffness(&d_local, rot);
    scale_stiffness(&d_world, phi, exponent)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn iso_from_e_nu(e: f64, nu: f64) -> TransverseIso {
        transverse_iso(e, e, nu, nu, None).unwrap()
    }

    #[test]
    fn isotropic_limit_matches_lame_stiffness() {
        let e = 210_000.0;
        let nu = 0.3;
        let ti = iso_from_e_nu(e, nu);
        let d_ti = stiffness_local(ti).unwrap();
        let d_iso = stiffness_isotropic(e, nu).unwrap();
        let err = max_abs_diff(&d_ti, &d_iso);
        assert!(err < 1e-9, "isotropic D mismatch {err}");
        // Relative to E.
        assert!(err / e < 1e-12, "isotropic D relative mismatch {}", err / e);
    }

    #[test]
    fn isotropic_limit_is_rotation_invariant() {
        let e = 70_000.0;
        let nu = 0.33;
        let d_iso = stiffness_isotropic(e, nu).unwrap();
        let ti = iso_from_e_nu(e, nu);
        let d_local = stiffness_local(ti).unwrap();
        let rotations = [
            identity_rot(),
            // 90 deg about Z
            [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
            // 90 deg about X: local Z -> world -Y? R columns: x=(1,0,0), y=(0,0,1), z=(0,-1,0)
            [[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]],
            arbitrary_rotation(),
        ];
        for r in rotations {
            validate_rotation(r).unwrap();
            let d_world = rotate_stiffness(&d_local, r);
            let err = max_abs_diff(&d_world, &d_iso);
            assert!(err / e < 1e-12, "rotated isotropic D mismatch {err}");
        }
    }

    fn arbitrary_rotation() -> [[f64; 3]; 3] {
        // Rodrigues rotation of 0.7 rad about axis (1, 2, 3).
        let axis = {
            let v = [1.0, 2.0, 3.0];
            let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2] as f64).sqrt();
            [v[0] / n, v[1] / n, v[2] / n]
        };
        let (s, c) = 0.7_f64.sin_cos();
        let t = 1.0 - c;
        let [x, y, z] = axis;
        [
            [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
            [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
            [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
        ]
    }

    #[test]
    fn pa_cf_uniaxial_moduli_match_card() {
        let ti = transverse_iso(3860.0, 2180.0, 0.39, 0.39, None).unwrap();
        let d = stiffness_local(ti).unwrap();
        let c = compliance_local(ti);
        // Uniaxial compliance: eps_xx = C11 * sig_xx => E = 1/C11.
        assert!((1.0 / c[0][0] - 3860.0).abs() < 1e-9);
        assert!((1.0 / c[2][2] - 2180.0).abs() < 1e-9);
        // Stiffness is the inverse: applying D to the uniaxial strain of the
        // compliance column recovers unit stress.
        let mut strain = [0.0; 6];
        for i in 0..6 {
            strain[i] = c[i][0];
        }
        let mut stress = [0.0; 6];
        for r in 0..6 {
            for k in 0..6 {
                stress[r] += d[r][k] * strain[k];
            }
        }
        assert!((stress[0] - 1.0).abs() < 1e-10, "{stress:?}");
        assert!(stress[1].abs() < 1e-10 && stress[2].abs() < 1e-10);
    }

    #[test]
    fn default_g_xz_recovers_isotropic_shear() {
        let g = default_g_xz_mpa(200_000.0, 200_000.0, 0.25).unwrap();
        let expect = 200_000.0 / (2.0 * 1.25);
        assert!((g - expect).abs() / expect < 1e-15);
    }

    #[test]
    fn invalid_poisson_and_moduli_are_rejected() {
        assert!(transverse_iso(0.0, 1000.0, 0.3, 0.3, None).is_err());
        assert!(transverse_iso(1000.0, -1.0, 0.3, 0.3, None).is_err());
        assert!(transverse_iso(1000.0, 1000.0, 1.0, 0.3, None).is_err());
        // nu_xy = 0.9, nu_xz = 0.9, E equal => nu_zx = 0.9, 1-0.9-2*0.81 < 0
        let err = transverse_iso(1000.0, 1000.0, 0.9, 0.9, None).unwrap_err();
        assert!(err.message.contains("Poisson"), "{}", err.message);
    }

    #[test]
    fn rotation_rejects_reflection_and_non_orthonormal() {
        let reflection = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let err = validate_rotation(reflection).unwrap_err();
        assert!(err.message.contains("det"), "{}", err.message);
        let skew = [[1.0, 0.2, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let err = validate_rotation(skew).unwrap_err();
        assert!(err.message.contains("orthonormal"), "{}", err.message);
    }

    #[test]
    fn parse_rot_accepts_matrix_and_row_major() {
        let matrix = serde_json::json!([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        let flat = serde_json::json!([1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]);
        assert_eq!(parse_rot(&matrix).unwrap(), identity_rot());
        assert_eq!(parse_rot(&flat).unwrap(), identity_rot());
    }

    #[test]
    fn phi_scales_stiffness_and_rejects_out_of_range() {
        let d = stiffness_isotropic(1000.0, 0.3).unwrap();
        let scaled = scale_stiffness(&d, 0.2, 1.0).unwrap();
        assert!((scaled[0][0] - 0.2 * d[0][0]).abs() < 1e-12);
        assert!(require_phi(0.0).is_err());
        assert!(require_phi(-0.1).is_err());
        assert!(require_phi(1.1).is_err());
        let gibson = scale_stiffness(&d, 0.5, GIBSON_ASHBY_OPEN_CELL_EXPONENT).unwrap();
        assert!((gibson[0][0] - 0.25 * d[0][0]).abs() < 1e-12);
    }

    #[test]
    fn bond_rotation_preserves_strain_energy() {
        let ti = transverse_iso(3860.0, 2180.0, 0.39, 0.39, None).unwrap();
        let d_local = stiffness_local(ti).unwrap();
        let r = arbitrary_rotation();
        let d_world = rotate_stiffness(&d_local, r);
        let strain_w = [1.0e-3, -2.0e-4, 3.0e-4, 4.0e-4, -1.0e-4, 2.0e-4];
        let t = bond_strain(r);
        let mut strain_l = [0.0; 6];
        for i in 0..6 {
            for j in 0..6 {
                strain_l[i] += t[i][j] * strain_w[j];
            }
        }
        let energy = |d: &[[f64; 6]; 6], eps: [f64; 6]| {
            let mut e = 0.0;
            for i in 0..6 {
                for j in 0..6 {
                    e += eps[i] * d[i][j] * eps[j];
                }
            }
            e
        };
        let ew = energy(&d_world, strain_w);
        let el = energy(&d_local, strain_l);
        assert!(
            (ew - el).abs() / ew.abs().max(1e-18) < 1e-12,
            "{ew} vs {el}"
        );
    }
}
