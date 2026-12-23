// SPDX-License-Identifier: MIT OR Apache-2.0

//! Additive static-structural result metrics and diagnostics.
//!
//! Volume-weighted nodal tensors use the engineering order
//! `[sxx, syy, szz, syz, sxz, sxy]`. Print-frame `σzz'` is the interlaminar
//! normal stress after rotation by `PrintSetup.rot`. Tsai-Hill is the
//! transversely isotropic index in that same print frame.

use serde::Serialize;

use crate::units::nzero;

use super::mesh::tet_volume;
use super::solid::{principals, von_mises};

/// Linear theory is flagged when max engineering strain exceeds this.
pub const LINEAR_STRAIN_LIMIT: f64 = 0.02;
/// Linear theory is flagged when max |u| exceeds this fraction of the bbox diagonal.
pub const LINEAR_DISP_FRACTION: f64 = 0.05;

#[derive(Debug, Clone, Serialize)]
pub struct StressSummary {
    pub min: f64,
    pub max: f64,
    pub mean: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct FailureSummary {
    pub fs_vm: Option<f64>,
    pub fs_layer: Option<f64>,
    pub tsai_hill_index: f64,
    pub tsai_hill_fs: Option<f64>,
    pub max_sigma_zz_prime_mpa: f64,
    pub min_sigma_zz_prime_mpa: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct LinearValidity {
    pub linear_validity_warning: bool,
    pub max_engineering_strain: f64,
    pub bbox_diagonal_mm: f64,
    pub message: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct RigidModeReport {
    pub kind: String,
    pub message: String,
    pub independent_constraints: usize,
    pub unconstrained_modes: Vec<String>,
    pub components: Vec<ComponentDiagnostic>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ComponentDiagnostic {
    pub nodes: Vec<usize>,
    pub independent_constraints: usize,
    pub unconstrained_modes: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct StrengthSet {
    pub sigma_t_xy_mpa: f64,
    pub sigma_t_z_mpa: f64,
    pub shear_xy_mpa: f64,
    pub shear_xz_mpa: f64,
    pub yield_mpa: f64,
}

impl StrengthSet {
    pub fn isotropic(yield_mpa: f64) -> Self {
        let shear = yield_mpa / 3.0_f64.sqrt();
        Self {
            sigma_t_xy_mpa: yield_mpa,
            sigma_t_z_mpa: yield_mpa,
            shear_xy_mpa: shear,
            shear_xz_mpa: shear,
            yield_mpa,
        }
    }

    pub fn transversely_isotropic(sigma_t_xy: f64, sigma_t_z: f64, yield_mpa: f64) -> Self {
        let shear_xy = sigma_t_xy / 3.0_f64.sqrt();
        let shear_xz = sigma_t_xy.min(sigma_t_z) / 3.0_f64.sqrt();
        Self {
            sigma_t_xy_mpa: sigma_t_xy,
            sigma_t_z_mpa: sigma_t_z,
            shear_xy_mpa: shear_xy,
            shear_xz_mpa: shear_xz,
            yield_mpa,
        }
    }
}

/// Convert solver Voigt `[xx, yy, zz, xy, yz, zx]` to result order
/// `[sxx, syy, szz, syz, sxz, sxy]`.
pub fn voigt_to_result(s: [f64; 6]) -> [f64; 6] {
    [s[0], s[1], s[2], s[4], s[5], s[3]].map(nzero)
}

pub fn result_to_voigt(s: [f64; 6]) -> [f64; 6] {
    [s[0], s[1], s[2], s[5], s[3], s[4]]
}

pub fn tensor_from_voigt(s: &[f64; 6]) -> [[f64; 3]; 3] {
    [
        [s[0], s[3], s[5]],
        [s[3], s[1], s[4]],
        [s[5], s[4], s[2]],
    ]
}

pub fn rotate_stress_to_local(s_world: &[f64; 6], rot: [[f64; 3]; 3]) -> [f64; 6] {
    let sw = tensor_from_voigt(s_world);
    // σ_local = R^T σ_world R, columns of R are local axes in world.
    let mut tmp = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for k in 0..3 {
                s += rot[k][i] * sw[k][j];
            }
            tmp[i][j] = s;
        }
    }
    let mut sl = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for k in 0..3 {
                s += tmp[i][k] * rot[k][j];
            }
            sl[i][j] = s;
        }
    }
    [sl[0][0], sl[1][1], sl[2][2], sl[0][1], sl[1][2], sl[0][2]]
}

/// Transversely isotropic Tsai-Hill index in the print frame.
pub fn tsai_hill_index(s_local: &[f64; 6], strength: &StrengthSet) -> f64 {
    let (sx, sy, sz, txy, tyz, tzx) = (
        s_local[0], s_local[1], s_local[2], s_local[3], s_local[4], s_local[5],
    );
    let x = strength.sigma_t_xy_mpa;
    let z = strength.sigma_t_z_mpa;
    let sxy = strength.shear_xy_mpa;
    let sxz = strength.shear_xz_mpa;
    let i = (sx * sx + sy * sy - sx * sy) / (x * x) + (sz * sz) / (z * z)
        - (sx + sy) * sz / (z * z)
        + (txy * txy) / (sxy * sxy)
        + (tyz * tyz + tzx * tzx) / (sxz * sxz);
    nzero(i.max(0.0))
}

pub fn percentile_nearest_rank(values: &[f64], pct: f64) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let n = sorted.len();
    let rank = ((pct / 100.0) * n as f64).ceil() as usize;
    let idx = rank.clamp(1, n) - 1;
    sorted[idx]
}

pub fn summarize(values: &[f64]) -> StressSummary {
    if values.is_empty() {
        return StressSummary {
            min: 0.0,
            max: 0.0,
            mean: 0.0,
        };
    }
    let mut min = f64::MAX;
    let mut max = f64::MIN;
    let mut sum = 0.0;
    for &v in values {
        min = min.min(v);
        max = max.max(v);
        sum += v;
    }
    StressSummary {
        min: nzero(min),
        max: nzero(max),
        mean: nzero(sum / values.len() as f64),
    }
}

pub fn bbox_diagonal(nodes: &[[f64; 3]]) -> f64 {
    if nodes.is_empty() {
        return 0.0;
    }
    let mut lo = nodes[0];
    let mut hi = nodes[0];
    for p in nodes {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let dx = hi[0] - lo[0];
    let dy = hi[1] - lo[1];
    let dz = hi[2] - lo[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

pub fn linear_validity(max_strain: f64, max_disp: f64, bbox_diag: f64) -> LinearValidity {
    let strain_hit = max_strain > LINEAR_STRAIN_LIMIT;
    let disp_hit = bbox_diag > 0.0 && max_disp > LINEAR_DISP_FRACTION * bbox_diag;
    let warning = strain_hit || disp_hit;
    let message = if warning {
        Some(format!(
            "linear_validity_warning: max engineering strain {max_strain:.6} (limit {LINEAR_STRAIN_LIMIT}) or max displacement {max_disp:.6} mm vs 5% of bbox diagonal {bbox_diag:.6} mm"
        ))
    } else {
        None
    };
    LinearValidity {
        linear_validity_warning: warning,
        max_engineering_strain: nzero(max_strain),
        bbox_diagonal_mm: nzero(bbox_diag),
        message,
    }
}

pub fn element_volume(nodes: &[[f64; 3]], t4: &[[u32; 4]], t10: &[[u32; 10]], index: usize) -> f64 {
    if index < t4.len() {
        tet_volume(nodes, t4[index]).abs()
    } else {
        let tet = t10[index - t4.len()];
        tet_volume(nodes, [tet[0], tet[1], tet[2], tet[3]]).abs()
    }
}

pub fn nodal_principal_from_result(s: [f64; 6]) -> [f64; 3] {
    principals(&result_to_voigt(s)).map(nzero)
}

pub fn nodal_vm_from_result(s: [f64; 6]) -> f64 {
    nzero(von_mises(&result_to_voigt(s)))
}

const MODE_NAMES: [&str; 6] = ["tx", "ty", "tz", "rx", "ry", "rz"];

/// Detect rigid-body modes that survive the constraint set.
pub fn diagnose_rigid_modes(
    nodes: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    constraints: &[super::solid::Constraint],
    frames: &[[[f64; 3]; 3]],
) -> Option<RigidModeReport> {
    let nnodes = nodes.len();
    if nnodes == 0 {
        return None;
    }
    let components = connected_components(nnodes, t4, t10);
    let mut reports = Vec::new();
    let mut all_modes = Vec::new();
    let mut total_independent = 0usize;
    for nodes_c in components {
        let (rank, free_modes) = component_constraint_rank(nodes, &nodes_c, constraints, frames);
        total_independent += rank;
        if rank < 6 {
            for m in &free_modes {
                if !all_modes.contains(m) {
                    all_modes.push(m.clone());
                }
            }
            reports.push(ComponentDiagnostic {
                nodes: nodes_c,
                independent_constraints: rank,
                unconstrained_modes: free_modes,
            });
        }
    }
    if reports.is_empty() {
        return None;
    }
    let message = format!(
        "under_constrained: {} connected component(s) lack 6 independent rigid-body constraints; free modes {}",
        reports.len(),
        all_modes.join(", ")
    );
    Some(RigidModeReport {
        kind: "under_constrained".into(),
        message,
        independent_constraints: total_independent,
        unconstrained_modes: all_modes,
        components: reports,
    })
}

fn connected_components(nnodes: usize, t4: &[[u32; 4]], t10: &[[u32; 10]]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..nnodes).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    fn union(parent: &mut [usize], a: usize, b: usize) {
        let pa = find(parent, a);
        let pb = find(parent, b);
        if pa != pb {
            if pa < pb {
                parent[pb] = pa;
            } else {
                parent[pa] = pb;
            }
        }
    }
    for tet in t4 {
        for k in 1..4 {
            union(&mut parent, tet[0] as usize, tet[k] as usize);
        }
    }
    for tet in t10 {
        for k in 1..10 {
            union(&mut parent, tet[0] as usize, tet[k] as usize);
        }
    }
    let mut groups: std::collections::BTreeMap<usize, Vec<usize>> = std::collections::BTreeMap::new();
    let mut used = vec![false; nnodes];
    for tet in t4 {
        for id in tet {
            used[*id as usize] = true;
        }
    }
    for tet in t10 {
        for id in tet {
            used[*id as usize] = true;
        }
    }
    for i in 0..nnodes {
        if used[i] {
            let root = find(&mut parent, i);
            groups.entry(root).or_default().push(i);
        }
    }
    groups.into_values().collect()
}

fn component_constraint_rank(
    nodes: &[[f64; 3]],
    component: &[usize],
    constraints: &[super::solid::Constraint],
    frames: &[[[f64; 3]; 3]],
) -> (usize, Vec<String>) {
    let mut in_comp = vec![false; nodes.len()];
    for &n in component {
        in_comp[n] = true;
    }
    let mut centroid = [0.0; 3];
    for &n in component {
        centroid[0] += nodes[n][0];
        centroid[1] += nodes[n][1];
        centroid[2] += nodes[n][2];
    }
    let inv = 1.0 / component.len() as f64;
    centroid = [centroid[0] * inv, centroid[1] * inv, centroid[2] * inv];

    let mut rows: Vec<[f64; 6]> = Vec::new();
    for c in constraints {
        if c.node >= nodes.len() || !in_comp[c.node] || c.dof > 2 {
            continue;
        }
        let r = if c.node < frames.len() {
            frames[c.node]
        } else {
            super::fixtures::identity_frame()
        };
        // Constrained local dof `c.dof` means u_world · column[dof] = value.
        let dir = [r[0][c.dof], r[1][c.dof], r[2][c.dof]];
        let p = nodes[c.node];
        let rx = p[0] - centroid[0];
        let ry = p[1] - centroid[1];
        let rz = p[2] - centroid[2];
        // Rigid modes: tx, ty, tz, rx, ry, rz with u = t + ω × r
        // ω × r = (ωy rz - ωz ry, ωz rx - ωx rz, ωx ry - ωy rx)
        let ux = [1.0, 0.0, 0.0, 0.0, rz, -ry];
        let uy = [0.0, 1.0, 0.0, -rz, 0.0, rx];
        let uz = [0.0, 0.0, 1.0, ry, -rx, 0.0];
        let mut row = [0.0; 6];
        for m in 0..6 {
            row[m] = dir[0] * ux[m] + dir[1] * uy[m] + dir[2] * uz[m];
        }
        rows.push(row);
    }
    let rank = matrix_rank(&rows);
    let free = free_modes(&rows);
    (rank, free)
}

fn matrix_rank(rows: &[[f64; 6]]) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let mut a = rows.to_vec();
    let mut rank = 0usize;
    let mut col = 0usize;
    let m = a.len();
    while rank < m && col < 6 {
        let mut piv = rank;
        let mut best = a[rank][col].abs();
        for i in (rank + 1)..m {
            let v = a[i][col].abs();
            if v > best {
                best = v;
                piv = i;
            }
        }
        if best < 1e-10 {
            col += 1;
            continue;
        }
        a.swap(rank, piv);
        let diag = a[rank][col];
        for j in col..6 {
            a[rank][j] /= diag;
        }
        for i in 0..m {
            if i == rank {
                continue;
            }
            let f = a[i][col];
            for j in col..6 {
                a[i][j] -= f * a[rank][j];
            }
        }
        rank += 1;
        col += 1;
    }
    rank
}

fn free_modes(rows: &[[f64; 6]]) -> Vec<String> {
    // Null-space via Gram-Schmidt on the constraint rows, then test each mode.
    let mut basis: Vec<[f64; 6]> = Vec::new();
    for row in rows {
        let mut v = *row;
        for b in &basis {
            let mut dot = 0.0;
            for k in 0..6 {
                dot += v[k] * b[k];
            }
            for k in 0..6 {
                v[k] -= dot * b[k];
            }
        }
        let mut n = 0.0;
        for k in 0..6 {
            n += v[k] * v[k];
        }
        n = n.sqrt();
        if n > 1e-10 {
            for k in 0..6 {
                v[k] /= n;
            }
            basis.push(v);
        }
    }
    let mut free = Vec::new();
    for m in 0..6 {
        let mut v = [0.0; 6];
        v[m] = 1.0;
        for b in &basis {
            let mut dot = 0.0;
            for k in 0..6 {
                dot += v[k] * b[k];
            }
            for k in 0..6 {
                v[k] -= dot * b[k];
            }
        }
        let mut n = 0.0;
        for k in 0..6 {
            n += v[k] * v[k];
        }
        if n.sqrt() > 1e-6 {
            free.push(MODE_NAMES[m].to_string());
        }
    }
    free
}

pub fn failure_summary(
    nodal_stress_world_voigt: &[[f64; 6]],
    rot: [[f64; 3]; 3],
    strength: &StrengthSet,
    vm_max: f64,
) -> (FailureSummary, Vec<f64>, Vec<[f64; 6]>) {
    let mut zz = Vec::with_capacity(nodal_stress_world_voigt.len());
    let mut local = Vec::with_capacity(nodal_stress_world_voigt.len());
    let mut max_index: f64 = 0.0;
    let mut max_zz_pos: f64 = 0.0;
    for s in nodal_stress_world_voigt {
        let sl = rotate_stress_to_local(s, rot);
        let idx = tsai_hill_index(&sl, strength);
        max_index = max_index.max(idx);
        max_zz_pos = max_zz_pos.max(sl[2]);
        zz.push(nzero(sl[2]));
        local.push(sl.map(nzero));
    }
    let fs_vm = if vm_max > 1e-9 {
        Some(nzero(strength.yield_mpa / vm_max))
    } else {
        None
    };
    let fs_layer = if max_zz_pos > 1e-9 {
        Some(nzero(strength.sigma_t_z_mpa / max_zz_pos))
    } else {
        None
    };
    let tsai_hill_fs = if max_index > 1e-18 {
        Some(nzero(1.0 / max_index.sqrt()))
    } else {
        None
    };
    let zz_sum = summarize(&zz);
    (
        FailureSummary {
            fs_vm,
            fs_layer,
            tsai_hill_index: nzero(max_index),
            tsai_hill_fs,
            max_sigma_zz_prime_mpa: zz_sum.max,
            min_sigma_zz_prime_mpa: zz_sum.min,
        },
        zz,
        local,
    )
}
