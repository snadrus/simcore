// SPDX-License-Identifier: MIT OR Apache-2.0

//! Small-strain isotropic elasticity on T4 and straight-sided T10 tets.
//!
//! The stiffness matrix is assembled in element order, symmetrized, reduced
//! by exact constraints, reordered with a deterministic reverse Cuthill–McKee
//! permutation, and solved by skyline LDLᵀ or PCG.

use serde::Serialize;

use crate::cancel::CancelToken;
use crate::error::{SimError, SimResult};
use crate::kinematics::{add3, cross, dot3, scale3, sub3};
use crate::units::{self, nzero};

use super::fixtures::{
    identity_frame, transform_disp_to_world, transform_forces_to_local, transform_stiffness_to_local,
};
use super::linalg::{self, resolve_solver, SolverKind};
use super::mesh::{
    add_traction_t3, add_traction_t6, boundary_t10, box_beam_mesh, element_centroid4,
    lame_quarter_mesh, promote_t10, radius_xy, tri_area,
};
use super::results::{
    bbox_diagonal, diagnose_rigid_modes, element_volume, linear_validity, nodal_principal_from_result,
    nodal_vm_from_result, percentile_nearest_rank, summarize, voigt_to_result, LinearValidity,
    RigidModeReport, StressSummary,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ElementOrder {
    T4,
    T10,
}

#[derive(Debug, Clone)]
pub struct Constraint {
    pub node: usize,
    pub dof: usize,
    pub value_mm: f64,
}

#[derive(Debug, Clone)]
pub struct FeaProblem {
    pub nodes_mm: Vec<[f64; 3]>,
    pub t4: Vec<[u32; 4]>,
    pub t10: Vec<[u32; 10]>,
    pub youngs_modulus_mpa: f64,
    pub poissons_ratio: f64,
    pub yield_strength_mpa: f64,
    pub constraints: Vec<Constraint>,
    pub forces_n: Vec<[f64; 3]>,
    pub solver: SolverKind,
    /// World-frame 6×6 stiffness per element, T4 then T10. `None` keeps the
    /// 0.3.0 isotropic Lamé matrix from `youngs_modulus_mpa` and `poissons_ratio`.
    pub element_d: Option<Vec<[[f64; 6]; 6]>>,
    /// Per-node rotation, columns = local axes in world. Empty keeps world DOFs.
    pub nodal_rotation: Vec<[[f64; 3]; 3]>,
}

#[derive(Debug, Clone, Serialize)]
pub struct FeaSolution {
    pub displacements_mm: Vec<[f64; 3]>,
    pub reactions_n: Vec<[f64; 3]>,
    pub element_centroids_mm: Vec<[f64; 3]>,
    /// Voigt stress `[σxx, σyy, σzz, τxy, τyz, τzx]` in MPa at element centroids.
    pub element_stress_mpa: Vec<[f64; 6]>,
    pub element_von_mises_mpa: Vec<f64>,
    pub nodal_von_mises_mpa: Vec<f64>,
    pub nodal_principal_mpa: Vec<[f64; 3]>,
    pub max_displacement_mm: f64,
    pub max_von_mises_mpa: f64,
    pub min_safety_factor: Option<f64>,
    pub max_principal_mpa: f64,
    pub min_principal_mpa: f64,
    pub relative_residual: f64,
    pub solver: SolverKind,
    pub n_equations: usize,
    /// Volume-weighted nodal stress `[sxx, syy, szz, syz, sxz, sxy]` in MPa.
    pub nodal_stress_mpa: Vec<[f64; 6]>,
    pub nodal_stress_summary: StressSummary,
    pub vm_mpa: f64,
    pub vm_p99_mpa: f64,
    pub sigma_1_mpa: StressSummary,
    pub sigma_2_mpa: StressSummary,
    pub sigma_3_mpa: StressSummary,
    pub max_engineering_strain: f64,
    pub linear_validity: LinearValidity,
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct StressSample {
    pub point_mm: [f64; 3],
    pub stress_mpa: [f64; 6],
    pub von_mises_mpa: f64,
    pub principal_mpa: [f64; 3],
    pub elements: usize,
}

pub fn solve_fea(problem: &FeaProblem) -> SimResult<FeaSolution> {
    solve_fea_cancellable(problem, CancelToken::never())
}

pub fn solve_fea_cancellable(problem: &FeaProblem, cancel: &CancelToken) -> SimResult<FeaSolution> {
    cancel.check()?;
    let nnodes = problem.nodes_mm.len();
    if nnodes == 0 || (problem.t4.is_empty() && problem.t10.is_empty()) {
        return Err(SimError::new("FEA problem has no elements"));
    }
    if problem.forces_n.len() != nnodes {
        return Err(SimError::new("forces_n must have one vector per node"));
    }
    if nnodes > (u32::MAX as usize) / 3 {
        return Err(SimError::new("mesh is too large for 32-bit dof indices"));
    }
    let e = units::require_positive("youngs_modulus_mpa", problem.youngs_modulus_mpa)?;
    let nu = units::require_finite("poissons_ratio", problem.poissons_ratio)?;
    if nu <= -1.0 || nu >= 0.5 {
        return Err(SimError::new("poissons_ratio must lie in (-1, 0.5)"));
    }
    let yield_mpa = units::require_positive("yield_strength_mpa", problem.yield_strength_mpa)?;
    for (i, p) in problem.nodes_mm.iter().enumerate() {
        for (k, c) in p.iter().enumerate() {
            units::require_finite(&format!("node {i}[{k}]"), *c)?;
        }
    }
    let ndof = nnodes * 3;
    let mut fixed: Vec<Option<f64>> = vec![None; ndof];
    for c in &problem.constraints {
        if c.node >= nnodes || c.dof > 2 {
            return Err(SimError::new(format!(
                "constraint node {} dof {} is out of range",
                c.node, c.dof
            )));
        }
        let value = units::require_finite("constraint", c.value_mm)?;
        let dof = c.node * 3 + c.dof;
        if let Some(prev) = fixed[dof] {
            if (prev - value).abs() > 1e-9 {
                return Err(SimError::new(format!(
                    "conflicting constraints on node {} dof {}",
                    c.node, c.dof
                )));
            }
        }
        fixed[dof] = Some(value);
    }
    for tet in &problem.t4 {
        check_ids(*tet, nnodes)?;
    }
    for tet in &problem.t10 {
        check_ids(*tet, nnodes)?;
    }

    let dmat = elastic_d(e, nu);
    let n_elem = problem.t4.len() + problem.t10.len();
    if let Some(tables) = &problem.element_d {
        if tables.len() != n_elem {
            return Err(SimError::new(format!(
                "element_d length {} != element count {n_elem}",
                tables.len()
            )));
        }
        for (i, d) in tables.iter().enumerate() {
            for r in 0..6 {
                for c in 0..6 {
                    units::require_finite(&format!("element_d[{i}][{r}][{c}]"), d[r][c])?;
                }
            }
        }
    }
    let mut trips = Vec::new();
    for (i, tet) in problem.t4.iter().enumerate() {
        if i % 16 == 0 {
            cancel.check()?;
        }
        assemble_t4(
            &problem.nodes_mm,
            *tet,
            element_dmat(problem, &dmat, i),
            &mut trips,
        )?;
    }
    for (i, tet) in problem.t10.iter().enumerate() {
        if i % 8 == 0 {
            cancel.check()?;
        }
        assemble_t10(
            &problem.nodes_mm,
            *tet,
            element_dmat(problem, &dmat, problem.t4.len() + i),
            &mut trips,
        )?;
    }
    let lower_world = linalg::symmetrize_lower(&trips);
    let frames = nodal_frames(problem)?;
    if let Some(report) = diagnose_rigid_modes(
        &problem.nodes_mm,
        &problem.t4,
        &problem.t10,
        &problem.constraints,
        &frames,
    ) {
        return Err(SimError::new(report.message));
    }
    let lower_global = transform_stiffness_to_local(nnodes, &lower_world, &frames);
    let forces_local = transform_forces_to_local(&problem.forces_n, &frames);

    let mut free_of: Vec<Option<usize>> = vec![None; ndof];
    let mut free_dofs = Vec::new();
    for dof in 0..ndof {
        if fixed[dof].is_none() {
            free_of[dof] = Some(free_dofs.len());
            free_dofs.push(dof);
        }
    }
    let nf = free_dofs.len();
    let mut rhs = vec![0.0; nf];
    for node in 0..nnodes {
        for axis in 0..3 {
            let dof = node * 3 + axis;
            if let Some(eq) = free_of[dof] {
                rhs[eq] += forces_local[node][axis];
            }
        }
    }
    let mut reduced: Vec<(u32, u32, f64)> = Vec::new();
    for &(i, j, v) in &lower_global {
        let pairs = if i == j {
            vec![(i, j, v)]
        } else {
            vec![(i, j, v), (j, i, v)]
        };
        for (gi, gj, val) in pairs {
            match (free_of[gi as usize], free_of[gj as usize]) {
                (Some(ei), Some(ej)) if ei >= ej => reduced.push((ei as u32, ej as u32, val)),
                (Some(ei), None) => {
                    rhs[ei] -= val * fixed[gj as usize].unwrap_or(0.0);
                }
                _ => {}
            }
        }
    }
    let reduced = linalg::coalesce_lower(reduced);
    let solver_used = resolve_solver(nf, &reduced, problem.solver);

    let x_free = if nf == 0 {
        Vec::new()
    } else if solver_used.is_sparse() {
        match linalg::solve_lower_cancellable(nf, &reduced, &rhs, solver_used, cancel) {
            Ok(x) => x,
            Err(err) if !err.canceled => {
                return Err(SimError::new(format!(
                    "under_constrained: solver reported a singular or unconstrained system ({})",
                    err.message
                )));
            }
            Err(err) => return Err(err),
        }
    } else {
        let mut adj = vec![Vec::new(); nf];
        for &(i, j, v) in &reduced {
            if i != j && v != 0.0 {
                adj[i as usize].push(j);
                adj[j as usize].push(i);
            }
        }
        for row in &mut adj {
            row.sort_unstable();
            row.dedup();
        }
        let order = linalg::rcm_order(&adj);
        let mut inv = vec![0usize; nf];
        for (new, &old) in order.iter().enumerate() {
            inv[old] = new;
        }
        let mut perm_lower = Vec::with_capacity(reduced.len());
        for &(i, j, v) in &reduced {
            let ni = inv[i as usize] as u32;
            let nj = inv[j as usize] as u32;
            if ni >= nj {
                perm_lower.push((ni, nj, v));
            } else {
                perm_lower.push((nj, ni, v));
            }
        }
        let perm_lower = linalg::coalesce_lower(perm_lower);
        let mut perm_rhs = vec![0.0; nf];
        for old in 0..nf {
            perm_rhs[inv[old]] = rhs[old];
        }
        let x_new = match linalg::solve_lower_cancellable(
            nf,
            &perm_lower,
            &perm_rhs,
            solver_used,
            cancel,
        ) {
            Ok(x) => x,
            Err(err) if !err.canceled => {
                return Err(SimError::new(format!(
                    "under_constrained: solver reported a singular or unconstrained system ({})",
                    err.message
                )));
            }
            Err(err) => return Err(err),
        };
        let mut x_old = vec![0.0; nf];
        for (new, &old) in order.iter().enumerate() {
            x_old[old] = x_new[new];
        }
        x_old
    };
    let relative_residual = if nf == 0 {
        0.0
    } else {
        linalg::matvec_residual(nf, &reduced, &x_free, &rhs)
    };

    let mut u_local = vec![[0.0; 3]; nnodes];
    for node in 0..nnodes {
        for axis in 0..3 {
            let dof = node * 3 + axis;
            let value = if let Some(prescribed) = fixed[dof] {
                prescribed
            } else {
                x_free[free_of[dof].unwrap()]
            };
            u_local[node][axis] = nzero(value);
        }
    }
    let u = transform_disp_to_world(&u_local, &frames);
    let mut u_flat = vec![0.0; ndof];
    for node in 0..nnodes {
        for axis in 0..3 {
            u_flat[node * 3 + axis] = u[node][axis];
        }
    }

    let mut ku = vec![0.0; ndof];
    for &(i, j, v) in &lower_world {
        ku[i as usize] += v * u_flat[j as usize];
        if i != j {
            ku[j as usize] += v * u_flat[i as usize];
        }
    }
    let mut reactions = vec![[0.0; 3]; nnodes];
    for node in 0..nnodes {
        for axis in 0..3 {
            let dof = node * 3 + axis;
            reactions[node][axis] = nzero(ku[dof] - problem.forces_n[node][axis]);
        }
    }

    let mut element_centroids = Vec::new();
    let mut element_stress = Vec::new();
    let mut nodal_sum = vec![[0.0; 6]; nnodes];
    let mut nodal_count = vec![0u32; nnodes];
    for (i, tet) in problem.t4.iter().enumerate() {
        if i % 16 == 0 {
            cancel.check()?;
        }
        let d_el = element_dmat(problem, &dmat, i);
        let stress = t4_stress_at_l(&problem.nodes_mm, *tet, &u, [0.25; 4], d_el)?;
        element_centroids.push(element_centroid4(&problem.nodes_mm, *tet));
        element_stress.push(stress);
        for local in 0..4 {
            let mut l = [0.0; 4];
            l[local] = 1.0;
            let s = t4_stress_at_l(&problem.nodes_mm, *tet, &u, l, d_el)?;
            let node = tet[local] as usize;
            for k in 0..6 {
                nodal_sum[node][k] += s[k];
            }
            nodal_count[node] += 1;
        }
    }
    for (i, tet) in problem.t10.iter().enumerate() {
        if i % 8 == 0 {
            cancel.check()?;
        }
        let corners = [tet[0], tet[1], tet[2], tet[3]];
        let d_el = element_dmat(problem, &dmat, problem.t4.len() + i);
        let stress = t10_stress_at_l(&problem.nodes_mm, *tet, &u, [0.25; 4], d_el)?;
        element_centroids.push(element_centroid4(&problem.nodes_mm, corners));
        element_stress.push(stress);
        for local in 0..10 {
            let s = t10_stress_at_l(&problem.nodes_mm, *tet, &u, t10_node_l(local), d_el)?;
            let node = tet[local] as usize;
            for k in 0..6 {
                nodal_sum[node][k] += s[k];
            }
            nodal_count[node] += 1;
        }
    }
    let element_von_mises: Vec<f64> = element_stress.iter().map(|s| nzero(von_mises(s))).collect();
    let mut nodal_vm = vec![0.0; nnodes];
    let mut nodal_principal = vec![[0.0; 3]; nnodes];
    for node in 0..nnodes {
        if nodal_count[node] > 0 {
            let inv = 1.0 / (nodal_count[node] as f64);
            let mut s = [0.0; 6];
            for k in 0..6 {
                s[k] = nodal_sum[node][k] * inv;
            }
            nodal_vm[node] = nzero(von_mises(&s));
            nodal_principal[node] = principals(&s).map(nzero);
        }
    }
    let max_displacement_mm = u.iter().map(|p| dot3(*p, *p).sqrt()).fold(0.0, f64::max);
    let max_von_mises_mpa = element_von_mises.iter().copied().fold(0.0, f64::max);
    let mut max_principal = f64::MIN;
    let mut min_principal = f64::MAX;
    for s in &element_stress {
        let p = principals(s);
        max_principal = max_principal.max(p[0]);
        min_principal = min_principal.min(p[2]);
    }
    if element_stress.is_empty() {
        max_principal = 0.0;
        min_principal = 0.0;
    }
    let min_safety_factor = if max_von_mises_mpa > 1e-9 {
        Some(nzero(yield_mpa / max_von_mises_mpa))
    } else {
        None
    };

    let (nodal_stress_result, max_strain) = volume_weighted_nodal_stress(problem, &u, &dmat, cancel)?;
    let mut nodal_vm_w = Vec::with_capacity(nnodes);
    let mut s1 = Vec::with_capacity(nnodes);
    let mut s2 = Vec::with_capacity(nnodes);
    let mut s3 = Vec::with_capacity(nnodes);
    let mut vm_values = Vec::with_capacity(nnodes);
    for s in &nodal_stress_result {
        let vm = nodal_vm_from_result(*s);
        let p = nodal_principal_from_result(*s);
        nodal_vm_w.push(vm);
        vm_values.push(vm);
        s1.push(p[0]);
        s2.push(p[1]);
        s3.push(p[2]);
    }
    let vm_mpa = vm_values.iter().copied().fold(0.0, f64::max);
    let vm_p99_mpa = percentile_nearest_rank(&vm_values, 99.0);
    let diag = bbox_diagonal(&problem.nodes_mm);
    let validity = linear_validity(max_strain, max_displacement_mm, diag);
    let stress_mags: Vec<f64> = nodal_stress_result
        .iter()
        .map(|s| (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt())
        .collect();

    Ok(FeaSolution {
        displacements_mm: u,
        reactions_n: reactions,
        element_centroids_mm: element_centroids,
        element_stress_mpa: element_stress,
        element_von_mises_mpa: element_von_mises,
        nodal_von_mises_mpa: nodal_vm,
        nodal_principal_mpa: nodal_principal,
        max_displacement_mm: nzero(max_displacement_mm),
        max_von_mises_mpa: nzero(max_von_mises_mpa),
        min_safety_factor,
        max_principal_mpa: nzero(max_principal),
        min_principal_mpa: nzero(min_principal),
        relative_residual: nzero(relative_residual),
        solver: solver_used,
        n_equations: nf,
        nodal_stress_mpa: nodal_stress_result,
        nodal_stress_summary: summarize(&stress_mags),
        vm_mpa: nzero(vm_mpa),
        vm_p99_mpa: nzero(vm_p99_mpa),
        sigma_1_mpa: summarize(&s1),
        sigma_2_mpa: summarize(&s2),
        sigma_3_mpa: summarize(&s3),
        max_engineering_strain: nzero(max_strain),
        linear_validity: validity,
    })
}

fn nodal_frames(problem: &FeaProblem) -> SimResult<Vec<[[f64; 3]; 3]>> {
    let n = problem.nodes_mm.len();
    if problem.nodal_rotation.is_empty() {
        return Ok(vec![identity_frame(); n]);
    }
    if problem.nodal_rotation.len() != n {
        return Err(SimError::new(format!(
            "nodal_rotation length {} != node count {n}",
            problem.nodal_rotation.len()
        )));
    }
    Ok(problem.nodal_rotation.clone())
}

fn volume_weighted_nodal_stress(
    problem: &FeaProblem,
    u: &[[f64; 3]],
    isotropic: &[[f64; 6]; 6],
    cancel: &CancelToken,
) -> SimResult<(Vec<[f64; 6]>, f64)> {
    let nnodes = problem.nodes_mm.len();
    let mut sum = vec![[0.0; 6]; nnodes];
    let mut weight = vec![0.0; nnodes];
    let mut max_strain: f64 = 0.0;
    for (i, tet) in problem.t4.iter().enumerate() {
        if i % 16 == 0 {
            cancel.check()?;
        }
        let d_el = element_dmat(problem, isotropic, i);
        let vol = element_volume(&problem.nodes_mm, &problem.t4, &problem.t10, i);
        for local in 0..4 {
            let mut l = [0.0; 4];
            l[local] = 1.0;
            let s = t4_stress_at_l(&problem.nodes_mm, *tet, u, l, d_el)?;
            let strain = strain_from_stress_iso(s, d_el);
            max_strain = max_strain.max(max_abs_engineering_strain(&strain));
            let node = tet[local] as usize;
            let sr = voigt_to_result(s);
            for k in 0..6 {
                sum[node][k] += vol * sr[k];
            }
            weight[node] += vol;
        }
    }
    for (i, tet) in problem.t10.iter().enumerate() {
        if i % 8 == 0 {
            cancel.check()?;
        }
        let d_el = element_dmat(problem, isotropic, problem.t4.len() + i);
        let vol = element_volume(&problem.nodes_mm, &problem.t4, &problem.t10, problem.t4.len() + i);
        for local in 0..10 {
            let s = t10_stress_at_l(&problem.nodes_mm, *tet, u, t10_node_l(local), d_el)?;
            let strain = strain_from_stress_iso(s, d_el);
            max_strain = max_strain.max(max_abs_engineering_strain(&strain));
            let node = tet[local] as usize;
            let sr = voigt_to_result(s);
            for k in 0..6 {
                sum[node][k] += vol * sr[k];
            }
            weight[node] += vol;
        }
    }
    let mut out = vec![[0.0; 6]; nnodes];
    for node in 0..nnodes {
        if weight[node] > 0.0 {
            let inv = 1.0 / weight[node];
            for k in 0..6 {
                out[node][k] = nzero(sum[node][k] * inv);
            }
        }
    }
    Ok((out, max_strain))
}

fn strain_from_stress_iso(stress: [f64; 6], dmat: &[[f64; 6]; 6]) -> [f64; 6] {
    // Invert D by solving D ε = σ with a dense 6×6 Gauss elimination.
    let mut a = *dmat;
    let mut b = stress;
    for k in 0..6 {
        let mut piv = k;
        let mut best = a[k][k].abs();
        for i in (k + 1)..6 {
            if a[i][k].abs() > best {
                best = a[i][k].abs();
                piv = i;
            }
        }
        a.swap(k, piv);
        b.swap(k, piv);
        let diag = a[k][k];
        if diag.abs() < 1e-30 {
            return [0.0; 6];
        }
        for i in (k + 1)..6 {
            let f = a[i][k] / diag;
            for j in k..6 {
                a[i][j] -= f * a[k][j];
            }
            b[i] -= f * b[k];
        }
    }
    let mut eps = [0.0; 6];
    for i in (0..6).rev() {
        let mut s = b[i];
        for j in (i + 1)..6 {
            s -= a[i][j] * eps[j];
        }
        eps[i] = s / a[i][i];
    }
    eps
}

fn max_abs_engineering_strain(strain: &[f64; 6]) -> f64 {
    strain.iter().map(|v| v.abs()).fold(0.0, f64::max)
}

/// Public wrapper so studies can attach a structured under-constrained report.
pub fn rigid_mode_report(problem: &FeaProblem) -> SimResult<Option<RigidModeReport>> {
    let frames = nodal_frames(problem)?;
    Ok(diagnose_rigid_modes(
        &problem.nodes_mm,
        &problem.t4,
        &problem.t10,
        &problem.constraints,
        &frames,
    ))
}

pub fn stress_at_point(
    problem: &FeaProblem,
    solved: &FeaSolution,
    point: [f64; 3],
) -> SimResult<Option<StressSample>> {
    for c in &point {
        units::require_finite("sample point", *c)?;
    }
    let dmat = elastic_d(problem.youngs_modulus_mpa, problem.poissons_ratio);
    let mut sum = [0.0; 6];
    let mut count = 0usize;
    for (i, tet) in problem.t4.iter().enumerate() {
        if let Some(l) = barycentric(&problem.nodes_mm, [tet[0], tet[1], tet[2], tet[3]], point)? {
            let s = t4_stress_at_l(
                &problem.nodes_mm,
                *tet,
                &solved.displacements_mm,
                l,
                element_dmat(problem, &dmat, i),
            )?;
            for k in 0..6 {
                sum[k] += s[k];
            }
            count += 1;
        }
    }
    for (i, tet) in problem.t10.iter().enumerate() {
        if let Some(l) = barycentric(&problem.nodes_mm, [tet[0], tet[1], tet[2], tet[3]], point)? {
            let s = t10_stress_at_l(
                &problem.nodes_mm,
                *tet,
                &solved.displacements_mm,
                l,
                element_dmat(problem, &dmat, problem.t4.len() + i),
            )?;
            for k in 0..6 {
                sum[k] += s[k];
            }
            count += 1;
        }
    }
    if count == 0 {
        return Ok(None);
    }
    let inv = 1.0 / (count as f64);
    let stress = sum.map(|v| nzero(v * inv));
    Ok(Some(StressSample {
        point_mm: [nzero(point[0]), nzero(point[1]), nzero(point[2])],
        von_mises_mpa: nzero(von_mises(&stress)),
        principal_mpa: principals(&stress).map(nzero),
        stress_mpa: stress,
        elements: count,
    }))
}

pub fn von_mises(s: &[f64; 6]) -> f64 {
    let (sx, sy, sz, txy, tyz, tzx) = (s[0], s[1], s[2], s[3], s[4], s[5]);
    let a = sx - sy;
    let b = sy - sz;
    let c = sz - sx;
    (0.5 * (a * a + b * b + c * c) + 3.0 * (txy * txy + tyz * tyz + tzx * tzx)).sqrt()
}

pub fn principals(s: &[f64; 6]) -> [f64; 3] {
    let mean = (s[0] + s[1] + s[2]) / 3.0;
    let dx = s[0] - mean;
    let dy = s[1] - mean;
    let dz = s[2] - mean;
    let (txy, tyz, tzx) = (s[3], s[4], s[5]);
    let j2 = 0.5 * (dx * dx + dy * dy + dz * dz) + txy * txy + tyz * tyz + tzx * tzx;
    if j2 < 1e-24 {
        return [mean, mean, mean];
    }
    let j3 =
        dx * (dy * dz - tyz * tyz) - txy * (txy * dz - tyz * tzx) + tzx * (txy * tyz - dy * tzx);
    let root = (j2 / 3.0).sqrt();
    let denom = root * root * root;
    let mut cos3 = if denom > 0.0 { (0.5 * j3) / denom } else { 0.0 };
    cos3 = cos3.clamp(-1.0, 1.0);
    let theta = cos3.acos() / 3.0;
    let two = 2.0 * root;
    let twopi3 = 2.0 * std::f64::consts::PI / 3.0;
    let mut p = [
        mean + two * theta.cos(),
        mean + two * (theta + twopi3).cos(),
        mean + two * (theta + 2.0 * twopi3).cos(),
    ];
    p.sort_by(|a, b| b.total_cmp(a));
    p
}

/// Cylindrical components in the XY plane. `σ_r` and `σ_θ`.
pub fn radial_hoop(stress: &[f64; 6], point: [f64; 3]) -> (f64, f64) {
    let th = point[1].atan2(point[0]);
    let (s, c) = th.sin_cos();
    let sx = stress[0];
    let sy = stress[1];
    let txy = stress[3];
    let sr = sx * c * c + sy * s * s + 2.0 * txy * s * c;
    let st = sx * s * s + sy * c * c - 2.0 * txy * s * c;
    (sr, st)
}

pub fn node_nearest(nodes: &[[f64; 3]], target: [f64; 3]) -> Option<usize> {
    let mut best = None;
    let mut best_d = f64::INFINITY;
    for (i, p) in nodes.iter().enumerate() {
        let d = dot3(sub3(*p, target), sub3(*p, target));
        if d < best_d {
            best_d = d;
            best = Some(i);
        }
    }
    best
}

pub fn cantilever_rect_problem(
    length_mm: f64,
    width_mm: f64,
    height_mm: f64,
    load_n: f64,
    nx: usize,
    ny: usize,
    nz: usize,
    youngs_mpa: f64,
    nu: f64,
    yield_mpa: f64,
    order: ElementOrder,
    solver: SolverKind,
) -> SimResult<FeaProblem> {
    let load_n = units::require_finite("load_n", load_n)?;
    let mesh = box_beam_mesh(length_mm, width_mm, height_mm, nx, ny, nz)?;
    let mut nodes = mesh.nodes_mm;
    let (t4, t10) = match order {
        ElementOrder::T4 => (mesh.tets, Vec::new()),
        ElementOrder::T10 => {
            let t10 = promote_t10(&mut nodes, &mesh.tets);
            (Vec::new(), t10)
        }
    };
    let mut forces = vec![[0.0; 3]; nodes.len()];
    let length = nodes.iter().map(|p| p[0]).fold(0.0_f64, f64::max);
    let mut area = 0.0;
    if order == ElementOrder::T10 {
        for face in boundary_t10(&t10) {
            if face_at_x(&nodes, &face[..3], length) {
                area += tri_area(
                    nodes[face[0] as usize],
                    nodes[face[1] as usize],
                    nodes[face[2] as usize],
                );
            }
        }
        if area <= 0.0 {
            return Err(SimError::new("cantilever end face has zero area"));
        }
        let traction = [0.0, -load_n / area, 0.0];
        for face in boundary_t10(&t10) {
            if face_at_x(&nodes, &face[..3], length) {
                add_traction_t6(&nodes, face, traction, &mut forces);
            }
        }
    } else {
        let faces = boundary_t4(&t4);
        for face in &faces {
            if face_at_x(&nodes, face, length) {
                area += tri_area(
                    nodes[face[0] as usize],
                    nodes[face[1] as usize],
                    nodes[face[2] as usize],
                );
            }
        }
        if area <= 0.0 {
            return Err(SimError::new("cantilever end face has zero area"));
        }
        let traction = [0.0, -load_n / area, 0.0];
        for face in faces {
            if face_at_x(&nodes, &face, length) {
                add_traction_t3(&nodes, face, traction, &mut forces);
            }
        }
    }
    let fy: f64 = forces.iter().map(|f| f[1]).sum();
    if (fy + load_n).abs() > 1e-6 * load_n.abs().max(1.0) {
        return Err(SimError::new(format!(
            "end traction sums to {fy} N, expected {}",
            -load_n
        )));
    }
    let mut constraints = Vec::new();
    for (i, p) in nodes.iter().enumerate() {
        if p[0].abs() <= 1e-8 {
            for dof in 0..3 {
                constraints.push(Constraint {
                    node: i,
                    dof,
                    value_mm: 0.0,
                });
            }
        }
    }
    Ok(FeaProblem {
        nodes_mm: nodes,
        t4,
        t10,
        youngs_modulus_mpa: youngs_mpa,
        poissons_ratio: nu,
        yield_strength_mpa: yield_mpa,
        constraints,
        forces_n: forces,
        solver,
        element_d: None,
        nodal_rotation: Vec::new(),
    })
}

pub fn lame_quarter_problem(
    inner_r_mm: f64,
    outer_r_mm: f64,
    height_mm: f64,
    pressure_mpa: f64,
    nr: usize,
    nth: usize,
    nz: usize,
    youngs_mpa: f64,
    nu: f64,
    yield_mpa: f64,
    order: ElementOrder,
    solver: SolverKind,
) -> SimResult<FeaProblem> {
    let pressure = units::require_finite("pressure_mpa", pressure_mpa)?;
    let mesh = lame_quarter_mesh(inner_r_mm, outer_r_mm, height_mm, nr, nth, nz)?;
    let mut nodes = mesh.nodes_mm;
    let (t4, t10) = match order {
        ElementOrder::T4 => (mesh.tets, Vec::new()),
        ElementOrder::T10 => {
            let t10 = promote_t10(&mut nodes, &mesh.tets);
            (Vec::new(), t10)
        }
    };
    let mut forces = vec![[0.0; 3]; nodes.len()];
    if order == ElementOrder::T10 {
        for face in boundary_t10(&t10) {
            if corners_on_radius(&nodes, &face[..3], inner_r_mm) {
                add_inner_pressure_t6(&nodes, face, pressure, &mut forces)?;
            }
        }
    } else {
        for face in boundary_t4(&t4) {
            if corners_on_radius(&nodes, &face, inner_r_mm) {
                add_inner_pressure_t3(&nodes, face, pressure, &mut forces)?;
            }
        }
    }
    let mut constraints = Vec::new();
    for (i, p) in nodes.iter().enumerate() {
        constraints.push(Constraint {
            node: i,
            dof: 2,
            value_mm: 0.0,
        });
        if p[1].abs() <= 1e-8 {
            constraints.push(Constraint {
                node: i,
                dof: 1,
                value_mm: 0.0,
            });
        }
        if p[0].abs() <= 1e-8 {
            constraints.push(Constraint {
                node: i,
                dof: 0,
                value_mm: 0.0,
            });
        }
    }
    Ok(FeaProblem {
        nodes_mm: nodes,
        t4,
        t10,
        youngs_modulus_mpa: youngs_mpa,
        poissons_ratio: nu,
        yield_strength_mpa: yield_mpa,
        constraints,
        forces_n: forces,
        solver,
        element_d: None,
        nodal_rotation: Vec::new(),
    })
}

fn add_inner_pressure_t6(
    nodes: &[[f64; 3]],
    face: [u32; 6],
    pressure: f64,
    forces: &mut [[f64; 3]],
) -> SimResult<()> {
    let traction = inner_traction(nodes, [face[0], face[1], face[2]], pressure)?;
    add_traction_t6(nodes, face, traction, forces);
    Ok(())
}

fn add_inner_pressure_t3(
    nodes: &[[f64; 3]],
    face: [u32; 3],
    pressure: f64,
    forces: &mut [[f64; 3]],
) -> SimResult<()> {
    let traction = inner_traction(nodes, face, pressure)?;
    add_traction_t3(nodes, face, traction, forces);
    Ok(())
}

fn inner_traction(nodes: &[[f64; 3]], face: [u32; 3], pressure: f64) -> SimResult<[f64; 3]> {
    let a = nodes[face[0] as usize];
    let b = nodes[face[1] as usize];
    let c = nodes[face[2] as usize];
    let mut normal = cross(sub3(b, a), sub3(c, a));
    let mid = scale3(add3(add3(a, b), c), 1.0 / 3.0);
    let radial = [mid[0], mid[1], 0.0];
    if dot3(normal, radial) > 0.0 {
        normal = scale3(normal, -1.0);
    }
    let len = dot3(normal, normal).sqrt();
    if len < 1e-18 {
        return Err(SimError::new("inner pressure face has zero area"));
    }
    Ok(scale3(normal, -pressure / len))
}

fn boundary_t4(tets: &[[u32; 4]]) -> Vec<[u32; 3]> {
    super::mesh::boundary_t4(tets)
}

fn face_at_x(nodes: &[[f64; 3]], corners: &[u32], x: f64) -> bool {
    corners
        .iter()
        .all(|id| (nodes[*id as usize][0] - x).abs() <= 1e-7 * x.max(1.0))
}

fn corners_on_radius(nodes: &[[f64; 3]], corners: &[u32], radius: f64) -> bool {
    corners
        .iter()
        .all(|id| (radius_xy(nodes[*id as usize]) - radius).abs() <= 1e-7 * radius.max(1.0))
}

fn check_ids<const N: usize>(ids: [u32; N], nnodes: usize) -> SimResult<()> {
    for id in ids {
        if id as usize >= nnodes {
            return Err(SimError::new(format!("element node {id} is out of range")));
        }
    }
    Ok(())
}

fn element_dmat<'a>(
    problem: &'a FeaProblem,
    isotropic: &'a [[f64; 6]; 6],
    index: usize,
) -> &'a [[f64; 6]; 6] {
    match &problem.element_d {
        Some(tables) => &tables[index],
        None => isotropic,
    }
}

fn elastic_d(e: f64, nu: f64) -> [[f64; 6]; 6] {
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
    d
}

fn tet_geom(p: [[f64; 3]; 4]) -> SimResult<(f64, [[f64; 3]; 4])> {
    let c0 = sub3(p[1], p[0]);
    let c1 = sub3(p[2], p[0]);
    let c2 = sub3(p[3], p[0]);
    let det = dot3(c0, cross(c1, c2));
    if det.abs() < 1e-18 {
        return Err(SimError::new("degenerate tetrahedron"));
    }
    let g1 = scale3(cross(c1, c2), 1.0 / det);
    let g2 = scale3(cross(c2, c0), 1.0 / det);
    let g3 = scale3(cross(c0, c1), 1.0 / det);
    let g0 = [
        -g1[0] - g2[0] - g3[0],
        -g1[1] - g2[1] - g3[1],
        -g1[2] - g2[2] - g3[2],
    ];
    Ok((det / 6.0, [g0, g1, g2, g3]))
}

fn assemble_t4(
    nodes: &[[f64; 3]],
    tet: [u32; 4],
    dmat: &[[f64; 6]; 6],
    trips: &mut Vec<(u32, u32, f64)>,
) -> SimResult<()> {
    let p = [
        nodes[tet[0] as usize],
        nodes[tet[1] as usize],
        nodes[tet[2] as usize],
        nodes[tet[3] as usize],
    ];
    let (vol, grads) = tet_geom(p)?;
    add_stiffness(&tet, &grads, vol.abs(), dmat, trips);
    Ok(())
}

fn assemble_t10(
    nodes: &[[f64; 3]],
    tet: [u32; 10],
    dmat: &[[f64; 6]; 6],
    trips: &mut Vec<(u32, u32, f64)>,
) -> SimResult<()> {
    let p = [
        nodes[tet[0] as usize],
        nodes[tet[1] as usize],
        nodes[tet[2] as usize],
        nodes[tet[3] as usize],
    ];
    let (vol, gl) = tet_geom(p)?;
    let weight = vol.abs() / 4.0;
    for (l, _) in gauss4() {
        let grads = t10_grads(l, gl);
        add_stiffness(&tet, &grads, weight, dmat, trips);
    }
    Ok(())
}

fn gauss4() -> [([f64; 4], f64); 4] {
    let beta = (1.0 - (0.2_f64).sqrt()) / 4.0;
    let alpha = 1.0 - 3.0 * beta;
    [
        ([alpha, beta, beta, beta], 0.25),
        ([beta, alpha, beta, beta], 0.25),
        ([beta, beta, alpha, beta], 0.25),
        ([beta, beta, beta, alpha], 0.25),
    ]
}

fn t10_grads(l: [f64; 4], gl: [[f64; 3]; 4]) -> [[f64; 3]; 10] {
    let mut partial = [[0.0; 4]; 10];
    for i in 0..4 {
        partial[i][i] = 4.0 * l[i] - 1.0;
    }
    let edges = [
        (0, 1, 4),
        (1, 2, 5),
        (2, 0, 6),
        (0, 3, 7),
        (1, 3, 8),
        (2, 3, 9),
    ];
    for (a, b, n) in edges {
        partial[n][a] = 4.0 * l[b];
        partial[n][b] = 4.0 * l[a];
    }
    let mut g = [[0.0; 3]; 10];
    for n in 0..10 {
        for k in 0..4 {
            for d in 0..3 {
                g[n][d] += partial[n][k] * gl[k][d];
            }
        }
    }
    g
}

fn t4_grads_at(nodes: &[[f64; 3]], tet: [u32; 4]) -> SimResult<[[f64; 3]; 4]> {
    let p = [
        nodes[tet[0] as usize],
        nodes[tet[1] as usize],
        nodes[tet[2] as usize],
        nodes[tet[3] as usize],
    ];
    Ok(tet_geom(p)?.1)
}

fn add_stiffness<const N: usize>(
    ids: &[u32; N],
    grads: &[[f64; 3]; N],
    weight: f64,
    dmat: &[[f64; 6]; 6],
    trips: &mut Vec<(u32, u32, f64)>,
) {
    let mut bcol = [[[0.0; 6]; 3]; N];
    for i in 0..N {
        let (gx, gy, gz) = (grads[i][0], grads[i][1], grads[i][2]);
        bcol[i][0] = [gx, 0.0, 0.0, gy, 0.0, gz];
        bcol[i][1] = [0.0, gy, 0.0, gx, gz, 0.0];
        bcol[i][2] = [0.0, 0.0, gz, 0.0, gy, gx];
    }
    let mut db = [[[0.0; 3]; 6]; N];
    for b in 0..N {
        for axis in 0..3 {
            for r in 0..6 {
                let mut s = 0.0;
                for c in 0..6 {
                    s += dmat[r][c] * bcol[b][axis][c];
                }
                db[b][r][axis] = s;
            }
        }
    }
    for a in 0..N {
        for b in 0..N {
            for ia in 0..3 {
                for ib in 0..3 {
                    let mut s = 0.0;
                    for r in 0..6 {
                        s += bcol[a][ia][r] * db[b][r][ib];
                    }
                    let val = weight * s;
                    if val != 0.0 {
                        trips.push((ids[a] * 3 + ia as u32, ids[b] * 3 + ib as u32, val));
                    }
                }
            }
        }
    }
}

fn stress_from<const N: usize>(
    grads: &[[f64; 3]; N],
    u: &[[f64; 3]; N],
    dmat: &[[f64; 6]; 6],
) -> [f64; 6] {
    let mut strain = [0.0; 6];
    for i in 0..N {
        let g = grads[i];
        let ui = u[i];
        strain[0] += g[0] * ui[0];
        strain[1] += g[1] * ui[1];
        strain[2] += g[2] * ui[2];
        strain[3] += g[1] * ui[0] + g[0] * ui[1];
        strain[4] += g[2] * ui[1] + g[1] * ui[2];
        strain[5] += g[0] * ui[2] + g[2] * ui[0];
    }
    let mut stress = [0.0; 6];
    for r in 0..6 {
        let mut s = 0.0;
        for c in 0..6 {
            s += dmat[r][c] * strain[c];
        }
        stress[r] = s;
    }
    stress
}

fn t4_stress_at_l(
    nodes: &[[f64; 3]],
    tet: [u32; 4],
    disp: &[[f64; 3]],
    _l: [f64; 4],
    dmat: &[[f64; 6]; 6],
) -> SimResult<[f64; 6]> {
    let grads = t4_grads_at(nodes, tet)?;
    let mut u = [[0.0; 3]; 4];
    for i in 0..4 {
        u[i] = disp[tet[i] as usize];
    }
    Ok(stress_from(&grads, &u, dmat))
}

fn t10_stress_at_l(
    nodes: &[[f64; 3]],
    tet: [u32; 10],
    disp: &[[f64; 3]],
    l: [f64; 4],
    dmat: &[[f64; 6]; 6],
) -> SimResult<[f64; 6]> {
    let p = [
        nodes[tet[0] as usize],
        nodes[tet[1] as usize],
        nodes[tet[2] as usize],
        nodes[tet[3] as usize],
    ];
    let gl = tet_geom(p)?.1;
    let grads = t10_grads(l, gl);
    let mut u = [[0.0; 3]; 10];
    for i in 0..10 {
        u[i] = disp[tet[i] as usize];
    }
    Ok(stress_from(&grads, &u, dmat))
}

fn t10_node_l(local: usize) -> [f64; 4] {
    match local {
        0 => [1.0, 0.0, 0.0, 0.0],
        1 => [0.0, 1.0, 0.0, 0.0],
        2 => [0.0, 0.0, 1.0, 0.0],
        3 => [0.0, 0.0, 0.0, 1.0],
        4 => [0.5, 0.5, 0.0, 0.0],
        5 => [0.0, 0.5, 0.5, 0.0],
        6 => [0.5, 0.0, 0.5, 0.0],
        7 => [0.5, 0.0, 0.0, 0.5],
        8 => [0.0, 0.5, 0.0, 0.5],
        9 => [0.0, 0.0, 0.5, 0.5],
        _ => [0.25; 4],
    }
}

fn barycentric(nodes: &[[f64; 3]], tet: [u32; 4], point: [f64; 3]) -> SimResult<Option<[f64; 4]>> {
    let p = [
        nodes[tet[0] as usize],
        nodes[tet[1] as usize],
        nodes[tet[2] as usize],
        nodes[tet[3] as usize],
    ];
    let (_, gl) = tet_geom(p)?;
    let d = sub3(point, p[0]);
    let l1 = dot3(gl[1], d);
    let l2 = dot3(gl[2], d);
    let l3 = dot3(gl[3], d);
    let l0 = 1.0 - l1 - l2 - l3;
    let l = [l0, l1, l2, l3];
    if l.iter().all(|v| *v >= -1e-7) {
        Ok(Some(l))
    } else {
        Ok(None)
    }
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct LameCompare {
    pub elements_used: usize,
    pub worst_hoop_rel: f64,
    pub worst_radial_over_p: f64,
}

/// Hoop and radial error of element centroids inside the wall, away from the
/// faceted inner and outer boundaries. Radial error is divided by pressure
/// because hoop-only relative error blows up where σr crosses zero.
pub fn compare_lame(
    solved: &FeaSolution,
    inner_r_mm: f64,
    outer_r_mm: f64,
    pressure_mpa: f64,
    nu: f64,
) -> SimResult<LameCompare> {
    let a = units::require_positive("inner_r_mm", inner_r_mm)?;
    let b = units::require_positive("outer_r_mm", outer_r_mm)?;
    let pressure = units::require_positive("pressure_mpa", pressure_mpa)?;
    let margin = 0.12 * (b - a);
    let mut worst_hoop: f64 = 0.0;
    let mut worst_radial: f64 = 0.0;
    let mut used = 0usize;
    for (centroid, stress) in solved
        .element_centroids_mm
        .iter()
        .zip(solved.element_stress_mpa.iter())
    {
        let r = radius_xy(*centroid);
        if r < a + margin || r > b - margin {
            continue;
        }
        let exact = super::analytical::lame_stress(a, b, pressure, r, nu)?;
        let (sr, st) = radial_hoop(stress, *centroid);
        let hoop_scale = exact.sigma_theta_mpa.abs();
        if hoop_scale > 0.0 {
            worst_hoop = worst_hoop.max((st - exact.sigma_theta_mpa).abs() / hoop_scale);
        }
        worst_radial = worst_radial.max((sr - exact.sigma_r_mpa).abs() / pressure);
        used += 1;
    }
    if used == 0 {
        return Err(SimError::new(
            "no Lamé sample elements fell inside the comparison band",
        ));
    }
    Ok(LameCompare {
        elements_used: used,
        worst_hoop_rel: nzero(worst_hoop),
        worst_radial_over_p: nzero(worst_radial),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn linear_disp(p: [f64; 3], eps: f64, nu: f64) -> [f64; 3] {
        [eps * p[0], -nu * eps * p[1], -nu * eps * p[2]]
    }

    #[test]
    fn single_t4_and_t10_reproduce_uniaxial_stress() {
        let e = 210_000.0;
        let nu = 0.3;
        let eps = 1.0e-4;
        let corners = [
            [0.0, 0.0, 0.0],
            [1.2, 0.05, 0.02],
            [0.1, 1.1, 0.04],
            [0.08, 0.2, 0.9],
        ];
        let mut nodes = corners.to_vec();
        let t4 = vec![[0, 1, 2, 3]];
        let t10 = promote_t10(&mut nodes, &t4);
        let mut u_t4 = vec![[0.0; 3]; 4];
        for i in 0..4 {
            u_t4[i] = linear_disp(nodes[i], eps, nu);
        }
        let dmat = elastic_d(e, nu);
        let s4 = t4_stress_at_l(&nodes[..4], t4[0], &u_t4, [0.25; 4], &dmat).unwrap();
        assert!(
            (s4[0] - e * eps).abs() / (e * eps) < 1e-8,
            "t4 σxx {}",
            s4[0]
        );
        assert!(s4[1].abs() < 1e-6, "t4 σyy {}", s4[1]);
        assert!(s4[2].abs() < 1e-6, "t4 σzz {}", s4[2]);
        assert!(s4[3].abs() < 1e-6 && s4[4].abs() < 1e-6 && s4[5].abs() < 1e-6);

        let mut u10 = vec![[0.0; 3]; nodes.len()];
        for i in 0..nodes.len() {
            u10[i] = linear_disp(nodes[i], eps, nu);
        }
        let s10 = t10_stress_at_l(&nodes, t10[0], &u10, [0.25; 4], &dmat).unwrap();
        assert!(
            (s10[0] - e * eps).abs() / (e * eps) < 1e-8,
            "t10 σxx {}",
            s10[0]
        );
        assert!(
            s10[1].abs() < 1e-5 && s10[2].abs() < 1e-5,
            "t10 lateral {:?} ",
            s10
        );
    }

    #[test]
    fn t10_patch_test_solves_the_interior() {
        let e = 210_000.0;
        let nu = 0.3;
        let eps = 1.0e-4;
        let mesh = box_beam_mesh(1.0, 1.0, 1.0, 2, 2, 2).unwrap();
        // box_beam_mesh centers Y/Z on the origin and runs X from 0 to length.
        // Shift it onto [0,1]^3 so the linear field is easy to read.
        let mut nodes: Vec<[f64; 3]> = mesh
            .nodes_mm
            .iter()
            .map(|p| [p[0], p[1] + 0.5, p[2] + 0.5])
            .collect();
        let t10 = promote_t10(&mut nodes, &mesh.tets);
        let mut constraints = Vec::new();
        for (i, p) in nodes.iter().enumerate() {
            let boundary = p[0] <= 1e-10
                || p[0] >= 1.0 - 1e-10
                || p[1] <= 1e-10
                || p[1] >= 1.0 - 1e-10
                || p[2] <= 1e-10
                || p[2] >= 1.0 - 1e-10;
            if boundary {
                let u = linear_disp(*p, eps, nu);
                for dof in 0..3 {
                    constraints.push(Constraint {
                        node: i,
                        dof,
                        value_mm: u[dof],
                    });
                }
            }
        }
        let problem = FeaProblem {
            forces_n: vec![[0.0; 3]; nodes.len()],
            nodes_mm: nodes.clone(),
            t4: Vec::new(),
            t10,
            youngs_modulus_mpa: e,
            poissons_ratio: nu,
            yield_strength_mpa: 300.0,
            constraints,
            solver: SolverKind::SkylineLdlt,
            element_d: None,
            nodal_rotation: Vec::new(),
        };
        let solved = solve_fea(&problem).unwrap();
        assert!(
            solved.relative_residual < 1e-8,
            "residual {}",
            solved.relative_residual
        );
        for (i, p) in nodes.iter().enumerate() {
            let expect = linear_disp(*p, eps, nu);
            for k in 0..3 {
                let scale = eps.max(expect[k].abs());
                assert!(
                    (solved.displacements_mm[i][k] - expect[k]).abs() <= 1e-8 * scale.max(1e-8),
                    "node {i} dof {k}: got {} expect {}",
                    solved.displacements_mm[i][k],
                    expect[k]
                );
            }
        }
        let sample = stress_at_point(&problem, &solved, [0.5, 0.5, 0.5])
            .unwrap()
            .unwrap();
        assert!((sample.stress_mpa[0] - e * eps).abs() / (e * eps) < 1e-6);
        assert!(sample.stress_mpa[1].abs() < 1e-4);
        assert!(sample.stress_mpa[2].abs() < 1e-4);
    }

    #[test]
    fn slender_cantilever_tracks_timoshenko() {
        use super::super::analytical::{
            bending_stress_mpa, cantilever_deflection, rectangular_section,
        };
        let (l, b, h, p, e, nu) = (120.0, 12.0, 6.0, 60.0, 210_000.0, 0.3);
        let problem = cantilever_rect_problem(
            l,
            b,
            h,
            p,
            12,
            2,
            2,
            e,
            nu,
            250.0,
            ElementOrder::T10,
            SolverKind::SkylineLdlt,
        )
        .unwrap();
        let solved = solve_fea(&problem).unwrap();
        let section = rectangular_section(b, h, nu).unwrap();
        let beam = cantilever_deflection(p, l, e, section, nu).unwrap();
        let tip = node_nearest(&problem.nodes_mm, [l, 0.0, 0.0]).unwrap();
        let numerical = -solved.displacements_mm[tip][1];
        let rel_u = (numerical - beam.deflection_mm).abs() / beam.deflection_mm;
        let sample = stress_at_point(&problem, &solved, [l * 0.5, h * 0.5, 0.0])
            .unwrap()
            .unwrap();
        let sigma = bending_stress_mpa(p, l, l * 0.5, h * 0.5, section.inertia_mm4).unwrap();
        let rel_s = (sample.stress_mpa[0] - sigma).abs() / sigma;
        assert!(
            rel_u < 0.02 && rel_s < 0.03 && solved.relative_residual < 1e-8,
            "rel_u {rel_u} numerical {numerical} analytical {} rel_s {rel_s} fea {} beam {sigma} residual {}",
            beam.deflection_mm,
            sample.stress_mpa[0],
            solved.relative_residual
        );
    }

    #[test]
    fn lame_quarter_tracks_the_closed_form() {
        let (a, b, p, e, nu) = (10.0, 20.0, 50.0, 210_000.0, 0.3);
        let problem = lame_quarter_problem(
            a,
            b,
            2.0,
            p,
            4,
            12,
            1,
            e,
            nu,
            250.0,
            ElementOrder::T10,
            SolverKind::SkylineLdlt,
        )
        .unwrap();
        let solved = solve_fea(&problem).unwrap();
        let cmp = compare_lame(&solved, a, b, p, nu).unwrap();
        assert!(
            cmp.elements_used > 10 && cmp.worst_hoop_rel < 0.01 && cmp.worst_radial_over_p < 0.012,
            "hoop {} radial {} elements {}",
            cmp.worst_hoop_rel,
            cmp.worst_radial_over_p,
            cmp.elements_used
        );
    }

    fn coarse_cantilever(order: ElementOrder, solver: SolverKind) -> FeaProblem {
        cantilever_rect_problem(
            80.0, 10.0, 10.0, 40.0, 6, 2, 2, 210_000.0, 0.3, 250.0, order, solver,
        )
        .unwrap()
    }

    #[test]
    fn t4_assembly_cancels_mid_solve() {
        let problem = coarse_cantilever(ElementOrder::T4, SolverKind::SkylineLdlt);
        assert!(
            problem.t4.len() > 16,
            "need enough tets to check mid-assembly"
        );
        solve_fea_cancellable(&problem, CancelToken::never()).unwrap();
        // Entry check plus the i=0 assembly check succeed; the next assembly check trips.
        let token = CancelToken::cancel_after_checks(2);
        let err = solve_fea_cancellable(&problem, &token).unwrap_err();
        assert!(err.canceled, "{}", err.message);
    }

    #[test]
    fn t10_assembly_cancels_mid_solve() {
        let problem = coarse_cantilever(ElementOrder::T10, SolverKind::PcgJacobi);
        assert!(
            problem.t10.len() > 8,
            "need enough tets to check mid-assembly"
        );
        solve_fea_cancellable(&problem, CancelToken::never()).unwrap();
        let token = CancelToken::cancel_after_checks(2);
        let err = solve_fea_cancellable(&problem, &token).unwrap_err();
        assert!(err.canceled, "{}", err.message);
    }

    #[test]
    fn fea_cancels_from_another_thread() {
        let problem = coarse_cantilever(ElementOrder::T10, SolverKind::SkylineLdlt);
        let token = CancelToken::new();
        let worker_token = token.clone();
        let worker = std::thread::spawn(move || solve_fea_cancellable(&problem, &worker_token));
        std::thread::sleep(std::time::Duration::from_millis(1));
        token.cancel();
        match worker.join().expect("FEA worker panicked") {
            Ok(_) => {
                let again = CancelToken::new();
                again.cancel();
                let problem = coarse_cantilever(ElementOrder::T4, SolverKind::SkylineLdlt);
                let err = solve_fea_cancellable(&problem, &again).unwrap_err();
                assert!(err.canceled);
            }
            Err(err) => assert!(err.canceled, "{}", err.message),
        }
    }
}
