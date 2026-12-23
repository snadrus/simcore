// SPDX-License-Identifier: MIT OR Apache-2.0

//! Structured static fixtures: fixed clamps, frictionless sliders, and
//! cylindrical pins. Oblique constraints are applied by an exact orthogonal
//! nodal-frame rotation, never by a penalty spring.

use serde::{Deserialize, Serialize};

use crate::error::{SimError, SimResult};
use crate::kinematics::{cross, dot3, norm3, scale3, sub3};
use crate::units::{self, nzero};

use super::mesh::{boundary_t4, boundary_t10};
use super::solid::Constraint;

const AXIS_TOL: f64 = 1.0e-12;
const ON_AXIS_TOL: f64 = 1.0e-10;

/// Identity nodal frame: local XYZ = world XYZ.
pub fn identity_frame() -> [[f64; 3]; 3] {
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum FixtureSpec {
    Fixed {
        #[serde(default)]
        nodes: Vec<usize>,
        #[serde(default)]
        faces: Vec<Vec<u32>>,
    },
    Slider {
        #[serde(default)]
        nodes: Vec<usize>,
        #[serde(default)]
        faces: Vec<Vec<u32>>,
        normal: [f64; 3],
    },
    CylindricalPin {
        #[serde(default)]
        nodes: Vec<usize>,
        #[serde(default)]
        faces: Vec<Vec<u32>>,
        origin: [f64; 3],
        axis: [f64; 3],
        #[serde(default = "default_axial")]
        axial: bool,
    },
}

fn default_axial() -> bool {
    true
}

#[derive(Debug, Clone)]
pub struct AppliedFixtures {
    pub constraints: Vec<Constraint>,
    pub nodal_rotation: Vec<[[f64; 3]; 3]>,
    pub independent_equations: usize,
}

/// Expand structured fixtures onto a mesh. Existing node-level Dirichlet
/// constraints stay in the world frame and may be mixed with fixtures.
pub fn apply_fixtures(
    nodes_mm: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    fixtures: &[FixtureSpec],
    existing: &[Constraint],
) -> SimResult<AppliedFixtures> {
    let nnodes = nodes_mm.len();
    let mut rotation = vec![identity_frame(); nnodes];
    let mut framed = vec![false; nnodes];
    let mut constraints = existing.to_vec();
    for c in existing {
        if c.node >= nnodes || c.dof > 2 {
            return Err(SimError::new(format!(
                "constraint node {} dof {} is out of range",
                c.node, c.dof
            )));
        }
    }

    for (fi, fixture) in fixtures.iter().enumerate() {
        match fixture {
            FixtureSpec::Fixed { nodes, faces } => {
                let ids = collect_nodes(nodes_mm, t4, t10, nodes, faces, fi)?;
                for node in ids {
                    if framed[node] {
                        return Err(SimError::new(format!(
                            "fixture {fi}: node {node} already has a local slider or pin frame"
                        )));
                    }
                    for dof in 0..3 {
                        constraints.push(Constraint {
                            node,
                            dof,
                            value_mm: 0.0,
                        });
                    }
                }
            }
            FixtureSpec::Slider {
                nodes,
                faces,
                normal,
            } => {
                let n = unit_vector("slider normal", *normal)?;
                let frame = slider_frame(n)?;
                let ids = collect_nodes(nodes_mm, t4, t10, nodes, faces, fi)?;
                for node in ids {
                    set_frame(&mut rotation, &mut framed, node, frame, fi)?;
                    constraints.push(Constraint {
                        node,
                        dof: 0,
                        value_mm: 0.0,
                    });
                }
            }
            FixtureSpec::CylindricalPin {
                nodes,
                faces,
                origin,
                axis,
                axial,
            } => {
                for (k, c) in origin.iter().enumerate() {
                    units::require_finite(&format!("cylindrical_pin origin[{k}]"), *c)?;
                }
                let a = unit_vector("cylindrical_pin axis", *axis)?;
                let ids = collect_nodes(nodes_mm, t4, t10, nodes, faces, fi)?;
                for node in ids {
                    let frame = pin_frame(nodes_mm[node], *origin, a)?;
                    set_frame(&mut rotation, &mut framed, node, frame, fi)?;
                    constraints.push(Constraint {
                        node,
                        dof: 0,
                        value_mm: 0.0,
                    });
                    if *axial {
                        constraints.push(Constraint {
                            node,
                            dof: 2,
                            value_mm: 0.0,
                        });
                    }
                }
            }
        }
    }

    for c in existing {
        if framed[c.node] {
            return Err(SimError::new(format!(
                "node {} has both a world-frame Dirichlet constraint and a slider or pin frame",
                c.node
            )));
        }
    }

    let independent_equations = count_independent(&constraints);
    Ok(AppliedFixtures {
        constraints,
        nodal_rotation: rotation,
        independent_equations,
    })
}

fn count_independent(constraints: &[Constraint]) -> usize {
    let mut keys: Vec<(usize, usize)> = constraints.iter().map(|c| (c.node, c.dof)).collect();
    keys.sort_unstable();
    keys.dedup();
    keys.len()
}

fn set_frame(
    rotation: &mut [[[f64; 3]; 3]],
    framed: &mut [bool],
    node: usize,
    frame: [[f64; 3]; 3],
    fixture: usize,
) -> SimResult<()> {
    if framed[node] {
        return Err(SimError::new(format!(
            "fixture {fixture}: node {node} already has a local slider or pin frame"
        )));
    }
    rotation[node] = frame;
    framed[node] = true;
    Ok(())
}

fn collect_nodes(
    nodes_mm: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    nodes: &[usize],
    faces: &[Vec<u32>],
    fixture: usize,
) -> SimResult<Vec<usize>> {
    if nodes.is_empty() && faces.is_empty() {
        return Err(SimError::new(format!(
            "fixture {fixture} needs nodes or faces"
        )));
    }
    let mut ids = Vec::new();
    for &node in nodes {
        if node >= nodes_mm.len() {
            return Err(SimError::new(format!(
                "fixture {fixture}: node {node} is out of range"
            )));
        }
        ids.push(node);
    }
    for face in faces {
        for id in expand_face_nodes(nodes_mm, t4, t10, face)? {
            ids.push(id as usize);
        }
    }
    ids.sort_unstable();
    ids.dedup();
    Ok(ids)
}

/// Expand a 3-node or 6-node face specification to every mesh node on that face.
pub fn expand_face_nodes(
    nodes_mm: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    face: &[u32],
) -> SimResult<Vec<u32>> {
    if face.len() != 3 && face.len() != 6 {
        return Err(SimError::new(
            "face must list 3 corner nodes or 6 T6 nodes",
        ));
    }
    for &id in face {
        if id as usize >= nodes_mm.len() {
            return Err(SimError::new(format!("face node {id} is out of range")));
        }
    }
    let mut corners = [face[0], face[1], face[2]];
    corners.sort_unstable();
    if !t10.is_empty() {
        for boundary in boundary_t10(t10) {
            let mut key = [boundary[0], boundary[1], boundary[2]];
            key.sort_unstable();
            if key == corners {
                return Ok(boundary.to_vec());
            }
        }
        return Err(SimError::new(format!(
            "face {:?} is not a T10 boundary face",
            &face[..3]
        )));
    }
    if !t4.is_empty() {
        for boundary in boundary_t4(t4) {
            let mut key = boundary;
            key.sort_unstable();
            if key == corners {
                return Ok(boundary.to_vec());
            }
        }
        return Err(SimError::new(format!(
            "face {:?} is not a T4 boundary face",
            &face[..3]
        )));
    }
    Err(SimError::new("mesh has no elements"))
}

pub fn unit_vector(name: &str, v: [f64; 3]) -> SimResult<[f64; 3]> {
    for (k, c) in v.iter().enumerate() {
        units::require_finite(&format!("{name}[{k}]"), *c)?;
    }
    let n = norm3(v);
    if n < AXIS_TOL {
        return Err(SimError::new(format!("{name} must be a non-zero vector")));
    }
    Ok(scale3(v, 1.0 / n))
}

/// Columns: `[n, t1, t2]`. Local `u_n = u · n`.
pub fn slider_frame(normal: [f64; 3]) -> SimResult<[[f64; 3]; 3]> {
    let n = unit_vector("slider normal", normal)?;
    let helper = least_aligned(n);
    let t1 = unit_vector("slider tangent", cross(helper, n))?;
    let t2 = cross(n, t1);
    Ok(columns(n, t1, t2))
}

/// Columns: `[e_r, e_t, e_a]`.
pub fn pin_frame(point: [f64; 3], origin: [f64; 3], axis: [f64; 3]) -> SimResult<[[f64; 3]; 3]> {
    let a = unit_vector("cylindrical_pin axis", axis)?;
    let rel = sub3(point, origin);
    let axial = scale3(a, dot3(rel, a));
    let radial = sub3(rel, axial);
    let rlen = norm3(radial);
    let er = if rlen < ON_AXIS_TOL {
        let helper = least_aligned(a);
        unit_vector("pin radial", cross(helper, a))?
    } else {
        scale3(radial, 1.0 / rlen)
    };
    let et = unit_vector("pin tangent", cross(a, er))?;
    Ok(columns(er, et, a))
}

fn least_aligned(axis: [f64; 3]) -> [f64; 3] {
    let ax = axis[0].abs();
    let ay = axis[1].abs();
    let az = axis[2].abs();
    if ax <= ay && ax <= az {
        [1.0, 0.0, 0.0]
    } else if ay <= az {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    }
}

fn columns(c0: [f64; 3], c1: [f64; 3], c2: [f64; 3]) -> [[f64; 3]; 3] {
    [
        [nzero(c0[0]), nzero(c1[0]), nzero(c2[0])],
        [nzero(c0[1]), nzero(c1[1]), nzero(c2[1])],
        [nzero(c0[2]), nzero(c1[2]), nzero(c2[2])],
    ]
}

pub fn rotate_to_world(r: [[f64; 3]; 3], local: [f64; 3]) -> [f64; 3] {
    [
        r[0][0] * local[0] + r[0][1] * local[1] + r[0][2] * local[2],
        r[1][0] * local[0] + r[1][1] * local[1] + r[1][2] * local[2],
        r[2][0] * local[0] + r[2][1] * local[1] + r[2][2] * local[2],
    ]
}

pub fn rotate_to_local(r: [[f64; 3]; 3], world: [f64; 3]) -> [f64; 3] {
    [
        r[0][0] * world[0] + r[1][0] * world[1] + r[2][0] * world[2],
        r[0][1] * world[0] + r[1][1] * world[1] + r[2][1] * world[2],
        r[0][2] * world[0] + r[1][2] * world[1] + r[2][2] * world[2],
    ]
}

pub fn frames_are_identity(frames: &[[[f64; 3]; 3]]) -> bool {
    frames.iter().all(|r| {
        (r[0][0] - 1.0).abs() < 1e-15
            && (r[1][1] - 1.0).abs() < 1e-15
            && (r[2][2] - 1.0).abs() < 1e-15
            && r[0][1].abs() < 1e-15
            && r[0][2].abs() < 1e-15
            && r[1][0].abs() < 1e-15
            && r[1][2].abs() < 1e-15
            && r[2][0].abs() < 1e-15
            && r[2][1].abs() < 1e-15
    })
}

/// Transform a world-frame lower-triangle stiffness into nodal local frames.
/// `u_world = R u_local`, so `K_local = R_i^T K_world R_j`.
pub fn transform_stiffness_to_local(
    nnodes: usize,
    lower_world: &[(u32, u32, f64)],
    frames: &[[[f64; 3]; 3]],
) -> Vec<(u32, u32, f64)> {
    if frames_are_identity(frames) {
        return lower_world.to_vec();
    }
    use std::collections::BTreeMap;
    let mut world: BTreeMap<(u32, u32), [[f64; 3]; 3]> = BTreeMap::new();
    for &(i, j, v) in lower_world {
        let ni = i / 3;
        let nj = j / 3;
        let ai = (i % 3) as usize;
        let aj = (j % 3) as usize;
        world.entry((ni, nj)).or_insert([[0.0; 3]; 3])[ai][aj] += v;
        if i != j {
            world.entry((nj, ni)).or_insert([[0.0; 3]; 3])[aj][ai] += v;
        }
    }
    let mut out = Vec::new();
    for (&(ni, nj), kw) in &world {
        if ni < nj {
            continue;
        }
        let ri = frames[ni as usize];
        let rj = frames[nj as usize];
        let mut kl = [[0.0; 3]; 3];
        for p in 0..3 {
            for q in 0..3 {
                let mut s = 0.0;
                for a in 0..3 {
                    for b in 0..3 {
                        s += ri[a][p] * kw[a][b] * rj[b][q];
                    }
                }
                kl[p][q] = s;
            }
        }
        for p in 0..3 {
            for q in 0..3 {
                let gi = ni * 3 + p as u32;
                let gj = nj * 3 + q as u32;
                if gi >= gj {
                    out.push((gi, gj, kl[p][q]));
                }
            }
        }
    }
    let _ = nnodes;
    super::linalg::coalesce_lower(out)
}

pub fn transform_forces_to_local(forces_n: &[[f64; 3]], frames: &[[[f64; 3]; 3]]) -> Vec<[f64; 3]> {
    forces_n
        .iter()
        .zip(frames.iter())
        .map(|(f, r)| rotate_to_local(*r, *f))
        .collect()
}

pub fn transform_disp_to_world(local: &[[f64; 3]], frames: &[[[f64; 3]; 3]]) -> Vec<[f64; 3]> {
    local
        .iter()
        .zip(frames.iter())
        .map(|(u, r)| rotate_to_world(*r, *u).map(nzero))
        .collect()
}

/// World-frame constraint residual `u · n` for a slider node.
pub fn slider_residual(u: [f64; 3], normal: [f64; 3]) -> f64 {
    dot3(u, normal)
}

pub fn pin_radial_axial(
    u: [f64; 3],
    point: [f64; 3],
    origin: [f64; 3],
    axis: [f64; 3],
) -> SimResult<(f64, f64, f64)> {
    let frame = pin_frame(point, origin, axis)?;
    let local = rotate_to_local(frame, u);
    Ok((local[0], local[1], local[2]))
}

