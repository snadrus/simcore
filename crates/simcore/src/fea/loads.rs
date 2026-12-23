// SPDX-License-Identifier: MIT OR Apache-2.0

//! Consistent T3/T6 surface loads and T4/T10 body forces.
//!
//! Pressure is in MPa; positive pressure is into-face compression. Face force
//! is a total newton vector distributed by area. Gravity uses
//! `F_N = rho_eff_tonne_per_mm3 * V_mm3 * a_mm_s2`. Face torque is a total
//! N·mm about an origin and axis, applied as the linear tangential traction
//! `t = (T / I) (axis × r_perp)` with `I = ∫ |r_perp|² dA`.

use serde::{Deserialize, Serialize};

use crate::error::{SimError, SimResult};
use crate::kinematics::{add3, cross, dot3, norm3, scale3, sub3};
use crate::units::{self, density_tonne_per_mm3, nzero};

use super::fixtures::{expand_face_nodes, unit_vector};
use super::mesh::{tet_volume, tri_area};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum LoadSpec {
    Pressure {
        faces: Vec<Vec<u32>>,
        pressure_mpa: f64,
    },
    FaceForce {
        faces: Vec<Vec<u32>>,
        force_n: [f64; 3],
    },
    Gravity {
        acceleration_mm_s2: [f64; 3],
    },
    FaceTorque {
        faces: Vec<Vec<u32>>,
        origin: [f64; 3],
        axis: [f64; 3],
        torque_n_mm: f64,
    },
}

/// Add structured loads onto a nodal force vector. `rho_eff_g_cm3` is one
/// density per element, T4 then T10, already scaled by infill `phi`.
pub fn apply_loads(
    nodes_mm: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    loads: &[LoadSpec],
    rho_eff_g_cm3: &[f64],
    forces_n: &mut [[f64; 3]],
) -> SimResult<()> {
    if forces_n.len() != nodes_mm.len() {
        return Err(SimError::new("forces_n must have one vector per node"));
    }
    let n_elem = t4.len() + t10.len();
    if !rho_eff_g_cm3.is_empty() && rho_eff_g_cm3.len() != n_elem {
        return Err(SimError::new(format!(
            "element density length {} != element count {n_elem}",
            rho_eff_g_cm3.len()
        )));
    }
    for (li, load) in loads.iter().enumerate() {
        match load {
            LoadSpec::Pressure {
                faces,
                pressure_mpa,
            } => {
                let p = units::require_finite("pressure_mpa", *pressure_mpa)?;
                for face in faces {
                    add_pressure_face(nodes_mm, t4, t10, face, p, forces_n)?;
                }
            }
            LoadSpec::FaceForce { faces, force_n } => {
                for (k, c) in force_n.iter().enumerate() {
                    units::require_finite(&format!("face_force[{k}]"), *c)?;
                }
                add_face_force(nodes_mm, t4, t10, faces, *force_n, forces_n)?;
            }
            LoadSpec::Gravity {
                acceleration_mm_s2,
            } => {
                for (k, c) in acceleration_mm_s2.iter().enumerate() {
                    units::require_finite(&format!("gravity[{k}]"), *c)?;
                }
                add_gravity(nodes_mm, t4, t10, rho_eff_g_cm3, *acceleration_mm_s2, forces_n)?;
            }
            LoadSpec::FaceTorque {
                faces,
                origin,
                axis,
                torque_n_mm,
            } => {
                for (k, c) in origin.iter().enumerate() {
                    units::require_finite(&format!("face_torque origin[{k}]"), *c)?;
                }
                let a = unit_vector("face_torque axis", *axis)?;
                let t = units::require_finite("torque_n_mm", *torque_n_mm)?;
                add_face_torque(nodes_mm, t4, t10, faces, *origin, a, t, forces_n)?;
            }
        }
        let _ = li;
    }
    for f in forces_n.iter_mut() {
        for c in f.iter_mut() {
            *c = nzero(*c);
        }
    }
    Ok(())
}

fn add_pressure_face(
    nodes: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    face: &[u32],
    pressure: f64,
    forces: &mut [[f64; 3]],
) -> SimResult<()> {
    let ids = expand_face_nodes(nodes, t4, t10, face)?;
    let outward = outward_normal(nodes, t4, t10, [ids[0], ids[1], ids[2]])?;
    // Positive pressure is into-face compression: traction = -p * n_outward.
    let traction = scale3(outward, -pressure);
    integrate_traction(nodes, &ids, |_, _| traction, forces)
}

fn add_face_force(
    nodes: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    faces: &[Vec<u32>],
    force_n: [f64; 3],
    forces: &mut [[f64; 3]],
) -> SimResult<()> {
    if faces.is_empty() {
        return Err(SimError::new("face_force needs at least one face"));
    }
    let mut expanded = Vec::new();
    let mut area = 0.0;
    for face in faces {
        let ids = expand_face_nodes(nodes, t4, t10, face)?;
        area += tri_area(
            nodes[ids[0] as usize],
            nodes[ids[1] as usize],
            nodes[ids[2] as usize],
        );
        expanded.push(ids);
    }
    if area <= 0.0 {
        return Err(SimError::new("face_force faces have zero area"));
    }
    let traction = scale3(force_n, 1.0 / area);
    for ids in expanded {
        integrate_traction(nodes, &ids, |_, _| traction, forces)?;
    }
    Ok(())
}

fn add_face_torque(
    nodes: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    faces: &[Vec<u32>],
    origin: [f64; 3],
    axis: [f64; 3],
    torque: f64,
    forces: &mut [[f64; 3]],
) -> SimResult<()> {
    if faces.is_empty() {
        return Err(SimError::new("face_torque needs at least one face"));
    }
    let mut expanded = Vec::new();
    let mut inertia = 0.0;
    for face in faces {
        let ids = expand_face_nodes(nodes, t4, t10, face)?;
        inertia += face_polar_inertia(nodes, &ids, origin, axis);
        expanded.push(ids);
    }
    if inertia <= 1e-18 {
        return Err(SimError::new(
            "face_torque polar inertia is zero; faces lie on the torque axis",
        ));
    }
    let scale = torque / inertia;
    for ids in expanded {
        integrate_traction(
            nodes,
            &ids,
            |x, _n| {
                let r = sub3(x, origin);
                let r_perp = sub3(r, scale3(axis, dot3(r, axis)));
                scale3(cross(axis, r_perp), scale)
            },
            forces,
        )?;
    }
    Ok(())
}

fn add_gravity(
    nodes: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    rho_eff_g_cm3: &[f64],
    accel: [f64; 3],
    forces: &mut [[f64; 3]],
) -> SimResult<()> {
    if rho_eff_g_cm3.is_empty() {
        return Err(SimError::new(
            "gravity needs an effective density on every element",
        ));
    }
    for (i, tet) in t4.iter().enumerate() {
        let vol = tet_volume(nodes, *tet).abs();
        let mass = density_tonne_per_mm3(rho_eff_g_cm3[i]) * vol;
        let share = scale3(accel, mass / 4.0);
        for id in tet {
            let node = *id as usize;
            forces[node] = add3(forces[node], share);
        }
    }
    // Straight-sided T10, constant body force:
    // corner ∫ Ni dV = -V/20, mid-edge ∫ Ni dV = V/5.
    for (i, tet) in t10.iter().enumerate() {
        let corners = [tet[0], tet[1], tet[2], tet[3]];
        let vol = tet_volume(nodes, corners).abs();
        let mass = density_tonne_per_mm3(rho_eff_g_cm3[t4.len() + i]) * vol;
        let corner = scale3(accel, mass * (-1.0 / 20.0));
        let mid = scale3(accel, mass * (1.0 / 5.0));
        for local in 0..4 {
            let node = tet[local] as usize;
            forces[node] = add3(forces[node], corner);
        }
        for local in 4..10 {
            let node = tet[local] as usize;
            forces[node] = add3(forces[node], mid);
        }
    }
    Ok(())
}

fn integrate_traction(
    nodes: &[[f64; 3]],
    ids: &[u32],
    traction: impl Fn([f64; 3], [f64; 3]) -> [f64; 3],
    forces: &mut [[f64; 3]],
) -> SimResult<()> {
    if ids.len() == 3 {
        let p = [
            nodes[ids[0] as usize],
            nodes[ids[1] as usize],
            nodes[ids[2] as usize],
        ];
        let area = tri_area(p[0], p[1], p[2]);
        if area <= 0.0 {
            return Err(SimError::new("loaded T3 face has zero area"));
        }
        let n = face_normal(p[0], p[1], p[2]);
        for (l, w) in gauss_tri3() {
            let x = interp_t3(p, l);
            let t = traction(x, n);
            let weight = w * area;
            for i in 0..3 {
                let node = ids[i] as usize;
                forces[node] = add3(forces[node], scale3(t, l[i] * weight));
            }
        }
        return Ok(());
    }
    if ids.len() != 6 {
        return Err(SimError::new("loaded face must have 3 or 6 nodes"));
    }
    let p: Vec<[f64; 3]> = ids.iter().map(|id| nodes[*id as usize]).collect();
    let area = tri_area(p[0], p[1], p[2]);
    if area <= 0.0 {
        return Err(SimError::new("loaded T6 face has zero area"));
    }
    let n = face_normal(p[0], p[1], p[2]);
    for (l, w) in gauss_tri7() {
        let shape = tri6(l);
        let mut x = [0.0; 3];
        for i in 0..6 {
            x = add3(x, scale3(p[i], shape[i]));
        }
        let t = traction(x, n);
        let weight = w * area;
        for i in 0..6 {
            let node = ids[i] as usize;
            forces[node] = add3(forces[node], scale3(t, shape[i] * weight));
        }
    }
    Ok(())
}

fn face_polar_inertia(nodes: &[[f64; 3]], ids: &[u32], origin: [f64; 3], axis: [f64; 3]) -> f64 {
    let mut inertia = 0.0;
    let sample = |x: [f64; 3]| {
        let r = sub3(x, origin);
        let r_perp = sub3(r, scale3(axis, dot3(r, axis)));
        dot3(r_perp, r_perp)
    };
    if ids.len() == 3 {
        let p = [
            nodes[ids[0] as usize],
            nodes[ids[1] as usize],
            nodes[ids[2] as usize],
        ];
        let area = tri_area(p[0], p[1], p[2]);
        for (l, w) in gauss_tri3() {
            inertia += w * area * sample(interp_t3(p, l));
        }
    } else {
        let p: Vec<[f64; 3]> = ids.iter().map(|id| nodes[*id as usize]).collect();
        let area = tri_area(p[0], p[1], p[2]);
        for (l, w) in gauss_tri7() {
            let shape = tri6(l);
            let mut x = [0.0; 3];
            for i in 0..6 {
                x = add3(x, scale3(p[i], shape[i]));
            }
            inertia += w * area * sample(x);
        }
    }
    inertia
}

/// Net moment of the nodal forces about `origin`, projected on `axis`.
pub fn nodal_torque_n_mm(
    nodes: &[[f64; 3]],
    forces: &[[f64; 3]],
    origin: [f64; 3],
    axis: [f64; 3],
) -> f64 {
    let mut moment = [0.0; 3];
    for (p, f) in nodes.iter().zip(forces.iter()) {
        moment = add3(moment, cross(sub3(*p, origin), *f));
    }
    dot3(moment, axis)
}

pub fn force_sum(forces: &[[f64; 3]]) -> [f64; 3] {
    let mut s = [0.0; 3];
    for f in forces {
        s = add3(s, *f);
    }
    s
}

pub fn mesh_volume(nodes: &[[f64; 3]], t4: &[[u32; 4]], t10: &[[u32; 10]]) -> f64 {
    let mut v = 0.0;
    for tet in t4 {
        v += tet_volume(nodes, *tet).abs();
    }
    for tet in t10 {
        v += tet_volume(nodes, [tet[0], tet[1], tet[2], tet[3]]).abs();
    }
    v
}

fn outward_normal(
    nodes: &[[f64; 3]],
    t4: &[[u32; 4]],
    t10: &[[u32; 10]],
    corners: [u32; 3],
) -> SimResult<[f64; 3]> {
    let mut key = corners;
    key.sort_unstable();
    let opposite = if !t10.is_empty() {
        t10.iter().find_map(|tet| opposite_vertex_t10(*tet, key))
    } else {
        t4.iter().find_map(|tet| opposite_vertex_t4(*tet, key))
    };
    let Some(opp) = opposite else {
        return Err(SimError::new("pressure face is not attached to an element"));
    };
    let a = nodes[corners[0] as usize];
    let b = nodes[corners[1] as usize];
    let c = nodes[corners[2] as usize];
    let mut n = cross(sub3(b, a), sub3(c, a));
    let centroid = scale3(add3(add3(a, b), c), 1.0 / 3.0);
    if dot3(n, sub3(nodes[opp as usize], centroid)) > 0.0 {
        n = scale3(n, -1.0);
    }
    let len = norm3(n);
    if len < 1e-18 {
        return Err(SimError::new("pressure face has zero area"));
    }
    Ok(scale3(n, 1.0 / len))
}

fn opposite_vertex_t4(tet: [u32; 4], key: [u32; 3]) -> Option<u32> {
    let mut ids = tet.to_vec();
    ids.sort_unstable();
    if key.iter().all(|id| ids.contains(id)) {
        tet.iter().copied().find(|id| !key.contains(id))
    } else {
        None
    }
}

fn opposite_vertex_t10(tet: [u32; 10], key: [u32; 3]) -> Option<u32> {
    opposite_vertex_t4([tet[0], tet[1], tet[2], tet[3]], key)
}

fn face_normal(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> [f64; 3] {
    let n = cross(sub3(b, a), sub3(c, a));
    let len = norm3(n).max(1e-30);
    scale3(n, 1.0 / len)
}

fn interp_t3(p: [[f64; 3]; 3], l: [f64; 3]) -> [f64; 3] {
    add3(add3(scale3(p[0], l[0]), scale3(p[1], l[1])), scale3(p[2], l[2]))
}

fn tri6(l: [f64; 3]) -> [f64; 6] {
    [
        l[0] * (2.0 * l[0] - 1.0),
        l[1] * (2.0 * l[1] - 1.0),
        l[2] * (2.0 * l[2] - 1.0),
        4.0 * l[0] * l[1],
        4.0 * l[1] * l[2],
        4.0 * l[2] * l[0],
    ]
}

/// Degree-2 triangle rule. Weights sum to 1/2 in barycentric area, here
/// already scaled so they sum to 1.
fn gauss_tri3() -> [([f64; 3], f64); 3] {
    [
        ([2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0], 1.0 / 3.0),
        ([1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0], 1.0 / 3.0),
        ([1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0], 1.0 / 3.0),
    ]
}

/// Dunavant degree-5 rule. Weights sum to 1.
fn gauss_tri7() -> [([f64; 3], f64); 7] {
    let a1 = 0.059_715_871_789_770;
    let b1 = 0.470_142_064_105_115;
    let a2 = 0.797_426_985_353_087;
    let b2 = 0.101_286_507_323_456;
    let w0 = 0.225;
    let w1 = 0.132_394_152_788_506;
    let w2 = 0.125_939_180_544_827;
    [
        ([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], w0),
        ([a1, b1, b1], w1),
        ([b1, a1, b1], w1),
        ([b1, b1, a1], w1),
        ([a2, b2, b2], w2),
        ([b2, a2, b2], w2),
        ([b2, b2, a2], w2),
    ]
}
