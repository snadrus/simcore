// SPDX-License-Identifier: MIT OR Apache-2.0

//! Structured tet meshes. Every hex uses the same 6-tet split, which is
//! face-conforming between neighbours. T10 nodes are inserted at edge
//! midpoints in tet-then-edge order via a `BTreeMap`, so numbering is fixed.

use std::collections::BTreeMap;

use crate::error::{SimError, SimResult};
use crate::kinematics::{add3, cross, dot3, norm3, scale3, sub3};
use crate::units;

#[derive(Debug, Clone)]
pub struct TetMesh {
    pub nodes_mm: Vec<[f64; 3]>,
    pub tets: Vec<[u32; 4]>,
}

pub fn box_beam_mesh(
    length_mm: f64,
    width_mm: f64,
    height_mm: f64,
    nx: usize,
    ny: usize,
    nz: usize,
) -> SimResult<TetMesh> {
    let length_mm = units::require_positive("length_mm", length_mm)?;
    let width_mm = units::require_positive("width_mm", width_mm)?;
    let height_mm = units::require_positive("height_mm", height_mm)?;
    if nx == 0 || ny == 0 || nz == 0 {
        return Err(SimError::new("beam divisions must be >= 1"));
    }
    let sx = nx + 1;
    let sy = ny + 1;
    let sz = nz + 1;
    let mut nodes = Vec::with_capacity(sx * sy * sz);
    for k in 0..sz {
        let z = -width_mm * 0.5 + width_mm * (k as f64) / (nz as f64);
        for j in 0..sy {
            let y = -height_mm * 0.5 + height_mm * (j as f64) / (ny as f64);
            for i in 0..sx {
                let x = length_mm * (i as f64) / (nx as f64);
                nodes.push([x, y, z]);
            }
        }
    }
    let index = |i: usize, j: usize, k: usize| -> u32 { (i + sx * (j + sy * k)) as u32 };
    let mut tets = Vec::with_capacity(nx * ny * nz * 6);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let n = [
                    index(i, j, k),
                    index(i + 1, j, k),
                    index(i + 1, j + 1, k),
                    index(i, j + 1, k),
                    index(i, j, k + 1),
                    index(i + 1, j, k + 1),
                    index(i + 1, j + 1, k + 1),
                    index(i, j + 1, k + 1),
                ];
                push_hex_tets(&mut tets, n);
            }
        }
    }
    Ok(TetMesh {
        nodes_mm: nodes,
        tets,
    })
}

/// Quarter of a pressurized tube, θ from 0 (+X) to π/2 (+Y), for plane strain.
pub fn lame_quarter_mesh(
    inner_r_mm: f64,
    outer_r_mm: f64,
    height_mm: f64,
    nr: usize,
    nth: usize,
    nz: usize,
) -> SimResult<TetMesh> {
    let a = units::require_positive("inner_r_mm", inner_r_mm)?;
    let b = units::require_positive("outer_r_mm", outer_r_mm)?;
    let height = units::require_positive("height_mm", height_mm)?;
    if b <= a {
        return Err(SimError::new("outer radius must exceed inner radius"));
    }
    if nr == 0 || nth == 0 || nz == 0 {
        return Err(SimError::new("cylinder divisions must be >= 1"));
    }
    let sr = nr + 1;
    let st = nth + 1;
    let sz = nz + 1;
    let mut nodes = Vec::with_capacity(sr * st * sz);
    for iz in 0..sz {
        let z = height * (iz as f64) / (nz as f64);
        for ith in 0..st {
            let th = std::f64::consts::FRAC_PI_2 * (ith as f64) / (nth as f64);
            let (mut s, mut c) = th.sin_cos();
            if ith == 0 {
                s = 0.0;
                c = 1.0;
            } else if ith == nth {
                s = 1.0;
                c = 0.0;
            }
            for ir in 0..sr {
                let r = a + (b - a) * (ir as f64) / (nr as f64);
                nodes.push([r * c, r * s, z]);
            }
        }
    }
    let index = |ir: usize, ith: usize, iz: usize| -> u32 { (ir + sr * (ith + st * iz)) as u32 };
    let mut tets = Vec::with_capacity(nr * nth * nz * 6);
    for iz in 0..nz {
        for ith in 0..nth {
            for ir in 0..nr {
                // Local (r, θ, z) matches the unit-hex (x, y, z) orientation.
                let n = [
                    index(ir, ith, iz),
                    index(ir + 1, ith, iz),
                    index(ir + 1, ith + 1, iz),
                    index(ir, ith + 1, iz),
                    index(ir, ith, iz + 1),
                    index(ir + 1, ith, iz + 1),
                    index(ir + 1, ith + 1, iz + 1),
                    index(ir, ith + 1, iz + 1),
                ];
                push_hex_tets(&mut tets, n);
            }
        }
    }
    Ok(TetMesh {
        nodes_mm: nodes,
        tets,
    })
}

fn push_hex_tets(tets: &mut Vec<[u32; 4]>, n: [u32; 8]) {
    tets.push([n[0], n[1], n[2], n[6]]);
    tets.push([n[0], n[2], n[3], n[6]]);
    tets.push([n[0], n[3], n[7], n[6]]);
    tets.push([n[0], n[7], n[4], n[6]]);
    tets.push([n[0], n[4], n[5], n[6]]);
    tets.push([n[0], n[5], n[1], n[6]]);
}

pub fn tet_volume(nodes: &[[f64; 3]], tet: [u32; 4]) -> f64 {
    let p = corners(nodes, tet);
    let c0 = sub3(p[1], p[0]);
    let c1 = sub3(p[2], p[0]);
    let c2 = sub3(p[3], p[0]);
    dot3(c0, cross(c1, c2)) / 6.0
}

pub fn promote_t10(nodes: &mut Vec<[f64; 3]>, tets: &[[u32; 4]]) -> Vec<[u32; 10]> {
    let mut mids: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    let mut out = Vec::with_capacity(tets.len());
    let edges = [
        (0, 1, 4),
        (1, 2, 5),
        (2, 0, 6),
        (0, 3, 7),
        (1, 3, 8),
        (2, 3, 9),
    ];
    for tet in tets {
        let mut n = [0u32; 10];
        n[0] = tet[0];
        n[1] = tet[1];
        n[2] = tet[2];
        n[3] = tet[3];
        for (a, b, slot) in edges {
            let i = tet[a];
            let j = tet[b];
            let key = if i < j { (i, j) } else { (j, i) };
            let id = if let Some(id) = mids.get(&key).copied() {
                id
            } else {
                let id = nodes.len() as u32;
                let mid = scale3(add3(nodes[i as usize], nodes[j as usize]), 0.5);
                nodes.push(mid);
                mids.insert(key, id);
                id
            };
            n[slot] = id;
        }
        out.push(n);
    }
    out
}

fn corners(nodes: &[[f64; 3]], tet: [u32; 4]) -> [[f64; 3]; 4] {
    [
        nodes[tet[0] as usize],
        nodes[tet[1] as usize],
        nodes[tet[2] as usize],
        nodes[tet[3] as usize],
    ]
}

/// Face counts. A conforming mesh has only 1 (boundary) and 2 (interior).
pub fn face_histogram(tets: &[[u32; 4]]) -> BTreeMap<usize, usize> {
    let mut counts: BTreeMap<[u32; 3], usize> = BTreeMap::new();
    for tet in tets {
        for face in [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]] {
            let mut key = [tet[face[0]], tet[face[1]], tet[face[2]]];
            key.sort_unstable();
            *counts.entry(key).or_insert(0) += 1;
        }
    }
    let mut hist = BTreeMap::new();
    for count in counts.values() {
        *hist.entry(*count).or_insert(0) += 1;
    }
    hist
}

const T10_FACES: [[usize; 6]; 4] = [
    [0, 1, 2, 4, 5, 6],
    [0, 1, 3, 4, 8, 7],
    [0, 2, 3, 6, 9, 7],
    [1, 2, 3, 5, 9, 8],
];

pub fn boundary_t4(tets: &[[u32; 4]]) -> Vec<[u32; 3]> {
    let mut map = BTreeMap::<[u32; 3], (i32, [u32; 3])>::new();
    for tet in tets {
        for local in [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]] {
            let face = [tet[local[0]], tet[local[1]], tet[local[2]]];
            let mut key = face;
            key.sort_unstable();
            if let Some(entry) = map.get_mut(&key) {
                entry.0 += 1;
            } else {
                map.insert(key, (1, face));
            }
        }
    }
    map.into_iter()
        .filter_map(|(_, (count, face))| if count == 1 { Some(face) } else { None })
        .collect()
}

pub fn boundary_t10(tets: &[[u32; 10]]) -> Vec<[u32; 6]> {
    let mut map: BTreeMap<[u32; 3], (i32, [u32; 6], [u32; 4])> = BTreeMap::new();
    for tet in tets {
        let corners = [tet[0], tet[1], tet[2], tet[3]];
        for local in T10_FACES {
            let face = [
                tet[local[0]],
                tet[local[1]],
                tet[local[2]],
                tet[local[3]],
                tet[local[4]],
                tet[local[5]],
            ];
            let mut key = [face[0], face[1], face[2]];
            key.sort_unstable();
            if let Some(entry) = map.get_mut(&key) {
                entry.0 += 1;
            } else {
                map.insert(key, (1, face, corners));
            }
        }
    }
    let mut faces = Vec::new();
    for (_key, (count, face, corners)) in map {
        if count == 1 {
            let _ = corners;
            faces.push(face);
        }
    }
    faces
}

pub fn tri_area(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    0.5 * norm3(cross(sub3(b, a), sub3(c, a)))
}

pub fn add_traction_t6(
    nodes: &[[f64; 3]],
    face: [u32; 6],
    traction: [f64; 3],
    forces: &mut [[f64; 3]],
) {
    let area = tri_area(
        nodes[face[0] as usize],
        nodes[face[1] as usize],
        nodes[face[2] as usize],
    );
    const PTS: [[f64; 3]; 3] = [
        [2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0],
        [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0],
        [1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0],
    ];
    for l in PTS {
        let n = tri6(l);
        let w = area / 3.0;
        for i in 0..6 {
            let node = face[i] as usize;
            for d in 0..3 {
                forces[node][d] += n[i] * w * traction[d];
            }
        }
    }
}

pub fn add_traction_t3(
    nodes: &[[f64; 3]],
    face: [u32; 3],
    traction: [f64; 3],
    forces: &mut [[f64; 3]],
) {
    let area = tri_area(
        nodes[face[0] as usize],
        nodes[face[1] as usize],
        nodes[face[2] as usize],
    );
    let share = area / 3.0;
    for i in 0..3 {
        let node = face[i] as usize;
        for d in 0..3 {
            forces[node][d] += share * traction[d];
        }
    }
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

pub fn element_centroid4(nodes: &[[f64; 3]], tet: [u32; 4]) -> [f64; 3] {
    let mut c = [0.0; 3];
    for id in tet {
        let p = nodes[id as usize];
        c = add3(c, p);
    }
    scale3(c, 0.25)
}

pub fn radius_xy(p: [f64; 3]) -> f64 {
    (p[0] * p[0] + p[1] * p[1]).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_hex_has_unit_volume_and_conforming_faces() {
        let mesh = box_beam_mesh(1.0, 1.0, 1.0, 1, 1, 1).unwrap();
        // The beam helper centers Y and Z, so the hex is not the unit cube
        // positioned at the origin, but its volume is still 1.
        let vol: f64 = mesh
            .tets
            .iter()
            .map(|t| tet_volume(&mesh.nodes_mm, *t))
            .sum();
        assert!((vol - 1.0).abs() < 1e-12, "volume {vol}");
        assert!(mesh
            .tets
            .iter()
            .all(|t| tet_volume(&mesh.nodes_mm, *t) > 0.0));
        let hist = face_histogram(&mesh.tets);
        assert!(hist.keys().all(|k| *k == 1 || *k == 2), "{hist:?}");
    }

    #[test]
    fn two_hexes_share_one_interface() {
        let mesh = box_beam_mesh(2.0, 1.0, 1.0, 2, 1, 1).unwrap();
        let hist = face_histogram(&mesh.tets);
        assert!(hist.keys().all(|k| *k == 1 || *k == 2), "{hist:?}");
        let vol: f64 = mesh
            .tets
            .iter()
            .map(|t| tet_volume(&mesh.nodes_mm, *t))
            .sum();
        assert!((vol - 2.0).abs() < 1e-12);
    }

    #[test]
    fn lame_quarter_volume_is_positive_and_closed() {
        let mesh = lame_quarter_mesh(10.0, 20.0, 2.0, 2, 4, 1).unwrap();
        assert!(mesh
            .tets
            .iter()
            .all(|t| tet_volume(&mesh.nodes_mm, *t) > 0.0));
        let hist = face_histogram(&mesh.tets);
        assert!(hist.keys().all(|k| *k == 1 || *k == 2), "{hist:?}");
        let vol: f64 = mesh
            .tets
            .iter()
            .map(|t| tet_volume(&mesh.nodes_mm, *t))
            .sum();
        let exact = 0.25 * std::f64::consts::PI * (400.0 - 100.0) * 2.0;
        // Faceting makes the mesh slightly smaller than the true quarter annulus.
        assert!(vol > 0.95 * exact && vol < exact, "vol {vol} exact {exact}");
    }
}
