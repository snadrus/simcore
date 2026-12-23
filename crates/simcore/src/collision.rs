// SPDX-License-Identifier: MIT OR Apache-2.0

//! Deterministic triangle-mesh clearance.
//!
//! The BVH is a median split on centroid coordinates, with index tie-breaks,
//! so the same mesh always produces the same tree. Clearance is the exact
//! minimum of vertex–triangle and edge–edge distances, with segment–triangle
//! tests for piercing. Contact bisection stops at a caller tolerance
//! (0.01° or 0.001 mm in the oracle suite).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::cancel::CancelToken;
use crate::error::{SimError, SimResult};
use crate::kinematics::{self, Iso};
use crate::units::{self, nzero};

const LEAF: usize = 4;
const CLASH_EPS_MM: f64 = 1.0e-8;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TriangleMesh {
    pub vertices_mm: Vec<[f64; 3]>,
    pub triangles: Vec<[u32; 3]>,
    pub face_tags: Vec<i64>,
}

impl TriangleMesh {
    pub fn new(
        vertices_mm: Vec<[f64; 3]>,
        triangles: Vec<[u32; 3]>,
        face_tags: Vec<i64>,
    ) -> SimResult<Self> {
        validate_mesh(&vertices_mm, &triangles)?;
        let face_tags = if face_tags.is_empty() {
            (0..triangles.len() as i64).collect()
        } else if face_tags.len() != triangles.len() {
            return Err(SimError::new(
                "face_tags length must match the triangle count",
            ));
        } else {
            face_tags
        };
        Ok(Self {
            vertices_mm,
            triangles,
            face_tags,
        })
    }

    pub fn transformed(&self, frame: Iso) -> Self {
        Self {
            vertices_mm: self
                .vertices_mm
                .iter()
                .map(|p| frame.transform_point(*p))
                .collect(),
            triangles: self.triangles.clone(),
            face_tags: self.face_tags.clone(),
        }
    }

    /// Apply a rigid transform given as a 3×3 rotation and a translation in mm.
    pub fn transformed_rt(&self, rotation: [[f64; 3]; 3], translation_mm: [f64; 3]) -> Self {
        Self {
            vertices_mm: self
                .vertices_mm
                .iter()
                .map(|p| {
                    [
                        rotation[0][0] * p[0]
                            + rotation[0][1] * p[1]
                            + rotation[0][2] * p[2]
                            + translation_mm[0],
                        rotation[1][0] * p[0]
                            + rotation[1][1] * p[1]
                            + rotation[1][2] * p[2]
                            + translation_mm[1],
                        rotation[2][0] * p[0]
                            + rotation[2][1] * p[1]
                            + rotation[2][2] * p[2]
                            + translation_mm[2],
                    ]
                })
                .collect(),
            triangles: self.triangles.clone(),
            face_tags: self.face_tags.clone(),
        }
    }

    /// Apply a row-major rigid 4×4 matrix. The last row must be `[0, 0, 0, 1]`.
    pub fn transformed_matrix(&self, matrix: [[f64; 4]; 4]) -> SimResult<Self> {
        let (rotation, translation) = rigid_from_matrix(matrix)?;
        Ok(self.transformed_rt(rotation, translation))
    }

    pub fn translated(&self, delta: [f64; 3]) -> Self {
        Self {
            vertices_mm: self
                .vertices_mm
                .iter()
                .map(|p| kinematics::add3(*p, delta))
                .collect(),
            triangles: self.triangles.clone(),
            face_tags: self.face_tags.clone(),
        }
    }

    pub fn rotated_about(
        &self,
        origin: [f64; 3],
        axis: [f64; 3],
        angle_deg: f64,
    ) -> SimResult<Self> {
        let axis = kinematics::unit(axis, "rotation axis")?;
        let q = kinematics::quat_from_axis_angle(axis, units::deg_to_rad(angle_deg))?;
        let verts = self
            .vertices_mm
            .iter()
            .map(|p| {
                let d = kinematics::sub3(*p, origin);
                kinematics::add3(origin, kinematics::quat_rotate(q, d))
            })
            .collect();
        Ok(Self {
            vertices_mm: verts,
            triangles: self.triangles.clone(),
            face_tags: self.face_tags.clone(),
        })
    }
}

fn validate_mesh(vertices: &[[f64; 3]], triangles: &[[u32; 3]]) -> SimResult<()> {
    if vertices.is_empty() || triangles.is_empty() {
        return Err(SimError::new("mesh needs vertices and triangles"));
    }
    for (i, v) in vertices.iter().enumerate() {
        for (k, c) in v.iter().enumerate() {
            units::require_finite(&format!("vertex {i}[{k}]"), *c)?;
        }
    }
    let n = vertices.len() as u32;
    for (i, t) in triangles.iter().enumerate() {
        if t[0] >= n || t[1] >= n || t[2] >= n {
            return Err(SimError::new(format!("triangle {i} index out of range")));
        }
        if t[0] == t[1] || t[1] == t[2] || t[2] == t[0] {
            return Err(SimError::new(format!("triangle {i} is degenerate")));
        }
    }
    Ok(())
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Clearance {
    pub distance_mm: f64,
    pub clash: bool,
    pub point_a_mm: [f64; 3],
    pub point_b_mm: [f64; 3],
    pub tag_a: i64,
    pub tag_b: i64,
}

#[derive(Clone, Copy)]
struct Aabb {
    min: [f64; 3],
    max: [f64; 3],
}

impl Aabb {
    fn point(p: [f64; 3]) -> Self {
        Self { min: p, max: p }
    }

    fn union(self, other: Aabb) -> Self {
        Self {
            min: [
                self.min[0].min(other.min[0]),
                self.min[1].min(other.min[1]),
                self.min[2].min(other.min[2]),
            ],
            max: [
                self.max[0].max(other.max[0]),
                self.max[1].max(other.max[1]),
                self.max[2].max(other.max[2]),
            ],
        }
    }

    fn extent(self) -> [f64; 3] {
        [
            self.max[0] - self.min[0],
            self.max[1] - self.min[1],
            self.max[2] - self.min[2],
        ]
    }

    fn separation(self, other: Aabb) -> f64 {
        let dx = (self.min[0] - other.max[0])
            .max(other.min[0] - self.max[0])
            .max(0.0);
        let dy = (self.min[1] - other.max[1])
            .max(other.min[1] - self.max[1])
            .max(0.0);
        let dz = (self.min[2] - other.max[2])
            .max(other.min[2] - self.max[2])
            .max(0.0);
        (dx * dx + dy * dy + dz * dz).sqrt()
    }
}

struct Node {
    aabb: Aabb,
    left: i32,
    right: i32,
    start: u32,
    count: u32,
}

struct Bvh {
    nodes: Vec<Node>,
    order: Vec<u32>,
}

fn build_bvh(mesh: &TriangleMesh, cancel: &CancelToken) -> SimResult<Bvh> {
    let n = mesh.triangles.len();
    let mut order: Vec<u32> = (0..n as u32).collect();
    let mut nodes: Vec<Node> = Vec::new();
    if n == 0 {
        return Ok(Bvh { nodes, order });
    }
    fn rec(
        mesh: &TriangleMesh,
        order: &mut [u32],
        base: u32,
        nodes: &mut Vec<Node>,
        cancel: &CancelToken,
    ) -> SimResult<i32> {
        cancel.check()?;
        let mut aabb: Option<Aabb> = None;
        for idx in order.iter() {
            let tri = triangle(mesh, *idx);
            let box_ = Aabb::point(tri[0])
                .union(Aabb::point(tri[1]))
                .union(Aabb::point(tri[2]));
            aabb = Some(match aabb {
                None => box_,
                Some(prev) => prev.union(box_),
            });
        }
        let aabb = aabb.unwrap();
        let id = nodes.len() as i32;
        nodes.push(Node {
            aabb,
            left: -1,
            right: -1,
            start: base,
            count: order.len() as u32,
        });
        if order.len() <= LEAF {
            return Ok(id);
        }
        let ext = aabb.extent();
        let axis = if ext[0] >= ext[1] && ext[0] >= ext[2] {
            0
        } else if ext[1] >= ext[2] {
            1
        } else {
            2
        };
        order.sort_by(|i, j| {
            centroid(mesh, *i)[axis]
                .total_cmp(&centroid(mesh, *j)[axis])
                .then(i.cmp(j))
        });
        let mid = order.len() / 2;
        let left_same = centroid(mesh, order[0])[axis] == centroid(mesh, order[mid])[axis]
            && centroid(mesh, order[0])[axis] == centroid(mesh, order[order.len() - 1])[axis];
        if mid == 0 || left_same {
            return Ok(id);
        }
        let left = rec(mesh, &mut order[..mid], base, nodes, cancel)?;
        let right = rec(mesh, &mut order[mid..], base + mid as u32, nodes, cancel)?;
        nodes[id as usize].left = left;
        nodes[id as usize].right = right;
        nodes[id as usize].count = 0;
        Ok(id)
    }
    rec(mesh, &mut order, 0, &mut nodes, cancel)?;
    Ok(Bvh { nodes, order })
}

fn triangle(mesh: &TriangleMesh, index: u32) -> [[f64; 3]; 3] {
    let t = mesh.triangles[index as usize];
    [
        mesh.vertices_mm[t[0] as usize],
        mesh.vertices_mm[t[1] as usize],
        mesh.vertices_mm[t[2] as usize],
    ]
}

fn centroid(mesh: &TriangleMesh, index: u32) -> [f64; 3] {
    let t = triangle(mesh, index);
    [
        (t[0][0] + t[1][0] + t[2][0]) / 3.0,
        (t[0][1] + t[1][1] + t[2][1]) / 3.0,
        (t[0][2] + t[1][2] + t[2][2]) / 3.0,
    ]
}

struct Witness {
    distance: f64,
    point_a: [f64; 3],
    point_b: [f64; 3],
    tag_a: i64,
    tag_b: i64,
    tri_a: u32,
    tri_b: u32,
}

pub fn clearance(a: &TriangleMesh, b: &TriangleMesh) -> SimResult<Clearance> {
    clearance_cancellable(a, b, CancelToken::never())
}

pub fn clearance_cancellable(
    a: &TriangleMesh,
    b: &TriangleMesh,
    cancel: &CancelToken,
) -> SimResult<Clearance> {
    cancel.check()?;
    let ba = build_bvh(a, cancel)?;
    let bb = build_bvh(b, cancel)?;
    if ba.nodes.is_empty() || bb.nodes.is_empty() {
        return Err(SimError::new("cannot query an empty mesh"));
    }
    let mut best = Witness {
        distance: f64::INFINITY,
        point_a: [0.0; 3],
        point_b: [0.0; 3],
        tag_a: 0,
        tag_b: 0,
        tri_a: 0,
        tri_b: 0,
    };
    query(a, b, &ba, &bb, 0, 0, &mut best, cancel)?;
    if !best.distance.is_finite() {
        return Err(SimError::new("clearance query produced no witness"));
    }
    let clash = best.distance <= CLASH_EPS_MM;
    Ok(Clearance {
        distance_mm: if clash { 0.0 } else { nzero(best.distance) },
        clash,
        point_a_mm: sanitize(best.point_a),
        point_b_mm: sanitize(best.point_b),
        tag_a: best.tag_a,
        tag_b: best.tag_b,
    })
}

fn sanitize(p: [f64; 3]) -> [f64; 3] {
    [nzero(p[0]), nzero(p[1]), nzero(p[2])]
}

fn query(
    a: &TriangleMesh,
    b: &TriangleMesh,
    ba: &Bvh,
    bb: &Bvh,
    ia: i32,
    ib: i32,
    best: &mut Witness,
    cancel: &CancelToken,
) -> SimResult<()> {
    cancel.check()?;
    let na = &ba.nodes[ia as usize];
    let nb = &bb.nodes[ib as usize];
    if na.aabb.separation(nb.aabb) >= best.distance {
        return Ok(());
    }
    let a_leaf = na.left < 0;
    let b_leaf = nb.left < 0;
    if a_leaf && b_leaf {
        for ka in 0..na.count {
            let ta = ba.order[(na.start + ka) as usize];
            for kb in 0..nb.count {
                let tb = bb.order[(nb.start + kb) as usize];
                let (dist, pa, pb) = triangle_distance(triangle(a, ta), triangle(b, tb));
                if dist < best.distance {
                    best.distance = dist;
                    best.point_a = pa;
                    best.point_b = pb;
                    best.tag_a = a.face_tags[ta as usize];
                    best.tag_b = b.face_tags[tb as usize];
                    best.tri_a = ta;
                    best.tri_b = tb;
                }
            }
        }
        return Ok(());
    }
    let descend_a = !a_leaf && (b_leaf || na.aabb.extent_sum() >= nb.aabb.extent_sum());
    if descend_a {
        // Visit the nearer child first, tie-break by index, for pruning only.
        // The minimum itself does not depend on order; strict `<` keeps the
        // first witness in this fixed child order.
        query(a, b, ba, bb, na.left, ib, best, cancel)?;
        query(a, b, ba, bb, na.right, ib, best, cancel)?;
    } else {
        query(a, b, ba, bb, ia, nb.left, best, cancel)?;
        query(a, b, ba, bb, ia, nb.right, best, cancel)?;
    }
    Ok(())
}

impl Aabb {
    fn extent_sum(self) -> f64 {
        let e = self.extent();
        e[0] + e[1] + e[2]
    }
}

fn triangle_distance(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> (f64, [f64; 3], [f64; 3]) {
    for edge in edges(a) {
        if let Some(hit) = segment_triangle(edge[0], edge[1], b) {
            return (0.0, hit, hit);
        }
    }
    for edge in edges(b) {
        if let Some(hit) = segment_triangle(edge[0], edge[1], a) {
            return (0.0, hit, hit);
        }
    }
    let mut best = f64::INFINITY;
    let mut pa = a[0];
    let mut pb = b[0];
    for p in a {
        let q = closest_point_triangle(p, b);
        let d = kinematics::norm3(kinematics::sub3(p, q));
        if d < best {
            best = d;
            pa = p;
            pb = q;
        }
    }
    for p in b {
        let q = closest_point_triangle(p, a);
        let d = kinematics::norm3(kinematics::sub3(p, q));
        if d < best {
            best = d;
            pa = q;
            pb = p;
        }
    }
    for ea in edges(a) {
        for eb in edges(b) {
            let (c1, c2) = closest_segment_segment(ea[0], ea[1], eb[0], eb[1]);
            let d = kinematics::norm3(kinematics::sub3(c1, c2));
            if d < best {
                best = d;
                pa = c1;
                pb = c2;
            }
        }
    }
    if best < CLASH_EPS_MM {
        (0.0, pa, pb)
    } else {
        (best, pa, pb)
    }
}

fn edges(t: [[f64; 3]; 3]) -> [[[f64; 3]; 2]; 3] {
    [[t[0], t[1]], [t[1], t[2]], [t[2], t[0]]]
}

/// Ericson 5.1.5, closest point on a triangle to a point.
fn closest_point_triangle(p: [f64; 3], tri: [[f64; 3]; 3]) -> [f64; 3] {
    let (a, b, c) = (tri[0], tri[1], tri[2]);
    let ab = kinematics::sub3(b, a);
    let ac = kinematics::sub3(c, a);
    let ap = kinematics::sub3(p, a);
    let d1 = kinematics::dot3(ab, ap);
    let d2 = kinematics::dot3(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = kinematics::sub3(p, b);
    let d3 = kinematics::dot3(ab, bp);
    let d4 = kinematics::dot3(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return kinematics::add3(a, kinematics::scale3(ab, v));
    }
    let cp = kinematics::sub3(p, c);
    let d5 = kinematics::dot3(ab, cp);
    let d6 = kinematics::dot3(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return kinematics::add3(a, kinematics::scale3(ac, w));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return kinematics::add3(b, kinematics::scale3(kinematics::sub3(c, b), w));
    }
    let denom = va + vb + vc;
    if denom.abs() < 1e-30 {
        return a;
    }
    let v = vb / denom;
    let w = vc / denom;
    kinematics::add3(
        a,
        kinematics::add3(kinematics::scale3(ab, v), kinematics::scale3(ac, w)),
    )
}

/// Closest points on two segments. Degenerate segments are points.
fn closest_segment_segment(
    p1: [f64; 3],
    q1: [f64; 3],
    p2: [f64; 3],
    q2: [f64; 3],
) -> ([f64; 3], [f64; 3]) {
    let d1 = kinematics::sub3(q1, p1);
    let d2 = kinematics::sub3(q2, p2);
    let r = kinematics::sub3(p1, p2);
    let a = kinematics::dot3(d1, d1);
    let e = kinematics::dot3(d2, d2);
    let f = kinematics::dot3(d2, r);
    let c = kinematics::dot3(d1, r);
    let b = kinematics::dot3(d1, d2);
    let eps = 1e-14;
    if a <= eps && e <= eps {
        return (p1, p2);
    }
    if a <= eps {
        let t = (f / e).clamp(0.0, 1.0);
        return (p1, kinematics::add3(p2, kinematics::scale3(d2, t)));
    }
    if e <= eps {
        let s = (-c / a).clamp(0.0, 1.0);
        return (kinematics::add3(p1, kinematics::scale3(d1, s)), p2);
    }
    let denom = a * e - b * b;
    let mut s = if denom > eps * a * e {
        ((b * f - c * e) / denom).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let mut t = (b * s + f) / e;
    if t < 0.0 {
        t = 0.0;
        s = (-c / a).clamp(0.0, 1.0);
    } else if t > 1.0 {
        t = 1.0;
        s = ((b - c) / a).clamp(0.0, 1.0);
    }
    (
        kinematics::add3(p1, kinematics::scale3(d1, s)),
        kinematics::add3(p2, kinematics::scale3(d2, t)),
    )
}

fn segment_triangle(p: [f64; 3], q: [f64; 3], tri: [[f64; 3]; 3]) -> Option<[f64; 3]> {
    let dir = kinematics::sub3(q, p);
    let edge1 = kinematics::sub3(tri[1], tri[0]);
    let edge2 = kinematics::sub3(tri[2], tri[0]);
    let pvec = kinematics::cross(dir, edge2);
    let det = kinematics::dot3(edge1, pvec);
    let eps = 1e-12;
    if det.abs() < eps {
        let n = kinematics::cross(edge1, edge2);
        let plane = kinematics::dot3(n, kinematics::sub3(p, tri[0]));
        if plane.abs() > 1e-8 * kinematics::norm3(n).max(1.0) {
            return None;
        }
        // Coplanar: an interior overlap is caught by point–triangle or by a
        // crossing edge, both of which report distance 0 in the feature loop.
        return None;
    }
    let inv = 1.0 / det;
    let tvec = kinematics::sub3(p, tri[0]);
    let u = kinematics::dot3(tvec, pvec) * inv;
    if u < -1e-9 || u > 1.0 + 1e-9 {
        return None;
    }
    let qvec = kinematics::cross(tvec, edge1);
    let v = kinematics::dot3(dir, qvec) * inv;
    if v < -1e-9 || u + v > 1.0 + 1e-9 {
        return None;
    }
    let t = kinematics::dot3(edge2, qvec) * inv;
    // Endpoint or coplanar contact is coincident, not a piercing clash.
    if t > 1e-8 && t < 1.0 - 1e-8 {
        let n = kinematics::cross(edge1, edge2);
        let side_p = kinematics::dot3(n, kinematics::sub3(p, tri[0]));
        let side_q = kinematics::dot3(n, kinematics::sub3(q, tri[0]));
        if side_p * side_q < 0.0 {
            return Some(kinematics::add3(p, kinematics::scale3(dir, t)));
        }
    }
    None
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct BisectResult {
    pub value: f64,
    pub precision: f64,
    pub clearance_at_value_mm: f64,
    pub iterations: u32,
    pub clash: bool,
}

/// Bisect a revolute angle. `clear_deg` must be separated and `clash_deg` penetrating.
pub fn bisect_revolute(
    moving_local: &TriangleMesh,
    fixed_world: &TriangleMesh,
    origin_mm: [f64; 3],
    axis: [f64; 3],
    clear_deg: f64,
    clash_deg: f64,
    precision_deg: f64,
) -> SimResult<BisectResult> {
    bisect_revolute_cancellable(
        moving_local,
        fixed_world,
        origin_mm,
        axis,
        clear_deg,
        clash_deg,
        precision_deg,
        CancelToken::never(),
    )
}

pub fn bisect_revolute_cancellable(
    moving_local: &TriangleMesh,
    fixed_world: &TriangleMesh,
    origin_mm: [f64; 3],
    axis: [f64; 3],
    mut clear_deg: f64,
    mut clash_deg: f64,
    precision_deg: f64,
    cancel: &CancelToken,
) -> SimResult<BisectResult> {
    cancel.check()?;
    let precision_deg = units::require_positive("precision_deg", precision_deg)?;
    clear_deg = units::require_finite("clear_deg", clear_deg)?;
    clash_deg = units::require_finite("clash_deg", clash_deg)?;
    let clear_hit = clearance_cancellable(
        &moving_local.rotated_about(origin_mm, axis, clear_deg)?,
        fixed_world,
        cancel,
    )?;
    let clash_hit = clearance_cancellable(
        &moving_local.rotated_about(origin_mm, axis, clash_deg)?,
        fixed_world,
        cancel,
    )?;
    if clear_hit.clash == clash_hit.clash {
        return Err(SimError::new(
            "revolute bisection needs one clear sample and one clashing sample",
        ));
    }
    if clear_hit.clash {
        std::mem::swap(&mut clear_deg, &mut clash_deg);
    }
    if clash_deg < clear_deg {
        // Keep the numeric order so the bracket shrinks toward the transition
        // from both sides. If the clash sample is the lower angle, swap the
        // search direction by iterating on a mirrored parameter.
    }
    let mut lo = clear_deg.min(clash_deg);
    let mut hi = clear_deg.max(clash_deg);
    let lo_is_clear = clearance_cancellable(
        &moving_local.rotated_about(origin_mm, axis, lo)?,
        fixed_world,
        cancel,
    )?
    .clash
        == false;
    let mut iterations = 0u32;
    while hi - lo > precision_deg && iterations < 64 {
        cancel.check()?;
        let mid = 0.5 * (lo + hi);
        let hit = clearance_cancellable(
            &moving_local.rotated_about(origin_mm, axis, mid)?,
            fixed_world,
            cancel,
        )?;
        let mid_clear = !hit.clash;
        if mid_clear == lo_is_clear {
            lo = mid;
        } else {
            hi = mid;
        }
        iterations += 1;
    }
    let value = 0.5 * (lo + hi);
    let final_hit = clearance_cancellable(
        &moving_local.rotated_about(origin_mm, axis, value)?,
        fixed_world,
        cancel,
    )?;
    Ok(BisectResult {
        value: nzero(value),
        precision: precision_deg,
        clearance_at_value_mm: final_hit.distance_mm,
        iterations,
        clash: final_hit.clash,
    })
}

/// Bisect a translation along +X applied to `moving`.
pub fn bisect_slider(
    moving: &TriangleMesh,
    fixed: &TriangleMesh,
    clear_mm: f64,
    clash_mm: f64,
    precision_mm: f64,
) -> SimResult<BisectResult> {
    bisect_slider_cancellable(
        moving,
        fixed,
        clear_mm,
        clash_mm,
        precision_mm,
        CancelToken::never(),
    )
}

pub fn bisect_slider_cancellable(
    moving: &TriangleMesh,
    fixed: &TriangleMesh,
    mut clear_mm: f64,
    mut clash_mm: f64,
    precision_mm: f64,
    cancel: &CancelToken,
) -> SimResult<BisectResult> {
    cancel.check()?;
    let precision_mm = units::require_positive("precision_mm", precision_mm)?;
    clear_mm = units::require_finite("clear_mm", clear_mm)?;
    clash_mm = units::require_finite("clash_mm", clash_mm)?;
    let at = |x: f64| clearance_cancellable(&moving.translated([x, 0.0, 0.0]), fixed, cancel);
    let c0 = at(clear_mm)?;
    let c1 = at(clash_mm)?;
    if c0.clash == c1.clash {
        return Err(SimError::new(
            "slider bisection needs one clear sample and one clashing sample",
        ));
    }
    if c0.clash {
        std::mem::swap(&mut clear_mm, &mut clash_mm);
    }
    let mut lo = clear_mm.min(clash_mm);
    let mut hi = clear_mm.max(clash_mm);
    let lo_is_clear = !at(lo)?.clash;
    let mut iterations = 0u32;
    while hi - lo > precision_mm && iterations < 64 {
        cancel.check()?;
        let mid = 0.5 * (lo + hi);
        let mid_clear = !at(mid)?.clash;
        if mid_clear == lo_is_clear {
            lo = mid;
        } else {
            hi = mid;
        }
        iterations += 1;
    }
    let value = 0.5 * (lo + hi);
    let final_hit = at(value)?;
    Ok(BisectResult {
        value: nzero(value),
        precision: precision_mm,
        clearance_at_value_mm: final_hit.distance_mm,
        iterations,
        clash: final_hit.clash,
    })
}

const COINCIDENT_EPS_MM: f64 = 1.0e-8;

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ClearanceDetail {
    pub distance_mm: f64,
    pub clash: bool,
    pub point_a_mm: [f64; 3],
    pub point_b_mm: [f64; 3],
    pub tag_a: i64,
    pub tag_b: i64,
    pub tri_a: u32,
    pub tri_b: u32,
    /// Clashing triangle index pairs `(tri_a, tri_b)`, sorted by `tri_a` then `tri_b`.
    pub clashing_pairs: Vec<[u32; 2]>,
}

/// Closest-point query that also reports triangle indices and every clashing pair.
pub fn clearance_detail(a: &TriangleMesh, b: &TriangleMesh) -> SimResult<ClearanceDetail> {
    clearance_detail_cancellable(a, b, CancelToken::never())
}

pub fn clearance_detail_cancellable(
    a: &TriangleMesh,
    b: &TriangleMesh,
    cancel: &CancelToken,
) -> SimResult<ClearanceDetail> {
    cancel.check()?;
    let ba = build_bvh(a, cancel)?;
    let bb = build_bvh(b, cancel)?;
    if ba.nodes.is_empty() || bb.nodes.is_empty() {
        return Err(SimError::new("cannot query an empty mesh"));
    }
    let mut best = Witness {
        distance: f64::INFINITY,
        point_a: [0.0; 3],
        point_b: [0.0; 3],
        tag_a: 0,
        tag_b: 0,
        tri_a: 0,
        tri_b: 0,
    };
    query(a, b, &ba, &bb, 0, 0, &mut best, cancel)?;
    if !best.distance.is_finite() {
        return Err(SimError::new("clearance query produced no witness"));
    }
    let clash = best.distance <= CLASH_EPS_MM;
    let mut clashing_pairs = Vec::new();
    if clash {
        collect_clashes(a, b, &ba, &bb, 0, 0, &mut clashing_pairs, cancel)?;
        clashing_pairs.sort_unstable();
        clashing_pairs.dedup();
    }
    Ok(ClearanceDetail {
        distance_mm: if clash { 0.0 } else { nzero(best.distance) },
        clash,
        point_a_mm: sanitize(best.point_a),
        point_b_mm: sanitize(best.point_b),
        tag_a: best.tag_a,
        tag_b: best.tag_b,
        tri_a: best.tri_a,
        tri_b: best.tri_b,
        clashing_pairs,
    })
}

fn collect_clashes(
    a: &TriangleMesh,
    b: &TriangleMesh,
    ba: &Bvh,
    bb: &Bvh,
    ia: i32,
    ib: i32,
    pairs: &mut Vec<[u32; 2]>,
    cancel: &CancelToken,
) -> SimResult<()> {
    cancel.check()?;
    let na = &ba.nodes[ia as usize];
    let nb = &bb.nodes[ib as usize];
    if na.aabb.separation(nb.aabb) > CLASH_EPS_MM {
        return Ok(());
    }
    let a_leaf = na.left < 0;
    let b_leaf = nb.left < 0;
    if a_leaf && b_leaf {
        for ka in 0..na.count {
            let ta = ba.order[(na.start + ka) as usize];
            for kb in 0..nb.count {
                let tb = bb.order[(nb.start + kb) as usize];
                let (dist, _, _) = triangle_distance(triangle(a, ta), triangle(b, tb));
                if dist <= CLASH_EPS_MM {
                    pairs.push([ta, tb]);
                }
            }
        }
        return Ok(());
    }
    let descend_a = !a_leaf && (b_leaf || na.aabb.extent_sum() >= nb.aabb.extent_sum());
    if descend_a {
        collect_clashes(a, b, ba, bb, na.left, ib, pairs, cancel)?;
        collect_clashes(a, b, ba, bb, na.right, ib, pairs, cancel)?;
    } else {
        collect_clashes(a, b, ba, bb, ia, nb.left, pairs, cancel)?;
        collect_clashes(a, b, ba, bb, ia, nb.right, pairs, cancel)?;
    }
    Ok(())
}

fn triangles_penetrate(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> bool {
    for edge in edges(a) {
        if segment_triangle(edge[0], edge[1], b).is_some() {
            return true;
        }
    }
    for edge in edges(b) {
        if segment_triangle(edge[0], edge[1], a).is_some() {
            return true;
        }
    }
    false
}

fn meshes_penetrate(
    a: &TriangleMesh,
    b: &TriangleMesh,
    ba: &Bvh,
    bb: &Bvh,
    ia: i32,
    ib: i32,
    cancel: &CancelToken,
) -> SimResult<bool> {
    cancel.check()?;
    let na = &ba.nodes[ia as usize];
    let nb = &bb.nodes[ib as usize];
    if na.aabb.separation(nb.aabb) > CLASH_EPS_MM {
        return Ok(false);
    }
    let a_leaf = na.left < 0;
    let b_leaf = nb.left < 0;
    if a_leaf && b_leaf {
        for ka in 0..na.count {
            let ta = ba.order[(na.start + ka) as usize];
            for kb in 0..nb.count {
                let tb = bb.order[(nb.start + kb) as usize];
                if triangles_penetrate(triangle(a, ta), triangle(b, tb)) {
                    return Ok(true);
                }
            }
        }
        return Ok(false);
    }
    let descend_a = !a_leaf && (b_leaf || na.aabb.extent_sum() >= nb.aabb.extent_sum());
    if descend_a {
        if meshes_penetrate(a, b, ba, bb, na.left, ib, cancel)? {
            return Ok(true);
        }
        meshes_penetrate(a, b, ba, bb, na.right, ib, cancel)
    } else {
        if meshes_penetrate(a, b, ba, bb, ia, nb.left, cancel)? {
            return Ok(true);
        }
        meshes_penetrate(a, b, ba, bb, ia, nb.right, cancel)
    }
}

fn mesh_aabb_diagonal(mesh: &TriangleMesh) -> f64 {
    let mut min = mesh.vertices_mm[0];
    let mut max = mesh.vertices_mm[0];
    for p in &mesh.vertices_mm {
        for k in 0..3 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    }
    kinematics::norm3(kinematics::sub3(max, min))
}

/// Parse a rigid 4×4 into a rotation and translation. Rejects a non-rigid matrix.
pub fn rigid_from_matrix(matrix: [[f64; 4]; 4]) -> SimResult<([[f64; 3]; 3], [f64; 3])> {
    for i in 0..4 {
        for j in 0..4 {
            units::require_finite(&format!("matrix[{i}][{j}]"), matrix[i][j])?;
        }
    }
    if (matrix[3][0]).abs() > 1e-9
        || (matrix[3][1]).abs() > 1e-9
        || (matrix[3][2]).abs() > 1e-9
        || (matrix[3][3] - 1.0).abs() > 1e-9
    {
        return Err(SimError::new("rigid 4x4 last row must be [0, 0, 0, 1]"));
    }
    let rotation = [
        [matrix[0][0], matrix[0][1], matrix[0][2]],
        [matrix[1][0], matrix[1][1], matrix[1][2]],
        [matrix[2][0], matrix[2][1], matrix[2][2]],
    ];
    let translation = [matrix[0][3], matrix[1][3], matrix[2][3]];
    for i in 0..3 {
        let n = kinematics::norm3(rotation[i]);
        if (n - 1.0).abs() > 1e-6 {
            return Err(SimError::new("rigid 4x4 rotation rows must be unit length"));
        }
    }
    let det = rotation[0][0] * (rotation[1][1] * rotation[2][2] - rotation[1][2] * rotation[2][1])
        - rotation[0][1] * (rotation[1][0] * rotation[2][2] - rotation[1][2] * rotation[2][0])
        + rotation[0][2] * (rotation[1][0] * rotation[2][1] - rotation[1][1] * rotation[2][0]);
    if (det - 1.0).abs() > 1e-5 {
        return Err(SimError::new("rigid 4x4 rotation must have determinant +1"));
    }
    Ok((rotation, translation))
}

pub fn identity_matrix() -> [[f64; 4]; 4] {
    [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatchBody {
    pub id: String,
    pub vertices_mm: Vec<[f64; 3]>,
    pub triangles: Vec<[u32; 3]>,
    #[serde(default)]
    pub face_tags: Vec<i64>,
    /// Row-major 4×4. Identity when omitted.
    #[serde(default)]
    pub matrix: Option<[[f64; 4]; 4]>,
    #[serde(default)]
    pub rotation: Option<[[f64; 3]; 3]>,
    #[serde(default)]
    pub translation_mm: Option<[f64; 3]>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct BatchPairResult {
    pub body_a: String,
    pub body_b: String,
    pub class: String,
    pub distance_mm: f64,
    pub clash: bool,
    pub point_a_mm: [f64; 3],
    pub point_b_mm: [f64; 3],
    pub tri_a: u32,
    pub tri_b: u32,
    pub clashing_pairs: Vec<[u32; 2]>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct BatchClearance {
    pub pairs: Vec<BatchPairResult>,
    pub ignored_pairs: Vec<[String; 2]>,
    pub fit_tolerance_mm: f64,
    pub ignore_smaller_than_mm: f64,
}

fn place_batch_body(body: &BatchBody) -> SimResult<(String, TriangleMesh)> {
    if body.id.is_empty() {
        return Err(SimError::new("batch body id is empty"));
    }
    let mesh = TriangleMesh::new(
        body.vertices_mm.clone(),
        body.triangles.clone(),
        body.face_tags.clone(),
    )?;
    let placed = if let Some(matrix) = body.matrix {
        mesh.transformed_matrix(matrix)?
    } else if body.rotation.is_some() || body.translation_mm.is_some() {
        let rotation = body.rotation.unwrap_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        let translation = body.translation_mm.unwrap_or([0.0, 0.0, 0.0]);
        for i in 0..3 {
            for j in 0..3 {
                units::require_finite(&format!("rotation[{i}][{j}]"), rotation[i][j])?;
            }
            units::require_finite(&format!("translation_mm[{i}]"), translation[i])?;
        }
        mesh.transformed_rt(rotation, translation)
    } else {
        mesh
    };
    Ok((body.id.clone(), placed))
}

fn classify_pair(
    distance_mm: f64,
    penetrating: bool,
    fit_tolerance_mm: f64,
) -> &'static str {
    if penetrating {
        "clash"
    } else if distance_mm <= COINCIDENT_EPS_MM {
        "coincident"
    } else if distance_mm <= fit_tolerance_mm {
        "fit"
    } else {
        "clear"
    }
}

/// Pairwise transform-aware clearance. Pair order is sorted `(id_a, id_b)` with `id_a < id_b`.
pub fn batch_clearance(
    bodies: &[BatchBody],
    fit_tolerance_mm: f64,
    ignore_smaller_than_mm: f64,
) -> SimResult<BatchClearance> {
    batch_clearance_cancellable(
        bodies,
        fit_tolerance_mm,
        ignore_smaller_than_mm,
        CancelToken::never(),
    )
}

pub fn batch_clearance_cancellable(
    bodies: &[BatchBody],
    fit_tolerance_mm: f64,
    ignore_smaller_than_mm: f64,
    cancel: &CancelToken,
) -> SimResult<BatchClearance> {
    cancel.check()?;
    let fit_tolerance_mm = units::require_finite("fit_tolerance_mm", fit_tolerance_mm)?;
    if fit_tolerance_mm < 0.0 {
        return Err(SimError::new("fit_tolerance_mm must be >= 0"));
    }
    let ignore_smaller_than_mm =
        units::require_finite("ignore_smaller_than_mm", ignore_smaller_than_mm)?;
    if ignore_smaller_than_mm < 0.0 {
        return Err(SimError::new("ignore_smaller_than_mm must be >= 0"));
    }
    if bodies.len() < 2 {
        return Err(SimError::new("batch clearance needs at least two bodies"));
    }
    let mut placed: BTreeMap<String, TriangleMesh> = BTreeMap::new();
    for body in bodies {
        cancel.check()?;
        let (id, mesh) = place_batch_body(body)?;
        if placed.contains_key(&id) {
            return Err(SimError::new(format!("batch body id '{id}' is duplicated")));
        }
        placed.insert(id, mesh);
    }
    let ids: Vec<String> = placed.keys().cloned().collect();
    let mut pairs = Vec::new();
    let mut ignored_pairs = Vec::new();
    for i in 0..ids.len() {
        for j in (i + 1)..ids.len() {
            cancel.check()?;
            let id_a = &ids[i];
            let id_b = &ids[j];
            let mesh_a = &placed[id_a];
            let mesh_b = &placed[id_b];
            if ignore_smaller_than_mm > 0.0 {
                let smaller = mesh_aabb_diagonal(mesh_a).min(mesh_aabb_diagonal(mesh_b));
                if smaller < ignore_smaller_than_mm {
                    ignored_pairs.push([id_a.clone(), id_b.clone()]);
                    continue;
                }
            }
            let detail = clearance_detail_cancellable(mesh_a, mesh_b, cancel)?;
            let ba = build_bvh(mesh_a, cancel)?;
            let bb = build_bvh(mesh_b, cancel)?;
            let penetrating = meshes_penetrate(mesh_a, mesh_b, &ba, &bb, 0, 0, cancel)?;
            let class = classify_pair(detail.distance_mm, penetrating, fit_tolerance_mm);
            pairs.push(BatchPairResult {
                body_a: id_a.clone(),
                body_b: id_b.clone(),
                class: class.to_string(),
                distance_mm: detail.distance_mm,
                clash: class == "clash",
                point_a_mm: detail.point_a_mm,
                point_b_mm: detail.point_b_mm,
                tri_a: detail.tri_a,
                tri_b: detail.tri_b,
                clashing_pairs: if class == "clash" || class == "coincident" {
                    detail.clashing_pairs
                } else {
                    Vec::new()
                },
            });
        }
    }
    Ok(BatchClearance {
        pairs,
        ignored_pairs,
        fit_tolerance_mm: nzero(fit_tolerance_mm),
        ignore_smaller_than_mm: nzero(ignore_smaller_than_mm),
    })
}

/// Bisect a translation along an arbitrary axis. Travel is millimetres along the unit axis.
pub fn bisect_slider_along(
    moving: &TriangleMesh,
    fixed: &TriangleMesh,
    axis: [f64; 3],
    clear_mm: f64,
    clash_mm: f64,
    precision_mm: f64,
) -> SimResult<BisectResult> {
    bisect_slider_along_cancellable(
        moving,
        fixed,
        axis,
        clear_mm,
        clash_mm,
        precision_mm,
        CancelToken::never(),
    )
}

pub fn bisect_slider_along_cancellable(
    moving: &TriangleMesh,
    fixed: &TriangleMesh,
    axis: [f64; 3],
    mut clear_mm: f64,
    mut clash_mm: f64,
    precision_mm: f64,
    cancel: &CancelToken,
) -> SimResult<BisectResult> {
    cancel.check()?;
    let axis = kinematics::unit(axis, "slider axis")?;
    let precision_mm = units::require_positive("precision_mm", precision_mm)?;
    clear_mm = units::require_finite("clear_mm", clear_mm)?;
    clash_mm = units::require_finite("clash_mm", clash_mm)?;
    let at = |x: f64| {
        clearance_cancellable(
            &moving.translated(kinematics::scale3(axis, x)),
            fixed,
            cancel,
        )
    };
    let c0 = at(clear_mm)?;
    let c1 = at(clash_mm)?;
    if c0.clash == c1.clash {
        return Err(SimError::new(
            "slider bisection needs one clear sample and one clashing sample",
        ));
    }
    if c0.clash {
        std::mem::swap(&mut clear_mm, &mut clash_mm);
    }
    let mut lo = clear_mm.min(clash_mm);
    let mut hi = clear_mm.max(clash_mm);
    let lo_is_clear = !at(lo)?.clash;
    let mut iterations = 0u32;
    while hi - lo > precision_mm && iterations < 64 {
        cancel.check()?;
        let mid = 0.5 * (lo + hi);
        let mid_clear = !at(mid)?.clash;
        if mid_clear == lo_is_clear {
            lo = mid;
        } else {
            hi = mid;
        }
        iterations += 1;
    }
    let value = 0.5 * (lo + hi);
    let final_hit = at(value)?;
    Ok(BisectResult {
        value: nzero(value),
        precision: precision_mm,
        clearance_at_value_mm: final_hit.distance_mm,
        iterations,
        clash: final_hit.clash,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CoupledKind {
    RotToTrans,
    RotToRot,
    TransToTrans,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CoupledBisectResult {
    pub driver_value: f64,
    pub driven_value: f64,
    pub kind: CoupledKind,
    pub ratio: f64,
    pub precision: f64,
    pub clearance_at_value_mm: f64,
    pub iterations: u32,
    pub clash: bool,
}

fn apply_coupled(
    moving: &TriangleMesh,
    kind: CoupledKind,
    origin: [f64; 3],
    axis: [f64; 3],
    driven_origin: [f64; 3],
    driven_axis: [f64; 3],
    ratio: f64,
    driver: f64,
) -> SimResult<TriangleMesh> {
    match kind {
        CoupledKind::RotToTrans => {
            let rotated = moving.rotated_about(origin, axis, driver)?;
            let travel = ratio * driver;
            Ok(rotated.translated(kinematics::scale3(driven_axis, travel)))
        }
        CoupledKind::RotToRot => {
            let _ = (origin, axis);
            moving.rotated_about(driven_origin, driven_axis, ratio * driver)
        }
        CoupledKind::TransToTrans => {
            let moved = moving.translated(kinematics::scale3(axis, driver));
            Ok(moved.translated(kinematics::scale3(driven_axis, ratio * driver)))
        }
    }
}

/// Coupled rigid sweep. Driver units are degrees for rotation kinds and mm for translation.
pub fn bisect_coupled(
    moving: &TriangleMesh,
    fixed: &TriangleMesh,
    kind: CoupledKind,
    origin_mm: [f64; 3],
    axis: [f64; 3],
    driven_origin_mm: [f64; 3],
    driven_axis: [f64; 3],
    ratio: f64,
    clear: f64,
    clash: f64,
    precision: f64,
) -> SimResult<CoupledBisectResult> {
    bisect_coupled_cancellable(
        moving,
        fixed,
        kind,
        origin_mm,
        axis,
        driven_origin_mm,
        driven_axis,
        ratio,
        clear,
        clash,
        precision,
        CancelToken::never(),
    )
}

pub fn bisect_coupled_cancellable(
    moving: &TriangleMesh,
    fixed: &TriangleMesh,
    kind: CoupledKind,
    origin_mm: [f64; 3],
    axis: [f64; 3],
    driven_origin_mm: [f64; 3],
    driven_axis: [f64; 3],
    ratio: f64,
    mut clear: f64,
    mut clash: f64,
    precision: f64,
    cancel: &CancelToken,
) -> SimResult<CoupledBisectResult> {
    cancel.check()?;
    let axis = kinematics::unit(axis, "coupled driver axis")?;
    let driven_axis = kinematics::unit(driven_axis, "coupled driven axis")?;
    let ratio = units::require_finite("ratio", ratio)?;
    let precision = units::require_positive("precision", precision)?;
    clear = units::require_finite("clear", clear)?;
    clash = units::require_finite("clash", clash)?;
    for (i, c) in origin_mm.iter().enumerate() {
        units::require_finite(&format!("origin_mm[{i}]"), *c)?;
    }
    for (i, c) in driven_origin_mm.iter().enumerate() {
        units::require_finite(&format!("driven_origin_mm[{i}]"), *c)?;
    }
    let at = |driver: f64| {
        let posed = apply_coupled(
            moving,
            kind,
            origin_mm,
            axis,
            driven_origin_mm,
            driven_axis,
            ratio,
            driver,
        )?;
        clearance_cancellable(&posed, fixed, cancel)
    };
    let c0 = at(clear)?;
    let c1 = at(clash)?;
    if c0.clash == c1.clash {
        return Err(SimError::new(
            "coupled bisection needs one clear sample and one clashing sample",
        ));
    }
    if c0.clash {
        std::mem::swap(&mut clear, &mut clash);
    }
    let mut lo = clear.min(clash);
    let mut hi = clear.max(clash);
    let lo_is_clear = !at(lo)?.clash;
    let mut iterations = 0u32;
    while hi - lo > precision && iterations < 64 {
        cancel.check()?;
        let mid = 0.5 * (lo + hi);
        let mid_clear = !at(mid)?.clash;
        if mid_clear == lo_is_clear {
            lo = mid;
        } else {
            hi = mid;
        }
        iterations += 1;
    }
    let driver_value = 0.5 * (lo + hi);
    let driven_value = match kind {
        CoupledKind::RotToTrans | CoupledKind::TransToTrans | CoupledKind::RotToRot => {
            ratio * driver_value
        }
    };
    let final_hit = at(driver_value)?;
    Ok(CoupledBisectResult {
        driver_value: nzero(driver_value),
        driven_value: nzero(driven_value),
        kind,
        ratio: nzero(ratio),
        precision,
        clearance_at_value_mm: final_hit.distance_mm,
        iterations,
        clash: final_hit.clash,
    })
}

pub fn box_mesh(min: [f64; 3], max: [f64; 3]) -> SimResult<TriangleMesh> {
    for k in 0..3 {
        if !(max[k] > min[k]) {
            return Err(SimError::new(
                "box max must be greater than min on every axis",
            ));
        }
    }
    let p = [
        [min[0], min[1], min[2]],
        [max[0], min[1], min[2]],
        [max[0], max[1], min[2]],
        [min[0], max[1], min[2]],
        [min[0], min[1], max[2]],
        [max[0], min[1], max[2]],
        [max[0], max[1], max[2]],
        [min[0], max[1], max[2]],
    ];
    let triangles = vec![
        [0, 2, 1],
        [0, 3, 2],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [3, 6, 2],
        [3, 7, 6],
        [0, 7, 3],
        [0, 4, 7],
        [1, 2, 6],
        [1, 6, 5],
    ];
    TriangleMesh::new(p.to_vec(), triangles, Vec::new())
}

/// Gap between two coaxial regular polygonal shells of the same angular count.
///
/// Vertex-to-vertex separation is `delta_r`. The closer pair is chord-to-chord,
/// `delta_r * cos(π / n_theta)`.
pub fn coaxial_polygon_gap_mm(delta_r_mm: f64, n_theta: usize) -> SimResult<f64> {
    let delta = units::require_finite("delta_r_mm", delta_r_mm)?;
    if n_theta < 3 {
        return Err(SimError::new("n_theta must be >= 3"));
    }
    Ok(nzero(delta * (std::f64::consts::PI / n_theta as f64).cos()))
}

pub fn cylinder_shell(
    radius: f64,
    z0: f64,
    z1: f64,
    n_theta: usize,
    n_z: usize,
) -> SimResult<TriangleMesh> {
    let radius = units::require_positive("radius", radius)?;
    units::require_finite("z0", z0)?;
    units::require_finite("z1", z1)?;
    if !(z1 > z0) {
        return Err(SimError::new("cylinder z1 must exceed z0"));
    }
    if n_theta < 3 || n_z < 1 {
        return Err(SimError::new("cylinder needs n_theta >= 3 and n_z >= 1"));
    }
    let mut vertices = Vec::with_capacity((n_z + 1) * n_theta);
    for iz in 0..=n_z {
        let z = z0 + (z1 - z0) * (iz as f64) / (n_z as f64);
        for it in 0..n_theta {
            let th = std::f64::consts::TAU * (it as f64) / (n_theta as f64);
            let (s, c) = th.sin_cos();
            vertices.push([radius * c, radius * s, z]);
        }
    }
    let mut triangles = Vec::with_capacity(n_z * n_theta * 2);
    for iz in 0..n_z {
        for it in 0..n_theta {
            let i0 = (iz * n_theta + it) as u32;
            let i1 = (iz * n_theta + (it + 1) % n_theta) as u32;
            let j0 = ((iz + 1) * n_theta + it) as u32;
            let j1 = ((iz + 1) * n_theta + (it + 1) % n_theta) as u32;
            triangles.push([i0, i1, j1]);
            triangles.push([i0, j1, j0]);
        }
    }
    TriangleMesh::new(vertices, triangles, Vec::new())
}

/// Flap triangle used by the revolute contact oracle. Tip at x = `length_mm`.
pub fn flap_triangle(length_mm: f64) -> SimResult<TriangleMesh> {
    let length_mm = units::require_positive("length_mm", length_mm)?;
    TriangleMesh::new(
        vec![[0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [length_mm, 0.0, 0.0]],
        vec![[0, 1, 2]],
        vec![1],
    )
}

pub fn mesh_signature(mesh: &TriangleMesh) -> String {
    let mut tags = BTreeMap::<i64, usize>::new();
    for tag in &mesh.face_tags {
        *tags.entry(*tag).or_insert(0) += 1;
    }
    format!(
        "v{} t{} tags{}",
        mesh.vertices_mm.len(),
        mesh.triangles.len(),
        tags.len()
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
        kinematics::norm3(kinematics::sub3(a, b))
    }

    #[test]
    fn parallel_triangles_report_plane_distance() {
        let a = TriangleMesh::new(
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[0, 1, 2]],
            vec![7],
        )
        .unwrap();
        let b = TriangleMesh::new(
            vec![[0.0, 0.0, 1.5], [1.0, 0.0, 1.5], [0.0, 1.0, 1.5]],
            vec![[0, 1, 2]],
            vec![9],
        )
        .unwrap();
        let hit = clearance(&a, &b).unwrap();
        assert!(!hit.clash);
        assert!((hit.distance_mm - 1.5).abs() < 1e-9);
        assert_eq!(hit.tag_a, 7);
        assert_eq!(hit.tag_b, 9);
    }

    #[test]
    fn crossing_triangles_clash() {
        let a = TriangleMesh::new(
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[0, 1, 2]],
            Vec::new(),
        )
        .unwrap();
        let b = TriangleMesh::new(
            vec![[0.2, 0.2, -1.0], [0.2, 0.2, 1.0], [0.8, 0.2, 0.0]],
            vec![[0, 1, 2]],
            Vec::new(),
        )
        .unwrap();
        let hit = clearance(&a, &b).unwrap();
        assert!(hit.clash);
        assert_eq!(hit.distance_mm, 0.0);
    }

    #[test]
    fn skew_segments_have_unit_distance() {
        let (c1, c2) = closest_segment_segment(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 1.0, 1.0],
        );
        assert!((dist(c1, c2) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn concentric_shells_match_radius_gap_and_repeat() {
        let n_theta = 64.0;
        let inner = cylinder_shell(10.0, 0.0, 20.0, n_theta as usize, 2).unwrap();
        let outer = cylinder_shell(12.0, 0.0, 20.0, n_theta as usize, 2).unwrap();
        let a = clearance(&inner, &outer).unwrap();
        let b = clearance(&inner, &outer).unwrap();
        // Chord-to-chord gap of two coaxial regular polygonal shells.
        let expected = coaxial_polygon_gap_mm(2.0, n_theta as usize).unwrap();
        assert!(
            !a.clash && (a.distance_mm - expected).abs() < 1e-9,
            "distance {} expected {expected}",
            a.distance_mm
        );
        assert_eq!(a.distance_mm.to_bits(), b.distance_mm.to_bits());
        assert_eq!(a.tag_a, b.tag_a);
        assert_eq!(a.tag_b, b.tag_b);
    }

    #[test]
    fn tool_holder_clashes_and_clears_a_fixture() {
        let holder = cylinder_shell(20.0, 0.0, 40.0, 32, 4).unwrap();
        let clashing = box_mesh([15.0, -8.0, 10.0], [30.0, 8.0, 30.0]).unwrap();
        let clear = box_mesh([25.0, -8.0, 10.0], [40.0, 8.0, 30.0]).unwrap();
        assert!(clearance(&holder, &clashing).unwrap().clash);
        let gap = clearance(&holder, &clear).unwrap();
        assert!(!gap.clash);
        assert!((gap.distance_mm - 5.0).abs() < 1e-8);
    }

    #[test]
    fn flap_hits_stop_at_thirty_degrees() {
        let flap = flap_triangle(100.0).unwrap();
        let stop = box_mesh([70.0, 50.0, -10.0], [95.0, 70.0, 10.0]).unwrap();
        let hit = bisect_revolute(
            &flap,
            &stop,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            0.0,
            45.0,
            0.01,
        )
        .unwrap();
        assert!((hit.value - 30.0).abs() <= 0.01, "angle {}", hit.value);
    }

    #[test]
    fn slider_hits_wall_at_forty_millimetres() {
        let block = box_mesh([0.0, -5.0, -5.0], [10.0, 5.0, 5.0]).unwrap();
        let wall = box_mesh([50.0, -5.0, -5.0], [60.0, 5.0, 5.0]).unwrap();
        let hit = bisect_slider(&block, &wall, 0.0, 50.0, 0.001).unwrap();
        assert!((hit.value - 40.0).abs() <= 0.001, "travel {}", hit.value);
    }

    fn dense_shells() -> (TriangleMesh, TriangleMesh) {
        let inner = cylinder_shell(10.0, 0.0, 20.0, 48, 8).unwrap();
        let outer = cylinder_shell(12.0, 0.0, 20.0, 48, 8).unwrap();
        (inner, outer)
    }

    #[test]
    fn clearance_cancels_during_bvh_traversal() {
        let (inner, outer) = dense_shells();
        let open = clearance_cancellable(&inner, &outer, CancelToken::never()).unwrap();
        assert!(!open.clash);
        // First check is the entry guard; later checks fire inside BVH build/query.
        let token = CancelToken::cancel_after_checks(6);
        let err = clearance_cancellable(&inner, &outer, &token).unwrap_err();
        assert!(err.canceled, "{}", err.message);
        assert!(token.is_canceled());
    }

    #[test]
    fn revolute_bisection_cancels_during_sweep() {
        let flap = flap_triangle(100.0).unwrap();
        let stop = box_mesh([70.0, 50.0, -10.0], [95.0, 70.0, 10.0]).unwrap();
        let open = bisect_revolute_cancellable(
            &flap,
            &stop,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            0.0,
            45.0,
            0.01,
            CancelToken::never(),
        )
        .unwrap();
        assert!((open.value - 30.0).abs() <= 0.01);

        // Allow the entry check and the first clearance samples, then abort
        // while the bracket is still shrinking.
        let token = CancelToken::cancel_after_checks(12);
        let err = bisect_revolute_cancellable(
            &flap,
            &stop,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            0.0,
            45.0,
            0.01,
            &token,
        )
        .unwrap_err();
        assert!(err.canceled, "{}", err.message);
    }

    #[test]
    fn clearance_cancels_from_another_thread() {
        let (inner, outer) = dense_shells();
        let token = CancelToken::new();
        let worker_token = token.clone();
        let worker =
            std::thread::spawn(move || clearance_cancellable(&inner, &outer, &worker_token));
        std::thread::sleep(std::time::Duration::from_millis(1));
        token.cancel();
        match worker.join().expect("clearance worker panicked") {
            Ok(_) => {
                // The query finished before the cancel landed; a second run
                // with a pre-set token must still abort cleanly.
                let again = CancelToken::new();
                again.cancel();
                let (inner, outer) = dense_shells();
                let err = clearance_cancellable(&inner, &outer, &again).unwrap_err();
                assert!(err.canceled);
            }
            Err(err) => assert!(err.canceled, "{}", err.message),
        }
    }

    #[test]
    fn clearance_detail_reports_closest_points_and_triangles() {
        let a = TriangleMesh::new(
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[0, 1, 2]],
            vec![7],
        )
        .unwrap();
        let b = TriangleMesh::new(
            vec![[0.0, 0.0, 1.5], [1.0, 0.0, 1.5], [0.0, 1.0, 1.5]],
            vec![[0, 1, 2]],
            vec![9],
        )
        .unwrap();
        let hit = clearance_detail(&a, &b).unwrap();
        assert!(!hit.clash);
        assert!((hit.distance_mm - 1.5).abs() < 1e-9);
        assert_eq!(hit.tri_a, 0);
        assert_eq!(hit.tri_b, 0);
        assert!(hit.clashing_pairs.is_empty());
        assert!((hit.point_a_mm[2] - 0.0).abs() < 1e-9);
        assert!((hit.point_b_mm[2] - 1.5).abs() < 1e-9);
        let again = clearance_detail(&a, &b).unwrap();
        assert_eq!(hit, again);
    }

    #[test]
    fn clearance_detail_lists_penetrating_pairs_in_order() {
        let a = box_mesh([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]).unwrap();
        let b = box_mesh([5.0, 5.0, 5.0], [15.0, 15.0, 15.0]).unwrap();
        let hit = clearance_detail(&a, &b).unwrap();
        assert!(hit.clash);
        assert!(!hit.clashing_pairs.is_empty());
        let mut sorted = hit.clashing_pairs.clone();
        sorted.sort_unstable();
        assert_eq!(hit.clashing_pairs, sorted);
        assert!(hit.tri_a < a.triangles.len() as u32);
        assert!(hit.tri_b < b.triangles.len() as u32);
    }

    #[test]
    fn touching_boxes_are_coincident_not_penetrating() {
        let a = box_mesh([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]).unwrap();
        let b = box_mesh([10.0, 0.0, 0.0], [20.0, 10.0, 10.0]).unwrap();
        let detail = clearance_detail(&a, &b).unwrap();
        assert!(detail.clash);
        let bodies = vec![
            BatchBody {
                id: "a".into(),
                vertices_mm: a.vertices_mm.clone(),
                triangles: a.triangles.clone(),
                face_tags: Vec::new(),
                matrix: None,
                rotation: None,
                translation_mm: None,
            },
            BatchBody {
                id: "b".into(),
                vertices_mm: b.vertices_mm.clone(),
                triangles: b.triangles.clone(),
                face_tags: Vec::new(),
                matrix: None,
                rotation: None,
                translation_mm: None,
            },
        ];
        let batch = batch_clearance(&bodies, 0.2, 0.0).unwrap();
        assert_eq!(batch.pairs[0].class, "coincident");
    }

    fn batch_box(id: &str, min: [f64; 3], max: [f64; 3], translation: Option<[f64; 3]>) -> BatchBody {
        let mesh = box_mesh(min, max).unwrap();
        BatchBody {
            id: id.into(),
            vertices_mm: mesh.vertices_mm,
            triangles: mesh.triangles,
            face_tags: Vec::new(),
            matrix: None,
            rotation: None,
            translation_mm: translation,
        }
    }

    #[test]
    fn batch_clearance_covers_four_classes_and_ignore() {
        let clash = batch_clearance(
            &[
                batch_box("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], None),
                batch_box("b", [5.0, 5.0, 5.0], [15.0, 15.0, 15.0], None),
            ],
            0.25,
            0.0,
        )
        .unwrap();
        assert_eq!(clash.pairs[0].class, "clash");

        let coincident = batch_clearance(
            &[
                batch_box("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], None),
                batch_box("b", [10.0, 0.0, 0.0], [20.0, 10.0, 10.0], None),
            ],
            0.25,
            0.0,
        )
        .unwrap();
        assert_eq!(coincident.pairs[0].class, "coincident");

        let fit = batch_clearance(
            &[
                batch_box("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], None),
                batch_box("b", [10.1, 0.0, 0.0], [20.0, 10.0, 10.0], None),
            ],
            0.25,
            0.0,
        )
        .unwrap();
        assert_eq!(fit.pairs[0].class, "fit");
        assert!((fit.pairs[0].distance_mm - 0.1).abs() < 1e-8);

        let clear = batch_clearance(
            &[
                batch_box("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], None),
                batch_box("b", [12.0, 0.0, 0.0], [22.0, 10.0, 10.0], None),
            ],
            0.25,
            0.0,
        )
        .unwrap();
        assert_eq!(clear.pairs[0].class, "clear");
        assert!((clear.pairs[0].distance_mm - 2.0).abs() < 1e-8);

        let ignored = batch_clearance(
            &[
                batch_box("big", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], None),
                batch_box("tiny", [20.0, 0.0, 0.0], [20.4, 0.4, 0.4], None),
            ],
            0.25,
            1.0,
        )
        .unwrap();
        assert!(ignored.pairs.is_empty());
        assert_eq!(
            ignored.ignored_pairs,
            vec![["big".to_string(), "tiny".to_string()]]
        );
    }

    #[test]
    fn batch_clearance_applies_rigid_translation() {
        let bodies = vec![
            batch_box("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], None),
            batch_box("b", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0], Some([12.0, 0.0, 0.0])),
        ];
        let batch = batch_clearance(&bodies, 0.25, 0.0).unwrap();
        assert_eq!(batch.pairs[0].class, "clear");
        assert!((batch.pairs[0].distance_mm - 2.0).abs() < 1e-8);
        assert_eq!(batch.pairs[0].body_a, "a");
        assert_eq!(batch.pairs[0].body_b, "b");
    }

    #[test]
    fn slider_along_y_hits_wall() {
        let block = box_mesh([-5.0, 0.0, -5.0], [5.0, 10.0, 5.0]).unwrap();
        let wall = box_mesh([-5.0, 50.0, -5.0], [5.0, 60.0, 5.0]).unwrap();
        let hit = bisect_slider_along(&block, &wall, [0.0, 1.0, 0.0], 0.0, 50.0, 0.001).unwrap();
        assert!((hit.value - 40.0).abs() <= 0.001, "travel {}", hit.value);
        let along_x = bisect_slider(
            &box_mesh([0.0, -5.0, -5.0], [10.0, 5.0, 5.0]).unwrap(),
            &box_mesh([50.0, -5.0, -5.0], [60.0, 5.0, 5.0]).unwrap(),
            0.0,
            50.0,
            0.001,
        )
        .unwrap();
        let along_axis = bisect_slider_along(
            &box_mesh([0.0, -5.0, -5.0], [10.0, 5.0, 5.0]).unwrap(),
            &box_mesh([50.0, -5.0, -5.0], [60.0, 5.0, 5.0]).unwrap(),
            [1.0, 0.0, 0.0],
            0.0,
            50.0,
            0.001,
        )
        .unwrap();
        assert_eq!(along_x.value.to_bits(), along_axis.value.to_bits());
    }

    #[test]
    fn coupled_helical_and_gear_bisection() {
        // Helix: rotate about Z and advance along Z with lead 36 mm/rev = 0.1 mm/deg.
        // A 10 mm cube starts at z=0..10. Wall occupies z=20..30. Contact at 10 mm travel → 100°.
        let block = box_mesh([-2.0, -2.0, 0.0], [2.0, 2.0, 10.0]).unwrap();
        let wall = box_mesh([-5.0, -5.0, 20.0], [5.0, 5.0, 30.0]).unwrap();
        let helical = bisect_coupled(
            &block,
            &wall,
            CoupledKind::RotToTrans,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            0.1,
            0.0,
            150.0,
            0.01,
        )
        .unwrap();
        assert!(
            (helical.driver_value - 100.0).abs() <= 0.01,
            "helical angle {}",
            helical.driver_value
        );
        assert!((helical.driven_value - 10.0).abs() <= 1e-3);

        let flap = flap_triangle(100.0).unwrap();
        let stop = box_mesh([70.0, 50.0, -10.0], [95.0, 70.0, 10.0]).unwrap();
        let gear = bisect_coupled(
            &flap,
            &stop,
            CoupledKind::RotToRot,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            1.0,
            0.0,
            45.0,
            0.01,
        )
        .unwrap();
        assert!((gear.driver_value - 30.0).abs() <= 0.01, "gear {}", gear.driver_value);

        let slider = box_mesh([0.0, -5.0, -5.0], [10.0, 5.0, 5.0]).unwrap();
        let stop_x = box_mesh([50.0, -5.0, -5.0], [60.0, 5.0, 5.0]).unwrap();
        let rack = bisect_coupled(
            &slider,
            &stop_x,
            CoupledKind::TransToTrans,
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            0.0,
            0.0,
            50.0,
            0.001,
        )
        .unwrap();
        assert!((rack.driver_value - 40.0).abs() <= 0.001, "rack {}", rack.driver_value);
    }

    #[test]
    fn batch_slider_and_coupled_cancel_mid_solve() {
        let inner = cylinder_shell(10.0, 0.0, 20.0, 48, 8).unwrap();
        let outer = cylinder_shell(12.0, 0.0, 20.0, 48, 8).unwrap();
        let bodies = vec![
            BatchBody {
                id: "inner".into(),
                vertices_mm: inner.vertices_mm,
                triangles: inner.triangles,
                face_tags: Vec::new(),
                matrix: None,
                rotation: None,
                translation_mm: None,
            },
            BatchBody {
                id: "outer".into(),
                vertices_mm: outer.vertices_mm,
                triangles: outer.triangles,
                face_tags: Vec::new(),
                matrix: None,
                rotation: None,
                translation_mm: None,
            },
        ];
        let token = CancelToken::cancel_after_checks(8);
        let err = batch_clearance_cancellable(&bodies, 0.1, 0.0, &token).unwrap_err();
        assert!(err.canceled, "{}", err.message);

        let block = box_mesh([0.0, -5.0, -5.0], [10.0, 5.0, 5.0]).unwrap();
        let wall = box_mesh([50.0, -5.0, -5.0], [60.0, 5.0, 5.0]).unwrap();
        let token = CancelToken::cancel_after_checks(12);
        let err = bisect_slider_along_cancellable(
            &block,
            &wall,
            [1.0, 0.0, 0.0],
            0.0,
            50.0,
            0.001,
            &token,
        )
        .unwrap_err();
        assert!(err.canceled, "{}", err.message);

        let flap = flap_triangle(100.0).unwrap();
        let stop = box_mesh([70.0, 50.0, -10.0], [95.0, 70.0, 10.0]).unwrap();
        let token = CancelToken::cancel_after_checks(12);
        let err = bisect_coupled_cancellable(
            &flap,
            &stop,
            CoupledKind::RotToRot,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            1.0,
            0.0,
            45.0,
            0.01,
            &token,
        )
        .unwrap_err();
        assert!(err.canceled, "{}", err.message);
    }

    #[test]
    fn batch_rejects_duplicate_ids_and_bad_matrix() {
        let a = batch_box("a", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], None);
        let err = batch_clearance(&[a.clone(), a], 0.1, 0.0).unwrap_err();
        assert!(err.message.contains("duplicated"));
        let mut bad = identity_matrix();
        bad[0][0] = 2.0;
        let mesh = box_mesh([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).unwrap();
        let err = mesh.transformed_matrix(bad).unwrap_err();
        assert!(err.message.contains("unit length") || err.message.contains("determinant"));
    }
}
