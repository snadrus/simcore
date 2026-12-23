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
    if (-1e-9..=1.0 + 1e-9).contains(&t) {
        Some(kinematics::add3(
            p,
            kinematics::scale3(dir, t.clamp(0.0, 1.0)),
        ))
    } else {
        None
    }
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
}
