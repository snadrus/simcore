// SPDX-License-Identifier: MIT OR Apache-2.0

//! Rigid kinematic chains.
//!
//! Joint anchors and axes are expressed in the parent link frame. The child
//! frame is `parent * joint`. A point in the child frame is
//! `R * p_local + t` (column-vector convention). Limit violations are clamped
//! and reported as `limit_reached`. Clash is never inferred here.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::error::{SimError, SimResult};
use crate::units::{self, nzero};

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Iso {
    /// Quaternion `(w, x, y, z)`, canonical with `w >= 0`.
    pub rotation: [f64; 4],
    pub origin_mm: [f64; 3],
}

impl Iso {
    pub fn identity() -> Self {
        Self {
            rotation: [1.0, 0.0, 0.0, 0.0],
            origin_mm: [0.0, 0.0, 0.0],
        }
    }

    pub fn mul(self, local: Iso) -> Iso {
        Iso {
            rotation: canon_quat(quat_mul(self.rotation, local.rotation)),
            origin_mm: add3(self.origin_mm, quat_rotate(self.rotation, local.origin_mm)),
        }
    }

    pub fn transform_point(self, p: [f64; 3]) -> [f64; 3] {
        add3(self.origin_mm, quat_rotate(self.rotation, p))
    }

    pub fn transform_vector(self, v: [f64; 3]) -> [f64; 3] {
        quat_rotate(self.rotation, v)
    }

    pub fn inverse(self) -> Iso {
        let qi = [
            self.rotation[0],
            -self.rotation[1],
            -self.rotation[2],
            -self.rotation[3],
        ];
        Iso {
            rotation: canon_quat(qi),
            origin_mm: sanitize3(quat_rotate(qi, scale3(self.origin_mm, -1.0))),
        }
    }

    /// Row-major 4×4, last column is the translation.
    pub fn matrix(&self) -> [[f64; 4]; 4] {
        let r = quat_to_mat3(self.rotation);
        [
            [
                nzero(r[0][0]),
                nzero(r[0][1]),
                nzero(r[0][2]),
                nzero(self.origin_mm[0]),
            ],
            [
                nzero(r[1][0]),
                nzero(r[1][1]),
                nzero(r[1][2]),
                nzero(self.origin_mm[1]),
            ],
            [
                nzero(r[2][0]),
                nzero(r[2][1]),
                nzero(r[2][2]),
                nzero(self.origin_mm[2]),
            ],
            [0.0, 0.0, 0.0, 1.0],
        ]
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum JointInput {
    Revolute {
        origin_mm: [f64; 3],
        axis: [f64; 3],
        angle_deg: f64,
        min_deg: f64,
        max_deg: f64,
    },
    Slider {
        origin_mm: [f64; 3],
        axis: [f64; 3],
        displacement_mm: f64,
        min_mm: f64,
        max_mm: f64,
    },
    Cylindrical {
        origin_mm: [f64; 3],
        axis: [f64; 3],
        angle_deg: f64,
        displacement_mm: f64,
        min_deg: f64,
        max_deg: f64,
        min_mm: f64,
        max_mm: f64,
    },
    Planar {
        origin_mm: [f64; 3],
        normal: [f64; 3],
        x_axis: [f64; 3],
        u_mm: f64,
        v_mm: f64,
        angle_deg: f64,
        min_u_mm: f64,
        max_u_mm: f64,
        min_v_mm: f64,
        max_v_mm: f64,
        min_deg: f64,
        max_deg: f64,
    },
    Ball {
        origin_mm: [f64; 3],
        rx_deg: f64,
        ry_deg: f64,
        rz_deg: f64,
        min_rx_deg: f64,
        max_rx_deg: f64,
        min_ry_deg: f64,
        max_ry_deg: f64,
        min_rz_deg: f64,
        max_rz_deg: f64,
        /// Maximum tilt of the child +Z axis away from the parent +Z axis.
        max_tilt_deg: f64,
    },
    /// Travel along `axis` is `lead_mm * angle_deg / 360`.
    Screw {
        origin_mm: [f64; 3],
        axis: [f64; 3],
        angle_deg: f64,
        lead_mm: f64,
        min_deg: f64,
        max_deg: f64,
        min_mm: f64,
        max_mm: f64,
    },
    /// `angle = ratio * driver_applied_angle`. External mesh is a negative ratio.
    Gear {
        origin_mm: [f64; 3],
        axis: [f64; 3],
        driver: String,
        ratio: f64,
        min_deg: f64,
        max_deg: f64,
    },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LinkInput {
    pub id: String,
    #[serde(default)]
    pub parent: Option<String>,
    #[serde(default)]
    pub joint: Option<JointInput>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct JointState {
    pub status: &'static str,
    pub commanded: BTreeMap<String, f64>,
    pub applied: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LinkState {
    pub id: String,
    pub parent: Option<String>,
    pub frame: Iso,
    pub matrix: [[f64; 4]; 4],
    pub joint: JointState,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ChainSolution {
    pub links: BTreeMap<String, LinkState>,
    pub limit_reached: bool,
    pub order: Vec<String>,
}

#[derive(Clone)]
struct Prepared {
    id: String,
    parent: Option<String>,
    joint: Option<JointInput>,
    gear_driver: Option<String>,
}

pub fn solve_chain(links: &[LinkInput]) -> SimResult<ChainSolution> {
    solve_chain_cancellable(links, crate::cancel::CancelToken::never())
}

pub fn solve_chain_cancellable(
    links: &[LinkInput],
    cancel: &crate::cancel::CancelToken,
) -> SimResult<ChainSolution> {
    cancel.check()?;
    if links.is_empty() {
        return Err(SimError::new("kinematic chain is empty"));
    }
    let mut prepared = Vec::new();
    let mut ids = BTreeSet::new();
    for link in links {
        if link.id.is_empty() || !ids.insert(link.id.clone()) {
            return Err(SimError::new(format!(
                "kinematic link id '{}' is missing or duplicated",
                link.id
            )));
        }
        let gear_driver = match &link.joint {
            Some(JointInput::Gear { driver, .. }) => Some(driver.clone()),
            _ => None,
        };
        if link.parent.is_none() && link.joint.is_some() {
            return Err(SimError::new(format!(
                "root link '{}' cannot carry a joint",
                link.id
            )));
        }
        if link.parent.is_some() && link.joint.is_none() {
            return Err(SimError::new(format!(
                "link '{}' needs a joint to its parent",
                link.id
            )));
        }
        prepared.push(Prepared {
            id: link.id.clone(),
            parent: link.parent.clone(),
            joint: link.joint.clone(),
            gear_driver,
        });
    }
    for item in &prepared {
        if let Some(parent) = &item.parent {
            if !ids.contains(parent) {
                return Err(SimError::new(format!(
                    "link '{}' parent '{parent}' is not in the chain",
                    item.id
                )));
            }
            if parent == &item.id {
                return Err(SimError::new(format!("link '{}' parents itself", item.id)));
            }
        }
        if let Some(driver) = &item.gear_driver {
            if !ids.contains(driver) {
                return Err(SimError::new(format!(
                    "gear '{}' driver '{driver}' is not in the chain",
                    item.id
                )));
            }
        }
    }

    let mut children: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut indeg: BTreeMap<String, usize> = BTreeMap::new();
    let mut by_id: BTreeMap<String, Prepared> = BTreeMap::new();
    for item in prepared {
        indeg.entry(item.id.clone()).or_insert(0);
        if let Some(parent) = &item.parent {
            children
                .entry(parent.clone())
                .or_default()
                .push(item.id.clone());
            *indeg.entry(item.id.clone()).or_insert(0) += 1;
        }
        if let Some(driver) = &item.gear_driver {
            if Some(driver) != item.parent.as_ref() {
                *indeg.entry(item.id.clone()).or_insert(0) += 1;
                children
                    .entry(driver.clone())
                    .or_default()
                    .push(item.id.clone());
            }
        }
        by_id.insert(item.id.clone(), item);
    }
    for kids in children.values_mut() {
        kids.sort();
        kids.dedup();
    }

    let mut remaining = indeg;
    let mut ready: BTreeSet<String> = remaining
        .iter()
        .filter_map(|(id, deg)| if *deg == 0 { Some(id.clone()) } else { None })
        .collect();
    let mut order = Vec::new();
    while let Some(id) = ready.iter().next().cloned() {
        ready.remove(&id);
        order.push(id.clone());
        if let Some(kids) = children.get(&id) {
            for kid in kids {
                let deg = remaining.get_mut(kid).expect("link degree");
                *deg -= 1;
                if *deg == 0 {
                    ready.insert(kid.clone());
                }
            }
        }
    }
    if order.len() != by_id.len() {
        return Err(SimError::new(
            "kinematic chain has a cycle (parent or gear driver)",
        ));
    }

    let mut frames: BTreeMap<String, Iso> = BTreeMap::new();
    let mut states: BTreeMap<String, LinkState> = BTreeMap::new();
    let mut applied_angle: BTreeMap<String, f64> = BTreeMap::new();
    let mut limit_reached = false;

    for id in &order {
        cancel.check()?;
        let item = by_id.get(id).unwrap();
        let (frame, joint_state, angle) = if item.parent.is_none() {
            (
                Iso::identity(),
                JointState {
                    status: "fixed",
                    commanded: BTreeMap::new(),
                    applied: BTreeMap::new(),
                },
                None,
            )
        } else {
            let parent_frame = *frames
                .get(item.parent.as_ref().unwrap())
                .ok_or_else(|| SimError::new(format!("parent of '{id}' was not solved")))?;
            let joint = item.joint.as_ref().unwrap();
            let (local, state, angle) = eval_joint(joint, &applied_angle)?;
            (parent_frame.mul(local), state, angle)
        };
        if joint_state.status == "limit_reached" {
            limit_reached = true;
        }
        if let Some(angle) = angle {
            applied_angle.insert(id.clone(), angle);
        }
        let matrix = frame.matrix();
        frames.insert(id.clone(), frame);
        states.insert(
            id.clone(),
            LinkState {
                id: id.clone(),
                parent: item.parent.clone(),
                frame,
                matrix,
                joint: joint_state,
            },
        );
    }

    Ok(ChainSolution {
        links: states,
        limit_reached,
        order,
    })
}

fn eval_joint(
    joint: &JointInput,
    applied_angle: &BTreeMap<String, f64>,
) -> SimResult<(Iso, JointState, Option<f64>)> {
    match joint {
        JointInput::Revolute {
            origin_mm,
            axis,
            angle_deg,
            min_deg,
            max_deg,
        } => {
            let axis = unit(*axis, "revolute axis")?;
            let (angle, hit) = clamp(*angle_deg, *min_deg, *max_deg, "revolute angle")?;
            Ok((
                revolute_iso(*origin_mm, axis, angle)?,
                state(hit, [("angle_deg", *angle_deg)], [("angle_deg", angle)]),
                Some(angle),
            ))
        }
        JointInput::Slider {
            origin_mm,
            axis,
            displacement_mm,
            min_mm,
            max_mm,
        } => {
            let axis = unit(*axis, "slider axis")?;
            let (disp, hit) = clamp(*displacement_mm, *min_mm, *max_mm, "slider travel")?;
            Ok((
                slider_iso(*origin_mm, axis, disp)?,
                state(
                    hit,
                    [("displacement_mm", *displacement_mm)],
                    [("displacement_mm", disp)],
                ),
                None,
            ))
        }
        JointInput::Cylindrical {
            origin_mm,
            axis,
            angle_deg,
            displacement_mm,
            min_deg,
            max_deg,
            min_mm,
            max_mm,
        } => {
            let axis = unit(*axis, "cylindrical axis")?;
            let (angle, hit_a) = clamp(*angle_deg, *min_deg, *max_deg, "cylindrical angle")?;
            let (disp, hit_d) = clamp(*displacement_mm, *min_mm, *max_mm, "cylindrical travel")?;
            Ok((
                screw_like_iso(*origin_mm, axis, angle, disp)?,
                state(
                    hit_a || hit_d,
                    [
                        ("angle_deg", *angle_deg),
                        ("displacement_mm", *displacement_mm),
                    ],
                    [("angle_deg", angle), ("displacement_mm", disp)],
                ),
                Some(angle),
            ))
        }
        JointInput::Planar {
            origin_mm,
            normal,
            x_axis,
            u_mm,
            v_mm,
            angle_deg,
            min_u_mm,
            max_u_mm,
            min_v_mm,
            max_v_mm,
            min_deg,
            max_deg,
        } => {
            let normal = unit(*normal, "planar normal")?;
            let mut x_axis = reject(*x_axis, normal);
            x_axis = unit(x_axis, "planar x_axis")?;
            let y_axis = cross(normal, x_axis);
            let (u, hit_u) = clamp(*u_mm, *min_u_mm, *max_u_mm, "planar u")?;
            let (v, hit_v) = clamp(*v_mm, *min_v_mm, *max_v_mm, "planar v")?;
            let (angle, hit_a) = clamp(*angle_deg, *min_deg, *max_deg, "planar angle")?;
            let translation = add3(*origin_mm, add3(scale3(x_axis, u), scale3(y_axis, v)));
            let q = quat_from_axis_angle(normal, units::deg_to_rad(angle))?;
            Ok((
                Iso {
                    rotation: q,
                    origin_mm: sanitize3(translation),
                },
                state(
                    hit_u || hit_v || hit_a,
                    [("u_mm", *u_mm), ("v_mm", *v_mm), ("angle_deg", *angle_deg)],
                    [("u_mm", u), ("v_mm", v), ("angle_deg", angle)],
                ),
                Some(angle),
            ))
        }
        JointInput::Ball {
            origin_mm,
            rx_deg,
            ry_deg,
            rz_deg,
            min_rx_deg,
            max_rx_deg,
            min_ry_deg,
            max_ry_deg,
            min_rz_deg,
            max_rz_deg,
            max_tilt_deg,
        } => {
            let (mut rx, hit_x) = clamp(*rx_deg, *min_rx_deg, *max_rx_deg, "ball rx")?;
            let (mut ry, hit_y) = clamp(*ry_deg, *min_ry_deg, *max_ry_deg, "ball ry")?;
            let (mut rz, hit_z) = clamp(*rz_deg, *min_rz_deg, *max_rz_deg, "ball rz")?;
            units::require_finite("max_tilt_deg", *max_tilt_deg)?;
            if *max_tilt_deg < 0.0 {
                return Err(SimError::new("max_tilt_deg must be >= 0"));
            }
            let mut hit_tilt = false;
            let mut guard = 0;
            while tilt_deg(rx, ry, rz)? > *max_tilt_deg + 1e-12 && guard < 60 {
                hit_tilt = true;
                let scale = *max_tilt_deg / tilt_deg(rx, ry, rz)?;
                // Scale the swing. rz is kept because a pure spin has zero tilt.
                let before = tilt_deg(rx, ry, rz)?;
                rx *= scale;
                ry *= scale;
                let after = tilt_deg(rx, ry, rz)?;
                if after > *max_tilt_deg && (before - after).abs() < 1e-10 {
                    // Tilt is produced by rz coupling. Scale all three.
                    rz *= scale;
                }
                guard += 1;
            }
            let q = ball_quat(rx, ry, rz)?;
            Ok((
                Iso {
                    rotation: q,
                    origin_mm: sanitize3(*origin_mm),
                },
                state(
                    hit_x || hit_y || hit_z || hit_tilt,
                    [
                        ("rx_deg", *rx_deg),
                        ("ry_deg", *ry_deg),
                        ("rz_deg", *rz_deg),
                    ],
                    [("rx_deg", rx), ("ry_deg", ry), ("rz_deg", rz)],
                ),
                None,
            ))
        }
        JointInput::Screw {
            origin_mm,
            axis,
            angle_deg,
            lead_mm,
            min_deg,
            max_deg,
            min_mm,
            max_mm,
        } => {
            let axis = unit(*axis, "screw axis")?;
            units::require_finite("lead_mm", *lead_mm)?;
            let (mut angle, hit_a) = clamp(*angle_deg, *min_deg, *max_deg, "screw angle")?;
            let mut travel = *lead_mm * angle / 360.0;
            let mut hit_t = false;
            if travel < *min_mm || travel > *max_mm {
                if lead_mm.abs() < 1e-15 {
                    return Err(SimError::new(
                        "screw travel is outside its limits but lead is zero",
                    ));
                }
                let clamped_travel = travel.clamp(*min_mm, *max_mm);
                angle = clamped_travel * 360.0 / *lead_mm;
                let (angle2, hit2) = clamp(angle, *min_deg, *max_deg, "screw angle")?;
                angle = angle2;
                travel = *lead_mm * angle / 360.0;
                hit_t = true;
                let _ = hit2;
            }
            Ok((
                screw_like_iso(*origin_mm, axis, angle, travel)?,
                state(
                    hit_a || hit_t,
                    [
                        ("angle_deg", *angle_deg),
                        ("travel_mm", *lead_mm * *angle_deg / 360.0),
                    ],
                    [("angle_deg", angle), ("travel_mm", travel)],
                ),
                Some(angle),
            ))
        }
        JointInput::Gear {
            origin_mm,
            axis,
            driver,
            ratio,
            min_deg,
            max_deg,
        } => {
            let axis = unit(*axis, "gear axis")?;
            let driver_angle = applied_angle.get(driver).copied().ok_or_else(|| {
                SimError::new(format!(
                    "gear driver '{driver}' has no applied angle (it must be revolute, cylindrical, screw, planar, or gear)"
                ))
            })?;
            units::require_finite("ratio", *ratio)?;
            let commanded = *ratio * driver_angle;
            let (angle, hit) = clamp(commanded, *min_deg, *max_deg, "gear angle")?;
            Ok((
                revolute_iso(*origin_mm, axis, angle)?,
                state(
                    hit,
                    [("angle_deg", commanded), ("ratio", *ratio)],
                    [("angle_deg", angle), ("ratio", *ratio)],
                ),
                Some(angle),
            ))
        }
    }
}

fn state<const N: usize, const M: usize>(
    hit: bool,
    commanded: [(&str, f64); N],
    applied: [(&str, f64); M],
) -> JointState {
    JointState {
        status: if hit { "limit_reached" } else { "ok" },
        commanded: pairs(commanded),
        applied: pairs(applied),
    }
}

fn pairs<const N: usize>(items: [(&str, f64); N]) -> BTreeMap<String, f64> {
    items
        .into_iter()
        .map(|(k, v)| (k.to_string(), nzero(v)))
        .collect()
}

fn clamp(value: f64, min_v: f64, max_v: f64, name: &str) -> SimResult<(f64, bool)> {
    let value = units::require_finite(name, value)?;
    let min_v = units::require_finite(&format!("{name} min"), min_v)?;
    let max_v = units::require_finite(&format!("{name} max"), max_v)?;
    if min_v > max_v {
        return Err(SimError::new(format!("{name} min exceeds max")));
    }
    if value < min_v {
        Ok((min_v, true))
    } else if value > max_v {
        Ok((max_v, true))
    } else {
        Ok((value, false))
    }
}

fn revolute_iso(origin: [f64; 3], axis: [f64; 3], angle_deg: f64) -> SimResult<Iso> {
    Ok(Iso {
        rotation: quat_from_axis_angle(axis, units::deg_to_rad(angle_deg))?,
        origin_mm: sanitize3(origin),
    })
}

fn slider_iso(origin: [f64; 3], axis: [f64; 3], disp: f64) -> SimResult<Iso> {
    Ok(Iso {
        rotation: [1.0, 0.0, 0.0, 0.0],
        origin_mm: sanitize3(add3(origin, scale3(axis, disp))),
    })
}

fn screw_like_iso(origin: [f64; 3], axis: [f64; 3], angle_deg: f64, travel: f64) -> SimResult<Iso> {
    Ok(Iso {
        rotation: quat_from_axis_angle(axis, units::deg_to_rad(angle_deg))?,
        origin_mm: sanitize3(add3(origin, scale3(axis, travel))),
    })
}

/// Slider coordinate of an inline crank-slider.
///
/// Pivot at the origin, slider axis +X, crank angle measured from +X.
/// `x = r cos θ + sqrt(l² - (r sin θ)²)`.
pub fn crank_slider_x(crank_mm: f64, rod_mm: f64, angle_rad: f64) -> SimResult<f64> {
    let crank_mm = units::require_positive("crank_mm", crank_mm)?;
    let rod_mm = units::require_positive("rod_mm", rod_mm)?;
    let angle_rad = units::require_finite("angle_rad", angle_rad)?;
    let s = crank_mm * angle_rad.sin();
    let disc = rod_mm * rod_mm - s * s;
    if disc < 0.0 {
        return Err(SimError::new(
            "crank-slider is locked: crank projection exceeds the rod",
        ));
    }
    Ok(nzero(crank_mm * angle_rad.cos() + disc.sqrt()))
}

/// Rod angle from +X, `sin γ = -(r/l) sin θ`, with `cos γ >= 0`.
pub fn crank_slider_rod_angle_rad(crank_mm: f64, rod_mm: f64, angle_rad: f64) -> SimResult<f64> {
    let crank_mm = units::require_positive("crank_mm", crank_mm)?;
    let rod_mm = units::require_positive("rod_mm", rod_mm)?;
    let angle_rad = units::require_finite("angle_rad", angle_rad)?;
    let s = -(crank_mm / rod_mm) * angle_rad.sin();
    if s.abs() > 1.0 {
        return Err(SimError::new(
            "crank-slider is locked: crank projection exceeds the rod",
        ));
    }
    Ok(s.asin())
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CrankSliderSolution {
    pub angle_deg: f64,
    pub rod_angle_deg: f64,
    pub slider_x_mm: f64,
    pub crank_pin_mm: [f64; 3],
    pub chain: ChainSolution,
}

/// Build the crank, rod, and slider with the joint solver.
///
/// The rod angle comes from `asin`. The reported slider position is the
/// solved frame origin, which the oracle compares with [`crank_slider_x`].
pub fn solve_crank_slider(
    crank_mm: f64,
    rod_mm: f64,
    angle_deg: f64,
) -> SimResult<CrankSliderSolution> {
    let angle_deg = units::require_finite("angle_deg", angle_deg)?;
    let angle_rad = units::deg_to_rad(angle_deg);
    let gamma = crank_slider_rod_angle_rad(crank_mm, rod_mm, angle_rad)?;
    let gamma_deg = units::rad_to_deg(gamma);
    let relative = gamma_deg - angle_deg;
    let x = crank_mm * angle_rad.cos() + rod_mm * gamma.cos();
    let links = vec![
        LinkInput {
            id: "ground".into(),
            parent: None,
            joint: None,
        },
        LinkInput {
            id: "crank".into(),
            parent: Some("ground".into()),
            joint: Some(JointInput::Revolute {
                origin_mm: [0.0, 0.0, 0.0],
                axis: [0.0, 0.0, 1.0],
                angle_deg,
                min_deg: -360.0,
                max_deg: 360.0,
            }),
        },
        LinkInput {
            id: "rod".into(),
            parent: Some("crank".into()),
            joint: Some(JointInput::Revolute {
                origin_mm: [crank_mm, 0.0, 0.0],
                axis: [0.0, 0.0, 1.0],
                angle_deg: relative,
                min_deg: -720.0,
                max_deg: 720.0,
            }),
        },
        LinkInput {
            id: "slider".into(),
            parent: Some("ground".into()),
            joint: Some(JointInput::Slider {
                origin_mm: [0.0, 0.0, 0.0],
                axis: [1.0, 0.0, 0.0],
                displacement_mm: x,
                min_mm: -1.0e6,
                max_mm: 1.0e6,
            }),
        },
    ];
    let chain = solve_chain(&links)?;
    let pin = chain
        .links
        .get("crank")
        .unwrap()
        .frame
        .transform_point([crank_mm, 0.0, 0.0]);
    let slider = chain.links.get("slider").unwrap().frame.origin_mm;
    Ok(CrankSliderSolution {
        angle_deg: nzero(angle_deg),
        rod_angle_deg: nzero(gamma_deg),
        slider_x_mm: nzero(slider[0]),
        crank_pin_mm: [nzero(pin[0]), nzero(pin[1]), nzero(pin[2])],
        chain,
    })
}

fn ball_quat(rx: f64, ry: f64, rz: f64) -> SimResult<[f64; 4]> {
    // Extrinsic XYZ: Rz * Ry * Rx, so Rx is applied first in the parent frame.
    let qx = quat_from_axis_angle([1.0, 0.0, 0.0], units::deg_to_rad(rx))?;
    let qy = quat_from_axis_angle([0.0, 1.0, 0.0], units::deg_to_rad(ry))?;
    let qz = quat_from_axis_angle([0.0, 0.0, 1.0], units::deg_to_rad(rz))?;
    Ok(canon_quat(quat_mul(qz, quat_mul(qy, qx))))
}

fn tilt_deg(rx: f64, ry: f64, rz: f64) -> SimResult<f64> {
    let q = ball_quat(rx, ry, rz)?;
    let z = quat_rotate(q, [0.0, 0.0, 1.0]);
    let c = z[2].clamp(-1.0, 1.0);
    Ok(units::rad_to_deg(c.acos()))
}

fn sanitize3(p: [f64; 3]) -> [f64; 3] {
    [nzero(p[0]), nzero(p[1]), nzero(p[2])]
}

pub fn unit(v: [f64; 3], name: &str) -> SimResult<[f64; 3]> {
    for (i, c) in v.iter().enumerate() {
        units::require_finite(&format!("{name}[{i}]"), *c)?;
    }
    let n = norm3(v);
    if n < 1e-15 {
        return Err(SimError::new(format!("{name} has zero length")));
    }
    Ok(scale3(v, 1.0 / n))
}

fn reject(v: [f64; 3], along_unit: [f64; 3]) -> [f64; 3] {
    let d = dot3(v, along_unit);
    sub3(v, scale3(along_unit, d))
}

pub fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

pub fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

pub fn quat_mul(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    let (aw, ax, ay, az) = (a[0], a[1], a[2], a[3]);
    let (bw, bx, by, bz) = (b[0], b[1], b[2], b[3]);
    [
        aw * bw - ax * bx - ay * by - az * bz,
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
    ]
}

pub fn quat_from_axis_angle(axis_unit: [f64; 3], angle_rad: f64) -> SimResult<[f64; 4]> {
    units::require_finite("angle", angle_rad)?;
    let (s, c) = (angle_rad * 0.5).sin_cos();
    Ok(canon_quat([
        c,
        axis_unit[0] * s,
        axis_unit[1] * s,
        axis_unit[2] * s,
    ]))
}

pub fn canon_quat(q: [f64; 4]) -> [f64; 4] {
    let n = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
    let mut q = if n < 1e-15 {
        [1.0, 0.0, 0.0, 0.0]
    } else {
        [q[0] / n, q[1] / n, q[2] / n, q[3] / n]
    };
    let flip = q[0] < 0.0
        || (q[0] == 0.0
            && (q[1] < 0.0 || (q[1] == 0.0 && (q[2] < 0.0 || (q[2] == 0.0 && q[3] < 0.0)))));
    if flip {
        q = [-q[0], -q[1], -q[2], -q[3]];
    }
    [nzero(q[0]), nzero(q[1]), nzero(q[2]), nzero(q[3])]
}

pub fn quat_rotate(q: [f64; 4], v: [f64; 3]) -> [f64; 3] {
    let p = [0.0, v[0], v[1], v[2]];
    let qi = [q[0], -q[1], -q[2], -q[3]];
    let r = quat_mul(quat_mul(q, p), qi);
    [nzero(r[1]), nzero(r[2]), nzero(r[3])]
}

pub fn quat_to_mat3(q: [f64; 4]) -> [[f64; 3]; 3] {
    let (w, x, y, z) = (q[0], q[1], q[2], q[3]);
    let xx = x * x;
    let yy = y * y;
    let zz = z * z;
    let xy = x * y;
    let xz = x * z;
    let yz = y * z;
    let wx = w * x;
    let wy = w * y;
    let wz = w * z;
    [
        [1.0 - 2.0 * (yy + zz), 2.0 * (xy - wz), 2.0 * (xz + wy)],
        [2.0 * (xy + wz), 1.0 - 2.0 * (xx + zz), 2.0 * (yz - wx)],
        [2.0 * (xz - wy), 2.0 * (yz + wx), 1.0 - 2.0 * (xx + yy)],
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revolute_limit_is_not_a_clash() {
        let links = vec![
            LinkInput {
                id: "ground".into(),
                parent: None,
                joint: None,
            },
            LinkInput {
                id: "flap".into(),
                parent: Some("ground".into()),
                joint: Some(JointInput::Revolute {
                    origin_mm: [0.0, 0.0, 0.0],
                    axis: [0.0, 0.0, 1.0],
                    angle_deg: 120.0,
                    min_deg: 0.0,
                    max_deg: 90.0,
                }),
            },
        ];
        let solved = solve_chain(&links).unwrap();
        assert!(solved.limit_reached);
        let flap = &solved.links["flap"];
        assert_eq!(flap.joint.status, "limit_reached");
        assert!((flap.joint.applied["angle_deg"] - 90.0).abs() < 1e-12);
        let tip = flap.frame.transform_point([10.0, 0.0, 0.0]);
        assert!((tip[0] - 0.0).abs() < 1e-9);
        assert!((tip[1] - 10.0).abs() < 1e-9);
    }

    #[test]
    fn screw_advances_one_lead_per_turn() {
        let links = vec![
            LinkInput {
                id: "ground".into(),
                parent: None,
                joint: None,
            },
            LinkInput {
                id: "screw".into(),
                parent: Some("ground".into()),
                joint: Some(JointInput::Screw {
                    origin_mm: [0.0, 0.0, 0.0],
                    axis: [0.0, 0.0, 1.0],
                    angle_deg: 180.0,
                    lead_mm: 5.0,
                    min_deg: -3600.0,
                    max_deg: 3600.0,
                    min_mm: -100.0,
                    max_mm: 100.0,
                }),
            },
        ];
        let solved = solve_chain(&links).unwrap();
        let origin = solved.links["screw"].frame.origin_mm;
        assert!((origin[2] - 2.5).abs() < 1e-12);
        assert!(!solved.limit_reached);
    }

    #[test]
    fn gear_uses_applied_driver_angle_and_sign() {
        let links = vec![
            LinkInput {
                id: "ground".into(),
                parent: None,
                joint: None,
            },
            LinkInput {
                id: "driver".into(),
                parent: Some("ground".into()),
                joint: Some(JointInput::Revolute {
                    origin_mm: [0.0, 0.0, 0.0],
                    axis: [0.0, 0.0, 1.0],
                    angle_deg: 20.0,
                    min_deg: -180.0,
                    max_deg: 180.0,
                }),
            },
            LinkInput {
                id: "driven".into(),
                parent: Some("ground".into()),
                joint: Some(JointInput::Gear {
                    origin_mm: [40.0, 0.0, 0.0],
                    axis: [0.0, 0.0, 1.0],
                    driver: "driver".into(),
                    ratio: -2.0,
                    min_deg: -180.0,
                    max_deg: 180.0,
                }),
            },
        ];
        let solved = solve_chain(&links).unwrap();
        assert!((solved.links["driven"].joint.applied["angle_deg"] + 40.0).abs() < 1e-12);
    }

    #[test]
    fn crank_slider_two_formulas_and_frames_agree() {
        let crank = 30.0;
        let rod = 80.0;
        let angle_deg = 40.0;
        let solved = solve_crank_slider(crank, rod, angle_deg).unwrap();
        let closed = crank_slider_x(crank, rod, units::deg_to_rad(angle_deg)).unwrap();
        assert!((solved.slider_x_mm - closed).abs() < 1e-9);
        let rod_end = solved.chain.links["rod"]
            .frame
            .transform_point([rod, 0.0, 0.0]);
        assert!((rod_end[0] - closed).abs() < 1e-8);
        assert!(rod_end[1].abs() < 1e-8);
        let pin_dist = norm3(sub3(solved.crank_pin_mm, [closed, 0.0, 0.0]));
        assert!((pin_dist - rod).abs() < 1e-8);
    }

    #[test]
    fn repeated_solve_is_bit_identical() {
        let a = solve_crank_slider(30.0, 80.0, 40.0).unwrap();
        let b = solve_crank_slider(30.0, 80.0, 40.0).unwrap();
        let ja = serde_json::to_string(&a.chain).unwrap();
        let jb = serde_json::to_string(&b.chain).unwrap();
        assert_eq!(ja, jb);
    }
}
