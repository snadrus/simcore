// SPDX-License-Identifier: MIT OR Apache-2.0

//! Multi-body assembly: joints, couplers, and distance/angle mates.
//!
//! Bodies are rigid frames. Joints supply commanded coordinates. Couplers
//! overwrite a driven joint from a driver through an exact ratio. Distance
//! and angle mates then pull remaining free coordinates with a deterministic
//! Gauss–Newton pass. Limits clamp and are reported separately from clash.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::cancel::CancelToken;
use crate::error::{SimError, SimResult};
use crate::kinematics::{self, Iso, JointInput};
use crate::units::{self, nzero};

const MATE_TOL_MM: f64 = 1.0e-8;
const MATE_TOL_DEG: f64 = 1.0e-8;
const MAX_ITERS: u32 = 40;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BodyInput {
    pub id: String,
    #[serde(default)]
    pub fixed: bool,
    #[serde(default = "zero3")]
    pub origin_mm: [f64; 3],
    #[serde(default = "identity_quat")]
    pub rotation: [f64; 4],
}

fn zero3() -> [f64; 3] {
    [0.0, 0.0, 0.0]
}

fn identity_quat() -> [f64; 4] {
    [1.0, 0.0, 0.0, 0.0]
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AssemblyJoint {
    pub id: String,
    pub parent: String,
    pub child: String,
    pub joint: JointInput,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CouplerKind {
    RotToTrans,
    RotToRot,
    TransToTrans,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CouplerInput {
    pub id: String,
    pub driver: String,
    pub driven: String,
    pub ratio: f64,
    pub kind: CouplerKind,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MateInput {
    pub id: String,
    #[serde(rename = "type")]
    pub kind: MateKind,
    pub body_a: String,
    pub body_b: String,
    #[serde(default = "zero3")]
    pub point_a_mm: [f64; 3],
    #[serde(default = "zero3")]
    pub point_b_mm: [f64; 3],
    #[serde(default)]
    pub axis_a: Option<[f64; 3]>,
    #[serde(default)]
    pub axis_b: Option<[f64; 3]>,
    #[serde(default)]
    pub value: Option<f64>,
    #[serde(default)]
    pub min: Option<f64>,
    #[serde(default)]
    pub max: Option<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MateKind {
    Distance,
    Angle,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct BodyState {
    pub id: String,
    pub fixed: bool,
    pub frame: Iso,
    pub matrix: [[f64; 4]; 4],
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CouplerState {
    pub id: String,
    pub kind: CouplerKind,
    pub ratio: f64,
    pub driver_value: f64,
    pub driven_value: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MateState {
    pub id: String,
    pub kind: MateKind,
    pub measured: f64,
    pub target: Option<f64>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub residual: f64,
    pub status: String,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct AssemblySolution {
    pub bodies: BTreeMap<String, BodyState>,
    pub joints: BTreeMap<String, kinematics::JointState>,
    pub couplers: Vec<CouplerState>,
    pub mates: Vec<MateState>,
    pub remaining_dof: i32,
    pub residual: f64,
    pub status: String,
    pub limit_reached: bool,
    pub iterations: u32,
}

#[derive(Clone)]
struct Coord {
    joint_id: String,
    key: &'static str,
    value: f64,
    min: f64,
    max: f64,
    driven: bool,
}

pub fn solve_assembly(
    bodies: &[BodyInput],
    joints: &[AssemblyJoint],
    couplers: &[CouplerInput],
    mates: &[MateInput],
) -> SimResult<AssemblySolution> {
    solve_assembly_cancellable(bodies, joints, couplers, mates, CancelToken::never())
}

pub fn solve_assembly_cancellable(
    bodies: &[BodyInput],
    joints: &[AssemblyJoint],
    couplers: &[CouplerInput],
    mates: &[MateInput],
    cancel: &CancelToken,
) -> SimResult<AssemblySolution> {
    cancel.check()?;
    if bodies.is_empty() {
        return Err(SimError::new("assembly needs at least one body"));
    }
    let mut body_ids = BTreeSet::new();
    let mut body_map: BTreeMap<String, BodyInput> = BTreeMap::new();
    for body in bodies {
        if body.id.is_empty() || !body_ids.insert(body.id.clone()) {
            return Err(SimError::new(format!(
                "assembly body id '{}' is missing or duplicated",
                body.id
            )));
        }
        for (i, c) in body.origin_mm.iter().enumerate() {
            units::require_finite(&format!("body {} origin[{i}]", body.id), *c)?;
        }
        body_map.insert(body.id.clone(), body.clone());
    }
    if !body_map.values().any(|body| body.fixed) {
        return Err(SimError::new("assembly needs at least one fixed body"));
    }

    let mut joint_ids = BTreeSet::new();
    let mut joint_map: BTreeMap<String, AssemblyJoint> = BTreeMap::new();
    for joint in joints {
        if joint.id.is_empty() || !joint_ids.insert(joint.id.clone()) {
            return Err(SimError::new(format!(
                "assembly joint id '{}' is missing or duplicated",
                joint.id
            )));
        }
        if !body_ids.contains(&joint.parent) || !body_ids.contains(&joint.child) {
            return Err(SimError::new(format!(
                "joint '{}' references an unknown body",
                joint.id
            )));
        }
        if joint.parent == joint.child {
            return Err(SimError::new(format!(
                "joint '{}' connects a body to itself",
                joint.id
            )));
        }
        joint_map.insert(joint.id.clone(), joint.clone());
    }

    let mut coupler_ids = BTreeSet::new();
    for coupler in couplers {
        cancel.check()?;
        if coupler.id.is_empty() || !coupler_ids.insert(coupler.id.clone()) {
            return Err(SimError::new(format!(
                "coupler id '{}' is missing or duplicated",
                coupler.id
            )));
        }
        units::require_finite("coupler ratio", coupler.ratio)?;
        if !joint_ids.contains(&coupler.driver) || !joint_ids.contains(&coupler.driven) {
            return Err(SimError::new(format!(
                "coupler '{}' references an unknown joint",
                coupler.id
            )));
        }
        if coupler.driver == coupler.driven {
            return Err(SimError::new(format!(
                "coupler '{}' drives itself",
                coupler.id
            )));
        }
        validate_coupler_kinds(coupler, &joint_map)?;
    }

    let mut mate_ids = BTreeSet::new();
    for mate in mates {
        if mate.id.is_empty() || !mate_ids.insert(mate.id.clone()) {
            return Err(SimError::new(format!(
                "mate id '{}' is missing or duplicated",
                mate.id
            )));
        }
        if !body_ids.contains(&mate.body_a) || !body_ids.contains(&mate.body_b) {
            return Err(SimError::new(format!(
                "mate '{}' references an unknown body",
                mate.id
            )));
        }
        if let Some(min) = mate.min {
            units::require_finite("mate min", min)?;
        }
        if let Some(max) = mate.max {
            units::require_finite("mate max", max)?;
        }
        if let (Some(min), Some(max)) = (mate.min, mate.max) {
            if min > max {
                return Err(SimError::new(format!("mate '{}' min exceeds max", mate.id)));
            }
        }
        if let Some(value) = mate.value {
            units::require_finite("mate value", value)?;
        }
        if mate.kind == MateKind::Angle && (mate.axis_a.is_none() || mate.axis_b.is_none()) {
            return Err(SimError::new(format!(
                "angle mate '{}' needs axis_a and axis_b",
                mate.id
            )));
        }
    }

    let mut coords = collect_coords(&joint_map)?;
    let driven_ids: BTreeSet<String> = couplers.iter().map(|c| c.driven.clone()).collect();
    for coord in &mut coords {
        if driven_ids.contains(&coord.joint_id) {
            coord.driven = true;
        }
    }

    apply_couplers(&mut coords, couplers, &joint_map)?;
    let mut iterations = 0u32;
    let free_count = coords.iter().filter(|c| !c.driven).count();
    if !mates.is_empty() && free_count > 0 {
        nudge_singular_start(mates, &body_map, &joint_map, &mut coords, cancel)?;
        for _ in 0..MAX_ITERS {
            cancel.check()?;
            iterations += 1;
            let frames = evaluate_frames(&body_map, &joint_map, &coords)?;
            let residual = mate_residuals(mates, &frames)?;
            if residual_norm(&residual) <= MATE_TOL_MM {
                break;
            }
            let jac = numerical_jacobian(mates, &body_map, &joint_map, &coords, cancel)?;
            let delta = solve_normal(&jac, &residual)?;
            let mut free_i = 0usize;
            for coord in &mut coords {
                if coord.driven {
                    continue;
                }
                coord.value = (coord.value + delta[free_i]).clamp(coord.min, coord.max);
                free_i += 1;
            }
            apply_couplers(&mut coords, couplers, &joint_map)?;
        }
    }

    let frames = evaluate_frames(&body_map, &joint_map, &coords)?;
    let (joint_states, mut limit_reached) = joint_states_from_coords(&joint_map, &coords)?;
    let coupler_states = coupler_states(couplers, &coords)?;
    let mate_states = evaluate_mates(mates, &frames)?;
    // A mate whose commanded pose sat on or past a min/max is a limit event,
    // even after the solver pulls the free coordinates back into range.
    if !mates.is_empty() {
        let commanded = collect_coords(&joint_map)?;
        let mut commanded = commanded;
        apply_couplers(&mut commanded, couplers, &joint_map)?;
        let commanded_frames = evaluate_frames(&body_map, &joint_map, &commanded)?;
        for mate in mates {
            let measured = measure_mate(mate, &commanded_frames)?;
            if mate.min.is_some_and(|min| measured < min - 1e-12)
                || mate.max.is_some_and(|max| measured > max + 1e-12)
            {
                limit_reached = true;
            }
        }
    }
    let residual = mate_states
        .iter()
        .map(|m| m.residual * m.residual)
        .sum::<f64>()
        .sqrt();
    let constraint_count = mates.len() as i32 + couplers.len() as i32;
    let remaining_dof = (free_count as i32) - mates.len() as i32;
    let mate_limit = mate_states
        .iter()
        .any(|m| m.status == "limit_violated" || m.status == "limit_reached");
    limit_reached |= mate_limit;
    let over = residual > 1.0e-6;
    let status = if over {
        "over_constrained"
    } else if remaining_dof > 0 {
        "under_constrained"
    } else if remaining_dof < 0 && constraint_count > 0 && residual > MATE_TOL_MM {
        "over_constrained"
    } else {
        "ok"
    };

    let mut body_states = BTreeMap::new();
    for (id, frame) in &frames {
        let body = &body_map[id];
        body_states.insert(
            id.clone(),
            BodyState {
                id: id.clone(),
                fixed: body.fixed,
                frame: *frame,
                matrix: frame.matrix(),
            },
        );
    }

    Ok(AssemblySolution {
        bodies: body_states,
        joints: joint_states,
        couplers: coupler_states,
        mates: mate_states,
        remaining_dof,
        residual: nzero(residual),
        status: status.to_string(),
        limit_reached: limit_reached || mate_limit,
        iterations,
    })
}

fn validate_coupler_kinds(
    coupler: &CouplerInput,
    joints: &BTreeMap<String, AssemblyJoint>,
) -> SimResult<()> {
    let driver = joint_dof_kind(&joints[&coupler.driver].joint);
    let driven = joint_dof_kind(&joints[&coupler.driven].joint);
    let ok = match coupler.kind {
        CouplerKind::RotToTrans => driver == DofKind::Rot && driven == DofKind::Trans,
        CouplerKind::RotToRot => driver == DofKind::Rot && driven == DofKind::Rot,
        CouplerKind::TransToTrans => driver == DofKind::Trans && driven == DofKind::Trans,
    };
    if ok {
        Ok(())
    } else {
        Err(SimError::new(format!(
            "coupler '{}' kind does not match the driver/driven joint types",
            coupler.id
        )))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum DofKind {
    Rot,
    Trans,
}

fn joint_dof_kind(joint: &JointInput) -> DofKind {
    match joint {
        JointInput::Slider { .. } => DofKind::Trans,
        _ => DofKind::Rot,
    }
}

fn collect_coords(joints: &BTreeMap<String, AssemblyJoint>) -> SimResult<Vec<Coord>> {
    let mut coords = Vec::new();
    for (id, joint) in joints {
        match &joint.joint {
            JointInput::Revolute {
                angle_deg,
                min_deg,
                max_deg,
                ..
            }
            | JointInput::Screw {
                angle_deg,
                min_deg,
                max_deg,
                ..
            } => {
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "angle_deg",
                    value: units::require_finite("angle_deg", *angle_deg)?,
                    min: *min_deg,
                    max: *max_deg,
                    driven: false,
                });
            }
            JointInput::Gear {
                ratio,
                min_deg,
                max_deg,
                ..
            } => {
                units::require_finite("gear ratio", *ratio)?;
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "angle_deg",
                    value: 0.0,
                    min: *min_deg,
                    max: *max_deg,
                    driven: true,
                });
            }
            JointInput::Slider {
                displacement_mm,
                min_mm,
                max_mm,
                ..
            } => {
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "displacement_mm",
                    value: units::require_finite("displacement_mm", *displacement_mm)?,
                    min: *min_mm,
                    max: *max_mm,
                    driven: false,
                });
            }
            JointInput::Cylindrical {
                angle_deg,
                displacement_mm,
                min_deg,
                max_deg,
                min_mm,
                max_mm,
                ..
            } => {
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "angle_deg",
                    value: *angle_deg,
                    min: *min_deg,
                    max: *max_deg,
                    driven: false,
                });
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "displacement_mm",
                    value: *displacement_mm,
                    min: *min_mm,
                    max: *max_mm,
                    driven: false,
                });
            }
            JointInput::Planar {
                u_mm,
                v_mm,
                angle_deg,
                min_u_mm,
                max_u_mm,
                min_v_mm,
                max_v_mm,
                min_deg,
                max_deg,
                ..
            } => {
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "u_mm",
                    value: *u_mm,
                    min: *min_u_mm,
                    max: *max_u_mm,
                    driven: false,
                });
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "v_mm",
                    value: *v_mm,
                    min: *min_v_mm,
                    max: *max_v_mm,
                    driven: false,
                });
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "angle_deg",
                    value: *angle_deg,
                    min: *min_deg,
                    max: *max_deg,
                    driven: false,
                });
            }
            JointInput::Ball {
                rx_deg,
                ry_deg,
                rz_deg,
                min_rx_deg,
                max_rx_deg,
                min_ry_deg,
                max_ry_deg,
                min_rz_deg,
                max_rz_deg,
                ..
            } => {
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "rx_deg",
                    value: *rx_deg,
                    min: *min_rx_deg,
                    max: *max_rx_deg,
                    driven: false,
                });
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "ry_deg",
                    value: *ry_deg,
                    min: *min_ry_deg,
                    max: *max_ry_deg,
                    driven: false,
                });
                coords.push(Coord {
                    joint_id: id.clone(),
                    key: "rz_deg",
                    value: *rz_deg,
                    min: *min_rz_deg,
                    max: *max_rz_deg,
                    driven: false,
                });
            }
        }
    }
    Ok(coords)
}

fn primary_value(coords: &[Coord], joint_id: &str) -> SimResult<f64> {
    coords
        .iter()
        .find(|c| c.joint_id == joint_id)
        .map(|c| c.value)
        .ok_or_else(|| SimError::new(format!("joint '{joint_id}' has no coordinate")))
}

fn set_primary(coords: &mut [Coord], joint_id: &str, value: f64) {
    if let Some(coord) = coords.iter_mut().find(|c| c.joint_id == joint_id) {
        coord.value = value.clamp(coord.min, coord.max);
    }
}

fn apply_couplers(
    coords: &mut [Coord],
    couplers: &[CouplerInput],
    joints: &BTreeMap<String, AssemblyJoint>,
) -> SimResult<()> {
    let mut pending: Vec<&CouplerInput> = couplers.iter().collect();
    pending.sort_by(|a, b| a.id.cmp(&b.id));
    for coupler in pending {
        let driver = primary_value(coords, &coupler.driver)?;
        let driven = coupler.ratio * driver;
        let _ = joints;
        set_primary(coords, &coupler.driven, driven);
    }
    Ok(())
}

fn coord_map(coords: &[Coord]) -> BTreeMap<(String, &'static str), f64> {
    coords
        .iter()
        .map(|c| ((c.joint_id.clone(), c.key), c.value))
        .collect()
}

fn patched_joint(joint: &JointInput, id: &str, values: &BTreeMap<(String, &'static str), f64>) -> JointInput {
    let get = |key: &'static str, fallback: f64| {
        values
            .get(&(id.to_string(), key))
            .copied()
            .unwrap_or(fallback)
    };
    match joint.clone() {
        JointInput::Revolute {
            origin_mm,
            axis,
            angle_deg,
            min_deg,
            max_deg,
        } => JointInput::Revolute {
            origin_mm,
            axis,
            angle_deg: get("angle_deg", angle_deg),
            min_deg,
            max_deg,
        },
        JointInput::Slider {
            origin_mm,
            axis,
            displacement_mm,
            min_mm,
            max_mm,
        } => JointInput::Slider {
            origin_mm,
            axis,
            displacement_mm: get("displacement_mm", displacement_mm),
            min_mm,
            max_mm,
        },
        JointInput::Cylindrical {
            origin_mm,
            axis,
            angle_deg,
            displacement_mm,
            min_deg,
            max_deg,
            min_mm,
            max_mm,
        } => JointInput::Cylindrical {
            origin_mm,
            axis,
            angle_deg: get("angle_deg", angle_deg),
            displacement_mm: get("displacement_mm", displacement_mm),
            min_deg,
            max_deg,
            min_mm,
            max_mm,
        },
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
        } => JointInput::Planar {
            origin_mm,
            normal,
            x_axis,
            u_mm: get("u_mm", u_mm),
            v_mm: get("v_mm", v_mm),
            angle_deg: get("angle_deg", angle_deg),
            min_u_mm,
            max_u_mm,
            min_v_mm,
            max_v_mm,
            min_deg,
            max_deg,
        },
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
        } => JointInput::Ball {
            origin_mm,
            rx_deg: get("rx_deg", rx_deg),
            ry_deg: get("ry_deg", ry_deg),
            rz_deg: get("rz_deg", rz_deg),
            min_rx_deg,
            max_rx_deg,
            min_ry_deg,
            max_ry_deg,
            min_rz_deg,
            max_rz_deg,
            max_tilt_deg,
        },
        JointInput::Screw {
            origin_mm,
            axis,
            angle_deg,
            lead_mm,
            min_deg,
            max_deg,
            min_mm,
            max_mm,
        } => JointInput::Screw {
            origin_mm,
            axis,
            angle_deg: get("angle_deg", angle_deg),
            lead_mm,
            min_deg,
            max_deg,
            min_mm,
            max_mm,
        },
        JointInput::Gear {
            origin_mm,
            axis,
            driver,
            ratio,
            min_deg,
            max_deg,
        } => JointInput::Gear {
            origin_mm,
            axis,
            driver,
            ratio,
            min_deg,
            max_deg,
        },
    }
}

fn evaluate_frames(
    bodies: &BTreeMap<String, BodyInput>,
    joints: &BTreeMap<String, AssemblyJoint>,
    coords: &[Coord],
) -> SimResult<BTreeMap<String, Iso>> {
    let values = coord_map(coords);
    let mut frames: BTreeMap<String, Iso> = BTreeMap::new();
    for body in bodies.values() {
        if body.fixed {
            frames.insert(
                body.id.clone(),
                Iso {
                    rotation: kinematics::canon_quat(body.rotation),
                    origin_mm: [
                        nzero(body.origin_mm[0]),
                        nzero(body.origin_mm[1]),
                        nzero(body.origin_mm[2]),
                    ],
                },
            );
        }
    }

    // Child frames come from parent × joint. Iterate in sorted body order until closed.
    let mut pending: Vec<&AssemblyJoint> = joints.values().collect();
    pending.sort_by(|a, b| a.id.cmp(&b.id));
    let mut guard = 0;
    while frames.len() < bodies.len() && guard < bodies.len() + joints.len() + 2 {
        let mut progressed = false;
        for joint in &pending {
            if frames.contains_key(&joint.child) {
                continue;
            }
            let Some(parent) = frames.get(&joint.parent).copied() else {
                continue;
            };
            let patched = patched_joint(&joint.joint, &joint.id, &values);
            let local = eval_joint_iso(&patched)?;
            frames.insert(joint.child.clone(), parent.mul(local));
            progressed = true;
        }
        if !progressed {
            break;
        }
        guard += 1;
    }
    if frames.len() != bodies.len() {
        // Unconnected free bodies keep their input pose.
        for body in bodies.values() {
            frames.entry(body.id.clone()).or_insert(Iso {
                rotation: kinematics::canon_quat(body.rotation),
                origin_mm: body.origin_mm,
            });
        }
    }
    Ok(frames)
}

fn eval_joint_iso(joint: &JointInput) -> SimResult<Iso> {
    // Reuse the chain evaluator by building a two-link chain.
    let links = vec![
        kinematics::LinkInput {
            id: "p".into(),
            parent: None,
            joint: None,
        },
        kinematics::LinkInput {
            id: "c".into(),
            parent: Some("p".into()),
            joint: Some(joint.clone()),
        },
    ];
    let solved = kinematics::solve_chain(&links)?;
    Ok(solved.links["c"].frame)
}

fn joint_states_from_coords(
    joints: &BTreeMap<String, AssemblyJoint>,
    coords: &[Coord],
) -> SimResult<(BTreeMap<String, kinematics::JointState>, bool)> {
    let values = coord_map(coords);
    let mut states = BTreeMap::new();
    let mut limit_reached = false;
    for (id, joint) in joints {
        let patched = patched_joint(&joint.joint, id, &values);
        let links = vec![
            kinematics::LinkInput {
                id: "p".into(),
                parent: None,
                joint: None,
            },
            kinematics::LinkInput {
                id: "c".into(),
                parent: Some("p".into()),
                joint: Some(patched),
            },
        ];
        // Gear joints need a driver angle; skip the two-link path and report applied coords.
        if matches!(joint.joint, JointInput::Gear { .. }) {
            let angle = primary_value(coords, id)?;
            let mut applied = BTreeMap::new();
            applied.insert("angle_deg".into(), nzero(angle));
            states.insert(
                id.clone(),
                kinematics::JointState {
                    status: "ok",
                    commanded: applied.clone(),
                    applied,
                },
            );
            continue;
        }
        let solved = kinematics::solve_chain(&links)?;
        let state = solved.links["c"].joint.clone();
        if state.status == "limit_reached" {
            limit_reached = true;
        }
        states.insert(id.clone(), state);
    }
    for coord in coords {
        if coord.value <= coord.min + 0.0 && coord.value < coord.min + 1e-15 {
            // clamp already applied
        }
        if (coord.value - coord.min).abs() < 1e-15 || (coord.value - coord.max).abs() < 1e-15 {
            // Limits that sit on a stop after a command outside the range are reported
            // by the joint evaluator above.
        }
    }
    Ok((states, limit_reached))
}

fn coupler_states(couplers: &[CouplerInput], coords: &[Coord]) -> SimResult<Vec<CouplerState>> {
    let mut ordered = couplers.to_vec();
    ordered.sort_by(|a, b| a.id.cmp(&b.id));
    let mut out = Vec::new();
    for coupler in ordered {
        out.push(CouplerState {
            id: coupler.id,
            kind: coupler.kind,
            ratio: nzero(coupler.ratio),
            driver_value: nzero(primary_value(coords, &coupler.driver)?),
            driven_value: nzero(primary_value(coords, &coupler.driven)?),
        });
    }
    Ok(out)
}

fn world_point(frames: &BTreeMap<String, Iso>, body: &str, local: [f64; 3]) -> SimResult<[f64; 3]> {
    frames
        .get(body)
        .map(|frame| frame.transform_point(local))
        .ok_or_else(|| SimError::new(format!("body '{body}' has no frame")))
}

fn world_axis(frames: &BTreeMap<String, Iso>, body: &str, local: [f64; 3]) -> SimResult<[f64; 3]> {
    let axis = kinematics::unit(local, "mate axis")?;
    frames
        .get(body)
        .map(|frame| frame.transform_vector(axis))
        .ok_or_else(|| SimError::new(format!("body '{body}' has no frame")))
}

fn measure_mate(mate: &MateInput, frames: &BTreeMap<String, Iso>) -> SimResult<f64> {
    match mate.kind {
        MateKind::Distance => {
            let a = world_point(frames, &mate.body_a, mate.point_a_mm)?;
            let b = world_point(frames, &mate.body_b, mate.point_b_mm)?;
            Ok(kinematics::norm3(kinematics::sub3(a, b)))
        }
        MateKind::Angle => {
            let a = world_axis(frames, &mate.body_a, mate.axis_a.unwrap())?;
            let b = world_axis(frames, &mate.body_b, mate.axis_b.unwrap())?;
            let c = kinematics::dot3(a, b).clamp(-1.0, 1.0);
            Ok(units::rad_to_deg(c.acos()))
        }
    }
}

fn mate_target(mate: &MateInput, measured: f64) -> (Option<f64>, f64, String) {
    if let Some(value) = mate.value {
        let residual = measured - value;
        let status = if residual.abs()
            <= if mate.kind == MateKind::Angle {
                MATE_TOL_DEG
            } else {
                MATE_TOL_MM
            } {
            "ok"
        } else {
            "unsatisfied"
        };
        return (Some(value), residual, status.into());
    }
    let mut target = measured;
    let mut status = "ok".to_string();
    if let Some(min) = mate.min {
        if measured < min {
            target = min;
            status = "limit_reached".into();
        }
    }
    if let Some(max) = mate.max {
        if measured > max {
            target = max;
            status = "limit_reached".into();
        }
    }
    let residual = measured - target;
    if status == "limit_reached" {
        // After the solve, a remaining violation is reported as limit_violated
        // when the residual is still outside tolerance.
        if residual.abs()
            > if mate.kind == MateKind::Angle {
                1.0e-6
            } else {
                1.0e-6
            }
        {
            status = "limit_violated".into();
        }
    }
    (None, residual, status)
}

fn mate_residuals(mates: &[MateInput], frames: &BTreeMap<String, Iso>) -> SimResult<Vec<f64>> {
    let mut ordered = mates.to_vec();
    ordered.sort_by(|a, b| a.id.cmp(&b.id));
    let mut residual = Vec::new();
    for mate in &ordered {
        let measured = measure_mate(mate, frames)?;
        let (_, r, _) = mate_target(mate, measured);
        residual.push(r);
    }
    Ok(residual)
}

fn evaluate_mates(mates: &[MateInput], frames: &BTreeMap<String, Iso>) -> SimResult<Vec<MateState>> {
    let mut ordered = mates.to_vec();
    ordered.sort_by(|a, b| a.id.cmp(&b.id));
    let mut out = Vec::new();
    for mate in ordered {
        let measured = measure_mate(&mate, frames)?;
        let (target, residual, status) = mate_target(&mate, measured);
        out.push(MateState {
            id: mate.id,
            kind: mate.kind,
            measured: nzero(measured),
            target,
            min: mate.min,
            max: mate.max,
            residual: nzero(residual),
            status,
        });
    }
    Ok(out)
}

fn residual_norm(residual: &[f64]) -> f64 {
    residual.iter().map(|r| r * r).sum::<f64>().sqrt()
}

fn nudge_singular_start(
    mates: &[MateInput],
    bodies: &BTreeMap<String, BodyInput>,
    joints: &BTreeMap<String, AssemblyJoint>,
    coords: &mut [Coord],
    cancel: &CancelToken,
) -> SimResult<()> {
    let jac = numerical_jacobian(mates, bodies, joints, coords, cancel)?;
    if jac.is_empty() {
        return Ok(());
    }
    let cols = jac[0].len();
    let mut free_i = 0usize;
    for coord in coords.iter_mut() {
        if coord.driven {
            continue;
        }
        let mut col_norm = 0.0;
        for row in &jac {
            col_norm += row[free_i] * row[free_i];
        }
        if col_norm < 1e-16 {
            let step = 1.0e-3;
            if coord.value + step <= coord.max {
                coord.value += step;
            } else if coord.value - step >= coord.min {
                coord.value -= step;
            }
        }
        free_i += 1;
        let _ = cols;
    }
    Ok(())
}

fn numerical_jacobian(
    mates: &[MateInput],
    bodies: &BTreeMap<String, BodyInput>,
    joints: &BTreeMap<String, AssemblyJoint>,
    coords: &[Coord],
    cancel: &CancelToken,
) -> SimResult<Vec<Vec<f64>>> {
    let frames = evaluate_frames(bodies, joints, coords)?;
    let base = mate_residuals(mates, &frames)?;
    let free: Vec<usize> = coords
        .iter()
        .enumerate()
        .filter_map(|(i, c)| if c.driven { None } else { Some(i) })
        .collect();
    let mut jac = vec![vec![0.0; free.len()]; base.len()];
    let eps = 1.0e-6;
    for (col, idx) in free.iter().enumerate() {
        cancel.check()?;
        let mut stepped = coords.to_vec();
        stepped[*idx].value += eps;
        let frames = evaluate_frames(bodies, joints, &stepped)?;
        let next = mate_residuals(mates, &frames)?;
        for row in 0..base.len() {
            jac[row][col] = (next[row] - base[row]) / eps;
        }
    }
    Ok(jac)
}

fn solve_normal(jac: &[Vec<f64>], residual: &[f64]) -> SimResult<Vec<f64>> {
    let rows = jac.len();
    if rows == 0 {
        return Ok(Vec::new());
    }
    let cols = jac[0].len();
    if cols == 0 {
        return Ok(Vec::new());
    }
    // Solve (J^T J + λI) dx = -J^T r with a tiny Levenberg term, deterministic order.
    let mut a = vec![vec![0.0; cols]; cols];
    let mut b = vec![0.0; cols];
    for i in 0..cols {
        for j in 0..cols {
            let mut sum = 0.0;
            for r in 0..rows {
                sum += jac[r][i] * jac[r][j];
            }
            a[i][j] = sum;
        }
        a[i][i] += 1.0e-12;
        let mut sum = 0.0;
        for r in 0..rows {
            sum += jac[r][i] * residual[r];
        }
        b[i] = -sum;
    }
    gauss_solve(&mut a, &mut b)
}

fn gauss_solve(a: &mut [Vec<f64>], b: &mut [f64]) -> SimResult<Vec<f64>> {
    let n = b.len();
    for k in 0..n {
        let mut pivot = k;
        for i in (k + 1)..n {
            if a[i][k].abs() > a[pivot][k].abs() {
                pivot = i;
            }
        }
        if a[pivot][k].abs() < 1e-18 {
            continue;
        }
        a.swap(k, pivot);
        b.swap(k, pivot);
        let diag = a[k][k];
        for j in k..n {
            a[k][j] /= diag;
        }
        b[k] /= diag;
        for i in 0..n {
            if i == k {
                continue;
            }
            let factor = a[i][k];
            for j in k..n {
                a[i][j] -= factor * a[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
    Ok(b.to_vec())
}

/// Analytical coupler maps used by tests and callers that only need the ratio.
pub fn apply_coupler_value(kind: CouplerKind, ratio: f64, driver: f64) -> SimResult<f64> {
    let ratio = units::require_finite("ratio", ratio)?;
    let driver = units::require_finite("driver", driver)?;
    let _ = kind;
    Ok(nzero(ratio * driver))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinematics::JointInput;

    fn body(id: &str, fixed: bool, origin: [f64; 3]) -> BodyInput {
        BodyInput {
            id: id.into(),
            fixed,
            origin_mm: origin,
            rotation: [1.0, 0.0, 0.0, 0.0],
        }
    }

    fn revolute(id: &str, parent: &str, child: &str, angle: f64) -> AssemblyJoint {
        AssemblyJoint {
            id: id.into(),
            parent: parent.into(),
            child: child.into(),
            joint: JointInput::Revolute {
                origin_mm: [0.0, 0.0, 0.0],
                axis: [0.0, 0.0, 1.0],
                angle_deg: angle,
                min_deg: -3600.0,
                max_deg: 3600.0,
            },
        }
    }

    fn slider(id: &str, parent: &str, child: &str, disp: f64) -> AssemblyJoint {
        AssemblyJoint {
            id: id.into(),
            parent: parent.into(),
            child: child.into(),
            joint: JointInput::Slider {
                origin_mm: [0.0, 0.0, 0.0],
                axis: [1.0, 0.0, 0.0],
                displacement_mm: disp,
                min_mm: -1000.0,
                max_mm: 1000.0,
            },
        }
    }

    #[test]
    fn lead_screw_coupler_maps_rotation_to_travel() {
        let bodies = vec![
            body("ground", true, [0.0, 0.0, 0.0]),
            body("nut", false, [0.0, 0.0, 0.0]),
            body("screw", false, [0.0, 0.0, 0.0]),
        ];
        let joints = vec![
            revolute("spin", "ground", "screw", 360.0),
            slider("travel", "ground", "nut", 0.0),
        ];
        let couplers = vec![CouplerInput {
            id: "lead".into(),
            driver: "spin".into(),
            driven: "travel".into(),
            ratio: 5.0 / 360.0,
            kind: CouplerKind::RotToTrans,
        }];
        let solved = solve_assembly(&bodies, &joints, &couplers, &[]).unwrap();
        assert!((solved.couplers[0].driven_value - 5.0).abs() < 1e-12);
        assert!((solved.bodies["nut"].frame.origin_mm[0] - 5.0).abs() < 1e-12);
        let again = solve_assembly(&bodies, &joints, &couplers, &[]).unwrap();
        assert_eq!(
            serde_json::to_string(&solved).unwrap(),
            serde_json::to_string(&again).unwrap()
        );
    }

    #[test]
    fn gear_coupler_and_rack_coupler_are_exact() {
        let bodies = vec![
            body("ground", true, [0.0, 0.0, 0.0]),
            body("a", false, [0.0, 0.0, 0.0]),
            body("b", false, [0.0, 0.0, 0.0]),
        ];
        let joints = vec![
            revolute("drive", "ground", "a", 20.0),
            revolute("driven", "ground", "b", 0.0),
        ];
        let couplers = vec![CouplerInput {
            id: "mesh".into(),
            driver: "drive".into(),
            driven: "driven".into(),
            ratio: -2.0,
            kind: CouplerKind::RotToRot,
        }];
        let solved = solve_assembly(&bodies, &joints, &couplers, &[]).unwrap();
        assert!((solved.couplers[0].driven_value + 40.0).abs() < 1e-12);

        let bodies = vec![
            body("ground", true, [0.0, 0.0, 0.0]),
            body("rack", false, [0.0, 0.0, 0.0]),
            body("carriage", false, [0.0, 0.0, 0.0]),
        ];
        let joints = vec![
            slider("rack_slide", "ground", "rack", 12.0),
            AssemblyJoint {
                id: "carriage_slide".into(),
                parent: "ground".into(),
                child: "carriage".into(),
                joint: JointInput::Slider {
                    origin_mm: [0.0, 0.0, 0.0],
                    axis: [0.0, 1.0, 0.0],
                    displacement_mm: 0.0,
                    min_mm: -1000.0,
                    max_mm: 1000.0,
                },
            },
        ];
        let couplers = vec![CouplerInput {
            id: "link".into(),
            driver: "rack_slide".into(),
            driven: "carriage_slide".into(),
            ratio: 0.5,
            kind: CouplerKind::TransToTrans,
        }];
        let solved = solve_assembly(&bodies, &joints, &couplers, &[]).unwrap();
        assert!((solved.couplers[0].driven_value - 6.0).abs() < 1e-12);
        assert!((solved.bodies["carriage"].frame.origin_mm[1] - 6.0).abs() < 1e-12);
    }

    #[test]
    fn distance_mate_solves_slider_and_reports_limits() {
        let bodies = vec![
            body("ground", true, [0.0, 0.0, 0.0]),
            body("block", false, [0.0, 0.0, 0.0]),
        ];
        let joints = vec![slider("slide", "ground", "block", 0.0)];
        let mates = vec![MateInput {
            id: "gap".into(),
            kind: MateKind::Distance,
            body_a: "ground".into(),
            body_b: "block".into(),
            point_a_mm: [0.0, 0.0, 0.0],
            point_b_mm: [0.0, 0.0, 0.0],
            axis_a: None,
            axis_b: None,
            value: Some(25.0),
            min: None,
            max: None,
        }];
        let solved = solve_assembly(&bodies, &joints, &[], &mates).unwrap();
        assert!((solved.bodies["block"].frame.origin_mm[0] - 25.0).abs() < 1e-6);
        assert!(solved.residual < 1e-6);
        assert_eq!(solved.mates[0].status, "ok");

        let mates = vec![MateInput {
            id: "gap".into(),
            kind: MateKind::Distance,
            body_a: "ground".into(),
            body_b: "block".into(),
            point_a_mm: [0.0, 0.0, 0.0],
            point_b_mm: [0.0, 0.0, 0.0],
            axis_a: None,
            axis_b: None,
            value: None,
            min: Some(10.0),
            max: Some(20.0),
        }];
        let joints = vec![slider("slide", "ground", "block", 40.0)];
        let solved = solve_assembly(&bodies, &joints, &[], &mates).unwrap();
        assert!(solved.limit_reached);
        assert!((solved.mates[0].measured - 20.0).abs() < 1e-5);
    }

    #[test]
    fn angle_mate_aligns_revolute() {
        let bodies = vec![
            body("ground", true, [0.0, 0.0, 0.0]),
            body("arm", false, [0.0, 0.0, 0.0]),
        ];
        let joints = vec![revolute("hinge", "ground", "arm", 0.0)];
        let mates = vec![MateInput {
            id: "square".into(),
            kind: MateKind::Angle,
            body_a: "ground".into(),
            body_b: "arm".into(),
            point_a_mm: [0.0, 0.0, 0.0],
            point_b_mm: [0.0, 0.0, 0.0],
            axis_a: Some([1.0, 0.0, 0.0]),
            axis_b: Some([1.0, 0.0, 0.0]),
            value: Some(90.0),
            min: Some(0.0),
            max: Some(180.0),
        }];
        let solved = solve_assembly(&bodies, &joints, &[], &mates).unwrap();
        assert!((solved.mates[0].measured - 90.0).abs() < 1e-4);
    }

    #[test]
    fn under_and_over_constrained_status() {
        let bodies = vec![
            body("ground", true, [0.0, 0.0, 0.0]),
            body("block", false, [0.0, 0.0, 0.0]),
        ];
        let joints = vec![slider("slide", "ground", "block", 3.0)];
        let under = solve_assembly(&bodies, &joints, &[], &[]).unwrap();
        assert_eq!(under.status, "under_constrained");
        assert_eq!(under.remaining_dof, 1);

        let mates = vec![
            MateInput {
                id: "d1".into(),
                kind: MateKind::Distance,
                body_a: "ground".into(),
                body_b: "block".into(),
                point_a_mm: [0.0, 0.0, 0.0],
                point_b_mm: [0.0, 0.0, 0.0],
                axis_a: None,
                axis_b: None,
                value: Some(10.0),
                min: None,
                max: None,
            },
            MateInput {
                id: "d2".into(),
                kind: MateKind::Distance,
                body_a: "ground".into(),
                body_b: "block".into(),
                point_a_mm: [0.0, 0.0, 0.0],
                point_b_mm: [0.0, 0.0, 0.0],
                axis_a: None,
                axis_b: None,
                value: Some(30.0),
                min: None,
                max: None,
            },
        ];
        let over = solve_assembly(&bodies, &joints, &[], &mates).unwrap();
        assert_eq!(over.status, "over_constrained");
        assert!(over.residual > 1e-3);
    }

    #[test]
    fn assembly_rejects_invalid_input_and_cancels() {
        let err = solve_assembly(&[], &[], &[], &[]).unwrap_err();
        assert!(err.message.contains("at least one body"));
        let bodies = vec![body("ground", false, [0.0, 0.0, 0.0])];
        let err = solve_assembly(&bodies, &[], &[], &[]).unwrap_err();
        assert!(err.message.contains("fixed body"));

        let bodies = vec![
            body("ground", true, [0.0, 0.0, 0.0]),
            body("block", false, [0.0, 0.0, 0.0]),
        ];
        let joints = vec![slider("slide", "ground", "block", 0.0)];
        let mates = vec![MateInput {
            id: "gap".into(),
            kind: MateKind::Distance,
            body_a: "ground".into(),
            body_b: "block".into(),
            point_a_mm: [0.0, 0.0, 0.0],
            point_b_mm: [0.0, 0.0, 0.0],
            axis_a: None,
            axis_b: None,
            value: Some(25.0),
            min: None,
            max: None,
        }];
        let token = CancelToken::cancel_after_checks(2);
        let err = solve_assembly_cancellable(&bodies, &joints, &[], &mates, &token).unwrap_err();
        assert!(err.canceled, "{}", err.message);
    }
}
