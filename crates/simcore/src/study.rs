// SPDX-License-Identifier: MIT OR Apache-2.0

//! Versioned study documents. Every path returns a JSON envelope.
//!
//! `status` is `ok`, `limit_reached`, `clash`, `clash+limit_reached`,
//! `under_constrained`, or `error`. A joint limit is never reported as a
//! clash. Pair clearance is never reported as a limit.

use serde::Deserialize;
use serde_json::{json, Value};

use crate::assembly::{self, AssemblyJoint, BodyInput, CouplerInput, MateInput};
use crate::cancel::CancelToken;
use crate::collision::{self, BatchBody, CoupledKind, TriangleMesh};
use crate::error::{SimError, SimResult};
use crate::fea::{
    self, altintas_milling, apply_fixtures, apply_loads, bending_stress_mpa, cantilever_deflection,
    circular_section, compare_lame, failure_summary, identity_rot, kienzle_turning, lame_stress,
    parse_rot, require_phi, rigid_mode_report, stiffness_isotropic, stress_at_point,
    transverse_iso, world_stiffness, ElementOrder, FixtureSpec, LoadSpec, SolverKind, StrengthSet,
    TransverseIso, DEFAULT_INFILL_EXPONENT,
};
use crate::jsonutil::{self, to_canonical};
use crate::kinematics::{self, LinkInput};
use crate::material::{self, BuildDirection, Material};
use crate::units::{self, SCHEMA_VERSION};

/// Run a study document and return canonical JSON, including failures.
pub fn run_json(text: &str) -> String {
    run_json_cancellable(text, CancelToken::never())
}

/// Run a study and abort with a JSON error envelope when `cancel` is set.
pub fn run_json_cancellable(text: &str, cancel: &CancelToken) -> String {
    let value = match serde_json::from_str::<Value>(text) {
        Ok(value) => value,
        Err(err) => return finish(&error_envelope("", &format!("study json: {err}"))),
    };
    finish(&run_value_cancellable(&value, cancel))
}

pub fn run_value(value: &Value) -> Value {
    run_value_cancellable(value, CancelToken::never())
}

pub fn run_value_cancellable(value: &Value, cancel: &CancelToken) -> Value {
    let study_type = value
        .get("study_type")
        .and_then(Value::as_str)
        .unwrap_or("")
        .to_string();
    if let Err(err) = cancel.check() {
        return error_envelope(&study_type, &err.message);
    }
    let ran = match study_type.as_str() {
        "kinematic_clash" => run_kinematic(value, cancel),
        "static_structural" => run_structural(value, cancel),
        "cnc_cutting" => run_cnc(value, cancel),
        "mesh_clearance" => run_mesh_clearance(value, cancel),
        "assembly" => run_assembly(value, cancel),
        "" => Err(SimError::new("study_type is required")),
        other => Err(SimError::new(format!(
            "unknown study_type '{other}', expected kinematic_clash, static_structural, cnc_cutting, mesh_clearance, or assembly"
        ))),
    };
    match ran {
        Ok(body) => body,
        Err(err) => error_envelope(&study_type, &err.message),
    }
}

pub fn study_was_canceled(value: &Value) -> bool {
    value
        .get("messages")
        .and_then(Value::as_array)
        .is_some_and(|messages| messages.iter().any(|m| m.as_str() == Some("canceled")))
}

fn finish(value: &Value) -> String {
    match to_canonical(value) {
        Ok(text) => text,
        Err(err) => {
            let fallback = error_envelope("", &err.message);
            serde_json::to_string(&fallback).unwrap_or_else(|_| {
                "{\"schema_version\":\"1.0.0\",\"status\":\"error\",\"messages\":[\"json serialize failed\"],\"result\":null}".into()
            })
        }
    }
}

fn error_envelope(study_type: &str, message: &str) -> Value {
    json!({
        "clash": false,
        "limit_reached": false,
        "messages": [message],
        "result": Value::Null,
        "schema_version": SCHEMA_VERSION,
        "status": "error",
        "study_type": study_type,
    })
}

fn envelope(
    study_type: &str,
    limit_reached: bool,
    clash: bool,
    messages: Vec<String>,
    result: Value,
) -> Value {
    json!({
        "clash": clash,
        "limit_reached": limit_reached,
        "messages": messages,
        "result": result,
        "schema_version": SCHEMA_VERSION,
        "status": status_name(limit_reached, clash),
        "study_type": study_type,
    })
}

fn status_name(limit_reached: bool, clash: bool) -> &'static str {
    match (limit_reached, clash) {
        (false, false) => "ok",
        (true, false) => "limit_reached",
        (false, true) => "clash",
        (true, true) => "clash+limit_reached",
    }
}

fn under_constrained_envelope(messages: Vec<String>, report: fea::RigidModeReport) -> Value {
    json!({
        "clash": false,
        "limit_reached": false,
        "messages": messages,
        "result": {
            "diagnostic": report,
            "kind": "under_constrained",
        },
        "schema_version": SCHEMA_VERSION,
        "status": "under_constrained",
        "study_type": "static_structural",
    })
}

fn strength_from_material(mat: &Material, yield_mpa: f64) -> StrengthSet {
    if let Some(aniso) = &mat.print_anisotropy {
        let xy = aniso
            .sigma_t_xy_mpa
            .unwrap_or(aniso.xy_tensile_strength_mpa);
        let z = aniso.sigma_t_z_mpa.unwrap_or(aniso.z_tensile_strength_mpa);
        StrengthSet::transversely_isotropic(xy, z, yield_mpa)
    } else {
        StrengthSet::isotropic(yield_mpa)
    }
}

fn check_version(version: &str) -> SimResult<()> {
    if version == SCHEMA_VERSION {
        Ok(())
    } else {
        Err(SimError::new(format!(
            "schema_version {version} != {SCHEMA_VERSION}"
        )))
    }
}

fn load_study_materials(cards: &[Value]) -> SimResult<Vec<Material>> {
    cards
        .iter()
        .enumerate()
        .map(|(i, card)| {
            material::load_material_value(card)
                .map_err(|err| SimError::new(format!("materials[{i}]: {}", err.message)))
        })
        .collect()
}

fn resolve_study_material(
    material_id: Option<&str>,
    material: Option<&Value>,
    library: &std::collections::BTreeMap<String, Material>,
) -> SimResult<Material> {
    if let Some(value) = material {
        return material::resolve_material_ref(value, library);
    }
    if let Some(id) = material_id {
        return library
            .get(id)
            .cloned()
            .ok_or_else(|| SimError::new(format!("unknown material '{id}'")));
    }
    Err(SimError::new(
        "material or material_id is required: a built-in id string or an inline material card",
    ))
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct MeshSpec {
    link: String,
    vertices_mm: Vec<[f64; 3]>,
    triangles: Vec<[u32; 3]>,
    #[serde(default)]
    face_tags: Vec<i64>,
}

#[derive(Debug, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum BisectSpec {
    Revolute {
        moving: String,
        fixed: String,
        origin_mm: [f64; 3],
        axis: [f64; 3],
        clear: f64,
        clash: f64,
        precision: f64,
    },
    Slider {
        moving: String,
        fixed: String,
        clear: f64,
        clash: f64,
        precision: f64,
        #[serde(default)]
        axis: Option<[f64; 3]>,
    },
    Coupled {
        moving: String,
        fixed: String,
        coupling: CoupledKind,
        origin_mm: [f64; 3],
        axis: [f64; 3],
        #[serde(default = "zero3")]
        driven_origin_mm: [f64; 3],
        driven_axis: [f64; 3],
        ratio: f64,
        clear: f64,
        clash: f64,
        precision: f64,
    },
}

fn zero3() -> [f64; 3] {
    [0.0, 0.0, 0.0]
}

#[derive(Debug, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum MechanismSpec {
    CrankSlider {
        crank_mm: f64,
        rod_mm: f64,
        angle_deg: f64,
    },
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct KinematicStudy {
    schema_version: String,
    study_type: String,
    #[serde(default)]
    materials: Vec<Value>,
    #[serde(default)]
    chain: Vec<LinkInput>,
    #[serde(default)]
    meshes: Vec<MeshSpec>,
    #[serde(default)]
    pairs: Vec<[String; 2]>,
    #[serde(default)]
    bisect: Option<BisectSpec>,
    #[serde(default)]
    mechanism: Option<MechanismSpec>,
    #[serde(default)]
    clearance_detail: bool,
    #[serde(default)]
    bodies: Vec<BodyInput>,
    #[serde(default)]
    joints: Vec<AssemblyJoint>,
    #[serde(default)]
    couplers: Vec<CouplerInput>,
    #[serde(default)]
    mates: Vec<MateInput>,
}

fn run_kinematic(value: &Value, cancel: &CancelToken) -> SimResult<Value> {
    let study: KinematicStudy = serde_json::from_value(value.clone())
        .map_err(|err| SimError::new(format!("kinematic_clash: {err}")))?;
    check_version(&study.schema_version)?;
    if study.study_type != "kinematic_clash" {
        return Err(SimError::new("study_type does not match kinematic_clash"));
    }
    cancel.check()?;
    let cards = load_study_materials(&study.materials)?;
    material::library_with(cards)?;
    if study.chain.is_empty()
        && study.mechanism.is_none()
        && study.pairs.is_empty()
        && study.bisect.is_none()
        && study.bodies.is_empty()
    {
        return Err(SimError::new(
            "kinematic_clash needs a chain, a mechanism, a pair, a bisection, or an assembly",
        ));
    }

    let mut messages = Vec::new();
    let mut limit_reached = false;
    let chain = if study.chain.is_empty() {
        None
    } else {
        let solved = kinematics::solve_chain_cancellable(&study.chain, cancel)?;
        limit_reached = solved.limit_reached;
        Some(solved)
    };

    let assembly = if study.bodies.is_empty() {
        None
    } else {
        let solved = assembly::solve_assembly_cancellable(
            &study.bodies,
            &study.joints,
            &study.couplers,
            &study.mates,
            cancel,
        )?;
        limit_reached |= solved.limit_reached;
        Some(solved)
    };

    let mut meshes = std::collections::BTreeMap::<String, TriangleMesh>::new();
    for spec in &study.meshes {
        if spec.link.is_empty() || meshes.contains_key(&spec.link) {
            return Err(SimError::new(format!(
                "mesh link '{}' is empty or duplicated",
                spec.link
            )));
        }
        let mesh = TriangleMesh::new(
            spec.vertices_mm.clone(),
            spec.triangles.clone(),
            spec.face_tags.clone(),
        )?;
        let placed = place_mesh(&mesh, &spec.link, chain.as_ref())?;
        meshes.insert(spec.link.clone(), placed);
    }

    let mut clash = false;
    let mut clearances = Vec::new();
    for pair in &study.pairs {
        let left = meshes.get(&pair[0]).ok_or_else(|| {
            SimError::new(format!(
                "clearance pair references unknown mesh '{}'",
                pair[0]
            ))
        })?;
        let right = meshes.get(&pair[1]).ok_or_else(|| {
            SimError::new(format!(
                "clearance pair references unknown mesh '{}'",
                pair[1]
            ))
        })?;
        cancel.check()?;
        if study.clearance_detail {
            let hit = collision::clearance_detail_cancellable(left, right, cancel)?;
            clash |= hit.clash;
            clearances.push(json!({
                "a": pair[0],
                "b": pair[1],
                "clash": hit.clash,
                "clashing_pairs": hit.clashing_pairs,
                "distance_mm": hit.distance_mm,
                "point_a_mm": hit.point_a_mm,
                "point_b_mm": hit.point_b_mm,
                "tag_a": hit.tag_a,
                "tag_b": hit.tag_b,
                "tri_a": hit.tri_a,
                "tri_b": hit.tri_b,
            }));
        } else {
            let hit = collision::clearance_cancellable(left, right, cancel)?;
            clash |= hit.clash;
            clearances.push(json!({
                "a": pair[0],
                "b": pair[1],
                "clash": hit.clash,
                "distance_mm": hit.distance_mm,
                "point_a_mm": hit.point_a_mm,
                "point_b_mm": hit.point_b_mm,
                "tag_a": hit.tag_a,
                "tag_b": hit.tag_b,
            }));
        }
    }

    let bisect = if let Some(spec) = &study.bisect {
        let (moving_name, fixed_name) = match spec {
            BisectSpec::Revolute { moving, fixed, .. }
            | BisectSpec::Slider { moving, fixed, .. }
            | BisectSpec::Coupled { moving, fixed, .. } => (moving, fixed),
        };
        // Bisection uses the stored local meshes. Chain frames are applied
        // only to pair clearance, so a caller can sweep a joint without the
        // posed angle baked into the mesh.
        let moving = local_mesh(&study.meshes, moving_name)?;
        let fixed = local_mesh(&study.meshes, fixed_name)?;
        messages.push(
            "bisection uses stored mesh coordinates and does not set the study clash flag".into(),
        );
        match spec {
            BisectSpec::Coupled {
                coupling,
                origin_mm,
                axis,
                driven_origin_mm,
                driven_axis,
                ratio,
                clear,
                clash: clash_sample,
                precision,
                ..
            } => {
                let hit = collision::bisect_coupled_cancellable(
                    &moving,
                    &fixed,
                    *coupling,
                    *origin_mm,
                    *axis,
                    *driven_origin_mm,
                    *driven_axis,
                    *ratio,
                    *clear,
                    *clash_sample,
                    *precision,
                    cancel,
                )?;
                Some(json!({
                    "clash_at_value": hit.clash,
                    "clearance_at_value_mm": hit.clearance_at_value_mm,
                    "driven_value": hit.driven_value,
                    "iterations": hit.iterations,
                    "kind": hit.kind,
                    "precision": hit.precision,
                    "ratio": hit.ratio,
                    "value": hit.driver_value,
                }))
            }
            BisectSpec::Revolute {
                origin_mm,
                axis,
                clear,
                clash: clash_sample,
                precision,
                ..
            } => {
                let hit = collision::bisect_revolute_cancellable(
                    &moving,
                    &fixed,
                    *origin_mm,
                    *axis,
                    *clear,
                    *clash_sample,
                    *precision,
                    cancel,
                )?;
                Some(json!({
                    "clash_at_value": hit.clash,
                    "clearance_at_value_mm": hit.clearance_at_value_mm,
                    "iterations": hit.iterations,
                    "precision": hit.precision,
                    "value": hit.value,
                }))
            }
            BisectSpec::Slider {
                clear,
                clash: clash_sample,
                precision,
                axis,
                ..
            } => {
                let hit = if let Some(axis) = axis {
                    collision::bisect_slider_along_cancellable(
                        &moving,
                        &fixed,
                        *axis,
                        *clear,
                        *clash_sample,
                        *precision,
                        cancel,
                    )?
                } else {
                    collision::bisect_slider_cancellable(
                        &moving,
                        &fixed,
                        *clear,
                        *clash_sample,
                        *precision,
                        cancel,
                    )?
                };
                Some(json!({
                    "clash_at_value": hit.clash,
                    "clearance_at_value_mm": hit.clearance_at_value_mm,
                    "iterations": hit.iterations,
                    "precision": hit.precision,
                    "value": hit.value,
                }))
            }
        }
    } else {
        None
    };

    let mechanism = if let Some(MechanismSpec::CrankSlider {
        crank_mm,
        rod_mm,
        angle_deg,
    }) = study.mechanism
    {
        let solved = kinematics::solve_crank_slider(crank_mm, rod_mm, angle_deg)?;
        limit_reached |= solved.chain.limit_reached;
        let closed = kinematics::crank_slider_x(crank_mm, rod_mm, units::deg_to_rad(angle_deg))?;
        Some(json!({
            "angle_deg": solved.angle_deg,
            "closed_form_x_mm": closed,
            "crank_pin_mm": solved.crank_pin_mm,
            "limit_reached": solved.chain.limit_reached,
            "rod_angle_deg": solved.rod_angle_deg,
            "slider_x_mm": solved.slider_x_mm,
        }))
    } else {
        None
    };

    let chain_json = match &chain {
        Some(solved) => serde_json::to_value(solved)
            .map_err(|err| SimError::new(format!("chain json: {err}")))?,
        None => Value::Null,
    };
    let mut result = json!({
        "bisect": bisect,
        "chain": chain_json,
        "clearances": clearances,
        "mechanism": mechanism,
    });
    if let Some(solved) = &assembly {
        result["assembly"] = serde_json::to_value(solved)
            .map_err(|err| SimError::new(format!("assembly json: {err}")))?;
    }
    Ok(envelope(
        "kinematic_clash",
        limit_reached,
        clash,
        messages,
        result,
    ))
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct MeshClearanceStudy {
    schema_version: String,
    study_type: String,
    #[serde(default)]
    bodies: Vec<BatchBody>,
    #[serde(default)]
    fit_tolerance_mm: f64,
    #[serde(default)]
    ignore_smaller_than_mm: f64,
    #[serde(default)]
    vertices_a: Vec<[f64; 3]>,
    #[serde(default)]
    triangles_a: Vec<[u32; 3]>,
    #[serde(default)]
    vertices_b: Vec<[f64; 3]>,
    #[serde(default)]
    triangles_b: Vec<[u32; 3]>,
}

fn run_mesh_clearance(value: &Value, cancel: &CancelToken) -> SimResult<Value> {
    let study: MeshClearanceStudy = serde_json::from_value(value.clone())
        .map_err(|err| SimError::new(format!("mesh_clearance: {err}")))?;
    check_version(&study.schema_version)?;
    if study.study_type != "mesh_clearance" {
        return Err(SimError::new("study_type does not match mesh_clearance"));
    }
    cancel.check()?;
    if !study.bodies.is_empty() {
        let batch = collision::batch_clearance_cancellable(
            &study.bodies,
            study.fit_tolerance_mm,
            study.ignore_smaller_than_mm,
            cancel,
        )?;
        let clash = batch.pairs.iter().any(|pair| pair.class == "clash");
        return Ok(envelope(
            "mesh_clearance",
            false,
            clash,
            Vec::new(),
            serde_json::to_value(batch)
                .map_err(|err| SimError::new(format!("batch json: {err}")))?,
        ));
    }
    let mesh_a = TriangleMesh::new(study.vertices_a, study.triangles_a, Vec::new())?;
    let mesh_b = TriangleMesh::new(study.vertices_b, study.triangles_b, Vec::new())?;
    let hit = collision::clearance_detail_cancellable(&mesh_a, &mesh_b, cancel)?;
    Ok(envelope(
        "mesh_clearance",
        false,
        hit.clash,
        Vec::new(),
        serde_json::to_value(hit).map_err(|err| SimError::new(format!("detail json: {err}")))?,
    ))
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct AssemblyStudy {
    schema_version: String,
    study_type: String,
    #[serde(default)]
    bodies: Vec<BodyInput>,
    #[serde(default)]
    joints: Vec<AssemblyJoint>,
    #[serde(default)]
    couplers: Vec<CouplerInput>,
    #[serde(default)]
    mates: Vec<MateInput>,
}

fn run_assembly(value: &Value, cancel: &CancelToken) -> SimResult<Value> {
    let study: AssemblyStudy = serde_json::from_value(value.clone())
        .map_err(|err| SimError::new(format!("assembly: {err}")))?;
    check_version(&study.schema_version)?;
    if study.study_type != "assembly" {
        return Err(SimError::new("study_type does not match assembly"));
    }
    let solved = assembly::solve_assembly_cancellable(
        &study.bodies,
        &study.joints,
        &study.couplers,
        &study.mates,
        cancel,
    )?;
    Ok(envelope(
        "assembly",
        solved.limit_reached,
        false,
        Vec::new(),
        serde_json::to_value(&solved)
            .map_err(|err| SimError::new(format!("assembly json: {err}")))?,
    ))
}

fn local_mesh(meshes: &[MeshSpec], name: &str) -> SimResult<TriangleMesh> {
    let spec = meshes
        .iter()
        .find(|mesh| mesh.link == name)
        .ok_or_else(|| SimError::new(format!("bisection references unknown mesh '{name}'")))?;
    TriangleMesh::new(
        spec.vertices_mm.clone(),
        spec.triangles.clone(),
        spec.face_tags.clone(),
    )
}

fn place_mesh(
    mesh: &TriangleMesh,
    link: &str,
    chain: Option<&kinematics::ChainSolution>,
) -> SimResult<TriangleMesh> {
    let Some(chain) = chain else {
        return Ok(mesh.clone());
    };
    if link == "world" {
        return Ok(mesh.clone());
    }
    let state = chain
        .links
        .get(link)
        .ok_or_else(|| SimError::new(format!("mesh link '{link}' is not in the chain")))?;
    Ok(mesh.transformed(state.frame))
}

#[derive(Debug, Deserialize)]
struct ConstraintSpec {
    node: usize,
    dof: usize,
    value_mm: f64,
}

#[derive(Debug, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum StructuralModel {
    CantileverRect {
        length_mm: f64,
        width_mm: f64,
        height_mm: f64,
        load_n: f64,
        nx: usize,
        ny: usize,
        nz: usize,
        element: String,
    },
    LameCylinder {
        inner_r_mm: f64,
        outer_r_mm: f64,
        height_mm: f64,
        pressure_mpa: f64,
        nr: usize,
        nth: usize,
        nz: usize,
        element: String,
    },
    Mesh {
        nodes_mm: Vec<[f64; 3]>,
        #[serde(default)]
        t4: Vec<[u32; 4]>,
        #[serde(default)]
        t10: Vec<[u32; 10]>,
        constraints: Vec<ConstraintSpec>,
        forces_n: Vec<[f64; 3]>,
        #[serde(default)]
        fixtures: Vec<FixtureSpec>,
        #[serde(default)]
        loads: Vec<LoadSpec>,
        #[serde(default)]
        element_infill: Vec<f64>,
        #[serde(default)]
        element_materials: Vec<Value>,
        #[serde(default)]
        element_regions: Vec<String>,
        #[serde(default)]
        regions: std::collections::BTreeMap<String, RegionSpec>,
    },
}

#[derive(Debug, Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct PrintSetupSpec {
    #[serde(default)]
    rot: Option<Value>,
    #[serde(default)]
    infill_fraction: Option<f64>,
    #[serde(default)]
    infill_exponent: Option<f64>,
    #[serde(default)]
    g_xz_mpa: Option<f64>,
    #[serde(default)]
    nu_xy: Option<f64>,
    #[serde(default)]
    nu_xz: Option<f64>,
}

#[derive(Debug, Deserialize, Clone)]
#[serde(deny_unknown_fields)]
struct RegionSpec {
    #[serde(default)]
    infill_fraction: Option<f64>,
    #[serde(default)]
    material: Option<Value>,
    #[serde(default)]
    material_id: Option<String>,
}

#[derive(Debug, Deserialize)]
struct SampleSpec {
    name: String,
    point_mm: [f64; 3],
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct StructuralStudy {
    schema_version: String,
    study_type: String,
    #[serde(default)]
    material_id: Option<String>,
    #[serde(default)]
    material: Option<Value>,
    #[serde(default = "default_xy")]
    build_direction: String,
    #[serde(default = "default_solver_name")]
    solver: String,
    #[serde(default)]
    materials: Vec<Value>,
    #[serde(default)]
    samples: Vec<SampleSpec>,
    #[serde(default)]
    print_setup: Option<PrintSetupSpec>,
    #[serde(default)]
    element_infill: Vec<f64>,
    #[serde(default)]
    element_materials: Vec<Value>,
    #[serde(default)]
    element_regions: Vec<String>,
    #[serde(default)]
    regions: std::collections::BTreeMap<String, RegionSpec>,
    #[serde(default)]
    fixtures: Vec<FixtureSpec>,
    #[serde(default)]
    loads: Vec<LoadSpec>,
    model: StructuralModel,
}

fn default_xy() -> String {
    "xy".into()
}

fn default_solver_name() -> String {
    "skyline_ldlt".into()
}

fn parse_order(text: &str) -> SimResult<ElementOrder> {
    match text {
        "t4" => Ok(ElementOrder::T4),
        "t10" => Ok(ElementOrder::T10),
        other => Err(SimError::new(format!(
            "unknown element '{other}', expected t4 or t10"
        ))),
    }
}

fn parse_direction(text: &str) -> SimResult<BuildDirection> {
    match text {
        "xy" => Ok(BuildDirection::Xy),
        "z" => Ok(BuildDirection::Z),
        other => Err(SimError::new(format!(
            "unknown build_direction '{other}', expected xy or z"
        ))),
    }
}

struct ElementFields<'a> {
    infill: &'a [f64],
    materials: &'a [Value],
    regions: &'a [String],
    region_table: &'a std::collections::BTreeMap<String, RegionSpec>,
}

fn mesh_element_fields<'a>(
    study: &'a StructuralStudy,
) -> (
    &'a [f64],
    &'a [Value],
    &'a [String],
    &'a std::collections::BTreeMap<String, RegionSpec>,
) {
    match &study.model {
        StructuralModel::Mesh {
            element_infill,
            element_materials,
            element_regions,
            regions,
            ..
        } => (element_infill, element_materials, element_regions, regions),
        _ => (&[], &[], &[], &study.regions),
    }
}

fn nonempty_conflict(study_len: usize, mesh_len: usize, name: &str) -> SimResult<()> {
    if study_len > 0 && mesh_len > 0 {
        return Err(SimError::new(format!(
            "{name} is set on both the study and the mesh model"
        )));
    }
    Ok(())
}

fn resolved_element_fields<'a>(study: &'a StructuralStudy) -> SimResult<ElementFields<'a>> {
    let (mesh_infill, mesh_materials, mesh_regions, mesh_table) = mesh_element_fields(study);
    nonempty_conflict(
        study.element_infill.len(),
        mesh_infill.len(),
        "element_infill",
    )?;
    nonempty_conflict(
        study.element_materials.len(),
        mesh_materials.len(),
        "element_materials",
    )?;
    nonempty_conflict(
        study.element_regions.len(),
        mesh_regions.len(),
        "element_regions",
    )?;
    if let StructuralModel::Mesh { regions, .. } = &study.model {
        if !study.regions.is_empty() && !regions.is_empty() {
            return Err(SimError::new(
                "regions is set on both the study and the mesh model",
            ));
        }
    }
    Ok(ElementFields {
        infill: if study.element_infill.is_empty() {
            mesh_infill
        } else {
            &study.element_infill
        },
        materials: if study.element_materials.is_empty() {
            mesh_materials
        } else {
            &study.element_materials
        },
        regions: if study.element_regions.is_empty() {
            mesh_regions
        } else {
            &study.element_regions
        },
        region_table: if study.regions.is_empty() {
            mesh_table
        } else {
            &study.regions
        },
    })
}

fn uses_extended_constitutive(study: &StructuralStudy, fields: &ElementFields<'_>) -> bool {
    study.print_setup.is_some()
        || !fields.infill.is_empty()
        || !fields.materials.is_empty()
        || !fields.regions.is_empty()
        || !fields.region_table.is_empty()
}

fn ti_from_material(mat: &Material, setup: Option<&PrintSetupSpec>) -> SimResult<TransverseIso> {
    let (e_xy, e_z, nu_fallback) = match &mat.print_anisotropy {
        Some(aniso) => (
            aniso.xy_youngs_modulus_mpa,
            aniso.z_youngs_modulus_mpa,
            aniso.nu_assumed.unwrap_or(mat.poissons_ratio),
        ),
        None => (
            mat.youngs_modulus_mpa,
            mat.youngs_modulus_mpa,
            mat.poissons_ratio,
        ),
    };
    let nu_xy = setup
        .and_then(|s| s.nu_xy)
        .or_else(|| mat.print_anisotropy.as_ref().and_then(|a| a.nu_xy))
        .unwrap_or(nu_fallback);
    let nu_xz = setup
        .and_then(|s| s.nu_xz)
        .or_else(|| mat.print_anisotropy.as_ref().and_then(|a| a.nu_xz))
        .unwrap_or(nu_fallback);
    let g_xz = setup
        .and_then(|s| s.g_xz_mpa)
        .or_else(|| mat.print_anisotropy.as_ref().and_then(|a| a.g_xz_mpa));
    transverse_iso(e_xy, e_z, nu_xy, nu_xz, g_xz)
}

fn resolve_element_material(
    value: &Value,
    library: &std::collections::BTreeMap<String, Material>,
    index: usize,
) -> SimResult<Material> {
    material::resolve_material_ref(value, library)
        .map_err(|err| SimError::new(format!("element_materials[{index}]: {}", err.message)))
}

struct ConstitutivePlan {
    rot: [[f64; 3]; 3],
    exponent: f64,
    default_phi: f64,
    use_ti: bool,
    tables: Vec<[[f64; 6]; 6]>,
    phis: Vec<f64>,
    densities: Vec<f64>,
    material_ids: Vec<String>,
    regions: Vec<String>,
    ti: Option<TransverseIso>,
}

fn build_constitutive_plan(
    study: &StructuralStudy,
    fields: &ElementFields<'_>,
    default_mat: &Material,
    direction: BuildDirection,
    library: &std::collections::BTreeMap<String, Material>,
    n_elem: usize,
    cancel: &CancelToken,
) -> SimResult<ConstitutivePlan> {
    let setup = study.print_setup.as_ref();
    let rot = match setup.and_then(|s| s.rot.as_ref()) {
        Some(value) => parse_rot(value)?,
        None => identity_rot(),
    };
    let exponent = match setup.and_then(|s| s.infill_exponent) {
        Some(n) => {
            let n = units::require_finite("infill_exponent", n)?;
            if n < 0.0 {
                return Err(SimError::new("infill_exponent must be >= 0"));
            }
            n
        }
        None => DEFAULT_INFILL_EXPONENT,
    };
    let default_phi = match setup.and_then(|s| s.infill_fraction) {
        Some(phi) => require_phi(phi)?,
        None => 1.0,
    };
    if !fields.infill.is_empty() && fields.infill.len() != n_elem {
        return Err(SimError::new(format!(
            "element_infill length {} != element count {n_elem}",
            fields.infill.len()
        )));
    }
    if !fields.materials.is_empty() && fields.materials.len() != n_elem {
        return Err(SimError::new(format!(
            "element_materials length {} != element count {n_elem}",
            fields.materials.len()
        )));
    }
    if !fields.regions.is_empty() && fields.regions.len() != n_elem {
        return Err(SimError::new(format!(
            "element_regions length {} != element count {n_elem}",
            fields.regions.len()
        )));
    }
    for (name, region) in fields.region_table {
        if let Some(phi) = region.infill_fraction {
            require_phi(phi)
                .map_err(|err| SimError::new(format!("regions.{name}: {}", err.message)))?;
        }
    }

    let use_ti = setup.is_some();
    let mut tables = Vec::with_capacity(n_elem);
    let mut phis = Vec::with_capacity(n_elem);
    let mut densities = Vec::with_capacity(n_elem);
    let mut material_ids = Vec::with_capacity(n_elem);
    let mut regions = Vec::with_capacity(n_elem);
    let default_ti = if use_ti {
        Some(ti_from_material(default_mat, setup)?)
    } else {
        None
    };

    for i in 0..n_elem {
        if i % 16 == 0 {
            cancel.check()?;
        }
        let region_name = fields.regions.get(i).cloned().unwrap_or_default();
        let region = if region_name.is_empty() {
            None
        } else {
            Some(fields.region_table.get(&region_name).ok_or_else(|| {
                SimError::new(format!(
                    "element_regions[{i}] references unknown region '{region_name}'"
                ))
            })?)
        };
        let phi = if let Some(&phi) = fields.infill.get(i) {
            require_phi(phi)
                .map_err(|err| SimError::new(format!("element_infill[{i}]: {}", err.message)))?
        } else if let Some(phi) = region.and_then(|r| r.infill_fraction) {
            phi
        } else {
            default_phi
        };
        let mat = if let Some(value) = fields.materials.get(i) {
            resolve_element_material(value, library, i)?
        } else if let Some(region) = region {
            if let Some(value) = &region.material {
                material::resolve_material_ref(value, library).map_err(|err| {
                    SimError::new(format!("regions.{region_name}: {}", err.message))
                })?
            } else if let Some(id) = &region.material_id {
                library
                    .get(id)
                    .cloned()
                    .ok_or_else(|| SimError::new(format!("unknown material '{id}'")))?
            } else {
                default_mat.clone()
            }
        } else {
            default_mat.clone()
        };
        let d = if use_ti {
            let ti = ti_from_material(&mat, setup)?;
            world_stiffness(ti, rot, phi, exponent)?
        } else {
            let props = mat.effective(direction);
            let d_iso = stiffness_isotropic(props.youngs_modulus_mpa, props.poissons_ratio)?;
            fea::scale_stiffness(&d_iso, phi, exponent)?
        };
        tables.push(d);
        phis.push(phi);
        densities.push(mat.density_g_cm3 * phi);
        material_ids.push(mat.id);
        regions.push(region_name);
    }

    Ok(ConstitutivePlan {
        rot,
        exponent,
        default_phi,
        use_ti,
        tables,
        phis,
        densities,
        material_ids,
        regions,
        ti: default_ti,
    })
}

fn run_structural(value: &Value, cancel: &CancelToken) -> SimResult<Value> {
    let study: StructuralStudy = serde_json::from_value(value.clone())
        .map_err(|err| SimError::new(format!("static_structural: {err}")))?;
    check_version(&study.schema_version)?;
    if study.study_type != "static_structural" {
        return Err(SimError::new("study_type does not match static_structural"));
    }
    cancel.check()?;
    let cards = load_study_materials(&study.materials)?;
    let library = material::library_with(cards)?;
    let mat = resolve_study_material(
        study.material_id.as_deref(),
        study.material.as_ref(),
        &library,
    )?;
    let material_id = mat.id.clone();
    let direction = parse_direction(&study.build_direction)?;
    let props = mat.effective(direction);
    let solver = SolverKind::parse(&study.solver)?;
    let mut messages = Vec::new();
    if mat.print_anisotropy.is_some() && direction == BuildDirection::Z {
        messages.push(
            "build_direction z scales modulus and strength by the card anisotropy ratios".into(),
        );
    }
    if mat.category == material::MaterialCategory::Metal && direction == BuildDirection::Z {
        messages.push("metal cards ignore build_direction".into());
    }

    let mut analytical = Value::Null;
    let problem = match &study.model {
        StructuralModel::CantileverRect {
            length_mm,
            width_mm,
            height_mm,
            load_n,
            nx,
            ny,
            nz,
            element,
        } => {
            let order = parse_order(element)?;
            let problem = fea::cantilever_rect_problem(
                *length_mm,
                *width_mm,
                *height_mm,
                *load_n,
                *nx,
                *ny,
                *nz,
                props.youngs_modulus_mpa,
                props.poissons_ratio,
                props.yield_strength_mpa,
                order,
                solver,
            )?;
            (problem, Some((*length_mm, *width_mm, *height_mm, *load_n)))
        }
        StructuralModel::LameCylinder {
            inner_r_mm,
            outer_r_mm,
            height_mm,
            pressure_mpa,
            nr,
            nth,
            nz,
            element,
        } => {
            let order = parse_order(element)?;
            let problem = fea::lame_quarter_problem(
                *inner_r_mm,
                *outer_r_mm,
                *height_mm,
                *pressure_mpa,
                *nr,
                *nth,
                *nz,
                props.youngs_modulus_mpa,
                props.poissons_ratio,
                props.yield_strength_mpa,
                order,
                solver,
            )?;
            (problem, None)
        }
        StructuralModel::Mesh {
            nodes_mm,
            t4,
            t10,
            constraints,
            forces_n,
            fixtures,
            loads: _,
            ..
        } => {
            if forces_n.len() != nodes_mm.len() {
                return Err(SimError::new("forces_n must have one vector per node"));
            }
            let existing: Vec<fea::Constraint> = constraints
                .iter()
                .map(|c| fea::Constraint {
                    node: c.node,
                    dof: c.dof,
                    value_mm: c.value_mm,
                })
                .collect();
            let mesh_fixtures = if fixtures.is_empty() {
                study.fixtures.as_slice()
            } else {
                if !study.fixtures.is_empty() {
                    return Err(SimError::new(
                        "fixtures is set on both the study and the mesh model",
                    ));
                }
                fixtures.as_slice()
            };
            let applied = apply_fixtures(nodes_mm, t4, t10, mesh_fixtures, &existing)?;
            let problem = fea::FeaProblem {
                nodes_mm: nodes_mm.clone(),
                t4: t4.clone(),
                t10: t10.clone(),
                youngs_modulus_mpa: props.youngs_modulus_mpa,
                poissons_ratio: props.poissons_ratio,
                yield_strength_mpa: props.yield_strength_mpa,
                constraints: applied.constraints,
                forces_n: forces_n.clone(),
                solver,
                element_d: None,
                nodal_rotation: applied.nodal_rotation,
            };
            (problem, None)
        }
    };
    if !matches!(study.model, StructuralModel::Mesh { .. })
        && (!study.fixtures.is_empty() || !study.loads.is_empty())
    {
        return Err(SimError::new(
            "fixtures and loads are supported on static_structural mesh models",
        ));
    }
    let (mut problem, beam_dims) = problem;
    let fields = resolved_element_fields(&study)?;
    let n_elem = problem.t4.len() + problem.t10.len();
    let plan = if uses_extended_constitutive(&study, &fields) {
        if study.print_setup.is_some() {
            messages.push(
                "print_setup uses transversely isotropic 6x6 elasticity rotated by print_setup.rot; column 2 of rot is the build normal".into(),
            );
            messages.push(
                "infill scaling: E_eff = E * phi^n (stiffness scales by phi^n) and rho_eff = rho * phi".into(),
            );
        }
        let plan =
            build_constitutive_plan(&study, &fields, &mat, direction, &library, n_elem, cancel)?;
        problem.element_d = Some(plan.tables.clone());
        Some(plan)
    } else {
        None
    };
    let load_specs: &[LoadSpec] = match &study.model {
        StructuralModel::Mesh { loads, .. } => {
            if loads.is_empty() {
                study.loads.as_slice()
            } else {
                if !study.loads.is_empty() {
                    return Err(SimError::new(
                        "loads is set on both the study and the mesh model",
                    ));
                }
                loads.as_slice()
            }
        }
        _ => &[],
    };
    if !load_specs.is_empty() {
        let densities = if let Some(plan) = &plan {
            plan.densities.clone()
        } else {
            vec![mat.density_g_cm3; n_elem]
        };
        apply_loads(
            &problem.nodes_mm,
            &problem.t4,
            &problem.t10,
            load_specs,
            &densities,
            &mut problem.forces_n,
        )?;
    }
    if let Some(report) = rigid_mode_report(&problem)? {
        messages.push(report.message.clone());
        return Ok(under_constrained_envelope(messages, report));
    }
    let solved = match fea::solve_fea_cancellable(&problem, cancel) {
        Ok(solved) => solved,
        Err(err) if err.message.starts_with("under_constrained") => {
            messages.push(err.message.clone());
            let report = rigid_mode_report(&problem)?.unwrap_or(fea::RigidModeReport {
                kind: "under_constrained".into(),
                message: err.message,
                independent_constraints: 0,
                unconstrained_modes: vec!["tx".into(), "ty".into(), "tz".into(), "rx".into(), "ry".into(), "rz".into()],
                components: Vec::new(),
            });
            return Ok(under_constrained_envelope(messages, report));
        }
        Err(err) => return Err(err),
    };

    if let Some((length, width, height, load)) = beam_dims {
        if plan.as_ref().is_none_or(|p| !p.use_ti) {
            let section = fea::rectangular_section(width, height, props.poissons_ratio)?;
            let beam = cantilever_deflection(
                load,
                length,
                props.youngs_modulus_mpa,
                section,
                props.poissons_ratio,
            )?;
            let tip = fea::node_nearest(&problem.nodes_mm, [length, 0.0, 0.0])
                .ok_or_else(|| SimError::new("cantilever mesh has no tip node"))?;
            let fea_tip = -solved.displacements_mm[tip][1];
            let sigma = bending_stress_mpa(
                load,
                length,
                length * 0.5,
                height * 0.5,
                section.inertia_mm4,
            )?;
            let sample = stress_at_point(&problem, &solved, [length * 0.5, height * 0.5, 0.0])?
                .ok_or_else(|| SimError::new("midspan sample missed every element"))?;
            analytical = json!({
                "fea_midspan_sigma_xx_mpa": sample.stress_mpa[0],
                "fea_tip_deflection_mm": fea_tip,
                "midspan_bending_stress_mpa": sigma,
                "timoshenko_tip_deflection_mm": beam.deflection_mm,
                "tip_node": tip,
            });
        }
    }
    if let StructuralModel::LameCylinder {
        inner_r_mm,
        outer_r_mm,
        pressure_mpa,
        ..
    } = &study.model
    {
        if *pressure_mpa > 0.0 {
            let cmp = compare_lame(
                &solved,
                *inner_r_mm,
                *outer_r_mm,
                *pressure_mpa,
                props.poissons_ratio,
            )?;
            let mid_r = 0.5 * (*inner_r_mm + *outer_r_mm);
            let closed = lame_stress(
                *inner_r_mm,
                *outer_r_mm,
                *pressure_mpa,
                mid_r,
                props.poissons_ratio,
            )?;
            analytical = json!({
                "elements_used": cmp.elements_used,
                "midwall_radius_mm": mid_r,
                "midwall_sigma_r_mpa": closed.sigma_r_mpa,
                "midwall_sigma_theta_mpa": closed.sigma_theta_mpa,
                "worst_hoop_rel": cmp.worst_hoop_rel,
                "worst_radial_over_p": cmp.worst_radial_over_p,
            });
        }
    }

    let mut samples = Vec::new();
    for sample in &study.samples {
        let stress = stress_at_point(&problem, &solved, sample.point_mm)?;
        let nearest = fea::node_nearest(&problem.nodes_mm, sample.point_mm);
        let displacement = nearest.map(|i| solved.displacements_mm[i]);
        samples.push(json!({
            "displacement_mm": displacement,
            "name": sample.name,
            "nearest_node": nearest,
            "point_mm": sample.point_mm,
            "stress": stress.map(|s| json!({
                "elements": s.elements,
                "principal_mpa": s.principal_mpa,
                "stress_mpa": s.stress_mpa,
                "von_mises_mpa": s.von_mises_mpa,
            })),
        }));
    }

    let mut result = json!({
        "analytical": analytical,
        "build_direction": study.build_direction,
        "displacements_mm": solved.displacements_mm,
        "element_von_mises_mpa": solved.element_von_mises_mpa,
        "material_id": material_id,
        "max_displacement_mm": solved.max_displacement_mm,
        "max_principal_mpa": solved.max_principal_mpa,
        "max_von_mises_mpa": solved.max_von_mises_mpa,
        "min_principal_mpa": solved.min_principal_mpa,
        "min_safety_factor": solved.min_safety_factor,
        "n_equations": solved.n_equations,
        "n_nodes": problem.nodes_mm.len(),
        "nodal_principal_mpa": solved.nodal_principal_mpa,
        "nodal_von_mises_mpa": solved.nodal_von_mises_mpa,
        "reactions_n": solved.reactions_n,
        "relative_residual": solved.relative_residual,
        "samples": samples,
        "solver": solved.solver.name(),
        "youngs_modulus_mpa": props.youngs_modulus_mpa,
        "yield_strength_mpa": props.yield_strength_mpa,
        "nodal_stress_mpa": solved.nodal_stress_mpa,
        "nodal_stress_order": ["sxx", "syy", "szz", "syz", "sxz", "sxy"],
        "nodal_stress_summary": solved.nodal_stress_summary,
        "vm_mpa": solved.vm_mpa,
        "vm_p99_mpa": solved.vm_p99_mpa,
        "sigma_1_mpa": solved.sigma_1_mpa,
        "sigma_2_mpa": solved.sigma_2_mpa,
        "sigma_3_mpa": solved.sigma_3_mpa,
        "max_engineering_strain": solved.max_engineering_strain,
        "linear_validity_warning": solved.linear_validity.linear_validity_warning,
        "linear_validity": solved.linear_validity,
    });
    if solved.linear_validity.linear_validity_warning {
        if let Some(message) = &solved.linear_validity.message {
            messages.push(message.clone());
        }
    }
    let rot = plan.as_ref().map(|p| p.rot).unwrap_or_else(identity_rot);
    let strength = strength_from_material(&mat, props.yield_strength_mpa);
    let world_voigt: Vec<[f64; 6]> = solved
        .nodal_stress_mpa
        .iter()
        .map(|s| fea::result_to_voigt(*s))
        .collect();
    let (failure, sigma_zz_prime, _) = failure_summary(&world_voigt, rot, &strength, solved.vm_mpa);
    result["print_rot"] = json!(rot);
    result["sigma_zz_prime_mpa"] = json!(sigma_zz_prime);
    result["fs_vm"] = json!(failure.fs_vm);
    result["fs_layer"] = json!(failure.fs_layer);
    result["tsai_hill_index"] = json!(failure.tsai_hill_index);
    result["tsai_hill_fs"] = json!(failure.tsai_hill_fs);
    result["max_sigma_zz_prime_mpa"] = json!(failure.max_sigma_zz_prime_mpa);
    result["min_sigma_zz_prime_mpa"] = json!(failure.min_sigma_zz_prime_mpa);
    result["failure"] = json!(failure);
    if let Some(plan) = plan {
        let youngs = if let Some(ti) = plan.ti {
            ti.e_xy_mpa
        } else {
            props.youngs_modulus_mpa
        };
        result["youngs_modulus_mpa"] = json!(youngs);
        result["constitutive"] = json!(if plan.use_ti {
            "transversely_isotropic"
        } else {
            "isotropic_infill"
        });
        result["infill_scaling"] = json!({
            "density_law": "rho_eff = rho * phi",
            "exponent": plan.exponent,
            "law": "E_eff = E * phi^n; the 6x6 stiffness scales by phi^n",
            "phi_default": plan.default_phi,
        });
        result["element_infill"] = json!(plan.phis);
        result["element_density_g_cm3"] = json!(plan.densities);
        result["element_material_ids"] = json!(plan.material_ids);
        if plan.regions.iter().any(|name| !name.is_empty()) {
            result["element_regions"] = json!(plan.regions);
        }
        if let Some(ti) = plan.ti {
            result["print_setup"] = json!({
                "e_xy_mpa": ti.e_xy_mpa,
                "e_z_mpa": ti.e_z_mpa,
                "g_xy_mpa": ti.g_xy_mpa,
                "g_xz_mpa": ti.g_xz_mpa,
                "nu_xy": ti.nu_xy,
                "nu_xz": ti.nu_xz,
                "nu_zx": ti.nu_zx(),
                "rot": plan.rot,
                "voigt_order": ["xx", "yy", "zz", "xy", "yz", "zx"],
            });
        }
    }

    Ok(envelope(
        "static_structural",
        false,
        false,
        messages,
        result,
    ))
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct CncStudy {
    schema_version: String,
    study_type: String,
    #[serde(default)]
    material_id: Option<String>,
    #[serde(default)]
    material: Option<Value>,
    operation: String,
    #[serde(default)]
    materials: Vec<Value>,
    #[serde(default)]
    chip_width_mm: Option<f64>,
    #[serde(default)]
    chip_thickness_mm: Option<f64>,
    #[serde(default)]
    rake_deg: Option<f64>,
    #[serde(default)]
    vc_m_per_min: Option<f64>,
    #[serde(default)]
    diameter_mm: Option<f64>,
    #[serde(default)]
    flutes: Option<u32>,
    #[serde(default)]
    ap_mm: Option<f64>,
    #[serde(default)]
    ae_mm: Option<f64>,
    #[serde(default)]
    fz_mm: Option<f64>,
    #[serde(default)]
    rpm: Option<f64>,
    #[serde(default)]
    samples: Option<u32>,
    #[serde(default)]
    stickout_mm: Option<f64>,
    #[serde(default)]
    kc1_1_mpa: Option<f64>,
    #[serde(default)]
    mc: Option<f64>,
    #[serde(default)]
    kt_c_mpa: Option<f64>,
    #[serde(default)]
    kr_c_mpa: Option<f64>,
    #[serde(default)]
    ka_c_mpa: Option<f64>,
}

fn run_cnc(value: &Value, cancel: &CancelToken) -> SimResult<Value> {
    let study: CncStudy = serde_json::from_value(value.clone())
        .map_err(|err| SimError::new(format!("cnc_cutting: {err}")))?;
    check_version(&study.schema_version)?;
    if study.study_type != "cnc_cutting" {
        return Err(SimError::new("study_type does not match cnc_cutting"));
    }
    cancel.check()?;
    let cards = load_study_materials(&study.materials)?;
    let library = material::library_with(cards)?;
    let mat = resolve_study_material(
        study.material_id.as_deref(),
        study.material.as_ref(),
        &library,
    )?;
    let card = mat.cnc_cutting.as_ref();
    let mut messages = Vec::new();
    let mut result = serde_json::Map::new();
    result.insert("material_id".into(), json!(mat.id));
    result.insert("operation".into(), json!(study.operation));

    let lateral = match study.operation.as_str() {
        "turning" => {
            let kc1 = study
                .kc1_1_mpa
                .or_else(|| card.map(|c| c.kc1_1_mpa))
                .ok_or_else(|| SimError::new("turning needs kc1_1_mpa on the card or the study"))?;
            let mc = study
                .mc
                .or_else(|| card.map(|c| c.mc))
                .ok_or_else(|| SimError::new("turning needs mc on the card or the study"))?;
            let width = required("chip_width_mm", study.chip_width_mm)?;
            let thickness = required("chip_thickness_mm", study.chip_thickness_mm)?;
            let rake = study
                .rake_deg
                .or_else(|| card.map(|c| c.rake_deg))
                .unwrap_or(0.0);
            let vc = study
                .vc_m_per_min
                .or_else(|| card.map(|c| c.vc_m_per_min))
                .ok_or_else(|| SimError::new("turning needs vc_m_per_min"))?;
            let diameter = required("diameter_mm", study.diameter_mm)?;
            let cut = kienzle_turning(kc1, mc, width, thickness, rake, vc, diameter)?;
            result.insert("diameter_mm".into(), json!(diameter));
            result.insert("force_c_n".into(), json!(cut.force_c_n));
            result.insert("kc_mpa".into(), json!(cut.kc_mpa));
            result.insert("power_w".into(), json!(cut.power_w));
            result.insert("rake_deg".into(), json!(rake));
            result.insert("torque_n_mm".into(), json!(cut.torque_n_mm));
            result.insert("vc_m_per_min".into(), json!(vc));
            messages.push(
                "turning stick-out uses Fc as a lateral cantilever load on a circular shank".into(),
            );
            (cut.force_c_n, diameter)
        }
        "milling" => {
            let kt = study
                .kt_c_mpa
                .or_else(|| card.map(|c| c.kt_c_mpa))
                .ok_or_else(|| SimError::new("milling needs kt_c_mpa on the card or the study"))?;
            let kr = study
                .kr_c_mpa
                .or_else(|| card.map(|c| c.kr_c_mpa))
                .ok_or_else(|| SimError::new("milling needs kr_c_mpa on the card or the study"))?;
            let ka = study
                .ka_c_mpa
                .or_else(|| card.map(|c| c.ka_c_mpa))
                .ok_or_else(|| SimError::new("milling needs ka_c_mpa on the card or the study"))?;
            let diameter = required("diameter_mm", study.diameter_mm)?;
            let flutes = study
                .flutes
                .ok_or_else(|| SimError::new("milling needs flutes"))?;
            let ap = required("ap_mm", study.ap_mm)?;
            let ae = required("ae_mm", study.ae_mm)?;
            let fz = required("fz_mm", study.fz_mm)?;
            let rpm = required("rpm", study.rpm)?;
            let samples = study.samples.unwrap_or(720);
            let cut = altintas_milling(kt, kr, ka, diameter, flutes, ap, ae, fz, rpm, samples)?;
            result.insert("ae_mm".into(), json!(ae));
            result.insert("ap_mm".into(), json!(ap));
            result.insert("diameter_mm".into(), json!(diameter));
            result.insert("flutes".into(), json!(flutes));
            result.insert("fz_mm".into(), json!(fz));
            result.insert("mean_axial_n".into(), json!(cut.mean_axial_n));
            result.insert("mean_tangential_n".into(), json!(cut.mean_tangential_n));
            result.insert("peak_lateral_n".into(), json!(cut.peak_lateral_n));
            result.insert("power_w".into(), json!(cut.power_w));
            result.insert("rpm".into(), json!(rpm));
            result.insert("samples".into(), json!(cut.samples));
            result.insert("torque_n_mm".into(), json!(cut.torque_n_mm));
            result.insert("vc_m_per_min".into(), json!(cut.vc_m_per_min));
            messages.push(
                "milling stick-out uses the peak lateral resultant on a circular shank".into(),
            );
            (cut.peak_lateral_n, diameter)
        }
        other => {
            return Err(SimError::new(format!(
                "unknown operation '{other}', expected turning or milling"
            )))
        }
    };
    result.insert("stickout_load_n".into(), json!(lateral.0));

    if let Some(stickout) = study.stickout_mm {
        let (force, diameter) = lateral;
        let section = circular_section(diameter, mat.poissons_ratio)?;
        let beam = cantilever_deflection(
            force,
            stickout,
            mat.youngs_modulus_mpa,
            section,
            mat.poissons_ratio,
        )?;
        let safety = if beam.root_bending_stress_mpa > 1e-9 {
            Some(mat.yield_strength_mpa / beam.root_bending_stress_mpa)
        } else {
            None
        };
        result.insert(
            "deflection_bending_mm".into(),
            json!(beam.deflection_bending_mm),
        );
        result.insert("deflection_mm".into(), json!(beam.deflection_mm));
        result.insert(
            "deflection_shear_mm".into(),
            json!(beam.deflection_shear_mm),
        );
        result.insert(
            "root_bending_stress_mpa".into(),
            json!(beam.root_bending_stress_mpa),
        );
        result.insert("safety_factor".into(), json!(safety));
        result.insert("stickout_mm".into(), json!(stickout));
    }

    Ok(envelope(
        "cnc_cutting",
        false,
        false,
        messages,
        Value::Object(result),
    ))
}

fn required(name: &str, value: Option<f64>) -> SimResult<f64> {
    value.ok_or_else(|| SimError::new(format!("{name} is required")))
}

pub fn materials_json() -> SimResult<String> {
    jsonutil::to_canonical(&material::materials_json_value())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crank_slider_study_matches_the_closed_form_and_repeats() {
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "kinematic_clash",
            "mechanism": {"type": "crank_slider", "crank_mm": 30.0, "rod_mm": 80.0, "angle_deg": 0.0}
        }"#;
        let a = run_json(text);
        let b = run_json(text);
        assert_eq!(a, b);
        let value: Value = serde_json::from_str(&a).unwrap();
        assert_eq!(value["status"], "ok");
        assert_eq!(value["clash"], false);
        assert_eq!(value["limit_reached"], false);
        let x = value["result"]["mechanism"]["slider_x_mm"]
            .as_f64()
            .unwrap();
        assert!((x - 110.0).abs() < 1e-9);
    }

    #[test]
    fn limit_and_clash_stay_distinct_in_the_envelope() {
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "kinematic_clash",
            "chain": [
                {"id": "ground"},
                {"id": "flap", "parent": "ground", "joint": {
                    "type": "revolute", "origin_mm": [0,0,0], "axis": [0,0,1],
                    "angle_deg": 120, "min_deg": 0, "max_deg": 90
                }}
            ]
        }"#;
        let value: Value = serde_json::from_str(&run_json(text)).unwrap();
        assert_eq!(value["status"], "limit_reached");
        assert_eq!(value["limit_reached"], true);
        assert_eq!(value["clash"], false);

        let clash = r#"{
            "schema_version": "1.0.0",
            "study_type": "kinematic_clash",
            "meshes": [
                {"link": "a", "vertices_mm": [[0,0,0],[1,0,0],[0,1,0]], "triangles": [[0,1,2]]},
                {"link": "b", "vertices_mm": [[0.2,0.2,-1],[0.2,0.2,1],[0.8,0.2,0]], "triangles": [[0,1,2]]}
            ],
            "pairs": [["a", "b"]]
        }"#;
        let value: Value = serde_json::from_str(&run_json(clash)).unwrap();
        assert_eq!(value["status"], "clash");
        assert_eq!(value["limit_reached"], false);
        assert_eq!(value["clash"], true);
    }

    #[test]
    fn unknown_study_and_bad_version_are_errors() {
        let bad = run_json("{\"schema_version\":\"1.0.0\",\"study_type\":\"nope\"}");
        let value: Value = serde_json::from_str(&bad).unwrap();
        assert_eq!(value["status"], "error");
        let bad = run_json("{\"schema_version\":\"9.9.9\",\"study_type\":\"kinematic_clash\",\"chain\":[{\"id\":\"ground\"}]}");
        let value: Value = serde_json::from_str(&bad).unwrap();
        assert_eq!(value["status"], "error");
    }

    #[test]
    fn turning_stickout_uses_the_aluminum_card() {
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "cnc_cutting",
            "material_id": "al_6061_t6",
            "operation": "turning",
            "chip_width_mm": 2.0,
            "chip_thickness_mm": 0.1,
            "diameter_mm": 10.0,
            "stickout_mm": 40.0
        }"#;
        let value: Value = serde_json::from_str(&run_json(text)).unwrap();
        assert_eq!(value["status"], "ok");
        let force = value["result"]["force_c_n"].as_f64().unwrap();
        let expected = 800.0 * 0.1_f64.powf(0.75) * 2.0;
        assert!((force - expected).abs() / expected < 1e-9);
        assert!(value["result"]["deflection_mm"].as_f64().unwrap() > 0.0);
        assert!(value["result"]["safety_factor"].as_f64().unwrap() > 1.0);
    }

    #[test]
    fn coarse_cantilever_study_is_deterministic() {
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material_id": "steel_1018",
            "solver": "skyline_ldlt",
            "model": {
                "kind": "cantilever_rect",
                "length_mm": 100.0,
                "width_mm": 10.0,
                "height_mm": 10.0,
                "load_n": 100.0,
                "nx": 2,
                "ny": 1,
                "nz": 1,
                "element": "t10"
            }
        }"#;
        let a = run_json(text);
        let b = run_json(text);
        assert_eq!(a, b);
        let value: Value = serde_json::from_str(&a).unwrap();
        assert_eq!(value["status"], "ok");
        assert!(value["result"]["relative_residual"].as_f64().unwrap() < 1e-8);
        assert!(value["result"]["n_nodes"].as_u64().unwrap() > 8);
        assert!(
            value["result"]["analytical"]["timoshenko_tip_deflection_mm"]
                .as_f64()
                .unwrap()
                > 0.0
        );
        assert!(value["result"]["min_safety_factor"].as_f64().unwrap() > 0.0);
    }

    #[test]
    fn pa_cf_structural_study_uses_the_builtin_card() {
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material_id": "pa_cf",
            "build_direction": "z",
            "model": {
                "kind": "cantilever_rect",
                "length_mm": 40.0,
                "width_mm": 8.0,
                "height_mm": 8.0,
                "load_n": 20.0,
                "nx": 2,
                "ny": 1,
                "nz": 1,
                "element": "t4"
            }
        }"#;
        let value: Value = serde_json::from_str(&run_json(text)).unwrap();
        assert_eq!(value["status"], "ok");
        assert!((value["result"]["youngs_modulus_mpa"].as_f64().unwrap() - 2180.0).abs() < 1e-6);
    }

    #[test]
    fn inline_material_card_runs_without_a_builtin_id() {
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material": {
                "schema_version": "1.0.0",
                "id": "custom_petg",
                "name": "Custom PETG",
                "category": "polymer",
                "standard": "lab",
                "density_g_cm3": 1.27,
                "youngs_modulus_mpa": 1800.0,
                "poissons_ratio": 0.4,
                "yield_strength_mpa": 30.0,
                "ultimate_strength_mpa": 30.0,
                "print_anisotropy": {
                    "e_xy_mpa": 1800.0,
                    "e_z_mpa": 1500.0,
                    "sigma_t_xy_mpa": 30.0,
                    "sigma_t_z_mpa": 22.0,
                    "elongation_pct": 8.0,
                    "hdt_045_c": 70.0,
                    "hdt_18_c": 63.0,
                    "source": "lab",
                    "nu_assumed": 0.4
                },
                "source": "lab"
            },
            "model": {
                "kind": "cantilever_rect",
                "length_mm": 40.0,
                "width_mm": 8.0,
                "height_mm": 8.0,
                "load_n": 20.0,
                "nx": 2,
                "ny": 1,
                "nz": 1,
                "element": "t4"
            }
        }"#;
        let value: Value = serde_json::from_str(&run_json(text)).unwrap();
        assert_eq!(value["status"], "ok", "{value}");
        assert_eq!(value["result"]["material_id"], "custom_petg");
        assert!((value["result"]["youngs_modulus_mpa"].as_f64().unwrap() - 1800.0).abs() < 1e-9);
    }

    #[test]
    fn invalid_inline_material_returns_structured_error_json() {
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material": {"id": "broken"},
            "model": {
                "kind": "cantilever_rect",
                "length_mm": 40.0,
                "width_mm": 8.0,
                "height_mm": 8.0,
                "load_n": 20.0,
                "nx": 2,
                "ny": 1,
                "nz": 1,
                "element": "t4"
            }
        }"#;
        let value: Value = serde_json::from_str(&run_json(text)).unwrap();
        assert_eq!(value["status"], "error");
        let message = value["messages"][0].as_str().unwrap();
        assert!(message.contains("custom material card"), "{message}");
    }

    #[test]
    fn precanceled_token_returns_canceled_error_json() {
        let token = CancelToken::new();
        token.cancel();
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "kinematic_clash",
            "mechanism": {"type": "crank_slider", "crank_mm": 30.0, "rod_mm": 80.0, "angle_deg": 0.0}
        }"#;
        let value: Value = serde_json::from_str(&run_json_cancellable(text, &token)).unwrap();
        assert_eq!(value["status"], "error");
        assert!(study_was_canceled(&value));
        let open = CancelToken::new();
        let ok: Value = serde_json::from_str(&run_json_cancellable(text, &open)).unwrap();
        assert_eq!(ok["status"], "ok");
    }

    fn custom_polymer(
        e_xy: f64,
        e_z: f64,
        sigma_xy: f64,
        sigma_z: f64,
        nu: f64,
        density: f64,
    ) -> Value {
        json!({
            "schema_version": "1.0.0",
            "id": "custom_petg",
            "name": "Custom PETG",
            "category": "polymer",
            "standard": "lab",
            "density_g_cm3": density,
            "youngs_modulus_mpa": e_xy,
            "poissons_ratio": nu,
            "yield_strength_mpa": sigma_xy,
            "ultimate_strength_mpa": sigma_xy,
            "print_anisotropy": {
                "e_xy_mpa": e_xy,
                "e_z_mpa": e_z,
                "sigma_t_xy_mpa": sigma_xy,
                "sigma_t_z_mpa": sigma_z,
                "elongation_pct": 8.0,
                "hdt_045_c": 70.0,
                "hdt_18_c": 63.0,
                "source": "lab",
                "nu_assumed": nu
            },
            "source": "lab"
        })
    }

    fn custom_metal() -> Value {
        json!({
            "schema_version": "1.0.0",
            "id": "custom_al",
            "name": "Custom aluminium",
            "category": "metal",
            "standard": "lab",
            "density_g_cm3": 2.55,
            "youngs_modulus_mpa": 64000.0,
            "poissons_ratio": 0.33,
            "yield_strength_mpa": 240.0,
            "ultimate_strength_mpa": 280.0,
            "cnc_cutting": {
                "kc1_1_mpa": 700.0,
                "mc": 0.25,
                "kt_c_mpa": 700.0 * 0.1_f64.powf(-0.25),
                "kr_c_mpa": 315.0,
                "ka_c_mpa": 175.0,
                "kr_over_kt": 0.45,
                "ka_over_kt": 0.25,
                "vc_m_per_min": 280.0,
                "fz_mm": 0.1,
                "rake_deg": 0.0
            },
            "source": "lab"
        })
    }

    fn cantilever_study(material: Value, direction: &str, element: &str) -> Value {
        json!({
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material": material,
            "build_direction": direction,
            "solver": "skyline_ldlt",
            "model": {
                "kind": "cantilever_rect",
                "length_mm": 40.0,
                "width_mm": 8.0,
                "height_mm": 8.0,
                "load_n": 20.0,
                "nx": 2,
                "ny": 1,
                "nz": 1,
                "element": element
            }
        })
    }

    fn run_ok(study: &Value) -> Value {
        let value = run_value(study);
        assert_eq!(value["status"], "ok", "{value}");
        value
    }

    fn run_err(study: &Value) -> Value {
        let text = run_json(&study.to_string());
        let value: Value = serde_json::from_str(&text).expect("structured error JSON");
        assert_eq!(value["status"], "error", "{value}");
        assert!(value["messages"].as_array().is_some_and(|m| !m.is_empty()));
        value
    }

    #[test]
    fn inline_polymer_cantilever_and_solid_follow_e_nu_yield_and_anisotropy() {
        let card = custom_polymer(1800.0, 1200.0, 30.0, 18.0, 0.4, 1.27);
        let xy = run_ok(&cantilever_study(card.clone(), "xy", "t4"));
        let z = run_ok(&cantilever_study(card.clone(), "z", "t10"));
        assert_eq!(xy["result"]["material_id"], "custom_petg");
        assert!((xy["result"]["youngs_modulus_mpa"].as_f64().unwrap() - 1800.0).abs() < 1e-9);
        assert!((xy["result"]["yield_strength_mpa"].as_f64().unwrap() - 30.0).abs() < 1e-9);
        assert!((z["result"]["youngs_modulus_mpa"].as_f64().unwrap() - 1200.0).abs() < 1e-9);
        assert!((z["result"]["yield_strength_mpa"].as_f64().unwrap() - 18.0).abs() < 1e-9);
        let xy_defl = xy["result"]["analytical"]["timoshenko_tip_deflection_mm"]
            .as_f64()
            .unwrap();
        let z_defl = z["result"]["analytical"]["timoshenko_tip_deflection_mm"]
            .as_f64()
            .unwrap();
        assert!(
            z_defl > xy_defl,
            "Z build must be softer: {z_defl} vs {xy_defl}"
        );

        let stiffer = custom_polymer(3600.0, 2400.0, 30.0, 18.0, 0.4, 1.27);
        let stiff = run_ok(&cantilever_study(stiffer, "xy", "t4"));
        let stiff_defl = stiff["result"]["analytical"]["timoshenko_tip_deflection_mm"]
            .as_f64()
            .unwrap();
        assert!(
            (xy_defl / stiff_defl - 2.0).abs() < 0.05,
            "deflection should scale with 1/E: {xy_defl} vs {stiff_defl}"
        );

        let low_nu = custom_polymer(1800.0, 1200.0, 30.0, 18.0, 0.25, 1.27);
        let high_nu = custom_polymer(1800.0, 1200.0, 30.0, 18.0, 0.45, 1.27);
        let low = run_ok(&cantilever_study(low_nu, "xy", "t4"));
        let high = run_ok(&cantilever_study(high_nu, "xy", "t4"));
        let d_low = low["result"]["analytical"]["timoshenko_tip_deflection_mm"]
            .as_f64()
            .unwrap();
        let d_high = high["result"]["analytical"]["timoshenko_tip_deflection_mm"]
            .as_f64()
            .unwrap();
        assert!(
            (d_low - d_high).abs() > 1e-9,
            "nu must change the shear contribution: {d_low} vs {d_high}"
        );

        let denser = custom_polymer(1800.0, 1200.0, 30.0, 18.0, 0.4, 1.40);
        let dense = run_ok(&cantilever_study(denser, "xy", "t4"));
        assert_eq!(
            dense["result"]["max_displacement_mm"],
            xy["result"]["max_displacement_mm"]
        );

        let mesh = crate::fea::box_beam_mesh(20.0, 6.0, 6.0, 2, 1, 1).unwrap();
        let nodes = mesh.nodes_mm.clone();
        let mut constraints = Vec::new();
        for (i, p) in nodes.iter().enumerate() {
            if p[0] <= 1e-12 {
                constraints.push(json!({"node": i, "dof": 0, "value_mm": 0.0}));
                constraints.push(json!({"node": i, "dof": 1, "value_mm": 0.0}));
                constraints.push(json!({"node": i, "dof": 2, "value_mm": 0.0}));
            }
        }
        let mut forces = vec![json!([0.0, 0.0, 0.0]); nodes.len()];
        let tip = nodes
            .iter()
            .enumerate()
            .max_by(|a, b| a.1[0].total_cmp(&b.1[0]))
            .unwrap()
            .0;
        forces[tip] = json!([0.0, -10.0, 0.0]);
        let solid = json!({
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material": card,
            "build_direction": "z",
            "model": {
                "kind": "mesh",
                "nodes_mm": nodes,
                "t4": mesh.tets.clone(),
                "t10": [],
                "constraints": constraints,
                "forces_n": forces
            }
        });
        let solved = run_ok(&solid);
        assert!((solved["result"]["youngs_modulus_mpa"].as_f64().unwrap() - 1200.0).abs() < 1e-9);
        assert!((solved["result"]["yield_strength_mpa"].as_f64().unwrap() - 18.0).abs() < 1e-9);
        assert!(solved["result"]["max_displacement_mm"].as_f64().unwrap() > 0.0);
        assert!(solved["result"]["min_safety_factor"].as_f64().unwrap() > 0.0);

        let mut t10_nodes = mesh.nodes_mm.clone();
        let t10 = crate::fea::promote_t10(&mut t10_nodes, &mesh.tets);
        let mut t10_constraints = Vec::new();
        for (i, p) in t10_nodes.iter().enumerate() {
            if p[0] <= 1e-12 {
                t10_constraints.push(json!({"node": i, "dof": 0, "value_mm": 0.0}));
                t10_constraints.push(json!({"node": i, "dof": 1, "value_mm": 0.0}));
                t10_constraints.push(json!({"node": i, "dof": 2, "value_mm": 0.0}));
            }
        }
        let mut t10_forces = vec![json!([0.0, 0.0, 0.0]); t10_nodes.len()];
        let t10_tip = t10_nodes
            .iter()
            .enumerate()
            .max_by(|a, b| a.1[0].total_cmp(&b.1[0]))
            .unwrap()
            .0;
        t10_forces[t10_tip] = json!([0.0, -10.0, 0.0]);
        let t10_solid = json!({
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material": custom_polymer(1800.0, 1200.0, 30.0, 18.0, 0.4, 1.27),
            "build_direction": "xy",
            "model": {
                "kind": "mesh",
                "nodes_mm": t10_nodes,
                "t4": [],
                "t10": t10,
                "constraints": t10_constraints,
                "forces_n": t10_forces
            }
        });
        let t10_solved = run_ok(&t10_solid);
        assert!(
            (t10_solved["result"]["youngs_modulus_mpa"].as_f64().unwrap() - 1800.0).abs() < 1e-9
        );
        assert!(t10_solved["result"]["n_nodes"].as_u64().unwrap() > nodes.len() as u64);
    }

    #[test]
    fn inline_metal_cnc_study_uses_card_cutting_and_stiffness() {
        let card = custom_metal();
        let study = json!({
            "schema_version": "1.0.0",
            "study_type": "cnc_cutting",
            "material": card,
            "operation": "turning",
            "chip_width_mm": 2.0,
            "chip_thickness_mm": 0.1,
            "diameter_mm": 10.0,
            "stickout_mm": 40.0
        });
        let value = run_ok(&study);
        assert_eq!(value["result"]["material_id"], "custom_al");
        let force = value["result"]["force_c_n"].as_f64().unwrap();
        let expected = 700.0 * 0.1_f64.powf(0.75) * 2.0;
        assert!((force - expected).abs() / expected < 1e-9, "force {force}");
        assert!(value["result"]["deflection_mm"].as_f64().unwrap() > 0.0);
        assert!(value["result"]["safety_factor"].as_f64().unwrap() > 1.0);

        let mut softer = custom_metal();
        softer["youngs_modulus_mpa"] = json!(32000.0);
        let mut softer_study = study.clone();
        softer_study["material"] = softer;
        let soft = run_ok(&softer_study);
        assert!(
            soft["result"]["deflection_mm"].as_f64().unwrap()
                > value["result"]["deflection_mm"].as_f64().unwrap()
        );

        let mut weaker = custom_metal();
        weaker["yield_strength_mpa"] = json!(80.0);
        let mut weaker_study = study.clone();
        weaker_study["material"] = weaker;
        let weak = run_ok(&weaker_study);
        assert!(
            weak["result"]["safety_factor"].as_f64().unwrap()
                < value["result"]["safety_factor"].as_f64().unwrap()
        );
    }

    #[test]
    fn invalid_inline_materials_return_structured_errors() {
        let base = custom_polymer(1800.0, 1200.0, 30.0, 18.0, 0.4, 1.27);
        let cases: Vec<(&str, Value)> = vec![
            ("zero E", {
                let mut card = base.clone();
                card["youngs_modulus_mpa"] = json!(0.0);
                card
            }),
            ("negative E", {
                let mut card = base.clone();
                card["youngs_modulus_mpa"] = json!(-10.0);
                card
            }),
            ("nu low", {
                let mut card = base.clone();
                card["poissons_ratio"] = json!(-1.0);
                card
            }),
            ("nu high", {
                let mut card = base.clone();
                card["poissons_ratio"] = json!(0.5);
                card
            }),
            ("zero density", {
                let mut card = base.clone();
                card["density_g_cm3"] = json!(0.0);
                card
            }),
            ("negative density", {
                let mut card = base.clone();
                card["density_g_cm3"] = json!(-1.2);
                card
            }),
            ("empty id", {
                let mut card = base.clone();
                card["id"] = json!("");
                card
            }),
            ("empty name", {
                let mut card = base.clone();
                card["name"] = json!("");
                card
            }),
            ("zero e_z", {
                let mut card = base.clone();
                card["print_anisotropy"]["e_z_mpa"] = json!(0.0);
                card
            }),
            ("negative e_z", {
                let mut card = base.clone();
                card["print_anisotropy"]["e_z_mpa"] = json!(-1.0);
                card
            }),
            ("zero sigma_t_z", {
                let mut card = base.clone();
                card["print_anisotropy"]["sigma_t_z_mpa"] = json!(0.0);
                card
            }),
            ("E as string", {
                let mut card = base.clone();
                card["youngs_modulus_mpa"] = json!("1800");
                card
            }),
            ("anisotropy as array", {
                let mut card = base.clone();
                card["print_anisotropy"] = json!([1800.0, 1200.0]);
                card
            }),
            ("card as array", json!([base.clone()])),
        ];
        for (label, card) in cases {
            let study = cantilever_study(card, "xy", "t4");
            let value = run_err(&study);
            let message = value["messages"][0].as_str().unwrap_or("");
            assert!(
                !message.is_empty(),
                "{label} produced an empty error: {value}"
            );
        }

        let cnc = json!({
            "schema_version": "1.0.0",
            "study_type": "cnc_cutting",
            "material": {
                "schema_version": "1.0.0",
                "id": "broken_metal",
                "name": "Broken",
                "category": "metal",
                "standard": "lab",
                "density_g_cm3": 2.7,
                "youngs_modulus_mpa": 0.0,
                "poissons_ratio": 0.33,
                "yield_strength_mpa": 200.0,
                "ultimate_strength_mpa": 250.0,
                "source": "lab"
            },
            "operation": "turning",
            "chip_width_mm": 2.0,
            "chip_thickness_mm": 0.1,
            "diameter_mm": 10.0
        });
        run_err(&cnc);
    }

    #[test]
    fn mid_solve_study_cancel_returns_canceled_json() {
        let study = json!({
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material_id": "steel_1018",
            "solver": "skyline_ldlt",
            "model": {
                "kind": "cantilever_rect",
                "length_mm": 80.0,
                "width_mm": 10.0,
                "height_mm": 10.0,
                "load_n": 40.0,
                "nx": 6,
                "ny": 2,
                "nz": 2,
                "element": "t10"
            }
        });
        let token = CancelToken::cancel_after_checks(4);
        let value = run_value_cancellable(&study, &token);
        assert_eq!(value["status"], "error");
        assert!(study_was_canceled(&value), "{value}");
    }

    #[test]
    fn mesh_clearance_study_reports_detail_and_batch_classes() {
        let detail = json!({
            "schema_version": "1.0.0",
            "study_type": "mesh_clearance",
            "vertices_a": [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            "triangles_a": [[0, 1, 2]],
            "vertices_b": [[0.0, 0.0, 1.5], [1.0, 0.0, 1.5], [0.0, 1.0, 1.5]],
            "triangles_b": [[0, 1, 2]]
        });
        let value = run_ok(&detail);
        assert_eq!(value["result"]["tri_a"], 0);
        assert_eq!(value["result"]["tri_b"], 0);
        assert!((value["result"]["distance_mm"].as_f64().unwrap() - 1.5).abs() < 1e-9);

        let batch = json!({
            "schema_version": "1.0.0",
            "study_type": "mesh_clearance",
            "fit_tolerance_mm": 0.25,
            "bodies": [
                {
                    "id": "a",
                    "vertices_mm": [[0.0,0.0,0.0],[10.0,0.0,0.0],[10.0,10.0,0.0],[0.0,10.0,0.0],[0.0,0.0,10.0],[10.0,0.0,10.0],[10.0,10.0,10.0],[0.0,10.0,10.0]],
                    "triangles": [[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[3,6,2],[3,7,6],[0,7,3],[0,4,7],[1,2,6],[1,6,5]]
                },
                {
                    "id": "b",
                    "vertices_mm": [[0.0,0.0,0.0],[10.0,0.0,0.0],[10.0,10.0,0.0],[0.0,10.0,0.0],[0.0,0.0,10.0],[10.0,0.0,10.0],[10.0,10.0,10.0],[0.0,10.0,10.0]],
                    "triangles": [[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[3,6,2],[3,7,6],[0,7,3],[0,4,7],[1,2,6],[1,6,5]],
                    "translation_mm": [12.0, 0.0, 0.0]
                }
            ]
        });
        let value = run_ok(&batch);
        assert_eq!(value["result"]["pairs"][0]["class"], "clear");
    }

    #[test]
    fn assembly_study_solves_lead_screw_and_cancels() {
        let study = json!({
            "schema_version": "1.0.0",
            "study_type": "assembly",
            "bodies": [
                {"id": "ground", "fixed": true},
                {"id": "screw", "fixed": false},
                {"id": "nut", "fixed": false}
            ],
            "joints": [
                {"id": "spin", "parent": "ground", "child": "screw", "joint": {"type": "revolute", "origin_mm": [0.0,0.0,0.0], "axis": [0.0,0.0,1.0], "angle_deg": 360.0, "min_deg": -3600.0, "max_deg": 3600.0}},
                {"id": "travel", "parent": "ground", "child": "nut", "joint": {"type": "slider", "origin_mm": [0.0,0.0,0.0], "axis": [1.0,0.0,0.0], "displacement_mm": 0.0, "min_mm": -100.0, "max_mm": 100.0}}
            ],
            "couplers": [
                {"id": "lead", "driver": "spin", "driven": "travel", "ratio": 0.013888888888888888, "kind": "rot_to_trans"}
            ]
        });
        let value = run_ok(&study);
        let travel = value["result"]["couplers"][0]["driven_value"]
            .as_f64()
            .unwrap();
        assert!((travel - 5.0).abs() < 1e-9, "travel {travel}");

        let token = CancelToken::cancel_after_checks(1);
        let canceled = run_value_cancellable(&study, &token);
        assert_eq!(canceled["status"], "error");
        assert!(study_was_canceled(&canceled), "{canceled}");
    }

    fn rotation_axis_angle(axis: [f64; 3], angle: f64) -> [[f64; 3]; 3] {
        let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
        let [x, y, z] = [axis[0] / n, axis[1] / n, axis[2] / n];
        let (s, c) = angle.sin_cos();
        let t = 1.0 - c;
        [
            [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
            [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
            [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
        ]
    }

    fn mat_vec(r: [[f64; 3]; 3], p: [f64; 3]) -> [f64; 3] {
        [
            r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2],
            r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2],
            r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2],
        ]
    }

    fn mat_mul(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
        let mut c = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
            }
        }
        c
    }

    fn steel_cantilever_t10() -> Value {
        json!({
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material_id": "steel_1018",
            "solver": "skyline_ldlt",
            "model": {
                "kind": "cantilever_rect",
                "length_mm": 40.0,
                "width_mm": 8.0,
                "height_mm": 8.0,
                "load_n": 20.0,
                "nx": 2,
                "ny": 1,
                "nz": 1,
                "element": "t10"
            }
        })
    }

    fn box_mesh_study(
        length: f64,
        width: f64,
        height: f64,
        nx: usize,
        ny: usize,
        nz: usize,
        t10: bool,
        material_id: &str,
    ) -> (Value, Vec<[f64; 3]>, usize) {
        let mesh = crate::fea::box_beam_mesh(length, width, height, nx, ny, nz).unwrap();
        let mut nodes = mesh.nodes_mm.clone();
        let (t4, t10s) = if t10 {
            let promoted = crate::fea::promote_t10(&mut nodes, &mesh.tets);
            (Vec::<[u32; 4]>::new(), promoted)
        } else {
            (mesh.tets.clone(), Vec::new())
        };
        let n_elem = if t10 { t10s.len() } else { t4.len() };
        let mut constraints = Vec::new();
        for (i, p) in nodes.iter().enumerate() {
            if p[0] <= 1e-12 {
                for dof in 0..3 {
                    constraints.push(json!({"node": i, "dof": dof, "value_mm": 0.0}));
                }
            }
        }
        let mut forces = vec![json!([0.0, 0.0, 0.0]); nodes.len()];
        let tip = nodes
            .iter()
            .enumerate()
            .max_by(|a, b| a.1[0].total_cmp(&b.1[0]))
            .unwrap()
            .0;
        forces[tip] = json!([0.0, -10.0, 0.0]);
        let study = json!({
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material_id": material_id,
            "solver": "skyline_ldlt",
            "model": {
                "kind": "mesh",
                "nodes_mm": nodes,
                "t4": t4,
                "t10": t10s,
                "constraints": constraints,
                "forces_n": forces
            }
        });
        (study, nodes, n_elem)
    }

    fn tip_deflection(study: &Value) -> f64 {
        let solved = run_ok(study);
        solved["result"]["max_displacement_mm"].as_f64().unwrap()
    }

    #[test]
    fn isotropic_print_setup_matches_isotropic_solver() {
        let iso = run_ok(&steel_cantilever_t10());
        let mut ti = steel_cantilever_t10();
        ti["print_setup"] = json!({"rot": rotation_axis_angle([1.0, 2.0, 3.0], 0.7)});
        let rotated = run_ok(&ti);
        assert_eq!(rotated["result"]["constitutive"], "transversely_isotropic");
        let ua = iso["result"]["displacements_mm"].as_array().unwrap();
        let ub = rotated["result"]["displacements_mm"].as_array().unwrap();
        let mut worst: f64 = 0.0;
        for (a, b) in ua.iter().zip(ub.iter()) {
            for k in 0..3 {
                worst = worst.max((a[k].as_f64().unwrap() - b[k].as_f64().unwrap()).abs());
            }
        }
        assert!(
            worst < 1e-12,
            "isotropic limit displacement mismatch {worst}"
        );
        let mut t4 = steel_cantilever_t10();
        t4["model"]["element"] = json!("t4");
        t4["model"]["nx"] = json!(2);
        let iso4 = run_ok(&t4);
        t4["print_setup"] = json!({"rot": rotation_axis_angle([0.3, -0.5, 0.8], 1.1)});
        let ti4 = run_ok(&t4);
        let ua = iso4["result"]["displacements_mm"].as_array().unwrap();
        let ub = ti4["result"]["displacements_mm"].as_array().unwrap();
        let mut worst: f64 = 0.0;
        for (a, b) in ua.iter().zip(ub.iter()) {
            for k in 0..3 {
                worst = worst.max((a[k].as_f64().unwrap() - b[k].as_f64().unwrap()).abs());
            }
        }
        assert!(worst < 1e-12, "T4 isotropic limit mismatch {worst}");
    }

    fn uniaxial_patch(axis: usize, rot: [[f64; 3]; 3], expect_e: f64) {
        let mesh = crate::fea::box_beam_mesh(8.0, 4.0, 4.0, 2, 1, 1).unwrap();
        let mut nodes = mesh.nodes_mm.clone();
        let t10 = crate::fea::promote_t10(&mut nodes, &mesh.tets);
        let eps = 1.0e-4;
        let nu_xy = 0.39;
        let nu_xz = 0.39;
        let e_xy = 3860.0;
        let e_z = 2180.0;
        let nu_zx = nu_xz * e_z / e_xy;
        // Local-frame uniaxial strain, then map displacement to world: u_w = R u_l,
        // x_l = R^T x_w. Build the field in world coordinates from local axes.
        let mut constraints = Vec::new();
        for (i, p) in nodes.iter().enumerate() {
            let local = mat_vec(
                [
                    [rot[0][0], rot[1][0], rot[2][0]],
                    [rot[0][1], rot[1][1], rot[2][1]],
                    [rot[0][2], rot[1][2], rot[2][2]],
                ],
                *p,
            );
            let u_local = if axis == 2 {
                [
                    -nu_zx * eps * local[0],
                    -nu_zx * eps * local[1],
                    eps * local[2],
                ]
            } else if axis == 1 {
                [
                    -nu_xy * eps * local[0],
                    eps * local[1],
                    -nu_xz * eps * local[2],
                ]
            } else {
                [
                    eps * local[0],
                    -nu_xy * eps * local[1],
                    -nu_xz * eps * local[2],
                ]
            };
            let u_world = mat_vec(rot, u_local);
            for dof in 0..3 {
                constraints.push(json!({"node": i, "dof": dof, "value_mm": u_world[dof]}));
            }
        }
        let study = json!({
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material_id": "pa_cf",
            "print_setup": {"rot": rot},
            "samples": [{"name": "mid", "point_mm": [4.0, 0.0, 0.0]}],
            "model": {
                "kind": "mesh",
                "nodes_mm": nodes,
                "t4": [],
                "t10": t10,
                "constraints": constraints,
                "forces_n": vec![json!([0.0, 0.0, 0.0]); nodes.len()]
            }
        });
        let solved = run_ok(&study);
        let stress = solved["result"]["samples"][0]["stress"]["stress_mpa"]
            .as_array()
            .unwrap();
        // Rotate stress back to local Voigt is unnecessary if we check the
        // world traction along the loaded world axis corresponding to `axis`.
        let world_axis = mat_vec(rot, {
            let mut e = [0.0; 3];
            e[axis] = 1.0;
            e
        });
        let s = [
            stress[0].as_f64().unwrap(),
            stress[1].as_f64().unwrap(),
            stress[2].as_f64().unwrap(),
            stress[3].as_f64().unwrap(),
            stress[4].as_f64().unwrap(),
            stress[5].as_f64().unwrap(),
        ];
        let traction = [
            s[0] * world_axis[0] + s[3] * world_axis[1] + s[5] * world_axis[2],
            s[3] * world_axis[0] + s[1] * world_axis[1] + s[4] * world_axis[2],
            s[5] * world_axis[0] + s[4] * world_axis[1] + s[2] * world_axis[2],
        ];
        let sigma =
            traction[0] * world_axis[0] + traction[1] * world_axis[1] + traction[2] * world_axis[2];
        let expect = expect_e * eps;
        assert!(
            (sigma - expect).abs() / expect < 1e-6,
            "axis {axis} sigma {sigma} expect {expect} stress {s:?}"
        );
    }

    #[test]
    fn pa_cf_uniaxial_patch_recovers_exy_and_ez() {
        let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        uniaxial_patch(0, identity, 3860.0);
        uniaxial_patch(1, identity, 3860.0);
        uniaxial_patch(2, identity, 2180.0);
        let q = rotation_axis_angle([1.0, 2.0, 3.0], 0.7);
        uniaxial_patch(0, q, 3860.0);
        uniaxial_patch(2, q, 2180.0);
    }

    #[test]
    fn print_frame_rotation_is_frame_indifferent() {
        let (mut study, nodes, _) = box_mesh_study(20.0, 6.0, 6.0, 2, 1, 1, true, "pa_cf");
        let r0 = rotation_axis_angle([0.2, 0.4, 0.9], 0.5);
        study["print_setup"] = json!({"rot": r0, "infill_fraction": 1.0});
        let base = run_ok(&study);
        let q = rotation_axis_angle([1.0, -0.3, 0.7], 0.9);
        let r1 = mat_mul(q, r0);
        let mut rotated = study.clone();
        let rot_nodes: Vec<[f64; 3]> = nodes.iter().map(|p| mat_vec(q, *p)).collect();
        rotated["model"]["nodes_mm"] = json!(rot_nodes);
        rotated["print_setup"]["rot"] = json!(r1);
        let forces = study["model"]["forces_n"].as_array().unwrap();
        let rot_forces: Vec<Value> = forces
            .iter()
            .map(|f| {
                let v = [
                    f[0].as_f64().unwrap(),
                    f[1].as_f64().unwrap(),
                    f[2].as_f64().unwrap(),
                ];
                json!(mat_vec(q, v))
            })
            .collect();
        rotated["model"]["forces_n"] = json!(rot_forces);
        let moved = run_ok(&rotated);
        let u0 = base["result"]["displacements_mm"].as_array().unwrap();
        let u1 = moved["result"]["displacements_mm"].as_array().unwrap();
        let mut worst: f64 = 0.0;
        for (a, b) in u0.iter().zip(u1.iter()) {
            let ua = [
                a[0].as_f64().unwrap(),
                a[1].as_f64().unwrap(),
                a[2].as_f64().unwrap(),
            ];
            let ub = [
                b[0].as_f64().unwrap(),
                b[1].as_f64().unwrap(),
                b[2].as_f64().unwrap(),
            ];
            let expect = mat_vec(q, ua);
            for k in 0..3 {
                worst = worst.max((ub[k] - expect[k]).abs());
            }
        }
        let scale = base["result"]["max_displacement_mm"]
            .as_f64()
            .unwrap()
            .max(1e-9);
        assert!(
            worst / scale < 1e-8,
            "frame-indifference displacement mismatch {worst} scale {scale}"
        );
        let s0 = base["result"]["max_von_mises_mpa"].as_f64().unwrap();
        let s1 = moved["result"]["max_von_mises_mpa"].as_f64().unwrap();
        assert!(
            (s0 - s1).abs() / s0.max(1e-9) < 1e-8,
            "von Mises {s0} vs {s1}"
        );
    }

    fn classify_shell_core(study: &mut Value, core_phi: f64) {
        let nodes = study["model"]["nodes_mm"].as_array().unwrap();
        let t10 = study["model"]["t10"].as_array().unwrap();
        let t4 = study["model"]["t4"].as_array().unwrap();
        let mut infill = Vec::new();
        let mut regions = Vec::new();
        let elems: Vec<Vec<u64>> = if !t10.is_empty() {
            t10.iter()
                .map(|e| {
                    e.as_array()
                        .unwrap()
                        .iter()
                        .map(|v| v.as_u64().unwrap())
                        .collect()
                })
                .collect()
        } else {
            t4.iter()
                .map(|e| {
                    e.as_array()
                        .unwrap()
                        .iter()
                        .map(|v| v.as_u64().unwrap())
                        .collect()
                })
                .collect()
        };
        let mut ymin = f64::INFINITY;
        let mut ymax = f64::NEG_INFINITY;
        let mut zmin = f64::INFINITY;
        let mut zmax = f64::NEG_INFINITY;
        for p in nodes {
            ymin = ymin.min(p[1].as_f64().unwrap());
            ymax = ymax.max(p[1].as_f64().unwrap());
            zmin = zmin.min(p[2].as_f64().unwrap());
            zmax = zmax.max(p[2].as_f64().unwrap());
        }
        let y_shell = 0.35 * (ymax - ymin);
        let z_shell = 0.35 * (zmax - zmin);
        for elem in elems {
            let mut c = [0.0; 3];
            let corners = if elem.len() == 10 { 4 } else { 4 };
            for k in 0..corners {
                let p = &nodes[elem[k] as usize];
                for d in 0..3 {
                    c[d] += p[d].as_f64().unwrap();
                }
            }
            for d in 0..3 {
                c[d] *= 0.25;
            }
            let shell = (c[1] - ymin) <= y_shell
                || (ymax - c[1]) <= y_shell
                || (c[2] - zmin) <= z_shell
                || (zmax - c[2]) <= z_shell;
            if shell {
                infill.push(1.0);
                regions.push("shell");
            } else {
                infill.push(core_phi);
                regions.push("core");
            }
        }
        study["element_infill"] = json!(infill);
        study["element_regions"] = json!(regions);
        study["regions"] = json!({
            "shell": {"infill_fraction": 1.0},
            "core": {"infill_fraction": core_phi}
        });
    }

    #[test]
    fn shell_core_phi_is_monotonic_and_uniform_phi_scales() {
        let (mut solid, _, n_elem) = box_mesh_study(40.0, 8.0, 8.0, 4, 2, 2, true, "pa_cf");
        solid["print_setup"] = json!({"rot": [[1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,1.0]]});
        let d_solid = tip_deflection(&solid);

        let mut shell = solid.clone();
        classify_shell_core(&mut shell, 0.2);
        let core_count = shell["element_infill"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|v| v.as_f64().unwrap() < 0.5)
            .count();
        assert!(
            core_count > 0 && core_count < n_elem,
            "need both shell and core"
        );
        let d_shell = tip_deflection(&shell);

        let mut core = solid.clone();
        core["print_setup"]["infill_fraction"] = json!(0.2);
        let d_core = tip_deflection(&core);
        assert!(
            d_solid < d_shell && d_shell < d_core,
            "monotonic deflection solid {d_solid} shell {d_shell} core {d_core}"
        );

        let mut half = solid.clone();
        half["print_setup"]["infill_fraction"] = json!(0.5);
        half["print_setup"]["infill_exponent"] = json!(1.0);
        let d_half = tip_deflection(&half);
        assert!(
            (d_half / d_solid - 2.0).abs() < 1e-8,
            "uniform phi=0.5 should double deflection: {d_half} vs {d_solid}"
        );

        let solved = run_ok(&shell);
        assert_eq!(
            solved["result"]["infill_scaling"]["law"],
            "E_eff = E * phi^n; the 6x6 stiffness scales by phi^n"
        );
        assert_eq!(
            solved["result"]["infill_scaling"]["density_law"],
            "rho_eff = rho * phi"
        );
    }

    #[test]
    fn two_zone_bar_matches_series_spring() {
        let length = 40.0;
        let width = 4.0;
        let height = 4.0;
        let (mut study, nodes, n_elem) =
            box_mesh_study(length, width, height, 8, 1, 1, true, "steel_1018");
        // Uniaxial tension: fix x=0 in x, kill rigid modes, pull +X on the tip face.
        let mut constraints = Vec::new();
        let mut root = Vec::new();
        for (i, p) in nodes.iter().enumerate() {
            if p[0] <= 1e-12 {
                constraints.push(json!({"node": i, "dof": 0, "value_mm": 0.0}));
                root.push(i);
            }
        }
        constraints.push(json!({"node": root[0], "dof": 1, "value_mm": 0.0}));
        constraints.push(json!({"node": root[0], "dof": 2, "value_mm": 0.0}));
        constraints.push(json!({"node": root[1], "dof": 2, "value_mm": 0.0}));
        let mut forces = vec![json!([0.0, 0.0, 0.0]); nodes.len()];
        let mut tip_nodes = Vec::new();
        for (i, p) in nodes.iter().enumerate() {
            if (p[0] - length).abs() <= 1e-9 {
                tip_nodes.push(i);
            }
        }
        let force = 100.0;
        let share = force / (tip_nodes.len() as f64);
        for i in &tip_nodes {
            forces[*i] = json!([share, 0.0, 0.0]);
        }
        study["model"]["constraints"] = json!(constraints);
        study["model"]["forces_n"] = json!(forces);
        study["print_setup"] = json!({"infill_exponent": 1.0});
        let mut infill = Vec::new();
        let t10 = study["model"]["t10"].as_array().unwrap();
        for elem in t10 {
            let mut cx = 0.0;
            for k in 0..4 {
                let id = elem[k].as_u64().unwrap() as usize;
                cx += nodes[id][0];
            }
            cx *= 0.25;
            infill.push(if cx < 0.5 * length { 1.0 } else { 0.4 });
        }
        assert_eq!(infill.len(), n_elem);
        study["element_infill"] = json!(infill);
        let solved = run_ok(&study);
        let mut u_tip = 0.0;
        for i in &tip_nodes {
            u_tip += solved["result"]["displacements_mm"][*i][0]
                .as_f64()
                .unwrap();
        }
        u_tip /= tip_nodes.len() as f64;
        let area = width * height;
        let e1 = 205000.0;
        let e2 = 205000.0 * 0.4;
        let delta = force * (0.5 * length) / (area * e1) + force * (0.5 * length) / (area * e2);
        let rel = (u_tip - delta).abs() / delta;
        assert!(
            rel < 0.08,
            "series spring delta {delta} fea {u_tip} rel {rel}"
        );
    }

    #[test]
    fn multi_material_two_zone_series_oracle() {
        let length = 40.0;
        let width = 4.0;
        let height = 4.0;
        let (mut study, nodes, n_elem) =
            box_mesh_study(length, width, height, 8, 1, 1, true, "steel_1018");
        let mut constraints = Vec::new();
        let mut root = Vec::new();
        for (i, p) in nodes.iter().enumerate() {
            if p[0] <= 1e-12 {
                constraints.push(json!({"node": i, "dof": 0, "value_mm": 0.0}));
                root.push(i);
            }
        }
        constraints.push(json!({"node": root[0], "dof": 1, "value_mm": 0.0}));
        constraints.push(json!({"node": root[0], "dof": 2, "value_mm": 0.0}));
        constraints.push(json!({"node": root[1], "dof": 2, "value_mm": 0.0}));
        let mut forces = vec![json!([0.0, 0.0, 0.0]); nodes.len()];
        let mut tip_nodes = Vec::new();
        for (i, p) in nodes.iter().enumerate() {
            if (p[0] - length).abs() <= 1e-9 {
                tip_nodes.push(i);
            }
        }
        let force = 100.0;
        let share = force / (tip_nodes.len() as f64);
        for i in &tip_nodes {
            forces[*i] = json!([share, 0.0, 0.0]);
        }
        study["model"]["constraints"] = json!(constraints);
        study["model"]["forces_n"] = json!(forces);
        let mut mats = Vec::new();
        let t10 = study["model"]["t10"].as_array().unwrap();
        for elem in t10 {
            let mut cx = 0.0;
            for k in 0..4 {
                cx += nodes[elem[k].as_u64().unwrap() as usize][0];
            }
            cx *= 0.25;
            mats.push(if cx < 0.5 * length {
                json!("steel_1018")
            } else {
                json!("al_6061_t6")
            });
        }
        assert_eq!(mats.len(), n_elem);
        study["element_materials"] = json!(mats);
        let solved = run_ok(&study);
        let mut u_tip = 0.0;
        for i in &tip_nodes {
            u_tip += solved["result"]["displacements_mm"][*i][0]
                .as_f64()
                .unwrap();
        }
        u_tip /= tip_nodes.len() as f64;
        let area = width * height;
        let delta =
            force * (0.5 * length) / (area * 205000.0) + force * (0.5 * length) / (area * 68900.0);
        let rel = (u_tip - delta).abs() / delta;
        assert!(
            rel < 0.08,
            "two-material series {delta} fea {u_tip} rel {rel}"
        );
        let ids = solved["result"]["element_material_ids"].as_array().unwrap();
        assert!(ids.iter().any(|v| v == "steel_1018"));
        assert!(ids.iter().any(|v| v == "al_6061_t6"));
    }

    #[test]
    fn print_setup_and_infill_reject_invalid_input() {
        let (base, _, n_elem) = box_mesh_study(20.0, 6.0, 6.0, 2, 1, 1, false, "pa_cf");
        let mut bad_rot = base.clone();
        bad_rot["print_setup"] = json!({"rot": [[1.0, 0.2, 0.0],[0.0, 1.0, 0.0],[0.0, 0.0, 1.0]]});
        let err = run_err(&bad_rot);
        assert!(
            err["messages"][0].as_str().unwrap().contains("orthonormal"),
            "{err}"
        );

        let mut reflection = base.clone();
        reflection["print_setup"] =
            json!({"rot": [[-1.0, 0.0, 0.0],[0.0, 1.0, 0.0],[0.0, 0.0, 1.0]]});
        let err = run_err(&reflection);
        assert!(
            err["messages"][0].as_str().unwrap().contains("det"),
            "{err}"
        );

        let mut phi0 = base.clone();
        phi0["element_infill"] = json!(vec![0.0; n_elem]);
        let err = run_err(&phi0);
        assert!(
            err["messages"][0].as_str().unwrap().contains("phi"),
            "{err}"
        );

        let mut phi_hi = base.clone();
        phi_hi["element_infill"] = json!(vec![1.2; n_elem]);
        run_err(&phi_hi);

        let mut mismatch = base.clone();
        mismatch["element_infill"] = json!([1.0, 0.2]);
        let err = run_err(&mismatch);
        assert!(
            err["messages"][0]
                .as_str()
                .unwrap()
                .contains("element_infill length"),
            "{err}"
        );

        let mut bad_mat = base.clone();
        bad_mat["element_materials"] = json!(vec!["not_a_material"; n_elem]);
        let err = run_err(&bad_mat);
        assert!(
            err["messages"][0]
                .as_str()
                .unwrap()
                .contains("unknown material"),
            "{err}"
        );

        let mut bad_nu = steel_cantilever_t10();
        bad_nu["material_id"] = json!("pa_cf");
        bad_nu["print_setup"] = json!({"nu_xy": 0.9, "nu_xz": 0.9});
        let err = run_err(&bad_nu);
        assert!(
            err["messages"][0].as_str().unwrap().contains("Poisson")
                || err["messages"][0]
                    .as_str()
                    .unwrap()
                    .contains("positive-definite"),
            "{err}"
        );
    }

    #[test]
    fn anisotropic_shell_core_t10_cancels_mid_solve() {
        let (mut study, _, _) = box_mesh_study(40.0, 8.0, 8.0, 6, 2, 2, true, "pa_cf");
        study["print_setup"] = json!({
            "rot": rotation_axis_angle([1.0, 2.0, 3.0], 0.7),
            "infill_exponent": 1.0
        });
        classify_shell_core(&mut study, 0.2);
        run_ok(&study);
        let token = CancelToken::cancel_after_checks(4);
        let value = run_value_cancellable(&study, &token);
        assert_eq!(value["status"], "error");
        assert!(study_was_canceled(&value), "{value}");
    }

    #[test]
    fn build_direction_studies_stay_on_the_transformed_isotropic_path() {
        let text = r#"{
            "schema_version": "1.0.0",
            "study_type": "static_structural",
            "material_id": "pa_cf",
            "build_direction": "z",
            "model": {
                "kind": "cantilever_rect",
                "length_mm": 40.0,
                "width_mm": 8.0,
                "height_mm": 8.0,
                "load_n": 20.0,
                "nx": 2,
                "ny": 1,
                "nz": 1,
                "element": "t4"
            }
        }"#;
        let value: Value = serde_json::from_str(&run_json(text)).unwrap();
        assert_eq!(value["status"], "ok");
        assert!((value["result"]["youngs_modulus_mpa"].as_f64().unwrap() - 2180.0).abs() < 1e-6);
        assert!(value["result"].get("constitutive").is_none());
        assert!(value["result"].get("print_setup").is_none());
    }
}
