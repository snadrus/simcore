// SPDX-License-Identifier: MIT OR Apache-2.0

//! Versioned study documents. Every path returns a JSON envelope.
//!
//! `status` is `ok`, `limit_reached`, `clash`, `clash+limit_reached`, or
//! `error`. A joint limit is never reported as a clash. Pair clearance is
//! never reported as a limit.

use serde::Deserialize;
use serde_json::{json, Value};

use crate::assembly::{self, AssemblyJoint, BodyInput, CouplerInput, MateInput};
use crate::cancel::CancelToken;
use crate::collision::{self, BatchBody, CoupledKind, TriangleMesh};
use crate::error::{SimError, SimResult};
use crate::fea::{
    self, altintas_milling, bending_stress_mpa, cantilever_deflection, circular_section,
    compare_lame, kienzle_turning, lame_stress, stress_at_point, ElementOrder, SolverKind,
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
            serde_json::to_value(batch).map_err(|err| SimError::new(format!("batch json: {err}")))?,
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
        serde_json::to_value(&solved).map_err(|err| SimError::new(format!("assembly json: {err}")))?,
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
    },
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
        } => {
            let problem = fea::FeaProblem {
                nodes_mm: nodes_mm.clone(),
                t4: t4.clone(),
                t10: t10.clone(),
                youngs_modulus_mpa: props.youngs_modulus_mpa,
                poissons_ratio: props.poissons_ratio,
                yield_strength_mpa: props.yield_strength_mpa,
                constraints: constraints
                    .iter()
                    .map(|c| fea::Constraint {
                        node: c.node,
                        dof: c.dof,
                        value_mm: c.value_mm,
                    })
                    .collect(),
                forces_n: forces_n.clone(),
                solver,
            };
            (problem, None)
        }
    };
    let (problem, beam_dims) = problem;
    let solved = fea::solve_fea_cancellable(&problem, cancel)?;

    if let Some((length, width, height, load)) = beam_dims {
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

    Ok(envelope(
        "static_structural",
        false,
        false,
        messages,
        json!({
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
        }),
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
        let travel = value["result"]["couplers"][0]["driven_value"].as_f64().unwrap();
        assert!((travel - 5.0).abs() < 1e-9, "travel {travel}");

        let token = CancelToken::cancel_after_checks(1);
        let canceled = run_value_cancellable(&study, &token);
        assert_eq!(canceled["status"], "error");
        assert!(study_was_canceled(&canceled), "{canceled}");
    }
}
