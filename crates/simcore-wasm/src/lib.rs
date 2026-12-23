// SPDX-License-Identifier: MIT OR Apache-2.0

//! Browser entry points for Millwright. `run_json` is the same document the
//! CLI and the C ABI accept. Numeric helpers return NaN when the input is
//! rejected. `run_json` never emits NaN or Infinity.

use wasm_bindgen::prelude::*;

use simcore::collision::{self, TriangleMesh};
use simcore::fea::{cantilever_deflection, rectangular_section};
use simcore::kinematics;
use simcore::study;
use simcore::units;

#[wasm_bindgen]
pub fn version() -> String {
    simcore::VERSION.to_string()
}

#[wasm_bindgen]
pub fn materials_json() -> String {
    study::materials_json().unwrap_or_else(|err| {
        format!(
            "{{\"schema_version\":\"1.0.0\",\"status\":\"error\",\"messages\":[{}],\"result\":null}}",
            serde_quote(&err.message)
        )
    })
}

#[wasm_bindgen]
pub fn run_json(study_text: &str) -> String {
    study::run_json(study_text)
}

#[wasm_bindgen]
pub fn crank_slider_x(crank_mm: f64, rod_mm: f64, angle_deg: f64) -> f64 {
    kinematics::crank_slider_x(crank_mm, rod_mm, units::deg_to_rad(angle_deg)).unwrap_or(f64::NAN)
}

/// Bending-only rectangular cantilever deflection, millimetres.
#[wasm_bindgen]
pub fn cantilever_rect_bending_mm(
    width_mm: f64,
    height_mm: f64,
    length_mm: f64,
    load_n: f64,
    youngs_mpa: f64,
    nu: f64,
) -> f64 {
    let section = match rectangular_section(width_mm, height_mm, nu) {
        Ok(section) => section,
        Err(_) => return f64::NAN,
    };
    cantilever_deflection(load_n, length_mm, youngs_mpa, section, nu)
        .map(|beam| beam.deflection_bending_mm)
        .unwrap_or(f64::NAN)
}

/// Packed xyz vertices and packed triangle indices. Returns canonical clearance JSON.
#[wasm_bindgen]
pub fn mesh_clearance_detail_json(
    vertices_a: &[f64],
    triangles_a: &[u32],
    vertices_b: &[f64],
    triangles_b: &[u32],
) -> String {
    let parsed = (|| {
        let mesh_a = mesh_from_packed(vertices_a, triangles_a)?;
        let mesh_b = mesh_from_packed(vertices_b, triangles_b)?;
        let hit = collision::clearance_detail(&mesh_a, &mesh_b)?;
        simcore::jsonutil::to_canonical(&serde_json::to_value(&hit).map_err(|err| {
            simcore::SimError::new(err.to_string())
        })?)
    })();
    match parsed {
        Ok(text) => text,
        Err(err) => error_json(&err.message),
    }
}

/// Packed xyz vertices and packed triangle indices. Returns canonical clearance JSON.
#[wasm_bindgen]
pub fn mesh_clearance_json(
    vertices_a: &[f64],
    triangles_a: &[u32],
    vertices_b: &[f64],
    triangles_b: &[u32],
) -> String {
    let parsed = (|| {
        let mesh_a = mesh_from_packed(vertices_a, triangles_a)?;
        let mesh_b = mesh_from_packed(vertices_b, triangles_b)?;
        let hit = collision::clearance(&mesh_a, &mesh_b)?;
        simcore::jsonutil::to_canonical(&serde_json::json!({
            "clash": hit.clash,
            "distance_mm": hit.distance_mm,
            "point_a_mm": hit.point_a_mm,
            "point_b_mm": hit.point_b_mm,
            "tag_a": hit.tag_a,
            "tag_b": hit.tag_b,
        }))
    })();
    match parsed {
        Ok(text) => text,
        Err(err) => error_json(&err.message),
    }
}

fn error_json(message: &str) -> String {
    let value = serde_json::json!({
        "clash": false,
        "messages": [message],
        "schema_version": "1.0.0",
        "status": "error",
    });
    simcore::jsonutil::to_canonical(&value).unwrap_or_else(|_| "{\"status\":\"error\"}".to_string())
}

fn mesh_from_packed(vertices: &[f64], triangles: &[u32]) -> simcore::SimResult<TriangleMesh> {
    if vertices.len() % 3 != 0 || triangles.len() % 3 != 0 {
        return Err(simcore::SimError::new(
            "packed mesh lengths must be multiples of 3",
        ));
    }
    let verts = vertices
        .chunks_exact(3)
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    let tris = triangles
        .chunks_exact(3)
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    TriangleMesh::new(verts, tris, Vec::new())
}

fn serde_quote(text: &str) -> String {
    serde_json::to_string(text).unwrap_or_else(|_| "\"error\"".to_string())
}
