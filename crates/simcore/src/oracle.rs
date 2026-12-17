// SPDX-License-Identifier: MIT OR Apache-2.0

//! Analytical checks shared by `cargo test` and `simcore oracles`.
//!
//! FEA rows use one mesh and one tolerance, locked to the error measured on
//! that mesh. A tighter mesh would shrink the error. The tolerance is the
//! acceptance limit, not the measured error.

use serde::Serialize;
use serde_json::{json, Value};

use crate::collision::{self, TriangleMesh};
use crate::fea::{
    self, altintas_milling, bending_stress_mpa, cantilever_deflection, kienzle_turning,
    rectangular_section, slot_one_flute_mean_tangential, ElementOrder, FeaSolution, SolverKind,
};
use crate::jsonutil::to_canonical;
use crate::kinematics::{self, JointInput, LinkInput};
use crate::study;
use crate::units;

const BEAM_L: f64 = 120.0;
const BEAM_B: f64 = 12.0;
const BEAM_H: f64 = 6.0;
const BEAM_P: f64 = 60.0;
const BEAM_E: f64 = 210_000.0;
const BEAM_NU: f64 = 0.3;

const LAME_A: f64 = 10.0;
const LAME_B: f64 = 20.0;
const LAME_P: f64 = 50.0;
const LAME_H: f64 = 2.0;

#[derive(Debug, Clone, Serialize)]
pub struct OracleRow {
    pub name: &'static str,
    pub unit: &'static str,
    pub metric: &'static str,
    pub analytical: f64,
    pub numerical: f64,
    pub error: f64,
    pub tolerance: f64,
    pub passed: bool,
    pub note: String,
}

pub fn run_oracles() -> Vec<OracleRow> {
    let mut rows = Vec::new();
    rows.extend(closed_form_rows());
    rows.extend(fea_rows());
    rows.extend(motion_rows());
    rows.push(bit_identical_row());
    rows
}

pub fn oracles_passed(rows: &[OracleRow]) -> bool {
    rows.iter().all(|row| row.passed)
}

pub fn format_oracle_table(rows: &[OracleRow]) -> String {
    let mut out = String::new();
    out.push_str(&format!(
        "{:<40} {:>16} {:>16} {:>12} {:>12} {:<4} {}\n",
        "name", "analytical", "numerical", "error", "tolerance", "met", "pass"
    ));
    for row in rows {
        out.push_str(&format!(
            "{:<40} {:>16.8} {:>16.8} {:>12.4e} {:>12.4e} {:<4} {}\n",
            row.name,
            row.analytical,
            row.numerical,
            row.error,
            row.tolerance,
            row.metric,
            if row.passed { "pass" } else { "FAIL" }
        ));
        if !row.note.is_empty() {
            out.push_str(&format!("  {}\n", row.note));
        }
    }
    let passed = rows.iter().filter(|row| row.passed).count();
    out.push_str(&format!("{passed}/{} passed\n", rows.len()));
    out
}

pub fn oracles_value() -> Value {
    let rows = run_oracles();
    json!({
        "passed": oracles_passed(&rows),
        "rows": rows,
    })
}

fn row(
    name: &'static str,
    unit: &'static str,
    metric: &'static str,
    analytical: f64,
    numerical: f64,
    tolerance: f64,
    note: impl Into<String>,
) -> OracleRow {
    let finite = analytical.is_finite() && numerical.is_finite();
    let error = if finite {
        match metric {
            "rel" => {
                if analytical.abs() > 1e-12 {
                    (numerical - analytical).abs() / analytical.abs()
                } else {
                    (numerical - analytical).abs()
                }
            }
            _ => (numerical - analytical).abs(),
        }
    } else {
        f64::MAX
    };
    OracleRow {
        name,
        unit,
        metric,
        analytical: if analytical.is_finite() {
            analytical
        } else {
            0.0
        },
        numerical: if numerical.is_finite() {
            numerical
        } else {
            0.0
        },
        error: if error.is_finite() { error } else { 0.0 },
        tolerance,
        passed: finite && error <= tolerance,
        note: note.into(),
    }
}

fn closed_form_rows() -> Vec<OracleRow> {
    let mut rows = Vec::new();
    let section = rectangular_section(10.0, 10.0, 0.0).unwrap();
    let beam = cantilever_deflection(100.0, 100.0, 200_000.0, section, 0.0).unwrap();
    rows.push(row(
        "rect_bending_deflection",
        "mm",
        "abs",
        0.2,
        beam.deflection_bending_mm,
        1e-12,
        "P L^3 / (3 E I) for 10 x 10 x 100 mm, 100 N, 200000 MPa",
    ));
    rows.push(row(
        "rect_root_bending_stress",
        "MPa",
        "abs",
        60.0,
        beam.root_bending_stress_mpa,
        1e-9,
        "P L (h/2) / I",
    ));
    let cut = kienzle_turning(800.0, 0.25, 2.0, 0.1, 0.0, 300.0, 10.0).unwrap();
    let expected = 800.0 * 0.1_f64.powf(0.75) * 2.0;
    rows.push(row(
        "kienzle_turning_force",
        "N",
        "rel",
        expected,
        cut.force_c_n,
        1e-12,
        "kc1.1 * h^(-mc) * b * h at 0 degree rake",
    ));
    let mean = slot_one_flute_mean_tangential(100.0, 2.0, 0.1).unwrap();
    let milled = altintas_milling(100.0, 0.0, 0.0, 10.0, 1, 2.0, 10.0, 0.1, 1000.0, 720).unwrap();
    rows.push(row(
        "slot_mean_tangential",
        "N",
        "rel",
        mean,
        milled.mean_tangential_n,
        1e-4,
        "one-flute slot, 720 samples, versus kt*ap*fz/pi",
    ));
    let exact = fea::lame_stress(LAME_A, LAME_B, LAME_P, LAME_A, 0.3).unwrap();
    rows.push(row(
        "lame_inner_hoop",
        "MPa",
        "abs",
        250.0 / 3.0,
        exact.sigma_theta_mpa,
        1e-9,
        "a=10, b=20, p=50, sigma_theta(a)",
    ));
    rows.push(row(
        "lame_inner_radial",
        "MPa",
        "abs",
        -50.0,
        exact.sigma_r_mpa,
        1e-9,
        "sigma_r(a) = -p",
    ));
    rows
}

fn fea_rows() -> Vec<OracleRow> {
    let mut rows = Vec::new();
    let beam = match solve_beam() {
        Ok(solved) => solved,
        Err(err) => {
            rows.push(row("t10_cantilever_tip", "mm", "rel", 1.0, 0.0, 0.0, err));
            rows.push(row(
                "t10_cantilever_sigma_xx",
                "MPa",
                "rel",
                1.0,
                0.0,
                0.0,
                "beam solve failed",
            ));
            return rows;
        }
    };
    let section = rectangular_section(BEAM_B, BEAM_H, BEAM_NU).unwrap();
    let theory = cantilever_deflection(BEAM_P, BEAM_L, BEAM_E, section, BEAM_NU).unwrap();
    let tip = fea::node_nearest(&beam.0, [BEAM_L, 0.0, 0.0]).unwrap();
    let numerical = -beam.1.displacements_mm[tip][1];
    rows.push(row(
        "t10_cantilever_tip",
        "mm",
        "rel",
        theory.deflection_mm,
        numerical,
        0.02,
        "T10 nx=12 ny=2 nz=2 versus Timoshenko, fully fixed root",
    ));
    let sigma = bending_stress_mpa(
        BEAM_P,
        BEAM_L,
        BEAM_L * 0.5,
        BEAM_H * 0.5,
        section.inertia_mm4,
    )
    .unwrap();
    let sample = fea::stress_at_point(&beam.2, &beam.1, [BEAM_L * 0.5, BEAM_H * 0.5, 0.0])
        .ok()
        .flatten();
    let fea_sigma = sample.map(|s| s.stress_mpa[0]).unwrap_or(0.0);
    rows.push(row(
        "t10_cantilever_sigma_xx",
        "MPa",
        "rel",
        sigma,
        fea_sigma,
        0.02,
        "midspan outer-fiber sigma_xx versus P (L/2) (h/2) / I",
    ));

    let lame = match solve_lame() {
        Ok(solved) => solved,
        Err(err) => {
            rows.push(row("t10_lame_hoop", "1", "abs", 0.0, 1.0, 0.0, err));
            rows.push(row(
                "t10_lame_radial",
                "1",
                "abs",
                0.0,
                1.0,
                0.0,
                "lame solve failed",
            ));
            return rows;
        }
    };
    match fea::compare_lame(&lame, LAME_A, LAME_B, LAME_P, BEAM_NU) {
        Ok(cmp) => {
            rows.push(row(
                "t10_lame_hoop",
                "1",
                "abs",
                0.0,
                cmp.worst_hoop_rel,
                0.01,
                format!(
                    "worst |FEA-Lamé|/|σθ| on {} centroids inside the wall band",
                    cmp.elements_used
                ),
            ));
            rows.push(row(
                "t10_lame_radial",
                "1",
                "abs",
                0.0,
                cmp.worst_radial_over_p,
                0.012,
                "worst |σr FEA - σr Lamé| / pressure",
            ));
        }
        Err(err) => {
            rows.push(row(
                "t10_lame_hoop",
                "1",
                "abs",
                0.0,
                1.0,
                0.0,
                err.message.clone(),
            ));
            rows.push(row(
                "t10_lame_radial",
                "1",
                "abs",
                0.0,
                1.0,
                0.0,
                err.message,
            ));
        }
    }
    rows
}

fn solve_beam() -> Result<(Vec<[f64; 3]>, FeaSolution, fea::FeaProblem), String> {
    let problem = fea::cantilever_rect_problem(
        BEAM_L,
        BEAM_B,
        BEAM_H,
        BEAM_P,
        12,
        2,
        2,
        BEAM_E,
        BEAM_NU,
        250.0,
        ElementOrder::T10,
        SolverKind::SkylineLdlt,
    )
    .map_err(|err| err.message)?;
    let solved = fea::solve_fea(&problem).map_err(|err| err.message)?;
    Ok((problem.nodes_mm.clone(), solved, problem))
}

fn solve_lame() -> Result<FeaSolution, String> {
    let problem = fea::lame_quarter_problem(
        LAME_A,
        LAME_B,
        LAME_H,
        LAME_P,
        4,
        12,
        1,
        BEAM_E,
        BEAM_NU,
        250.0,
        ElementOrder::T10,
        SolverKind::SkylineLdlt,
    )
    .map_err(|err| err.message)?;
    fea::solve_fea(&problem).map_err(|err| err.message)
}

fn motion_rows() -> Vec<OracleRow> {
    let mut rows = Vec::new();
    let crank = 30.0;
    let rod = 80.0;
    let angle_deg = 40.0;
    let closed = kinematics::crank_slider_x(crank, rod, units::deg_to_rad(angle_deg)).unwrap();
    let solved = kinematics::solve_crank_slider(crank, rod, angle_deg).unwrap();
    rows.push(row(
        "crank_slider_x",
        "mm",
        "abs",
        closed,
        solved.slider_x_mm,
        1e-9,
        "frame origin versus r cos θ + sqrt(l^2 - (r sin θ)^2)",
    ));

    let flap = collision::flap_triangle(100.0).unwrap();
    let stop = collision::box_mesh([70.0, 50.0, -10.0], [95.0, 70.0, 10.0]).unwrap();
    let hit = collision::bisect_revolute(
        &flap,
        &stop,
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        0.0,
        45.0,
        0.01,
    )
    .unwrap();
    rows.push(row(
        "revolute_contact_angle",
        "deg",
        "abs",
        30.0,
        hit.value,
        0.01,
        "100 sin θ = 50, bisection precision 0.01 deg",
    ));

    let block = collision::box_mesh([0.0, -5.0, -5.0], [10.0, 5.0, 5.0]).unwrap();
    let wall = collision::box_mesh([50.0, -5.0, -5.0], [60.0, 5.0, 5.0]).unwrap();
    let slide = collision::bisect_slider(&block, &wall, 0.0, 50.0, 0.001).unwrap();
    rows.push(row(
        "slider_contact",
        "mm",
        "abs",
        40.0,
        slide.value,
        0.001,
        "10 mm block meets the wall at x = 50",
    ));

    let gap = collision::coaxial_polygon_gap_mm(2.0, 64).unwrap();
    let inner = collision::cylinder_shell(10.0, 0.0, 20.0, 64, 2).unwrap();
    let outer = collision::cylinder_shell(12.0, 0.0, 20.0, 64, 2).unwrap();
    let rings = collision::clearance(&inner, &outer).unwrap();
    rows.push(row(
        "concentric_ring_gap",
        "mm",
        "abs",
        gap,
        rings.distance_mm,
        1e-9,
        "chord-to-chord gap Δr cos(π/n), n=64, Δr=2",
    ));

    let holder = collision::cylinder_shell(20.0, 0.0, 40.0, 32, 4).unwrap();
    let fixture = collision::box_mesh([15.0, -8.0, 10.0], [30.0, 8.0, 30.0]).unwrap();
    let clear_box = collision::box_mesh([25.0, -8.0, 10.0], [40.0, 8.0, 30.0]).unwrap();
    let clash = collision::clearance(&holder, &fixture).unwrap();
    let gap_hit = collision::clearance(&holder, &clear_box).unwrap();
    rows.push(row(
        "tool_holder_clash",
        "1",
        "abs",
        1.0,
        if clash.clash { 1.0 } else { 0.0 },
        0.0,
        "holder r=20 intersects fixture x=[15,30]",
    ));
    rows.push(row(
        "tool_holder_clearance",
        "mm",
        "abs",
        5.0,
        gap_hit.distance_mm,
        1e-8,
        "fixture starts at x=25, holder vertex at x=20",
    ));

    let limited = limit_chain();
    let tip = limited.links["flap"]
        .frame
        .transform_point([10.0, 0.0, 0.0]);
    let limit_ok = limited.limit_reached
        && (limited.links["flap"].joint.applied["angle_deg"] - 90.0).abs() < 1e-12
        && tip[0].abs() < 1e-9
        && (tip[1] - 10.0).abs() < 1e-9;
    rows.push(row(
        "limit_reached_without_clash",
        "1",
        "abs",
        1.0,
        if limit_ok { 1.0 } else { 0.0 },
        0.0,
        "command 120 deg, stop at 90 deg, tip at (0, 10, 0)",
    ));

    let crossing = crossing_clash();
    rows.push(row(
        "clash_without_limit",
        "1",
        "abs",
        1.0,
        if crossing { 1.0 } else { 0.0 },
        0.0,
        "penetrating triangles, no joint limit involved",
    ));
    rows
}

fn limit_chain() -> kinematics::ChainSolution {
    kinematics::solve_chain(&[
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
    ])
    .unwrap()
}

fn crossing_clash() -> bool {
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
    collision::clearance(&a, &b).unwrap().clash
}

fn bit_identical_row() -> OracleRow {
    let mut notes: Vec<String> = Vec::new();
    let mut ok = true;
    match (solve_beam(), solve_beam()) {
        (Ok(a), Ok(b)) => {
            if disp_bits(&a.1) != disp_bits(&b.1) {
                ok = false;
                notes.push("cantilever displacements differ".into());
            }
        }
        _ => {
            ok = false;
            notes.push("cantilever repeat failed".into());
        }
    }
    match (solve_lame(), solve_lame()) {
        (Ok(a), Ok(b)) => {
            if disp_bits(&a) != disp_bits(&b) {
                ok = false;
                notes.push("lame displacements differ".into());
            }
        }
        _ => {
            ok = false;
            notes.push("lame repeat failed".into());
        }
    }
    let inner = collision::cylinder_shell(10.0, 0.0, 20.0, 64, 2).unwrap();
    let outer = collision::cylinder_shell(12.0, 0.0, 20.0, 64, 2).unwrap();
    let c0 = collision::clearance(&inner, &outer).unwrap();
    let c1 = collision::clearance(&inner, &outer).unwrap();
    if c0.distance_mm.to_bits() != c1.distance_mm.to_bits()
        || c0.tag_a != c1.tag_a
        || c0.tag_b != c1.tag_b
    {
        ok = false;
        notes.push("clearance repeat differs".into());
    }
    let text = "{\"schema_version\":\"1.0.0\",\"study_type\":\"kinematic_clash\",\"mechanism\":{\"type\":\"crank_slider\",\"crank_mm\":30,\"rod_mm\":80,\"angle_deg\":40}}";
    if study::run_json(text) != study::run_json(text) {
        ok = false;
        notes.push("study json repeat differs".into());
    }
    let chain_a = to_canonical(&serde_json::to_value(limit_chain()).unwrap()).unwrap();
    let chain_b = to_canonical(&serde_json::to_value(limit_chain()).unwrap()).unwrap();
    if chain_a != chain_b {
        ok = false;
        notes.push("chain json repeat differs".into());
    }
    let cut_a = kienzle_turning(800.0, 0.25, 2.0, 0.1, 0.0, 300.0, 10.0).unwrap();
    let cut_b = kienzle_turning(800.0, 0.25, 2.0, 0.1, 0.0, 300.0, 10.0).unwrap();
    if cut_a.force_c_n.to_bits() != cut_b.force_c_n.to_bits() {
        ok = false;
        notes.push("kienzle repeat differs".into());
    }
    row(
        "bit_identical_repeat",
        "1",
        "abs",
        1.0,
        if ok { 1.0 } else { 0.0 },
        0.0,
        if notes.is_empty() {
            "two solves of FEA, clearance, chain, study JSON, and Kienzle match to the bit".into()
        } else {
            notes.join("; ")
        },
    )
}

fn disp_bits(solved: &FeaSolution) -> Vec<u64> {
    solved
        .displacements_mm
        .iter()
        .flat_map(|p| p.iter().copied().map(f64::to_bits))
        .collect()
}
