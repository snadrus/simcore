// SPDX-License-Identifier: MIT OR Apache-2.0

//! v0.5.0 fixtures, loads, result metrics, diagnostics, and sparse scale.

use serde_json::{json, Value};
use simcore::fea::{
    apply_fixtures, apply_loads, boundary_t4, boundary_t10, box_beam_mesh, force_sum,
    lame_quarter_mesh, mesh_volume, nodal_torque_n_mm, pin_radial_axial, promote_t10,
    slider_residual, solve_fea, FixtureSpec, LoadSpec, SolverKind,
};
use simcore::study::run_value;
use simcore::units::G_MM_S2;
use simcore::CancelToken;

fn steel_mesh_study(nodes: Vec<[f64; 3]>, t4: Vec<[u32; 4]>, t10: Vec<[u32; 10]>) -> Value {
    json!({
        "schema_version": "1.0.0",
        "study_type": "static_structural",
        "material_id": "steel_1018",
        "solver": "skyline_ldlt",
        "model": {
            "kind": "mesh",
            "nodes_mm": nodes,
            "t4": t4,
            "t10": t10,
            "constraints": [],
            "forces_n": vec![[0.0, 0.0, 0.0]; 0],
        }
    })
}

fn with_forces(mut study: Value, n: usize) -> Value {
    study["model"]["forces_n"] = json!(vec![[0.0, 0.0, 0.0]; n]);
    study
}

fn run_ok(study: &Value) -> Value {
    let out = run_value(study);
    assert_eq!(out["status"], "ok", "{}", out);
    out
}

fn shifted_box(length: f64, width: f64, height: f64, nx: usize, ny: usize, nz: usize) -> (Vec<[f64; 3]>, Vec<[u32; 4]>) {
    let mesh = box_beam_mesh(length, width, height, nx, ny, nz).unwrap();
    let nodes = mesh
        .nodes_mm
        .iter()
        .map(|p| [p[0], p[1] + height * 0.5, p[2] + width * 0.5])
        .collect();
    (nodes, mesh.tets)
}

#[test]
fn slider_oblique_plane_holds_normal_displacement() {
    let (nodes, t4) = shifted_box(20.0, 8.0, 8.0, 2, 1, 1);
    let nrm = [std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2, 0.0];
    let mut faces = Vec::new();
    for face in boundary_t4(&t4) {
        if face.iter().all(|id| nodes[*id as usize][0] <= 1e-9) {
            faces.push(face.to_vec());
        }
    }
    let mut study = with_forces(steel_mesh_study(nodes.clone(), t4.clone(), vec![]), nodes.len());
    study["model"]["fixtures"] = json!([
        {"kind": "slider", "faces": faces, "normal": nrm}
    ]);
    let tip: Vec<usize> = nodes
        .iter()
        .enumerate()
        .filter(|(_, p)| (p[0] - 20.0).abs() < 1e-9)
        .map(|(i, _)| i)
        .collect();
    // Root sliders leave in-plane rigid motion. Two world constraints on a
    // far node that is not on the slider remove the remaining translations.
    study["model"]["constraints"] = json!([
        {"node": tip[0], "dof": 1, "value_mm": 0.0},
        {"node": tip[0], "dof": 2, "value_mm": 0.0},
        {"node": tip[1], "dof": 2, "value_mm": 0.0}
    ]);
    let mut forces = vec![[0.0, 0.0, 0.0]; nodes.len()];
    for &i in &tip {
        forces[i][0] = 20.0 / tip.len() as f64;
    }
    study["model"]["forces_n"] = json!(forces);
    let out = run_ok(&study);
    let disp = out["result"]["displacements_mm"].as_array().unwrap();
    let mut max_n: f64 = 0.0;
    let mut max_tan: f64 = 0.0;
    for face in &faces {
        for id in face {
            let u = [
                disp[*id as usize][0].as_f64().unwrap(),
                disp[*id as usize][1].as_f64().unwrap(),
                disp[*id as usize][2].as_f64().unwrap(),
            ];
            max_n = max_n.max(slider_residual(u, nrm).abs());
            let tan = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
            max_tan = max_tan.max(tan);
        }
    }
    assert!(max_n < 1e-12, "slider u·n residual {max_n}");
    assert!(max_tan > 1e-8, "slider should allow tangential motion, max |u| {max_tan}");
}

#[test]
fn cylindrical_pin_holds_radial_and_axial() {
    let mesh = lame_quarter_mesh(10.0, 16.0, 4.0, 2, 6, 1).unwrap();
    let mut nodes = mesh.nodes_mm.clone();
    let t10 = promote_t10(&mut nodes, &mesh.tets);
    let mut inner = Vec::new();
    for (i, p) in nodes.iter().enumerate() {
        let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
        if (r - 10.0).abs() < 1e-6 {
            inner.push(i);
        }
    }
    let mut study = with_forces(
        steel_mesh_study(nodes.clone(), vec![], t10.clone()),
        nodes.len(),
    );
    study["solver"] = json!("pcg_ssor");
    study["model"]["fixtures"] = json!([{
        "kind": "cylindrical_pin",
        "nodes": inner,
        "origin": [0.0, 0.0, 0.0],
        "axis": [0.0, 0.0, 1.0],
        "axial": true
    }]);
    // Remove the remaining rotation and the two quarter-symmetry translations
    // by fixing one outer node tangentially through world constraints on a
    // node that is not on the pin.
    let outer = nodes
        .iter()
        .enumerate()
        .find(|(_, p)| ((p[0] * p[0] + p[1] * p[1]).sqrt() - 16.0).abs() < 1e-6 && p[1].abs() < 1e-8)
        .map(|(i, _)| i)
        .unwrap();
    study["model"]["constraints"] = json!([
        {"node": outer, "dof": 1, "value_mm": 0.0}
    ]);
    let mut forces = vec![[0.0, 0.0, 0.0]; nodes.len()];
    for (i, p) in nodes.iter().enumerate() {
        let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
        if (r - 16.0).abs() < 1e-6 {
            forces[i][1] += 2.0;
        }
    }
    study["model"]["forces_n"] = json!(forces);
    let out = run_ok(&study);
    let disp = out["result"]["displacements_mm"].as_array().unwrap();
    let mut max_r: f64 = 0.0;
    let mut max_a: f64 = 0.0;
    let mut max_t: f64 = 0.0;
    for &i in &inner {
        let u = [
            disp[i][0].as_f64().unwrap(),
            disp[i][1].as_f64().unwrap(),
            disp[i][2].as_f64().unwrap(),
        ];
        let (ur, ut, ua) = pin_radial_axial(u, nodes[i], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]).unwrap();
        max_r = max_r.max(ur.abs());
        max_a = max_a.max(ua.abs());
        max_t = max_t.max(ut.abs());
    }
    assert!(max_r < 1e-12, "pin ur {max_r}");
    assert!(max_a < 1e-12, "pin ua {max_a}");
    assert!(max_t > 1e-8, "pin should leave tangential motion, ut {max_t}");
}

#[test]
fn t6_pressure_puts_force_on_midedge_nodes() {
    let (mut nodes, t4) = shifted_box(10.0, 10.0, 10.0, 1, 1, 1);
    let t10 = promote_t10(&mut nodes, &t4);
    let mut faces = Vec::new();
    for face in boundary_t10(&t10) {
        if face[..3].iter().all(|id| (nodes[*id as usize][0] - 10.0).abs() < 1e-9) {
            faces.push(face.to_vec());
        }
    }
    assert!(!faces.is_empty());
    let mut forces = vec![[0.0; 3]; nodes.len()];
    apply_loads(
        &nodes,
        &[],
        &t10,
        &[LoadSpec::Pressure {
            faces: faces.clone(),
            pressure_mpa: 5.0,
        }],
        &vec![7.85; t10.len()],
        &mut forces,
    )
    .unwrap();
    let mut corner_force: f64 = 0.0;
    let mut mid_force: f64 = 0.0;
    for face in boundary_t10(&t10) {
        if face[..3].iter().all(|id| (nodes[*id as usize][0] - 10.0).abs() < 1e-9) {
            for id in &face[..3] {
                corner_force += forces[*id as usize][0].abs();
            }
            for id in &face[3..] {
                mid_force += forces[*id as usize][0].abs();
            }
        }
    }
    assert!(
        corner_force < 1e-9,
        "T6 uniform pressure corner force {corner_force}"
    );
    assert!(mid_force > 1.0, "T6 mid-edge force {mid_force}");
    let sum = force_sum(&forces);
    assert!((sum[0] + 5.0 * 100.0).abs() < 1e-8, "pressure resultant {sum:?}");

    let mut suction = vec![[0.0; 3]; nodes.len()];
    apply_loads(
        &nodes,
        &[],
        &t10,
        &[LoadSpec::Pressure {
            faces,
            pressure_mpa: -5.0,
        }],
        &vec![7.85; t10.len()],
        &mut suction,
    )
    .unwrap();
    let sum_s = force_sum(&suction);
    assert!((sum_s[0] - 5.0 * 100.0).abs() < 1e-8, "suction resultant {sum_s:?}");
}

#[test]
fn t6_pressure_block_is_uniaxial() {
    let (mut nodes, t4) = shifted_box(10.0, 10.0, 10.0, 1, 1, 1);
    let t10 = promote_t10(&mut nodes, &t4);
    let mut root = Vec::new();
    let mut load_faces = Vec::new();
    for (i, p) in nodes.iter().enumerate() {
        if p[0] <= 1e-9 {
            root.push(i);
        }
    }
    for face in boundary_t10(&t10) {
        if face[..3].iter().all(|id| (nodes[*id as usize][0] - 10.0).abs() < 1e-9) {
            load_faces.push(face.to_vec());
        }
    }
    let mut study = with_forces(steel_mesh_study(nodes.clone(), vec![], t10), nodes.len());
    study["model"]["fixtures"] = json!([{"kind": "fixed", "nodes": root}]);
    study["model"]["loads"] = json!([{
        "kind": "pressure",
        "faces": load_faces,
        "pressure_mpa": 10.0
    }]);
    let out = run_ok(&study);
    let sxx = out["result"]["nodal_stress_mpa"][0][0].as_f64().unwrap();
    // Compression from +X pressure is negative σxx of order 10 MPa.
    let vm = out["result"]["vm_mpa"].as_f64().unwrap();
    assert!(vm > 5.0 && vm < 20.0, "uniaxial vm {vm} sxx {sxx}");
    assert!(out["result"]["vm_p99_mpa"].as_f64().unwrap() <= vm + 1e-12);
}

#[test]
fn face_force_gravity_and_torque_equilibrium() {
    let (nodes, t4) = shifted_box(12.0, 6.0, 6.0, 2, 1, 1);
    let mut faces = Vec::new();
    for face in boundary_t4(&t4) {
        if face.iter().all(|id| (nodes[*id as usize][0] - 12.0).abs() < 1e-9) {
            faces.push(face.to_vec());
        }
    }
    let mut forces = vec![[0.0; 3]; nodes.len()];
    apply_loads(
        &nodes,
        &t4,
        &[],
        &[LoadSpec::FaceForce {
            faces: faces.clone(),
            force_n: [0.0, -30.0, 0.0],
        }],
        &vec![7.85; t4.len()],
        &mut forces,
    )
    .unwrap();
    let sum = force_sum(&forces);
    assert!((sum[1] + 30.0).abs() < 1e-10, "face_force {sum:?}");

    let mut gforces = vec![[0.0; 3]; nodes.len()];
    let rho = 7.85;
    apply_loads(
        &nodes,
        &t4,
        &[],
        &[LoadSpec::Gravity {
            acceleration_mm_s2: [0.0, 0.0, -G_MM_S2],
        }],
        &vec![rho; t4.len()],
        &mut gforces,
    )
    .unwrap();
    let vol = mesh_volume(&nodes, &t4, &[]);
    let weight = rho * 1.0e-9 * vol * G_MM_S2;
    let gsum = force_sum(&gforces);
    assert!(
        (gsum[2] + weight).abs() < 1e-10 * weight.max(1e-12),
        "gravity {} vs {}",
        gsum[2],
        -weight
    );

    let mut tforces = vec![[0.0; 3]; nodes.len()];
    apply_loads(
        &nodes,
        &t4,
        &[],
        &[LoadSpec::FaceTorque {
            faces,
            origin: [12.0, 3.0, 3.0],
            axis: [1.0, 0.0, 0.0],
            torque_n_mm: 40.0,
        }],
        &vec![rho; t4.len()],
        &mut tforces,
    )
    .unwrap();
    let torque = nodal_torque_n_mm(&nodes, &tforces, [12.0, 3.0, 3.0], [1.0, 0.0, 0.0]);
    assert!((torque - 40.0).abs() < 1e-8, "face torque {torque}");
}

#[test]
fn result_metrics_and_failure_indices() {
    let (nodes, t4) = shifted_box(8.0, 4.0, 4.0, 2, 1, 1);
    let mut constraints = Vec::new();
    let mut forces = vec![[0.0, 0.0, 0.0]; nodes.len()];
    for (i, p) in nodes.iter().enumerate() {
        if p[0] <= 1e-9 {
            for dof in 0..3 {
                constraints.push(json!({"node": i, "dof": dof, "value_mm": 0.0}));
            }
        }
        if (p[0] - 8.0).abs() < 1e-9 {
            forces[i][0] = 40.0;
        }
    }
    let mut study = steel_mesh_study(nodes.clone(), t4, vec![]);
    study["material_id"] = json!("pa_cf");
    study["print_setup"] = json!({"rot": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]});
    study["model"]["constraints"] = json!(constraints);
    study["model"]["forces_n"] = json!(forces);
    let out = run_ok(&study);
    let r = &out["result"];
    assert!(r["nodal_stress_mpa"].as_array().unwrap().len() == nodes.len());
    assert_eq!(r["nodal_stress_order"], json!(["sxx", "syy", "szz", "syz", "sxz", "sxy"]));
    let vm = r["vm_mpa"].as_f64().unwrap();
    let p99 = r["vm_p99_mpa"].as_f64().unwrap();
    assert!(p99 <= vm + 1e-12);
    assert!(r["fs_vm"].as_f64().unwrap() > 0.0);
    assert!(r["tsai_hill_index"].as_f64().unwrap() >= 0.0);
    if let Some(fs) = r["tsai_hill_fs"].as_f64() {
        let idx = r["tsai_hill_index"].as_f64().unwrap();
        assert!((fs - 1.0 / idx.sqrt()).abs() < 1e-9);
    }

    // Analytical Tsai-Hill checks on a prescribed tensor.
    let strength = simcore::fea::StrengthSet::transversely_isotropic(92.0, 47.0, 92.0);
    let uni_xy = simcore::fea::tsai_hill_index(&[50.0, 0.0, 0.0, 0.0, 0.0, 0.0], &strength);
    let uni_xy_exact = (50.0_f64 / 92.0) * (50.0 / 92.0);
    assert!((uni_xy - uni_xy_exact).abs() < 1e-12, "uniaxial XY {uni_xy}");
    let uni_z = simcore::fea::tsai_hill_index(&[0.0, 0.0, 20.0, 0.0, 0.0, 0.0], &strength);
    let uni_z_exact = (20.0_f64 / 47.0) * (20.0 / 47.0);
    assert!((uni_z - uni_z_exact).abs() < 1e-12, "uniaxial Z {uni_z}");
    let biax = simcore::fea::tsai_hill_index(&[40.0, 40.0, 0.0, 0.0, 0.0, 0.0], &strength);
    let biax_exact = (40.0_f64 / 92.0) * (40.0 / 92.0);
    assert!((biax - biax_exact).abs() < 1e-12, "biaxial {biax}");
}

#[test]
fn linear_validity_and_underconstrained_diagnostic() {
    let (nodes, t4) = shifted_box(10.0, 4.0, 4.0, 1, 1, 1);
    let mut study = with_forces(steel_mesh_study(nodes.clone(), t4.clone(), vec![]), nodes.len());
    let out = run_value(&study);
    assert_eq!(out["status"], "under_constrained", "{out}");
    assert_eq!(out["result"]["kind"], "under_constrained");
    assert!(out["messages"][0].as_str().unwrap().contains("under_constrained"));

    let mut constraints = Vec::new();
    for (i, p) in nodes.iter().enumerate() {
        if p[0] <= 1e-9 {
            for dof in 0..3 {
                constraints.push(json!({"node": i, "dof": dof, "value_mm": 0.0}));
            }
        }
    }
    study["model"]["constraints"] = json!(constraints);
    let mut forces = vec![[0.0, 0.0, 0.0]; nodes.len()];
    for (i, p) in nodes.iter().enumerate() {
        if (p[0] - 10.0).abs() < 1e-9 {
            forces[i][0] = 5.0e6;
        }
    }
    study["model"]["forces_n"] = json!(forces);
    let hot = run_ok(&study);
    assert_eq!(hot["result"]["linear_validity_warning"], true);
}

#[test]
fn sparse_pcg_matches_skyline_and_repeats() {
    let problem_sky = simcore::fea::cantilever_rect_problem(
        40.0,
        8.0,
        8.0,
        20.0,
        4,
        2,
        2,
        210_000.0,
        0.3,
        250.0,
        simcore::fea::ElementOrder::T10,
        SolverKind::SkylineLdlt,
    )
    .unwrap();
    let mut problem_sp = problem_sky.clone();
    problem_sp.solver = SolverKind::SparsePcg;
    let a = solve_fea(&problem_sky).unwrap();
    let b = solve_fea(&problem_sp).unwrap();
    let c = solve_fea(&problem_sp).unwrap();
    let mut worst: f64 = 0.0;
    for i in 0..a.displacements_mm.len() {
        for k in 0..3 {
            let scale = a.displacements_mm[i][k].abs().max(1e-9);
            worst = worst.max((a.displacements_mm[i][k] - b.displacements_mm[i][k]).abs() / scale);
            assert_eq!(
                b.displacements_mm[i][k].to_bits(),
                c.displacements_mm[i][k].to_bits()
            );
        }
    }
    assert!(worst < 1e-6, "sparse vs skyline relative {worst}");
}

#[test]
fn sparse_pcg_cancels_mid_solve() {
    let mut problem = simcore::fea::cantilever_rect_problem(
        40.0,
        8.0,
        8.0,
        20.0,
        6,
        2,
        2,
        210_000.0,
        0.3,
        250.0,
        simcore::fea::ElementOrder::T10,
        SolverKind::SparsePcg,
    )
    .unwrap();
    problem.solver = SolverKind::SparsePcg;
    simcore::fea::solve_fea_cancellable(&problem, CancelToken::never()).unwrap();
    let token = CancelToken::new();
    let worker_token = token.clone();
    let worker_problem = problem.clone();
    let worker = std::thread::spawn(move || {
        simcore::fea::solve_fea_cancellable(&worker_problem, &worker_token)
    });
    std::thread::sleep(std::time::Duration::from_millis(1));
    token.cancel();
    match worker.join().expect("sparse worker panicked") {
        Ok(_) => {
            let again = CancelToken::new();
            again.cancel();
            let err = simcore::fea::solve_fea_cancellable(&problem, &again).unwrap_err();
            assert!(err.canceled);
        }
        Err(err) => assert!(err.canceled, "{}", err.message),
    }
}

#[test]
fn forty_thousand_dof_sparse_scale() {
    // T10 box: (2*nx+1)*(2*ny+1)*(2*nz+1) nodes. 80 x 4 x 4 → 161*9*9 = 13041
    // nodes, 39123 DOF.
    let (mut nodes, t4) = shifted_box(168.0, 8.0, 8.0, 84, 4, 4);
    let t10 = promote_t10(&mut nodes, &t4);
    let ndof = nodes.len() * 3;
    assert!(ndof >= 40_000, "DOF count {ndof}");
    let mut constraints = Vec::new();
    let mut forces = vec![[0.0; 3]; nodes.len()];
    for (i, p) in nodes.iter().enumerate() {
        if p[0] <= 1e-9 {
            for dof in 0..3 {
                constraints.push(simcore::fea::Constraint {
                    node: i,
                    dof,
                    value_mm: 0.0,
                });
            }
        }
        if (p[0] - 168.0).abs() < 1e-7 {
            forces[i][1] = -0.01;
        }
    }
    let problem = simcore::fea::FeaProblem {
        nodes_mm: nodes,
        t4: Vec::new(),
        t10,
        youngs_modulus_mpa: 210_000.0,
        poissons_ratio: 0.3,
        yield_strength_mpa: 250.0,
        constraints,
        forces_n: forces,
        solver: SolverKind::SparsePcg,
        element_d: None,
        nodal_rotation: Vec::new(),
    };
    let solved = solve_fea(&problem).unwrap();
    assert!(solved.n_equations >= 40_000, "equations {}", solved.n_equations);
    assert!(
        solved.relative_residual < 1e-7,
        "residual {}",
        solved.relative_residual
    );
    assert!(solved.max_displacement_mm > 0.0);
    // Bit-identical repeat is checked on the smaller sparse/skyline agreement
    // mesh so this scale case stays inside the debug CI budget.
}

#[test]
fn invalid_fixture_and_load_inputs() {
    let (nodes, t4) = shifted_box(8.0, 4.0, 4.0, 1, 1, 1);
    let err = apply_fixtures(
        &nodes,
        &t4,
        &[],
        &[FixtureSpec::Slider {
            nodes: vec![0],
            faces: vec![],
            normal: [0.0, 0.0, 0.0],
        }],
        &[],
    )
    .unwrap_err();
    assert!(err.message.contains("non-zero"), "{}", err.message);

    let mut forces = vec![[0.0; 3]; nodes.len()];
    let err = apply_loads(
        &nodes,
        &t4,
        &[],
        &[LoadSpec::FaceForce {
            faces: vec![],
            force_n: [1.0, 0.0, 0.0],
        }],
        &vec![7.85; t4.len()],
        &mut forces,
    )
    .unwrap_err();
    assert!(err.message.contains("face"), "{}", err.message);

    let mut study = with_forces(steel_mesh_study(nodes, t4, vec![]), 24);
    study["solver"] = json!("not_a_solver");
    let out = run_value(&study);
    assert_eq!(out["status"], "error");
}

#[test]
fn auto_solver_name_is_accepted() {
    let study = json!({
        "schema_version": "1.0.0",
        "study_type": "static_structural",
        "material_id": "steel_1018",
        "solver": "auto",
        "model": {
            "kind": "cantilever_rect",
            "length_mm": 20.0,
            "width_mm": 4.0,
            "height_mm": 4.0,
            "load_n": 5.0,
            "nx": 2,
            "ny": 1,
            "nz": 1,
            "element": "t4"
        }
    });
    let out = run_ok(&study);
    assert_eq!(out["result"]["solver"], "skyline_ldlt");
}
