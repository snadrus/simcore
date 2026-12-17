# simcore

Deterministic solid-mechanics, kinematics, clash, and cutting-load core for
**SolidExpress** (C++20 / CMake) and **Millwright** (Go, WebAssembly, and a
JSON-RPC CLI). The library is `MIT OR Apache-2.0`. It does not link OCCT,
Netgen, Godot, or Jolt.

```bash
cargo test --workspace
bash scripts/verify.sh
```

`scripts/verify.sh` runs the Rust tests, the license audit, the C++20 smoke
test, `cargo check --target wasm32-unknown-unknown -p simcore-wasm`, the oracle
table, and a JSON-RPC stdio round trip.

## Units

| Quantity | Unit |
| --- | --- |
| length, clearance, displacement | mm |
| force | N |
| stress, modulus, specific cutting force | MPa = N/mm² |
| moment | N·mm |
| density on a material card | g/cm³ |
| mass | tonne = g/cm³ × 1e-9 × mm³ |
| gravity | `g = 9810` mm/s², so `F_N = mass_tonne * a_mm_s2` |
| angle on JSON and C boundaries | degree |
| power | W, `P = F_N * v_m_per_min / 60` |

## Layout

| Path | Role |
| --- | --- |
| `crates/simcore` | materials, kinematics, clash, analytical mechanics, T4/T10 FEA |
| `crates/simcore-ffi` | `libsimcore_ffi.a` and `include/simcore.h` |
| `crates/simcore-wasm` | `wasm-bindgen` exports |
| `crates/simcore-cli` | `simcore` binary |
| `materials/` | the twelve built-in cards, compiled in with `include_str` |
| `schemas/` | JSON Schema draft 2020-12 for cards and studies |
| `examples/cpp_smoke` | C++20 CMake link test |
| `examples/go_stdio` | Go JSON-RPC client |
| `examples/studies` | small study documents |

## Materials

`simcore materials` prints the registry. Polymers carry FDM `print_anisotropy`
(Z/XY stiffness and strength). Metals carry a matched Kienzle pair
(`kc1_1_mpa`, `mc`) and nominal Altintas coefficients (`kt_c`, `kr_c`, `ka_c`)
at the recommended chip load and 0° rake. `kt_c` is Kienzle `kc` at that chip
load, so the tangential models agree there. Radial and axial ratios are generic
carbide end-mill ratios, not identified coefficients. Cards are nominal
simulation defaults, not design allowables. Sources are on each card.

| id | family |
| --- | --- |
| `pla`, `petg`, `abs`, `asa`, `nylon_pa12`, `tpu_95a` | FDM polymer |
| `al_6061_t6`, `al_7075_t6`, `steel_1018`, `steel_4140`, `ss_304`, `ti_6al_4v` | CNC metal |

A `static_structural` study with `build_direction: "z"` scales modulus and both
strengths by the anisotropy ratios. That is a transformed-isotropic model, not
a fully orthotropic element. Metal cards ignore the direction.

## Studies

Every study is one JSON document. `simcore run study.json` and
`simcore_run_json` return the same envelope. Object keys are sorted.
`0` and `-0` collapse to `0`. Non-finite numbers are rejected.

```json
{
  "schema_version": "1.0.0",
  "study_type": "kinematic_clash | static_structural | cnc_cutting",
  "status": "ok | limit_reached | clash | clash+limit_reached | error",
  "limit_reached": false,
  "clash": false,
  "messages": [],
  "result": {}
}
```

A joint limit is never reported as a clash. Pair clearance is never reported
as a limit. A study that fails validation still returns an envelope with
`"status":"error"`; the C function returns `SIMCORE_OK` when that body was
produced. `SIMCORE_NULL`, `SIMCORE_UTF8`, and `SIMCORE_PANIC` mean the call
itself did not produce a body.

### `kinematic_clash`

Joints, all with limits: `revolute`, `slider`, `cylindrical`, `planar`, `ball`,
`screw` (travel = `lead_mm * angle_deg / 360`), `gear` (`angle = ratio *
driver_applied_angle`; a negative ratio is an external mesh). Frames compose
parent × joint. Sibling order is a sorted Kahn pass, so it does not depend on
map iteration.

`mechanism: { "type": "crank_slider", ... }` solves the chain and also reports
the closed form `r cos θ + sqrt(l² − (r sin θ)²)`.

Meshes named by `link` are transformed by the solved link frame before pair
clearance. The name `world` stays put. Bisection (`kind: revolute` or
`slider`) uses the stored mesh coordinates and does not set the study clash
flag. Revolute precision in the oracle is 0.01°. Slider precision is 0.001 mm.
Slider bisection translates along +X.

### `static_structural`

`model.kind` is `cantilever_rect`, `lame_cylinder`, or `mesh`. Elements are
`t4` or `t10` (10-node quadratic tetrahedra, straight-sided). The stiffness
matrix is sparse symmetric positive-definite. Solvers:

| `solver` | method |
| --- | --- |
| `skyline_ldlt` | default, pure-Rust skyline LDLᵀ after deterministic reverse Cuthill–McKee |
| `pcg_jacobi` | Jacobi-preconditioned conjugate gradient |
| `pcg_ssor` | SSOR conjugate gradient, ω = 1 (symmetric Gauss–Seidel) |

The skyline envelope is capped at 8,000,000 stored entries and returns an
error asking for `pcg_ssor` rather than switching solver silently. Outputs are
nodal displacements (mm), centroid and nodal von Mises (MPa), principal
stresses, and `min_safety_factor` (null when the peak von Mises is ~0).

faer is not a dependency. The pure-Rust skyline factorization and the two PCG
variants are the solver.

### `cnc_cutting`

`operation` is `turning` (Kienzle `kc = kc1.1 * h^(-mc) * (1 − 0.01 rake)`,
`Fc = kc * b * h`) or `milling` (straight-tooth Altintas, edge coefficients
omitted, up-milling from φ = 0). Optional `stickout_mm` deflects a circular
shank with Cowper shear. Turning uses `Fc` as the lateral load. Milling uses
the peak lateral resultant.

## Kinematics and clash

The clash solver is a median-split AABB BVH over double-precision triangles.
Split order is centroid coordinate, then triangle index, so the tree does not
depend on hash iteration. Clearance is the minimum of vertex–triangle and
edge–edge distances, with segment–triangle tests for piercing. Distance ≤ 1e-8
mm is a clash. Two coaxial regular polygonal shells of equal facet count have
chord-to-chord gap `Δr cos(π / n_theta)`, which is the exact minimum the BVH
is checked against.

## Oracles

`simcore oracles` prints this table. `cargo test --test oracles` fails if any
row fails. The T10 rows are one locked mesh, not a claim about an arbitrarily
fine mesh.

| check | analytical | numerical | error | limit |
| --- | ---: | ---: | ---: | ---: |
| rectangular bending deflection | 0.20000000 mm | 0.20000000 mm | 0 | 1e-12 abs |
| rectangular root bending stress | 60 MPa | 60 MPa | 0 | 1e-9 abs |
| Kienzle turning force | 284.52470561 N | same | 0 | 1e-12 rel |
| one-flute slot mean Ft | 6.36619772 N | 6.36621792 N | 3.17e-6 rel | 1e-4 rel |
| Lamé inner hoop | 83.33333333 MPa | same | ~1e-14 | 1e-9 abs |
| Lamé inner radial | −50 MPa | −50 MPa | 0 | 1e-9 abs |
| T10 cantilever tip vs Timoshenko | 0.76336190 mm | 0.75043318 mm | 1.69% | 2% rel |
| T10 midspan σxx | 50 MPa | 50.85084434 MPa | 1.70% | 2% rel |
| T10 Lamé hoop, worst relative | 0 | 0.00667243 | 0.667% | 1% abs |
| T10 Lamé radial / pressure | 0 | 0.00908286 | 0.908% | 1.2% abs |
| crank-slider position | 100.62244148 mm | same | 0 | 1e-9 mm |
| revolute contact | 30° | 30.00091553° | 0.000916° | 0.01° |
| slider contact | 40 mm | 39.99977112 mm | 0.000229 mm | 0.001 mm |
| concentric polygonal gap | 1.99759091 mm | same | ~1e-15 | 1e-9 mm |
| tool-holder clash and 5 mm clearance | exact | exact | 0 | exact |
| limit without clash, clash without limit | flags | flags | 0 | exact |
| bit-identical repeat | 1 | 1 | 0 | exact |

The cantilever mesh is `nx=12, ny=2, nz=2`, T10, 120 × 12 × 6 mm, 60 N,
E = 210000 MPa, ν = 0.3, root fully fixed. The Lamé mesh is a quarter cylinder
`a=10, b=20, p=50`, `nr=4, nth=12, nz=1`, T10, plane strain. Hoop and radial
samples are element centroids inset from the faceted wall faces. The bit row
solves FEA, clearance, the joint chain, study JSON, and Kienzle twice in one
process and compares bits. Cross-platform `libm` is not part of that claim.

## SolidExpress

Build the static library and point CMake at it. On Linux, pull the whole
archive so the Rust runtime is linked, then add `dl`, `pthread`, and `m`.

```bash
cargo build --release -p simcore-ffi
```

```cmake
target_include_directories(solidexpress PRIVATE /path/to/simcore/include)
if(UNIX AND NOT APPLE)
    target_link_libraries(solidexpress PRIVATE
        "-Wl,--whole-archive" /path/to/simcore/target/release/libsimcore_ffi.a
        "-Wl,--no-whole-archive"
        dl pthread m)
elseif(APPLE)
    target_link_libraries(solidexpress PRIVATE
        "-force_load" /path/to/simcore/target/release/libsimcore_ffi.a)
else()
    target_link_libraries(solidexpress PRIVATE
        /path/to/simcore/target/release/simcore_ffi.lib)
endif()
```

`include/simcore.h` is generated by cbindgen. Status codes are `SIMCORE_OK` (0),
`SIMCORE_NULL` (1), `SIMCORE_UTF8` (2), `SIMCORE_PANIC` (3), `SIMCORE_ARG` (4),
`SIMCORE_SOLVER` (5). `SimcoreBuf` is NUL-terminated; `len` excludes the NUL.
Release it with `simcore_buf_free`.

```c
int32_t simcore_version(SimcoreBuf *out);
int32_t simcore_materials_json(SimcoreBuf *out);
int32_t simcore_run_json(const char *study_json, SimcoreBuf *out);
int32_t simcore_last_error(SimcoreBuf *out);
void    simcore_buf_free(SimcoreBuf *buf);

int32_t simcore_cantilever_rect(double width_mm, double height_mm, double length_mm,
    double load_n, double youngs_mpa, double nu,
    double *deflection_mm, double *bending_mm, double *root_stress_mpa);
int32_t simcore_cantilever_circ(double diameter_mm, double length_mm, double load_n,
    double youngs_mpa, double nu,
    double *deflection_mm, double *bending_mm, double *root_stress_mpa);
int32_t simcore_lame(double inner_r_mm, double outer_r_mm, double pressure_mpa,
    double radius_mm, double nu, double *sigma_r_mpa, double *sigma_theta_mpa);
int32_t simcore_kienzle(double kc1_1_mpa, double mc, double chip_width_mm,
    double chip_thickness_mm, double rake_deg, double vc_m_per_min, double diameter_mm,
    double *force_c_n, double *power_w, double *torque_n_mm);
int32_t simcore_crank_slider_x(double crank_mm, double rod_mm, double angle_deg, double *x_mm);
int32_t simcore_mesh_clearance(
    const double *vertices_a, size_t nvert_a, const uint32_t *triangles_a, size_t ntri_a,
    const double *vertices_b, size_t nvert_b, const uint32_t *triangles_b, size_t ntri_b,
    double *distance_mm, int32_t *clash);
int32_t simcore_bisect_revolute(
    const double *vertices, size_t nvert, const uint32_t *triangles, size_t ntri,
    const double *fixed_vertices, size_t nvert_fixed,
    const uint32_t *fixed_triangles, size_t ntri_fixed,
    double origin_x, double origin_y, double origin_z,
    double axis_x, double axis_y, double axis_z,
    double clear_deg, double clash_deg, double precision_deg, double *angle_deg);
```

`examples/cpp_smoke` links this API, checks the 0.2 mm / 60 MPa cantilever, a
1.5 mm separation, a penetrating clash, and a crank-slider study at 110 mm.
`bash scripts/cpp_smoke.sh` builds and runs it. The script selects `g++` when
`c++` on the machine is a clang that cannot see libstdc++.

## Millwright

### Browser

```bash
rustup target add wasm32-unknown-unknown
cargo check -p simcore-wasm --target wasm32-unknown-unknown
# wasm-pack build crates/simcore-wasm --target web
```

Exports: `version`, `materials_json`, `run_json`, `crank_slider_x`,
`cantilever_rect_bending_mm`, `mesh_clearance_json`. `run_json` is the same
document the CLI and the C ABI accept and does not emit NaN. The numeric
helpers return NaN when the input is rejected. Packed meshes are xyz doubles
and triangle index triples.

### CLI and MCP

```text
simcore materials [--pretty]
simcore material <id> [--pretty]
simcore run <study.json|-> [--pretty]
simcore stdio
simcore oracles [--json]
```

`stdio` is one JSON-RPC 2.0 object per line and one response per line.
Methods: `version`, `materials`, `material` (`{"id":"pla"}`), `run` (the study
object, `{"study": ...}`, or a JSON string), `oracles`, `clearance`
(`vertices_a`, `triangles_a`, `vertices_b`, `triangles_b`), `shutdown`.

```bash
cd examples/go_stdio && go run . ../../target/debug/simcore
```

### CGo

CGo uses the same `simcore.h` and `libsimcore_ffi.a` as SolidExpress, with the
same Linux whole-archive link line.

## Determinism and license

JSON objects use `BTreeMap` order. Assembly, reduction, and BVH splits use
fixed index order. The oracle bit row is the reproducibility check.

`scripts/license_audit.py` walks `cargo metadata --locked`. An SPDX `OR`
expression passes when one choice is MIT, Apache-2.0, BSD-2-Clause,
BSD-3-Clause, MPL-2.0, Unicode-3.0, or Unicode-DFS-2016. `Apache-2.0 WITH
LLVM-exception` is accepted. A crate that is only available under GPL, LGPL,
AGPL, SSPL, or EUPL fails. `unicode-ident` (via serde) is the Unicode-license
exception. cbindgen is MPL-2.0.

The workspace `rust-version` is 1.85, which is what current crates.io releases
of the build tools require. The mechanics code itself stays on edition 2021.
