# simcore

**simcore** is a standalone, bit-deterministic mechanics core for programs that
need engineering numbers without taking a GPL or LGPL dependency. One Rust
library answers rigid kinematics, triangle-mesh clearance, closed-form beams
and cutting forces, and small-strain T4/T10 static FEA. Three thin crates
expose it:

- **[SolidExpress](https://github.com/solidexpress/solidexpress)** (C++20, CMake, Godot GDExtension) links `libsimcore_ffi.a` through `include/simcore.h`.
- **[Millwright](https://github.com/snadrus/millwright)** (Go and WebAssembly) calls the same studies from the browser through `wasm-bindgen`, or from Go and MCP through a JSON-RPC 2.0 stdio CLI.
- Agentic tools use the same CLI: `simcore run study.json` and `simcore stdio`.

The license is **MIT OR Apache-2.0**. `crates/simcore` is
`#![forbid(unsafe_code)]`. The crate graph does not contain OCCT, Netgen,
Godot, or Jolt. `scripts/license_audit.py` walks `cargo metadata --locked` and
fails the build on a dependency that is only available under GPL, LGPL, AGPL,
SSPL, or EUPL.

Units are millimetres, newtons, and megapascals everywhere, including the C
ABI and the JSON documents. Version `0.5.0` is a kernel with a locked oracle
suite, not a mesher and not a nonlinear production solver. The
[comparison](#how-this-compares) section states that boundary in the open.

```bash
cargo test --workspace
bash scripts/verify.sh
```

`scripts/verify.sh` runs the Rust tests, the license audit, the C++20 smoke
test, `cargo check --target wasm32-unknown-unknown -p simcore-wasm`, the oracle
table, two sample studies, and a JSON-RPC stdio round trip. CI on Ubuntu does
the same job (`.github/workflows/ci.yml`). `rust-version` is 1.85. The
mechanics crates stay on edition 2021.

## Architecture

```mermaid
flowchart LR
  subgraph callers
    SE["SolidExpress C++20"]
    MW["Millwright Go and browser"]
    AG["CLI and MCP agents"]
  end
  SE -->|simcore.h| FFI[simcore-ffi]
  MW -->|wasm-bindgen| WASM[simcore-wasm]
  MW -->|JSON-RPC stdio| CLI[simcore-cli]
  AG --> CLI
  FFI --> CORE[simcore]
  WASM --> CORE
  CLI --> CORE
  CORE --> MAT[material]
  CORE --> KIN[kinematics]
  CORE --> COL[collision BVH]
  CORE --> FEA[fea T4 and T10]
```

| Path | Role |
| --- | --- |
| `crates/simcore` | materials, kinematics, clash, analytical mechanics, T4/T10 FEA, oracles |
| `crates/simcore-ffi` | `staticlib` `libsimcore_ffi.a` and cbindgen `include/simcore.h` |
| `crates/simcore-wasm` | `wasm-bindgen` exports for `wasm32-unknown-unknown` |
| `crates/simcore-cli` | `simcore` binary |
| `materials/` | thirteen built-in cards, compiled in with `include_str` |
| `schemas/` | JSON Schema draft 2020-12 |
| `examples/cpp_smoke` | C++20 CMake link test |
| `examples/go_stdio` | Go JSON-RPC client |
| `examples/studies` | crank-slider, cantilever, and turning documents |
| `scripts/license_audit.py` | SPDX allow-list over the lockfile |
| `scripts/verify.sh` | headless verification |

JSON objects use `BTreeMap` key order. Assembly, reductions, and BVH splits
walk fixed index order. `-0.0` collapses to `0`, integer zeroes stay integers,
and a non-finite number is rejected before it can be serialized. The unsafe
surface is the FFI crate. The core, the CLI, and the WASM crate do not use
`unsafe`.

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
| angle on JSON and C boundaries | degree (radians inside the geometric kernels) |
| power | W, `P = F_N * v_m_per_min / 60` |
| torque | N·mm, `T = F_N * (D_mm / 2)` |

`SCHEMA_VERSION` is `"1.0.0"`.

## Materials

`simcore materials` prints the registry. Each card has `density_g_cm3`,
`youngs_modulus_mpa`, `poissons_ratio`, `yield_strength_mpa`,
`ultimate_strength_mpa`, and `hdt_c`. Polymers add `print_anisotropy`. Metals
add `cnc_cutting`. Sources are written on the card. These are nominal
simulation defaults, not design allowables. The canonical card schema is
`schemas/material.schema.json`.

Polymer `print_anisotropy` keeps the legacy ratio fields and also publishes
the unit-suffixed names `e_xy_mpa`, `e_z_mpa`, `sigma_t_xy_mpa`,
`sigma_t_z_mpa`, `elongation_pct`, `hdt_045_c`, `hdt_18_c`, `source`, and
`nu_assumed`. Optional transversely isotropic constants are `nu_xy`, `nu_xz`,
and `g_xz_mpa`. When those are omitted, `nu_xy = nu_xz = nu_assumed` and
`G_xz = E_xy E_z / (E_xy + E_z + 2 nu_xz E_z)`.

| id | family | what the card adds |
| --- | --- | --- |
| `pla`, `petg`, `abs`, `asa`, `nylon_pa12`, `tpu_95a`, `pa_cf` | FDM polymer | Z/XY stiffness and strength, plus the canonical `print_anisotropy` fields |
| `al_6061_t6`, `al_7075_t6`, `steel_1018`, `steel_4140`, `ss_304`, `ti_6al_4v` | CNC metal | Kienzle `kc1_1_mpa` and `mc`, plus nominal Altintas `kt_c`, `kr_c`, `ka_c` |

`pa_cf` is Bambu Lab PAHT-CF: `E_xy = 3860 MPa`, `E_z = 2180 MPa`,
`σt_xy = 92 MPa`, `σt_z = 47 MPa`, density `1.06 g/cm³`, HDT `194 °C` at
0.45 MPa. `nu_assumed = 0.39` is a documented PA12-family assumption.

A study may name a built-in id (`material_id` or `material`: `"pa_cf"`) or
pass an inline card object:

```json
{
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
}
```

An invalid custom card returns the usual study envelope with
`"status":"error"` and a message that names the missing or invalid field.

A `static_structural` study with `build_direction: "z"` scales modulus and both
strengths by those ratios. Metals ignore the direction. The scale is a
transformed-isotropic shortcut: the element itself stays isotropic. Studies
that omit `print_setup` keep this 0.3.0 path, and isotropic `static_structural`
results stay bit-identical to 0.3.0.

`print_setup` switches T4/T10 elements to transversely isotropic 6×6
elasticity. Voigt order is `[xx, yy, zz, xy, yz, zx]`, matching the existing
FEA strain layout. Local Z is the build normal. `print_setup.rot` is a
row-major 3×3 matrix or a flat 9-vector whose columns are the local print
axes in world coordinates; column 2 is the build normal. `R` must satisfy
`R^T R ≈ I` and `det(R) ≈ +1`. The world stiffness is the Bond rotation
`T_ε^T D_local T_ε`.

```json
{
  "schema_version": "1.0.0",
  "study_type": "static_structural",
  "material_id": "pa_cf",
  "print_setup": {
    "rot": [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
    "infill_fraction": 1.0,
    "infill_exponent": 1.0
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
    "element": "t10"
  }
}
```

Infill scaling is explicit in the result: `E_eff = E * phi^n`, so the 6×6
stiffness scales by `phi^n`, and `rho_eff = rho * phi`. Default `n = 1` is
linear cellular scaling. Gibson-Ashby open-cell foams use `n = 2`. Per-element
`element_infill`, `element_materials`, and `element_regions` (with a `regions`
table) assign solid shells (`phi = 1`) and sparse cores (`0 < phi <= 1`).
`examples/studies/pa_cf_shell_core_t10.json` is a rotated PA-CF shell+core T10
mesh. `kt_c` is
Kienzle `kc` at the recommended chip load and 0° rake, so the tangential models
agree there. `kr_c` and `ka_c` are `kt_c` times library ratios 0.35 and 0.20
for a generic carbide end mill. They are not coefficients identified from a
cutting test.

## Kinematics and clash

Seven joints, each with motion limits:

| joint | motion |
| --- | --- |
| `revolute` | rotation about an axis |
| `slider` | translation along an axis |
| `cylindrical` | rotation and translation on one axis |
| `planar` | two translations and one rotation in a plane |
| `ball` | three rotations plus a tilt limit |
| `screw` | travel = `lead_mm * angle_deg / 360` |
| `gear` | `angle = ratio * driver_applied_angle` (negative ratio = external mesh) |

`solve_chain` composes frames parent × joint. Sibling order is a sorted Kahn
pass. A command past a stop is clamped and reported as `limit_reached`. That
flag is independent of `clash`.

`mechanism: { "type": "crank_slider", ... }` solves the chain and also reports
the closed form `r cos θ + sqrt(l² − (r sin θ)²)`.

`study_type: "assembly"` solves a multi-body set of rigid frames. Joints keep
the same seven types. A coupler `{kind, ratio, driver, driven}` maps
`rot_to_trans` (lead screw), `rot_to_rot` (gear), or `trans_to_trans` (rack)
with an exact ratio. Distance and angle mates accept an optional target
`value` and optional `min` / `max`. The result reports body frames, remaining
DOFs, constraint residual, limit diagnostics, and `ok`,
`under_constrained`, or `over_constrained`.

Clearance is a median-split AABB BVH over double-precision triangles. The split
key is centroid coordinate, then triangle index. Distance is the minimum of
vertex–triangle and edge–edge distances, with segment–triangle tests for
piercing. Distance ≤ 1e-8 mm is a clash. `clearance_detail` also returns the
closest points, the closest triangle indices, and every clashing triangle
pair in sorted order. Batch clearance applies a rigid 4×4 (or 3×3 rotation
plus translation) to each body and classifies each pair as `clash`,
`coincident`, `fit`, or `clear`. Contact bisection (`bisect_revolute`,
`bisect_slider`, coupled `rot_to_trans` / `rot_to_rot` / `trans_to_trans`)
searches a bracket whose ends are one clear sample and one clashing sample,
down to 0.01° or 0.001 mm. Two coaxial regular polygonal shells of equal
facet count have chord-to-chord gap `Δr cos(π / n)`, which is the exact
minimum the BVH is checked against.

## Structural solver

Closed forms:

- Rectangular and circular cantilevers, Euler-Bernoulli plus Cowper shear:
  `δ = P L³ / (3 E I) + P L / (k A G)`, with
  `k = 10(1+ν)/(12+11ν)` (rectangle) and `k = 6(1+ν)/(7+6ν)` (circle).
  Root bending stress is `P L (h/2) / I`.
- Lamé thick-walled cylinder, internal pressure only:
  `σ_r(r) = a² p / (b² − a²) · (1 − b²/r²)`,
  `σ_θ(r) = a² p / (b² − a²) · (1 + b²/r²)`.
- Kienzle turning: `kc = kc1.1 · h^(−mc) · (1 − 0.01 α)`, `Fc = kc · b · h`,
  with spindle power and torque from the unit rules above.
- Straight-tooth Altintas milling (edge coefficients omitted, up-milling from
  φ = 0). A one-flute slot has closed-form mean tangential force `kt · ap · fz / π`.

`static_structural` models are `cantilever_rect`, `lame_cylinder`, or a caller
mesh. Elements are 4-node T4 or 10-node T10 (straight-sided, 4-point degree-2
quadrature). The stiffness matrix is sparse symmetric positive-definite.
Voigt strain is `[εxx, εyy, εzz, γxy, γyz, γzx]`.

| `solver` | method |
| --- | --- |
| `skyline_ldlt` / `skyline` | default. Pure-Rust skyline LDLᵀ after deterministic reverse Cuthill–McKee |
| `pcg_jacobi` | Jacobi-preconditioned conjugate gradient |
| `pcg_ssor` | SSOR conjugate gradient, ω = 1 (symmetric Gauss–Seidel) |
| `sparse_pcg` | CSR conjugate gradient with IC(0), falling back to block-Jacobi 3×3 |
| `auto` | skyline LDLᵀ when the envelope fits in 8,000,000 entries, otherwise `sparse_pcg` |

The skyline envelope is capped at 8,000,000 stored entries. `skyline_ldlt`
still returns an error past that cap. `auto` switches to the sparse solver.
`sparse_pcg` is bit-deterministic, polls `CancelToken` every eight PCG
iterations, and is the path used for 40,000+ DOF T10 meshes. Outputs keep the
0.4.0 fields and add volume-weighted nodal stress
`[sxx, syy, szz, syz, sxz, sxy]`, `vm_mpa`, `vm_p99_mpa`, principal-stress
summaries, print-frame `sigma_zz_prime_mpa`, `fs_vm`, `fs_layer`, and
`tsai_hill_index` with `tsai_hill_fs = 1 / sqrt(max_index)`. There is no
`faer` dependency.

Mesh studies accept structured `fixtures` and `loads` beside the 0.3.0
node-level `constraints` and `forces_n`:

- `fixed` clamps `(ux, uy, uz) = 0` on nodes or boundary faces.
- `slider` enforces `u · n = 0` by an exact local-frame rotation. Penalty
  springs are not used, so an oblique plane works in skyline LDLᵀ and sparse
  PCG.
- `cylindrical_pin` constrains radial `u_r = 0` and, by default, axial
  `u_a = 0` about `origin` and unit `axis`, leaving tangential rotation free.
- `pressure` integrates consistent T3/T6 traction. Positive MPa is into-face
  compression; negative is suction. T6 uniform pressure puts the force on
  mid-edge nodes.
- `face_force` distributes a total newton vector uniformly by area.
- `gravity` integrates `F = rho_eff * V * a` with `a` in mm/s², including
  shell/core `phi`.
- `face_torque` applies the linear tangential traction whose net moment
  equals the requested N·mm.

`linear_validity_warning` is true when max engineering strain exceeds 2% or
max displacement exceeds 5% of the mesh bounding-box diagonal. An
under-constrained body returns status `under_constrained` and a diagnostic
that names the free rigid modes instead of a NaN solve.

`cnc_cutting` is `turning` or `milling`. Optional `stickout_mm` deflects a
circular shank with the Cowper model. Turning loads the shank with `Fc`.
Milling loads it with the peak lateral resultant.

### Study envelope

`simcore run`, `simcore_run_json`, and the WASM `run_json` export return the
same document. Schemas live in `schemas/`.

```json
{
  "schema_version": "1.0.0",
  "study_type": "kinematic_clash | static_structural | cnc_cutting | mesh_clearance | assembly",
  "status": "ok | limit_reached | clash | clash+limit_reached | error",
  "limit_reached": false,
  "clash": false,
  "messages": [],
  "result": {}
}
```

A study that fails validation still returns `"status":"error"`. The C function
returns `SIMCORE_OK` when that body was produced. `SIMCORE_NULL`,
`SIMCORE_UTF8`, and `SIMCORE_PANIC` mean the call itself produced no body.

## Analytical oracles

`simcore oracles` prints the table. `cargo test --test oracles` fails if any
row fails. The numbers below are the measured values from
`simcore oracles --json` (19 rows, 19 passed). The T10 rows are one locked
mesh each. A finer mesh would move the error. The tolerance is the acceptance
limit for that mesh, not a general accuracy claim.

### Closed form (6)

| Check | Analytical | Numerical | Measured error | Limit |
| --- | ---: | ---: | ---: | ---: |
| Rectangular bending deflection | 0.2 mm | 0.2 mm | 0 | 1e-12 mm |
| Rectangular root bending stress | 60 MPa | 60 MPa | 0 | 1e-9 MPa |
| Kienzle turning force | 284.52470560622766 N | 284.52470560622766 N | 0 relative | 1e-12 relative |
| One-flute slot mean Ft (720 samples) | 6.366197723675814 N | 6.366217924290727 N | 3.173105170474261e-6 relative | 1e-4 relative |
| Lamé inner hoop, a=10, b=20, p=50 | 83.33333333333333 MPa | 83.33333333333334 MPa | 1.4210854715202004e-14 MPa | 1e-9 MPa |
| Lamé inner radial `σ_r(a) = −p` | −50 MPa | −50 MPa | 0 | 1e-9 MPa |

Bending case: 10 × 10 × 100 mm, 100 N, E = 200000 MPa. Kienzle case:
`kc1.1 = 800` MPa, `mc = 0.25`, `b = 2` mm, `h = 0.1` mm, 0° rake. Slot case:
`kt = 100` MPa, `ap = 2` mm, `fz = 0.1` mm, one flute, against `kt · ap · fz / π`.

### T10 FEA against those closed forms (4)

| Check | Analytical | Numerical | Measured error | Limit |
| --- | ---: | ---: | ---: | ---: |
| Cantilever tip vs Timoshenko | 0.7633619047619047 mm | 0.750433179031267 mm | 0.01693656134788407 relative | 0.02 relative |
| Midspan outer-fiber `σxx` | 50 MPa | 50.85084433920075 MPa | 0.01701688678401496 relative | 0.02 relative |
| Lamé hoop, worst \|FEA − Lamé\| / \|σθ\| | 0 | 0.0066724320445581175 | 0.0066724320445581175 | 0.01 |
| Lamé radial, worst \|Δσr\| / pressure | 0 | 0.009082858796223973 | 0.009082858796223973 | 0.012 |

On this cantilever mesh the tip is stiff by 1.693656134788407% of the
Timoshenko deflection, and the midspan sample is 1.701688678401496% above
`P (L/2) (h/2) / I`. The Lamé samples miss by 0.6672432044558118% of \|σθ\|
and 0.9082858796223973% of pressure.

Cantilever mesh: `nx=12, ny=2, nz=2`, T10, 120 × 12 × 6 mm, 60 N tip load,
E = 210000 MPa, ν = 0.3, root fully fixed, skyline LDLᵀ. Lamé mesh: quarter
cylinder `a=10`, `b=20`, `p=50` MPa, height 2 mm, `nr=4, nth=12, nz=1`, T10,
plane strain. Hoop and radial samples are the 240 element centroids that sit
inside the wall band, inset from the faceted faces.

### Motion, clash, and repeatability (9)

| Check | Analytical | Numerical | Measured error | Limit |
| --- | ---: | ---: | ---: | ---: |
| Crank-slider position, 30 mm / 80 mm / 40° | 100.62244147699313 mm | 100.62244147699313 mm | 0 | 1e-9 mm |
| Revolute flap contact, `100 sin θ = 50` | 30° | 30.00091552734375° | 0.00091552734375° | 0.01° |
| Slider contact, 10 mm block vs wall at x = 50 | 40 mm | 39.99977111816406 mm | 0.0002288818359375 mm | 0.001 mm |
| Concentric 64-gon shells, Δr = 2 mm | 1.9975909124103448 mm | 1.9975909124103421 mm | 2.6645352591003757e-15 mm | 1e-9 mm |
| Tool holder r = 20 vs fixture x = [15, 30] | clash | clash | 0 | exact |
| Same holder vs fixture starting at x = 25 | 5 mm | 5 mm | 0 | 1e-8 mm |
| Command 120°, stop at 90°, no mesh intersection | `limit_reached` | `limit_reached` | 0 | exact |
| Penetrating triangles, no joint limit | `clash` | `clash` | 0 | exact |
| Bit-identical repeat in one process | match | match | 0 | exact |

The bit row solves the cantilever, the Lamé quarter, the ring clearance, the
crank-slider study JSON, the joint chain, and the Kienzle cut twice, and
compares raw `f64` bits and canonical JSON. That claim is for one build of one
process. It does not extend to a different platform `libm`.

## Quickstart

### Rust

The mechanics crate is `crates/simcore`. It is not published to crates.io
(`publish = false`). Depend on it by path, or by git once this tree is on
GitHub:

```toml
[dependencies]
simcore = { git = "https://github.com/snadrus/simcore" }
# inside this workspace:
# simcore = { path = "crates/simcore" }
```

```rust
use simcore::fea::{cantilever_deflection, rectangular_section};
use simcore::kinematics::crank_slider_x;
use simcore::units::deg_to_rad;

fn main() {
    let section = rectangular_section(10.0, 10.0, 0.0).expect("section");
    let beam = cantilever_deflection(100.0, 100.0, 200_000.0, section, 0.0).expect("beam");
    assert!((beam.deflection_bending_mm - 0.2).abs() < 1e-12);
    assert!((beam.root_bending_stress_mpa - 60.0).abs() < 1e-9);

    let x = crank_slider_x(30.0, 80.0, deg_to_rad(0.0)).expect("slider");
    assert!((x - 110.0).abs() < 1e-12);

    let body = simcore::study::run_json(
        r#"{"schema_version":"1.0.0","study_type":"cnc_cutting","material_id":"al_6061_t6","operation":"turning","chip_width_mm":2.0,"chip_thickness_mm":0.1,"diameter_mm":10.0,"stickout_mm":40.0}"#,
    );
    println!("{body}");
}
```

`material::builtin("pla")`, `kinematics::solve_chain`, `collision::clearance`,
and `fea::solve_fea` are the direct entry points behind the study runner.

### C++20 / CMake

The root `CMakeLists.txt` builds `simcore-ffi` with Cargo and exports
`simcore::ffi`. SolidExpress can consume it with `FetchContent` or
`add_subdirectory`:

```cmake
include(FetchContent)
FetchContent_Declare(
    simcore
    GIT_REPOSITORY https://github.com/snadrus/simcore.git
    GIT_TAG v0.5.0
)
FetchContent_MakeAvailable(simcore)
target_link_libraries(solidexpress PRIVATE simcore::ffi)
```

```cmake
add_subdirectory(/path/to/simcore simcore_build)
target_link_libraries(solidexpress PRIVATE simcore::ffi)
```

`simcore::ffi` adds `include/` and the platform system libraries: `pthread`,
`dl`, and `m` on Linux; `Security` and `System` on macOS; `ws2_32`,
`userenv`, `bcrypt`, and `ntdll` on Windows. `SIMCORE_CARGO_PROFILE` defaults
to `release`.

`include/simcore.h` is generated by cbindgen (MPL-2.0, build-time only).
Status codes are `SIMCORE_OK` (0), `SIMCORE_NULL` (1), `SIMCORE_UTF8` (2),
`SIMCORE_PANIC` (3), `SIMCORE_ARG` (4), `SIMCORE_SOLVER` (5),
`SIMCORE_CANCELED` (6). `SimcoreBuf` is
NUL-terminated; `len` excludes the NUL. Release it with `simcore_buf_free`.

`SimcoreCancelToken` is an opaque, thread-safe handle. `NULL` is a no-op for
cancel, query, and free. `simcore_run_json_cancellable` with a `NULL` token
matches `simcore_run_json`. A cancelled token returns `SIMCORE_CANCELED` and
writes a JSON error envelope whose message is `canceled`.

```cpp
SimcoreCancelToken *token = simcore_cancel_token_new();
simcore_cancel_token_cancel(token);
SimcoreBuf body{};
int32_t rc = simcore_run_json_cancellable(study, token, &body);
// rc == SIMCORE_CANCELED
simcore_buf_free(&body);
simcore_cancel_token_free(token);
```

```cpp
#include "simcore.h"

#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>

int main() {
    double deflection = 0.0, bending = 0.0, stress = 0.0;
    if (simcore_cantilever_rect(10.0, 10.0, 100.0, 100.0, 200000.0, 0.0,
                                &deflection, &bending, &stress) != SIMCORE_OK) {
        return 1;
    }
    // bending == 0.2 mm, stress == 60 MPa. Shear makes deflection larger.
    if (std::abs(bending - 0.2) > 1e-9 || std::abs(stress - 60.0) > 1e-6) {
        return 1;
    }

    const double a[] = {0, 0, 0, 1, 0, 0, 0, 1, 0};
    const double b[] = {0, 0, 1.5, 1, 0, 1.5, 0, 1, 1.5};
    const std::uint32_t tri[] = {0u, 1u, 2u};
    double distance = 0.0;
    std::int32_t clash = 0;
    simcore_mesh_clearance(a, 3, tri, 1, b, 3, tri, 1, &distance, &clash);
    std::cout << "clearance " << distance << " mm, clash " << clash << "\n";

    const char *study =
        R"({"schema_version":"1.0.0","study_type":"kinematic_clash","mechanism":{"type":"crank_slider","crank_mm":30,"rod_mm":80,"angle_deg":0}})";
    SimcoreBuf body{};
    simcore_run_json(study, &body);
    std::cout << std::string(reinterpret_cast<char *>(body.data), body.len) << "\n";
    simcore_buf_free(&body);
}
```

`examples/cpp_smoke` links this API and checks the 0.2 mm / 60 MPa cantilever,
a 1.5 mm separation, a penetrating clash, and the crank-slider study at
110 mm. `bash scripts/cpp_smoke.sh` builds and runs it. The script selects
`g++` when `c++` on the machine is a clang that cannot see libstdc++.

<details>
<summary>C functions in <code>include/simcore.h</code></summary>

```c
int32_t simcore_version(SimcoreBuf *out);
int32_t simcore_materials_json(SimcoreBuf *out);
int32_t simcore_run_json(const char *study_json, SimcoreBuf *out);
int32_t simcore_run_json_cancellable(const char *study_json,
    const SimcoreCancelToken *cancel, SimcoreBuf *out);
SimcoreCancelToken *simcore_cancel_token_new(void);
void simcore_cancel_token_cancel(const SimcoreCancelToken *token);
bool simcore_cancel_token_is_canceled(const SimcoreCancelToken *token);
void simcore_cancel_token_free(SimcoreCancelToken *token);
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
int32_t simcore_mesh_clearance_detail(..., const SimcoreCancelToken *cancel, SimcoreBuf *out);
int32_t simcore_mesh_clearance_batch(const char *request_json,
    const SimcoreCancelToken *cancel, SimcoreBuf *out);
int32_t simcore_bisect_slider(..., double axis_x, double axis_y, double axis_z,
    double clear_mm, double clash_mm, double precision_mm,
    const SimcoreCancelToken *cancel, double *travel_mm);
int32_t simcore_bisect_coupled(..., const char *kind, ...,
    const SimcoreCancelToken *cancel, double *driver_value, double *driven_value);
```

`0.1.0` and `0.2.0` symbols stay in the header. A `NULL` cancel token matches
the uncancellable path.

</details>

### WebAssembly

```bash
rustup target add wasm32-unknown-unknown
cargo check -p simcore-wasm --target wasm32-unknown-unknown
# browser package, when wasm-pack is installed:
wasm-pack build crates/simcore-wasm --target web --release
```

Exports: `version`, `materials_json`, `run_json`, `crank_slider_x`,
`cantilever_rect_bending_mm`, `mesh_clearance_json`,
`mesh_clearance_detail_json`. `run_json` accepts the
same document as the CLI and the C ABI and does not emit NaN. The numeric
helpers return NaN when the input is rejected. Packed meshes are xyz doubles
and triangle index triples.

```javascript
import init, {
  version,
  run_json,
  cantilever_rect_bending_mm,
  mesh_clearance_json,
} from "./pkg/simcore_wasm.js";

await init();
console.log(version());
// Bending-only rectangular cantilever: 0.2 mm. Rejected input returns NaN.
console.log(cantilever_rect_bending_mm(10, 10, 100, 100, 200000, 0));

const study = run_json(JSON.stringify({
  schema_version: "1.0.0",
  study_type: "kinematic_clash",
  mechanism: { type: "crank_slider", crank_mm: 30, rod_mm: 80, angle_deg: 0 },
}));
console.log(study);

const clearance = mesh_clearance_json(
  new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0]),
  new Uint32Array([0, 1, 2]),
  new Float64Array([0, 0, 1.5, 1, 0, 1.5, 0, 1, 1.5]),
  new Uint32Array([0, 1, 2]),
);
console.log(clearance);
```

### Go and CLI JSON-RPC

```text
simcore materials [--pretty]
simcore material <id> [--pretty]
simcore run <study.json|-> [--pretty]
simcore stdio
simcore oracles [--json]
```

`stdio` reads one JSON-RPC 2.0 object per line and writes one response per
line. Methods: `version`, `materials`, `material` (`{"id":"pla"}`), `run` (the
study object, `{"study": ...}`, or a JSON string), `oracles`, `clearance`
(`vertices_a`, `triangles_a`, `vertices_b`, `triangles_b`),
`clearance_detail`, `batch_clearance`, `shutdown`.

```bash
cargo run -p simcore-cli -- run examples/studies/crank_slider.json
cargo run -p simcore-cli -- oracles
```

```json
{"jsonrpc":"2.0","id":1,"method":"run","params":{"schema_version":"1.0.0","study_type":"kinematic_clash","mechanism":{"type":"crank_slider","crank_mm":30,"rod_mm":80,"angle_deg":0}}}
{"jsonrpc":"2.0","id":2,"method":"shutdown"}
```

Millwright's Go side is the same pattern as `examples/go_stdio`:

```bash
cargo build -p simcore-cli
cd examples/go_stdio && go run . ../../target/debug/simcore
```

That client calls `version`, runs the crank-slider at 0° (slider at 110 mm),
and shuts the process down. CGo uses the same `simcore.h` and
`libsimcore_ffi.a` as SolidExpress, including the Linux whole-archive line.

## How this compares

License names below are the public terms of those projects. This table is an
engineering comparison, not legal advice. "Embeddable without GPL/LGPL" means
the project can be linked into a closed application under a permissive
license, which is the constraint SolidExpress and Millwright are written
against.

|  | simcore | CalculiX | Gmsh / Netgen | Jolt / Rapier | Eigen / AMGCL | ANSYS, SolidWorks Simulation, VERICUT |
| --- | --- | --- | --- | --- | --- | --- |
| License | MIT OR Apache-2.0 | GPL-2.0-or-later | Gmsh GPL-2.0-or-later. Netgen LGPL-2.1 | Jolt MIT. Rapier Apache-2.0 | Eigen MPL-2.0 for the library proper. AMGCL MIT | Proprietary |
| Link into a closed C++ or Go app without a GPL/LGPL obligation | Yes. The lockfile audit rejects GPL, LGPL, AGPL, SSPL, and EUPL. cbindgen is MPL-2.0 and is a build tool. | A static link of `ccx` carries GPL obligations onto the combined work. Keeping it a separate process is the usual boundary. | Gmsh is GPL, same boundary as CalculiX. Netgen's LGPL still obligates Netgen itself; this repository does not vendor it. | Yes. Both are permissive and are built to be embedded. | Eigen's MPL-2.0 is file-level copyleft, not GPL. AMGCL is MIT. You still write the mechanics. | No linkable kernel under these licenses. You buy a seat. |
| Bit-reproducible results | Same binary, same process: FEA displacements, clearance, joint JSON, study JSON, and Kienzle repeat to the bit. A different platform `libm` is outside that claim. | Not a published bit contract. | Mesh generators. Reproducibility is algorithmic, not a bit contract published for a solver. | Jolt can run lockstep-deterministic. Rapier documents cross-platform determinism work. Both integrate impulses, not a stiffness matrix. | A direct factorization can be reproducible if the ordering is frozen. AMG and SIMD reductions generally are not bit-identical. | Unpublished. Treat a vendor number as that vendor's. |
| One core for C++20, Go, and browser WASM | C ABI static library, JSON-RPC CLI, `wasm-bindgen`. | Native solver and input decks. | Native mesher APIs. | Jolt is C++. Rapier is Rust and ships WASM. Neither speaks this study schema. | Header-only C++. Every binding is yours. | Desktop applications and vendor APIs. |
| Built-in FDM and CNC materials | 13 cards, including PA-CF. Polymers carry Z/XY ratios and canonical `print_anisotropy` fields. Metals carry Kienzle `kc1.1`, `mc`, and nominal Altintas coefficients. Nominal defaults, not allowables. | General materials through the input deck. No FDM anisotropy or Kienzle library in the solver. | None. They mesh geometry. | Density and friction. No yield strength and no specific cutting force. | None. | Large commercial libraries. VERICUT models stock removal rather than publishing a forkable Kienzle card. |
| What it computes | 7 rigid joints with limits reported separately from clash. Triangle BVH clearance. Contact bisection to 0.01° and 0.001 mm. Beam, Lamé, Kienzle, and Altintas closed forms. Static linear T4/T10 with skyline LDLᵀ, Jacobi/SSOR PCG, or sparse IC(0) PCG, plus structured fixtures, consistent loads, and print-frame failure indices. | Static and dynamic FEA, frequency, buckling, heat, geometric and material nonlinearity, contact. Decades of production use. | Unstructured meshes, including tetrahedra. That is the gap this repository leaves open on purpose. | Real-time rigid bodies for games and robotics. | Dense and sparse linear algebra. AMGCL is the solver class for systems past a skyline envelope. | Nonlinear and thermal FEA, certified workflows, and, for VERICUT, swept stock removal plus machine simulation. |

### Current boundary

This is the honest scope of `0.5.0`. Items here are the roadmap, not silent
features.

- Callers bring a tetrahedral mesh, or use the two structured generators
  (box beam, quarter cylinder). There is no automatic unstructured tet mesher
  and no replacement for Gmsh or Netgen in this repository.
- The continuum model is small-strain linear elasticity: isotropic by default,
  and transversely isotropic when `print_setup` is present. Plasticity,
  large deformation, continuum contact, buckling, modal, and thermal analysis
  are not implemented.
- Clash is rigid triangle distance. It does not sweep a tool through stock and
  it does not parse G-code. Millwright owns the toolpath. simcore answers
  force, shank deflection, and holder/fixture clearance.
- T10 elements are straight-sided. Quadrature is the 4-point degree-2 rule.
- The skyline solver stops at 8,000,000 stored entries and returns an error
  naming `pcg_ssor`, `sparse_pcg`, or `auto`. Sparse PCG is IC(0) or
  block-Jacobi 3×3, in a fixed index order.
  It is not algebraic multigrid, and it is not a substitute for AMGCL on a
  large model.
- Assembly is single-threaded, on purpose: the reduction order is part of the
  bit contract.
- Polymer `build_direction: "z"` still scales E, Sy, and Su on the 0.3.0
  shortcut. `print_setup` is the transversely isotropic 6×6 path, including
  arbitrary print orientation and per-element shell/core `phi`.
- `kr_c` and `ka_c` are library ratios (0.35 and 0.20) times `kt_c`, not
  coefficients fit to a cutting test.

## Determinism and license

`scripts/license_audit.py` evaluates SPDX `OR`, `AND`, and `WITH` expressions.
An expression passes when one allowed choice is available: MIT, Apache-2.0,
BSD-2-Clause, BSD-3-Clause, MPL-2.0, Unicode-3.0, or Unicode-DFS-2016.
`Apache-2.0 WITH LLVM-exception` is accepted. `unicode-ident` (pulled in by
serde) is the Unicode-license exception. A crate that is only available under
GPL, LGPL, AGPL, SSPL, or EUPL fails.

The terms are `LICENSE-MIT` and `LICENSE-APACHE`. You may use the software
under either license. `NOTICE` records the dual license and the material-card
caveat.

## Development

```bash
cargo test --workspace
python3 scripts/license_audit.py
bash scripts/cpp_smoke.sh
cargo check -p simcore-wasm --target wasm32-unknown-unknown
cargo run -p simcore-cli -- oracles
```
