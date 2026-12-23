// SPDX-License-Identifier: MIT OR Apache-2.0

//! Flat C ABI. JSON studies return a body even when the study status is
//! `error`. Numeric helpers return a status code and write `simcore_last_error`.
//!
//! `SimcoreBuf` owns a NUL-terminated allocation. `len` excludes the NUL.
//! `simcore_buf_free` is the only way to release it.

use std::cell::RefCell;
use std::ffi::CStr;
use std::os::raw::c_char;
use std::panic::{self, AssertUnwindSafe};

use simcore::cancel::CancelToken;
use simcore::collision::{self, CoupledKind, TriangleMesh};
use simcore::fea::{self, cantilever_deflection, circular_section, rectangular_section};
use simcore::kinematics;
use simcore::study;
use simcore::units;

unsafe fn token_from_ptr(cancel: *const SimcoreCancelToken) -> CancelToken {
    if cancel.is_null() {
        CancelToken::never().clone()
    } else {
        (*cancel).inner.clone()
    }
}

fn status_from_error(err: &simcore::SimError) -> i32 {
    set_error(&err.message);
    if err.canceled {
        SIMCORE_CANCELED
    } else {
        SIMCORE_ARG
    }
}

thread_local! {
    static LAST_ERROR: RefCell<String> = RefCell::new(String::new());
}

pub const SIMCORE_OK: i32 = 0;
pub const SIMCORE_NULL: i32 = 1;
pub const SIMCORE_UTF8: i32 = 2;
pub const SIMCORE_PANIC: i32 = 3;
pub const SIMCORE_ARG: i32 = 4;
pub const SIMCORE_SOLVER: i32 = 5;
pub const SIMCORE_CANCELED: i32 = 6;

/// Opaque, thread-safe cancellation handle. Allocate with
/// [`simcore_cancel_token_new`] and release with [`simcore_cancel_token_free`].
pub struct SimcoreCancelToken {
    inner: CancelToken,
}

#[repr(C)]
pub struct SimcoreBuf {
    pub data: *mut u8,
    pub len: usize,
    pub cap: usize,
}

fn set_error(message: &str) {
    LAST_ERROR.with(|slot| *slot.borrow_mut() = message.to_string());
}

fn clear_error() {
    set_error("");
}

fn guard(body: impl FnOnce() -> i32) -> i32 {
    match panic::catch_unwind(AssertUnwindSafe(body)) {
        Ok(code) => code,
        Err(payload) => {
            let message = if let Some(text) = payload.downcast_ref::<&str>() {
                (*text).to_string()
            } else if let Some(text) = payload.downcast_ref::<String>() {
                text.clone()
            } else {
                "panic at the simcore FFI boundary".to_string()
            };
            set_error(&message);
            SIMCORE_PANIC
        }
    }
}

fn write_string(out: *mut SimcoreBuf, text: String) -> i32 {
    if out.is_null() {
        set_error("output buffer is null");
        return SIMCORE_NULL;
    }
    let mut bytes = text.into_bytes();
    bytes.push(0);
    let len = bytes.len() - 1;
    let cap = bytes.capacity();
    let data = bytes.as_mut_ptr();
    std::mem::forget(bytes);
    unsafe {
        *out = SimcoreBuf { data, len, cap };
    }
    clear_error();
    SIMCORE_OK
}

unsafe fn read_cstr<'a>(ptr: *const c_char) -> Result<&'a str, i32> {
    if ptr.is_null() {
        set_error("input string is null");
        return Err(SIMCORE_NULL);
    }
    match CStr::from_ptr(ptr).to_str() {
        Ok(text) => Ok(text),
        Err(_) => {
            set_error("input is not UTF-8");
            Err(SIMCORE_UTF8)
        }
    }
}

unsafe fn read_mesh(
    vertices: *const f64,
    nvert: usize,
    triangles: *const u32,
    ntri: usize,
) -> Result<TriangleMesh, i32> {
    if nvert > 0 && vertices.is_null() || ntri > 0 && triangles.is_null() {
        set_error("mesh pointer is null");
        return Err(SIMCORE_NULL);
    }
    let ncoord = match nvert.checked_mul(3) {
        Some(n) => n,
        None => {
            set_error("vertex count overflows");
            return Err(SIMCORE_ARG);
        }
    };
    let nindex = match ntri.checked_mul(3) {
        Some(n) => n,
        None => {
            set_error("triangle count overflows");
            return Err(SIMCORE_ARG);
        }
    };
    let vslice = if ncoord == 0 {
        &[]
    } else {
        std::slice::from_raw_parts(vertices, ncoord)
    };
    let tslice = if nindex == 0 {
        &[]
    } else {
        std::slice::from_raw_parts(triangles, nindex)
    };
    let mut verts = Vec::with_capacity(nvert);
    for chunk in vslice.chunks_exact(3) {
        verts.push([chunk[0], chunk[1], chunk[2]]);
    }
    let mut tris = Vec::with_capacity(ntri);
    for chunk in tslice.chunks_exact(3) {
        tris.push([chunk[0], chunk[1], chunk[2]]);
    }
    TriangleMesh::new(verts, tris, Vec::new()).map_err(|err| {
        set_error(&err.message);
        SIMCORE_ARG
    })
}

fn require_out(ptr: *mut f64, name: &str) -> Result<(), i32> {
    if ptr.is_null() {
        set_error(&format!("{name} is null"));
        Err(SIMCORE_NULL)
    } else {
        Ok(())
    }
}

/// Release a buffer produced by this library.
///
/// # Safety
/// `buf` is null or a buffer previously returned by this library and not yet freed.
#[no_mangle]
pub unsafe extern "C" fn simcore_buf_free(buf: *mut SimcoreBuf) {
    if buf.is_null() {
        return;
    }
    let slot = &mut *buf;
    if !slot.data.is_null() && slot.cap >= slot.len.saturating_add(1) {
        drop(Vec::from_raw_parts(slot.data, slot.len + 1, slot.cap));
    }
    slot.data = std::ptr::null_mut();
    slot.len = 0;
    slot.cap = 0;
}

/// Copy the thread-local error from the last numeric call. Empty after success.
///
/// # Safety
/// `out` is a valid pointer or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_last_error(out: *mut SimcoreBuf) -> i32 {
    guard(|| {
        let message = LAST_ERROR.with(|slot| slot.borrow().clone());
        write_string(out, message)
    })
}

/// Library version, NUL-terminated.
///
/// # Safety
/// `out` is a valid pointer or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_version(out: *mut SimcoreBuf) -> i32 {
    guard(|| write_string(out, simcore::VERSION.to_string()))
}

/// Built-in material cards as a JSON array.
///
/// # Safety
/// `out` is a valid pointer or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_materials_json(out: *mut SimcoreBuf) -> i32 {
    guard(|| match study::materials_json() {
        Ok(text) => write_string(out, text),
        Err(err) => {
            set_error(&err.message);
            SIMCORE_SOLVER
        }
    })
}

/// Run one study document. On success the buffer holds canonical JSON.
/// A study-level failure is still `SIMCORE_OK` with `"status":"error"` inside.
///
/// # Safety
/// `study_json` is a NUL-terminated UTF-8 string or null. `out` is valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_run_json(study_json: *const c_char, out: *mut SimcoreBuf) -> i32 {
    simcore_run_json_cancellable(study_json, std::ptr::null(), out)
}

/// Allocate a cancellation token. Free it with [`simcore_cancel_token_free`].
#[no_mangle]
pub extern "C" fn simcore_cancel_token_new() -> *mut SimcoreCancelToken {
    Box::into_raw(Box::new(SimcoreCancelToken {
        inner: CancelToken::new(),
    }))
}

/// Request cancellation. Thread-safe. No-op when `token` is null.
///
/// # Safety
/// `token` is null or a live token from [`simcore_cancel_token_new`].
#[no_mangle]
pub unsafe extern "C" fn simcore_cancel_token_cancel(token: *const SimcoreCancelToken) {
    if token.is_null() {
        return;
    }
    (*token).inner.cancel();
}

/// Return whether the token has been cancelled. Null tokens return false.
///
/// # Safety
/// `token` is null or a live token from [`simcore_cancel_token_new`].
#[no_mangle]
pub unsafe extern "C" fn simcore_cancel_token_is_canceled(
    token: *const SimcoreCancelToken,
) -> bool {
    if token.is_null() {
        return false;
    }
    (*token).inner.is_canceled()
}

/// Release a token from [`simcore_cancel_token_new`]. No-op when `token` is null.
///
/// # Safety
/// `token` is null or a token previously returned by this library and not yet freed.
#[no_mangle]
pub unsafe extern "C" fn simcore_cancel_token_free(token: *mut SimcoreCancelToken) {
    if token.is_null() {
        return;
    }
    drop(Box::from_raw(token));
}

/// Run one study. `cancel == NULL` is identical to [`simcore_run_json`].
/// A cancelled token writes the error envelope and returns `SIMCORE_CANCELED`.
///
/// # Safety
/// `study_json` is a NUL-terminated UTF-8 string or null. `cancel` is null or a
/// live token. `out` is valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_run_json_cancellable(
    study_json: *const c_char,
    cancel: *const SimcoreCancelToken,
    out: *mut SimcoreBuf,
) -> i32 {
    guard(|| {
        let text = match read_cstr(study_json) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let token = if cancel.is_null() {
            CancelToken::never().clone()
        } else {
            (*cancel).inner.clone()
        };
        let body = study::run_json_cancellable(text, &token);
        let canceled = token.is_canceled()
            && serde_json::from_str::<serde_json::Value>(&body)
                .ok()
                .is_some_and(|value| study::study_was_canceled(&value));
        let rc = write_string(out, body);
        if rc != SIMCORE_OK {
            return rc;
        }
        if canceled {
            set_error("canceled");
            SIMCORE_CANCELED
        } else {
            SIMCORE_OK
        }
    })
}

/// Rectangular Euler-Bernoulli plus Cowper shear. Bending-only deflection is separate.
///
/// # Safety
/// Output pointers are valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_cantilever_rect(
    width_mm: f64,
    height_mm: f64,
    length_mm: f64,
    load_n: f64,
    youngs_mpa: f64,
    nu: f64,
    deflection_mm: *mut f64,
    bending_mm: *mut f64,
    root_stress_mpa: *mut f64,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(deflection_mm, "deflection_mm") {
            return code;
        }
        if let Err(code) = require_out(bending_mm, "bending_mm") {
            return code;
        }
        if let Err(code) = require_out(root_stress_mpa, "root_stress_mpa") {
            return code;
        }
        let section = match rectangular_section(width_mm, height_mm, nu) {
            Ok(section) => section,
            Err(err) => {
                set_error(&err.message);
                return SIMCORE_ARG;
            }
        };
        match cantilever_deflection(load_n, length_mm, youngs_mpa, section, nu) {
            Ok(beam) => {
                *deflection_mm = beam.deflection_mm;
                *bending_mm = beam.deflection_bending_mm;
                *root_stress_mpa = beam.root_bending_stress_mpa;
                clear_error();
                SIMCORE_OK
            }
            Err(err) => {
                set_error(&err.message);
                SIMCORE_ARG
            }
        }
    })
}

/// Circular shank, same split between total and bending deflection.
///
/// # Safety
/// Output pointers are valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_cantilever_circ(
    diameter_mm: f64,
    length_mm: f64,
    load_n: f64,
    youngs_mpa: f64,
    nu: f64,
    deflection_mm: *mut f64,
    bending_mm: *mut f64,
    root_stress_mpa: *mut f64,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(deflection_mm, "deflection_mm") {
            return code;
        }
        if let Err(code) = require_out(bending_mm, "bending_mm") {
            return code;
        }
        if let Err(code) = require_out(root_stress_mpa, "root_stress_mpa") {
            return code;
        }
        let section = match circular_section(diameter_mm, nu) {
            Ok(section) => section,
            Err(err) => {
                set_error(&err.message);
                return SIMCORE_ARG;
            }
        };
        match cantilever_deflection(load_n, length_mm, youngs_mpa, section, nu) {
            Ok(beam) => {
                *deflection_mm = beam.deflection_mm;
                *bending_mm = beam.deflection_bending_mm;
                *root_stress_mpa = beam.root_bending_stress_mpa;
                clear_error();
                SIMCORE_OK
            }
            Err(err) => {
                set_error(&err.message);
                SIMCORE_ARG
            }
        }
    })
}

/// Lamé internal-pressure stresses at `radius_mm`.
///
/// # Safety
/// Output pointers are valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_lame(
    inner_r_mm: f64,
    outer_r_mm: f64,
    pressure_mpa: f64,
    radius_mm: f64,
    nu: f64,
    sigma_r_mpa: *mut f64,
    sigma_theta_mpa: *mut f64,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(sigma_r_mpa, "sigma_r_mpa") {
            return code;
        }
        if let Err(code) = require_out(sigma_theta_mpa, "sigma_theta_mpa") {
            return code;
        }
        match fea::lame_stress(inner_r_mm, outer_r_mm, pressure_mpa, radius_mm, nu) {
            Ok(stress) => {
                *sigma_r_mpa = stress.sigma_r_mpa;
                *sigma_theta_mpa = stress.sigma_theta_mpa;
                clear_error();
                SIMCORE_OK
            }
            Err(err) => {
                set_error(&err.message);
                SIMCORE_ARG
            }
        }
    })
}

/// Kienzle turning force, power, and torque.
///
/// # Safety
/// Output pointers are valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_kienzle(
    kc1_1_mpa: f64,
    mc: f64,
    chip_width_mm: f64,
    chip_thickness_mm: f64,
    rake_deg: f64,
    vc_m_per_min: f64,
    diameter_mm: f64,
    force_c_n: *mut f64,
    power_w: *mut f64,
    torque_n_mm: *mut f64,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(force_c_n, "force_c_n") {
            return code;
        }
        if let Err(code) = require_out(power_w, "power_w") {
            return code;
        }
        if let Err(code) = require_out(torque_n_mm, "torque_n_mm") {
            return code;
        }
        match fea::kienzle_turning(
            kc1_1_mpa,
            mc,
            chip_width_mm,
            chip_thickness_mm,
            rake_deg,
            vc_m_per_min,
            diameter_mm,
        ) {
            Ok(cut) => {
                *force_c_n = cut.force_c_n;
                *power_w = cut.power_w;
                *torque_n_mm = cut.torque_n_mm;
                clear_error();
                SIMCORE_OK
            }
            Err(err) => {
                set_error(&err.message);
                SIMCORE_ARG
            }
        }
    })
}

/// Closed-form slider position. `angle_deg` is the crank angle from +X.
///
/// # Safety
/// `x_mm` is valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_crank_slider_x(
    crank_mm: f64,
    rod_mm: f64,
    angle_deg: f64,
    x_mm: *mut f64,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(x_mm, "x_mm") {
            return code;
        }
        match kinematics::crank_slider_x(crank_mm, rod_mm, units::deg_to_rad(angle_deg)) {
            Ok(x) => {
                *x_mm = x;
                clear_error();
                SIMCORE_OK
            }
            Err(err) => {
                set_error(&err.message);
                SIMCORE_ARG
            }
        }
    })
}

/// Minimum distance between two triangle meshes. `clash` is 1 when the distance is at most 1e-8 mm.
///
/// Vertices are packed xyz. Triangles are packed vertex indices.
///
/// # Safety
/// Pointers are valid for the given counts, or null when the count is zero.
#[no_mangle]
pub unsafe extern "C" fn simcore_mesh_clearance(
    vertices_a: *const f64,
    nvert_a: usize,
    triangles_a: *const u32,
    ntri_a: usize,
    vertices_b: *const f64,
    nvert_b: usize,
    triangles_b: *const u32,
    ntri_b: usize,
    distance_mm: *mut f64,
    clash: *mut i32,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(distance_mm, "distance_mm") {
            return code;
        }
        if clash.is_null() {
            set_error("clash is null");
            return SIMCORE_NULL;
        }
        let mesh_a = match read_mesh(vertices_a, nvert_a, triangles_a, ntri_a) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let mesh_b = match read_mesh(vertices_b, nvert_b, triangles_b, ntri_b) {
            Ok(value) => value,
            Err(code) => return code,
        };
        match collision::clearance(&mesh_a, &mesh_b) {
            Ok(hit) => {
                *distance_mm = hit.distance_mm;
                *clash = if hit.clash { 1 } else { 0 };
                clear_error();
                SIMCORE_OK
            }
            Err(err) => {
                set_error(&err.message);
                SIMCORE_SOLVER
            }
        }
    })
}

/// Contact angle of a revolute sweep. One sample must be clear and the other clashing.
///
/// # Safety
/// Mesh pointers follow simcore_mesh_clearance. angle_deg is valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_bisect_revolute(
    vertices: *const f64,
    nvert: usize,
    triangles: *const u32,
    ntri: usize,
    fixed_vertices: *const f64,
    nvert_fixed: usize,
    fixed_triangles: *const u32,
    ntri_fixed: usize,
    origin_x: f64,
    origin_y: f64,
    origin_z: f64,
    axis_x: f64,
    axis_y: f64,
    axis_z: f64,
    clear_deg: f64,
    clash_deg: f64,
    precision_deg: f64,
    angle_deg: *mut f64,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(angle_deg, "angle_deg") {
            return code;
        }
        let moving = match read_mesh(vertices, nvert, triangles, ntri) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let fixed = match read_mesh(fixed_vertices, nvert_fixed, fixed_triangles, ntri_fixed) {
            Ok(value) => value,
            Err(code) => return code,
        };
        match collision::bisect_revolute(
            &moving,
            &fixed,
            [origin_x, origin_y, origin_z],
            [axis_x, axis_y, axis_z],
            clear_deg,
            clash_deg,
            precision_deg,
        ) {
            Ok(hit) => {
                *angle_deg = hit.value;
                clear_error();
                SIMCORE_OK
            }
            Err(err) => {
                set_error(&err.message);
                SIMCORE_ARG
            }
        }
    })
}

/// Closest-point clearance with triangle indices and clashing pairs, as JSON.
///
/// # Safety
/// Mesh pointers follow [`simcore_mesh_clearance`]. `cancel` is null or live. `out` is valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_mesh_clearance_detail(
    vertices_a: *const f64,
    nvert_a: usize,
    triangles_a: *const u32,
    ntri_a: usize,
    vertices_b: *const f64,
    nvert_b: usize,
    triangles_b: *const u32,
    ntri_b: usize,
    cancel: *const SimcoreCancelToken,
    out: *mut SimcoreBuf,
) -> i32 {
    guard(|| {
        let mesh_a = match read_mesh(vertices_a, nvert_a, triangles_a, ntri_a) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let mesh_b = match read_mesh(vertices_b, nvert_b, triangles_b, ntri_b) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let token = unsafe { token_from_ptr(cancel) };
        match collision::clearance_detail_cancellable(&mesh_a, &mesh_b, &token) {
            Ok(hit) => match serde_json::to_value(&hit)
                .map_err(|err| simcore::SimError::new(err.to_string()))
                .and_then(|value| simcore::jsonutil::to_canonical(&value))
            {
                Ok(text) => write_string(out, text),
                Err(err) => status_from_error(&err),
            },
            Err(err) => status_from_error(&err),
        }
    })
}

/// Transform-aware pairwise clearance. `request_json` is a `mesh_clearance` study or `{bodies,...}`.
///
/// # Safety
/// `request_json` is UTF-8 or null. `cancel` is null or live. `out` is valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_mesh_clearance_batch(
    request_json: *const c_char,
    cancel: *const SimcoreCancelToken,
    out: *mut SimcoreBuf,
) -> i32 {
    guard(|| {
        let text = match read_cstr(request_json) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let token = unsafe { token_from_ptr(cancel) };
        let mut value: serde_json::Value = match serde_json::from_str(text) {
            Ok(value) => value,
            Err(err) => {
                set_error(&format!("batch json: {err}"));
                return SIMCORE_ARG;
            }
        };
        if value.get("study_type").is_none() {
            value["schema_version"] = serde_json::json!("1.0.0");
            value["study_type"] = serde_json::json!("mesh_clearance");
        }
        let body = study::run_value_cancellable(&value, &token);
        let canceled = token.is_canceled() && study::study_was_canceled(&body);
        match simcore::jsonutil::to_canonical(&body) {
            Ok(text) => {
                let rc = write_string(out, text);
                if rc != SIMCORE_OK {
                    return rc;
                }
                if canceled {
                    set_error("canceled");
                    SIMCORE_CANCELED
                } else {
                    SIMCORE_OK
                }
            }
            Err(err) => status_from_error(&err),
        }
    })
}

/// Contact travel of a slider along an arbitrary axis.
///
/// # Safety
/// Mesh pointers follow [`simcore_mesh_clearance`]. `cancel` is null or live. `travel_mm` is valid or null.
#[no_mangle]
pub unsafe extern "C" fn simcore_bisect_slider(
    vertices: *const f64,
    nvert: usize,
    triangles: *const u32,
    ntri: usize,
    fixed_vertices: *const f64,
    nvert_fixed: usize,
    fixed_triangles: *const u32,
    ntri_fixed: usize,
    axis_x: f64,
    axis_y: f64,
    axis_z: f64,
    clear_mm: f64,
    clash_mm: f64,
    precision_mm: f64,
    cancel: *const SimcoreCancelToken,
    travel_mm: *mut f64,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(travel_mm, "travel_mm") {
            return code;
        }
        let moving = match read_mesh(vertices, nvert, triangles, ntri) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let fixed = match read_mesh(fixed_vertices, nvert_fixed, fixed_triangles, ntri_fixed) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let token = unsafe { token_from_ptr(cancel) };
        match collision::bisect_slider_along_cancellable(
            &moving,
            &fixed,
            [axis_x, axis_y, axis_z],
            clear_mm,
            clash_mm,
            precision_mm,
            &token,
        ) {
            Ok(hit) => {
                *travel_mm = hit.value;
                clear_error();
                SIMCORE_OK
            }
            Err(err) => status_from_error(&err),
        }
    })
}

/// Coupled sweep bisection. `kind` is `rot_to_trans`, `rot_to_rot`, or `trans_to_trans`.
///
/// # Safety
/// Mesh pointers follow [`simcore_mesh_clearance`]. `kind` is UTF-8. `cancel` is null or live.
#[no_mangle]
pub unsafe extern "C" fn simcore_bisect_coupled(
    vertices: *const f64,
    nvert: usize,
    triangles: *const u32,
    ntri: usize,
    fixed_vertices: *const f64,
    nvert_fixed: usize,
    fixed_triangles: *const u32,
    ntri_fixed: usize,
    kind: *const c_char,
    origin_x: f64,
    origin_y: f64,
    origin_z: f64,
    axis_x: f64,
    axis_y: f64,
    axis_z: f64,
    driven_origin_x: f64,
    driven_origin_y: f64,
    driven_origin_z: f64,
    driven_axis_x: f64,
    driven_axis_y: f64,
    driven_axis_z: f64,
    ratio: f64,
    clear: f64,
    clash: f64,
    precision: f64,
    cancel: *const SimcoreCancelToken,
    driver_value: *mut f64,
    driven_value: *mut f64,
) -> i32 {
    guard(|| {
        if let Err(code) = require_out(driver_value, "driver_value") {
            return code;
        }
        if let Err(code) = require_out(driven_value, "driven_value") {
            return code;
        }
        let kind_text = match read_cstr(kind) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let kind = match kind_text {
            "rot_to_trans" => CoupledKind::RotToTrans,
            "rot_to_rot" => CoupledKind::RotToRot,
            "trans_to_trans" => CoupledKind::TransToTrans,
            other => {
                set_error(&format!("unknown coupled kind '{other}'"));
                return SIMCORE_ARG;
            }
        };
        let moving = match read_mesh(vertices, nvert, triangles, ntri) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let fixed = match read_mesh(fixed_vertices, nvert_fixed, fixed_triangles, ntri_fixed) {
            Ok(value) => value,
            Err(code) => return code,
        };
        let token = unsafe { token_from_ptr(cancel) };
        match collision::bisect_coupled_cancellable(
            &moving,
            &fixed,
            kind,
            [origin_x, origin_y, origin_z],
            [axis_x, axis_y, axis_z],
            [driven_origin_x, driven_origin_y, driven_origin_z],
            [driven_axis_x, driven_axis_y, driven_axis_z],
            ratio,
            clear,
            clash,
            precision,
            &token,
        ) {
            Ok(hit) => {
                *driver_value = hit.driver_value;
                *driven_value = hit.driven_value;
                clear_error();
                SIMCORE_OK
            }
            Err(err) => status_from_error(&err),
        }
    })
}

#[cfg(test)]
mod tests {
    use std::ffi::{c_char, CString};

    use super::*;

    fn take(buf: &mut SimcoreBuf) -> String {
        assert!(!buf.data.is_null());
        let text = unsafe { CStr::from_ptr(buf.data as *const c_char) }
            .to_str()
            .unwrap()
            .to_string();
        unsafe { simcore_buf_free(buf) };
        assert!(buf.data.is_null());
        text
    }

    #[test]
    fn header_names_the_flat_api() {
        let header = include_str!("../../../include/simcore.h");
        for name in [
            "simcore_run_json",
            "simcore_run_json_cancellable",
            "simcore_cancel_token_new",
            "simcore_cancel_token_cancel",
            "simcore_cancel_token_is_canceled",
            "simcore_cancel_token_free",
            "SIMCORE_CANCELED",
            "SimcoreCancelToken",
            "simcore_materials_json",
            "simcore_cantilever_rect",
            "simcore_cantilever_circ",
            "simcore_lame",
            "simcore_kienzle",
            "simcore_crank_slider_x",
            "simcore_mesh_clearance",
            "simcore_mesh_clearance_detail",
            "simcore_mesh_clearance_batch",
            "simcore_bisect_revolute",
            "simcore_bisect_slider",
            "simcore_bisect_coupled",
            "simcore_buf_free",
            "SimcoreBuf",
        ] {
            assert!(header.contains(name), "header missing {name}");
        }
    }

    #[test]
    fn cantilever_rect_matches_the_hand_value() {
        let mut deflection = 0.0;
        let mut bending = 0.0;
        let mut stress = 0.0;
        let rc = unsafe {
            simcore_cantilever_rect(
                10.0,
                10.0,
                100.0,
                100.0,
                200_000.0,
                0.0,
                &mut deflection,
                &mut bending,
                &mut stress,
            )
        };
        assert_eq!(rc, SIMCORE_OK);
        assert!((bending - 0.2).abs() < 1e-12);
        assert!((stress - 60.0).abs() < 1e-9);
        assert!(deflection > bending);
    }

    #[test]
    fn lame_and_crank_and_meshes_round_trip() {
        let mut sigma_r = 0.0;
        let mut sigma_t = 0.0;
        let rc = unsafe { simcore_lame(10.0, 20.0, 50.0, 10.0, 0.3, &mut sigma_r, &mut sigma_t) };
        assert_eq!(rc, SIMCORE_OK);
        assert!((sigma_r + 50.0).abs() < 1e-9);
        assert!((sigma_t - 250.0 / 3.0).abs() < 1e-9);

        let mut x = 0.0;
        let rc = unsafe { simcore_crank_slider_x(30.0, 80.0, 0.0, &mut x) };
        assert_eq!(rc, SIMCORE_OK);
        assert!((x - 110.0).abs() < 1e-9);

        let va = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let ta = [0u32, 1, 2];
        let vb = [0.0, 0.0, 1.5, 1.0, 0.0, 1.5, 0.0, 1.0, 1.5];
        let mut distance = 0.0;
        let mut clash = -1;
        let rc = unsafe {
            simcore_mesh_clearance(
                va.as_ptr(),
                3,
                ta.as_ptr(),
                1,
                vb.as_ptr(),
                3,
                ta.as_ptr(),
                1,
                &mut distance,
                &mut clash,
            )
        };
        assert_eq!(rc, SIMCORE_OK);
        assert_eq!(clash, 0);
        assert!((distance - 1.5).abs() < 1e-9);

        let vc = [0.2, 0.2, -1.0, 0.2, 0.2, 1.0, 0.8, 0.2, 0.0];
        let rc = unsafe {
            simcore_mesh_clearance(
                va.as_ptr(),
                3,
                ta.as_ptr(),
                1,
                vc.as_ptr(),
                3,
                ta.as_ptr(),
                1,
                &mut distance,
                &mut clash,
            )
        };
        assert_eq!(rc, SIMCORE_OK);
        assert_eq!(clash, 1);
    }

    #[test]
    fn json_study_returns_a_body_and_frees() {
        let study = CString::new(
            r#"{"schema_version":"1.0.0","study_type":"kinematic_clash","mechanism":{"type":"crank_slider","crank_mm":30,"rod_mm":80,"angle_deg":0}}"#,
        )
        .unwrap();
        let mut buf = SimcoreBuf {
            data: std::ptr::null_mut(),
            len: 0,
            cap: 0,
        };
        let rc = unsafe { simcore_run_json(study.as_ptr(), &mut buf) };
        assert_eq!(rc, SIMCORE_OK);
        let text = take(&mut buf);
        assert!(text.contains("\"status\":\"ok\""));
        assert!(text.contains("110"));
    }

    #[test]
    fn cancel_token_null_is_safe_and_precancel_aborts() {
        unsafe {
            simcore_cancel_token_cancel(std::ptr::null());
            assert!(!simcore_cancel_token_is_canceled(std::ptr::null()));
            simcore_cancel_token_free(std::ptr::null_mut());
        }
        let token = simcore_cancel_token_new();
        assert!(!token.is_null());
        unsafe { simcore_cancel_token_cancel(token) };
        assert!(unsafe { simcore_cancel_token_is_canceled(token) });
        let study = CString::new(
            r#"{"schema_version":"1.0.0","study_type":"kinematic_clash","mechanism":{"type":"crank_slider","crank_mm":30,"rod_mm":80,"angle_deg":0}}"#,
        )
        .unwrap();
        let mut buf = SimcoreBuf {
            data: std::ptr::null_mut(),
            len: 0,
            cap: 0,
        };
        let rc = unsafe { simcore_run_json_cancellable(study.as_ptr(), token, &mut buf) };
        assert_eq!(rc, SIMCORE_CANCELED);
        let text = take(&mut buf);
        assert!(text.contains("canceled"));
        unsafe { simcore_cancel_token_free(token) };

        let mut buf = SimcoreBuf {
            data: std::ptr::null_mut(),
            len: 0,
            cap: 0,
        };
        let rc =
            unsafe { simcore_run_json_cancellable(study.as_ptr(), std::ptr::null(), &mut buf) };
        assert_eq!(rc, SIMCORE_OK);
        let text = take(&mut buf);
        assert!(text.contains("\"status\":\"ok\""));
    }

    fn bits(value: f64) -> u64 {
        value.to_bits()
    }

    #[test]
    fn v010_numeric_abi_stays_bit_deterministic() {
        let mut d1 = 0.0;
        let mut b1 = 0.0;
        let mut s1 = 0.0;
        let mut d2 = 0.0;
        let mut b2 = 0.0;
        let mut s2 = 0.0;
        unsafe {
            assert_eq!(
                simcore_cantilever_rect(
                    10.0, 10.0, 100.0, 100.0, 200_000.0, 0.3, &mut d1, &mut b1, &mut s1
                ),
                SIMCORE_OK
            );
            assert_eq!(
                simcore_cantilever_rect(
                    10.0, 10.0, 100.0, 100.0, 200_000.0, 0.3, &mut d2, &mut b2, &mut s2
                ),
                SIMCORE_OK
            );
        }
        assert_eq!(bits(d1), bits(d2));
        assert_eq!(bits(b1), bits(b2));
        assert_eq!(bits(s1), bits(s2));
        assert!((b1 - 0.2).abs() < 1e-12);
        assert!((s1 - 60.0).abs() < 1e-9);

        unsafe {
            assert_eq!(
                simcore_cantilever_circ(
                    10.0, 40.0, 50.0, 70_000.0, 0.33, &mut d1, &mut b1, &mut s1
                ),
                SIMCORE_OK
            );
            assert_eq!(
                simcore_cantilever_circ(
                    10.0, 40.0, 50.0, 70_000.0, 0.33, &mut d2, &mut b2, &mut s2
                ),
                SIMCORE_OK
            );
        }
        assert_eq!(bits(d1), bits(d2));
        assert!(d1 > b1 && s1 > 0.0);

        let mut sr1 = 0.0;
        let mut st1 = 0.0;
        let mut sr2 = 0.0;
        let mut st2 = 0.0;
        unsafe {
            assert_eq!(
                simcore_lame(10.0, 20.0, 50.0, 10.0, 0.3, &mut sr1, &mut st1),
                SIMCORE_OK
            );
            assert_eq!(
                simcore_lame(10.0, 20.0, 50.0, 10.0, 0.3, &mut sr2, &mut st2),
                SIMCORE_OK
            );
        }
        assert_eq!(bits(sr1), bits(sr2));
        assert_eq!(bits(st1), bits(st2));

        let mut fc1 = 0.0;
        let mut pw1 = 0.0;
        let mut tq1 = 0.0;
        let mut fc2 = 0.0;
        let mut pw2 = 0.0;
        let mut tq2 = 0.0;
        unsafe {
            assert_eq!(
                simcore_kienzle(
                    800.0, 0.25, 2.0, 0.1, 0.0, 300.0, 10.0, &mut fc1, &mut pw1, &mut tq1
                ),
                SIMCORE_OK
            );
            assert_eq!(
                simcore_kienzle(
                    800.0, 0.25, 2.0, 0.1, 0.0, 300.0, 10.0, &mut fc2, &mut pw2, &mut tq2
                ),
                SIMCORE_OK
            );
        }
        let expected = 800.0 * 0.1_f64.powf(-0.25) * 2.0 * 0.1;
        assert!((fc1 - expected).abs() / expected < 1e-12);
        assert_eq!(bits(fc1), bits(fc2));
        assert_eq!(bits(pw1), bits(pw2));
        assert_eq!(bits(tq1), bits(tq2));

        let mut x1 = 0.0;
        let mut x2 = 0.0;
        unsafe {
            assert_eq!(simcore_crank_slider_x(30.0, 80.0, 0.0, &mut x1), SIMCORE_OK);
            assert_eq!(simcore_crank_slider_x(30.0, 80.0, 0.0, &mut x2), SIMCORE_OK);
        }
        assert_eq!(bits(x1), bits(x2));
        assert!((x1 - 110.0).abs() < 1e-9);

        let va = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let ta = [0u32, 1, 2];
        let vb = [0.0, 0.0, 1.5, 1.0, 0.0, 1.5, 0.0, 1.0, 1.5];
        let mut dist1 = 0.0;
        let mut dist2 = 0.0;
        let mut clash1 = -1;
        let mut clash2 = -1;
        unsafe {
            assert_eq!(
                simcore_mesh_clearance(
                    va.as_ptr(),
                    3,
                    ta.as_ptr(),
                    1,
                    vb.as_ptr(),
                    3,
                    ta.as_ptr(),
                    1,
                    &mut dist1,
                    &mut clash1
                ),
                SIMCORE_OK
            );
            assert_eq!(
                simcore_mesh_clearance(
                    va.as_ptr(),
                    3,
                    ta.as_ptr(),
                    1,
                    vb.as_ptr(),
                    3,
                    ta.as_ptr(),
                    1,
                    &mut dist2,
                    &mut clash2
                ),
                SIMCORE_OK
            );
        }
        assert_eq!(bits(dist1), bits(dist2));
        assert_eq!(clash1, clash2);
        assert!((dist1 - 1.5).abs() < 1e-9);

        let flap_v = [0.0, 0.0, -1.0, 0.0, 0.0, 1.0, 100.0, 0.0, 0.0];
        let flap_t = [0u32, 1, 2];
        let stop_v = [
            70.0, 50.0, -10.0, 95.0, 50.0, -10.0, 95.0, 70.0, -10.0, 70.0, 70.0, -10.0, 70.0, 50.0,
            10.0, 95.0, 50.0, 10.0, 95.0, 70.0, 10.0, 70.0, 70.0, 10.0,
        ];
        let stop_t = [
            0u32, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 3, 6, 2, 3, 7, 6, 0, 7, 3, 0,
            4, 7, 1, 2, 6, 1, 6, 5,
        ];
        let mut ang1 = 0.0;
        let mut ang2 = 0.0;
        unsafe {
            assert_eq!(
                simcore_bisect_revolute(
                    flap_v.as_ptr(),
                    3,
                    flap_t.as_ptr(),
                    1,
                    stop_v.as_ptr(),
                    8,
                    stop_t.as_ptr(),
                    12,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    1.0,
                    0.0,
                    45.0,
                    0.01,
                    &mut ang1
                ),
                SIMCORE_OK
            );
            assert_eq!(
                simcore_bisect_revolute(
                    flap_v.as_ptr(),
                    3,
                    flap_t.as_ptr(),
                    1,
                    stop_v.as_ptr(),
                    8,
                    stop_t.as_ptr(),
                    12,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    1.0,
                    0.0,
                    45.0,
                    0.01,
                    &mut ang2
                ),
                SIMCORE_OK
            );
        }
        assert_eq!(bits(ang1), bits(ang2));
        assert!((ang1 - 30.0).abs() <= 0.01, "angle {ang1}");

        let mut mats1 = SimcoreBuf {
            data: std::ptr::null_mut(),
            len: 0,
            cap: 0,
        };
        let mut mats2 = SimcoreBuf {
            data: std::ptr::null_mut(),
            len: 0,
            cap: 0,
        };
        unsafe {
            assert_eq!(simcore_materials_json(&mut mats1), SIMCORE_OK);
            assert_eq!(simcore_materials_json(&mut mats2), SIMCORE_OK);
        }
        let a = take(&mut mats1);
        let b = take(&mut mats2);
        assert_eq!(a, b);
        assert!(a.contains("\"id\":\"pa_cf\""));

        let study = CString::new(
            r#"{"schema_version":"1.0.0","study_type":"kinematic_clash","mechanism":{"type":"crank_slider","crank_mm":30,"rod_mm":80,"angle_deg":0}}"#,
        )
        .unwrap();
        let mut body1 = SimcoreBuf {
            data: std::ptr::null_mut(),
            len: 0,
            cap: 0,
        };
        let mut body2 = SimcoreBuf {
            data: std::ptr::null_mut(),
            len: 0,
            cap: 0,
        };
        unsafe {
            assert_eq!(simcore_run_json(study.as_ptr(), &mut body1), SIMCORE_OK);
            assert_eq!(simcore_run_json(study.as_ptr(), &mut body2), SIMCORE_OK);
        }
        assert_eq!(take(&mut body1), take(&mut body2));
    }

    #[test]
    fn cancel_token_reuse_and_threaded_mid_solve_abort() {
        unsafe {
            simcore_cancel_token_free(std::ptr::null_mut());
            simcore_cancel_token_cancel(std::ptr::null());
        }
        let token = simcore_cancel_token_new();
        unsafe {
            simcore_cancel_token_cancel(token);
            simcore_cancel_token_cancel(token);
            assert!(simcore_cancel_token_is_canceled(token));
        }

        let study = CString::new(
            r#"{"schema_version":"1.0.0","study_type":"static_structural","material_id":"steel_1018","solver":"skyline_ldlt","model":{"kind":"cantilever_rect","length_mm":80.0,"width_mm":10.0,"height_mm":10.0,"load_n":40.0,"nx":8,"ny":3,"nz":3,"element":"t10"}}"#,
        )
        .unwrap();

        let mut canceled = false;
        for _ in 0..4 {
            let live = simcore_cancel_token_new();
            let token_addr = live as usize;
            let study_ptr = study.as_ptr() as usize;
            let worker = std::thread::spawn(move || {
                let mut buf = SimcoreBuf {
                    data: std::ptr::null_mut(),
                    len: 0,
                    cap: 0,
                };
                let rc = unsafe {
                    simcore_run_json_cancellable(
                        study_ptr as *const c_char,
                        token_addr as *const SimcoreCancelToken,
                        &mut buf,
                    )
                };
                let text = if buf.data.is_null() {
                    String::new()
                } else {
                    take(&mut buf)
                };
                (rc, text)
            });
            std::thread::sleep(std::time::Duration::from_millis(2));
            unsafe { simcore_cancel_token_cancel(live) };
            let (rc, text) = worker.join().expect("FFI worker panicked");
            unsafe { simcore_cancel_token_free(live) };
            if rc == SIMCORE_CANCELED {
                assert!(text.contains("canceled"), "{text}");
                canceled = true;
                break;
            }
            assert_eq!(rc, SIMCORE_OK, "{text}");
        }
        assert!(
            canceled,
            "threaded cancel never landed during the FEA study"
        );

        unsafe { simcore_cancel_token_free(token) };
        let fresh = simcore_cancel_token_new();
        assert!(!unsafe { simcore_cancel_token_is_canceled(fresh) });
        unsafe { simcore_cancel_token_free(fresh) };
    }

    #[test]
    fn v030_clearance_detail_slider_and_coupled_abi() {
        let va = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let ta = [0u32, 1, 2];
        let vb = [0.0, 0.0, 1.5, 1.0, 0.0, 1.5, 0.0, 1.0, 1.5];
        let mut buf = SimcoreBuf {
            data: std::ptr::null_mut(),
            len: 0,
            cap: 0,
        };
        let rc = unsafe {
            simcore_mesh_clearance_detail(
                va.as_ptr(),
                3,
                ta.as_ptr(),
                1,
                vb.as_ptr(),
                3,
                ta.as_ptr(),
                1,
                std::ptr::null(),
                &mut buf,
            )
        };
        assert_eq!(rc, SIMCORE_OK);
        let text = take(&mut buf);
        assert!(text.contains("\"tri_a\":0"));
        assert!(text.contains("\"distance_mm\":1.5"));

        let block_v = [
            0.0, -5.0, -5.0, 10.0, -5.0, -5.0, 10.0, 5.0, -5.0, 0.0, 5.0, -5.0, 0.0, -5.0, 5.0,
            10.0, -5.0, 5.0, 10.0, 5.0, 5.0, 0.0, 5.0, 5.0,
        ];
        let wall_v = [
            50.0, -5.0, -5.0, 60.0, -5.0, -5.0, 60.0, 5.0, -5.0, 50.0, 5.0, -5.0, 50.0, -5.0, 5.0,
            60.0, -5.0, 5.0, 60.0, 5.0, 5.0, 50.0, 5.0, 5.0,
        ];
        let box_t = [
            0u32, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 3, 6, 2, 3, 7, 6, 0, 7, 3, 0,
            4, 7, 1, 2, 6, 1, 6, 5,
        ];
        let mut travel = 0.0;
        let rc = unsafe {
            simcore_bisect_slider(
                block_v.as_ptr(),
                8,
                box_t.as_ptr(),
                12,
                wall_v.as_ptr(),
                8,
                box_t.as_ptr(),
                12,
                1.0,
                0.0,
                0.0,
                0.0,
                50.0,
                0.001,
                std::ptr::null(),
                &mut travel,
            )
        };
        assert_eq!(rc, SIMCORE_OK);
        assert!((travel - 40.0).abs() <= 0.001, "travel {travel}");

        let kind = CString::new("rot_to_rot").unwrap();
        let flap_v = [0.0, 0.0, -1.0, 0.0, 0.0, 1.0, 100.0, 0.0, 0.0];
        let flap_t = [0u32, 1, 2];
        let stop_v = [
            70.0, 50.0, -10.0, 95.0, 50.0, -10.0, 95.0, 70.0, -10.0, 70.0, 70.0, -10.0, 70.0, 50.0,
            10.0, 95.0, 50.0, 10.0, 95.0, 70.0, 10.0, 70.0, 70.0, 10.0,
        ];
        let mut driver = 0.0;
        let mut driven = 0.0;
        let rc = unsafe {
            simcore_bisect_coupled(
                flap_v.as_ptr(),
                3,
                flap_t.as_ptr(),
                1,
                stop_v.as_ptr(),
                8,
                box_t.as_ptr(),
                12,
                kind.as_ptr(),
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                1.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                1.0,
                1.0,
                0.0,
                45.0,
                0.01,
                std::ptr::null(),
                &mut driver,
                &mut driven,
            )
        };
        assert_eq!(rc, SIMCORE_OK);
        assert!((driver - 30.0).abs() <= 0.01, "driver {driver}");

        let token = simcore_cancel_token_new();
        unsafe { simcore_cancel_token_cancel(token) };
        let mut travel = 0.0;
        let rc = unsafe {
            simcore_bisect_slider(
                block_v.as_ptr(),
                8,
                box_t.as_ptr(),
                12,
                wall_v.as_ptr(),
                8,
                box_t.as_ptr(),
                12,
                1.0,
                0.0,
                0.0,
                0.0,
                50.0,
                0.001,
                token,
                &mut travel,
            )
        };
        assert_eq!(rc, SIMCORE_CANCELED);
        unsafe { simcore_cancel_token_free(token) };
    }
}
