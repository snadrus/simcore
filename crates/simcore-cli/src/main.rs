// SPDX-License-Identifier: MIT OR Apache-2.0

//! `simcore materials | material | run | stdio | oracles`

use std::env;
use std::io::{self, BufRead, Write};
use std::process::ExitCode;

use serde_json::{json, Value};
use simcore::collision::{self, TriangleMesh};
use simcore::jsonutil::{to_canonical, to_pretty};
use simcore::material;
use simcore::oracle::{self, format_oracle_table};
use simcore::study;

fn main() -> ExitCode {
    let mut args: Vec<String> = env::args().skip(1).collect();
    let pretty = args.iter().any(|arg| arg == "--pretty");
    let as_json = args.iter().any(|arg| arg == "--json");
    args.retain(|arg| arg != "--pretty" && arg != "--json");
    match args.first().map(String::as_str) {
        Some("materials") => emit(&material_list(), pretty),
        Some("material") => match args.get(1) {
            Some(id) => match material::builtin(id) {
                Some(card) => emit(&serde_json::to_value(card).expect("material"), pretty),
                None => {
                    eprintln!("unknown material '{id}'");
                    ExitCode::from(1)
                }
            },
            None => {
                eprintln!("usage: simcore material <id>");
                ExitCode::from(2)
            }
        },
        Some("run") => cmd_run(args.get(1).map(String::as_str), pretty),
        Some("stdio") => cmd_stdio(),
        Some("oracles") => cmd_oracles(as_json),
        Some("help") | Some("--help") | Some("-h") => {
            print_help();
            ExitCode::SUCCESS
        }
        Some(other) => {
            eprintln!("unknown command '{other}'");
            print_help();
            ExitCode::from(2)
        }
        None => {
            print_help();
            ExitCode::from(2)
        }
    }
}

fn print_help() {
    eprintln!(
        "\
simcore {version} — mechanics core (mm, N, MPa)

  simcore materials [--pretty]
  simcore material <id> [--pretty]
  simcore run <study.json|-> [--pretty]
  simcore stdio
  simcore oracles [--json]
  simcore help

stdio reads one JSON-RPC 2.0 object per line and writes one response per line.
Methods: version, materials, material, run, oracles, clearance, clearance_detail, batch_clearance, shutdown.
",
        version = simcore::VERSION
    );
}

fn material_list() -> Value {
    material::materials_json_value()
}

fn emit(value: &Value, pretty: bool) -> ExitCode {
    match if pretty {
        to_pretty(value)
    } else {
        to_canonical(value)
    } {
        Ok(text) => {
            println!("{text}");
            ExitCode::SUCCESS
        }
        Err(err) => {
            eprintln!("{err}");
            ExitCode::from(1)
        }
    }
}

fn cmd_run(path: Option<&str>, pretty: bool) -> ExitCode {
    let Some(path) = path else {
        eprintln!("usage: simcore run <study.json|->");
        return ExitCode::from(2);
    };
    let text = if path == "-" {
        io::read_to_string(io::stdin()).unwrap_or_else(|err| {
            eprintln!("stdin: {err}");
            String::new()
        })
    } else {
        match std::fs::read_to_string(path) {
            Ok(text) => text,
            Err(err) => {
                eprintln!("{path}: {err}");
                return ExitCode::from(1);
            }
        }
    };
    if path == "-" && text.is_empty() {
        return ExitCode::from(1);
    }
    let body = study::run_json(&text);
    if pretty {
        match serde_json::from_str::<Value>(&body) {
            Ok(value) => return emit(&value, true),
            Err(err) => {
                eprintln!("result json: {err}");
                return ExitCode::from(1);
            }
        }
    }
    println!("{body}");
    match serde_json::from_str::<Value>(&body) {
        Ok(value) => {
            if value.get("status").and_then(Value::as_str) == Some("error") {
                ExitCode::from(1)
            } else {
                ExitCode::SUCCESS
            }
        }
        Err(_) => ExitCode::from(1),
    }
}

fn cmd_oracles(as_json: bool) -> ExitCode {
    let rows = oracle::run_oracles();
    if as_json {
        let value = json!({
            "passed": oracle::oracles_passed(&rows),
            "rows": rows,
        });
        let _ = emit(&value, false);
    } else {
        print!("{}", format_oracle_table(&rows));
    }
    if oracle::oracles_passed(&rows) {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    }
}

fn cmd_stdio() -> ExitCode {
    let stdin = io::stdin();
    let mut stdout = io::stdout();
    for line in stdin.lock().lines() {
        let line = match line {
            Ok(line) => line,
            Err(err) => {
                let _ = writeln!(
                    stdout,
                    "{}",
                    rpc_error(Value::Null, -32700, &err.to_string())
                );
                return ExitCode::from(1);
            }
        };
        if line.trim().is_empty() {
            continue;
        }
        let request: Value = match serde_json::from_str(&line) {
            Ok(value) => value,
            Err(err) => {
                let _ = writeln!(
                    stdout,
                    "{}",
                    rpc_error(Value::Null, -32700, &format!("parse: {err}"))
                );
                let _ = stdout.flush();
                continue;
            }
        };
        let id = request.get("id").cloned().unwrap_or(Value::Null);
        let method = request.get("method").and_then(Value::as_str).unwrap_or("");
        let params = request.get("params").cloned().unwrap_or(Value::Null);
        if method == "shutdown" {
            let _ = writeln!(stdout, "{}", rpc_ok(&id, json!({"shutdown": true})));
            let _ = stdout.flush();
            return ExitCode::SUCCESS;
        }
        let response = dispatch(method, &params, &id);
        let _ = writeln!(stdout, "{response}");
        let _ = stdout.flush();
    }
    ExitCode::SUCCESS
}

fn dispatch(method: &str, params: &Value, id: &Value) -> String {
    match method {
        "version" => rpc_ok(id, json!(simcore::VERSION)),
        "materials" => rpc_ok(id, material::materials_json_value()),
        "material" => {
            let Some(name) = params.get("id").and_then(Value::as_str) else {
                return rpc_error(id.clone(), -32602, "material params require string id");
            };
            match material::builtin(name) {
                Some(card) => rpc_ok(id, serde_json::to_value(card).expect("material")),
                None => rpc_error(id.clone(), -32602, &format!("unknown material '{name}'")),
            }
        }
        "run" => {
            let study_value = if params.get("study_type").is_some() {
                params.clone()
            } else if let Some(nested) = params.get("study") {
                nested.clone()
            } else if let Some(text) = params.as_str() {
                match serde_json::from_str(text) {
                    Ok(value) => value,
                    Err(err) => {
                        return rpc_error(id.clone(), -32602, &format!("study json: {err}"))
                    }
                }
            } else {
                return rpc_error(
                    id.clone(),
                    -32602,
                    "run params must be a study object, {study: ...}, or a JSON string",
                );
            };
            match serde_json::from_value::<Value>(study_value) {
                Ok(value) => match to_canonical(&study::run_value(&value)) {
                    Ok(text) => match serde_json::from_str::<Value>(&text) {
                        Ok(body) => rpc_ok(id, body),
                        Err(err) => rpc_error(id.clone(), -32603, &err.to_string()),
                    },
                    Err(err) => rpc_error(id.clone(), -32603, &err.message),
                },
                Err(err) => rpc_error(id.clone(), -32602, &err.to_string()),
            }
        }
        "oracles" => {
            let rows = oracle::run_oracles();
            rpc_ok(
                id,
                json!({
                    "passed": oracle::oracles_passed(&rows),
                    "rows": rows,
                }),
            )
        }
        "clearance" => match clearance_params(params) {
            Ok(value) => rpc_ok(id, value),
            Err(message) => rpc_error(id.clone(), -32602, &message),
        },
        "clearance_detail" => match clearance_detail_params(params) {
            Ok(value) => rpc_ok(id, value),
            Err(message) => rpc_error(id.clone(), -32602, &message),
        },
        "batch_clearance" => match batch_clearance_params(params) {
            Ok(value) => rpc_ok(id, value),
            Err(message) => rpc_error(id.clone(), -32602, &message),
        },
        "" => rpc_error(id.clone(), -32600, "method is required"),
        other => rpc_error(id.clone(), -32601, &format!("unknown method '{other}'")),
    }
}

fn clearance_params(params: &Value) -> Result<Value, String> {
    let mesh_a = mesh_field(params, "vertices_a", "triangles_a")?;
    let mesh_b = mesh_field(params, "vertices_b", "triangles_b")?;
    let hit = collision::clearance(&mesh_a, &mesh_b).map_err(|err| err.message)?;
    Ok(json!({
        "clash": hit.clash,
        "distance_mm": hit.distance_mm,
        "point_a_mm": hit.point_a_mm,
        "point_b_mm": hit.point_b_mm,
        "tag_a": hit.tag_a,
        "tag_b": hit.tag_b,
    }))
}

fn clearance_detail_params(params: &Value) -> Result<Value, String> {
    let mesh_a = mesh_field(params, "vertices_a", "triangles_a")?;
    let mesh_b = mesh_field(params, "vertices_b", "triangles_b")?;
    let hit = collision::clearance_detail(&mesh_a, &mesh_b).map_err(|err| err.message)?;
    serde_json::to_value(hit).map_err(|err| err.to_string())
}

fn batch_clearance_params(params: &Value) -> Result<Value, String> {
    let bodies: Vec<collision::BatchBody> = serde_json::from_value(
        params
            .get("bodies")
            .cloned()
            .ok_or_else(|| "bodies is required".to_string())?,
    )
    .map_err(|err| format!("bodies: {err}"))?;
    let fit = params
        .get("fit_tolerance_mm")
        .and_then(Value::as_f64)
        .unwrap_or(0.0);
    let ignore = params
        .get("ignore_smaller_than_mm")
        .and_then(Value::as_f64)
        .unwrap_or(0.0);
    let hit = collision::batch_clearance(&bodies, fit, ignore).map_err(|err| err.message)?;
    serde_json::to_value(hit).map_err(|err| err.to_string())
}

fn mesh_field(params: &Value, verts_key: &str, tris_key: &str) -> Result<TriangleMesh, String> {
    let verts = params
        .get(verts_key)
        .ok_or_else(|| format!("{verts_key} is required"))?;
    let tris = params
        .get(tris_key)
        .ok_or_else(|| format!("{tris_key} is required"))?;
    let vertices: Vec<[f64; 3]> =
        serde_json::from_value(verts.clone()).map_err(|err| format!("{verts_key}: {err}"))?;
    let triangles: Vec<[u32; 3]> =
        serde_json::from_value(tris.clone()).map_err(|err| format!("{tris_key}: {err}"))?;
    TriangleMesh::new(vertices, triangles, Vec::new()).map_err(|err| err.message)
}

fn rpc_ok(id: &Value, result: Value) -> String {
    serde_json::to_string(&json!({
        "id": id,
        "jsonrpc": "2.0",
        "result": result,
    }))
    .unwrap_or_else(|_| {
        "{\"jsonrpc\":\"2.0\",\"id\":null,\"error\":{\"code\":-32603,\"message\":\"serialize\"}}"
            .to_string()
    })
}

fn rpc_error(id: Value, code: i32, message: &str) -> String {
    serde_json::to_string(&json!({
        "error": {"code": code, "message": message},
        "id": id,
        "jsonrpc": "2.0",
    }))
    .unwrap_or_else(|_| {
        "{\"jsonrpc\":\"2.0\",\"id\":null,\"error\":{\"code\":-32603,\"message\":\"serialize\"}}"
            .to_string()
    })
}
