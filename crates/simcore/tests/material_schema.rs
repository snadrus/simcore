// SPDX-License-Identifier: MIT OR Apache-2.0

//! Built-in cards must satisfy schemas/material.schema.json and the runtime loader.

use std::fs;
use std::path::{Path, PathBuf};

use serde_json::Value;
use simcore::material::{load_material_json, MaterialCategory};

fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn load_json(path: &Path) -> Value {
    let text = fs::read_to_string(path).unwrap_or_else(|err| panic!("{}: {err}", path.display()));
    serde_json::from_str(&text).unwrap_or_else(|err| panic!("{}: {err}", path.display()))
}

fn as_object<'a>(value: &'a Value, label: &str) -> &'a serde_json::Map<String, Value> {
    value
        .as_object()
        .unwrap_or_else(|| panic!("{label} must be a JSON object"))
}

fn require_string(obj: &serde_json::Map<String, Value>, key: &str, label: &str) -> String {
    obj.get(key)
        .and_then(Value::as_str)
        .unwrap_or_else(|| panic!("{label}.{key} must be a string"))
        .to_string()
}

fn require_number(obj: &serde_json::Map<String, Value>, key: &str, label: &str) -> f64 {
    obj.get(key)
        .and_then(Value::as_f64)
        .unwrap_or_else(|| panic!("{label}.{key} must be a number"))
}

fn check_positive(value: f64, label: &str) {
    assert!(
        value.is_finite() && value > 0.0,
        "{label} must be > 0, got {value}"
    );
}

fn check_nu(value: f64, label: &str) {
    assert!(
        value.is_finite() && value > -1.0 && value < 0.5,
        "{label} must lie in (-1, 0.5), got {value}"
    );
}

fn check_card_against_schema(card: &Value, schema: &Value, file: &str) {
    let schema_obj = as_object(schema, "schema");
    let required = schema_obj["required"].as_array().expect("schema.required");
    let properties = as_object(&schema_obj["properties"], "schema.properties");
    let card_obj = as_object(card, file);

    for key in card_obj.keys() {
        assert!(
            properties.contains_key(key),
            "{file} has unknown field {key}"
        );
    }
    for key in required {
        let key = key.as_str().unwrap();
        assert!(card_obj.contains_key(key), "{file} missing required {key}");
    }

    assert_eq!(require_string(card_obj, "schema_version", file), "1.0.0");
    let id = require_string(card_obj, "id", file);
    assert!(
        !id.is_empty()
            && id
                .chars()
                .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
    );
    assert!(
        !require_string(card_obj, "name", file).is_empty(),
        "{file} name"
    );
    let category = require_string(card_obj, "category", file);
    assert!(
        category == "polymer" || category == "metal",
        "{file} category"
    );
    let _ = require_string(card_obj, "standard", file);
    check_positive(
        require_number(card_obj, "density_g_cm3", file),
        &format!("{file}.density"),
    );
    check_positive(
        require_number(card_obj, "youngs_modulus_mpa", file),
        &format!("{file}.E"),
    );
    check_nu(
        require_number(card_obj, "poissons_ratio", file),
        &format!("{file}.nu"),
    );
    check_positive(
        require_number(card_obj, "yield_strength_mpa", file),
        &format!("{file}.yield"),
    );
    check_positive(
        require_number(card_obj, "ultimate_strength_mpa", file),
        &format!("{file}.ultimate"),
    );
    assert!(
        !require_string(card_obj, "source", file).is_empty(),
        "{file} source"
    );

    match category.as_str() {
        "polymer" => {
            let aniso = card_obj
                .get("print_anisotropy")
                .unwrap_or_else(|| panic!("{file} polymer requires print_anisotropy"));
            let aniso = as_object(aniso, &format!("{file}.print_anisotropy"));
            let aniso_schema =
                as_object(&properties["print_anisotropy"], "schema.print_anisotropy");
            let aniso_props = as_object(&aniso_schema["properties"], "aniso.properties");
            for key in aniso.keys() {
                assert!(
                    aniso_props.contains_key(key),
                    "{file} print_anisotropy unknown field {key}"
                );
            }
            for key in [
                "e_xy_mpa",
                "e_z_mpa",
                "sigma_t_xy_mpa",
                "sigma_t_z_mpa",
                "elongation_pct",
                "source",
                "nu_assumed",
            ] {
                assert!(
                    aniso.contains_key(key),
                    "{file} missing print_anisotropy.{key}"
                );
            }
            check_positive(require_number(aniso, "e_xy_mpa", file), "e_xy_mpa");
            check_positive(require_number(aniso, "e_z_mpa", file), "e_z_mpa");
            check_positive(
                require_number(aniso, "sigma_t_xy_mpa", file),
                "sigma_t_xy_mpa",
            );
            check_positive(
                require_number(aniso, "sigma_t_z_mpa", file),
                "sigma_t_z_mpa",
            );
            check_positive(
                require_number(aniso, "elongation_pct", file),
                "elongation_pct",
            );
            check_nu(require_number(aniso, "nu_assumed", file), "nu_assumed");
            assert!(
                !require_string(aniso, "source", file).is_empty(),
                "{file} anisotropy source"
            );
            if id != "tpu_95a" {
                assert!(
                    aniso.get("hdt_045_c").and_then(Value::as_f64).is_some(),
                    "{file} hdt_045_c"
                );
                assert!(
                    aniso.get("hdt_18_c").and_then(Value::as_f64).is_some(),
                    "{file} hdt_18_c"
                );
            }
            assert!(
                card_obj.get("cnc_cutting").is_none()
                    || card_obj.get("cnc_cutting") == Some(&Value::Null),
                "{file} polymer must not carry cnc_cutting"
            );
        }
        "metal" => {
            let cut = card_obj
                .get("cnc_cutting")
                .unwrap_or_else(|| panic!("{file} metal requires cnc_cutting"));
            let cut = as_object(cut, &format!("{file}.cnc_cutting"));
            let cut_schema = as_object(&properties["cnc_cutting"], "schema.cnc_cutting");
            for key in cut_schema["required"].as_array().unwrap() {
                let key = key.as_str().unwrap();
                assert!(cut.contains_key(key), "{file} missing cnc_cutting.{key}");
            }
            assert!(
                card_obj.get("print_anisotropy").is_none()
                    || card_obj.get("print_anisotropy") == Some(&Value::Null),
                "{file} metal must not carry print_anisotropy"
            );
        }
        _ => unreachable!(),
    }
}

#[test]
fn thirteen_builtin_cards_match_material_schema() {
    let root = repo_root();
    let schema = load_json(&root.join("schemas/material.schema.json"));
    assert_eq!(
        schema["$schema"],
        "https://json-schema.org/draft/2020-12/schema"
    );
    let dir = root.join("materials");
    let mut files: Vec<_> = fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().and_then(|ext| ext.to_str()) == Some("json"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 13, "expected 13 builtin cards, got {files:?}");
    assert!(files.iter().any(|path| path.ends_with("pa_cf.json")));

    for path in files {
        let file = path.file_name().unwrap().to_string_lossy().into_owned();
        let text = fs::read_to_string(&path).unwrap();
        let card = load_json(&path);
        check_card_against_schema(&card, &schema, &file);
        let loaded = load_material_json(&text).unwrap_or_else(|err| panic!("{file}: {err}"));
        assert_eq!(loaded.id, card["id"].as_str().unwrap());
        match loaded.category {
            MaterialCategory::Polymer => {
                let aniso = loaded.print_anisotropy.expect("polymer anisotropy");
                assert!(aniso.e_xy_mpa.is_some() && aniso.e_z_mpa.is_some());
                assert!(aniso.sigma_t_xy_mpa.is_some() && aniso.sigma_t_z_mpa.is_some());
            }
            MaterialCategory::Metal => {
                assert!(loaded.cnc_cutting.is_some());
                assert!(loaded.print_anisotropy.is_none());
            }
        }
    }
}
