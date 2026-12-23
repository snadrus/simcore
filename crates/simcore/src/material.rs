// SPDX-License-Identifier: MIT OR Apache-2.0

//! Unified material registry.
//!
//! Built-in cards live in `/materials/*.json` and are compiled in with
//! `include_str`. Polymers carry FDM anisotropy. Metals carry Kienzle and
//! nominal Altintas cutting coefficients. Cards are nominal simulation
//! defaults, not design allowables.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::error::{SimError, SimResult};
use crate::units::{self, SCHEMA_VERSION};

const BUILTIN_JSON: &[(&str, &str)] = &[
    ("abs", include_str!("../../../materials/abs.json")),
    (
        "al_6061_t6",
        include_str!("../../../materials/al_6061_t6.json"),
    ),
    (
        "al_7075_t6",
        include_str!("../../../materials/al_7075_t6.json"),
    ),
    ("asa", include_str!("../../../materials/asa.json")),
    (
        "nylon_pa12",
        include_str!("../../../materials/nylon_pa12.json"),
    ),
    ("pa_cf", include_str!("../../../materials/pa_cf.json")),
    ("petg", include_str!("../../../materials/petg.json")),
    ("pla", include_str!("../../../materials/pla.json")),
    ("ss_304", include_str!("../../../materials/ss_304.json")),
    (
        "steel_1018",
        include_str!("../../../materials/steel_1018.json"),
    ),
    (
        "steel_4140",
        include_str!("../../../materials/steel_4140.json"),
    ),
    (
        "ti_6al_4v",
        include_str!("../../../materials/ti_6al_4v.json"),
    ),
    ("tpu_95a", include_str!("../../../materials/tpu_95a.json")),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MaterialCategory {
    Polymer,
    Metal,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BuildDirection {
    Xy,
    Z,
}

/// XY is the in-plane (layer) direction. Ratios are Z divided by XY.
///
/// Legacy ratio and `xy_*` / `z_*` fields stay required after normalization so
/// existing studies keep working. The unit-suffixed fields are the canonical
/// SolidExpress / Millwright names and are filled from the legacy fields when
/// a card omits them.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrintAnisotropy {
    #[serde(default)]
    pub stiffness_z_over_xy: f64,
    #[serde(default)]
    pub strength_z_over_xy: f64,
    #[serde(default)]
    pub xy_youngs_modulus_mpa: f64,
    #[serde(default)]
    pub z_youngs_modulus_mpa: f64,
    #[serde(default)]
    pub xy_tensile_strength_mpa: f64,
    #[serde(default)]
    pub z_tensile_strength_mpa: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub e_xy_mpa: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub e_z_mpa: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sigma_t_xy_mpa: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sigma_t_z_mpa: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub elongation_pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hdt_045_c: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hdt_18_c: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nu_assumed: Option<f64>,
    /// In-plane Poisson ratio. Defaults to `nu_assumed` / card `poissons_ratio`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nu_xy: Option<f64>,
    /// Poisson ratio coupling in-plane stress to build-direction strain.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nu_xz: Option<f64>,
    /// Transverse shear modulus. Defaults to `E_xy E_z / (E_xy + E_z + 2 nu_xz E_z)`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub g_xz_mpa: Option<f64>,
}

impl PrintAnisotropy {
    fn fill_pair(legacy: &mut f64, canonical: &mut Option<f64>) {
        if *legacy == 0.0 {
            if let Some(value) = *canonical {
                *legacy = value;
            }
        }
        if canonical.is_none() && *legacy != 0.0 {
            *canonical = Some(*legacy);
        }
    }

    /// Copy canonical unit-suffixed fields onto the legacy names, and back.
    pub fn normalize(&mut self) {
        Self::fill_pair(&mut self.xy_youngs_modulus_mpa, &mut self.e_xy_mpa);
        Self::fill_pair(&mut self.z_youngs_modulus_mpa, &mut self.e_z_mpa);
        Self::fill_pair(&mut self.xy_tensile_strength_mpa, &mut self.sigma_t_xy_mpa);
        Self::fill_pair(&mut self.z_tensile_strength_mpa, &mut self.sigma_t_z_mpa);
        if self.stiffness_z_over_xy == 0.0 && self.xy_youngs_modulus_mpa > 0.0 {
            self.stiffness_z_over_xy = self.z_youngs_modulus_mpa / self.xy_youngs_modulus_mpa;
        }
        if self.strength_z_over_xy == 0.0 && self.xy_tensile_strength_mpa > 0.0 {
            self.strength_z_over_xy = self.z_tensile_strength_mpa / self.xy_tensile_strength_mpa;
        }
    }
}

/// Cutting data stored on a metal card.
///
/// `kc1_1_mpa` and `mc` are a matched Kienzle pair (do not mix sources).
/// `kt_c_mpa`, `kr_c_mpa`, and `ka_c_mpa` are nominal Altintas cutting
/// coefficients (edge coefficients are zero in this library). `kt_c` is
/// Kienzle `kc` evaluated at `fz_mm` and `rake_deg`, so the two tangential
/// models agree at the recommended chip load. Radial and axial coefficients
/// are `kt_c` times `kr_over_kt` and `ka_over_kt` for a generic carbide end
/// mill; replace them with identified coefficients for a real tool.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CncCutting {
    pub kc1_1_mpa: f64,
    pub mc: f64,
    pub kt_c_mpa: f64,
    pub kr_c_mpa: f64,
    pub ka_c_mpa: f64,
    pub kr_over_kt: f64,
    pub ka_over_kt: f64,
    pub vc_m_per_min: f64,
    pub fz_mm: f64,
    pub rake_deg: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Material {
    pub schema_version: String,
    pub id: String,
    pub name: String,
    pub category: MaterialCategory,
    pub standard: String,
    pub density_g_cm3: f64,
    pub youngs_modulus_mpa: f64,
    pub poissons_ratio: f64,
    pub yield_strength_mpa: f64,
    pub ultimate_strength_mpa: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hdt_c: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hdt_load_mpa: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub print_anisotropy: Option<PrintAnisotropy>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cnc_cutting: Option<CncCutting>,
    pub source: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct EffectiveProps {
    pub youngs_modulus_mpa: f64,
    pub poissons_ratio: f64,
    pub yield_strength_mpa: f64,
    pub ultimate_strength_mpa: f64,
    pub density_g_cm3: f64,
    pub density_tonne_per_mm3: f64,
    pub build_direction: BuildDirection,
}

impl Material {
    pub fn density_tonne_per_mm3(&self) -> f64 {
        units::density_tonne_per_mm3(self.density_g_cm3)
    }

    /// Isotropic properties after applying an FDM build direction.
    ///
    /// Z uses `E_xy * stiffness_z_over_xy` and the strength ratio on both
    /// yield and ultimate. Metals ignore the direction. This is a
    /// transformed-isotropic approximation, not a fully orthotropic element.
    pub fn effective(&self, direction: BuildDirection) -> EffectiveProps {
        let (e, sy, su) = match (&self.print_anisotropy, direction) {
            (Some(aniso), BuildDirection::Z) => (
                self.youngs_modulus_mpa * aniso.stiffness_z_over_xy,
                self.yield_strength_mpa * aniso.strength_z_over_xy,
                self.ultimate_strength_mpa * aniso.strength_z_over_xy,
            ),
            _ => (
                self.youngs_modulus_mpa,
                self.yield_strength_mpa,
                self.ultimate_strength_mpa,
            ),
        };
        EffectiveProps {
            youngs_modulus_mpa: e,
            poissons_ratio: self.poissons_ratio,
            yield_strength_mpa: sy,
            ultimate_strength_mpa: su,
            density_g_cm3: self.density_g_cm3,
            density_tonne_per_mm3: self.density_tonne_per_mm3(),
            build_direction: direction,
        }
    }
}

fn normalize_material(mat: &mut Material) {
    if let Some(aniso) = mat.print_anisotropy.as_mut() {
        aniso.normalize();
        if aniso.nu_assumed.is_none() {
            aniso.nu_assumed = Some(mat.poissons_ratio);
        }
        if aniso.source.is_none() && !mat.source.is_empty() {
            aniso.source = Some(mat.source.clone());
        }
        if aniso.hdt_045_c.is_none() {
            aniso.hdt_045_c = mat.hdt_c;
        }
    }
}

fn require_matching(name: &str, legacy: f64, canonical: Option<f64>, id: &str) -> SimResult<()> {
    if let Some(value) = canonical {
        units::require_positive(name, value)?;
        if (value - legacy).abs() > 1.0e-9 {
            return Err(SimError::new(format!(
                "material {id} {name} {value} does not match the legacy anisotropy field {legacy}"
            )));
        }
    }
    Ok(())
}

pub fn validate_material(mat: &Material) -> SimResult<()> {
    if mat.schema_version != SCHEMA_VERSION {
        return Err(SimError::new(format!(
            "material {} schema_version {} != {SCHEMA_VERSION}",
            mat.id, mat.schema_version
        )));
    }
    if mat.id.is_empty()
        || !mat
            .id
            .chars()
            .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
    {
        return Err(SimError::new(format!(
            "material id '{}' must be lowercase ascii, digits, or underscore",
            mat.id
        )));
    }
    if mat.name.trim().is_empty() {
        return Err(SimError::new(format!(
            "material {} name must be a non-empty string",
            mat.id
        )));
    }
    units::require_positive("density_g_cm3", mat.density_g_cm3)?;
    units::require_positive("youngs_modulus_mpa", mat.youngs_modulus_mpa)?;
    let nu = units::require_finite("poissons_ratio", mat.poissons_ratio)?;
    if nu <= -1.0 || nu >= 0.5 {
        return Err(SimError::new(
            "poissons_ratio must lie in (-1, 0.5) for compressible isotropic elasticity",
        ));
    }
    units::require_positive("yield_strength_mpa", mat.yield_strength_mpa)?;
    units::require_positive("ultimate_strength_mpa", mat.ultimate_strength_mpa)?;
    if mat.ultimate_strength_mpa + 1e-9 < mat.yield_strength_mpa {
        return Err(SimError::new(format!(
            "material {} ultimate strength is below yield",
            mat.id
        )));
    }
    if let Some(hdt) = mat.hdt_c {
        units::require_finite("hdt_c", hdt)?;
    }
    if let Some(load) = mat.hdt_load_mpa {
        units::require_positive("hdt_load_mpa", load)?;
    }
    match mat.category {
        MaterialCategory::Polymer => {
            let Some(aniso) = &mat.print_anisotropy else {
                return Err(SimError::new(format!(
                    "polymer {} requires print_anisotropy",
                    mat.id
                )));
            };
            for (name, v) in [
                ("stiffness_z_over_xy", aniso.stiffness_z_over_xy),
                ("strength_z_over_xy", aniso.strength_z_over_xy),
            ] {
                let v = units::require_positive(name, v)?;
                if v > 1.5 {
                    return Err(SimError::new(format!(
                        "material {} {name} {v} is outside (0, 1.5]",
                        mat.id
                    )));
                }
            }
            let ratio_e = aniso.z_youngs_modulus_mpa / aniso.xy_youngs_modulus_mpa;
            if (ratio_e - aniso.stiffness_z_over_xy).abs() > 1.0e-3 {
                return Err(SimError::new(format!(
                    "material {} stiffness ratio does not match Z/XY moduli",
                    mat.id
                )));
            }
            let ratio_s = aniso.z_tensile_strength_mpa / aniso.xy_tensile_strength_mpa;
            if (ratio_s - aniso.strength_z_over_xy).abs() > 1.0e-3 {
                return Err(SimError::new(format!(
                    "material {} strength ratio does not match Z/XY strengths",
                    mat.id
                )));
            }
            require_matching(
                "e_xy_mpa",
                aniso.xy_youngs_modulus_mpa,
                aniso.e_xy_mpa,
                &mat.id,
            )?;
            require_matching(
                "e_z_mpa",
                aniso.z_youngs_modulus_mpa,
                aniso.e_z_mpa,
                &mat.id,
            )?;
            require_matching(
                "sigma_t_xy_mpa",
                aniso.xy_tensile_strength_mpa,
                aniso.sigma_t_xy_mpa,
                &mat.id,
            )?;
            require_matching(
                "sigma_t_z_mpa",
                aniso.z_tensile_strength_mpa,
                aniso.sigma_t_z_mpa,
                &mat.id,
            )?;
            if let Some(elong) = aniso.elongation_pct {
                units::require_positive("elongation_pct", elong)?;
            }
            if let Some(hdt) = aniso.hdt_045_c {
                units::require_finite("hdt_045_c", hdt)?;
            }
            if let Some(hdt) = aniso.hdt_18_c {
                units::require_finite("hdt_18_c", hdt)?;
            }
            if let Some(nu) = aniso.nu_assumed {
                let nu = units::require_finite("nu_assumed", nu)?;
                if nu <= -1.0 || nu >= 0.5 {
                    return Err(SimError::new(
                        "nu_assumed must lie in (-1, 0.5) for compressible isotropic elasticity",
                    ));
                }
            }
            if let Some(nu) = aniso.nu_xy {
                let nu = units::require_finite("nu_xy", nu)?;
                if nu.abs() >= 1.0 {
                    return Err(SimError::new("nu_xy must satisfy |nu_xy| < 1"));
                }
            }
            if let Some(nu) = aniso.nu_xz {
                units::require_finite("nu_xz", nu)?;
            }
            if let Some(g) = aniso.g_xz_mpa {
                units::require_positive("g_xz_mpa", g)?;
            }
            if mat.cnc_cutting.is_some() {
                return Err(SimError::new(format!(
                    "polymer {} must not carry cnc_cutting",
                    mat.id
                )));
            }
        }
        MaterialCategory::Metal => {
            if mat.print_anisotropy.is_some() {
                return Err(SimError::new(format!(
                    "metal {} must not carry print_anisotropy",
                    mat.id
                )));
            }
            let Some(cut) = &mat.cnc_cutting else {
                return Err(SimError::new(format!(
                    "metal {} requires cnc_cutting",
                    mat.id
                )));
            };
            units::require_positive("kc1_1_mpa", cut.kc1_1_mpa)?;
            let mc = units::require_finite("mc", cut.mc)?;
            if mc <= 0.0 || mc >= 1.0 {
                return Err(SimError::new("mc must lie in (0, 1)"));
            }
            units::require_positive("kt_c_mpa", cut.kt_c_mpa)?;
            units::require_positive("kr_c_mpa", cut.kr_c_mpa)?;
            units::require_positive("ka_c_mpa", cut.ka_c_mpa)?;
            units::require_positive("vc_m_per_min", cut.vc_m_per_min)?;
            units::require_positive("fz_mm", cut.fz_mm)?;
            let predicted = cut.kc1_1_mpa * cut.fz_mm.powf(-cut.mc);
            if (predicted - cut.kt_c_mpa).abs() > 0.02 {
                return Err(SimError::new(format!(
                    "material {} kt_c_mpa {} != kc1.1*fz^(-mc) {}",
                    mat.id, cut.kt_c_mpa, predicted
                )));
            }
        }
    }
    Ok(())
}

pub fn load_material_json(text: &str) -> SimResult<Material> {
    let value: serde_json::Value =
        serde_json::from_str(text).map_err(|err| SimError::new(format!("material json: {err}")))?;
    load_material_value(&value)
}

pub fn load_material_value(value: &serde_json::Value) -> SimResult<Material> {
    if !value.is_object() {
        return Err(SimError::new(
            "custom material card must be a JSON object matching schemas/material.schema.json",
        ));
    }
    let mut mat: Material = serde_json::from_value(value.clone()).map_err(|err| {
        SimError::new(format!(
            "custom material card is missing a required field or has an invalid type: {err}"
        ))
    })?;
    normalize_material(&mut mat);
    validate_material(&mat)?;
    Ok(mat)
}

/// Resolve a study material: built-in id string, or an inline card object.
pub fn resolve_material_ref(
    value: &serde_json::Value,
    library: &BTreeMap<String, Material>,
) -> SimResult<Material> {
    match value {
        serde_json::Value::String(id) => library
            .get(id)
            .cloned()
            .ok_or_else(|| SimError::new(format!("unknown material '{id}'"))),
        serde_json::Value::Object(_) => load_material_value(value),
        _ => Err(SimError::new(
            "material must be a built-in material id string or an inline material card object",
        )),
    }
}

fn builtin_map() -> &'static BTreeMap<String, Material> {
    static CELL: OnceLock<BTreeMap<String, Material>> = OnceLock::new();
    CELL.get_or_init(|| {
        let mut map = BTreeMap::new();
        for (id, text) in BUILTIN_JSON {
            let mat = load_material_json(text)
                .unwrap_or_else(|err| panic!("builtin material {id} is invalid: {err}"));
            if mat.id != *id {
                panic!("builtin file {id} declares id {}", mat.id);
            }
            map.insert(mat.id.clone(), mat);
        }
        map
    })
}

pub fn builtin(id: &str) -> Option<&'static Material> {
    builtin_map().get(id)
}

pub fn require_builtin(id: &str) -> SimResult<&'static Material> {
    builtin(id).ok_or_else(|| SimError::new(format!("unknown material '{id}'")))
}

pub fn list_builtin() -> Vec<&'static Material> {
    builtin_map().values().collect()
}

/// Builtin cards overlaid by `extra` (later ids replace earlier ones).
pub fn library_with(
    extra: impl IntoIterator<Item = Material>,
) -> SimResult<BTreeMap<String, Material>> {
    let mut map = BTreeMap::new();
    for (id, mat) in builtin_map() {
        map.insert(id.clone(), mat.clone());
    }
    for mut mat in extra {
        normalize_material(&mut mat);
        validate_material(&mat)?;
        map.insert(mat.id.clone(), mat);
    }
    Ok(map)
}

pub fn materials_json_value() -> serde_json::Value {
    let cards: Vec<&Material> = list_builtin();
    serde_json::to_value(&cards).expect("builtin materials serialize")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thirteen_builtin_cards_round_trip_deterministically() {
        let mats = list_builtin();
        assert_eq!(mats.len(), 13);
        let ids: Vec<_> = mats.iter().map(|m| m.id.as_str()).collect();
        assert_eq!(
            ids,
            vec![
                "abs",
                "al_6061_t6",
                "al_7075_t6",
                "asa",
                "nylon_pa12",
                "pa_cf",
                "petg",
                "pla",
                "ss_304",
                "steel_1018",
                "steel_4140",
                "ti_6al_4v",
                "tpu_95a",
            ]
        );
        let text = serde_json::to_string(&mats).unwrap();
        assert_eq!(text, serde_json::to_string(&mats).unwrap());
        assert!(text.find("\"abs\"").unwrap() < text.find("\"pla\"").unwrap());
    }

    #[test]
    fn pla_z_is_weaker_and_softer_than_xy() {
        let pla = require_builtin("pla").unwrap();
        let xy = pla.effective(BuildDirection::Xy);
        let z = pla.effective(BuildDirection::Z);
        assert!((xy.youngs_modulus_mpa - 2580.0).abs() < 1e-9);
        assert!(z.youngs_modulus_mpa < xy.youngs_modulus_mpa);
        assert!(z.yield_strength_mpa < xy.yield_strength_mpa);
        assert!(pla.hdt_c.unwrap() > 50.0);
        assert!(pla.cnc_cutting.is_none());
    }

    #[test]
    fn aluminum_cutting_pair_is_matched() {
        let al = require_builtin("al_6061_t6").unwrap();
        let cut = al.cnc_cutting.as_ref().unwrap();
        assert!((cut.kc1_1_mpa - 800.0).abs() < 1e-12);
        assert!((cut.mc - 0.25).abs() < 1e-12);
        let kc = cut.kc1_1_mpa * cut.fz_mm.powf(-cut.mc);
        assert!((kc - cut.kt_c_mpa).abs() < 0.01);
        assert!(al.print_anisotropy.is_none());
        assert!(al.hdt_c.is_none());
    }

    #[test]
    fn tpu_has_no_published_hdt_and_stays_compressible() {
        let tpu = require_builtin("tpu_95a").unwrap();
        assert!(tpu.hdt_c.is_none());
        assert!(tpu.poissons_ratio < 0.5);
        assert!(tpu.youngs_modulus_mpa < 100.0);
        let aniso = tpu.print_anisotropy.as_ref().unwrap();
        assert!(aniso.hdt_045_c.is_none());
        assert!(aniso.hdt_18_c.is_none());
    }

    #[test]
    fn pa_cf_card_matches_paht_cf_xy_and_z() {
        let pa = require_builtin("pa_cf").unwrap();
        assert!((pa.density_g_cm3 - 1.06).abs() < 1e-12);
        assert!((pa.youngs_modulus_mpa - 3860.0).abs() < 1e-12);
        assert!((pa.ultimate_strength_mpa - 92.0).abs() < 1e-12);
        assert!((pa.hdt_c.unwrap() - 194.0).abs() < 1e-12);
        let aniso = pa.print_anisotropy.as_ref().unwrap();
        assert!((aniso.e_xy_mpa.unwrap() - 3860.0).abs() < 1e-12);
        assert!((aniso.e_z_mpa.unwrap() - 2180.0).abs() < 1e-12);
        assert!((aniso.sigma_t_xy_mpa.unwrap() - 92.0).abs() < 1e-12);
        assert!((aniso.sigma_t_z_mpa.unwrap() - 47.0).abs() < 1e-12);
        assert!((aniso.elongation_pct.unwrap() - 8.4).abs() < 1e-12);
        assert!((aniso.hdt_045_c.unwrap() - 194.0).abs() < 1e-12);
        assert!((aniso.hdt_18_c.unwrap() - 170.0).abs() < 1e-12);
        assert!((aniso.nu_assumed.unwrap() - 0.39).abs() < 1e-12);
        let z = pa.effective(BuildDirection::Z);
        assert!((z.youngs_modulus_mpa - 2180.0).abs() < 1e-6);
        assert!((z.yield_strength_mpa - 47.0).abs() < 1e-6);
    }

    #[test]
    fn polymer_cards_publish_canonical_print_anisotropy_fields() {
        for id in [
            "pla",
            "petg",
            "abs",
            "asa",
            "tpu_95a",
            "pa_cf",
            "nylon_pa12",
        ] {
            let mat = require_builtin(id).unwrap();
            let aniso = mat.print_anisotropy.as_ref().expect(id);
            assert!(aniso.e_xy_mpa.is_some(), "{id} e_xy_mpa");
            assert!(aniso.e_z_mpa.is_some(), "{id} e_z_mpa");
            assert!(aniso.sigma_t_xy_mpa.is_some(), "{id} sigma_t_xy_mpa");
            assert!(aniso.sigma_t_z_mpa.is_some(), "{id} sigma_t_z_mpa");
            assert!(aniso.elongation_pct.is_some(), "{id} elongation_pct");
            assert!(
                aniso.source.as_ref().is_some_and(|s| !s.is_empty()),
                "{id} source"
            );
            assert!(aniso.nu_assumed.is_some(), "{id} nu_assumed");
        }
    }

    #[test]
    fn inline_card_accepts_canonical_anisotropy_without_legacy_ratios() {
        let text = r#"{
            "schema_version": "1.0.0",
            "id": "custom_pla",
            "name": "Custom PLA",
            "category": "polymer",
            "standard": "lab",
            "density_g_cm3": 1.24,
            "youngs_modulus_mpa": 2500.0,
            "poissons_ratio": 0.36,
            "yield_strength_mpa": 40.0,
            "ultimate_strength_mpa": 40.0,
            "print_anisotropy": {
                "e_xy_mpa": 2500.0,
                "e_z_mpa": 2000.0,
                "sigma_t_xy_mpa": 40.0,
                "sigma_t_z_mpa": 30.0,
                "elongation_pct": 10.0,
                "hdt_045_c": 55.0,
                "hdt_18_c": 52.0,
                "source": "lab coupon",
                "nu_assumed": 0.36
            },
            "source": "lab coupon"
        }"#;
        let mat = load_material_json(text).unwrap();
        let aniso = mat.print_anisotropy.unwrap();
        assert!((aniso.xy_youngs_modulus_mpa - 2500.0).abs() < 1e-12);
        assert!((aniso.stiffness_z_over_xy - 0.8).abs() < 1e-12);
    }

    #[test]
    fn invalid_custom_card_names_the_missing_field() {
        let err = load_material_json(r#"{"schema_version":"1.0.0","id":"bad"}"#).unwrap_err();
        assert!(
            err.message.contains("custom material card"),
            "{}",
            err.message
        );
    }
}
