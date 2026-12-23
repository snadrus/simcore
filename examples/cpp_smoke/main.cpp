// SPDX-License-Identifier: MIT OR Apache-2.0

// SolidExpress-style smoke test: C++20, static libsimcore_ffi, simcore.h.
// Checks the closed-form cantilever (0.2 mm bending, 60 MPa) and a mesh clash.

#include "simcore.h"

#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>

namespace {

int failures = 0;

void expect(bool ok, const char *label) {
    if (!ok) {
        std::cerr << "FAIL " << label << "\n";
        failures += 1;
    }
}

std::string take(SimcoreBuf *buf) {
    std::string text(reinterpret_cast<const char *>(buf->data), buf->len);
    simcore_buf_free(buf);
    return text;
}

}  // namespace

int main() {
    SimcoreBuf version{};
    expect(simcore_version(&version) == SIMCORE_OK, "version status");
    const std::string version_text = take(&version);
    expect(version_text.find("0.2.0") != std::string::npos, "version text");

    double deflection = 0.0;
    double bending = 0.0;
    double stress = 0.0;
    const int beam = simcore_cantilever_rect(
        10.0, 10.0, 100.0, 100.0, 200000.0, 0.0, &deflection, &bending, &stress);
    expect(beam == SIMCORE_OK, "cantilever status");
    expect(std::abs(bending - 0.2) < 1e-9, "bending deflection is 0.2 mm");
    expect(std::abs(stress - 60.0) < 1e-6, "root bending stress is 60 MPa");
    expect(deflection > bending, "shear adds a positive tip deflection");

    const double separated_a[] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    const std::uint32_t tri[] = {0u, 1u, 2u};
    const double separated_b[] = {0.0, 0.0, 1.5, 1.0, 0.0, 1.5, 0.0, 1.0, 1.5};
    double distance = -1.0;
    std::int32_t clash = -1;
    const int gap = simcore_mesh_clearance(
        separated_a, 3, tri, 1, separated_b, 3, tri, 1, &distance, &clash);
    expect(gap == SIMCORE_OK, "clearance status");
    expect(clash == 0, "separated triangles are not a clash");
    expect(std::abs(distance - 1.5) < 1e-9, "plane distance is 1.5 mm");

    const double penetrating[] = {0.2, 0.2, -1.0, 0.2, 0.2, 1.0, 0.8, 0.2, 0.0};
    const int hit = simcore_mesh_clearance(
        separated_a, 3, tri, 1, penetrating, 3, tri, 1, &distance, &clash);
    expect(hit == SIMCORE_OK, "clash status");
    expect(clash == 1, "penetrating triangles clash");

    const char *study =
        R"({"schema_version":"1.0.0","study_type":"kinematic_clash","mechanism":{"type":"crank_slider","crank_mm":30,"rod_mm":80,"angle_deg":0}})";
    SimcoreBuf body{};
    expect(simcore_run_json(study, &body) == SIMCORE_OK, "json status");
    const std::string json = take(&body);
    expect(json.find("\"status\":\"ok\"") != std::string::npos, "json status field");
    expect(json.find("110") != std::string::npos, "slider at 110 mm");

    SimcoreBuf materials{};
    expect(simcore_materials_json(&materials) == SIMCORE_OK, "materials status");
    const std::string materials_json = take(&materials);
    expect(materials_json.find("\"id\":\"pa_cf\"") != std::string::npos, "PA-CF card present");
    expect(materials_json.find("\"e_xy_mpa\":") != std::string::npos &&
               materials_json.find("3860") != std::string::npos,
           "PA-CF e_xy_mpa");
    expect(materials_json.find("\"e_z_mpa\":") != std::string::npos &&
               materials_json.find("2180") != std::string::npos,
           "PA-CF e_z_mpa");
    expect(materials_json.find("\"sigma_t_xy_mpa\":") != std::string::npos, "PA-CF sigma_t_xy_mpa");
    expect(materials_json.find("\"sigma_t_z_mpa\":") != std::string::npos, "PA-CF sigma_t_z_mpa");
    expect(materials_json.find("\"hdt_045_c\":") != std::string::npos, "PA-CF hdt_045_c");
    expect(materials_json.find("\"print_anisotropy\"") != std::string::npos, "print_anisotropy present");

    const char *custom =
        R"({"schema_version":"1.0.0","study_type":"static_structural","material":{"schema_version":"1.0.0","id":"custom_petg","name":"Custom PETG","category":"polymer","standard":"lab","density_g_cm3":1.27,"youngs_modulus_mpa":1800.0,"poissons_ratio":0.4,"yield_strength_mpa":30.0,"ultimate_strength_mpa":30.0,"print_anisotropy":{"e_xy_mpa":1800.0,"e_z_mpa":1500.0,"sigma_t_xy_mpa":30.0,"sigma_t_z_mpa":22.0,"elongation_pct":8.0,"hdt_045_c":70.0,"hdt_18_c":63.0,"source":"lab","nu_assumed":0.4},"source":"lab"},"model":{"kind":"cantilever_rect","length_mm":40.0,"width_mm":8.0,"height_mm":8.0,"load_n":20.0,"nx":2,"ny":1,"nz":1,"element":"t4"}})";
    SimcoreBuf custom_body{};
    expect(simcore_run_json_cancellable(custom, nullptr, &custom_body) == SIMCORE_OK,
           "custom material with NULL token");
    const std::string custom_json = take(&custom_body);
    expect(custom_json.find("\"status\":\"ok\"") != std::string::npos, "custom material status");
    expect(custom_json.find("custom_petg") != std::string::npos, "custom material id");

    SimcoreCancelToken *token = simcore_cancel_token_new();
    expect(token != nullptr, "cancel token allocated");
    simcore_cancel_token_cancel(token);
    expect(simcore_cancel_token_is_canceled(token), "token reports canceled");
    SimcoreBuf canceled_body{};
    expect(simcore_run_json_cancellable(study, token, &canceled_body) == SIMCORE_CANCELED,
           "pre-canceled token returns SIMCORE_CANCELED");
    const std::string canceled_json = take(&canceled_body);
    expect(canceled_json.find("canceled") != std::string::npos, "canceled JSON error");
    simcore_cancel_token_free(token);

    simcore_cancel_token_cancel(nullptr);
    expect(!simcore_cancel_token_is_canceled(nullptr), "NULL token is not canceled");
    simcore_cancel_token_free(nullptr);

    if (failures != 0) {
        std::cerr << failures << " cpp_smoke checks failed\n";
        return 1;
    }
    std::cout << "cpp_smoke ok\n";
    return 0;
}
