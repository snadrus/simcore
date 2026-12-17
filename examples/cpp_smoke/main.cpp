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
    expect(version_text.find("0.1.0") != std::string::npos, "version text");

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

    if (failures != 0) {
        std::cerr << failures << " cpp_smoke checks failed\n";
        return 1;
    }
    std::cout << "cpp_smoke ok\n";
    return 0;
}
