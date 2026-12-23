// SPDX-License-Identifier: MIT OR Apache-2.0

// Millwright-style JSON-RPC client. Usage: go run . /path/to/simcore
package main

import (
	"bufio"
	"encoding/json"
	"fmt"
	"os"
	"os/exec"
)

func main() {
	if len(os.Args) != 2 {
		fmt.Fprintln(os.Stderr, "usage: go run . <simcore-binary>")
		os.Exit(2)
	}
	cmd := exec.Command(os.Args[1], "stdio")
	stdin, err := cmd.StdinPipe()
	if err != nil {
		fatal(err)
	}
	stdout, err := cmd.StdoutPipe()
	if err != nil {
		fatal(err)
	}
	cmd.Stderr = os.Stderr
	if err := cmd.Start(); err != nil {
		fatal(err)
	}
	reader := bufio.NewReader(stdout)
	call := func(id int, method string, params any) map[string]any {
		payload := map[string]any{"jsonrpc": "2.0", "id": id, "method": method}
		if params != nil {
			payload["params"] = params
		}
		raw, err := json.Marshal(payload)
		if err != nil {
			fatal(err)
		}
		if _, err := stdin.Write(append(raw, '\n')); err != nil {
			fatal(err)
		}
		line, err := reader.ReadBytes('\n')
		if err != nil {
			fatal(err)
		}
		var response map[string]any
		if err := json.Unmarshal(line, &response); err != nil {
			fatal(err)
		}
		if response["error"] != nil {
			fatal(fmt.Errorf("%s: %v", method, response["error"]))
		}
		return response
	}

	version := call(1, "version", nil)
	fmt.Printf("version %v\n", version["result"])

	study := map[string]any{
		"schema_version": "1.0.0",
		"study_type":     "kinematic_clash",
		"mechanism": map[string]any{
			"type":      "crank_slider",
			"crank_mm":  30.0,
			"rod_mm":    80.0,
			"angle_deg": 0.0,
		},
	}
	ran := call(2, "run", study)
	result := ran["result"].(map[string]any)
	if result["status"] != "ok" {
		fatal(fmt.Errorf("study status %v", result["status"]))
	}
	mechanism := result["result"].(map[string]any)["mechanism"].(map[string]any)
	slider, _ := mechanism["slider_x_mm"].(float64)
	if slider < 109.999 || slider > 110.001 {
		fatal(fmt.Errorf("slider_x_mm = %v", mechanism["slider_x_mm"]))
	}
	fmt.Printf("slider_x_mm %.6f\n", slider)

	materials := call(3, "materials", nil)
	cards, ok := materials["result"].([]any)
	if !ok {
		fatal(fmt.Errorf("materials result is not an array"))
	}
	foundPaCf := false
	for _, raw := range cards {
		card, _ := raw.(map[string]any)
		if card["id"] == "pa_cf" {
			foundPaCf = true
			if card["youngs_modulus_mpa"].(float64) != 3860 {
				fatal(fmt.Errorf("pa_cf E = %v", card["youngs_modulus_mpa"]))
			}
		}
	}
	if !foundPaCf {
		fatal(fmt.Errorf("pa_cf missing from materials"))
	}

	paStudy := map[string]any{
		"schema_version":  "1.0.0",
		"study_type":      "static_structural",
		"material_id":     "pa_cf",
		"build_direction": "z",
		"model": map[string]any{
			"kind":      "cantilever_rect",
			"length_mm": 40.0,
			"width_mm":  8.0,
			"height_mm": 8.0,
			"load_n":    20.0,
			"nx":        2,
			"ny":        1,
			"nz":        1,
			"element":   "t4",
		},
	}
	paRan := call(4, "run", paStudy)
	paResult := paRan["result"].(map[string]any)
	if paResult["status"] != "ok" {
		fatal(fmt.Errorf("pa_cf study status %v", paResult["status"]))
	}
	paBody := paResult["result"].(map[string]any)
	eZ, _ := paBody["youngs_modulus_mpa"].(float64)
	if eZ < 2179.999 || eZ > 2180.001 {
		fatal(fmt.Errorf("pa_cf Z modulus %v", paBody["youngs_modulus_mpa"]))
	}
	fmt.Printf("pa_cf_z_mpa %.6f\n", eZ)

	custom := map[string]any{
		"schema_version": "1.0.0",
		"study_type":     "static_structural",
		"material": map[string]any{
			"schema_version":        "1.0.0",
			"id":                    "custom_petg",
			"name":                  "Custom PETG",
			"category":              "polymer",
			"standard":              "lab",
			"density_g_cm3":         1.27,
			"youngs_modulus_mpa":    1800.0,
			"poissons_ratio":        0.4,
			"yield_strength_mpa":    30.0,
			"ultimate_strength_mpa": 30.0,
			"print_anisotropy": map[string]any{
				"e_xy_mpa":        1800.0,
				"e_z_mpa":         1500.0,
				"sigma_t_xy_mpa":  30.0,
				"sigma_t_z_mpa":   22.0,
				"elongation_pct":  8.0,
				"hdt_045_c":       70.0,
				"hdt_18_c":        63.0,
				"source":          "lab",
				"nu_assumed":      0.4,
			},
			"source": "lab",
		},
		"model": map[string]any{
			"kind":      "cantilever_rect",
			"length_mm": 40.0,
			"width_mm":  8.0,
			"height_mm": 8.0,
			"load_n":    20.0,
			"nx":        2,
			"ny":        1,
			"nz":        1,
			"element":   "t4",
		},
	}
	customRan := call(5, "run", custom)
	customResult := customRan["result"].(map[string]any)
	if customResult["status"] != "ok" {
		fatal(fmt.Errorf("custom study status %v messages %v", customResult["status"], customResult["messages"]))
	}
	customBody := customResult["result"].(map[string]any)
	if customBody["material_id"] != "custom_petg" {
		fatal(fmt.Errorf("custom material_id %v", customBody["material_id"]))
	}
	eCustom, _ := customBody["youngs_modulus_mpa"].(float64)
	if eCustom < 1799.999 || eCustom > 1800.001 {
		fatal(fmt.Errorf("custom E %v", customBody["youngs_modulus_mpa"]))
	}
	fmt.Printf("custom_petg_mpa %.6f\n", eCustom)

	if version["result"] != "0.5.0" {
		fatal(fmt.Errorf("expected version 0.5.0, got %v", version["result"]))
	}

	detail := call(6, "clearance_detail", map[string]any{
		"vertices_a":  [][]float64{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}},
		"triangles_a": [][]int{{0, 1, 2}},
		"vertices_b":  [][]float64{{0, 0, 1.5}, {1, 0, 1.5}, {0, 1, 1.5}},
		"triangles_b": [][]int{{0, 1, 2}},
	})
	detailResult := detail["result"].(map[string]any)
	distance, _ := detailResult["distance_mm"].(float64)
	if distance < 1.499 || distance > 1.501 {
		fatal(fmt.Errorf("clearance_detail distance %v", detailResult["distance_mm"]))
	}
	fmt.Printf("clearance_detail_mm %.6f\n", distance)

	assembly := map[string]any{
		"schema_version": "1.0.0",
		"study_type":     "assembly",
		"bodies": []map[string]any{
			{"id": "ground", "fixed": true},
			{"id": "screw", "fixed": false},
			{"id": "nut", "fixed": false},
		},
		"joints": []map[string]any{
			{"id": "spin", "parent": "ground", "child": "screw", "joint": map[string]any{
				"type": "revolute", "origin_mm": []float64{0, 0, 0}, "axis": []float64{0, 0, 1},
				"angle_deg": 360.0, "min_deg": -3600.0, "max_deg": 3600.0,
			}},
			{"id": "travel", "parent": "ground", "child": "nut", "joint": map[string]any{
				"type": "slider", "origin_mm": []float64{0, 0, 0}, "axis": []float64{1, 0, 0},
				"displacement_mm": 0.0, "min_mm": -100.0, "max_mm": 100.0,
			}},
		},
		"couplers": []map[string]any{
			{"id": "lead", "driver": "spin", "driven": "travel", "ratio": 5.0 / 360.0, "kind": "rot_to_trans"},
		},
	}
	assemblyRan := call(7, "run", assembly)
	assemblyResult := assemblyRan["result"].(map[string]any)
	if assemblyResult["status"] == "error" {
		fatal(fmt.Errorf("assembly status %v messages %v", assemblyResult["status"], assemblyResult["messages"]))
	}
	couplers := assemblyResult["result"].(map[string]any)["couplers"].([]any)
	driven := couplers[0].(map[string]any)["driven_value"].(float64)
	if driven < 4.999 || driven > 5.001 {
		fatal(fmt.Errorf("lead screw travel %v", driven))
	}
	fmt.Printf("lead_screw_mm %.6f\n", driven)

	shellPath := "../../examples/studies/pa_cf_shell_core_t10.json"
	shellBytes, err := os.ReadFile(shellPath)
	if err != nil {
		shellBytes, err = os.ReadFile("examples/studies/pa_cf_shell_core_t10.json")
	}
	if err != nil {
		fatal(err)
	}
	var shellStudy map[string]any
	if err := json.Unmarshal(shellBytes, &shellStudy); err != nil {
		fatal(err)
	}
	shellRan := call(8, "run", shellStudy)
	shellResult := shellRan["result"].(map[string]any)
	if shellResult["status"] != "ok" {
		fatal(fmt.Errorf("shell+core status %v messages %v", shellResult["status"], shellResult["messages"]))
	}
	shellBody := shellResult["result"].(map[string]any)
	if shellBody["constitutive"] != "transversely_isotropic" {
		fatal(fmt.Errorf("constitutive %v", shellBody["constitutive"]))
	}
	printSetup := shellBody["print_setup"].(map[string]any)
	if printSetup["e_xy_mpa"].(float64) != 3860 || printSetup["e_z_mpa"].(float64) != 2180 {
		fatal(fmt.Errorf("PA-CF print moduli %v %v", printSetup["e_xy_mpa"], printSetup["e_z_mpa"]))
	}
	maxU, _ := shellBody["max_displacement_mm"].(float64)
	if maxU <= 0 {
		fatal(fmt.Errorf("shell+core max_displacement_mm %v", shellBody["max_displacement_mm"]))
	}
	fmt.Printf("pa_cf_shell_core_mm %.6f\n", maxU)

	v050 := map[string]any{
		"schema_version": "1.0.0",
		"study_type":     "static_structural",
		"material_id":    "steel_1018",
		"solver":         "sparse_pcg",
		"model": map[string]any{
			"kind":        "mesh",
			"nodes_mm":    [][]float64{{0, 0, 0}, {10, 0, 0}, {0, 10, 0}, {0, 0, 10}},
			"t4":          [][]int{{0, 1, 2, 3}},
			"constraints": []any{},
			"forces_n":    [][]float64{{0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 0, 0}},
			"fixtures":    []map[string]any{{"kind": "fixed", "nodes": []int{0, 1, 2}}},
			"loads":       []map[string]any{{"kind": "gravity", "acceleration_mm_s2": []float64{0, 0, -9810}}},
		},
	}
	v050Ran := call(9, "run", v050)
	v050Result := v050Ran["result"].(map[string]any)
	if v050Result["status"] != "ok" {
		fatal(fmt.Errorf("v0.5 study status %v messages %v", v050Result["status"], v050Result["messages"]))
	}
	v050Body := v050Result["result"].(map[string]any)
	if _, ok := v050Body["vm_p99_mpa"]; !ok {
		fatal(fmt.Errorf("v0.5 result missing vm_p99_mpa"))
	}
	if _, ok := v050Body["tsai_hill_index"]; !ok {
		fatal(fmt.Errorf("v0.5 result missing tsai_hill_index"))
	}
	fmt.Printf("v050_vm_p99 %.6f\n", v050Body["vm_p99_mpa"].(float64))

	call(10, "shutdown", nil)
	if err := cmd.Wait(); err != nil {
		fatal(err)
	}
	fmt.Println("go_stdio ok")
}

func fatal(err error) {
	fmt.Fprintln(os.Stderr, err)
	os.Exit(1)
}
