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
	call(3, "shutdown", nil)
	if err := cmd.Wait(); err != nil {
		fatal(err)
	}
	fmt.Println("go_stdio ok")
}

func fatal(err error) {
	fmt.Fprintln(os.Stderr, err)
	os.Exit(1)
}
