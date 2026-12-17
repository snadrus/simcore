// SPDX-License-Identifier: MIT OR Apache-2.0

use simcore::oracle::{format_oracle_table, oracles_passed, run_oracles};

#[test]
fn analytical_oracles_pass() {
    let rows = run_oracles();
    let table = format_oracle_table(&rows);
    assert!(oracles_passed(&rows), "\n{table}");
    assert!(rows
        .iter()
        .any(|row| row.name == "bit_identical_repeat" && row.passed));
    assert!(rows
        .iter()
        .any(|row| row.name == "t10_cantilever_tip" && row.passed));
    assert!(rows
        .iter()
        .any(|row| row.name == "t10_lame_hoop" && row.passed));
    assert!(rows
        .iter()
        .any(|row| row.name == "revolute_contact_angle" && row.passed));
}
