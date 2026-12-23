// SPDX-License-Identifier: MIT OR Apache-2.0

//! Analytical mechanics and 3D linear-elastic FEA.

mod analytical;
mod aniso;
mod fixtures;
mod linalg;
mod loads;
mod mesh;
mod results;
mod solid;

pub use analytical::*;
pub use aniso::*;
pub use fixtures::*;
pub use linalg::{resolve_solver, skyline_entry_count, SolverKind, SKYLINE_ENTRY_LIMIT};
pub use loads::*;
pub use mesh::{
    boundary_t4, boundary_t10, box_beam_mesh, face_histogram, lame_quarter_mesh, promote_t10,
    tet_volume, TetMesh,
};
pub use results::*;
pub use solid::*;
