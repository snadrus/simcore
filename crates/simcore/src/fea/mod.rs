// SPDX-License-Identifier: MIT OR Apache-2.0

//! Analytical mechanics and 3D linear-elastic FEA.

mod analytical;
mod aniso;
mod linalg;
mod mesh;
mod solid;

pub use analytical::*;
pub use aniso::*;
pub use linalg::{SolverKind, SKYLINE_ENTRY_LIMIT};
pub use mesh::{
    box_beam_mesh, face_histogram, lame_quarter_mesh, promote_t10, tet_volume, TetMesh,
};
pub use solid::*;
