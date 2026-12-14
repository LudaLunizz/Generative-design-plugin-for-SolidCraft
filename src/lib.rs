//! Generative Design Engine: a SolidCraft command plugin (`craft:plugin@0.2.0`, `commands@0.1`):
//! the material library, material reports, a plane-stress check, a plate optimiser and a bar-bracket
//! designer (`engine`, the plugin entries), plus the 3D solvers the command-line tools in `src/bin` use.

pub mod beam;
pub mod cli;
pub mod engine;
#[cfg(feature = "gpu")]
pub mod gpu;
pub mod library;
pub mod linalg;
pub mod mesh3d;
pub mod mg2d;
pub mod mg3d;
pub mod mma;
pub mod outline;
pub mod overhang;
pub mod schema;
pub mod stderr;
pub mod stress2d;
pub mod stress3d;
pub mod topo2d;
pub mod topo3d;
pub mod truss;
pub mod vcycle;

#[cfg(target_arch = "wasm32")]
mod component;
