//! Generative Design Engine's solver maths, on plain numbers: plane-stress and 3D finite elements,
//! multigrid, steady 2D Stokes–Brinkman flow, 2D and 3D topology optimisation (also eso3d's
//! take-out-what-is-not-needed and its round bars), overhang limits, outlines and trusses. As in SolidCraft, where the maths is solidcore's and the
//! feature crates keep only choices, the plugin crate keeps the entries, their parameters and defaults
//! and the SolidCraft commands they send; nothing here reads plugin text or names a SolidCraft command.

pub mod beam;
pub mod eso3d;
pub mod fatigue;
pub mod flow2d;
pub mod flowcheck;
pub mod flowopt;
#[cfg(feature = "gpu")]
pub mod gpu;
pub mod linalg;
pub mod mesh3d;
pub mod mg2d;
pub mod mg3d;
pub mod mma;
pub mod outline;
pub mod overhang;
pub mod plate;
pub mod stderr;
pub mod stress2d;
pub mod stress3d;
pub mod topo2d;
pub mod topo3d;
pub mod truss;
pub mod vcycle;
