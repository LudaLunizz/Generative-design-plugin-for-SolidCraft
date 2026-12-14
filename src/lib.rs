//! Generative Design Engine: a SolidCraft command plugin (`craft:plugin@0.2.0`, `commands@0.2`):
//! the material library, material reports, a plane-stress check, a plate optimiser and a bar-bracket
//! designer (`engine`, the plugin entries), plus the command-line tools in `src/bin`. As in SolidCraft,
//! this crate keeps the choices (parameters, defaults, tables, the commands it sends); the maths is in
//! `gde_core` (crates/gde-core).

pub mod block;
pub mod cli;
pub mod engine;
pub mod library;
pub mod schema;

pub use gde_core::note;

#[cfg(target_arch = "wasm32")]
mod component;
