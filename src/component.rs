//! The WebAssembly component: binds the engine to SolidCraft's `craft:plugin@0.2.0` WIT.
//! Generated binding code needs `unsafe` internally; nothing in this file adds any.
// lint-allow(blanket-expect): generated WIT bindings need unsafe internally
#![allow(unsafe_code)]

wit_bindgen::generate!({
    world: "command-plugin",
    path: "wit",
});

use crate::engine::{self, Failure, Level, refusal_text};
use craft::plugin::types::{CommandFailure, FieldFailure, PluginError};
use craft::plugin::{commands, control, log};
use serde_json::Value;

struct Component;

struct WitHost;

impl engine::Host for WitHost {
    type Error = PluginError;

    fn run(&mut self, command: &str, args: &Value) -> Result<Value, Failure<PluginError>> {
        let reply = commands::run(command, &args.to_string()).map_err(Failure::Host)?;
        // lint-allow(flattened-error): the failure carries a message text that SolidCraft shows to the user
        serde_json::from_str(&reply).map_err(|e| Failure::Internal(format!("{command} gave a reply that is not JSON: {e}")))
    }

    fn log(&mut self, level: Level, message: &str) {
        let level = match level {
            Level::Debug => log::Level::Debug,
            Level::Info => log::Level::Info,
            Level::Warn => log::Level::Warn,
            Level::Error => log::Level::Error,
        };
        log::log(level, message);
    }

    fn progress(&mut self, fraction: f32, message: &str) {
        control::progress(fraction.clamp(0.0, 1.0), message);
    }

    fn cancelled(&mut self) -> bool {
        control::cancelled()
    }

    // SolidCraft 0.66.0 and newer (plugin.json's min_host_version)
    fn usage(&mut self) -> Option<engine::Usage> {
        let u = control::usage();
        Some(engine::Usage { fuel_used: u.fuel_used, fuel_limit: u.fuel_limit, elapsed_ms: u.elapsed_ms, deadline_ms: u.deadline_ms })
    }
}

impl exports::craft::plugin::entry::Guest for Component {
    fn execute(entry: String, params: String) -> Result<String, PluginError> {
        engine::execute(&mut WitHost, &entry, &params).map_err(|failure| match failure {
            Failure::Host(error) => error,
            Failure::Cancelled => PluginError::Cancelled,
            Failure::Input { field, code, reason, repair } => {
                PluginError::InvalidInput(FieldFailure { field, reason: refusal_text(code, &reason, &repair) })
            }
            Failure::Internal(reason) => PluginError::CommandFailed(CommandFailure { command: format!("gen-design-engine.{entry}"), reason }),
        })
    }
}

export!(Component);
