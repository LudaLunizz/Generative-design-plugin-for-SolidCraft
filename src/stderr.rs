//! Lines on stderr that never stop the program. `eprintln!` panics when stderr is a pipe whose
//! reader has gone (a tool started by another program that quit); a lost progress line is no
//! reason to stop a solve. Same rule as SolidCraft (`print_stderr = "deny"`).

use std::io::Write;

/// Write `args` and a line break to stderr, ignoring a failed write.
pub fn note(args: std::fmt::Arguments<'_>) {
    let mut err = std::io::stderr().lock();
    let _ = err.write_fmt(args).and_then(|()| err.write_all(b"\n"));
}

/// `eprintln!` that ignores a closed stderr.
#[macro_export]
macro_rules! note {
    ($($arg:tt)*) => {
        $crate::stderr::note(format_args!($($arg)*))
    };
}
