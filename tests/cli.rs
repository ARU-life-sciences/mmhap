//! The mmhap command.
#![cfg(feature = "cli")]

use std::process::Command;

#[test]
fn help_and_version() {
    let o = Command::new(env!("CARGO_BIN_EXE_mmhap")).arg("--version").output().unwrap();
    assert!(o.status.success());
    assert!(String::from_utf8_lossy(&o.stdout).starts_with("mmhap 0."));
    assert!(Command::new(env!("CARGO_BIN_EXE_mmhap")).arg("--help").status().unwrap().success());
}
