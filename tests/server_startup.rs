//! Startup validation without opening a service listener.

use std::{ffi::OsStr, fs, process::Command};

fn command() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_nuclease"));

    for (key, _) in std::env::vars_os() {
        if key.to_string_lossy().starts_with("NUCLEASE_SERVER_") {
            command.env_remove(key);
        }
    }

    command
}

#[test]
fn server_help_is_available_without_processing_inputs() {
    let output = command()
        .args(["server", "--help"])
        .output()
        .expect("run server help");

    let help = String::from_utf8(output.stdout).expect("UTF-8 help");

    assert!(output.status.success());
    assert!(help.contains("--config"));
    assert!(help.contains("--listen"));
    assert!(help.contains("NUCLEASE_SERVER_LISTEN"));
    assert!(!help.contains("--in <"));
}

#[test]
fn explicit_arguments_override_environment_before_index_startup() {
    let directory = tempfile::tempdir().expect("startup test directory");
    let config = directory.path().join("selected.toml");
    fs::write(&config, "[indexes]\nreference = 'missing.idx'\n")
        .expect("write selected configuration");

    let output = command()
        .current_dir(directory.path())
        .args(["server", "--listen", "127.0.0.1:0", "--config"])
        .arg(&config)
        .env("NUCLEASE_SERVER_CONFIG", "also-missing.toml")
        .env("NUCLEASE_SERVER_LISTEN", "not-an-address")
        .output()
        .expect("run startup validation");
    let stderr = String::from_utf8_lossy(&output.stderr);

    assert!(!output.status.success());
    assert!(
        stderr.contains("cannot load configured index reference"),
        "{stderr}"
    );
    assert!(!stderr.contains("also-missing.toml"), "{stderr}");
    assert!(!stderr.contains("not-an-address"), "{stderr}");
}

#[test]
fn environment_selected_missing_config_fails_startup() {
    let directory = tempfile::tempdir().expect("startup test directory");

    let output = command()
        .current_dir(directory.path())
        .arg("server")
        .env("NUCLEASE_SERVER_CONFIG", "missing.toml")
        .output()
        .expect("run startup validation");
    let stderr = String::from_utf8_lossy(&output.stderr);

    assert!(!output.status.success());
    assert!(stderr.contains("cannot read server config"), "{stderr}");
    assert!(stderr.contains("missing.toml"), "{stderr}");
}

#[test]
fn overridden_toml_type_error_still_fails_before_listening() {
    let directory = tempfile::tempdir().expect("startup test directory");
    let config = directory.path().join("nuclease.server.toml");
    fs::write(config, "listen = 123\n").expect("write invalid configuration");

    let output = command()
        .current_dir(directory.path())
        .args(["server", "--listen", "127.0.0.1:0"])
        .output()
        .expect("run startup validation");
    let stderr = String::from_utf8_lossy(&output.stderr);

    assert!(!output.status.success());
    assert!(stderr.contains("invalid TOML"), "{stderr}");
}

#[test]
fn ordinary_processing_ignores_server_environment() {
    let directory = tempfile::tempdir().expect("CLI test directory");
    let input = directory.path().join("reads.fastq");
    let reads = b"@read\nACGT\n+\nIIII\n";
    fs::write(&input, reads).expect("write input FASTQ");

    let output = command()
        .args([
            OsStr::new("--in"),
            input.as_os_str(),
            OsStr::new("--passthrough"),
        ])
        .env("NUCLEASE_SERVER_CONFIG", "missing.toml")
        .env("NUCLEASE_SERVER_LISTEN", "not-an-address")
        .output()
        .expect("run ordinary preprocessing");

    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(output.stdout, reads);
}
