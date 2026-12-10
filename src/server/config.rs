//! Startup configuration and resource limits for the HTTP server.

use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
    time::{Duration, Instant},
};

use clap::Args;
use serde::Deserialize;
use thiserror::Error;

/// Server command options; explicit arguments and environment override the file.
#[derive(Debug, Clone, Default, Args)]
pub(crate) struct ServerArgs {
    /// Configuration file (default: ./nuclease.server.toml, if present).
    #[arg(long, env = "NUCLEASE_SERVER_CONFIG")]
    pub config: Option<PathBuf>,

    /// Listener socket address (default: 127.0.0.1:8080).
    #[arg(long, env = "NUCLEASE_SERVER_LISTEN")]
    pub listen: Option<std::net::SocketAddr>,

    /// Scratch directory (default: system temporary directory).
    #[arg(long, env = "NUCLEASE_SERVER_SCRATCH_DIR")]
    pub scratch_dir: Option<PathBuf>,

    /// Resource limit overrides.
    #[command(flatten)]
    pub limits: LimitOptions,
}

/// Optional resource overrides shared by command-line arguments and TOML.
#[derive(Debug, Clone, Default, Args, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct LimitOptions {
    /// Seconds from run creation until both streams must arrive; not an execution timeout.
    #[arg(long, env = "NUCLEASE_SERVER_WAITING_SECONDS")]
    pub waiting_seconds: Option<u64>,

    /// Seconds to retain terminal run status.
    #[arg(long, env = "NUCLEASE_SERVER_STATUS_RETENTION_SECONDS")]
    pub status_retention_seconds: Option<u64>,

    /// Maximum number of retained run records.
    #[arg(long, env = "NUCLEASE_SERVER_MAX_RUN_RECORDS")]
    pub max_run_records: Option<u64>,

    /// Maximum request JSON body size in bytes.
    #[arg(long, env = "NUCLEASE_SERVER_JSON_BYTES")]
    pub json_bytes: Option<u64>,

    /// Input transport buffer capacity in bytes, not a process RSS limit.
    #[arg(long, env = "NUCLEASE_SERVER_INPUT_BUFFER_BYTES")]
    pub input_buffer_bytes: Option<u64>,

    /// Output transport buffer capacity in bytes, not a process RSS limit.
    #[arg(long, env = "NUCLEASE_SERVER_OUTPUT_BUFFER_BYTES")]
    pub output_buffer_bytes: Option<u64>,

    /// Seconds allowed while demanded input or blocked output makes no progress.
    #[arg(long, env = "NUCLEASE_SERVER_IO_STALL_SECONDS")]
    pub io_stall_seconds: Option<u64>,

    /// Sort memory budget in MiB (1 MiB = 1,048,576 bytes), not a process RSS limit.
    #[arg(long, env = "NUCLEASE_SERVER_SORT_MEMORY_MIB")]
    pub sort_memory_mib: Option<u64>,

    /// Maximum decoded input bytes per run.
    #[arg(long, env = "NUCLEASE_SERVER_MAX_DECODED_BYTES")]
    pub max_decoded_bytes: Option<u64>,

    /// Maximum decoded bytes per physical input line.
    #[arg(long, env = "NUCLEASE_SERVER_MAX_LINE_BYTES")]
    pub max_line_bytes: Option<u64>,
}

#[derive(Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct FileConfig {
    listen: Option<std::net::SocketAddr>,
    scratch_dir: Option<PathBuf>,
    indexes: BTreeMap<String, PathBuf>,
    limits: LimitOptions,
}

/// Fully resolved server startup configuration.
#[derive(Debug)]
pub(crate) struct ServerConfig {
    /// Socket address on which the server listens.
    pub listen: std::net::SocketAddr,
    /// Directory used for server-owned scratch work.
    pub scratch_dir: PathBuf,
    /// File-only index paths keyed by display labels (1–128 ASCII letters, digits, `_`, `-`, or `.`).
    pub indexes: BTreeMap<String, PathBuf>,
    /// Validated resource limits.
    pub limits: ServerLimits,
}

/// Validated limits with durations and byte quantities in their runtime units.
#[derive(Debug)]
pub(crate) struct ServerLimits {
    /// Time from creation until both streams must arrive; not an execution deadline.
    pub waiting: Duration,
    /// Time terminal status remains available.
    pub status_retention: Duration,
    /// Maximum number of retained run records.
    pub max_run_records: usize,
    /// Maximum request JSON body size in bytes.
    pub json_bytes: usize,
    /// Input transport buffer capacity in bytes; not a process RSS limit.
    pub input_buffer_bytes: usize,
    /// Output transport buffer capacity in bytes; not a process RSS limit.
    pub output_buffer_bytes: usize,
    /// Maximum duration without progress while input is demanded or output is blocked.
    pub io_stall: Duration,
    /// Sort memory budget in bytes; not a process RSS limit.
    pub sort_memory_bytes: usize,
    /// Maximum decoded input bytes per run.
    pub max_decoded_bytes: u64,
    /// Maximum decoded bytes per physical input line.
    pub max_line_bytes: usize,
}

impl Default for ServerLimits {
    fn default() -> Self {
        Self {
            waiting: Duration::from_secs(1) * 300,
            status_retention: Duration::from_secs(1) * 3600,
            max_run_records: 256,
            json_bytes: 65_536,
            input_buffer_bytes: 1_048_576,
            output_buffer_bytes: 1_048_576,
            io_stall: Duration::from_secs(1) * 300,
            sort_memory_bytes: 1024 * 1024 * 1024,
            max_decoded_bytes: 1_099_511_627_776,
            max_line_bytes: 1_048_576,
        }
    }
}

/// Failure to read, parse, or validate server startup configuration.
#[derive(Debug, Error)]
pub(crate) enum ConfigError {
    /// The selected configuration file could not be read.
    #[error("cannot read server config {path}: {source}")]
    Read {
        /// Path of the selected configuration file.
        path: PathBuf,

        /// Underlying read failure.
        source: std::io::Error,
    },

    /// The selected configuration file is not valid for the strict TOML schema.
    #[error("invalid TOML in server config {path}: {source}")]
    Parse {
        /// Path of the selected configuration file.
        path: PathBuf,

        /// Underlying TOML deserialization failure.
        source: toml::de::Error,
    },

    /// An effective value or index label is invalid.
    #[error("invalid server configuration: {0}")]
    Invalid(String),
}

impl ServerConfig {
    /// Resolve arguments and the selected file relative to the invocation directory.
    ///
    /// An explicitly selected missing file is an error; an absent default file is allowed.
    pub(crate) fn resolve(args: ServerArgs, cwd: &Path) -> Result<Self, ConfigError> {
        let explicit = args.config.is_some();
        let config_path = resolve_path(
            cwd,
            args.config
                .as_deref()
                .unwrap_or(Path::new("nuclease.server.toml")),
        );

        let file = match std::fs::read_to_string(&config_path) {
            Ok(text) => {
                toml::from_str::<FileConfig>(&text).map_err(|source| ConfigError::Parse {
                    path: config_path.clone(),
                    source,
                })?
            }
            Err(source) if !explicit && source.kind() == std::io::ErrorKind::NotFound => {
                FileConfig::default()
            }
            Err(source) => {
                return Err(ConfigError::Read {
                    path: config_path,
                    source,
                });
            }
        };

        let config_dir = config_path.parent().unwrap_or(cwd);
        let scratch_dir = match (args.scratch_dir, file.scratch_dir) {
            (Some(path), _) => resolve_path(cwd, &path),
            (None, Some(path)) => resolve_path(config_dir, &path),
            (None, None) => std::env::temp_dir(),
        };

        let mut indexes = BTreeMap::new();

        for (label, path) in file.indexes {
            if label.is_empty()
                || label.len() > 128
                || !label
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.'))
            {
                return Err(ConfigError::Invalid(format!(
                    "invalid index label {label:?}"
                )));
            }

            indexes.insert(label, resolve_path(config_dir, &path));
        }

        Ok(Self {
            listen: args
                .listen
                .or(file.listen)
                .unwrap_or_else(|| std::net::SocketAddr::from(([127, 0, 0, 1], 8080))),
            scratch_dir,
            indexes,
            limits: ServerLimits::resolve(&args.limits, &file.limits)?,
        })
    }
}

impl ServerLimits {
    fn resolve(cli: &LimitOptions, file: &LimitOptions) -> Result<Self, ConfigError> {
        let defaults = Self::default();

        let waiting = duration(
            "waiting_seconds",
            cli.waiting_seconds
                .or(file.waiting_seconds)
                .unwrap_or(defaults.waiting.as_secs()),
        )?;

        let status_retention = duration(
            "status_retention_seconds",
            cli.status_retention_seconds
                .or(file.status_retention_seconds)
                .unwrap_or(defaults.status_retention.as_secs()),
        )?;

        let io_stall = duration(
            "io_stall_seconds",
            cli.io_stall_seconds
                .or(file.io_stall_seconds)
                .unwrap_or(defaults.io_stall.as_secs()),
        )?;

        let max_run_records = size(
            "max_run_records",
            cli.max_run_records.or(file.max_run_records).unwrap_or(
                u64::try_from(defaults.max_run_records).map_err(|_| {
                    ConfigError::Invalid("default max_run_records exceeds u64".into())
                })?,
            ),
        )?;

        let json_bytes = size(
            "json_bytes",
            cli.json_bytes.or(file.json_bytes).unwrap_or(
                u64::try_from(defaults.json_bytes)
                    .map_err(|_| ConfigError::Invalid("default json_bytes exceeds u64".into()))?,
            ),
        )?;

        let input_buffer_bytes = size(
            "input_buffer_bytes",
            cli.input_buffer_bytes
                .or(file.input_buffer_bytes)
                .unwrap_or(u64::try_from(defaults.input_buffer_bytes).map_err(|_| {
                    ConfigError::Invalid("default input_buffer_bytes exceeds u64".into())
                })?),
        )?;

        let output_buffer_bytes = size(
            "output_buffer_bytes",
            cli.output_buffer_bytes
                .or(file.output_buffer_bytes)
                .unwrap_or(u64::try_from(defaults.output_buffer_bytes).map_err(|_| {
                    ConfigError::Invalid("default output_buffer_bytes exceeds u64".into())
                })?),
        )?;

        let max_line_bytes = size(
            "max_line_bytes",
            cli.max_line_bytes.or(file.max_line_bytes).unwrap_or(
                u64::try_from(defaults.max_line_bytes).map_err(|_| {
                    ConfigError::Invalid("default max_line_bytes exceeds u64".into())
                })?,
            ),
        )?;

        let max_decoded_bytes = positive(
            "max_decoded_bytes",
            cli.max_decoded_bytes
                .or(file.max_decoded_bytes)
                .unwrap_or(defaults.max_decoded_bytes),
        )?;

        let sort_memory_mib = cli.sort_memory_mib.or(file.sort_memory_mib).unwrap_or(
            u64::try_from(defaults.sort_memory_bytes / (1024 * 1024)).map_err(|_| {
                ConfigError::Invalid("default sort memory in MiB exceeds u64".into())
            })?,
        );

        let sort_memory_bytes = size("sort_memory_mib", sort_memory_mib)?
            .checked_mul(1024 * 1024)
            .ok_or_else(|| {
                ConfigError::Invalid("sort_memory_mib exceeds platform byte capacity".into())
            })?;

        Ok(Self {
            waiting,
            status_retention,
            max_run_records,
            json_bytes,
            input_buffer_bytes,
            output_buffer_bytes,
            io_stall,
            sort_memory_bytes,
            max_decoded_bytes,
            max_line_bytes,
        })
    }
}

fn resolve_path(base: &Path, path: &Path) -> PathBuf {
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        base.join(path)
    }
}

fn positive(name: &str, value: u64) -> Result<u64, ConfigError> {
    if value == 0 {
        return Err(ConfigError::Invalid(format!("{name} must be positive")));
    }

    Ok(value)
}

fn size(name: &str, value: u64) -> Result<usize, ConfigError> {
    usize::try_from(positive(name, value)?)
        .map_err(|_| ConfigError::Invalid(format!("{name} exceeds platform capacity")))
}

fn duration(name: &str, seconds: u64) -> Result<Duration, ConfigError> {
    let value = Duration::from_secs(positive(name, seconds)?);

    if Instant::now().checked_add(value).is_none() {
        return Err(ConfigError::Invalid(format!(
            "{name} exceeds clock capacity"
        )));
    }

    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::{ConfigError, ServerArgs, ServerConfig};
    use std::path::Path;

    fn write_config(dir: &Path, text: &str) {
        std::fs::write(dir.join("nuclease.server.toml"), text).expect("write test config");
    }

    #[test]
    fn missing_config_and_no_parent_search() {
        let parent = tempfile::tempdir().expect("create test directory");
        let child = parent.path().join("child");
        std::fs::create_dir(&child).expect("create child directory");
        write_config(parent.path(), "listen = '127.0.0.1:9999'");

        let config =
            ServerConfig::resolve(ServerArgs::default(), &child).expect("resolve default config");

        assert_eq!(config.listen.port(), 8080);
        assert_eq!(config.limits.max_decoded_bytes, 1_099_511_627_776);

        let args = ServerArgs {
            config: Some("missing.toml".into()),
            ..Default::default()
        };

        assert!(matches!(
            ServerConfig::resolve(args, &child),
            Err(ConfigError::Read { .. })
        ));
    }

    #[test]
    fn precedence_and_path_origins() {
        let dir = tempfile::tempdir().expect("create test directory");
        let sub = dir.path().join("config");
        std::fs::create_dir(&sub).expect("create config directory");
        write_config(
            &sub,
            "listen = '127.0.0.1:9000'\nscratch_dir = 'scratch'\n[indexes]\nviral = 'viral.idx'\n[limits]\njson_bytes = 42\nmax_line_bytes = 99\n",
        );

        let mut args = ServerArgs {
            config: Some("config/nuclease.server.toml".into()),
            ..Default::default()
        };
        args.listen = Some("127.0.0.1:9001".parse().expect("valid listener address"));
        args.scratch_dir = Some("override".into());
        args.limits.json_bytes = Some(43);

        let config = ServerConfig::resolve(args, dir.path()).expect("resolve test config");

        assert_eq!(config.listen.port(), 9001);
        assert_eq!(config.scratch_dir, dir.path().join("override"));
        assert_eq!(config.indexes["viral"], sub.join("viral.idx"));
        assert_eq!(config.limits.json_bytes, 43);
        assert_eq!(config.limits.max_line_bytes, 99);

        let args = ServerArgs {
            config: Some("config/nuclease.server.toml".into()),
            ..Default::default()
        };

        assert_eq!(
            ServerConfig::resolve(args, dir.path())
                .expect("resolve test config")
                .scratch_dir,
            sub.join("scratch")
        );
    }

    #[test]
    fn strict_parsing_even_when_overridden() {
        let dir = tempfile::tempdir().expect("create test directory");
        for text in [
            "listen = 42",
            "unknown = true",
            "[limits]\njson_bytes = 'bad'",
            "[limits]\nunknown = 1",
        ] {
            write_config(dir.path(), text);
            let mut args = ServerArgs {
                listen: Some("127.0.0.1:9000".parse().expect("valid listener address")),
                ..Default::default()
            };
            args.limits.json_bytes = Some(12);

            assert!(
                matches!(
                    ServerConfig::resolve(args, dir.path()),
                    Err(ConfigError::Parse { .. })
                ),
                "{text}"
            );
        }
    }

    #[test]
    fn invalid_limits_and_effective_override() {
        let dir = tempfile::tempdir().expect("create test directory");
        for text in [
            "[limits]\njson_bytes = 0",
            "[limits]\nsort_memory_mib = 9223372036854775807",
            "[limits]\nwaiting_seconds = 9223372036854775807",
        ] {
            write_config(dir.path(), text);
            assert!(
                matches!(
                    ServerConfig::resolve(ServerArgs::default(), dir.path()),
                    Err(ConfigError::Invalid(_))
                ),
                "{text}"
            );
        }

        write_config(dir.path(), "[limits]\njson_bytes = 0");
        let mut args = ServerArgs::default();
        args.limits.json_bytes = Some(1);

        assert!(ServerConfig::resolve(args, dir.path()).is_ok());
    }

    #[test]
    fn index_labels_are_bounded_display_names() {
        let dir = tempfile::tempdir().expect("create test directory");
        for label in ["", "a/b", "with space", "é", &"x".repeat(129)] {
            write_config(dir.path(), &format!("[indexes]\n\"{label}\" = 'index'"));
            assert!(
                matches!(
                    ServerConfig::resolve(ServerArgs::default(), dir.path()),
                    Err(ConfigError::Invalid(_))
                ),
                "{label:?}"
            );
        }

        write_config(
            dir.path(),
            &format!(
                "[indexes]\n\"{}\" = 'index'\n\"a_b-c.d\" = 'index'",
                "x".repeat(128)
            ),
        );
        assert!(ServerConfig::resolve(ServerArgs::default(), dir.path()).is_ok());
    }
}
