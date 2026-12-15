use std::{
    env::consts::{ARCH, OS},
    fs::File,
    num::NonZeroU32,
    path::{Path, PathBuf},
    process::Command,
    thread,
    time::{Instant, SystemTime, UNIX_EPOCH},
};

use color_eyre::eyre::{Result, WrapErr, ensure, eyre};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::data::{self, Dataset, sha256};

const FLAGS: [&str; 2] = ["--merge-pairs", "-qqq"];

#[derive(Serialize, Deserialize)]
pub(crate) struct Run {
    pub started_unix_s: u64,
    platform: String,
    available_parallelism: usize,
    flags: Vec<String>,
    pub before: Binary,
    pub after: Option<Binary>,
    pub repetitions: NonZeroU32,
    pub cases: Vec<Case>,
}

#[derive(Serialize, Deserialize)]
pub(crate) struct Binary {
    path: PathBuf,
    pub version: String,
    pub sha256: String,
}

#[derive(Serialize, Deserialize)]
pub(crate) struct Case {
    pub name: String,
    accession: String,
    pub pairs: u32,
    input_sha256: [String; 2],
    output_sha256: String,
    // Every process, including warm-ups, must reproduce this untimed report.
    summary: Value,
    pub samples: Vec<Sample>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub(crate) enum Side {
    Before,
    After,
}

#[derive(Serialize, Deserialize)]
pub(crate) struct Sample {
    pub side: Side,
    pub seconds: f64,
}

impl Binary {
    fn verify(&self) -> Result<()> {
        ensure!(
            sha256(File::open(&self.path)?)? == self.sha256,
            "executable changed during benchmarking: {}",
            self.path.display()
        );
        Ok(())
    }

    fn inspect(path: &Path) -> Result<Self> {
        let path = path
            .canonicalize()
            .wrap_err_with(|| format!("finding {}", path.display()))?;
        let version = Command::new(&path).arg("--version").output()?;
        ensure!(
            version.status.success(),
            "{} --version failed",
            path.display()
        );
        Ok(Self {
            sha256: sha256(File::open(&path)?)?,
            version: String::from_utf8(version.stdout)?.trim().to_owned(),
            path,
        })
    }
}

impl Run {
    pub fn collect(
        root: &Path,
        before: &Path,
        after: Option<&Path>,
        repetitions: NonZeroU32,
    ) -> Result<Self> {
        let mut run = Self {
            started_unix_s: SystemTime::now().duration_since(UNIX_EPOCH)?.as_secs(),
            platform: format!("{OS}-{ARCH}"),
            available_parallelism: thread::available_parallelism()?.get(),
            flags: FLAGS.map(String::from).into(),
            before: Binary::inspect(before)?,
            after: after.map(Binary::inspect).transpose()?,
            repetitions,
            cases: Vec::new(),
        };
        for dataset in data::datasets()? {
            let case = run
                .measure(root, &dataset)
                .wrap_err_with(|| format!("benchmarking {}", dataset.name))?;
            run.cases.push(case);
        }
        run.before.verify()?;
        if let Some(after) = &run.after {
            after.verify()?;
        }
        Ok(run)
    }

    fn measure(&self, root: &Path, dataset: &Dataset) -> Result<Case> {
        let inputs = dataset.inputs(root)?;
        let input_sha256 = compressed_hashes(&inputs)?;
        let summary = trial(&self.before, dataset, &inputs)?.1;
        let mut samples = Vec::new();

        let mut order = vec![(Side::Before, &self.before)];
        if let Some(after) = &self.after {
            ensure!(
                trial(after, dataset, &inputs)?.1 == summary,
                "warm-up reports differ"
            );
            order.push((Side::After, after));
        }
        for _ in 0..self.repetitions.get() {
            for &(side, binary) in &order {
                let (seconds, observed) = trial(binary, dataset, &inputs)?;
                ensure!(observed == summary, "{side:?} report changed after warm-up");
                samples.push(Sample { side, seconds });
            }
            order.reverse();
        }

        ensure!(
            compressed_hashes(&inputs)? == input_sha256,
            "compressed inputs changed during benchmarking"
        );
        Ok(Case {
            name: dataset.name.clone(),
            accession: dataset.accession.clone(),
            pairs: dataset.pairs,
            input_sha256,
            output_sha256: dataset.output_sha256.clone(),
            summary,
            samples,
        })
    }
}

fn compressed_hashes([left, right]: &[PathBuf; 2]) -> Result<[String; 2]> {
    Ok([sha256(File::open(left)?)?, sha256(File::open(right)?)?])
}

fn trial(binary: &Binary, dataset: &Dataset, inputs: &[PathBuf; 2]) -> Result<(f64, Value)> {
    let dir = tempfile::tempdir()?;
    let fastq = dir.path().join("out.fastq");
    let report = dir.path().join("summary.json");
    let [left, right] = inputs;
    let mut command = Command::new(&binary.path);
    command
        .arg("--in1")
        .arg(left)
        .arg("--in2")
        .arg(right)
        .args(FLAGS)
        .arg("--out")
        .arg(&fastq)
        .arg("--summary")
        .arg(&report);

    let seconds = time_process(&mut command)
        .wrap_err_with(|| format!("running {}", binary.path.display()))?;
    check_output(&fastq, &dataset.output_sha256)?;
    let summary = checked_summary(serde_json::from_reader(File::open(report)?)?, dataset.pairs)?;
    Ok((seconds, summary))
}

fn check_output(path: &Path, expected: &str) -> Result<()> {
    let actual = sha256(File::open(path)?)?;
    ensure!(
        actual == expected,
        "FASTQ SHA-256 mismatch: expected {expected}, got {actual}"
    );
    Ok(())
}

fn time_process(command: &mut Command) -> Result<f64> {
    let start = Instant::now();
    let status = command.status()?;
    let seconds = start.elapsed().as_secs_f64();
    ensure!(status.success(), "Nuclease failed: {status}");
    Ok(seconds)
}

fn checked_summary(mut report: Value, pairs: u32) -> Result<Value> {
    ensure!(
        report["pairs_seen"] == pairs && report["reads_seen"] == u64::from(pairs) * 2,
        "expected {pairs} complete input pairs"
    );
    ensure!(report["plan"]["drained"] == true, "plan did not drain");
    let stages = report["plan"]["stages"]
        .as_array()
        .ok_or_else(|| eyre!("missing stage observations"))?;
    let last = stages.last().ok_or_else(|| eyre!("empty plan"))?;
    ensure!(
        stages[0]["code"] == "merge_pairs",
        "missing pair merging stage"
    );
    for (field, key) in [("reads_emitted", "records"), ("bases_emitted", "bases")] {
        ensure!(
            report[field].is_u64() && report[field] == last["emitted"][key],
            "{field} disagrees with final stage"
        );
    }

    let fields = report
        .as_object_mut()
        .ok_or_else(|| eyre!("invalid summary"))?;
    for key in ["elapsed_seconds", "reads_per_second", "bases_per_second"] {
        fields.remove(key);
    }
    Ok(report)
}

#[cfg(test)]
mod tests {
    use std::fs;

    use serde_json::json;

    use super::*;

    #[test]
    fn rejects_a_rebuilt_executable_even_when_the_version_is_unchanged() -> Result<()> {
        let file = tempfile::NamedTempFile::new()?;
        fs::write(file.path(), b"build 1")?;
        let binary = Binary {
            path: file.path().to_owned(),
            version: "nuclease 0.12.0".into(),
            sha256: sha256(File::open(file.path())?)?,
        };
        binary.verify()?;
        fs::write(file.path(), b"build 2")?;
        assert!(binary.verify().is_err());
        Ok(())
    }

    #[test]
    fn rejects_changed_output_even_if_it_has_the_same_length() -> Result<()> {
        let out = tempfile::NamedTempFile::new()?;
        let expected = crate::data::sha256(&b"@a\nA\n+\n!\n"[..])?;
        fs::write(out.path(), b"@a\nT\n+\n!\n")?;
        assert!(check_output(out.path(), &expected).is_err());
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn failed_processes_are_not_timings() {
        assert!(time_process(&mut Command::new("false")).is_err());
    }

    #[test]
    fn timing_changes_are_incidental_but_partial_or_changed_counts_are_not() -> Result<()> {
        let mut report = json!({
            "reads_seen": 2, "pairs_seen": 1, "reads_emitted": 1, "bases_emitted": 20,
            "plan": {"drained": true, "stages": [
                {"code":"merge_pairs", "emitted":{"records":1,"bases":20}}
            ]},
            "elapsed_seconds": 1.0, "reads_per_second": 2.0, "bases_per_second": 42.0
        });
        let expected = checked_summary(report.clone(), 1)?;
        report["elapsed_seconds"] = json!(0.5);
        report["reads_per_second"] = json!(4.);
        report["bases_per_second"] = json!(84.);
        assert_eq!(checked_summary(report.clone(), 1)?, expected);
        assert!(checked_summary(report.clone(), 2).is_err());
        report["reads_emitted"] = json!(2);
        assert!(checked_summary(report.clone(), 1).is_err());
        report["reads_emitted"] = json!(1);
        report["plan"]["drained"] = json!(false);
        assert!(checked_summary(report, 1).is_err());
        Ok(())
    }
}
