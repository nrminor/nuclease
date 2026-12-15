use std::{fmt::Write, fs::File, path::Path};

use color_eyre::eyre::{Result, WrapErr, ensure};

use crate::run::{Case, Run, Side};

pub(crate) fn replay(path: &Path) -> Result<String> {
    let file = File::open(path).wrap_err_with(|| format!("opening {}", path.display()))?;
    render(&serde_json::from_reader(file)?)
}

pub(crate) fn render(run: &Run) -> Result<String> {
    ensure!(!run.cases.is_empty(), "no benchmark cases");
    let mut text = String::new();
    writeln!(
        text,
        "Before: {} ({})",
        run.before.version, run.before.sha256
    )?;
    if let Some(after) = &run.after {
        writeln!(text, "After:  {} ({})", after.version, after.sha256)?;
        if run.before.sha256 == after.sha256 {
            writeln!(text, "Identical binaries: control comparison only.")?;
        }
    }

    let count = run.repetitions.get() as usize;
    for case in &run.cases {
        ensure!(
            case.samples.len() == count * (1 + usize::from(run.after.is_some())),
            "wrong number of samples for {}",
            case.name
        );
        writeln!(
            text,
            "{}: {} pairs, {count} measured per binary",
            case.name, case.pairs
        )?;
        let before = summarize(&mut text, case, Side::Before, count)?;
        if run.after.is_some() {
            let after = summarize(&mut text, case, Side::After, count)?;
            writeln!(text, "  Median before/after: {:.2}x", before / after)?;
        }
    }
    Ok(text)
}

fn summarize(text: &mut String, case: &Case, side: Side, count: usize) -> Result<f64> {
    let mut times: Vec<_> = case
        .samples
        .iter()
        .filter(|sample| sample.side == side)
        .map(|sample| sample.seconds)
        .collect();
    ensure!(
        times.len() == count && times.iter().all(|t| t.is_finite() && *t > 0.0),
        "invalid {side:?} samples for {}",
        case.name
    );
    times.sort_unstable_by(f64::total_cmp);

    // For odd counts both indices refer to the same sample.
    let median = times[(count - 1) / 2].midpoint(times[count / 2]);
    let rate = f64::from(case.pairs) / median;
    writeln!(
        text,
        "  {side:?}: median {median:.3} s (range {:.3}–{:.3} s), {rate:.0} pairs/s",
        times[0],
        times[count - 1]
    )?;
    Ok(median)
}

#[cfg(test)]
mod tests {
    use std::fs;

    use serde_json::json;

    use super::*;

    #[test]
    fn replays_a_comparison_without_binaries_or_inputs_and_rejects_partial_results() -> Result<()> {
        let file = tempfile::NamedTempFile::new()?;
        let mut saved = json!({
            "started_unix_s": 1, "platform": "test", "available_parallelism": 2,
            "flags": ["--merge-pairs", "-qqq"], "repetitions": 2,
            "before": {"path": "gone", "version": "old", "sha256": "a"},
            "after": {"path": "also-gone", "version": "new", "sha256": "b"},
            "cases": [{
                "name": "example", "accession": "test", "pairs": 100,
                "input_sha256": ["r1", "r2"], "output_sha256": "o", "summary": {},
                "samples": [
                    {"side": "before", "seconds": 3.0}, {"side": "after", "seconds": 1.5},
                    {"side": "after", "seconds": 0.5}, {"side": "before", "seconds": 1.0}
                ]
            }]
        });
        fs::write(file.path(), saved.to_string())?;
        let text = replay(file.path())?;
        assert!(text.contains("example"));
        assert!(text.contains("50 pairs/s"));
        assert!(text.contains("100 pairs/s"));
        assert!(text.contains("2.00x"));

        saved["repetitions"] = json!(3);
        fs::write(file.path(), saved.to_string())?;
        assert!(replay(file.path()).is_err());
        Ok(())
    }
}
