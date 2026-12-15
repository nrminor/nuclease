use std::{
    fs::{self, File},
    io::{self, BufRead, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
    process::Command,
};

use color_eyre::eyre::{Result, WrapErr, ensure, eyre};
use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use md5::Md5;
use serde::Deserialize;
use sha2::{Digest, Sha256};
use tempfile::NamedTempFile;

#[derive(Deserialize)]
pub(crate) struct Dataset {
    pub name: String,
    pub accession: String,
    pub pairs: u32,
    ena_directory: String,
    raw_md5: [String; 2],
    decoded_sha256: [String; 2],
    pub output_sha256: String,
}

pub(crate) fn datasets() -> Result<Vec<Dataset>> {
    Ok(serde_json::from_str(include_str!("../datasets.json"))?)
}

impl Dataset {
    fn paths(&self, root: &Path) -> [PathBuf; 2] {
        let dir = root
            .join("subset")
            .join(&self.name)
            .join(format!("{}_pairs", self.pairs));
        [1, 2].map(|mate| {
            dir.join(format!(
                "{}_{}_pairs_{mate}.fastq.gz",
                self.accession, self.pairs
            ))
        })
    }

    pub fn inputs(&self, root: &Path) -> Result<[PathBuf; 2]> {
        let paths = self.paths(root);
        for (path, hash) in paths.iter().zip(&self.decoded_sha256) {
            check_subset(path, hash).wrap_err_with(|| cache_hint(path))?;
        }
        Ok(paths)
    }

    pub fn prepare(&self, root: &Path, fetch: bool) -> Result<()> {
        let raw = root.join("raw").join(&self.name);
        for (i, subset) in self.paths(root).iter().enumerate() {
            let expected = &self.decoded_sha256[i];
            if subset.try_exists()? {
                check_subset(subset, expected).wrap_err_with(|| cache_hint(subset))?;
                continue;
            }
            let name = format!("{}_{}.fastq.gz", self.accession, i + 1);
            let source = raw.join(&name);
            if source.try_exists()? {
                check_source(&source, &self.raw_md5[i]).wrap_err_with(|| cache_hint(&source))?;
            } else {
                ensure!(
                    fetch,
                    "missing {}; run `mise run bench -- fetch` to download it",
                    source.display()
                );
                let url = format!("{}/{name}", self.ena_directory);
                download(&url, &source, &self.raw_md5[i])?;
            }
            prepare_subset(&source, subset, self.pairs, expected)?;
        }
        Ok(())
    }
}

fn cache_hint(path: &Path) -> String {
    format!(
        "cannot use {}; move aside any damaged file, then rerun `mise run bench -- fetch`",
        path.display()
    )
}

pub(crate) fn staging_file(path: &Path) -> Result<NamedTempFile> {
    let dir = path
        .parent()
        .ok_or_else(|| eyre!("no parent for {}", path.display()))?;
    fs::create_dir_all(dir)?;
    Ok(NamedTempFile::new_in(dir)?)
}

fn download(url: &str, path: &Path, md5: &str) -> Result<()> {
    let temp = staging_file(path)?;
    eprintln!("Downloading {url}");
    let status = Command::new("curl")
        .args(["-q", "-fsSL", "--proto", "=https", "--output"])
        .arg(temp.path())
        .arg(url)
        .status()
        .wrap_err("fetch needs curl on PATH")?;
    ensure!(status.success(), "curl failed for {url}: {status}");
    check_source(temp.path(), md5)?;
    temp.persist_noclobber(path)?;
    Ok(())
}

fn check_source(path: &Path, expected: &str) -> Result<()> {
    let mut file = File::open(path).wrap_err_with(|| format!("opening {}", path.display()))?;
    let mut digest = Md5::new();
    io::copy(&mut file, &mut digest)?;
    let actual = format!("{:x}", digest.finalize());
    ensure!(actual == expected, "ENA MD5 mismatch: {}", path.display());
    Ok(())
}

fn prepare_subset(source: &Path, subset: &Path, pairs: u32, expected: &str) -> Result<()> {
    let mut input = BufReader::new(MultiGzDecoder::new(File::open(source)?));
    let temp = staging_file(subset)?;
    let mut writer = GzEncoder::new(BufWriter::new(temp.as_file()), Compression::default());
    let mut line = Vec::new();

    // These pinned ENA files use four FASTQ lines per record.
    for _ in 0..pairs {
        for _ in 0..4 {
            line.clear();
            ensure!(
                input.read_until(b'\n', &mut line)? != 0,
                "short source: {}",
                source.display()
            );
            writer.write_all(&line)?;
        }
    }
    writer.finish()?.flush()?;
    check_subset(temp.path(), expected)?;
    temp.persist_noclobber(subset)?;
    Ok(())
}

pub(crate) fn sha256(mut input: impl Read) -> Result<String> {
    let mut digest = Sha256::new();
    io::copy(&mut input, &mut digest)?;
    Ok(format!("{:x}", digest.finalize()))
}

fn check_subset(path: &Path, expected: &str) -> Result<()> {
    let decoded = MultiGzDecoder::new(File::open(path)?);
    let actual = sha256(decoded).wrap_err_with(|| format!("cannot decode {}", path.display()))?;
    ensure!(
        actual == expected,
        "subset checksum mismatch: {}",
        path.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn offline_preparation_reports_stale_files_without_replacing_them() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dataset = &datasets()?[0];
        let raw = root.path().join("raw").join(&dataset.name);
        fs::create_dir_all(&raw)?;
        let path = raw.join(format!("{}_1.fastq.gz", dataset.accession));
        fs::write(&path, b"partial")?;
        let error = dataset.prepare(root.path(), false).unwrap_err();
        assert!(format!("{error:#}").contains("MD5"));
        assert!(error.to_string().contains("fetch"));
        assert_eq!(fs::read(&path)?, b"partial");
        assert!(!dataset.paths(root.path())[0].exists());
        Ok(())
    }

    #[test]
    fn prepares_only_the_requested_prefix_and_never_publishes_a_bad_subset() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let source = dir.path().join("raw.gz");
        let target = dir.path().join("one.gz");
        let first = b"@a\nAC\n+\nII\n";
        let mut raw = GzEncoder::new(File::create(&source)?, Compression::fast());
        raw.write_all(first)?;
        raw.write_all(b"@b\nA\n+\n!\n")?;
        raw.finish()?;

        let expected = sha256(&first[..])?;
        assert!(prepare_subset(&source, &target, 3, &expected).is_err());
        assert!(prepare_subset(&source, &target, 1, "wrong").is_err());
        assert!(!target.exists());
        prepare_subset(&source, &target, 1, &expected)?;
        check_subset(&target, &expected)
    }

    #[test]
    fn verifies_the_decoded_payload_not_the_gzip_wrapper() -> Result<()> {
        let file = tempfile::NamedTempFile::new()?;
        let mut writer = GzEncoder::new(file.as_file(), Compression::fast());
        writer.write_all(b"abc")?;
        writer.finish()?;

        let sha = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
        check_subset(file.path(), sha)?;
        assert!(check_subset(file.path(), "stale").is_err());
        fs::write(file.path(), b"not a gzip stream")?;
        assert!(check_subset(file.path(), sha).is_err());
        Ok(())
    }
}
