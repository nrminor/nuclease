//! Deacon-backed selection with reusable immutable indexes and per-plan workers.

use std::{
    fs::File,
    io::{self, BufReader, Read},
    path::Path,
    sync::Arc,
};

use deacon::{DEFAULT_KMER_LENGTH, DEFAULT_WINDOW_SIZE, FilterKernel, FilterParams, Index};
use serde::Deserialize;

use crate::{
    error::{InternalError, Result, UnavailableInputError, UsageError, constructors},
    plan::{
        ExecutionStep, FilterStep, PairRelation, PrepareExecutionStep, ReadFilter, RejectionReason,
    },
    record::{RecordPair, RecordView},
};

mod construction;
mod source;

/// Where a requested constructed index should be saved.
#[derive(Clone, Copy)]
pub(crate) enum SaveIndex<'a> {
    /// Append the construction parameters to the reference's complete filename.
    BesideReference,
    /// Save at the supplied destination without replacement.
    At(&'a Path),
}

impl<'a> From<Option<&'a Path>> for SaveIndex<'a> {
    fn from(path: Option<&'a Path>) -> Self {
        path.map_or(Self::BesideReference, Self::At)
    }
}

/// How enrichment and depletion decisions are combined.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum SelectionPolicy {
    /// Require enrichment and reject depletion.
    #[default]
    DepletionVeto,

    /// Keep enrichment hits or reads without depletion hits.
    EnrichmentRescue,
}

const DEFAULT_MIN_HITS: usize = 2;

#[derive(Clone)]
struct SelectionIndex {
    index: Arc<Index>,
    min_hits: usize,
}

/// Immutable selection definition shared by independently prepared workers.
#[derive(Clone)]
pub(crate) struct MinimizerFilter {
    enrich: Option<SelectionIndex>,
    deplete: Option<SelectionIndex>,
    policy: SelectionPolicy,
}

impl MinimizerFilter {
    /// Load a prebuilt index once for reuse across uploaded runs.
    #[cfg(feature = "server")]
    pub(crate) fn load_shared(path: &Path) -> Result<Arc<Index>> {
        Ok(load_index(path, "configured", DEFAULT_MIN_HITS)?.index)
    }

    /// Prepare per-run selection from shared immutable indexes and optional overrides.
    #[cfg(feature = "server")]
    pub(crate) fn from_shared(
        enrich: Option<Arc<Index>>,
        deplete: Option<Arc<Index>>,
        enrich_min_hits: Option<usize>,
        deplete_min_hits: Option<usize>,
        policy: Option<SelectionPolicy>,
    ) -> Result<Option<Self>> {
        for (present, hits, role) in [
            (enrich.is_some(), enrich_min_hits, "enrichment"),
            (deplete.is_some(), deplete_min_hits, "depletion"),
        ] {
            if hits == Some(0) {
                return Err(UsageError::ZeroSelectionThreshold { role }.into());
            }

            if hits.is_some() && !present {
                return Err(UsageError::SelectionThresholdRequiresSource { role }.into());
            }
        }

        if policy.is_some() && (enrich.is_none() || deplete.is_none()) {
            return Err(UsageError::SelectionPolicyRequiresSources.into());
        }

        if enrich.is_none() && deplete.is_none() {
            return Ok(None);
        }

        Ok(Some(Self {
            enrich: enrich.map(|index| SelectionIndex {
                index,
                min_hits: enrich_min_hits.unwrap_or(DEFAULT_MIN_HITS),
            }),
            deplete: deplete.map(|index| SelectionIndex {
                index,
                min_hits: deplete_min_hits.unwrap_or(DEFAULT_MIN_HITS),
            }),
            policy: policy.unwrap_or_default(),
        }))
    }

    /// Check that prepared indexes carry the requested per-run selection settings.
    pub(crate) fn matches_settings(
        &self,
        enrich_min_hits: Option<usize>,
        deplete_min_hits: Option<usize>,
        policy: Option<SelectionPolicy>,
    ) -> bool {
        for (index, requested) in [
            (self.enrich.as_ref(), enrich_min_hits),
            (self.deplete.as_ref(), deplete_min_hits),
        ] {
            match index {
                Some(index) if index.min_hits == requested.unwrap_or(DEFAULT_MIN_HITS) => {}
                None if requested.is_none() => {}
                _ => return false,
            }
        }

        self.policy == policy.unwrap_or_default()
            && (policy.is_none() || (self.enrich.is_some() && self.deplete.is_some()))
    }

    /// Configure index paths, thresholds, and policy through named builder methods.
    pub(crate) fn builder<'a>() -> MinimizerFilterBuilder<'a> {
        MinimizerFilterBuilder::default()
    }

    /// Load explicitly configured indexes into a reusable filter definition.
    ///
    /// Returns `None` when both paths are absent. Thresholds for supplied indexes must be positive.
    /// Prefer [`Self::builder`] when assembling configuration from individual settings.
    pub(crate) fn load(
        enrich_path: Option<&Path>,
        enrich_min_hits: usize,
        deplete_path: Option<&Path>,
        deplete_min_hits: usize,
        policy: SelectionPolicy,
    ) -> Result<Option<Self>> {
        for (path, hits, role) in [
            (enrich_path, enrich_min_hits, "enrichment"),
            (deplete_path, deplete_min_hits, "depletion"),
        ] {
            if path.is_some() && hits == 0 {
                return Err(UsageError::ZeroSelectionThreshold { role }.into());
            }
        }

        source::reject_same_sources(enrich_path, deplete_path)?;
        let enrich = enrich_path
            .map(|path| load_index(path, "enrichment", enrich_min_hits))
            .transpose()?;
        let deplete = deplete_path
            .map(|path| load_index(path, "depletion", deplete_min_hits))
            .transpose()?;
        if enrich.is_none() && deplete.is_none() {
            return Ok(None);
        }

        Ok(Some(Self {
            enrich,
            deplete,
            policy,
        }))
    }
}

/// Borrowed index paths and optional overrides for a minimizer filter.
#[derive(Default)]
#[must_use]
pub(crate) struct MinimizerFilterBuilder<'a> {
    enrich_index: Option<&'a Path>,
    enrich_min_hits: Option<usize>,
    deplete_index: Option<&'a Path>,
    deplete_min_hits: Option<usize>,
    policy: Option<SelectionPolicy>,
    k: Option<u8>,
    w: Option<u8>,
    save_enrich: Option<SaveIndex<'a>>,
    save_deplete: Option<SaveIndex<'a>>,
}

impl<'a> MinimizerFilterBuilder<'a> {
    /// Set the enrichment index or reference path.
    pub(crate) fn enrich_index(mut self, path: impl Into<Option<&'a Path>>) -> Self {
        self.enrich_index = path.into();
        self
    }

    /// Set the enrichment hit threshold; `None` uses the default of two hits.
    pub(crate) fn enrich_min_hits(mut self, hits: impl Into<Option<usize>>) -> Self {
        self.enrich_min_hits = hits.into();
        self
    }

    /// Set the depletion index or reference path.
    pub(crate) fn deplete_index(mut self, path: impl Into<Option<&'a Path>>) -> Self {
        self.deplete_index = path.into();
        self
    }

    /// Set the depletion hit threshold; `None` uses the default of two hits.
    pub(crate) fn deplete_min_hits(mut self, hits: impl Into<Option<usize>>) -> Self {
        self.deplete_min_hits = hits.into();
        self
    }

    /// Set the combination policy; `None` uses depletion veto.
    pub(crate) fn policy(mut self, policy: impl Into<Option<SelectionPolicy>>) -> Self {
        self.policy = policy.into();
        self
    }

    /// Override shared construction parameters; prebuilt indexes remain authoritative.
    pub(crate) fn construction_parameters(mut self, k: Option<u8>, w: Option<u8>) -> Self {
        self.k = k;
        self.w = w;
        self
    }

    /// Request enrichment saving at the selected destination.
    pub(crate) fn save_enrich_index(mut self, path: Option<SaveIndex<'a>>) -> Self {
        self.save_enrich = path;
        self
    }

    /// Request depletion saving at the selected destination.
    pub(crate) fn save_deplete_index(mut self, path: Option<SaveIndex<'a>>) -> Self {
        self.save_deplete = path;
        self
    }

    /// Prepare sources sequentially, saving only on request and never replacing outputs.
    ///
    /// Supply every other file output so index saves cannot collide with them. Read
    /// decoding and output creation must start only after this method succeeds.
    pub(crate) fn build(self, other_outputs: &[Option<&Path>]) -> Result<Option<MinimizerFilter>> {
        for (path, hits, save, role) in [
            (
                self.enrich_index,
                self.enrich_min_hits,
                self.save_enrich,
                "enrichment",
            ),
            (
                self.deplete_index,
                self.deplete_min_hits,
                self.save_deplete,
                "depletion",
            ),
        ] {
            if path.is_some() && hits == Some(0) {
                return Err(UsageError::ZeroSelectionThreshold { role }.into());
            }

            if path.is_none() && save.is_some() {
                return Err(UsageError::SaveRequiresReference { role }.into());
            }
        }

        source::reject_same_sources(self.enrich_index, self.deplete_index)?;
        let k = self.k.unwrap_or(DEFAULT_KMER_LENGTH);
        let w = self.w.unwrap_or(DEFAULT_WINDOW_SIZE);
        let enrich = self
            .enrich_index
            .map(|path| source::Source::open(path, "enrichment", self.save_enrich, k, w))
            .transpose()?;
        let deplete = self
            .deplete_index
            .map(|path| source::Source::open(path, "depletion", self.save_deplete, k, w))
            .transpose()?;
        let constructs = enrich.as_ref().is_some_and(source::Source::is_reference)
            || deplete.as_ref().is_some_and(source::Source::is_reference);
        if !constructs {
            drop((enrich, deplete));
            if self.k.is_some() || self.w.is_some() {
                tracing::warn!(
                    "index construction settings are unused: no reference source supplied"
                );
            }

            return MinimizerFilter::load(
                self.enrich_index,
                self.enrich_min_hits.unwrap_or(DEFAULT_MIN_HITS),
                self.deplete_index,
                self.deplete_min_hits.unwrap_or(DEFAULT_MIN_HITS),
                self.policy.unwrap_or_default(),
            );
        }

        // Validate shared settings before either construction or publication.
        deacon::Minimizers::new(k, w).map_err(|source| UsageError::IndexParameters {
            k,
            w,
            source: source.into_boxed_dyn_error(),
        })?;
        let saved_paths = [
            enrich
                .as_ref()
                .and_then(source::Source::save_path)
                .map(Path::to_path_buf),
            deplete
                .as_ref()
                .and_then(source::Source::save_path)
                .map(Path::to_path_buf),
        ];
        let saves = saved_paths.each_ref().map(|path| path.as_deref());
        source::validate_destinations(&saves, other_outputs)?;
        let enrich = enrich
            .map(|source| source.prepare(k, w, self.enrich_min_hits.unwrap_or(DEFAULT_MIN_HITS)))
            .transpose()?;
        let deplete = deplete
            .map(|source| source.prepare(k, w, self.deplete_min_hits.unwrap_or(DEFAULT_MIN_HITS)))
            .transpose()?;
        // Also check resolved file identity after publication (e.g. a case-insensitive
        // filesystem may resolve differently spelled, previously absent outputs).
        source::validate_published_outputs(&saves, other_outputs)?;
        Ok(Some(MinimizerFilter {
            enrich,
            deplete,
            policy: self.policy.unwrap_or_default(),
        }))
    }
}

fn load_index(path: &Path, role: &'static str, min_hits: usize) -> Result<SelectionIndex> {
    let file = File::open(path).map_err(|source| UnavailableInputError::SelectionIndex {
        role,
        path: path.to_path_buf(),
        source,
    })?;
    let mut reader = BufReader::with_capacity(
        1 << 20,
        ErrorRecordingReader {
            inner: file,
            error_kind: None,
        },
    );
    let index = deacon::load_index(&mut reader).map_err(|source| {
        constructors::index_load_error(
            role,
            path,
            reader.get_ref().error_kind,
            source.into_boxed_dyn_error(),
        )
    })?;
    Ok(SelectionIndex {
        index: Arc::new(index),
        min_hits,
    })
}

/// Wraps a reader so index loading can distinguish read failures from malformed data.
///
/// With the pinned Deacon version, Bincode keeps some underlying I/O errors out
/// of the standard error chain. Walking `Error::source()` can therefore miss a
/// real read failure and misreport it as a corrupt index. Inspecting Bincode's
/// concrete error type would require a direct dependency just for this check.
///
/// Instead, this wrapper records the error kind at read time and leaves the read
/// result unchanged. [`constructors::index_load_error`] uses that record to
/// classify a failed load while retaining Deacon's original error context.
///
/// A successful read clears the record. Otherwise, an interrupted read that the
/// decoder retried successfully could cause a later malformed-index error to be
/// reported as an I/O failure.
struct ErrorRecordingReader<R> {
    inner: R,
    error_kind: Option<io::ErrorKind>,
}

impl<R: Read> Read for ErrorRecordingReader<R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let result = self.inner.read(buffer);
        // Clear failures recovered by the decoder, including retried interrupted reads.
        self.error_kind = result.as_ref().err().map(io::Error::kind);
        result
    }
}

fn prepare_index(index: &SelectionIndex) -> Result<FilterKernel> {
    FilterKernel::new(
        Arc::clone(&index.index),
        FilterParams {
            deplete: false,
            abs_threshold: index.min_hits,
            rel_threshold: 0.0,
            prefix_length: 0,
        },
    )
    .map_err(|source| {
        InternalError::SelectionWorker {
            source: source.into_boxed_dyn_error(),
        }
        .into()
    })
}

impl PrepareExecutionStep for MinimizerFilter {
    // Only immutable indexes are shared. Each Deacon kernel owns its scratch
    // and resets classification state for each read or pair.
    fn independent(&self) -> bool {
        true
    }

    fn prepare(&self) -> Result<Box<dyn ExecutionStep>> {
        Ok(Box::new(FilterStep(MinimizerWorker {
            enrich: self.enrich.as_ref().map(prepare_index).transpose()?,
            deplete: self.deplete.as_ref().map(prepare_index).transpose()?,
            policy: self.policy,
        })))
    }
}

struct MinimizerWorker {
    enrich: Option<FilterKernel>,
    deplete: Option<FilterKernel>,
    policy: SelectionPolicy,
}

#[derive(Debug)]
struct NotSelected;
impl RejectionReason for NotSelected {
    fn code(&self) -> &'static str {
        "not_selected"
    }
}

impl MinimizerWorker {
    fn keep(&mut self, mut matches: impl FnMut(&mut FilterKernel) -> bool) -> bool {
        match (&mut self.enrich, &mut self.deplete) {
            (Some(enrich), Some(deplete)) => match self.policy {
                SelectionPolicy::DepletionVeto => matches(enrich) && !matches(deplete),
                SelectionPolicy::EnrichmentRescue => matches(enrich) || !matches(deplete),
            },
            (Some(enrich), None) => matches(enrich),
            (None, Some(deplete)) => !matches(deplete),
            (None, None) => true,
        }
    }
}

impl ReadFilter for MinimizerWorker {
    fn code(&self) -> &'static str {
        "selection"
    }

    type Reason = NotSelected;
    fn evaluate(&mut self, record: &RecordView<'_>) -> std::result::Result<(), Self::Reason> {
        self.keep(|kernel| kernel.classify_read(record.sequence()).is_match)
            .then_some(())
            .ok_or(NotSelected)
    }
    fn evaluate_pair(&mut self, pair: &RecordPair<'_>) -> PairRelation<Self::Reason> {
        PairRelation::WholePair(
            self.keep(|kernel| {
                kernel
                    .classify_pair(pair.left().sequence(), pair.right().sequence())
                    .is_match
            })
            .then_some(())
            .ok_or(NotSelected),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::{ErrorRecordingReader, MinimizerFilter, SelectionPolicy};
    use crate::{
        error::{Result, RunError, UsageError, constructors},
        observer::RunObserver,
        plan::{ActiveUnit, BuildPlan, Execute, ExecutionOutcome, OrphanPolicy, Plan},
        record::{RecordPair, RecordView},
    };
    use deacon::{Index, MinimizerVec};
    use std::{
        io::{self, BufReader, Read},
        path::{Path, PathBuf},
        process::ExitCode,
    };

    struct ErrorInjectingReader<'a> {
        before: &'a [u8],
        error: Option<io::ErrorKind>,
        after: &'a [u8],
    }

    impl Read for ErrorInjectingReader<'_> {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            if buffer.is_empty() || !self.before.is_empty() {
                return self.before.read(buffer);
            }
            if let Some(kind) = self.error.take() {
                return Err(io::Error::from(kind));
            }
            self.after.read(buffer)
        }
    }

    fn decode_index(reader: impl Read) -> Result<Index> {
        let mut reader = BufReader::new(ErrorRecordingReader {
            inner: reader,
            error_kind: None,
        });
        deacon::load_index(&mut reader).map_err(|source| {
            constructors::index_load_error(
                "enrichment",
                Path::new("enrich.idx"),
                reader.get_ref().error_kind,
                source.into_boxed_dyn_error(),
            )
        })
    }

    fn index_bytes() -> Vec<u8> {
        let index = Index::from_minimizers(3, 1, MinimizerVec::U64(vec![0, 21])).expect("index");
        let mut bytes = Vec::new();
        deacon::write_index(&index, &mut bytes).expect("serialize index");
        bytes
    }

    #[test]
    fn index_load_classifies_read_failures_at_every_offset() {
        let bytes = index_bytes();
        for (kind, expected_status) in [
            (io::ErrorKind::PermissionDenied, 74),
            (io::ErrorKind::Other, 74),
            (io::ErrorKind::UnexpectedEof, 65),
        ] {
            for offset in 0..bytes.len() {
                let error = decode_index(ErrorInjectingReader {
                    before: &bytes[..offset],
                    error: Some(kind),
                    after: &[],
                })
                .expect_err("read failure");
                assert_eq!(
                    error.exit_code(),
                    ExitCode::from(expected_status),
                    "{kind:?} at {offset}",
                );
            }
        }
    }

    #[test]
    fn recovered_interruptions_preserve_index_load_outcomes() {
        let valid = index_bytes();
        for (bytes, succeeds) in [
            (valid.as_slice(), true),
            (b"bad".as_slice(), false),
            (&valid[..2], false),
        ] {
            for offset in 1..bytes.len() {
                let result = decode_index(ErrorInjectingReader {
                    before: &bytes[..offset],
                    error: Some(io::ErrorKind::Interrupted),
                    after: &bytes[offset..],
                });
                if succeeds {
                    assert!(result.is_ok(), "interrupted at {offset}");
                } else {
                    let error = result.expect_err("malformed index");
                    assert_eq!(error.exit_code(), ExitCode::from(65), "at {offset}");
                }
            }
        }

        // Deacon's initial fill_buf does not retry an interrupted read.
        let error = decode_index(ErrorInjectingReader {
            before: &[],
            error: Some(io::ErrorKind::Interrupted),
            after: &valid,
        })
        .expect_err("unrecovered interruption");
        assert_eq!(error.exit_code(), ExitCode::from(74));
    }

    // Exact indexes constructed with the pinned Deacon library API, not an independent producer.
    fn index(dir: &Path, name: &str, values: Vec<u64>) -> PathBuf {
        let path = dir.join(name);
        let index = Index::from_minimizers(3, 1, MinimizerVec::U64(values)).expect("index");
        deacon::write_index_to_path(&index, &path).expect("write index");
        path
    }

    #[test]
    fn builder_defaults_and_raw_constructor_validate_before_loading() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = index(dir.path(), "index", vec![0, 21]);
        let built = MinimizerFilter::builder()
            .enrich_index(path.as_path())
            .build(&[])
            .expect("builder")
            .expect("filter");
        let raw = MinimizerFilter::load(Some(&path), 2, None, 2, SelectionPolicy::DepletionVeto)
            .expect("raw")
            .expect("filter");
        for filter in [built, raw] {
            let mut plan = Plan::new().step(filter).build().expect("build");
            let record = RecordView::new(b"read", b"AAA", b"III");
            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            let mut seen = false;
            plan.execute(
                ActiveUnit::Single(record),
                &mut observer,
                &mut |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                    seen = true;
                    assert_eq!(outcome.emitted().count(), 0);
                    Ok(())
                },
            )
            .expect("execute");
            assert!(seen);
        }
        let missing = dir.path().join("missing");
        for result in [
            MinimizerFilter::load(
                Some(&missing),
                1,
                Some(&missing),
                0,
                SelectionPolicy::default(),
            ),
            MinimizerFilter::builder()
                .enrich_index(missing.as_path())
                .enrich_min_hits(0)
                .build(&[]),
        ] {
            assert!(matches!(
                result,
                Err(RunError::Usage(UsageError::ZeroSelectionThreshold { .. }))
            ));
        }
        assert!(
            MinimizerFilter::load(None, 0, None, 0, SelectionPolicy::default())
                .expect("empty")
                .is_none()
        );
    }

    #[test]
    fn selection_truth_table_and_independent_builds() {
        let dir = tempfile::tempdir().expect("tempdir");
        let enrich = index(dir.path(), "enrich", vec![0]);
        let deplete = index(dir.path(), "deplete", vec![21]);
        for policy in [
            SelectionPolicy::DepletionVeto,
            SelectionPolicy::EnrichmentRescue,
        ] {
            for (e_index, d_index) in [(false, false), (true, false), (false, true), (true, true)] {
                let selection = MinimizerFilter::builder()
                    .enrich_index(e_index.then_some(enrich.as_path()))
                    .deplete_index(d_index.then_some(deplete.as_path()))
                    .enrich_min_hits(1)
                    .deplete_min_hits(1)
                    .policy(policy)
                    .build(&[])
                    .expect("load");
                let recipe = if let Some(selection) = selection {
                    Plan::new().step(selection)
                } else {
                    Plan::new()
                };
                let mut first = recipe.build().expect("first worker");
                let mut second = recipe.build().expect("second worker");
                drop(recipe);
                for plan in [&mut first, &mut second] {
                    let mut observer = RunObserver::new("test".to_owned());
                    plan.bind(&mut observer)
                        .expect("a fresh execution should initialize an unused observer");
                    for (seq, e, d) in [
                        (b"NNN".as_slice(), false, false),
                        (b"AAA", true, false),
                        (b"CCC", false, true),
                        (b"AAANCCC", true, true),
                    ] {
                        let keep = match (e_index, d_index, policy) {
                            (false, false, _) => true,
                            (true, false, _) => e,
                            (false, true, _) => !d,
                            (true, true, SelectionPolicy::DepletionVeto) => e && !d,
                            (true, true, SelectionPolicy::EnrichmentRescue) => e || !d,
                        };
                        let quality = vec![b'I'; seq.len()];
                        let record = RecordView::new(b"read", seq, &quality);
                        let mut seen = false;
                        plan.execute(
                            ActiveUnit::Single(record),
                            &mut observer,
                            &mut |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                                seen = true;
                                assert_eq!(
                                    outcome.emitted().count(),
                                    usize::from(keep),
                                    "{policy:?} {e_index} {d_index} {seq:?}"
                                );
                                Ok(())
                            },
                        )
                        .expect("execute");
                        assert!(seen);
                    }
                }
            }
        }
    }

    #[test]
    fn pairs_pool_distinct_evidence_and_are_atomic() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = index(dir.path(), "enrich", vec![0, 21]);
        for policy in [OrphanPolicy::DropPair, OrphanPolicy::EmitOrphan] {
            let recipe = Plan::new()
                .step(
                    MinimizerFilter::builder()
                        .enrich_index(path.as_path())
                        .build(&[])
                        .expect("load")
                        .expect("filter"),
                )
                .orphan_policy(policy);
            let mut plan = recipe.build().expect("worker");
            let mut observer = RunObserver::new("test".to_owned());
            plan.bind(&mut observer)
                .expect("a fresh execution should initialize an unused observer");
            for (left, right, keep) in [
                (b"AAA".as_slice(), b"CCC".as_slice(), true),
                (b"CCC", b"AAA", true),
                (b"AAA", b"AAA", false),
                (b"AAA", b"NNN", false),
            ] {
                let left = RecordView::new(b"read", left, b"III");
                let right = RecordView::new(b"read", right, b"III");
                let pair = RecordPair::try_new(left.into(), right.into()).expect("pair");
                let previous_rejected = observer.reads_rejected;
                let mut seen = false;
                plan.execute(
                    ActiveUnit::Pair(pair),
                    &mut observer,
                    &mut |outcome: &ExecutionOutcome<'_>, _: &mut RunObserver| {
                        seen = true;
                        assert_eq!(outcome.emitted().count(), if keep { 2 } else { 0 });
                        assert_eq!(outcome.rejection_count(), usize::from(!keep));
                        Ok(())
                    },
                )
                .expect("execute");
                assert!(seen);
                assert_eq!(
                    observer.reads_rejected - previous_rejected,
                    if keep { 0 } else { 2 }
                );
                assert_eq!(observer.reads_suppressed, 0);
            }
        }
    }
}
