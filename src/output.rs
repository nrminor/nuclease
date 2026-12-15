//! Output selection, construction, and record-writing abstractions.

use std::{
    fs::File,
    io::{self, BufWriter, Write},
    marker::PhantomData,
    path::{Path, PathBuf},
};

#[cfg(feature = "cli")]
use clap::ValueEnum;
use flate2::{Compression, write::GzEncoder};
use serde::Deserialize;
use thiserror::Error;

#[cfg(feature = "server")]
use crate::control::RunControl;

use crate::{
    error::{InternalError, IoError, OutputDestination, Result, RunError, UsageError},
    observer::RunObserver,
    plan::{EmittedUnit, ExecutionOutcome, UnitOutput},
    record::{RecordView, SequenceRecordRef},
};

/// Raw output arguments selected by the CLI before they are resolved into valid output handles.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct OutputArgs {
    format: OutputFormat,
    encoding: Option<OutputEncoding>,
    out: Option<PathBuf>,
    out1: Option<PathBuf>,
    out2: Option<PathBuf>,
}

impl OutputArgs {
    /// Construct raw output arguments from CLI-provided selections.
    pub fn new(
        format: OutputFormat,
        encoding: Option<OutputEncoding>,
        out: Option<PathBuf>,
        out1: Option<PathBuf>,
        out2: Option<PathBuf>,
    ) -> Self {
        Self {
            format,
            encoding,
            out,
            out1,
            out2,
        }
    }

    fn resolved_single_encoding(&self) -> OutputEncoding {
        if let Some(encoding) = self.encoding {
            return encoding;
        }

        self.out
            .as_ref()
            .map_or(OutputEncoding::Plain, |path| infer_encoding_from_path(path))
    }

    fn resolved_paired_encoding(&self) -> Result<OutputEncoding> {
        if let Some(encoding) = self.encoding {
            return Ok(encoding);
        }

        match (&self.out, &self.out1, &self.out2) {
            (Some(path), None, None) => Ok(infer_encoding_from_path(path)),
            (None, Some(r1), Some(r2)) => {
                let e1 = infer_encoding_from_path(r1);
                let e2 = infer_encoding_from_path(r2);
                if e1 != e2 {
                    return Err(UsageError::PairedEncodingMismatch {
                        out1: r1.clone(),
                        encoding1: e1.label(),
                        out2: r2.clone(),
                        encoding2: e2.label(),
                    }
                    .into());
                }
                Ok(e1)
            }
            _ => Ok(OutputEncoding::Plain),
        }
    }

    /// Resolve runtime-selected single-end output arguments into an opened output handle.
    ///
    /// Missing format and encoding selections are filled in by builder defaults when this method
    /// drives the typestate builder.
    ///
    /// # Errors
    ///
    /// Returns an error when the raw output arguments describe an invalid single-end output
    /// combination or when the selected sink cannot be opened.
    pub fn resolve_single(self) -> Result<SingleOutputHandle> {
        let encoding = self.resolved_single_encoding();
        match (&self.out, &self.out1, &self.out2) {
            (None, None, None) => match (self.format, encoding) {
                (OutputFormat::Fastq, OutputEncoding::Plain) => {
                    OutputBuilder::new().single().stdout().build()
                }
                (OutputFormat::Fastq, OutputEncoding::Gzip) => {
                    OutputBuilder::new().single().stdout().gzip().build()
                }
                (OutputFormat::Fasta, OutputEncoding::Plain) => {
                    OutputBuilder::new().single().stdout().fasta().build()
                }
                (OutputFormat::Fasta, OutputEncoding::Gzip) => OutputBuilder::new()
                    .single()
                    .stdout()
                    .fasta()
                    .gzip()
                    .build(),
            },
            (Some(path), None, None) => match (self.format, encoding) {
                (OutputFormat::Fastq, OutputEncoding::Plain) => {
                    OutputBuilder::new().single().file(path.clone()).build()
                }
                (OutputFormat::Fastq, OutputEncoding::Gzip) => OutputBuilder::new()
                    .single()
                    .file(path.clone())
                    .gzip()
                    .build(),
                (OutputFormat::Fasta, OutputEncoding::Plain) => OutputBuilder::new()
                    .single()
                    .file(path.clone())
                    .fasta()
                    .build(),
                (OutputFormat::Fasta, OutputEncoding::Gzip) => OutputBuilder::new()
                    .single()
                    .file(path.clone())
                    .fasta()
                    .gzip()
                    .build(),
            },
            _ => Err(UsageError::SingleOutputDestination.into()),
        }
    }

    /// Resolve runtime-selected paired-end output arguments into an opened output handle.
    ///
    /// Missing format and encoding selections are filled in by builder defaults when this method
    /// drives the typestate builder.
    ///
    /// # Errors
    ///
    /// Returns an error when the raw output arguments describe an invalid paired-end output
    /// combination or when the selected sinks cannot be opened.
    pub fn resolve_paired(self) -> Result<PairedOutputHandle> {
        let encoding = self.resolved_paired_encoding()?;
        match (&self.out, &self.out1, &self.out2) {
            (None, None, None) => match (self.format, encoding) {
                (OutputFormat::Fastq, OutputEncoding::Plain) => {
                    OutputBuilder::new().paired().interleaved_stdout().build()
                }
                (OutputFormat::Fastq, OutputEncoding::Gzip) => OutputBuilder::new()
                    .paired()
                    .interleaved_stdout()
                    .gzip()
                    .build(),
                (OutputFormat::Fasta, OutputEncoding::Plain) => OutputBuilder::new()
                    .paired()
                    .interleaved_stdout()
                    .fasta()
                    .build(),
                (OutputFormat::Fasta, OutputEncoding::Gzip) => OutputBuilder::new()
                    .paired()
                    .interleaved_stdout()
                    .fasta()
                    .gzip()
                    .build(),
            },
            (Some(path), None, None) => match (self.format, encoding) {
                (OutputFormat::Fastq, OutputEncoding::Plain) => OutputBuilder::new()
                    .paired()
                    .interleaved_file(path.clone())
                    .build(),
                (OutputFormat::Fastq, OutputEncoding::Gzip) => OutputBuilder::new()
                    .paired()
                    .interleaved_file(path.clone())
                    .gzip()
                    .build(),
                (OutputFormat::Fasta, OutputEncoding::Plain) => OutputBuilder::new()
                    .paired()
                    .interleaved_file(path.clone())
                    .fasta()
                    .build(),
                (OutputFormat::Fasta, OutputEncoding::Gzip) => OutputBuilder::new()
                    .paired()
                    .interleaved_file(path.clone())
                    .fasta()
                    .gzip()
                    .build(),
            },
            (None, Some(r1), Some(r2)) => match (self.format, encoding) {
                (OutputFormat::Fastq, OutputEncoding::Plain) => OutputBuilder::new()
                    .paired()
                    .split_files(r1.clone(), r2.clone())
                    .build(),
                (OutputFormat::Fastq, OutputEncoding::Gzip) => OutputBuilder::new()
                    .paired()
                    .split_files(r1.clone(), r2.clone())
                    .gzip()
                    .build(),
                (OutputFormat::Fasta, OutputEncoding::Plain) => OutputBuilder::new()
                    .paired()
                    .split_files(r1.clone(), r2.clone())
                    .fasta()
                    .build(),
                (OutputFormat::Fasta, OutputEncoding::Gzip) => OutputBuilder::new()
                    .paired()
                    .split_files(r1.clone(), r2.clone())
                    .fasta()
                    .gzip()
                    .build(),
            },
            _ => Err(InternalError::CliInvariant {
                detail: "paired output arguments violated Clap's requires/conflicts contract"
                    .to_owned(),
            }
            .into()),
        }
    }
}

fn infer_encoding_from_path(path: &Path) -> OutputEncoding {
    if path.extension().is_some_and(|ext| ext == "gz") {
        OutputEncoding::Gzip
    } else {
        OutputEncoding::Plain
    }
}

/// Output record format.
#[derive(Copy, Clone, Debug, Deserialize, Eq, PartialEq)]
#[cfg_attr(feature = "cli", derive(ValueEnum))]
#[serde(rename_all = "lowercase")]
pub enum OutputFormat {
    /// Emit FASTQ records with qualities.
    Fastq,

    /// Emit FASTA records without qualities.
    Fasta,
}

/// Output encoding wrapped around the selected output format.
#[derive(Copy, Clone, Debug, Deserialize, Eq, PartialEq)]
#[cfg_attr(feature = "cli", derive(ValueEnum))]
#[serde(rename_all = "lowercase")]
pub enum OutputEncoding {
    /// Plain uncompressed bytes.
    Plain,

    /// Gzip-compressed bytes.
    Gzip,
}

/// Fully resolved representation of an HTTP output stream.
#[cfg(feature = "server")]
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct OutputSettings {
    /// Sequence record format.
    pub format: OutputFormat,

    /// Payload encoding, independent of HTTP content coding.
    pub encoding: OutputEncoding,
}

#[cfg(feature = "server")]
impl Default for OutputSettings {
    fn default() -> Self {
        Self {
            format: OutputFormat::Fastq,
            encoding: OutputEncoding::Plain,
        }
    }
}

impl OutputEncoding {
    const fn label(self) -> &'static str {
        match self {
            Self::Plain => "plain",
            Self::Gzip => "gzip",
        }
    }
}

/// Typestate marker for an unset builder axis.
pub struct Unset;
/// Typestate marker for single-end output.
pub struct Single;
/// Typestate marker for paired-end output.
pub struct Paired;
/// Typestate marker for stdout destination.
pub struct Stdout;
/// Typestate marker for single-file destination.
pub struct FileOutput;
/// Typestate marker for split paired-file destination.
pub struct FilePair;
/// Typestate marker for default output format.
pub struct DefaultFormat;
/// Typestate marker for default output encoding.
pub struct DefaultEncoding;
/// Typestate marker for FASTQ format.
pub struct Fastq;
/// Typestate marker for FASTA format.
pub struct Fasta;
/// Typestate marker for plain output encoding.
pub struct Plain;
/// Typestate marker for gzip output encoding.
pub struct Gzip;

/// Typestate builder for output construction.
pub struct OutputBuilder<L, D, F, E> {
    out: Option<PathBuf>,
    out1: Option<PathBuf>,
    out2: Option<PathBuf>,
    _marker: PhantomData<(L, D, F, E)>,
}

impl OutputBuilder<Unset, Unset, Unset, Unset> {
    /// Construct a new typestate builder with no selections applied yet.
    pub const fn new() -> Self {
        Self {
            out: None,
            out1: None,
            out2: None,
            _marker: PhantomData,
        }
    }

    /// Begin constructing a single-end output.
    pub fn single(self) -> OutputPlan<Single, Unset, DefaultFormat, DefaultEncoding> {
        let OutputBuilder { .. } = self;
        OutputPlan::new(OutputBuilder {
            out: None,
            out1: None,
            out2: None,
            _marker: PhantomData,
        })
    }

    /// Begin constructing a paired-end output.
    pub fn paired(self) -> OutputPlan<Paired, Unset, DefaultFormat, DefaultEncoding> {
        let OutputBuilder { .. } = self;
        OutputPlan::new(OutputBuilder {
            out: None,
            out1: None,
            out2: None,
            _marker: PhantomData,
        })
    }
}

/// Typestate wrapper for a partially or fully specified output configuration.
pub struct OutputPlan<L, D, F, E> {
    state: OutputBuilder<L, D, F, E>,
}

impl<L, D, F, E> OutputPlan<L, D, F, E> {
    fn new(state: OutputBuilder<L, D, F, E>) -> Self {
        Self { state }
    }
}

impl<F, E> OutputPlan<Paired, FilePair, F, E> {
    fn split_paths(&self) -> Result<(&PathBuf, &PathBuf)> {
        let first = self
            .state
            .out1
            .as_ref()
            .ok_or(InternalError::OutputInvariant {
                detail: "split output is missing the first mate path",
            })?;
        let second = self
            .state
            .out2
            .as_ref()
            .ok_or(InternalError::OutputInvariant {
                detail: "split output is missing the second mate path",
            })?;
        Ok((first, second))
    }
}

impl<F, E> OutputPlan<Single, Unset, F, E> {
    /// Direct single-end output to stdout.
    pub fn stdout(self) -> OutputPlan<Single, Stdout, F, E> {
        let OutputPlan { state: _ } = self;
        OutputPlan::new(OutputBuilder {
            out: None,
            out1: None,
            out2: None,
            _marker: PhantomData,
        })
    }

    /// Direct single-end output to one file.
    pub fn file(self, path: PathBuf) -> OutputPlan<Single, FileOutput, F, E> {
        let OutputPlan { state: _ } = self;
        OutputPlan::new(OutputBuilder {
            out: Some(path),
            out1: None,
            out2: None,
            _marker: PhantomData,
        })
    }
}

impl<F, E> OutputPlan<Paired, Unset, F, E> {
    /// Direct paired-end output to one interleaved stdout stream.
    pub fn interleaved_stdout(self) -> OutputPlan<Paired, Stdout, F, E> {
        let OutputPlan { state: _ } = self;
        OutputPlan::new(OutputBuilder {
            out: None,
            out1: None,
            out2: None,
            _marker: PhantomData,
        })
    }

    /// Direct paired-end output to one interleaved file.
    pub fn interleaved_file(self, path: PathBuf) -> OutputPlan<Paired, FileOutput, F, E> {
        let OutputPlan { state: _ } = self;
        OutputPlan::new(OutputBuilder {
            out: Some(path),
            out1: None,
            out2: None,
            _marker: PhantomData,
        })
    }

    /// Direct paired-end output to two split files.
    pub fn split_files(self, r1: PathBuf, r2: PathBuf) -> OutputPlan<Paired, FilePair, F, E> {
        let OutputPlan { state: _ } = self;
        OutputPlan::new(OutputBuilder {
            out: None,
            out1: Some(r1),
            out2: Some(r2),
            _marker: PhantomData,
        })
    }
}

impl<L, D, E> OutputPlan<L, D, DefaultFormat, E> {
    /// Select FASTQ output.
    pub fn fastq(self) -> OutputPlan<L, D, Fastq, E> {
        OutputPlan::new(OutputBuilder {
            out: self.state.out,
            out1: self.state.out1,
            out2: self.state.out2,
            _marker: PhantomData,
        })
    }

    /// Select FASTA output.
    pub fn fasta(self) -> OutputPlan<L, D, Fasta, E> {
        OutputPlan::new(OutputBuilder {
            out: self.state.out,
            out1: self.state.out1,
            out2: self.state.out2,
            _marker: PhantomData,
        })
    }
}

impl<L, D, F> OutputPlan<L, D, F, DefaultEncoding> {
    /// Select plain uncompressed output.
    pub fn plain(self) -> OutputPlan<L, D, F, Plain> {
        OutputPlan::new(OutputBuilder {
            out: self.state.out,
            out1: self.state.out1,
            out2: self.state.out2,
            _marker: PhantomData,
        })
    }

    /// Select gzip-compressed output.
    pub fn gzip(self) -> OutputPlan<L, D, F, Gzip> {
        OutputPlan::new(OutputBuilder {
            out: self.state.out,
            out1: self.state.out1,
            out2: self.state.out2,
            _marker: PhantomData,
        })
    }
}

impl<L, D> OutputPlan<L, D, DefaultFormat, DefaultEncoding>
where
    OutputPlan<L, D, Fastq, Plain>: BuildHandle,
{
    /// Build using the default output format and encoding: FASTQ + plain.
    pub fn build(self) -> Result<<OutputPlan<L, D, Fastq, Plain> as BuildHandle>::Handle> {
        self.fastq().plain().build()
    }
}

impl<L, D, F> OutputPlan<L, D, F, DefaultEncoding>
where
    OutputPlan<L, D, F, Plain>: BuildHandle,
{
    /// Build using the default output encoding for the selected format: plain.
    pub fn build(self) -> Result<<OutputPlan<L, D, F, Plain> as BuildHandle>::Handle> {
        self.plain().build()
    }
}

impl<L, D, E> OutputPlan<L, D, DefaultFormat, E>
where
    OutputPlan<L, D, Fastq, E>: BuildHandle,
{
    /// Build using the default output format for the selected encoding: FASTQ.
    pub fn build(self) -> Result<<OutputPlan<L, D, Fastq, E> as BuildHandle>::Handle> {
        self.fastq().build()
    }
}

/// Trait implemented by fully specified output plans that can open concrete handles.
pub(crate) trait BuildHandle {
    /// The output handle produced by the fully resolved plan.
    type Handle;

    /// Open the selected output sink or sinks.
    ///
    /// # Errors
    ///
    /// Returns an error when the configured sink or sinks cannot be opened.
    fn build(self) -> Result<Self::Handle>;
}

fn build_single_handle(
    format: OutputFormat,
    encoding: OutputEncoding,
    out: Option<PathBuf>,
) -> Result<SingleOutputHandle> {
    Ok(output_stream(format, encoding, out)?.single())
}

fn build_interleaved_paired_handle(
    format: OutputFormat,
    encoding: OutputEncoding,
    out: Option<PathBuf>,
) -> Result<PairedOutputHandle> {
    Ok(output_stream(format, encoding, out)?.interleaved())
}

fn build_split_paired_handle(
    format: OutputFormat,
    encoding: OutputEncoding,
    r1: &Path,
    r2: &Path,
) -> Result<PairedOutputHandle> {
    let left_destination = OutputDestination::MateFile {
        mate: crate::record::MateSide::Left,
        path: r1.to_path_buf(),
    };
    let right_destination = OutputDestination::MateFile {
        mate: crate::record::MateSide::Right,
        path: r2.to_path_buf(),
    };
    let left = OutputStream::file(r1, left_destination, format, encoding)?;
    let right = OutputStream::file(r2, right_destination, format, encoding)?;

    Ok(PairedOutputHandle::Split(SplitOutputHandle { left, right }))
}

fn output_stream(
    format: OutputFormat,
    encoding: OutputEncoding,
    out: Option<PathBuf>,
) -> Result<OutputStream> {
    match out {
        Some(path) => {
            let destination = OutputDestination::File(path.clone());
            OutputStream::file(&path, destination, format, encoding)
        }
        None => Ok(OutputStream::stdout(format, encoding)),
    }
}

impl BuildHandle for OutputPlan<Single, Stdout, Fastq, Plain> {
    type Handle = SingleOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_single_handle(OutputFormat::Fastq, OutputEncoding::Plain, None)
    }
}

impl BuildHandle for OutputPlan<Single, Stdout, Fastq, Gzip> {
    type Handle = SingleOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_single_handle(OutputFormat::Fastq, OutputEncoding::Gzip, None)
    }
}

impl BuildHandle for OutputPlan<Single, Stdout, Fasta, Plain> {
    type Handle = SingleOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_single_handle(OutputFormat::Fasta, OutputEncoding::Plain, None)
    }
}

impl BuildHandle for OutputPlan<Single, Stdout, Fasta, Gzip> {
    type Handle = SingleOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_single_handle(OutputFormat::Fasta, OutputEncoding::Gzip, None)
    }
}

impl BuildHandle for OutputPlan<Single, FileOutput, Fastq, Plain> {
    type Handle = SingleOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_single_handle(OutputFormat::Fastq, OutputEncoding::Plain, self.state.out)
    }
}

impl BuildHandle for OutputPlan<Single, FileOutput, Fastq, Gzip> {
    type Handle = SingleOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_single_handle(OutputFormat::Fastq, OutputEncoding::Gzip, self.state.out)
    }
}

impl BuildHandle for OutputPlan<Single, FileOutput, Fasta, Plain> {
    type Handle = SingleOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_single_handle(OutputFormat::Fasta, OutputEncoding::Plain, self.state.out)
    }
}

impl BuildHandle for OutputPlan<Single, FileOutput, Fasta, Gzip> {
    type Handle = SingleOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_single_handle(OutputFormat::Fasta, OutputEncoding::Gzip, self.state.out)
    }
}

impl BuildHandle for OutputPlan<Paired, Stdout, Fastq, Plain> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_interleaved_paired_handle(OutputFormat::Fastq, OutputEncoding::Plain, None)
    }
}

impl BuildHandle for OutputPlan<Paired, Stdout, Fastq, Gzip> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_interleaved_paired_handle(OutputFormat::Fastq, OutputEncoding::Gzip, None)
    }
}

impl BuildHandle for OutputPlan<Paired, Stdout, Fasta, Plain> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_interleaved_paired_handle(OutputFormat::Fasta, OutputEncoding::Plain, None)
    }
}

impl BuildHandle for OutputPlan<Paired, Stdout, Fasta, Gzip> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_interleaved_paired_handle(OutputFormat::Fasta, OutputEncoding::Gzip, None)
    }
}

impl BuildHandle for OutputPlan<Paired, FileOutput, Fastq, Plain> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_interleaved_paired_handle(OutputFormat::Fastq, OutputEncoding::Plain, self.state.out)
    }
}

impl BuildHandle for OutputPlan<Paired, FileOutput, Fastq, Gzip> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_interleaved_paired_handle(OutputFormat::Fastq, OutputEncoding::Gzip, self.state.out)
    }
}

impl BuildHandle for OutputPlan<Paired, FileOutput, Fasta, Plain> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_interleaved_paired_handle(OutputFormat::Fasta, OutputEncoding::Plain, self.state.out)
    }
}

impl BuildHandle for OutputPlan<Paired, FileOutput, Fasta, Gzip> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        build_interleaved_paired_handle(OutputFormat::Fasta, OutputEncoding::Gzip, self.state.out)
    }
}

impl BuildHandle for OutputPlan<Paired, FilePair, Fastq, Plain> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        let (first, second) = self.split_paths()?;
        build_split_paired_handle(OutputFormat::Fastq, OutputEncoding::Plain, first, second)
    }
}

impl BuildHandle for OutputPlan<Paired, FilePair, Fastq, Gzip> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        let (first, second) = self.split_paths()?;
        build_split_paired_handle(OutputFormat::Fastq, OutputEncoding::Gzip, first, second)
    }
}

impl BuildHandle for OutputPlan<Paired, FilePair, Fasta, Plain> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        let (first, second) = self.split_paths()?;
        build_split_paired_handle(OutputFormat::Fasta, OutputEncoding::Plain, first, second)
    }
}

impl BuildHandle for OutputPlan<Paired, FilePair, Fasta, Gzip> {
    type Handle = PairedOutputHandle;

    fn build(self) -> Result<Self::Handle> {
        let (first, second) = self.split_paths()?;
        build_split_paired_handle(OutputFormat::Fasta, OutputEncoding::Gzip, first, second)
    }
}

#[derive(Debug, Error)]
enum SinkError {
    #[error("FASTQ record did not provide quality scores")]
    MissingQuality,
    #[error(transparent)]
    Io(#[from] io::Error),
}

fn write_formatted<W: Write, R: SequenceRecordRef>(
    writer: &mut W,
    format: OutputFormat,
    record: &R,
) -> std::result::Result<(), SinkError> {
    match format {
        OutputFormat::Fastq => {
            let quality = record.quality().ok_or(SinkError::MissingQuality)?;

            writer.write_all(b"@")?;
            writer.write_all(record.header())?;
            writer.write_all(b"\n")?;
            writer.write_all(record.sequence())?;
            writer.write_all(b"\n+\n")?;
            writer.write_all(quality)?;
            writer.write_all(b"\n")?;
        }
        OutputFormat::Fasta => {
            writer.write_all(b">")?;
            writer.write_all(record.header())?;
            writer.write_all(b"\n")?;
            writer.write_all(record.sequence())?;
            writer.write_all(b"\n")?;
        }
    }

    Ok(())
}

/// Internal trait for byte writers that need an explicit end-of-stream finalization step.
trait FinishableWrite: Write {
    /// Finalize the writer and make the output fully readable.
    fn finish(self: Box<Self>) -> io::Result<()>;
}

impl FinishableWrite for BufWriter<io::Stdout> {
    fn finish(mut self: Box<Self>) -> io::Result<()> {
        self.flush()?;
        Ok(())
    }
}

impl FinishableWrite for BufWriter<File> {
    fn finish(mut self: Box<Self>) -> io::Result<()> {
        self.flush()?;
        Ok(())
    }
}

impl FinishableWrite for GzEncoder<BufWriter<io::Stdout>> {
    fn finish(mut self: Box<Self>) -> io::Result<()> {
        self.try_finish()?;
        Ok(())
    }
}

impl FinishableWrite for GzEncoder<BufWriter<File>> {
    fn finish(mut self: Box<Self>) -> io::Result<()> {
        self.try_finish()?;
        self.get_mut().flush()
    }
}

#[cfg(feature = "server")]
enum HttpEncoding<W: Write> {
    Plain(BufWriter<W>),

    Gzip(GzEncoder<BufWriter<W>>),
}

/// Own every buffered layer until borrowed finalization has succeeded. In particular,
/// never move the encoder into a consuming finish: it could drop before we cancel.
#[cfg(feature = "server")]
struct HttpOutput<W: Write> {
    inner: HttpEncoding<W>,
    control: RunControl,
    finished: bool,
}

#[cfg(feature = "server")]
impl<W: Write> Write for HttpOutput<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match &mut self.inner {
            HttpEncoding::Plain(writer) => writer.write(bytes),
            HttpEncoding::Gzip(writer) => writer.write(bytes),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.inner {
            HttpEncoding::Plain(writer) => writer.flush(),
            HttpEncoding::Gzip(writer) => writer.flush(),
        }
    }
}

#[cfg(feature = "server")]
impl<W: Write> FinishableWrite for HttpOutput<W> {
    fn finish(mut self: Box<Self>) -> io::Result<()> {
        match &mut self.inner {
            HttpEncoding::Plain(writer) => writer.flush()?,

            HttpEncoding::Gzip(writer) => {
                writer.try_finish()?;
                writer.get_mut().flush()?;
            }
        }

        self.finished = true;
        Ok(())
    }
}

#[cfg(feature = "server")]
impl<W: Write> Drop for HttpOutput<W> {
    fn drop(&mut self) {
        // Drop runs before fields, on ordinary errors and during unwinding alike.
        if !self.finished {
            self.control.cancel();
        }
    }
}

#[cfg(feature = "server")]
fn http_writer<W: Write + Send + 'static>(
    writer: W,
    encoding: OutputEncoding,
    control: RunControl,
) -> Box<dyn FinishableWrite> {
    let writer = BufWriter::new(writer);
    let inner = match encoding {
        OutputEncoding::Plain => HttpEncoding::Plain(writer),

        OutputEncoding::Gzip => {
            let encoder = GzEncoder::new(writer, Compression::default());

            HttpEncoding::Gzip(encoder)
        }
    };

    Box::new(HttpOutput {
        inner,
        control,
        finished: false,
    })
}

/// An opened stream owns formatting, destination-aware errors, and finalization.
pub(crate) struct OutputStream {
    writer: Box<dyn FinishableWrite>,
    format: OutputFormat,
    destination: OutputDestination,
}

impl OutputStream {
    fn stdout(format: OutputFormat, encoding: OutputEncoding) -> Self {
        Self {
            writer: finalizable_stdout_writer(encoding),
            format,
            destination: OutputDestination::Stdout,
        }
    }

    fn file(
        path: &Path,
        destination: OutputDestination,
        format: OutputFormat,
        encoding: OutputEncoding,
    ) -> Result<Self> {
        let file = File::create(path).map_err(|source| IoError::CreateOutput {
            destination: destination.clone(),
            encoding: encoding.label(),
            source,
        })?;

        Ok(Self {
            writer: finalizable_file_writer(file, encoding),
            format,
            destination,
        })
    }

    #[cfg(feature = "server")]
    pub(crate) fn http_response<W: Write + Send + 'static>(
        writer: W,
        settings: OutputSettings,
        control: RunControl,
    ) -> Self {
        Self {
            writer: http_writer(writer, settings.encoding, control),
            format: settings.format,
            destination: OutputDestination::HttpResponse,
        }
    }

    pub(crate) fn single(self) -> SingleOutputHandle {
        SingleOutputHandle { stream: self }
    }

    pub(crate) fn interleaved(self) -> PairedOutputHandle {
        PairedOutputHandle::Interleaved(InterleavedOutputHandle { stream: self })
    }

    fn write_record(&mut self, record: RecordView<'_>) -> Result<()> {
        write_formatted(&mut self.writer, self.format, &record)
            .map_err(|error| output_write_error(&self.destination, error))
    }

    fn finish(self) -> Result<()> {
        self.writer
            .finish()
            .map_err(|source| output_finish_error(self.destination, source))
    }
}

/// Opened single-output handle used by the pipeline after a single plan is built.
pub(crate) struct SingleOutputHandle {
    stream: OutputStream,
}

impl SingleOutputHandle {
    /// Write one record to the resolved destination.
    pub fn write_record(&mut self, record: RecordView<'_>) -> Result<()> {
        self.stream.write_record(record)
    }

    /// Finalize the underlying writer and make the output consumable.
    pub fn finish(self) -> Result<()> {
        self.stream.finish()
    }
}

impl UnitOutput for SingleOutputHandle {
    fn write_outcome(
        &mut self,
        outcome: &ExecutionOutcome<'_>,
        observer: &mut RunObserver,
    ) -> Result<()> {
        for record in outcome.emitted() {
            self.write_record(record)?;
            observer.record_emitted(record.sequence().len());
        }

        Ok(())
    }
}

/// Opened interleaved paired-output handle hidden behind [`PairedOutputHandle`].
pub(crate) struct InterleavedOutputHandle {
    stream: OutputStream,
}

impl InterleavedOutputHandle {
    fn write_record(&mut self, record: RecordView<'_>) -> Result<()> {
        self.stream.write_record(record)
    }

    fn write_pair(&mut self, left: RecordView<'_>, right: RecordView<'_>) -> Result<()> {
        self.write_record(left)?;
        self.write_record(right)
    }

    fn finish(self) -> Result<()> {
        self.stream.finish()
    }
}

/// Opened split paired-output handle hidden behind [`PairedOutputHandle`].
pub(crate) struct SplitOutputHandle {
    left: OutputStream,
    right: OutputStream,
}

impl SplitOutputHandle {
    fn write_pair(&mut self, left: RecordView<'_>, right: RecordView<'_>) -> Result<()> {
        self.left.write_record(left)?;
        self.right.write_record(right)
    }

    fn finish(self) -> Result<()> {
        self.left.finish()?;
        self.right.finish()
    }
}

/// Opened paired-output handle used by the pipeline after a paired plan is built.
pub(crate) enum PairedOutputHandle {
    /// Interleaved paired-output sink.
    Interleaved(InterleavedOutputHandle),

    /// Split paired-output sink.
    Split(SplitOutputHandle),
}

impl PairedOutputHandle {
    /// Finalize the underlying writer or writers and make the output consumable.
    pub fn finish(self) -> Result<()> {
        match self {
            Self::Interleaved(output) => output.finish(),
            Self::Split(output) => output.finish(),
        }
    }
}

impl UnitOutput for PairedOutputHandle {
    fn write_outcome(
        &mut self,
        outcome: &ExecutionOutcome<'_>,
        observer: &mut RunObserver,
    ) -> Result<()> {
        match outcome.emitted_unit() {
            EmittedUnit::None => {
                if outcome.rejection_count() > 0 {
                    observer.record_pair_rejected();
                }

                Ok(())
            }
            EmittedUnit::Single(record) => match self {
                Self::Interleaved(output) => {
                    output.write_record(record)?;
                    observer.record_emitted(record.sequence().len());
                    observer.record_pair_emitted();
                    Ok(())
                }
                Self::Split(_) => Err(InternalError::PlanInvariant {
                    detail: "split paired output received a merged single read".to_owned(),
                }
                .into()),
            },
            EmittedUnit::Pair(pair) => {
                self.write_pair(pair.left(), pair.right())?;
                observer.record_emitted(pair.left().sequence().len());
                observer.record_emitted(pair.right().sequence().len());
                observer.record_pair_emitted();
                Ok(())
            }
        }
    }
}

impl PairedOutputHandle {
    /// Write one pair to the resolved destination or destinations.
    pub fn write_pair(&mut self, r1: RecordView<'_>, r2: RecordView<'_>) -> Result<()> {
        match self {
            Self::Interleaved(output) => output.write_pair(r1, r2),
            Self::Split(output) => output.write_pair(r1, r2),
        }
    }
}

/// Construct a stdout-backed writer with the requested output encoding.
fn finalizable_stdout_writer(encoding: OutputEncoding) -> Box<dyn FinishableWrite> {
    match encoding {
        OutputEncoding::Plain => Box::new(BufWriter::new(io::stdout())),
        OutputEncoding::Gzip => Box::new(GzEncoder::new(
            BufWriter::new(io::stdout()),
            Compression::default(),
        )),
    }
}

/// Construct a file-backed writer with the requested output encoding.
fn finalizable_file_writer(file: File, encoding: OutputEncoding) -> Box<dyn FinishableWrite> {
    const FILE_BUFFER_BYTES: usize = 256 * 1024;
    let writer = BufWriter::with_capacity(FILE_BUFFER_BYTES, file);

    match encoding {
        OutputEncoding::Plain => Box::new(writer),
        OutputEncoding::Gzip => Box::new(GzEncoder::new(writer, Compression::default())),
    }
}

fn output_write_error(destination: &OutputDestination, error: SinkError) -> RunError {
    match error {
        SinkError::MissingQuality => InternalError::MissingOutputQuality.into(),
        SinkError::Io(source) if source.kind() == io::ErrorKind::BrokenPipe => {
            IoError::BrokenPipe {
                destination: destination.clone(),
                source,
            }
            .into()
        }
        SinkError::Io(source) => IoError::WriteOutput {
            destination: destination.clone(),
            source,
        }
        .into(),
    }
}

fn output_finish_error(destination: OutputDestination, source: io::Error) -> RunError {
    if source.kind() == io::ErrorKind::BrokenPipe {
        IoError::BrokenPipe {
            destination,
            source,
        }
        .into()
    } else {
        IoError::FinalizeOutput {
            destination,
            source,
        }
        .into()
    }
}

#[cfg(test)]
mod tests {
    use std::{
        fs,
        io::{self, Read as _, Write},
        path::PathBuf,
    };

    use color_eyre::Result;
    use flate2::read::GzDecoder;
    use tempfile::tempdir;

    use crate::{
        error::{InternalError, IoError, OutputDestination, RunError, UsageError},
        output::{
            OutputArgs, OutputBuilder, OutputEncoding, OutputFormat, OutputStream,
            PairedOutputHandle, SingleOutputHandle, SplitOutputHandle,
        },
        record::RecordView,
    };

    #[test]
    fn split_output_reports_missing_mate_paths_before_opening_files() {
        for missing_first in [true, false] {
            let mut plan = OutputBuilder::new()
                .paired()
                .split_files(PathBuf::from("left"), PathBuf::from("right"));
            if missing_first {
                plan.state.out1 = None;
            } else {
                plan.state.out2 = None;
            }
            assert!(matches!(
                plan.build(),
                Err(RunError::Internal(InternalError::OutputInvariant { .. }))
            ));
        }
    }

    #[test]
    fn paired_handle_stays_small_without_outer_allocation() {
        let bytes = std::mem::size_of::<PairedOutputHandle>();

        assert!(
            bytes <= 128,
            "paired output handles occupy {bytes} bytes; reassess inline storage if they grow beyond 128 bytes"
        );
    }

    #[test]
    fn output_selection_json_uses_cli_tokens() {
        for (input, expected) in [
            ("\"fastq\"", OutputFormat::Fastq),
            ("\"fasta\"", OutputFormat::Fasta),
        ] {
            assert_eq!(
                serde_json::from_str::<OutputFormat>(input)
                    .expect("known output format should deserialize"),
                expected
            );
        }

        for (input, expected) in [
            ("\"plain\"", OutputEncoding::Plain),
            ("\"gzip\"", OutputEncoding::Gzip),
        ] {
            assert_eq!(
                serde_json::from_str::<OutputEncoding>(input)
                    .expect("known output encoding should deserialize"),
                expected
            );
        }

        assert!(serde_json::from_str::<OutputFormat>("\"FASTQ\"").is_err());
        assert!(serde_json::from_str::<OutputEncoding>("\"gz\"").is_err());
    }

    struct BrokenPipeWriter;

    struct FinalizeErrorWriter;

    struct SuccessfulWriter;

    impl Write for BrokenPipeWriter {
        fn write(&mut self, _buffer: &[u8]) -> io::Result<usize> {
            Err(io::Error::from(io::ErrorKind::BrokenPipe))
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    impl super::FinishableWrite for BrokenPipeWriter {
        fn finish(self: Box<Self>) -> io::Result<()> {
            Ok(())
        }
    }

    impl Write for FinalizeErrorWriter {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            Ok(bytes.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    impl super::FinishableWrite for FinalizeErrorWriter {
        fn finish(self: Box<Self>) -> io::Result<()> {
            Err(io::Error::new(
                io::ErrorKind::StorageFull,
                "test finalization failure",
            ))
        }
    }

    impl Write for SuccessfulWriter {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            Ok(bytes.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    impl super::FinishableWrite for SuccessfulWriter {
        fn finish(self: Box<Self>) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn output_args_resolve_single_stdout_by_default() -> Result<()> {
        let temp = tempdir()?;
        let out = temp.path().join("single.fastq");
        let output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(out.clone()),
            None,
            None,
        );
        let mut handle = output.resolve_single()?;
        handle.write_record(RecordView::new(b"single", b"ACGT", b"IIII"))?;
        handle.finish()?;

        assert_eq!(fs::read_to_string(out)?, "@single\nACGT\n+\nIIII\n");
        Ok(())
    }

    #[test]
    fn output_args_resolve_paired_split_file_targets() -> Result<()> {
        let temp = tempdir()?;
        let r1_path = temp.path().join("r1.fastq");
        let r2_path = temp.path().join("r2.fastq");
        let output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            None,
            Some(r1_path.clone()),
            Some(r2_path.clone()),
        );
        let mut handle = output.resolve_paired()?;
        handle.write_pair(
            RecordView::new(b"r1/1", b"AAAA", b"IIII"),
            RecordView::new(b"r1/2", b"TTTT", b"JJJJ"),
        )?;
        handle.finish()?;

        assert_eq!(fs::read_to_string(r1_path)?, "@r1/1\nAAAA\n+\nIIII\n");
        assert_eq!(fs::read_to_string(r2_path)?, "@r1/2\nTTTT\n+\nJJJJ\n");
        Ok(())
    }

    #[test]
    fn single_output_writes_selected_record_format() -> Result<()> {
        let temp = tempdir()?;

        for (format, expected) in [
            (
                OutputFormat::Fastq,
                &b"@read1 sample=alpha\nACGT\n+\nIIII\n"[..],
            ),
            (OutputFormat::Fasta, &b">read1 sample=alpha\nACGT\n"[..]),
        ] {
            let path = temp.path().join("output");
            let mut output = OutputArgs::new(
                format,
                Some(OutputEncoding::Plain),
                Some(path.clone()),
                None,
                None,
            )
            .resolve_single()?;
            output.write_record(RecordView::new(b"read1 sample=alpha", b"ACGT", b"IIII"))?;
            output.finish()?;

            assert_eq!(fs::read(path)?, expected);
        }

        Ok(())
    }

    #[test]
    fn output_handle_adds_actual_destination_to_write_error() {
        let destination = OutputDestination::File(PathBuf::from("results.fastq"));
        let writer: Box<dyn super::FinishableWrite> = Box::new(BrokenPipeWriter);
        let mut handle = SingleOutputHandle {
            stream: OutputStream {
                writer,
                format: OutputFormat::Fastq,
                destination: destination.clone(),
            },
        };

        let error = handle
            .write_record(RecordView::new(b"read1", b"ACGT", b"IIII"))
            .expect_err("closed output should fail at the destination-aware handle");

        let RunError::Io(IoError::BrokenPipe {
            destination: observed,
            source,
        }) = error
        else {
            panic!("output handle should classify a typed write error");
        };
        assert_eq!(observed, destination);
        assert_eq!(source.kind(), io::ErrorKind::BrokenPipe);
    }

    #[test]
    fn output_handle_adds_actual_destination_to_finalization_error() {
        let destination = OutputDestination::File(PathBuf::from("results.fastq.gz"));
        let writer: Box<dyn super::FinishableWrite> = Box::new(FinalizeErrorWriter);
        let handle = SingleOutputHandle {
            stream: OutputStream {
                writer,
                format: OutputFormat::Fastq,
                destination: destination.clone(),
            },
        };

        let error = handle
            .finish()
            .expect_err("required output finalization failure should surface");
        assert!(matches!(
            error,
            RunError::Io(IoError::FinalizeOutput {
                destination: observed,
                source,
            }) if observed == destination && source.kind() == io::ErrorKind::StorageFull
        ));
    }

    #[test]
    fn file_finish_reports_buffered_write_failures_for_plain_and_gzip() -> Result<()> {
        let temp = tempdir()?;
        let path = temp.path().join("out");
        fs::write(&path, b"")?;
        let destination = OutputDestination::File(path.clone());

        for encoding in [OutputEncoding::Plain, OutputEncoding::Gzip] {
            // A read-only handle accepts no writes, but a small record fits in the buffer.
            let file = fs::File::open(&path)?;
            let mut handle = OutputStream {
                writer: super::finalizable_file_writer(file, encoding),
                format: OutputFormat::Fastq,
                destination: destination.clone(),
            }
            .single();
            handle.write_record(RecordView::new(b"read", b"AC", b"II"))?;

            let error = handle
                .finish()
                .expect_err("buffered output must reach the file");
            assert!(matches!(
                error,
                RunError::Io(IoError::FinalizeOutput { destination: observed, .. })
                    if observed == destination
            ));
        }
        Ok(())
    }

    #[test]
    fn split_output_write_failure_retains_mate_and_path() {
        let left_destination = OutputDestination::MateFile {
            mate: crate::record::MateSide::Left,
            path: PathBuf::from("reads_1.fastq"),
        };
        let right_destination = OutputDestination::MateFile {
            mate: crate::record::MateSide::Right,
            path: PathBuf::from("reads_2.fastq"),
        };
        let left: Box<dyn super::FinishableWrite> = Box::new(SuccessfulWriter);
        let right: Box<dyn super::FinishableWrite> = Box::new(BrokenPipeWriter);
        let mut handle = SplitOutputHandle {
            left: OutputStream {
                writer: left,
                format: OutputFormat::Fastq,
                destination: left_destination,
            },
            right: OutputStream {
                writer: right,
                format: OutputFormat::Fastq,
                destination: right_destination.clone(),
            },
        };

        let error = handle
            .write_pair(
                RecordView::new(b"read/1", b"ACGT", b"IIII"),
                RecordView::new(b"read/2", b"TGCA", b"IIII"),
            )
            .expect_err("right mate output should fail");
        assert!(matches!(
            error,
            RunError::Io(IoError::BrokenPipe {
                destination: observed,
                source,
            }) if observed == right_destination && source.kind() == io::ErrorKind::BrokenPipe
        ));
    }

    #[test]
    fn output_create_failure_retains_actual_destination() -> Result<()> {
        let temp = tempdir()?;
        let path = temp.path().join("missing-parent").join("results.fastq");
        let output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(path.clone()),
            None,
            None,
        );

        let Err(error) = output.resolve_single() else {
            panic!("output under missing parent should fail to open");
        };
        assert!(matches!(
            error,
            RunError::Io(IoError::CreateOutput {
                destination: OutputDestination::File(observed),
                source,
                ..
            }) if observed == path && source.kind() == io::ErrorKind::NotFound
        ));
        Ok(())
    }

    #[test]
    fn interleaved_output_writes_pairs_into_single_sink() -> Result<()> {
        let temp = tempdir()?;
        let path = temp.path().join("interleaved.fastq");
        let mut output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            Some(path.clone()),
            None,
            None,
        )
        .resolve_paired()?;
        output.write_pair(
            RecordView::new(b"r1/1", b"AAAA", b"IIII"),
            RecordView::new(b"r1/2", b"TTTT", b"JJJJ"),
        )?;
        output.finish()?;

        let bytes = fs::read(path)?;
        assert_eq!(bytes, b"@r1/1\nAAAA\n+\nIIII\n@r1/2\nTTTT\n+\nJJJJ\n");
        Ok(())
    }

    #[test]
    fn paired_split_plain_output_writes_two_fastq_files() -> Result<()> {
        let temp = tempdir()?;
        let r1_path = temp.path().join("r1.fastq");
        let r2_path = temp.path().join("r2.fastq");

        let output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            None,
            Some(r1_path.clone()),
            Some(r2_path.clone()),
        );
        let mut handle = output.resolve_paired()?;

        handle.write_pair(
            RecordView::new(b"r1/1 sample=alpha", b"AAAA", b"IIII"),
            RecordView::new(b"r1/2 sample=alpha", b"TTTT", b"JJJJ"),
        )?;
        handle.finish()?;

        assert_eq!(
            fs::read_to_string(r1_path)?,
            "@r1/1 sample=alpha\nAAAA\n+\nIIII\n"
        );
        assert_eq!(
            fs::read_to_string(r2_path)?,
            "@r1/2 sample=alpha\nTTTT\n+\nJJJJ\n"
        );
        Ok(())
    }

    #[test]
    fn paired_split_gzip_output_writes_two_gzipped_fastq_files() -> Result<()> {
        let temp = tempdir()?;
        let r1_path = temp.path().join("r1.fastq.gz");
        let r2_path = temp.path().join("r2.fastq.gz");

        let output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Gzip),
            None,
            Some(r1_path.clone()),
            Some(r2_path.clone()),
        );
        let mut handle = output.resolve_paired()?;

        handle.write_pair(
            RecordView::new(b"r2/1 lane=4", b"CCCC", b"KKKK"),
            RecordView::new(b"r2/2 lane=4", b"GGGG", b"LLLL"),
        )?;
        handle.finish()?;

        assert_eq!(read_gzip_file(&r1_path)?, "@r2/1 lane=4\nCCCC\n+\nKKKK\n");
        assert_eq!(read_gzip_file(&r2_path)?, "@r2/2 lane=4\nGGGG\n+\nLLLL\n");
        Ok(())
    }

    fn read_gzip_file(path: &std::path::Path) -> Result<String> {
        let compressed = fs::read(path)?;
        let mut decoder = GzDecoder::new(compressed.as_slice());
        let mut decompressed = String::new();
        decoder.read_to_string(&mut decompressed)?;
        Ok(decompressed)
    }

    #[test]
    fn single_output_infers_gzip_from_gz_path() -> Result<()> {
        let temp = tempdir()?;
        let out = temp.path().join("single.fastq.gz");
        let output = OutputArgs::new(OutputFormat::Fastq, None, Some(out.clone()), None, None);
        let mut handle = output.resolve_single()?;
        handle.write_record(RecordView::new(b"single", b"ACGT", b"IIII"))?;
        handle.finish()?;

        assert_eq!(read_gzip_file(&out)?, "@single\nACGT\n+\nIIII\n");
        Ok(())
    }

    #[test]
    fn paired_output_rejects_inconsistent_inferred_encodings() {
        let output = OutputArgs::new(
            OutputFormat::Fastq,
            None,
            None,
            Some(PathBuf::from("r1.fastq.gz")),
            Some(PathBuf::from("r2.fastq")),
        );

        let Err(error) = output.resolve_paired() else {
            panic!("mixed paired output suffixes should be rejected");
        };
        assert!(matches!(
            error,
            RunError::Usage(UsageError::PairedEncodingMismatch { .. })
        ));
    }

    #[test]
    fn resolved_single_input_rejects_split_output_destination() {
        let output = OutputArgs::new(
            OutputFormat::Fastq,
            Some(OutputEncoding::Plain),
            None,
            Some(PathBuf::from("r1.fastq")),
            Some(PathBuf::from("r2.fastq")),
        );

        let Err(error) = output.resolve_single() else {
            panic!("resolved single-end input cannot use split output");
        };
        assert!(matches!(
            error,
            RunError::Usage(UsageError::SingleOutputDestination)
        ));
    }
}

#[cfg(all(test, feature = "server"))]
mod http_tests {
    use std::{
        io::{self, Read, Write},
        panic::{AssertUnwindSafe, catch_unwind},
        sync::{Arc, Mutex, PoisonError},
    };

    use flate2::read::GzDecoder;

    use crate::{
        control::RunControl,
        error::{IoError, RunError},
        output::{OutputEncoding, OutputFormat, OutputSettings, OutputStream},
        record::RecordView,
    };

    #[derive(Default)]
    struct Observed {
        bytes: Vec<u8>,
        writes_cancelled: Vec<bool>,
        drop_cancelled: Option<bool>,
        flushes: usize,
    }

    struct Probe {
        control: RunControl,
        observed: Arc<Mutex<Observed>>,
        fail_write: bool,
        panic_flush: bool,
    }

    impl Write for Probe {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            let cancelled = self.control.check().is_err();
            let mut observed = self
                .observed
                .lock()
                .map_err(|_| io::Error::other("HTTP output probe mutex is poisoned"))?;
            observed.writes_cancelled.push(cancelled);

            if cancelled {
                return Err(io::ErrorKind::ConnectionAborted.into());
            }

            if self.fail_write {
                return Err(io::Error::new(
                    io::ErrorKind::StorageFull,
                    "original failure",
                ));
            }

            observed.bytes.extend_from_slice(bytes);

            Ok(bytes.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            assert!(!self.panic_flush, "injected finish panic");
            self.observed
                .lock()
                .map_err(|_| io::Error::other("HTTP output probe mutex is poisoned"))?
                .flushes += 1;

            Ok(())
        }
    }

    impl Drop for Probe {
        fn drop(&mut self) {
            // Preserve cleanup evidence during unwinding without clearing the poison flag.
            self.observed
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .drop_cancelled = Some(self.control.check().is_err());
        }
    }

    fn probe(
        control: &RunControl,
        fail_write: bool,
        panic_flush: bool,
    ) -> (Probe, Arc<Mutex<Observed>>) {
        let observed = Arc::new(Mutex::new(Observed::default()));
        let writer = Probe {
            control: control.clone(),
            observed: observed.clone(),
            fail_write,
            panic_flush,
        };

        (writer, observed)
    }

    #[test]
    fn abandoned_http_output_cancels_before_buffered_drop_writes() {
        for encoding in [OutputEncoding::Plain, OutputEncoding::Gzip] {
            let settings = OutputSettings {
                format: OutputFormat::Fastq,
                encoding,
            };

            for panic in [false, true] {
                let control = RunControl::cancellable();
                let (writer, observed) = probe(&control, false, false);

                let result = catch_unwind(AssertUnwindSafe(|| {
                    let mut output =
                        OutputStream::http_response(writer, settings, control.clone()).single();

                    output
                        .write_record(RecordView::new(b"r", b"ACGT", b"IIII"))
                        .expect("record should remain buffered before finalization or drop");

                    {
                        let observed = observed
                            .lock()
                            .expect("HTTP output probe mutex must not be poisoned");

                        assert!(
                            observed.writes_cancelled.is_empty(),
                            "unexpected writes before finalization: {:?}",
                            observed.writes_cancelled
                        );
                    }

                    assert!(!panic, "injected worker panic");
                    drop(output);
                }));

                assert_eq!(result.is_err(), panic);
                assert!(matches!(control.check(), Err(RunError::Cancelled)));

                let observed = observed
                    .lock()
                    .expect("HTTP output probe mutex must not be poisoned");
                assert!(
                    !observed.writes_cancelled.is_empty(),
                    "buffer destruction should attempt a write after cancellation"
                );
                assert!(observed.writes_cancelled.iter().all(|cancelled| *cancelled));
                assert_eq!(observed.drop_cancelled, Some(true));
                assert!(
                    observed.bytes.is_empty(),
                    "abandoned output emitted bytes: {:?}",
                    observed.bytes
                );
            }
        }
    }

    #[test]
    fn successful_http_finish_flushes_plain_and_valid_gzip_without_cancelling() {
        for encoding in [OutputEncoding::Plain, OutputEncoding::Gzip] {
            let settings = OutputSettings {
                format: OutputFormat::Fastq,
                encoding,
            };
            let control = RunControl::cancellable();
            let (writer, observed) = probe(&control, false, false);
            let mut output =
                OutputStream::http_response(writer, settings, control.clone()).interleaved();

            output
                .write_pair(
                    RecordView::new(b"r/1", b"AC", b"II"),
                    RecordView::new(b"r/2", b"GT", b"JJ"),
                )
                .expect("HTTP paired record writes should succeed");
            output
                .finish()
                .expect("HTTP output finalization should succeed");

            assert!(control.check().is_ok());

            let observed = observed
                .lock()
                .expect("HTTP output probe mutex must not be poisoned");
            assert_eq!(observed.drop_cancelled, Some(false));
            assert!(observed.flushes > 0);
            assert!(
                !observed.writes_cancelled.is_empty(),
                "successful finalization should flush buffered records to the writer"
            );
            assert!(observed.writes_cancelled.iter().all(|cancelled| !cancelled));

            let bytes = match encoding {
                OutputEncoding::Plain => observed.bytes.clone(),
                OutputEncoding::Gzip => {
                    let mut bytes = Vec::new();
                    GzDecoder::new(observed.bytes.as_slice())
                        .read_to_end(&mut bytes)
                        .expect("finished gzip output must decode with a valid trailer");

                    bytes
                }
            };

            assert_eq!(bytes, b"@r/1\nAC\n+\nII\n@r/2\nGT\n+\nJJ\n");
        }
    }

    #[test]
    fn failed_http_finish_preserves_error_and_cancels_before_destructor_retry() {
        for encoding in [OutputEncoding::Plain, OutputEncoding::Gzip] {
            let settings = OutputSettings {
                format: OutputFormat::Fastq,
                encoding,
            };
            let control = RunControl::cancellable();
            let (writer, observed) = probe(&control, true, false);
            let mut output =
                OutputStream::http_response(writer, settings, control.clone()).single();

            output
                .write_record(RecordView::new(b"r", b"AC", b"II"))
                .expect("record should remain buffered before finalization or drop");

            let error = output
                .finish()
                .expect_err("injected write failure must fail HTTP finalization");
            let RunError::Io(IoError::FinalizeOutput { source, .. }) = error else {
                panic!("expected original finalization error");
            };

            assert_eq!(source.kind(), io::ErrorKind::StorageFull);
            assert_eq!(source.to_string(), "original failure");
            assert!(matches!(control.check(), Err(RunError::Cancelled)));

            let observed = observed
                .lock()
                .expect("HTTP output probe mutex must not be poisoned");
            assert_eq!(observed.writes_cancelled.first(), Some(&false));
            assert!(observed.writes_cancelled.len() >= 2);
            assert!(
                observed.writes_cancelled[1..]
                    .iter()
                    .all(|cancelled| *cancelled)
            );
            assert_eq!(observed.drop_cancelled, Some(true));
        }
    }

    #[test]
    fn panic_inside_consuming_http_finish_cancels_before_writer_destruction() {
        for encoding in [OutputEncoding::Plain, OutputEncoding::Gzip] {
            let settings = OutputSettings {
                format: OutputFormat::Fastq,
                encoding,
            };
            let control = RunControl::cancellable();
            let (writer, observed) = probe(&control, false, true);
            let mut output =
                OutputStream::http_response(writer, settings, control.clone()).single();

            output
                .write_record(RecordView::new(b"r", b"AC", b"II"))
                .expect("record should remain buffered before finalization or drop");

            assert!(catch_unwind(AssertUnwindSafe(|| output.finish())).is_err());
            assert!(matches!(control.check(), Err(RunError::Cancelled)));
            assert_eq!(
                observed
                    .lock()
                    .expect("HTTP output probe mutex must not be poisoned")
                    .drop_cancelled,
                Some(true)
            );
        }
    }
}
