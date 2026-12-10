//! ENA accession modeling, file-report resolution, and retrying HTTP byte-stream readers.

use std::{
    fmt,
    io::{self, Read as _},
    ops::Range,
    str::FromStr,
    thread,
    time::Duration,
};

use md5::{Digest as _, Md5};
use reqwest::{
    StatusCode,
    blocking::{Client, Response},
    header::{
        ACCEPT_ENCODING, CONTENT_ENCODING, CONTENT_LENGTH, CONTENT_RANGE, CONTENT_TYPE, ETAG,
        HeaderValue, IF_RANGE, RANGE,
    },
};
use url::Url;

use crate::{
    error::{
        AccessionParseError, EnaAvailabilityProblem, EnaMetadataProblem, EnaStreamProblem,
        IndeterminateInputError, InternalError, Result, RunError, UnavailableInputError,
    },
    record::MateSide,
};

/// ENA Portal API endpoint used to resolve run accessions into FASTQ metadata.
const ENA_FILEREPORT_BASE_URL: &str = "https://www.ebi.ac.uk/ena/portal/api/filereport";
/// Maximum time allowed for DNS, TCP, and TLS connection establishment.
const ENA_CONNECT_TIMEOUT: Duration = Duration::from_secs(30);
/// Maximum time allowed for one HTTP connect, read, or write operation.
const ENA_OPERATION_TIMEOUT: Duration = Duration::from_mins(2);
/// Retryable failures tolerated without a healthy interval between them.
const ENA_MAX_CONSECUTIVE_FAILURES: u32 = 8;
/// Replacement connection attempts allowed over one stream's lifetime.
const ENA_MAX_RECONNECTS: u32 = 64;
/// Compressed bytes a recovered connection must deliver before retry pressure resets.
const ENA_RETRY_RESET_BYTES: u64 = 1024 * 1024;
/// Initial upper bound for a full-jitter reconnect delay.
const ENA_INITIAL_BACKOFF: Duration = Duration::from_millis(250);
/// Maximum upper bound for a full-jitter reconnect delay.
const ENA_MAX_BACKOFF: Duration = Duration::from_secs(10);

#[derive(Clone, Debug, Eq, PartialEq)]
struct StrongEtag(HeaderValue);

impl StrongEtag {
    fn from_header(value: &HeaderValue) -> Option<Self> {
        let bytes = value.as_bytes();

        if bytes.starts_with(b"W/") {
            return None;
        }

        let inner = bytes.strip_prefix(b"\"")?.strip_suffix(b"\"")?;

        let valid = inner
            .iter()
            .all(|byte| matches!(byte, 0x21 | 0x23..=0x7e | 0x80..=0xff));

        valid.then(|| Self(value.clone()))
    }

    fn as_header_value(&self) -> &HeaderValue {
        &self.0
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Hash)]
/// ENA run accession constrained to the run-level prefixes accepted by this tool.
pub struct Accession(String);

impl Accession {
    /// Construct a validated ENA run accession.
    ///
    /// # Errors
    ///
    /// Returns an error when the value does not start with `SRR`, `ERR`, or `DRR` followed by
    /// digits.
    pub fn new(value: impl Into<String>) -> std::result::Result<Self, AccessionParseError> {
        let value = value.into();
        validate_run_accession(&value)?;
        Ok(Self(value))
    }

    /// Borrow the accession as a string slice.
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl fmt::Display for Accession {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl FromStr for Accession {
    type Err = AccessionParseError;

    fn from_str(value: &str) -> std::result::Result<Self, Self::Err> {
        Self::new(value)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
/// One resolved ENA compressed FASTQ with catalogue integrity metadata.
pub(crate) struct EnaFastq {
    accession: Accession,
    mate: Option<MateSide>,
    url: Url,
    expected_bytes: u64,
    expected_md5: [u8; 16],
}

#[derive(Clone, Debug, Eq, PartialEq)]
/// A supported single- or paired-end ENA input after metadata validation.
pub(crate) enum EnaInput {
    /// One single-end compressed FASTQ.
    Single(EnaFastq),
    /// Two distinct compressed FASTQ mates.
    Paired { left: EnaFastq, right: EnaFastq },
}

impl EnaInput {
    fn from_filereport(accession: &Accession, body: &str) -> Result<Self> {
        let mut lines = body.lines();
        let Some(header) = lines.next() else {
            return Err(indeterminate_metadata_error(
                accession,
                EnaMetadataProblem::EmptyResponse,
            ));
        };
        let Some(row) = lines.next() else {
            return Err(UnavailableInputError::EnaMetadata {
                accession: accession.clone(),
                problem: EnaAvailabilityProblem::NoDataRow,
            }
            .into());
        };
        if lines.next().is_some() {
            return Err(indeterminate_metadata_error(
                accession,
                EnaMetadataProblem::MultipleRows,
            ));
        }

        let names = header.split('\t').collect::<Vec<_>>();
        let values = row.split('\t').collect::<Vec<_>>();
        if names.len() != values.len() {
            return Err(indeterminate_metadata_error(
                accession,
                EnaMetadataProblem::RowShape,
            ));
        }

        let returned_accession =
            required_filereport_field(accession, &names, &values, "run_accession")?;
        let layout = required_filereport_field(accession, &names, &values, "library_layout")?;
        let urls = required_filereport_field(accession, &names, &values, "fastq_ftp")?;
        let byte_counts = required_filereport_field(accession, &names, &values, "fastq_bytes")?;
        let md5s = required_filereport_field(accession, &names, &values, "fastq_md5")?;

        if returned_accession != accession.as_str() {
            return Err(indeterminate_metadata_error(
                accession,
                EnaMetadataProblem::AccessionMismatch {
                    returned: returned_accession.to_owned(),
                },
            ));
        }

        let fastqs = parse_fastq_metadata(accession, urls, byte_counts, md5s)?;

        match layout {
            "SINGLE" => {
                let [single]: [EnaFastq; 1] = fastqs.try_into().map_err(|_files: Vec<_>| {
                    UnavailableInputError::EnaMetadata {
                        accession: accession.clone(),
                        problem: EnaAvailabilityProblem::UnsupportedLayout,
                    }
                })?;
                Ok(Self::Single(single))
            }
            "PAIRED" => {
                let [mut left, mut right]: [EnaFastq; 2] =
                    fastqs.try_into().map_err(|_files: Vec<_>| {
                        UnavailableInputError::EnaMetadata {
                            accession: accession.clone(),
                            problem: EnaAvailabilityProblem::UnsupportedLayout,
                        }
                    })?;
                if left.url == right.url {
                    return Err(indeterminate_metadata_error(
                        accession,
                        EnaMetadataProblem::DuplicatePairedUrls,
                    ));
                }
                left.mate = Some(MateSide::Left);
                right.mate = Some(MateSide::Right);
                Ok(Self::Paired { left, right })
            }
            _ => Err(UnavailableInputError::EnaMetadata {
                accession: accession.clone(),
                problem: EnaAvailabilityProblem::UnsupportedLayout,
            }
            .into()),
        }
    }
}

fn parse_fastq_metadata(
    accession: &Accession,
    urls: &str,
    byte_counts: &str,
    md5s: &str,
) -> Result<Vec<EnaFastq>> {
    let urls = urls.split(';').collect::<Vec<_>>();
    let byte_counts = byte_counts.split(';').collect::<Vec<_>>();
    let md5s = md5s.split(';').collect::<Vec<_>>();
    if urls.len() != byte_counts.len() || urls.len() != md5s.len() {
        return Err(indeterminate_metadata_error(
            accession,
            EnaMetadataProblem::CardinalityMismatch,
        ));
    }

    urls.into_iter()
        .zip(byte_counts)
        .zip(md5s)
        .map(|((url, bytes), md5)| {
            let expected_bytes = bytes.parse().map_err(|source| {
                indeterminate_metadata_error(
                    accession,
                    EnaMetadataProblem::InvalidByteCount {
                        value: bytes.to_owned(),
                        source,
                    },
                )
            })?;
            Ok(EnaFastq {
                accession: accession.clone(),
                mate: None,
                url: parse_ena_fastq_url(accession, url)?,
                expected_bytes,
                expected_md5: parse_md5_bytes(accession, md5)?,
            })
        })
        .collect()
}

fn required_filereport_field<'a>(
    accession: &Accession,
    names: &[&str],
    values: &[&'a str],
    required: &'static str,
) -> Result<&'a str> {
    let Some(value) = names
        .iter()
        .position(|name| *name == required)
        .and_then(|index| values.get(index))
        .copied()
    else {
        return Err(indeterminate_metadata_error(
            accession,
            EnaMetadataProblem::MissingField { field: required },
        ));
    };
    if value.is_empty() {
        if required == "fastq_ftp" {
            return Err(UnavailableInputError::EnaMetadata {
                accession: accession.clone(),
                problem: EnaAvailabilityProblem::EmptyFastqLocation,
            }
            .into());
        }
        return Err(indeterminate_metadata_error(
            accession,
            EnaMetadataProblem::EmptyField { field: required },
        ));
    }
    Ok(value)
}

fn parse_ena_fastq_url(accession: &Accession, value: &str) -> Result<Url> {
    if value.is_empty() {
        return Err(UnavailableInputError::EnaMetadata {
            accession: accession.clone(),
            problem: EnaAvailabilityProblem::EmptyFastqLocation,
        }
        .into());
    }
    let url = match Url::parse(value) {
        Ok(url) => url,
        Err(url::ParseError::RelativeUrlWithoutBase) => Url::parse(&format!("https://{value}"))
            .map_err(|source| {
                indeterminate_metadata_error(
                    accession,
                    EnaMetadataProblem::InvalidUrl {
                        value: value.to_owned(),
                        source,
                    },
                )
            })?,
        Err(source) => {
            return Err(indeterminate_metadata_error(
                accession,
                EnaMetadataProblem::InvalidUrl {
                    value: value.to_owned(),
                    source,
                },
            ));
        }
    };
    if url.scheme() != "https" {
        return Err(indeterminate_metadata_error(
            accession,
            EnaMetadataProblem::NonHttpsUrl {
                value: value.to_owned(),
            },
        ));
    }
    if !url.path().ends_with(".fastq.gz") {
        return Err(indeterminate_metadata_error(
            accession,
            EnaMetadataProblem::UnexpectedUrlSuffix {
                value: value.to_owned(),
            },
        ));
    }
    Ok(url)
}

fn parse_md5_bytes(accession: &Accession, value: &str) -> Result<[u8; 16]> {
    if value.len() != 32 || !value.is_ascii() {
        return Err(indeterminate_metadata_error(
            accession,
            EnaMetadataProblem::InvalidMd5Shape {
                value: value.to_owned(),
            },
        ));
    }
    let mut digest = [0_u8; 16];
    for (index, output) in digest.iter_mut().enumerate() {
        let pair = value.get(index * 2..index * 2 + 2).ok_or_else(|| {
            indeterminate_metadata_error(
                accession,
                EnaMetadataProblem::InvalidMd5Shape {
                    value: value.to_owned(),
                },
            )
        })?;
        *output = u8::from_str_radix(pair, 16).map_err(|source| {
            indeterminate_metadata_error(
                accession,
                EnaMetadataProblem::InvalidMd5 {
                    value: value.to_owned(),
                    source,
                },
            )
        })?;
    }
    Ok(digest)
}

#[derive(Clone, Debug)]
/// Blocking ENA client for metadata lookup and resumable HTTP stream construction.
pub struct EnaClient {
    http: Client,
    max_consecutive_failures: u32,
    max_reconnects: u32,
    retry_reset_bytes: u64,
    initial_backoff: Duration,
    max_backoff: Duration,
}

impl EnaClient {
    /// Construct an ENA client with a default retry budget and backoff policy.
    ///
    /// # Errors
    ///
    /// Returns an error when the underlying blocking HTTP client cannot be constructed.
    pub fn new() -> Result<Self> {
        let http = Client::builder()
            .connect_timeout(ENA_CONNECT_TIMEOUT)
            .timeout(ENA_OPERATION_TIMEOUT)
            .build()
            .map_err(|source| InternalError::HttpClientInitialization { source })?;
        Ok(Self {
            http,
            max_consecutive_failures: ENA_MAX_CONSECUTIVE_FAILURES,
            max_reconnects: ENA_MAX_RECONNECTS,
            retry_reset_bytes: ENA_RETRY_RESET_BYTES,
            initial_backoff: ENA_INITIAL_BACKOFF,
            max_backoff: ENA_MAX_BACKOFF,
        })
    }

    /// Resolve an ENA accession into a validated single- or paired-end input.
    ///
    /// # Errors
    ///
    /// Returns an error when the filereport request fails, returns malformed data, or describes
    /// an unsupported FASTQ arrangement.
    pub(crate) fn resolve(&self, accession: &Accession) -> Result<EnaInput> {
        let response = self
            .http
            .get(ENA_FILEREPORT_BASE_URL)
            .query(&[
                ("accession", accession.as_str()),
                ("result", "read_run"),
                (
                    "fields",
                    "run_accession,library_layout,fastq_ftp,fastq_bytes,fastq_md5",
                ),
            ])
            .send()
            .map_err(|source| IndeterminateInputError::MetadataTransport {
                accession: accession.clone(),
                source,
            })?;

        let body = response_text_or_error(accession, response)?;
        EnaInput::from_filereport(accession, &body)
    }

    /// Open and preflight a resolved ENA FASTQ stream.
    ///
    /// # Errors
    ///
    /// Returns an error when the initial response cannot be opened or does not match the
    /// catalogue metadata and gzip shape.
    pub(crate) fn stream(&self, fastq: EnaFastq) -> Result<EnaStream> {
        let accession = fastq.accession.clone();
        let mate = fastq.mate;
        EnaStream::open(self.clone(), fastq).map_err(|source| {
            IndeterminateInputError::Stream {
                accession,
                mate,
                source,
            }
            .into()
        })
    }
}

/// Blocking ENA FASTQ stream with ranged reconnects and compressed-object verification.
pub(crate) struct EnaStream {
    client: EnaClient,
    fastq: EnaFastq,
    body: Option<ActiveResponse>,
    etag: Option<StrongEtag>,
    final_url: Option<Url>,
    compressed_offset: u64,
    digest: Md5,
    prefix: [u8; 2],
    prefix_delivered: usize,
    consecutive_failures: u32,
    reconnects: u32,
    bytes_since_failure: u64,
    current_backoff: Duration,
    integrity_verified: bool,
    terminal_failure: bool,
    saw_eof: bool,
}

impl EnaStream {
    fn open(client: EnaClient, fastq: EnaFastq) -> io::Result<Self> {
        let current_backoff = client.initial_backoff;
        let mut stream = Self {
            client,
            fastq,
            body: None,
            etag: None,
            final_url: None,
            compressed_offset: 0,
            digest: Md5::new(),
            prefix: [0; 2],
            prefix_delivered: 0,
            consecutive_failures: 0,
            reconnects: 0,
            bytes_since_failure: 0,
            current_backoff,
            integrity_verified: false,
            terminal_failure: false,
            saw_eof: false,
        };

        loop {
            if let Err(error) = stream.ensure_connected() {
                stream.retry_or_return(error)?;
                continue;
            }

            let Some(body) = stream.body.as_mut() else {
                return Err(io::Error::other(
                    "missing ENA response body during preflight",
                ));
            };
            match body.read_exact(&mut stream.prefix) {
                Ok(()) => break,
                Err(error) => stream.retry_or_return(error)?,
            }
        }

        if stream.prefix != [0x1f, 0x8b] {
            return Err(invalid_data(format!(
                "ENA FASTQ for {} did not begin with gzip magic: {:02x} {:02x}",
                stream.fastq.accession, stream.prefix[0], stream.prefix[1]
            )));
        }

        Ok(stream)
    }

    fn ensure_connected(&mut self) -> io::Result<()> {
        if self.body.is_some() {
            return Ok(());
        }

        let mut request = self
            .client
            .http
            .get(self.fastq.url.clone())
            .header(ACCEPT_ENCODING, "identity");
        let expected = if self.compressed_offset > 0 {
            // Range offsets count compressed bytes already delivered to the consumer, not bytes
            // merely prefetched from an HTTP response during validation.
            let etag = self.etag.as_ref().ok_or_else(|| {
                EnaStreamProblem::ResumeIdentityUnavailable {
                    accession: self.fastq.accession.clone(),
                    mate: self.fastq.mate,
                    compressed_offset: self.compressed_offset,
                    reconnects: self.reconnects,
                    source: io::Error::other(
                        "nonzero ENA resume did not retain a usable response identity",
                    ),
                }
                .into_io_error()
            })?;
            request = request
                .header(RANGE, format!("bytes={}-", self.compressed_offset))
                .header(IF_RANGE, etag.as_header_value().clone());
            Some(etag)
        } else {
            None
        };

        let response = request.send().map_err(io::Error::other)?;
        self.final_url = Some(response.url().clone());
        if let Some(expected) = expected {
            let body = ActiveResponse::resumed(
                response,
                &self.fastq,
                self.compressed_offset,
                self.reconnects,
                expected,
            )?;
            self.body = Some(body);
        } else {
            let body = ActiveResponse::initial(response, &self.fastq)?;
            let etag = body.strong_etag();

            self.etag = etag;
            self.body = Some(body);
        }
        Ok(())
    }

    fn retry_or_return(&mut self, error: io::Error) -> io::Result<()> {
        if error.kind() == io::ErrorKind::Interrupted {
            return Ok(());
        }
        if !Self::should_retry_io_error(&error) {
            return Err(error);
        }

        if self.compressed_offset > 0 && self.etag.is_none() {
            return Err(EnaStreamProblem::ResumeIdentityUnavailable {
                accession: self.fastq.accession.clone(),
                mate: self.fastq.mate,
                compressed_offset: self.compressed_offset,
                reconnects: self.reconnects,
                source: error,
            }
            .into_io_error());
        }

        self.consecutive_failures = self.consecutive_failures.saturating_add(1);
        self.bytes_since_failure = 0;
        if self.consecutive_failures > self.client.max_consecutive_failures
            || self.reconnects >= self.client.max_reconnects
        {
            return Err(self.retry_exhausted(error));
        }

        self.reconnects = self.reconnects.saturating_add(1);
        let delay = full_jitter(self.current_backoff);
        let retry_delay_ms = u64::try_from(delay.as_millis()).unwrap_or(u64::MAX);
        tracing::info!(
            accession = %self.fastq.accession,
            mate = ?self.fastq.mate,
            source_url = %self.fastq.url,
            final_url = self.final_url.as_ref().map_or("<unknown>", Url::as_str),
            compressed_offset = self.compressed_offset,
            expected_compressed_bytes = self.fastq.expected_bytes,
            reconnects = self.reconnects,
            consecutive_failures = self.consecutive_failures,
            retry_delay_ms,
            error_kind = ?error.kind(),
            error = %error,
            "retrying interrupted ENA stream"
        );

        self.body = None;
        thread::sleep(delay);
        self.current_backoff = self
            .current_backoff
            .saturating_mul(2)
            .min(self.client.max_backoff);
        Ok(())
    }

    fn should_retry_io_error(error: &io::Error) -> bool {
        matches!(
            error.kind(),
            io::ErrorKind::BrokenPipe
                | io::ErrorKind::ConnectionAborted
                | io::ErrorKind::ConnectionReset
                | io::ErrorKind::Other
                | io::ErrorKind::TimedOut
                | io::ErrorKind::UnexpectedEof
        )
    }

    fn note_progress(&mut self, bytes: u64) {
        if self.consecutive_failures == 0 {
            return;
        }

        self.bytes_since_failure = self.bytes_since_failure.saturating_add(bytes);
        if self.bytes_since_failure >= self.client.retry_reset_bytes {
            self.consecutive_failures = 0;
            self.bytes_since_failure = 0;
            self.current_backoff = self.client.initial_backoff;
        }
    }

    fn retry_exhausted(&self, cause: io::Error) -> io::Error {
        let final_url = self.final_url.as_ref().map_or("<unknown>", Url::as_str);
        let kind = cause.kind();
        EnaStreamProblem::RetryExhausted {
            accession: self.fastq.accession.clone(),
            mate: self.fastq.mate,
            source_url: self.fastq.url.clone(),
            final_url: final_url.to_owned(),
            compressed_offset: self.compressed_offset,
            expected_bytes: self.fastq.expected_bytes,
            reconnects: self.reconnects,
            consecutive_failures: self.consecutive_failures,
            last_error_kind: kind,
            source: cause,
        }
        .into_io_error()
    }

    fn account(&mut self, bytes: &[u8]) -> io::Result<()> {
        let byte_count = u64::try_from(bytes.len())
            .map_err(|_| invalid_data("ENA read length did not fit in u64"))?;
        let next_offset = self
            .compressed_offset
            .checked_add(byte_count)
            .ok_or_else(|| invalid_data("ENA compressed byte offset overflowed"))?;
        if next_offset > self.fastq.expected_bytes {
            self.terminal_failure = true;
            return Err(invalid_data(format!(
                "ENA stream for {} exceeded catalogue size of {} bytes",
                self.fastq.accession, self.fastq.expected_bytes
            )));
        }

        self.digest.update(bytes);
        if next_offset == self.fastq.expected_bytes {
            let observed = self.digest.clone().finalize();
            if observed.as_slice() != self.fastq.expected_md5 {
                self.terminal_failure = true;
                return Err(invalid_data(format!(
                    "ENA compressed MD5 mismatch for {} after {next_offset} bytes",
                    self.fastq.accession
                )));
            }
            self.integrity_verified = true;
        }

        self.compressed_offset = next_offset;
        self.note_progress(byte_count);
        Ok(())
    }
}

impl io::Read for EnaStream {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() {
            return Ok(0);
        }
        if self.saw_eof {
            return Ok(0);
        }
        if self.terminal_failure {
            return Err(invalid_data(
                "ENA stream previously failed integrity validation",
            ));
        }

        if self.prefix_delivered < self.prefix.len() {
            let pending = &self.prefix[self.prefix_delivered..];
            let count = pending.len().min(output.len());
            output[..count].copy_from_slice(&pending[..count]);
            self.account(&output[..count])?;
            self.prefix_delivered += count;
            return Ok(count);
        }

        loop {
            if let Err(error) = self.ensure_connected() {
                self.retry_or_return(error)?;
                continue;
            }

            let Some(body) = self.body.as_mut() else {
                return Err(io::Error::other("missing ENA response body"));
            };
            match body.read(output) {
                Ok(0) if self.integrity_verified => {
                    self.saw_eof = true;
                    return Ok(0);
                }
                Ok(0) => self.retry_or_return(io::Error::from(io::ErrorKind::UnexpectedEof))?,
                Ok(count) => {
                    self.account(&output[..count])?;
                    return Ok(count);
                }
                Err(error) => self.retry_or_return(error)?,
            }
        }
    }
}

#[derive(Debug)]
struct ActiveResponse {
    response: Response,
    promised: Range<u64>,
    bytes_read: u64,
}

impl ActiveResponse {
    fn strong_etag(&self) -> Option<StrongEtag> {
        let mut values = self.response.headers().get_all(ETAG).iter();
        let value = values.next()?;

        if values.next().is_some() {
            return None;
        }

        StrongEtag::from_header(value)
    }

    fn initial(response: Response, fastq: &EnaFastq) -> io::Result<Self> {
        if response.status() != StatusCode::OK {
            let message = format!(
                "initial ENA stream request for {} failed with status {}",
                fastq.accession,
                response.status()
            );
            return if is_retryable_http_status(response.status()) {
                Err(io::Error::other(message))
            } else {
                Err(EnaStreamProblem::HttpStatus {
                    status: response.status(),
                    message,
                }
                .into_io_error())
            };
        }
        validate_identity_content_encoding(&response)?;

        let content_length = response
            .headers()
            .get(CONTENT_LENGTH)
            .ok_or_else(|| {
                invalid_data("initial ENA stream response did not include Content-Length")
            })
            .and_then(|value| parse_u64_header(value, "Content-Length"))?;
        if content_length != fastq.expected_bytes {
            return Err(invalid_data(format!(
                "ENA Content-Length was {content_length}, catalogue expected {} for {}",
                fastq.expected_bytes, fastq.accession
            )));
        }

        if response.url().path().ends_with('/') {
            return Err(invalid_data(format!(
                "ENA FASTQ for {} redirected to a directory URL: {}",
                fastq.accession,
                response.url()
            )));
        }
        if response
            .headers()
            .get(CONTENT_TYPE)
            .and_then(|value| value.to_str().ok())
            .and_then(|value| value.split(';').next())
            .is_some_and(|media_type| media_type.trim().eq_ignore_ascii_case("text/html"))
        {
            return Err(invalid_data(format!(
                "ENA FASTQ response for {} was HTML",
                fastq.accession
            )));
        }

        Ok(Self::new(response, 0..fastq.expected_bytes))
    }

    fn resumed(
        response: Response,
        fastq: &EnaFastq,
        expected_offset: u64,
        reconnects: u32,
        expected_etag: &StrongEtag,
    ) -> io::Result<Self> {
        let status = response.status();
        let message = format!(
            "ranged ENA stream request for {} failed with status {status}",
            fastq.accession
        );
        if is_retryable_http_status(status) {
            return Err(io::Error::other(message));
        }
        if status == StatusCode::OK {
            tracing::info!(
                accession = %fastq.accession,
                mate = ?fastq.mate,
                compressed_offset = expected_offset,
                reconnects,
                expected_etag = ?expected_etag.as_header_value(),
                observed_etag = ?response.headers().get(ETAG),
                response_status = %response.status(),
                final_url = %response.url(),
                "resumed ENA response did not preserve response identity"
            );
            return Err(EnaStreamProblem::ResumeIdentityInvalidated {
                accession: fastq.accession.clone(),
                mate: fastq.mate,
                compressed_offset: expected_offset,
                reconnects,
            }
            .into_io_error());
        }
        if status != StatusCode::PARTIAL_CONTENT {
            return Err(EnaStreamProblem::HttpStatus { status, message }.into_io_error());
        }
        validate_identity_content_encoding(&response)?;

        let content_range = response
            .headers()
            .get(CONTENT_RANGE)
            .ok_or_else(|| {
                invalid_data("ranged ENA stream response did not include Content-Range")
            })?
            .to_str()
            .map_err(|_| invalid_data("Content-Range header was not valid UTF-8"))?;
        let parsed = parse_content_range(content_range)?;
        if parsed.start != expected_offset {
            return Err(invalid_data(format!(
                "ranged ENA stream resumed at byte {}, expected byte {expected_offset}",
                parsed.start
            )));
        }
        if parsed.end < parsed.start || parsed.end.checked_add(1) != Some(parsed.total) {
            return Err(invalid_data(format!(
                "ranged ENA stream returned partial suffix Content-Range {content_range}"
            )));
        }
        if parsed.total != fastq.expected_bytes {
            return Err(invalid_data(format!(
                "ranged ENA stream total was {}, catalogue expected {} for {}",
                parsed.total, fastq.expected_bytes, fastq.accession
            )));
        }

        let content_length = response
            .headers()
            .get(CONTENT_LENGTH)
            .ok_or_else(|| {
                invalid_data("ranged ENA stream response did not include Content-Length")
            })
            .and_then(|value| parse_u64_header(value, "Content-Length"))?;
        let expected_length = parsed.end - parsed.start + 1;
        if content_length != expected_length {
            return Err(invalid_data(format!(
                "ranged ENA stream Content-Length was {content_length}, expected {expected_length} from Content-Range {content_range}"
            )));
        }

        let body = Self::new(response, parsed.start..parsed.end + 1);
        if body.strong_etag().as_ref() != Some(expected_etag) {
            tracing::info!(
                accession = %fastq.accession,
                mate = ?fastq.mate,
                compressed_offset = expected_offset,
                reconnects,
                expected_etag = ?expected_etag.as_header_value(),
                observed_etag = ?body.response.headers().get(ETAG),
                response_status = %body.response.status(),
                final_url = %body.response.url(),
                "resumed ENA response did not preserve response identity"
            );
            return Err(EnaStreamProblem::ResumeIdentityInvalidated {
                accession: fastq.accession.clone(),
                mate: fastq.mate,
                compressed_offset: expected_offset,
                reconnects,
            }
            .into_io_error());
        }

        Ok(body)
    }

    fn new(response: Response, promised: Range<u64>) -> Self {
        Self {
            response,
            promised,
            bytes_read: 0,
        }
    }

    fn promised_len(&self) -> u64 {
        self.promised.end - self.promised.start
    }

    fn bytes_remaining(&self) -> u64 {
        self.promised_len() - self.bytes_read
    }
}

impl io::Read for ActiveResponse {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }

        let remaining = self.bytes_remaining();
        if remaining == 0 {
            return Ok(0);
        }

        let max_len = match usize::try_from(remaining) {
            Ok(remaining) => remaining.min(buf.len()),
            Err(_) => buf.len(),
        };
        let bytes_read = io::Read::read(&mut self.response, &mut buf[..max_len])?;
        if bytes_read == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!(
                    "ENA stream response ended early at byte {} of promised response span {}-{}",
                    self.promised.start + self.bytes_read,
                    self.promised.start,
                    self.promised.end,
                ),
            ));
        }

        let bytes_read_u64 = u64::try_from(bytes_read).map_err(|_| {
            invalid_data(format!(
                "ENA stream response returned a read larger than u64 can represent: {bytes_read} bytes"
            ))
        })?;
        if bytes_read_u64 > remaining {
            return Err(invalid_data(format!(
                "ENA stream response over-read promised response span {}-{}: read {} bytes with only {remaining} bytes remaining",
                self.promised.start, self.promised.end, bytes_read_u64
            )));
        }

        self.bytes_read += bytes_read_u64;
        Ok(bytes_read)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct ContentRange {
    start: u64,
    end: u64,
    total: u64,
}

fn parse_content_range(value: &str) -> io::Result<ContentRange> {
    let Some(range) = value.strip_prefix("bytes ") else {
        return Err(invalid_data(format!(
            "Content-Range did not start with 'bytes ': {value}"
        )));
    };

    let Some((range_part, total_part)) = range.split_once('/') else {
        return Err(invalid_data(format!(
            "Content-Range did not include total size: {value}"
        )));
    };
    let Some((start, end)) = range_part.split_once('-') else {
        return Err(invalid_data(format!(
            "Content-Range did not include byte range: {value}"
        )));
    };

    Ok(ContentRange {
        start: start
            .parse()
            .map_err(|_| invalid_data(format!("Content-Range start was not numeric: {value}")))?,
        end: end
            .parse()
            .map_err(|_| invalid_data(format!("Content-Range end was not numeric: {value}")))?,
        total: total_part
            .parse()
            .map_err(|_| invalid_data(format!("Content-Range total was not numeric: {value}")))?,
    })
}

fn parse_u64_header(value: &HeaderValue, name: &str) -> io::Result<u64> {
    value
        .to_str()
        .map_err(|_| invalid_data(format!("{name} was not valid UTF-8")))?
        .parse()
        .map_err(|_| invalid_data(format!("{name} was not numeric")))
}

fn validate_identity_content_encoding(response: &Response) -> io::Result<()> {
    if let Some(value) = response.headers().get(CONTENT_ENCODING)
        && value
            .to_str()
            .map_or(true, |value| !value.eq_ignore_ascii_case("identity"))
    {
        return Err(invalid_data(format!(
            "ENA stream response used unexpected Content-Encoding {}; expected identity",
            value.to_str().unwrap_or("<non-UTF-8>")
        )));
    }

    Ok(())
}

fn is_retryable_http_status(status: StatusCode) -> bool {
    status == StatusCode::REQUEST_TIMEOUT
        || status == StatusCode::TOO_MANY_REQUESTS
        || status.is_server_error()
}

fn full_jitter(upper_bound: Duration) -> Duration {
    let upper_nanos = u64::try_from(upper_bound.as_nanos()).unwrap_or(u64::MAX);
    Duration::from_nanos(fastrand::u64(0..=upper_nanos))
}

fn invalid_data(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

fn response_text_or_error(accession: &Accession, response: Response) -> Result<String> {
    let status = response.status();
    if status != StatusCode::OK {
        return Err(IndeterminateInputError::Status {
            accession: accession.clone(),
            status,
        }
        .into());
    }
    response
        .text()
        .map_err(|source| IndeterminateInputError::MetadataTransport {
            accession: accession.clone(),
            source,
        })
        .map_err(Into::into)
}

fn validate_run_accession(value: &str) -> std::result::Result<(), AccessionParseError> {
    let bytes = value.as_bytes();

    if bytes.len() < 4 {
        return Err(AccessionParseError::too_short(value.to_owned()));
    }
    if !matches!(&bytes[..3], b"SRR" | b"ERR" | b"DRR") {
        return Err(AccessionParseError::unsupported_prefix(value.to_owned()));
    }
    if !bytes[3..].iter().all(u8::is_ascii_digit) {
        return Err(AccessionParseError::non_numeric_suffix(value.to_owned()));
    }

    Ok(())
}

fn indeterminate_metadata_error(accession: &Accession, problem: EnaMetadataProblem) -> RunError {
    IndeterminateInputError::Metadata {
        accession: accession.clone(),
        problem,
    }
    .into()
}

#[cfg(test)]
mod tests {
    use std::{
        error::Error as _,
        io::{self, Cursor, Read as _, Write as _},
        net::{SocketAddr, TcpListener, TcpStream},
        thread::{self, JoinHandle},
        time::Duration,
    };

    use color_eyre::eyre::{Result, bail, ensure, eyre};
    use flate2::{Compression, GzBuilder};
    use md5::{Digest as _, Md5};
    use needletail::parse_fastx_reader;
    use reqwest::{StatusCode, blocking::Client, header::ACCEPT_ENCODING};
    use url::Url;

    use crate::{
        error::{
            EnaAvailabilityProblem, EnaMetadataProblem, IndeterminateInputError, RunError,
            UnavailableInputError,
        },
        record::MateSide,
    };

    use super::{
        Accession, ENA_RETRY_RESET_BYTES, EnaClient, EnaFastq, EnaInput, full_jitter,
        response_text_or_error,
    };

    const TEST_FASTQ_BYTES: &[u8] = b"\x1f\x8babcdefghijklmnopqrstuvwxyz";
    const TEST_FASTQ_MD5: [u8; 16] = [
        0x45, 0x74, 0x41, 0xa3, 0x09, 0xc8, 0xfa, 0xc3, 0xf5, 0xc0, 0x59, 0xf2, 0x9b, 0x5f, 0x35,
        0x60,
    ];

    type ParsedFastqRecord = (Vec<u8>, Vec<u8>, Vec<u8>);
    type ParsedFastqPair = (ParsedFastqRecord, ParsedFastqRecord);

    #[derive(Clone, Copy)]
    enum ExpectedMetadataError {
        ByteCount,
        Md5,
        Metadata,
        UnsupportedLayout,
    }

    impl ExpectedMetadataError {
        fn assert_matches(self, error: &RunError, case: &str) {
            if matches!(self, Self::ByteCount | Self::Md5) {
                assert!(
                    error.source().is_some(),
                    "typed metadata parse failure should preserve its concrete source: {case}"
                );
            }
            let matches = match self {
                Self::ByteCount => matches!(
                    error,
                    RunError::IndeterminateInput(IndeterminateInputError::Metadata {
                        problem: EnaMetadataProblem::InvalidByteCount { .. },
                        ..
                    })
                ),
                Self::Md5 => matches!(
                    error,
                    RunError::IndeterminateInput(IndeterminateInputError::Metadata {
                        problem: EnaMetadataProblem::InvalidMd5 { .. },
                        ..
                    })
                ),
                Self::Metadata => matches!(
                    error,
                    RunError::IndeterminateInput(IndeterminateInputError::Metadata { .. })
                ),
                Self::UnsupportedLayout => matches!(
                    error,
                    RunError::UnavailableInput(UnavailableInputError::EnaMetadata {
                        problem: EnaAvailabilityProblem::UnsupportedLayout,
                        ..
                    })
                ),
            };
            assert!(matches, "wrong typed error for filereport case: {case}");
        }
    }

    fn test_fastq(server: &TestServer) -> Result<EnaFastq> {
        Ok(EnaFastq {
            accession: Accession::new("SRR35939766")?,
            mate: None,
            url: Url::parse(&format!("http://{}{}", server.address, FASTQ_TARGET))?,
            expected_bytes: TEST_FASTQ_BYTES.len() as u64,
            expected_md5: TEST_FASTQ_MD5,
        })
    }

    fn test_fastq_for_payload(server: &TestServer, payload: &[u8]) -> Result<EnaFastq> {
        let observed_md5 = Md5::digest(payload);
        let mut expected_md5 = [0_u8; 16];
        expected_md5.copy_from_slice(&observed_md5);
        Ok(EnaFastq {
            accession: Accession::new("SRR35939766")?,
            mate: None,
            url: Url::parse(&format!("http://{}{}", server.address, FASTQ_TARGET))?,
            expected_bytes: payload.len() as u64,
            expected_md5,
        })
    }

    fn test_client(max_reconnects: u32) -> Result<EnaClient> {
        let mut client = EnaClient::new()?;
        client.max_consecutive_failures = max_reconnects;
        client.max_reconnects = max_reconnects;
        client.initial_backoff = Duration::from_millis(1);
        client.max_backoff = Duration::from_millis(2);
        Ok(client)
    }

    fn ena_stream_source(error: &RunError) -> &io::Error {
        let RunError::IndeterminateInput(IndeterminateInputError::Stream { source, .. }) = error
        else {
            panic!("expected a typed ENA stream error");
        };
        source
    }

    fn stream_error_after_partial(second_exchange: Exchange) -> Result<io::Error> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10),
            second_exchange,
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(1)?.stream(fastq)?;
        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("invalid ranged response should fail");
        server.finish()?;
        Ok(error)
    }

    fn gzip_fixture(fastq: &[u8]) -> Result<Vec<u8>> {
        let mut encoder = GzBuilder::new()
            .mtime(0)
            .write(Vec::new(), Compression::default());
        encoder.write_all(fastq)?;
        Ok(encoder.finish()?)
    }

    fn parse_records(reader: impl io::Read + Send + 'static) -> Result<Vec<ParsedFastqRecord>> {
        let mut parser = parse_fastx_reader(reader)?;
        let mut records = Vec::new();
        while let Some(record) = parser.next() {
            let record = record?;
            records.push((
                record.id().to_vec(),
                record.raw_seq().to_vec(),
                record
                    .qual()
                    .ok_or_else(|| eyre!("FASTQ fixture record did not contain quality scores"))?
                    .to_vec(),
            ));
        }
        Ok(records)
    }

    fn parse_pairs(
        left: impl io::Read + Send + 'static,
        right: impl io::Read + Send + 'static,
    ) -> Result<Vec<ParsedFastqPair>> {
        let mut left_parser = parse_fastx_reader(left)?;
        let mut right_parser = parse_fastx_reader(right)?;
        let mut pairs = Vec::new();
        loop {
            match (left_parser.next(), right_parser.next()) {
                (Some(left), Some(right)) => {
                    let left = left?;
                    let right = right?;
                    pairs.push((
                        (
                            left.id().to_vec(),
                            left.raw_seq().to_vec(),
                            left.qual()
                                .ok_or_else(|| eyre!("left FASTQ fixture lacked quality scores"))?
                                .to_vec(),
                        ),
                        (
                            right.id().to_vec(),
                            right.raw_seq().to_vec(),
                            right
                                .qual()
                                .ok_or_else(|| eyre!("right FASTQ fixture lacked quality scores"))?
                                .to_vec(),
                        ),
                    ));
                }
                (None, None) => return Ok(pairs),
                _ => {
                    bail!("paired FASTQ fixtures contained different record counts");
                }
            }
        }
    }

    #[test]
    fn accession_accepts_valid_run_ids() -> Result<()> {
        assert_eq!(Accession::new("SRR35939766")?.as_str(), "SRR35939766");
        assert_eq!(Accession::new("ERR123456")?.as_str(), "ERR123456");
        assert_eq!(Accession::new("DRR987654")?.as_str(), "DRR987654");
        Ok(())
    }

    #[test]
    fn accession_rejects_invalid_run_ids() {
        assert!(Accession::new("PRJNA1247874").is_err());
        assert!(Accession::new("SRRabc").is_err());
        assert!(Accession::new("XYZ123").is_err());
    }

    #[test]
    fn filereport_resolves_valid_single_end_input() -> Result<()> {
        let accession = Accession::new("SRR35939766")?;
        let body = concat!(
            "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
            "SRR35939766\tSINGLE\t",
            "ftp.sra.ebi.ac.uk/vol1/fastq/SRR35939766.fastq.gz\t",
            "26\td41d8cd98f00b204e9800998ecf8427e\n"
        );

        let input = EnaInput::from_filereport(&accession, body)?;
        let EnaInput::Single(fastq) = input else {
            bail!("expected single-end ENA input");
        };

        assert_eq!(fastq.accession, accession);
        assert_eq!(fastq.mate, None);
        assert_eq!(fastq.expected_bytes, 26);
        assert_eq!(
            fastq.expected_md5,
            [
                0xd4, 0x1d, 0x8c, 0xd9, 0x8f, 0x00, 0xb2, 0x04, 0xe9, 0x80, 0x09, 0x98, 0xec, 0xf8,
                0x42, 0x7e,
            ]
        );
        assert_eq!(
            fastq.url.as_str(),
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR35939766.fastq.gz"
        );
        Ok(())
    }

    #[test]
    fn filereport_resolves_valid_paired_end_input() -> Result<()> {
        let accession = Accession::new("SRR35939766")?;
        let body = concat!(
            "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
            "SRR35939766\tPAIRED\t",
            "ftp.sra.ebi.ac.uk/vol1/fastq/SRR35939766_1.fastq.gz;",
            "ftp.sra.ebi.ac.uk/vol1/fastq/SRR35939766_2.fastq.gz\t",
            "17;19\t",
            "d41d8cd98f00b204e9800998ecf8427e;",
            "0cc175b9c0f1b6a831c399e269772661\n"
        );

        let input = EnaInput::from_filereport(&accession, body)?;
        let EnaInput::Paired { left, right } = input else {
            bail!("expected paired-end ENA input");
        };

        assert_eq!(left.mate, Some(MateSide::Left));
        assert_eq!(right.mate, Some(MateSide::Right));
        assert_eq!(left.expected_bytes, 17);
        assert_eq!(right.expected_bytes, 19);
        assert_eq!(
            left.url.as_str(),
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR35939766_1.fastq.gz"
        );
        assert_eq!(
            right.url.as_str(),
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR35939766_2.fastq.gz"
        );
        assert_eq!(
            left.expected_md5,
            [
                0xd4, 0x1d, 0x8c, 0xd9, 0x8f, 0x00, 0xb2, 0x04, 0xe9, 0x80, 0x09, 0x98, 0xec, 0xf8,
                0x42, 0x7e,
            ]
        );
        assert_eq!(
            right.expected_md5,
            [
                0x0c, 0xc1, 0x75, 0xb9, 0xc0, 0xf1, 0xb6, 0xa8, 0x31, 0xc3, 0x99, 0xe2, 0x69, 0x77,
                0x26, 0x61,
            ]
        );
        Ok(())
    }

    #[test]
    fn authoritative_filereport_absence_is_unavailable_input() -> Result<()> {
        let accession = Accession::new("SRR35939766")?;
        let header = "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n";
        let no_row = EnaInput::from_filereport(&accession, header)
            .expect_err("authoritative response without a row should be unavailable");
        assert!(matches!(
            no_row,
            RunError::UnavailableInput(UnavailableInputError::EnaMetadata {
                problem: EnaAvailabilityProblem::NoDataRow,
                ..
            })
        ));

        let empty_location = concat!(
            "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
            "SRR35939766\tSINGLE\t\t12\td41d8cd98f00b204e9800998ecf8427e\n"
        );
        let empty_location = EnaInput::from_filereport(&accession, empty_location)
            .expect_err("authoritative empty FASTQ location should be unavailable");
        assert!(matches!(
            empty_location,
            RunError::UnavailableInput(UnavailableInputError::EnaMetadata {
                problem: EnaAvailabilityProblem::EmptyFastqLocation,
                ..
            })
        ));
        Ok(())
    }

    #[test]
    fn every_sampled_metadata_http_failure_is_indeterminate() -> Result<()> {
        let accession = Accession::new("SRR35939766")?;
        for status in [
            StatusCode::FORBIDDEN,
            StatusCode::NOT_FOUND,
            StatusCode::REQUEST_TIMEOUT,
            StatusCode::TOO_MANY_REQUESTS,
            StatusCode::INTERNAL_SERVER_ERROR,
        ] {
            let server = TestServer::spawn(vec![Exchange::initial(b"error").with_status(status)])?;
            let response = Client::builder()
                .build()?
                .get(server.fastq_url()?)
                .header(ACCEPT_ENCODING, "identity")
                .send()
                .map_err(|error| eyre!("metadata status fixture {status} failed: {error}"))?;
            let error = response_text_or_error(&accession, response)
                .expect_err("non-success metadata status should be indeterminate");
            server.finish()?;

            assert!(matches!(
                error,
                RunError::IndeterminateInput(IndeterminateInputError::Status {
                    status: observed,
                    ..
                }) if observed == status
            ));
        }
        Ok(())
    }

    #[test]
    fn ena_stream_replays_gzip_prefix_and_verifies_md5() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::initial(TEST_FASTQ_BYTES)
                .with_header("Content-Type", "application/octet-stream"),
        ])?;
        let fastq = test_fastq(&server)?;
        let client = test_client(1)?;

        let mut stream = client.stream(fastq)?;
        let mut output = Vec::new();
        let read_result = stream.read_to_end(&mut output);
        server.finish()?;
        read_result?;

        assert_eq!(output, TEST_FASTQ_BYTES);
        Ok(())
    }

    #[test]
    fn ena_stream_retries_when_initial_body_ends_before_gzip_prefix() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 1),
            Exchange::initial(TEST_FASTQ_BYTES),
        ])?;
        let fastq = test_fastq(&server)?;

        let mut stream = test_client(1)?.stream(fastq)?;
        let mut output = Vec::new();
        let read_result = stream.read_to_end(&mut output);
        server.finish()?;
        read_result?;

        assert_eq!(output, TEST_FASTQ_BYTES);
        Ok(())
    }

    #[test]
    fn gzip_fastq_records_are_identical_across_every_compressed_cut_point() -> Result<()> {
        let fastq = b"@read1 alpha\nACGTN\n+\nIIIII\n@read2 beta\nTGCA\n+\n!~AB\n";
        let compressed = gzip_fixture(fastq)?;
        let expected = vec![
            (
                b"read1 alpha".to_vec(),
                b"ACGTN".to_vec(),
                b"IIIII".to_vec(),
            ),
            (b"read2 beta".to_vec(), b"TGCA".to_vec(), b"!~AB".to_vec()),
        ];
        assert_eq!(parse_records(Cursor::new(compressed.clone()))?, expected);

        for cut in 0..compressed.len() {
            let exchanges = if cut < 2 {
                vec![
                    Exchange::promised_suffix(&compressed, 0, cut),
                    Exchange::initial(&compressed),
                ]
            } else {
                vec![
                    Exchange::promised_suffix(&compressed, 0, cut),
                    Exchange::ranged(&compressed, cut),
                ]
            };
            let server = TestServer::spawn(exchanges)?;
            let resolved = test_fastq_for_payload(&server, &compressed)?;
            let stream = test_client(1)?.stream(resolved)?;

            let observed_result = parse_records(stream);
            server.finish()?;
            let observed = observed_result?;

            assert_eq!(observed, expected, "compressed cut point {cut}");
        }
        Ok(())
    }

    #[test]
    fn gzip_fastq_records_survive_multiple_disconnects() -> Result<()> {
        let compressed =
            gzip_fixture(b"@read1\nACGTACGT\n+\nIIIIIIII\n@read2\nTGCATGCA\n+\nJJJJJJJJ\n")?;
        let expected = parse_records(Cursor::new(compressed.clone()))?;
        let first_cut = compressed.len() / 3;
        let second_cut = compressed.len() * 2 / 3;
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(&compressed, 0, 1),
            Exchange::promised_suffix(&compressed, 0, first_cut),
            Exchange::promised_suffix(&compressed, first_cut, second_cut),
            Exchange::ranged(&compressed, second_cut),
        ])?;
        let resolved = test_fastq_for_payload(&server, &compressed)?;
        let stream = test_client(3)?.stream(resolved)?;

        let observed_result = parse_records(stream);
        server.finish()?;
        let observed = observed_result?;

        assert_eq!(observed, expected);
        Ok(())
    }

    #[test]
    fn paired_gzip_records_remain_aligned_across_independent_disconnects() -> Result<()> {
        let left_compressed =
            gzip_fixture(b"@read1/1\nACGTACGT\n+\nIIIIIIII\n@read2/1\nCCCCGGGG\n+\nJJJJJJJJ\n")?;
        let right_compressed =
            gzip_fixture(b"@read1/2\nTGCATGCA\n+\nKKKKKKKK\n@read2/2\nGGGGCCCC\n+\nLLLLLLLL\n")?;
        let expected = parse_pairs(
            Cursor::new(left_compressed.clone()),
            Cursor::new(right_compressed.clone()),
        )?;
        let right_cut = right_compressed.len() / 2;
        let left_server = TestServer::spawn(vec![
            Exchange::promised_suffix(&left_compressed, 0, 1),
            Exchange::initial(&left_compressed),
        ])?;
        let right_server = TestServer::spawn(vec![
            Exchange::promised_suffix(&right_compressed, 0, right_cut),
            Exchange::ranged(&right_compressed, right_cut),
        ])?;
        let mut left_fastq = test_fastq_for_payload(&left_server, &left_compressed)?;
        left_fastq.mate = Some(MateSide::Left);
        let mut right_fastq = test_fastq_for_payload(&right_server, &right_compressed)?;
        right_fastq.mate = Some(MateSide::Right);
        let left_stream = test_client(1)?.stream(left_fastq)?;
        let right_stream = test_client(1)?.stream(right_fastq)?;

        let observed_result = parse_pairs(left_stream, right_stream);
        let left_server_result = left_server.finish();
        let right_server_result = right_server.finish();
        left_server_result?;
        right_server_result?;
        let observed = observed_result?;

        assert_eq!(observed, expected);
        Ok(())
    }

    #[test]
    fn filereport_rejects_malformed_required_fields() -> Result<()> {
        let accession = Accession::new("SRR35939766")?;
        let cases = [
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tSINGLE\tftp.sra.ebi.ac.uk/a.fastq.gz\tnot-a-number\t",
                    "d41d8cd98f00b204e9800998ecf8427e\n"
                ),
                "not numeric",
                ExpectedMetadataError::ByteCount,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tSINGLE\tftp://example.test/a.fastq.gz\t12\t",
                    "d41d8cd98f00b204e9800998ecf8427e\n"
                ),
                "non-HTTPS URL scheme",
                ExpectedMetadataError::Metadata,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tSINGLE\tftp.sra.ebi.ac.uk/a.fastq.gz\t12\tbad-md5\n"
                ),
                "32 hexadecimal",
                ExpectedMetadataError::Metadata,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_md5\n",
                    "SRR35939766\tSINGLE\tftp.sra.ebi.ac.uk/a.fastq.gz\t",
                    "d41d8cd98f00b204e9800998ecf8427e\n"
                ),
                "did not include fastq_bytes",
                ExpectedMetadataError::Metadata,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tSINGLE\tftp.sra.ebi.ac.uk/a.fastq.gz\t12\t\n"
                ),
                "fastq_md5 was empty",
                ExpectedMetadataError::Metadata,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tSINGLE\tftp.sra.ebi.ac.uk/a.fastq.gz\t12\t",
                    "zzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz\n"
                ),
                "was not hexadecimal",
                ExpectedMetadataError::Md5,
            ),
        ];

        for (body, case, expected) in cases {
            let error = EnaInput::from_filereport(&accession, body)
                .expect_err("malformed filereport case should fail");
            expected.assert_matches(&error, case);
        }
        Ok(())
    }

    #[test]
    fn filereport_rejects_inconsistent_run_metadata() -> Result<()> {
        let accession = Accession::new("SRR35939766")?;
        let cases = [
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tPAIRED\tftp.sra.ebi.ac.uk/a.fastq.gz;",
                    "ftp.sra.ebi.ac.uk/b.fastq.gz\t12\t",
                    "d41d8cd98f00b204e9800998ecf8427e;0cc175b9c0f1b6a831c399e269772661\n"
                ),
                "cardinalities differ",
                ExpectedMetadataError::Metadata,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tSINGLE\tftp.sra.ebi.ac.uk/a.fastq.gz;",
                    "ftp.sra.ebi.ac.uk/b.fastq.gz\t12;13\t",
                    "d41d8cd98f00b204e9800998ecf8427e;0cc175b9c0f1b6a831c399e269772661\n"
                ),
                "SINGLE layout returned 2 FASTQ files",
                ExpectedMetadataError::UnsupportedLayout,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tPAIRED\tftp.sra.ebi.ac.uk/a.fastq.gz;",
                    "ftp.sra.ebi.ac.uk/a.fastq.gz\t12;12\t",
                    "d41d8cd98f00b204e9800998ecf8427e;d41d8cd98f00b204e9800998ecf8427e\n"
                ),
                "must be distinct",
                ExpectedMetadataError::Metadata,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "ERR123456\tSINGLE\tftp.sra.ebi.ac.uk/a.fastq.gz\t12\t",
                    "d41d8cd98f00b204e9800998ecf8427e\n"
                ),
                "while resolving SRR35939766",
                ExpectedMetadataError::Metadata,
            ),
            (
                concat!(
                    "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\n",
                    "SRR35939766\tSINGLE\tftp.sra.ebi.ac.uk/a.fastq.gz\t12\t",
                    "d41d8cd98f00b204e9800998ecf8427e\n",
                    "SRR35939766\tSINGLE\tftp.sra.ebi.ac.uk/b.fastq.gz\t13\t",
                    "0cc175b9c0f1b6a831c399e269772661\n"
                ),
                "more than one run row",
                ExpectedMetadataError::Metadata,
            ),
        ];

        for (body, case, expected) in cases {
            let error = EnaInput::from_filereport(&accession, body)
                .expect_err("inconsistent filereport case should fail");
            expected.assert_matches(&error, case);
        }
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_catalogue_content_length_mismatch_during_open() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::initial(TEST_FASTQ_BYTES)
                .with_header("Content-Length", (TEST_FASTQ_BYTES.len() - 1).to_string()),
        ])?;
        let fastq = test_fastq(&server)?;

        let Err(error) = test_client(1)?.stream(fastq) else {
            bail!("catalogue size mismatch should fail during stream opening");
        };
        server.finish()?;

        let source = ena_stream_source(&error);
        assert_eq!(source.kind(), io::ErrorKind::InvalidData);
        assert!(source.to_string().contains("catalogue expected"));
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_missing_content_length_during_open() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::initial(TEST_FASTQ_BYTES).without_header("Content-Length"),
        ])?;
        let fastq = test_fastq(&server)?;

        let Err(error) = test_client(3)?.stream(fastq) else {
            bail!("missing Content-Length should fail during stream opening");
        };
        server.finish()?;

        assert!(
            ena_stream_source(&error)
                .to_string()
                .contains("Content-Length")
        );
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_html_content_type_during_open() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::initial(TEST_FASTQ_BYTES)
                .with_header("Content-Type", "text/html; charset=utf-8"),
        ])?;
        let fastq = test_fastq(&server)?;

        let Err(error) = test_client(1)?.stream(fastq) else {
            bail!("HTML should fail during stream opening");
        };
        server.finish()?;

        assert!(ena_stream_source(&error).to_string().contains("was HTML"));
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_transformed_content_encoding_during_open() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::initial(TEST_FASTQ_BYTES).with_header("Content-Encoding", "gzip"),
        ])?;
        let fastq = test_fastq(&server)?;

        let Err(error) = test_client(3)?.stream(fastq) else {
            bail!("transformed Content-Encoding should fail during stream opening");
        };
        server.finish()?;

        assert!(
            ena_stream_source(&error)
                .to_string()
                .contains("Content-Encoding")
        );
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_wrong_gzip_magic_during_open() -> Result<()> {
        let payload = b"NOabcdefghijklmnopqrstuvwxyz";
        assert_eq!(payload.len(), TEST_FASTQ_BYTES.len());
        let server = TestServer::spawn(vec![Exchange::initial(payload)])?;
        let fastq = test_fastq(&server)?;

        let Err(error) = test_client(1)?.stream(fastq) else {
            bail!("wrong gzip magic should fail during stream opening");
        };
        server.finish()?;

        assert!(ena_stream_source(&error).to_string().contains("gzip magic"));
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_compressed_md5_mismatch() -> Result<()> {
        let server = TestServer::spawn(vec![Exchange::initial(TEST_FASTQ_BYTES)])?;
        let mut fastq = test_fastq(&server)?;
        fastq.expected_md5 = [0; 16];
        let mut stream = test_client(1)?.stream(fastq)?;

        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("compressed MD5 mismatch should fail");
        server.finish()?;

        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("MD5 mismatch"));
        Ok(())
    }

    #[test]
    fn ena_stream_resumes_after_premature_eof() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10)
                .with_header("ETag", TEST_STRONG_ETAG),
            Exchange::ranged(TEST_FASTQ_BYTES, 10)
                .with_header("ETag", TEST_STRONG_ETAG)
                .expect_if_range(TEST_STRONG_ETAG),
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(2)?.stream(fastq)?;

        let mut output = Vec::new();
        let read_result = stream.read_to_end(&mut output);
        server.finish()?;
        read_result?;

        assert_eq!(output, TEST_FASTQ_BYTES);
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_changed_resumed_etag_before_delivering_suffix() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10)
                .with_header("ETag", TEST_STRONG_ETAG),
            Exchange::ranged(TEST_FASTQ_BYTES, 10)
                .with_header("ETag", REPLACEMENT_STRONG_ETAG)
                .expect_if_range(TEST_STRONG_ETAG),
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(1)?.stream(fastq)?;

        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("changed response identity should prevent resumed suffix delivery");
        server.finish()?;

        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(
            error
                .to_string()
                .contains("could not be verified as the same file")
        );
        assert_eq!(output, &TEST_FASTQ_BYTES[..10]);
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_missing_resumed_etag_before_delivering_suffix() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10)
                .with_header("ETag", TEST_STRONG_ETAG),
            Exchange::ranged(TEST_FASTQ_BYTES, 10)
                .without_header("ETag")
                .expect_if_range(TEST_STRONG_ETAG),
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(1)?.stream(fastq)?;

        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("missing resumed identity should prevent suffix delivery");
        server.finish()?;

        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(
            error
                .to_string()
                .contains("could not be verified as the same file")
        );
        assert_eq!(output, &TEST_FASTQ_BYTES[..10]);
        Ok(())
    }

    #[test]
    fn ena_stream_classifies_resumed_ok_after_if_range_as_identity_change() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10)
                .with_header("ETag", TEST_STRONG_ETAG),
            Exchange::ranged(TEST_FASTQ_BYTES, 10)
                .with_status(StatusCode::OK)
                .with_header("ETag", REPLACEMENT_STRONG_ETAG)
                .expect_if_range(TEST_STRONG_ETAG),
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(1)?.stream(fastq)?;

        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("a complete response after If-Range should indicate replacement");
        server.finish()?;

        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(
            error
                .to_string()
                .contains("could not be verified as the same file")
        );
        assert_eq!(output, &TEST_FASTQ_BYTES[..10]);
        Ok(())
    }

    #[test]
    fn ena_stream_refuses_nonzero_resume_without_strong_etag() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10).without_header("ETag"),
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(1)?.stream(fastq)?;

        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("a nonzero resume without identity evidence should fail closed");
        server.finish()?;

        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        let message = error.to_string();
        assert!(message.contains("did not provide enough information"));
        assert!(message.contains("compressed_offset: 10"));
        assert!(message.contains("reconnects: 0"));
        assert_eq!(output, &TEST_FASTQ_BYTES[..10]);
        Ok(())
    }

    #[test]
    fn ena_stream_retries_from_offset_zero_without_strong_etag() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 0).without_header("ETag"),
            Exchange::initial(TEST_FASTQ_BYTES).without_header("ETag"),
        ])?;
        let fastq = test_fastq(&server)?;

        let mut stream = test_client(1)?.stream(fastq)?;
        let mut output = Vec::new();
        let read_result = stream.read_to_end(&mut output);
        server.finish()?;
        read_result?;

        assert_eq!(output, TEST_FASTQ_BYTES);
        Ok(())
    }

    #[test]
    fn ena_stream_does_not_resume_with_unusable_initial_etag() -> Result<()> {
        let cases: [(&str, &[&str]); 3] = [
            ("weak", &["W/\"weak-representation\""]),
            ("malformed", &["not-quoted"]),
            (
                "duplicate",
                &["\"first-representation\"", "\"second-representation\""],
            ),
        ];

        for (case, etags) in cases {
            let mut initial =
                Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10).without_header("ETag");
            for etag in etags {
                initial = initial.add_header("ETag", *etag);
            }
            let server = TestServer::spawn(vec![initial])?;
            let fastq = test_fastq(&server)?;
            let mut stream = test_client(1)?.stream(fastq)?;

            let mut output = Vec::new();
            let error = stream
                .read_to_end(&mut output)
                .expect_err("unusable initial ETag should prohibit a nonzero resume");
            server.finish()?;

            assert_eq!(error.kind(), io::ErrorKind::InvalidData, "case: {case}");
            assert!(
                error
                    .to_string()
                    .contains("did not provide enough information"),
                "case: {case}"
            );
            assert_eq!(output, &TEST_FASTQ_BYTES[..10], "case: {case}");
        }
        Ok(())
    }

    #[test]
    fn ena_stream_resumes_across_multiple_premature_eofs() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 8),
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 8, 18),
            Exchange::ranged(TEST_FASTQ_BYTES, 18),
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(3)?.stream(fastq)?;

        let mut output = Vec::new();
        let read_result = stream.read_to_end(&mut output);
        server.finish()?;
        read_result?;

        assert_eq!(output, TEST_FASTQ_BYTES);
        Ok(())
    }

    #[test]
    fn ena_stream_exhaustion_preserves_last_cause_and_stream_context() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10),
            Exchange::ranged(TEST_FASTQ_BYTES, 10).with_status(StatusCode::SERVICE_UNAVAILABLE),
            Exchange::ranged(TEST_FASTQ_BYTES, 10).with_status(StatusCode::SERVICE_UNAVAILABLE),
        ])?;
        let fastq = test_fastq(&server)?;
        let mut client = test_client(1)?;
        client.max_consecutive_failures = 2;
        client.max_reconnects = 10;
        let mut stream = client.stream(fastq)?;

        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("third consecutive failure should exhaust a budget of two");
        server.finish()?;

        let message = error.to_string();
        assert_eq!(error.kind(), io::ErrorKind::Other);
        assert!(message.contains("ENA stream could not resume"));
        assert!(message.contains("accession=SRR35939766"));
        assert!(message.contains("compressed_offset=10"));
        assert!(message.contains("expected_compressed_bytes=28"));
        assert!(message.contains("reconnects=2"));
        assert!(message.contains("consecutive_failures=3"));
        assert!(message.contains("503 Service Unavailable"));
        let final_cause = error
            .source()
            .expect("retry exhaustion should retain its final mechanism cause");
        assert!(
            final_cause.to_string().contains("503 Service Unavailable"),
            "retry exhaustion source should retain the final HTTP cause"
        );
        Ok(())
    }

    #[test]
    fn ena_stream_resets_failure_pressure_at_the_retry_byte_threshold() -> Result<()> {
        let reset_bytes = usize::try_from(ENA_RETRY_RESET_BYTES)?;
        let mut payload = vec![0_u8; reset_bytes + 18];
        payload[..2].copy_from_slice(&[0x1f, 0x8b]);

        let below_server = TestServer::spawn(vec![
            Exchange::promised_suffix(&payload, 0, 2),
            Exchange::promised_suffix(&payload, 2, 2 + reset_bytes - 1),
        ])?;
        let below_fastq = test_fastq_for_payload(&below_server, &payload)?;
        let mut below_client = test_client(1)?;
        below_client.max_reconnects = 3;
        let mut below_stream = below_client.stream(below_fastq)?;

        let mut below_output = Vec::new();
        let below_error = below_stream
            .read_to_end(&mut below_output)
            .expect_err("sub-threshold progress should retain failure pressure");
        below_server.finish()?;
        assert!(below_error.to_string().contains("consecutive_failures=2"));

        let threshold_server = TestServer::spawn(vec![
            Exchange::promised_suffix(&payload, 0, 2),
            Exchange::promised_suffix(&payload, 2, 2 + reset_bytes),
            Exchange::ranged(&payload, 2 + reset_bytes),
        ])?;
        let threshold_fastq = test_fastq_for_payload(&threshold_server, &payload)?;
        let mut threshold_client = test_client(1)?;
        threshold_client.max_reconnects = 3;
        let mut threshold_stream = threshold_client.stream(threshold_fastq)?;

        let mut threshold_output = Vec::new();
        let threshold_result = threshold_stream.read_to_end(&mut threshold_output);
        threshold_server.finish()?;
        threshold_result?;
        assert_eq!(threshold_output, payload);
        Ok(())
    }

    #[test]
    fn ena_stream_enforces_lifetime_reconnect_limit_after_pressure_resets() -> Result<()> {
        let mut payload = vec![0_u8; 68];
        payload[..2].copy_from_slice(&[0x1f, 0x8b]);
        let mut exchanges = Vec::with_capacity(65);
        exchanges.push(Exchange::promised_suffix(&payload, 0, 3));
        for offset in 3..67 {
            exchanges.push(Exchange::promised_suffix(&payload, offset, offset + 1));
        }
        let server = TestServer::spawn(exchanges)?;
        let fastq = test_fastq_for_payload(&server, &payload)?;
        let mut client = test_client(64)?;
        client.max_consecutive_failures = 1;
        client.retry_reset_bytes = 1;
        client.initial_backoff = Duration::ZERO;
        client.max_backoff = Duration::ZERO;
        let mut stream = client.stream(fastq)?;

        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("the sixty-fifth replacement connection should not be attempted");
        server.finish()?;

        let message = error.to_string();
        assert!(message.contains("reconnects=64"));
        assert!(message.contains("consecutive_failures=1"));
        assert_eq!(output.len(), 67);
        Ok(())
    }

    #[test]
    fn full_jitter_stays_within_its_upper_bound() {
        for upper_bound in [
            Duration::ZERO,
            Duration::from_millis(250),
            Duration::from_secs(10),
        ] {
            for _ in 0..100 {
                assert!(full_jitter(upper_bound) <= upper_bound);
            }
        }
    }

    #[test]
    fn ena_stream_recovers_from_retryable_http_statuses() -> Result<()> {
        for status in [
            StatusCode::REQUEST_TIMEOUT,
            StatusCode::TOO_MANY_REQUESTS,
            StatusCode::SERVICE_UNAVAILABLE,
        ] {
            let server = TestServer::spawn(vec![
                Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10)
                    .with_header("ETag", TEST_STRONG_ETAG),
                Exchange::ranged(TEST_FASTQ_BYTES, 10)
                    .with_status(status)
                    .without_header("ETag")
                    .expect_if_range(TEST_STRONG_ETAG),
                Exchange::ranged(TEST_FASTQ_BYTES, 10)
                    .with_header("ETag", TEST_STRONG_ETAG)
                    .expect_if_range(TEST_STRONG_ETAG),
            ])?;
            let fastq = test_fastq(&server)?;
            let mut stream = test_client(2)?.stream(fastq)?;

            let mut output = Vec::new();
            let read_result = stream.read_to_end(&mut output);
            server.finish()?;
            read_result?;

            assert_eq!(output, TEST_FASTQ_BYTES, "recovery after {status}");
        }
        Ok(())
    }

    #[test]
    fn ena_stream_recovers_from_initial_rate_limit_response() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::initial(TEST_FASTQ_BYTES).with_status(StatusCode::TOO_MANY_REQUESTS),
            Exchange::initial(TEST_FASTQ_BYTES),
        ])?;
        let fastq = test_fastq(&server)?;

        let mut stream = test_client(1)?.stream(fastq)?;
        let mut output = Vec::new();
        let read_result = stream.read_to_end(&mut output);
        server.finish()?;
        read_result?;

        assert_eq!(output, TEST_FASTQ_BYTES);
        Ok(())
    }

    #[test]
    fn ena_stream_does_not_retry_nonretryable_http_status() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10),
            Exchange::ranged(TEST_FASTQ_BYTES, 10).with_status(StatusCode::NOT_FOUND),
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(2)?.stream(fastq)?;

        let mut output = Vec::new();
        let error = stream
            .read_to_end(&mut output)
            .expect_err("ranged 404 should fail without another request");
        server.finish()?;

        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("404 Not Found"));
        Ok(())
    }

    #[test]
    fn ena_stream_classifies_initial_not_found_as_indeterminate() -> Result<()> {
        let server = TestServer::spawn(vec![
            Exchange::initial(TEST_FASTQ_BYTES).with_status(StatusCode::NOT_FOUND),
        ])?;
        let fastq = test_fastq(&server)?;

        let Err(error) = test_client(1)?.stream(fastq) else {
            bail!("initial 404 should be indeterminate input");
        };
        server.finish()?;

        assert!(matches!(
            error,
            RunError::IndeterminateInput(IndeterminateInputError::Stream { .. })
        ));
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_invalid_ranged_responses() -> Result<()> {
        let cases = [
            (
                Exchange::ranged(TEST_FASTQ_BYTES, 10).without_header("Content-Range"),
                "did not include Content-Range",
            ),
            (
                Exchange::ranged(TEST_FASTQ_BYTES, 10).with_header(
                    "Content-Range",
                    format!("bytes 11-27/{}", TEST_FASTQ_BYTES.len()),
                ),
                "resumed at byte",
            ),
            (
                Exchange::ranged(TEST_FASTQ_BYTES, 10).with_header(
                    "Content-Range",
                    format!("bytes 10-20/{}", TEST_FASTQ_BYTES.len()),
                ),
                "partial suffix",
            ),
            (
                Exchange::ranged(TEST_FASTQ_BYTES, 10).with_header("Content-Length", "17"),
                "Content-Length",
            ),
            (
                Exchange::ranged(TEST_FASTQ_BYTES, 10).with_header(
                    "Content-Range",
                    format!("bytes 10-28/{}", TEST_FASTQ_BYTES.len() + 1),
                ),
                "catalogue expected",
            ),
        ];

        for (exchange, expected_message) in cases {
            let error = stream_error_after_partial(exchange)?;
            assert!(
                error.to_string().contains(expected_message),
                "expected `{expected_message}` in `{error}`"
            );
        }
        Ok(())
    }

    #[test]
    fn ena_stream_rejects_directory_redirect_during_open() -> Result<()> {
        let redirect = Exchange {
            expected_target: FASTQ_TARGET.to_owned(),
            expected_range_offset: None,
            expected_if_range: None,
            status: StatusCode::FOUND,
            headers: vec![
                ("Location".to_owned(), "/".to_owned()),
                ("Content-Length".to_owned(), "0".to_owned()),
            ],
            body: Vec::new(),
        };
        let mut directory = Exchange::initial(TEST_FASTQ_BYTES);
        directory.expected_target = "/".to_owned();
        let server = TestServer::spawn(vec![redirect, directory])?;
        let fastq = test_fastq(&server)?;

        let Err(error) = test_client(1)?.stream(fastq) else {
            bail!("directory redirect should fail during stream opening");
        };
        server.finish()?;

        assert!(
            ena_stream_source(&error)
                .to_string()
                .contains("directory URL")
        );
        Ok(())
    }

    #[test]
    fn ena_stream_preserves_range_and_if_range_across_resume_redirect() -> Result<()> {
        const REDIRECTED_TARGET: &str = "/redirected.fastq.gz";

        let redirect = Exchange::ranged(TEST_FASTQ_BYTES, 10)
            .with_status(StatusCode::FOUND)
            .with_header("Location", REDIRECTED_TARGET)
            .expect_if_range(TEST_STRONG_ETAG);
        let mut resumed = Exchange::ranged(TEST_FASTQ_BYTES, 10)
            .with_header("ETag", TEST_STRONG_ETAG)
            .expect_if_range(TEST_STRONG_ETAG);
        resumed.expected_target = REDIRECTED_TARGET.to_owned();
        let server = TestServer::spawn(vec![
            Exchange::promised_suffix(TEST_FASTQ_BYTES, 0, 10)
                .with_header("ETag", TEST_STRONG_ETAG),
            redirect,
            resumed,
        ])?;
        let fastq = test_fastq(&server)?;
        let mut stream = test_client(1)?.stream(fastq)?;

        let mut output = Vec::new();
        let read_result = stream.read_to_end(&mut output);
        server.finish()?;
        read_result?;

        assert_eq!(output, TEST_FASTQ_BYTES);
        Ok(())
    }

    #[test]
    fn scripted_server_reports_request_range_mismatches() -> Result<()> {
        let server = TestServer::spawn(vec![Exchange::ranged(TEST_FASTQ_BYTES, 10)])?;
        let url = server.fastq_url()?;
        let client = Client::builder().build()?;

        let request_result = client
            .get(url.as_str())
            .header("Accept-Encoding", "identity")
            .send();
        assert!(request_result.is_err());

        let error = server
            .finish()
            .expect_err("request mismatch should reach the owning test");
        assert!(error.to_string().contains("expected `bytes=10-`"));
        assert!(error.to_string().contains("observed `<missing>`"));
        Ok(())
    }

    const FASTQ_TARGET: &str = "/reads.fastq.gz";
    const SHUTDOWN_TARGET: &str = "/__nuclease_test_shutdown";
    const MAX_REQUEST_HEADER_BYTES: usize = 16 * 1024;
    const TEST_STRONG_ETAG: &str = "\"test-representation\"";
    const REPLACEMENT_STRONG_ETAG: &str = "\"replacement-representation\"";

    struct TestServer {
        address: SocketAddr,
        thread: Option<JoinHandle<Result<()>>>,
    }

    impl TestServer {
        fn spawn(exchanges: Vec<Exchange>) -> Result<Self> {
            let listener = TcpListener::bind("127.0.0.1:0")?;
            let address = listener.local_addr()?;
            let thread = thread::spawn(move || serve_exchanges(&listener, exchanges));

            Ok(Self {
                address,
                thread: Some(thread),
            })
        }

        fn fastq_url(&self) -> Result<Url> {
            Ok(Url::parse(&format!(
                "http://{}{}",
                self.address, FASTQ_TARGET
            ))?)
        }

        fn finish(mut self) -> Result<()> {
            let shutdown_result = request_shutdown(self.address);
            let server_result = self
                .thread
                .take()
                .ok_or_else(|| eyre!("test server thread was already joined"))?
                .join()
                .map_err(|_| eyre!("test server thread panicked"))?;

            server_result?;
            shutdown_result?;
            Ok(())
        }
    }

    impl Drop for TestServer {
        fn drop(&mut self) {
            if let Some(thread) = self.thread.take() {
                let _ = request_shutdown(self.address);
                let _ = thread.join();
            }
        }
    }

    struct Exchange {
        expected_target: String,
        expected_range_offset: Option<u64>,
        expected_if_range: Option<String>,
        status: StatusCode,
        headers: Vec<(String, String)>,
        body: Vec<u8>,
    }

    impl Exchange {
        fn initial(payload: &[u8]) -> Self {
            Self::promised_suffix(payload, 0, payload.len())
        }

        fn ranged(payload: &[u8], offset: usize) -> Self {
            Self::promised_suffix(payload, offset, payload.len())
        }

        fn promised_suffix(payload: &[u8], offset: usize, delivered_end: usize) -> Self {
            let status = if offset == 0 {
                StatusCode::OK
            } else {
                StatusCode::PARTIAL_CONTENT
            };
            let mut headers = vec![
                (
                    "Content-Length".to_owned(),
                    (payload.len() - offset).to_string(),
                ),
                ("Accept-Ranges".to_owned(), "bytes".to_owned()),
                ("Content-Type".to_owned(), "application/x-gzip".to_owned()),
                ("ETag".to_owned(), TEST_STRONG_ETAG.to_owned()),
            ];
            if offset > 0 {
                headers.push((
                    "Content-Range".to_owned(),
                    format!("bytes {}-{}/{}", offset, payload.len() - 1, payload.len()),
                ));
            }

            Self {
                expected_target: FASTQ_TARGET.to_owned(),
                expected_range_offset: (offset > 0).then_some(offset as u64),
                expected_if_range: (offset > 0).then(|| TEST_STRONG_ETAG.to_owned()),
                status,
                headers,
                body: payload[offset..delivered_end].to_vec(),
            }
        }

        fn with_status(mut self, status: StatusCode) -> Self {
            self.status = status;
            self
        }

        fn expect_if_range(mut self, value: &str) -> Self {
            self.expected_if_range = Some(value.to_owned());
            self
        }

        fn with_header(mut self, name: &str, value: impl Into<String>) -> Self {
            let value = value.into();
            if let Some((_, existing)) = self
                .headers
                .iter_mut()
                .find(|(header, _)| header.eq_ignore_ascii_case(name))
            {
                *existing = value;
            } else {
                self.headers.push((name.to_owned(), value));
            }
            self
        }

        fn add_header(mut self, name: &str, value: impl Into<String>) -> Self {
            self.headers.push((name.to_owned(), value.into()));
            self
        }

        fn without_header(mut self, name: &str) -> Self {
            self.headers
                .retain(|(header, _)| !header.eq_ignore_ascii_case(name));
            self
        }

        fn serve(self, stream: &mut TcpStream, request: &[u8]) -> Result<()> {
            self.verify_request(request)?;
            self.write_response(stream)
        }

        fn verify_request(&self, request: &[u8]) -> Result<()> {
            let request = std::str::from_utf8(request)?;
            let mut lines = request.split("\r\n");
            let request_line = lines
                .next()
                .ok_or_else(|| eyre!("HTTP request did not include a request line"))?;
            ensure!(
                request_line == format!("GET {} HTTP/1.1", self.expected_target),
                "unexpected HTTP request line: expected `GET {} HTTP/1.1`, observed `{request_line}`",
                self.expected_target
            );

            let mut accept_encoding = None;
            let mut range = None;
            let mut if_range = None;
            for line in lines.take_while(|line| !line.is_empty()) {
                let Some((name, value)) = line.split_once(':') else {
                    bail!("malformed HTTP request header: {line}");
                };
                let value = value.trim();
                if name.eq_ignore_ascii_case("Accept-Encoding") {
                    ensure!(
                        accept_encoding.replace(value).is_none(),
                        "HTTP request repeated Accept-Encoding"
                    );
                } else if name.eq_ignore_ascii_case("Range") {
                    ensure!(
                        range.replace(value).is_none(),
                        "HTTP request repeated Range"
                    );
                } else if name.eq_ignore_ascii_case("If-Range") {
                    ensure!(
                        if_range.replace(value).is_none(),
                        "HTTP request repeated If-Range"
                    );
                }
            }

            ensure!(
                accept_encoding.is_some_and(|value| value.eq_ignore_ascii_case("identity")),
                "HTTP request did not use Accept-Encoding: identity"
            );
            match self.expected_range_offset {
                Some(offset) => ensure!(
                    range == Some(format!("bytes={offset}-").as_str()),
                    "unexpected Range header: expected `bytes={offset}-`, observed `{}`",
                    range.unwrap_or("<missing>")
                ),
                None => ensure!(
                    range.is_none(),
                    "unexpected Range header on initial request: {}",
                    range.unwrap_or("<missing>")
                ),
            }
            match self.expected_if_range.as_deref() {
                Some(expected) => ensure!(
                    if_range == Some(expected),
                    "unexpected If-Range header: expected `{expected}`, observed `{}`",
                    if_range.unwrap_or("<missing>")
                ),
                None => ensure!(
                    if_range.is_none(),
                    "unexpected If-Range header: expected `<missing>`, observed `{}`",
                    if_range.unwrap_or("<missing>")
                ),
            }

            Ok(())
        }

        fn write_response(&self, stream: &mut TcpStream) -> Result<()> {
            let reason = self.status.canonical_reason().unwrap_or("Unknown");
            let mut response = format!("HTTP/1.1 {} {reason}\r\n", self.status.as_u16());
            for (name, value) in &self.headers {
                response.push_str(name);
                response.push_str(": ");
                response.push_str(value);
                response.push_str("\r\n");
            }
            response.push_str("Connection: close\r\n\r\n");

            stream.write_all(response.as_bytes())?;
            stream.write_all(&self.body)?;
            stream.flush()?;
            Ok(())
        }
    }

    fn serve_exchanges(listener: &TcpListener, exchanges: Vec<Exchange>) -> Result<()> {
        for (index, exchange) in exchanges.into_iter().enumerate() {
            let (mut stream, _) = listener.accept()?;
            let request = read_http_request(&mut stream)?;
            ensure!(
                !is_shutdown_request(&request),
                "test server was shut down before scripted exchange {} arrived",
                index + 1
            );
            exchange.serve(&mut stream, &request)?;
        }

        let (mut stream, _) = listener.accept()?;
        let request = read_http_request(&mut stream)?;
        ensure!(
            is_shutdown_request(&request),
            "test server received an unexpected request after its script was exhausted: {}",
            String::from_utf8_lossy(&request)
                .split("\r\n")
                .next()
                .unwrap_or("<missing request line>")
        );
        Ok(())
    }

    fn read_http_request(stream: &mut TcpStream) -> Result<Vec<u8>> {
        stream.set_read_timeout(Some(Duration::from_secs(5)))?;
        let mut request = Vec::with_capacity(1024);
        let mut chunk = [0_u8; 512];

        loop {
            let bytes_read = stream.read(&mut chunk)?;
            ensure!(
                bytes_read > 0,
                "HTTP client closed before completing request headers"
            );
            request.extend_from_slice(&chunk[..bytes_read]);
            ensure!(
                request.len() <= MAX_REQUEST_HEADER_BYTES,
                "HTTP request headers exceeded {MAX_REQUEST_HEADER_BYTES} bytes"
            );
            if request.windows(4).any(|window| window == b"\r\n\r\n") {
                return Ok(request);
            }
        }
    }

    fn is_shutdown_request(request: &[u8]) -> bool {
        request.starts_with(format!("GET {SHUTDOWN_TARGET} HTTP/1.1\r\n").as_bytes())
    }

    fn request_shutdown(address: SocketAddr) -> Result<()> {
        let mut stream = TcpStream::connect(address)?;
        write!(
            stream,
            "GET {SHUTDOWN_TARGET} HTTP/1.1\r\nHost: {address}\r\nConnection: close\r\n\r\n"
        )?;
        stream.flush()?;
        Ok(())
    }
}
