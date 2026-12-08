//! Bounded, explicitly selected FASTQ input decoding for HTTP uploads.

use std::io::{self, Cursor, Read};
use std::sync::{Arc, Mutex};

use flate2::read::MultiGzDecoder;

/// The first input failure, retained independently of the parser's error type.
#[derive(Debug)]
pub(crate) enum InputFailure {
    /// No decoded input was supplied.
    Empty,

    /// The decoded input does not begin with the FASTQ marker.
    UnsupportedFormat,

    /// The decoded input exceeds its total byte limit.
    DecodedLimit,

    /// A physical line exceeds its byte limit, including its terminator.
    LineLimit,

    /// Gzip decoding or trailer validation failed.
    Gzip(io::Error),

    /// Reading the underlying transport failed.
    Transport(io::Error),
}

/// Shared first-error slot for the input reader and its worker.
#[derive(Clone, Default)]
pub(crate) struct InputFailureCapture(Arc<Mutex<Option<InputFailure>>>);

impl InputFailureCapture {
    /// Remove the recorded failure after the reader has stopped.
    pub(crate) fn take(&self) -> Option<InputFailure> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .take()
    }

    fn record(&self, failure: InputFailure) -> io::Error {
        // A panic while holding this lock cannot invalidate Option's invariants.
        let mut slot = self
            .0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);

        if slot.is_none() {
            *slot = Some(failure);
        }

        io::Error::other("input failed")
    }
}

struct Transport<R> {
    inner: R,
    failure: InputFailureCapture,
}

impl<R: Read> Read for Transport<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self.inner.read(buf) {
            Err(error) if error.kind() != io::ErrorKind::Interrupted => {
                Err(self.failure.record(InputFailure::Transport(error)))
            }

            result => result,
        }
    }
}

struct Gzip<R> {
    inner: MultiGzDecoder<R>,
    failure: InputFailureCapture,
}

impl<R: Read> Read for Gzip<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self.inner.read(buf) {
            Err(error) if error.kind() != io::ErrorKind::Interrupted => {
                Err(self.failure.record(InputFailure::Gzip(error)))
            }

            result => result,
        }
    }
}

struct Guard<R> {
    inner: R,
    failure: InputFailureCapture,
    max_decoded_bytes: u64,
    max_line_bytes: usize,
    decoded_bytes: u64,
    line_bytes: usize,
    failed: bool,
}

impl<R: Read> Read for Guard<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.failed {
            return Err(io::Error::other("input failed"));
        }

        let n = self.inner.read(buf)?;

        let total = u64::try_from(n)
            .ok()
            .and_then(|n| self.decoded_bytes.checked_add(n));

        match total {
            Some(total) if total <= self.max_decoded_bytes => self.decoded_bytes = total,

            _ => {
                self.failed = true;
                return Err(self.failure.record(InputFailure::DecodedLimit));
            }
        }

        for segment in buf[..n].split_inclusive(|&byte| byte == b'\n') {
            match self.line_bytes.checked_add(segment.len()) {
                Some(length) if length <= self.max_line_bytes => self.line_bytes = length,

                _ => {
                    self.failed = true;
                    return Err(self.failure.record(InputFailure::LineLimit));
                }
            }

            if segment.last() == Some(&b'\n') {
                self.line_bytes = 0;
            }
        }

        Ok(n)
    }
}

/// Select plain or gzip input, enforce decoded limits, and require a FASTQ marker.
///
/// The caller must consume the reader to EOF to validate gzip trailers and members.
pub(crate) fn prepare(
    reader: impl Read + Send + 'static,
    max_decoded_bytes: u64,
    max_line_bytes: usize,
    failure: &InputFailureCapture,
) -> io::Result<Box<dyn Read + Send>> {
    let mut transport = Transport {
        inner: reader,
        failure: failure.clone(),
    };

    let mut probe = [0; 2];
    let first = loop {
        match transport.read(&mut probe[..1]) {
            Err(error) if error.kind() == io::ErrorKind::Interrupted => {}

            result => break result?,
        }
    };

    if first == 0 {
        return Err(failure.record(InputFailure::Empty));
    }

    let mut probe_len = 1_u64;

    if probe[0] == 0x1f {
        let second = loop {
            match transport.read(&mut probe[1..]) {
                Err(error) if error.kind() == io::ErrorKind::Interrupted => {}

                result => break result?,
            }
        };

        if second != 0 {
            probe_len = 2;
        }
    }

    let gzip = probe_len == 2 && probe == [0x1f, 0x8b];
    let source = Cursor::new(probe).take(probe_len).chain(transport);
    let decoded: Box<dyn Read + Send> = if gzip {
        Box::new(Gzip {
            inner: MultiGzDecoder::new(source),
            failure: failure.clone(),
        })
    } else {
        Box::new(source)
    };

    let mut guarded = Guard {
        inner: decoded,
        failure: failure.clone(),
        max_decoded_bytes,
        max_line_bytes,
        decoded_bytes: 0,
        line_bytes: 0,
        failed: false,
    };

    let mut marker = [0];
    let n = loop {
        match guarded.read(&mut marker) {
            Err(error) if error.kind() == io::ErrorKind::Interrupted => {}

            result => break result?,
        }
    };

    if n == 0 {
        return Err(failure.record(InputFailure::Empty));
    }

    if marker[0] != b'@' {
        return Err(failure.record(InputFailure::UnsupportedFormat));
    }

    Ok(Box::new(Cursor::new(marker).chain(guarded)))
}

#[cfg(test)]
mod tests {
    use std::io::{self, Cursor, Read, Write};

    use flate2::{Compression, write::GzEncoder};

    use super::{InputFailure, InputFailureCapture, prepare};

    const FASTQ: &[u8] = b"@r\nAC\n+\n!!\n";

    struct Bytewise<R>(R);

    impl<R: Read> Read for Bytewise<R> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let len = buf.len().min(1);
            self.0.read(&mut buf[..len])
        }
    }

    struct Chunked<R> {
        inner: R,
        size: usize,
    }

    impl<R: Read> Read for Chunked<R> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let len = buf.len().min(self.size);
            self.inner.read(&mut buf[..len])
        }
    }

    fn gzip(data: &[u8]) -> Vec<u8> {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(data).expect("compress");

        encoder.finish().expect("finish gzip")
    }

    fn run(data: Vec<u8>, total: u64, line: usize) -> (io::Result<Vec<u8>>, Option<InputFailure>) {
        let failure = InputFailureCapture::default();
        let result =
            prepare(Bytewise(Cursor::new(data)), total, line, &failure).and_then(|mut reader| {
                let mut output = Vec::new();
                reader.read_to_end(&mut output)?;

                Ok(output)
            });

        (result, failure.take())
    }

    #[test]
    fn plain_gzip_and_concatenated_members() {
        let mut members = gzip(&FASTQ[..4]);
        members.extend(gzip(&FASTQ[4..]));

        for data in [FASTQ.to_vec(), gzip(FASTQ), members] {
            let (result, failure) = run(
                data,
                u64::try_from(FASTQ.len()).expect("FASTQ length fits in u64"),
                3,
            );

            assert_eq!(result.expect("valid input"), FASTQ);
            assert!(failure.is_none());
        }
    }

    #[test]
    fn empty_and_unsupported_input() {
        for data in [vec![], gzip(b"")] {
            let (result, failure) = run(data, 100, 100);

            assert!(result.is_err());
            assert!(matches!(failure, Some(InputFailure::Empty)));
        }

        for data in [
            b">fasta\nAC\n".to_vec(),
            b"BZh9".to_vec(),
            vec![0xfd, b'7', b'z'],
            gzip(b">fasta\n"),
        ] {
            let (result, failure) = run(data, 100, 100);

            assert!(result.is_err());
            assert!(matches!(failure, Some(InputFailure::UnsupportedFormat)));
        }
    }

    #[test]
    fn total_and_line_limits_include_all_bytes() {
        let (result, failure) = run(
            FASTQ.to_vec(),
            u64::try_from(FASTQ.len()).expect("FASTQ length fits in u64") - 1,
            3,
        );

        assert!(result.is_err());
        assert!(matches!(failure, Some(InputFailure::DecodedLimit)));

        for data in [
            b"@long\nA\n+\n!\n".as_slice(),
            b"@r\nA\n+long\n!\n",
            b"@r\r\nA\r\n+\r\n!\r\n",
            b"@r\nA\n+\n!!!!",
        ] {
            let (result, failure) = run(data.to_vec(), 100, 3);

            assert!(result.is_err());
            assert!(matches!(failure, Some(InputFailure::LineLimit)));
        }

        for data in [b"@r\r\nA\r\n+\r\n!\r\n".as_slice(), b"@r\nA\n+\n!!!!"] {
            let (result, failure) = run(
                data.to_vec(),
                u64::try_from(data.len()).expect("input length fits in u64"),
                4,
            );

            assert_eq!(result.expect("boundary"), data);
            assert!(failure.is_none());
        }
    }

    #[test]
    fn chunked_limits_cover_multiple_lines_and_boundaries() {
        let data = b"@r\r\nA\r\n+\r\n!!!!";

        for size in [1, 3, 64] {
            for (total, line, expected) in [
                (
                    u64::try_from(data.len()).expect("input length fits in u64"),
                    4,
                    None,
                ),
                (
                    u64::try_from(data.len()).expect("input length fits in u64") - 1,
                    4,
                    Some("total"),
                ),
                (100, 3, Some("line")),
            ] {
                let failure = InputFailureCapture::default();
                let source = Chunked {
                    inner: Cursor::new(data.to_vec()),
                    size,
                };
                let result = prepare(source, total, line, &failure).and_then(|mut reader| {
                    let mut output = Vec::new();
                    reader.read_to_end(&mut output)?;
                    Ok(output)
                });

                match expected {
                    None => {
                        assert_eq!(result.expect("boundary"), data);
                        assert!(failure.take().is_none());
                    }

                    Some("total") => {
                        assert!(result.is_err());
                        assert!(matches!(failure.take(), Some(InputFailure::DecodedLimit)));
                    }

                    Some("line") => {
                        assert!(result.is_err());
                        assert!(matches!(failure.take(), Some(InputFailure::LineLimit)));
                    }

                    _ => unreachable!(),
                }
            }
        }
    }

    #[test]
    fn limit_failure_is_terminal_even_after_capture_is_taken() {
        for size in [1, 64] {
            for (total, line) in [(4, 100), (100, 2)] {
                let failure = InputFailureCapture::default();
                let source = Chunked {
                    inner: Cursor::new(FASTQ.to_vec()),
                    size,
                };
                let mut reader = prepare(source, total, line, &failure).expect("prepare");
                let mut output = Vec::new();

                assert!(reader.read_to_end(&mut output).is_err());
                assert!(matches!(
                    failure.take(),
                    Some(InputFailure::DecodedLimit | InputFailure::LineLimit)
                ));
                assert!(reader.read(&mut [0; 16]).is_err());
                assert!(failure.take().is_none());
            }
        }
    }

    #[test]
    fn gzip_truncation_and_bad_trailer_are_captured() {
        let mut truncated = gzip(FASTQ);
        truncated.truncate(truncated.len() - 4);
        let mut corrupt = gzip(FASTQ);
        let last = corrupt.len() - 1;
        corrupt[last] ^= 1;

        for data in [truncated, corrupt] {
            let (result, failure) = run(data, 100, 100);

            assert!(result.is_err());
            assert!(matches!(failure, Some(InputFailure::Gzip(_))));
        }
    }

    struct Faulty {
        data: Cursor<Vec<u8>>,
        interrupted: bool,
        fail: bool,
    }

    impl Read for Faulty {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            if self.interrupted {
                self.interrupted = false;
                return Err(io::ErrorKind::Interrupted.into());
            }

            let n = self.data.read(buf)?;

            if n == 0 && self.fail {
                return Err(io::Error::new(
                    io::ErrorKind::ConnectionReset,
                    "original transport error",
                ));
            }

            Ok(n)
        }
    }

    #[test]
    fn transport_failure_survives_gzip_wrapper() {
        let failure = InputFailureCapture::default();
        let source = Faulty {
            data: Cursor::new(gzip(FASTQ)[..12].to_vec()),
            interrupted: false,
            fail: true,
        };
        let result = prepare(source, 100, 100, &failure)
            .and_then(|mut reader| io::copy(&mut reader, &mut io::sink()));

        assert!(result.is_err());
        match failure.take() {
            Some(InputFailure::Transport(error)) => {
                assert_eq!(error.kind(), io::ErrorKind::ConnectionReset);
                assert_eq!(error.to_string(), "original transport error");
            }

            other => panic!("unexpected failure: {other:?}"),
        }
    }

    #[test]
    fn interrupted_reads_recover_without_capture() {
        for data in [FASTQ.to_vec(), gzip(FASTQ)] {
            let failure = InputFailureCapture::default();
            let source = Faulty {
                data: Cursor::new(data),
                interrupted: true,
                fail: false,
            };
            let mut reader = prepare(source, 100, 100, &failure).expect("prepare");
            let mut output = Vec::new();
            reader.read_to_end(&mut output).expect("read");

            assert_eq!(output, FASTQ);
            assert!(failure.take().is_none());
        }
    }
}
