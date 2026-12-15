//! Recycled batches of parsed records, one independent stream per input.

use std::{
    panic::{self, AssertUnwindSafe},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
        mpsc::{self, Receiver, SyncSender},
    },
    thread::{self, Scope},
};

use needletail::{
    errors::ParseError,
    parser::{FastxReader, Format},
};
use spillover::sorter::{Buffer, BufferError, ChunkBuffer, StageInput};
use spillover_bio::{SeqRecord, SeqRecordArena, SeqRecordView};

use crate::{
    error::{InternalError, Result},
    pipeline::paired::Buffers,
};

struct Producer {
    buffers: Buffers,
    stopped: Arc<AtomicBool>,
    empty: Receiver<SeqRecordArena>,
    filled: SyncSender<Transfer>,
}

struct Feed {
    depth: usize,
    stopped: Arc<AtomicBool>,
    ready: Receiver<Transfer>,
    free: SyncSender<SeqRecordArena>,
}

pub(super) enum Part<'a> {
    Records(&'a [SeqRecordView<'a>]),
    Error(ParseError),
    Unsupported(Format),
    Eof,
}

struct Window<'a> {
    rows: Vec<SeqRecordView<'a>>,
    pos: usize,
    end: Option<Part<'a>>,
}

impl Page {
    fn window(&mut self) -> Window<'_> {
        let mut window = Window {
            rows: Vec::new(),
            pos: 0,
            end: None,
        };
        match self {
            Self::Records(arena) => window.rows = arena.items(),
            Self::Large { record, .. } => window.rows.push(record.as_view()),
            Self::Unsupported(format) => window.end = Some(Part::Unsupported(*format)),
            Self::Error(error) => window.end = Some(Part::Error(error.clone())),
            Self::Eof => window.end = Some(Part::Eof),
        }
        window
    }
}

impl Window<'_> {
    fn remaining(&self) -> usize {
        self.rows.len() - self.pos
    }

    fn exhausted(&self) -> bool {
        self.remaining() == 0 && self.end.is_none()
    }

    fn take(&mut self, count: usize) -> Part<'_> {
        if matches!(self.end, Some(Part::Eof)) {
            return Part::Eof;
        }
        if let Some(end) = self.end.take() {
            return end;
        }
        let start = self.pos;
        self.pos += count;
        Part::Records(&self.rows[start..self.pos])
    }
}

/// Return false only before either parser has advanced. Dropping both feeds
/// unblocks channel waits before the scope joins the reader threads.
pub(super) fn read(
    buffers: Buffers,
    left: &mut dyn FastxReader,
    right: &mut dyn FastxReader,
    accept: impl FnMut(Part<'_>, Part<'_>) -> Result<()>,
) -> Result<bool> {
    thread::scope(|scope| {
        let Ok(first) = start(scope, left, buffers) else {
            return Ok(false);
        };
        let Ok(second) = start(scope, right, buffers) else {
            return Ok(false);
        };
        paired(&first, &second, accept)?;
        Ok(true)
    })
}

fn paired(
    left: &Feed,
    right: &Feed,
    mut accept: impl FnMut(Part<'_>, Part<'_>) -> Result<()>,
) -> Result<()> {
    left.seed();
    right.seed();
    let (mut left_page, mut right_page) = (left.recv()?, right.recv()?);
    let (mut l, mut r) = (left_page.window(), right_page.window());
    loop {
        let count = l.remaining().min(r.remaining()).max(1);
        let (first, second) = (l.take(count), r.take(count));
        if matches!((&first, &second), (Part::Eof, Part::Eof)) {
            return Ok(());
        }
        let terminal = matches!(first, Part::Error(_) | Part::Unsupported(_))
            || matches!(second, Part::Error(_) | Part::Unsupported(_));
        accept(first, second)?;
        if terminal {
            return Ok(());
        }
        if l.exhausted() {
            drop(l);
            left_page = left.advance(left_page)?;
            l = left_page.window();
        }
        if r.exhausted() {
            drop(r);
            right_page = right.advance(right_page)?;
            r = right_page.window();
        }
    }
}

enum Page {
    Records(SeqRecordArena),
    Large {
        record: SeqRecord,
        release: SyncSender<()>,
    },
    Unsupported(Format),
    Error(ParseError),
    Eof,
}

type Transfer = std::result::Result<Page, ReaderFailure>;

enum ReaderFailure {
    Storage(BufferError),
    Panicked(Box<dyn std::any::Any + Send>),
}

fn start<'s>(
    scope: &'s Scope<'s, '_>,
    reader: &'s mut dyn FastxReader,
    buffers: Buffers,
) -> std::io::Result<Feed> {
    let (free, empty) = mpsc::sync_channel(buffers.depth);
    let (filled, ready) = mpsc::sync_channel(buffers.depth);
    let stopped = Arc::new(AtomicBool::new(false));
    let producer = Producer {
        buffers,
        stopped: Arc::clone(&stopped),
        empty,
        filled,
    };
    thread::Builder::new().spawn_scoped(scope, move || {
        if let Some(end) = producer.produce(reader) {
            let _ = producer.filled.send(end);
        }
    })?;
    Ok(Feed {
        depth: buffers.depth,
        stopped,
        ready,
        free,
    })
}

impl Drop for Feed {
    fn drop(&mut self) {
        self.stopped.store(true, Ordering::Relaxed);
    }
}

impl Feed {
    // Do not advance either parser if the other thread could not start.
    fn seed(&self) {
        for _ in 0..self.depth {
            // Arena insertion grows storage fallibly. A short stream may finish
            // during seeding; only the ready channel reports its terminal state.
            if self.free.send(SeqRecordArena::new()).is_err() {
                break;
            }
        }
    }

    fn advance(&self, page: Page) -> Result<Page> {
        self.recycle(page);
        self.recv()
    }

    fn recv(&self) -> Result<Page> {
        match self.ready.recv() {
            Ok(Err(ReaderFailure::Panicked(payload))) => panic::resume_unwind(payload),
            Ok(Err(ReaderFailure::Storage(error))) => Err(InternalError::PlanInvariant {
                detail: error.to_string(),
            }
            .into()),
            Ok(Ok(page)) => Ok(page),
            Err(_) => Err(InternalError::PlanInvariant {
                detail: "reader stopped before EOF".into(),
            }
            .into()),
        }
    }

    fn recycle(&self, page: Page) {
        if let Page::Records(mut arena) = page {
            (&mut arena).clear();
            let _ = self.free.send(arena);
        } else if let Page::Large { release, .. } = page {
            let _ = release.send(());
        }
    }
}

impl Producer {
    fn rotate(&self, current: SeqRecordArena) -> Option<SeqRecordArena> {
        self.filled.send(Ok(Page::Records(current))).ok()?;
        self.empty.recv().ok()
    }

    fn send_large(&self, view: &SeqRecordView<'_>) -> Option<()> {
        // Do not read ahead or inflate a reusable arena for an outlier.
        let (release, done) = mpsc::sync_channel(1);
        let record = SeqRecord::from_slices(view.name(), view.sequence(), view.quality());
        self.filled.send(Ok(Page::Large { record, release })).ok()?;
        done.recv().ok()
    }

    fn produce(&self, reader: &mut dyn FastxReader) -> Option<Transfer> {
        let mut batch = self.empty.recv().ok()?;
        let end = loop {
            if self.stopped.load(Ordering::Relaxed) {
                return None;
            }
            let parser = &mut *reader;
            let record = match panic::catch_unwind(AssertUnwindSafe(move || {
                let reader = parser;
                reader.next()
            })) {
                Err(payload) => break Err(ReaderFailure::Panicked(payload)),
                Ok(None) => break Ok(Page::Eof),
                Ok(Some(Err(error))) => break Ok(Page::Error(error)),
                Ok(Some(Ok(record))) => record,
            };
            let Some(quality) = record.qual() else {
                break Ok(Page::Unsupported(record.format()));
            };
            let view = SeqRecordView::new(record.id(), record.raw_seq(), quality);
            let size = view
                .name()
                .len()
                .saturating_add(view.sequence().len())
                .saturating_add(quality.len());
            if !Buffer::is_empty(&batch) && size > self.buffers.bytes - batch.byte_len() {
                batch = self.rotate(batch)?;
            }
            if size > self.buffers.bytes {
                self.send_large(&view)?;
                continue;
            }
            let inserted: std::result::Result<(), BufferError> = batch.insert(&view, |_, _| Ok(()));
            if let Err(error) = inserted {
                break Err(ReaderFailure::Storage(error));
            }
            if batch.len() == self.buffers.records || batch.byte_len() == self.buffers.bytes {
                batch = self.rotate(batch)?;
            }
        };
        if !Buffer::is_empty(&batch) {
            self.filled.send(Ok(Page::Records(batch))).ok()?;
        }
        Some(end)
    }
}
