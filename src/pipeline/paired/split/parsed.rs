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
use spillover::sorter::{Buffer, BufferError};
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
    Records(Rows<'a>),
    Error(ParseError),
    Unsupported(Format),
    Eof,
}

pub(super) enum Rows<'a> {
    Batch(&'a SeqRecordArena, std::ops::Range<usize>),
    Large(SeqRecordView<'a>),
}

impl<'a> Rows<'a> {
    pub(super) fn len(&self) -> usize {
        match self {
            Self::Batch(_, indices) => indices.len(),
            Self::Large(_) => 1,
        }
    }

    pub(super) fn get(&self, index: usize) -> Result<SeqRecordView<'a>> {
        match self {
            Self::Batch(arena, indices) if index < indices.len() => {
                arena.get_read(indices.start + index)
            }
            Self::Large(view) if index == 0 => Some(*view),
            _ => None,
        }
        .ok_or_else(|| {
            InternalError::PlanInvariant {
                detail: "missing record in aligned reader batch".into(),
            }
            .into()
        })
    }
}

/// Keep an unmatched suffix on its original page until the other mate catches up.
struct Cursor {
    page: Page,
    position: usize,
}

impl Cursor {
    fn new(page: Page) -> Self {
        Self { page, position: 0 }
    }

    fn remaining(&self) -> usize {
        match &self.page {
            Page::Records(arena) => arena.reads().len() - self.position,
            Page::Eof => 0,
            _ => 1 - self.position,
        }
    }

    fn take(&mut self, count: usize) -> Part<'_> {
        let start = self.position;
        if !matches!(self.page, Page::Eof) {
            self.position += count;
        }
        match &self.page {
            Page::Records(arena) => Part::Records(Rows::Batch(arena, start..self.position)),
            Page::Large { record, .. } => Part::Records(Rows::Large(record.as_view())),
            Page::Unsupported(format) => Part::Unsupported(*format),
            Page::Error(error) => Part::Error(error.clone()),
            Page::Eof => Part::Eof,
        }
    }

    fn advance(self, feed: &Feed) -> Result<Self> {
        if self.remaining() == 0 && !matches!(self.page, Page::Eof) {
            return feed.advance(self.page).map(Self::new);
        }
        Ok(self)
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
    let mut l = Cursor::new(left.recv()?);
    let mut r = Cursor::new(right.recv()?);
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
        l = l.advance(left)?;
        r = r.advance(right)?;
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
            arena.clear();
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
            if let Err(error) = batch.push(&view) {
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
