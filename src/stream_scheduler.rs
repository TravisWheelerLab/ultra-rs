//! The analysis with several threads. Port of `StreamScheduler.hpp` /
//! `StreamScheduler.cpp` (ULTRA 1.4.1).
//!
//! A sequence is cut into chunks of whole read windows, each analysed by its
//! own [`SequenceStream`] from a cold start. A stream that reaches the end of
//! its chunk goes on into the next one, alongside that chunk's own stream
//! ([`SequenceStream::begin_walk`]: a cheaper kernel that computes the same
//! pointers), until it can stitch to it at a cell the path of one stream
//! over the whole sequence must go through: one that both streams settle,
//! every path of each going through it with everything its scores come from
//! ([`SequenceStream::settled_cell`]). The stream ends at that cell
//! ([`SequenceStream::stitch_at`]) and the next chunk's stream has the rest.
//!
//! A chunk's stream extracts its repeats as if its start were known
//! ([`SequenceStream::begin_provisional`]) and corrects them once it is
//! ([`SequenceStream::settle`]): the columns up to the stitch are the stream
//! before's, and a repeat open at the stitch is joined with the stream
//! before's part of it ([`Ends`]).
//!
//! If the two are never stitched (the stream catches up with the next
//! chunk's), the stream takes the next chunk over; a chunk nobody has
//! started is taken as it is. A stream does all this before its own start is
//! final, so what it resolved depends on its own chunk: a chunk is final (its
//! windows are given back and its repeats written) only once every start it
//! depends on is, and when a stream is overtaken what it resolved is undone
//! (`revoke`) and done again by the stream that overtook it.
//!
//! One thread reads the windows into chunks, gives finished windows back to
//! the reader and writes the chunks out in order; the others run streams.
//!
//! Where stitches happen depends on how fast the threads go, but the scores
//! are exact integers (see [`Score`](crate::umatrix::Score)), so a stitched
//! path is the one thread's path and the output is the same for any number
//! of threads and from run to run.

use std::collections::VecDeque;
use std::io;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard};
use std::time::Instant;

use crate::cli::{Settings, STREAM_MIN_CHUNK_WINDOWS};
use crate::column_team::ColumnTeam;
use crate::file_reader::FileReader;
use crate::repeat::RepeatRegion;
use crate::sequence_stream::{
    stream_cold_start, stream_keep_columns, Ends, Path, SequenceStream, StreamShared, StreamStats,
};
use crate::sequence_window::SequenceWindow;
use crate::umodel::{UModel, STEADY_TEAM_MIN_CELLS};

const NOT_READING: usize = usize::MAX;

/// `Chunk::state`: `Waiting` for a stream; `Running` its own stream; or
/// `Absorbed` by the stream of an earlier chunk.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ChunkState {
    Waiting,
    Running,
    Absorbed,
}

#[allow(clippy::vec_box)]
struct Chunk {
    index: usize,
    /// Windows it takes at most.
    limit: usize,
    seq_id: u64,
    name: String,
    start: u64,
    /// `None` once given back to the reader.
    windows: Vec<Option<Arc<SequenceWindow>>>,
    /// Streams feeding each window right now.
    in_use: Vec<i32>,
    /// No more windows will be added.
    complete: bool,
    /// Valid once complete.
    last_in_seq: bool,
    /// In the same sequence.
    next: Option<usize>,

    state: ChunkState,
    /// Its own stream was overtaken.
    cancelled: bool,
    /// Its own, while it runs.
    stream: Option<Arc<StreamShared>>,
    /// Its stream is looking (without the lock) at the next chunk's stream.
    looking: bool,

    /// The stream before stitched to this one (or took it over, or there is
    /// none).
    start_resolved: bool,
    /// That stream's own chunk, whose start must be final for this one's to
    /// be.
    depends_on: Option<usize>,
    dependents: Vec<usize>,
    /// The start is resolved and so is every start it depends on.
    start_final: bool,
    /// `start_final` or cancelled (read without the lock by a stream that
    /// helps others while it waits for that, see `ChunkRun::finish`).
    settled: Arc<AtomicBool>,
    /// The stitch: columns up to it are the stream before's; its row there,
    /// and how much higher this stream's scores are (later = earlier + delta
    /// at the stitch cell).
    has_stitch: bool,
    stitch: u64,
    stitch_row: i32,
    delta: f64,
    /// Windows fed by the stream that owns them.
    owner_fed: usize,
    /// Windows given back, always the first ones.
    released_count: usize,

    finished: bool,
    repeats: Vec<Box<RepeatRegion>>,
    /// A repeat still open where this chunk's stream ended (`tail_open`), for
    /// the next chunk to join; valid once `tail_ready`.
    tail_ready: bool,
    tail_open: bool,
    tail: Path,
}

/// The chunks not yet freed (see `StreamScheduler::free_chunks`), in order,
/// indexed by `Chunk::index`: the first has index `first`.
struct Chunks {
    list: VecDeque<Chunk>,
    first: usize,
}

impl Chunks {
    /// The index of the next chunk.
    fn end(&self) -> usize {
        self.first + self.list.len()
    }
}

impl std::ops::Index<usize> for Chunks {
    type Output = Chunk;
    fn index(&self, c: usize) -> &Chunk {
        &self.list[c - self.first]
    }
}

impl std::ops::IndexMut<usize> for Chunks {
    fn index_mut(&mut self, c: usize) -> &mut Chunk {
        &mut self.list[c - self.first]
    }
}

/// Everything under the scheduler's lock.
struct State {
    stats: StreamStats,
    /// In order.
    unwritten: VecDeque<usize>,
    chunks: Chunks,
    /// For the reader.
    released: Vec<Arc<SequenceWindow>>,
    /// Chunk each stream reads.
    reading: Vec<usize>,
    /// Of each running stream.
    teams: Vec<Option<Arc<ColumnTeam>>>,
    /// Threads helping each.
    helping: Vec<i32>,
    reading_done: bool,
    quit: bool,
    /// Being read into.
    open: Option<usize>,
    /// Windows of the open sequence in earlier chunks.
    seq_windows: usize,
    /// A write failed: every thread stops.
    abort: bool,
    error: Option<io::Error>,
}

pub struct StreamScheduler {
    settings: Arc<Settings>,
    workers: usize,
    /// Chunks read ahead (see `read_windows`).
    horizon: usize,
    /// Windows of a chunk (at most, see `chunk_limit`).
    chunk_windows: usize,
    /// Without a plan (the input's length unknown, as on a pipe), chunks
    /// grow along each sequence from the smallest (see `chunk_limit`).
    grow_chunks: bool,
    /// `stream_cold_start`: no stitch before it.
    cold_start: u64,
    /// The columns a stream keeps (shortest step between looks for a
    /// stitch).
    min_check_step: u64,
    /// Whether the models share their columns with a team.
    splits_columns: bool,
    lock: Mutex<State>,
    changed: Condvar,
}

/// Waits on `cv` for `pred`, adding the seconds waited to the counter `which`
/// of the stats.
fn timed_wait<'a>(
    cv: &Condvar,
    g: MutexGuard<'a, State>,
    which: fn(&mut StreamStats) -> &mut f64,
    mut pred: impl FnMut(&State) -> bool,
) -> MutexGuard<'a, State> {
    if pred(&g) {
        return g;
    }
    let t0 = Instant::now();
    let mut g = cv.wait_while(g, |s| !pred(s)).unwrap_or_else(|e| e.into_inner());
    *which(&mut g.stats) += t0.elapsed().as_secs_f64();
    g
}

fn wait_window(s: &mut StreamStats) -> &mut f64 {
    &mut s.wait_window
}
fn wait_next(s: &mut StreamStats) -> &mut f64 {
    &mut s.wait_next
}
fn wait_final(s: &mut StreamStats) -> &mut f64 {
    &mut s.wait_final
}
fn wait_job(s: &mut StreamStats) -> &mut f64 {
    &mut s.wait_job
}

/// Ends the process if a thread of the run unwinds from a panic. The other
/// threads cannot be stopped cleanly: they may be waiting for the panicking
/// one inside a column team, or go on with a stream whose extraction state
/// the panic left half updated. (The C++ crashes.)
struct AbortOnPanic;

impl Drop for AbortOnPanic {
    fn drop(&mut self) {
        if std::thread::panicking() {
            eprintln!("Internal error: a thread panicked; stopping");
            std::process::abort();
        }
    }
}

impl StreamScheduler {
    /// Plans the run (see `plan`) for `workers` threads.
    pub fn new(settings: Arc<Settings>, reader: &FileReader, model: &UModel, workers: usize) -> Self {
        let p = settings.max_period as i64;
        let ins = settings.max_insert as i64;
        let del = settings.max_delete as i64;
        // Chunk length (as Settings::plan_threads chose from the length of
        // the input, or else about STREAM_CHUNK_CELLS of work) and read
        // horizon: windows are read for at most `horizon` chunks past the
        // first one a stream is still reading, which the reader's pool holds
        // with a free chunk's worth to spare (Settings::stream_pool_windows).
        let chunk_windows = settings.stream_chunk_windows() as usize;
        let horizon = Settings::stream_horizon_chunks(workers);
        let stats = StreamStats { chunk_symbols: chunk_windows as u64 * reader.max_seq_length, ..StreamStats::default() };
        let m = &model.matrix;
        StreamScheduler {
            workers,
            horizon,
            chunk_windows,
            grow_chunks: settings.stream_chunk == 0 && workers > 1,
            cold_start: stream_cold_start(p, ins, del),
            min_check_step: stream_keep_columns(p, ins, del),
            splits_columns: m.cells_per_column >= STEADY_TEAM_MIN_CELLS && m.max_period >= 3,
            lock: Mutex::new(State {
                stats,
                unwritten: VecDeque::new(),
                chunks: Chunks { list: VecDeque::new(), first: 0 },
                released: Vec::new(),
                reading: vec![NOT_READING; workers],
                teams: vec![None; workers],
                helping: vec![0; workers],
                reading_done: false,
                quit: false,
                open: None,
                seq_windows: 0,
                abort: false,
                error: None,
            }),
            changed: Condvar::new(),
            settings,
        }
    }

    fn lock(&self) -> MutexGuard<'_, State> {
        self.lock.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Analyses the input with one stream per model in `models` (one thread
    /// each, plus this one), handing the repeats to `deliver` in order.
    /// Returns the stats, or the first error `deliver` returned (the run
    /// stops there).
    pub fn run(
        &self,
        reader: &mut FileReader,
        models: &mut [UModel],
        deliver: &mut dyn FnMut(Vec<Box<RepeatRegion>>) -> io::Result<()>,
    ) -> io::Result<StreamStats> {
        let max_len = reader.max_seq_length as usize;
        std::thread::scope(|scope| {
            for (me, model) in models.iter_mut().enumerate().take(self.workers) {
                scope.spawn(move || {
                    let _abort = AbortOnPanic;
                    self.worker(me, model);
                });
            }

            // This thread reads windows into chunks, gives released windows
            // back to the reader and writes the chunks out in order.
            let _abort = AbortOnPanic;
            let mut g = self.lock();
            loop {
                let released = std::mem::take(&mut g.released);
                let mut progress = !released.is_empty();
                for w in released {
                    let w = Arc::try_unwrap(w).unwrap_or_else(|_| SequenceWindow::deferred(max_len));
                    reader.add_waiting_window(Box::new(w));
                }
                let (g1, read) = self.read_windows(g, reader);
                progress |= read;
                let (g2, wrote) = self.write_chunks(g1, deliver);
                g = g2;
                progress |= wrote;
                Self::free_chunks(&mut g);
                if g.abort || (g.reading_done && g.unwritten.is_empty()) {
                    break;
                }
                // Everything this waits for (windows released, chunks
                // finished or final) notifies under the lock, which this
                // thread holds from its checks to here.
                if !progress {
                    g = self.changed.wait(g).unwrap_or_else(|e| e.into_inner());
                }
            }
            g.quit = true;
            self.changed.notify_all();
        });
        let mut st = self.lock();
        if let Some(e) = st.error.take() {
            return Err(e);
        }
        Ok(st.stats.clone())
    }

    /// Reads windows into chunks; true when it did anything. It lets the lock
    /// go while it reads the file.
    fn read_windows<'a>(
        &'a self,
        mut g: MutexGuard<'a, State>,
        reader: &mut FileReader,
    ) -> (MutexGuard<'a, State>, bool) {
        if g.reading_done {
            return (g, false);
        }
        let st = &mut *g;
        // Measured from the chunks streams are reading, not from the first
        // chunk not yet written: a stream that takes chunks over leaves its
        // own chunk unwritten behind it.
        let mut first = st.reading.iter().copied().filter(|&r| r != NOT_READING).min().unwrap_or(NOT_READING);
        if first == NOT_READING {
            first = st.unwritten.front().copied().unwrap_or(st.chunks.end());
        }
        let open_index = st.open.unwrap_or(0);
        let mut filled = false;
        if reader.ready_windows_size() == 0
            && !reader.done_reading_file()
            && reader.waiting_windows_size() > 0
            && open_index <= first + self.horizon
        {
            // Only this thread uses the reader, and the windows it fills are
            // none of a chunk's: the streams need not wait for the file
            // meanwhile.
            drop(g);
            reader.fill_windows_up_to(self.workers);
            g = self.lock();
            filled = true;
        }
        let st = &mut *g;

        // With the lock let go, what was notified meanwhile is looked at
        // again (see run).
        let mut progress = filled;
        while let Some(w) = reader.get_ready_window() {
            progress = true;
            let new_seq = match st.open {
                None => true,
                Some(o) => st.chunks[o].seq_id != w.seq_id,
            };
            if new_seq || st.chunks[st.open.unwrap()].windows.len() >= st.chunks[st.open.unwrap()].limit {
                if let Some(o) = st.open {
                    st.chunks[o].complete = true;
                    st.chunks[o].last_in_seq = new_seq;
                    st.seq_windows += st.chunks[o].windows.len();
                }
                let c = self.new_chunk(st, &w, new_seq);
                if let Some(o) = st.open {
                    if !new_seq {
                        st.chunks[o].next = Some(c);
                    }
                }
                st.open = Some(c);
            }
            let o = st.open.unwrap();
            st.chunks[o].windows.push(Some(Arc::from(w)));
            st.chunks[o].in_use.push(0);
        }
        if reader.done_reading_file() && reader.ready_windows_size() == 0 {
            st.reading_done = true;
            if let Some(o) = st.open {
                st.chunks[o].complete = true;
                st.chunks[o].last_in_seq = true;
            }
            progress = true;
        }
        if progress {
            self.changed.notify_all();
        }
        (g, progress)
    }

    /// The windows of the next chunk. Planned, every chunk has
    /// `chunk_windows`. Otherwise a chunk has about 1 / workers of the
    /// windows of its sequence read before it (from
    /// `STREAM_MIN_CHUNK_WINDOWS` up to `chunk_windows`): the first chunks
    /// give every thread work at once, and on a sequence shorter than
    /// workers chunks of `chunk_windows` the last ones are still about a
    /// thread's share of it, instead of leaving most threads idle. Each
    /// boundary costs a little (see the module notes), and there are about
    /// workers times the log of the sequence's length in chunks more of
    /// them.
    fn chunk_limit(&self, st: &State) -> usize {
        if !self.grow_chunks {
            return self.chunk_windows;
        }
        let share = st.seq_windows.div_ceil(self.workers);
        self.chunk_windows.min((STREAM_MIN_CHUNK_WINDOWS as usize).max(share))
    }

    fn new_chunk(&self, st: &mut State, first: &SequenceWindow, new_sequence: bool) -> usize {
        let index = st.chunks.end();
        if new_sequence {
            st.seq_windows = 0;
        }
        let limit = self.chunk_limit(st);
        st.chunks.list.push_back(Chunk {
            index,
            limit,
            seq_id: first.seq_id,
            name: first.sequence_name.clone(),
            start: first.start,
            windows: Vec::new(),
            in_use: Vec::new(),
            complete: false,
            last_in_seq: false,
            next: None,
            state: ChunkState::Waiting,
            cancelled: false,
            stream: None,
            looking: false,
            // No stream comes before the first chunk of a sequence.
            start_resolved: new_sequence,
            depends_on: None,
            dependents: Vec::new(),
            start_final: new_sequence,
            settled: Arc::new(AtomicBool::new(new_sequence)),
            has_stitch: false,
            stitch: 0,
            stitch_row: 0,
            delta: 0.0,
            owner_fed: 0,
            released_count: 0,
            finished: false,
            repeats: Vec::new(),
            tail_ready: false,
            tail_open: false,
            tail: Path::default(),
        });
        st.unwritten.push_back(index);
        Self::dismiss_helpers(st);
        index
    }

    /// Writes out the finished chunks in order; true when it wrote any. An
    /// absorbed chunk was analysed by the stream of an earlier chunk, which
    /// is written out by then (with its repeats).
    fn write_chunks<'a>(
        &'a self,
        mut g: MutexGuard<'a, State>,
        deliver: &mut dyn FnMut(Vec<Box<RepeatRegion>>) -> io::Result<()>,
    ) -> (MutexGuard<'a, State>, bool) {
        let mut progress = false;
        while let Some(&c) = g.unwritten.front() {
            let ch = &g.chunks[c];
            if !ch.start_final || (ch.state != ChunkState::Absorbed && !ch.finished) {
                break;
            }
            g.unwritten.pop_front();
            let keep = std::mem::take(&mut g.chunks[c].repeats);
            // Free what nobody reads again, so that an input of many short
            // sequences does not keep it all: a later chunk reads only a
            // written chunk's flags and tail. Its windows too once its own
            // stream finished (an absorbed chunk's may still be fed by the
            // stream that absorbed it).
            {
                let ch = &mut g.chunks[c];
                if ch.state != ChunkState::Absorbed {
                    ch.windows = Vec::new();
                    ch.in_use = Vec::new();
                }
                ch.name = String::new();
                ch.dependents = Vec::new();
            }
            if !keep.is_empty() {
                drop(g);
                let r = deliver(keep);
                g = self.lock();
                if let Err(e) = r {
                    g.error = Some(e);
                    g.abort = true;
                    g.quit = true;
                    self.changed.notify_all();
                    return (g, true);
                }
            }
            progress = true;
        }
        (g, progress)
    }

    /// Frees the written chunks, in order, that nothing refers to any more:
    /// no stream runs on it or reads it or a chunk before it (whose next it
    /// is), and no chunk still to be written depends on it
    /// (`ChunkRun::finish` reads its tail). Kept until the end, they would
    /// take memory in proportion to the number of sequences.
    fn free_chunks(st: &mut State) {
        while let Some(c) = st.chunks.list.front() {
            if st.unwritten.front().is_some_and(|&u| u <= c.index) || c.stream.is_some() {
                return;
            }
            if st.reading.iter().any(|&r| r != NOT_READING && r <= c.index) {
                return;
            }
            if st.unwritten.iter().any(|&d| st.chunks[d].depends_on == Some(c.index)) {
                return;
            }
            st.chunks.list.pop_front();
            st.chunks.first += 1;
        }
    }

    /// Gives back the windows of `c` nobody will read again.
    fn try_release(&self, st: &mut State, c: usize) {
        let ch = &mut st.chunks[c];
        if !ch.start_final {
            return;
        }
        let mut any = false;
        while ch.released_count < ch.owner_fed && ch.in_use[ch.released_count] == 0 {
            if let Some(w) = ch.windows[ch.released_count].take() {
                st.released.push(w);
            }
            ch.released_count += 1;
            any = true;
        }
        if any {
            self.changed.notify_all();
        }
    }

    /// `c`'s start is final: give its windows back, and make final the
    /// starts that depend on it.
    fn make_final(&self, st: &mut State, c: usize) {
        let mut todo = vec![c];
        while let Some(c) = todo.pop() {
            if st.chunks[c].start_final {
                continue;
            }
            st.chunks[c].start_final = true;
            st.chunks[c].settled.store(true, Ordering::Release);
            self.try_release(st, c);
            for &d in st.chunks[c].dependents.iter().rev() {
                let dc = &st.chunks[d];
                if dc.start_resolved && dc.depends_on == Some(c) {
                    todo.push(d);
                }
            }
        }
        self.changed.notify_all();
    }

    /// The stream of chunk `by` resolved `c`'s start.
    fn resolve(&self, st: &mut State, c: usize, by: usize) {
        st.chunks[c].start_resolved = true;
        st.chunks[c].depends_on = Some(by);
        st.chunks[by].dependents.push(c);
        if st.chunks[by].start_final {
            self.make_final(st, c);
        }
        self.changed.notify_all();
    }

    /// The stream of `b` was overtaken: what it resolved is undone, and the
    /// stream that overtook it does it again.
    fn revoke(st: &mut State, b: usize) {
        let dependents = std::mem::take(&mut st.chunks[b].dependents);
        for d in dependents {
            let dc = &mut st.chunks[d];
            if dc.depends_on != Some(b) {
                continue;
            }
            dc.start_resolved = false;
            dc.has_stitch = false;
            dc.depends_on = None;
            if dc.state == ChunkState::Absorbed {
                dc.owner_fed = 0;
            }
        }
    }

    /// A worker runs streams on `Waiting` chunks; with none, it helps a
    /// running stream (see `team_to_help`) compute its columns, until a chunk
    /// is waiting again (`new_chunk` dismisses helpers).
    fn worker(&self, me: usize, model: &mut UModel) {
        let team = Arc::new(ColumnTeam::new());
        model.team = Some(team.clone());
        model.plan_team();
        {
            let mut stream = SequenceStream::new(model, self.settings.clone());
            stream.keep_settled();
            let mut g = self.lock();
            loop {
                let mut job = None;
                let mut help = self.workers;
                g = timed_wait(&self.changed, g, wait_job, |st| {
                    if st.quit {
                        return true;
                    }
                    for &c in &st.unwritten {
                        let ch = &st.chunks[c];
                        if ch.state == ChunkState::Waiting && !ch.windows.is_empty() {
                            job = Some(c);
                            return true;
                        }
                    }
                    help = self.team_to_help(st);
                    help != self.workers
                });
                if let Some(c) = job {
                    g.chunks[c].state = ChunkState::Running;
                    g.teams[me] = Some(team.clone());
                    team.open();
                    // (idle threads may help it now: see team_to_help)
                    self.changed.notify_all();
                    g = ChunkRun::new(self, c, &mut stream, me, g).run();
                    team.close(); // its helpers have left
                    g.teams[me] = None;
                    continue;
                }
                if help == self.workers {
                    break; // quit
                }
                g = self.help_team(help, g, None);
            }
            // A thread that chose this team (help_team) may not have reached
            // it yet.
            g = self.changed.wait_while(g, |st| st.helping[me] != 0).unwrap_or_else(|e| e.into_inner());
            let s = stream.stats();
            g.stats += &s;
            drop(g);
        }
        model.team = None;
    }

    /// The running stream to help, if any is worth helping (its model splits
    /// columns): the one with the fewest helpers, then the earliest in the
    /// input. Every running stream holds up the chunks after it (their starts
    /// become final only once it stitches), so the help is shared.
    fn team_to_help(&self, st: &State) -> usize {
        let mut best = self.workers;
        if !self.splits_columns {
            return best;
        }
        for w in 0..self.workers {
            let open = st.teams[w].as_ref().is_some_and(|t| t.is_open());
            if !open || st.reading[w] == NOT_READING {
                continue;
            }
            if best == self.workers
                || st.helping[w] < st.helping[best]
                || (st.helping[w] == st.helping[best] && st.reading[w] < st.reading[best])
            {
                best = w;
            }
        }
        best
    }

    /// Helps worker `w`'s stream until `stop` is set (or the team is closed
    /// or dismissed); called and returns under the lock.
    fn help_team<'a>(
        &'a self,
        w: usize,
        mut g: MutexGuard<'a, State>,
        stop: Option<Arc<AtomicBool>>,
    ) -> MutexGuard<'a, State> {
        let Some(team) = g.teams[w].clone() else {
            return g;
        };
        // Read under the lock: a chunk that appears before this helper joins
        // dismisses it (see new_chunk).
        let dismissal = team.dismissals();
        g.helping[w] += 1;
        drop(g);
        let t0 = Instant::now();
        team.help_since(stop.as_deref(), dismissal);
        let t = t0.elapsed().as_secs_f64();
        let mut g = self.lock();
        g.helping[w] -= 1;
        g.stats.helping += t;
        if g.helping[w] == 0 {
            self.changed.notify_all(); // see worker
        }
        g
    }

    /// A chunk is waiting: helpers go back to running streams.
    fn dismiss_helpers(st: &State) {
        for t in st.teams.iter().flatten() {
            t.dismiss();
        }
    }
}

/// One stream analysing a chunk and what it goes on into. Every method runs
/// under the scheduler's lock (held in `g`), which it releases only to feed
/// the stream and to work with it.
struct ChunkRun<'s, 'r, 'm> {
    sched: &'s StreamScheduler,
    own: usize,
    stream: &'r mut SequenceStream<'m>,
    me: usize,
    g: Option<MutexGuard<'s, State>>,

    /// The chunk whose windows are being fed.
    cur: usize,
    /// This stream owns cur's windows.
    owning: bool,
    /// Window of cur being fed.
    window: usize,
    /// Symbols of it already fed.
    window_offset: usize,
    symbols_fed: u64,
    /// The repeats were released (own start final).
    released: bool,
}

impl<'s, 'r, 'm> ChunkRun<'s, 'r, 'm> {
    fn new(
        sched: &'s StreamScheduler,
        own: usize,
        stream: &'r mut SequenceStream<'m>,
        me: usize,
        g: MutexGuard<'s, State>,
    ) -> Self {
        ChunkRun {
            sched,
            own,
            stream,
            me,
            g: Some(g),
            cur: own,
            owning: true,
            window: 0,
            window_offset: 0,
            symbols_fed: 0,
            released: false,
        }
    }

    fn st(&mut self) -> &mut State {
        self.g.as_mut().expect("scheduler lock held")
    }

    fn unlock(&mut self) {
        self.g = None;
    }

    fn relock(&mut self) {
        self.g = Some(self.sched.lock());
    }

    fn wait(&mut self, which: fn(&mut StreamStats) -> &mut f64, pred: impl FnMut(&State) -> bool) {
        let g = self.g.take().expect("scheduler lock held");
        self.g = Some(timed_wait(&self.sched.changed, g, which, pred));
    }

    /// Own's stream was overtaken, or the run stops.
    fn stopped(&mut self) -> bool {
        let own = self.own;
        let st = self.st();
        st.chunks[own].cancelled || st.abort
    }

    /// Feeds window `window` of `cur` up to (not including) its symbol
    /// `upto`.
    fn feed_to(&mut self, upto: usize) {
        let (c, k, own) = (self.cur, self.window, self.own);
        if self.window_offset >= upto || self.stopped() {
            return;
        }
        let n = (upto - self.window_offset) as u64;
        let owning = self.owning;
        let st = self.st();
        let w = st.chunks[c].windows[k].clone().expect("window given back while in use");
        st.chunks[c].in_use[k] += 1;
        if c != own {
            if owning {
                st.stats.symbols_foreign += n;
            } else {
                st.stats.symbols_extended += n;
            }
        }
        self.symbols_fed += n;
        self.unlock();
        self.stream.feed(&w.seq[self.window_offset..upto]);
        drop(w);
        self.relock();
        let sched = self.sched;
        let st = self.st();
        st.chunks[c].in_use[k] -= 1;
        sched.try_release(st, c);
        self.window_offset = upto;
        // Its start became final meanwhile: its repeats can be extracted.
        let released = self.released;
        let st = self.st();
        if !released && st.chunks[own].start_final && !st.chunks[own].cancelled {
            self.release();
        }
    }

    /// Window `window` of `cur` is fed completely.
    fn window_done(&mut self) {
        let (cur, own, window) = (self.cur, self.own, self.window);
        if self.owning && !self.st().chunks[own].cancelled {
            let sched = self.sched;
            let st = self.st();
            st.chunks[cur].owner_fed = window + 1;
            sched.try_release(st, cur);
        }
        self.window += 1;
        self.window_offset = 0;
    }

    /// Waits for window `window` of `c`; false when `c` has no more (or the
    /// stream was overtaken).
    fn wait_window(&mut self, c: usize) -> bool {
        let (own, window) = (self.own, self.window);
        self.wait(wait_window, |st| {
            st.chunks[own].cancelled || st.abort || window < st.chunks[c].windows.len() || st.chunks[c].complete
        });
        !self.stopped() && window < self.st().chunks[c].windows.len()
    }

    fn move_to(&mut self, c: usize) {
        self.cur = c;
        self.window = 0;
        self.window_offset = 0;
        let me = self.me;
        let st = self.st();
        st.reading[me] = st.chunks[c].index;
        self.sched.changed.notify_all();
    }

    /// Own's start is final: its repeats after the stitch are its own.
    fn release(&mut self) {
        self.released = true;
        let own = self.own;
        let ch = &self.st().chunks[own];
        let (trim, stitch, open_at_stitch) = (ch.has_stitch, ch.stitch, ch.stitch_row != 0);
        self.unlock();
        self.stream.settle(trim, stitch, open_at_stitch);
        self.relock();
    }

    /// The length and start of window `window` of `c`.
    fn window_extent(&mut self, c: usize) -> (usize, u64) {
        let k = self.window;
        let w = self.st().chunks[c].windows[k].as_ref().expect("window given back while in use");
        (w.length, w.start)
    }

    /// Goes on into `next` checking whether the two can be stitched; true
    /// when they were (next is resolved, the stream is done).
    fn stitch_to(&mut self, next: usize) -> bool {
        self.owning = false;
        // The walk's columns by the sparse kernel (see
        // SequenceStream::begin_walk), which works alone: the stream's team
        // is closed meanwhile, so that idle threads wait rather than spin on
        // cores the walks could use.
        let me = self.me;
        let team = self.st().teams[me].clone();
        if let Some(t) = &team {
            self.unlock();
            t.close();
            self.relock();
        }
        self.stream.begin_walk();
        let stitched = self.stitch_walk(next);
        self.stream.end_walk();
        if let Some(t) = &team {
            t.open();
            self.sched.changed.notify_all();
        }
        stitched
    }

    fn stitch_walk(&mut self, next: usize) -> bool {
        let own = self.own;
        // It stitches at the latest cell, past next's warm-up, that both
        // streams settle: this stream's best path into it, next's out of it
        // (see SequenceStream::settled_cell). Until there is one it goes on,
        // looking again after a step. A look costs about as much as computing
        // look_columns columns (both measured); with a step s, a walk of W
        // columns takes W / s looks and overshoots by s / 2 on average, so
        // s = sqrt(2 W look_columns) is best, W taken as the walk so far (and
        // at least the columns a stream keeps before a commit).
        let next_start = self.st().chunks[next].start;
        let min_coord = next_start + self.sched.cold_start;
        let mut target = min_coord + 1;
        let (mut feed_seconds, mut feed_symbols) = (0f64, 0f64);
        let mut their_rows = Vec::new();
        let mut their_scores = Vec::new();
        while self.wait_window(next) {
            let (length, wstart) = self.window_extent(next);
            let mut upto = length;
            if target >= wstart && target < wstart + length as u64 {
                upto = (self.window_offset + 1).max((target - wstart) as usize);
            }
            let before = self.window_offset;
            let t0 = Instant::now();
            self.feed_to(upto);
            feed_seconds += t0.elapsed().as_secs_f64();
            feed_symbols += (self.window_offset - before) as f64;
            if self.window_offset == length {
                self.window_done();
            }
            if self.stopped() {
                return false;
            }
            let at = self.stream.next_coordinate(); // after the last fed
            if at < target {
                continue;
            }
            let st = self.st();
            let theirs = st.chunks[next].stream.clone();
            // A stream that is not ahead has nothing to stitch to: take it
            // over.
            let theirs = match theirs {
                Some(t) if !st.chunks[next].cancelled && t.computed_end() >= at => t,
                _ => return false,
            };
            st.stats.checks += 1;
            st.chunks[own].looking = true;
            self.unlock();
            let look_start = Instant::now();
            // The latest cell this stream settles from its last columns (so
            // the path of one run over the whole sequence goes through it
            // too) that a commit of next settled as well.
            let first = self.stream.settle_from(min_coord);
            let mut ok = None;
            if at > first && theirs.committed_settled(first, at - first, &mut their_rows, &mut their_scores) {
                if let Some((c, row, our_score)) = self.stream.settled_cell(first, &their_rows) {
                    let delta = their_scores[(c - first) as usize] - our_score;
                    ok = self.stream.stitch_at(c, row).map(|(s, r)| (s, r, delta));
                }
            }
            let look_seconds = look_start.elapsed().as_secs_f64();
            self.relock();
            self.st().chunks[own].looking = false;
            self.sched.changed.notify_all();
            if self.stopped() {
                return false;
            }
            if let Some((stitch, stitch_row, delta)) = ok {
                let sched = self.sched;
                let st = self.st();
                st.stats.coupled += 1;
                let nc = &mut st.chunks[next];
                nc.has_stitch = true;
                nc.stitch = stitch;
                nc.stitch_row = stitch_row;
                nc.delta = delta;
                sched.resolve(st, next, own);
                return true;
            }
            let look_columns = if feed_symbols > 0.0 && feed_seconds > 0.0 {
                look_seconds / (feed_seconds / feed_symbols)
            } else {
                0.0
            };
            let walked = (at - next_start) as f64;
            let step = self.sched.min_check_step.max((2.0 * walked * look_columns).sqrt() as u64);
            target = at + step;
        }
        false
    }

    /// Goes on as `next`'s owner from where this stream is in it.
    fn take_over(&mut self, next: usize) {
        let own = self.own;
        {
            let st = self.st();
            st.stats.taken_over += 1;
            st.chunks[next].cancelled = true;
            st.chunks[next].settled.store(true, Ordering::Release);
            // At once, under the same lock: the wait below releases it, and
            // a stream that absorbs next meanwhile (it is cancelled) must not
            // make final what next's stream resolved (it would give back
            // windows still to be read).
            StreamScheduler::revoke(st, next);
            st.chunks[next].state = ChunkState::Absorbed;
            st.chunks[next].owner_fed = 0;
        }
        // Its stream may be looking at the stream after it, which this one
        // may stitch to and make final (that stream is then reused, or
        // destroyed).
        self.wait(wait_next, |st| !st.chunks[next].looking || st.abort);
        if self.stopped() {
            // Overtaken meanwhile: own's start is not this stream's, so
            // neither is next's. The stream that overtook it absorbs next
            // when it gets there; resolving next here would leave it
            // depending on a revoked chunk.
            return;
        }
        let window = self.window;
        let sched = self.sched;
        let st = self.st();
        st.chunks[next].owner_fed = window;
        sched.resolve(st, next, own);
        self.owning = true;
    }

    /// Runs the stream; returns the lock.
    fn run(mut self) -> MutexGuard<'s, State> {
        let (own, me) = (self.own, self.me);
        let shared = self.stream.shared().clone();
        let (name, seq_id, start, is_final) = {
            let st = self.st();
            st.reading[me] = own;
            let ch = &mut st.chunks[own];
            ch.stream = Some(shared);
            (ch.name.clone(), ch.seq_id, ch.start, ch.start_final)
        };
        self.unlock();
        self.stream.begin(&name, seq_id, start);
        if !is_final {
            // Until its start is final: the stream before may stitch to it
            self.stream.begin_provisional();
        }
        self.relock();
        self.released = is_final;

        while !self.stopped() {
            let cur = self.cur;
            if self.wait_window(cur) {
                let (length, _) = self.window_extent(cur);
                self.feed_to(length);
                if !self.stopped() {
                    self.window_done();
                }
                continue;
            }
            if self.stopped() {
                break;
            }
            // cur is complete and fed
            if self.st().chunks[cur].last_in_seq {
                self.unlock();
                self.stream.end();
                self.relock();
                break;
            }
            // What this stream does from here on holds only if own's start
            // turns out final (see resolve and revoke).
            self.wait(wait_next, |st| st.chunks[own].cancelled || st.abort || st.chunks[cur].next.is_some());
            if self.stopped() {
                break;
            }
            let next = self.st().chunks[cur].next.expect("next chunk");
            self.move_to(next);
            // A chunk nobody runs (or whose stream was overtaken) is taken as
            // is.
            let (cancelled, looking) = {
                let ch = &self.st().chunks[next];
                (ch.cancelled, ch.looking)
            };
            if cancelled && looking {
                // Overtaken, and its stream still looking at the one after it
                // (see take_over)
                self.wait(wait_next, |st| st.chunks[own].cancelled || st.abort || !st.chunks[next].looking);
                if self.stopped() {
                    break;
                }
            }
            let ch = &self.st().chunks[next];
            if ch.state != ChunkState::Running || ch.cancelled {
                let sched = self.sched;
                let st = self.st();
                st.chunks[next].state = ChunkState::Absorbed;
                st.chunks[next].owner_fed = 0;
                sched.resolve(st, next, own);
                st.stats.absorbed += 1;
                continue;
            }
            if self.stitch_to(next) {
                break; // the rest is next's
            }
            if self.stopped() {
                break;
            }
            self.take_over(next);
        }
        self.finish();
        self.g.take().expect("scheduler lock held")
    }

    /// The stream is done: once its start is final, its repeats are
    /// extracted and a repeat open at its stitch is joined with the stream
    /// before's part.
    fn finish(&mut self) {
        let (own, me) = (self.own, self.me);
        let workers = self.sched.workers;
        self.st().reading[me] = NOT_READING;
        // Until its start is final (the streams before are still stitching),
        // it helps the streams that run compute their columns.
        loop {
            let st = self.st();
            if st.chunks[own].cancelled || st.chunks[own].start_final || st.abort {
                break;
            }
            let mut help = workers;
            let sched = self.sched;
            self.wait(wait_final, |st| {
                if st.chunks[own].cancelled || st.chunks[own].start_final || st.abort {
                    return true;
                }
                help = sched.team_to_help(st);
                help != workers
            });
            if help != workers {
                let stop = self.st().chunks[own].settled.clone();
                let g = self.g.take().expect("scheduler lock held");
                self.g = Some(sched.help_team(help, g, Some(stop)));
            }
        }
        let aborted = self.st().abort;
        if !self.stopped() && !self.released {
            self.release();
        }
        let cancelled = self.stopped();
        let mut out = Vec::new();
        self.unlock();
        self.stream.take_repeats(&mut out);
        let ends = if !cancelled { self.stream.take_ends() } else { Ends::default() };
        self.relock();

        if cancelled {
            let fed = self.symbols_fed;
            let st = self.st();
            if !aborted {
                st.stats.symbols_wasted += fed;
            }
            drop(out);
            let ch = &mut st.chunks[own];
            ch.stream = None;
            ch.tail_ready = true;
            ch.finished = true;
            self.sched.changed.notify_all();
            return;
        }

        // The part of a repeat open at the stitch that is the stream before's
        let mut carry = Path::default();
        let mut carried = false;
        if self.st().chunks[own].has_stitch {
            let pred = self.st().chunks[own].depends_on.expect("a stitched chunk depends on the one before");
            self.wait(wait_final, |st| st.chunks[pred].tail_ready || st.abort);
            let st = self.st();
            if st.chunks[pred].tail_open {
                carry = std::mem::take(&mut st.chunks[pred].tail);
                carried = true;
                st.chunks[pred].tail_open = false;
            }
        }
        let st = self.st();
        if ends.had_head && !carried {
            st.stats.heads_without_tail += 1;
        }
        let delta = st.chunks[own].delta;
        self.unlock();
        let mut joined = Vec::new();
        let tail;
        let mut tail_open = ends.tail_open;
        let Ends { had_head, head_closed, head, tail: ends_tail, .. } = ends;
        if carried || had_head {
            if carried {
                // In this stream's scores
                carry.score_before += delta;
                for v in carry.score.iter_mut() {
                    *v += delta;
                }
                carry.seq.extend_from_slice(&head.seq);
                carry.trace.extend_from_slice(&head.trace);
                carry.score.extend_from_slice(&head.score);
            } else {
                carry = head;
            }
            if had_head && !head_closed {
                // It goes on past this stream too
                tail = std::mem::take(&mut carry);
                tail_open = true;
            } else {
                tail = ends_tail;
            }
        } else {
            tail = ends_tail;
        }
        // The next chunk can go on with the open repeat before this one
        // builds the repeat it closed.
        self.relock();
        let st = self.st();
        st.chunks[own].tail = tail;
        st.chunks[own].tail_open = tail_open;
        st.chunks[own].tail_ready = true;
        self.sched.changed.notify_all();
        self.unlock();
        if !carry.seq.is_empty() {
            self.stream.build_repeats(&carry, &mut joined);
        }
        self.relock();
        joined.append(&mut out);
        let st = self.st();
        let ch = &mut st.chunks[own];
        ch.repeats = joined;
        ch.stream = None;
        ch.finished = true;
        self.sched.changed.notify_all();
    }
}
