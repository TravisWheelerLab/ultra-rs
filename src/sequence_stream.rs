//! Analyses a whole sequence with one continuous run of the model, however
//! long the sequence, in the memory of one buffer of columns. Port of
//! `SequenceStream.hpp` / `SequenceStream.cpp` (ULTRA 1.4.2).
//!
//! When the buffer is full, every traceback path that can still end later is
//! followed backwards at once ([`UMatrix::survivors`]). `commit` then does
//! one of three things:
//!
//! 1. All paths go through one cell (the background row or a match row) of a
//!    column: everything before it is final, as in a single window as long
//!    as the sequence. Its repeats are found and processed exactly as in a
//!    window (a repeat going on past the cell stays open, see below), and the
//!    matrix is shifted so that only the columns the model still looks back
//!    at stay.
//! 2. All paths go through a few cells of a column (a long repeat keeps the
//!    paths at its multiples of the period apart; a homopolymer keeps one in
//!    nearly every row): each of those paths is kept for the columns before
//!    (a segment), and a later commit, whose path comes in through one of the
//!    cells, says which. This is as exact as 1. A column with at most
//!    [`SequenceStream::MAX_CANDIDATES`] cells is looked for first, then one
//!    with any number. A kept path takes a few bytes per change of row (see
//!    `KeptPath`), so a path that stays in one row costs nearly nothing
//!    however long it is. While walking into the next chunk (`begin_walk`), 1
//!    keeps its one path as a segment too, so that a stitch may still be in
//!    its columns.
//!    Failing that, the cut may be inside indels: two alignments of an array
//!    side by side, one keeping itself alive with an indel every unit, have
//!    a path inside an indel at nearly every column. Each such path is then
//!    kept up to the match cell its indel starts from, before the cut
//!    ([`UMatrix::survivors`] with `mid_jump`), and the later path that comes
//!    in through it begins inside the indel, before the segment's last
//!    column. As exact as 1.
//! 3. Otherwise, or when the segments would take more than the segment
//!    budget, the best path so far is committed. This is the only step of
//!    one stream that may differ from one window; it happens only inside
//!    repeats much longer than the buffer.
//!
//! A repeat open at a commit keeps only its path (symbol, traceback row and
//! score of each column, 13 bytes per base) until it ends, and is then built
//! in one piece from that.
//!
//! # Threads
//!
//! The repeats of the committed paths are extracted apart from the columns
//! (see [`StreamShared`]): by a helper of the model's team, or by the
//! stream's own thread. Another stream's thread may read what this stream
//! committed ([`StreamShared::committed_settled`]) while it runs.

use std::collections::VecDeque;
use std::io::Write;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, TryLockError};

use crate::cli::Settings;
use crate::column_team::Task;
use crate::repeat::{get_next_repeat, RepeatRegion};
use crate::repeat_splitter::SplitWindow;
use crate::sequence_window::SequenceWindow;
use crate::sparse_walk::SparseWalk;
use crate::symbol::Symbol;
use crate::ultra::process_repeat;
use crate::umatrix::{score_bits, Cell, CellAt, Score, UMatrix, CT_BACKGROUND, CT_MATCH, SCORE_SCALE};
use crate::umodel::UModel;

/// Columns kept before a commit point beyond what the model looks back at.
const KEEP_MARGIN: i64 = 16;
/// The buffer must hold this many times the columns kept at a shift.
const MIN_BUFFER_KEEPS: u64 = 8;

/// The most memory the paths kept inside long repeats (case 2 above) may
/// take, for a matrix of `matrix_bytes`: at least this many bytes, and
/// [`STREAM_SEGMENT_BUDGET_MATRICES`] matrices. Past it a commit is forced:
/// in a long array the paths at every multiple of the period stay apart to
/// its end, and each takes a few bytes per change of row (at least a symbol
/// per column for the segment).
pub const STREAM_SEGMENT_BUDGET_MIN: f64 = 256.0 * 1024.0 * 1024.0;
pub const STREAM_SEGMENT_BUDGET_MATRICES: f64 = 4.0;

/// Locks a mutex, going on with the data if a thread panicked holding it.
fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

/// How far back the model reaches, for periods up to `max_period` with at
/// most `ins` insertions and `del` deletions (the bounds `UMatrix` derives as
/// `SteadyState`): a column needs `previous_column_index > min_previous` to
/// be steady, looks back `lookback` columns and `sequence_back` symbols.
#[derive(Debug, Clone, Copy)]
pub struct ModelBounds {
    pub min_previous: i64,
    pub lookback: i64,
    pub sequence_back: i64,
}

pub fn stream_model_bounds(p: i64, ins: i64, del: i64) -> ModelBounds {
    // Order o has min(ins, o - 1) insertion and min(del, o - 1) deletion
    // cells; the largest order is p.
    let ins = ins.max(0).min((p - 1).max(0));
    let del = del.max(0).min((p - 1).max(0));
    // A match cell of order o: previous column > o - 1, look-back o - 1, o
    // symbols back; insertion (o, k): > 2o + k + 1, o + k + 1, 2o + k;
    // deletion (o, k): > 3o, o + 1, 2o.
    let mut b = ModelBounds { min_previous: p - 1, lookback: p - 1, sequence_back: p };
    if ins > 0 {
        b.min_previous = b.min_previous.max(2 * p + ins + 1);
        b.lookback = b.lookback.max(p + ins + 1);
        b.sequence_back = b.sequence_back.max(2 * p + ins);
    }
    if del > 0 {
        b.min_previous = b.min_previous.max(3 * p);
        b.lookback = b.lookback.max(p + 1);
        b.sequence_back = b.sequence_back.max(2 * p);
    }
    b
}

/// [`stream_keep_columns`] from the model's bounds.
fn keep_columns(b: &ModelBounds, p: i64) -> u64 {
    let mut k = b.min_previous.max(b.lookback) + 2;
    k = k.max(b.sequence_back + 2);
    k = k.max(p + 3); // a period before a repeat's first column
    (k + KEEP_MARGIN) as u64
}

/// Columns a [`SequenceStream`] keeps before a commit point: what the model
/// looks back at, and a period before a repeat's first column, with a
/// margin.
pub fn stream_keep_columns(p: i64, ins: i64, del: i64) -> u64 {
    keep_columns(&stream_model_bounds(p, ins, del), p)
}

/// The smallest buffer (`--matrix_buffer`) a [`SequenceStream`] accepts.
pub fn stream_min_buffer(p: i64, ins: i64, del: i64) -> u64 {
    MIN_BUFFER_KEEPS * stream_keep_columns(p, ins, del)
}

/// The columns after a cold start before every cell of a column can be
/// computed as in a stream that started earlier (the model's warm-up): a
/// stitch between the two can only be after them (see `StreamScheduler`).
pub fn stream_cold_start(p: i64, ins: i64, del: i64) -> u64 {
    let b = stream_model_bounds(p, ins, del);
    (b.min_previous + b.lookback + 2) as u64
}

/// See [`STREAM_SEGMENT_BUDGET_MIN`].
pub fn stream_segment_budget(matrix_bytes: f64) -> f64 {
    STREAM_SEGMENT_BUDGET_MIN.max(STREAM_SEGMENT_BUDGET_MATRICES * matrix_bytes)
}

/// What the streams did in a run (`--stream_stats`).
#[derive(Debug, Clone, Default)]
pub struct StreamStats {
    // SequenceStream
    pub commits: u64,
    /// Case 3 above.
    pub forced_commits: u64,
    /// Case 2 above.
    pub multi_commits: u64,
    /// Of those, inside indels.
    pub indel_cuts: u64,
    /// Kept paths not matched (a bug).
    pub unresolved: u64,
    /// Repeats open at a commit.
    pub long_repeats: u64,
    // StreamScheduler
    /// Length of a chunk.
    pub chunk_symbols: u64,
    /// Boundaries stitched.
    pub coupled: u64,
    /// Looks for a stitch.
    pub checks: u64,
    /// Chunks nobody had started.
    pub absorbed: u64,
    /// Chunks never stitched.
    pub taken_over: u64,
    /// Stitched in a repeat the stream before had not opened.
    pub heads_without_tail: u64,
    /// Fed going on into a chunk.
    pub symbols_extended: u64,
    /// Of chunks taken over or absorbed.
    pub symbols_foreign: u64,
    /// Fed by overtaken streams.
    pub symbols_wasted: u64,
    /// Of those, by SparseWalk.
    pub walk_columns: u64,
    /// Seconds the streams waited: for a chunk to start, for a window, for
    /// the next chunk to exist, for their own start to be final.
    pub wait_job: f64,
    pub wait_window: f64,
    pub wait_next: f64,
    pub wait_final: f64,
    /// Seconds threads helped other streams' columns.
    pub helping: f64,
}

impl std::ops::AddAssign<&StreamStats> for StreamStats {
    fn add_assign(&mut self, o: &StreamStats) {
        self.commits += o.commits;
        self.forced_commits += o.forced_commits;
        self.multi_commits += o.multi_commits;
        self.indel_cuts += o.indel_cuts;
        self.unresolved += o.unresolved;
        self.long_repeats += o.long_repeats;
        self.chunk_symbols = self.chunk_symbols.max(o.chunk_symbols);
        self.coupled += o.coupled;
        self.absorbed += o.absorbed;
        self.taken_over += o.taken_over;
        self.checks += o.checks;
        self.heads_without_tail += o.heads_without_tail;
        self.symbols_extended += o.symbols_extended;
        self.symbols_foreign += o.symbols_foreign;
        self.symbols_wasted += o.symbols_wasted;
        self.walk_columns += o.walk_columns;
        self.wait_job += o.wait_job;
        self.wait_window += o.wait_window;
        self.wait_final += o.wait_final;
        self.wait_next += o.wait_next;
        self.helping += o.helping;
    }
}

/// "1 commit", "2 commits"
fn count(n: u64, one: &str, many: &str) -> String {
    format!("{} {}", n, if n == 1 { one } else { many })
}

impl StreamStats {
    pub fn print(&self, out: &mut dyn Write, threaded: bool) -> std::io::Result<()> {
        if self.forced_commits == 0 {
            writeln!(
                out,
                "stream: no forced commits: results do not depend on --matrix_buffer or --threads"
            )?;
        } else {
            writeln!(
                out,
                "stream: {} inside repeats much longer than --matrix_buffer, whose paths outgrew the memory for them: the repeats around them may change with --matrix_buffer or --threads",
                count(self.forced_commits, "forced commit", "forced commits")
            )?;
        }
        writeln!(
            out,
            "stream diagnostics: {}, {} keeping several paths ({} cut inside indels), {} still open at a commit",
            count(self.commits, "commit", "commits"),
            count(self.multi_commits, "commit", "commits"),
            self.indel_cuts,
            count(self.long_repeats, "repeat", "repeats")
        )?;
        if !threaded {
            return Ok(());
        }
        writeln!(
            out,
            "threads: windows of up to {} bases; {} joined ({}); {} taken over by the previous window's run ({} not started, {} never joined); {} joined inside a repeat the previous window had not opened",
            self.chunk_symbols,
            count(self.coupled, "boundary", "boundaries"),
            count(self.checks, "attempt", "attempts"),
            count(self.absorbed + self.taken_over, "window", "windows"),
            self.absorbed,
            self.taken_over,
            count(self.heads_without_tail, "boundary", "boundaries")
        )?;
        writeln!(
            out,
            "threads: bases analyzed twice: {} going on into the next window ({} of them by the sparse kernel), {} in windows taken over, {} by runs overtaken later",
            self.symbols_extended, self.walk_columns, self.symbols_foreign, self.symbols_wasted
        )?;
        writeln!(
            out,
            "threads: seconds waited by all threads: {:.1} for a window to start, {:.1} for input, {:.1} for the next window, {:.1} for the window before to be joined; {:.1} helping other runs",
            self.wait_job, self.wait_window, self.wait_next, self.wait_final, self.helping
        )
    }
}

/// A run of columns kept outside the matrix: element `k` is the column of
/// coordinate `coord + k`. The ends of a chunk (see [`Ends`]) are passed to
/// the next one this way.
#[derive(Debug, Clone, Default)]
pub struct Path {
    pub coord: u64,
    /// Elements before are context only.
    pub context_length: usize,
    /// True score of the column before element 0.
    pub score_before: f64,
    pub seq: Vec<Symbol>,
    pub trace: Vec<i32>,
    /// True scores.
    pub score: Vec<f64>,
}

/// What is left at the ends of a stream after the last commit (see
/// [`SequenceStream::take_ends`]): the head (`had_head`; `head_closed` once
/// the repeat ended in this stream) and a repeat still open at the end
/// (`tail_open`, from `tail`).
#[derive(Debug, Clone, Default)]
pub struct Ends {
    pub had_head: bool,
    pub head_closed: bool,
    pub tail_open: bool,
    pub head: Path,
    pub tail: Path,
}

/// A window and a matrix view onto a [`Path`], for `get_next_repeat` and
/// `RepeatRegion`. Column `j` of the view is element `j - 1`; column 0 has
/// only the score of the column before element 0.
struct PathWindow {
    window: SequenceWindow,
    view: UMatrix,
}

impl PathWindow {
    #[allow(clippy::too_many_arguments)]
    fn new(
        seq: &[Symbol],
        tr: &[i32],
        score: &[f64],
        score_before: f64,
        coord: u64,
        name: &str,
        seq_id: u64,
        desc: &Arc<[Cell]>,
    ) -> Self {
        let len = seq.len();
        let mut window = SequenceWindow::new(len + 1);
        window.seq[..len].copy_from_slice(seq);
        window.length = len;
        window.start = coord;
        window.seq_id = seq_id;
        window.sequence_name = name.to_string();
        window.read_id = 0; // (Ultra::deliver_repeats numbers the batches)
        let mut trace = vec![0i32; len + 2];
        trace[1..=len].copy_from_slice(tr);
        // Relative to the first element (exact: the scores are multiples of
        // 1 / SCORE_SCALE, far from the limits of a double)
        let zero = if len > 0 { score[0] } else { score_before };
        let mut s = vec![0f64; len + 2];
        s[0] = score_before - zero;
        for j in 1..=len {
            s[j] = score[j - 1] - zero;
        }
        s[len + 1] = s[len];
        let view = UMatrix::path_view(desc.clone(), trace, s, len + 2);
        PathWindow { window, view }
    }
}

/// A background or match cell of a path: its coordinate and order (-1:
/// none, the path's row there is not known).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PathCell {
    coord: u64,
    order: i32,
}

/// Columns after a point a few paths go through, with each of those paths
/// (see `add_segment`). The segment's columns are `start .. start +
/// seq.len() - 1`, right after the segment before's. Path `i` is the columns
/// `enter[i].coord + 1 .. end[i].coord`: a path cut inside an indel (see
/// case 2 above) ends at the indel's match cell, before the segment's last
/// column, and a path of the next segment that goes on in it begins right
/// after that cell, before that segment's start.
/// A path of a segment: the row of each column as runs, and the score of
/// each column less the path's `score_base`, in score units (exact, and in
/// range: the path's columns were all in the matrix). Only the scores that
/// are not the column before's plus the step of staying in the same
/// background or match row (`stay_step`) are stored, so a path that stays in
/// one row takes a few bytes however long it is.
#[derive(Debug, Clone, Default)]
struct KeptPath {
    runs: Vec<KeptRun>,
    /// By `at`.
    scores: Vec<KeptScore>,
    length: usize,
}

#[derive(Debug, Clone, Copy)]
struct KeptRun {
    length: u32,
    row: i32,
}

#[derive(Debug, Clone, Copy)]
struct KeptScore {
    /// Column from the path's first.
    at: u32,
    value: Score,
}

impl KeptPath {
    fn bytes(&self) -> usize {
        std::mem::size_of::<KeptPath>()
            + self.runs.capacity() * std::mem::size_of::<KeptRun>()
            + self.scores.capacity() * std::mem::size_of::<KeptScore>()
    }

    /// The row of column `x` from the path's first, -1 past its end.
    fn row(&self, x: usize) -> i32 {
        let mut x = x;
        for r in &self.runs {
            if x < r.length as usize {
                return r.row;
            }
            x -= r.length as usize;
        }
        -1
    }
}

/// Cells of a path, at columns from its first: `length` columns from
/// `from`, all in `row`.
#[derive(Debug, Clone, Copy)]
struct SettledRun {
    from: u32,
    length: u32,
    row: i32,
}

#[derive(Debug, Clone, Default)]
struct Segment {
    start: u64,
    seq: Vec<Symbol>,
    /// The symbols of coordinates `lead_start .. start - 1`: those the
    /// paths' scores look back at before `start` (see `stay_step`).
    lead_start: u64,
    lead: Vec<Symbol>,
    /// The cell each path ends in.
    end: Vec<PathCell>,
    /// The cell it goes on in before its first.
    enter: Vec<PathCell>,
    paths: Vec<KeptPath>,
    score_base: Vec<f64>,
    /// `begin_provisional`: as `ExtractJob::settled`, for the segment's
    /// columns. Every path goes through these cells: none ends before one
    /// (it would be inside an indel there).
    settled: Vec<i32>,
    /// `begin_provisional`, by path: the cells settled from its last cell
    /// alone, and the order of its enter cell if that is one (-1 if not).
    /// They hold for the path a later commit picks if its own cells settle
    /// down to one cell at the last column, the path's (see
    /// `resolve_segments`).
    path_settled: Vec<Vec<SettledRun>>,
    path_enter: Vec<i32>,
    /// The order of the cell of the column before `start` that the last
    /// columns settled when it was kept (-1 if none).
    enter_settled: i32,
}

impl Segment {
    /// The path that ends in `c`, `end.len()` if none.
    fn path_ending_in(&self, c: &PathCell) -> usize {
        self.end.iter().position(|e| e == c).unwrap_or(self.end.len())
    }

    fn first(&self, i: usize) -> u64 {
        self.enter[i].coord.wrapping_add(1)
    }

    /// The symbol of coordinate `c`, `None` if the segment does not hold it.
    fn symbol(&self, c: u64) -> Option<Symbol> {
        if c >= self.start {
            return self.seq.get((c - self.start) as usize).copied();
        }
        if c < self.lead_start {
            return None;
        }
        self.lead.get((c - self.lead_start) as usize).copied()
    }

    /// The score of column `coord` of a path in `row`, less that of the
    /// column before when the path is in `row` there too, if a background or
    /// match row and the segment holds the symbols it reads; `None`
    /// otherwise.
    fn stay_step(&self, model: &UModel, row: i32, coord: u64) -> Option<Score> {
        let d = &model.matrix.cell_descriptions[row as usize];
        if d.cell_type == CT_BACKGROUND {
            let b = CT_BACKGROUND as usize;
            return Some(model.tscore[b][b]);
        }
        if d.cell_type != CT_MATCH || coord < d.order as u64 {
            return None;
        }
        let s = self.symbol(coord)? as usize;
        let before = self.symbol(coord - d.order as u64)? as usize;
        let m = CT_MATCH as usize;
        Some(model.tscore[m][m] + model.mscore[before][s] - model.bscore[s])
    }

    /// The `KeptPath` of columns from coordinate `first` with rows `trace`
    /// and scores `score`.
    fn keep_path(&self, model: &UModel, first: u64, trace: &[i32], score: &[Score]) -> KeptPath {
        let mut kp = KeptPath { length: trace.len(), ..KeptPath::default() };
        for (x, &row) in trace.iter().enumerate() {
            match kp.runs.last_mut() {
                Some(r) if r.row == row => r.length += 1,
                _ => kp.runs.push(KeptRun { length: 1, row }),
            }
            // (a step is exact: the stored score is the same either way)
            let stays = x > 0
                && trace[x - 1] == row
                && self
                    .stay_step(model, row, first + x as u64)
                    .is_some_and(|step| score[x - 1] as i64 + step as i64 == score[x] as i64);
            if !stays {
                kp.scores.push(KeptScore { at: x as u32, value: score[x] });
            }
        }
        kp.runs.shrink_to_fit();
        kp.scores.shrink_to_fit();
        kp
    }

    /// Path `i` as its first `len` columns' rows and scores (either may be
    /// `None`).
    fn expand_path(
        &self,
        model: &UModel,
        i: usize,
        len: usize,
        mut trace: Option<&mut Vec<i32>>,
        mut score: Option<&mut Vec<Score>>,
    ) {
        let kp = &self.paths[i];
        let first = self.first(i);
        let len = len.min(kp.length);
        let (mut x, mut next) = (0usize, 0usize);
        let mut last: Score = 0;
        for r in &kp.runs {
            let mut k = 0;
            while k < r.length && x < len {
                if let Some(t) = trace.as_deref_mut() {
                    t.push(r.row);
                }
                if let Some(s) = score.as_deref_mut() {
                    if next < kp.scores.len() && kp.scores[next].at as usize == x {
                        last = kp.scores[next].value;
                        next += 1;
                    } else {
                        last += self.stay_step(model, r.row, first + x as u64).unwrap_or(0);
                    }
                    s.push(last);
                }
                k += 1;
                x += 1;
            }
            if x >= len {
                break;
            }
        }
    }

    /// The score of column `x` of path `i`.
    fn path_score_at(&self, model: &UModel, i: usize, x: usize) -> Score {
        let mut score = Vec::new();
        self.expand_path(model, i, x + 1, None, Some(&mut score));
        *score.last().expect("a column of the path")
    }
}

/// A commit's path, queued for extraction.
#[derive(Debug, Clone, Default)]
struct ExtractJob {
    path: Path,
    is_last: bool,
    /// `check_forced_join`: close the open repeat.
    close_only: bool,
    /// (the coordinate of the path after it)
    close_at: u64,
    name: String,
    seq_id: u64,
    /// `begin_provisional`: by element of path, the row of a cell the stream
    /// settled ([`UMatrix::settled`]) at a commit, else -1.
    settled: Vec<i32>,
}

/// Where extraction stood after a job (`begin_provisional`).
#[derive(Debug, Clone, Copy, Default)]
struct Mark {
    open: bool,
    open_coord: u64,
    open_length: usize,
    done: usize,
}

/// The extraction queue and what a stream whose start is not known yet
/// keeps (under one lock, the C++ `extractLock`).
#[derive(Default)]
struct Queue {
    extract_queue: VecDeque<ExtractJob>,
    provisional: bool,
    /// `begin_provisional`: every commit's job, and after each where
    /// extraction stood.
    raw_jobs: Vec<ExtractJob>,
    marks: Vec<Mark>,
}

/// What extraction works on. Its lock is the extraction token: whichever
/// thread holds it takes the queued jobs in order.
#[allow(clippy::vec_box)]
struct Extractor {
    done: Vec<Box<RepeatRegion>>,
    /// A repeat goes on past the last commit.
    open: bool,
    /// Its columns, from its window start.
    open_path: Path,
    /// The first commit after the stitch not seen yet.
    trim_pending: bool,
    trim_after: u64,
    /// The open repeat is the head (see [`Ends`]).
    head_mode: bool,
    had_head: bool,
    head_closed: bool,
    head: Path,
    splitter: SplitWindow,
}

/// The part of a stream other threads use: extraction (by a helper of the
/// model's team or the stream's own thread), and what another stream's
/// thread reads while stitching.
pub struct StreamShared {
    queue: Mutex<Queue>,
    ext: Mutex<Extractor>,
    extracted_long: AtomicU64,
    computed_end: AtomicU64,
    settings: Arc<Settings>,
    desc: Arc<[Cell]>,
}

impl StreamShared {
    /// The coordinate after the last column computed (any thread).
    pub fn computed_end(&self) -> u64 {
        self.computed_end.load(Ordering::Acquire)
    }

    /// The extraction token, if no other thread holds it.
    fn try_ext(&self) -> Option<MutexGuard<'_, Extractor>> {
        match self.ext.try_lock() {
            Ok(g) => Some(g),
            Err(TryLockError::Poisoned(e)) => Some(e.into_inner()),
            Err(TryLockError::WouldBlock) => None,
        }
    }

    /// Jobs, while no other thread has the token (the `ext` lock). The
    /// stream's own thread also holds that lock to read the results, after
    /// draining; a job queued meanwhile waits for the next `queue_extract` or
    /// drain, which every reader of the results does first.
    fn run_extraction(&self) {
        loop {
            let Some(mut ext) = self.try_ext() else {
                return; // another thread has the jobs, or the results
            };
            loop {
                let Some(mut job) = lock(&self.queue).extract_queue.pop_front() else {
                    break;
                };
                self.process_job(&mut ext, &mut job);
                let mut q = lock(&self.queue);
                if q.provisional {
                    let m = Mark {
                        open: ext.open,
                        open_coord: ext.open_path.coord,
                        open_length: ext.open_path.seq.len(),
                        done: ext.done.len(),
                    };
                    q.marks.push(m);
                }
            }
            drop(ext);
            // A job queued after the last look, while the token was still
            // held
            if lock(&self.queue).extract_queue.is_empty() {
                return;
            }
        }
    }

    /// Returns when every queued job is done.
    fn drain_extraction(&self) {
        loop {
            self.run_extraction();
            if lock(&self.queue).extract_queue.is_empty() {
                // Wait for a thread still processing the last job it took
                drop(lock(&self.ext));
                if lock(&self.queue).extract_queue.is_empty() {
                    return;
                }
            }
            std::thread::yield_now();
        }
    }

    fn process_job(&self, ext: &mut Extractor, job: &mut ExtractJob) {
        if job.close_only {
            // A close before the stitch is for the stream before's columns.
            if ext.open && !(ext.trim_pending && job.close_at <= ext.trim_after) {
                self.close_open(ext, job);
            }
        } else if !ext.trim_pending || Self::trim_to_stitch(ext, job) {
            self.extract_path(ext, job);
        }
    }

    fn path_window(&self, p: &Path, name: &str, seq_id: u64) -> PathWindow {
        PathWindow::new(&p.seq, &p.trace, &p.score, p.score_before, p.coord, name, seq_id, &self.desc)
    }

    /// Finds and processes the repeats of the elements of the job's path
    /// after its context, which have their final traceback: the open repeat
    /// goes on into them, and a repeat still going at the end of the path
    /// (not when it is the last) is kept open.
    fn extract_path(&self, ext: &mut Extractor, job: &ExtractJob) {
        let p = &job.path;
        let is_last = job.is_last;
        let len = p.seq.len();
        let pw = self.path_window(p, &job.name, job.seq_id);
        let trace = &pw.view.traceback; // by view column

        let mut pos = p.context_length + 1;
        if ext.open {
            let mut x = pos;
            while x <= len && trace[x] != 0 {
                ext.open_path.seq.push(p.seq[x - 1]);
                ext.open_path.trace.push(trace[x]);
                ext.open_path.score.push(p.score[x - 1]);
                x += 1;
            }
            if x > len && !is_last {
                return;
            }
            // get_next_repeat takes the end score from the background column
            // after a repeat, so that column is part of the path.
            if x <= len {
                ext.open_path.seq.push(p.seq[x - 1]);
                ext.open_path.trace.push(trace[x]);
                ext.open_path.score.push(p.score[x - 1]);
            }
            self.close_open(ext, job); // a head is kept, to be joined
            pos = x;
        }

        let mut at = pos as i32;
        while let Some(mut r) = get_next_repeat(&pw.window, &pw.view, &mut at) {
            let end_col = (r.window_start + r.repeat_length) as usize;
            if !is_last && end_col >= len && trace[len] != 0 {
                // Still going: keep its path from the column after its window
                // start (view column a); its first period is background in
                // the path.
                self.extracted_long.fetch_add(1, Ordering::Relaxed);
                ext.open = true;
                let a = r.window_start as usize;
                let first = a + r.repeat_period as usize + 1;
                let mut op = Path {
                    coord: p.coord + a as u64,
                    score_before: if a > 0 { p.score[a - 1] } else { p.score_before },
                    ..Path::default()
                };
                for x in a + 1..=len {
                    op.seq.push(p.seq[x - 1]);
                    op.trace.push(if x < first { 0 } else { trace[x] });
                    op.score.push(p.score[x - 1]);
                }
                ext.open_path = op;
                break;
            }
            process_repeat(&self.settings, &mut ext.splitter, &mut r, &pw.window, &pw.view);
            ext.done.push(r);
        }
    }

    /// Builds the open repeat from its path, as `get_next_repeat` would have
    /// from a window holding all of it.
    fn close_open(&self, ext: &mut Extractor, job: &ExtractJob) {
        ext.open = false;
        if ext.head_mode {
            // Its first columns are the stream before's: kept, to be joined.
            ext.head_mode = false;
            ext.head_closed = true;
            ext.head = std::mem::take(&mut ext.open_path);
            return;
        }
        let open_path = std::mem::take(&mut ext.open_path);
        let pw = self.path_window(&open_path, &job.name, job.seq_id);
        let mut pos = 1;
        while let Some(mut r) = get_next_repeat(&pw.window, &pw.view, &mut pos) {
            process_repeat(&self.settings, &mut ext.splitter, &mut r, &pw.window, &pw.view);
            ext.done.push(r);
        }
    }

    /// The first commit's path of a stream with a stitch: the columns up to
    /// the stitch become context (they are the stream before's). False when
    /// the whole path is before it.
    fn trim_to_stitch(ext: &mut Extractor, job: &mut ExtractJob) -> bool {
        let p = &mut job.path;
        let end = p.coord + p.seq.len() as u64;
        if end <= ext.trim_after + 1 {
            return false; // every column up to the stitch
        }
        ext.trim_pending = false;
        let f = if ext.trim_after >= p.coord { (ext.trim_after - p.coord + 1) as usize } else { 0 };
        if f > p.context_length {
            p.context_length = f;
        }
        if ext.head_mode {
            ext.open_path.score_before =
                if p.context_length > 0 { p.score[p.context_length - 1] } else { p.score_before };
        }
        true
    }

    /// The cells that commits of this stream, whose start is not known yet
    /// (`begin_provisional`), settled at coordinates `first..first + count`
    /// (any thread): `rows[k]` the row of the one at coordinate `first + k`
    /// and `scores[k]` its true score, -1 where there is none; false if
    /// there is none at all.
    pub fn committed_settled(&self, first: u64, count: u64, rows: &mut Vec<i32>, scores: &mut Vec<f64>) -> bool {
        rows.clear();
        rows.resize(count as usize, -1);
        scores.clear();
        scores.resize(count as usize, 0.0);
        let mut any = false;
        let until = first + count;
        let q = lock(&self.queue);
        // The commits' columns (after their context) follow each other
        for job in q.raw_jobs.iter().rev() {
            let p = &job.path;
            if job.close_only || p.seq.is_empty() || job.settled.len() != p.seq.len() {
                continue;
            }
            let from = first.max(p.coord + p.context_length as u64);
            let end = p.coord + p.seq.len() as u64;
            if end <= first {
                break;
            }
            for c in from..end.min(until) {
                let i = (c - p.coord) as usize;
                let r = job.settled[i];
                if r >= 0 && p.trace[i] == r {
                    rows[(c - first) as usize] = r;
                    scores[(c - first) as usize] = p.score[i];
                    any = true;
                }
            }
        }
        any
    }
}

/// One continuous run of the model over a sequence (C++ `SequenceStream`).
pub struct SequenceStream<'m> {
    model: &'m mut UModel,
    shared: Arc<StreamShared>,
    extract_task: Task,
    settings: Arc<Settings>,

    sparse: Option<SparseWalk>,
    /// `begin_walk` until `end_walk`.
    walk_mode: bool,
    /// `sparse` holds the state of the last column.
    sparse_on: bool,
    /// Computed by `sparse`.
    walk_columns: u64,
    stats: StreamStats,

    /// `buf.seq[k]` is the symbol of column `k + 1`.
    buf: SequenceWindow,
    /// Symbols the buffer holds.
    cap: usize,
    /// Columns kept before a commit point.
    keep: usize,
    /// Symbols in the buffer.
    n: usize,
    /// First column not committed.
    scan_from: usize,
    /// Coordinate of `buf.seq[0]`.
    base: u64,
    /// True score = stored score + offset, in score units.
    offset: i64,
    /// Symbols since the indel rows were redone.
    since_anchor: usize,

    segments: Vec<Segment>,
    /// The columns before the first segment.
    segment_context: Path,
    /// Held by segments.
    pending_bytes: usize,
    /// Most they may hold.
    segment_budget: usize,
    /// The last commit was forced, at a column of this order.
    after_forced: bool,
    forced_order: i32,

    keep_settled: bool,
    /// The segment and path of the last cell `settled_cell` found in a
    /// segment (`settled_segment` is `segments.len()` if it found none), for
    /// `stitch_at`.
    settled_segment: usize,
    settled_path: usize,
}

impl<'m> SequenceStream<'m> {
    /// Cells of a cut looked for first (see case 2 above).
    pub const MAX_CANDIDATES: usize = 64;
    /// Symbols.
    pub const REANCHOR_EVERY: usize = 16384;
    const EXTRACT_MAX_QUEUED: usize = 8;

    pub fn new(model: &'m mut UModel, settings: Arc<Settings>) -> Self {
        let matrix = &model.matrix;
        // Column cap + 1 is the column computed without emission at the end.
        let cap = matrix.length - 3;

        // Columns kept before a commit point, from the bounds the matrix
        // itself derived. Settings checked --matrix_buffer against
        // stream_keep_columns, which derives them from -p, -i and -d: a
        // difference is a bug. They cover the columns of an indel too (a cut
        // inside indels needs them, see shift): its cell's warm-up bound is
        // longer than the indel.
        let st = &matrix.steady;
        let p = matrix.max_period as i64 - 1;
        let keep = keep_columns(
            &ModelBounds {
                min_previous: st.min_previous_column,
                lookback: st.max_lookback,
                sequence_back: st.max_sequence_back,
            },
            p,
        );
        let expect = stream_keep_columns(p, matrix.max_insertions as i64, matrix.max_deletions as i64);
        if keep != expect || (cap as u64) < MIN_BUFFER_KEEPS * keep || keep as i64 <= matrix.max_traceback_jump() + 2 {
            panic!("Internal error: stream buffer {cap}, keeps {keep} (expected {expect})");
        }

        let matrix_bytes = (matrix.max_period + 1) as f64 * (matrix.length + 1) as f64 * 8.0;
        let segment_budget = settings.segment_budget.unwrap_or(stream_segment_budget(matrix_bytes) as usize);

        let mut splitter = SplitWindow::new();
        if !settings.no_split {
            splitter.allocate_split_window(4, settings.max_period.wrapping_add(1) as i32);
        } else {
            splitter.max_period = 0;
        }
        let shared = Arc::new(StreamShared {
            queue: Mutex::new(Queue::default()),
            ext: Mutex::new(Extractor {
                done: Vec::new(),
                open: false,
                open_path: Path::default(),
                trim_pending: false,
                trim_after: 0,
                head_mode: false,
                had_head: false,
                head_closed: false,
                head: Path::default(),
                splitter,
            }),
            extracted_long: AtomicU64::new(0),
            computed_end: AtomicU64::new(0),
            settings: settings.clone(),
            desc: matrix.cell_descriptions.clone(),
        });
        let task_shared = shared.clone();
        let extract_task: Task = Arc::new(move || task_shared.run_extraction());
        SequenceStream {
            model,
            shared,
            extract_task,
            settings,
            sparse: None,
            walk_mode: false,
            sparse_on: false,
            walk_columns: 0,
            stats: StreamStats::default(),
            buf: SequenceWindow::new(cap + 1),
            cap,
            keep: keep as usize,
            n: 0,
            scan_from: 1,
            base: 0,
            offset: 0,
            since_anchor: 0,
            segments: Vec::new(),
            segment_context: Path::default(),
            pending_bytes: 0,
            segment_budget,
            after_forced: false,
            forced_order: 0,
            keep_settled: false,
            settled_segment: 0,
            settled_path: 0,
        }
    }

    /// The part of the stream other threads use.
    pub fn shared(&self) -> &Arc<StreamShared> {
        &self.shared
    }

    /// The model the stream runs.
    pub fn model(&self) -> &UModel {
        self.model
    }

    /// The coordinate of column `col` (wrapping, as the C++ unsigned long:
    /// the column before a sequence's first is compared, never used).
    #[inline]
    fn coord(&self, col: usize) -> u64 {
        self.base.wrapping_add(col as u64).wrapping_sub(1)
    }

    /// The coordinate of the next symbol to feed.
    pub fn next_coordinate(&self) -> u64 {
        self.base + self.n as u64
    }

    /// The coordinate after the last column computed (any thread).
    pub fn computed_end(&self) -> u64 {
        self.shared.computed_end()
    }

    /// Keeps what stitching to or from another stream needs: the cells each
    /// path of a segment settles (see `settled_cell`). For every stream of a
    /// `StreamScheduler`; a single stream needs none of it.
    pub fn keep_settled(&mut self) {
        self.keep_settled = true;
    }

    fn provisional(&self) -> bool {
        lock(&self.shared.queue).provisional
    }

    /// Starts a sequence whose first symbol is at coordinate `start`.
    pub fn begin(&mut self, name: &str, seq_id: u64, start: u64) {
        self.shared.drain_extraction();
        self.sparse_on = false;
        self.walk_mode = false;
        self.model.matrix.restart_matrix();
        self.model.matrix.traceback[0] = 0;
        self.since_anchor = 0;
        self.buf.sequence_name.clear();
        self.buf.sequence_name.push_str(name);
        self.buf.seq_id = seq_id;
        self.buf.length = 0;
        self.buf.start = start;
        self.n = 0;
        self.scan_from = 1;
        self.base = start;
        self.offset = 0;
        self.drop_segments();
        self.after_forced = false;
        self.shared.computed_end.store(start, Ordering::Release);
        {
            let mut q = lock(&self.shared.queue);
            q.provisional = false;
            q.raw_jobs.clear();
            q.marks.clear();
        }
        let mut ext = lock(&self.shared.ext);
        ext.open = false;
        ext.open_path = Path::default();
        ext.trim_pending = false;
        ext.head_mode = false;
        ext.had_head = false;
        ext.head_closed = false;
        ext.head = Path::default();
    }

    /// While walking into the next chunk (`StreamScheduler::stitch_to`) the
    /// columns are computed by [`SparseWalk`] (single-threaded, most indel
    /// cells left out): every background and match score and pointer is the
    /// same, so `survivors`, `settled_cell` and `stitch_at` see the same
    /// columns. `end_walk` makes the next feed complete the indel cells of
    /// the last column first, for the full kernel to go on.
    pub fn begin_walk(&mut self) {
        self.walk_mode = true;
    }

    pub fn end_walk(&mut self) {
        self.walk_mode = false;
    }

    fn stop_sparse(&mut self) {
        if !self.sparse_on {
            return;
        }
        if let Some(s) = &self.sparse {
            s.finish(&mut self.model.matrix);
        }
        self.model.reanchor_indel_cells(&self.buf);
        self.since_anchor = 0;
        self.sparse_on = false;
    }

    fn feed_walk(&mut self, s: &[Symbol]) {
        if self.sparse.is_none() {
            self.sparse = Some(SparseWalk::new(self.model));
        }
        let count = s.len();
        let mut k = 0usize;
        while k < count {
            if self.n == self.cap {
                self.stop_sparse();
                self.commit(false);
            }
            if !self.sparse_on {
                // The walk kernel starts from the matrix once it holds the
                // columns it looks back at (after a commit, a while later).
                let sparse = self.sparse.as_ref().expect("sparse walk");
                let back = sparse.back();
                let n = self.n;
                let can = n > back + 1
                    && self.model.matrix.previous_column_index == n
                    && sparse.can_start(self.model, &self.buf, n as i32);
                if !can {
                    let mut len = (count - k).min(self.cap - n).min(Self::REANCHOR_EVERY - self.since_anchor);
                    if n <= back + 1 {
                        len = len.min(back + 2 - n);
                    }
                    self.buf.seq[n..n + len].copy_from_slice(&s[k..k + len]);
                    self.model.calculate_columns(&self.buf, n, len);
                    self.n += len;
                    k += len;
                    self.shared.computed_end.store(self.base + self.n as u64, Ordering::Release);
                    self.since_anchor += len;
                    if self.since_anchor == Self::REANCHOR_EVERY {
                        self.model.reanchor_indel_cells(&self.buf);
                        self.since_anchor = 0;
                    }
                    continue;
                }
                let a = (self.base + n as u64 - 1) as i64;
                let sparse = self.sparse.as_mut().expect("sparse walk");
                sparse.start(&self.model.matrix, &self.buf.seq, n - 1, a);
                self.sparse_on = true;
            }
            let len = (count - k).min(self.cap - self.n);
            let sparse = self.sparse.as_mut().expect("sparse walk");
            for &y in &s[k..k + len] {
                self.buf.seq[self.n] = y;
                sparse.column(&mut self.model.matrix, y);
                self.model.matrix.move_matrix_forward();
                self.n += 1;
            }
            k += len;
            self.walk_columns += len as u64;
            self.shared.computed_end.store(self.base + self.n as u64, Ordering::Release);
        }
    }

    /// Analyses the next symbols of the sequence.
    pub fn feed(&mut self, s: &[Symbol]) {
        if self.walk_mode {
            self.feed_walk(s);
            return;
        }
        self.stop_sparse();
        let count = s.len();
        let mut k = 0usize;
        while k < count {
            if self.n == self.cap {
                self.commit(false);
            }
            // As many columns at once as there are before the buffer is full
            // or the next re-anchoring (so that a team can share them)
            let n = self.n;
            let len = (count - k).min(self.cap - n).min(Self::REANCHOR_EVERY - self.since_anchor);
            self.buf.seq[n..n + len].copy_from_slice(&s[k..k + len]);
            self.model.calculate_columns(&self.buf, n, len);
            self.n += len;
            k += len;
            self.shared.computed_end.store(self.base + self.n as u64, Ordering::Release);
            // Keep the rounding errors of the indel rows from adding up (see
            // UModel::reanchor_indel_cells). Each costs about (i + d) * p^2 /
            // 2, about 1% of the columns in between at -p 500; shift
            // re-anchors as well.
            self.since_anchor += len;
            if self.since_anchor == Self::REANCHOR_EVERY {
                self.model.reanchor_indel_cells(&self.buf);
                self.since_anchor = 0;
            }
        }
    }

    /// Commits the rest of the sequence.
    pub fn end(&mut self) {
        self.stop_sparse();
        if self.n == 0 {
            return;
        }
        self.commit(true);
        self.n = 0;
    }

    /// Moves the repeats completed so far, in sequence order, to `out`.
    pub fn take_repeats(&mut self, out: &mut Vec<Box<RepeatRegion>>) {
        self.shared.drain_extraction();
        out.append(&mut lock(&self.shared.ext).done);
    }

    fn path_score(&self, col: usize) -> f64 {
        let m = &self.model.matrix;
        let mut row = m.traceback[col];
        let d = m.cell_descriptions[row as usize];
        if d.cell_type != CT_MATCH && d.cell_type != CT_BACKGROUND {
            row = d.parent_index;
        }
        score_bits(m.score_at(col, row as usize) as i64 + self.offset)
    }

    fn append_columns(&self, p: &mut Path, from: usize, to: usize) {
        for x in from..=to {
            p.seq.push(self.buf.seq[x - 1]);
            p.trace.push(self.model.matrix.traceback[x]);
            p.score.push(self.path_score(x));
        }
    }

    /// The columns before `scan_from` (a period and a little more, still in
    /// the matrix), so that a repeat whose first column is at or after
    /// `scan_from` finds its first period.
    fn context_path(&self) -> Path {
        let reach = self.model.matrix.max_period + 2;
        let from = if self.scan_from > reach { self.scan_from - reach } else { 1 };
        let mut p = Path { coord: self.base + from as u64 - 1, score_before: self.path_score(from - 1), ..Path::default() };
        if from < self.scan_from {
            self.append_columns(&mut p, from, self.scan_from - 1);
        }
        p.context_length = p.seq.len();
        p
    }

    /// Columns `scan_from..=to` get the path that ends in `row` of column
    /// `from` (at or after `to`): one every later path goes through, or,
    /// when last or forced, the best one. Their repeats are found. Returns
    /// the column committed to (`to`, or the background column before it).
    fn commit_path(&mut self, from: usize, row: i32, to: usize, is_last: bool) -> usize {
        let mut to = to;
        let mut below = -1i32;
        let first = self.trace_into(from, row, &mut below);
        // A cut in the first column of a repeat would miss it
        // (get_next_repeat looks for a repeat's first column before the
        // end); the column before is background, and every path goes
        // through it too.
        {
            let tb = &self.model.matrix.traceback;
            if !is_last && from == to && to > self.scan_from && tb[to] != 0 && tb[to - 1] == 0 {
                to -= 1;
            }
        }
        let mut p;
        // For the stream before to stitch to (see committed_settled)
        let mut settled: Vec<i32> = Vec::new();
        let mut settled_here: Vec<i32> = Vec::new();
        let mut enter = -1;
        let provisional = self.provisional();
        if provisional {
            // A forced commit's path goes through its cut, which later paths
            // need not: what it settles is what that cell does.
            let forced = !is_last && from > to + 1;
            let seed = if forced {
                let m = &self.model.matrix;
                m.cell_descriptions[m.traceback[to] as usize].order
            } else {
                -1
            };
            enter = self.append_settled(&mut settled_here, first, to, seed);
        }
        let below_order =
            if below >= 0 { self.model.matrix.cell_descriptions[below as usize].order } else { -1 };
        if self.segments.is_empty() {
            self.check_forced_join(below_order);
            p = self.context_path();
            if provisional {
                settled = vec![-1; p.seq.len()];
            }
        } else {
            // The path goes on before its first column in one of the last
            // segment's paths: follow the choices back.
            let at = self.coord(first - 1);
            p = Path::default();
            self.resolve_segments(
                PathCell { coord: at, order: below_order },
                &mut p,
                if provisional { Some(&mut settled) } else { None },
                PathCell { coord: at, order: enter },
            );
        }
        settled.extend_from_slice(&settled_here);
        if first <= to {
            self.append_columns(&mut p, first, to);
        }
        self.queue_extract(ExtractJob { path: p, settled, is_last, ..ExtractJob::default() });
        to
    }

    /// Writes the path that ends in `row` of column `col` into the traceback
    /// down to `scan_from`, and returns its first column: `scan_from`, or,
    /// when the last segment's paths were cut inside indels (see commit) and
    /// this one is inside one at `scan_from`, the column after the indel's
    /// match cell (`below`, the path's row before its first column, as in
    /// `trace_from`).
    fn trace_into(&mut self, col: usize, row: i32, below: &mut i32) -> usize {
        let mut below_col = self.scan_from - 1;
        let follow = !self.segments.is_empty();
        self.model.matrix.trace_from(
            col,
            row,
            self.scan_from,
            Some(below),
            if follow { Some(&mut below_col) } else { None },
        );
        below_col + 1
    }

    /// After a forced commit nothing makes the next path go through the cell
    /// it was cut at. When it comes in at another order, the open repeat ends
    /// at the cut rather than taking columns of another path.
    fn check_forced_join(&mut self, order: i32) {
        if !self.after_forced {
            return;
        }
        self.after_forced = false;
        if order == self.forced_order {
            return;
        }
        // Queued rather than closed here: the open repeat belongs to the
        // extractor, which must process the commits before this first.
        let close_at = self.base + self.scan_from as u64 - 1;
        self.queue_extract(ExtractJob { close_only: true, close_at, ..ExtractJob::default() });
    }

    fn commit(&mut self, is_last: bool) {
        self.stats.commits += 1;
        let last = self.model.matrix.previous_column_index;

        if is_last {
            self.model.calculate_current_column_without_emission(None);
            let end_col = self.model.matrix.previous_column_index;
            let best = self.model.matrix.best_row_at(end_col);
            self.commit_path(end_col, best, self.n, true);
            return;
        }

        // A commit point is looked for in the last three quarters of the
        // buffer.
        let quarter = self.cap / 4;
        let min_cut = self.scan_from + quarter;
        // Inside a repeat longer than the buffer the paths usually meet in
        // one of its match rows instead of the background: that cut is as
        // final, and the repeat stays open.
        let mut live: Vec<CellAt> = Vec::new();
        let mut cut = self.model.matrix.survivors(last, min_cut, 1, &mut live, false);
        // Every background and match row
        let all_rows = self.model.matrix.max_period;
        if cut != 0 && self.walk_mode && self.add_segment(cut, &live) {
            // Walking into the next chunk, the path is kept as a segment:
            // the stitch may still be in it (and the columns after the
            // stitch are the next chunk's anyway).
        } else if cut != 0 {
            let row = self.model.matrix.match_rows[live[0].order as usize] as i32;
            cut = self.commit_path(cut, row, cut, false);
        } else {
            // A few paths are left (the period and its multiples, say): keep
            // each of them until a later commit says which one it is. Then
            // the same with paths inside indels at the cut (see case 2
            // above): only where there is no cut without, those are the cuts
            // an unlimited buffer would make. Then the same with more paths
            // than that (a homopolymer keeps one in nearly every row).
            let mut kept = false;
            for (most, mid_jump) in
                [(Self::MAX_CANDIDATES, false), (Self::MAX_CANDIDATES, true), (all_rows, false), (all_rows, true)]
            {
                cut = self.model.matrix.survivors(last, min_cut, most, &mut live, mid_jump);
                if cut != 0 && self.add_segment(cut, &live) {
                    self.stats.multi_commits += 1;
                    if mid_jump {
                        self.stats.indel_cuts += 1;
                    }
                    kept = true;
                    break;
                }
            }
            if !kept {
                // No point every path goes through (or the kept paths
                // would take too much memory): commit the best path so
                // far, at a background column of it in the middle half of
                // the buffer if there is one.
                self.stats.forced_commits += 1;
                cut = 0;
                let m = &mut self.model.matrix;
                let best = m.best_row_at(last);
                m.trace_from(last, best, self.scan_from, None, None);
                let lo = self.scan_from + quarter;
                let mut x = last - quarter;
                while x >= lo {
                    if m.traceback[x] == 0 {
                        cut = x;
                        break;
                    }
                    x -= 1;
                }
                if cut == 0 {
                    // Inside a repeat: cut at a match column (an indel
                    // column keeps no score of its row).
                    cut = last - 2 * quarter;
                    while cut > self.scan_from
                        && m.cell_descriptions[m.traceback[cut] as usize].cell_type != CT_MATCH
                    {
                        cut -= 1;
                    }
                }
                self.commit_path(last, best, cut, false);
                self.after_forced = true;
                let m = &self.model.matrix;
                self.forced_order = m.cell_descriptions[m.traceback[cut] as usize].order;
            }
        }
        self.shift(cut);
    }

    /// Keeps the paths that end in each of the cells `live` (of column
    /// `cut`, or, for a path inside an indel at `cut`, before it), for
    /// columns `scan_from..=cut`, as a segment (see `resolve_segments`),
    /// unless the segments would then take more than the segment budget.
    /// Returns whether it did.
    fn add_segment(&mut self, cut: usize, live: &[CellAt]) -> bool {
        let mut g = Segment { start: self.coord(self.scan_from), enter_settled: -1, ..Segment::default() };
        g.seq.extend_from_slice(&self.buf.seq[self.scan_from - 1..cut]);
        // Each path's columns, rows and scores, then the symbols before
        // start that their scores look back at
        let mut traced: Vec<(usize, Vec<i32>, Vec<Score>)> = Vec::with_capacity(live.len());
        let mut first_of_all = self.scan_from;
        for c in live {
            let mut below = -1i32;
            let row = self.model.matrix.match_rows[c.order as usize] as i32;
            let first = self.trace_into(c.col, row, &mut below);
            first_of_all = first_of_all.min(first);
            let score_base = self.path_score(first);
            let mut t = Vec::with_capacity(c.col + 1 - first);
            let mut sc = Vec::with_capacity(c.col + 1 - first);
            for x in first..=c.col {
                t.push(self.model.matrix.traceback[x]);
                sc.push(((self.path_score(x) - score_base) * SCORE_SCALE).round() as i64 as Score);
            }
            g.end.push(PathCell { coord: self.coord(c.col), order: c.order });
            let below_order =
                if below >= 0 { self.model.matrix.cell_descriptions[below as usize].order } else { -1 };
            g.enter.push(PathCell { coord: self.coord(first - 1), order: below_order });
            g.score_base.push(score_base);
            let mut rows = Vec::new();
            let enter = if self.keep_settled { self.append_settled(&mut rows, first, c.col, c.order) } else { -1 };
            g.path_enter.push(enter);
            let mut runs: Vec<SettledRun> = Vec::new();
            for (x, &r) in rows.iter().enumerate() {
                if r < 0 {
                    continue;
                }
                match runs.last_mut() {
                    Some(b) if b.row == r && (b.from + b.length) as usize == x => b.length += 1,
                    _ => runs.push(SettledRun { from: x as u32, length: 1, row: r }),
                }
            }
            g.path_settled.push(runs);
            traced.push((first, t, sc));
        }
        let back = self.model.matrix.max_period;
        let lead_col = if first_of_all > back { first_of_all - back } else { 1 };
        g.lead_start = self.coord(lead_col);
        if lead_col < self.scan_from {
            g.lead.extend_from_slice(&self.buf.seq[lead_col - 1..self.scan_from - 1]);
        }

        let mut bytes = (g.seq.len() + g.lead.len()) * std::mem::size_of::<Symbol>();
        for (k, (first, t, sc)) in traced.iter().enumerate() {
            let kp = g.keep_path(self.model, self.coord(*first), t, sc);
            bytes += kp.bytes() + g.path_settled[k].len() * std::mem::size_of::<SettledRun>();
            g.paths.push(kp);
        }
        if self.keep_settled {
            let mut settled = Vec::new();
            g.enter_settled = self.append_settled(&mut settled, self.scan_from, cut, -1);
            g.settled = settled;
            bytes += g.settled.len() * std::mem::size_of::<i32>();
        }
        if self.pending_bytes + bytes > self.segment_budget {
            return false;
        }
        if self.segments.is_empty() {
            self.segment_context = self.context_path();
        }
        self.pending_bytes += bytes;
        self.segments.push(g);

        // Paths of earlier segments that no later path goes on into are
        // dropped.
        for k in (1..self.segments.len()).rev() {
            let (head, tail) = self.segments.split_at_mut(k);
            let later = &tail[0];
            let earlier = &mut head[k - 1];
            let mut kept = 0usize;
            for i in 0..earlier.end.len() {
                if !later.enter.contains(&earlier.end[i]) {
                    self.pending_bytes -= earlier.paths[i].bytes()
                        + earlier.path_settled[i].len() * std::mem::size_of::<SettledRun>();
                    continue;
                }
                if kept != i {
                    earlier.end[kept] = earlier.end[i];
                    earlier.enter[kept] = earlier.enter[i];
                    earlier.paths.swap(kept, i);
                    earlier.score_base[kept] = earlier.score_base[i];
                    earlier.path_settled.swap(kept, i);
                    earlier.path_enter[kept] = earlier.path_enter[i];
                }
                kept += 1;
            }
            earlier.end.truncate(kept);
            earlier.enter.truncate(kept);
            earlier.paths.truncate(kept);
            earlier.score_base.truncate(kept);
            earlier.path_settled.truncate(kept);
            earlier.path_enter.truncate(kept);
        }
        true
    }

    /// The path goes on from cell `below` at the end of the last segment:
    /// picks the segments' paths it takes, back to the first, and puts them
    /// after the segments' context in `p`. With `settled`, the rows of the
    /// cells settled are put there too: those each segment settled from its
    /// last columns, and, while the cells after a segment settle down to one
    /// cell at its last column (`enter` for the last segment), the cells its
    /// path settles from that cell. Settled follows the cells back one column
    /// at a time, so this finds what it would find from the commit's last
    /// columns had it kept the segments' columns (or fewer).
    fn resolve_segments(&mut self, below: PathCell, p: &mut Path, settled: Option<&mut Vec<i32>>, enter: PathCell) {
        let mut pick = vec![0usize; self.segments.len()];
        let order = self.pick_paths(self.segments.len(), below, &mut pick);
        self.check_forced_join(order);
        // The segments whose path's own settled cells hold
        let chain = self.chain_segments(enter);
        let last = self.segments.len() - 1;
        let len = self.segments[last].paths[pick[last]].length;
        self.picked_path(p, &pick, last, len);
        if let Some(settled) = settled {
            // By coordinate: element k of p is at p.coord + k
            settled.clear();
            settled.resize(p.seq.len(), -1);
            let mut put = |c: u64, row: i32| {
                if c >= p.coord && ((c - p.coord) as usize) < settled.len() {
                    settled[(c - p.coord) as usize] = row;
                }
            };
            for (k, g) in self.segments.iter().enumerate() {
                if g.settled.len() == g.seq.len() {
                    for (j, &r) in g.settled.iter().enumerate() {
                        if r >= 0 {
                            put(g.start + j as u64, r);
                        }
                    }
                }
                if chain[k] == pick[k] as i32 {
                    for r in &g.path_settled[pick[k]] {
                        for x in 0..r.length {
                            put(g.first(pick[k]) + (r.from + x) as u64, r.row);
                        }
                    }
                }
            }
        }
        self.drop_segments();
    }

    /// Picks the paths of segments `end - 1` down to 0: each the one the path
    /// after it, which enters from `cell`, goes on in. Returns the order the
    /// first one enters from.
    fn pick_paths(&mut self, end: usize, cell: PathCell, pick: &mut [usize]) -> i32 {
        let mut cell = cell;
        for k in (0..end).rev() {
            let g = &self.segments[k];
            let mut i = g.path_ending_in(&cell);
            if i == g.end.len() {
                // Cannot happen when the segments are built as in add_segment
                // (reported at the end of the run); take the first.
                self.stats.unresolved += 1;
                i = 0;
            }
            pick[k] = i;
            cell = g.enter[i];
        }
        cell.order
    }

    /// The segments' context, then the paths `pick` of segments `0..=last`,
    /// of the last only its first `len` columns. Each path begins right after
    /// the one before ends (it enters from that one's last cell), so the
    /// columns follow each other; their symbols are the segments', by
    /// coordinate.
    fn picked_path(&self, p: &mut Path, pick: &[usize], last: usize, len: usize) {
        *p = self.segment_context.clone();
        for k in 0..=last {
            let g = &self.segments[k];
            let i = pick[k];
            let n = if k < last { g.paths[i].length } else { len };
            let mut score = Vec::with_capacity(n);
            g.expand_path(self.model, i, n, Some(&mut p.trace), Some(&mut score));
            p.score.extend(score.iter().map(|&v| g.score_base[i] + score_bits(v as i64)));
        }
        let mut k = 0;
        while k <= last && p.seq.len() < p.trace.len() {
            p.seq.extend_from_slice(&self.segments[k].seq);
            k += 1;
        }
        p.seq.resize(p.trace.len(), 0);
    }

    fn drop_segments(&mut self) {
        self.segments.clear();
        self.segment_context = Path::default();
        self.pending_bytes = 0;
    }

    /// From the last segment back, the path of each that the cells after it
    /// settle into: the one that ends in cell `enter` for the last segment,
    /// then the one that ends in the cell the path of each settles to before
    /// its first column. -1 from the first segment where there is none.
    fn chain_segments(&self, enter: PathCell) -> Vec<i32> {
        let mut enter = enter;
        let mut chain = vec![-1i32; self.segments.len()];
        for k in (0..self.segments.len()).rev() {
            let g = &self.segments[k];
            if enter.order >= 0 {
                let i = g.path_ending_in(&enter);
                if i < g.end.len() {
                    chain[k] = i as i32;
                }
            }
            // A cell once settled stays settled: what the segment's own last
            // columns settled when it was kept holds too.
            if chain[k] >= 0 && g.path_enter[chain[k] as usize] >= 0 {
                let i = chain[k] as usize;
                enter = PathCell { coord: g.enter[i].coord, order: g.path_enter[i] };
            } else {
                enter = PathCell { coord: g.start.wrapping_sub(1), order: g.enter_settled };
            }
        }
        chain
    }

    /// Appends to `settled`, for columns `from..=to`, the row of each cell
    /// this stream settles from its last columns ([`UMatrix::settled`]), or
    /// with `seed` from the cell of that order in column `to` alone, -1
    /// elsewhere. Returns the order of the cell it settles in column
    /// `from - 1`, -1 if none.
    fn append_settled(&mut self, settled: &mut Vec<i32>, from: usize, to: usize, seed: i32) -> i32 {
        let mut all = Vec::new();
        let low = if from > 1 { from - 1 } else { from };
        let m = &mut self.model.matrix;
        let last = if seed >= 0 { to } else { m.previous_column_index };
        m.settled(last, low, self.settings.show_deltas, &mut all, seed);
        for x in from..=to {
            let k = x - low;
            settled.push(if k < all.len() && all[k] >= 0 { m.match_rows[all[k] as usize] as i32 } else { -1 });
        }
        if low < from && !all.is_empty() {
            all[0]
        } else {
            -1
        }
    }

    fn queue_extract(&mut self, mut job: ExtractJob) {
        job.name = self.buf.sequence_name.clone();
        job.seq_id = self.buf.seq_id;
        let queued = {
            let mut q = lock(&self.shared.queue);
            if q.provisional {
                q.raw_jobs.push(job.clone());
            }
            q.extract_queue.push_back(job);
            q.extract_queue.len()
        };
        if queued > Self::EXTRACT_MAX_QUEUED {
            self.shared.drain_extraction();
        } else if !self.model.team.as_ref().is_some_and(|t| t.post(self.extract_task.clone())) {
            self.shared.run_extraction();
        }
    }

    /// Drops the columns before `cut - keep`. Column `cut + 1` is the next to
    /// commit. A path cut inside an indel goes back at most
    /// `max_traceback_jump() + 2` columns before `cut`, fewer than `keep`:
    /// its columns stay.
    fn shift(&mut self, cut: usize) {
        // Even, because the full columns are kept by parity.
        let mut shift = cut.saturating_sub(self.keep);
        shift &= !1usize;
        if shift > 0 {
            // Keep the scores near zero: the background score falls every
            // column.
            let adjustment = -self.model.matrix.history_at(shift, 0);
            self.buf.seq.copy_within(shift..self.n, 0);
            self.model.matrix.shift_columns(shift, adjustment);
            self.offset -= adjustment as i64;
            self.n -= shift;
            self.base += shift as u64;
        }
        self.scan_from = cut + 1 - shift;
        self.model.reanchor_indel_cells(&self.buf);
        self.since_anchor = 0;
    }

    /*** Stitching overlapping streams (StreamScheduler) ***/

    // A stream that started later (at a cold start) scores each cell as one
    // that came from further back plus an offset, but the offset is the
    // cell's own (where the best path into it came from), not one per
    // period. So a stream that goes on into the next chunk stitches to it
    // only at a cell, past that chunk's warm-up, that both streams settle:
    // every path of each from its later columns goes through it, and so does
    // every cell such a path's scores and pointers come from
    // (UMatrix::settled). Then the best path of either into any later cell
    // that matters goes through the cell, after it the two are the same path
    // with the same pointers, and its scores differ by the cell's offset:
    // this stream's best path into the cell, the other's out of it.
    // Survivors (where every traceback path goes through) is not enough: an
    // indel's score is a window sum from the column after the one trace_from
    // goes on from, so a path can take its score from before the cell, where
    // the later stream's scores still carry its cold start.

    /// The first coordinate `settled_cell` can return for `from`: the
    /// columns not committed (those of the pending segments too) at or after
    /// `from`.
    pub fn settle_from(&self, from: u64) -> u64 {
        let earliest = if self.segments.is_empty() {
            self.base + self.scan_from as u64 - 1
        } else {
            self.segment_context.coord + self.segment_context.seq.len() as u64
        };
        from.max(earliest)
    }

    /// The latest cell at or after coordinate `first`, in the columns not
    /// committed, that this stream settles from its last columns and whose
    /// row is `rows[coord - first]` (another stream's `committed_settled`):
    /// its coordinate, row and true score; `None` if there is none. In a
    /// pending segment the cells are those it settled when it was kept, and
    /// those of the path that the cells after it settle into (as
    /// `resolve_segments`).
    pub fn settled_cell(&mut self, first: u64, rows: &[i32]) -> Option<(u64, i32, f64)> {
        let wanted = |c: u64, r: i32| c >= first && ((c - first) as usize) < rows.len() && rows[(c - first) as usize] == r;
        self.settled_segment = self.segments.len();
        // The uncommitted columns (and the column before them, for the
        // segments)
        let uncommitted = self.base + self.scan_from as u64 - 1;
        let in_segments = !self.segments.is_empty() && first < uncommitted;
        let low = if in_segments {
            self.scan_from - 1
        } else if first > uncommitted {
            (first - self.base + 1) as usize
        } else {
            self.scan_from
        };
        let mut all = Vec::new();
        let last = self.model.matrix.previous_column_index;
        self.model.matrix.settled(last, low, self.settings.show_deltas, &mut all, -1);
        for k in (0..all.len()).rev() {
            let x = low + k;
            if x < self.scan_from {
                break;
            }
            if all[k] < 0 {
                continue;
            }
            let r = self.model.matrix.match_rows[all[k] as usize] as i32;
            let c = self.base + x as u64 - 1;
            if wanted(c, r) {
                let score = score_bits(self.model.matrix.score_at(x, r as usize) as i64 + self.offset);
                return Some((c, r, score));
            }
        }
        if !in_segments || all.is_empty() {
            return None;
        }
        // The pending segments, latest first: the cells settled from the
        // last columns when the segment was kept, and those of the path the
        // cells after it settle into (in the segment's own columns: a path
        // that begins before them is inside an indel there)
        let chain = self.chain_segments(PathCell { coord: uncommitted.wrapping_sub(1), order: all[0] });
        for k in (0..self.segments.len()).rev() {
            let g = &self.segments[k];
            let start = g.start;
            // The path each cell is on: chain[k] for the cells it settles;
            // any path for those settled from the last columns, which every
            // path goes through (another path's trace may only label an indel
            // column with the row)
            let mut settled = vec![-1i32; g.seq.len()];
            let mut path = vec![-1i32; g.seq.len()];
            if g.settled.len() == g.seq.len() {
                settled.copy_from_slice(&g.settled);
            }
            if chain[k] >= 0 {
                let ci = chain[k] as usize;
                for r in &g.path_settled[ci] {
                    for x in 0..r.length {
                        let at = g.first(ci) + (r.from + x) as u64;
                        if at < start || (at - start) as usize >= settled.len() {
                            continue;
                        }
                        settled[(at - start) as usize] = r.row;
                        path[(at - start) as usize] = chain[k];
                    }
                }
            }
            for j in (0..settled.len()).rev() {
                let c = start + j as u64;
                if c < first {
                    return None;
                }
                if settled[j] < 0 || !wanted(c, settled[j]) {
                    continue;
                }
                let i = if path[j] >= 0 { path[j] as usize } else { 0 };
                // (every path has the columns of a cell they all go through)
                let x = (c - g.first(i)) as usize;
                let score = g.score_base[i] + score_bits(g.path_score_at(self.model, i, x) as i64);
                let row = settled[j];
                self.settled_segment = k;
                self.settled_path = i;
                return Some((c, row, score));
            }
        }
        None
    }

    /// Ends this stream at that cell: commits its path up to it. The stitch
    /// (the last column that is this stream's; the column before when the
    /// cell is a repeat's first) and its row. `None` if the cell is not in
    /// the columns not committed.
    pub fn stitch_at(&mut self, cut_coord: u64, cut_row: i32) -> Option<(u64, i32)> {
        if cut_coord >= self.base + self.scan_from as u64 - 1 {
            let col = (cut_coord - self.base + 1) as usize;
            if col > self.model.matrix.previous_column_index {
                return None;
            }
            let s = self.commit_path(col, cut_row, col, false);
            return Some((self.base + s as u64 - 1, self.model.matrix.traceback[s]));
        }
        // In a segment: the path into the cell is the one settled_cell found
        // it on, and the paths of the segments before that it goes on in.
        let at = self.settled_segment;
        if at >= self.segments.len() {
            return None;
        }
        let g = &self.segments[at];
        // (the cell settled_cell found, in its segment's own columns)
        let start = g.start;
        if cut_coord < start || (cut_coord - start) as usize >= g.seq.len() {
            return None;
        }
        let sp = self.settled_path;
        let j = (cut_coord - g.first(sp)) as usize;
        if g.paths[sp].row(j) != cut_row {
            return None;
        }
        let enter = g.enter[sp];
        let mut pick = vec![0usize; at + 1];
        pick[at] = sp;
        let order = self.pick_paths(at, enter, &mut pick);
        self.check_forced_join(order);
        let mut p = Path::default();
        self.picked_path(&mut p, &pick, at, j + 1);
        // As commit_path: not in the first column of a repeat
        let mut last = p.seq.len() - 1;
        if last > p.context_length && p.trace[last] != 0 && p.trace[last - 1] == 0 {
            p.seq.pop();
            p.trace.pop();
            p.score.pop();
            last -= 1;
        }
        let stitch = p.coord + last as u64;
        let stitch_row = p.trace[last];
        self.drop_segments();
        self.queue_extract(ExtractJob { path: p, ..ExtractJob::default() });
        Some((stitch, stitch_row))
    }

    /// The repeats of a stream whose start is not known yet are extracted as
    /// the commits come, as if it were (`begin_provisional`), and each
    /// commit's path is kept, with where extraction stood after it. Once the
    /// start is known (`settle`), with a stitch (`trim`) only the columns
    /// after it are this stream's: they are extracted again from there until
    /// extraction stands where it did (nothing then differs), and the rest is
    /// kept. A repeat open at the stitch (`open_at_stitch`) starts in the
    /// stream before, so its columns here are kept apart (the head) for the
    /// two to be joined (see [`Ends`], `build_repeats`).
    pub fn begin_provisional(&mut self) {
        lock(&self.shared.queue).provisional = true;
    }

    pub fn settle(&mut self, trim: bool, stitch: u64, open_at_stitch: bool) {
        self.shared.drain_extraction();
        let (raw, mk) = {
            let mut q = lock(&self.shared.queue);
            q.provisional = false;
            (std::mem::take(&mut q.raw_jobs), std::mem::take(&mut q.marks))
        };
        // A mark is pushed for every job extracted while provisional, and
        // begin_provisional comes right after begin, which drains
        debug_assert_eq!(raw.len(), mk.len());
        if !trim {
            return; // the commits were extracted as they are
        }
        let shared = self.shared.clone();
        let mut ext = lock(&shared.ext);
        // What extraction from this stream's own start found
        let mut early = std::mem::take(&mut ext.done);
        let early_open = ext.open;
        let early_open_path = std::mem::take(&mut ext.open_path);
        // Again from the stitch, until extraction stands where it did
        ext.open = false;
        ext.trim_pending = true;
        ext.trim_after = stitch;
        ext.head_mode = false;
        ext.had_head = false;
        ext.head_closed = false;
        ext.head = Path::default();
        if open_at_stitch {
            // The repeat open at the stitch goes on here: its columns from
            // the stitch on are the head.
            ext.head_mode = true;
            ext.had_head = true;
            ext.open = true;
            ext.open_path.coord = stitch + 1;
        }
        let mut same = raw.len();
        for (i, mut job) in raw.into_iter().enumerate() {
            shared.process_job(&mut ext, &mut job);
            if ext.trim_pending || ext.head_mode {
                continue;
            }
            let Some(m) = mk.get(i) else { continue };
            if ext.open == m.open
                && (!ext.open || (ext.open_path.coord == m.open_coord && ext.open_path.seq.len() == m.open_length))
            {
                same = i;
                break;
            }
        }
        if same < mk.len() {
            // After commit `same` extraction stands where the provisional
            // one did: keep the repeats that one found after it, and its open
            // repeat.
            let later = early.split_off(mk[same].done.min(early.len()));
            ext.done.extend(later);
            ext.open = early_open;
            ext.open_path = early_open_path;
        }
        ext.trim_pending = false;
    }

    /// What is left at the ends after the last commit (after
    /// `take_repeats`).
    pub fn take_ends(&mut self) -> Ends {
        self.shared.drain_extraction();
        let mut ext = lock(&self.shared.ext);
        let mut e = Ends { had_head: ext.had_head, ..Ends::default() };
        if ext.head_mode {
            // The repeat did not end here: all of it so far is the head
            e.head = std::mem::take(&mut ext.open_path);
            e.head_closed = false;
        } else {
            e.head = std::mem::take(&mut ext.head);
            e.head_closed = ext.head_closed;
            if ext.open {
                e.tail_open = true;
                e.tail = std::mem::take(&mut ext.open_path);
            }
        }
        ext.open = false;
        ext.head_mode = false;
        ext.had_head = false;
        ext.head_closed = false;
        ext.open_path = Path::default();
        ext.head = Path::default();
        e
    }

    /// Builds the repeats of a repeat's path that runs over several streams.
    pub fn build_repeats(&mut self, p: &Path, out: &mut Vec<Box<RepeatRegion>>) {
        let shared = self.shared.clone();
        let pw = shared.path_window(p, &self.buf.sequence_name, self.buf.seq_id);
        let mut ext = lock(&shared.ext);
        let mut pos = p.context_length as i32 + 1;
        while let Some(mut r) = get_next_repeat(&pw.window, &pw.view, &mut pos) {
            process_repeat(&shared.settings, &mut ext.splitter, &mut r, &pw.window, &pw.view);
            out.push(r);
        }
    }

    /// (after `end`: the repeats of every commit have been extracted)
    pub fn stats(&self) -> StreamStats {
        let mut s = self.stats.clone();
        s.long_repeats += self.shared.extracted_long.load(Ordering::Acquire);
        s.walk_columns += self.walk_columns;
        s
    }
}

impl Drop for SequenceStream<'_> {
    fn drop(&mut self) {
        // A posted extraction nobody took would keep this stream's state
        if let Some(t) = &self.model.team {
            t.forget(&self.extract_task);
        }
        self.shared.drain_extraction();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::symbol::symbol_for_char;

    /// Random sequence with noisy tandem arrays, some much longer than the
    /// smallest buffer.
    fn sequence(len: usize, seed: u64) -> Vec<Symbol> {
        let mut x = seed;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let bases = b"ACGT";
        let mut out = Vec::new();
        while out.len() < len {
            let n = next() % 600;
            for _ in 0..n {
                out.push(bases[(next() % 4) as usize]);
            }
            let unit_len = 1 + (next() % 40) as usize;
            let unit: Vec<u8> = (0..unit_len).map(|_| bases[(next() % 4) as usize]).collect();
            let copies = 2 + next() % if next() % 5 == 0 { 400 } else { 20 };
            for _ in 0..copies {
                for &b in &unit {
                    match next() % 30 {
                        0 => {}
                        1 => {
                            out.push(b);
                            out.push(bases[(next() % 4) as usize]);
                        }
                        2 => out.push(bases[(next() % 4) as usize]),
                        _ => out.push(b),
                    }
                }
            }
        }
        out.truncate(len);
        out.iter().map(|&c| symbol_for_char(c)).collect()
    }

    fn model(settings: &Settings, buffer: usize) -> UModel {
        let mut m = UModel::new(
            settings.max_period as i32 + 1,
            settings.max_insert as i32,
            settings.max_delete as i32,
            buffer as i32 + 3,
        );
        m.period_decay = settings.period_decay;
        m.set_match_probabilities(settings.match_probability);
        m.set_atcg_probabilities(settings.a_freq, settings.t_freq, settings.c_freq, settings.g_freq);
        m.tp_zero_to_match = settings.transition_nr;
        m.tp_match_to_zero = settings.transition_rn;
        m.tp_match_to_insertion = settings.transition_ri;
        m.tp_match_to_deletion = settings.transition_rd;
        m.tp_consecutive_insertion = settings.transition_ii;
        m.tp_consecutive_deletion = settings.transition_dd;
        m.calculate_scores();
        m
    }

    /// The repeats of one stream over `seq`, fed in pieces of `piece`.
    fn repeats(settings: &Arc<Settings>, buffer: usize, seq: &[Symbol], piece: usize) -> (Vec<(u64, u64, i32, f32)>, StreamStats) {
        let mut m = model(settings, buffer);
        let mut stream = SequenceStream::new(&mut m, settings.clone());
        stream.begin("s", 1, 0);
        for p in seq.chunks(piece) {
            stream.feed(p);
        }
        stream.end();
        let mut out = Vec::new();
        stream.take_repeats(&mut out);
        let stats = stream.stats();
        (out.iter().map(|r| (r.sequence_start, r.repeat_length, r.repeat_period, r.region_score)).collect(), stats)
    }

    /// A stream with the smallest buffer (a commit every few hundred
    /// columns, repeats kept open over many of them, paths kept as segments)
    /// finds the repeats of one with a buffer as long as the sequence, with
    /// the same scores, when no commit is forced. (With float scores, up to
    /// ULTRA 1.4.0, two repeats on the -p 45 -i 0 -d 0 sequence started 2 and
    /// 4 bases earlier with the small buffer.)
    #[test]
    fn the_buffer_changes_nothing_without_forced_commits() {
        for (p, ins, del) in [(20u64, 3u64, 3u64), (6, 10, 10), (45, 0, 0)] {
            let mut s = Settings::new();
            s.max_period = p;
            s.max_insert = ins;
            s.max_delete = del;
            s.run_without_reader = true;
            s.assign_settings().unwrap();
            let settings = Arc::new(s);
            let seq = sequence(60_000, p * 31 + ins);
            let small = settings.stream_min_buffer() as usize;
            let (want, _) = repeats(&settings, seq.len() + 10, &seq, 7_000);
            let (got, stats) = repeats(&settings, small, &seq, 1_000);
            assert_eq!(stats.forced_commits, 0, "-p {p}: {stats:?}");
            assert!(stats.commits > 20, "-p {p}: {stats:?}");
            assert_eq!(stats.unresolved, 0);
            assert_eq!(got, want, "-p {p}");
        }
    }

    #[test]
    fn model_bounds_match_the_matrix() {
        for (p, ins, del) in [(1, 0, 0), (2, 5, 5), (100, 10, 10), (37, 3, 0), (12, 0, 7)] {
            let m = UMatrix::new(p as i32 + 1, ins as i32, del as i32, 10);
            let b = stream_model_bounds(p, ins, del);
            assert_eq!(
                (b.min_previous, b.lookback, b.sequence_back),
                (m.steady.min_previous_column, m.steady.max_lookback, m.steady.max_sequence_back),
                "-p {p} -i {ins} -d {del}"
            );
        }
    }
}
