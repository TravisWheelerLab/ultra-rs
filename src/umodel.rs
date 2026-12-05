//! The ULTRA repeat model: transition and emission scores, and the column
//! recurrence that fills the [`UMatrix`]. Port of `umodel.hpp` /
//! `umodel.cpp`.
//!
//! Scores are integers in units of 1/1024 bit ([`Score`]): the
//! probabilities are floats, their logs are taken in double (as the C++'s
//! `log2` calls are) and rounded once, and every sum after that is exact.

use std::sync::atomic::{AtomicBool, AtomicI32, AtomicUsize, Ordering};
use std::sync::Arc;

use crate::column_team::{spin_pause, CachePadded, ColumnTeam};
use crate::error::UltraError;
use crate::sequence_window::SequenceWindow;
use crate::symbol::Symbol;
use crate::umatrix::{
    Cell, Score, UMatrix, CT_BACKGROUND, CT_DELETION, CT_INSERTION, CT_MATCH, NEG_INF, SCORE_SCALE,
    ZERO_PROBABILITY_BITS, MAX_SCORE_ABOVE, MAX_SCORE_BELOW,
};

/// C `log2(double)` applied to a float argument, as `umodel.cpp` does.
#[inline(always)]
fn log2d(x: f64) -> f64 {
    x.log2()
}

/// C++ `EmissionScore` body.
#[inline(always)]
fn emission_score(
    seq: &[Symbol],
    mscore: &[[Score; 5]; 5],
    bscore: &[Score; 5],
    index: i32,
    order: i32,
) -> Score {
    let s1 = seq[index as usize] as usize;
    let s2 = seq[(index - order) as usize] as usize;
    mscore[s2][s1] - bscore[s1]
}

/// C++ `PreviousEmissionScore` body. Like the C++, does not check that
/// `index - d - order >= 0` (here a negative index panics).
#[inline(always)]
fn previous_emission_score(
    seq: &[Symbol],
    mscore: &[[Score; 5]; 5],
    bscore: &[Score; 5],
    index: i32,
    order: i32,
    d: i32,
) -> Score {
    let p = index - d;
    let b = bscore[seq[p as usize] as usize];
    let v = mscore[seq[(p - order) as usize] as usize][seq[p as usize] as usize];
    v - b
}

/// `t * n`, for a transition score `t` taken `n` times (C++ `UModel::Times`).
#[inline(always)]
pub fn times(t: Score, n: i64) -> Score {
    (t as i64 * n) as Score
}

/// log2 of a probability (or ratio of probabilities) in score units: rounded
/// to the nearest unit, and a probability of 0 at [`ZERO_PROBABILITY_BITS`].
fn quantise(bits: f64) -> Score {
    // also -inf and NaN (0 / 0)
    let bits = if bits > ZERO_PROBABILITY_BITS { bits } else { ZERO_PROBABILITY_BITS };
    // C llround: halves away from zero, as f64::round
    (bits * SCORE_SCALE).round() as i64 as Score
}

/// Emission scores by sequence position for the steady-state column. Every
/// emission the column scores is `diff[seq[a]][seq[b]]` (`diff[x][y] =
/// mscore[x][y] - bscore[y]`) with one of the two symbols fixed for a whole
/// run of the other, so with ten arrays, `against(y)[a] = diff[seq[a]][y]`
/// and `from(x)[a] = diff[x][seq[a]]`, each run is a contiguous slice.
///
/// A position's values depend only on its symbol and on `diff`, so the
/// cache keeps the symbol each position was filled from. Before every
/// column, [`fill`](Self::fill) checks the positions the column will read
/// against the sequence as it is now and refills from the first one that
/// differs, then fills up to the current position (never ahead of it). The
/// cached values are therefore always those the general path would compute
/// from the live sequence, whatever the caller does between columns
/// (writing symbols as it goes, or a new window without
/// `restart_matrix`). Everything is refilled when `mscore` or `bscore`
/// changes.
#[derive(Debug, Clone, Default)]
pub struct PositionEmissions {
    /// The `mscore` and `bscore` the values were computed from.
    mscore_seen: [[Score; 5]; 5],
    bscore_seen: [Score; 5],
    diff: [[Score; 5]; 5],
    /// Positions `0..filled` hold values; `symbols[a]` is the symbol
    /// position `a` was filled from.
    filled: usize,
    symbols: Vec<Symbol>,
    stride: usize,
    values: Vec<Score>,
}

impl PositionEmissions {
    /// `diff[seq[a]][y]` for every filled position `a`.
    #[inline(always)]
    fn against(&self, y: Symbol) -> &[Score] {
        let k = y as usize;
        &self.values[k * self.stride..k * self.stride + self.filled]
    }

    /// `diff[x][seq[a]]` for every filled position `a`.
    #[inline(always)]
    fn from(&self, x: Symbol) -> &[Score] {
        let k = 5 + x as usize;
        &self.values[k * self.stride..k * self.stride + self.filled]
    }

    /// Makes positions `upto - back ..= upto` of `seq` hold the values for
    /// their current symbols and these `mscore` and `bscore`; `back` is how
    /// far back the column reads.
    fn fill(
        &mut self,
        seq: &[Symbol],
        upto: usize,
        back: usize,
        mscore: &[[Score; 5]; 5],
        bscore: &[Score; 5],
    ) {
        // mscore or bscore changed (this runs for every column)
        if *mscore != self.mscore_seen || *bscore != self.bscore_seen || self.values.is_empty() {
            self.mscore_seen = *mscore;
            self.bscore_seen = *bscore;
            self.filled = 0;
            // diff[x][y] = mscore[x][y] - bscore[y]: the emission score of
            // symbol y against x, as the general path computes it.
            for x in 0..5 {
                for y in 0..5 {
                    self.diff[x][y] = mscore[x][y] - bscore[y];
                }
            }
        }
        if seq.len() > self.stride {
            self.stride = seq.len();
            self.values = vec![0; 10 * self.stride];
            self.symbols = vec![0; self.stride];
            self.filled = 0;
        }
        // Positions the column reads that are already filled: keep those up
        // to the first whose symbol has changed.
        let lo = upto.saturating_sub(back);
        let checked_to = self.filled.min(upto + 1);
        if lo < checked_to && self.symbols[lo..checked_to] != seq[lo..checked_to] {
            let first = (lo..checked_to).find(|&a| self.symbols[a] != seq[a]).unwrap_or(checked_to);
            self.filled = first;
        }
        if self.filled > upto {
            return;
        }
        let diff = self.diff;
        let stride = self.stride;
        let from = self.filled;
        let to = upto + 1;
        let symbols = &seq[from..to];
        self.symbols[from..to].copy_from_slice(symbols);
        for y in 0..5 {
            let against = &mut self.values[y * stride + from..y * stride + to];
            for (v, &s) in against.iter_mut().zip(symbols) {
                *v = diff[s as usize][y];
            }
        }
        for x in 0..5 {
            let k = 5 + x;
            let by = &mut self.values[k * stride + from..k * stride + to];
            for (v, &s) in by.iter_mut().zip(symbols) {
                *v = diff[x][s as usize];
            }
        }
        self.filled = to;
    }
}

/// The current column (written) and the previous column (read) of the
/// matrix, every row, plus the background and match rows of every column.
struct ColumnSplit<'a> {
    p: &'a [Score],
    c: &'a mut [Score],
    history: &'a [Score],
    desc: &'a [Cell],
    history_stride: usize,
    cur: usize,
    length: usize,
}

impl<'a> ColumnSplit<'a> {
    /// `full` is `UMatrix::full_columns`; the previous column is `cur - 1`.
    fn new(
        full: &'a mut [Score],
        history: &'a [Score],
        desc: &'a [Cell],
        cur: usize,
        history_stride: usize,
        length: usize,
    ) -> Self {
        let cpc = desc.len();
        let (slot0, slot1) = full.split_at_mut(cpc);
        let (c, p) = if cur & 1 == 0 { (slot0, &*slot1) } else { (slot1, &*slot0) };
        ColumnSplit { p, c, history, desc, history_stride, cur, length }
    }

    /// C++ `UMatrix::PreviousScore`, reading the current column live.
    /// `row` is the background row or a match row.
    #[inline(always)]
    fn previous_score(&self, row: i32, d: i32) -> Score {
        let mut s = NEG_INF;
        if (d as i64 as u64) < self.length as u64 {
            let col = self.cur - d as usize;
            let row = row as usize;
            s = if col == self.cur {
                self.c[row]
            } else {
                let cell = self.desc[row];
                debug_assert!(cell.cell_type == CT_MATCH || cell.cell_type == CT_BACKGROUND);
                self.history[cell.order as usize * self.history_stride + col]
            };
        }
        s
    }
}

/// `LANES` consecutive elements of `s` from `start`, as an array.
#[inline(always)]
fn block<T: Copy + Default>(s: &[T], start: usize) -> [T; LANES] {
    let mut a = [T::default(); LANES];
    a.copy_from_slice(&s[start..start + LANES]);
    a
}

/// Cells per block in the steady column's indel loops.
const LANES: usize = 4;

/// Whether a model with these indel counts fills its steady columns with
/// the blocked kernel, which also keeps [`POSITION_EMISSION_ARRAYS`] floats
/// per window position.
pub fn uses_blocked_kernel(max_insertions: usize, max_deletions: usize) -> bool {
    max_insertions / LANES + max_deletions / LANES >= 2
}

/// Floats per window position that the blocked kernel keeps (see
/// `PositionEmissions`).
pub const POSITION_EMISSION_ARRAYS: u64 = 10;

/// Updates `best` / `best_from` with the exits of consecutive rows
/// `first_row..` as the general path does, one at a time, keeping the first
/// strictly greater. The first loop tests whether any exit is above `best`,
/// and only then does the second loop run, so the result is the same. The
/// test compares each exit with `best` and does not take the block's
/// maximum: `Score::max` has to allow for NaN, and with it the compiler did
/// not compare the block as one vector, which made the kernel measurably
/// slower.
#[inline(always)]
fn take_exits(exit: &[Score], best: &mut Score, best_from: &mut i32, first_row: usize) {
    let mut m = exit[0];
    for &e in &exit[1..] {
        m = m.max(e);
    }
    if m > *best {
        for (l, &e) in exit.iter().enumerate() {
            if e > *best {
                *best = e;
                *best_from = (first_row + l) as i32;
            }
        }
    }
}

/// Raw pointers into a model's matrix and per-order scratch, from which the
/// steady kernels build the slices of a range of orders. The slices of two
/// ranges never overlap (each order's rows, history row, traceback entry and
/// scratch are its own), so the threads of a team can each fill a range of
/// the same column at once (see `UModel::calculate_columns`). The
/// background row, which every order raises, is passed in and out as a
/// running maximum instead.
#[derive(Clone, Copy)]
struct ColumnPtrs {
    full: *mut Score,
    cpc: usize,
    history: *mut Score,
    stride: usize,
    tb: *mut i32,
    tbr: usize,
    match_rows: *const usize,
    max_period: usize,
    best: *mut Score,
    best_from: *mut i32,
    es: *mut Score,
}

// Only used to build disjoint slices (see above).
unsafe impl Send for ColumnPtrs {}
unsafe impl Sync for ColumnPtrs {}

/// The constants of the steady kernels.
#[derive(Clone, Copy)]
struct KernelParams {
    t_bg_bg: Score,
    t_ma_bg: Score,
    t_bg_ma: Score,
    t_ma_ma: Score,
    t_in_ma: Score,
    t_de_ma: Score,
    decay_score: Score,
    decay_offset_score: Score,
    immediate: bool,
    max_ins: usize,
    max_del: usize,
    blocked: bool,
    /// diff[x][y] = mscore[x][y] - bscore[y]: the emission score of symbol
    /// y against x, the same float as the general path computes.
    diff: [[Score; 5]; 5],
}

/// The slices of orders `o_from..=o_to` of column `cur`.
struct OrderSlices<'a> {
    o_from: usize,
    /// First row of the range: rows `r0..` of the current and the previous
    /// column are `c[0..]` and `p[0..]`.
    r0: usize,
    c: &'a mut [Score],
    p: &'a [Score],
    /// The previous column's background row (with immediate transitions;
    /// 0 otherwise).
    p0: Score,
    /// History rows `o_from..=o_to` (order `o` of column `col` at
    /// `(o - o_from) * stride + col`).
    h: &'a mut [Score],
    /// The background row's history, up to the last column the range reads.
    bg_row: &'a [Score],
    /// Traceback entries `o_from..=o_to` of column `cur`.
    ct: &'a mut [i32],
    best: &'a mut [Score],
    best_from: &'a mut [i32],
    es: &'a mut [Score],
    match_rows: &'a [usize],
}

impl ColumnPtrs {
    /// # Safety
    /// The pointers must be valid for the model's matrix and scratch (sized
    /// for every order), and no other live reference may overlap the slices
    /// of these orders (or the background row up to column
    /// `cur - max(o_from, 2) + 1`).
    unsafe fn slices<'a>(&self, cur: usize, o_from: usize, o_to: usize, immediate: bool) -> OrderSlices<'a> {
        let match_rows = std::slice::from_raw_parts(self.match_rows, self.max_period);
        let r0 = match_rows[o_from];
        let r1 = if o_to + 1 < self.max_period { match_rows[o_to + 1] } else { self.cpc };
        let cur_slot = (cur & 1) * self.cpc;
        let prev_slot = ((cur - 1) & 1) * self.cpc;
        let n = o_to + 1 - o_from;
        let lo2 = o_from.max(2);
        OrderSlices {
            o_from,
            r0,
            c: std::slice::from_raw_parts_mut(self.full.add(cur_slot + r0), r1 - r0),
            p: std::slice::from_raw_parts(self.full.add(prev_slot + r0), r1 - r0),
            // Only read when used: without immediate transitions a block may
            // run ahead of the column whose background row another thread
            // is writing.
            p0: if immediate { *self.full.add(prev_slot) } else { 0 },
            h: std::slice::from_raw_parts_mut(self.history.add(o_from * self.stride), n * self.stride),
            bg_row: if o_to >= 2 { std::slice::from_raw_parts(self.history, cur + 2 - lo2) } else { &[] },
            ct: std::slice::from_raw_parts_mut(self.tb.add(cur * self.tbr + o_from), n),
            best: std::slice::from_raw_parts_mut(self.best.add(o_from), n),
            best_from: std::slice::from_raw_parts_mut(self.best_from.add(o_from), n),
            es: std::slice::from_raw_parts_mut(self.es.add(o_from), n),
            match_rows,
        }
    }
}

/// Orders `o_from..=o_to` of the steady column `cur` (position `i`), except
/// its background row: `bg` (from row `bg_from`) is the running maximum of
/// the exits to it, which these orders raise. The blocked kernel, or the
/// fused scalar one for models with few indel cells per order.
///
/// # Safety
/// As [`ColumnPtrs::slices`]; with the blocked kernel, `pe` must hold the
/// positions the column reads.
#[allow(clippy::too_many_arguments)]
unsafe fn steady_orders(
    ptrs: &ColumnPtrs,
    kp: &KernelParams,
    pe: &PositionEmissions,
    seq: &[Symbol],
    i: usize,
    cur: usize,
    o_from: usize,
    o_to: usize,
    bg: &mut Score,
    bg_from: &mut i32,
) {
    if o_from > o_to {
        return;
    }
    let mut s = ptrs.slices(cur, o_from, o_to, kp.immediate);
    if kp.blocked {
        steady_orders_blocked(&mut s, kp, pe, seq, i, cur, o_to, bg, bg_from);
    } else {
        steady_orders_fused(&mut s, kp, seq, i, cur, o_to, bg, bg_from);
    }
}

/// [`steady_orders_blocked`] for models with few indel cells per order (see
/// `use_blocked_kernel`): one pass over the orders, scalar, which is faster
/// when the orders have fewer than two full blocks. The same operations in
/// the same order, so the same result.
#[allow(clippy::too_many_arguments)]
fn steady_orders_fused(
    s: &mut OrderSlices,
    kp: &KernelParams,
    seq: &[Symbol],
    i: usize,
    cur: usize,
    o_to: usize,
    bg: &mut Score,
    bg_from: &mut i32,
) {
    let stride = s.h.len() / (o_to + 1 - s.o_from);
    let o_from = s.o_from;
    let diff = &kp.diff;
    let s_i = seq[i] as usize;
    let emit = |q: usize| -> Score { diff[seq[i - q] as usize][s_i] };

    let mut r = s.match_rows[o_from];
    for o in o_from..=o_to {
        let order = o as Score;
        let lr = r - s.r0;
        let ho = (o - o_from) * stride;

        // The match row: first its exit to the background row.
        let mut score = s.p[lr] + kp.t_ma_bg;
        score += times(kp.decay_score, o as i64);
        score += kp.decay_offset_score;
        if score > *bg {
            *bg = score;
            *bg_from = r as i32;
        }

        let zscore = if kp.immediate {
            s.p0
        } else {
            // Order 1 reads the current column's background row live.
            let z = if o == 1 { *bg } else { s.bg_row[cur - (o - 1)] };
            z + kp.t_bg_bg * order
        };
        let es = emit(o);
        let mut best = zscore + kp.t_bg_ma + es;
        let mut best_from = 0i32;
        let stay = s.p[lr] + kp.t_ma_ma + es;
        if stay > best {
            best = stay;
            best_from = r as i32;
        }

        let n_ins = kp.max_ins.min(o - 1);
        let n_del = kp.max_del.min(o - 1);

        // The order's rows, its history row and the emission tables it
        // reads, as slices and arrays of their own: fewer values live across
        // the loops (the scores share the general registers with the
        // indexes), and fewer bounds checks. The scores are exact integers,
        // so sums taken in another order are the same.
        let rows = lr..lr + 1 + n_ins + n_del;
        let p_o = &s.p[rows.clone()];
        let c_o = &mut s.c[rows];
        let h_o = &s.h[ho..ho + stride];
        // emit(q) = col_i[seq[i - q]]; against the symbols o and 2o back,
        // col_o[x] = diff[x][seq[i - o]], row_o[y] = diff[seq[i - o]][y],
        // row_2o[y] = diff[seq[i - 2o]][y]
        let col = |y: usize| -> [Score; 5] { std::array::from_fn(|x| diff[x][y]) };
        let col_i = col(s_i);
        let col_o = col(seq[i - o] as usize);
        let at = |q: usize| seq[q] as usize;

        // This order's match score o and o + 1 columns back. Insertion k
        // reads it o + k and o + k + 1 columns back, so each iteration loads
        // one new value and reuses the previous one.
        let parent_o = h_o[cur - o];
        let parent_o1 = h_o[cur - o - 1];
        let mut nearer = parent_o1;
        let exit_in = kp.t_in_ma + es;
        for k in 1..=n_ins {
            let per = o + k;
            let pr = p_o[k];
            let exit = pr + exit_in;
            if exit > best {
                best = exit;
                best_from = (r + k) as i32;
            }
            let further = h_o[cur - (per + 1)];
            // emit_back(per, o) and emit(per)
            c_o[k] = pr - further + nearer - col_o[at(i - o - per)] + col_i[at(i - per)];
            nearer = further;
        }

        if n_del > 0 {
            let row_o = diff[seq[i - o] as usize];
            let row_2o = diff[seq[i - 2 * o] as usize];
            let exit_de = kp.t_de_ma + es;
            let anchor = parent_o - parent_o1;
            for k in 1..=n_del {
                let pr = p_o[n_ins + k];
                let exit = pr + exit_de;
                if exit > best {
                    best = exit;
                    best_from = (r + n_ins + k) as i32;
                }
                // emit_back(o - k, o), emit_back(o - k, k),
                // emit_back(2o - k, k) and emit(2o - k)
                let back = at(i - 2 * o + k);
                let sk = at(i - k);
                c_o[n_ins + k] = pr + anchor - col_o[back] + row_o[sk] - row_2o[sk] + col_i[back];
            }
        }

        s.c[lr] = best;
        s.h[ho + cur] = best;
        s.ct[o - o_from] = best_from;
        r += 1 + n_ins + n_del;
    }
}

/// The steady-state column for orders `o_from..=o_to` with the blocked
/// kernel. The rows are walked in layout order (match row of order `o`, then
/// its insertions, then its deletions) without looking up each cell's
/// description, and the look-back columns are addressed directly. Every cell
/// does the same floating-point operations in the same order as the general
/// path, and the max into a parent row keeps the first strictly greater
/// score, so the result is identical.
#[allow(clippy::too_many_arguments)]
fn steady_orders_blocked(
    s: &mut OrderSlices,
    kp: &KernelParams,
    pe: &PositionEmissions,
    seq: &[Symbol],
    i: usize,
    cur: usize,
    o_to: usize,
    bg: &mut Score,
    bg_from: &mut i32,
) {
    debug_assert!(pe.filled > i);
    let o_from = s.o_from;
    let stride = s.h.len() / (o_to + 1 - o_from);
    // Emissions by position (see PositionEmissions): against(y)[a] is
    // diff[seq[a]][y] and from(x)[a] is diff[x][seq[a]], the same floats as
    // the general path computes.
    let against = |y: Symbol| pe.against(y);
    // emission_score(i, q) = diff[seq[i - q]][seq[i]].
    let emit_i = against(seq[i]);

    // Pass 1: every order's match row, from the background row and from
    // itself, and its exit to the background row, in order.
    for o in o_from..=o_to {
        let r = s.match_rows[o];
        let lr = r - s.r0;
        let order = o as Score;
        let mut score = s.p[lr] + kp.t_ma_bg;
        score += times(kp.decay_score, o as i64);
        score += kp.decay_offset_score;
        if score > *bg {
            *bg = score;
            *bg_from = r as i32;
        }

        let zscore = if kp.immediate {
            s.p0
        } else {
            // Order 1 reads the current column's background row live.
            let z = if o == 1 { *bg } else { s.bg_row[cur - (o - 1)] };
            z + kp.t_bg_bg * order
        };
        let es = emit_i[i - o];
        let mut b = zscore + kp.t_bg_ma + es;
        let mut from = 0i32;
        let stay = s.p[lr] + kp.t_ma_ma + es;
        if stay > b {
            b = stay;
            from = r as i32;
        }
        s.best[o - o_from] = b;
        s.best_from[o - o_from] = from;
        s.es[o - o_from] = es;
    }

    // Pass 2: the insertion and deletion rows, whose exits can still raise
    // their match row (after its own scores, as in the general path). Order
    // 1 has none.
    if kp.max_ins + kp.max_del > 0 {
        let indels = SteadyOrder { seq, i, cur, t_in_ma: kp.t_in_ma, t_de_ma: kp.t_de_ma, pe };
        for o in o_from.max(2)..=o_to {
            let n_ins = kp.max_ins.min(o - 1);
            let n_del = kp.max_del.min(o - 1);
            let r = s.match_rows[o];
            let lr = r - s.r0;
            let x = o - o_from;
            let es = s.es[x];
            let rows = lr..lr + 1 + n_ins + n_del;
            let c_o = &mut s.c[rows.clone()];
            let p_o = &s.p[rows];
            let h_o = &s.h[x * stride..(x + 1) * stride];
            if n_ins >= LANES || n_del >= LANES {
                (s.best[x], s.best_from[x]) =
                    indels.fill(c_o, p_o, h_o, o, r, n_ins, n_del, es, s.best[x], s.best_from[x]);
                continue;
            }
            // Fewer cells than a block: one at a time, inline.
            let at_o = against(seq[i - o]);
            let mut b = s.best[x];
            let mut from_row = s.best_from[x];
            for k in 1..=n_ins {
                let pr = p_o[k];
                let exit = pr + kp.t_in_ma + es;
                if exit > b {
                    b = exit;
                    from_row = (r + k) as i32;
                }
                let mut v = pr;
                v -= h_o[cur - o - k - 1];
                v += h_o[cur - o - k];
                v -= at_o[i - 2 * o - k];
                v += emit_i[i - o - k];
                c_o[k] = v;
            }
            if n_del > 0 {
                let parent_o = h_o[cur - o];
                let parent_o1 = h_o[cur - o - 1];
                let by_o = pe.from(seq[i - o]);
                let by_2o = pe.from(seq[i - 2 * o]);
                for k in 1..=n_del {
                    let row = n_ins + k;
                    let pr = p_o[row];
                    let exit = pr + kp.t_de_ma + es;
                    if exit > b {
                        b = exit;
                        from_row = (r + row) as i32;
                    }
                    let mut v = pr;
                    v -= parent_o1;
                    v += parent_o;
                    v -= at_o[i - 2 * o + k];
                    v += by_o[i - k];
                    v -= by_2o[i - k];
                    v += emit_i[i - 2 * o + k];
                    c_o[row] = v;
                }
            }
            s.best[x] = b;
            s.best_from[x] = from_row;
        }
    }

    // Pass 3: the match rows, their history and their tracebacks.
    for o in o_from..=o_to {
        let x = o - o_from;
        s.c[s.match_rows[o] - s.r0] = s.best[x];
        s.h[x * stride + cur] = s.best[x];
        s.ct[x] = s.best_from[x];
    }
}

/// The inputs to a steady column's insertion and deletion cells that are the
/// same for every order. [`SteadyOrder::fill`] fills one order's cells.
struct SteadyOrder<'a> {
    seq: &'a [Symbol],
    i: usize,
    cur: usize,
    t_in_ma: Score,
    t_de_ma: Score,
    pe: &'a PositionEmissions,
}

impl SteadyOrder<'_> {
    /// Writes order `o`'s indel rows of the current column (`c`, the
    /// order's rows from its match row) from the previous column (`p`,
    /// likewise), and returns `best_in` / `best_from_in` with their exits
    /// taken. `r` is the order's match row, `es` its match emission
    /// (emission_score(i, o)) and `h_o` its history row.
    ///
    /// Kept out of line so that the loop over orders, which most orders pass
    /// through with few or no indel cells, stays small. The per-order values
    /// are arguments and the result is returned: going through a struct and
    /// `&mut` instead measured slower.
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    fn fill(
        &self,
        c: &mut [Score],
        p: &[Score],
        h_o: &[Score],
        o: usize,
        r: usize,
        n_ins: usize,
        n_del: usize,
        es: Score,
        best_in: Score,
        best_from_in: i32,
    ) -> (Score, i32) {
        let SteadyOrder { seq, i, cur, t_in_ma, t_de_ma, pe } = *self;
        // (exact integers: the same sums as pr + t + es)
        let (exit_in, exit_de) = (t_in_ma + es, t_de_ma + es);
        let against = |y: Symbol| pe.against(y);
        let from = |x: Symbol| pe.from(x);
        let emit_i = against(seq[i]);
        let mut best = best_in;
        let mut best_from = best_from_in;
        // Every emission of this order's indel cells is a contiguous run of
        // one of the position arrays, and every look-back a contiguous run
        // of this order's history, so the indel loops run on blocks of LANES
        // cells. Within a cell the operations and their order are those of
        // the general path.
        // previous_emission_score(i, q, d) = diff[seq[i - d - q]][seq[i - d]].
        let at_o = against(seq[i - o]);
        let parent_o = h_o[cur - o];
        let parent_o1 = h_o[cur - o - 1];

        // Fewer cells than a block are filled one at a time straight from the
        // arrays.
        let ins_cell = |k: usize, pr: Score| -> Score {
            let mut v = pr;
            v -= h_o[cur - o - k - 1];
            v += h_o[cur - o - k];
            v -= at_o[i - 2 * o - k];
            v += emit_i[i - o - k];
            v
        };
        if n_ins < LANES {
            for k in 1..=n_ins {
                let pr = p[k];
                let exit = pr + exit_in;
                if exit > best {
                    best = exit;
                    best_from = (r + k) as i32;
                }
                c[k] = ins_cell(k, pr);
            }
        } else {
            let n = n_ins;
            // Index n - k (k = 1..=n) of each slice: insertion k's match
            // score o + k + 1 and o + k columns back, and its emissions,
            // i - 2o - k against i - o and i - o - k against i.
            let further = &h_o[cur - o - 1 - n..cur - o - 1];
            let nearer = &h_o[cur - o - n..cur - o];
            let e_back = &at_o[i - 2 * o - n..i - 2 * o];
            let e_here = &emit_i[i - o - n..i - o];
            let pin = &p[1..1 + n];
            let cin = &mut c[1..1 + n];
            let one = |pr: Score, fu: Score, ne: Score, eb: Score, eh: Score| -> Score {
                let mut v = pr;
                v -= fu;
                v += ne;
                v -= eb;
                v += eh;
                v
            };
            let mut start = 0;
            while start < n {
                // Cells j..j + LANES; the reversed slices hold them at
                // n - LANES - j.. in reverse. The last block starts at
                // n - LANES, so it ends at cell n and no cells are left over.
                // The cells it shares with the block before it get the same
                // values again, and their exits were already taken, so they
                // are not above `best`.
                let j = start.min(n - LANES);
                let q = n - LANES - j;
                let (pv, fv, nv) = (block(pin, j), block(further, q), block(nearer, q));
                let (ebv, ehv) = (block(e_back, q), block(e_here, q));
                let mut v = [0 as Score; LANES];
                let mut exit = [0 as Score; LANES];
                for l in 0..LANES {
                    let x = LANES - 1 - l;
                    v[l] = one(pv[l], fv[x], nv[x], ebv[x], ehv[x]);
                    exit[l] = pv[l] + exit_in;
                }
                cin[j..j + LANES].copy_from_slice(&v);
                take_exits(&exit, &mut best, &mut best_from, r + 1 + j);
                start += LANES;
            }
        }

        if n_del > 0 && n_del < LANES {
            let from_o = from(seq[i - o]);
            let from_2o = from(seq[i - 2 * o]);
            for k in 1..=n_del {
                let row = n_ins + k;
                let pr = p[row];
                let exit = pr + exit_de;
                if exit > best {
                    best = exit;
                    best_from = (r + row) as i32;
                }
                let mut v = pr;
                v -= parent_o1;
                v += parent_o;
                v -= at_o[i - 2 * o + k];
                v += from_o[i - k];
                v -= from_2o[i - k];
                v += emit_i[i - 2 * o + k];
                c[row] = v;
            }
        } else if n_del > 0 {
            let n = n_del;
            // Deletion k's emissions: i - 2o + k against i - o and i (index
            // k - 1), and i - k against i - o and i - 2o (index n - k).
            let e_at = &at_o[i - 2 * o + 1..i - 2 * o + 1 + n];
            let e_up = &emit_i[i - 2 * o + 1..i - 2 * o + 1 + n];
            let e_by_o = &from(seq[i - o])[i - n..i];
            let e_by_2o = &from(seq[i - 2 * o])[i - n..i];
            let first = n_ins + 1;
            let pdel = &p[first..first + n];
            let cdel = &mut c[first..first + n];
            let one = |pr: Score, a: Score, b: Score, d: Score, u: Score| -> Score {
                let mut v = pr;
                v -= parent_o1;
                v += parent_o;
                v -= a;
                v += b;
                v -= d;
                v += u;
                v
            };
            let mut start = 0;
            while start < n {
                // The last block starts at n - LANES, as for the insertions.
                let j = start.min(n - LANES);
                let q = n - LANES - j;
                let (pv, av, uv) = (block(pdel, j), block(e_at, j), block(e_up, j));
                let (bv, dv) = (block(e_by_o, q), block(e_by_2o, q));
                let mut v = [0 as Score; LANES];
                let mut exit = [0 as Score; LANES];
                for l in 0..LANES {
                    let x = LANES - 1 - l;
                    v[l] = one(pv[l], av[l], bv[x], dv[x], uv[l]);
                    exit[l] = pv[l] + exit_de;
                }
                cdel[j..j + LANES].copy_from_slice(&v);
                take_exits(&exit, &mut best, &mut best_from, r + first + j);
                start += LANES;
            }
        }

        (best, best_from)
    }
}

/// Thread `k` of `n` takes orders `share(k) .. share(k + 1) - 1` of
/// `1..max_period - 1`, about a `1/n` of `prefix` (a cumulative cost by
/// order, see `UModel::plan_team`).
fn share(prefix: &[f64], max_period: usize, k: usize, n: usize) -> usize {
    let top = max_period; // one past the last order
    if k == 0 {
        return 1;
    }
    if k >= n {
        return top;
    }
    let want = prefix[top] * k as f64 / n as f64;
    // lower_bound over prefix[1..=top]
    let o = 1 + prefix[1..=top].partition_point(|&v| v < want);
    o.min(top).max(1)
}

// `calculate_columns` with a team (`wave_work`): the orders are split into
// blocks of about the same number of cells: block 0 (orders 1 ..), which
// thread 0 (the team's model's) computes, and WAVE_BLOCKS_PER_THREAD for
// each thread. A thread computes its own blocks for up to WAVE_GRAB columns
// at a time (thread 0 one column at a time, so as to be back for block 0 as
// soon as it can go on), and takes another's when none of its own can go on.
const WAVE_BLOCKS_PER_THREAD: usize = 3;
const WAVE_MAX_BLOCKS: usize = 128;
const WAVE_GRAB: usize = 64;
const WAVE_RING: usize = 256; // columns of partial maxima kept

#[derive(Default)]
struct WaveBlock {
    done: AtomicUsize,  // columns of the run completed
    taken: AtomicBool,  // a thread is computing it
    o_from: usize,
    o_to: usize,
    lead: usize,
}

struct WaveColumn {
    arrived: AtomicUsize, // blocks that have computed the column
    // their running maxima of the exits
    bg: [AtomicI32; WAVE_MAX_BLOCKS],
    bg_from: [AtomicI32; WAVE_MAX_BLOCKS],
}

struct Wave {
    blocks: usize,
    planned: usize,
    block: Vec<CachePadded<WaveBlock>>,
    column: Vec<CachePadded<WaveColumn>>,
    /// Columns whose background row is complete.
    final_: CachePadded<AtomicUsize>,
}

impl Wave {
    fn new() -> Self {
        Wave {
            blocks: 0,
            planned: 0,
            block: (0..WAVE_MAX_BLOCKS).map(|_| CachePadded(WaveBlock::default())).collect(),
            column: (0..WAVE_RING)
                .map(|_| {
                    CachePadded(WaveColumn {
                        arrived: AtomicUsize::new(0),
                        bg: std::array::from_fn(|_| AtomicI32::new(0)),
                        bg_from: std::array::from_fn(|_| AtomicI32::new(0)),
                    })
                })
                .collect(),
            final_: CachePadded(AtomicUsize::new(0)),
        }
    }
}

// The block bookkeeping is plain data set before the run and only read
// during it.
impl std::ops::DerefMut for CachePadded<WaveBlock> {
    fn deref_mut(&mut self) -> &mut WaveBlock {
        &mut self.0
    }
}

/// One run of `wave_work`.
struct WaveJob<'a> {
    wave: &'a Wave,
    ptrs: ColumnPtrs,
    kp: KernelParams,
    pe: &'a PositionEmissions,
    seq: &'a [Symbol],
    i0: usize,
    cur0: usize,
    count: usize,
}

/// Columns `cur0 .. cur0 + count - 1` (for positions `i0 ..`), every order
/// steady, on the `n` threads of a team. Nothing in a column depends on
/// other orders but its background row: the first strictly greatest of the
/// base (background to background) and of every order's exit, in order of
/// the orders. So each block of orders keeps the running maximum of its
/// orders' exits for each column, and the last block to compute a column
/// completes its background row from them, in order of the blocks, which
/// gives the same row. The row of column `t` is read by order `o` only at
/// column `t + o - 1` (order 1 reads its own column's running maximum, and
/// the base), so a block whose first order is `o_from` may be up to
/// `o_from - 1` columns ahead of the last complete row; block 0 (with order
/// 2) is the only one that waits for every row, and its thread does little
/// else.
///
/// # Safety
/// `job.ptrs` must point into a model that nothing else uses during the run.
unsafe fn wave_work(job: &WaveJob, k: usize, _n: usize) {
    let w = job.wave;
    let count = job.count;
    let nb = w.blocks;
    let p = &job.ptrs;
    let t_bg_bg = job.kp.t_bg_bg;
    // Its own blocks (none if more threads joined than were planned for)
    let (mut home_from, mut home_to) = (0, 0);
    if k < w.planned {
        home_from = 1 + k * (nb - 1) / w.planned;
        home_to = 1 + (k + 1) * (nb - 1) / w.planned;
    }
    loop {
        let mut f = w.final_.load(Ordering::Acquire);
        if f >= count {
            return;
        }
        // A block that can go on: its own first, else the one furthest
        // behind
        let mut pick = nb;
        let mut pass = if k == 0 { 0 } else { 1 };
        while pass < 3 && pick == nb {
            // Block 0 (thread 0), its own blocks, any
            let (from, to) = match pass {
                0 => (0, 1),
                1 => (home_from, home_to),
                _ => (0, nb),
            };
            let mut pick_done = count;
            for b in from..to {
                let bl = &w.block[b];
                let d = bl.done.load(Ordering::Acquire);
                if d >= count || d + 1 > f + bl.lead || d >= pick_done || bl.taken.load(Ordering::Relaxed) {
                    continue;
                }
                pick = b;
                pick_done = d;
            }
            if pick != nb && w.block[pick].taken.swap(true, Ordering::Acquire) {
                pick = nb;
            }
            pass += 1;
        }
        if pick == nb {
            spin_pause();
            continue;
        }
        let bl = &w.block[pick];
        let grab = if k == 0 && pick != 0 { 1 } else { WAVE_GRAB };
        let mut j = bl.done.load(Ordering::Acquire);
        let mut g = 0;
        while g < grab && j < count {
            if j + 1 > f + bl.lead {
                f = w.final_.load(Ordering::Acquire);
                if j + 1 > f + bl.lead {
                    break;
                }
            }
            let cur = job.cur0 + j;
            let mut bg = NEG_INF;
            let mut bg_from = 0i32;
            if pick == 0 {
                // the base: needs column j - 1's row, so lead is 1
                bg = *p.history.add(cur - 1) + t_bg_bg;
            }
            steady_orders(p, &job.kp, job.pe, job.seq, job.i0 + j, cur, bl.o_from, bl.o_to, &mut bg, &mut bg_from);
            let col = &w.column[j % WAVE_RING];
            col.bg[pick].store(bg, Ordering::Relaxed);
            col.bg_from[pick].store(bg_from, Ordering::Relaxed);
            bl.done.store(j + 1, Ordering::Release);
            if col.arrived.fetch_add(1, Ordering::AcqRel) + 1 == nb {
                // The last block of column j: complete its row. Column
                // j - 1's is complete (block 0 waited for it).
                let mut best = col.bg[0].load(Ordering::Relaxed);
                let mut from = col.bg_from[0].load(Ordering::Relaxed);
                for b in 1..nb {
                    let v = col.bg[b].load(Ordering::Relaxed);
                    if v > best {
                        best = v;
                        from = col.bg_from[b].load(Ordering::Relaxed);
                    }
                }
                *p.full.add((cur & 1) * p.cpc) = best;
                *p.tb.add(cur * p.tbr) = from;
                *p.history.add(cur) = best;
                col.arrived.store(0, Ordering::Relaxed);
                w.final_.store(j + 1, Ordering::Release);
            }
            g += 1;
            j += 1;
        }
        bl.taken.store(false, Ordering::Release);
    }
}

/// A pointer to the rows of one column, written by several threads at
/// disjoint rows.
#[derive(Clone, Copy)]
struct CellPtr(*mut Score);
unsafe impl Send for CellPtr {}
unsafe impl Sync for CellPtr {}

/// `UModel::reanchor_indel_cells` for one range of orders.
struct AnchorJob<'a> {
    desc: &'a [Cell],
    match_rows: &'a [usize],
    history: &'a [Score],
    stride: usize,
    cpc: usize,
    col: usize,
    seq: &'a [Symbol],
    mscore: &'a [[Score; 5]; 5],
    bscore: &'a [Score; 5],
    tscore: &'a [[Score; 4]; 4],
    /// The rows of column `col`.
    f: CellPtr,
}

impl AnchorJob<'_> {
    /// The insertion and deletion rows of orders `o_from..=o_to`.
    ///
    /// # Safety
    /// No other thread may write these orders' rows of the column meanwhile.
    unsafe fn range(&self, o_from: usize, o_to: usize) {
        let col = self.col;
        let nuc_index = col as i32 - 1; // the symbol of column col
        let row_from = self.match_rows[o_from];
        let row_to = if o_to + 1 < self.match_rows.len() { self.match_rows[o_to + 1] } else { self.cpc };
        let f = std::slice::from_raw_parts_mut(self.f.0.add(row_from), row_to - row_from);
        let history_at = |c: usize, o: usize| self.history[o * self.stride + c];
        for row in row_from..row_to {
            let d = self.desc[row];
            let (order, k) = (d.order as i64, d.indel_number as i64);
            // The cells before their first column (the bounds of
            // SteadyState) are left as they are.
            if d.cell_type == CT_INSERTION {
                if col as i64 <= 2 * order + k + 1 {
                    continue;
                }
                let parent = history_at(col - (order + k) as usize, order as usize);
                f[row - row_from] =
                    first_insertion_score(self.seq, self.mscore, self.bscore, self.tscore, nuc_index, parent, &d);
            } else if d.cell_type == CT_DELETION {
                if col as i64 <= 3 * order {
                    continue;
                }
                let parent = history_at(col - order as usize, order as usize);
                f[row - row_from] =
                    first_deletion_score(self.seq, self.mscore, self.bscore, self.tscore, nuc_index, parent, &d);
            }
        }
    }
}

/// The score of insertion cell `d` in the column of symbol `nuc_index`,
/// computed from the match score it comes from (`order + indel_number`
/// columns back), as in the first column the cell can be in. Later columns
/// update it from the column before instead.
fn first_insertion_score(
    seq: &[Symbol],
    mscore: &[[Score; 5]; 5],
    bscore: &[Score; 5],
    tscore: &[[Score; 4]; 4],
    nuc_index: i32,
    parent_score: Score,
    d: &Cell,
) -> Score {
    let (ma, ins) = (CT_MATCH as usize, CT_INSERTION as usize);
    let order = d.order;
    let periodicity = order + d.indel_number;
    // The emission score of the inserted bases is 0 (= bscore - bscore).
    let mut score = parent_score;
    score += tscore[ma][ins];
    // The extensions of an insertion of more than one base
    if d.indel_number > 1 {
        score += times(tscore[ins][ins], (d.indel_number - 1) as i64);
    }
    // The bases after an indel are matches, so they pay the match to match
    // transition (a cheaper one lets a path at period P - 1 with an
    // insertion in every copy outscore the true period P of a long unit).
    score += times(tscore[ma][ma], order as i64);
    // Emission scores of the J states
    for j in 0..order {
        score += emission_score(seq, mscore, bscore, nuc_index - j, periodicity);
    }
    score
}

/// As [`first_insertion_score`], for deletion cell `d` (its match score is
/// `order` columns back).
fn first_deletion_score(
    seq: &[Symbol],
    mscore: &[[Score; 5]; 5],
    bscore: &[Score; 5],
    tscore: &[[Score; 4]; 4],
    nuc_index: i32,
    parent_score: Score,
    d: &Cell,
) -> Score {
    let (ma, del) = (CT_MATCH as usize, CT_DELETION as usize);
    let order = d.order;
    let indel_num = d.indel_number;
    let del_order = order - indel_num;
    let e_order = 2 * order - indel_num;
    let mut score = parent_score;
    score += tscore[ma][del];
    // The extensions of a deletion of more than one base
    if indel_num > 1 {
        score += times(tscore[del][del], (indel_num - 1) as i64);
    }
    // As for insertions
    score += times(tscore[ma][ma], order as i64);
    // Deletion state emission scores
    for j in 0..(order - indel_num) {
        score += emission_score(seq, mscore, bscore, nuc_index - order + 1 + j, del_order);
    }
    // E state emission scores
    for j in 0..indel_num {
        score += emission_score(seq, mscore, bscore, nuc_index - j, e_order);
    }
    score
}

/// Only a model with at least this many cells per column shares its columns
/// with a team (a smaller one is over before helpers could start).
pub const STEADY_TEAM_MIN_CELLS: usize = 4000;
/// [`UModel::calculate_columns`] uses the team for at least this many
/// columns.
pub const WAVE_MIN_COLUMNS: usize = 64;

/// The repeat model (C++ `UModel`). Owns its matrix.
pub struct UModel {
    pub matrix: UMatrix,
    /// The model's size, as its matrix has it: orders with the background
    /// (`-p + 1`), and indel cells per order at most.
    pub periods: u64,
    pub insertions: u64,
    pub deletions: u64,

    // (tp = transition probabilities)
    pub tp_zero_to_match: f32,
    pub tp_match_to_zero: f32,
    pub tp_match_to_insertion: f32,
    pub tp_match_to_deletion: f32,
    pub tp_consecutive_insertion: f32,
    pub tp_consecutive_deletion: f32,

    /// Before [`calculate_scores`](Self::calculate_scores) this is the decay
    /// probability; `calculate_scores` overwrites it with its log2. Callers
    /// that call `calculate_scores` again must set it again first.
    pub period_decay: f32,
    pub period_decay_offset: f32,

    /// If true then `tscore[BG][MATCH] = log2(tp_zero_to_match / max_period)`.
    pub adjust_for_maximum_period: bool,

    /// `[N][*]`, `[T][*]`, `[C][*]`, `[A][*]`, `[G][*]` (symbol order).
    pub match_probabilities: [[f32; 5]; 5],
    /// N, T, C, A, G.
    pub background_probabilties: [f32; 5],

    pub windowed_weight: f32,

    /// The scores, in units of 1 / `SCORE_SCALE` bits (see
    /// [`Score`]), set by [`calculate_scores`](Self::calculate_scores) from
    /// the probabilities above.
    pub mscore: [[Score; 5]; 5],
    pub bscore: [Score; 5],
    /// `tscore[from][to]`, indexed by `CT_*`.
    pub tscore: [[Score; 4]; 4],
    /// `period_decay`, per order
    pub decay_score: Score,
    /// `period_decay_offset`
    pub decay_offset_score: Score,

    pub immediate_transition_to_repeat: bool,
    pub adjust_match_mismatch_matrix: bool,

    /// Fill columns past the warm-up with
    /// [`calculate_steady_column`](Self::calculate_steady_column), which
    /// gives the same scores and tracebacks bit for bit. True by default;
    /// tests turn it off to compare the two paths.
    pub fast_columns: bool,

    /// Emissions by position for the steady-state column.
    position_emissions: PositionEmissions,
    /// Per-order scratch for the steady-state column.
    order_best: Vec<Score>,
    order_best_from: Vec<i32>,
    order_es: Vec<Score>,

    /// Threads that help compute the steady columns (see [`ColumnTeam`]);
    /// the result is the same with any number of them.
    pub team: Option<Arc<ColumnTeam>>,
    /// Sharing orders among a team ([`plan_team`](Self::plan_team),
    /// `share`): cells of orders below `o`, by `o`, and the cost of
    /// [`reanchor_indel_cells`](Self::reanchor_indel_cells) likewise.
    column_cells: Vec<f64>,
    anchor_cost: Vec<f64>,
    wave: Option<Box<Wave>>,
}

impl std::fmt::Debug for UModel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("UModel").field("matrix", &self.matrix).field("tscore", &self.tscore).finish_non_exhaustive()
    }
}

impl UModel {
    /// C++ `UModel(maxPeriod, maxInsertions, maxDeletions, matrixLength)`.
    /// Builds the matrix and calls [`calculate_scores`](Self::calculate_scores)
    /// with the default parameters. Panics if the matrix's memory cannot be
    /// had (see [`try_new`](Self::try_new)).
    pub fn new(
        max_period: i32,
        max_insertions: i32,
        max_deletions: i32,
        matrix_length: i32,
    ) -> Self {
        Self::try_new(max_period, max_insertions, max_deletions, matrix_length).unwrap_or_else(|e| panic!("{e}"))
    }

    /// As [`new`](Self::new); an error if the matrix's memory cannot be had.
    pub fn try_new(
        max_period: i32,
        max_insertions: i32,
        max_deletions: i32,
        matrix_length: i32,
    ) -> Result<Self, UltraError> {
        let mut m = Self::scores_only(max_period, max_insertions, max_deletions);
        m.matrix = UMatrix::try_new(max_period, max_insertions, max_deletions, matrix_length)?;
        Ok(m)
    }

    /// The scores only ([`calculate_scores`](Self::calculate_scores),
    /// [`max_exact_columns`](Self::max_exact_columns)), with an empty matrix
    /// (C++ `UModel(maxPeriod, maxInsertions, maxDeletions)`).
    pub fn scores_only(max_period: i32, max_insertions: i32, max_deletions: i32) -> Self {
        let mut m = UModel {
            matrix: UMatrix::empty(),
            // As UMatrix counts them
            periods: max_period as i64 as u64,
            insertions: max_insertions.max(0) as u64,
            deletions: max_deletions.max(0) as u64,
            tp_zero_to_match: 0.01,
            tp_match_to_zero: 0.02,
            tp_match_to_insertion: 0.07,
            tp_match_to_deletion: 0.05,
            tp_consecutive_insertion: 0.1,
            tp_consecutive_deletion: 0.1,
            period_decay: 0.9,
            period_decay_offset: 0.0,
            adjust_for_maximum_period: false,
            match_probabilities: [
                [1.0, 0.3, 0.2, 0.3, 0.2],
                [1.00, 0.61, 0.13, 0.13, 0.13],
                [1.00, 0.13, 0.61, 0.13, 0.13],
                [1.00, 0.13, 0.13, 0.61, 0.13],
                [1.00, 0.13, 0.13, 0.13, 0.61],
            ],
            background_probabilties: [1.00, 0.3, 0.2, 0.3, 0.2],
            windowed_weight: 0.75,
            // Uninitialised in C++ until CalculateScores, which the
            // constructor calls.
            mscore: [[0; 5]; 5],
            bscore: [0; 5],
            tscore: [[0; 4]; 4],
            decay_score: 0,
            decay_offset_score: 0,
            immediate_transition_to_repeat: false,
            adjust_match_mismatch_matrix: true,
            fast_columns: true,
            position_emissions: PositionEmissions::default(),
            order_best: Vec::new(),
            order_best_from: Vec::new(),
            order_es: Vec::new(),
            team: None,
            column_cells: Vec::new(),
            anchor_cost: Vec::new(),
            wave: None,
        };
        m.calculate_scores();
        m
    }

    /// Sets the T/C/A/G match probabilities: `p` on the diagonal and
    /// `(1 - p) / 3` elsewhere (computed in double, stored as float).
    pub fn set_match_probabilities(&mut self, p: f32) {
        let mut ip = (1.0f64 - p as f64) as f32;
        ip = (ip as f64 / 3.0) as f32;

        for i in 1..5 {
            for j in 1..5 {
                if i == j {
                    self.match_probabilities[i][j] = p;
                } else {
                    self.match_probabilities[i][j] = ip;
                }
            }
        }
    }

    pub fn set_atcg_probabilities(&mut self, a: f32, t: f32, c: f32, g: f32) {
        use crate::symbol::{N_A, N_C, N_G, N_T};
        self.background_probabilties[N_A as usize] = a;
        self.background_probabilties[N_T as usize] = t;
        self.background_probabilties[N_C as usize] = c;
        self.background_probabilties[N_G as usize] = g;
    }

    /// Derives `tscore`, `mscore`, `bscore`, `decay_score`,
    /// `decay_offset_score`, `period_decay_offset` and the log
    /// `period_decay`. Must be called before general use.
    pub fn calculate_scores(&mut self) {
        let bg = CT_BACKGROUND as usize;
        let ma = CT_MATCH as usize;
        let ins = CT_INSERTION as usize;
        let del = CT_DELETION as usize;
        // In double, then rounded to score units: the scores are exact from
        // here on (see Score).
        let mut t = [[0.0f64; 4]; 4];

        t[bg][bg] = log2d(1.0 - self.tp_zero_to_match as f64);

        let mut sum = 0.0f64;
        for i in 0..self.periods {
            sum += (self.period_decay as f64).powf(i as f64);
        }

        sum = 1.0 / sum;
        self.period_decay_offset = log2d(sum) as f32;
        self.decay_offset_score = quantise(log2d(sum));
        self.decay_score = quantise(log2d(self.period_decay as f64));
        self.period_decay = log2d(self.period_decay as f64) as f32;

        if self.adjust_for_maximum_period {
            t[bg][ma] = log2d(self.tp_zero_to_match as f64 / self.periods as f64);
        } else {
            t[bg][ma] = log2d(self.tp_zero_to_match as f64);
        }

        t[ma][bg] = log2d(self.tp_match_to_zero as f64);

        t[ma][ma] = log2d(
            1.0 - (self.tp_match_to_zero as f64
                + self.tp_match_to_insertion as f64
                + self.tp_match_to_deletion as f64),
        );
        t[ma][ins] = log2d(self.tp_match_to_insertion as f64);
        t[ma][del] = log2d(self.tp_match_to_deletion as f64);

        t[ins][ma] = 0.0;
        t[ins][ins] = log2d(self.tp_consecutive_insertion as f64);

        t[del][ma] = 0.0;
        t[del][del] = log2d(self.tp_consecutive_deletion as f64);

        // Transitions the model does not have stay NEG_INF.
        self.tscore = [[NEG_INF; 4]; 4];
        let defined = [
            (bg, bg),
            (bg, ma),
            (ma, bg),
            (ma, ma),
            (ma, ins),
            (ma, del),
            (ins, ma),
            (ins, ins),
            (del, ma),
            (del, del),
        ];
        for (a, b) in defined {
            self.tscore[a][b] = quantise(t[a][b]);
        }

        for i in 1..5 {
            self.match_probabilities[0][i] = self.background_probabilties[i];
        }

        for i in 0..5 {
            for j in 0..5 {
                self.mscore[i][j] = quantise(log2d(self.match_probabilities[i][j] as f64));
            }
            self.bscore[i] = quantise(log2d(self.background_probabilties[i] as f64));
        }
    }

    /// The most columns a matrix of this model can have with every score it
    /// holds in range (see [`MAX_SCORE_ABOVE`]).
    ///
    /// The matrix's scores are relative to its first column's background
    /// score (`SequenceStream::shift`), so they lie within what paths over
    /// its columns (and the look-backs before them) can gain or lose. A
    /// column's best score rises by at most the largest emission per column
    /// (transitions only lower it), and falls by at most the background's
    /// own transition, which is always open. Every cell of a column is above
    /// the background row by at most a match's exit cost (its transition,
    /// the period decay) and an emission, and below the best by at most its
    /// transitions (up to the K extensions of an indel and P matches after
    /// it), period decay and windows of up to 2P emissions, counted twice for
    /// an indel cell's parent match cell.
    pub fn max_exact_columns(&self) -> u64 {
        let p = self.periods as f64;
        let (mut min_diff, mut max_diff, mut min_t) = (0i64, 0i64, 0i64);
        for a in 0..5 {
            for b in 0..5 {
                let d = self.mscore[a][b] as i64 - self.bscore[b] as i64;
                min_diff = min_diff.min(d);
                max_diff = max_diff.max(d);
            }
        }
        for a in 0..4 {
            for b in 0..4 {
                if self.tscore[a][b] != NEG_INF {
                    min_t = min_t.min(self.tscore[a][b] as i64);
                }
            }
        }
        let k = self.insertions.max(self.deletions) as f64;
        let decay = (self.decay_score as i64).abs() as f64 * p + (self.decay_offset_score as i64).abs() as f64;
        // Per column (rise, fall) and independent of the columns
        // (above_fixed, below_fixed)
        let rise = max_diff as f64;
        let fall = -(self.tscore[CT_BACKGROUND as usize][CT_BACKGROUND as usize] as i64) as f64;
        let above_fixed = (-min_t) as f64 + decay + (-min_diff) as f64;
        let below_fixed = 2.0 * ((-min_t) as f64 * (k + p + 4.0) + decay + (max_diff - min_diff) as f64 * 2.0 * p);
        let mut most = 1e18f64;
        if rise > 0.0 {
            most = most.min((MAX_SCORE_ABOVE - above_fixed) / rise);
        } else if above_fixed > MAX_SCORE_ABOVE {
            most = 0.0;
        }
        if fall > 0.0 {
            most = most.min((MAX_SCORE_BELOW - below_fixed) / fall);
        } else if below_fixed > MAX_SCORE_BELOW {
            most = 0.0;
        }
        most -= 3.0 * p; // the look-backs before the first column
        if most > 0.0 {
            most as u64
        } else {
            0
        }
    }

    /// An error if `matrix_length` is more than
    /// [`max_exact_columns`](Self::max_exact_columns)
    /// (`Settings::assign_settings` checks the buffer before this).
    pub fn check_score_range(&self, matrix_length: u64) -> Result<(), UltraError> {
        let most = self.max_exact_columns();
        if matrix_length > most {
            return Err(UltraError::new(format!(
                "Error: a matrix of {matrix_length} columns is more than these settings allow ({most}; see --matrix_buffer)"
            )));
        }
        Ok(())
    }

    /// `mscore[seq[p - order]][seq[p]] - bscore[seq[p]]` with `p = index - d`.
    /// Does not check that `index - d - order >= 0`.
    #[inline]
    pub fn previous_emission_score(
        &self,
        seq: &SequenceWindow,
        index: i32,
        order: i32,
        d: i32,
    ) -> Score {
        previous_emission_score(&seq.seq, &self.mscore, &self.bscore, index, order, d)
    }

    /// `mscore[seq[index - order]][seq[index]] - bscore[seq[index]]`.
    #[inline]
    pub fn emission_score(&self, seq: &SequenceWindow, index: i32, order: i32) -> Score {
        emission_score(&seq.seq, &self.mscore, &self.bscore, index, order)
    }

    /// Transition cost, in bits, of each of the `order` bases that follow an
    /// indel. Each is a match, so it pays the match-to-match transition as a
    /// base in a match state does.
    fn indel_window_cost(&self) -> Score {
        self.tscore[CT_MATCH as usize][CT_MATCH as usize]
    }

    /// Fills the current column for symbol `nuc_index` of `sequence` from
    /// the previous column, then moves the matrix forward one column.
    /// `can_be_repetitive` is accepted and ignored, as upstream.
    pub fn calculate_current_column(
        &mut self,
        sequence: &SequenceWindow,
        nuc_index: i32,
        _can_be_repetitive: Option<&[bool]>,
    ) {
        let seq = &sequence.seq[..];
        let max_order = self.matrix.max_period.saturating_sub(1);
        if self.fast_columns && max_order > 0 && (nuc_index as usize) < seq.len() {
            // Only the blocked kernel reads emissions by position.
            if self.use_blocked_kernel() {
                let back = self.matrix.steady.max_sequence_back.max(0) as usize;
                self.position_emissions.fill(seq, nuc_index as usize, back, &self.mscore, &self.bscore);
            }
            if self.column_is_steady(seq.len(), nuc_index) {
                self.steady_column(seq, nuc_index as usize, max_order);
                self.matrix.move_matrix_forward();
                return;
            }
            // A column still in its warm-up: the low orders may already be
            // steady. Fill them the fast way and the rest cell by cell, in
            // row order, as the general path would.
            let n = self.steady_order_count(seq.len(), nuc_index);
            if n > 0 {
                self.steady_column(seq, nuc_index as usize, n);
                let start_row = self.matrix.match_rows[n + 1];
                self.calculate_general_rows(seq, nuc_index, start_row);
                let cur = self.matrix.current_column_index;
                self.matrix.record_history(cur);
                self.matrix.move_matrix_forward();
                return;
            }
        }
        self.calculate_general_rows(seq, nuc_index, 0);
        let cur = self.matrix.current_column_index;
        self.matrix.record_history(cur);
        self.matrix.move_matrix_forward();
    }

    /// The general path of
    /// [`calculate_current_column`](Self::calculate_current_column) for rows
    /// `start_row..` of the current column. Rows before `start_row` must
    /// already hold their scores for this column. Does not record the
    /// column's history or move the matrix forward.
    fn calculate_general_rows(&mut self, seq: &[Symbol], nuc_index: i32, start_row: usize) {
        let mscore = &self.mscore;
        let bscore = &self.bscore;
        let tscore = &self.tscore;
        let decay_score = self.decay_score;
        let decay_offset_score = self.decay_offset_score;
        let immediate = self.immediate_transition_to_repeat;

        let bg = CT_BACKGROUND as usize;
        let ma = CT_MATCH as usize;
        let ins = CT_INSERTION as usize;
        let del = CT_DELETION as usize;

        let m = &mut self.matrix;
        let cpc = m.cells_per_column;
        let cur = m.current_column_index;
        let prev = m.previous_column_index;
        let matind = prev as i32;
        let tbr = m.max_period + 1;

        let desc: &[Cell] = &m.cell_descriptions[..cpc];
        let ct = &mut m.traceback_matrix[cur * tbr..(cur + 1) * tbr];
        debug_assert_eq!(prev + 1, cur);
        let stride = m.length + 1;
        let cols = ColumnSplit::new(&mut m.full_columns, &m.history, desc, cur, stride, m.length);
        let p: &[Score] = cols.p;

        for (row, &d) in desc.iter().enumerate().skip(start_row) {
            match d.cell_type {
                CT_BACKGROUND => {
                    cols.c[row] = p[row] + tscore[bg][bg];
                    ct[0] = row as i32;
                }

                CT_MATCH => {
                    let parent_index = d.parent_index as usize;
                    let order = d.order;
                    let mut score = p[row] + tscore[ma][bg];
                    score += times(decay_score, order as i64);
                    score += decay_offset_score;

                    if score > cols.c[parent_index] {
                        cols.c[parent_index] = score;
                        ct[0] = row as i32;
                    }

                    if matind < order {
                        cols.c[row] = NEG_INF;
                        ct[order as usize] = 0;
                        continue;
                    }

                    let mut zscore: Score;
                    if immediate {
                        // p[0] is the previous column; the loop has not
                        // written it.
                        zscore = p[0];
                    } else {
                        zscore = cols.previous_score(0, order - 1);
                        zscore += tscore[bg][bg] * order as Score;
                    }

                    let es = emission_score(seq, mscore, bscore, nuc_index, order);

                    score = zscore + tscore[bg][ma] + es;

                    cols.c[row] = score;
                    ct[order as usize] = 0;

                    score = p[row] + tscore[ma][ma] + es;
                    if score > cols.c[row] {
                        cols.c[row] = score;
                        ct[order as usize] = row as i32;
                    }
                }

                CT_INSERTION => {
                    let order = d.order;
                    let parent_index = d.parent_index;
                    let peridocity = order + d.indel_number;
                    let min_index = peridocity + order + 1;

                    if matind > min_index {
                        let mut score = p[row]
                            + tscore[ins][ma]
                            + emission_score(seq, mscore, bscore, nuc_index, order);
                        if score > cols.c[parent_index as usize] {
                            cols.c[parent_index as usize] = score;
                            ct[order as usize] = row as i32;
                        }

                        score = p[row];

                        score -= cols.previous_score(parent_index, peridocity + 1);
                        score += cols.previous_score(parent_index, peridocity);

                        score -= previous_emission_score(
                            seq, mscore, bscore, nuc_index, peridocity, order,
                        );
                        score += emission_score(seq, mscore, bscore, nuc_index, peridocity);

                        cols.c[row] = score;
                    } else if matind == min_index {
                        // The cell's first column: computed from its match
                        // score
                        let parent = cols.previous_score(parent_index, peridocity);
                        cols.c[row] =
                            first_insertion_score(seq, mscore, bscore, tscore, nuc_index, parent, &d);
                    } else {
                        cols.c[row] = NEG_INF;
                    }
                }

                CT_DELETION => {
                    let parent_index = d.parent_index;
                    let order = d.order;
                    let indel_num = d.indel_number;
                    let min_index = 3 * order;

                    let del_order = order - indel_num;
                    let e_order = 2 * order - indel_num;

                    if matind > min_index {
                        let mut score = p[row]
                            + tscore[del][ma]
                            + emission_score(seq, mscore, bscore, nuc_index, order);
                        if score > cols.c[parent_index as usize] {
                            cols.c[parent_index as usize] = score;
                            ct[order as usize] = row as i32;
                        }

                        score = p[row];
                        score -= cols.previous_score(parent_index, order + 1);
                        score += cols.previous_score(parent_index, order);

                        score -= previous_emission_score(
                            seq, mscore, bscore, nuc_index, del_order, order,
                        );
                        score += previous_emission_score(
                            seq, mscore, bscore, nuc_index, del_order, indel_num,
                        );

                        score -= previous_emission_score(
                            seq, mscore, bscore, nuc_index, e_order, indel_num,
                        );
                        score += emission_score(seq, mscore, bscore, nuc_index, e_order);

                        cols.c[row] = score;
                    } else if matind == min_index {
                        let parent = cols.previous_score(parent_index, order);
                        cols.c[row] =
                            first_deletion_score(seq, mscore, bscore, tscore, nuc_index, parent, &d);
                    } else {
                        cols.c[row] = NEG_INF;
                    }
                }

                _ => {}
            }
        }

    }

    /// The constants of the steady kernels.
    fn kernel_params(&self) -> KernelParams {
        let t = &self.tscore;
        let (bg, ma, ins, del) =
            (CT_BACKGROUND as usize, CT_MATCH as usize, CT_INSERTION as usize, CT_DELETION as usize);
        let mut diff = [[0 as Score; 5]; 5];
        for x in 0..5 {
            for y in 0..5 {
                diff[x][y] = self.mscore[x][y] - self.bscore[y];
            }
        }
        KernelParams {
            t_bg_bg: t[bg][bg],
            t_ma_bg: t[ma][bg],
            t_bg_ma: t[bg][ma],
            t_ma_ma: t[ma][ma],
            t_in_ma: t[ins][ma],
            t_de_ma: t[del][ma],
            decay_score: self.decay_score,
            decay_offset_score: self.decay_offset_score,
            immediate: self.immediate_transition_to_repeat,
            max_ins: self.matrix.max_insertions,
            max_del: self.matrix.max_deletions,
            blocked: self.use_blocked_kernel(),
            diff,
        }
    }

    /// Raw pointers to the matrix and the per-order scratch (sized for every
    /// order), for the steady kernels.
    fn column_ptrs(&mut self) -> ColumnPtrs {
        let n = self.matrix.max_period;
        if self.order_best.len() < n {
            self.order_best.resize(n, 0);
            self.order_best_from.resize(n, 0);
            self.order_es.resize(n, 0);
        }
        let m = &mut self.matrix;
        ColumnPtrs {
            full: m.full_columns.as_mut_ptr(),
            cpc: m.cells_per_column,
            history: m.history.as_mut_ptr(),
            stride: m.length + 1,
            tb: m.traceback_matrix.as_mut_ptr(),
            tbr: m.max_period + 1,
            match_rows: m.match_rows.as_ptr(),
            max_period: m.max_period,
            best: self.order_best.as_mut_ptr(),
            best_from: self.order_best_from.as_mut_ptr(),
            es: self.order_es.as_mut_ptr(),
        }
    }

    /// The steady-state column for orders `1..=n_orders` and its background
    /// row (see `steady_orders`). With every order this is the whole column;
    /// with fewer, the caller fills the remaining rows with
    /// [`calculate_general_rows`](Self::calculate_general_rows) and records
    /// the history. Does not move the matrix forward.
    fn steady_column(&mut self, seq: &[Symbol], i: usize, n_orders: usize) {
        assert!(n_orders < self.matrix.max_period);
        let cur = self.matrix.current_column_index;
        // The kernels write through raw pointers: stay in the matrix.
        assert!(cur <= self.matrix.length, "column {cur} is past the matrix");
        let kp = self.kernel_params();
        let ptrs = self.column_ptrs();
        let mut bg = self.matrix.score_column(cur - 1)[0] + kp.t_bg_bg;
        let mut bg_from = 0i32;
        // SAFETY: the pointers come from this model, which nothing else uses
        // meanwhile (the slices are of disjoint fields and ranges).
        unsafe {
            steady_orders(&ptrs, &kp, &self.position_emissions, seq, i, cur, 1, n_orders, &mut bg, &mut bg_from);
        }
        self.matrix.score_column_mut(cur)[0] = bg;
        self.matrix.traceback_column_mut(cur)[0] = bg_from;
        self.matrix.history[cur] = bg;
    }

    /// The work of each order, for sharing them among a team: a steady
    /// column's cells, and [`reanchor_indel_cells`](Self::reanchor_indel_cells)'s
    /// (about the order times its indel cells).
    pub fn plan_team(&mut self) {
        self.column_cells.clear();
        self.anchor_cost.clear();
        let m = &self.matrix;
        if m.cells_per_column < STEADY_TEAM_MIN_CELLS || m.max_period < 3 {
            return;
        }
        self.column_cells = vec![0.0; m.max_period + 1];
        self.anchor_cost = vec![0.0; m.max_period + 1];
        for o in 1..m.max_period {
            let indels = (m.max_insertions.min(o - 1) + m.max_deletions.min(o - 1)) as f64;
            self.column_cells[o + 1] = self.column_cells[o] + 1.0 + indels;
            self.anchor_cost[o + 1] = self.anchor_cost[o] + indels * o as f64;
        }
    }

    /// Whether the model shares its columns with a team
    /// ([`plan_team`](Self::plan_team) found it big enough).
    pub fn splits_columns(&self) -> bool {
        !self.column_cells.is_empty()
    }

    /// Computes the columns of positions `nuc_index .. nuc_index + count - 1`
    /// (whose symbols are in `sequence`), as `count` calls of
    /// [`calculate_current_column`](Self::calculate_current_column) do, with
    /// the team if there is one (see `wave_work`).
    pub fn calculate_columns(&mut self, sequence: &SequenceWindow, nuc_index: usize, count: usize) {
        let seq = &sequence.seq[..];
        let seq_len = seq.len();
        let team = match &self.team {
            Some(t)
                if t.helpers() > 0
                    && count >= WAVE_MIN_COLUMNS
                    && self.splits_columns()
                    && self.fast_columns
                    && nuc_index + count <= seq_len
                    && self.column_is_steady(seq_len, nuc_index as i32) =>
            {
                t.clone()
            }
            _ => {
                for k in 0..count {
                    self.calculate_current_column(sequence, (nuc_index + k) as i32, None);
                }
                return;
            }
        };
        // Every later column is steady too (the bounds only rise)
        if self.use_blocked_kernel() {
            let back = self.matrix.steady.max_sequence_back.max(0) as usize;
            self.position_emissions.fill(seq, nuc_index + count - 1, back + count - 1, &self.mscore, &self.bscore);
        }
        let kp = self.kernel_params();
        let ptrs = self.column_ptrs();
        let cur0 = self.matrix.current_column_index;
        // The wave writes through raw pointers: stay in the matrix.
        assert!(cur0 + count <= self.matrix.length + 1, "columns {cur0}.. past the matrix");
        let max_period = self.matrix.max_period;
        let mut wave = self.wave.take().unwrap_or_else(|| Box::new(Wave::new()));
        // Blocks for the threads that may join (should fewer join, the
        // others take the blocks of those that did not)
        let threads = (team.helpers() as usize + 1).max(2);
        let nb = (1 + WAVE_BLOCKS_PER_THREAD * threads).min(WAVE_MAX_BLOCKS).min(max_period - 1);
        wave.blocks = nb;
        wave.planned = threads;
        for b in 0..nb {
            let o_from = share(&self.column_cells, max_period, b, nb);
            let o_to = share(&self.column_cells, max_period, b + 1, nb) - 1;
            // Columns ahead of the last complete row it may be (see
            // wave_work)
            let lead = if kp.immediate || b == 0 { 1 } else { o_from.saturating_sub(1).max(1) };
            let bl = &mut wave.block[b];
            bl.o_from = o_from;
            bl.o_to = o_to;
            bl.lead = lead.min(WAVE_RING - 1);
            bl.done.store(0, Ordering::Relaxed);
            bl.taken.store(false, Ordering::Relaxed);
        }
        for c in wave.column.iter() {
            c.arrived.store(0, Ordering::Relaxed);
        }
        wave.final_.store(0, Ordering::Relaxed);
        let job = WaveJob {
            wave: &wave,
            ptrs,
            kp,
            pe: &self.position_emissions,
            seq,
            i0: nuc_index,
            cur0,
            count,
        };
        // SAFETY: the pointers come from this model, which only the wave
        // uses until run returns; each block fills its own orders (see
        // ColumnPtrs), and the background rows are completed in order.
        team.run(&|k, n| unsafe { wave_work(&job, k, n) });
        self.wave = Some(wave);
        self.matrix.move_to(cur0 + count);
    }

    /// Recomputes the insertion and deletion rows of the last complete
    /// column from the match scores and the sequence, as their first column
    /// computes them. Every later column updates them from the column before
    /// (adding the change of a sliding sum), so their rounding errors add up
    /// column after column; call this periodically on long runs.
    pub fn reanchor_indel_cells(&mut self, sequence: &SequenceWindow) {
        let max_period = self.matrix.max_period;
        if max_period < 2 {
            return;
        }
        let team = self.team.clone().filter(|t| t.helpers() > 0 && self.splits_columns());
        let m = &mut self.matrix;
        let col = m.previous_column_index;
        let cpc = m.cells_per_column;
        let slot = (col & 1) * cpc;
        let ctx = AnchorJob {
            desc: &m.cell_descriptions,
            match_rows: &m.match_rows,
            history: &m.history,
            stride: m.length + 1,
            cpc,
            col,
            seq: &sequence.seq,
            mscore: &self.mscore,
            bscore: &self.bscore,
            tscore: &self.tscore,
            f: CellPtr(m.full_columns[slot..slot + cpc].as_mut_ptr()),
        };
        match team {
            // With a team the orders are shared out by their cost (see
            // plan_team).
            Some(t) => {
                let cost = &self.anchor_cost;
                t.run(&|k, n| {
                    let from = share(cost, max_period, k, n);
                    let to = share(cost, max_period, k + 1, n);
                    if from < to {
                        // SAFETY: each thread its own orders' rows
                        unsafe { ctx.range(from, to - 1) };
                    }
                });
            }
            // SAFETY: one thread
            None => unsafe { ctx.range(1, max_period - 1) },
        }
    }

    /// Whether the largest orders have at least two full blocks of indel
    /// cells; with fewer, the fused scalar kernel is faster.
    #[inline(always)]
    fn use_blocked_kernel(&self) -> bool {
        uses_blocked_kernel(self.matrix.max_insertions, self.matrix.max_deletions)
    }

    /// How many orders, from order 1 up, have every cell past its warm-up in
    /// the current column (see [`SteadyState::by_order`]). The bounds grow
    /// with the order, so these orders form a prefix.
    ///
    /// [`SteadyState::by_order`]: crate::umatrix::SteadyState::by_order
    fn steady_order_count(&self, seq_len: usize, nuc_index: i32) -> usize {
        let m = &self.matrix;
        let prev = m.previous_column_index as i64;
        let cur = m.current_column_index as i64;
        let length = m.length as i64;
        let i = nuc_index as i64;
        if i >= seq_len as i64 {
            return 0;
        }
        let orders = &m.steady.by_order[1..];
        orders.partition_point(|b| {
            prev > b.min_previous_column
                && cur >= b.max_lookback
                && b.max_lookback < length
                && i >= b.max_sequence_back
        })
    }

    /// Whether the column of position `nuc_index` (the current one) has
    /// every cell past its warm-up (see
    /// [`SteadyState`](crate::umatrix::SteadyState)): no previous-column
    /// branch applies, every look-back column is at or before the current
    /// one without wrapping, and every sequence index is in range.
    #[inline(always)]
    pub fn column_is_steady(&self, seq_len: usize, nuc_index: i32) -> bool {
        let m = &self.matrix;
        let st = &m.steady;
        (m.previous_column_index as i64) > st.min_previous_column
            && (m.current_column_index as i64) >= st.max_lookback
            && (st.max_lookback as u64) < m.length as u64
            && (nuc_index as i64) >= st.max_sequence_back
            && (nuc_index as i64) < seq_len as i64
    }

    /// Like [`calculate_current_column`](Self::calculate_current_column) with
    /// every emission score taken as 0. ULTRA calls it once after the last
    /// symbol of a window.
    pub fn calculate_current_column_without_emission(
        &mut self,
        _can_be_repetitive: Option<&[bool]>,
    ) {
        let tscore = &self.tscore;
        let decay_score = self.decay_score;
        let decay_offset_score = self.decay_offset_score;
        let immediate = self.immediate_transition_to_repeat;
        let window_cost = self.indel_window_cost();

        let bg = CT_BACKGROUND as usize;
        let ma = CT_MATCH as usize;
        let ins = CT_INSERTION as usize;
        let del = CT_DELETION as usize;

        let m = &mut self.matrix;
        let cpc = m.cells_per_column;
        let cur = m.current_column_index;
        let prev = m.previous_column_index;
        let matind = prev as i32;
        let tbr = m.max_period + 1;

        let desc: &[Cell] = &m.cell_descriptions[..cpc];
        let ct = &mut m.traceback_matrix[cur * tbr..(cur + 1) * tbr];
        debug_assert_eq!(prev + 1, cur);
        let stride = m.length + 1;
        let cols = ColumnSplit::new(&mut m.full_columns, &m.history, desc, cur, stride, m.length);
        let p: &[Score] = cols.p;

        for (row, &d) in desc.iter().enumerate() {
            match d.cell_type {
                CT_BACKGROUND => {
                    cols.c[row] = p[row] + tscore[bg][bg];
                    ct[0] = row as i32;
                }

                CT_MATCH => {
                    let parent_index = d.parent_index as usize;
                    let order = d.order;
                    let mut score = p[row] + tscore[ma][bg];
                    score += times(decay_score, order as i64);
                    score += decay_offset_score;

                    if score > cols.c[parent_index] {
                        cols.c[parent_index] = score;
                        ct[0] = row as i32;
                    }

                    if matind < order {
                        cols.c[row] = NEG_INF;
                        ct[order as usize] = 0;
                        continue;
                    }

                    let mut zscore: Score;
                    if immediate {
                        zscore = p[0];
                    } else {
                        zscore = cols.previous_score(0, order - 1);
                        zscore += tscore[bg][bg] * order as Score;
                    }

                    let es: Score = 0;

                    score = zscore + tscore[bg][ma] + es;

                    cols.c[row] = score;
                    ct[order as usize] = 0;

                    score = p[row] + tscore[ma][ma] + es;
                    if score > cols.c[row] {
                        cols.c[row] = score;
                        ct[order as usize] = row as i32;
                    }
                }

                CT_INSERTION => {
                    let order = d.order;
                    let parent_index = d.parent_index;
                    let peridocity = order + d.indel_number;
                    let min_index = peridocity + order + 1;

                    if matind > min_index {
                        let mut score = p[row] + tscore[ins][ma];
                        if score > cols.c[parent_index as usize] {
                            cols.c[parent_index as usize] = score;
                            ct[order as usize] = row as i32;
                        }

                        score = p[row];

                        score -= cols.previous_score(parent_index, peridocity + 1);
                        score += cols.previous_score(parent_index, peridocity);

                        cols.c[row] = score;
                    } else if matind == min_index {
                        // The match score this insertion comes from (the
                        // emission score of the inserted bases is 0
                        // = bscore[n] - bscore[n])
                        let mut score = cols.previous_score(parent_index, peridocity);

                        score += tscore[ma][ins];
                        // The extensions of an insertion of more than one
                        // base
                        if d.indel_number > 1 {
                            score += times(tscore[ins][ins], (d.indel_number - 1) as i64);
                        }
                        // The `order` bases after the indel; see
                        // `indel_window_cost`.
                        score += times(window_cost, order as i64);

                        cols.c[row] = score;
                    } else {
                        cols.c[row] = NEG_INF;
                    }
                }

                CT_DELETION => {
                    let parent_index = d.parent_index;
                    let order = d.order;
                    let indel_num = d.indel_number;
                    let min_index = 3 * order;

                    if matind > min_index {
                        let mut score = p[row] + tscore[del][ma];
                        if score > cols.c[parent_index as usize] {
                            cols.c[parent_index as usize] = score;
                            ct[order as usize] = row as i32;
                        }

                        score = p[row];
                        score -= cols.previous_score(parent_index, order + 1);
                        score += cols.previous_score(parent_index, order);

                        cols.c[row] = score;
                    } else if matind == min_index {
                        let mut score = cols.previous_score(parent_index, order);

                        score += tscore[ma][del];
                        // The extensions of a deletion of more than one base
                        if indel_num > 1 {
                            score += times(tscore[del][del], (indel_num - 1) as i64);
                        }
                        // The `order` bases after the indel; see
                        // `indel_window_cost`.
                        score += times(window_cost, order as i64);

                        cols.c[row] = score;
                    } else {
                        cols.c[row] = NEG_INF;
                    }
                }

                _ => {}
            }
        }

        m.record_history(cur);
        m.move_matrix_forward();
    }
}

#[cfg(test)]
mod tests {
    //! Expected values in the `*_match_cpp` tests were dumped from the
    //! upstream C++ (`umodel.cpp`, `umatrix.cpp`, g++ -O3) driven the same way.

    use super::*;
    use crate::symbol::symbol_for_char;

    const SEQ_A: &str = "ACGTTGCANNNNGCAGCAGCAGCAGCATCAGCAGCAGCGCAGCAGCAGGTTACGATATATATANATATATATCGATGCTAGTACCAGTCAGTTAGCAGTCAGTTAGCAGTCATCAGTTAGCAGGTCAGTTAGCACCGTA";
    const SEQ_B: &str = "TTAGGGTTAGGGTTAGGTTAGGGTTAGGGTTAGGGATCGNNACACACACACAC";

    fn ints(s: &str) -> Vec<i32> {
        s.split_whitespace().map(|x| x.parse().unwrap()).collect()
    }

    /// Model configured as `Ultra`'s constructor does with default settings.
    fn ultra_model(
        mp: i32,
        ins: i32,
        del: i32,
        mlen: i32,
        adjmax: bool,
        immediate: bool,
    ) -> UModel {
        let mut m = UModel::new(mp, ins, del, mlen);
        m.period_decay = 0.85;
        m.set_match_probabilities(0.7);
        m.set_atcg_probabilities(0.25, 0.25, 0.25, 0.25);
        m.tp_zero_to_match = 0.01;
        m.tp_match_to_zero = 0.05;
        m.tp_match_to_insertion = 0.02;
        m.tp_match_to_deletion = 0.02;
        m.tp_consecutive_insertion = 0.02;
        m.tp_consecutive_deletion = 0.02;
        m.adjust_for_maximum_period = adjmax;
        m.immediate_transition_to_repeat = immediate;
        m.calculate_scores();
        m
    }

    fn fold(h: u64, v: u64) -> u64 {
        (h ^ v).wrapping_mul(0x100000001b3)
    }

    /// Runs one window as `Ultra::AnalyzeSequenceWindow` does and returns an
    /// FNV-style hash of every computed score column and traceback column.
    fn run_window(m: &mut UModel, w: &mut SequenceWindow, s: &str) -> u64 {
        w.length = s.len();
        for (i, c) in s.bytes().enumerate() {
            w.seq[i] = symbol_for_char(c);
        }
        let mut h: u64 = 0xcbf29ce484222325;
        let absorb = |m: &UModel, h: &mut u64| {
            let x = &m.matrix;
            let col = x.previous_column_index;
            for v in x.score_column(col) {
                *h = fold(*h, *v as u32 as u64);
            }
            for v in &x.traceback_column(col)[..x.max_period] {
                *h = fold(*h, *v as u32 as u64);
            }
        };
        m.matrix.restart_matrix();
        for i in 0..s.len() as i32 {
            m.calculate_current_column(w, i, None);
            absorb(m, &mut h);
        }
        m.calculate_current_column_without_emission(None);
        absorb(m, &mut h);
        let pc = m.matrix.previous_column_index;
        let best = m.matrix.best_row_at(pc);
        m.matrix.trace_from(pc, best, 1, None, None);
        h
    }

    /// Random sequence with tandem arrays (substitutions, insertions and
    /// deletions in the copies), lowercase stretches and runs of N.
    fn mixed_sequence(len: usize, max_unit: usize, seed: u64) -> String {
        let mut x = seed;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let bases = b"ACGT";
        let mut out = Vec::with_capacity(len);
        while out.len() < len {
            match next() % 4 {
                0 | 1 => {
                    for _ in 0..(next() % 200) {
                        out.push(bases[(next() % 4) as usize]);
                    }
                }
                2 => {
                    let unit_len = 1 + (next() as usize % max_unit);
                    let unit: Vec<u8> = (0..unit_len).map(|_| bases[(next() % 4) as usize]).collect();
                    let lower = next() % 3 == 0;
                    for _ in 0..(2 + next() % 8) {
                        for &b in &unit {
                            let b = if lower { b.to_ascii_lowercase() } else { b };
                            match next() % 20 {
                                0 => {}                                      // deletion
                                1 => { out.push(b); out.push(bases[(next() % 4) as usize]); } // insertion
                                2 => out.push(bases[(next() % 4) as usize]), // substitution
                                _ => out.push(b),
                            }
                        }
                    }
                }
                _ => {
                    for _ in 0..(1 + next() % 30) {
                        out.push(b'N');
                    }
                }
            }
        }
        out.truncate(len);
        String::from_utf8(out).unwrap()
    }

    /// --ii 0 / --dd 0 forbid extending an insertion or deletion, not making
    /// one: no score is NaN, and the traceback is that of a tiny positive
    /// probability (where an extension is never worth taking either).
    #[test]
    fn zero_extension_probabilities_allow_single_indels() {
        let s = mixed_sequence(800, 13, 21);
        let mlen = s.len() as i32 + 3;
        // The traceback, and whether any score in any column was below
        // NEG_INF (out of range).
        let run = |p: f32, fast: bool| {
            let mut m = ultra_model(14, 4, 4, mlen, false, false);
            m.tp_consecutive_insertion = p;
            m.tp_consecutive_deletion = p;
            m.calculate_scores();
            m.fast_columns = fast;
            let mut w = SequenceWindow::new(mlen as usize);
            w.length = s.len();
            for (i, c) in s.bytes().enumerate() {
                w.seq[i] = symbol_for_char(c);
            }
            m.matrix.restart_matrix();
            let mut nan = false;
            for i in 0..s.len() as i32 {
                m.calculate_current_column(&w, i, None);
                let col = m.matrix.previous_column_index;
                nan |= m.matrix.score_column(col).iter().any(|&v| v < NEG_INF);
            }
            m.calculate_current_column_without_emission(None);
            let pc = m.matrix.previous_column_index;
            let best = m.matrix.best_row_at(pc);
            m.matrix.trace_from(pc, best, 1, None, None);
            (m.matrix.traceback[1..s.len() + 2].to_vec(), nan)
        };
        for fast in [false, true] {
            let (path, nan) = run(0.0, fast);
            assert!(!nan, "score out of range, fast = {fast}");
            assert_eq!(path, run(1e-30, fast).0);
        }
    }

    /// A negative indel count builds no indel cells, so every path must give
    /// the results of a count of 0 (the steady kernels once indexed rows that
    /// the layout does not have).
    #[test]
    fn negative_indel_counts_mean_none() {
        let s = mixed_sequence(500, 11, 7);
        let mlen = s.len() as i32 + 3;
        let run = |ins: i32, del: i32, fast: bool| {
            let mut m = ultra_model(12, ins, del, mlen, false, false);
            m.fast_columns = fast;
            let mut w = SequenceWindow::new(mlen as usize);
            (run_window(&mut m, &mut w, &s), m.matrix.cells_per_column)
        };
        for (ins, del) in [(-1, 3), (4, i32::MIN), (-7, -7), (i32::MIN, 10)] {
            let want = run(ins.max(0), del.max(0), false);
            assert_eq!(run(ins, del, false), want, "general path, -i {ins} -d {del}");
            assert_eq!(run(ins, del, true), want, "fast paths, -i {ins} -d {del}");
        }
    }

    /// The blocked kernel's emission cache gives what the general path gives
    /// from the live sequence: for a caller that writes each symbol just
    /// before its column, and for a second window written into the same
    /// buffer (as the window pool reuses buffers).
    #[test]
    fn emission_cache_follows_the_live_sequence() {
        let a = mixed_sequence(600, 30, 11);
        let b = mixed_sequence(600, 30, 12);
        let mlen = 603;
        let hash_columns = |m: &mut UModel, w: &SequenceWindow, n: usize, h: &mut u64| {
            for i in 0..n as i32 {
                m.calculate_current_column(w, i, None);
                let x = &m.matrix;
                for v in x.score_column(x.previous_column_index) {
                    *h = fold(*h, *v as u32 as u64);
                }
            }
        };
        for fast in [false, true] {
            let mut results = Vec::new();
            // Streaming: the window holds only the symbols written so far.
            let mut m = ultra_model(31, 10, 10, mlen, false, false);
            m.fast_columns = fast;
            let mut w = SequenceWindow::new(mlen as usize);
            w.length = a.len();
            m.matrix.restart_matrix();
            let mut h = 0u64;
            for (i, c) in a.bytes().enumerate() {
                w.seq[i] = symbol_for_char(c);
                m.calculate_current_column(&w, i as i32, None);
                let x = &m.matrix;
                for v in x.score_column(x.previous_column_index) {
                    h = fold(h, *v as u32 as u64);
                }
            }
            // Then a second window in the same buffer.
            for (i, c) in b.bytes().enumerate() {
                w.seq[i] = symbol_for_char(c);
            }
            m.matrix.restart_matrix();
            hash_columns(&mut m, &w, b.len(), &mut h);
            results.push(h);
            if !fast {
                continue;
            }
            // The same with every symbol written up front, general path.
            let mut g = ultra_model(31, 10, 10, mlen, false, false);
            g.fast_columns = false;
            let mut w2 = SequenceWindow::new(mlen as usize);
            w2.length = a.len();
            for (i, c) in a.bytes().enumerate() {
                w2.seq[i] = symbol_for_char(c);
            }
            g.matrix.restart_matrix();
            let mut h2 = 0u64;
            hash_columns(&mut g, &w2, a.len(), &mut h2);
            for (i, c) in b.bytes().enumerate() {
                w2.seq[i] = symbol_for_char(c);
            }
            g.matrix.restart_matrix();
            hash_columns(&mut g, &w2, b.len(), &mut h2);
            assert_eq!(results[0], h2, "blocked kernel with a streamed / reused window");
        }
    }

    /// take_exits keeps the first strictly greater exit, as one comparison
    /// per cell does: ties keep the earlier row.
    #[test]
    fn take_exits_keeps_the_first_strictly_greater() {
        let one_at_a_time = |exits: &[Score], mut best: Score, mut from: i32| {
            for (l, &e) in exits.iter().enumerate() {
                if e > best {
                    best = e;
                    from = 10 + l as i32;
                }
            }
            (best, from)
        };
        let cases: [(&[Score], Score); 6] = [
            (&[1, 3, 3, 2], 0),
            (&[3, 1, 3, 3], 0),
            (&[2, 2, 2, 2], 2),
            (&[0, 0, 0, 0], 0),
            (&[NEG_INF, 0, 1, 1], -1),
            (&[5], 4),
        ];
        for (exits, start) in cases {
            let (mut best, mut from) = (start, -1);
            take_exits(exits, &mut best, &mut from, 10);
            assert_eq!((best, from), one_at_a_time(exits, start, -1), "{exits:?} from {start}");
        }
    }

    /// The steady-state column gives the same scores and tracebacks, bit for
    /// bit, as the general path, for small and large periods, with indel
    /// counts below and above the order, with many states (13,796 for the
    /// largest shape), and with each model switch.
    #[test]
    fn steady_columns_match_general_path() {
        // (max period, insertions, deletions, sequence length)
        // Shapes on both sides of use_blocked_kernel, with exact blocks and
        // with remainders.
        let shapes = [
            (2, 0, 0, 300),
            (8, 3, 3, 400),
            (60, 3, 2, 500),
            (40, 5, 2, 400),
            (12, 20, 20, 400),
            (40, 4, 4, 400),
            (50, 9, 5, 500),
            (31, 10, 10, 700),
            (101, 10, 10, 1200),
            (300, 40, 8, 1400),
        ];
        for (si, &(mp, ins, del, n)) in shapes.iter().enumerate() {
            let s = mixed_sequence(n, (mp as usize - 1).max(1), 0x9e3779b97f4a7c15 ^ si as u64);
            let mlen = n as i32 + 3;
            for variant in 0..3 {
                let (adjmax, immediate) = match variant {
                    0 => (false, false),
                    1 => (true, false),
                    _ => (false, true),
                };
                let mut hashes = Vec::new();
                for fast in [false, true] {
                    let mut m = ultra_model(mp, ins, del, mlen, adjmax, immediate);
                    m.fast_columns = fast;
                    assert!(
                        (m.matrix.steady.min_previous_column as usize) + 10 < n,
                        "shape {si} never reaches a steady column"
                    );
                    let mut w = SequenceWindow::new(mlen as usize);
                    hashes.push((run_window(&mut m, &mut w, &s), m.matrix.traceback.clone()));
                }
                assert!(
                    hashes[0] == hashes[1],
                    "shape {:?} variant {variant}: steady columns differ from the general path",
                    shapes[si]
                );
            }
        }
    }

    /// The scores of the C++ constructor's defaults: log2 of each
    /// probability (in double from the float probabilities), rounded to
    /// 1/1024 bit. Expected values computed from the C++ formulas.
    #[test]
    fn constructor_scores_match_cpp() {
        let m = UModel::new(11, 10, 10, 20);
        assert_eq!((m.decay_score, m.decay_offset_score), (-156, -2845));
        assert_eq!(m.period_decay.to_bits(), 0xbe1ba6b5);
        assert_eq!(m.period_decay_offset.to_bits(), 0xc031d4b1);
        assert_eq!(m.tscore[0], [-15, -6803, NEG_INF, NEG_INF]);
        assert_eq!(m.tscore[1], [-5779, -223, -3929, -4426]);
        assert_eq!(m.tscore[2], [NEG_INF, 0, -3402, NEG_INF]);
        assert_eq!(m.tscore[3], [NEG_INF, 0, NEG_INF, -3402]);
        assert_eq!(m.mscore[0], [0, -1779, -2378, -1779, -2378]);
        assert_eq!(m.mscore[1], [0, -730, -3014, -3014, -3014]);
        assert_eq!(m.bscore, [0, -1779, -2378, -1779, -2378]);
    }

    #[test]
    fn ultra_scores_match_cpp() {
        let m = ultra_model(11, 10, 10, 20, false, false);
        assert_eq!((m.decay_score, m.decay_offset_score), (-240, -2532));
        assert_eq!(m.tscore[0], [-15, -6803, NEG_INF, NEG_INF]);
        assert_eq!(m.tscore[1], [-4426, -139, -5779, -5779]);
        assert_eq!(m.tscore[3], [NEG_INF, 0, NEG_INF, -5779]);
        assert_eq!(
            m.match_probabilities[1].map(f32::to_bits),
            [0x3f800000, 0x3f333333, 0x3dcccccd, 0x3dcccccd, 0x3dcccccd]
        );
        assert_eq!(m.mscore[2], [0, -3402, -527, -3402, -3402]);
        assert_eq!(m.bscore, [0, -2048, -2048, -2048, -2048]);
    }

    /// A probability of 0 scores ZERO_PROBABILITY_BITS, and the transitions
    /// the model does not have are NEG_INF.
    #[test]
    fn zero_probabilities_score_minus_64_bits() {
        let mut m = ultra_model(11, 10, 10, 20, false, false);
        m.period_decay = 0.85;
        m.tp_consecutive_insertion = 0.0;
        m.set_match_probabilities(1.0);
        m.calculate_scores();
        assert_eq!(m.tscore[2][2], -64 * 1024);
        assert_eq!(m.mscore[1][2], -64 * 1024);
        assert_eq!(m.tscore[0][2], NEG_INF);
        assert!(m.max_exact_columns() > 0);
    }

    /// The score range limits the matrix: the default model allows far more
    /// columns than any default buffer, and the limit falls as -p grows.
    #[test]
    fn max_exact_columns_shrinks_with_the_period() {
        let small = ultra_model(11, 10, 10, 20, false, false).max_exact_columns();
        let mut big = UModel::scores_only(2001, 10, 10);
        big.period_decay = 0.85;
        big.calculate_scores();
        assert!(small > 1_000_000, "{small}");
        assert!(big.max_exact_columns() < small);
        assert!(big.check_score_range(big.max_exact_columns()).is_ok());
        assert!(big.check_score_range(big.max_exact_columns() + 1).is_err());
    }

    /// The model charges the bases after an indel as matches. On `SEQ_A`
    /// that leaves columns 72 to 135 background.
    #[test]
    fn default_model_charges_indel_window_bases_as_matches() {
        let mlen = SEQ_A.len() as i32 + 3;
        let mut m = ultra_model(11, 10, 10, mlen, false, false);
        let mut w = SequenceWindow::new(mlen as usize);

        assert_eq!(run_window(&mut m, &mut w, SEQ_A), 0x3865e201ae19ae8);
        assert_eq!(m.matrix.score_at(140, 0), 23447);
        assert_eq!(m.matrix.score_at(140, 7), 6460);

        // The path out of the background row of the last column
        let pc = m.matrix.previous_column_index;
        m.matrix.trace_from(pc, 0, 1, None, None);
        let path = &m.matrix.traceback[73..137];
        assert!(path.iter().all(|&row| row == 0), "{:?}", path);

        assert_eq!(run_window(&mut m, &mut w, SEQ_B), 0xbfd1182ffc2d7d88);
    }

    /// Column hash of a model without indel cells, from this crate's model
    /// (whose output matches C++ ULTRA 1.4.1's).
    #[test]
    fn no_indel_model_columns() {
        let mlen = SEQ_A.len() as i32 + 3;
        let mut m = ultra_model(7, 0, 0, mlen, false, false);
        let mut w = SequenceWindow::new(mlen as usize);
        assert_eq!(run_window(&mut m, &mut w, SEQ_A), 0xf543665d15db80de);
    }

    /// Column hashes of the models with `adjust_for_maximum_period` and with
    /// `immediate_transition_to_repeat`, from this crate's model.
    #[test]
    fn adjusted_and_immediate_models() {
        let mlen = SEQ_B.len() as i32 + 3;
        let mut m = ultra_model(5, 2, 1, mlen, true, false);
        let mut w = SequenceWindow::new(mlen as usize);
        assert_eq!(run_window(&mut m, &mut w, SEQ_B), 0xc21a65b77fa259cc);
        assert_eq!(
            run_window(&mut m, &mut w, "ACGNACGACGACG"),
            0xc394ab0f875cb06a
        );
        // Entries past the second window are stale from the first.
        let trace = ints(
            "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 \
             0 2 2 2 2 2 2 2 2 2 2 2 0 0 0",
        );
        assert_eq!(m.matrix.traceback, trace);

        let mut m = ultra_model(9, 3, 2, mlen, false, true);
        assert_eq!(run_window(&mut m, &mut w, SEQ_B), 0x313d21708228c7ca);
    }

    /// Columns computed with a team of helpers (the wave), and the indel
    /// rows re-anchored with it, are bit for bit those of one thread.
    #[test]
    fn team_columns_match_one_thread() {
        use std::sync::atomic::AtomicBool;
        let s = mixed_sequence(3000, 200, 77);
        let mlen = s.len() as i32 + 3;
        let run = |team: Option<Arc<ColumnTeam>>| {
            let mut m = ultra_model(301, 10, 10, mlen, false, false);
            m.team = team;
            m.plan_team();
            assert!(m.splits_columns());
            let mut w = SequenceWindow::new(mlen as usize);
            w.length = s.len();
            for (i, c) in s.bytes().enumerate() {
                w.seq[i] = symbol_for_char(c);
            }
            m.matrix.restart_matrix();
            let mut i = 0;
            for chunk in [700, 300, 1000, 1000] {
                m.calculate_columns(&w, i, chunk);
                i += chunk;
                m.reanchor_indel_cells(&w);
            }
            let x = &m.matrix;
            let full = x.score_column(x.previous_column_index).to_vec();
            let hist = x.history.clone();
            (hist, x.traceback_matrix.clone(), full)
        };
        let alone = run(None);
        let team = Arc::new(ColumnTeam::new());
        team.open();
        let stop = Arc::new(AtomicBool::new(false));
        let helpers: Vec<_> = (0..3)
            .map(|_| {
                let (t, s) = (team.clone(), stop.clone());
                std::thread::spawn(move || t.help(Some(&s)))
            })
            .collect();
        while team.helpers() < 3 {
            std::thread::yield_now();
        }
        let shared = run(Some(team.clone()));
        stop.store(true, Ordering::Release);
        team.close();
        for h in helpers {
            h.join().unwrap();
        }
        assert!(alone.0 == shared.0, "history differs");
        assert!(alone.1 == shared.1, "tracebacks differ");
        assert!(alone.2 == shared.2, "last column differs");
    }

    /// The sparse walk gives the full kernel's background and match scores
    /// and pointers exactly (with integer scores its indel cells are the
    /// full kernel's, and the bound is exact).
    #[test]
    fn sparse_walk_follows_the_full_kernel() {
        use crate::sparse_walk::SparseWalk;
        let s = mixed_sequence(4000, 45, 5);
        let mlen = s.len() as i32 + 3;
        let mut w = SequenceWindow::new(mlen as usize);
        w.length = s.len();
        for (i, c) in s.bytes().enumerate() {
            w.seq[i] = symbol_for_char(c);
        }
        let mut full = ultra_model(46, 5, 5, mlen, false, false);
        let mut walk = ultra_model(46, 5, 5, mlen, false, false);
        full.matrix.restart_matrix();
        walk.matrix.restart_matrix();
        let mut sparse = SparseWalk::new(&walk);
        let n0 = sparse.back() + 10;
        for i in 0..s.len() {
            full.calculate_current_column(&w, i as i32, None);
        }
        for i in 0..n0 {
            walk.calculate_current_column(&w, i as i32, None);
        }
        assert!(sparse.can_start(&walk, &w, n0 as i32));
        sparse.start(&walk.matrix, &w.seq, n0 - 1, n0 as i64 - 1);
        for &y in &w.seq[n0..s.len()] {
            sparse.column(&mut walk.matrix, y);
            walk.matrix.move_matrix_forward();
        }
        let (a, b) = (&full.matrix, &walk.matrix);
        let tbr = a.traceback_rows();
        for col in n0 + 1..=s.len() {
            for o in 0..a.max_period {
                let (x, y) = (a.history_at(col, o), b.history_at(col, o));
                assert_eq!(x, y, "column {col} order {o}");
                let (p, q) = (a.traceback_matrix[col * tbr + o], b.traceback_matrix[col * tbr + o]);
                assert_eq!(p, q, "column {col} order {o}: pointers");
            }
        }
    }
}
