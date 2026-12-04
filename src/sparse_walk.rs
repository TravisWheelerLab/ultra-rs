//! The columns of a stream walking into the next chunk
//! ([`StreamScheduler`](crate::stream_scheduler)), at a fraction of the
//! cost: the background row and every match row and pointer, as the steady
//! kernels compute them, but the insertion and deletion cells of an order
//! only when a bound does not exclude them. Port of `SparseWalk.hpp`.
//!
//! In exact arithmetic an indel cell of order o is a telescoping sum (see
//! `first_insertion_score`, `first_deletion_score` in `umodel.rs`):
//! ```text
//!   I_ok(t) = M_o(t-o-k) + q_k(t),   D_ok(t) = M_o(t-o) + q'_k(t),
//! ```
//! q, q' being transition scores plus window sums of the emissions
//! `e_p(j) = diff[seq[j-p]][seq[j]]`, which prefix sums `S_p(j)` give in
//! O(1). Per column a window sum moves by at most `dc = max diff - min diff`
//! (a deletion has two windows), and `M_o(s) <= M_o(s+1) + beta` with
//! `beta = -tMaMa - min diff` (its stay candidate). So with `Qi`, `Qd` the
//! largest `q_k + k beta`, `q'_k` at the last column `t0` whose cells were
//! computed,
//! ```text
//!   every indel exit at t <= M_o(t-o) + max(Qi + (t-t0) dc, Qd + 2 (t-t0) dc)
//! ```
//! When that is below the order's fresh and stay candidates, no indel exit
//! can be the match cell's maximum, nor its pointer (it must be strictly
//! greater): the cells are not needed. Otherwise they are computed exactly
//! from the prefix sums (and `Qi`, `Qd` re-anchored). Inside arrays this
//! leaves a few dozen orders' cells per column out of `P (i + d)`.
//!
//! Every value is the same sum as the full kernel's, and scores are exact
//! integers (see [`Score`]), so the cells it computes are the full kernel's
//! and the bound is exact. The prefix sums and the bound are kept in 64
//! bits: they grow with the walk.

use crate::sequence_window::SequenceWindow;
use crate::symbol::Symbol;
use crate::umatrix::{Score, UMatrix, CT_BACKGROUND, CT_DELETION, CT_INSERTION, CT_MATCH, NEG_INF};
use crate::umodel::{times, UModel};

type F = Score;
/// Prefix sums and bounds
type W = i64;

/// Above any bound of SparseWalk (a bound not set yet)
const SPARSE_WALK_INF: W = i64::MAX / 4;

#[derive(Default)]
pub struct SparseWalk {
    p: usize,
    q: usize,
    d: usize,
    l: usize,
    r: usize,
    /// H row length.
    hp: usize,
    diff: [[F; 5]; 5],
    dc: W,
    /// `M_o(s) <= M_o(s + 1) + beta` (its stay candidate): the insertion
    /// parents `M_o(t - o - k)` are at most `M_o(t - o) + k * beta`.
    beta: W,
    t_bg_bg: F,
    t_ma_bg: F,
    t_bg_ma: F,
    t_ma_ma: F,
    t_in_ma: F,
    t_de_ma: F,
    decay_off: F,
    max_ins: usize,
    max_del: usize,
    /// Emissions by coordinate: `e[y][slot] = diff[seq at coordinate][y]`,
    /// each written at slot and slot + R so that any R entries back are
    /// contiguous.
    e: [Vec<F>; 5],
    /// Background row by coordinate, likewise.
    bg: Vec<F>,
    /// D rows of Q prefix sums, by coordinate % D.
    s: Vec<W>,
    /// `h[(col + o) % L][o] = M_o(col)`. L must be at least P + ins + 1: a
    /// column reads M_o up to o + ins columns back, and start fills L - 1.
    h: Vec<F>,
    stay: Vec<F>,
    mp: Vec<F>,
    mc: Vec<F>,
    ex_k: Vec<F>,
    fr_k: Vec<F>,
    r_i: Vec<W>,
    r_d: Vec<W>,
    t0: Vec<W>,
    ex: Vec<F>,
    from: Vec<i32>,
    rows: Vec<i32>,
    need: Vec<i32>,
    tau_i: Vec<W>,
    tau_d: Vec<W>,
    epoch: i64,
    /// Coordinate of the last column.
    last: i64,
}

impl SparseWalk {
    pub fn new(model: &UModel) -> Self {
        let mut w = SparseWalk::default();
        w.init(model);
        w
    }

    fn init(&mut self, m: &UModel) {
        let x = &m.matrix;
        let p = x.max_period;
        self.p = p;
        self.q = 2 * p + 1;
        self.d = p + x.max_deletions + x.max_insertions + 4;
        self.l = p + x.max_insertions + 4;
        self.max_ins = x.max_insertions;
        self.max_del = x.max_deletions;
        self.r = self.q + 2;
        let ts = &m.tscore;
        let (bg, ma, ins, del) =
            (CT_BACKGROUND as usize, CT_MATCH as usize, CT_INSERTION as usize, CT_DELETION as usize);
        self.t_bg_bg = ts[bg][bg];
        self.t_ma_bg = ts[ma][bg];
        self.t_bg_ma = ts[bg][ma];
        self.t_ma_ma = ts[ma][ma];
        self.t_in_ma = ts[ins][ma];
        self.t_de_ma = ts[del][ma];
        self.decay_off = m.decay_offset_score;
        let (mut lo, mut hi) = (W::MAX, W::MIN);
        for a in 0..5 {
            for b in 0..5 {
                self.diff[a][b] = m.mscore[a][b] - m.bscore[b];
                lo = lo.min(self.diff[a][b] as W);
                hi = hi.max(self.diff[a][b] as W);
            }
        }
        self.dc = hi - lo;
        self.beta = -(ts[ma][ma] as W) - lo;
        for y in 0..5 {
            self.e[y] = vec![0; 2 * self.r];
        }
        self.bg = vec![0; 2 * self.r];
        self.s = vec![0; self.d * self.q];
        self.hp = p + 16;
        self.h = vec![0; self.l * self.hp];
        self.mp = vec![0; p];
        self.mc = vec![0; p];
        self.ex_k = vec![0; p];
        self.fr_k = vec![0; p];
        self.r_i = vec![SPARSE_WALK_INF; p];
        self.r_d = vec![SPARSE_WALK_INF; p];
        self.t0 = vec![0; p];
        self.ex = vec![0; p];
        self.stay = vec![0; p];
        self.from = vec![0; p];
        self.rows = vec![0; p];
        self.need = vec![0; p];
        for o in 1..p {
            self.ex_k[o] = times(m.decay_score, o as i64);
            self.fr_k[o] = times(self.t_bg_bg, o as i64);
            self.rows[o] = x.match_rows[o] as i32;
        }
        let k_n = x.max_insertions.max(x.max_deletions) + 1;
        self.tau_i = vec![0; k_n];
        self.tau_d = vec![0; k_n];
        for k in 1..k_n {
            let mut s = ts[ma][ins] as W;
            if k > 1 {
                s += times(ts[ins][ins], k as i64 - 1) as W;
            }
            self.tau_i[k] = s;
            let mut d = ts[ma][del] as W;
            if k > 1 {
                d += times(ts[del][del], k as i64 - 1) as W;
            }
            self.tau_d[k] = d;
        }
    }

    /// Descending: coordinate `a - o` is at `slot(a) + o` (or `+ o - R`,
    /// written twice).
    #[inline(always)]
    fn slot(&self, a: i64) -> usize {
        self.r - 1 - (a % self.r as i64) as usize
    }

    #[inline(always)]
    fn s_row(&self, a: i64) -> usize {
        (a % self.d as i64) as usize * self.q
    }

    fn put_symbol(&mut self, a: i64, s: Symbol) {
        let k = self.slot(a);
        let r = self.r;
        for y in 0..5 {
            let v = self.diff[s as usize][y];
            self.e[y][k] = v;
            self.e[y][k + r] = v;
        }
    }

    fn put_bg(&mut self, a: i64, v: F) {
        let k = self.slot(a);
        self.bg[k] = v;
        self.bg[k + self.r] = v;
    }

    fn push_s(&mut self, a: i64, y: Symbol, first: bool) {
        let q = self.q;
        let n = self.s_row(a);
        if first {
            for v in &mut self.s[n + 1..n + q] {
                *v = 0;
            }
            return;
        }
        let p = self.s_row(a - 1);
        let ey = self.slot(a);
        for k in 1..q {
            self.s[n + k] = self.s[p + k] + self.e[y as usize][ey + k] as W;
        }
    }

    /// Whether the column of buffer index `i` can be computed by this kernel:
    /// a steady column (all its look-backs in the matrix) of a model this
    /// kernel follows.
    pub fn can_start(&self, m: &UModel, w: &SequenceWindow, i: i32) -> bool {
        !m.immediate_transition_to_repeat && m.fast_columns && m.column_is_steady(w.max_length + 1, i)
    }

    /// Symbols (and matrix columns) [`start`](Self::start) looks back at.
    pub fn back(&self) -> usize {
        self.r.max(self.d + self.q) + 2
    }

    /// Takes over from the matrix: its last column is that of coordinate `a`
    /// (buffer index `i` of `seq`).
    pub fn start(&mut self, x: &UMatrix, seq: &[Symbol], i: usize, a: i64) {
        let prev = x.previous_column_index;
        // symbols and prefix rows, oldest first as column does: the row of
        // coordinate c reads the symbols up to Q - 1 before c, more than the
        // R the ring holds back from a (back() covers D + Q)
        let back = (self.d + self.q - 2) as i64;
        let mut k = back;
        while k >= 0 {
            self.put_symbol(a - k, seq[i - k as usize]);
            if k < self.d as i64 {
                self.push_s(a - k, seq[i - k as usize], k == self.d as i64 - 1);
            }
            k -= 1;
        }
        let mut k = self.p as i64 + 1;
        while k >= 0 {
            self.put_bg(a - k, x.history_at(prev - k as usize, 0));
            k -= 1;
        }
        let l = self.l as i64;
        for j in 0..self.l - 1 {
            for o in 1..self.p {
                let row = ((a - j as i64 + o as i64) % l) as usize;
                self.h[row * self.hp + o] = x.history_at(prev - j, o);
            }
        }
        for o in 1..self.p {
            self.mp[o] = x.history_at(prev, o);
            self.r_i[o] = SPARSE_WALK_INF;
            self.r_d[o] = SPARSE_WALK_INF;
            self.t0[o] = 0;
        }
        self.epoch = a;
        self.last = a;
    }

    /// The column of coordinate `a = last + 1`, symbol `y`, into the
    /// matrix's current column.
    pub fn column(&mut self, x: &mut UMatrix, y: Symbol) {
        let a = self.last + 1;
        let ap = self.last;
        let p_n = self.p;
        let l = self.l;
        self.put_symbol(a, y);
        self.push_s(a, y, false);
        let cur = x.current_column_index;
        let stride = x.history_stride();
        let es_at = self.slot(a); // es[o] = e[y][es_at + o]
        let bq_at = self.slot(a); // bq[j] = bg(a - j) = bg[bq_at + j]
        let max_ins = self.max_ins;
        let es = &self.e[y as usize][es_at..];
        let bq = &self.bg[bq_at..];
        let mp = &self.mp;
        let ek = &self.ex_k;
        // background row: order 1 first (its fresh reads the live row)
        let mut bg = bq[1] + self.t_bg_bg;
        let mut bg_from = 0i32;
        {
            let mut s1 = mp[1] + self.t_ma_bg;
            s1 += ek[1];
            s1 += self.decay_off;
            if s1 > bg {
                bg = s1;
                bg_from = self.rows[1];
            }
            let mut z = bg;
            z += self.fr_k[1];
            let f = z + self.t_bg_ma + es[1];
            let st = mp[1] + self.t_ma_ma + es[1];
            let mut b = f;
            let mut fr = 0;
            if st > b {
                b = st;
                fr = self.rows[1];
            }
            self.mc[1] = b;
            self.from[1] = fr;
            self.need[1] = 1;
        }
        let (off, tmb) = (self.decay_off, self.t_ma_bg);
        for o in 2..p_n {
            let mut s = mp[o] + tmb;
            s += ek[o];
            s += off;
            self.ex[o] = s;
        }
        let mut mx = NEG_INF;
        {
            // 8 running maxima (max is exact, so the order does not matter)
            let mut m8 = [NEG_INF; 8];
            let mut o = 2;
            while o + 8 <= p_n {
                for (l8, m) in m8.iter_mut().enumerate() {
                    let v = self.ex[o + l8];
                    *m = if *m > v { *m } else { v };
                }
                o += 8;
            }
            while o < p_n {
                let v = self.ex[o];
                mx = if mx > v { mx } else { v };
                o += 1;
            }
            for &m in &m8 {
                mx = if mx > m { mx } else { m };
            }
        }
        if mx > bg {
            let mut o = 2;
            while self.ex[o] != mx {
                o += 1;
            }
            bg = mx;
            bg_from = self.rows[o];
        }
        // match rows and the bound test
        let hp_row = (ap % l as i64) as usize;
        let hrow = |back: usize| -> usize { (if hp_row >= back { hp_row - back } else { hp_row + l - back }) * self.hp };
        let h_d = hrow(0);
        let apw: W = ap - self.epoch;
        {
            for o in 2..p_n {
                let z = bq[o - 1] + self.fr_k[o];
                let f_n = z + self.t_bg_ma;
                let f = f_n + es[o];
                let s_n = mp[o] + self.t_ma_ma;
                let s = s_n + es[o];
                self.mc[o] = if s > f { s } else { f };
                self.stay[o] = if s > f { 1 } else { 0 };
                // (ex reused as scratch)
                self.ex[o] = if f_n > s_n { f_n } else { s_n };
            }
            for o in 2..p_n {
                let lim = self.ex[o] as W;
                let drift = (apw - self.t0[o]) * self.dc;
                let hd = self.h[h_d + o] as W;
                let b_i = hd + (self.r_i[o] + drift) + self.t_in_ma as W;
                let b_d = hd + (self.r_d[o] + 2 * drift) + self.t_de_ma as W;
                let bb = if b_i > b_d { b_i } else { b_d };
                // An exit needs to be strictly greater than lim (plus the
                // emission both add); this also computes the cells when it
                // could only tie.
                self.need[o] = if bb >= lim { 1 } else { 0 };
            }
        }
        // exact indel exits where needed
        let r1 = self.s_row(ap);
        let sh = (ap % self.d as i64) as usize; // row of ap
        let d_n = self.d;
        let q_n = self.q;
        let sback = |back: usize| -> usize { (if sh >= back { sh - back } else { sh + d_n - back }) * q_n };
        for o in 2..p_n {
            if self.need[o] == 0 {
                continue;
            }
            let n_ins = max_ins.min(o - 1);
            let n_del = self.max_del.min(o - 1);
            let r = self.rows[o] as usize;
            let e = es[o];
            let mut best = self.mc[o];
            let mut bf = if self.stay[o] != 0 { r as i32 } else { 0 };
            let (mut ri, mut rd) = (-SPARSE_WALK_INF, -SPARSE_WALK_INF);
            let r_o1 = sback(o);
            let o_ma = times(self.t_ma_ma, o as i64) as W;
            for k in 1..=n_ins {
                let par = self.h[hrow(k) + o];
                let rel = self.tau_i[k] + o_ma + (self.s[r1 + o + k] - self.s[r_o1 + o + k]);
                let v = (par as W + rel) as F;
                let exv = v + self.t_in_ma + e;
                if exv > best {
                    best = exv;
                    bf = (r + k) as i32;
                }
                ri = ri.max(v as W - par as W + k as W * self.beta);
            }
            let par_d = self.h[h_d + o];
            for k in 1..=n_del {
                let rk1 = sback(k);
                let rel = self.tau_d[k]
                    + o_ma
                    + (self.s[rk1 + o - k] - self.s[r_o1 + o - k])
                    + (self.s[r1 + 2 * o - k] - self.s[rk1 + 2 * o - k]);
                let v = (par_d as W + rel) as F;
                let exv = v + self.t_de_ma + e;
                if exv > best {
                    best = exv;
                    bf = (r + n_ins + k) as i32;
                }
                rd = rd.max(v as W - par_d as W);
            }
            self.mc[o] = best;
            self.from[o] = bf;
            self.r_i[o] = ri;
            self.r_d[o] = rd;
            self.t0[o] = apw;
        }
        // store
        let ha = (a % l as i64) as usize;
        let tbr = x.traceback_rows();
        for o in 1..p_n {
            x.traceback_matrix[cur * tbr + o] =
                if self.need[o] != 0 { self.from[o] } else if self.stay[o] != 0 { self.rows[o] } else { 0 };
            let mut w = ha + o;
            if w >= l {
                w -= l;
            }
            self.h[w * self.hp + o] = self.mc[o];
            x.history[o * stride + cur] = self.mc[o];
        }
        x.traceback_matrix[cur * tbr] = bg_from;
        x.history[cur] = bg;
        x.score_column_mut(cur)[0] = bg;
        self.put_bg(a, bg);
        std::mem::swap(&mut self.mp, &mut self.mc);
        self.last = a;
    }

    /// The match rows of the matrix's last column, so that the full kernel
    /// can go on (after `UModel::reanchor_indel_cells` for its indel rows).
    pub fn finish(&self, x: &mut UMatrix) {
        let prev = x.previous_column_index;
        let c = x.score_column_mut(prev);
        for o in 1..self.p {
            c[self.rows[o] as usize] = self.mp[o];
        }
    }
}
