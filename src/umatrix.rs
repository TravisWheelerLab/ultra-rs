//! Cell descriptions and the DP matrix used by ULTRA. Port of
//! `umatrix.hpp` / `umatrix.cpp`.
//!
//! The C++ keeps a score for every cell of every column. Only the
//! background and match rows of a column are ever read once the next
//! column is complete (the DP's look-backs, the tracebacks and the repeat
//! scores all go through them; an insertion or deletion row is read only by
//! the column after it). So `UMatrix` keeps:
//! - every row of the previous and the current column (`full_columns`);
//! - the background and match rows of every column (`history`), one score
//!   per order with the background in slot 0, `max_period + 1` per column;
//! - a traceback matrix of `i32`, `max_period + 1` rows per column. Row `k`
//!   of a traceback column records which cell order-`k` was reached from, so
//!   it does not describe every cell, only the background row (row 0) and one
//!   row per period. Entries are cell ids, which can exceed 65,535 for long
//!   periods with many indel states, so they stay 32-bit.
//!
//! ULTRA 1.4 keeps the same layout. With the default 10 insertion and 10
//! deletion states this is about 20 times less memory than keeping every
//! row.
//!
//! The matrix holds `length` columns, not the whole sequence: a
//! [`SequenceStream`](crate::sequence_stream::SequenceStream) drops the
//! columns it no longer needs ([`UMatrix::shift_columns`]). The streaming
//! operations ([`UMatrix::trace_from`], [`UMatrix::survivors`],
//! [`UMatrix::settled`]) follow the traceback paths backwards.
//!
//! The C++ keeps per-column pointer tables (`scoreColumns`,
//! `tracebackColumns`) and `current*`/`previous*` column pointers. Here a
//! column is addressed by index and the slices come from accessor methods
//! ([`UMatrix::score_column`], [`UMatrix::current_score_column`], ...).

use std::sync::Arc;

use crate::error::UltraError;

/*** SCORES ***/

/// Scores are integers (C++ `score_t`): log2 odds in units of
/// 1 / [`SCORE_SCALE`]. The model's scores are rounded to these units
/// ([`UModel::calculate_scores`](crate::umodel::UModel::calculate_scores)),
/// so every sum is exact, and the result does not depend on where the scores
/// were last shifted (`SequenceStream::shift`), on the matrix buffer or on
/// the threads.
pub type Score = i32;
pub const SCORE_SCALE: f64 = 1024.0;
/// A cell no path reaches yet (before its first column): below every score a
/// path can have, with room to add a few transitions without overflowing.
pub const NEG_INF: Score = -(3 << 29); // -1.6e9
/// The score of a probability of 0 (such as `--ii 0` or `-m 1`), in bits:
/// finite, so that sums of scores stay exact and in range, and low enough
/// that a path almost never takes it.
pub const ZERO_PROBABILITY_BITS: f64 = -64.0;
/// Every score the matrix holds lies between `-MAX_SCORE_BELOW` and
/// `MAX_SCORE_ABOVE`: above `NEG_INF`, and clear of overflow when a few
/// transitions and emissions are added (checked for the model and buffer by
/// [`UModel::check_score_range`](crate::umodel::UModel::check_score_range)).
pub const MAX_SCORE_BELOW: f64 = 1.4e9;
pub const MAX_SCORE_ABOVE: f64 = 1.9e9;

/// Score units to log2 odds, exactly (as a double).
#[inline(always)]
pub fn score_bits(units: i64) -> f64 {
    units as f64 / SCORE_SCALE
}

/// Cell type (C++ `cell_type`, an `unsigned char`).
pub type CellType = u8;

pub const CT_BACKGROUND: CellType = 0;
pub const CT_MATCH: CellType = 1;
pub const CT_INSERTION: CellType = 2;
pub const CT_DELETION: CellType = 3;

/// Description of one row of a score column (C++ `cell`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Cell {
    /// What type of cell this is (`CT_*`).
    pub cell_type: CellType,
    /// The row of the parent match cell (0 for background and match cells).
    pub parent_index: i32,
    /// Period (or the parent period, for indel cells).
    pub order: i32,
    /// Which indel this row represents (1-based; 0 for non-indel cells).
    pub indel_number: i32,
}

/// A vector of `n` zeros, or `None` if `n` is `None` or the memory cannot be
/// had. (Zeroed memory from the allocator, as `vec![0; n]` gets it, so that
/// pages are only touched when they are used.)
fn zeroed<T: Copy + Default>(n: Option<usize>) -> Option<Vec<T>> {
    let n = n?;
    if n == 0 {
        return Some(Vec::new());
    }
    let layout = std::alloc::Layout::array::<T>(n).ok()?;
    // SAFETY: the layout has a non-zero size; all-zero bits are a valid i32
    // (the only type this is used with), and the vector
    // takes ownership of an allocation made with the global allocator and
    // the layout of exactly n elements.
    unsafe {
        let p = std::alloc::alloc_zeroed(layout) as *mut T;
        if p.is_null() {
            return None;
        }
        Some(Vec::from_raw_parts(p, n, n))
    }
}

/// A background or match cell: its column and order (C++ `UMatrix::CellAt`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CellAt {
    pub col: usize,
    pub order: i32,
}

/// A run of pending columns of one order (see [`UMatrix::settled`]).
#[derive(Debug, Clone, Copy)]
struct Run {
    lo: i64,
    hi: i64,
}

/// Marks columns `a..=b` of order `o` pending in `runs` (see
/// [`UMatrix::settled`]), merging with the runs it overlaps or touches.
/// Returns true (and marks nothing) if `a` is before `low`.
fn settle_add(runs: &mut [Vec<Run>], list: &mut Vec<i32>, o: i32, a: i64, b: i64, low: i64) -> bool {
    let (mut a, mut b) = (a, b);
    if a < low {
        return true;
    }
    let r = &mut runs[o as usize];
    if r.is_empty() {
        list.push(o);
    }
    let mut k = 0usize;
    while k < r.len() && r[k].lo > b + 1 {
        k += 1;
    }
    let mut e = k;
    while e < r.len() && r[e].hi + 1 >= a {
        a = a.min(r[e].lo);
        b = b.max(r[e].hi);
        e += 1;
    }
    if e > k {
        r[k] = Run { lo: a, hi: b };
        r.drain(k + 1..e);
    } else {
        r.insert(k, Run { lo: a, hi: b });
    }
    false
}

/// The DP matrix (C++ `UMatrix`).
#[derive(Debug, Clone)]
pub struct UMatrix {
    /// Orders, with the background: `-p + 1`.
    pub max_period: usize,
    /// Max insertion is included.
    pub max_insertions: usize,
    /// Max deletion is included.
    pub max_deletions: usize,

    /// Number of columns in the matrix.
    pub length: usize,
    /// Number of rows in a score column.
    pub cells_per_column: usize,

    /// Every row of the previous and the current column: column `c` is slot
    /// `c % 2`, `[slot * cells_per_column, (slot + 1) * cells_per_column)`.
    pub full_columns: Vec<Score>,
    /// Background and match rows of every column, stored by order: order `o`
    /// (0 is the background row) of column `c` is at
    /// `o * history_stride() + c`. `history_rows()` orders of `length + 1`
    /// columns. Written when a column is complete. Order-major so that the
    /// look-backs of one order's indel cells are contiguous.
    pub history: Vec<Score>,
    /// The row of each order's match cell, `max_period` entries; entry 0 is
    /// the background row.
    pub match_rows: Vec<usize>,
    /// Flat traceback storage, `(max_period + 1) * (length + 1)` ints. Column
    /// `c` occupies `[c * (max_period + 1), (c + 1) * (max_period + 1))`.
    pub traceback_matrix: Vec<i32>,

    pub current_column_index: usize,
    pub previous_column_index: usize,

    /// One entry per row, `cells_per_column` entries. Shared with the path
    /// views ([`UMatrix::path_view`]).
    pub cell_descriptions: Arc<[Cell]>,

    /// The traceback path: the row of every column, written by
    /// [`trace_from`](Self::trace_from). `length + 2` entries, zeroed at
    /// construction.
    pub traceback: Vec<i32>,

    /// Set for a path view: [`score_at`](Self::score_at) returns
    /// `path_scores[col]`.
    pub path_scores: Option<Vec<f64>>,

    /// [`max_traceback_jump`](Self::max_traceback_jump).
    max_jump: i64,
    /// [`survivors`](Self::survivors) work space: the paths pending at each
    /// column, by column modulo its size, and the last visit of each order.
    survivor_ring: Vec<Vec<i32>>,
    survivor_stamp: Vec<u64>,
    stamp: u64,
    /// [`settled`](Self::settled) work space: the runs of columns pending in
    /// each order, and the orders with any.
    settle_runs: Vec<Vec<Run>>,
    settle_list: Vec<i32>,

    /// Where every cell of a column is past its warm-up, so that
    /// `UModel::calculate_current_column` can take its steady-state path.
    /// Set by [`UMatrix::create_matrix`].
    pub steady: SteadyState,
}

/// Bounds past which no cell of a column takes a warm-up branch, every
/// look-back column lies at or before the current one without wrapping, and
/// every sequence index is in range. Derived from the cell layout.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SteadyState {
    /// The previous column index must be greater than this.
    pub min_previous_column: i64,
    /// The largest `d` any cell passes to `PreviousScore`.
    pub max_lookback: i64,
    /// The largest distance any cell reads back from the current symbol.
    pub max_sequence_back: i64,
    /// The same three bounds for the cells of orders `1..=o` only, entry `o`
    /// (entry 0 is all zeros). Each is non-decreasing in `o`, so in a column
    /// that is not yet steady the orders that are form a prefix.
    pub by_order: Vec<OrderBounds>,
}

/// [`SteadyState`]'s bounds for the cells of a prefix of orders.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct OrderBounds {
    pub min_previous_column: i64,
    pub max_lookback: i64,
    pub max_sequence_back: i64,
}

impl SteadyState {
    /// The bounds for the cells in `desc`. A match cell of order `o` needs
    /// `matind >= o`, looks back `o - 1` columns and reads `o` symbols back.
    /// An insertion `(o, k)` needs `matind > 2o + k + 1`, looks back
    /// `o + k + 1` and reads `2o + k` back. A deletion `(o, k)` needs
    /// `matind > 3o`, looks back `o + 1` and reads `2o` back.
    pub fn for_cells(desc: &[Cell]) -> Self {
        let mut s = SteadyState::default();
        let max_order = desc.iter().map(|d| d.order.max(0) as usize).max().unwrap_or(0);
        let mut by_order = vec![OrderBounds::default(); max_order + 1];
        for d in desc {
            let (o, k) = (d.order as i64, d.indel_number as i64);
            let (min_prev, lookback, seq_back) = match d.cell_type {
                CT_MATCH => (o - 1, o - 1, o),
                CT_INSERTION => (2 * o + k + 1, o + k + 1, 2 * o + k),
                CT_DELETION => (3 * o, o + 1, 2 * o),
                _ => (0, 0, 0),
            };
            s.min_previous_column = s.min_previous_column.max(min_prev);
            s.max_lookback = s.max_lookback.max(lookback);
            s.max_sequence_back = s.max_sequence_back.max(seq_back);
            let b = &mut by_order[d.order.max(0) as usize];
            b.min_previous_column = b.min_previous_column.max(min_prev);
            b.max_lookback = b.max_lookback.max(lookback);
            b.max_sequence_back = b.max_sequence_back.max(seq_back);
        }
        // Prefix maxima: entry o covers orders 1..=o.
        for o in 1..by_order.len() {
            let p = by_order[o - 1];
            let b = &mut by_order[o];
            b.min_previous_column = b.min_previous_column.max(p.min_previous_column);
            b.max_lookback = b.max_lookback.max(p.max_lookback);
            b.max_sequence_back = b.max_sequence_back.max(p.max_sequence_back);
        }
        s.by_order = by_order;
        s
    }
}

impl UMatrix {
    /// As [`try_new`](Self::try_new); panics when the memory cannot be had.
    pub fn new(maximum_period: i32, maximum_insertions: i32, maximum_deletions: i32, matrix_length: i32) -> Self {
        Self::try_new(maximum_period, maximum_insertions, maximum_deletions, matrix_length)
            .unwrap_or_else(|e| panic!("{e}"))
    }

    /// C++ `UMatrix(maximumPeriod, maximumInsertions, maximumDeletions,
    /// matrixLength)`. An error if the memory cannot be had.
    pub fn try_new(
        maximum_period: i32,
        maximum_insertions: i32,
        maximum_deletions: i32,
        matrix_length: i32,
    ) -> Result<Self, UltraError> {
        // int -> unsigned long long, as the C++ assignments do. A negative
        // indel count builds no indel cells (create_matrix narrows it back to
        // int), so it is stored as 0: the steady-state kernels take their
        // per-order cell counts from these fields and must agree with the
        // layout.
        let mut m = UMatrix {
            max_period: maximum_period as i64 as u64 as usize,
            max_insertions: maximum_insertions.max(0) as usize,
            max_deletions: maximum_deletions.max(0) as usize,
            length: matrix_length as i64 as u64 as usize,
            cells_per_column: 0,
            full_columns: Vec::new(),
            history: Vec::new(),
            match_rows: Vec::new(),
            traceback_matrix: Vec::new(),
            current_column_index: 0,
            previous_column_index: 0,
            cell_descriptions: Arc::from(Vec::new()),
            traceback: Vec::new(),
            path_scores: None,
            max_jump: 0,
            survivor_ring: Vec::new(),
            survivor_stamp: Vec::new(),
            stamp: 0,
            settle_runs: Vec::new(),
            settle_list: Vec::new(),
            steady: SteadyState::default(),
        };
        m.create_matrix()?;
        Ok(m)
    }

    /// Rows per traceback column (`max_period + 1`).
    #[inline(always)]
    pub fn traceback_rows(&self) -> usize {
        self.max_period + 1
    }

    /// Scores per column in `history` (`max_period + 1`).
    #[inline(always)]
    pub fn history_rows(&self) -> usize {
        self.max_period + 1
    }

    /// Distance in `history` between orders (`length + 1` columns).
    #[inline(always)]
    pub fn history_stride(&self) -> usize {
        self.length + 1
    }

    /// Whether every row of column `col` is kept: the previous or the
    /// current column.
    #[inline(always)]
    pub fn is_full_column(&self, col: usize) -> bool {
        col == self.current_column_index || col == self.previous_column_index
    }

    /// Every row of score column `col` (C++ `scoreColumns[col]`). Only the
    /// previous and the current column have every row; panics for others
    /// (their background and match rows are in [`score_at`](Self::score_at)).
    #[inline]
    pub fn score_column(&self, col: usize) -> &[Score] {
        assert!(self.is_full_column(col), "column {col} keeps only its background and match rows");
        let n = self.cells_per_column;
        let slot = col & 1;
        &self.full_columns[slot * n..(slot + 1) * n]
    }

    #[inline]
    pub fn score_column_mut(&mut self, col: usize) -> &mut [Score] {
        assert!(self.is_full_column(col), "column {col} keeps only its background and match rows");
        let n = self.cells_per_column;
        let slot = col & 1;
        &mut self.full_columns[slot * n..(slot + 1) * n]
    }

    /// The background (`order` 0) or order-`order` match score of column
    /// `col`.
    #[inline(always)]
    pub fn history_at(&self, col: usize, order: usize) -> Score {
        self.history[order * self.history_stride() + col]
    }

    /// Copies the background and match rows of column `col`, which must be
    /// complete and full, into `history`.
    #[inline]
    pub fn record_history(&mut self, col: usize) {
        let n = self.cells_per_column;
        let stride = self.history_stride();
        let slot = col & 1;
        let full = &self.full_columns[slot * n..(slot + 1) * n];
        for (o, &r) in self.match_rows.iter().enumerate() {
            self.history[o * stride + col] = full[r];
        }
    }

    /// Traceback column `col` (C++ `tracebackColumns[col]`), `max_period + 1`
    /// entries.
    #[inline]
    pub fn traceback_column(&self, col: usize) -> &[i32] {
        let n = self.traceback_rows();
        &self.traceback_matrix[col * n..(col + 1) * n]
    }

    #[inline]
    pub fn traceback_column_mut(&mut self, col: usize) -> &mut [i32] {
        let n = self.traceback_rows();
        &mut self.traceback_matrix[col * n..(col + 1) * n]
    }

    /// The score of `row` in column `col` in bits: [`score_at`](Self::score_at),
    /// or for a path view the path's score at `col` (exact either way).
    #[inline]
    pub fn bits_at(&self, col: usize, row: usize) -> f64 {
        if let Some(ps) = &self.path_scores {
            return ps[col];
        }
        score_bits(self.score_at(col, row) as i64)
    }

    /// The score of `row` in column `col`. Background and match rows are
    /// kept for every column; insertion and deletion rows only for the
    /// previous and the current column (panics otherwise). Not for a path
    /// view (see [`bits_at`](Self::bits_at)).
    #[inline]
    pub fn score_at(&self, col: usize, row: usize) -> Score {
        debug_assert!(self.path_scores.is_none(), "score_at on a path view");
        let d = self.cell_descriptions[row];
        if d.cell_type == CT_MATCH || d.cell_type == CT_BACKGROUND {
            self.history_at(col, d.order as usize)
        } else {
            assert!(
                self.is_full_column(col),
                "UMatrix: column {col} keeps only its background and match rows"
            );
            self.score_column(col)[row]
        }
    }

    /// C++ `tracebackColumns[col][row]`.
    #[inline]
    pub fn traceback_at(&self, col: usize, row: usize) -> i32 {
        self.traceback_matrix[col * self.traceback_rows() + row]
    }

    /// C++ `currentScoreColumn`.
    #[inline]
    pub fn current_score_column(&self) -> &[Score] {
        self.score_column(self.current_column_index)
    }

    #[inline]
    pub fn current_score_column_mut(&mut self) -> &mut [Score] {
        self.score_column_mut(self.current_column_index)
    }

    /// C++ `previousScoreColumn`.
    #[inline]
    pub fn previous_score_column(&self) -> &[Score] {
        self.score_column(self.previous_column_index)
    }

    #[inline]
    pub fn previous_score_column_mut(&mut self) -> &mut [Score] {
        self.score_column_mut(self.previous_column_index)
    }

    /// C++ `currentTracebackColumn`.
    #[inline]
    pub fn current_traceback_column(&self) -> &[i32] {
        self.traceback_column(self.current_column_index)
    }

    #[inline]
    pub fn current_traceback_column_mut(&mut self) -> &mut [i32] {
        self.traceback_column_mut(self.current_column_index)
    }

    /// C++ `previousTracebackColumn`.
    #[inline]
    pub fn previous_traceback_column(&self) -> &[i32] {
        self.traceback_column(self.previous_column_index)
    }

    #[inline]
    pub fn previous_traceback_column_mut(&mut self) -> &mut [i32] {
        self.traceback_column_mut(self.previous_column_index)
    }

    /// The current column is complete: the next one becomes current.
    #[inline]
    pub fn move_matrix_forward(&mut self) {
        self.previous_column_index = self.current_column_index;
        self.current_column_index += 1;
    }

    /// Makes `col` the current column, after columns up to `col - 1` were
    /// filled in place, as [`move_matrix_forward`](Self::move_matrix_forward)
    /// after each would.
    pub fn move_to(&mut self, col: usize) {
        assert!(col >= 1);
        self.previous_column_index = col - 1;
        self.current_column_index = col;
    }

    /// The score of `row` in the column `d` before the current one (`d = 0`
    /// is the current column, read as it is being filled), or `NEG_INF` if
    /// `d >= length`.
    #[inline]
    pub fn previous_score(&self, row: i32, d: i32) -> Score {
        let mut s = NEG_INF;
        // int d compared with unsigned long long length.
        if (d as i64 as u64) < self.length as u64 {
            let c = self.current_column_index.wrapping_sub(d as i64 as usize);
            s = if c == self.current_column_index {
                self.current_score_column()[row as usize]
            } else {
                self.score_at(c, row as usize)
            };
        }
        s
    }

    /// C++ `RestartMatrix`: makes column 0 the previous column and column 1
    /// the current one, and zeroes column 0 of both matrices. Other columns
    /// and `traceback` are left as they are.
    pub fn restart_matrix(&mut self) {
        self.current_column_index = 1;
        self.previous_column_index = 0;

        self.score_column_mut(0).fill(0);
        let stride = self.history_stride();
        for o in 0..self.history_rows() {
            self.history[o * stride] = 0;
        }
        let tbr = self.traceback_rows();
        self.traceback_matrix[..tbr].fill(0);
    }

    /// C++ `CreateMatrix`: builds the cell descriptions and allocates and
    /// initialises the matrices.
    ///
    /// Row layout: row 0 is the background cell. Then for each period
    /// `i` in `1..max_period`: one `CT_MATCH` row (order `i`), then
    /// `min(max_insertions, i - 1)` `CT_INSERTION` rows (indel 1, 2, ...),
    /// then `min(max_deletions, i - 1)` `CT_DELETION` rows, all with
    /// `parent_index` = that match row.
    pub fn create_matrix(&mut self) -> Result<(), UltraError> {
        let max_period = self.max_period as u64;
        let max_ins = self.max_insertions as u64;
        let max_del = self.max_deletions as u64;

        // Count the cells. Comparisons are int vs unsigned long long.
        let mut number_of_cells: i32 = 0;
        let mut i: i32 = 0;
        while (i as i64 as u64) < max_period {
            number_of_cells += 1;

            if (i as i64 as u64) <= max_ins {
                if i > 1 {
                    number_of_cells += i - 1;
                }
            } else {
                number_of_cells = (number_of_cells as i64 as u64).wrapping_add(max_ins) as i32;
            }

            if (i as i64 as u64) <= max_del {
                if i > 1 {
                    number_of_cells += i - 1;
                }
            } else {
                number_of_cells = (number_of_cells as i64 as u64).wrapping_add(max_del) as i32;
            }
            i += 1;
        }

        // The C++ allocates number_of_cells + 1 descriptions; the last is
        // never written or read. Here the vector is truncated to the cells
        // actually built.
        let mut desc: Vec<Cell> = Vec::with_capacity(number_of_cells as usize + 1);

        desc.push(Cell {
            cell_type: CT_BACKGROUND,
            parent_index: 0,
            order: 0,
            indel_number: 0,
        });

        let mut i: i32 = 1;
        while (i as i64 as u64) < max_period {
            let match_index = desc.len() as i32;

            desc.push(Cell {
                cell_type: CT_MATCH,
                parent_index: 0,
                order: i,
                indel_number: 0,
            });

            // unsigned long long -> int
            let mut num_ins = max_ins as i32;
            let mut num_del = max_del as i32;

            if num_ins >= i {
                num_ins = i - 1;
            }

            if num_del >= i {
                num_del = i - 1;
            }

            for j in 0..num_ins {
                desc.push(Cell {
                    cell_type: CT_INSERTION,
                    parent_index: match_index,
                    order: i,
                    indel_number: j + 1,
                });
            }

            for j in 0..num_del {
                desc.push(Cell {
                    cell_type: CT_DELETION,
                    parent_index: match_index,
                    order: i,
                    indel_number: j + 1,
                });
            }
            i += 1;
        }

        self.cells_per_column = desc.len();
        // The longest jump an indel row makes in the traceback (see
        // trace_from)
        self.max_jump = desc
            .iter()
            .map(|d| match d.cell_type {
                CT_INSERTION => (d.order + d.indel_number) as i64,
                CT_DELETION => d.order as i64,
                _ => 0,
            })
            .max()
            .unwrap_or(0);
        self.steady = SteadyState::for_cells(&desc);
        self.match_rows = desc
            .iter()
            .enumerate()
            .filter(|(_, d)| d.cell_type == CT_MATCH || d.cell_type == CT_BACKGROUND)
            .map(|(r, _)| r)
            .collect();
        debug_assert!(self.match_rows.iter().enumerate().all(|(o, &r)| desc[r].order as usize == o));
        self.cell_descriptions = Arc::from(desc);

        // Rust zero-fills where the C++ mallocs uninitialised memory. Every
        // cell is written before it is read on the paths ULTRA uses. A matrix
        // too big for the memory is an error, as in the C++, instead of
        // aborting the process.
        let columns = (self.max_period + 1).checked_mul(self.length + 1);
        let (Some(full), Some(history), Some(traceback)) = (
            zeroed::<Score>(Some(2 * self.cells_per_column)),
            zeroed::<Score>(columns),
            zeroed::<i32>(columns),
        ) else {
            return Err(UltraError::new(format!(
                "Error: out of memory for a matrix of {} columns of periods up to {} (see --matrix_buffer and --mem)",
                self.length,
                self.max_period.saturating_sub(1)
            )));
        };
        self.full_columns = full;
        self.history = history;
        self.traceback_matrix = traceback;

        self.traceback = vec![0; self.length + 2];

        self.current_column_index = 1;
        self.previous_column_index = 0;
        Ok(())
    }

    /// The largest number of columns one indel cell spans in the traceback.
    #[inline]
    pub fn max_traceback_jump(&self) -> i64 {
        self.max_jump
    }

    /// A view onto a stored path, for `get_next_repeat` and `RepeatRegion`:
    /// only `cell_descriptions`, `cells_per_column`, `traceback` (`trace`),
    /// `length` and [`bits_at`](Self::bits_at), which returns
    /// `path_scores[col]` (in bits), are valid.
    pub fn path_view(descriptions: Arc<[Cell]>, trace: Vec<i32>, path_scores: Vec<f64>, length: usize) -> UMatrix {
        UMatrix {
            length,
            cells_per_column: descriptions.len(),
            cell_descriptions: descriptions,
            traceback: trace,
            path_scores: Some(path_scores),
            ..UMatrix::empty()
        }
    }

    /// A matrix of no cells, for a model used only for its scores
    /// ([`UModel::scores_only`](crate::umodel::UModel::scores_only)).
    pub fn empty() -> UMatrix {
        UMatrix {
            max_period: 0,
            max_insertions: 0,
            max_deletions: 0,
            length: 0,
            cells_per_column: 0,
            full_columns: Vec::new(),
            history: Vec::new(),
            match_rows: Vec::new(),
            traceback_matrix: Vec::new(),
            current_column_index: 0,
            previous_column_index: 0,
            cell_descriptions: Arc::from(Vec::new()),
            traceback: Vec::new(),
            path_scores: None,
            max_jump: 0,
            survivor_ring: Vec::new(),
            survivor_stamp: Vec::new(),
            stamp: 0,
            settle_runs: Vec::new(),
            settle_list: Vec::new(),
            steady: SteadyState::default(),
        }
    }

    /*** STREAMING (see SequenceStream) ***/

    /// The background or match row with the best score in column `col`.
    pub fn best_row_at(&self, col: usize) -> i32 {
        let mut row = 0i32;
        let mut best = self.history_at(col, 0);
        for o in 1..self.max_period {
            let v = self.history_at(col, o);
            if v > best {
                row = self.match_rows[o] as i32;
                best = v;
            }
        }
        row
    }

    /// Writes the path that ends in `row` of column `col` into `traceback`,
    /// from `col` down to `stop_col` (inclusive). `row` must be a background
    /// or match row. Columns below `stop_col` are left as they are.
    ///
    /// When `below` is given and the path goes on below `stop_col` from a
    /// background or match row, `*below` is the row it goes on in at column
    /// `stop_col - 1` (-1 otherwise). With `below_col`, an indel the path is
    /// inside of at `stop_col` is followed down to the match cell it starts
    /// from (its columns below `stop_col` are written too): `*below` is that
    /// cell's row and `*below_col` its column (`stop_col - 1` when the path
    /// is not inside an indel there).
    pub fn trace_from(
        &mut self,
        col: usize,
        row: i32,
        stop_col: usize,
        mut below: Option<&mut i32>,
        mut below_col: Option<&mut usize>,
    ) {
        if let Some(b) = below.as_deref_mut() {
            *b = -1;
        }
        if let Some(b) = below_col.as_deref_mut() {
            *b = stop_col.wrapping_sub(1);
        }
        // With below_col an indel is followed to its end whatever stop_col is
        let finish_indel = below_col.is_some();
        let tbr = self.traceback_rows();
        let mut row = row;
        let mut x = col as i64;
        let stop = stop_col as i64;
        while x >= stop {
            let desc = self.cell_descriptions[row as usize];
            if desc.cell_type == CT_MATCH || desc.cell_type == CT_BACKGROUND {
                self.traceback[x as usize] = row;
                row = self.traceback_matrix[x as usize * tbr + desc.order as usize];
                x -= 1;
                if x < stop {
                    if let Some(b) = below.as_deref_mut() {
                        *b = row;
                    }
                }
                continue;
            }
            // An indel cell is reached characters_back columns after the
            // indel starts (order + its number for an insertion, order for a
            // deletion): the columns in between are labelled with its
            // parent's row.
            let characters_back =
                if desc.cell_type == CT_INSERTION { desc.order + desc.indel_number } else { desc.order };
            for _ in 0..characters_back {
                if x < stop && !finish_indel {
                    return;
                }
                self.traceback[x as usize] = desc.parent_index;
                x -= 1;
            }
            if x < stop && !finish_indel {
                return;
            }
            self.traceback[x as usize] = row;
            row = desc.parent_index;
            x -= 1;
            if x < stop {
                if let Some(b) = below.as_deref_mut() {
                    *b = row;
                    if let Some(bc) = below_col.as_deref_mut() {
                        *bc = x as usize;
                    }
                }
            }
        }
    }

    /// The largest column `x >= min_col` at which every path that can end at
    /// or after `last_col` is at one of at most `max_live` background or
    /// match rows of column `x` itself (none jumps past it), with those cells
    /// in `live` (by order); 0 if there is none. With `mid_jump`, a path may
    /// also be inside an indel at `x` (an indel row's pointer jumps over it):
    /// its cell in `live` is then the match cell, before `x` and at or after
    /// `min_col`, that the indel starts from. Every path still goes through a
    /// cell of `live`: the first it reaches going back identifies it. Of such
    /// columns the one with the fewest cells is taken, the latest of those
    /// (`live` by column, then order).
    ///
    /// Follows every path backwards at once. A path is in a background or
    /// match row at a column; its predecessor is the row the traceback matrix
    /// gives, one column back, or, when that is an indel row, the indel's
    /// parent match row 2 + characters-back columns back (`trace_from` labels
    /// the columns in between). Paths that meet are merged. Paths still to
    /// come enter the computed columns at a background or match row of one of
    /// the last `max_traceback_jump() + 2` columns, so every such row is
    /// seeded. When the paths at column `x` are few enough and none is
    /// pending further back (no indel jumps past `x`), every path goes
    /// through one of those cells of `x`. With `mid_jump` the cells pending
    /// further back (where the indels over `x` start) count as well.
    pub fn survivors(
        &mut self,
        last_col: usize,
        min_col: usize,
        max_live: usize,
        live: &mut Vec<CellAt>,
        mid_jump: bool,
    ) -> usize {
        live.clear();
        let min_col = min_col.max(1);
        if last_col < min_col {
            return 0;
        }
        let jump = self.max_traceback_jump();
        let ring = (jump + 3) as usize;
        let orders = self.max_period;
        let tbr = self.traceback_rows();
        if self.survivor_ring.len() != ring {
            self.survivor_ring = vec![Vec::new(); ring];
        }
        for v in self.survivor_ring.iter_mut() {
            v.clear();
        }
        if self.survivor_stamp.len() != orders {
            self.survivor_stamp = vec![0; orders];
            self.stamp = 0;
        }

        let mut best = 0usize; // mid_jump: the cut found so far, cells in live
        let mut total: i64 = 0; // paths pending (a cell may hold several)
        let mut occupied = 0usize; // columns with any pending (each a cell at least)
        let mut escaped = false;
        let seed_lo = last_col as i64 - (jump + 1);
        let min = min_col as i64;

        let ring_slot = |x: i64| -> usize { (x as u64 % ring as u64) as usize };

        let mut list: Vec<i32> = Vec::new();
        let mut x = last_col as i64;
        while x >= min {
            if x >= seed_lo {
                for o in 0..orders {
                    // add(x, o)
                    let slot = &mut self.survivor_ring[ring_slot(x)];
                    if slot.is_empty() {
                        occupied += 1;
                    }
                    slot.push(o as i32);
                    total += 1;
                }
            }
            let slot = ring_slot(x);
            std::mem::swap(&mut list, &mut self.survivor_ring[slot]);
            self.survivor_ring[slot].clear();
            total -= list.len() as i64;
            if !list.is_empty() {
                occupied -= 1;
            }
            // Each order once (a stamp per visit, rather than sorting every
            // column)
            self.stamp += 1;
            let mut kept = 0usize;
            for k in 0..list.len() {
                let o = list[k];
                if self.survivor_stamp[o as usize] == self.stamp {
                    continue;
                }
                self.survivor_stamp[o as usize] = self.stamp;
                list[kept] = o;
                kept += 1;
            }
            list.truncate(kept);

            if escaped {
                break; // a path left min_col: no earlier column can be a cut
            }
            // Every path still to come is at a row of column x, and none
            // jumps past it.
            if x < seed_lo && total == 0 && list.len() <= max_live {
                live.clear();
                for &o in &list {
                    live.push(CellAt { col: x as usize, order: o });
                }
                live.sort_by_key(|c| c.order);
                return x as usize;
            }
            // Or at a row of x or at a cell pending before it, which are
            // columns x - 1 .. x - J - 2 (an indel jumps at most J + 2 back).
            // Each pending column holds a cell at least and each path at most
            // one, so the cells are only counted when that leaves it
            // possible. The paths are kept for each cell, so of those columns
            // the one with the fewest cells is taken (the latest of them):
            // right after the seeds the paths have not met yet.
            let most = if best == 0 { max_live } else { live.len() - 1 };
            if mid_jump && x < seed_lo && list.len() + occupied <= most {
                let low = (x - (jump + 2)).max(min);
                let mut cells = list.len();
                if cells + total as usize > most {
                    let mut y = x - 1;
                    while y >= low && cells <= most {
                        cells += self.pending_cells(y, ring, most, None);
                        y -= 1;
                    }
                }
                if cells <= most {
                    best = x as usize;
                    live.clear();
                    for y in low..x {
                        self.pending_cells(y, ring, most, Some(live));
                    }
                    for &o in &list {
                        live.push(CellAt { col: best, order: o });
                    }
                    if live.len() == 1 {
                        break; // one cell: no column can have fewer
                    }
                }
            }

            for &o in &list {
                let q = self.traceback_matrix[x as usize * tbr + o as usize];
                let d = self.cell_descriptions[q as usize];
                let (to, order) = if d.cell_type == CT_MATCH || d.cell_type == CT_BACKGROUND {
                    (x - 1, d.order)
                } else {
                    let cb = if d.cell_type == CT_INSERTION { d.order + d.indel_number } else { d.order };
                    (x - 2 - cb as i64, d.order)
                };
                // add(to, order)
                if to < min {
                    escaped = true;
                    continue;
                }
                // Paths that meet are merged when their column comes up.
                let slot = &mut self.survivor_ring[ring_slot(to)];
                if slot.is_empty() {
                    occupied += 1;
                }
                slot.push(order);
                total += 1;
            }
            list.clear();
            x -= 1;
        }
        live.sort_by(|a, b| a.col.cmp(&b.col).then(a.order.cmp(&b.order)));
        best
    }

    /// The distinct orders of the paths pending at column `y`, at most `cap`
    /// of them, into `cells` (each order once: a stamp per column). Returns
    /// how many it counted (up to `cap + 1`).
    fn pending_cells(&mut self, y: i64, ring: usize, cap: usize, mut cells: Option<&mut Vec<CellAt>>) -> usize {
        let mut count = 0usize;
        self.stamp += 1;
        let slot = (y as u64 % ring as u64) as usize;
        for k in 0..self.survivor_ring[slot].len() {
            let o = self.survivor_ring[slot][k];
            if self.survivor_stamp[o as usize] == self.stamp {
                continue;
            }
            self.survivor_stamp[o as usize] = self.stamp;
            count += 1;
            if count > cap {
                break;
            }
            if let Some(c) = cells.as_deref_mut() {
                c.push(CellAt { col: y as usize, order: o });
            }
        }
        count
    }

    /// The background or match cells `(x, all[x - min_col])` of columns
    /// `x >= min_col` (-1 for other columns) that, from the last columns,
    /// every path of the traceback goes through, and so does every cell the
    /// scores and pointers of such a path come from: the cell an indel's
    /// score is a window sum from (o + k columns back, one column after the
    /// column `trace_from` goes on from), the background column a match cell
    /// enters from (o - 1 back) and, with `label_scores`, the columns
    /// `trace_from` labels inside an indel (their scores are the path's, which
    /// only `--show_delta` writes). Two streams whose cells after such a cell
    /// differ only in where they started agree on everything after it (see
    /// `SequenceStream::settled_cell`); [`survivors`](Self::survivors) follows
    /// only the traceback. With `seed >= 0`, the paths followed are only the
    /// one out of the cell of that order in column `last_col` (which is then
    /// one itself).
    ///
    /// Follows, backwards from the last columns, every cell the paths of the
    /// traceback and their scores depend on, one column at a time, each
    /// order's pending cells as a few runs of columns. From a match cell of
    /// order o whose pointer is
    /// - its own row: the cell one column back;
    /// - the background row: that row o - 1 columns back (where the score
    ///   comes from; order 1 reads it in its own column) and one column back
    ///   (where `trace_from` goes on);
    /// - an indel row (characters back cb): the cells of order o 2 + cb
    ///   columns back (where `trace_from` goes on) and 1 + cb back (the match
    ///   cell the indel's score is a window sum from, see
    ///   `UModel::first_insertion_score`, `first_deletion_score`); with
    ///   `label_scores` also those up to one column back, which `trace_from`
    ///   labels with order o (so that their scores are the path's).
    ///
    /// From a background cell: the cell its pointer gives, one column back.
    pub fn settled(&mut self, last_col: usize, min_col: usize, label_scores: bool, all: &mut Vec<i32>, seed: i32) {
        let min_col = min_col.max(1);
        all.clear();
        if last_col < min_col {
            return;
        }
        all.resize(last_col - min_col + 1, -1);
        let orders = self.max_period as i32;
        let tbr = self.traceback_rows();
        // A later column reaches back at most this many columns (an indel
        // jump, or an entry from the background row)
        let reach = (self.max_jump + 2).max(orders as i64);
        let last = last_col as i64;
        let low = min_col as i64;
        // A seed cell is itself one (nothing after it is followed)
        let seed_lo = if seed >= 0 { last + 1 } else { last - reach + 1 };
        if seed < 0 && seed_lo <= low {
            return;
        }
        // settle_runs[o]: the pending columns of order o, as runs sorted from
        // the latest down; settle_list: the orders with any
        let mut runs = std::mem::take(&mut self.settle_runs);
        let mut list = std::mem::take(&mut self.settle_list);
        if runs.len() != orders as usize {
            runs = vec![Vec::new(); orders as usize];
        }
        list.clear();
        for o in 0..orders {
            runs[o as usize].clear();
            if seed >= 0 && o != seed {
                continue;
            }
            runs[o as usize].push(Run { lo: if seed >= 0 { last } else { seed_lo }, hi: last });
            list.push(o);
        }
        let escaped = std::cell::Cell::new(false);
        let add = |runs: &mut Vec<Vec<Run>>, list: &mut Vec<i32>, o: i32, a: i64, b: i64| {
            if settle_add(runs, list, o, a, b, low) {
                escaped.set(true);
            }
        };
        let mut here: Vec<i32> = Vec::new();
        let mut x = last;
        while x >= low {
            let tb = x as usize * tbr;
            // The runs of every pending order end at x or before
            let at_x = |runs: &Vec<Vec<Run>>, o: usize| -> bool {
                let r = &runs[o];
                !r.is_empty() && r[0].hi == x
            };
            if orders > 1
                && at_x(&runs, 1)
                && self.cell_descriptions[self.traceback_matrix[tb + 1] as usize].cell_type == CT_BACKGROUND
            {
                add(&mut runs, &mut list, 0, x, x);
            }
            here.clear();
            let mut below = false; // a cell pending before x
            for &o in &list {
                let r = &runs[o as usize];
                if r[0].hi == x {
                    here.push(o);
                    below |= r[0].lo < x || r.len() > 1;
                } else {
                    below = true;
                }
            }
            if escaped.get() {
                break; // pending before min_col: no column from here on is one
            }
            if x < seed_lo && here.len() == 1 && !below {
                all[(x - low) as usize] = here[0];
            }
            for &o in &here {
                let d = self.cell_descriptions[self.traceback_matrix[tb + o as usize] as usize];
                if o == 0 || d.cell_type == CT_MATCH {
                    add(&mut runs, &mut list, d.order, x - 1, x - 1);
                } else if d.cell_type == CT_BACKGROUND {
                    add(&mut runs, &mut list, 0, x - 1, x - 1);
                    if o > 1 {
                        add(&mut runs, &mut list, 0, x - o as i64 + 1, x - o as i64 + 1);
                    }
                } else {
                    let cb = if d.cell_type == CT_INSERTION { d.order + d.indel_number } else { d.order } as i64;
                    add(&mut runs, &mut list, o, x - 2 - cb, if label_scores { x - 1 } else { x - 1 - cb });
                }
            }
            // Column x is done
            let mut kept = 0usize;
            for k in 0..list.len() {
                let o = list[k];
                let r = &mut runs[o as usize];
                if !r.is_empty() && r[0].hi >= x {
                    if r[0].lo >= x {
                        r.remove(0);
                    } else {
                        r[0].hi = x - 1;
                    }
                }
                if !r.is_empty() {
                    list[kept] = o;
                    kept += 1;
                }
            }
            list.truncate(kept);
            x -= 1;
        }
        self.settle_runs = runs;
        self.settle_list = list;
    }

    /// Drops the first `shift` columns: column `shift + k` becomes column
    /// `k`, for the scores, history, tracebacks and the traceback path.
    /// `adjustment` is added to every kept score. `shift` must be even (full
    /// columns are kept by parity) and leave the steady-state bounds
    /// satisfied.
    pub fn shift_columns(&mut self, shift: usize, adjustment: Score) {
        if shift == 0 {
            return;
        }
        if shift & 1 != 0 || shift > self.previous_column_index {
            eprintln!("UMatrix::ShiftColumns: bad shift {shift}");
            std::process::abort();
        }
        let keep = self.previous_column_index - shift + 1;

        // A cell no path reaches yet stays NEG_INF.
        let adjust = |v: Score| if v == NEG_INF { v } else { v + adjustment };
        let stride = self.history_stride();
        for o in 0..self.history_rows() {
            let h = &mut self.history[o * stride..(o + 1) * stride];
            for k in 0..keep {
                h[k] = adjust(h[k + shift]);
            }
        }
        for v in self.full_columns.iter_mut() {
            *v = adjust(*v);
        }

        let rows_per = self.traceback_rows();
        self.traceback_matrix.copy_within(shift * rows_per..(shift + keep) * rows_per, 0);
        // The path is kept up to and including the current column
        self.traceback.copy_within(shift..shift + keep + 1, 0);

        self.previous_column_index -= shift;
        self.current_column_index -= shift;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn row_layout_matches_cpp() {
        // maxPeriod 5, maxInsertions 2, maxDeletions 1
        let m = UMatrix::new(5, 2, 1, 8);
        let got: Vec<(u8, i32, i32, i32)> = m
            .cell_descriptions
            .iter()
            .map(|c| (c.cell_type, c.parent_index, c.order, c.indel_number))
            .collect();
        let want = vec![
            (0, 0, 0, 0),
            (1, 0, 1, 0),
            (1, 0, 2, 0),
            (2, 2, 2, 1),
            (3, 2, 2, 1),
            (1, 0, 3, 0),
            (2, 5, 3, 1),
            (2, 5, 3, 2),
            (3, 5, 3, 1),
            (1, 0, 4, 0),
            (2, 9, 4, 1),
            (2, 9, 4, 2),
            (3, 9, 4, 1),
        ];
        assert_eq!(got, want);
        assert_eq!(m.cells_per_column, 13);
        assert_eq!(m.full_columns.len(), 13 * 2);
        assert_eq!(m.history.len(), 6 * 9);
        assert_eq!(m.match_rows, vec![0, 1, 2, 5, 9]);
        assert_eq!(m.traceback_matrix.len(), 6 * 9);
        assert_eq!(m.traceback.len(), 10);
        assert_eq!((m.current_column_index, m.previous_column_index), (1, 0));
    }

    #[test]
    fn previous_score_reads_back_from_the_current_column() {
        let mut m = UMatrix::new(3, 0, 0, 10);
        m.restart_matrix();
        m.history[2] = 5; // order 0, column 2
        m.move_to(4);
        assert_eq!(m.previous_score(0, 2), 5);
        assert_eq!(m.previous_score(0, 10), NEG_INF);
        assert_eq!(m.previous_score(0, -1), NEG_INF);
    }

    /// A match path with an insertion: trace_from labels the columns inside
    /// the insertion with its parent's row, and with below_col follows the
    /// insertion down to the match cell it starts from.
    #[test]
    fn trace_from_follows_indels() {
        // orders 1..=3, one insertion: rows 0 bg, 1 m1, 2 m2, 3 i2.1, 4 m3,
        // 5 i3.1
        let mut m = UMatrix::new(4, 1, 0, 30);
        let tbr = m.traceback_rows();
        let (m2, i21) = (m.match_rows[2] as i32, 3);
        assert_eq!(m.cell_descriptions[i21 as usize].cell_type, CT_INSERTION);
        // Columns 1..=20: background up to 5, order 2 from 6, the match at
        // 15 comes from the insertion: 12..=14 are labelled with its parent's
        // row, 11 is the insertion's, and the path goes on in the match row
        // at 10.
        for x in 1..=20usize {
            let t = &mut m.traceback_matrix[x * tbr..(x + 1) * tbr];
            t[0] = 0;
            t[2] = if x == 6 { 0 } else if x == 15 { i21 } else { m2 };
        }
        m.trace_from(20, m2, 1, None, None);
        assert_eq!(&m.traceback[1..6], &[0, 0, 0, 0, 0]);
        assert_eq!(m.traceback[11], i21);
        assert!(m.traceback[6..=20].iter().enumerate().all(|(k, &r)| r == if k + 6 == 11 { i21 } else { m2 }));
        // Cut inside the insertion: the path is followed to its match cell.
        let (mut below, mut below_col) = (0i32, 0usize);
        m.trace_from(20, m2, 13, Some(&mut below), Some(&mut below_col));
        assert_eq!((below, below_col), (m2, 10));
        let mut below = 0i32;
        m.trace_from(20, m2, 16, Some(&mut below), None);
        assert_eq!(below, m2);
    }

    /// Two background paths and an order-2 path that merge into the
    /// background at column 5: every path goes through it.
    #[test]
    fn survivors_find_where_every_path_meets() {
        let mut m = UMatrix::new(3, 0, 0, 30);
        let tbr = m.traceback_rows();
        let m1 = m.match_rows[1] as i32;
        let m2 = m.match_rows[2] as i32;
        for x in 1..=20usize {
            let t = &mut m.traceback_matrix[x * tbr..(x + 1) * tbr];
            t[0] = 0;
            t[1] = if x <= 6 { 0 } else { m1 };
            t[2] = if x <= 6 { 0 } else { m2 };
        }
        let mut live = Vec::new();
        let cut = m.survivors(20, 2, 1, &mut live, false);
        assert_eq!(cut, 5);
        assert_eq!(live, vec![CellAt { col: 5, order: 0 }]);
        // Three paths apart from column 6 on
        let cut = m.survivors(20, 6, 3, &mut live, false);
        assert_eq!(cut, 18);
        assert_eq!(live.len(), 3);
        assert_eq!(m.survivors(20, 6, 2, &mut live, false), 0);
    }

    /// A matrix that cannot be allocated is reported, not an abort.
    #[test]
    fn zeroed_reports_what_cannot_be_allocated() {
        assert_eq!(zeroed::<Score>(Some(3)), Some(vec![0; 3]));
        assert_eq!(zeroed::<i32>(Some(0)), Some(Vec::new()));
        assert_eq!(zeroed::<Score>(None), None);
        assert_eq!(zeroed::<i32>(Some(usize::MAX / 2)), None);
    }

    #[test]
    fn shift_columns_moves_the_kept_columns_down() {
        let mut m = UMatrix::new(3, 0, 0, 20);
        let stride = m.history_stride();
        let tbr = m.traceback_rows();
        for x in 0..12 {
            m.history[x] = x as Score;
            m.history[stride + x] = 100 + x as Score;
            m.traceback_matrix[x * tbr] = x as i32;
            m.traceback[x] = x as i32;
        }
        m.move_to(11);
        m.shift_columns(4, 1);
        assert_eq!((m.previous_column_index, m.current_column_index), (6, 7));
        assert_eq!(m.history_at(0, 0), 5);
        assert_eq!(m.history_at(6, 1), 111);
        assert_eq!(m.traceback_at(6, 0), 10);
        assert_eq!(m.traceback[7], 11);
    }
}
