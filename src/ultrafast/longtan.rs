//! Tandem arrays with very long units (10 kb to megabases), which neither ULTRA
//! nor FasTAN can see.
//!
//! [`long_arrays`] reports a stretch made of at least two adjacent copies of a
//! unit, all in the same orientation. The copies must touch: a match between two
//! copies and the image of that match one unit further on have to meet or overlap,
//! so two copies with unique sequence between them are not reported. Copies may
//! differ in length (large insertions and deletions, mosaic copies).
//!
//! The method, in the order the code below runs it:
//! 1. **Seeds.** Every `k`-mer (20) free of masked bases and of bytes other than
//!    A/C/G/T is hashed, and one in `sample` (8) is kept. A word that occurs more
//!    than `local_cap` (16) times within `local_window` (100 kb) is dropped there,
//!    which removes satellites and dense dispersed repeats without a global
//!    frequency cap (a global cap would also remove a 47 kb unit repeated 76 times).
//! 2. **Anchors.** Each kept occurrence is paired with the next `next` (6) kept
//!    occurrences of its word that lie `min_lag` to `max_lag` away.
//! 3. **Chains.** Anchors are chained co-linearly; two consecutive anchors may be
//!    `max_gap` (10 kb, masked bases not counted) apart and change diagonal by up
//!    to `max_drift`. Chains are then joined across larger breaks (`join_gap`,
//!    `join_drift`, `join_overlap`).
//! 4. **Tandem rule.** The sequence is covered with the two images of every chain.
//!    A chain is kept when its first image starts, and its second image ends, in
//!    one contiguously covered component; a component with chains left is a call.
//!    Its period is the median chain offset over its positions.
//! 5. **Units and class.** Unit boundaries are traced along the chains
//!    (`trace_units`); each unit is aligned to the next between the chained
//!    anchors, which gives an aligned fraction and an identity, and from those
//!    the class.
//!
//! Everything here is a pure function of its arguments: no I/O, and the result
//! does not depend on the number of threads.

use rayon::prelude::*;

/// Settings for [`long_arrays`]. `Default` is what `ultrafast --long-units` uses.
#[derive(Clone, Debug, PartialEq)]
pub struct LongOptions {
    /// Seed word length, 8 to 32 (values outside are clamped).
    pub k: usize,
    /// One word in `sample` is kept, chosen by a hash of the word.
    pub sample: u64,
    /// A word occurring more than this many times within `local_window` is dropped there.
    pub local_cap: usize,
    /// Window of the local frequency cap, bp.
    pub local_window: usize,
    /// Each occurrence of a word is paired with this many following occurrences.
    pub next: usize,
    /// Smallest distance between the two copies of an anchor, bp.
    pub min_lag: usize,
    /// Largest distance between the two copies of an anchor, bp: the longest unit that can be found.
    pub max_lag: usize,
    /// Largest distance between consecutive anchors of a chain, in unmasked bases.
    pub max_gap: usize,
    /// Largest change of diagonal (copy distance) between consecutive anchors of a chain, bp.
    pub max_drift: usize,
    /// Calls with a shorter median period are not reported.
    pub min_period: usize,
    /// Calls with a larger masked fraction are not reported.
    pub max_masked: f64,
    /// A stretch between two anchors whose two sides differ in length by at least this
    /// much is recorded as an indel event and not aligned.
    pub min_indel: usize,
    /// Experimental, used by [`inverted_repeats`] and the pair searches only: the shortest
    /// arm reported (with `extend_arms`, arms down to 2% shorter are kept).
    pub min_arm: usize,
    /// Experimental, used by [`segment_families`] only: two pair arms are one copy
    /// when they overlap by at least this fraction of both.
    pub copy_overlap: f64,
    /// Chains are joined across breaks (large indels, masked stretches) of up to this
    /// many bases, bp.
    pub join_gap: usize,
    /// ... when their copy distances differ by at most this, bp.
    pub join_drift: usize,
    /// ... and when the next chain starts at most this far before the last one ends, bp.
    pub join_overlap: usize,
    /// Experimental, used by [`inverted_repeats`] and the same-strand pairs only (not by
    /// [`long_arrays`]): cut each pair's chain where its diagonal (the offset between the
    /// two copies) changes by more than `pair_max_jump` between consecutive anchors, and
    /// join pieces across breaks only when their diagonals differ by at most that. Off,
    /// chains are joined as in [`long_arrays`].
    pub cut_pairs: bool,
    /// See `cut_pairs`, bp.
    pub pair_max_jump: usize,
    /// Experimental, with `pair_max_jump`: extend each pair's arms beyond the outermost
    /// anchors by ungapped x-drop extension, to where the two copies stop matching.
    pub extend_arms: bool,
}

impl Default for LongOptions {
    fn default() -> Self {
        LongOptions {
            k: 20,
            sample: 8,
            local_cap: 16,
            local_window: 100_000,
            next: 6,
            min_lag: 5_000,
            max_lag: 5_000_000,
            max_gap: 10_000,
            max_drift: 30_000,
            min_period: 10_000,
            max_masked: 0.5,
            min_indel: 1_000,
            min_arm: 10_000,
            copy_overlap: 0.9,
            join_gap: 20_000,
            join_drift: 40_000,
            join_overlap: 2_000,
            cut_pairs: true,
            pair_max_jump: PAIR_MAX_JUMP,
            extend_arms: true,
        }
    }
}

/// What a call is, from how its adjacent units align.
#[derive(serde::Serialize, serde::Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum LongClass {
    /// At least 2.5 copies, and adjacent units align over at least half their length.
    Array,
    /// Fewer than 2.5 copies (a tandem duplication), aligned over at least half.
    Duplication,
    /// Adjacent units align over 20 to 50% of their length: a mosaic array, or
    /// copies that share only part of the unit.
    Partial,
}

/// One unit (copy) of a [`LongArray`]. 0-based, `end` exclusive.
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
#[serde(rename_all = "PascalCase")]
pub struct LongUnit {
    pub start: usize,
    pub end: usize,
    /// Always '+': copies in the other orientation are not chained.
    pub orientation: char,
    /// Bases of this unit aligned to a base of the next unit (matched or not; bases
    /// facing a gap do not count), over the length of the shorter of the two. `None`
    /// for the last unit.
    pub aligned_fraction: Option<f64>,
    /// Matches / (matches + mismatches + gap openings) over the aligned part.
    /// `None` for the last unit, or when nothing aligned.
    pub identity: Option<f64>,
}

/// A stretch that does not align between a unit and the next: `length` bases at
/// `start` in the earlier unit stand against `next_length` bases at `next_start`
/// in the later one. An insertion in the later copy has a small `length`, a
/// deletion a small `next_length`, a replaced segment has both large.
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
#[serde(rename_all = "PascalCase")]
pub struct LongIndel {
    /// Index into `units` of the earlier unit.
    pub unit: usize,
    pub start: usize,
    pub length: usize,
    pub next_start: usize,
    pub next_length: usize,
}

/// An interval of the sequence, 0-based, `end` exclusive.
#[derive(serde::Serialize, serde::Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "PascalCase")]
pub struct Interval {
    pub start: usize,
    pub end: usize,
}

/// A tandem array with a long unit. Coordinates are 0-based, `end` exclusive.
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
#[serde(rename_all = "PascalCase")]
pub struct LongArray {
    /// Empty from [`long_arrays`]; set by [`long_arrays_in`].
    pub sequence_name: String,
    pub start: usize,
    pub end: usize,
    pub class: LongClass,
    /// Median, over the chained positions of the call (500 bp steps), of the
    /// distance to the nearest chained copy downstream. Unlike the units, this
    /// does not depend on where tracing starts.
    pub period: usize,
    /// 10th and 90th percentile of that distance. A wide range means copies of
    /// unequal length or a mosaic array.
    pub period_p10: usize,
    pub period_p90: usize,
    /// (end - start) / period: the array's length in median periods, not a count of units.
    pub copies: f64,
    /// Median over adjacent unit pairs of the units' `aligned_fraction`.
    pub aligned_fraction: f64,
    /// Median over adjacent unit pairs of the units' `identity`.
    pub identity: Option<f64>,
    /// Fraction of the call inside the masked intervals.
    pub masked_fraction: f64,
    /// One tiling of the call into units, traced copy by copy from `start`
    /// (see `trace_units` in the source). It depends on that starting point: in a mosaic
    /// array another phase gives other units and another count. When tracing
    /// stops before `end`, the rest of the call is in no unit.
    pub units: Vec<LongUnit>,
    /// Unaligned stretches of at least `min_indel` between adjacent units.
    pub indels: Vec<LongIndel>,
    /// One representative unit: the unit with the highest mean aligned fraction x
    /// identity to its neighbours.
    pub representative: Interval,
    /// Copy depth along the representative unit, in 5 kb steps: how many chains
    /// (same-strand matches to another place in the call, earlier or later)
    /// cover the middle of each step. A word is paired with at most
    /// `LongOptions::next` later copies, so the depth does not grow past about
    /// twice that in a long array. A step with depth 0 has no chained copy.
    pub representative_depth: Vec<u32>,
}

// ------------------------------------------------------------------ helpers

const BIN: usize = 500; // resolution of the coverage and period maps, bp
const LOOKBACK: usize = 1500; // predecessors tried per anchor in the chaining
const MIN_CHAIN_ANCHORS: usize = 10;
const CHUNK: usize = 1 << 22; // seed scan, bases per task
const DEPTH_BIN: usize = 5_000; // step of `representative_depth`, bp
const BIG_SEQ: usize = 16_000_000; // sequences at least this long are run one at a time
const PAIR_MAX_JUMP: usize = 2_000; // default of `LongOptions::pair_max_jump`, bp
const XDROP: i64 = 12; // arm extension stops this far below its best score (+1 match, -3 mismatch)
const EXT_CAP: usize = 1_000; // and after this many bases: it closes the gap left by sampling, it is not a search

static CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'a' as usize] = 0;
    t[b'c' as usize] = 1;
    t[b'g' as usize] = 2;
    t[b't' as usize] = 3;
    t
};

fn mix(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^= x >> 33;
    x
}

/// Sorted, disjoint masked intervals with running totals.
struct Mask {
    iv: Vec<(usize, usize)>,
    /// Masked bases before interval `i`.
    pre: Vec<usize>,
}

impl Mask {
    fn new(masked: &[(usize, usize)], len: usize) -> Mask {
        let mut v: Vec<(usize, usize)> =
            masked.iter().map(|&(s, e)| (s.min(len), e.min(len))).filter(|&(s, e)| s < e).collect();
        v.sort_unstable();
        let mut iv: Vec<(usize, usize)> = Vec::with_capacity(v.len());
        for (s, e) in v {
            match iv.last_mut() {
                Some(l) if s <= l.1 => l.1 = l.1.max(e),
                _ => iv.push((s, e)),
            }
        }
        let mut pre = Vec::with_capacity(iv.len());
        let mut tot = 0;
        for &(s, e) in &iv {
            pre.push(tot);
            tot += e - s;
        }
        Mask { iv, pre }
    }

    /// Masked bases in `[0, x)`.
    fn before(&self, x: usize) -> usize {
        let i = self.iv.partition_point(|&(s, _)| s < x);
        if i == 0 {
            0
        } else {
            self.pre[i - 1] + x.min(self.iv[i - 1].1) - self.iv[i - 1].0
        }
    }

    fn fraction(&self, a: usize, b: usize) -> f64 {
        if b <= a {
            0.0
        } else {
            (self.before(b) - self.before(a)) as f64 / (b - a) as f64
        }
    }
}

fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

/// Percentile of a sorted slice, linear between ranks.
fn percentile(sorted: &[f64], q: f64) -> f64 {
    let x = q / 100.0 * (sorted.len() - 1) as f64;
    let i = x.floor() as usize;
    let j = (i + 1).min(sorted.len() - 1);
    sorted[i] + (sorted[j] - sorted[i]) * (x - i as f64)
}

// -------------------------------------------------------------------- seeds

/// The sampled words of `seq` as (word, position), sorted. A word holding a masked
/// base or a byte other than A/C/G/T is left out. Words are dealt into `npass`
/// classes by their hash and only class `pass` is returned, so that a long
/// sequence can be handled in several passes, each holding a fraction of the words.
fn sampled_words(seq: &[u8], mask: &Mask, k: usize, sample: u64, pass: u64, npass: u64) -> Vec<(u64, usize)> {
    words_of(seq, mask, k, sample, pass, npass, false)
}

/// As [`sampled_words`]; with `rc`, the word listed at each position is the reverse
/// complement of the word there (sampled by its own hash), so that it equals the
/// forward word of an inverted copy.
fn words_of(seq: &[u8], mask: &Mask, k: usize, sample: u64, pass: u64, npass: u64, rc: bool) -> Vec<(u64, usize)> {
    if seq.len() < k {
        return Vec::new();
    }
    let nstart = seq.len() - k + 1;
    let wmask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let starts: Vec<usize> = (0..nstart).step_by(CHUNK).collect();
    // a power of two (the default) needs no division
    let pow2 = sample.is_power_of_two();
    // `%`, not is_multiple_of, which needs a newer Rust than the rest of the crate
    #[allow(clippy::manual_is_multiple_of)]
    let sampled = |h: u64| if pow2 { h & (sample - 1) == 0 } else { h % sample == 0 };
    let parts: Vec<Vec<(u64, usize)>> = starts
        .par_iter()
        .map(|&a| {
            let b = (a + CHUNK).min(nstart);
            let mut out = Vec::new();
            let mut m = mask.iv.partition_point(|&(_, e)| e <= a);
            let (mut w, mut run) = (0u64, 0usize);
            let mut r = 0u64;
            for x in a..b + k - 1 {
                while m < mask.iv.len() && mask.iv[m].1 <= x {
                    m += 1;
                }
                let c = CODE[seq[x] as usize];
                if c > 3 || (m < mask.iv.len() && mask.iv[m].0 <= x) {
                    run = 0;
                    continue;
                }
                w = ((w << 2) | c as u64) & wmask;
                r = (r >> 2) | ((3 - c as u64) << (2 * (k - 1)));
                run += 1;
                if run >= k {
                    let word = if rc { r } else { w };
                    let h = mix(word);
                    if sampled(h) && (h / sample) % npass == pass {
                        out.push((word, x + 1 - k));
                    }
                }
            }
            out
        })
        .collect();
    let mut all: Vec<(u64, usize)> = Vec::with_capacity(parts.iter().map(Vec::len).sum());
    for p in parts {
        all.extend(p);
    }
    all.par_sort_unstable();
    all
}

/// Which occurrences of sorted words pass the local frequency cap: an occurrence in a
/// run of more than `local_cap` occurrences of its word within `local_window` does not.
fn local_keep(words: &[(u64, usize)], o: &LongOptions) -> Vec<bool> {
    let (n, c) = (words.len(), o.local_cap);
    let mut keep = vec![true; n];
    let mut drop_to = 0;
    for t in 0..n {
        if t + c < n && words[t + c].0 == words[t].0 && words[t + c].1 - words[t].1 <= o.local_window {
            drop_to = drop_to.max(t + c + 1);
        }
        keep[t] = t >= drop_to;
    }
    keep
}

/// Anchors (i, j), i < j, from sorted words: each occurrence with the next
/// `o.next` occurrences of its word that lie `min_lag..=max_lag` away; nearer ones
/// do not count toward `o.next`. Occurrences in a run of more than `local_cap`
/// within `local_window` take no part and do not count either.
fn pair_words(words: &[(u64, usize)], o: &LongOptions, out: &mut Vec<(usize, usize)>) {
    let n = words.len();
    let keep = local_keep(words, o);
    for t in 0..n {
        if !keep[t] {
            continue;
        }
        // the next `o.next` occurrences that lie min_lag..=max_lag away and pass the cap
        let mut taken = 0;
        for u in t + 1..n {
            if words[u].0 != words[t].0 || taken == o.next {
                break;
            }
            let d = words[u].1 - words[t].1;
            if d > o.max_lag {
                break;
            }
            if keep[u] && d >= o.min_lag {
                out.push((words[t].1, words[u].1));
                taken += 1;
            }
        }
    }
}

/// All anchors of a sequence, sorted by (i, j).
fn anchors(seq: &[u8], mask: &Mask, k: usize, o: &LongOptions) -> Vec<(usize, usize)> {
    let sample = o.sample.max(1);
    // about 8 million words (128 MB) per pass
    let npass = (seq.len() as u64 / sample / 8_000_000).clamp(1, 16);
    let mut out = Vec::new();
    for pass in 0..npass {
        let words = sampled_words(seq, mask, k, sample, pass, npass);
        pair_words(&words, o, &mut out);
    }
    out.par_sort_unstable();
    out
}

// ------------------------------------------------------------------- chains

/// A co-linear run of anchors: the stretch `i0..i1` matches `j0..j1` further on.
#[derive(Clone, Debug)]
struct Chain {
    i0: usize,
    i1: usize,
    j0: usize,
    j1: usize,
    /// Typical offset j - i.
    d: f64,
    /// (i, j) of every anchor, sorted within each piece the chain was joined from.
    anchors: Vec<(usize, usize)>,
    /// (i, offset) of the first anchor in every 500 bp of i: the map from position to offset.
    /// Sorted by i (a stable sort after `join_chains`, so knots of equal i keep their order).
    knots: Vec<(f64, f64)>,
}

/// Chains of one block of anchors (sorted by (i, j)); no anchor before the block
/// can precede one inside it. `ic`, `jc` are the anchors' coordinates with masked
/// bases taken out, which the gap limit and the density tests are measured in.
fn chain_block(a: &[(usize, usize)], ic: &[usize], jc: &[usize], k: usize, o: &LongOptions) -> Vec<Chain> {
    let n = a.len();
    if n < MIN_CHAIN_ANCHORS {
        return Vec::new();
    }
    let kf = k as f64;
    let mut f = vec![0f64; n];
    let mut p = vec![u32::MAX; n];
    // diagonals, so that the commonest rejection (another diagonal) is one comparison
    let dg: Vec<i64> = a.iter().map(|&(i, j)| j as i64 - i as i64).collect();
    let (max_gap, max_drift) = (o.max_gap, o.max_drift.min(i64::MAX as usize) as i64);
    for x in 0..n {
        let (mut best, mut bp) = (kf, u32::MAX);
        let (ix, jx) = a[x];
        let (dx, icx) = (dg[x], ic[x]);
        let lo = x.saturating_sub(LOOKBACK);
        for q in (lo..x).rev() {
            let dd = (dx - dg[q]).abs();
            if dd > max_drift {
                if icx - ic[q] > max_gap {
                    break;
                }
                continue;
            }
            if icx - ic[q] > max_gap {
                break;
            }
            let (iq, jq) = a[q];
            if ix <= iq || jx <= jq || jc[x] - jc[q] > max_gap {
                continue;
            }
            let (di, dj) = (ix - iq, jx - jq);
            let ddf = dd as f64;
            let pen = 0.005 * kf * ddf + if dd > 0 { 0.5 * (ddf + 1.0).log2() } else { 0.0 };
            let sc = f[q] + k.min(di).min(dj) as f64 - pen;
            if sc > best {
                best = sc;
                bp = (x - q) as u32;
            }
        }
        f[x] = best;
        p[x] = bp;
    }
    // best-scoring ends first; each takes its predecessors up to an anchor already taken
    let min_score = (MIN_CHAIN_ANCHORS * k) as f64;
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_by(|&x, &y| f[y as usize].total_cmp(&f[x as usize]));
    let mut cid = vec![u32::MAX; n];
    let mut nc = 0u32;
    for &e in &order {
        let e = e as usize;
        if f[e] < min_score {
            break;
        }
        if cid[e] != u32::MAX {
            continue;
        }
        let mut q = e;
        loop {
            cid[q] = nc;
            if p[q] == u32::MAX {
                break;
            }
            q -= p[q] as usize;
            if cid[q] != u32::MAX {
                break;
            }
        }
        nc += 1;
    }
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); nc as usize];
    for x in 0..n {
        if cid[x] != u32::MAX {
            members[cid[x] as usize].push(x as u32);
        }
    }
    let mut out = Vec::new();
    for m in members {
        let cnt = m.len();
        if cnt < MIN_CHAIN_ANCHORS {
            continue;
        }
        let (first, last) = (m[0] as usize, m[cnt - 1] as usize);
        // sparse chains strung through unrelated repeat hits are dropped: at least one
        // anchor per 2 kb, and anchors in 60% of the kilobases spanned
        let ext = (ic[last] - ic[first] + k) as f64;
        let mut kbs = 0usize;
        let mut prev = usize::MAX;
        for &x in &m {
            let kb = ic[x as usize] / 1000;
            if kb != prev {
                kbs += 1;
                prev = kb;
            }
        }
        if (cnt as f64) / ext < 0.5 / 1000.0 || (kbs as f64) < 0.6 * ext / 1000.0 {
            continue;
        }
        let anchors: Vec<(usize, usize)> = m.iter().map(|&x| a[x as usize]).collect();
        let mut offs: Vec<f64> = anchors.iter().map(|&(i, j)| j as f64 - i as f64).collect();
        let d = median(&mut offs);
        let mut knots = Vec::new();
        let mut prev = usize::MAX;
        for &(i, j) in &anchors {
            if i / BIN != prev {
                prev = i / BIN;
                knots.push((i as f64, j as f64 - i as f64));
            }
        }
        out.push(Chain { i0: a[first].0, i1: a[last].0 + k, j0: a[first].1, j1: a[last].1 + k, d, anchors, knots });
    }
    out
}

/// Chains of all anchors, sorted by start.
fn chain(anch: &[(usize, usize)], mask: &Mask, k: usize, o: &LongOptions) -> Vec<Chain> {
    let ic: Vec<usize> = anch.par_iter().map(|&(i, _)| i - mask.before(i)).collect();
    let jc: Vec<usize> = anch.par_iter().map(|&(_, j)| j - mask.before(j)).collect();
    chain_with(anch, &ic, &jc, k, o)
}

/// [`chain`] with the anchors' unmasked coordinates given.
fn chain_with(anch: &[(usize, usize)], ic: &[usize], jc: &[usize], k: usize, o: &LongOptions) -> Vec<Chain> {
    // an anchor more than max_gap after the one before it starts a block of its own
    let mut blocks = Vec::new();
    let mut s = 0;
    for x in 1..anch.len() {
        if ic[x] - ic[x - 1] > o.max_gap {
            blocks.push((s, x));
            s = x;
        }
    }
    if s < anch.len() {
        blocks.push((s, anch.len()));
    }
    let per_block: Vec<Vec<Chain>> =
        blocks.par_iter().map(|&(s, e)| chain_block(&anch[s..e], &ic[s..e], &jc[s..e], k, o)).collect();
    let mut all: Vec<Chain> = per_block.into_iter().flatten().collect();
    all.sort_by_key(|c| c.i0);
    all
}

/// Join each chain to its best co-linear successor, repeatedly: chains break at
/// large indels and at masked stretches. A break is bridged only by chains longer
/// than the break.
fn join_chains(chains: Vec<Chain>, max_gap: usize, max_dd: usize, max_ov: usize) -> Vec<Chain> {
    let starts: Vec<usize> = chains.iter().map(|c| c.i0).collect();
    let mut slots: Vec<Option<Chain>> = chains.into_iter().map(Some).collect();
    let mut out = Vec::new();
    for a in 0..slots.len() {
        let Some(mut cur) = slots[a].take() else { continue };
        loop {
            let lo = starts.partition_point(|&s| s + max_ov < cur.i1);
            let hi = starts.partition_point(|&s| s <= cur.i1 + max_gap);
            let mut best: Option<(usize, usize)> = None;
            for (b, slot) in slots.iter().enumerate().take(hi).skip(lo) {
                let Some(nx) = slot else { continue };
                let dd = (nx.j0 as i64 - nx.i0 as i64).abs_diff(cur.j1 as i64 - cur.i1 as i64) as usize;
                if dd > max_dd || nx.j0 + max_ov < cur.j1 || nx.i1 <= cur.i1 {
                    continue;
                }
                let me = (cur.i1 - cur.i0).min(nx.i1 - nx.i0);
                let brk = (nx.i0 as i64 - cur.i1 as i64).max(nx.j0 as i64 - cur.j1 as i64);
                if dd > me || brk > 2 * me as i64 {
                    continue;
                }
                if best.is_none_or(|(d, _)| dd < d) {
                    best = Some((dd, b));
                }
            }
            let Some((_, b)) = best else { break };
            let nx = slots[b].take().expect("an unused chain");
            // the successor may start up to max_ov before cur ends, and so before cur starts
            // when cur is short, and may end earlier in j: keep the extent of all anchors
            cur.i0 = cur.i0.min(nx.i0);
            cur.j0 = cur.j0.min(nx.j0);
            cur.i1 = cur.i1.max(nx.i1);
            cur.j1 = cur.j1.max(nx.j1);
            cur.d = 0.5 * ((cur.j0 as f64 - cur.i0 as f64) + (cur.j1 as f64 - cur.i1 as f64));
            cur.anchors.extend(nx.anchors);
            cur.knots.extend(nx.knots);
        }
        // the pieces may overlap by up to max_ov: keep the knots sorted by position
        cur.knots.sort_by(|a, b| a.0.total_cmp(&b.0));
        out.push(cur);
    }
    out
}

/// The offset map of a chain at `x`: linear between knots, constant beyond them.
fn interp(knots: &[(f64, f64)], x: f64) -> f64 {
    let n = knots.len();
    if x <= knots[0].0 {
        return knots[0].1;
    }
    if x >= knots[n - 1].0 {
        return knots[n - 1].1;
    }
    let j = knots.partition_point(|&(kx, _)| kx <= x) - 1;
    let (x0, y0) = knots[j];
    let (x1, y1) = knots[j + 1];
    (y1 - y0) / (x1 - x0) * (x - x0) + y0
}

// -------------------------------------------------------------- tandem rule

/// A call before units are traced.
struct Raw {
    start: usize,
    end: usize,
    period: f64,
    p10: f64,
    p90: f64,
    /// Indices of the call's chains.
    chains: Vec<usize>,
}

/// The tandem rule. Coverage: both images of each chain, and the stretch between
/// them when it is at most 15% of the chain's offset. Components: covered runs,
/// closing holes of up to 2 kb. A chain whose first image starts in one component
/// and whose second image ends in another is removed, and the coverage is made
/// again, until none is. Each component with chains left is a call. Two
/// neighbouring calls of similar period (within 30%) less than a quarter period
/// apart are made one.
fn classify(chains: &[Chain], len: usize, o: &LongOptions) -> Vec<Raw> {
    let ok: Vec<usize> = (0..chains.len())
        .filter(|&x| {
            let c = &chains[x];
            let ext = (c.i1 - c.i0) as f64;
            c.d >= o.min_lag as f64 && c.d <= o.max_lag as f64 && ext >= (0.1 * c.d).max(3000.0)
        })
        .collect();
    let nb = len / BIN + 1;
    let gap_bins = 2000 / BIN;
    let mut forced: Vec<(usize, usize)> = Vec::new();
    let mut calls: Vec<Raw> = Vec::new();
    for pass in 0..2 {
        let mut cur = ok.clone();
        let mut lab = vec![-1i32; nb];
        loop {
            let mut diff = vec![0i32; nb + 2];
            let mut mark = |a: usize, b: usize| {
                diff[a.min(nb)] += 1;
                diff[b.min(nb) + 1] -= 1;
            };
            for &x in &cur {
                let c = &chains[x];
                mark(c.i0 / BIN, c.i1 / BIN);
                mark(c.j0 / BIN, c.j1 / BIN);
                if c.j0 > c.i1 && (c.j0 - c.i1) as f64 <= 0.15 * c.d {
                    mark(c.i1 / BIN, c.j0 / BIN);
                }
            }
            for &(a, b) in &forced {
                mark(a, b);
            }
            let (mut depth, mut comp, mut last) = (0i32, -1i32, usize::MAX);
            for b in 0..nb {
                depth += diff[b];
                if depth > 0 {
                    if last == usize::MAX || b - last > gap_bins + 1 {
                        comp += 1;
                    }
                    lab[b] = comp;
                    last = b;
                } else {
                    lab[b] = -1;
                }
            }
            let keep: Vec<usize> =
                cur.iter().copied().filter(|&x| lab[chains[x].i0 / BIN] == lab[(chains[x].j1 - 1) / BIN]).collect();
            let done = keep.len() == cur.len();
            cur = keep;
            if done {
                break;
            }
        }
        let mut groups: std::collections::BTreeMap<i32, Vec<usize>> = std::collections::BTreeMap::new();
        for &x in &cur {
            groups.entry(lab[chains[x].i0 / BIN]).or_default().push(x);
        }
        calls = groups.into_values().filter_map(|mine| period_of(chains, mine)).collect();
        calls.sort_by_key(|c| c.start);
        if pass == 0 {
            for w in calls.windows(2) {
                let (a, b) = (&w[0], &w[1]);
                let (lo, hi) = (a.period.min(b.period), a.period.max(b.period));
                if b.start as f64 - a.end as f64 <= 0.25 * lo && hi <= 1.3 * lo {
                    forced.push(((a.end / BIN).saturating_sub(1), b.start / BIN + 1));
                }
            }
            if forced.is_empty() {
                break;
            }
        }
    }
    calls.retain(|c| (c.end - c.start) as f64 / c.period >= 1.6);
    calls
}

/// Extent and period of one component's chains. The period at a position is the
/// smallest offset among the chains whose first image covers it, or else among
/// those whose second image does.
fn period_of(chains: &[Chain], mine: Vec<usize>) -> Option<Raw> {
    let lo = mine.iter().map(|&x| chains[x].i0).min()?;
    let hi = mine.iter().map(|&x| chains[x].j1).max()?;
    let b0 = lo / BIN;
    let n = hi / BIN - b0 + 1;
    let mut fwd = vec![f64::INFINITY; n];
    let mut bwd = vec![f64::INFINITY; n];
    for &x in &mine {
        let c = &chains[x];
        let ki = &c.knots;
        for b in c.i0 / BIN..=c.i1 / BIN {
            let v = interp(ki, (b as f64 + 0.5) * BIN as f64);
            fwd[b - b0] = fwd[b - b0].min(v);
        }
        let mut kj: Vec<(f64, f64)> = ki.iter().map(|&(i, d)| (i + d, d)).collect();
        kj.sort_by(|a, b| a.0.total_cmp(&b.0));
        for b in c.j0 / BIN..=c.j1 / BIN {
            let v = interp(&kj, (b as f64 + 0.5) * BIN as f64);
            bwd[b - b0] = bwd[b - b0].min(v);
        }
    }
    let mut per: Vec<f64> =
        fwd.iter().zip(&bwd).map(|(&f, &b)| if f.is_finite() { f } else { b }).filter(|v| v.is_finite()).collect();
    if per.is_empty() {
        return None;
    }
    let period = median(&mut per); // sorts `per`, which percentile needs
    Some(Raw { start: lo, end: hi, period, p10: percentile(&per, 10.0), p90: percentile(&per, 90.0), chains: mine })
}

// -------------------------------------------------------------------- units

/// Unit boundaries of a call: `bounds[u]..bounds[u + 1]` is unit `u`. This is the
/// one place that decides where units start and end.
///
/// The first boundary is the call's start. Each next boundary is the image of the
/// last one under the chains: x -> x + offset(x). The offset is that of a chain
/// whose first image covers x and whose offset is near the call's period (0.6 to
/// 1.6 times it; of several, the smallest). Where there is none, it is that of
/// the covering chain whose offset is nearest the period, within 0.25 to 2.5
/// times it. The offset is read at
/// the first covered position within a tenth of a period after x. Tracing stops
/// where no chain covers x, or at the call's end. The rest of the call is added
/// as a last (possibly partial) unit when it is more than 2 kb and at most 1.6
/// periods long. A call with fewer than two units traced this way is cut at one
/// and two periods from its start.
///
/// The result is one tiling of the call, in steps of one copy from the call's
/// start. In a mosaic array (units built of modules that are shuffled, repeated
/// or missing in some copies) another starting point gives another list of
/// units, of other lengths, so neither the boundaries nor the number of units is
/// a property of the array; its period distribution is.
///
/// `chains[c]` is the offset map of chain `c` (knots sorted by position) and
/// `extents[c]` its first image and offset.
pub(crate) fn trace_units(start: usize, end: usize, period: f64, chains: &[&[(f64, f64)]], extents: &[(usize, usize, f64)]) -> Vec<usize> {
    let b0 = start / BIN;
    let n = end / BIN - b0 + 2;
    let mut near = vec![f64::NAN; n];
    let mut any = vec![f64::NAN; n];
    let mut order: Vec<usize> = (0..chains.len()).collect();
    // largest offset first, so that the smallest is written last
    order.sort_by(|&a, &b| extents[b].2.total_cmp(&extents[a].2));
    for &x in &order {
        let (i0, i1, d) = extents[x];
        if d < 0.6 * period || d > 1.6 * period || i0 < start {
            continue;
        }
        for b in i0 / BIN..=(i1 / BIN).min(b0 + n - 1) {
            near[b - b0] = interp(chains[x], (b as f64 + 0.5) * BIN as f64);
        }
    }
    // furthest from the period first, so that the nearest is written last
    order.sort_by(|&a, &b| (extents[b].2 - period).abs().total_cmp(&(extents[a].2 - period).abs()));
    for &x in &order {
        let (i0, i1, d) = extents[x];
        if d < 0.25 * period || d > 2.5 * period || i0 < start {
            continue;
        }
        for b in i0 / BIN..=(i1 / BIN).min(b0 + n - 1) {
            any[b - b0] = interp(chains[x], (b as f64 + 0.5) * BIN as f64);
        }
    }
    let look = ((0.1 * period) as usize / BIN).max(1);
    let mut bounds = vec![start as f64];
    while bounds.len() < 100_000 {
        let x = bounds[bounds.len() - 1];
        let a = x as usize / BIN - b0;
        let window = a.min(n)..(a + look).min(n);
        let found = near[window.clone()].iter().find(|v| v.is_finite()).or_else(|| any[window].iter().find(|v| v.is_finite()));
        let Some(&off) = found else { break };
        let y = x + off;
        if y > end as f64 + 0.02 * period || y <= x {
            break;
        }
        bounds.push(y.min(end as f64));
    }
    let mut b: Vec<usize> = bounds.iter().map(|&x| x as usize).collect();
    let rest = end - b[b.len() - 1];
    if rest > 2000 && rest as f64 <= 1.6 * period {
        b.push(end);
    }
    if b.len() < 3 {
        let p = period as usize;
        b = vec![start, (start + p).min(end), (start + 2 * p).min(end)];
    }
    b.dedup();
    b
}

// ---------------------------------------------------------------- alignment

/// Edits of a global alignment of two stretches.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Edits {
    subs: u32,
    /// Bases of the first stretch aligned to a gap.
    dels: u32,
    /// Gap openings (insertions and deletions).
    opens: u32,
}

#[derive(Clone, Copy)]
struct Cell {
    /// Bases of the first stretch consumed; -1 = not reached.
    x: i32,
    e: Edits,
    /// 0 match or substitution, 1 deletion, 2 insertion.
    last: u8,
}

const UNREACHED: Cell = Cell { x: -1, e: Edits { subs: 0, dels: 0, opens: 0 }, last: 0 };

/// Largest edit distance tried between two anchors.
const MAX_EDITS: usize = 4096;

/// Global alignment of `a` to `b` with the fewest edits, by furthest-reaching
/// waves (O(n + d^2) time, O(d) memory). `None` when it takes more than `cap`
/// edits. Bytes other than A/C/G/T match nothing.
fn wave_align(a: &[u8], b: &[u8], cap: usize) -> Option<Edits> {
    let (n, m) = (a.len() as i32, b.len() as i32);
    let cap = cap.min(MAX_EDITS) as i32;
    if (n - m).abs() > cap {
        return None;
    }
    let snake = |mut x: i32, d: i32| {
        while x < n && x + d < m {
            let c = CODE[a[x as usize] as usize];
            if c > 3 || c != CODE[b[(x + d) as usize] as usize] {
                break;
            }
            x += 1;
        }
        x
    };
    let width = (2 * cap + 3) as usize;
    let at = |d: i32| (d + cap + 1) as usize;
    let mut prev = vec![UNREACHED; width];
    let mut cur = vec![UNREACHED; width];
    prev[at(0)] = Cell { x: snake(0, 0), e: Edits::default(), last: 0 };
    if n == m && prev[at(0)].x == n {
        return Some(Edits::default());
    }
    for e in 1..=cap {
        for d in (-e).max(-n)..=e.min(m) {
            let mut best = UNREACHED;
            // substitution
            let s = prev[at(d)];
            if s.x >= 0 && s.x < n && s.x + d < m {
                best = Cell { x: s.x + 1, e: Edits { subs: s.e.subs + 1, ..s.e }, last: 0 };
            }
            // deletion: a base of `a` against a gap
            let s = prev[at(d + 1)];
            if s.x >= 0 && s.x < n {
                let c = Cell {
                    x: s.x + 1,
                    e: Edits { dels: s.e.dels + 1, opens: s.e.opens + (s.last != 1) as u32, ..s.e },
                    last: 1,
                };
                if c.x > best.x || (c.x == best.x && c.e.opens < best.e.opens) {
                    best = c;
                }
            }
            // insertion: a base of `b` against a gap
            let s = prev[at(d - 1)];
            if s.x >= 0 && s.x + d <= m {
                let c = Cell { x: s.x, e: Edits { opens: s.e.opens + (s.last != 2) as u32, ..s.e }, last: 2 };
                if c.x > best.x || (c.x == best.x && c.e.opens < best.e.opens) {
                    best = c;
                }
            }
            if best.x >= 0 {
                let x = snake(best.x, d);
                if x > best.x {
                    best.last = 0;
                    best.x = x;
                }
                if d == m - n && best.x == n {
                    return Some(best.e);
                }
            }
            cur[at(d)] = best;
        }
        std::mem::swap(&mut prev, &mut cur);
        let lo = at((-e - 1).max(-cap - 1));
        let hi = at((e + 1).min(cap + 1));
        cur[lo..=hi].fill(UNREACHED);
    }
    None
}

/// The longest co-linear subset of anchors (strictly increasing in both
/// coordinates), in order.
fn colinear(mut a: Vec<(usize, usize)>) -> Vec<(usize, usize)> {
    a.sort_unstable_by(|x, y| x.0.cmp(&y.0).then(y.1.cmp(&x.1)));
    let mut tails: Vec<usize> = Vec::new(); // index of the last anchor of the best run of each length
    let mut prev = vec![usize::MAX; a.len()];
    for x in 0..a.len() {
        let l = tails.partition_point(|&t| a[t].1 < a[x].1);
        if l > 0 {
            prev[x] = tails[l - 1];
        }
        if l == tails.len() {
            tails.push(x);
        } else {
            tails[l] = x;
        }
    }
    let mut out = Vec::with_capacity(tails.len());
    let mut x = tails.last().copied().unwrap_or(usize::MAX);
    while x != usize::MAX {
        out.push(a[x]);
        x = prev[x];
    }
    out.reverse();
    out
}

/// How unit `a0..a1` aligns to the next unit `a1..b1`.
#[derive(Default)]
struct PairStats {
    /// Bases of the earlier stretch aligned to a base of the later one (matched or not).
    aligned: usize,
    matches: usize,
    subs: usize,
    opens: usize,
    /// (start, length) in the earlier unit, (start, length) in the later one.
    events: Vec<(usize, usize, usize, usize)>,
}

impl PairStats {
    /// The stretch `a` (start, length) against the stretch `b`, between two anchors
    /// (or between a unit boundary and an anchor: `inner` false, never an event).
    fn gap(&mut self, seq: &[u8], a: (usize, usize), b: (usize, usize), inner: bool, o: &LongOptions) {
        let ((pa, ga), (pb, gb)) = (a, b);
        if ga == 0 && gb == 0 {
            return;
        }
        let diff = ga.abs_diff(gb);
        let short = ga.min(gb);
        if diff < o.min_indel {
            if short == 0 {
                // the stretch faces a gap: one opening, nothing aligned
                self.opens += 1;
                return;
            }
            // a quarter of the bases may differ, beyond the length difference
            if let Some(e) = wave_align(&seq[pa..pa + ga], &seq[pb..pb + gb], diff + (short / 4).max(8)) {
                // bases of `a` aligned to a base of `b` (not those facing a gap)
                self.aligned += ga - e.dels as usize;
                self.matches += ga - e.subs as usize - e.dels as usize;
                self.subs += e.subs as usize;
                self.opens += e.opens as usize;
                return;
            }
        }
        if inner && ga.max(gb) >= o.min_indel {
            self.events.push((pa, ga, pb, gb));
        }
    }
}

/// Align unit `a0..a1` to `a1..b1` through `anch`, the call's anchors (sorted by
/// i): the longest co-linear set of anchors from the one unit into the other is
/// taken as matched, and the stretches between consecutive anchors are aligned
/// by edit distance or, when their lengths differ by `min_indel` or more or they
/// are too different to align, left unaligned and recorded.
fn align_pair(seq: &[u8], anch: &[(usize, usize)], a0: usize, a1: usize, b1: usize, k: usize, o: &LongOptions) -> PairStats {
    let mut st = PairStats::default();
    let lo = anch.partition_point(|&(i, _)| i < a0);
    let hi = anch.partition_point(|&(i, _)| i + k <= a1);
    if lo >= hi {
        return st;
    }
    let sel: Vec<(usize, usize)> = anch[lo..hi].iter().copied().filter(|&(_, j)| j >= a1 && j + k <= b1).collect();
    let (mut pa, mut pb) = (a0, a1);
    let mut first = true;
    for (i, j) in colinear(sel) {
        // an anchor overlapping the one before it is used from where that one ended
        let s = pa.saturating_sub(i).max(pb.saturating_sub(j));
        if s >= k {
            continue;
        }
        st.gap(seq, (pa, i + s - pa), (pb, j + s - pb), !first, o);
        first = false;
        st.aligned += k - s;
        st.matches += k - s;
        pa = i + k;
        pb = j + k;
    }
    if !first {
        st.gap(seq, (pa, a1 - pa), (pb, b1 - pb), false, o);
    }
    st
}

// ------------------------------------------------------------------ the caller

fn round4(x: f64) -> f64 {
    (x * 1e4).round() / 1e4
}

/// Units, pairwise alignment and class of one call; `None` when adjacent units
/// align over less than 20% of their length.
fn describe(seq: &[u8], raw: &Raw, chains: &[Chain], mask: &Mask, k: usize, o: &LongOptions) -> Option<LongArray> {
    let knot_refs: Vec<&[(f64, f64)]> = raw.chains.iter().map(|&x| chains[x].knots.as_slice()).collect();
    let extents: Vec<(usize, usize, f64)> = raw.chains.iter().map(|&x| (chains[x].i0, chains[x].i1, chains[x].d)).collect();
    let bounds = trace_units(raw.start, raw.end, raw.period, &knot_refs, &extents);
    if bounds.len() < 3 {
        return None;
    }
    let mut anch: Vec<(usize, usize)> = raw.chains.iter().flat_map(|&x| chains[x].anchors.iter().copied()).collect();
    anch.sort_unstable();
    let nu = bounds.len() - 1;
    let mut units: Vec<LongUnit> = (0..nu)
        .map(|u| LongUnit { start: bounds[u], end: bounds[u + 1], orientation: '+', aligned_fraction: None, identity: None })
        .collect();
    let mut indels = Vec::new();
    let (mut fracs, mut idents) = (Vec::new(), Vec::new());
    // aligned fraction x identity of each adjacent pair, for the representative
    let mut pair_score = vec![f64::NAN; nu];
    for u in 0..nu - 1 {
        let (a0, a1, b1) = (bounds[u], bounds[u + 1], bounds[u + 2]);
        if a1 - a0 < 1000 || b1 - a1 < 1000 {
            continue;
        }
        let st = align_pair(seq, &anch, a0, a1, b1, k, o);
        let frac = (st.aligned as f64 / (a1 - a0).min(b1 - a1) as f64).min(1.0);
        let cols = st.matches + st.subs + st.opens;
        let ident = (cols > 0).then(|| st.matches as f64 / cols as f64);
        units[u].aligned_fraction = Some(round4(frac));
        units[u].identity = ident.map(round4);
        fracs.push(frac);
        if let Some(i) = ident {
            idents.push(i);
        }
        pair_score[u] = frac * ident.unwrap_or(0.0);
        for (s, l, ns, nl) in st.events {
            indels.push(LongIndel { unit: u, start: s, length: l, next_start: ns, next_length: nl });
        }
    }
    let frac = if fracs.is_empty() { 0.0 } else { median(&mut fracs) };
    let copies = (raw.end - raw.start) as f64 / raw.period;
    let class = if frac >= 0.5 {
        if copies >= 2.5 {
            LongClass::Array
        } else {
            LongClass::Duplication
        }
    } else if frac >= 0.2 {
        LongClass::Partial
    } else {
        return None;
    };
    // the unit that aligns best to its neighbours, the first of equals; not the
    // last unit, which may be a partial copy
    let mut rep = (0, f64::NEG_INFINITY);
    for u in 0..nu - 1 {
        let near: Vec<f64> =
            [u.checked_sub(1).map(|p| pair_score[p]), Some(pair_score[u])].into_iter().flatten().filter(|s| !s.is_nan()).collect();
        if !near.is_empty() {
            let s = near.iter().sum::<f64>() / near.len() as f64;
            if s > rep.1 {
                rep = (u, s);
            }
        }
    }
    let (r0, r1) = (units[rep.0].start, units[rep.0].end);
    let mut depth = vec![0u32; (r1 - r0).div_ceil(DEPTH_BIN)];
    for &x in &raw.chains {
        let c = &chains[x];
        for (s, e) in [(c.i0, c.i1), (c.j0, c.j1)] {
            for (b, d) in depth.iter_mut().enumerate() {
                let mid = (r0 + b * DEPTH_BIN + DEPTH_BIN / 2).min(r1 - 1);
                *d += (s <= mid && mid < e) as u32;
            }
        }
    }
    Some(LongArray {
        sequence_name: String::new(),
        start: raw.start,
        end: raw.end,
        class,
        period: raw.period.round() as usize,
        period_p10: raw.p10.round() as usize,
        period_p90: raw.p90.round() as usize,
        copies: round4(copies),
        aligned_fraction: round4(frac),
        identity: (!idents.is_empty()).then(|| round4(median(&mut idents))),
        masked_fraction: round4(mask.fraction(raw.start, raw.end)),
        representative: Interval { start: r0, end: r1 },
        representative_depth: depth,
        units,
        indels,
    })
}

/// Tandem arrays with long units in one sequence.
///
/// `seq` is DNA in either case; any byte other than A/C/G/T ends a seed word.
/// `masked` lists intervals (0-based, end exclusive, in any order, overlapping or
/// not) that give no seeds and do not count toward the chaining gap: pass the
/// short-period tandem repeats already called, so that satellites are not found a
/// second time, or nothing. A call lying more than `opt.max_masked` inside them is
/// dropped. The calls are sorted by start and have an empty `sequence_name`.
///
/// The result is the same for any number of threads; work is spread over the
/// current rayon pool. On human chr1 (248 Mb) the peak was 0.63 GB, `seq`
/// included (see `docs/ultrafast.md`).
///
/// ```
/// use ultra_repeats::ultrafast::longtan::{long_arrays, LongOptions};
/// assert!(long_arrays(b"ACGTACGTNNNN", &[], &LongOptions::default()).is_empty());
/// ```
pub fn long_arrays(seq: &[u8], masked: &[(usize, usize)], opt: &LongOptions) -> Vec<LongArray> {
    let k = opt.k.clamp(8, 32);
    if !long_arrays_possible(seq.len(), k, opt) {
        return Vec::new();
    }
    let mask = Mask::new(masked, seq.len());
    long_arrays_from(seq, &mask, forward_chains(seq, &mask, k, opt), k, opt)
}

/// Whether [`long_arrays`] can find anything in a sequence of this length.
fn long_arrays_possible(len: usize, k: usize, opt: &LongOptions) -> bool {
    // a call spans at least 1.6 periods
    !(len < k || (len as f64) < 1.6 * opt.min_period as f64 || opt.max_lag < opt.min_lag)
}

/// The same-strand chains of a sequence before they are joined.
fn forward_chains(seq: &[u8], mask: &Mask, k: usize, opt: &LongOptions) -> Vec<Chain> {
    let anch = anchors(seq, mask, k, opt);
    chain(&anch, mask, k, opt)
}

/// [`long_arrays`] from the chains of `forward_chains`.
fn long_arrays_from(seq: &[u8], mask: &Mask, chains: Vec<Chain>, k: usize, opt: &LongOptions) -> Vec<LongArray> {
    let chains = join_chains(chains, opt.join_gap, opt.join_drift, opt.join_overlap);
    let raws: Vec<Raw> = classify(&chains, seq.len(), opt)
        .into_iter()
        .filter(|r| r.period >= opt.min_period as f64 && mask.fraction(r.start, r.end) <= opt.max_masked)
        .collect();
    raws.par_iter().filter_map(|r| describe(seq, r, &chains, mask, k, opt)).collect()
}

/// [`long_arrays`] on every record, with each call's `sequence_name` set.
/// `masked[r]` holds the masked intervals of record `r`; records beyond the end
/// of `masked` have none. Calls are in record order, then by start.
pub fn long_arrays_in(recs: &[super::Record], masked: &[Vec<(usize, usize)>], opt: &LongOptions) -> Vec<LongArray> {
    let run = |r: usize| {
        let mut calls = long_arrays(&recs[r].seq, masked.get(r).map_or(&[], Vec::as_slice), opt);
        for c in calls.iter_mut() {
            c.sequence_name = recs[r].name.clone();
        }
        calls
    };
    // long sequences one at a time (each uses every thread), so that memory is
    // that of one sequence; short ones side by side
    let mut out: Vec<Vec<LongArray>> = (0..recs.len()).map(|_| Vec::new()).collect();
    let (big, small): (Vec<usize>, Vec<usize>) = (0..recs.len()).partition(|&r| recs[r].seq.len() >= BIG_SEQ);
    for r in big {
        out[r] = run(r);
    }
    let done: Vec<(usize, Vec<LongArray>)> = small.par_iter().map(|&r| (r, run(r))).collect();
    for (r, calls) in done {
        out[r] = calls;
    }
    out.into_iter().flatten().collect()
}

/// Write calls as JSON: `{"LongArrays": [...]}`, followed by `"InvertedRepeats"` and
/// `"SegmentFamilies"` when they are given (experimental, `--long-inverted`).
pub fn write_long_json<W: std::io::Write>(
    w: W,
    calls: &[LongArray],
    inverted: Option<&[InvertedRepeat]>,
    families: Option<&[SegmentFamily]>,
) -> anyhow::Result<()> {
    #[derive(serde::Serialize)]
    #[serde(rename_all = "PascalCase")]
    struct Out<'a> {
        long_arrays: &'a [LongArray],
        #[serde(skip_serializing_if = "Option::is_none")]
        inverted_repeats: Option<&'a [InvertedRepeat]>,
        #[serde(skip_serializing_if = "Option::is_none")]
        segment_families: Option<&'a [SegmentFamily]>,
    }
    serde_json::to_writer(w, &Out { long_arrays: calls, inverted_repeats: inverted, segment_families: families })?;
    Ok(())
}

// --------------------------------------------------------- inverted repeats

/// Experimental. A long inverted repeat: the `left` arm matches the reverse
/// complement of the `right` arm. Coordinates are 0-based, `end` exclusive.
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
#[serde(rename_all = "PascalCase")]
pub struct InvertedRepeat {
    /// Empty from [`inverted_repeats`]; set by [`inverted_repeats_in`].
    pub sequence_name: String,
    pub left: Interval,
    pub right: Interval,
    /// Bases between the arms (0 when they meet or overlap).
    pub spacer: usize,
    /// Length of the shorter arm.
    pub arm_length: usize,
    /// Bases of the left arm aligned to a base of the reverse complement of the right
    /// arm (bases facing a gap do not count), over the length of the shorter arm.
    pub aligned_fraction: f64,
    /// Matches / (matches + mismatches + gap openings) over the aligned part.
    pub identity: Option<f64>,
    /// Fraction of the two arms inside the masked intervals.
    pub masked_fraction: f64,
    /// `palindrome` when the spacer is no longer than `arm_length`, else `dispersed`.
    pub structure: InvertedStructure,
    /// Index of the record's family in the `SegmentFamilies` written beside it
    /// ([`segment_families`]); absent from [`inverted_repeats`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub family: Option<usize>,
}

/// Experimental. How the arms of an [`InvertedRepeat`] lie.
#[derive(serde::Serialize, serde::Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum InvertedStructure {
    /// The spacer is at most as long as the shorter arm.
    Palindrome,
    /// The spacer is longer than the shorter arm.
    Dispersed,
}

impl InvertedStructure {
    fn of(spacer: usize, arm: usize) -> InvertedStructure {
        if spacer <= arm {
            InvertedStructure::Palindrome
        } else {
            InvertedStructure::Dispersed
        }
    }
}

/// Anchors (i, j), i < j, where the word at i is the reverse complement of the
/// word at j: each sampled occurrence with the next `o.next` inverted occurrences
/// after it, up to `max_lag` away, that pass the local cap (which applies to both
/// lists); occurrences dropped by the cap do not count toward `o.next`.
fn pair_inverted(fwd: &[(u64, usize)], rev: &[(u64, usize)], k: usize, o: &LongOptions, out: &mut Vec<(usize, usize)>) {
    let (kf, kr) = (local_keep(fwd, o), local_keep(rev, o));
    let mut r0 = 0;
    for (t, &(w, i)) in fwd.iter().enumerate() {
        while r0 < rev.len() && rev[r0].0 < w {
            r0 += 1;
        }
        if !kf[t] {
            continue;
        }
        // the first inverted occurrence that does not overlap the word at i
        let mut u = r0 + rev[r0..].partition_point(|&(rw, j)| rw == w && j < i + k);
        // the next `o.next` inverted occurrences up to max_lag away that pass the cap
        let mut taken = 0;
        while u < rev.len() && rev[u].0 == w && taken < o.next && rev[u].1 - i <= o.max_lag {
            if kr[u] {
                out.push((i, rev[u].1));
                taken += 1;
            }
            u += 1;
        }
    }
}

/// The inverted chains of a sequence before they are joined, in mirrored
/// coordinates: an anchor (i, m) says that the word at i is the reverse complement of
/// the word at j = len - k - m, so that an inverted match runs along a diagonal.
fn inverted_raw_chains(seq: &[u8], mask: &Mask, k: usize, opt: &LongOptions) -> Vec<Chain> {
    let len = seq.len();
    let sample = opt.sample.max(1);
    let npass = (len as u64 / sample / 4_000_000).clamp(1, 16);
    // j is mirrored, so that an inverted match runs along a diagonal
    let mut anch: Vec<(usize, usize)> = Vec::new();
    for pass in 0..npass {
        let fwd = words_of(seq, mask, k, sample, pass, npass, false);
        let rev = words_of(seq, mask, k, sample, pass, npass, true);
        pair_inverted(&fwd, &rev, k, opt, &mut anch);
    }
    for a in anch.iter_mut() {
        a.1 = len - k - a.1;
    }
    anch.par_sort_unstable();
    let unmasked = len - mask.before(len);
    let ic: Vec<usize> = anch.par_iter().map(|&(i, _)| i - mask.before(i)).collect();
    let jc: Vec<usize> = anch
        .par_iter()
        .map(|&(_, m)| {
            let j = len - k - m;
            unmasked - (j - mask.before(j))
        })
        .collect();
    chain_with(&anch, &ic, &jc, k, opt)
}

/// Anchors without those whose diagonal is more than `t` from the median of their 7
/// neighbours (stray matches), then the longest subset strictly increasing in both
/// coordinates, in order.
fn clean_anchors(anchors: &[(usize, usize)], t: usize) -> Vec<(usize, usize)> {
    let mut a = anchors.to_vec();
    a.sort_unstable();
    a.dedup();
    let d: Vec<i64> = a.iter().map(|&(i, j)| j as i64 - i as i64).collect();
    let n = a.len();
    let kept: Vec<(usize, usize)> = (0..n)
        .filter(|&x| {
            let mut w: Vec<i64> = d[x.saturating_sub(3)..(x + 4).min(n)].to_vec();
            w.sort_unstable();
            d[x].abs_diff(w[w.len() / 2]) as usize <= t
        })
        .map(|x| a[x])
        .collect();
    colinear(kept)
}

/// A chain made of the given (cleaned) anchors.
fn chain_of(a: &[(usize, usize)], k: usize) -> Chain {
    let mut offs: Vec<f64> = a.iter().map(|&(i, j)| j as f64 - i as f64).collect();
    let (first, last) = (a[0], a[a.len() - 1]);
    Chain { i0: first.0, i1: last.0 + k, j0: first.1, j1: last.1 + k, d: median(&mut offs), anchors: a.to_vec(), knots: Vec::new() }
}

/// Cut a chain where its diagonal jumps by more than `t` between consecutive anchors.
fn split_at_jumps(c: &Chain, k: usize, t: usize) -> Vec<Chain> {
    let a = clean_anchors(&c.anchors, t);
    let mut out = Vec::new();
    let mut s = 0;
    for x in 1..=a.len() {
        let cut = x == a.len() || (a[x].1 as i64 - a[x].0 as i64).abs_diff(a[x - 1].1 as i64 - a[x - 1].0 as i64) as usize > t;
        if cut {
            if x - s >= MIN_CHAIN_ANCHORS {
                out.push(chain_of(&a[s..x], k));
            }
            s = x;
        }
    }
    out
}

/// Ungapped x-drop extension of both ends of a chain. With `inv`, the second
/// coordinate is mirrored (see `inverted_raw_chains`) and its bases are read as the
/// complement of the base at len - 1 - m; the arms are not extended across each other.
fn extend_chain(c: &mut Chain, seq: &[u8], inv: bool) {
    let len = seq.len();
    let code2 = |m: usize| {
        if inv {
            let x = CODE[seq[len - 1 - m] as usize];
            if x < 4 { 3 - x } else { 4 }
        } else {
            CODE[seq[m] as usize]
        }
    };
    let score = |i: usize, m: usize| {
        let x = CODE[seq[i] as usize];
        if x < 4 && x == code2(m) { 1 } else { -3 }
    };
    // a pair of positions is allowed when it keeps the arms apart
    let apart = |i: usize, m: usize| if inv { i < len - 1 - m } else { i != m };
    let (mut sc, mut best, mut bt) = (0i64, 0i64, 0usize);
    for t in 1..=EXT_CAP.min(c.i0).min(c.j0) {
        let (i, m) = (c.i0 - t, c.j0 - t);
        if !apart(i, m) {
            break;
        }
        sc += score(i, m);
        if sc > best {
            (best, bt) = (sc, t);
        }
        if best - sc > XDROP {
            break;
        }
    }
    c.i0 -= bt;
    c.j0 -= bt;
    let (mut sc, mut best, mut bt) = (0i64, 0i64, 0usize);
    for t in 0..EXT_CAP {
        let (i, m) = (c.i1 + t, c.j1 + t);
        if i >= len || m >= len || !apart(i, m) {
            break;
        }
        sc += score(i, m);
        if sc > best {
            (best, bt) = (sc, t + 1);
        }
        if best - sc > XDROP {
            break;
        }
    }
    c.i1 += bt;
    c.j1 += bt;
}

/// The shortest arm a pair may have: `min_arm`, less 2% when arms are extended. On the
/// synthetic benchmark the extended arm ends were within 33 bp of the true ends at 5%
/// divergence and 211 bp at 10% (90th percentiles), so a true arm of exactly `min_arm`
/// is otherwise lost whenever an end falls a few bases short.
fn shortest_arm(o: &LongOptions) -> usize {
    if o.extend_arms {
        o.min_arm - o.min_arm / 50
    } else {
        o.min_arm
    }
}

/// The chains of a pair search (inverted, or same-strand without the tandem rule):
/// with `cut_pairs`, chains are cut at diagonal jumps of more than `pair_max_jump` and
/// joined across breaks only when co-linear within that; without, they are joined as in
/// [`long_arrays`]. With `extend_arms`, the ends are extended.
fn pair_chains(chains: Vec<Chain>, seq: &[u8], inv: bool, k: usize, o: &LongOptions) -> Vec<Chain> {
    let mut v = if o.cut_pairs {
        let t = o.pair_max_jump;
        let mut pieces: Vec<Chain> = chains.par_iter().flat_map(|c| split_at_jumps(c, k, t)).collect();
        pieces.sort_by_key(|c| (c.i0, c.j0, c.i1, c.j1));
        join_chains(pieces, o.join_gap, t.min(o.join_drift), o.join_overlap)
    } else {
        join_chains(chains, o.join_gap, o.join_drift, o.join_overlap)
    };
    if o.extend_arms {
        v.par_iter_mut().for_each(|c| extend_chain(c, seq, inv));
    }
    v
}

/// Experimental: long inverted repeats in one sequence, found as [`long_arrays`]
/// finds direct ones. A sampled word is paired with reverse-complement copies of
/// itself further on (same sampling, masking and local frequency cap); the pairs
/// are chained along anti-diagonals (i + j nearly constant) with the same gap and
/// drift limits, and chains are joined across breaks. Each chain whose arms are at
/// least `opt.min_arm` long and at most `opt.max_masked` masked is one record;
/// nothing is merged, so a region with many inverted copies gives many
/// overlapping records. Sorted by the left arm's start; deterministic for any
/// number of threads.
pub fn inverted_repeats(seq: &[u8], masked: &[(usize, usize)], opt: &LongOptions) -> Vec<InvertedRepeat> {
    let k = opt.k.clamp(8, 32);
    if seq.len() < 2 * k.max(opt.min_arm) {
        return Vec::new();
    }
    inverted_with(seq, &Mask::new(masked, seq.len()), k, opt)
}

/// [`inverted_repeats`] with the mask built and the length checked.
fn inverted_with(seq: &[u8], mask: &Mask, k: usize, opt: &LongOptions) -> Vec<InvertedRepeat> {
    let len = seq.len();
    let chains = pair_chains(inverted_raw_chains(seq, mask, k, opt), seq, true, k, opt);
    let mut out: Vec<InvertedRepeat> = chains
        .par_iter()
        .filter_map(|c| {
            let (ls, le) = (c.i0, c.i1);
            let (rs, re) = (len - c.j1, len - c.j0);
            let arm = (le - ls).min(re - rs);
            if arm < shortest_arm(opt) || rs < ls {
                return None;
            }
            let in_mask = (mask.before(le) - mask.before(ls)) + (mask.before(re) - mask.before(rs));
            let masked_fraction = in_mask as f64 / ((le - ls) + (re - rs)) as f64;
            if masked_fraction > opt.max_masked {
                return None;
            }
            // anchors as (offset in the left arm, offset in the reverse complement of the right arm)
            let pairs: Vec<(usize, usize)> = c.anchors.iter().map(|&(i, m)| (i - ls, m - c.j0)).collect();
            let (aligned_fraction, identity) = copy_stats(seq, (ls, le), (rs, re), true, pairs, k, opt);
            let spacer = rs.saturating_sub(le);
            Some(InvertedRepeat {
                sequence_name: String::new(),
                left: Interval { start: ls, end: le },
                right: Interval { start: rs, end: re },
                spacer,
                arm_length: arm,
                aligned_fraction,
                identity,
                masked_fraction: round4(masked_fraction),
                structure: InvertedStructure::of(spacer, arm),
                family: None,
            })
        })
        .collect();
    out.sort_by_key(|r| (r.left.start, r.right.start, r.left.end));
    out
}

/// Aligned fraction (over the shorter copy) and identity of copy `a` against copy
/// `b` (both (start, end)), through a chain's anchors given as (offset in `a`,
/// offset in `b` as read). With `rc`, `b` is read reverse-complemented.
fn copy_stats(
    seq: &[u8],
    a: (usize, usize),
    b: (usize, usize),
    rc: bool,
    mut pairs: Vec<(usize, usize)>,
    k: usize,
    o: &LongOptions,
) -> (f64, Option<f64>) {
    let mut two: Vec<u8> = seq[a.0..a.1].to_vec();
    if rc {
        two.extend(seq[b.0..b.1].iter().rev().map(|&c| match CODE[c as usize] {
            0 => b'T',
            1 => b'G',
            2 => b'C',
            3 => b'A',
            _ => b'N',
        }));
    } else {
        two.extend_from_slice(&seq[b.0..b.1]);
    }
    let la = a.1 - a.0;
    for p in pairs.iter_mut() {
        p.1 += la;
    }
    pairs.sort_unstable();
    let st = align_pair(&two, &pairs, 0, la, two.len(), k, o);
    let cols = st.matches + st.subs + st.opens;
    let arm = la.min(b.1 - b.0).max(1);
    (round4((st.aligned as f64 / arm as f64).min(1.0)), (cols > 0).then(|| round4(st.matches as f64 / cols as f64)))
}

/// Same-strand chains whose two copies are at least `opt.min_arm` long and at
/// most `opt.max_masked` masked, sorted by (earlier copy, later copy).
fn direct_chains(seq: &[u8], masked: &[(usize, usize)], opt: &LongOptions) -> (Vec<Chain>, Mask, usize) {
    let k = opt.k.clamp(8, 32);
    let mask = Mask::new(masked, seq.len());
    if !direct_possible(seq.len(), k, opt) {
        return (Vec::new(), mask, k);
    }
    let chains = direct_from(seq, &mask, forward_chains(seq, &mask, k, opt), k, opt);
    (chains, mask, k)
}

/// Whether the same-strand pair search can find anything in a sequence of this length.
fn direct_possible(len: usize, k: usize, opt: &LongOptions) -> bool {
    !(len < 2 * k.max(opt.min_arm) || opt.max_lag < opt.min_lag)
}

/// The same-strand pair chains from the chains of `forward_chains`.
fn direct_from(seq: &[u8], mask: &Mask, raw: Vec<Chain>, k: usize, opt: &LongOptions) -> Vec<Chain> {
    let mut chains: Vec<Chain> = pair_chains(raw, seq, false, k, opt)
        .into_iter()
        .filter(|c| (c.i1 - c.i0).min(c.j1 - c.j0) >= shortest_arm(opt))
        .filter(|c| {
            let m = (mask.before(c.i1) - mask.before(c.i0)) + (mask.before(c.j1) - mask.before(c.j0));
            m as f64 / ((c.i1 - c.i0) + (c.j1 - c.j0)) as f64 <= opt.max_masked
        })
        .collect();
    chains.sort_by_key(|c| (c.i0, c.j0, c.i1));
    chains
}

/// Experimental, for measurement: every same-strand chain whose two copies are at
/// least `opt.min_arm` long and at most `opt.max_masked` masked, as (earlier copy,
/// later copy), without the tandem rule of [`long_arrays`]. This is the direct
/// counterpart of [`inverted_repeats`]: it includes copies separated by other
/// sequence.
pub fn direct_pairs(seq: &[u8], masked: &[(usize, usize)], opt: &LongOptions) -> Vec<(Interval, Interval)> {
    direct_chains(seq, masked, opt)
        .0
        .iter()
        .map(|c| (Interval { start: c.i0, end: c.i1 }, Interval { start: c.j0, end: c.j1 }))
        .collect()
}

/// For measurement: every inverted ('-') and same-strand ('+') pair chain with arms of
/// at least `opt.min_arm` and at most `opt.max_masked` masked, joined as `opt` says, with
/// the diagonal jumps of more than 100 bp between consecutive anchors along it (stray
/// anchors removed first): (orientation, first arm, second arm, [(position, jump, gap in
/// the first copy, gap in the second)]); the gaps are between the two anchors' words.
#[doc(hidden)]
#[allow(clippy::type_complexity)]
pub fn pair_jumps(seq: &[u8], masked: &[(usize, usize)], opt: &LongOptions) -> Vec<(char, Interval, Interval, Vec<(usize, i64, i64, i64)>)> {
    let k = opt.k.clamp(8, 32);
    let len = seq.len();
    if len < 2 * k.max(opt.min_arm) || opt.max_lag < opt.min_lag {
        return Vec::new();
    }
    let mask = Mask::new(masked, len);
    let frac = |a: (usize, usize), b: (usize, usize)| {
        let m = (mask.before(a.1) - mask.before(a.0)) + (mask.before(b.1) - mask.before(b.0));
        m as f64 / ((a.1 - a.0) + (b.1 - b.0)) as f64
    };
    let jumps = |c: &Chain| {
        let a = clean_anchors(&c.anchors, 100);
        a.windows(2)
            .filter_map(|w| {
                let dj = (w[1].1 as i64 - w[1].0 as i64) - (w[0].1 as i64 - w[0].0 as i64);
                let (gi, gj) = (w[1].0 as i64 - w[0].0 as i64 - k as i64, w[1].1 as i64 - w[0].1 as i64 - k as i64);
                (dj.unsigned_abs() > 100).then_some((w[1].0, dj, gi, gj))
            })
            .collect::<Vec<_>>()
    };
    let mut out = Vec::new();
    for c in pair_chains(inverted_raw_chains(seq, &mask, k, opt), seq, true, k, opt) {
        let (l, r) = ((c.i0, c.i1), (len - c.j1, len - c.j0));
        if (l.1 - l.0).min(r.1 - r.0) >= shortest_arm(opt) && r.0 >= l.0 && frac(l, r) <= opt.max_masked {
            out.push(('-', Interval { start: l.0, end: l.1 }, Interval { start: r.0, end: r.1 }, jumps(&c)));
        }
    }
    for c in direct_chains(seq, masked, opt).0 {
        let j = jumps(&c);
        out.push(('+', Interval { start: c.i0, end: c.i1 }, Interval { start: c.j0, end: c.j1 }, j));
    }
    out
}

// ---------------------------------------------------------- segment families

/// Experimental. What a [`SegmentFamily`] looks like.
#[derive(serde::Serialize, serde::Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum FamilyClass {
    /// Two copies in opposite orientation, no further apart than the shorter is long.
    Palindrome,
    /// Two copies in opposite orientation, further apart.
    InvertedPair,
    /// Two copies in the same orientation.
    DirectPair,
    /// Three or more copies, in both orientations.
    Mixed,
    /// Three or more copies, all in one orientation.
    DirectMulticopy,
    /// One copy, matched only to itself (the arms of its pairs fell into one copy).
    SelfMatch,
}

/// Experimental. One copy of a [`SegmentFamily`]. Coordinates are 0-based, `end` exclusive.
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
#[serde(rename_all = "PascalCase")]
pub struct SegmentCopy {
    /// Median start and median end of the pair arms that make up this copy.
    pub start: usize,
    pub end: usize,
    /// '+' when in the orientation of the family's reference copy, '-' when reverse-complemented.
    pub orientation: char,
    /// Identity of the best pair found between this copy and the reference copy;
    /// `None` for the reference itself and for copies linked to it only through others.
    pub identity: Option<f64>,
    /// Pair arms that make up this copy.
    pub arms: usize,
}

/// Experimental. One pair (chain) of a [`SegmentFamily`], between two of its copies.
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
#[serde(rename_all = "PascalCase")]
pub struct FamilyLink {
    /// Indices into the family's `copies`; `a` holds the pair's earlier arm.
    pub a: usize,
    pub b: usize,
    /// The pair's own arms, which may differ from the copies' coordinates.
    pub a_arm: Interval,
    pub b_arm: Interval,
    /// '-' for an inverted pair, '+' for a same-strand pair.
    pub orientation: char,
    pub identity: Option<f64>,
    pub aligned_fraction: f64,
    /// Whether the pair agrees with the copies' orientations: '+' between copies of
    /// one orientation, '-' between copies of opposite ones.
    pub consistent: bool,
    /// Index of the pair in `InvertedRepeats` (inverted pairs only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inverted_repeat: Option<usize>,
}

/// Experimental. A repeated segment reported once: its copies, each with its
/// orientation relative to a reference copy, built from the inverted and the
/// same-strand pairs (see [`segment_families`]).
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
#[serde(rename_all = "PascalCase")]
pub struct SegmentFamily {
    pub sequence_name: String,
    pub class: FamilyClass,
    /// From the first copy's start to the last copy's end.
    pub span: Interval,
    /// Median copy length.
    pub length: usize,
    /// Sorted by start.
    pub copies: Vec<SegmentCopy>,
    /// Index into `copies` of the reference copy: the copy with the most pairs.
    pub reference: usize,
    /// Copies in the reference's orientation, and reverse-complemented.
    pub forward: usize,
    pub reverse: usize,
    /// Pairs whose orientation disagrees with the copies' (a cycle of pairs with an
    /// odd number of inversions, or an inverted pair within one copy).
    pub inconsistent_links: usize,
    pub links: Vec<FamilyLink>,
    /// No other family contains this one (see `relations`).
    pub top_level: bool,
    /// Other families of the same sequence whose copies share bases with this one's:
    /// families are not a partition, because pair arms of different lengths over one
    /// mosaic give families of nested or shifted extent.
    pub relations: Vec<FamilyRelation>,
}

/// Experimental. How a [`SegmentFamily`] relates to another one of the same sequence.
#[derive(serde::Serialize, serde::Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum RelationKind {
    /// At least 90% of this family's copy bases lie in the other's copies, not the reverse.
    Within,
    /// At least 90% of the other's copy bases lie in this family's copies, not the reverse.
    Contains,
    /// Both: the two families describe nearly the same copies.
    Same,
    /// At least 10% of one family's copy bases lie in the other's, but neither holds 90%.
    Overlaps,
}

/// Experimental. One relation of a [`SegmentFamily`] (see [`RelationKind`]).
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
#[serde(rename_all = "PascalCase")]
pub struct FamilyRelation {
    /// Index of the other family in `SegmentFamilies`.
    pub family: usize,
    pub kind: RelationKind,
    /// Share of this family's copy bases that lie in the other's copies.
    pub fraction: f64,
    /// Share of the other family's copy bases that lie in this one's copies.
    pub other_fraction: f64,
    /// '+' when the shared bases are in the same orientation relative to the two
    /// references (90% of them or more), '-' when in opposite orientation, '?' when mixed.
    pub orientation: char,
}

/// Fill `relations` and `top_level` of the families of one sequence.
fn relate_families(fams: &mut [SegmentFamily]) {
    // all copies, by start: (start, end, family, orientation)
    let mut all: Vec<(usize, usize, usize, i8)> = Vec::new();
    for (f, fam) in fams.iter().enumerate() {
        for c in &fam.copies {
            all.push((c.start, c.end, f, if c.orientation == '+' { 1 } else { -1 }));
        }
    }
    all.sort_unstable();
    let maxlen = all.iter().map(|a| a.1 - a.0).max().unwrap_or(0);
    let total: Vec<usize> = fams.iter().map(|f| f.copies.iter().map(|c| c.end - c.start).sum()).collect();
    // shared[(f, g)] = (bases of f's copies inside g's copies, same-orientation bases, opposite)
    let mut shared: std::collections::BTreeMap<(usize, usize), (usize, usize, usize)> = std::collections::BTreeMap::new();
    for (x, &(s, e, f, o)) in all.iter().enumerate() {
        let lo = all.partition_point(|a| a.0 + maxlen < s);
        let hi = all.partition_point(|a| a.0 < e);
        // bases of this copy inside each other family's copies, counted once per family
        let mut by_fam: std::collections::BTreeMap<usize, Vec<(usize, usize, i8)>> = std::collections::BTreeMap::new();
        for (y, &(s2, e2, g, o2)) in all.iter().enumerate().take(hi).skip(lo) {
            if g != f && y != x && s2 < e && e2 > s {
                by_fam.entry(g).or_default().push((s2.max(s), e2.min(e), o * o2));
            }
        }
        for (g, mut ivs) in by_fam {
            ivs.sort_unstable();
            let (mut cov, mut same, mut opp, mut cur) = (0usize, 0usize, 0usize, s);
            for (a, b, r) in ivs {
                let a = a.max(cur);
                if b > a {
                    cov += b - a;
                    if r > 0 { same += b - a } else { opp += b - a }
                    cur = b;
                }
            }
            let v = shared.entry((f, g)).or_default();
            v.0 += cov;
            v.1 += same;
            v.2 += opp;
        }
    }
    let frac = |f: usize, g: usize, sh: &std::collections::BTreeMap<(usize, usize), (usize, usize, usize)>| {
        sh.get(&(f, g)).map_or(0.0, |v| v.0 as f64 / total[f].max(1) as f64)
    };
    let mut rel: Vec<Vec<FamilyRelation>> = vec![Vec::new(); fams.len()];
    for (&(f, g), &(_, same, opp)) in &shared {
        let (a, b) = (frac(f, g, &shared), frac(g, f, &shared));
        let kind = match (a >= 0.9, b >= 0.9) {
            (true, true) => RelationKind::Same,
            (true, false) => RelationKind::Within,
            (false, true) => RelationKind::Contains,
            _ if a >= 0.1 || b >= 0.1 => RelationKind::Overlaps,
            _ => continue,
        };
        let orientation = if 10 * same >= 9 * (same + opp) {
            '+'
        } else if 10 * opp >= 9 * (same + opp) {
            '-'
        } else {
            '?'
        };
        rel[f].push(FamilyRelation { family: g, kind, fraction: round4(a), other_fraction: round4(b), orientation });
    }
    for (f, r) in rel.into_iter().enumerate() {
        fams[f].top_level = !r.iter().any(|x| x.kind == RelationKind::Within);
        fams[f].relations = r;
    }
}

/// A pair of copies to be grouped.
#[derive(Clone, Debug)]
struct CopyPair {
    a: Interval,
    b: Interval,
    inverted: bool,
    identity: Option<f64>,
    aligned_fraction: f64,
    inverted_repeat: Option<usize>,
}

fn overlap(a: (usize, usize), b: (usize, usize)) -> usize {
    a.1.min(b.1).saturating_sub(a.0.max(b.0))
}

fn lower_median(v: &mut [usize]) -> usize {
    v.sort_unstable();
    v[(v.len() - 1) / 2]
}

/// A family under construction: copies (start, end, orientation, arms) and links
/// (copy, copy, pair).
struct RawFamily {
    copies: Vec<(usize, usize, i8, usize)>,
    links: Vec<(usize, usize, usize)>,
}

/// Union-find root.
fn root_of(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// Group pairs into families. Returns the families, sorted by span, and the
/// family of every pair.
///
/// 1. Copies. Arms are taken longest first; an arm joins the copy whose first
///    (longest) arm it overlaps most, when the overlap is at least `min_overlap`
///    of both arms, and otherwise starts a copy. Membership is tested against that
///    first arm only, so copies do not grow by chaining arms that overlap one
///    another a little at a time. A copy's coordinates are the median start and
///    median end of its arms.
/// 2. Families. Copies joined by a pair are in one family (connected components).
///    Orientations follow a maximum spanning tree of the pairs by identity: an
///    inverted pair flips, a same-strand pair keeps.
/// 3. Merging. Two families are made one when at least two thirds of the copies of
///    the smaller (and at least two) overlap a copy of the other by 80% of both, all
///    with one relative orientation. This joins the families of one segment whose
///    arms ended in different places, and needs most copies to agree, so that one
///    stray arm cannot join two segments.
/// 4. Within a family, a copy that overlaps the first copy of a group of the same
///    orientation by half of the shorter joins that group (the group's extent grows,
///    the test does not). The reference is the copy with the most pairs (then the
///    longest, then the first); every pair is checked against the orientations.
///
/// On zebra finch chr16, where segments of 10 to 100 kb are present many times in
/// both orientations, a copy overlap of 0.5 to 0.8, or merging families at 60%
/// overlap, chained unrelated segments into one family; the rules above did not
/// (checked by shared 16-mers between each copy and its family's reference).
fn group_pairs(pairs: &[CopyPair], min_overlap: f64) -> (Vec<SegmentFamily>, Vec<usize>) {
    use std::collections::{BTreeMap, BTreeSet, BinaryHeap};
    let n = pairs.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let arm = |x: usize| {
        let p = &pairs[x / 2];
        #[allow(clippy::manual_is_multiple_of)] // `%`: is_multiple_of needs a newer Rust
        let iv = if x % 2 == 0 { p.a } else { p.b };
        (iv.start, iv.end)
    };
    // 1. copies
    let mut order: Vec<usize> = (0..2 * n).collect();
    order.sort_by_key(|&x| {
        let (s, e) = arm(x);
        (std::cmp::Reverse(e - s), s, x)
    });
    let longest = {
        let (s, e) = arm(order[0]);
        e - s
    };
    let mut firsts: Vec<(usize, usize)> = Vec::new();
    let mut by_start: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut copy_of = vec![usize::MAX; 2 * n];
    for &x in &order {
        let (s, e) = arm(x);
        let mut best: Option<(f64, usize)> = None;
        for &(_, c) in by_start.range((s.saturating_sub(longest), 0)..(e, 0)) {
            let f = firsts[c];
            let o = overlap((s, e), f) as f64;
            if o >= min_overlap * (e - s) as f64 && o >= min_overlap * (f.1 - f.0) as f64 {
                let frac = o / (e - s).max(f.1 - f.0) as f64;
                if best.is_none_or(|(b, bc)| frac > b || (frac == b && c < bc)) {
                    best = Some((frac, c));
                }
            }
        }
        copy_of[x] = match best {
            Some((_, c)) => c,
            None => {
                firsts.push((s, e));
                by_start.insert((s, firsts.len() - 1));
                firsts.len() - 1
            }
        };
    }
    let nc = firsts.len();
    let mut starts: Vec<Vec<usize>> = vec![Vec::new(); nc];
    let mut ends: Vec<Vec<usize>> = vec![Vec::new(); nc];
    for x in 0..2 * n {
        let (s, e) = arm(x);
        starts[copy_of[x]].push(s);
        ends[copy_of[x]].push(e);
    }
    let arms_in: Vec<usize> = starts.iter().map(Vec::len).collect();
    let coords: Vec<(usize, usize)> = (0..nc).map(|c| (lower_median(&mut starts[c]), lower_median(&mut ends[c]))).collect();
    // 2. components, oriented by a maximum spanning tree by identity
    let mut parent: Vec<usize> = (0..nc).collect();
    for x in 0..n {
        let (u, v) = (root_of(&mut parent, copy_of[2 * x]), root_of(&mut parent, copy_of[2 * x + 1]));
        if u != v {
            parent[u.max(v)] = u.min(v);
        }
    }
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nc];
    for x in 0..n {
        let (u, v) = (copy_of[2 * x], copy_of[2 * x + 1]);
        if u != v {
            adj[u].push((v, x));
            adj[v].push((u, x));
        }
    }
    let score = |x: usize| (pairs[x].identity.unwrap_or(0.0) * 1e6) as u64;
    let mut orient = vec![0i8; nc];
    for r in 0..nc {
        if orient[r] != 0 {
            continue;
        }
        orient[r] = 1;
        let mut heap = BinaryHeap::new();
        for &(v, x) in &adj[r] {
            heap.push((score(x), std::cmp::Reverse(x), std::cmp::Reverse(v), r));
        }
        while let Some((_, std::cmp::Reverse(x), std::cmp::Reverse(v), u)) = heap.pop() {
            if orient[v] != 0 {
                continue;
            }
            orient[v] = if pairs[x].inverted { -orient[u] } else { orient[u] };
            for &(w, y) in &adj[v] {
                if orient[w] == 0 {
                    heap.push((score(y), std::cmp::Reverse(y), std::cmp::Reverse(w), v));
                }
            }
        }
    }
    let mut fam_index: BTreeMap<usize, usize> = BTreeMap::new();
    let mut raw: Vec<RawFamily> = Vec::new();
    let mut local = vec![0usize; nc];
    for c in 0..nc {
        let r = root_of(&mut parent, c);
        let f = *fam_index.entry(r).or_insert_with(|| {
            raw.push(RawFamily { copies: Vec::new(), links: Vec::new() });
            raw.len() - 1
        });
        local[c] = raw[f].copies.len();
        raw[f].copies.push((coords[c].0, coords[c].1, orient[c], arms_in[c]));
    }
    let mut fam_of_copy = vec![0usize; nc];
    for c in 0..nc {
        fam_of_copy[c] = fam_index[&root_of(&mut parent, c)];
    }
    for x in 0..n {
        let (u, v) = (copy_of[2 * x], copy_of[2 * x + 1]);
        raw[fam_of_copy[u]].links.push((local[u], local[v], x));
    }
    // 3. merge families whose copies mostly coincide; copies sorted by start for the search
    let nf = raw.len();
    let mut all: Vec<(usize, usize, usize, usize)> = Vec::new(); // start, end, family, copy
    for (f, r) in raw.iter().enumerate() {
        for (c, &(s, e, _, _)) in r.copies.iter().enumerate() {
            all.push((s, e, f, c));
        }
    }
    all.sort_unstable();
    let maxlen = all.iter().map(|a| a.1 - a.0).max().unwrap_or(0);
    // votes[(small, big)] = (copies of `small` coinciding with a copy of `big`, with relative orientation +, -)
    let mut votes: BTreeMap<(usize, usize), (BTreeSet<usize>, BTreeSet<usize>)> = BTreeMap::new();
    for &(s, e, f, c) in &all {
        let lo = all.partition_point(|a| a.0 + maxlen < s);
        let hi = all.partition_point(|a| a.0 < e);
        for &(s2, e2, g, d) in &all[lo..hi] {
            if g == f {
                continue;
            }
            let o = overlap((s, e), (s2, e2));
            if 5 * o < 4 * (e - s) || 5 * o < 4 * (e2 - s2) {
                continue;
            }
            let rel = raw[f].copies[c].2 * raw[g].copies[d].2;
            let v = votes.entry((f, g)).or_default();
            if rel > 0 {
                v.0.insert(c);
            } else {
                v.1.insert(c);
            }
        }
    }
    let mut fparent: Vec<usize> = (0..nf).collect();
    let mut flip = vec![1i8; nf]; // orientation of a family relative to its parent
    fn froot(p: &mut [usize], fl: &mut [i8], x: usize) -> (usize, i8) {
        let mut r = x;
        let mut sign = 1i8;
        while p[r] != r {
            sign *= fl[r];
            r = p[r];
        }
        (r, sign)
    }
    let mut cand: Vec<(usize, usize, i8)> = Vec::new();
    for (&(f, g), (plus, minus)) in &votes {
        let nfc = raw[f].copies.len();
        if nfc > raw[g].copies.len() || (nfc == raw[g].copies.len() && f > g) {
            continue; // counted from the smaller family
        }
        let (agree, rel) = if plus.len() >= minus.len() { (plus.len(), 1) } else { (minus.len(), -1) };
        let other = plus.len().min(minus.len());
        if agree >= 2 && 3 * agree >= 2 * nfc && other == 0 {
            cand.push((f, g, rel));
        }
    }
    for (f, g, rel) in cand {
        let (rf, sf) = froot(&mut fparent, &mut flip, f);
        let (rg, sg) = froot(&mut fparent, &mut flip, g);
        if rf == rg {
            continue;
        }
        // orient(f) = rel * orient(g) in the copies' frames; attach the later root under the earlier
        let (child, par, s) = if rf > rg { (rf, rg, rel * sf * sg) } else { (rg, rf, rel * sf * sg) };
        fparent[child] = par;
        flip[child] = s;
    }
    let mut merged: BTreeMap<usize, RawFamily> = BTreeMap::new();
    for (f, rf) in raw.into_iter().enumerate() {
        let (r, s) = froot(&mut fparent, &mut flip, f);
        let m = merged.entry(r).or_insert_with(|| RawFamily { copies: Vec::new(), links: Vec::new() });
        let off = m.copies.len();
        m.copies.extend(rf.copies.into_iter().map(|(a, b, o, k)| (a, b, o * s, k)));
        m.links.extend(rf.links.into_iter().map(|(u, v, x)| (u + off, v + off, x)));
    }
    // 4. final copies, reference, checks
    let mut fams: Vec<(SegmentFamily, Vec<usize>)> = Vec::new();
    for (_, rf) in merged {
        let mut idx: Vec<usize> = (0..rf.copies.len()).collect();
        idx.sort_by_key(|&i| (rf.copies[i].0, rf.copies[i].1, i));
        let mut group = vec![0usize; rf.copies.len()];
        let mut spans: Vec<(usize, usize, i8, usize)> = Vec::new();
        let mut firstc: Vec<(usize, usize)> = Vec::new();
        let mut last = [usize::MAX; 2];
        for &i in &idx {
            let (s0, e0, o, k) = rf.copies[i];
            let side = usize::from(o < 0);
            let g = last[side];
            // against the group's first copy, which does not grow, so that copies do not chain
            if g != usize::MAX && 2 * overlap(firstc[g], (s0, e0)) >= (e0 - s0).min(firstc[g].1 - firstc[g].0) {
                spans[g].1 = spans[g].1.max(e0);
                spans[g].3 += k;
                group[i] = g;
            } else {
                spans.push((s0, e0, o, k));
                firstc.push((s0, e0));
                group[i] = spans.len() - 1;
                last[side] = group[i];
            }
        }
        let mc = spans.len();
        let mut linked: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); mc];
        for &(u, v, x) in &rf.links {
            let (u, v) = (group[u], group[v]);
            if u != v {
                linked[u].insert(x);
                linked[v].insert(x);
            }
        }
        let reference = (0..mc)
            .max_by_key(|&i| (linked[i].len(), spans[i].1 - spans[i].0, std::cmp::Reverse(i)))
            .expect("a family has a copy");
        let fl = spans[reference].2;
        let mut best_ident: Vec<Option<f64>> = vec![None; mc];
        let mut links = Vec::with_capacity(rf.links.len());
        let mut inconsistent = 0;
        let mut plist = Vec::with_capacity(rf.links.len());
        for &(u, v, x) in &rf.links {
            let p = &pairs[x];
            let sign = if p.inverted { -1 } else { 1 };
            let consistent = rf.copies[u].2 * rf.copies[v].2 == sign;
            inconsistent += usize::from(!consistent);
            let (u, v) = (group[u], group[v]);
            if u != v && (u == reference || v == reference) {
                let other = if u == reference { v } else { u };
                if let Some(id) = p.identity {
                    best_ident[other] = Some(best_ident[other].map_or(id, |b: f64| b.max(id)));
                }
            }
            links.push(FamilyLink {
                a: u,
                b: v,
                a_arm: p.a,
                b_arm: p.b,
                orientation: if p.inverted { '-' } else { '+' },
                identity: p.identity,
                aligned_fraction: p.aligned_fraction,
                consistent,
                inverted_repeat: p.inverted_repeat,
            });
            plist.push(x);
        }
        let copies: Vec<SegmentCopy> = (0..mc)
            .map(|i| SegmentCopy {
                start: spans[i].0,
                end: spans[i].1,
                orientation: if spans[i].2 * fl > 0 { '+' } else { '-' },
                identity: if i == reference { None } else { best_ident[i] },
                arms: spans[i].3,
            })
            .collect();
        let forward = copies.iter().filter(|c| c.orientation == '+').count();
        let reverse = mc - forward;
        let class = match mc {
            1 => FamilyClass::SelfMatch,
            2 if forward == 2 => FamilyClass::DirectPair,
            2 => {
                let (a, b) = (&copies[0], &copies[1]);
                if b.start.saturating_sub(a.end) <= (a.end - a.start).min(b.end - b.start) {
                    FamilyClass::Palindrome
                } else {
                    FamilyClass::InvertedPair
                }
            }
            _ if reverse == 0 => FamilyClass::DirectMulticopy,
            _ => FamilyClass::Mixed,
        };
        let mut lens: Vec<usize> = copies.iter().map(|c| c.end - c.start).collect();
        let length = lower_median(&mut lens);
        let span = Interval { start: copies[0].start, end: copies.iter().map(|c| c.end).max().unwrap_or(0) };
        plist.sort_unstable();
        fams.push((
            SegmentFamily {
                sequence_name: String::new(),
                class,
                span,
                length,
                copies,
                reference,
                forward,
                reverse,
                inconsistent_links: inconsistent,
                links,
                top_level: true,
                relations: Vec::new(),
            },
            plist,
        ));
    }
    fams.sort_by_key(|(f, p)| (f.span.start, f.span.end, p[0]));
    let mut family_of = vec![0usize; n];
    for (fi, (_, plist)) in fams.iter().enumerate() {
        for &x in plist {
            family_of[x] = fi;
        }
    }
    (fams.into_iter().map(|(f, _)| f).collect(), family_of)
}

/// Experimental: long repeated segments in one sequence, each reported once as a
/// family of copies with their orientations, from the pairs of
/// [`inverted_repeats`] (returned too, each with its `family` set) and the
/// same-strand pairs of [`direct_pairs`]. A same-strand pair whose two copies
/// overlap by more than 1 kb (a tandem array, which [`long_arrays`] reports) is left out. Arms
/// of different pairs are made one copy when they overlap by at least
/// `opt.copy_overlap` of both (see `group_pairs` in the source for the rules).
/// Families are sorted by span; deterministic for any number of threads.
pub fn segment_families(seq: &[u8], masked: &[(usize, usize)], opt: &LongOptions) -> (Vec<InvertedRepeat>, Vec<SegmentFamily>) {
    let inv = inverted_repeats(seq, masked, opt);
    let (chains, _mask, k) = direct_chains(seq, masked, opt);
    families_from(seq, inv, chains, k, opt)
}

/// [`segment_families`] from the inverted pairs and the same-strand pair chains.
fn families_from(seq: &[u8], mut inv: Vec<InvertedRepeat>, chains: Vec<Chain>, k: usize, opt: &LongOptions) -> (Vec<InvertedRepeat>, Vec<SegmentFamily>) {
    let direct: Vec<CopyPair> = chains
        .par_iter()
        // copies that overlap by a few bases after extension are not a tandem array
        .filter(|c| c.j0 + 1_000 >= c.i1)
        .map(|c| {
            let pairs: Vec<(usize, usize)> = c.anchors.iter().map(|&(i, j)| (i - c.i0, j - c.j0)).collect();
            let (aligned_fraction, identity) = copy_stats(seq, (c.i0, c.i1), (c.j0, c.j1), false, pairs, k, opt);
            CopyPair {
                a: Interval { start: c.i0, end: c.i1 },
                b: Interval { start: c.j0, end: c.j1 },
                inverted: false,
                identity,
                aligned_fraction,
                inverted_repeat: None,
            }
        })
        .collect();
    let mut pairs: Vec<CopyPair> = inv
        .iter()
        .enumerate()
        .map(|(x, r)| CopyPair {
            a: r.left,
            b: r.right,
            inverted: true,
            identity: r.identity,
            aligned_fraction: r.aligned_fraction,
            inverted_repeat: Some(x),
        })
        .collect();
    pairs.extend(direct);
    let (mut fams, family_of) = group_pairs(&pairs, opt.copy_overlap);
    relate_families(&mut fams);
    for (p, &f) in pairs.iter().zip(&family_of) {
        if let Some(x) = p.inverted_repeat {
            inv[x].family = Some(f);
        }
    }
    (inv, fams)
}

/// [`long_arrays`] and [`segment_families`] of one sequence, with the same output as the
/// two run separately; the same-strand seeds and chains, and the mask, are made once.
#[allow(clippy::type_complexity)]
pub fn long_arrays_and_families(seq: &[u8], masked: &[(usize, usize)], opt: &LongOptions) -> (Vec<LongArray>, Vec<InvertedRepeat>, Vec<SegmentFamily>) {
    let k = opt.k.clamp(8, 32);
    let mask = Mask::new(masked, seq.len());
    let (la, dir) = (long_arrays_possible(seq.len(), k, opt), direct_possible(seq.len(), k, opt));
    let raw = if la || dir { forward_chains(seq, &mask, k, opt) } else { Vec::new() };
    let (calls, direct) = match (la, dir) {
        (true, true) => (long_arrays_from(seq, &mask, raw.clone(), k, opt), direct_from(seq, &mask, raw, k, opt)),
        (true, false) => (long_arrays_from(seq, &mask, raw, k, opt), Vec::new()),
        (false, true) => (Vec::new(), direct_from(seq, &mask, raw, k, opt)),
        (false, false) => (Vec::new(), Vec::new()),
    };
    let inv = if seq.len() < 2 * k.max(opt.min_arm) { Vec::new() } else { inverted_with(seq, &mask, k, opt) };
    let (inv, fams) = families_from(seq, inv, direct, k, opt);
    (calls, inv, fams)
}

/// [`long_arrays_and_families`] on every record, run as [`long_arrays_in`] runs records,
/// with names set and indices made global as in [`segment_families_in`].
#[allow(clippy::type_complexity)]
pub fn long_arrays_and_families_in(
    recs: &[super::Record],
    masked: &[Vec<(usize, usize)>],
    opt: &LongOptions,
) -> (Vec<LongArray>, Vec<InvertedRepeat>, Vec<SegmentFamily>) {
    let run = |r: usize| long_arrays_and_families(&recs[r].seq, masked.get(r).map_or(&[], Vec::as_slice), opt);
    let mut out: Vec<Option<(Vec<LongArray>, Vec<InvertedRepeat>, Vec<SegmentFamily>)>> = (0..recs.len()).map(|_| None).collect();
    let (big, small): (Vec<usize>, Vec<usize>) = (0..recs.len()).partition(|&r| recs[r].seq.len() >= BIG_SEQ);
    for r in big {
        out[r] = Some(run(r));
    }
    let done: Vec<(usize, (Vec<LongArray>, Vec<InvertedRepeat>, Vec<SegmentFamily>))> = small.par_iter().map(|&r| (r, run(r))).collect();
    for (r, x) in done {
        out[r] = Some(x);
    }
    let (mut calls, mut inv, mut fams) = (Vec::new(), Vec::new(), Vec::new());
    for (r, x) in out.into_iter().enumerate() {
        let (mut c, i, f) = x.expect("every record is run");
        for a in c.iter_mut() {
            a.sequence_name = recs[r].name.clone();
        }
        calls.extend(c);
        globalize(&recs[r].name, i, f, &mut inv, &mut fams);
    }
    (calls, inv, fams)
}

/// Append one record's inverted pairs and families, with names set and indices offset.
fn globalize(name: &str, mut i: Vec<InvertedRepeat>, mut f: Vec<SegmentFamily>, inv: &mut Vec<InvertedRepeat>, fams: &mut Vec<SegmentFamily>) {
    let (i0, f0) = (inv.len(), fams.len());
    for c in i.iter_mut() {
        c.sequence_name = name.to_string();
        c.family = c.family.map(|x| x + f0);
    }
    for fam in f.iter_mut() {
        fam.sequence_name = name.to_string();
        for r in fam.relations.iter_mut() {
            r.family += f0;
        }
        for l in fam.links.iter_mut() {
            l.inverted_repeat = l.inverted_repeat.map(|x| x + i0);
        }
    }
    inv.extend(i);
    fams.extend(f);
}

/// [`segment_families`] on every record, with `sequence_name` set and the
/// indices (`family`, `inverted_repeat`) made global over the records.
pub fn segment_families_in(recs: &[super::Record], masked: &[Vec<(usize, usize)>], opt: &LongOptions) -> (Vec<InvertedRepeat>, Vec<SegmentFamily>) {
    let (mut inv, mut fams) = (Vec::new(), Vec::new());
    for (r, rec) in recs.iter().enumerate() {
        let (i, f) = segment_families(&rec.seq, masked.get(r).map_or(&[], Vec::as_slice), opt);
        globalize(&rec.name, i, f, &mut inv, &mut fams);
    }
    (inv, fams)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bases(state: &mut u64, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *state ^= *state >> 12;
                *state ^= *state << 25;
                *state ^= *state >> 27;
                b"ACGT"[(state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 62) as usize]
            })
            .collect()
    }

    #[test]
    fn mask_counts_bases() {
        let m = Mask::new(&[(30, 40), (5, 10), (8, 12), (90, 500), (7, 7)], 100);
        assert_eq!(m.iv, vec![(5, 12), (30, 40), (90, 100)]);
        assert_eq!((m.before(0), m.before(6), m.before(12), m.before(35), m.before(100)), (0, 1, 7, 12, 27));
        assert_eq!(m.fraction(0, 100), 0.27);
    }

    #[test]
    fn words_skip_n_and_masked_bases() {
        let mut st = 7u64;
        let mut seq = bases(&mut st, 3000);
        seq[1000] = b'N';
        let mask = Mask::new(&[(2000, 2100)], seq.len());
        let w = sampled_words(&seq, &mask, 20, 1, 0, 1);
        // every start except those whose word holds the N or a masked base
        assert_eq!(w.len(), 3000 - 19 - 20 - 119);
        assert!(w.iter().all(|&(_, p)| !(981..=1000).contains(&p) && !(1981..2100).contains(&p)));
        assert!(w.windows(2).all(|x| x[0] < x[1]));
        // sampling keeps about one word in 8, the same words in lower case, and
        // the passes split them
        let s8 = sampled_words(&seq, &mask, 20, 8, 0, 1);
        assert!(s8.len() > w.len() / 12 && s8.len() < w.len() / 5, "{}", s8.len());
        assert_eq!(sampled_words(&seq.to_ascii_lowercase(), &mask, 20, 8, 0, 1), s8);
        let mut both = sampled_words(&seq, &mask, 20, 8, 0, 2);
        both.extend(sampled_words(&seq, &mask, 20, 8, 1, 2));
        both.sort_unstable();
        assert_eq!(both, s8);
        assert!(sampled_words(b"ACGT", &mask, 20, 8, 0, 1).is_empty());
    }

    #[test]
    fn pairs_respect_lag_next_and_local_cap() {
        let o = LongOptions { next: 2, min_lag: 100, max_lag: 1000, local_cap: 3, local_window: 50, ..Default::default() };
        // word 1: 0, 200, 400, 2000; word 2: five occurrences within 50 bp (over the cap), then one far away
        let words = vec![(1, 0), (1, 200), (1, 400), (1, 2000), (2, 0), (2, 10), (2, 20), (2, 30), (2, 40), (2, 900), (2, 1100)];
        let mut out = Vec::new();
        pair_words(&words, &o, &mut out);
        out.sort_unstable();
        // (0, 2000) is past `next`, (400, 2000) past max_lag; word 2 keeps only its two far occurrences
        assert_eq!(out, vec![(0, 200), (0, 400), (200, 400), (900, 1100)]);
    }

    #[test]
    fn the_next_budget_is_spent_on_usable_occurrences_only() {
        let o = LongOptions { next: 2, min_lag: 100, max_lag: 2000, local_cap: 3, local_window: 50, ..Default::default() };
        // word 3: three copies closer than min_lag, then one at 500; word 4: five copies over
        // the cap at 1000-1040, then one at 1500
        let words = vec![(3, 0), (3, 50), (3, 60), (3, 70), (3, 500), (4, 0), (4, 1000), (4, 1010), (4, 1020), (4, 1030), (4, 1040), (4, 1500)];
        let mut out = Vec::new();
        pair_words(&words, &o, &mut out);
        out.sort_unstable();
        assert_eq!(out, vec![(0, 500), (0, 1500), (50, 500), (60, 500), (70, 500)]);
        // inverted: the word at 0 against reverse-complement copies, five of them over the cap
        let rev = vec![(5, 100), (5, 105), (5, 110), (5, 115), (5, 120), (5, 900)];
        let mut out = Vec::new();
        pair_inverted(&[(5, 0)], &rev, 20, &o, &mut out);
        assert_eq!(out, vec![(0, 900)]);
    }

    /// Anchors every `step` bp along a diagonal: i in `i0..i1`, j = i + d.
    fn diagonal(i0: usize, i1: usize, d: usize, step: usize) -> Vec<(usize, usize)> {
        (i0..i1).step_by(step).map(|i| (i, i + d)).collect()
    }

    fn chains_of(mut a: Vec<(usize, usize)>, o: &LongOptions) -> Vec<Chain> {
        a.sort_unstable();
        let mask = Mask::new(&[], 0);
        join_chains(chain(&a, &mask, 20, o), 20_000, 40_000, 2_000)
    }

    #[test]
    fn chaining_bridges_an_indel_and_drops_stray_anchors() {
        let o = LongOptions::default();
        // 20 kb on one diagonal, then 20 kb on a diagonal 3 kb further (an insertion), plus stray anchors
        let mut a = diagonal(100_000, 120_000, 50_000, 100);
        a.extend(diagonal(120_000, 140_000, 53_000, 100));
        a.extend([(5_000, 900_000), (300_000, 310_000), (300_500, 700_000)]);
        let ch = chains_of(a, &o);
        assert_eq!(ch.len(), 1);
        let c = &ch[0];
        assert_eq!((c.i0, c.i1, c.j0, c.j1), (100_000, 139_920, 150_000, 192_920));
        assert_eq!(c.anchors.len(), 400);
        // a jump of the diagonal beyond max_drift is not chained
        let mut b = diagonal(100_000, 120_000, 50_000, 100);
        b.extend(diagonal(120_000, 140_000, 150_000, 100));
        assert_eq!(chains_of(b, &LongOptions { max_drift: 15_000, ..o.clone() }).len(), 2);
        // anchors further apart than max_gap are not chained either
        let c = chains_of(diagonal(0, 400_000, 50_000, 12_000), &o);
        assert!(c.is_empty());
    }

    #[test]
    fn joined_chains_span_all_their_anchors() {
        // a short chain (1.1 kb), then one 1 kb lower on the diagonal that starts 1 kb further on
        // in i but 500 bp earlier in j, and one that ends earlier in j than the first
        let short = chain_of(&diagonal(100_000, 101_100, 50_000, 100), 20);
        let lower = chain_of(&diagonal(100_500, 110_000, 49_000, 100), 20);
        for c in [join_chains(vec![short.clone(), lower], 20_000, 40_000, 2_000), {
            let back = chain_of(&diagonal(100_900, 101_960, 49_000, 50), 20);
            join_chains(vec![short.clone(), back], 20_000, 40_000, 2_000)
        }] {
            assert_eq!(c.len(), 1, "{c:?}");
            let c = &c[0];
            let (i_min, i_max) = (c.anchors.iter().map(|a| a.0).min().unwrap(), c.anchors.iter().map(|a| a.0).max().unwrap());
            let (j_min, j_max) = (c.anchors.iter().map(|a| a.1).min().unwrap(), c.anchors.iter().map(|a| a.1).max().unwrap());
            assert_eq!((c.i0, c.j0, c.i1, c.j1), (i_min, j_min, i_max + 20, j_max + 20));
        }
    }

    #[test]
    fn masked_bases_do_not_count_toward_the_gap() {
        let o = LongOptions::default();
        let mut a = diagonal(100_000, 110_000, 80_000, 100);
        a.extend(diagonal(125_000, 135_000, 80_000, 100));
        a.sort_unstable();
        let open = Mask::new(&[], 1_000_000);
        assert_eq!(chain(&a, &open, 20, &o).len(), 2);
        // the 15 kb between the two runs is masked in both copies
        let masked = Mask::new(&[(110_500, 124_500), (190_500, 204_500)], 1_000_000);
        assert_eq!(chain(&a, &masked, 20, &o).len(), 1);
    }

    fn raw_calls(a: Vec<(usize, usize)>, len: usize) -> Vec<(usize, usize, f64)> {
        let o = LongOptions::default();
        classify(&chains_of(a, &o), len, &o).iter().map(|r| (r.start, r.end, r.period.round())).collect()
    }

    #[test]
    fn tandem_rule_needs_touching_copies() {
        // three copies of a 40 kb unit at 100 kb: matches at one and at two units
        let mut a = diagonal(100_000, 180_000, 40_000, 100);
        a.extend(diagonal(100_000, 140_000, 80_000, 100));
        assert_eq!(raw_calls(a, 400_000), vec![(100_000, 219_920, 40_000.0)]);
        // two adjacent copies
        assert_eq!(raw_calls(diagonal(100_000, 140_000, 40_000, 100), 400_000), vec![(100_000, 179_920, 40_000.0)]);
        // two copies with 30 kb between them: the chain leaves the component it starts in
        assert!(raw_calls(diagonal(100_000, 140_000, 70_000, 100), 400_000).is_empty());
        // a spacer of up to 15% of the offset is bridged
        assert_eq!(raw_calls(diagonal(100_000, 140_000, 45_000, 100), 400_000).len(), 1);
        // a second copy that is 60% complete leaves a hole longer than that
        assert!(raw_calls(diagonal(100_000, 124_000, 40_000, 100), 400_000).is_empty());
        // 90% complete: called
        assert_eq!(raw_calls(diagonal(100_000, 136_000, 40_000, 100), 400_000).len(), 1);
    }

    #[test]
    fn units_follow_the_chains() {
        // unit lengths 40, 43, 40 kb: offsets 40 kb in the first unit, 43 kb in the second
        let k1 = [(100_000.0, 40_000.0), (139_900.0, 40_000.0)];
        let k2 = [(140_000.0, 43_000.0), (179_900.0, 43_000.0)];
        let b = trace_units(100_000, 223_000, 41_500.0, &[&k1, &k2], &[(100_000, 139_920, 40_000.0), (140_000, 179_920, 43_000.0)]);
        assert_eq!(b, vec![100_000, 140_000, 183_000, 223_000]);
        // a chain far from the period is followed where no other covers the boundary
        let k3 = [(183_000.0, 15_000.0), (190_000.0, 15_000.0)];
        let b = trace_units(100_000, 223_000, 41_500.0, &[&k1, &k2, &k3], &[(100_000, 139_920, 40_000.0), (140_000, 179_920, 43_000.0), (183_000, 190_020, 15_000.0)]);
        assert_eq!(b, vec![100_000, 140_000, 183_000, 198_000, 223_000]);
        // nothing to trace along: cut at one and two periods
        assert_eq!(trace_units(0, 90_000, 40_000.0, &[], &[]), vec![0, 40_000, 80_000]);
    }

    /// Reference for `wave_align`: edit distance by the full table.
    fn edit_distance(a: &[u8], b: &[u8]) -> usize {
        let mut row: Vec<usize> = (0..=b.len()).collect();
        for i in 1..=a.len() {
            let mut diag = row[0];
            row[0] = i;
            for j in 1..=b.len() {
                let v = (diag + (a[i - 1] != b[j - 1]) as usize).min(row[j] + 1).min(row[j - 1] + 1);
                diag = row[j];
                row[j] = v;
            }
        }
        row[b.len()]
    }

    #[test]
    fn wave_alignment_counts_edits() {
        assert_eq!(wave_align(b"ACGTACGT", b"ACGTACGT", 4), Some(Edits::default()));
        assert_eq!(wave_align(b"ACGTACGT", b"ACGAACGT", 4), Some(Edits { subs: 1, dels: 0, opens: 0 }));
        assert_eq!(wave_align(b"ACGTTTACGT", b"ACGACGT", 4), Some(Edits { subs: 0, dels: 3, opens: 1 }));
        assert_eq!(wave_align(b"ACGACGT", b"ACGTTTACGT", 4), Some(Edits { subs: 0, dels: 0, opens: 1 }));
        assert_eq!(wave_align(b"", b"ACG", 4), Some(Edits { subs: 0, dels: 0, opens: 1 }));
        assert_eq!(wave_align(b"AAAAAAAA", b"CCCCCCCC", 4), None);
        assert_eq!(wave_align(b"ACGT", b"ACGTACGTACGT", 4), None);
        // N matches nothing, not even N
        assert_eq!(wave_align(b"ACNT", b"ACNT", 4), Some(Edits { subs: 1, dels: 0, opens: 0 }));
        let mut st = 99u64;
        for round in 0..200 {
            let a = bases(&mut st, 30 + round % 50);
            let mut b = a.clone();
            for _ in 0..round % 7 {
                let r = bases(&mut st, 3);
                let at = (r[0] as usize * 31 + r[1] as usize * 7 + round) % b.len();
                match r[2] {
                    b'A' => b[at] = r[0],
                    b'C' => {
                        b.remove(at);
                    }
                    _ => b.insert(at, r[1]),
                }
            }
            let e = wave_align(&a, &b, 64).expect("within the cap");
            let ins = b.len() + e.dels as usize - a.len();
            assert_eq!(e.subs as usize + e.dels as usize + ins, edit_distance(&a, &b), "{round}");
            assert!(e.opens as usize <= e.dels as usize + ins);
        }
    }

    #[test]
    fn only_bases_aligned_to_a_base_count_as_aligned() {
        let o = LongOptions::default();
        let mut st = 3u64;
        let a = bases(&mut st, 400);
        // the second copy lacks bases 100..150 of the first: 350 of 400 bases face a base
        let mut b = a[..100].to_vec();
        b.extend_from_slice(&a[150..]);
        let mut seq = a.clone();
        seq.extend(&b);
        let mut stats = PairStats::default();
        stats.gap(&seq, (0, 400), (400, 350), true, &o);
        // (edit distance may place the deletion as several gaps, so only some openings are known)
        assert_eq!((stats.aligned, stats.matches), (350, 350));
        assert!(stats.opens >= 1);
        // a stretch facing nothing aligns nothing
        let mut stats = PairStats::default();
        stats.gap(&seq, (0, 40), (400, 0), true, &o);
        assert_eq!((stats.aligned, stats.opens), (0, 1));
    }

    #[test]
    fn colinear_takes_the_longest_run() {
        let a = vec![(10, 110), (20, 500), (30, 130), (40, 120), (50, 150), (50, 160), (60, 155), (70, 140)];
        let c = colinear(a);
        assert_eq!(c.len(), 4);
        assert!(c.windows(2).all(|w| w[0].0 < w[1].0 && w[0].1 < w[1].1), "{c:?}");
        assert_eq!((c[0], c[3]), ((10, 110), (60, 155)));
        assert!(colinear(Vec::new()).is_empty());
    }

    fn cp(a: (usize, usize), b: (usize, usize), inverted: bool, identity: f64) -> CopyPair {
        CopyPair {
            a: Interval { start: a.0, end: a.1 },
            b: Interval { start: b.0, end: b.1 },
            inverted,
            identity: Some(identity),
            aligned_fraction: 1.0,
            inverted_repeat: None,
        }
    }

    #[test]
    fn families_take_orientation_from_the_pairs() {
        // copies at 0 (+), 100k (-), 300k (+), 500k (-); arm boundaries differ a little between pairs
        let pairs = vec![
            cp((0, 20_000), (100_100, 120_000), true, 0.97),
            cp((100_000, 120_050), (300_000, 320_000), true, 0.96),
            cp((50, 20_000), (300_020, 319_900), false, 0.98),
            cp((300_000, 320_000), (500_000, 520_000), true, 0.95),
            cp((100_000, 120_000), (500_100, 520_000), false, 0.94),
        ];
        let (fams, of) = group_pairs(&pairs, 0.6);
        assert_eq!(fams.len(), 1);
        assert_eq!(of, vec![0; 5]);
        let f = &fams[0];
        assert_eq!(f.class, FamilyClass::Mixed);
        assert_eq!(f.copies.len(), 4);
        let o: String = f.copies.iter().map(|c| c.orientation).collect();
        // the reference has the most pairs (copies at 100k and 300k have 3 each; the longer, then the first)
        let r = &f.copies[f.reference];
        assert_eq!(r.orientation, '+');
        assert!(o == "+-+-" || o == "-+-+", "{o}");
        assert_eq!((f.forward, f.reverse), (2, 2));
        assert_eq!(f.inconsistent_links, 0);
        assert!(f.links.iter().all(|l| l.consistent));
        // the copy at 0: median of the arm starts 0 and 50, the lower one
        assert_eq!((f.copies[0].start, f.copies[0].end, f.copies[0].arms), (0, 20_000, 2));
        assert_eq!(f.span, Interval { start: 0, end: 520_000 });
    }

    #[test]
    fn an_odd_cycle_of_inversions_is_reported() {
        // three copies, each inverted relative to the other two: cannot be oriented
        let pairs = vec![
            cp((0, 20_000), (100_000, 120_000), true, 0.99),
            cp((100_000, 120_000), (200_000, 220_000), true, 0.98),
            cp((0, 20_000), (200_000, 220_000), true, 0.90),
        ];
        let (fams, _) = group_pairs(&pairs, 0.6);
        assert_eq!(fams.len(), 1);
        assert_eq!(fams[0].inconsistent_links, 1);
        // the weakest pair is the one left out of the spanning tree
        assert_eq!(fams[0].links.iter().filter(|l| !l.consistent).map(|l| l.identity).collect::<Vec<_>>(), vec![Some(0.90)]);
    }

    #[test]
    fn partial_overlaps_do_not_merge_families() {
        // X at 0 and 200k, Y at 30k and 400k; a pair covering XY (0..60k) and its copy at 600k
        let pairs = vec![
            cp((0, 30_000), (200_000, 230_000), true, 0.98),
            cp((30_000, 60_000), (400_000, 430_000), true, 0.98),
            cp((0, 60_000), (600_000, 660_000), false, 0.98),
        ];
        let (fams, of) = group_pairs(&pairs, 0.6);
        assert_eq!(fams.len(), 3, "{fams:?}");
        // sorted by span: X (0..230k), XY (0..660k), Y (30k..430k)
        assert_eq!(of, vec![0, 2, 1]);
        // at an overlap of one half, the X and Y pairs join the XY copy: one family
        assert_eq!(group_pairs(&pairs, 0.5).0.len(), 1);
        assert!(group_pairs(&[], 0.6).0.is_empty());
    }

    #[test]
    fn families_of_one_segment_with_shifted_arms_are_merged() {
        // copies at 0 (+), 100k (-), 200k (+); a second set of pairs has arms 2.5 kb
        // further on (87.5% overlap, below the copy overlap of 0.9): two families,
        // whose copies coincide, made one
        let shifted = |d: usize| {
            vec![
                cp((d, 20_000 + d), (100_000 + d, 120_000 + d), true, 0.97),
                cp((100_000 + d, 120_000 + d), (200_000 + d, 220_000 + d), true, 0.97),
            ]
        };
        let mut pairs = shifted(0);
        pairs.extend(shifted(2_500));
        let (fams, of) = group_pairs(&pairs, 0.9);
        assert_eq!(fams.len(), 1, "{fams:?}");
        assert_eq!(of, vec![0; 4]);
        let f = &fams[0];
        let got: Vec<(usize, usize)> = f.copies.iter().map(|c| (c.start, c.end)).collect();
        assert_eq!(got, vec![(0, 22_500), (100_000, 122_500), (200_000, 222_500)]);
        let o: String = f.copies.iter().map(|c| c.orientation).collect();
        assert!(o == "+-+" || o == "-+-", "{o}");
        assert_eq!(f.inconsistent_links, 0);
        // a shift of 6 kb (70% overlap) is too far: two families
        let mut pairs = shifted(0);
        pairs.extend(shifted(6_000));
        assert_eq!(group_pairs(&pairs, 0.9).0.len(), 2);
        // one coinciding copy out of three is not enough either
        let mut pairs = shifted(0);
        pairs.push(cp((2_500, 22_500), (500_000, 520_000), true, 0.97));
        pairs.push(cp((500_000, 520_000), (700_000, 720_000), true, 0.97));
        assert_eq!(group_pairs(&pairs, 0.9).0.len(), 2);
    }

    #[test]
    fn pair_chains_are_cut_at_diagonal_jumps() {
        // 20 kb on diagonal 50 kb, then 20 kb on diagonal 56 kb (a 6 kb jump), with one stray anchor
        let mut a = diagonal(100_000, 120_000, 50_000, 100);
        a.extend(diagonal(120_000, 140_000, 56_000, 100));
        a.push((110_050, 200_000));
        a.sort_unstable();
        let c = chain_of(&a, 20);
        let pieces = split_at_jumps(&c, 20, 2_000);
        assert_eq!(pieces.len(), 2, "{pieces:?}");
        assert_eq!((pieces[0].i0, pieces[0].i1, pieces[0].j0), (100_000, 119_920, 150_000));
        assert_eq!((pieces[1].i0, pieces[1].j0, pieces[1].j1), (120_000, 176_000, 195_920));
        // the stray anchor is dropped and cuts nothing; a 1 kb jump is kept with a 2 kb tolerance
        assert!(pieces.iter().all(|p| p.anchors.iter().all(|&(_, j)| j != 200_000)));
        let mut b = diagonal(100_000, 120_000, 50_000, 100);
        b.extend(diagonal(120_000, 140_000, 51_000, 100));
        assert_eq!(split_at_jumps(&chain_of(&b, 20), 20, 2_000).len(), 1);
    }

    #[test]
    fn arm_ends_are_extended_to_where_the_copies_differ() {
        let mut st = 11u64;
        let mut seq = bases(&mut st, 60_000);
        let unit: Vec<u8> = seq[5_000..15_000].to_vec();
        seq[30_000..40_000].copy_from_slice(&unit);
        // anchors well inside the two copies
        let mut c = chain_of(&diagonal(5_300, 14_500, 25_000, 50), 20);
        extend_chain(&mut c, &seq, false);
        assert!(near_bp(c.i0, 5_000, 3) && near_bp(c.i1, 15_000, 3) && near_bp(c.j0, 30_000, 3), "{} {} {}", c.i0, c.i1, c.j0);
        // inverted: the second copy is the reverse complement; mirrored coordinate m = len - 1 - position
        let rc: Vec<u8> = unit.iter().rev().map(|&b| b"TGCA"[CODE[b as usize] as usize]).collect();
        seq[42_000..52_000].copy_from_slice(&rc);
        // base 5_000 + t pairs with 51_999 - t, i.e. mirrored 8_000 + t
        let mut c = chain_of(&diagonal(5_300, 14_500, 3_000, 50), 20);
        extend_chain(&mut c, &seq, true);
        assert!(near_bp(c.i0, 5_000, 3) && near_bp(c.i1, 15_000, 3) && near_bp(c.j0, 8_000, 3), "{} {} {}", c.i0, c.i1, c.j0);
        // arms down to 2% below the minimum are kept only when extended
        let o = LongOptions::default();
        assert_eq!(shortest_arm(&o), 9_800);
        assert_eq!(shortest_arm(&LongOptions { extend_arms: false, ..o }), 10_000);
    }

    fn near_bp(a: usize, b: usize, tol: usize) -> bool {
        a.abs_diff(b) <= tol
    }

    #[test]
    fn families_are_related_by_shared_copies() {
        // X: copies at 0 and 600k, inside the copies of XY (0..60k, 600k..660k); Z overlaps XY by 10 kb
        let pairs = vec![
            cp((0, 30_000), (600_000, 630_000), false, 0.98),
            cp((0, 60_000), (600_000, 660_000), false, 0.97),
            cp((50_000, 80_000), (900_000, 930_000), true, 0.96),
        ];
        let (mut fams, of) = group_pairs(&pairs, 0.9);
        relate_families(&mut fams);
        assert_eq!(fams.len(), 3);
        let (x, xy, z) = (of[0], of[1], of[2]);
        let rel = |a: usize, b: usize| fams[a].relations.iter().find(|r| r.family == b).cloned();
        let r = rel(x, xy).expect("X relates to XY");
        assert_eq!((r.kind, r.fraction, r.other_fraction, r.orientation), (RelationKind::Within, 1.0, 0.5, '+'));
        assert_eq!(rel(xy, x).expect("XY relates to X").kind, RelationKind::Contains);
        assert_eq!(rel(z, xy).expect("Z relates to XY").kind, RelationKind::Overlaps);
        assert!(rel(x, z).is_none());
        assert!(!fams[x].top_level && fams[xy].top_level && fams[z].top_level);
    }

    #[test]
    fn two_copy_families_are_labelled() {
        let class = |p: CopyPair| group_pairs(&[p], 0.6).0[0].class;
        assert_eq!(class(cp((0, 20_000), (25_000, 45_000), true, 0.98)), FamilyClass::Palindrome);
        assert_eq!(class(cp((0, 20_000), (40_000, 60_000), true, 0.98)), FamilyClass::Palindrome);
        assert_eq!(class(cp((0, 20_000), (40_001, 60_000), true, 0.98)), FamilyClass::InvertedPair);
        assert_eq!(class(cp((0, 20_000), (25_000, 45_000), false, 0.98)), FamilyClass::DirectPair);
        assert_eq!(InvertedStructure::of(20_000, 20_000), InvertedStructure::Palindrome);
        assert_eq!(InvertedStructure::of(20_001, 20_000), InvertedStructure::Dispersed);
    }

    #[test]
    fn degenerate_inputs_give_no_calls() {
        let o = LongOptions::default();
        assert!(long_arrays(b"", &[], &o).is_empty());
        assert!(long_arrays(b"ACGT", &[(0, 100)], &o).is_empty());
        assert!(long_arrays(&vec![b'N'; 200_000], &[], &o).is_empty());
        assert!(long_arrays(&vec![b'A'; 200_000], &[(5, 3), (190_000, 900_000)], &o).is_empty());
        let odd = LongOptions { k: 0, sample: 0, next: 0, local_cap: 0, local_window: 0, max_gap: 0, max_drift: 0, min_period: 0, ..o.clone() };
        let mut st = 5u64;
        let seq = bases(&mut st, 100_000);
        assert!(long_arrays(&seq, &[], &odd).is_empty());
        assert!(long_arrays(&seq, &[], &LongOptions { max_lag: 0, ..o }).is_empty());
    }
}
