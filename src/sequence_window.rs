//! A window of encoded sequence. Port of `SequenceWindow.hpp` /
//! `SequenceWindow.cpp`.
//!
//! Since ULTRA 1.4 a window is just a run of the input: the reader cuts each
//! sequence into windows and a [`SequenceStream`](crate::sequence_stream)
//! is fed them in order, so windows no longer overlap.

use crate::symbol::{symbol_for_char, Symbol};

/// Returned by [`SequenceWindow::read_line`] when the whole line was consumed.
pub const READ_ALL: i64 = 1 << 29;

/// Value the C++ constructor assigns to the id fields (`-1` stored in an
/// `unsigned long`).
pub const UNSET_ID: u64 = u64::MAX;

#[derive(Debug, Clone)]
pub struct SequenceWindow {
    /// A unique number representing the whole sequence.
    pub seq_id: u64,
    /// A unique number representing this particular read.
    pub read_id: u64,

    pub sequence_name: String,

    /// Where the window starts in the sequence.
    pub start: u64,

    /// The symbols, `max_length + 1` of them (empty in a
    /// [`deferred`](Self::deferred) window until its first `prepare_window`).
    /// The first `length` are the window's.
    pub seq: Vec<Symbol>,

    /// How many symbols are in this window.
    pub length: usize,

    /// The largest number of symbols the window can store.
    pub max_length: usize,
}

impl SequenceWindow {
    pub fn new(max_length: usize) -> Self {
        let mut window = Self::deferred(max_length);
        window.allocate();
        window
    }

    /// A window whose buffer is allocated by the first
    /// [`prepare_window`](Self::prepare_window); until then `seq` is empty.
    /// The reader's pool is made of these, so a window that is never filled
    /// has no buffer. Allocating every buffer of the pool up front costs
    /// resident memory even for windows that are never used, because a
    /// zeroed allocation of this size is cleared, and so touched, when it is
    /// made.
    pub fn deferred(max_length: usize) -> Self {
        SequenceWindow {
            seq_id: UNSET_ID,
            read_id: UNSET_ID,
            sequence_name: String::new(),
            start: 0,
            seq: Vec::new(),
            length: 0,
            max_length,
        }
    }

    /// Allocates the buffer of a [`deferred`](Self::deferred) window.
    fn allocate(&mut self) {
        if self.seq.is_empty() {
            self.seq = vec![0; self.max_length + 1];
        }
    }

    /// The window's symbols, `length` of them.
    #[inline]
    pub fn symbols(&self) -> &[Symbol] {
        &self.seq[..self.length]
    }

    #[inline]
    pub fn symbols_mut(&mut self) -> &mut [Symbol] {
        let n = self.length;
        &mut self.seq[..n]
    }

    pub fn prepare_window(&mut self, seq_name: &str, seq_id: u64, start: u64) {
        self.allocate();

        self.sequence_name.clear();
        self.sequence_name.push_str(seq_name);

        self.start = start;
        self.seq_id = seq_id;

        self.length = 0;
    }

    /// Reads symbols from `line` starting at byte `place`.
    ///
    /// Returns [`READ_ALL`] if the rest of the line was consumed (or the line
    /// is a `;` comment), `-1` if the line starts a new sequence (`>`), and
    /// otherwise the position in `line` at which reading stopped because the
    /// window is full.
    ///
    /// As in the C++, the number of bytes examined is capped by the space left
    /// in the window, and bytes that are not ASCII alphanumerics are skipped
    /// without being stored but still count toward that cap.
    pub fn read_line(&mut self, line: &[u8], place: i64, total_seq_length: &mut u64) -> i64 {
        let window_remaining = self.max_length - self.length;
        let mut place = place as usize;
        let characters_to_read = window_remaining.min(line.len().saturating_sub(place));

        match line.first() {
            Some(b';') => return READ_ALL,
            Some(b'>') => return -1,
            _ => {}
        }

        for _ in 0..characters_to_read {
            let c = line[place];
            place += 1;
            if c.is_ascii_alphanumeric() {
                self.seq[self.length] = symbol_for_char(c);
                self.length += 1;
                *total_seq_length += 1;
            }
        }

        if place >= line.len() {
            return READ_ALL;
        }

        place as i64
    }
}

/// Small non-cryptographic generator (xoshiro256++) used for shuffling.
///
/// The C++ seeds a fresh `std::mt19937` from `std::random_device` on every
/// shuffle, so shuffled output was never reproducible between runs. Only the
/// statistical behaviour needs to match.
#[derive(Debug, Clone)]
pub struct ShuffleRng {
    s: [u64; 4],
}

impl ShuffleRng {
    /// Seeds the generator from operating-system entropy.
    pub fn from_entropy() -> Self {
        use std::collections::hash_map::RandomState;
        use std::hash::{BuildHasher, Hasher};

        // `RandomState` is keyed from OS randomness; mix in the clock and pid
        // so that repeated calls in one process still diverge.
        let mut hasher = RandomState::new().build_hasher();
        hasher.write_u32(std::process::id());
        if let Ok(d) = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH) {
            hasher.write_u128(d.as_nanos());
        }
        Self::from_seed(hasher.finish())
    }

    /// Seeds the generator deterministically (SplitMix64 expansion).
    pub fn from_seed(seed: u64) -> Self {
        let mut z = seed;
        let mut next = || {
            z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            x ^ (x >> 31)
        };
        ShuffleRng {
            s: [next(), next(), next(), next()],
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let result = self.s[0]
            .wrapping_add(self.s[3])
            .rotate_left(23)
            .wrapping_add(self.s[0]);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }
}

/// Shuffles the symbols of `window` in place (Fisher-Yates), using a freshly
/// seeded generator as the C++ does.
pub fn shuffle_sequence_window(window: &mut SequenceWindow) {
    let mut rng = ShuffleRng::from_entropy();
    shuffle_sequence_window_with(window, &mut rng);
}

/// Shuffles the symbols of `window` in place with the given generator.
pub fn shuffle_sequence_window_with(window: &mut SequenceWindow, rng: &mut ShuffleRng) {
    let length = window.length as u64;
    let symbols = window.symbols_mut();
    for i in 0..length {
        let j = (rng.next_u64() % (length - i)) + i;
        symbols.swap(i as usize, j as usize);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::symbol::{N_A, N_C, N_G, N_T, N_UNK};

    #[test]
    fn new_window_matches_cpp_constructor() {
        let w = SequenceWindow::new(10);
        assert_eq!(w.seq.len(), 11);
        assert_eq!(w.seq_id, UNSET_ID);
        assert_eq!(w.read_id, UNSET_ID);
        assert_eq!((w.length, w.start), (0, 0));
    }

    #[test]
    fn read_line_consumes_whole_line() {
        let mut w = SequenceWindow::new(10);
        w.prepare_window("s", 0, 0);
        let mut total = 0;
        assert_eq!(w.read_line(b"ACGTn", 0, &mut total), READ_ALL);
        assert_eq!(w.symbols(), &[N_A, N_C, N_G, N_T, N_UNK]);
        assert_eq!((w.length, total), (5, 5));
    }

    #[test]
    fn read_line_stops_when_window_is_full() {
        let mut w = SequenceWindow::new(3);
        w.prepare_window("s", 0, 100);
        let mut total = 0;
        assert_eq!(w.read_line(b"ACGTAC", 0, &mut total), 3);
        assert_eq!((w.length, w.start), (3, 100));

        w.prepare_window("s", 0, 103);
        assert_eq!(w.read_line(b"ACGTAC", 3, &mut total), READ_ALL);
        assert_eq!(w.symbols(), &[N_T, N_A, N_C]);
        assert_eq!(total, 6);
    }

    #[test]
    fn read_line_skips_non_alphanumerics_but_counts_them_against_the_cap() {
        let mut w = SequenceWindow::new(4);
        w.prepare_window("s", 0, 0);
        let mut total = 0;
        // Four bytes are examined; the two spaces are skipped.
        assert_eq!(w.read_line(b"A C GT", 0, &mut total), 4);
        assert_eq!(w.symbols(), &[N_A, N_C]);
        assert_eq!(total, 2);
    }

    #[test]
    fn read_line_flags_headers_comments_and_empty_lines() {
        let mut w = SequenceWindow::new(4);
        let mut total = 0;
        assert_eq!(w.read_line(b">name", 0, &mut total), -1);
        assert_eq!(w.read_line(b";comment", 0, &mut total), READ_ALL);
        assert_eq!(w.read_line(b"", 0, &mut total), READ_ALL);
        assert_eq!((w.length, total), (0, 0));
    }

    #[test]
    fn prepare_window_resets_the_window() {
        let mut w = SequenceWindow::new(8);
        w.prepare_window("a", 0, 0);
        let mut total = 0;
        w.read_line(b"AAAA", 0, &mut total);
        w.prepare_window("b", 1, 4);
        assert_eq!((w.length, w.start, w.seq_id), (0, 4, 1));
        assert_eq!(w.sequence_name, "b");
    }

    #[test]
    fn shuffle_preserves_composition() {
        let mut w = SequenceWindow::new(64);
        w.prepare_window("a", 0, 0);
        let mut total = 0;
        w.read_line(&b"ACGT".repeat(16), 0, &mut total);
        let mut before = w.symbols().to_vec();

        let mut rng = ShuffleRng::from_seed(7);
        shuffle_sequence_window_with(&mut w, &mut rng);

        assert_ne!(w.symbols(), &before[..]);
        let mut after = w.symbols().to_vec();
        before.sort_unstable();
        after.sort_unstable();
        assert_eq!(before, after);
    }
}
