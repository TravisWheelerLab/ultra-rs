//! Streams a FASTA file into [`SequenceWindow`]s. Port of `FASTAReader.hpp` /
//! `FASTAReader.cpp`.
//!
//! Windows are owned by the reader's two pools while idle and handed out as
//! `Box<SequenceWindow>`. The pools have no internal locking; see
//! [`crate::file_reader`] for the locking contract.

use std::fs::File;
use std::io::{BufRead, BufReader};

use crate::error::UltraError;
use crate::sequence_window::{shuffle_sequence_window, SequenceWindow, READ_ALL};

/// Reads a FASTA file window by window.
pub struct FASTAReader {
    /// The open input. `None` once the C++ would have closed the stream.
    pub file: Option<BufReader<File>>,

    /// The current line, without its `\n` (a `\r` is kept, as with
    /// `std::getline`).
    pub line: Vec<u8>,
    /// Position in `line` to read from next, `READ_ALL` when the line is used
    /// up, or `-1` when it is a header that has not been processed yet.
    pub line_place: i64,
    pub total_seq_length: u64,

    /// Min-heap on `read_id`, laid out exactly as libstdc++'s
    /// `std::push_heap`/`std::pop_heap` with `CompareSequenceWindows`.
    pub ready_windows: Vec<Box<SequenceWindow>>,
    /// Idle windows, used as a stack (push and pop at the back).
    pub waiting_windows: Vec<Box<SequenceWindow>>,

    pub shuffle: bool,
    pub max_windows: i32,
    pub max_seq_length: u64,

    pub sequence_name: String,
    pub sequence_id: u64,
    /// Read ids are assigned to every window read, including empty ones that
    /// are returned to the waiting pool, so they may not be contiguous.
    pub read_id: u64,
    pub symbols_read_in_seq: u64,

    pub done_reading_file: bool,
    pub is_reading: bool,

    /// Kept for parity with the C++; it only switched the internal pthread
    /// locks on and off, which this port does not have.
    pub multithread: bool,

    /// Reading the input failed (with this message): the reader stopped
    /// there as at the end of the file, and the analysis reports it.
    pub read_error: Option<String>,

    /// Every sequence read so far, in file order. Sequence before the first
    /// header has an empty name.
    pub sequences: Vec<SequenceRead>,
    /// Compute each sequence's MD5 as it is read (for BPAF output).
    pub digest: bool,
    /// The MD5 of the sequence being read, with `digest`.
    md5: Option<bpaf_format::SequenceMd5>,
}

/// A sequence as it was read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SequenceRead {
    /// The header line, as `sequence_name`.
    pub name: String,
    /// The number of symbols read from it (letters and digits).
    pub length: u64,
    /// The MD5 of those symbols, upper-cased (SAM's `M5`), once the sequence
    /// has been read to its end, if the reader's `digest` was set.
    pub md5: Option<[u8; 16]>,
}

/// `std::getline(file, line, '\n')`: returns false only when nothing could be
/// extracted. The delimiter is dropped; everything else (including `\r`) is
/// kept. A read error ends the run with status 255 (the C++ treats it like end of
/// file and reports what it had read).
fn getline(file: &mut Option<BufReader<File>>, line: &mut Vec<u8>, error: &mut Option<String>) -> bool {
    line.clear();
    let f = match file.as_mut() {
        Some(f) => f,
        None => return false,
    };
    match f.read_until(b'\n', line) {
        Ok(0) => false,
        Err(e) => {
            // Ends the input here; Ultra::analyze_file reports it.
            *error = Some(format!("Error reading the input file: {e}"));
            false
        }
        Ok(_) => {
            if line.last() == Some(&b'\n') {
                line.pop();
            }
            true
        }
    }
}

/// `std::push_heap` (libstdc++ `__push_heap`) with comparator
/// `lhs.read_id > rhs.read_id`, done with swaps instead of a hole.
fn sift_up(heap: &mut [Box<SequenceWindow>], mut hole: usize, top: usize) {
    while hole > top {
        let parent = (hole - 1) / 2;
        if heap[parent].read_id > heap[hole].read_id {
            heap.swap(parent, hole);
            hole = parent;
        } else {
            break;
        }
    }
}

fn push_heap(heap: &mut [Box<SequenceWindow>]) {
    let len = heap.len();
    if len > 1 {
        sift_up(heap, len - 1, 0);
    }
}

/// `std::pop_heap` (libstdc++ `__pop_heap` / `__adjust_heap`): moves the
/// front to the back and restores the heap on the rest.
fn pop_heap(heap: &mut [Box<SequenceWindow>]) {
    let len = heap.len();
    if len < 2 {
        return;
    }
    heap.swap(0, len - 1);
    let len = len - 1;
    let comp = |h: &[Box<SequenceWindow>], a: usize, b: usize| h[a].read_id > h[b].read_id;

    let mut hole = 0usize;
    let mut second_child = 0usize;
    while second_child < len.saturating_sub(1) / 2 {
        second_child = 2 * (second_child + 1);
        if comp(heap, second_child, second_child - 1) {
            second_child -= 1;
        }
        heap.swap(hole, second_child);
        hole = second_child;
    }
    if len & 1 == 0 && second_child == (len - 2) / 2 {
        second_child = 2 * (second_child + 1);
        heap.swap(hole, second_child - 1);
        hole = second_child - 1;
    }
    sift_up(heap, hole, 0);
}

impl FASTAReader {
    /// Records the MD5 of the sequence just read to its end.
    fn end_sequence(&mut self) {
        if let (Some(h), Some(last)) = (self.md5.take(), self.sequences.last_mut()) {
            debug_assert_eq!(h.length(), last.length);
            last.md5 = Some(h.finish());
        }
    }

    /// Handles a line starting with `>`: the rest of the line (including any
    /// trailing `\r`) becomes the sequence name. Returns true if it was a
    /// header.
    pub fn read_special_line(&mut self) -> bool {
        // C++ `line[0]` on an empty string reads the terminating NUL.
        if self.line.first() == Some(&b'>') {
            self.sequence_name = String::from_utf8_lossy(&self.line[1..]).into_owned();
            self.end_sequence();
            self.sequences.push(SequenceRead { name: self.sequence_name.clone(), length: 0, md5: None });
            if self.digest {
                self.md5 = Some(bpaf_format::SequenceMd5::new());
            }
            self.sequence_id += 1;
            self.symbols_read_in_seq = 0;
            self.line_place = READ_ALL;
            return true;
        }

        false
    }

    /// Reads input into every waiting window and moves them to the ready
    /// pool. Empty windows go back to the waiting pool.
    pub fn fill_windows(&mut self) -> bool {
        self.fill_windows_up_to(usize::MAX)
    }

    /// [`fill_windows`](Self::fill_windows), but it stops once `limit`
    /// windows have been made ready. Windows are read in file order whatever
    /// the limit, so their contents and read ids do not depend on it.
    pub fn fill_windows_up_to(&mut self, limit: usize) -> bool {
        if self.done_reading_file {
            self.file = None;
            return true;
        }

        let mut filled = 0usize;
        // Stopping early loses nothing: the window that reaches the end of
        // the file takes the rest of it, so nothing stays buffered.
        while filled < limit
            && !self.waiting_windows.is_empty()
            && (!self.done_reading_file || self.line_place != READ_ALL)
        {
            let mut win = self.get_waiting_window().unwrap();
            if !self.read_window(&mut win) {
                return false;
            }

            if win.length > 0 {
                self.add_ready_window(win);
                filled += 1;
            } else {
                self.add_waiting_window(win);
            }
        }

        true
    }

    /// Fills one window from the input.
    pub fn read_window(&mut self, window: &mut SequenceWindow) -> bool {
        let mut reset_symbol_count = false;

        window.prepare_window(&self.sequence_name, self.sequence_id, self.symbols_read_in_seq);

        loop {
            if self.line_place >= 0 && self.line_place < READ_ALL {
                let (before, from) = (self.total_seq_length, self.line_place as usize);
                self.line_place =
                    window.read_line(&self.line, self.line_place, &mut self.total_seq_length);
                let read = self.total_seq_length - before;
                if read > 0 {
                    if self.sequences.is_empty() {
                        self.sequences.push(SequenceRead { name: String::new(), length: 0, md5: None });
                        if self.digest {
                            self.md5 = Some(bpaf_format::SequenceMd5::new());
                        }
                    }
                    self.sequences.last_mut().expect("a sequence").length += read;
                    if let Some(h) = self.md5.as_mut() {
                        // the symbols read_line took: the letters and digits up to where it stopped
                        let to = if self.line_place >= READ_ALL { self.line.len() } else { self.line_place as usize };
                        let part = &self.line[from..to];
                        if part.iter().all(u8::is_ascii_alphanumeric) {
                            h.update(part);
                        } else {
                            h.update(&part.iter().copied().filter(u8::is_ascii_alphanumeric).collect::<Vec<u8>>());
                        }
                    }
                }

                // The window is full partway through the line.
                if self.line_place >= 0 && self.line_place < READ_ALL {
                    break;
                }
            }

            if self.line_place == -1 {
                self.read_special_line();

                if window.length > 0 {
                    // This window ends the previous sequence.
                    reset_symbol_count = true;
                    break;
                } else {
                    // Start the window over at the new sequence.
                    self.symbols_read_in_seq = 0;
                    window.prepare_window(
                        &self.sequence_name,
                        self.sequence_id,
                        self.symbols_read_in_seq,
                    );
                }
            }

            if self.line_place >= READ_ALL {
                if getline(&mut self.file, &mut self.line, &mut self.read_error) {
                    self.line_place = 0;
                } else {
                    self.end_sequence();
                    self.done_reading_file = true;
                    self.file = None;
                    break;
                }
            }
        }

        self.symbols_read_in_seq += window.length as u64;

        if reset_symbol_count {
            self.symbols_read_in_seq = 0;
        }

        if self.shuffle {
            shuffle_sequence_window(window);
        }

        window.read_id = self.read_id;
        self.read_id += 1;

        true
    }

    /// Takes the ready window with the smallest `read_id`.
    pub fn get_ready_window(&mut self) -> Option<Box<SequenceWindow>> {
        if self.ready_windows.is_empty() {
            return None;
        }
        pop_heap(&mut self.ready_windows);
        self.ready_windows.pop()
    }

    /// Takes the most recently returned waiting window.
    pub fn get_waiting_window(&mut self) -> Option<Box<SequenceWindow>> {
        self.waiting_windows.pop()
    }

    pub fn add_ready_window(&mut self, window: Box<SequenceWindow>) -> bool {
        self.ready_windows.push(window);
        push_heap(&mut self.ready_windows);
        true
    }

    pub fn add_waiting_window(&mut self, window: Box<SequenceWindow>) -> bool {
        self.waiting_windows.push(window);
        true
    }

    /// Opens `file_path` and creates `mx_windows` empty windows. An error
    /// (`Unable to open file: <path>`) if the file cannot be opened, or is
    /// gzip-compressed.
    pub fn new(file_path: &str, mx_windows: i32, mx_seq_length: u64) -> Result<Self, UltraError> {
        let mut reader = FASTAReader {
            file: None,
            line: Vec::new(),
            line_place: 0,
            total_seq_length: 0,
            ready_windows: Vec::new(),
            waiting_windows: Vec::new(),
            shuffle: false,
            max_windows: mx_windows,
            max_seq_length: mx_seq_length,
            sequence_name: String::new(),
            sequence_id: 0,
            read_id: 0,
            symbols_read_in_seq: 0,
            done_reading_file: false,
            is_reading: false,
            multithread: true,
            read_error: None,
            sequences: Vec::new(),
            digest: false,
            md5: None,
        };

        let cap = (mx_windows.max(0) as usize) + 1;
        reader.waiting_windows.reserve(cap);
        reader.ready_windows.reserve(cap);

        // Each window allocates its buffer when it is first filled.
        for _ in 0..mx_windows.max(0) {
            reader.add_waiting_window(Box::new(SequenceWindow::deferred(mx_seq_length as usize)));
        }

        match File::open(file_path) {
            Ok(f) => {
                let mut f = BufReader::new(f);
                if std::io::BufRead::fill_buf(&mut f).is_ok_and(|b| b.starts_with(&[0x1f, 0x8b])) {
                    return Err(UltraError::new(format!(
                        "The input file is gzip-compressed; decompress it first: {}",
                        file_path
                    )));
                }
                reader.file = Some(f)
            }
            Err(_) => {
                return Err(UltraError::new(format!("Unable to open file: {}", file_path)));
            }
        }

        reader.line.reserve(4086);
        reader.line.clear();
        reader.line_place = 0;
        Ok(reader)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::symbol::char_for_symbol;
    use std::io::Write;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// A temporary file removed on drop.
    pub(crate) struct TempFasta(pub PathBuf);

    impl TempFasta {
        pub(crate) fn new(tag: &str, contents: &[u8]) -> Self {
            static COUNTER: AtomicUsize = AtomicUsize::new(0);
            let n = COUNTER.fetch_add(1, Ordering::SeqCst);
            let path = std::env::temp_dir().join(format!(
                "ultra_reader_test_{}_{}_{}.fa",
                std::process::id(),
                tag,
                n
            ));
            let mut f = File::create(&path).unwrap();
            f.write_all(contents).unwrap();
            TempFasta(path)
        }

        pub(crate) fn path(&self) -> &str {
            self.0.to_str().unwrap()
        }
    }

    impl Drop for TempFasta {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    /// One line per window: read id, sequence id, name, coordinates, length
    /// and symbols.
    pub(crate) fn describe(w: &SequenceWindow) -> String {
        let mut s = format!(
            "r{} s{} [{}] {}-{} len{} |",
            w.read_id,
            w.seq_id,
            w.sequence_name,
            w.start,
            w.start + w.length as u64,
            w.length
        );
        for &c in w.symbols() {
            s.push(char_for_symbol(c) as char);
        }
        s
    }

    /// Reads every window, keeping up to `in_flight` taken out of the pool
    /// and returning them in read order, refilling with
    /// `fill_windows_up_to(limit)` (or `fill_windows` for `None`) whenever no
    /// window is ready. Returns each window's description.
    fn read_in_order(
        path: &str,
        max_windows: i32,
        max_seq: u64,
        limit: Option<usize>,
        in_flight: usize,
    ) -> Vec<String> {
        let mut r = FASTAReader::new(path, max_windows, max_seq).unwrap();
        r.multithread = false;
        let fill = |r: &mut FASTAReader| match limit {
            None => r.fill_windows(),
            Some(l) => r.fill_windows_up_to(l),
        };
        fill(&mut r);
        let mut taken = std::collections::VecDeque::new();
        let mut out = Vec::new();
        for _ in 0..100_000 {
            while taken.len() < in_flight {
                if r.ready_windows.is_empty() {
                    if r.done_reading_file {
                        break;
                    }
                    fill(&mut r);
                }
                let mut got = false;
                while let Some(w) = r.get_ready_window() {
                    taken.push_back(w);
                    got = true;
                }
                if !got {
                    break;
                }
            }
            match taken.pop_front() {
                Some(w) => {
                    out.push(describe(&w));
                    r.add_waiting_window(w);
                }
                None if r.done_reading_file && r.ready_windows.is_empty() => return out,
                None => {}
            }
        }
        panic!("reader made no progress");
    }

    /// Bounded fills read the same windows, with the same contents and read
    /// ids, as unbounded ones, whatever the limit, the pool size and the
    /// number of windows out of the pool, including the windows still
    /// buffered when the file ends.
    #[test]
    fn bounded_fills_read_the_same_windows() {
        let mut contents = Vec::new();
        let lens = [0usize, 1, 7, 16, 33, 120, 5, 64, 0, 41];
        for (i, &n) in lens.iter().enumerate() {
            contents.extend_from_slice(format!(">rec{i} some description\n").as_bytes());
            let body: Vec<u8> = (0..n)
                .map(|j| match (i * 7 + j * 13) % 11 {
                    0 => b'N',
                    1 => b'a',
                    2 => b'R',
                    3 | 4 => b'C',
                    5 | 6 => b'G',
                    7 | 8 => b'T',
                    _ => b'A',
                })
                .collect();
            for line in body.chunks(10) {
                contents.extend_from_slice(line);
                contents.push(b'\n');
            }
        }
        let tmp = TempFasta::new("bounded", &contents);
        for max_seq in [16u64, 8, 40] {
            for pool in 1..=6 {
                let want = read_in_order(tmp.path(), pool, max_seq, None, pool as usize);
                assert!(want.len() > 10);
                for limit in 1..=4 {
                    for in_flight in 1..=pool as usize {
                        let got = read_in_order(tmp.path(), pool, max_seq, Some(limit), in_flight);
                        assert_eq!(got, want, "seq {max_seq} pool {pool} limit {limit} in flight {in_flight}");
                    }
                }
            }
        }
    }

    /// Drives the reader as single-threaded `Ultra::AnalyzeFile` /
    /// `GetSequenceWindow` do.
    fn dump(contents: &[u8], max_windows: i32, max_seq: u64) -> Vec<String> {
        let tmp = TempFasta::new("fasta", contents);
        let mut r = FASTAReader::new(tmp.path(), max_windows, max_seq).unwrap();
        r.multithread = false;
        r.fill_windows();
        let mut out = Vec::new();
        let get = |r: &mut FASTAReader, seq: Option<Box<SequenceWindow>>| {
            if let Some(s) = seq {
                r.add_waiting_window(s);
            }
            if !r.done_reading_file && !r.is_reading && r.ready_windows.is_empty() {
                r.is_reading = true;
                r.fill_windows();
                r.is_reading = false;
            }
            r.get_ready_window()
        };
        let mut cur = get(&mut r, None);
        while cur.is_some() || !r.done_reading_file {
            if let Some(w) = &cur {
                out.push(describe(w));
            }
            cur = get(&mut r, cur);
        }
        out.push(format!("total {}", r.total_seq_length));
        out
    }

    const EDGE1: &[u8] = b"acgtNNxx\n\n>seq one desc\nACGTACGTAC\nacgtacgtac\n;comment ACGT\nGG-TT*CC12\n\n>empty\n>third\r\nAC\r\nGT\r\n\r\nTTTTAAAACCCCGGGG\n>last\nACGTTGCA";

    fn lines(s: &str) -> Vec<String> {
        s.lines().map(|l| l.to_string()).collect()
    }

    // Expected values below are dumps from the C++ FASTAReader driven the same
    // way.

    #[test]
    fn edge1_two_windows_matches_cpp() {
        let expected = "r0 s0 [] 0-5 len5 |ACGTN
r1 s0 [] 5-8 len3 |NNN
r2 s1 [seq one desc] 0-5 len5 |ACGTA
r3 s1 [seq one desc] 5-10 len5 |CGTAC
r4 s1 [seq one desc] 10-15 len5 |ACGTA
r5 s1 [seq one desc] 15-20 len5 |CGTAC
r6 s1 [seq one desc] 20-24 len4 |GGTT
r7 s1 [seq one desc] 24-28 len4 |CCNN
r8 s3 [third\r] 0-5 len5 |ACGTT
r9 s3 [third\r] 5-10 len5 |TTTAA
r10 s3 [third\r] 10-15 len5 |AACCC
r11 s3 [third\r] 15-20 len5 |CGGGG
r12 s4 [last] 0-5 len5 |ACGTT
r13 s4 [last] 5-8 len3 |GCA
total 64";
        assert_eq!(dump(EDGE1, 2, 5), lines(expected));
    }

    #[test]
    fn overlap_longer_than_window_matches_cpp() {
        let expected = "r0 s0 [] 0-3 len3 |ACG
r1 s0 [] 3-6 len3 |TNN
r2 s0 [] 6-8 len2 |NN
r3 s1 [seq one desc] 0-3 len3 |ACG
r4 s1 [seq one desc] 3-6 len3 |TAC
r5 s1 [seq one desc] 6-9 len3 |GTA
r6 s1 [seq one desc] 9-12 len3 |CAC
r7 s1 [seq one desc] 12-15 len3 |GTA
r8 s1 [seq one desc] 15-18 len3 |CGT
r9 s1 [seq one desc] 18-21 len3 |ACG
r10 s1 [seq one desc] 21-23 len2 |GT
r11 s1 [seq one desc] 23-25 len2 |TC
r12 s1 [seq one desc] 25-28 len3 |CNN
r13 s3 [third\r] 0-3 len3 |ACG
r14 s3 [third\r] 3-6 len3 |TTT
r15 s3 [third\r] 6-9 len3 |TTA
r16 s3 [third\r] 9-12 len3 |AAA
r17 s3 [third\r] 12-15 len3 |CCC
r18 s3 [third\r] 15-18 len3 |CGG
r19 s3 [third\r] 18-20 len2 |GG
r20 s4 [last] 0-3 len3 |ACG
r21 s4 [last] 3-6 len3 |TTG
r22 s4 [last] 6-8 len2 |CA
total 64";
        assert_eq!(dump(EDGE1, 1, 3), lines(expected));
    }

    #[test]
    fn zero_overlap_three_windows_matches_cpp() {
        let expected = "r0 s0 [] 0-7 len7 |ACGTNNN
r1 s0 [] 7-8 len1 |N
r2 s1 [seq one desc] 0-7 len7 |ACGTACG
r3 s1 [seq one desc] 7-14 len7 |TACACGT
r4 s1 [seq one desc] 14-21 len7 |ACGTACG
r5 s1 [seq one desc] 21-26 len5 |GTTCC
r6 s1 [seq one desc] 26-28 len2 |NN
r7 s3 [third\r] 0-7 len7 |ACGTTTT
r8 s3 [third\r] 7-14 len7 |TAAAACC
r9 s3 [third\r] 14-20 len6 |CCGGGG
r10 s4 [last] 0-7 len7 |ACGTTGC
r11 s4 [last] 7-8 len1 |A
total 64";
        assert_eq!(dump(EDGE1, 3, 7), lines(expected));
    }

    #[test]
    fn example_1_matches_cpp() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/upstream/ULTRA/examples/example_1.fa"
        );
        let contents = match std::fs::read(path) {
            Ok(c) => c,
            Err(_) => return, // upstream checkout not present
        };
        let d = dump(&contents, 2, 300);
        let summary: Vec<String> = d
            .iter()
            .map(|l| l.split(' ').take(5).collect::<Vec<_>>().join(" "))
            .collect();
        let expected = "r0 s1 [Rand_seq_1] 0-300 len300
r1 s1 [Rand_seq_1] 300-600 len300
r2 s1 [Rand_seq_1] 600-900 len300
r3 s1 [Rand_seq_1] 900-1200 len300
r4 s1 [Rand_seq_1] 1200-1260 len60
total 1260";
        assert_eq!(summary, lines(expected));
        assert!(d[1].starts_with(
            "r1 s1 [Rand_seq_1] 300-600 len300 |CCTTTAAGCG"
        ));
    }

    #[test]
    fn empty_and_comment_only_files_produce_nothing() {
        assert_eq!(dump(b"", 2, 4), vec!["total 0".to_string()]);
        assert_eq!(
            dump(b"\n\n;only comments\n", 2, 4),
            vec!["total 0".to_string()]
        );
    }

    #[test]
    fn crlf_header_and_trailing_header() {
        let expected = "r0 s1 [x\r] 0-4 len4 |ACGT
total 4";
        assert_eq!(dump(b">x\r\nACGT\r\n>y\r\n", 2, 4), lines(expected));
    }

    #[test]
    fn ready_heap_pops_in_read_id_order() {
        let tmp = TempFasta::new("heap", b"");
        let mut r = FASTAReader::new(tmp.path(), 0, 4).unwrap();
        let ids = [5u64, 3, 9, 1, 7, 2, 8, 0, 6, 4];
        for &id in &ids {
            let mut w = Box::new(SequenceWindow::new(4));
            w.read_id = id;
            r.add_ready_window(w);
        }
        // Interleave a push to exercise sift-up after pops.
        let mut got = vec![];
        for _ in 0..3 {
            got.push(r.get_ready_window().unwrap().read_id);
        }
        let mut w = Box::new(SequenceWindow::new(4));
        w.read_id = 10;
        r.add_ready_window(w);
        while let Some(w) = r.get_ready_window() {
            got.push(w.read_id);
        }
        assert_eq!(got, vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]);
        assert!(r.get_ready_window().is_none());
    }

    #[test]
    fn waiting_pool_is_lifo() {
        let tmp = TempFasta::new("lifo", b"");
        let mut r = FASTAReader::new(tmp.path(), 3, 4).unwrap();
        let mut ws: Vec<_> = (0..3).map(|_| r.get_waiting_window().unwrap()).collect();
        assert!(r.get_waiting_window().is_none());
        for (k, w) in ws.iter_mut().enumerate() {
            w.start = k as u64;
        }
        for w in ws {
            r.add_waiting_window(w);
        }
        assert_eq!(r.get_waiting_window().unwrap().start, 2);
        assert_eq!(r.get_waiting_window().unwrap().start, 1);
    }

    #[test]
    fn non_utf8_header_is_converted_lossily() {
        let d = dump(b">n\xffm\nAC\n", 1, 4);
        assert_eq!(d[0], "r0 s1 [n\u{fffd}m] 0-2 len2 |AC");
    }
}
