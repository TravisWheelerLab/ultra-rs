//! The ULTRA driver (`ultra.hpp` / `ultra.cpp`): reads the input, runs the
//! model over each sequence as one continuous stream, joins repeats that
//! were found in pieces, and writes them out.
//!
//! # Threads
//!
//! With one thread a single [`SequenceStream`] is fed every reader window in
//! file order. With several, [`StreamScheduler`] cuts each sequence into
//! chunks that the threads analyse at once and stitches them where their
//! paths meet, so the results match one thread's up to float rounding (and,
//! where two answers score almost the same, occasionally a repeat's boundary
//! or period); they can differ slightly from run to run.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::sync::Arc;

use crate::cli::{Settings, ULTRA_VERSION_STRING};
use crate::file_reader::FileReader;
use crate::mask::MRegion;
use crate::repeat::{joint_repeat_region, repeats_overlap, RepeatRegion};
use crate::repeat_splitter::{validate_splits, SplitWindow};
use crate::sequence_stream::{SequenceStream, StreamStats};
use crate::sequence_window::SequenceWindow;
use crate::stream_scheduler::StreamScheduler;
use crate::symbol::symbol_for_char;
use crate::umatrix::UMatrix;
use crate::umodel::UModel;
use crate::writers::{
    log2_pval_for_score, pval_for_score, BEDFileWriter, BPAFFileWriter, JSONFileWriter, OutSink,
    RepeatFileWriter, TabFileWriter,
};

/// C++ `Ultra::ProcessRepeat`: stores the repeat's sequence, traceback,
/// scores and logo numbers, and fills in its splits and consensi for periods
/// up to `max_split`. `window` and `matrix` are the window and path view the
/// repeat was found in.
pub fn process_repeat(
    settings: &Settings,
    splitter: &mut SplitWindow,
    r: &mut RepeatRegion,
    window: &SequenceWindow,
    matrix: &UMatrix,
) {
    r.store_sequence(window);
    r.store_traceback(matrix);
    r.store_scores(matrix);
    r.get_logo_numbers();
    // std::max(int * unsigned long long, unsigned long long), narrowed to int.
    let split_window: i32 = std::cmp::max(
        (r.repeat_period as i64 as u64).wrapping_mul(settings.split_depth),
        settings.min_split_window,
    ) as i32;
    if r.repeat_period <= settings.max_split {
        // unsigned long > int: the int converts to unsigned long.
        if r.repeat_length > (2i32.wrapping_mul(split_window)) as i64 as u64 {
            let mut splits = splitter.splits_for_region(r, split_window, settings.split_threshold);
            let mut consensi = splitter.consensi_for_split(r, &splits, 0.65);
            validate_splits(&mut consensi, &mut splits, 0.85);
            r.splits = Some(splits);
            r.consensi = Some(consensi);
        } else {
            r.splits = Some(Vec::new());
            r.consensi = Some(vec![r.string_consensus.clone()]);
        }
    }
}

/// The order [`Ultra::output_repeats`] takes repeats in: `Less` when `lhs`
/// is taken first. Repeats are ordered by sequence ID, then start, then the
/// shorter first, then the smaller period, then the lower score: a total
/// order, so that repeats with the same start are written in the same order
/// however the input was cut into batches (threads), as the C++
/// `CompareRepeatOrder` of ULTRA 1.4.
pub fn repeat_output_order(lhs: &RepeatRegion, rhs: &RepeatRegion) -> std::cmp::Ordering {
    lhs.sequence_id
        .cmp(&rhs.sequence_id)
        .then(lhs.sequence_start.cmp(&rhs.sequence_start))
        .then(lhs.repeat_length.cmp(&rhs.repeat_length))
        .then(lhs.repeat_period.cmp(&rhs.repeat_period))
        .then(lhs.region_score.total_cmp(&rhs.region_score))
}

/// C++ `Ultra`.
pub struct Ultra {
    pub settings: Settings,

    /// `None` when `settings.run_without_reader` is set.
    pub reader: Option<FileReader>,
    pub writers: Vec<Box<dyn RepeatFileWriter>>,
    /// `writers[i]` writes to `outs[i]`.
    pub outs: Vec<OutSink>,

    /// The thread count (`settings.threads`): one model per thread.
    pub number_of_threads: i32,

    /// The `.settings` file; `None` means stdout (or already closed).
    pub settings_out: Option<BufWriter<File>>,

    pub score_threshold: f32,

    pub shuffle_sequence: bool,

    pub repeat_buffer: u64,

    pub total_coverage: u64,
    pub last_seq_id: u64,
    pub last_rep_end: u64,

    pub masks_for_seq: HashMap<u64, Vec<MRegion>>,
    pub out_repeats: Vec<Box<RepeatRegion>>,
    /// One per thread (C++ `models`; each thread's splitter is its stream's).
    pub models: Vec<UModel>,

    /// Read id of the last batch delivered.
    pub active_read_id: u64,
    pub stream_stats: StreamStats,
}

/// `fopen(path, "w")`, or the C++ error message and exit status 255.
fn open_output(path: &str, what: &str) -> File {
    match File::create(path) {
        Ok(f) => f,
        Err(_) => {
            let _ = io::stdout().flush();
            eprintln!("Unable to open {} {}", what, path);
            std::process::exit(255);
        }
    }
}

/// Where `path` points once links and `..` are followed, for a file that may not exist
/// yet (then its directory is resolved).
fn resolved(path: &str) -> std::path::PathBuf {
    let p = std::path::Path::new(path);
    if let Ok(c) = std::fs::canonicalize(p) {
        return c;
    }
    let dir = p.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(std::path::Path::new("."));
    match (std::fs::canonicalize(dir), p.file_name()) {
        (Ok(d), Some(f)) => d.join(f),
        _ => p.to_path_buf(),
    }
}

/// The files a run with settings `s` writes: (path, what it is).
fn output_paths(s: &Settings) -> Vec<(String, &'static str)> {
    let mut v = Vec::new();
    if !s.out_file.is_empty() {
        let kinds = [(s.ultra_out, "tsv"), (s.json_out, "json"), (s.bed_out, "bed"), (s.bpaf_out, "bpaf")];
        if kinds.iter().filter(|k| k.0).count() > 1 {
            v.extend(kinds.iter().filter(|k| k.0).map(|k| (format!("{}.{}", s.out_file, k.1), "output file")));
        } else {
            v.push((s.out_file.clone(), "output file"));
        }
        if !s.hide_settings {
            v.push((format!("{}.settings", s.out_file), "settings output file"));
        }
    }
    if !s.mask_file.is_empty() {
        v.push((s.mask_file.clone(), "mask file"));
    }
    v
}

/// Before any output is created (which empties an existing file): the input must open,
/// and no output may be the input or another output. Exits with status 255 otherwise.
fn check_paths(s: &Settings) {
    let fail = |msg: String| -> ! {
        let _ = io::stdout().flush();
        eprintln!("{}", msg);
        std::process::exit(255)
    };
    let outs: Vec<(std::path::PathBuf, String, &str)> =
        output_paths(s).into_iter().map(|(p, what)| (resolved(&p), p, what)).collect();
    if !s.run_without_reader {
        // a pipe is not opened here: that would take from what the reader is to read
        let ok = match std::fs::metadata(&s.in_file) {
            Ok(m) if m.is_file() => File::open(&s.in_file).is_ok(),
            other => other.is_ok(),
        };
        if !ok {
            fail(format!("Unable to open file: {}", s.in_file));
        }
        // these read the input again from the start, which a pipe cannot give
        let again = [(!s.mask_file.is_empty(), "--mask"), (s.estimate_fdr, "--fdr"), (s.tune, "--tune")];
        if let Some(opt) = again.iter().find(|a| a.0) {
            if !std::fs::metadata(&s.in_file).is_ok_and(|m| m.is_file()) {
                fail(format!("{} reads the input more than once and needs a regular file: {}", opt.1, s.in_file));
            }
        }
        let input = resolved(&s.in_file);
        if let Some(o) = outs.iter().find(|o| o.0 == input) {
            fail(format!("The {} {} is the input file", o.2, o.1));
        }
    }
    for (i, a) in outs.iter().enumerate() {
        if let Some(b) = outs[..i].iter().find(|b| b.0 == a.0) {
            fail(format!("The {} and the {} are the same file: {}", b.2, a.2, a.1));
        }
    }
}

impl Ultra {
    /// `OutputRepeats` keeps the repeats of the last `JOIN_READS` batches,
    /// which may still be joined with the next ones.
    pub const JOIN_READS: u64 = 3;

    /// C++ `Ultra(Settings *)`. Opens the output files (and the `.settings`
    /// file), creates the writers, the input reader (unless
    /// `run_without_reader`) and one model per thread. Exits with status 255
    /// if a file cannot be opened.
    pub fn new(s: &Settings) -> Ultra {
        let settings = s.clone();
        check_paths(&settings);
        let mut writers: Vec<Box<dyn RepeatFileWriter>> = Vec::new();
        let mut outs: Vec<OutSink> = Vec::new();
        let mut settings_out: Option<BufWriter<File>> = None;

        if !settings.out_file.is_empty() {
            let kinds = [settings.ultra_out, settings.json_out, settings.bed_out, settings.bpaf_out];
            if kinds.iter().filter(|&&k| k).count() > 1 {
                if settings.ultra_out {
                    let ultra_path = format!("{}.tsv", settings.out_file);
                    outs.push(OutSink::file(open_output(&ultra_path, "output file")));
                    writers.push(Box::new(TabFileWriter::new()));
                }

                if settings.json_out {
                    let json_path = format!("{}.json", settings.out_file);
                    outs.push(OutSink::file(open_output(&json_path, "output file")));
                    writers.push(Box::new(JSONFileWriter::new()));
                }

                if settings.bed_out {
                    let bed_path = format!("{}.bed", settings.out_file);
                    outs.push(OutSink::file(open_output(&bed_path, "output file")));
                    writers.push(Box::new(BEDFileWriter::new()));
                }

                if settings.bpaf_out {
                    let bpaf_path = format!("{}.bpaf", settings.out_file);
                    outs.push(OutSink::file(open_output(&bpaf_path, "output file")));
                    writers.push(Box::new(BPAFFileWriter::new()));
                }
            } else {
                outs.push(OutSink::file(open_output(&settings.out_file, "output file")));
                if settings.ultra_out {
                    writers.push(Box::new(TabFileWriter::new()));
                } else if settings.json_out {
                    writers.push(Box::new(JSONFileWriter::new()));
                } else if settings.bed_out {
                    writers.push(Box::new(BEDFileWriter::new()));
                } else if settings.bpaf_out {
                    writers.push(Box::new(BPAFFileWriter::new()));
                }
            }

            let settings_file_path = format!("{}.settings", settings.out_file);
            if !settings.hide_settings {
                settings_out = Some(BufWriter::new(open_output(&settings_file_path, "settings output file")));
            }
        } else {
            if settings.ultra_out {
                writers.push(Box::new(TabFileWriter::new()));
            } else if settings.json_out {
                writers.push(Box::new(JSONFileWriter::new()));
            } else if settings.bed_out {
                writers.push(Box::new(BEDFileWriter::new()));
            }
            outs.push(OutSink::stdout());
        }

        let number_of_threads = settings.threads;
        let score_threshold = settings.min_score;
        let shuffle_sequence = false;

        let mut reader = None;
        if !settings.run_without_reader {
            let read_size = settings.stream_read_window();
            let read_windows = settings.stream_pool_windows().min(i32::MAX as i64) as i32;
            let mut r = FileReader::new(&settings.in_file, read_windows, read_size, false);
            r.fasta_reader.shuffle = shuffle_sequence;
            reader = Some(r);
        }

        // A SequenceStream holds matrix_buffer symbols in a matrix of 3 more
        // columns (see SequenceStream::new).
        let matrix_length = (settings.matrix_buffer + 3) as i32;
        let mut models = Vec::new();
        for _ in 0..number_of_threads.max(0) {
            // Orders are 1..max_period - 1, so -p P needs max_period = P + 1.
            let mut model = UModel::new(
                settings.max_period.wrapping_add(1) as i32,
                settings.max_insert as i32,
                settings.max_delete as i32,
                matrix_length,
            );

            // Assigned before CalculateScores, which turns it into its log2.
            model.period_decay = settings.period_decay;

            model.set_match_probabilities(settings.match_probability);
            model.set_atcg_probabilities(settings.a_freq, settings.t_freq, settings.c_freq, settings.g_freq);

            model.tp_zero_to_match = settings.transition_nr;
            model.tp_match_to_zero = settings.transition_rn;

            model.tp_match_to_insertion = settings.transition_ri;
            model.tp_match_to_deletion = settings.transition_rd;

            model.tp_consecutive_insertion = settings.transition_ii;
            model.tp_consecutive_deletion = settings.transition_dd;

            model.calculate_scores();
            models.push(model);
        }

        Ultra {
            settings,
            reader,
            writers,
            outs,
            number_of_threads,
            settings_out,
            score_threshold,
            shuffle_sequence,
            repeat_buffer: 2000,
            total_coverage: 0,
            last_seq_id: 0,
            last_rep_end: 0,
            masks_for_seq: HashMap::new(),
            out_repeats: Vec::new(),
            models,
            active_read_id: 0,
            stream_stats: StreamStats::default(),
        }
    }

    fn reader(&mut self) -> &mut FileReader {
        self.reader.as_mut().expect("Ultra has no reader (run_without_reader)")
    }

    /// C++ `AnalyzeFile`: reads and analyses the whole input, writing the
    /// settings block and the writers' headers first. Call
    /// [`output_repeats`](Self::output_repeats)`(true)` afterwards to flush.
    /// Returns the first error from writing the output; the analysis stops
    /// there.
    pub fn analyze_file(&mut self) -> io::Result<()> {
        if self.number_of_threads <= 0 {
            let _ = io::stdout().flush();
            eprintln!("Number of threads must be greater than 0.");
            std::process::exit(255);
        }
        let shuffle = self.shuffle_sequence;
        self.reader().fasta_reader.shuffle = shuffle;
        self.output_ultra_settings()?;
        self.initialize_writer()?;
        self.analyze_file_streaming()
    }

    /// C++ `InitializeWriter`.
    pub fn initialize_writer(&mut self) -> io::Result<()> {
        for i in 0..self.writers.len() {
            self.writers[i].initialize_writer(&self.settings, &mut self.outs[i])?;
        }
        Ok(())
    }

    /// C++ `GetSequenceWindow` (single-threaded): returns `seq` to the waiting
    /// pool, refills the pool when no ready window is left, and takes the
    /// ready window with the smallest read ID.
    pub fn get_sequence_window(&mut self, seq: Option<Box<SequenceWindow>>) -> Option<Box<SequenceWindow>> {
        let reader = self.reader();

        if let Some(s) = seq {
            reader.add_waiting_window(s);
        }

        if !reader.done_reading_file() && !reader.is_reading() && reader.ready_windows_size() == 0 {
            reader.set_is_reading(true);
            reader.fill_windows();
            reader.set_is_reading(false);
        }

        reader.get_ready_window()
    }

    /// C++ `Log2PvalForScore`.
    pub fn log2_pval_for_score(&self, score: f32, period: f32) -> f64 {
        log2_pval_for_score(&self.settings, score, period)
    }

    /// C++ `PvalForScore`.
    pub fn pval_for_score(&self, score: f32) -> f64 {
        pval_for_score(&self.settings, score)
    }

    /// C++ `FindRepeatsInString`: library entry point. Analyses `seq` as one
    /// sequence (of any length) and returns its repeats (coordinates from 0),
    /// which are not filtered, joined or written.
    pub fn find_repeats_in_string(&mut self, seq: &str) -> Vec<Box<RepeatRegion>> {
        let symbols: Vec<u8> = seq.bytes().map(symbol_for_char).collect();
        let settings = Arc::new(self.settings.clone());
        let mut stream = SequenceStream::new(&mut self.models[0], settings);
        stream.begin("", 0, 0);
        stream.feed(&symbols);
        stream.end();
        let mut repeats = Vec::new();
        stream.take_repeats(&mut repeats);
        repeats
    }

    /// Hands `repeats`, complete and in sequence order, to the output queue,
    /// writing out what is complete once the queue is over `repeat_buffer`.
    /// Each batch gets its own read id, so that `output_repeats` can still
    /// join a repeat with the next batch's (the first period of a repeat can
    /// reach back over the end of the one before).
    pub fn deliver_repeats(&mut self, repeats: Vec<Box<RepeatRegion>>) -> io::Result<()> {
        if repeats.is_empty() {
            return Ok(());
        }
        self.active_read_id += 1;
        for mut r in repeats {
            r.read_id = self.active_read_id;
            self.out_repeats.push(r);
        }
        if self.out_repeats.len() as u64 > self.repeat_buffer && !self.settings.disable_streaming_out {
            self.output_repeats(false)?;
        }
        Ok(())
    }

    /// One thread: a single [`SequenceStream`] fed every reader window in
    /// file order. Several: [`StreamScheduler`].
    fn analyze_file_streaming(&mut self) -> io::Result<()> {
        let settings = Arc::new(self.settings.clone());
        let mut models = std::mem::take(&mut self.models);
        let result = if self.number_of_threads > 1 {
            let mut reader = self.reader.take().expect("Ultra has no reader (run_without_reader)");
            let workers = models.len();
            let scheduler = StreamScheduler::new(settings, &reader, &models[0], workers);
            let r = scheduler.run(&mut reader, &mut models, &mut |rs| self.deliver_repeats(rs));
            self.reader = Some(reader);
            r.map(|stats| self.stream_stats += &stats)
        } else {
            self.stream_one_thread(&mut models[0], settings)
        };
        self.models = models;
        result?;
        if self.stream_stats.unresolved > 0 {
            let _ = io::stdout().flush();
            eprintln!(
                "Warning: {} kept paths of long repeats could not be matched; please report this at https://github.com/TravisWheelerLab/ultra-rs/issues",
                self.stream_stats.unresolved
            );
        }
        if self.settings.stream_stats {
            let _ = io::stdout().flush();
            self.stream_stats.print(&mut io::stderr().lock(), self.number_of_threads > 1)?;
        }
        Ok(())
    }

    fn stream_one_thread(&mut self, model: &mut UModel, settings: Arc<Settings>) -> io::Result<()> {
        let mut stream = SequenceStream::new(model, settings);
        let mut active = false;
        let mut seq_id = 0u64;
        let mut repeats = Vec::new();
        let mut w = self.get_sequence_window(None);
        while w.is_some() || !self.reader().done_reading_file() {
            if let Some(win) = w.as_deref() {
                if !active || win.seq_id != seq_id {
                    if active {
                        stream.end();
                    }
                    stream.begin(&win.sequence_name, win.seq_id, win.start);
                    seq_id = win.seq_id;
                    active = true;
                }
                stream.feed(win.symbols());
                stream.take_repeats(&mut repeats);
                self.deliver_repeats(std::mem::take(&mut repeats))?;
            }
            w = self.get_sequence_window(w);
        }
        if active {
            stream.end();
        }
        stream.take_repeats(&mut repeats);
        self.deliver_repeats(repeats)?;
        let stats = stream.stats();
        self.stream_stats += &stats;
        Ok(())
    }

    /// C++ `OutputRepeats`: sorts `out_repeats`, then joins and writes every
    /// repeat from batches more than `JOIN_READS` back (all of them when
    /// `flush`, which also ends the writers). Flushes the outputs. Stops at
    /// the first write error and returns it.
    pub fn output_repeats(&mut self, flush: bool) -> io::Result<()> {
        if !flush && self.settings.disable_streaming_out {
            return Ok(());
        }
        // Repeats from batches at least this far on may still be joined with
        // the next batches' repeats, so they wait (unless `flush`, which
        // writes everything).
        let max_read = self.active_read_id.saturating_sub(Self::JOIN_READS);

        self.sort_repeat_regions();

        while let Some(back) = self.out_repeats.last() {
            if !flush && back.read_id >= max_read {
                break;
            }

            let mut r = self.out_repeats.pop().expect("non-empty");

            // Join r with its continuations
            while let Some(back) = self.out_repeats.last() {
                if !flush && back.read_id >= max_read {
                    // Upstream returns here without ending the writers or
                    // flushing (unreachable when flushing).
                    self.out_repeats.push(r);
                    return Ok(());
                }

                // The repeat to join r with: the next one if it overlaps r
                // with the same period. Otherwise the first later one that
                // still starts within r and has r's period: a repeat of
                // another period found inside r, such as a microsatellite in
                // a satellite's unit, can sort between r and its continuation
                // from the next batch.
                let mut take = None;
                if repeats_overlap(&r, back, true) {
                    take = Some(self.out_repeats.len() - 1);
                } else {
                    let r_end = r.sequence_start.wrapping_add(r.repeat_length);
                    for k in (0..self.out_repeats.len() - 1).rev() {
                        let c = &self.out_repeats[k];
                        if c.sequence_id != r.sequence_id || c.sequence_start > r_end {
                            break;
                        }
                        if !flush && c.read_id >= max_read {
                            // Not final yet: wait, as for the next repeat.
                            self.out_repeats.push(r);
                            return Ok(());
                        }
                        if repeats_overlap(&r, c, true) {
                            take = Some(k);
                            break;
                        }
                    }
                }
                let Some(k) = take else { break };
                let mut joined = joint_repeat_region(&r, &self.out_repeats[k]).expect("overlapping repeats join");
                if let Some(splits) = joined.splits.as_mut() {
                    let consensi = joined.consensi.as_mut().expect("consensi is null");
                    validate_splits(consensi, splits, 0.85);
                }
                r = joined;
                self.out_repeats.remove(k);
            }

            r.sort_consensi();
            // unsigned long / int, compared with unsigned long long.
            if r.region_score >= self.score_threshold
                && r.repeat_length >= self.settings.min_length
                && r.repeat_length / (r.repeat_period as i64 as u64) >= self.settings.min_units
            {
                self.output_repeat(&r, false)?;
            }
        }

        if flush {
            for i in 0..self.writers.len() {
                self.writers[i].end_writer(&self.settings, &mut self.outs[i])?;
            }
        }

        for out in self.outs.iter_mut() {
            out.flush()?;
        }
        Ok(())
    }

    /// C++ `OutputULTRASettings`: the settings block, to the `.settings`
    /// file (which is then closed) or stdout, unless `hide_settings`.
    pub fn output_ultra_settings(&mut self) -> io::Result<()> {
        let text = format!(
            "{{\"Version\": \"{}\", \n\"Parameters\": {{\n{}}}}}\n",
            ULTRA_VERSION_STRING,
            self.settings.json_string()
        );
        match self.settings_out.take() {
            Some(mut f) => {
                if !self.settings.hide_settings {
                    f.write_all(text.as_bytes())?;
                }
                f.flush()
            }
            None => {
                if !self.settings.hide_settings {
                    io::stdout().lock().write_all(text.as_bytes())?;
                }
                Ok(())
            }
        }
    }

    /// C++ `OutputRepeat`: adds the repeat to the coverage count, writes it
    /// unless `suppress_out`, and records it for the mask. Returns the first
    /// writer's error, if any; the repeat is then not recorded for the mask.
    pub fn output_repeat(&mut self, r: &RepeatRegion, _is_sub_rep: bool) -> io::Result<()> {
        // Coverage is counted per sequence. Upstream 1.2.2 compares the read
        // id with a counter it never updates, so it stops merging overlapping
        // repeats after the first window.
        if r.sequence_id != self.last_seq_id {
            self.last_seq_id = r.sequence_id;
            self.last_rep_end = 0;
        }

        let end = r.sequence_start.wrapping_add(r.repeat_length);
        let mut rep_start = r.sequence_start;
        if rep_start < self.last_rep_end {
            rep_start = self.last_rep_end;
        }

        if rep_start < end {
            self.total_coverage = self
                .total_coverage
                .wrapping_add(end.wrapping_sub(rep_start));
        }

        if end > self.last_rep_end {
            self.last_rep_end = end;
        }

        if !self.settings.suppress_out {
            for i in 0..self.writers.len() {
                self.writers[i].write_repeat(&self.settings, r, &mut self.outs[i])?;
            }
        }

        if self.settings.produce_mask {
            self.store_mask_for_region(r);
        }
        Ok(())
    }

    /// C++ `StoreMaskForRegion`.
    pub fn store_mask_for_region(&mut self, r: &RepeatRegion) {
        self.masks_for_seq
            .entry(r.sequence_id)
            .or_default()
            .push(MRegion {
                start: r.sequence_start,
                end: r.repeat_length.wrapping_add(r.sequence_start),
            });
    }

    /// C++ `SortRepeatRegions`: puts the repeat to take first at the back,
    /// in the order of [`repeat_output_order`], reversed.
    pub fn sort_repeat_regions(&mut self) {
        self.out_repeats.sort_by(|a, b| repeat_output_order(b, a));
    }

    /// C++ `Coverage`.
    pub fn coverage(&self) -> u64 {
        self.total_coverage
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;

    fn region(seq_id: u64, start: u64, read_id: u64) -> Box<RepeatRegion> {
        let mut r = Box::new(RepeatRegion::new());
        r.sequence_id = seq_id;
        r.sequence_start = start;
        r.read_id = read_id;
        r
    }

    /// Repeats with one start are taken shortest first, then by period,
    /// then by score, whatever order the vector held them in (and whatever
    /// their read ids, which depend on how the input was cut into batches).
    #[test]
    fn repeat_output_order_breaks_ties() {
        use std::cmp::Ordering::{Equal, Less};
        let piece = |start: u64, period: i32, length: u64, read_id: u64| {
            let mut r = region(1, start, read_id);
            r.repeat_period = period;
            r.repeat_length = length;
            r
        };
        let short = piece(50, 3, 20, 4);
        let long = piece(50, 3, 90, 5);
        let other_period = piece(50, 2, 90, 5);
        let later = piece(51, 2, 500, 0);
        assert_eq!(repeat_output_order(&short, &long), Less);
        assert_eq!(repeat_output_order(&other_period, &long), Less);
        assert_eq!(repeat_output_order(&short, &later), Less);
        assert_eq!(repeat_output_order(&short, &piece(50, 3, 20, 5)), Equal);
        let mut better = piece(50, 3, 20, 0);
        better.region_score = 1.0;
        assert_eq!(repeat_output_order(&short, &better), Less);
        assert_eq!(repeat_output_order(&short, &short), Equal);
        assert_eq!(repeat_output_order(&piece(50, 9, 1, 9), &region(2, 0, 0)), Less);

        let mut s = library_settings();
        s.suppress_out = true;
        // The vector after the sort: the repeat to take first is at the back.
        let sorted = |arrangement: [&Box<RepeatRegion>; 4]| {
            let mut ultra = Ultra::new(&s);
            ultra.out_repeats = arrangement.into_iter().cloned().collect();
            ultra.sort_repeat_regions();
            ultra.out_repeats.iter().map(|r| (r.sequence_start, r.repeat_period, r.repeat_length)).collect::<Vec<_>>()
        };
        let want = vec![(51, 2, 500), (50, 3, 90), (50, 2, 90), (50, 3, 20)];
        assert_eq!(sorted([&short, &long, &other_period, &later]), want);
        assert_eq!(sorted([&later, &other_period, &long, &short]), want);
    }

    fn library_settings() -> Settings {
        let mut s = Settings::new();
        s.run_without_reader = true;
        // The upstream example's "-p 25 -i 3 -d 3" loses "-p" as argv[0].
        s.max_insert = 3;
        s.max_delete = 3;
        s.assign_settings();
        s
    }

    // Expected output from upstream examples/library_example.cpp.
    #[test]
    fn find_repeats_in_string_matches_library_example() {
        let s = library_settings();
        let mut ultra = Ultra::new(&s);
        let mut find = |s: &str| -> Vec<String> {
            ultra
                .find_repeats_in_string(s)
                .iter()
                .map(|r| {
                    format!(
                        "{} {} {} {}",
                        r.sequence_start,
                        r.repeat_length,
                        r.repeat_period,
                        String::from_utf8(r.get_consensus()).unwrap()
                    )
                })
                .collect()
        };
        assert_eq!(find("aaaaaaaaaaaaaaaaaaaaaaaaaa"), ["0 26 1 A"]);
        assert_eq!(
            find("aggtaaggtaaggtaaggtaaggtaagcggtataacatacagatctgactactactactactactactactactac"),
            ["0 27 5 AGGTA", "47 29 3 ACT"]
        );
    }

    /// Strings of any length work: one much longer than the matrix buffer
    /// is analysed as one stream.
    #[test]
    fn find_repeats_in_string_takes_any_length() {
        let s = library_settings();
        let mut ultra = Ultra::new(&s);
        let n = 5 * s.matrix_buffer as usize;
        let mut text = "acgttgcaatgc".repeat(10);
        text.push_str(&"ca".repeat(n / 2));
        text.push_str(&"tgcatgacaagt".repeat(10));
        let found = ultra.find_repeats_in_string(&text);
        let ca: Vec<_> = found.iter().filter(|r| r.repeat_period == 2).collect();
        assert_eq!(ca.len(), 1, "{:?}", found.iter().map(|r| (r.sequence_start, r.repeat_length, r.repeat_period)).collect::<Vec<_>>());
        assert!(ca[0].repeat_length as usize >= n - 2 && ca[0].repeat_length as usize <= n + 4);
    }

    /// --min_length drops shorter repeats (the C++ never applied it).
    #[test]
    fn min_length_filters_repeats() {
        let mut s = library_settings();
        s.suppress_out = true;
        s.min_length = 10;
        let mut ultra = Ultra::new(&s);
        for (k, len) in [8u64, 10, 40].into_iter().enumerate() {
            let mut r = region(1, 1000 * k as u64, 0);
            r.repeat_period = 2;
            r.repeat_length = len;
            r.region_score = 100.0;
            ultra.out_repeats.push(r);
        }
        ultra.output_repeats(true).unwrap();
        assert_eq!(ultra.coverage(), 50);
    }

    /// Repeats from batches numbered 100,000,000 and up are written (the
    /// C++ 1.2 capped read ids there, so the final flush dropped them).
    #[test]
    fn repeats_from_late_windows_are_written() {
        let mut s = library_settings();
        s.suppress_out = true;
        let mut ultra = Ultra::new(&s);
        for (k, read_id) in [99_999_999u64, 100_000_000, 3_000_000_000].into_iter().enumerate() {
            let mut r = region(1, 1000 * k as u64, read_id);
            r.repeat_period = 2;
            r.repeat_length = 10;
            r.region_score = 100.0;
            ultra.out_repeats.push(r);
        }
        ultra.active_read_id = 3_000_000_000;
        // Streaming writes the first; the second waits because the repeat
        // after it is not final yet and might join it.
        ultra.output_repeats(false).unwrap();
        assert_eq!(ultra.coverage(), 10);
        // The flush writes the rest (the C++ wrote neither: their read ids
        // are not below its 100,000,000 cap).
        ultra.output_repeats(true).unwrap();
        assert_eq!(ultra.coverage(), 30);
        assert!(ultra.out_repeats.is_empty());
    }

    /// Counts the repeats and trailers written; fails every write after the
    /// first `ok` with an error of kind `fail`.
    struct Counter {
        repeats: std::sync::Arc<Mutex<(usize, usize)>>,
        ok: usize,
        fail: io::ErrorKind,
    }

    impl RepeatFileWriter for Counter {
        fn write_repeat(&mut self, _: &Settings, _: &RepeatRegion, _: &mut dyn Write) -> io::Result<()> {
            let mut n = self.repeats.lock().unwrap();
            if n.0 == self.ok {
                return Err(io::Error::new(self.fail, "test sink failed"));
            }
            n.0 += 1;
            Ok(())
        }
        fn end_writer(&mut self, _: &Settings, _: &mut dyn Write) -> io::Result<()> {
            self.repeats.lock().unwrap().1 += 1;
            Ok(())
        }
    }

    fn counted(ok: usize, fail: io::ErrorKind) -> (Ultra, std::sync::Arc<Mutex<(usize, usize)>>) {
        let mut ultra = Ultra::new(&library_settings());
        let n = std::sync::Arc::new(Mutex::new((0, 0)));
        ultra.writers = vec![Box::new(Counter { repeats: n.clone(), ok, fail })];
        ultra.outs.truncate(1);
        (ultra, n)
    }

    const TWO_REPEATS: &str =
        "aggtaaggtaaggtaaggtaaggtaagcggtataacatacagatctgactactactactactactactactactac";

    /// The repeats of find_repeats_in_string are written by a flush.
    #[test]
    fn a_flush_writes_repeats_from_find_repeats_in_string() {
        let (mut ultra, n) = counted(usize::MAX, io::ErrorKind::Other);
        let found = ultra.find_repeats_in_string(TWO_REPEATS);
        ultra.out_repeats.extend(found);
        ultra.output_repeats(true).unwrap();
        assert_eq!(*n.lock().unwrap(), (2, 1));
        assert!(ultra.out_repeats.is_empty());
        assert_eq!(ultra.coverage(), 27 + 29);
    }

    /// A writer's error comes back to the caller, for a closed pipe as for
    /// any other error. It used to end the process (status 141 or 255).
    #[test]
    fn write_errors_are_returned() {
        for kind in [io::ErrorKind::BrokenPipe, io::ErrorKind::Other] {
            let (mut ultra, n) = counted(1, kind);
            let found = ultra.find_repeats_in_string(TWO_REPEATS);
            ultra.out_repeats.extend(found);
            let e = ultra.output_repeats(true).unwrap_err();
            assert_eq!(e.kind(), kind);
            // One repeat was written; the writer was not ended.
            assert_eq!(*n.lock().unwrap(), (1, 0));
        }
    }
}
