//! Command-line settings (`cli.hpp` / `cli.cpp`).
//!
//! The C++ code configures a vendored CLI11 parser inside `Settings`. Here the
//! parser is a small hand-written one that reproduces the CLI11 2.3.2 behaviour
//! ULTRA depends on (see `parse_args`), because the observable quirks (a
//! repeated option throwing "At Most 1 required", `--acgt` swallowing every
//! following non-option argument, float "flags", conversion through
//! `strtoll`/`strtold`, alias options being independent) are simpler to mirror
//! exactly than to coax out of clap. `Settings` stays plain data.

use std::io::Write;

use crate::error::UltraError;
use crate::umodel::UModel;

use crate::sequence_stream::{
    stream_cold_start, stream_keep_columns, stream_min_buffer, stream_segment_budget,
};

/// The version this program reports in `--help` and in JSON output. It is
/// the version of the crate, set in `Cargo.toml`.
pub const ULTRA_VERSION_STRING: &str = env!("CARGO_PKG_VERSION");

/// Text CLI11 prints at the top of `--help` (the `CLI::App` description).
pub const ULTRA_BANNER: &str = concat!(
    "\n",
    "=================================================\n",
    "(U)ltra (L)ocates (T)andemly (R)epetitive (A)reas\n",
    "     Daniel R. Olson and Travis J. Wheeler\n",
    "                 Version ",
    env!("CARGO_PKG_VERSION"),
    "\n",
    "     Use '--cite' for citation instructions\n",
    "=================================================\n",
);

const CITE_TEXT: &str = "BibTeX: \n\
@article{10.1093/bioadv/vbae149,\n\
\x20   author = {Olson, Daniel R and Wheeler, Travis J},\n\
\x20   title = {ULTRA-effective labeling of tandem repeats in genomic sequence},\n\
\x20   journal = {Bioinformatics Advances},\n\
\x20   volume = {4},\n\
\x20   number = {1},\n\
\x20   pages = {vbae149},\n\
\x20   year = {2024},\n\
\x20   month = {10},\n\
\x20   issn = {2635-0041},\n\
\x20   doi = {10.1093/bioadv/vbae149},\n\
\x20   url = {https://doi.org/10.1093/bioadv/vbae149},\n\
\x20   eprint = {https://academic.oup.com/bioinformaticsadvances/article-pdf/4/1/vbae149/60779841/vbae149.pdf},\n\
}\n";

const HELP_BODY: &str = r####"Usage: {PROG} [OPTIONS] [input_file]

Positionals:
  input_file TEXT             DNA FASTA input file

Options:
  -h,--help                   Print this help message and exit
  --version                   Display program version information and exit


Output:
  -o,--out TEXT               Output file path
  --disable_streaming_out     Disables streaming output; no output will be created until all analysis has been completed
  -c,--show_counts            Output #copies, #substitutions, #insertions, #deletions
  --pval                      Add p-values to TSV and JSON output
  --pval_loc FLOAT            The exponential location used for converting scores to p-values.
  --pval_scale FLOAT          The exponential scale used for converting scores to p-values
  --tsv                       Use TSV output format
  --json                      Use JSON output format
  --bed                       Use BED output format
  --bpaf                      Use BPAF output format: each repeat aligned to its consensus (requires --out)
  --max_consensus INT [1000000] 
                              The maximum length of consensus pattern to include in output
  --show_seq                  Output repetitive region
  --show_delta                Show positional score deltas in JSON output
  --show_trace                Show Viterbi trace in JSON output
  --show_logo                 Show logo numbers in JSON output
  --hs,--hide_settings        Do not output settings
  --suppress                  Do not output BED or JSON annotation
  --disable_summary           Disable summary statistics
  --fdr                       Estimate the False Discovery rate (runtime will be twice as long)


Masking:
  --mask TEXT                 File path to save a masked FASTA
  --nmask                     Use n masking instead of case masking


System:
  -t,--threads INT [1]        Number of threads to use. Each sequence is cut into windows that the threads analyze in parallel and join where their paths meet (see --stream_stats). Lowered when fewer threads are predicted to be as fast for the input; see --force_threads
  --force_threads             Use all --threads even when fewer would be as fast for this input (by default the count is lowered to the fewest within 1% of the speed of all of them)
  --matrix_buffer INT         Columns of the model matrix (sequence positions) each thread keeps in memory while the best path is still unsettled; inside repeats longer than that, ULTRA commits to the best path so far (a forced commit). A memory setting, not the length of the windows threads split a sequence into. Default: 2 x the smallest buffer the model allows (it grows with -p, -i and -d), at least 20000 columns, and at most what the range of the scores allows with these settings (--mem shows the value and the memory). Memory grows with it, speed does not. It can change results only at forced commits (see --stream_stats)
  --stream_stats              Print diagnostics to stderr: forced commits (where --matrix_buffer may change results) and, with threads, the length of the windows and how their boundaries were joined
  --mem                       Print the estimated memory use of these settings and exit (give the input file too, so that --threads is planned as in the real run). Every run prints the same estimate to stderr


Filter:
  -s,--score FLOAT [-100.0]   Minimum reportable repeat score
  --min_length UINT [10]      Minimum reportable repeat length
  --min_unit UINT [2]         Minimum reportable number of repeat units


Parameter Tuning:
  --tune                      Tune parameters using a small search grid before running (see README)
  --tune_medium               Tune parameters before running (see README)
  --tune_large                Tune parameters using a larger search grid before running (see README)
  --tune_file TEXT            Use custom parameter search during tuning (see README)
  --tune_indel                Enable indels while tuning
  --tune_fdr FLOAT [0.05]     FDR to be tuned against (see README)
  --tune_only                 Tune parameters and don't run (see README)


Model:
  -p,--period UINT [100]      Maximum detectable repeat period (at most 45991 with the other settings at their defaults)
  -i,--inserts UINT [10]      Maximum number of insertion states
  -d,--deletes UINT [10]      Maximum number of deletion states


Probabilities:
  --at FLOAT [0.5]            Expected AT content
  --acgt FLOAT x 4            Expected frequency of A C G T
  -m,--match FLOAT [0.7]      Expected conservation in repeats
  --decay FLOAT [0.85]        Decay penalty applied to repetitive states
  --nr FLOAT [0.01]           Probability of a repeat starting
  --rn FLOAT [0.05]           Probability of a repeat stopping
  --ri FLOAT [0.02]           Probability of an insertion occurring
  --rd FLOAT [0.02]           Probability of a deletion occurring
  --ii FLOAT [0.02]           Probability of consecutive insertions occurring
  --dd FLOAT [0.02]           Probability of consecutive deletions occurring


Splitting and Naming:
  --no_split                  Do not perform repeat splitting
  --max_split INT [10]        The maximum repeat period to perform repeat splitting
  --split_threshold FLOAT [3.5] 
                              Split threshold value
  --split_depth UINT [5]      Number of repeat units to use in repeat splitting
  --min_split_window UINT [15] 
                              Minimum repeat split window size

For additional information see README
Supported by: NIH NIGMS P20GM103546 and NIH NHGRI U24HG010136

"####;

/// The default `--matrix_buffer` (the matrix columns a `SequenceStream`
/// keeps): `STREAM_DEFAULT_BUFFER_MINIMUMS` times the smallest buffer `-p`,
/// `-i` and `-d` allow (`stream_min_buffer`), and at least
/// `STREAM_DEFAULT_MIN_BUFFER` columns.
/// - It changes results only through forced commits. With cuts inside indels
///   (`SequenceStream` case 2) the smallest buffer left none on 383 Mb of
///   human chromosomes at -p 100, chrX at -p 500 and two centromeric arrays
///   at -p 1000. Since the paths of a homopolymer are kept too
///   (`SequenceStream` case 2), none was left on synthetic arrays of up to
///   3 Mb either.
/// - Each commit has a fixed cost: at the smallest buffer runs took 2.5%
///   (-p 100) to 6% (-p 1000) longer than at 4 times it, at twice it 0.5%.
/// - Below about -p 400 a column costs little (under 64 MB per thread for
///   `STREAM_DEFAULT_MIN_BUFFER` of them): the floor gives such runs more
///   room. More columns did not make small -p faster (-p 10: 131072 columns
///   as fast as 20000).
pub const STREAM_DEFAULT_BUFFER_MINIMUMS: u64 = 2;
pub const STREAM_DEFAULT_MIN_BUFFER: i64 = 20000;

/// With threads (see `StreamScheduler`): the reader's windows are at most
/// `STREAM_READ_WINDOW` symbols (at least `STREAM_MIN_READ_WINDOW`), and a
/// chunk is about `STREAM_WINDOWS_PER_CHUNK` of them, so that chunk lengths
/// can be chosen finely, and at least `STREAM_MIN_CHUNK_WINDOWS`; without a
/// plan, a chunk is about `STREAM_CHUNK_CELLS` model cells of work (2.2 Mb
/// at -p 100) at most.
pub const STREAM_READ_WINDOW: u64 = 32768;
pub const STREAM_MIN_READ_WINDOW: u64 = 8192;
pub const STREAM_WINDOWS_PER_CHUNK: u64 = 8;
pub const STREAM_MIN_CHUNK_WINDOWS: u64 = 2;
pub const STREAM_CHUNK_CELLS: f64 = 4.4e9;

// Planning (Settings::plan_threads): the input is big enough for every
// thread once it has this many work units per thread; a thread is worth
// using if it makes the predicted time at least PLAN_MIN_GAIN shorter;
// stream chunk lengths tried shrink by PLAN_CHUNK_STEP; predicted times
// closer than PLAN_TIE (relative) are a tie.
const PLAN_UNITS_PER_THREAD: f64 = 50.0;
const PLAN_MIN_GAIN: f64 = 0.01;
const PLAN_CHUNK_STEP: f64 = 0.85;
const PLAN_TIE: f64 = 1e-9;
// Thread counts tried: every one up to PLAN_EVERY_THREADS, then 10% apart.
const PLAN_EVERY_THREADS: usize = 64;
const PLAN_THREAD_STEP: f64 = 1.1;

/// The thread counts `Settings::plan_threads` tries for `-t asked`, in
/// increasing order, ending with `asked`.
fn plan_thread_counts(asked: usize) -> Vec<usize> {
    let mut counts = Vec::new();
    let mut t = 1;
    while t <= asked {
        counts.push(t);
        t = if t < PLAN_EVERY_THREADS { t + 1 } else { (t + 1).max((t as f64 * PLAN_THREAD_STEP).ceil() as usize) };
    }
    if counts.last() != Some(&asked) {
        counts.push(asked);
    }
    counts
}

/// PLAN_MIN_GAIN in percent, for messages.
fn plan_gain_percent() -> String {
    format!("{}", (PLAN_MIN_GAIN * 100.0).round() as i64)
}

/// Which limit set the default `--matrix_buffer`: a multiple of the
/// smallest, the floor, or the largest these settings allow (`Scores`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BufferLimit {
    Minimum,
    Floor,
    Scores,
}

/// All ULTRA settings. Field names, types and defaults follow the C++ struct.
#[derive(Clone, Debug)]
pub struct Settings {
    pub args: String,

    pub cite: bool,

    pub in_file: String,
    /// Use every thread asked for, even when fewer would be as fast (see
    /// `plan_threads`).
    pub force_threads: bool,
    /// `--threads` as given (`plan_threads` may lower it).
    pub threads_requested: i32,
    /// Symbols per chunk of a sequence with threads, from `plan_threads` (0:
    /// not planned, see `stream_chunk_windows`).
    pub stream_chunk: u64,

    pub out_file: String,
    pub pval: bool,
    pub disable_summary: bool,
    pub disable_streaming_out: bool,
    pub p_value_loc: f32,
    pub p_value_scale: f32,
    pub p_value_freq: f32,
    pub estimate_fdr: bool,

    pub max_consensus_period: i32,
    pub ultra_out: bool,
    pub bed_out: bool,
    pub json_out: bool,
    /// BPAF alignment output (not in upstream ULTRA, and not in the settings block).
    pub bpaf_out: bool,

    pub show_counts: bool,
    pub show_seq: bool,
    pub show_deltas: bool,
    pub show_trace: bool,
    pub show_logo_nums: bool,
    pub hide_settings: bool,
    pub suppress_out: bool,

    pub produce_mask: bool,
    pub mask_file: String,
    pub mask_with_n: bool,

    pub threads: i32,
    /// The columns a `SequenceStream` keeps (`--matrix_buffer`; -1 until
    /// set).
    pub matrix_buffer: i64,
    /// `-r`/`--read_all`: ignored since ULTRA 1.4.
    pub deprecated_read_all: bool,
    /// Print what the streams did to stderr.
    pub stream_stats: bool,
    /// The most bytes of kept paths a `SequenceStream` may hold before it
    /// forces a commit, in place of `stream_segment_budget`. Not an option:
    /// for tests, which cannot reach the real budget (at least 256 MB) with a
    /// small input. `None` keeps the real one.
    pub segment_budget: Option<usize>,
    pub show_memory: bool,

    pub min_score: f32,
    pub min_length: u64,
    pub min_units: u64,

    pub tune_fdr: f64,
    pub tune: bool,
    pub tune_medium: bool,
    pub tune_large: bool,
    pub tune_only: bool,
    pub tune_indels: bool,
    pub tune_param_path: String,

    pub max_period: u64,
    pub max_insert: u64,
    pub max_delete: u64,

    pub a_freq: f32,
    pub c_freq: f32,
    pub g_freq: f32,
    pub t_freq: f32,
    pub acgt: Vec<f32>,
    pub at: f32,
    pub match_probability: f32,

    pub period_decay: f32,
    pub transition_nr: f32,
    pub transition_rn: f32,
    pub transition_ri: f32,
    pub transition_rd: f32,
    pub transition_ii: f32,
    pub transition_dd: f32,

    pub no_split: bool,
    pub max_split: i32,
    pub split_threshold: f32,
    pub split_depth: u64,
    pub min_split_window: u64,
    pub max_namable_period: u64,
    pub max_highfi_naming: u64,

    pub run_without_reader: bool,

    /// Set by `set_multi_option`: when an option is given more than once the
    /// last occurrence wins instead of raising an error (CLI11 `TakeLast`).
    /// Stands in for the parser state the C++ struct keeps inside `CLI::App`.
    pub multi_option: bool,
}

impl Default for Settings {
    fn default() -> Self {
        // Unsuffixed C++ literals assigned to float are doubles narrowed to float.
        Settings {
            args: String::new(),
            cite: false,
            in_file: String::new(),
            force_threads: false,
            threads_requested: 1,
            stream_chunk: 0,
            out_file: String::new(),
            pval: false,
            disable_summary: false,
            disable_streaming_out: false,
            p_value_loc: 4.27294921875_f64 as f32,
            p_value_scale: 1.8913602828979492_f64 as f32,
            p_value_freq: 0.000330256_f64 as f32,
            estimate_fdr: false,
            max_consensus_period: 1000000,
            ultra_out: false,
            bed_out: false,
            json_out: false,
            bpaf_out: false,
            show_counts: false,
            show_seq: false,
            show_deltas: false,
            show_trace: false,
            show_logo_nums: false,
            hide_settings: false,
            suppress_out: false,
            produce_mask: false,
            mask_file: String::new(),
            mask_with_n: false,
            threads: 1,
            matrix_buffer: -1,
            deprecated_read_all: false,
            stream_stats: false,
            segment_budget: None,
            show_memory: false,
            min_score: -100.0_f64 as f32,
            min_length: 10,
            min_units: 2,
            tune_fdr: 0.05,
            tune: false,
            tune_medium: false,
            tune_large: false,
            tune_only: false,
            tune_indels: false,
            tune_param_path: String::new(),
            max_period: 100,
            max_insert: 10,
            max_delete: 10,
            a_freq: 0.25_f64 as f32,
            c_freq: 0.25_f64 as f32,
            g_freq: 0.25_f64 as f32,
            t_freq: 0.25_f64 as f32,
            acgt: Vec::new(),
            at: 0.5_f64 as f32,
            match_probability: 0.7_f64 as f32,
            period_decay: 0.85_f64 as f32,
            transition_nr: 0.01_f64 as f32,
            transition_rn: 0.05_f64 as f32,
            transition_ri: 0.02_f64 as f32,
            transition_rd: 0.02_f64 as f32,
            transition_ii: 0.02_f64 as f32,
            transition_dd: 0.02_f64 as f32,
            no_split: false,
            max_split: 10,
            split_threshold: 3.5_f64 as f32,
            split_depth: 5,
            min_split_window: 15,
            max_namable_period: 50,
            max_highfi_naming: 20,
            run_without_reader: false,
            multi_option: false,
        }
    }
}

/// Exit status for a rejected command line or tune file.
pub const USAGE_ERROR_CODE: i32 = 2;

/// Why `try_parse_input` stopped before returning a pass/fail verdict. Each
/// variant is a place where the C++ either calls `exit` or lets a CLI11
/// exception escape to `main`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CliExit {
    /// `--help`: print the text to stdout, exit 0.
    Help(String),
    /// Unrecognised argument: print "Unrecognized flag or argument: <msg>" to
    /// stderr, exit [`USAGE_ERROR_CODE`].
    Extras(String),
    /// `--cite`: print the BibTeX entry to stdout, exit 0.
    Cite,
    /// `--version`: print the version to stdout, exit 0.
    Version,
    /// A CLI11 conversion/mismatch error (`CLI::ParseError`): print the
    /// message to stderr, exit [`USAGE_ERROR_CODE`].
    Exception(String),
}

// ---------------------------------------------------------------------------
// Value conversion (CLI11 `lexical_cast`)
// ---------------------------------------------------------------------------

/// C `isspace` in the "C" locale.
fn c_isspace(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// Result of `strtoull`/`strtoll` with base 0: value, bytes consumed (0 if no
/// digits), and whether the magnitude overflowed 64 bits.
fn strto_base0(s: &[u8]) -> (u64, bool, usize, bool) {
    let mut i = 0;
    while i < s.len() && c_isspace(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut radix = 10u32;
    if i + 2 < s.len()
        && s[i] == b'0'
        && (s[i + 1] == b'x' || s[i + 1] == b'X')
        && (s[i + 2] as char).is_ascii_hexdigit()
    {
        radix = 16;
        i += 2;
    } else if i < s.len() && s[i] == b'0' {
        radix = 8;
    }
    let start = i;
    let mut mag: u128 = 0;
    let mut overflow = false;
    while i < s.len() {
        let d = match (s[i] as char).to_digit(radix) {
            Some(d) => d,
            None => break,
        };
        if !overflow {
            mag = mag * radix as u128 + d as u128;
            if mag > u64::MAX as u128 {
                overflow = true;
            }
        }
        i += 1;
    }
    if i == start {
        // No digits: glibc consumes nothing (a lone "0x" is handled above as "0").
        return (0, neg, 0, false);
    }
    (if overflow { u64::MAX } else { mag as u64 }, neg, i, overflow)
}

/// CLI11 integral conversion for unsigned 64-bit targets.
fn lex_u64(s: &str) -> Option<u64> {
    let b = s.as_bytes();
    if b.is_empty() || b[0] == b'-' {
        return None;
    }
    let (mag, neg, used, overflow) = strto_base0(b);
    if overflow {
        return None; // ERANGE
    }
    if used == b.len() {
        // strtoull negates modulo 2^64 (reachable via leading whitespace, e.g. " -5").
        return Some(if neg { mag.wrapping_neg() } else { mag });
    }
    None
}

/// `strtoll` result, or None on ERANGE / no conversion.
fn strtoll_full(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    let (mag, neg, used, overflow) = strto_base0(b);
    if overflow || used != b.len() {
        return None;
    }
    if neg {
        if mag > (i64::MAX as u64) + 1 {
            None
        } else {
            Some((mag as i64).wrapping_neg())
        }
    } else if mag > i64::MAX as u64 {
        None
    } else {
        Some(mag as i64)
    }
}

/// CLI11 integral conversion for signed targets (`"true"` becomes 1).
fn lex_i64(s: &str) -> Option<i64> {
    if s.is_empty() {
        return None;
    }
    if let Some(v) = strtoll_full(s) {
        return Some(v);
    }
    if s == "true" {
        return Some(1);
    }
    None
}

fn lex_i32(s: &str) -> Option<i32> {
    if s.is_empty() {
        return None;
    }
    match strtoll_full(s) {
        Some(v) => {
            if v == v as i32 as i64 {
                Some(v as i32)
            } else if s == "true" {
                Some(1)
            } else {
                None
            }
        }
        None => {
            if s == "true" {
                Some(1)
            } else {
                None
            }
        }
    }
}

/// Parse a hexadecimal floating literal body (after the sign), as accepted by `strtod`.
fn parse_hex_float(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    if b.len() < 3 || b[0] != b'0' || (b[1] != b'x' && b[1] != b'X') {
        return None;
    }
    let mut i = 2;
    let mut mant: f64 = 0.0;
    let mut digits = 0;
    let mut exp: i32 = 0;
    while i < b.len() && (b[i] as char).is_ascii_hexdigit() {
        mant = mant * 16.0 + (b[i] as char).to_digit(16).unwrap() as f64;
        digits += 1;
        i += 1;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && (b[i] as char).is_ascii_hexdigit() {
            mant = mant * 16.0 + (b[i] as char).to_digit(16).unwrap() as f64;
            exp -= 4;
            digits += 1;
            i += 1;
        }
    }
    if digits == 0 {
        return None;
    }
    if i < b.len() && (b[i] == b'p' || b[i] == b'P') {
        let mut j = i + 1;
        let mut eneg = false;
        if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
            eneg = b[j] == b'-';
            j += 1;
        }
        let st = j;
        let mut e: i32 = 0;
        while j < b.len() && b[j].is_ascii_digit() {
            e = e.saturating_mul(10).saturating_add((b[j] - b'0') as i32);
            j += 1;
        }
        if j == st {
            return None;
        }
        exp = exp.saturating_add(if eneg { -e } else { e });
        i = j;
    }
    if i != b.len() {
        return None;
    }
    Some(mant * 2f64.powi(exp))
}

/// Strip what `strtod` tolerates before the number (leading whitespace) and split the sign.
fn float_prefix(s: &str) -> Option<(bool, &str)> {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && c_isspace(b[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let rest = &s[i..];
    if rest.is_empty() {
        None
    } else {
        Some((neg, rest))
    }
}

/// CLI11 float conversion (`strtold`, then narrowing to `f32`).
fn lex_f32(s: &str) -> Option<f32> {
    if s.is_empty() {
        return None;
    }
    let (neg, rest) = float_prefix(s)?;
    let v = if rest.len() > 1 && rest.as_bytes()[0] == b'0' && (rest.as_bytes()[1] | 0x20) == b'x' {
        parse_hex_float(rest)? as f32
    } else if rest.as_bytes()[0] == b'+' || rest.as_bytes()[0] == b'-' {
        return None;
    } else {
        rest.parse::<f32>().ok()?
    };
    Some(if neg { -v } else { v })
}

/// CLI11 float conversion for `double` targets.
fn lex_f64(s: &str) -> Option<f64> {
    if s.is_empty() {
        return None;
    }
    let (neg, rest) = float_prefix(s)?;
    let v = if rest.len() > 1 && rest.as_bytes()[0] == b'0' && (rest.as_bytes()[1] | 0x20) == b'x' {
        parse_hex_float(rest)?
    } else if rest.as_bytes()[0] == b'+' || rest.as_bytes()[0] == b'-' {
        return None;
    } else {
        rest.parse::<f64>().ok()?
    };
    Some(if neg { -v } else { v })
}

/// CLI11 `to_flag_value`; `Err(false)` is std::invalid_argument, `Err(true)` is std::out_of_range.
fn to_flag_value(val: &str) -> Result<i64, bool> {
    if val == "true" {
        return Ok(1);
    }
    if val == "false" {
        return Ok(-1);
    }
    let low = val.to_ascii_lowercase();
    let lb = low.as_bytes();
    if lb.len() == 1 {
        return match lb[0] {
            c @ b'1'..=b'9' => Ok((c - b'0') as i64),
            b'0' | b'f' | b'n' | b'-' => Ok(-1),
            b't' | b'y' | b'+' => Ok(1),
            _ => Err(false),
        };
    }
    match low.as_str() {
        "true" | "on" | "yes" | "enable" => Ok(1),
        "false" | "off" | "no" | "disable" => Ok(-1),
        _ => {
            // std::stoll: skip whitespace, sign, decimal digits, ignore the rest.
            let mut i = 0;
            while i < lb.len() && c_isspace(lb[i]) {
                i += 1;
            }
            let mut neg = false;
            if i < lb.len() && (lb[i] == b'+' || lb[i] == b'-') {
                neg = lb[i] == b'-';
                i += 1;
            }
            let st = i;
            let mut mag: u128 = 0;
            while i < lb.len() && lb[i].is_ascii_digit() {
                mag = (mag * 10 + (lb[i] - b'0') as u128).min(u128::from(u64::MAX) * 4);
                i += 1;
            }
            if i == st {
                return Err(false);
            }
            if neg {
                if mag > (i64::MAX as u128) + 1 {
                    Err(true)
                } else {
                    Ok(-(mag as i128) as i64)
                }
            } else if mag > i64::MAX as u128 {
                Err(true)
            } else {
                Ok(mag as i64)
            }
        }
    }
}

/// CLI11 boolean conversion.
fn lex_bool(s: &str) -> Option<bool> {
    match to_flag_value(s) {
        Ok(v) => Some(v > 0),
        Err(false) => None,
        Err(true) => Some(!s.starts_with('-')),
    }
}

/// Types an option can be converted to, with CLI11's empty-string rule
/// (an empty argument assigns the type's zero value).
trait Lex: Default {
    fn lex(s: &str) -> Option<Self>;
}
impl Lex for i32 {
    fn lex(s: &str) -> Option<Self> {
        lex_i32(s)
    }
}
impl Lex for i64 {
    fn lex(s: &str) -> Option<Self> {
        lex_i64(s)
    }
}
impl Lex for u64 {
    fn lex(s: &str) -> Option<Self> {
        lex_u64(s)
    }
}
impl Lex for f32 {
    fn lex(s: &str) -> Option<Self> {
        lex_f32(s)
    }
}
impl Lex for f64 {
    fn lex(s: &str) -> Option<Self> {
        lex_f64(s)
    }
}
impl Lex for String {
    fn lex(s: &str) -> Option<Self> {
        Some(s.to_string())
    }
}

fn lex_assign<T: Lex>(s: &str) -> Option<T> {
    if s.is_empty() {
        Some(T::default())
    } else {
        T::lex(s)
    }
}

// ---------------------------------------------------------------------------
// Option table (registration order of `prepare_settings`)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Help,
    Positional,
    /// Takes no value; boolean target.
    Flag,
    /// `--version`.
    Version,
    /// Takes exactly one value.
    Value,
    /// `--acgt`: one or more values, exactly 4 expected.
    Multi4,
}

struct OptDef {
    shorts: &'static [u8],
    longs: &'static [&'static str],
    kind: Kind,
    /// CLI11 group "" (alias options): their name is empty in error messages.
    hidden: bool,
    type_name: &'static str,
    set: fn(&mut Settings, &[String]) -> bool,
}

impl OptDef {
    /// CLI11 `Option::get_name()` as used in error messages.
    fn name(&self) -> String {
        if self.hidden {
            String::new()
        } else if let Some(l) = self.longs.first() {
            format!("--{}", l)
        } else if let Some(s) = self.shorts.first() {
            format!("-{}", *s as char)
        } else {
            "input_file".to_string()
        }
    }
}

macro_rules! flag {
    ($s:expr, $l:expr, $hid:expr, $f:ident) => {
        OptDef {
            shorts: $s,
            longs: $l,
            kind: Kind::Flag,
            hidden: $hid,
            type_name: "",
            set: |st, r| match lex_bool(&r[0]) {
                Some(v) => {
                    st.$f = v;
                    true
                }
                None => false,
            },
        }
    };
}
macro_rules! val {
    ($s:expr, $l:expr, $hid:expr, $f:ident, $ty:ty, $tn:expr) => {
        OptDef {
            shorts: $s,
            longs: $l,
            kind: Kind::Value,
            hidden: $hid,
            type_name: $tn,
            set: |st, r| match lex_assign::<$ty>(&r[0]) {
                Some(v) => {
                    st.$f = v;
                    true
                }
                None => false,
            },
        }
    };
}

fn option_table() -> Vec<OptDef> {
    vec![
        OptDef {
            shorts: b"h",
            longs: &["help"],
            kind: Kind::Help,
            hidden: false,
            type_name: "",
            set: |_, _| true,
        },
        OptDef {
            shorts: b"",
            longs: &["version"],
            kind: Kind::Version,
            hidden: false,
            type_name: "",
            set: |_, _| true,
        },
        // Input
        OptDef {
            shorts: b"",
            longs: &[],
            kind: Kind::Positional,
            hidden: false,
            type_name: "TEXT",
            set: |st, r| {
                st.in_file = r[0].clone();
                true
            },
        },
        // Deprecated, ignored (try_parse_input warns)
        flag!(b"r", &["read_all", "readall"], true, deprecated_read_all),
        // Output
        val!(b"o", &["out"], false, out_file, String, "TEXT"),
        flag!(b"", &["disable_streaming_out"], false, disable_streaming_out),
        flag!(b"c", &["show_counts"], false, show_counts),
        flag!(b"", &["pval"], false, pval),
        val!(b"", &["pval_loc"], false, p_value_loc, f32, "FLOAT"),
        val!(b"", &["pval_scale"], false, p_value_scale, f32, "FLOAT"),
        flag!(b"", &["tsv"], false, ultra_out),
        flag!(b"", &["json"], false, json_out),
        flag!(b"", &["bed"], false, bed_out),
        flag!(b"", &["bpaf"], false, bpaf_out),
        val!(b"", &["max_consensus"], false, max_consensus_period, i32, "INT"),
        flag!(b"", &["show_seq"], false, show_seq),
        flag!(b"", &["show_delta"], false, show_deltas),
        flag!(b"", &["showdelta"], true, show_deltas),
        flag!(b"", &["show_trace"], false, show_trace),
        flag!(b"", &["showtrace"], true, show_trace),
        flag!(b"", &["show_logo"], false, show_logo_nums),
        flag!(b"", &["showlogo"], true, show_logo_nums),
        flag!(b"", &["hs", "hide_settings"], false, hide_settings),
        flag!(b"", &["hidesettings"], true, hide_settings),
        flag!(b"", &["suppress"], false, suppress_out),
        flag!(b"", &["disable_summary"], false, disable_summary),
        flag!(b"", &["fdr"], false, estimate_fdr),
        // Masking
        val!(b"", &["mask"], false, mask_file, String, "TEXT"),
        flag!(b"", &["nmask"], false, mask_with_n),
        // System
        val!(b"t", &["threads"], false, threads, i32, "INT"),
        flag!(b"", &["force_threads"], false, force_threads),
        val!(b"", &["matrix_buffer"], false, matrix_buffer, i64, "INT"),
        flag!(b"", &["stream_stats"], false, stream_stats),
        flag!(b"", &["mem"], false, show_memory),
        // Filter
        val!(b"s", &["score"], false, min_score, f32, "FLOAT"),
        val!(b"", &["min_length"], false, min_length, u64, "UINT"),
        val!(b"", &["minlen"], true, min_length, u64, "UINT"),
        val!(b"", &["min_unit"], false, min_units, u64, "UINT"),
        val!(b"", &["minunit"], true, min_units, u64, "UINT"),
        // Tune
        flag!(b"", &["tune"], false, tune),
        flag!(b"", &["tune_medium"], false, tune_medium),
        flag!(b"", &["tune_large"], false, tune_large),
        val!(b"", &["tune_file"], false, tune_param_path, String, "TEXT"),
        flag!(b"", &["tune_indel"], false, tune_indels),
        flag!(b"", &["tune_indels"], true, tune_indels),
        val!(b"", &["tune_fdr"], false, tune_fdr, f64, "FLOAT"),
        flag!(b"", &["tune_only"], false, tune_only),
        // Model
        val!(b"p", &["period"], false, max_period, u64, "UINT"),
        val!(b"i", &["inserts"], false, max_insert, u64, "UINT"),
        val!(b"d", &["deletes"], false, max_delete, u64, "UINT"),
        // Probabilities
        val!(b"", &["at"], false, at, f32, "FLOAT"),
        OptDef {
            shorts: b"",
            longs: &["acgt"],
            kind: Kind::Multi4,
            hidden: false,
            type_name: "FLOAT",
            set: |st, r| {
                let mut v = Vec::new();
                if !(r.len() == 1 && r[0] == "{}") {
                    for e in r {
                        match lex_assign::<f32>(e) {
                            Some(x) => v.push(x),
                            None => return false,
                        }
                    }
                }
                st.acgt = v;
                true
            },
        },
        val!(b"m", &["match"], false, match_probability, f32, "FLOAT"),
        val!(b"", &["decay"], false, period_decay, f32, "FLOAT"),
        val!(b"", &["nr"], false, transition_nr, f32, "FLOAT"),
        val!(b"", &["rn"], false, transition_rn, f32, "FLOAT"),
        val!(b"", &["ri"], false, transition_ri, f32, "FLOAT"),
        val!(b"", &["rd"], false, transition_rd, f32, "FLOAT"),
        val!(b"", &["ii"], false, transition_ii, f32, "FLOAT"),
        val!(b"", &["dd"], false, transition_dd, f32, "FLOAT"),
        // Splitting
        flag!(b"", &["no_split"], false, no_split),
        flag!(b"", &["nosplit"], true, no_split),
        val!(b"", &["max_split"], false, max_split, i32, "INT"),
        val!(b"", &["maxsplit"], true, max_split, i32, "INT"),
        val!(b"", &["split_threshold"], false, split_threshold, f32, "FLOAT"),
        val!(b"", &["splitval"], true, split_threshold, f32, "FLOAT"),
        val!(b"", &["split_depth"], false, split_depth, u64, "UINT"),
        val!(b"", &["splitdepth"], true, split_depth, u64, "UINT"),
        val!(b"", &["min_split_window"], false, min_split_window, u64, "UINT"),
        val!(b"", &["minsplitwin"], true, min_split_window, u64, "UINT"),
        flag!(b"", &["cite"], true, cite),
    ]
}

/// CLI11 `valid_first_char`.
fn valid_first_char(c: u8) -> bool {
    c != b'-' && c != b'!' && c != b' ' && c != b'\n'
}

enum Cls<'a> {
    Mark,
    /// `--name` or `--name=value`
    Long(&'a str, &'a str),
    /// `-n` plus the rest of the argument
    Short(u8, &'a str),
    None,
}

/// CLI11 `_recognize`. Digits after a single dash never name an option (no
/// option here has a digit short name), so `-5` is a positional value.
fn classify(s: &str) -> Cls<'_> {
    let b = s.as_bytes();
    if s == "--" {
        return Cls::Mark;
    }
    if b.len() > 2 && &b[..2] == b"--" && valid_first_char(b[2]) {
        return match s.find('=') {
            Some(loc) => Cls::Long(&s[2..loc], &s[loc + 1..]),
            None => Cls::Long(&s[2..], ""),
        };
    }
    if b.len() > 1 && b[0] == b'-' && valid_first_char(b[1]) {
        if b[1].is_ascii_digit() {
            return Cls::None;
        }
        // Non-ASCII second byte cannot match any option; keep the raw remainder lossless.
        let rest = s.get(2..).unwrap_or("");
        return Cls::Short(b[1], rest);
    }
    Cls::None
}

/// Parse `argv` (program name first) into `settings`, mirroring CLI11's
/// `App::parse` for the option set above. Errors are returned as `CliExit`.
fn parse_args(settings: &mut Settings, argv: &[String]) -> Result<(), CliExit> {
    let defs = option_table();
    let multi = settings.multi_option;
    let mut results: Vec<Vec<String>> = vec![Vec::new(); defs.len()];
    // Arguments CLI11 could not place; the flag marks a "--" separator.
    let mut missing: Vec<(bool, String)> = Vec::new();

    let find = |long: bool, name: &str| -> Option<usize> {
        defs.iter().position(|o| {
            if long {
                o.longs.iter().any(|l| *l == name)
            } else {
                name.len() == 1 && o.shorts.contains(&name.as_bytes()[0])
            }
        })
    };

    let args: &[String] = if argv.is_empty() { &[] } else { &argv[1..] };
    let mut i = 0;
    let mut positional_only = false;
    while i < args.len() {
        let current = &args[i];
        i += 1;
        let cls = if positional_only { Cls::None } else { classify(current) };
        let (idx, value) = match cls {
            Cls::Mark => {
                positional_only = true;
                missing.push((true, "--".to_string()));
                continue;
            }
            Cls::None => {
                // Positional: the first free positional option takes it, otherwise it is extra.
                match defs.iter().position(|o| o.kind == Kind::Positional) {
                    Some(p) if results[p].is_empty() => results[p].push(current.clone()),
                    _ => missing.push((false, current.clone())),
                }
                continue;
            }
            Cls::Long(name, value) => match find(true, name) {
                Some(p) => (p, value),
                None => {
                    missing.push((false, current.clone()));
                    continue;
                }
            },
            Cls::Short(name, _rest) => {
                let key = [name];
                match std::str::from_utf8(&key).ok().and_then(|n| find(false, n)) {
                    // `rest` is never non-empty for a matching short option: the
                    // argument preprocessor rejects `-xyz` before parsing.
                    Some(p) => (p, ""),
                    None => {
                        missing.push((false, current.clone()));
                        continue;
                    }
                }
            }
        };
        let def = &defs[idx];
        match def.kind {
            Kind::Help | Kind::Version | Kind::Flag => {
                // get_flag_value: an empty value means "true".
                results[idx].push(if value.is_empty() {
                    "true".to_string()
                } else {
                    value.to_string()
                });
            }
            Kind::Value | Kind::Multi4 => {
                let mut collected = 0;
                if !value.is_empty() {
                    results[idx].push(value.to_string());
                    collected += 1;
                }
                // The minimum (one value) is taken from the next argument; upstream takes it
                // whatever it looks like (`-o --json` wrote a file named `--json`), here
                // another option is not a value.
                let is_option = |a: &str| match classify(a) {
                    Cls::Long(name, _) => find(true, name).is_some(),
                    Cls::Short(name, _) => std::str::from_utf8(&[name]).ok().and_then(|n| find(false, n)).is_some(),
                    _ => false,
                };
                if collected < 1 {
                    if i < args.len() && !is_option(&args[i]) {
                        results[idx].push(args[i].clone());
                        i += 1;
                    } else {
                        return Err(CliExit::Exception(format!(
                            "{}: 1 required {} missing",
                            def.name(),
                            def.type_name
                        )));
                    }
                }
                if def.kind == Kind::Multi4 {
                    // allow_extra_args: swallow every following argument that is not an option.
                    while i < args.len() && matches!(classify(&args[i]), Cls::None) {
                        results[idx].push(args[i].clone());
                        i += 1;
                    }
                    // "--" ends the list and is eaten.
                    if i < args.len() && args[i] == "--" {
                        i += 1;
                    }
                }
            }
            Kind::Positional => unreachable!("positionals are not named"),
        }
    }

    // _process_callbacks: options in registration order; errors surface in that order.
    for (idx, def) in defs.iter().enumerate() {
        let all = &results[idx];
        if all.is_empty() {
            continue;
        }
        let (items_min, items_max) = match def.kind {
            Kind::Multi4 => (4usize, 4usize),
            Kind::Value | Kind::Positional => (1, 1),
            _ => (0, 0),
        };
        let mut send: &[String] = all;
        let throw_policy = !multi && matches!(def.kind, Kind::Value | Kind::Multi4 | Kind::Positional);
        if throw_policy {
            if all.len() < items_min {
                return Err(CliExit::Exception(format!(
                    "{}: At least {} required but received {}",
                    def.name(),
                    items_min,
                    all.len()
                )));
            }
            if all.len() > items_max {
                return Err(CliExit::Exception(format!(
                    "{}: At Most {} required but received {}",
                    def.name(),
                    items_max,
                    all.len()
                )));
            }
        } else {
            // TakeLast: keep the final max(items_max, 1) results.
            let trim = items_max.max(1).min(all.len());
            send = &all[all.len() - trim..];
        }
        if !(def.set)(settings, send) {
            return Err(CliExit::Exception(format!(
                "Could not convert: {} = {}",
                def.name(),
                all.join(",")
            )));
        }
    }

    // _process_help_flags
    if !results[0].is_empty() {
        let prog = argv.first().map(String::as_str).unwrap_or("");
        return Err(CliExit::Help(help_text(prog)));
    }
    if !results[1].is_empty() {
        return Err(CliExit::Version);
    }

    // _process_extras
    if missing.iter().any(|(mark, _)| !*mark) {
        let list: Vec<&str> = missing.iter().rev().map(|(_, s)| s.as_str()).collect();
        let lead = if missing.len() > 1 {
            "The following arguments were not expected: "
        } else {
            "The following argument was not expected: "
        };
        return Err(CliExit::Extras(format!("{}{}", lead, list.join(" "))));
    }
    Ok(())
}

/// `app.help()`: banner, usage line for `prog`, then the option listing.
pub fn help_text(prog: &str) -> String {
    format!("{}\n{}", ULTRA_BANNER, HELP_BODY.replace("{PROG}", prog))
}

/// `std::to_string(float)`: `%f` of the value promoted to double.
fn to_string_f(v: f32) -> String {
    fmt_f(v as f64)
}

/// printf `%f`, including how glibc spells inf/nan.
fn fmt_f(v: f64) -> String {
    if v.is_nan() {
        if v.is_sign_negative() { "-nan" } else { "nan" }.to_string()
    } else if v.is_infinite() {
        if v < 0.0 { "-inf" } else { "inf" }.to_string()
    } else {
        format!("{:.6}", v)
    }
}

impl Settings {
    pub fn new() -> Settings {
        Settings::default()
    }

    /// In C++ this registers every option on the embedded `CLI::App`. The Rust
    /// parser is built on demand inside `parse_input`, so nothing is needed here.
    pub fn prepare_settings(&mut self) {}

    /// Make a repeated option take its last value instead of raising an error,
    /// so tuning runs can append overriding arguments after the user's own.
    pub fn set_multi_option(&mut self) {
        self.multi_option = true;
    }

    /// Parse arguments (`argv[0]` is the program name) and validate them.
    /// Returns false (after writing a message to stderr) when validation fails.
    /// Like the C++, it exits the process for `--help`, `--cite` (code 0), unknown
    /// arguments ([`USAGE_ERROR_CODE`]) and CLI11 exceptions (code 255, printed the
    /// way `main` does).
    pub fn parse_input(&mut self, argv: &[String]) -> bool {
        let mut err = String::new();
        let r = self.try_parse_input(argv, &mut err);
        eprint!("{}", err);
        match r {
            Ok(passed) => passed,
            Err(CliExit::Help(text)) => {
                crate::writers::print_stdout(&text);
                let _ = std::io::stdout().flush();
                std::process::exit(0)
            }
            Err(CliExit::Extras(msg)) => {
                eprintln!("Unrecognized flag or argument: {}", msg);
                std::process::exit(USAGE_ERROR_CODE)
            }
            Err(CliExit::Cite) => {
                crate::writers::print_stdout(CITE_TEXT);
                let _ = std::io::stdout().flush();
                std::process::exit(0)
            }
            Err(CliExit::Version) => {
                crate::writers::print_stdout(&format!("{}\n", ULTRA_VERSION_STRING));
                let _ = std::io::stdout().flush();
                std::process::exit(0)
            }
            Err(CliExit::Exception(msg)) => {
                let _ = std::io::stdout().flush();
                eprintln!("{}", msg);
                std::process::exit(USAGE_ERROR_CODE)
            }
        }
    }

    /// `parse_input` without the exits: everything the C++ writes to stderr
    /// before returning is appended to `err`, and the exit paths come back as
    /// `Err(CliExit)`.
    pub fn try_parse_input(&mut self, argv: &[String], err: &mut String) -> Result<bool, CliExit> {
        for (i, a) in argv.iter().enumerate() {
            if i > 0 {
                self.args.push(' ');
            }
            self.args.push_str(a);

            if i > 0 {
                // Options of the overlapping windows, removed in ULTRA 1.4
                // (otherwise the value of one would be taken for the input
                // file)
                let name = a.split('=').next().unwrap_or("");
                for r in ["--overlap", "--windows", "--show_wid", "--showwid"] {
                    if name == r {
                        err.push_str(&format!(
                            "{r} was removed in ULTRA 1.4: each sequence is now analyzed as one continuous stream instead of overlapping windows. Remove {r} from the command line.\n"
                        ));
                        return Ok(false);
                    }
                }
                // Deprecated in 1.4: it changed only how the input was read,
                // never the results, so it is ignored
                if name == "-r" || name == "--read_all" || name == "--readall" {
                    err.push_str(&format!(
                        "Warning: {name} is deprecated and ignored: ULTRA 1.4 reads every sequence as one continuous stream.\n"
                    ));
                }
                // Renamed in 1.4: its meaning changed, so an old value is not
                // taken
                if name == "--win_size" || name == "--winsize" {
                    err.push_str(&format!(
                        "{name} is no longer supported: in ULTRA 1.3 it set the length of the overlapping windows a sequence was cut into, which no longer exist.\n"
                    ));
                    return Ok(false);
                }
            }

            // Reject single-dash long options (-foo)
            let b = a.as_bytes();
            if b.len() >= 3 && b[0] == b'-' && b[1].is_ascii_alphabetic() {
                err.push_str(&format!(
                    "Argument '{}' is not allowed (long arguments begin with --, filenames may not begin with -)\n",
                    a
                ));
                return Ok(false);
            }
        }

        parse_args(self, argv)?;

        if self.cite {
            return Err(CliExit::Cite);
        }

        let mut passed = true;
        let mut fail = |msg: &str| {
            err.push_str(msg);
            passed = false;
        };

        if self.in_file.is_empty() && !self.show_memory && !self.run_without_reader {
            fail("Input file required. Run 'ultra --help' for usage.\n");
        }

        if !self.json_out {
            if self.show_deltas {
                fail("--show_delta is only available with --json\n");
            }
            if self.show_trace {
                fail("--show_trace is only available with --json\n");
            }
            if self.show_logo_nums {
                fail("--show_logo is only available with --json\n");
            }
        }

        if (self.ultra_out || self.json_out || self.bed_out) && self.suppress_out {
            fail("--suppress is incompatible with --tsv, --json, and --bed\n");
        }

        if self.bpaf_out && self.suppress_out {
            fail("--suppress is incompatible with --bpaf\n");
        }

        // BPAF is binary, and the settings block goes to stdout.
        if self.bpaf_out && self.out_file.is_empty() {
            fail("--bpaf requires an output file path provided to --out\n");
        }

        if self.mask_file.is_empty() && self.mask_with_n {
            fail("--nmask requires an output file path provided to --mask\n");
        }

        if self.threads < 1 {
            fail("--threads must be at least 1.\n");
        }

        if self.max_period < 1 {
            fail("--period must be at least 1\n");
        }
        if self.split_depth > i32::MAX as u64 {
            fail("--split_depth must be at most 2147483647\n");
        }

        // The model takes these as 32-bit ints; larger values used to wrap
        // (to "no indels", or to a small count).
        if self.max_insert > i32::MAX as u64 {
            fail("--inserts must be at most 2147483647\n");
        }
        if self.max_delete > i32::MAX as u64 {
            fail("--deletes must be at most 2147483647\n");
        }

        // The model is built with -p + 1 orders, the matrix with
        // --matrix_buffer + 3 columns, both counted in ints.
        if self.max_period > i32::MAX as u64 - 1 {
            fail(&format!("--period must be at most {}\n", i32::MAX - 1));
        }
        if self.matrix_buffer > i32::MAX as i64 - 3 {
            fail(&format!("--matrix_buffer must be at most {}\n", i32::MAX - 3));
        }

        // NaN fails no comparison, so the range checks below let it through
        // and the model was built from NaN probabilities.
        for (name, v) in [
            ("--score", self.min_score as f64),
            ("--tune_fdr", self.tune_fdr),
            ("--at", self.at as f64),
            ("--match", self.match_probability as f64),
            ("--decay", self.period_decay as f64),
            ("--nr", self.transition_nr as f64),
            ("--rn", self.transition_rn as f64),
            ("--ri", self.transition_ri as f64),
            ("--rd", self.transition_rd as f64),
            ("--ii", self.transition_ii as f64),
            ("--dd", self.transition_dd as f64),
            ("--split_threshold", self.split_threshold as f64),
            ("--pval_loc", self.p_value_loc as f64),
            ("--pval_scale", self.p_value_scale as f64),
        ] {
            if v.is_nan() {
                fail(&format!("{name} must be a number\n"));
            }
        }
        if self.acgt.iter().any(|v| v.is_nan()) {
            fail("--acgt arguments must be numbers\n");
        }

        if (self.at as f64) < 0.0 || (self.at as f64) > 1.0 {
            fail("--at must be >= 0.0 and <= 1.0\n");
        }

        if self.acgt.len() == 4 {
            let mut sum: f32 = 0.0;
            for i in 0..4 {
                sum += self.acgt[i];
                if self.acgt[i] < 0.0 || (self.acgt[i] as f64) > 1.0 {
                    fail(&format!("--acgt argument [{}] must be >= 0.0 and <= 1.0\n", i));
                }
            }

            // Upstream 1.2.2 calls the integer abs() here, which truncates the
            // difference first and lets any sum strictly between 0 and 2 pass.
            if (1.0_f64 - sum as f64).abs() > 0.001 {
                fail("--acgt arguments must sum to 1.0 +/- 0.001\n");
            }
        }

        let frac_ok = |v: f32, lo_inclusive: bool| -> bool {
            let v = v as f64;
            if lo_inclusive {
                !(v < 0.0 || v > 1.0)
            } else {
                !(v <= 0.0 || v > 1.0)
            }
        };
        if !frac_ok(self.match_probability, false) {
            fail("--match must be > 0.0 and <= 1.0\n");
        }
        if !frac_ok(self.period_decay, false) {
            fail("--decay must be > 0.0 and <= 1.0\n");
        }
        // at 1 a window is all repeat and has no start to trace back to
        if !frac_ok(self.transition_nr, true) || self.transition_nr >= 1.0 {
            fail("--nr must be >= 0.0 and < 1.0\n");
        }
        if !frac_ok(self.transition_rn, true) {
            fail("--rn must be >= 0.0 and <= 1.0\n");
        }
        if !frac_ok(self.transition_ri, true) {
            fail("--ri must be >= 0.0 and <= 1.0\n");
        }
        if !frac_ok(self.transition_rd, true) {
            fail("--rd must be >= 0.0 and <= 1.0\n");
        }
        if !frac_ok(self.transition_ii, true) {
            fail("--ii must be >= 0.0 and <= 1.0\n");
        }
        if !frac_ok(self.transition_dd, true) {
            fail("--dd must be >= 0.0 and <= 1.0\n");
        }

        if self.split_threshold <= 0.0 {
            fail("--split_threshold must be > 0.0\n");
        }

        if self.tune_fdr < 0.0 || self.tune_fdr > 1.0 {
            fail("--tune_fdr must be >= 0 and <= 1.0\n");
        }

        // --tune_file is a tuning grid, so it tunes (the C++ ignored it
        // without --tune).
        if self.tune_only
            || self.tune_medium
            || self.tune_large
            || self.tune_indels
            || !self.tune_param_path.is_empty()
        {
            self.tune = true;
        }

        if self.tune_medium && self.tune_large {
            fail("Cannot use both --tune_medium and --tune_large\n");
        }

        if !self.tune_param_path.is_empty() && (self.tune_medium || self.tune_large) {
            fail("Cannot use both --tune_file and (--tune_medium or --tune_large).\n");
        }

        let mut c = 0;
        if self.ultra_out {
            c += 1;
        }
        if self.json_out {
            c += 1;
        }
        if self.bed_out {
            c += 1;
        }
        if self.bpaf_out {
            c += 1;
        }

        if c > 1 && self.out_file.is_empty() {
            fail("Output file path must be provided when using multiple output formats .\n");
        }

        if !(self.ultra_out || self.json_out || self.bed_out || self.bpaf_out) {
            self.ultra_out = true;
        }

        Ok(passed)
    }

    /// Parse `argv` followed by the whitespace-split tokens of `arg_str`
    /// (used by tuning; pair with `set_multi_option` so later options win).
    pub fn parse_multi_input(&mut self, argv: &[String], arg_str: &str) -> bool {
        let extra = string_to_args(arg_str);
        let combined = combine_args(argv, &extra);
        self.parse_input(&combined)
    }

    /// The smallest `--matrix_buffer` these `-p`, `-i` and `-d` allow
    /// (`stream_min_buffer`).
    pub fn stream_min_buffer(&self) -> u64 {
        stream_min_buffer(self.max_period as i64, self.max_insert as i64, self.max_delete as i64)
    }

    /// `STREAM_DEFAULT_BUFFER_MINIMUMS` times the smallest buffer these `-p`,
    /// `-i` and `-d` allow, or `STREAM_DEFAULT_MIN_BUFFER` columns if that is
    /// more, and which.
    pub fn default_matrix_buffer(&self) -> (i64, BufferLimit) {
        let mut buffer = STREAM_DEFAULT_BUFFER_MINIMUMS.saturating_mul(self.stream_min_buffer()).min(i64::MAX as u64) as i64;
        let mut reason = BufferLimit::Minimum;
        if buffer < STREAM_DEFAULT_MIN_BUFFER {
            buffer = STREAM_DEFAULT_MIN_BUFFER;
            reason = BufferLimit::Floor;
        }
        // (A buffer past i32::MAX is an error, see assign_settings: the
        // scores of such a -p are not worth computing.)
        let most = if buffer <= i32::MAX as i64 { self.max_matrix_buffer() } else { buffer };
        if buffer > most && most >= self.stream_min_buffer().min(i64::MAX as u64) as i64 {
            buffer = most;
            reason = BufferLimit::Scores;
        }
        (buffer, reason)
    }

    /// The largest `--matrix_buffer` whose scores stay in range with these
    /// settings (see [`UModel::max_exact_columns`]).
    pub fn max_matrix_buffer(&self) -> i64 {
        let mut probe = UModel::scores_only(
            self.max_period.wrapping_add(1) as i32,
            self.max_insert as i32,
            self.max_delete as i32,
        );
        self.configure_model(&mut probe);
        let most = probe.max_exact_columns();
        // SequenceStream's matrix has 3 more columns than the buffer
        if most > 3 {
            (most - 3).min(i64::MAX as u64) as i64
        } else {
            0
        }
    }

    /// The largest `-p` these settings can run with, or `None` when not even
    /// `-p 1` can. A longer period needs a longer matrix buffer
    /// ([`stream_min_buffer`](Self::stream_min_buffer)) and leaves a shorter
    /// one whose scores stay in range
    /// ([`max_matrix_buffer`](Self::max_matrix_buffer)), so the periods that
    /// fit are those up to some largest one. Meant for a `max_period` that
    /// does not fit: the search looks below it.
    pub fn largest_period(&self) -> Option<u64> {
        let fits = |period: u64| {
            let mut s = self.clone();
            s.max_period = period;
            s.stream_min_buffer().min(i64::MAX as u64) as i64 <= s.max_matrix_buffer()
        };
        if !fits(1) {
            return None;
        }
        // fits(low) holds and fits(high) does not
        let (mut low, mut high) = (1, self.max_period.max(2));
        while high - low > 1 {
            let middle = low + (high - low) / 2;
            if fits(middle) {
                low = middle;
            } else {
                high = middle;
            }
        }
        Some(low)
    }

    /// Sets `model`'s probabilities from these settings and computes its
    /// scores.
    pub fn configure_model(&self, model: &mut UModel) {
        // Assigned before calculate_scores, which turns it into its log2.
        model.period_decay = self.period_decay;

        model.set_match_probabilities(self.match_probability);
        model.set_atcg_probabilities(self.a_freq, self.t_freq, self.c_freq, self.g_freq);

        model.tp_zero_to_match = self.transition_nr;
        model.tp_match_to_zero = self.transition_rn;

        model.tp_match_to_insertion = self.transition_ri;
        model.tp_match_to_deletion = self.transition_rd;

        model.tp_consecutive_insertion = self.transition_ii;
        model.tp_consecutive_deletion = self.transition_dd;

        model.calculate_scores();
    }

    /// Bytes of the matrix per kept column (see `UMatrix`: the score and
    /// traceback of every order, and the blocked kernel's emission arrays).
    pub fn matrix_bytes_per_column(&self) -> f64 {
        let mut bytes = (self.max_period as f64 + 1.0) * 8.0;
        if crate::umodel::uses_blocked_kernel(self.max_insert as usize, self.max_delete as usize) {
            bytes += crate::umodel::POSITION_EMISSION_ARRAYS as f64 * 4.0;
        }
        bytes
    }

    /// Model cells per column, as `UMatrix::create_matrix` counts them: the
    /// background row (order 0) and, for each order `1..=max_period`, its
    /// match cell and `min(order - 1, -i)` insertion and `min(order - 1, -d)`
    /// deletion cells.
    pub fn model_cells(&self) -> f64 {
        let mut cells = 0.0;
        // closed forms of the C++ loop over 0..=max_period
        let p = self.max_period as f64;
        cells += p + 1.0;
        let part = |k: f64| -> f64 {
            // sum over i = 0..=p of (i <= k ? max(i - 1, 0) : k)
            let below = k.min(p);
            let tri = if below >= 2.0 { (below - 1.0) * below / 2.0 } else { 0.0 };
            tri + (p - below).max(0.0) * k
        };
        cells += part(self.max_insert as f64);
        cells += part(self.max_delete as f64);
        cells
    }

    /// The reader's window length.
    pub fn stream_read_window(&self) -> u64 {
        let buffer = self.matrix_buffer.max(0) as u64;
        if self.threads <= 1 {
            return buffer;
        }
        let mut fine = STREAM_READ_WINDOW;
        if self.stream_chunk > 0 {
            fine = STREAM_MIN_READ_WINDOW.max(self.stream_chunk / STREAM_WINDOWS_PER_CHUNK);
        }
        buffer.min(fine.min(STREAM_READ_WINDOW))
    }

    /// Windows per chunk (with threads).
    pub fn stream_chunk_windows(&self) -> u64 {
        let read = self.stream_read_window() as f64;
        let mut chunk = self.stream_chunk as f64;
        if chunk <= 0.0 {
            // not planned: about STREAM_CHUNK_CELLS of work
            chunk = (STREAM_CHUNK_CELLS / self.model_cells() / read).floor() * read;
        }
        STREAM_MIN_CHUNK_WINDOWS.max((chunk / read).ceil() as u64)
    }

    /// Chunks `StreamScheduler` reads ahead of the first one a stream reads.
    pub fn stream_horizon_chunks(threads: usize) -> usize {
        // Each stream's own chunk and the next one, which it goes on into to
        // stitch, and the chunk being read
        2 * threads + 1
    }

    /// Windows in the reader's pool.
    pub fn stream_pool_windows(&self) -> i64 {
        // One stream: the window it is fed and the one read meanwhile. With
        // threads: the chunks of the read horizon past the first one a stream
        // reads, that one, and a free chunk's worth so that a stream going on
        // into the next chunk always gets its windows (see
        // StreamScheduler::new).
        if self.threads <= 1 {
            return 2;
        }
        let chunk = self.stream_chunk_windows() as i64;
        (Self::stream_horizon_chunks(self.threads as usize) as i64 + 2).saturating_mul(chunk)
    }

    /// Lowers `threads` to the fewest that analyse the input within
    /// `PLAN_MIN_GAIN` of the predicted time of all of them (from the
    /// sequence lengths in the input), unless `force_threads`, and sets
    /// `stream_chunk`. Only for a regular file (a pipe cannot be read twice).
    /// Returns whether it lowered `threads`. Not used by `--tune`, which runs
    /// many settings.
    pub fn plan_threads(&mut self) -> bool {
        self.threads_requested = self.threads;
        if self.threads <= 1 || self.in_file.is_empty() {
            return false;
        }
        // Only a file can be read twice: a pipe would be used up here.
        if !std::fs::metadata(&self.in_file).is_ok_and(|m| m.is_file()) {
            return false;
        }

        let p = self.max_period as i64;
        let (ins, del) = (self.max_insert as i64, self.max_delete as i64);
        let mut model = RunModel {
            cells: self.model_cells(),
            // A boundary costs at least the next chunk's warm-up and one
            // check step (see StreamScheduler); inside long repeats more,
            // depending on the sequence.
            extension: stream_cold_start(p, ins, del) as f64 + stream_keep_columns(p, ins, del) as f64,
            // At least STREAM_MIN_CHUNK_WINDOWS of the smallest read windows
            fewest_chunk: STREAM_MIN_CHUNK_WINDOWS as f64 * STREAM_MIN_READ_WINDOW as f64,
            ..RunModel::default()
        };
        // At most about STREAM_CHUNK_CELLS (2.2 Mb at -p 100), so that a
        // repeat across a boundary costs a few seconds at most.
        model.most_chunk = model.fewest_chunk.max(STREAM_CHUNK_CELLS / model.cells);

        // A longer input keeps every thread busy anyway; it is not read
        // further.
        let asked = self.threads as usize;
        let unit = model.most_chunk;
        let (lengths, truncated) = sequence_lengths(&self.in_file, PLAN_UNITS_PER_THREAD * asked as f64 * unit);
        if lengths.is_empty() || truncated {
            return false;
        }
        model.lengths = lengths;
        // Every chunk length up to the longest sequence is considered: with
        // the input known (it is short enough to have been read), one chunk
        // per thread may be best.
        let mut longest = 0.0f64;
        for &len in &model.lengths {
            model.most_chunk = model.most_chunk.max(len as f64);
            longest = longest.max(len as f64);
        }

        // Every thread count up to PLAN_EVERY_THREADS, then counts
        // PLAN_THREAD_STEP apart, and the one asked for: each costs time in
        // proportion to the input read, which grows with -t.
        let counts = plan_thread_counts(asked);
        let mut scratch = Vec::new();
        let mut time = Vec::with_capacity(counts.len());
        let mut chunk = Vec::with_capacity(counts.len());
        let mut best = -1.0f64;
        for &t in &counts {
            let (tt, c) = model.time(t, &mut scratch);
            time.push(tt);
            chunk.push(c);
            if best < 0.0 || tt < best {
                best = tt;
            }
        }
        // The fewest threads within PLAN_MIN_GAIN of the fastest.
        let pick = (0..counts.len()).find(|&i| time[i] <= (1.0 + PLAN_MIN_GAIN) * best).unwrap_or(counts.len() - 1);
        let used = counts[pick];
        // A chunk longer than the longest sequence splits nothing (the same
        // units), but the reader keeps several chunks of windows: at a small
        // -p the longest chunk tried is gigabases.
        let pick = if self.force_threads { counts.len() - 1 } else { pick };
        self.stream_chunk = chunk[pick].min(longest.max(model.fewest_chunk)) as u64;
        if used >= asked || self.force_threads {
            return false;
        }
        let _ = std::io::stdout().flush();
        eprintln!(
            "Warning: -t {} lowered to {}: from the sequence lengths, more threads are predicted to make this run less than {}% faster. Use --force_threads to keep {}.",
            asked,
            used,
            plan_gain_percent(),
            asked
        );
        self.threads = used as i32;
        true
    }

    /// Sets the base frequencies and the matrix buffer from the parsed
    /// settings. An error if the buffer these settings need is more than
    /// they allow.
    pub fn assign_settings(&mut self) -> Result<(), UltraError> {
        if !self.mask_file.is_empty() {
            self.produce_mask = true;
        }

        self.a_freq = (self.at as f64 / 2.0) as f32;
        self.t_freq = (self.at as f64 / 2.0) as f32;
        self.c_freq = ((1.0 - self.at as f64) / 2.0) as f32;
        self.g_freq = ((1.0 - self.at as f64) / 2.0) as f32;

        if self.acgt.len() == 4 {
            let mut sum: f32 = 0.0;
            for i in 0..4 {
                sum += self.acgt[i];
            }
            self.a_freq = self.acgt[0] / sum;
            self.c_freq = self.acgt[1] / sum;
            self.g_freq = self.acgt[2] / sum;
            self.t_freq = self.acgt[3] / sum;
        }

        // (The default buffer and its limit depend on the model's scores,
        // which the frequencies above are part of.)
        let default_buffer = self.matrix_buffer == -1;
        if default_buffer {
            self.matrix_buffer = self.default_matrix_buffer().0;
        }
        let need = self.stream_min_buffer();
        if self.matrix_buffer < need.min(i64::MAX as u64) as i64 {
            if !default_buffer {
                let _ = std::io::stdout().flush();
                eprintln!(
                    "Warning: --matrix_buffer {} raised to {}, the smallest these -p, -i and -d allow",
                    self.matrix_buffer, need
                );
            }
            self.matrix_buffer = need.min(i64::MAX as u64) as i64;
        }
        if self.matrix_buffer > i32::MAX as i64 - 3 {
            return Err(UltraError::new(format!(
                "Error: --period {} needs a matrix buffer of {} columns, more than the at most {} supported",
                self.max_period,
                self.matrix_buffer,
                i32::MAX - 3
            )));
        }
        // The scores are 32-bit integers (see Score): how far they can move
        // over the matrix depends on the probabilities and -p.
        let most = self.max_matrix_buffer();
        if self.matrix_buffer > most {
            if most < need.min(i64::MAX as u64) as i64 {
                return Err(UltraError::new(match self.largest_period() {
                    Some(largest) => format!(
                        "Error: -p {} is too large for these settings: the largest period they support is {}",
                        self.max_period, largest
                    ),
                    None => format!(
                        "Error: these -p, -i and -d need a matrix buffer of at least {} columns, more than the scores support with these probabilities",
                        need
                    ),
                }));
            }
            return Err(UltraError::new(format!(
                "Error: --matrix_buffer {} is more than the {} columns these settings allow",
                self.matrix_buffer, most
            )));
        }

        if self.no_split {
            self.max_split = 0;
        }
        Ok(())
    }

    /// The memory a run takes, in bytes: the matrices of every thread and
    /// the reader's windows (the low end), and the most the paths kept inside
    /// long arrays may add per thread.
    pub fn memory_estimate(&self) -> (f64, f64) {
        let threads = self.threads as f64;
        let columns = self.matrix_buffer as f64;
        let per_column = self.matrix_bytes_per_column();
        // The kept columns, and every state of the previous and current
        // column
        let matrix = columns * per_column + 2.0 * self.model_cells() * 4.0;
        // The reader's windows
        let input = self.stream_read_window() as f64 * self.stream_pool_windows().max(1) as f64;
        let estimate = matrix * threads + input;
        // The paths kept inside long arrays with little variation
        let kept = stream_segment_budget((self.max_period as f64 + 1.0) * columns * 8.0);
        (estimate, kept)
    }

    /// The text `print_memory_usage` writes.
    pub fn memory_usage_string(&self) -> String {
        let columns = self.matrix_buffer as f64;
        let per_column = self.matrix_bytes_per_column();
        let matrix = columns * per_column + 2.0 * self.model_cells() * 4.0;
        let (estimate, kept) = self.memory_estimate();

        let mut reason = "set with --matrix_buffer".to_string();
        let (default, why) = self.default_matrix_buffer();
        if default == self.matrix_buffer {
            reason = match why {
                BufferLimit::Minimum => format!(
                    "default: {} x the smallest the model allows, {}",
                    STREAM_DEFAULT_BUFFER_MINIMUMS,
                    self.stream_min_buffer()
                ),
                BufferLimit::Floor => format!("default: at least {} columns", STREAM_DEFAULT_MIN_BUFFER),
                BufferLimit::Scores => "default: the most these settings allow".to_string(),
            };
        }

        let mut s = String::new();
        s.push_str("----------------------------\n");
        s.push_str(&format!("Model: periods up to {}, {:.0} states\n", self.max_period, self.model_cells()));
        s.push_str(&format!("Threads: {}\n", self.threads));
        s.push_str(&format!("Matrix buffer: {} columns ({})\n", self.matrix_buffer, reason));
        s.push_str(&format!("Matrix per thread: {} ({:.0} bytes per column)\n", size_text(matrix), per_column));
        s.push_str(&format!("Paths kept per thread inside satellite arrays: up to {}\n", size_text(kept)));
        s.push_str(&format!(
            "Estimated memory: {} to {}\n",
            size_text(estimate),
            size_text(estimate + kept * self.threads as f64)
        ));
        s.push_str("----------------------------\n");
        s.push_str("*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end\n");
        s.push_str("*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time\n");
        if self.in_file.is_empty() && self.threads > 1 {
            s.push_str("*Give the input file too, so that --threads is planned as in the real run\n");
        }
        s.push_str("============================\n");
        s
    }

    /// Writes [`memory_usage_string`](Self::memory_usage_string) to `out`
    /// (`main` passes stdout with `--mem`, else stderr, to keep it out of
    /// output on stdout).
    pub fn print_memory_usage(&self, out: &mut dyn Write) -> std::io::Result<()> {
        out.write_all(self.memory_usage_string().as_bytes())?;
        out.flush()
    }

    /// Settings as the JSON fragment written into output files.
    pub fn json_string(&self) -> String {
        let mut j = String::new();
        fn s(j: &mut String, name: &str, v: &str) {
            j.push_str(&format!("\"{}\": \"{}\",\n", name, crate::writers::json_escape(v)));
        }
        fn b(j: &mut String, name: &str, v: bool) {
            j.push_str(&format!("\"{}\": {},\n", name, if v { "true" } else { "false" }));
        }
        fn n<T: std::fmt::Display>(j: &mut String, name: &str, v: T) {
            j.push_str(&format!("\"{}\": {},\n", name, v));
        }
        fn f(j: &mut String, name: &str, v: f32) {
            j.push_str(&format!("\"{}\": {},\n", name, to_string_f(v)));
        }
        s(&mut j, "args", &self.args);

        s(&mut j, "in_file", &self.in_file);

        s(&mut j, "out_file", &self.out_file);
        b(&mut j, "pval", self.pval);
        f(&mut j, "p_value_loc", self.p_value_loc);
        f(&mut j, "p_value_scale", self.p_value_scale);
        f(&mut j, "p_value_freq", self.p_value_freq);

        b(&mut j, "ultra_out", self.ultra_out);
        b(&mut j, "json_out", self.json_out);
        b(&mut j, "bed_out", self.bed_out);
        n(&mut j, "max_consensus_period", self.max_consensus_period);
        b(&mut j, "show_seq", self.show_seq);
        b(&mut j, "show_deltas", self.show_deltas);
        b(&mut j, "show_trace", self.show_trace);
        b(&mut j, "show_logo_nums", self.show_logo_nums);
        b(&mut j, "suppress_out", self.suppress_out);

        b(&mut j, "produce_mask", self.produce_mask);
        s(&mut j, "mask_file", &self.mask_file);
        b(&mut j, "mask_with_n", self.mask_with_n);

        n(&mut j, "threads", self.threads);
        b(&mut j, "force_threads", self.force_threads);
        n(&mut j, "threads_requested", self.threads_requested);
        n(&mut j, "matrix_buffer", self.matrix_buffer);
        b(&mut j, "stream_stats", self.stream_stats);

        f(&mut j, "min_score", self.min_score);
        n(&mut j, "min_length", self.min_length);
        n(&mut j, "min_units", self.min_units);

        n(&mut j, "max_period", self.max_period);
        n(&mut j, "max_insert", self.max_insert);
        n(&mut j, "max_delete", self.max_delete);

        f(&mut j, "a_freq", self.a_freq);
        f(&mut j, "c_freq", self.c_freq);
        f(&mut j, "g_freq", self.g_freq);
        f(&mut j, "t_freq", self.t_freq);
        f(&mut j, "match_probability", self.match_probability);

        f(&mut j, "period_decay", self.period_decay);
        f(&mut j, "transition_nr", self.transition_nr);
        f(&mut j, "transition_rn", self.transition_rn);
        f(&mut j, "transition_ri", self.transition_ri);
        f(&mut j, "transition_rd", self.transition_rd);
        f(&mut j, "transition_ii", self.transition_ii);
        f(&mut j, "transition_dd", self.transition_dd);

        b(&mut j, "no_split", self.no_split);
        n(&mut j, "max_split", self.max_split);
        f(&mut j, "split_threshold", self.split_threshold);
        n(&mut j, "split_depth", self.split_depth);
        n(&mut j, "min_split_window", self.min_split_window);
        j.pop();
        j.pop();
        j.push('\n');
        j
    }
}

/// "1.25 GB", "12.0 MB", "64 KB".
fn size_text(bytes: f64) -> String {
    const GB: f64 = 1024.0 * 1024.0 * 1024.0;
    const MB: f64 = 1024.0 * 1024.0;
    if bytes >= GB {
        format!("{:.2} GB", bytes / GB)
    } else if bytes < MB {
        format!("{:.0} KB", bytes / 1024.0)
    } else {
        format!("{:.1} MB", bytes / MB)
    }
}

/// The number of symbols of each sequence of a FASTA file, counted as
/// `SequenceWindow::read_line` counts them (alphanumeric characters, '>' and
/// ';' lines skipped), up to about `limit` symbols in all (then the second
/// value is true). Empty when the file cannot be read.
fn sequence_lengths(path: &str, limit: f64) -> (Vec<u64>, bool) {
    use std::io::{Seek, SeekFrom};
    let mut lengths: Vec<u64> = Vec::new();
    let Ok(mut f) = std::fs::File::open(path) else {
        return (lengths, false);
    };
    // /dev/stdin (or /dev/fd/N) redirected from a file passes the regular
    // file check but shares its offset with the descriptor the reader uses
    // later: put it back where it was.
    let start = f.stream_position().ok();
    let truncated = count_symbols(&mut f, limit, &mut lengths);
    if let Some(pos) = start {
        let _ = f.seek(SeekFrom::Start(pos));
    }
    (lengths, truncated)
}

/// [`sequence_lengths`] from an open file: appends the lengths to `lengths`
/// and returns whether it stopped at `limit` symbols.
fn count_symbols(f: &mut std::fs::File, limit: f64, lengths: &mut Vec<u64>) -> bool {
    use std::io::Read;
    let mut buf = vec![0u8; 1 << 20];
    let (mut line_start, mut skip_line) = (true, false);
    let mut total = 0.0f64;
    loop {
        let got = match f.read(&mut buf) {
            Ok(0) | Err(_) => return false,
            Ok(n) => n,
        };
        for &c in &buf[..got] {
            if c == b'\n' {
                line_start = true;
                skip_line = false;
                continue;
            }
            if line_start {
                line_start = false;
                if c == b'>' {
                    lengths.push(0);
                    skip_line = true;
                    continue;
                }
                if c == b';' {
                    skip_line = true;
                    continue;
                }
            }
            if !skip_line && c.is_ascii_alphanumeric() {
                if lengths.is_empty() {
                    lengths.push(0);
                }
                *lengths.last_mut().unwrap() += 1;
                total += 1.0;
            }
        }
        if total >= limit {
            return true;
        }
    }
}

/// The time (in model cells) for `workers` workers to take the units, in
/// order, each to the first free one, as `StreamScheduler` hands out chunks.
fn makespan(units: &[f64], workers: usize) -> f64 {
    use std::cmp::Reverse;
    use std::collections::BinaryHeap;
    // Times are not negative, so their bits sort as the times do.
    let mut free: BinaryHeap<Reverse<u64>> = (0..workers).map(|_| Reverse(0f64.to_bits())).collect();
    let mut end = 0.0f64;
    for &u in units {
        let Some(Reverse(t)) = free.pop() else { break };
        let t = f64::from_bits(t) + u;
        free.push(Reverse(t.to_bits()));
        end = end.max(t);
    }
    end
}

/// What `plan_threads` models of a run.
#[derive(Default)]
struct RunModel {
    lengths: Vec<u64>,
    /// Per column.
    cells: f64,
    /// Columns a chunk boundary costs twice.
    extension: f64,
    /// Longest chunk.
    most_chunk: f64,
    /// Shortest chunk.
    fewest_chunk: f64,
}

impl RunModel {
    /// The work units (in cells) with `t` threads and chunks of `chunk`
    /// symbols.
    fn units(&self, t: usize, chunk: f64, out: &mut Vec<f64>) {
        out.clear();
        for &len in &self.lengths {
            if len == 0 {
                continue;
            }
            let l = len as f64;
            if t == 1 {
                out.push(l * self.cells);
            } else {
                let mut at = 0.0;
                while at < l {
                    let ext = if at + chunk < l { self.extension } else { 0.0 };
                    out.push((chunk.min(l - at) + ext) * self.cells);
                    at += chunk;
                }
            }
        }
    }

    /// The predicted time with `t` threads, and the stream chunk length that
    /// gives it: the fastest from `most_chunk` down (the longest on a tie),
    /// trading the extensions of short chunks against the threads left idle
    /// at the end by long ones.
    fn time(&self, t: usize, scratch: &mut Vec<f64>) -> (f64, f64) {
        let mut chunk = self.most_chunk;
        if t == 1 {
            self.units(t, chunk, scratch);
            return (makespan(scratch, t), chunk);
        }
        let mut best = -1.0f64;
        let mut c = self.most_chunk;
        while c >= self.fewest_chunk {
            self.units(t, c, scratch);
            let time = makespan(scratch, t);
            if best < 0.0 || time < best * (1.0 - PLAN_TIE) {
                best = time;
                chunk = c;
            }
            if scratch.len() as f64 >= PLAN_UNITS_PER_THREAD * t as f64 {
                break; // shorter chunks only add extensions
            }
            c *= PLAN_CHUNK_STEP;
        }
        (best, chunk)
    }
}

fn tune_line(m: f32, at: f32, start: f32, stop: f32) -> String {
    let mut p = format!("-m {} ", to_string_f(m));
    p += &format!("--at {} ", to_string_f(at));
    p += &format!("--rn {} ", to_string_f(start));
    p += &format!("--nr {}", to_string_f(stop));
    p
}

fn f32s(v: &[f64]) -> Vec<f32> {
    v.iter().map(|&x| x as f32).collect()
}

/// Shared by the small and medium grids: start/stop values are paired by index.
fn paired_grid(matches: &[f64], ats: &[f64]) -> Vec<String> {
    let (matches, ats) = (f32s(matches), f32s(ats));
    let repeat_start = f32s(&[0.001, 0.01]);
    let repeat_stop = f32s(&[0.005, 0.05]);
    let mut settings = Vec::new();
    for &m in &matches {
        for &at in &ats {
            for i in 0..2 {
                settings.push(tune_line(m, at, repeat_start[i], repeat_stop[i]));
            }
        }
    }
    settings
}

/// Small tuning grid (18 parameter strings).
pub fn small_tune_settings() -> Vec<String> {
    paired_grid(&[0.6, 0.75, 0.9], &[0.4, 0.5, 0.6])
}

/// Medium tuning grid (40 parameter strings).
pub fn medium_tune_settings() -> Vec<String> {
    paired_grid(&[0.6, 0.7, 0.8, 0.9], &[0.3, 0.4, 0.5, 0.6, 0.7])
}

/// Large tuning grid (252 parameter strings).
pub fn large_tune_settings() -> Vec<String> {
    let matches = f32s(&[0.6, 0.7, 0.8, 0.9]);
    let ats = f32s(&[0.3, 0.35, 0.4, 0.5, 0.6, 0.65, 0.7]);
    let repeat_start = f32s(&[0.001, 0.005, 0.01]);
    let repeat_stop = f32s(&[0.005, 0.01, 0.05]);
    let mut settings = Vec::new();
    for &m in &matches {
        for &at in &ats {
            for &rs in &repeat_start {
                for &rt in &repeat_stop {
                    settings.push(tune_line(m, at, rs, rt));
                }
            }
        }
    }
    settings
}

/// Read parameter strings, one per non-empty line, from a tune file. Each line
/// is validated by parsing it as a full command line (so, as in the C++, its
/// first token is consumed as the program name). Exits with [`USAGE_ERROR_CODE`] on a bad
/// file or line.
pub fn tune_settings_for_path(path: &str) -> Vec<String> {
    let mut settings = Vec::new();
    let mut bytes = Vec::new();
    match std::fs::File::open(path) {
        Ok(mut f) => {
            // A directory opens but reads nothing, like ifstream.
            let _ = std::io::Read::read_to_end(&mut f, &mut bytes);
        }
        Err(_) => {
            eprintln!("Failed to open settings file: {}", path);
            std::process::exit(USAGE_ERROR_CODE);
        }
    }

    let text = String::from_utf8_lossy(&bytes).into_owned();
    let mut lines: Vec<&str> = text.split('\n').collect();
    if lines.last() == Some(&"") {
        lines.pop();
    }
    for (i, line) in lines.iter().enumerate() {
        let line_num = i + 1; // we 1 index line numbers
        if !line.is_empty() {
            // The line is checked as it will be used: appended to a command line. (The
            // C++ parses the line alone, so its first word is taken for the program
            // name and never checked.)
            let mut argv = vec!["ultra".to_string(), "in.fa".to_string()];
            argv.extend(string_to_args(line));
            let mut test_settings = Settings::new();
            test_settings.prepare_settings();
            test_settings.set_multi_option();
            if !test_settings.parse_input(&argv) {
                eprintln!("Invalid arguments on line {} in tune file. \"{}\"", line_num, line);
                std::process::exit(USAGE_ERROR_CODE);
            }
            settings.push(line.to_string());
        }
    }
    settings
}

/// Split on whitespace (C `isspace`: space, \t, \n, \v, \f, \r), like `istringstream >> string`.
pub fn string_to_args(s: &str) -> Vec<String> {
    s.split(|c: char| c.is_ascii() && c_isspace(c as u8))
        .filter(|t| !t.is_empty())
        .map(String::from)
        .collect()
}

/// Concatenate two argument lists.
pub fn combine_args(a: &[String], b: &[String]) -> Vec<String> {
    let mut v = Vec::with_capacity(a.len() + b.len());
    v.extend_from_slice(a);
    v.extend_from_slice(b);
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    fn argv(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    /// Parse up to `assign_settings`; report the outcome class and the message.
    fn classify_parse(a: &[&str]) -> (String, String) {
        let mut s = Settings::new();
        let mut err = String::new();
        match s.try_parse_input(&argv(a), &mut err) {
            Ok(true) => ("Ok".into(), String::new()),
            Ok(false) => ("Fail".into(), err),
            Err(CliExit::Help(_)) => ("Help".into(), String::new()),
            Err(CliExit::Cite) => ("Cite".into(), String::new()),
            Err(CliExit::Version) => ("Version".into(), String::new()),
            Err(CliExit::Extras(m)) => ("Extras".into(), m),
            Err(CliExit::Exception(m)) => ("Exc".into(), m),
        }
    }

    #[test]
    fn parse_cases_give_the_listed_outcomes() {
        for (a, kind, text) in PARSE_CASES {
            let (k, t) = classify_parse(a);
            assert_eq!(&k, kind, "outcome for {:?}", a);
            let expect = if *kind == "Fail" {
                text.to_string()
            } else {
                text.trim_end_matches('\n').to_string()
            };
            let got = if *kind == "Fail" {
                t
            } else {
                t.trim_end_matches('\n').to_string()
            };
            if *kind == "Fail" || *kind == "Exc" || *kind == "Extras" {
                assert_eq!(got, expect, "message for {:?}", a);
            }
        }
    }

    #[test]
    fn json_cases_give_the_listed_settings() {
        let dir = std::env::temp_dir().join(format!("ultra_json_cases_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("ex.fa");
        std::fs::write(&path, ">a\nACGTACGTAC\n").unwrap();
        let ex_fa = path.to_str().unwrap();
        for (a, expected) in JSON_CASES {
            let mut s = Settings::new();
            let mut err = String::new();
            assert_eq!(s.try_parse_input(&argv(a), &mut err), Ok(true), "{:?}: {}", a, err);
            s.assign_settings().unwrap();
            // Planned as the C++ was, for an ex.fa of one short sequence
            let keep = std::mem::replace(&mut s.in_file, ex_fa.to_string());
            s.plan_threads();
            s.in_file = keep;
            let full = format!(
                "{{\"Version\": \"{}\", \n\"Parameters\": {{\n{}}}}}\n",
                ULTRA_VERSION_STRING,
                s.json_string()
            );
            let expected = expected.replace("@VERSION@", ULTRA_VERSION_STRING);
            assert_eq!(full, expected, "json for {:?}", a);
        }
    }

    #[test]
    fn json_escapes_paths_and_arguments() {
        let mut s = Settings::new();
        let mut err = String::new();
        let a = ["./ultra", "-o", "out \"1\".json", "C:\\data\\ex.fa"];
        assert_eq!(s.try_parse_input(&argv(&a), &mut err), Ok(true), "{err}");
        s.assign_settings().unwrap();
        let j = s.json_string();
        assert!(j.contains("\"in_file\": \"C:\\\\data\\\\ex.fa\",\n"), "{j}");
        assert!(j.contains("\"out_file\": \"out \\\"1\\\".json\",\n"), "{j}");
        assert!(
            j.starts_with("\"args\": \"./ultra -o out \\\"1\\\".json C:\\\\data\\\\ex.fa\",\n"),
            "{j}"
        );
    }

    /// The estimate is the C++ one, line for line.
    #[test]
    fn memory_cases_match_reference() {
        for (a, expected) in MEM_CASES {
            let mut s = Settings::new();
            let mut err = String::new();
            assert_eq!(s.try_parse_input(&argv(a), &mut err), Ok(true), "{:?}: {}", a, err);
            s.assign_settings().unwrap();
            s.plan_threads();
            assert_eq!(s.memory_usage_string(), *expected, "memory for {:?}", a);
        }
    }

    /// Values that used to pass validation and then misbehave are rejected
    /// (NaN fails no range comparison), and so are the options of the
    /// overlapping windows, which ULTRA 1.4 removed. `-r` is ignored with a
    /// warning.
    #[test]
    fn invalid_values_are_rejected() {
        let cases: &[(&[&str], &str)] = &[
            (&["--at", "nan"], "--at must be a number\n"),
            (&["--decay", "NaN"], "--decay must be a number\n"),
            (&["-s", "nan"], "--score must be a number\n"),
            (&["--split_threshold", "nan"], "--split_threshold must be a number\n"),
            (&["--acgt", "0.25", "nan", "0.25", "0.25"], "--acgt arguments must be numbers\n"),
            (&["--overlap", "5"], "--overlap was removed in ULTRA 1.4: each sequence is now analyzed as one continuous stream instead of overlapping windows. Remove --overlap from the command line.\n"),
            (&["--windows=10"], "--windows was removed in ULTRA 1.4"),
            (&["--show_wid"], "--show_wid was removed in ULTRA 1.4"),
            (&["--win_size", "5000"], "--win_size is no longer supported: in ULTRA 1.3 it set the length of the overlapping windows a sequence was cut into, which no longer exist.\n"),
            (&["--winsize", "5000"], "--winsize is no longer supported"),
            (&["-p", "2147483647"], "--period must be at most 2147483646\n"),
            (&["--matrix_buffer", "2147483645"], "--matrix_buffer must be at most 2147483644\n"),
        ];
        for (extra, msg) in cases {
            // The file first: --acgt takes the arguments after it.
            let mut a = vec!["./ultra", "x.fa"];
            a.extend_from_slice(extra);
            let mut s = Settings::new();
            let mut err = String::new();
            assert_eq!(s.try_parse_input(&argv(&a), &mut err), Ok(false), "{a:?}");
            assert!(err.contains(msg), "{a:?}: {err}");
        }
        for ok in [&["--score=-inf"][..], &["--matrix_buffer", "5"], &["-t", "3", "--force_threads", "--stream_stats"]] {
            let mut a = vec!["./ultra"];
            a.extend_from_slice(ok);
            a.push("x.fa");
            let mut s = Settings::new();
            let mut err = String::new();
            assert_eq!(s.try_parse_input(&argv(&a), &mut err), Ok(true), "{a:?}: {err}");
            assert!(err.is_empty(), "{a:?}: {err}");
        }
        for r in ["-r", "--read_all", "--readall"] {
            let mut s = Settings::new();
            let mut err = String::new();
            assert_eq!(s.try_parse_input(&argv(&["./ultra", r, "x.fa"]), &mut err), Ok(true), "{r}");
            assert_eq!(
                err,
                format!("Warning: {r} is deprecated and ignored: ULTRA 1.4 reads every sequence as one continuous stream.\n")
            );
        }
    }

    /// --tune_file tunes.
    #[test]
    fn tune_file_tunes() {
        let mut s = Settings::new();
        let mut err = String::new();
        assert_eq!(s.try_parse_input(&argv(&["./ultra", "--tune_file", "grid.txt", "x.fa"]), &mut err), Ok(true));
        assert!(s.tune);
    }

    /// The default buffer is twice the smallest the model allows, and at
    /// least STREAM_DEFAULT_MIN_BUFFER; a smaller one is raised to the
    /// smallest.
    #[test]
    fn matrix_buffer_defaults_and_minimum() {
        let mut s = Settings::new();
        s.max_period = 100;
        // 3p (the deletions' warm-up) + 2 + KEEP_MARGIN, 8 times
        assert_eq!(s.stream_min_buffer(), 8 * (3 * 100 + 2 + 16));
        assert_eq!(s.default_matrix_buffer(), (20000, BufferLimit::Floor));
        s.max_period = 1000;
        assert_eq!(s.default_matrix_buffer(), (2 * 8 * (3 * 1000 + 2 + 16), BufferLimit::Minimum));
        s.matrix_buffer = 7;
        s.assign_settings().unwrap();
        assert_eq!(s.matrix_buffer as u64, s.stream_min_buffer());
    }

    #[test]
    fn plan_thread_counts_thin_out_past_64() {
        assert_eq!(plan_thread_counts(1), vec![1]);
        assert_eq!(plan_thread_counts(64), (1..=64).collect::<Vec<_>>());
        let c = plan_thread_counts(100);
        assert_eq!(&c[62..], &[63, 64, 71, 79, 87, 96, 100]);
    }

    /// A short input is planned with fewer threads (one chunk of work each
    /// is as fast), unless --force_threads.
    #[test]
    fn plan_threads_lowers_threads_for_short_inputs() {
        let dir = std::env::temp_dir().join(format!("ultra_plan_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("short.fa");
        std::fs::write(&path, format!(">a\n{}\n", "ACGT".repeat(5000))).unwrap();
        let file = path.to_str().unwrap();
        let mut s = Settings::new();
        let mut err = String::new();
        assert_eq!(s.try_parse_input(&argv(&["./ultra", "-t", "8", file]), &mut err), Ok(true));
        s.assign_settings().unwrap();
        assert!(s.plan_threads());
        // As the C++: two chunks of 10,000 are as fast as more
        assert_eq!((s.threads, s.threads_requested), (2, 8));
        let mut s = Settings::new();
        assert_eq!(s.try_parse_input(&argv(&["./ultra", "-t", "8", "--force_threads", file]), &mut err), Ok(true));
        s.assign_settings().unwrap();
        assert!(!s.plan_threads());
        assert_eq!((s.threads, s.threads_requested), (8, 8));
        assert!(s.stream_chunk > 0);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// -i / -d above i32::MAX are rejected instead of wrapping.
    #[test]
    fn indel_counts_must_fit_in_an_int() {
        for (a, msg) in [
            (["./ultra", "-i", "2147483648", "x.fa"], "--inserts must be at most 2147483647\n"),
            (["./ultra", "-d", "4294967296", "x.fa"], "--deletes must be at most 2147483647\n"),
        ] {
            let mut s = Settings::new();
            let mut err = String::new();
            assert_eq!(s.try_parse_input(&argv(&a), &mut err), Ok(false), "{a:?}");
            assert!(err.contains(msg), "{a:?}: {err}");
        }
        let mut s = Settings::new();
        let mut err = String::new();
        assert_eq!(s.try_parse_input(&argv(&["./ultra", "-i", "2147483647", "x.fa"]), &mut err), Ok(true), "{err}");
    }

    /// Measuring the input puts the offset back: /dev/stdin (here
    /// /dev/fd/N) redirected from a file shares it with the reader's
    /// descriptor, which used to find nothing left to read.
    #[cfg(unix)]
    #[test]
    fn sequence_lengths_leave_a_shared_offset_alone() {
        use std::io::Read;
        use std::os::unix::io::AsRawFd;
        let dir = std::env::temp_dir().join(format!("ultra_lengths_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("in.fa");
        std::fs::write(&path, ">a\nACGT\n>b\nAC\nGT\nT\n").unwrap();
        let mut f = std::fs::File::open(&path).unwrap();
        let (lengths, truncated) = sequence_lengths(&format!("/dev/fd/{}", f.as_raw_fd()), 1e9);
        assert_eq!((lengths, truncated), (vec![4, 5], false));
        let mut rest = String::new();
        f.read_to_string(&mut rest).unwrap();
        assert!(rest.starts_with(">a"), "{rest:?}");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn model_cells_known_values() {
        let mut s = Settings::new();
        assert_eq!(s.model_cells(), 1991.0);
        s.max_period = 5;
        assert_eq!(s.model_cells(), 26.0);
        s.max_period = 50;
        s.max_insert = 0;
        s.max_delete = 0;
        assert_eq!(s.model_cells(), 51.0);
    }

    #[test]
    fn string_to_args_and_combine() {
        assert_eq!(
            string_to_args("  -m 0.6\t--at\n0.4\x0b--rn  1 \r\x0c"),
            argv(&["-m", "0.6", "--at", "0.4", "--rn", "1"])
        );
        assert!(string_to_args("").is_empty());
        assert!(string_to_args(" \t ").is_empty());
        assert_eq!(combine_args(&argv(&["a", "b"]), &argv(&["c"])), argv(&["a", "b", "c"]));
        assert_eq!(combine_args(&[], &[]), Vec::<String>::new());
    }

    #[test]
    fn multi_option_last_wins() {
        let a = argv(&["./ultra", "ex.fa", "--at", "0.3", "-p", "5"]);
        let mut s = Settings::new();
        s.set_multi_option();
        let mut err = String::new();
        let combined = combine_args(&a, &string_to_args("-m 0.6 --at 0.4 --rn 0.001 --nr 0.005 --period 7"));
        assert_eq!(s.try_parse_input(&combined, &mut err), Ok(true), "{}", err);
        assert_eq!(s.at, 0.4_f32);
        assert_eq!(s.max_period, 7);
        assert_eq!(s.match_probability, 0.6_f32);
        assert_eq!(s.transition_rn, 0.001_f32);
        assert_eq!(s.transition_nr, 0.005_f32);
        assert_eq!(s.in_file, "ex.fa");

        // acgt keeps its last four values; a second positional is still an error.
        let mut s = Settings::new();
        s.set_multi_option();
        let c = argv(&[
            "u", "f", "--acgt", "0.1", "0.2", "0.3", "0.4", "--acgt", "0.4", "0.3", "0.2", "0.1",
        ]);
        assert_eq!(s.try_parse_input(&c, &mut err), Ok(true));
        assert_eq!(s.acgt, vec![0.4_f32, 0.3, 0.2, 0.1]);
        let mut s = Settings::new();
        s.set_multi_option();
        assert_eq!(
            s.try_parse_input(&argv(&["u", "f", "g"]), &mut err),
            Err(CliExit::Extras("The following argument was not expected: g".to_string()))
        );
    }

    #[test]
    fn without_multi_option_duplicate_is_error() {
        let mut s = Settings::new();
        let mut err = String::new();
        assert_eq!(
            s.try_parse_input(&argv(&["u", "f", "--at", "0.3", "--at", "0.4"]), &mut err),
            Err(CliExit::Exception(
                "--at: At Most 1 required but received 2".to_string()
            ))
        );
    }

    #[test]
    fn tune_grids() {
        let s = small_tune_settings();
        assert_eq!(s.len(), 18);
        assert_eq!(s[0], "-m 0.600000 --at 0.400000 --rn 0.001000 --nr 0.005000");
        assert_eq!(s[1], "-m 0.600000 --at 0.400000 --rn 0.010000 --nr 0.050000");
        assert_eq!(s[17], "-m 0.900000 --at 0.600000 --rn 0.010000 --nr 0.050000");
        assert_eq!(s[6], "-m 0.750000 --at 0.400000 --rn 0.001000 --nr 0.005000");
        assert_eq!(medium_tune_settings().len(), 40);
        let l = large_tune_settings();
        assert_eq!(l.len(), 252);
        assert_eq!(l[0], "-m 0.600000 --at 0.300000 --rn 0.001000 --nr 0.005000");
        assert_eq!(l[1], "-m 0.600000 --at 0.300000 --rn 0.001000 --nr 0.010000");
        assert_eq!(l[9], "-m 0.600000 --at 0.350000 --rn 0.001000 --nr 0.005000");
        assert_eq!(l[251], "-m 0.900000 --at 0.700000 --rn 0.010000 --nr 0.050000");
    }

    #[test]
    fn help_text_shape() {
        let h = help_text("./ultra");
        assert!(
            h.starts_with(
                "
=====
"
            ) || h.starts_with(
                "
====="
            )
        );
        assert!(h.contains("Usage: ./ultra [OPTIONS] [input_file]\n"));
        assert!(h.contains("  --acgt FLOAT x 4            Expected frequency of A C G T\n"));
        assert!(h.ends_with("NIH NHGRI U24HG010136\n\n"));
    }

    #[test]
    fn numeric_conversions() {
        assert_eq!(lex_u64("0x10"), Some(16));
        assert_eq!(lex_u64("010"), Some(8));
        assert_eq!(lex_u64("08"), None);
        assert_eq!(lex_u64("-1"), None);
        assert_eq!(lex_u64("99999999999999999999"), None);
        assert_eq!(lex_i32("true"), Some(1));
        assert_eq!(lex_i32("2147483648"), None);
        assert_eq!(lex_i32(" 3"), Some(3));
        assert_eq!(lex_i64("-9223372036854775808"), Some(i64::MIN));
        assert_eq!(lex_f32("0x1"), Some(1.0));
        assert_eq!(lex_f32(" .5"), Some(0.5));
        assert_eq!(lex_f32("1e"), None);
        assert_eq!(lex_f32("abc"), None);
        assert!(lex_f32("nan").unwrap().is_nan());
        assert_eq!(lex_bool("T"), Some(true));
        assert_eq!(lex_bool("0"), Some(false));
        assert_eq!(lex_bool("maybe"), None);
        assert_eq!(lex_bool("12abc"), Some(true));
        assert_eq!(lex_bool("-1"), Some(false));
        assert_eq!(fmt_f(-0.0), "-0.000000");
    }

    const JSON_CASES: &[(&[&str], &str)] = &[
        (
            &["./ultra", "ex.fa"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-p", "20", "-i", "3", "-d", "4"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -p 20 -i 3 -d 4",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 20,
"max_insert": 3,
"max_delete": 4,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--at", "0.3"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --at 0.3",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.150000,
"c_freq": 0.350000,
"g_freq": 0.350000,
"t_freq": 0.150000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--acgt", "0.1", "0.2", "0.3", "0.4"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --acgt 0.1 0.2 0.3 0.4",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.100000,
"c_freq": 0.200000,
"g_freq": 0.300000,
"t_freq": 0.400000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--acgt", "0.3", "0.2", "0.2", "0.3", "--at", "0.9"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --acgt 0.3 0.2 0.2 0.3 --at 0.9",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.300000,
"c_freq": 0.200000,
"g_freq": 0.200000,
"t_freq": 0.300000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--matrix_buffer", "5000"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --matrix_buffer 5000",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 5000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-t", "4", "--force_threads", "--stream_stats"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -t 4 --force_threads --stream_stats",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 4,
"force_threads": true,
"threads_requested": 4,
"matrix_buffer": 20000,
"stream_stats": true,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--json", "-o", "out1"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --json -o out1",
"in_file": "ex.fa",
"out_file": "out1",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": false,
"json_out": true,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--bed", "--pval", "-o", "out2"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --bed --pval -o out2",
"in_file": "ex.fa",
"out_file": "out2",
"pval": true,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": false,
"json_out": false,
"bed_out": true,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--tsv", "--json", "--bed", "-o", "out3"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --tsv --json --bed -o out3",
"in_file": "ex.fa",
"out_file": "out3",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": true,
"bed_out": true,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--json", "--show_seq", "--show_delta", "--show_trace", "--show_logo"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --json --show_seq --show_delta --show_trace --show_logo",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": false,
"json_out": true,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": true,
"show_deltas": true,
"show_trace": true,
"show_logo_nums": true,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--suppress"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --suppress",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": true,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mask", "m.fa", "--nmask"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --mask m.fa --nmask",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": true,
"mask_file": "m.fa",
"mask_with_n": true,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-s", "-20.5", "--min_length", "15", "--min_unit", "3"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -s -20.5 --min_length 15 --min_unit 3",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -20.500000,
"min_length": 15,
"min_units": 3,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-m", "0.8", "--decay", "0.9", "--nr", "0.02", "--rn", "0.1", "--ri", "0.03", "--rd", "0.04", "--ii", "0.05", "--dd", "0.06"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -m 0.8 --decay 0.9 --nr 0.02 --rn 0.1 --ri 0.03 --rd 0.04 --ii 0.05 --dd 0.06",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.800000,
"period_decay": 0.900000,
"transition_nr": 0.020000,
"transition_rn": 0.100000,
"transition_ri": 0.030000,
"transition_rd": 0.040000,
"transition_ii": 0.050000,
"transition_dd": 0.060000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--no_split"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --no_split",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": true,
"max_split": 0,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--max_split", "5", "--split_threshold", "2.25", "--split_depth", "7", "--min_split_window", "20"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --max_split 5 --split_threshold 2.25 --split_depth 7 --min_split_window 20",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 5,
"split_threshold": 2.250000,
"split_depth": 7,
"min_split_window": 20
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-r"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -r",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--max_consensus", "50"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --max_consensus 50",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 50,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--pval_loc=2.5", "--pval_scale=1.5"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --pval_loc=2.5 --pval_scale=1.5",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 2.500000,
"p_value_scale": 1.500000,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-p", "5"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -p 5",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 5,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-p", "12", "-i", "2", "-d", "2"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -p 12 -i 2 -d 2",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 12,
"max_insert": 2,
"max_delete": 2,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--minlen", "7", "--minunit", "4", "--maxsplit", "3", "--splitval", "1.5", "--splitdepth", "9", "--minsplitwin", "30"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --minlen 7 --minunit 4 --maxsplit 3 --splitval 1.5 --splitdepth 9 --minsplitwin 30",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 7,
"min_units": 4,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 3,
"split_threshold": 1.500000,
"split_depth": 9,
"min_split_window": 30
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "--at", "0.333333"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa --at 0.333333",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.166666,
"c_freq": 0.333333,
"g_freq": 0.333333,
"t_freq": 0.166666,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-s", "1e2", "-t", "0x2"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -s 1e2 -t 0x2",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 2,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": 100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 100,
"max_insert": 10,
"max_delete": 10,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": false,
"max_split": 10,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
        (
            &["./ultra", "ex.fa", "-p", "50", "-i", "0", "-d", "0", "--nosplit"],
            r####"{"Version": "@VERSION@", 
"Parameters": {
"args": "./ultra ex.fa -p 50 -i 0 -d 0 --nosplit",
"in_file": "ex.fa",
"out_file": "",
"pval": false,
"p_value_loc": 4.272949,
"p_value_scale": 1.891360,
"p_value_freq": 0.000330,
"ultra_out": true,
"json_out": false,
"bed_out": false,
"max_consensus_period": 1000000,
"show_seq": false,
"show_deltas": false,
"show_trace": false,
"show_logo_nums": false,
"suppress_out": false,
"produce_mask": false,
"mask_file": "",
"mask_with_n": false,
"threads": 1,
"force_threads": false,
"threads_requested": 1,
"matrix_buffer": 20000,
"stream_stats": false,
"min_score": -100.000000,
"min_length": 10,
"min_units": 2,
"max_period": 50,
"max_insert": 0,
"max_delete": 0,
"a_freq": 0.250000,
"c_freq": 0.250000,
"g_freq": 0.250000,
"t_freq": 0.250000,
"match_probability": 0.700000,
"period_decay": 0.850000,
"transition_nr": 0.010000,
"transition_rn": 0.050000,
"transition_ri": 0.020000,
"transition_rd": 0.020000,
"transition_ii": 0.020000,
"transition_dd": 0.020000,
"no_split": true,
"max_split": 0,
"split_threshold": 3.500000,
"split_depth": 5,
"min_split_window": 15
}}
"####,
        ),
    ];

    const MEM_CASES: &[(&[&str], &str)] = &[
        (
            &["./ultra", "ex.fa", "--mem"],
            r####"----------------------------
Model: periods up to 100, 1991 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 16.2 MB (848 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 16.2 MB to 272.2 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "5"],
            r####"----------------------------
Model: periods up to 5, 26 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 1.7 MB (88 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 1.7 MB to 257.7 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "10", "-i", "2", "-d", "3"],
            r####"----------------------------
Model: periods up to 10, 52 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 1.7 MB (88 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 1.7 MB to 257.7 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "30"],
            r####"----------------------------
Model: periods up to 30, 521 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 5.5 MB (288 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 5.5 MB to 261.5 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "150"],
            r####"----------------------------
Model: periods up to 150, 3041 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 23.8 MB (1248 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 23.9 MB to 279.9 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "300", "-i", "0", "-d", "0"],
            r####"----------------------------
Model: periods up to 300, 301 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 45.9 MB (2408 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 46.0 MB to 302.0 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "3000", "-i", "0", "-d", "0"],
            r####"----------------------------
Model: periods up to 3000, 3001 states
Threads: 1
Matrix buffer: 48304 columns (default: 2 x the smallest the model allows, 24152)
Matrix per thread: 1.08 GB (24008 bytes per column)
Paths kept per thread inside satellite arrays: up to 4.32 GB
Estimated memory: 1.08 GB to 5.40 GB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "5000", "-i", "0", "-d", "0"],
            r####"----------------------------
Model: periods up to 5000, 5001 states
Threads: 1
Matrix buffer: 80304 columns (default: 2 x the smallest the model allows, 40152)
Matrix per thread: 2.99 GB (40008 bytes per column)
Paths kept per thread inside satellite arrays: up to 11.97 GB
Estimated memory: 2.99 GB to 14.96 GB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "10000", "-i", "0", "-d", "0"],
            r####"----------------------------
Model: periods up to 10000, 10001 states
Threads: 1
Matrix buffer: 160304 columns (default: 2 x the smallest the model allows, 80152)
Matrix per thread: 11.94 GB (80008 bytes per column)
Paths kept per thread inside satellite arrays: up to 47.78 GB
Estimated memory: 11.95 GB to 59.72 GB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-t", "4"],
            r####"----------------------------
Model: periods up to 100, 1991 states
Threads: 4
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 16.2 MB (848 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 87.8 MB to 1.09 GB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--matrix_buffer", "10"],
            r####"----------------------------
Model: periods up to 100, 1991 states
Threads: 1
Matrix buffer: 2544 columns (set with --matrix_buffer)
Matrix per thread: 2.1 MB (848 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 2.1 MB to 258.1 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-r"],
            r####"----------------------------
Model: periods up to 100, 1991 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 16.2 MB (848 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 16.2 MB to 272.2 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--matrix_buffer", "777777"],
            r####"----------------------------
Model: periods up to 100, 1991 states
Threads: 1
Matrix buffer: 777777 columns (set with --matrix_buffer)
Matrix per thread: 629.0 MB (848 bytes per column)
Paths kept per thread inside satellite arrays: up to 2.34 GB
Estimated memory: 630.5 MB to 2.96 GB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "2"],
            r####"----------------------------
Model: periods up to 2, 5 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 1.2 MB (64 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 1.3 MB to 257.3 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "1", "-i", "0", "-d", "0"],
            r####"----------------------------
Model: periods up to 1, 2 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 313 KB (16 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 352 KB to 256.3 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-t", "3", "--matrix_buffer", "5", "-p", "7", "-i", "1", "-d", "20"],
            r####"----------------------------
Model: periods up to 7, 35 states
Threads: 3
Matrix buffer: 312 columns (set with --matrix_buffer)
Matrix per thread: 32 KB (104 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 1.05 GB to 1.80 GB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "100", "-i", "100", "-d", "100"],
            r####"----------------------------
Model: periods up to 100, 10001 states
Threads: 1
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 16.3 MB (848 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 16.3 MB to 272.3 MB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "40", "-i", "50", "-d", "3", "-t", "8"],
            r####"----------------------------
Model: periods up to 40, 935 states
Threads: 8
Matrix buffer: 20000 columns (default: at least 20000 columns)
Matrix per thread: 7.0 MB (368 bytes per column)
Paths kept per thread inside satellite arrays: up to 256.0 MB
Estimated memory: 141.4 MB to 2.14 GB
----------------------------
*Most sequence needs about the low end (plus some MB for the program); long satellite arrays can take up to the high end
*Results can depend on the matrix buffer and threads only inside repeats whose paths outgrow the memory kept for them (forced commits, counted by --stream_stats); a larger buffer uses more memory, not more time
============================
"####,
        ),
    ];

    const PARSE_CASES: &[(&[&str], &str, &str)] = &[
        (&["./ultra", "--help"], "Help", r####""####),
        (&["./ultra", "-h"], "Help", r####""####),
        (&["./ultra", "ex.fa", "--mem", "-h"], "Help", r####""####),
        (&["./ultra", "--version"], "Version", r####""####),
        (
            &["./ultra", "--bogus"],
            "Extras",
            r####"The following argument was not expected: --bogus"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--bogus"],
            "Extras",
            r####"The following argument was not expected: --bogus"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-x"],
            "Extras",
            r####"The following argument was not expected: -x"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-pt", "5"],
            "Fail",
            r####"Argument '-pt' is not allowed (long arguments begin with --, filenames may not begin with -)
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p5"],
            "Fail",
            r####"Argument '-p5' is not allowed (long arguments begin with --, filenames may not begin with -)
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-o=x"],
            "Fail",
            r####"Argument '-o=x' is not allowed (long arguments begin with --, filenames may not begin with -)
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-rc"],
            "Fail",
            r####"Argument '-rc' is not allowed (long arguments begin with --, filenames may not begin with -)
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--Mem"],
            "Extras",
            r####"The following argument was not expected: --Mem"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--me"],
            "Extras",
            r####"The following argument was not expected: --me"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "extra"],
            "Extras",
            r####"The following argument was not expected: extra"####,
        ),
        (
            &["./ultra", "ex.fa", "extra", "--mem"],
            "Extras",
            r####"The following argument was not expected: extra"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-"],
            "Extras",
            r####"The following argument was not expected: -"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--", "-x"],
            "Extras",
            r####"The following arguments were not expected: -x --"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "--", "extra"],
            "Extras",
            r####"The following arguments were not expected: extra --"####,
        ),
        (&["./ultra", "--mem", "--", "ex.fa"], "Ok", r####""####),
        (&["./ultra", "--mem", "-5"], "Ok", r####""####),
        (
            &["./ultra", "--mem", "-.5"],
            "Extras",
            r####"The following argument was not expected: -.5"####,
        ),
        (
            &["./ultra", "--mem", "-_a"],
            "Extras",
            r####"The following argument was not expected: -_a"####,
        ),
        (
            &["./ultra", "--mem", "--5"],
            "Extras",
            r####"The following argument was not expected: --5"####,
        ),
        (
            &["./ultra", "--mem", "--=x"],
            "Extras",
            r####"The following argument was not expected: --=x"####,
        ),
        (&["./ultra", "--mem"], "Ok", r####""####),
        (&["./ultra", "ex.fa"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem=false"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem=maybe"],
            "Exc",
            r####"Could not convert: --mem = maybe"####,
        ),
        (&["./ultra", "ex.fa", "--mem=yes"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem="], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem=0"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem=12abc"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem=-1"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem=T"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem=n"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--mem=false"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem=false", "--mem"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "abc"],
            "Exc",
            r####"Could not convert: --period = abc"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "-5"],
            "Exc",
            r####"Could not convert: --period = -5"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "5.0"],
            "Exc",
            r####"Could not convert: --period = 5.0"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "1e2"],
            "Exc",
            r####"Could not convert: --period = 1e2"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "-p", "0x10"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "-p", "010"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "08"],
            "Exc",
            r####"Could not convert: --period = 08"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", ""],
            "Fail",
            r####"--period must be at least 1
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "0"],
            "Fail",
            r####"--period must be at least 1
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "true"],
            "Exc",
            r####"Could not convert: --period = true"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "99999999999999999999"],
            "Exc",
            r####"Could not convert: --period = 99999999999999999999"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "-t", "true"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "-t", "99999999999"],
            "Exc",
            r####"Could not convert: --threads = 99999999999"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-t", "-1"],
            "Fail",
            r####"--threads must be at least 1.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-t", "0"],
            "Fail",
            r####"--threads must be at least 1.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--windows", "-1"],
            "Fail",
            r####"--windows was removed in ULTRA 1.4: each sequence is now analyzed as one continuous stream instead of overlapping windows. Remove --windows from the command line.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--windows", "0", "-t", "1"],
            "Fail",
            r####"--windows was removed in ULTRA 1.4: each sequence is now analyzed as one continuous stream instead of overlapping windows. Remove --windows from the command line.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-t", "2", "--windows", "1"],
            "Fail",
            r####"--windows was removed in ULTRA 1.4: each sequence is now analyzed as one continuous stream instead of overlapping windows. Remove --windows from the command line.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "5", "-p", "6"],
            "Exc",
            r####"--period: At Most 1 required but received 2"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "5", "--period", "6"],
            "Exc",
            r####"--period: At Most 1 required but received 2"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--period=5", "--period=6"],
            "Exc",
            r####"--period: At Most 1 required but received 2"####,
        ),
        (
            &["./ultra",
                "ex.fa",
                "--mem",
                "--winsize",
                "50",
                "--win_size",
                "60",
                "-p",
                "3",
            ],
            "Fail",
            r####"--winsize is no longer supported: in ULTRA 1.3 it set the length of the overlapping windows a sequence was cut into, which no longer exist.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--winsize", "abc"],
            "Fail",
            r####"--winsize is no longer supported: in ULTRA 1.3 it set the length of the overlapping windows a sequence was cut into, which no longer exist.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--minlen", "abc"],
            "Exc",
            r####"Could not convert:  = abc"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--at", "0.3", "--at", "0.4"],
            "Exc",
            r####"--at: At Most 1 required but received 2"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-o"],
            "Exc",
            r####"--out: 1 required TEXT missing"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-o", "--json"],
            "Exc",
            r####"--out: 1 required TEXT missing"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p"],
            "Exc",
            r####"--period: 1 required UINT missing"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--period="],
            "Exc",
            r####"--period: 1 required UINT missing"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--period=", "7"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "--at", "1.5"],
            "Fail",
            r####"--at must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--at", "-0.1"],
            "Fail",
            r####"--at must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--at", "abc"],
            "Exc",
            r####"Could not convert: --at = abc"####,
        ),
        // The C++ accepts NaN here (no range comparison fails for it); the
        // port rejects it.
        (&["./ultra", "ex.fa", "--mem", "--at", "nan"], "Fail", r####"--at must be a number
"####),
        (
            &["./ultra", "ex.fa", "--mem", "--at", "inf"],
            "Fail",
            r####"--at must be >= 0.0 and <= 1.0
"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--at", "0x1"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--at", " 0.5"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--at", ""], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "-s", "inf"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "-s", "-50"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "-s", "-50", "--score=-3"],
            "Exc",
            r####"--score: At Most 1 required but received 2"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-s=-3"],
            "Fail",
            r####"Argument '-s=-3' is not allowed (long arguments begin with --, filenames may not begin with -)
"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--score=-3"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--pval_loc", "3.0"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "--pval_loc"],
            "Exc",
            r####"--pval_loc: 1 required FLOAT missing"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--pval_loc", "--pval_loc"],
            "Exc",
            // The C++ takes the second --pval_loc for the value
            r####"--pval_loc: 1 required FLOAT missing"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--pval_loc=1"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "--pval_loc=x"],
            "Exc",
            r####"Could not convert: --pval_loc = x"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.1", "0.2", "0.3", "0.4"],
            "Ok",
            r####""####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.1", "0.2", "0.3"],
            "Exc",
            r####"--acgt: At least 4 required but received 3"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.1", "0.2", "0.3", "0.4", "0.5"],
            "Exc",
            r####"--acgt: At Most 4 required but received 5"####,
        ),
        (
            &[
                "./ultra", "ex.fa", "--mem", "--acgt", "0.1", "0.2", "0.3", "0.4", "extra",
            ],
            "Exc",
            r####"--acgt: At Most 4 required but received 5"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt=0.1", "0.2", "0.3", "0.4"],
            "Ok",
            r####""####,
        ),
        (
            &[
                "./ultra", "ex.fa", "--mem", "--acgt", "0.25", "0.25", "0.25", "0.25", "--acgt", "0.1", "0.2", "0.3",
                "0.4",
            ],
            "Exc",
            r####"--acgt: At Most 4 required but received 8"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.25", "-0.25", "0.5", "0.5"],
            "Fail",
            r####"--acgt argument [1] must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &[
                "./ultra", "ex.fa", "--mem", "--acgt", "0.25", "0.25", "0.25", "0.25", "--", "extra",
            ],
            "Extras",
            r####"The following argument was not expected: extra"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt"],
            "Exc",
            r####"--acgt: 1 required FLOAT missing"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.5"],
            "Exc",
            r####"--acgt: At least 4 required but received 1"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.25", "0.25", "0.25", "abc"],
            "Exc",
            r####"Could not convert: --acgt = 0.25,0.25,0.25,abc"####,
        ),
        (
            // Upstream 1.2.2 accepts this sum of 0.4 (integer abs()).
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.1", "0.1", "0.1", "0.1"],
            "Fail",
            r####"--acgt arguments must sum to 1.0 +/- 0.001
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.9", "0.9", "0.9", "0.9"],
            "Fail",
            r####"--acgt arguments must sum to 1.0 +/- 0.001
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "1", "1", "1", "1"],
            "Fail",
            r####"--acgt arguments must sum to 1.0 +/- 0.001
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0", "0", "0", "0"],
            "Fail",
            r####"--acgt arguments must sum to 1.0 +/- 0.001
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "2", "-1", "0", "0"],
            "Fail",
            r####"--acgt argument [0] must be >= 0.0 and <= 1.0
--acgt argument [1] must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--acgt", "0.5", "0.5", "0.5", "-0.5"],
            "Fail",
            r####"--acgt argument [3] must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "--mem", "--acgt", "0.25", "0.25", "0.25", "0.25", "ex.fa"],
            "Exc",
            r####"--acgt: At Most 4 required but received 5"####,
        ),
        (
            &[
                "./ultra", "--mem", "--acgt", "0.25", "0.25", "0.25", "0.25", "--", "ex.fa",
            ],
            "Ok",
            r####""####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--json", "--suppress"],
            "Fail",
            r####"--suppress is incompatible with --tsv, --json, and --bed
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tsv", "--suppress"],
            "Fail",
            r####"--suppress is incompatible with --tsv, --json, and --bed
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--bed", "--suppress"],
            "Fail",
            r####"--suppress is incompatible with --tsv, --json, and --bed
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tsv", "--json"],
            "Fail",
            r####"Output file path must be provided when using multiple output formats .
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tsv", "--json", "-o", "x"],
            "Ok",
            r####""####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--show_delta"],
            "Fail",
            r####"--show_delta is only available with --json
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--show_trace"],
            "Fail",
            r####"--show_trace is only available with --json
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--show_logo"],
            "Fail",
            r####"--show_logo is only available with --json
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--showdelta", "--showtrace", "--showlogo"],
            "Fail",
            r####"--show_delta is only available with --json
--show_trace is only available with --json
--show_logo is only available with --json
"####,
        ),
        (
            &["./ultra",
                "ex.fa",
                "--mem",
                "--json",
                "--showdelta",
                "--showtrace",
                "--showlogo",
                "--showwid",
            ],
            "Fail",
            r####"--showwid was removed in ULTRA 1.4: each sequence is now analyzed as one continuous stream instead of overlapping windows. Remove --showwid from the command line.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--nmask"],
            "Fail",
            r####"--nmask requires an output file path provided to --mask
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--nmask", "--mask", "m.fa"],
            "Ok",
            r####""####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--win_size", "5", "-p", "10"],
            "Fail",
            r####"--win_size is no longer supported: in ULTRA 1.3 it set the length of the overlapping windows a sequence was cut into, which no longer exist.
"####,
        ),
        // The C++ accepts this and then misbehaves; the port rejects it.
        (
            &["./ultra", "ex.fa", "--mem", "--win_size", "-5", "-p", "10"],
            "Fail",
            r####"--win_size is no longer supported: in ULTRA 1.3 it set the length of the overlapping windows a sequence was cut into, which no longer exist.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--win_size", "-1", "-p", "10"],
            "Fail",
            r####"--win_size is no longer supported: in ULTRA 1.3 it set the length of the overlapping windows a sequence was cut into, which no longer exist.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--win_size", "10", "-p", "10"],
            "Fail",
            r####"--win_size is no longer supported: in ULTRA 1.3 it set the length of the overlapping windows a sequence was cut into, which no longer exist.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-m", "0"],
            "Fail",
            r####"--match must be > 0.0 and <= 1.0
"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "-m", "1"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "-m", "1.1"],
            "Fail",
            r####"--match must be > 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--decay", "0"],
            "Fail",
            r####"--decay must be > 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--decay", "1.01"],
            "Fail",
            r####"--decay must be > 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--nr", "-0.5"],
            "Fail",
            r####"--nr must be >= 0.0 and < 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--rn", "2"],
            "Fail",
            r####"--rn must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--ri", "2"],
            "Fail",
            r####"--ri must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--rd", "2"],
            "Fail",
            r####"--rd must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--ii", "2"],
            "Fail",
            r####"--ii must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--dd", "2"],
            "Fail",
            r####"--dd must be >= 0.0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--split_threshold", "0"],
            "Fail",
            r####"--split_threshold must be > 0.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--splitval", "-1"],
            "Fail",
            r####"--split_threshold must be > 0.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tune_fdr", "2"],
            "Fail",
            r####"--tune_fdr must be >= 0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tune_fdr", "-0.1"],
            "Fail",
            r####"--tune_fdr must be >= 0 and <= 1.0
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tune_fdr", "abc"],
            "Exc",
            r####"Could not convert: --tune_fdr = abc"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tune_medium", "--tune_large"],
            "Fail",
            r####"Cannot use both --tune_medium and --tune_large
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tune_medium", "--tune_file", "x"],
            "Fail",
            r####"Cannot use both --tune_file and (--tune_medium or --tune_large).
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--tune_large", "--tune_file", "x"],
            "Fail",
            r####"Cannot use both --tune_file and (--tune_medium or --tune_large).
"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--tune_file", "x"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--tune_file", ""], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--tune_only"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--tune_indel"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--tune_indels"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--cite"], "Cite", r####""####),
        (&["./ultra", "--cite"], "Cite", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "-h", "-p", "abc"],
            "Exc",
            r####"Could not convert: --period = abc"####,
        ),
        (
            &["./ultra", "ex.fa", "-p", "abc", "-h"],
            "Exc",
            r####"Could not convert: --period = abc"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p", "5", "-t", "abc", "-h"],
            "Exc",
            r####"Could not convert: --threads = abc"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-p"],
            "Exc",
            r####"--period: 1 required UINT missing"####,
        ),
        (
            &["./ultra", "-p", "abc", "ex.fa", "--mem"],
            "Exc",
            r####"Could not convert: --period = abc"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--hs"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "--hidesettings", "--hide_settings"],
            "Ok",
            r####""####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--readall", "-r"], "Ok", r####""####),
        (&["./ultra", "ex.fa", "--mem", "--read_all=false", "--readall"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "--max_consensus", "-1"],
            "Ok",
            r####""####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--max_consensus", "99999999999"],
            "Exc",
            r####"Could not convert: --max_consensus = 99999999999"####,
        ),
        (&["./ultra", "ex.fa", "--mem", "--max_split", "-3"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "--mem", "--min_length", "-1"],
            "Exc",
            r####"Could not convert: --min_length = -1"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-d", "5.5"],
            "Exc",
            r####"Could not convert: --deletes = 5.5"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "-i", "abc"],
            "Exc",
            r####"Could not convert: --inserts = abc"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--overlap", "abc"],
            "Fail",
            r####"--overlap was removed in ULTRA 1.4: each sequence is now analyzed as one continuous stream instead of overlapping windows. Remove --overlap from the command line.
"####,
        ),
        // The C++ accepts this and then panics; the port rejects it.
        (
            &["./ultra", "ex.fa", "--mem", "--overlap", "-7"],
            "Fail",
            r####"--overlap was removed in ULTRA 1.4: each sequence is now analyzed as one continuous stream instead of overlapping windows. Remove --overlap from the command line.
"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--min_split_window", "abc"],
            "Exc",
            r####"Could not convert: --min_split_window = abc"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "--split_depth", "-2"],
            "Exc",
            r####"Could not convert: --split_depth = -2"####,
        ),
        (
            &["./ultra", "ex.fa", "--mem", "/dev/null", "/dev/null"],
            "Extras",
            r####"The following arguments were not expected: /dev/null /dev/null"####,
        ),
        (&["./ultra", "-p", "5", "ex.fa", "--mem"], "Ok", r####""####),
        (
            &["./ultra", "ex.fa", "-p", "5", "-p", "6"],
            "Exc",
            r####"--period: At Most 1 required but received 2"####,
        ),
    ];
}
