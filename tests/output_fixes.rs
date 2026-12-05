//! End-to-end checks of bugs fixed in this port (the C++ had them), and of
//! repeats that cross a commit of the matrix buffer or a boundary between
//! threads: output that depended on when repeats were written, masking
//! before the first header, tuning runs emptying the -o file, a closed
//! stdout, and non-UTF-8 arguments. Needs no C++ binary.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// xorshift64*, as in `determinism.rs`.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(self.next() % 4) as usize]).collect()
    }
    /// `copies` copies of `unit` with about 1 in 12 bases substituted,
    /// dropped or doubled.
    fn noisy(&mut self, unit: &[u8], copies: usize) -> Vec<u8> {
        let mut out = Vec::new();
        for _ in 0..copies {
            for &b in unit {
                match self.next() % 36 {
                    0 => {}
                    1 => {
                        out.push(b);
                        out.push(b"ACGT"[(self.next() % 4) as usize]);
                    }
                    2 => out.push(b"ACGT"[(self.next() % 4) as usize]),
                    _ => out.push(b),
                }
            }
        }
        out
    }
}

fn dir(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("output_fixes").join(name);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

/// The TSV rows (`-c --hs`), split into fields.
fn rows(input: &Path, args: &[&str]) -> Vec<Vec<String>> {
    let out = Command::new(env!("CARGO_BIN_EXE_ultra"))
        .args(["--tsv", "-c", "--hs"])
        .args(args)
        .arg(input)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("s\t"))
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

/// A noisy array much longer than the matrix buffer stays open over many
/// commits and is built in one piece: the same record as with a buffer that
/// holds it all. Across a boundary between threads it is joined from the
/// two streams' parts, with the same counts and nearly the same score.
#[test]
fn a_repeat_across_commits_and_threads_keeps_its_counts_and_score() {
    let d = dir("boundary");
    let mut rng = Rng(0x5eed_1234_9876_0001);
    let unit = rng.bases(10);
    let mut s = rng.bases(20_000);
    s.extend(rng.noisy(&unit, 3_000));
    s.extend(rng.bases(20_000));
    let input = d.join("cross.fa");
    fs::write(&input, [b">s\n".as_slice(), &s, b"\n"].concat()).unwrap();

    let long = |rows: Vec<Vec<String>>| -> Vec<String> {
        let r: Vec<_> = rows.into_iter().filter(|r| r[2].parse::<usize>().unwrap() - r[1].parse::<usize>().unwrap() > 20_000).collect();
        assert_eq!(r.len(), 1, "{r:?}");
        r[0].clone()
    };
    let whole = long(rows(&input, &["--matrix_buffer", "100000"]));
    for args in [&["--matrix_buffer", "1"][..], &["-t", "4", "--force_threads"]] {
        let other = long(rows(&input, args));
        // Every column, the score too (scores are exact sums)
        assert_eq!(other, whole, "{args:?}");
    }
}

/// What ultra writes to stdout for `args` and `input`.
fn ultra_stdout(args: &[&str], input: &Path) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_ultra"))
        .args(args)
        .arg(input)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8(out.stdout).unwrap()
}

/// `-r` is ignored with a warning (ULTRA 1.4 reads every sequence as one
/// stream): the repeats are those of a run without it.
#[test]
fn read_all_is_ignored() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/example_1.fa");
    let streamed = ultra_stdout(&["-t", "1", "--hs"], &input);
    assert!(streamed.lines().count() > 2, "no repeats in:\n{streamed}");
    for r in ["-r", "--read_all"] {
        let out = Command::new(env!("CARGO_BIN_EXE_ultra")).args(["-t", "1", "--hs", r]).arg(&input).output().unwrap();
        assert!(out.status.success());
        assert_eq!(String::from_utf8(out.stdout).unwrap(), streamed);
        assert!(String::from_utf8_lossy(&out.stderr).contains(&format!("Warning: {r} is deprecated and ignored")));
    }
}

/// Each batch of repeats handed to the output can still be joined with the
/// next (the first period of a repeat reaches back over the end of the one
/// before), so the records must not depend on how the input was cut into
/// batches or when they are written. The test compares four runs.
#[test]
fn output_does_not_depend_on_when_repeats_are_written() {
    let d = dir("run_order");
    let mut rng = Rng(0x5eed_1234_9876_0004);
    // An array every 250 bases.
    let mut s = Vec::new();
    for boundary in (250..=750_000).step_by(250) {
        let filler = rng.bases(boundary - 30 - s.len());
        s.extend(filler);
        let unit_len = 2 + (rng.next() % 4) as usize;
        let unit = rng.bases(unit_len);
        for _ in 0..90 / unit_len {
            s.extend_from_slice(&unit);
        }
    }
    s.extend(rng.bases(100));
    let input = d.join("starts_in_overlaps.fa");
    fs::write(&input, [b">s\n".as_slice(), &s, b"\n"].concat()).unwrap();

    // The record lines (a run with another buffer sums the scores from
    // other offsets: exactly the same, as scores are integers).
    let run = |order: &[&str]| -> Vec<String> {
        let fixed = ["--tsv", "-c", "--hs", "-p", "6"];
        let text = ultra_stdout(&[order, &fixed].concat(), &input);
        text.lines().filter(|l| l.starts_with("s\t")).map(str::to_string).collect()
    };
    let streamed = run(&["-t", "1"]);
    // A streaming run starts writing once it holds more than 2,000
    // repeats, so this one writes some before it has read the last window.
    assert!(streamed.len() > 2500, "{} records", streamed.len());
    for order in [
        &["-t", "1", "--disable_streaming_out"][..],
        // the smallest buffer: windows (batches) of a few hundred bases
        &["-t", "1", "--matrix_buffer", "1"],
        &["-t", "1", "--matrix_buffer", "1", "--disable_streaming_out"],
    ] {
        let got = run(order);
        assert_eq!(got.len(), streamed.len(), "{order:?}");
        for (g, w) in got.iter().zip(&streamed) {
            assert_eq!(g, w, "output with {order:?} differs from -t 1");
        }
    }
}

/// One record of `--json -c --show_trace --show_delta`.
struct JsonRecord {
    start: usize,
    length: usize,
    period: usize,
    score: f64,
    insertions: usize,
    deletions: usize,
    traceback: String,
    deltas: Vec<f64>,
}

impl JsonRecord {
    /// Score minus the sum of the score changes.
    fn score_beyond_deltas(&self) -> f64 {
        self.score - self.deltas.iter().sum::<f64>()
    }
}

fn json_records(input: &Path, args: &[&str]) -> Vec<JsonRecord> {
    let fixed = ["--json", "-c", "--hs", "--show_trace", "--show_delta"];
    let text = ultra_stdout(&[&fixed, args].concat(), input);
    let mut records = Vec::new();
    for record in text.split("{\"SequenceName\"").skip(1) {
        // The value on the first line that starts with the key. The
        // subrepeats' keys do not start a line.
        let field = |key: &str| -> &str {
            let tag = format!("\n\"{key}\": ");
            let from = record.find(&tag).unwrap_or_else(|| panic!("no {key} in {record}")) + tag.len();
            let line = record[from..].lines().next().unwrap();
            line.trim_end_matches(|c| ",}]\"".contains(c)).trim_start_matches(|c| "[\"".contains(c))
        };
        records.push(JsonRecord {
            start: field("Start").parse().unwrap(),
            length: field("Length").parse().unwrap(),
            period: field("Period").parse().unwrap(),
            score: field("Score").parse().unwrap(),
            insertions: field("Insertions").parse().unwrap(),
            deletions: field("Deletions").parse().unwrap(),
            traceback: field("Traceback").to_string(),
            deltas: field("PositionScoreDeltas").split(',').map(|x| x.parse().unwrap()).collect(),
        });
    }
    records
}

/// A record built over commits of a small buffer, or joined across a
/// boundary between threads, describes one alignment: its traceback shows
/// the insertions and deletions it counts, and its score differs from the
/// sum of its score changes by as much as it does when the buffer holds the
/// whole sequence. (ULTRA 1.3 stitched the counts and the score at the end of
/// the first piece of a join, and the traceback and the score changes at the
/// start of the second.)
#[test]
fn a_joined_record_describes_one_alignment() {
    let d = dir("one_alignment");
    let mut rng = Rng(0x5eed_1234_9876_0005);
    let mut s = rng.bases(300);
    for _ in 0..80 {
        let unit_len = 7 + (rng.next() % 9) as usize;
        let unit = rng.bases(unit_len);
        s.extend(rng.noisy(&unit, 1200 / unit_len));
        s.extend(rng.bases(300));
    }
    let input = d.join("arrays.fa");
    fs::write(&input, [b">s\n".as_slice(), &s, b"\n"].concat()).unwrap();

    // A buffer that holds the whole sequence.
    let whole = json_records(&input, &["--matrix_buffer", "200000"]);
    for args in [&["--matrix_buffer", "1"][..], &["-t", "4", "--force_threads"]] {
        let split = json_records(&input, args);
        let mut compared = 0;
        for r in &split {
            let at = format!("{args:?}: the record at {}", r.start);
            assert_eq!(r.traceback.len(), r.length, "{at}");
            assert_eq!(r.deltas.len(), r.length, "{at}");
            assert_eq!(r.traceback.matches('I').count(), r.insertions, "{at}: {}", r.traceback);
            assert_eq!(r.traceback.matches('D').count(), r.deletions, "{at}: {}", r.traceback);
            let same = |w: &&JsonRecord| (w.start, w.length, w.period) == (r.start, r.length, r.period);
            if let Some(w) = whole.iter().find(same) {
                let (a, b) = (r.score_beyond_deltas(), w.score_beyond_deltas());
                assert!((a - b).abs() < 0.05, "{at}: {a}, {b} with the whole sequence in the buffer");
                compared += 1;
            }
        }
        assert!(compared >= 60, "{args:?}: {compared} records compared");
    }
}

/// A long-period array whose copies hold a microsatellite, across a
/// boundary between threads: one record, as with one thread.
#[test]
fn a_long_period_array_across_threads_is_one_record() {
    let d = dir("other_period");
    let mut rng = Rng(0x5eed_1234_9876_0002);
    // A period-51 unit with a CAG run in it.
    let mut unit = rng.bases(15);
    unit.extend_from_slice(b"CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG");
    unit.extend(rng.bases(3));
    let mut s = rng.bases(10_000);
    for _ in 0..800 {
        s.extend_from_slice(&unit);
    }
    s.extend(rng.bases(10_000));
    let input = d.join("sat.fa");
    fs::write(&input, [b">s\n".as_slice(), &s, b"\n"].concat()).unwrap();

    let periods = |rows: &[Vec<String>]| rows.iter().filter(|r| r[3] == "51").map(|r| r[1..3].to_vec()).collect::<Vec<_>>();
    let whole = rows(&input, &[]);
    let threaded = rows(&input, &["-t", "3", "--force_threads"]);
    assert_eq!(periods(&whole).len(), 1, "one period-51 record: {whole:?}");
    assert_eq!(periods(&threaded), periods(&whole), "{threaded:?} vs {whole:?}");
}

/// Sequence before the first header is read as record 0 and its repeats
/// are reported, so --mask masks them.
#[test]
fn sequence_before_the_first_header_is_masked() {
    let d = dir("no_header");
    let mut rng = Rng(0x5eed_1234_9876_0003);
    let mut s = rng.bases(200);
    for _ in 0..30 {
        s.extend_from_slice(b"ACGTT");
    }
    s.extend(rng.bases(200));
    let input = d.join("nohdr.fa");
    fs::write(&input, [s.as_slice(), b"\n"].concat()).unwrap();
    let masked = d.join("masked.fa");
    let out = Command::new(env!("CARGO_BIN_EXE_ultra"))
        .args(["-t", "1", "--hs", "--mask"])
        .arg(&masked)
        .arg(&input)
        .output()
        .unwrap();
    assert!(out.status.success());
    let text = String::from_utf8(out.stdout).unwrap();
    let row = text.lines().find(|l| l.starts_with('\t')).expect("a repeat in the headerless record");
    let f: Vec<&str> = row.split('\t').collect();
    let (start, end): (usize, usize) = (f[1].parse().unwrap(), f[2].parse().unwrap());
    let m = fs::read(&masked).unwrap();
    let lower: Vec<usize> = (0..s.len()).filter(|&i| m[i].is_ascii_lowercase()).collect();
    assert_eq!(lower, (start..end).collect::<Vec<_>>());
}

/// Tuning runs must not open the -o file: with --tune_only it is not written
/// at all, so what was there stays.
#[test]
fn tuning_leaves_the_output_file_alone() {
    let d = dir("tune_only");
    let out = d.join("res.tsv");
    fs::write(&out, "precious\n").unwrap();
    let input = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/example_1.fa");
    let status = Command::new(env!("CARGO_BIN_EXE_ultra"))
        .args(["-t", "1", "--tune_only", "-o"])
        .arg(&out)
        .arg(&input)
        .output()
        .unwrap();
    assert!(status.status.success());
    assert_eq!(fs::read_to_string(&out).unwrap(), "precious\n");
}

/// A reader that goes away (`ultra ... | head -1`) ends ultra quietly with
/// status 141, as SIGPIPE ends the C++, instead of a panic. (The memory
/// estimate goes to stderr first.)
#[test]
fn a_closed_stdout_ends_quietly() {
    use std::io::Read;
    use std::process::Stdio;
    // More output than a pipe holds, so that ultra is still writing when
    // the reader goes.
    let d = dir("closed_stdout");
    let mut rng = Rng(0x5eed_1234_9876_0006);
    let mut s = Vec::new();
    for _ in 0..4000 {
        s.extend(rng.bases(150));
        s.extend_from_slice(&b"CAG".repeat(20));
    }
    let input = d.join("many.fa");
    fs::write(&input, [b">s\n".as_slice(), &s, b"\n"].concat()).unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_ultra"))
        .args(["-t", "1", "--hs", "-p", "4"])
        .arg(&input)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut first = [0u8; 1];
    child.stdout.take().unwrap().read_exact(&mut first).unwrap();
    // The pipe's read end is dropped here.
    let out = child.wait_with_output().unwrap();
    assert_eq!(out.status.code(), Some(141), "{}", String::from_utf8_lossy(&out.stderr));
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.ends_with("============================\n") && !err.contains("panicked"), "{err}");
}

/// A non-UTF-8 argument is an error, not silently replaced characters.
#[test]
fn non_utf8_arguments_are_rejected() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;
    let out = Command::new(env!("CARGO_BIN_EXE_ultra"))
        .arg(OsStr::from_bytes(b"seq\xff.fa"))
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(255));
    assert!(String::from_utf8_lossy(&out.stderr).contains("is not valid UTF-8"));
}

/// Output to a closed stdout (`ultra in.fa >&-`) is an error, as in the C++,
/// not lost silently with status 0; stdout sent to /dev/null by the shell
/// still works, write only or read and write (as Python's
/// `subprocess.DEVNULL` opens it).
#[cfg(unix)]
#[test]
fn a_closed_stdout_is_a_write_error() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/example_1.fa");
    let run = |redirect: &str| {
        Command::new("sh")
            .arg("-c")
            .arg(format!("exec \"$0\" \"$1\" {redirect}"))
            .arg(env!("CARGO_BIN_EXE_ultra"))
            .arg(&input)
            .output()
            .unwrap()
    };
    let closed = run(">&-");
    assert_eq!(closed.status.code(), Some(255));
    assert!(String::from_utf8_lossy(&closed.stderr).contains("Error writing output: Bad file descriptor"));
    for redirect in [">/dev/null", "1<>/dev/null"] {
        let null = run(redirect);
        assert_eq!(null.status.code(), Some(0), "{redirect}: {}", String::from_utf8_lossy(&null.stderr));
    }
}

/// A `-p` too large for the 32-bit scores is refused with the largest period
/// the settings support, and that period itself is accepted.
#[test]
fn too_large_a_period_names_the_largest_supported() {
    let mem = |args: &[&str]| Command::new(env!("CARGO_BIN_EXE_ultra")).arg("--mem").args(args).output().unwrap();
    for extra in [&[][..], &["-m", "0.9"][..]] {
        let out = mem(&[&["-p", "100000"][..], extra].concat());
        assert_eq!(out.status.code(), Some(2));
        let err = String::from_utf8_lossy(&out.stderr);
        let start = "Error: -p 100000 is too large for these settings: the largest period they support is ";
        let largest: u64 = err.trim().strip_prefix(start).unwrap_or_else(|| panic!("{err}")).parse().unwrap();
        assert!(mem(&[&["-p", &largest.to_string()][..], extra].concat()).status.success(), "-p {largest}");
        assert_eq!(mem(&[&["-p", &(largest + 1).to_string()][..], extra].concat()).status.code(), Some(2), "-p {}", largest + 1);
    }
}
