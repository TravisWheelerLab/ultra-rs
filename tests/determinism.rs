//! `-t N` must write what `-t 1` writes, byte for byte: ULTRA 1.4 cuts each
//! sequence into chunks that the threads analyse at once and joins them
//! where their paths meet, and since 1.4.1 its scores are exact integers, so
//! nothing depends on where the joins are or how fast the threads go. Needs
//! no C++ binary.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// xorshift64*: a small deterministic generator for the test input.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4) as usize]
    }
}

/// Random background with noisy tandem repeats, several records.
fn input_fasta() -> Vec<u8> {
    let mut rng = Rng(0x5EED_1234_ABCD_0001);
    let mut out = Vec::new();
    for s in 0..3 {
        let mut seq = Vec::new();
        while seq.len() < 30_000 {
            for _ in 0..(50 + rng.below(800)) {
                seq.push(rng.base());
            }
            let period = 1 + rng.below(12) as usize;
            let unit: Vec<u8> = (0..period).map(|_| rng.base()).collect();
            for k in 0..period * (4 + rng.below(30) as usize) {
                let b = if rng.below(100) < 4 {
                    rng.base()
                } else {
                    unit[k % period]
                };
                seq.push(b);
            }
        }
        out.extend_from_slice(format!(">seq{s}\n").as_bytes());
        for chunk in seq.chunks(70) {
            out.extend_from_slice(chunk);
            out.push(b'\n');
        }
    }
    out
}

/// `input_fasta`, and a record of long arrays with little variation (a
/// homopolymer among them), where many paths stay alive for a long way.
fn input_fasta_with_long_arrays() -> Vec<u8> {
    let mut out = input_fasta();
    let mut rng = Rng(0x5EED_1234_ABCD_0002);
    let mut seq = Vec::new();
    for unit in [&b"A"[..], b"CA", b"GTT", b"ACGT", b"TTAGG", b"CAG"] {
        for _ in 0..(300 + rng.below(300)) {
            seq.push(rng.base());
        }
        for k in 0..2000 + rng.below(2000) as usize {
            let b = if rng.below(1000) < 3 { rng.base() } else { unit[k % unit.len()] };
            seq.push(b);
        }
    }
    out.extend_from_slice(b">arrays\n");
    for chunk in seq.chunks(70) {
        out.extend_from_slice(chunk);
        out.push(b'\n');
    }
    out
}

fn work_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("determinism")
}

/// Runs ultra in a fresh directory and returns its output files (the
/// `.settings` file is left out: it echoes the thread count).
fn run(dir: &Path, input: &Path, threads: u32, extra: &str) -> Vec<(String, Vec<u8>)> {
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let status = Command::new(env!("CARGO_BIN_EXE_ultra"))
        .current_dir(dir)
        .arg(input)
        .args(["-t", &threads.to_string()])
        .args(extra.split_whitespace())
        .args([
            "--json",
            "--bed",
            "--tsv",
            "--bpaf",
            "-o",
            "out",
            "--mask",
            "masked.fa",
        ])
        .output()
        .unwrap();
    assert!(
        status.status.success(),
        "{}",
        String::from_utf8_lossy(&status.stderr)
    );
    let mut files: Vec<(String, Vec<u8>)> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap())
        .map(|e| {
            (
                e.file_name().to_string_lossy().into_owned(),
                fs::read(e.path()).unwrap(),
            )
        })
        .filter(|(name, _)| !name.ends_with(".settings"))
        .collect();
    files.sort();
    files
}

#[test]
fn thread_count_keeps_the_output() {
    let root = work_dir();
    fs::create_dir_all(&root).unwrap();
    let input = root.join("in.fa");
    fs::write(&input, input_fasta()).unwrap();

    for (label, extra) in [
        // The smallest chunks: several boundaries per sequence.
        ("default", "-p 12 --force_threads"),
        ("indels", "-p 30 -i 3 -d 3 --force_threads --show_delta"),
    ] {
        let reference = run(&root.join(format!("{label}-t1")), &input, 1, extra);
        assert_same_files(&reference, label, &input, extra, &root, &[2, 3, 8], 2);
    }
}

/// A BPAF file's records and sequence tables: everything but its metadata,
/// which holds the command line (and so the thread count).
fn bpaf_content(b: &[u8]) -> String {
    let r = bpaf_format::v1::Reader::from_vec(b.to_vec()).unwrap();
    let recs: Vec<_> = r.records().map(|x| x.unwrap()).collect();
    format!("{:?} {:?} {:?} {:?}", r.queries().collect::<Vec<_>>(), r.targets().collect::<Vec<_>>(), r.sort_order(), recs)
}

/// Runs `-t N` for each of `threads`, `runs` times, and asserts that every
/// output file is `reference`'s, byte for byte (a BPAF file but for its
/// metadata).
fn assert_same_files(
    reference: &[(String, Vec<u8>)],
    label: &str,
    input: &Path,
    extra: &str,
    root: &Path,
    threads: &[u32],
    runs: usize,
) {
    let names: Vec<&String> = reference.iter().map(|(n, _)| n).collect();
    let tsv = &reference.iter().find(|(n, _)| n == "out.tsv").unwrap().1;
    assert!(tsv.iter().filter(|&&b| b == b'\n').count() > 50, "{label}: too few repeats to test");
    for &t in threads {
        for rep in 0..runs {
            let got = run(&root.join(format!("{label}-t{t}-{rep}")), input, t, extra);
            let what = format!("{label}: -t {t} (run {rep})");
            assert_eq!(got.iter().map(|(n, _)| n).collect::<Vec<_>>(), names, "{what}");
            for ((name, g), (_, w)) in got.iter().zip(reference) {
                if name.ends_with(".bpaf") {
                    assert!(bpaf_content(g) == bpaf_content(w), "{what}: {name} differs from -t 1");
                } else {
                    assert!(g == w, "{what}: {name} differs from -t 1");
                }
            }
        }
    }
}

/// Runs ultra through the library as `main` does, with the kept paths of
/// the streams limited to `segment_budget` bytes, and returns its output
/// files and the number of forced commits.
fn run_with_budget(
    dir: &Path,
    input: &Path,
    threads: u32,
    extra: &str,
    segment_budget: usize,
) -> (Vec<(String, Vec<u8>)>, u64) {
    use ultra_repeats::cli::{string_to_args, Settings};
    use ultra_repeats::ultra::Ultra;

    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let line = format!(
        "ultra {} -t {threads} {extra} --json --bed --tsv --bpaf -o {}",
        input.display(),
        dir.join("out").display()
    );
    let mut settings = Settings::new();
    settings.prepare_settings();
    assert!(settings.parse_input(&string_to_args(&line)), "{line}");
    settings.assign_settings().unwrap();
    settings.plan_threads();
    settings.hide_settings = true;
    settings.segment_budget = Some(segment_budget);
    let mut ultra = Ultra::new(&settings).unwrap();
    ultra.analyze_file().unwrap();
    ultra.output_repeats(true).unwrap();
    let forced = ultra.stream_stats.forced_commits;
    drop(ultra);
    let mut files: Vec<(String, Vec<u8>)> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap())
        .map(|e| (e.file_name().to_string_lossy().into_owned(), fs::read(e.path()).unwrap()))
        .filter(|(name, _)| !name.ends_with(".settings"))
        .collect();
    files.sort();
    (files, forced)
}

/// Commits are forced only when the paths kept inside long repeats outgrow
/// the segment budget (at least 256 MB), which no small input reaches: with
/// a budget of none or a few kB they are forced in the long arrays. The
/// chunks of a file input are planned from its length whatever `-t`, so the
/// commit checks, and the forced cuts, are the same, and so is the output.
#[test]
fn thread_count_keeps_the_output_at_forced_commits() {
    let root = work_dir().join("forced");
    fs::create_dir_all(&root).unwrap();
    let input = root.join("in.fa");
    fs::write(&input, input_fasta_with_long_arrays()).unwrap();
    let extra = "-p 8 --matrix_buffer 1 --force_threads";
    let (unforced, none) = run_with_budget(&root.join("unlimited"), &input, 1, extra, usize::MAX);
    assert_eq!(none, 0, "forced commits without a budget");
    // 0: every commit that would keep several paths is forced; 4096: some
    // are kept, some forced.
    for budget in [0, 4096] {
        let label = format!("budget {budget}");
        let (reference, forced) = run_with_budget(&root.join(format!("b{budget}-t1")), &input, 1, extra, budget);
        assert!(forced > 0, "{label}: no forced commits to test");
        let tsv = &reference.iter().find(|(n, _)| n == "out.tsv").unwrap().1;
        assert!(tsv.iter().filter(|&&b| b == b'\n').count() > 50, "{label}: too few repeats to test");
        if budget == 0 {
            // The forced cuts do change repeats: the test looks at them.
            assert!(unforced != reference, "{label}: forced commits changed nothing");
        }
        for t in [2, 8] {
            let (got, got_forced) =
                run_with_budget(&root.join(format!("b{budget}-t{t}")), &input, t, extra, budget);
            // (the count may differ: with threads, a stream walking into
            // the next chunk keeps its path as a segment too, which takes
            // from the budget; at 4096, 24 against 6 at -t 1)
            assert!(got_forced > 0, "{label}, -t {t}: no forced commits");
            let names = |f: &[(String, Vec<u8>)]| f.iter().map(|(n, _)| n.clone()).collect::<Vec<_>>();
            assert_eq!(names(&got), names(&reference), "{label}, -t {t}");
            for ((name, g), (_, w)) in got.iter().zip(&reference) {
                assert!(g == w, "{label}, -t {t}: {name} differs from -t 1");
            }
        }
    }
}
