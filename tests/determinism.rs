//! `-t N` must find the repeats `-t 1` finds: ULTRA 1.4 cuts each sequence
//! into chunks that the threads analyse at once and joins them where their
//! paths meet, so the repeats (and the mask) are the same and the scores the
//! same up to float rounding. Needs no C++ binary.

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

fn work_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("determinism")
}

/// Runs ultra in a fresh directory and returns its output files (the
/// `.settings` file is left out: it echoes the thread count, and so is the
/// BPAF file, which holds the scores).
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
        .filter(|(name, _)| !name.ends_with(".settings") && !name.ends_with(".bpaf"))
        .collect();
    files.sort();
    files
}

/// The TSV rows with their scores apart: (row without the score, score).
fn rows(tsv: &[u8]) -> Vec<(String, f64)> {
    String::from_utf8_lossy(tsv)
        .lines()
        .skip(1)
        .map(|l| {
            let mut f: Vec<&str> = l.split('\t').collect();
            let score: f64 = f[4].parse().unwrap();
            f.remove(4);
            (f.join("\t"), score)
        })
        .collect()
}

/// The JSON without its scores and score deltas.
fn json_without_scores(json: &[u8]) -> String {
    String::from_utf8_lossy(json)
        .lines()
        .filter(|l| !l.starts_with("\"Score\"") && !l.starts_with("\"PositionScoreDeltas\""))
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn thread_count_keeps_the_repeats() {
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
        let file = |files: &[(String, Vec<u8>)], name: &str| files.iter().find(|(n, _)| n == name).unwrap().1.clone();
        let want = rows(&file(&reference, "out.tsv"));
        assert!(want.len() > 50);
        for threads in [2, 3, 8] {
            for rep in 0..2 {
                let got = run(&root.join(format!("{label}-t{threads}-{rep}")), &input, threads, extra);
                let what = format!("{label}: -t {threads} (run {rep})");
                for name in ["out.bed", "masked.fa"] {
                    assert!(file(&got, name) == file(&reference, name), "{what}: {name} differs from -t 1");
                }
                assert_eq!(
                    json_without_scores(&file(&got, "out.json")),
                    json_without_scores(&file(&reference, "out.json")),
                    "{what}: JSON differs from -t 1"
                );
                let have = rows(&file(&got, "out.tsv"));
                assert_eq!(have.len(), want.len(), "{what}");
                for (h, w) in have.iter().zip(&want) {
                    assert_eq!(h.0, w.0, "{what}");
                    // up to float rounding: scores are floats summed over the
                    // repeat from a different start
                    assert!((h.1 - w.1).abs() <= 1e-3 * w.1.abs().max(1.0), "{what}: score {} for {}", h.1, w.1);
                }
            }
        }
    }
}

/// With the smallest buffer the commits are forced inside long repeats,
/// where a repeat's boundary can move with the threads (as in the C++,
/// which moves the same ones): the repeats are still the same ones, with the
/// same periods.
#[test]
fn thread_count_keeps_the_repeats_at_forced_commits() {
    let root = work_dir().join("forced");
    fs::create_dir_all(&root).unwrap();
    let input = root.join("in.fa");
    fs::write(&input, input_fasta()).unwrap();
    let extra = "-p 8 --matrix_buffer 1 --force_threads";
    let reference = run(&root.join("t1"), &input, 1, extra);
    let periods = |files: &[(String, Vec<u8>)]| -> Vec<(String, String)> {
        let tsv = &files.iter().find(|(n, _)| n == "out.tsv").unwrap().1;
        rows(tsv)
            .into_iter()
            .map(|(r, _)| {
                let f: Vec<&str> = r.split('\t').collect();
                (f[0].to_string(), f[3].to_string())
            })
            .collect()
    };
    let want = periods(&reference);
    for threads in [2, 8] {
        let got = run(&root.join(format!("t{threads}")), &input, threads, extra);
        assert_eq!(periods(&got), want, "-t {threads}");
    }
}
