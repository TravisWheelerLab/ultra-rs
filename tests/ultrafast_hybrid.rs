//! ultrafast runs ULTRA in-process: a short array comes back as an ULTRA call with
//! ULTRA's own unit, and a long-period array is called by FasTAN.

use std::fs;
use ultra_repeats::ultrafast;
use std::path::PathBuf;
use std::process::Command;

/// xorshift64*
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
fn hybrid_calls_short_and_long_arrays() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("hybrid");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let mut st = 0x1234_5678_9abc_def1u64;
    let mut seq = bases(&mut st, 2000);
    seq.extend(b"CAG".repeat(40)); // 2000..2120, period 3: the filler's
    seq.extend(bases(&mut st, 2000));
    let unit = bases(&mut st, 150);
    for _ in 0..8 {
        seq.extend(&unit); // 4120..5320, period 150: FasTAN's
    }
    seq.extend(bases(&mut st, 2000));
    let fa = dir.join("in.fa");
    fs::write(&fa, [b">s1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let js = dir.join("out.json");
    let out = Command::new(env!("CARGO_BIN_EXE_ultrafast"))
        .args(["-t", "2", "-o"])
        .arg(&js)
        .arg(&fa)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(!dir.join("out.json.ultra.partial").exists(), "ULTRA's temporary JSON was left behind");

    let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&js).unwrap()).unwrap();
    let reps = j["Repeats"].as_array().unwrap();
    let hit = |lo: u64, hi: u64, period: u64| {
        reps.iter().any(|r| {
            let s = r["Start"].as_u64().unwrap();
            let e = s + r["Length"].as_u64().unwrap();
            r["Period"].as_u64() == Some(period) && s <= lo + 10 && e + 10 >= hi
        })
    };
    assert!(hit(2000, 2120, 3), "CAG array not reported at period 3: {reps:?}");
    assert!(hit(4120, 5320, 150), "150 bp array not reported at period 150");

    // the same records on stdout
    let out = Command::new(env!("CARGO_BIN_EXE_ultrafast")).args(["-t", "2"]).arg(&fa).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let j2: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(j, j2, "stdout JSON differs from -o JSON");
}

#[test]
fn library_matches_command() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("hybrid_lib");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let mut st = 0x0fed_cba9_8765_4321u64;
    let mut seq = bases(&mut st, 1500);
    seq.extend(b"AT".repeat(50));
    seq.extend(bases(&mut st, 1500));
    let unit = bases(&mut st, 90);
    for _ in 0..10 {
        seq.extend(&unit);
    }
    seq.extend(bases(&mut st, 1500));
    let fa = dir.join("in.fa");
    fs::write(&fa, [b">s1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let opt = ultrafast::HybridOptions { threads: 2, ..Default::default() };
    let h = ultrafast::hybrid(fa.to_str().unwrap(), &opt).unwrap();
    assert!(h.n_ultra >= 1 && h.repeats.len() > h.n_ultra, "expected ULTRA and FasTAN calls: {:?}", h.repeats);
    let mut lib = Vec::new();
    h.write_json(&mut lib).unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_ultrafast")).args(["-t", "2"]).arg(&fa).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let a: serde_json::Value = serde_json::from_slice(&lib).unwrap();
    let b: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(a, b, "library and command disagree");
}

/// The cutoffs are `ultra`'s, and apply to ULTRA's calls and FasTAN's alike.
#[test]
fn cutoffs_apply_to_both_sources() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("hybrid_cutoffs");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let mut st = 0x0bad_cafe_1234_5678u64;
    let mut seq = bases(&mut st, 2000);
    seq.extend(b"CAG".repeat(40)); // period 3, 120 bp, 40 units: ULTRA's
    seq.extend(bases(&mut st, 2000));
    let unit = bases(&mut st, 150);
    for _ in 0..8 {
        seq.extend(&unit); // period 150, 1200 bp, 8 units: FasTAN's
    }
    seq.extend(bases(&mut st, 2000));
    let fa = dir.join("in.fa");
    fs::write(&fa, [b">s1\n".as_slice(), &seq, b"\n"].concat()).unwrap();
    let run = |cutoffs: ultrafast::Cutoffs| {
        let opt = ultrafast::HybridOptions { threads: 2, cutoffs, ..Default::default() };
        let r = ultrafast::hybrid(fa.to_str().unwrap(), &opt).unwrap().repeats;
        (r.iter().any(|x| x.period == 3 && x.length >= 100), r.iter().any(|x| x.period == 150))
    };
    let d = ultrafast::Cutoffs::default();
    assert_eq!((d.min_score, d.min_length, d.min_units), (0.0, 10, 2), "ultra's defaults, but a score of 0");
    assert_eq!(run(d), (true, true));
    // units: the long array has 8, the short one 40
    assert_eq!(run(ultrafast::Cutoffs { min_units: 8, ..d }), (true, true));
    assert_eq!(run(ultrafast::Cutoffs { min_units: 9, ..d }), (true, false));
    assert_eq!(run(ultrafast::Cutoffs { min_units: 41, ..d }), (false, false));
    // length
    assert_eq!(run(ultrafast::Cutoffs { min_length: 500, ..d }), (false, true));
    assert_eq!(run(ultrafast::Cutoffs { min_length: 5000, ..d }), (false, false));
    // score: above both
    assert_eq!(run(ultrafast::Cutoffs { min_score: 1e6, ..d }), (false, false));
}

/// With FasTAN preferred, a FasTAN call suppresses the ULTRA calls it covers. One
/// that scores below the cutoff is not reported, so it must not suppress them.
#[test]
fn a_fastan_call_below_the_score_cutoff_suppresses_nothing() {
    let mut st = 0x1234_5678_9abc_def1u64;
    let mut seq = bases(&mut st, 100);
    seq.extend(b"CAG".repeat(40)); // 100..220
    seq.extend(bases(&mut st, 380));
    let recs = [ultrafast::Record { name: "s1".into(), seq: seq.clone() }];
    // a call over unrelated sequence, which scores far below 0, around ULTRA's call
    let weak = ultrafast::Call {
        seq: 0,
        start: 0,
        end: 600,
        period: 30,
        diffs: 0,
        unit: seq[..30].to_vec(),
        cons: None,
        parts: Vec::new(),
    };
    let ultra = ultrafast::UltraRecord {
        sequence_name: "s1".into(),
        start: 100,
        length: 120,
        period: 3,
        score: 150.0,
        consensus: "CAG".into(),
        position_score_deltas: Vec::new(),
        matrix: None,
        sub_repeats: Vec::new(),
        scored_alignment: None,
        unit_is_copy: false,
    };
    let run = |min_score: f64| {
        let merge = ultrafast::Merge {
            filler_min: f64::NEG_INFINITY,
            keep_filler_deltas: true,
            prefer_filler: false,
            filler_cap: Some(50),
            filler_cons: None,
            filler_split: None,
            filler_join: false,
            cutoffs: ultrafast::Cutoffs { min_score, ..Default::default() },
        };
        let m = ultrafast::to_ultra_json(&recs, &[weak.clone()], &[ultra.clone()], &merge, &ultrafast::DeltaModel::Ultra, 1 << 28).unwrap();
        m.records.iter().map(|r| (r.start, r.length, r.period)).collect::<Vec<_>>()
    };
    // below the cutoff: ULTRA's call is reported and the FasTAN call is not
    assert_eq!(run(0.0), [(100, 120, 3)]);
    // no cutoff: the FasTAN call is reported and suppresses ULTRA's
    assert_eq!(run(f64::NEG_INFINITY), [(0, 600, 30)]);
}
