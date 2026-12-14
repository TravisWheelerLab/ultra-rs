//! Long-unit tandem arrays (`ultrafast::longtan`, `ultrafast --long-units`) on
//! synthetic sequences with planted arrays and with look-alikes that must not be called.

use std::fs;
use std::path::PathBuf;
use std::process::Command;
use ultra_repeats::ultrafast::longtan::{inverted_repeats, long_arrays, long_arrays_and_families, segment_families, FamilyClass, LongArray, LongClass, LongOptions};

/// xorshift64*
fn next(state: &mut u64) -> u64 {
    *state ^= *state >> 12;
    *state ^= *state << 25;
    *state ^= *state >> 27;
    state.wrapping_mul(0x2545_F491_4F6C_DD1D)
}

fn bases(state: &mut u64, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[(next(state) >> 62) as usize]).collect()
}

/// A copy of `unit` with a fraction `rate` of its bases substituted.
fn mutated(state: &mut u64, unit: &[u8], rate: f64) -> Vec<u8> {
    unit.iter()
        .map(|&c| {
            if (next(state) >> 11) as f64 / (1u64 << 53) as f64 >= rate {
                return c;
            }
            let other: Vec<u8> = b"ACGT".iter().copied().filter(|&x| x != c).collect();
            other[(next(state) % 3) as usize]
        })
        .collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

const FLANK: usize = 60_000;
const UNIT: usize = 40_000;

/// Flank, the given copies, flank.
fn with_flanks(state: &mut u64, copies: &[Vec<u8>]) -> Vec<u8> {
    let mut seq = bases(state, FLANK);
    for c in copies {
        seq.extend(c);
    }
    seq.extend(bases(state, FLANK));
    seq
}

/// Three copies of a 40 kb unit, 3% substituted each, the second with 3 kb deleted.
fn planted_array(state: &mut u64) -> (Vec<u8>, usize) {
    let unit = bases(state, UNIT);
    let c1 = mutated(state, &unit, 0.03);
    let mut c2 = mutated(state, &unit, 0.03);
    c2.drain(15_000..18_000);
    let c3 = mutated(state, &unit, 0.03);
    let len = c1.len() + c2.len() + c3.len();
    (with_flanks(state, &[c1, c2, c3]), len)
}

fn near(a: usize, b: usize, tol: usize) -> bool {
    a.abs_diff(b) <= tol
}

#[test]
fn planted_array_is_found_with_its_units_and_indel() {
    let mut st = 0x51ed_270b_9f3c_0a11u64;
    let (seq, len) = planted_array(&mut st);
    let calls = long_arrays(&seq, &[], &LongOptions::default());
    assert_eq!(calls.len(), 1, "{calls:?}");
    let c = &calls[0];
    assert!(near(c.start, FLANK, 300) && near(c.end, FLANK + len, 300), "{} {}", c.start, c.end);
    assert_eq!(c.class, LongClass::Array);
    assert!((37_000..=40_000).contains(&c.period), "{}", c.period);
    assert!(c.period_p10 <= c.period && c.period <= c.period_p90);
    assert!((2.8..3.2).contains(&c.copies), "{}", c.copies);
    assert_eq!(c.masked_fraction, 0.0);
    // units: 40, 37 and 40 kb
    assert_eq!(c.units.len(), 3);
    for (u, want) in c.units.iter().zip([40_000, 37_000, 40_000]) {
        assert!(near(u.end - u.start, want, 300), "{u:?}");
        assert_eq!(u.orientation, '+');
    }
    assert!(c.units.windows(2).all(|w| w[0].end == w[1].start));
    assert_eq!((c.units[0].start, c.units[2].end), (c.start, c.end));
    // two copies 3% from the unit are about 6% apart
    for u in &c.units[..2] {
        assert!(u.aligned_fraction.unwrap() > 0.9, "{u:?}");
        let id = u.identity.unwrap();
        assert!((0.92..0.96).contains(&id), "{u:?}");
    }
    assert_eq!((c.units[2].aligned_fraction, c.units[2].identity), (None, None));
    // the deletion: 3 kb of unit 0 have no partner in unit 1, and unit 2 has 3 kb that unit 1 lacks
    assert_eq!(c.indels.len(), 2, "{:?}", c.indels);
    let (d, i) = (&c.indels[0], &c.indels[1]);
    assert_eq!((d.unit, i.unit), (0, 1));
    assert!(near(d.start, FLANK + 15_000, 200) && near(d.length, 3_000, 200) && d.next_length < 200, "{d:?}");
    assert!(near(i.next_start, FLANK + 2 * UNIT - 3_000 + 15_000, 200) && near(i.next_length, 3_000, 200) && i.length < 200, "{i:?}");
    // the representative is one of the full units, and every 5 kb of it has a chained copy
    assert!(c.units[..2].iter().any(|u| (u.start, u.end) == (c.representative.start, c.representative.end)));
    assert_eq!(c.representative_depth.len(), (c.representative.end - c.representative.start).div_ceil(5_000));
    assert!(c.representative_depth.iter().all(|&d| d >= 1), "{:?}", c.representative_depth);
}

#[test]
fn two_copies_are_a_duplication() {
    let mut st = 0x0bad_cafe_1234_5678u64;
    let unit = bases(&mut st, UNIT);
    let copies = [mutated(&mut st, &unit, 0.02), mutated(&mut st, &unit, 0.02)];
    let seq = with_flanks(&mut st, &copies);
    let calls = long_arrays(&seq, &[], &LongOptions::default());
    assert_eq!(calls.len(), 1, "{calls:?}");
    let c = &calls[0];
    assert_eq!(c.class, LongClass::Duplication);
    assert!(near(c.start, FLANK, 300) && near(c.end, FLANK + 2 * UNIT, 300), "{} {}", c.start, c.end);
    assert!(near(c.period, UNIT, 10), "{}", c.period);
    assert_eq!(c.units.len(), 2);
    assert!(c.indels.is_empty());
    // a longer minimum period drops it
    assert!(long_arrays(&seq, &[], &LongOptions { min_period: 50_000, ..Default::default() }).is_empty());
    // so does a maximum lag below the unit length
    assert!(long_arrays(&seq, &[], &LongOptions { max_lag: 30_000, ..Default::default() }).is_empty());
}

#[test]
fn look_alikes_are_not_called() {
    let o = LongOptions::default();
    let mut st = 0x7777_1234_abcd_ef01u64;
    let unit = bases(&mut st, UNIT);
    // two copies with 30 kb of unique sequence between them
    let spacer = bases(&mut st, 30_000);
    let second = mutated(&mut st, &unit, 0.02);
    let seq = with_flanks(&mut st, &[unit.clone(), spacer, second]);
    assert!(long_arrays(&seq, &[], &o).is_empty());
    // an inverted duplicate
    let seq = with_flanks(&mut st, &[unit.clone(), revcomp(&unit)]);
    assert!(long_arrays(&seq, &[], &o).is_empty());
    // a satellite (171 bp unit, 100 kb), masked as a short-period call would be, and unmasked
    let mono = bases(&mut st, 171);
    let sat: Vec<u8> = (0..585).flat_map(|_| mutated(&mut st, &mono, 0.02)).collect();
    let seq = with_flanks(&mut st, &[sat]);
    assert!(long_arrays(&seq, &[(FLANK, FLANK + 585 * 171)], &o).is_empty());
    assert!(long_arrays(&seq, &[], &o).is_empty());
    // a real array lying inside masked intervals is not reported either
    let (seq, len) = planted_array(&mut st);
    assert_eq!(long_arrays(&seq, &[], &o).len(), 1);
    assert!(long_arrays(&seq, &[(FLANK - 100, FLANK + len + 100)], &o).is_empty());
    // masked over 60% of its length in pieces (the same 3 kb of every 5 kb in each copy):
    // found from the rest, then dropped as mostly masked
    let copies = [mutated(&mut st, &unit, 0.02), mutated(&mut st, &unit, 0.02), mutated(&mut st, &unit, 0.02)];
    let seq = with_flanks(&mut st, &copies);
    let pieces: Vec<(usize, usize)> = (0..3 * UNIT / 5_000).map(|i| (FLANK + i * 5_000, FLANK + i * 5_000 + 3_000)).collect();
    assert!(long_arrays(&seq, &pieces, &o).is_empty());
    let kept = long_arrays(&seq, &pieces, &LongOptions { max_masked: 1.0, ..o });
    assert_eq!(kept.len(), 1);
    assert!((0.55..0.61).contains(&kept[0].masked_fraction), "{}", kept[0].masked_fraction);
    assert_eq!(kept[0].class, LongClass::Array);
}

#[test]
fn result_does_not_depend_on_threads() {
    let mut st = 0x1357_9bdf_0246_8aceu64;
    let (seq, _) = planted_array(&mut st);
    let run = |threads: usize| -> Vec<LongArray> {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| long_arrays(&seq, &[(1_000, 2_000)], &LongOptions::default()))
    };
    let one = run(1);
    assert_eq!(one.len(), 1);
    assert_eq!(one, run(2));
    assert_eq!(one, run(7));
}

/// The experimental inverted-repeat search: an arm and its reverse complement.
#[test]
fn inverted_duplicates_are_found_with_their_arms() {
    let o = LongOptions::default();
    let mut st = 0x9e37_79b9_7f4a_7c15u64;
    let unit = bases(&mut st, UNIT);
    // arms that meet, and arms 25 kb apart; the second arm 3% substituted
    for spacer in [0usize, 25_000] {
        let second = revcomp(&mutated(&mut st, &unit, 0.03));
        let mid = bases(&mut st, spacer);
        let seq = with_flanks(&mut st, &[unit.clone(), mid, second]);
        let inv = inverted_repeats(&seq, &[], &o);
        assert_eq!(inv.len(), 1, "{inv:?}");
        let r = &inv[0];
        assert!(near(r.left.start, FLANK, 300) && near(r.left.end, FLANK + UNIT, 300), "{r:?}");
        assert!(near(r.right.start, FLANK + UNIT + spacer, 300) && near(r.right.end, FLANK + 2 * UNIT + spacer, 300), "{r:?}");
        assert!(near(r.spacer, spacer, 600) && near(r.arm_length, UNIT, 600), "{r:?}");
        assert!(r.aligned_fraction > 0.95, "{r:?}");
        assert!((0.96..0.98).contains(&r.identity.unwrap()), "{r:?}");
        assert_eq!(r.masked_fraction, 0.0);
        // not a direct array
        assert!(long_arrays(&seq, &[], &o).is_empty());
        // arms shorter than the minimum, masked arms, or a lag limit below the arm distance: nothing
        assert!(inverted_repeats(&seq, &[], &LongOptions { min_arm: 50_000, ..o.clone() }).is_empty());
        assert!(inverted_repeats(&seq, &[(FLANK, FLANK + UNIT)], &o).is_empty());
        assert!(inverted_repeats(&seq, &[], &LongOptions { max_lag: 10_000, ..o.clone() }).is_empty());
        // the same at any thread count
        let pool = rayon::ThreadPoolBuilder::new().num_threads(5).build().unwrap();
        assert_eq!(pool.install(|| inverted_repeats(&seq, &[], &o)), inv);
    }
    // a direct array has no inverted record, and neither do degenerate inputs
    let (seq, _) = planted_array(&mut st);
    assert!(inverted_repeats(&seq, &[], &o).is_empty());
    assert!(inverted_repeats(b"", &[], &o).is_empty());
    assert!(inverted_repeats(&vec![b'N'; 100_000], &[(5, 1)], &o).is_empty());
    assert!(inverted_repeats(&vec![b'A'; 100_000], &[], &LongOptions { k: 0, sample: 0, next: 0, min_arm: 0, ..o }).is_empty());
}

/// Pair arms are extended to the copies' ends, so an arm of exactly the minimum
/// length is reported; an insertion longer than `pair_max_jump` cuts a pair in two.
#[test]
fn inverted_arms_reach_the_copy_ends_and_large_insertions_cut_them() {
    let o = LongOptions::default();
    let mut st = 0x0bad_cafe_1234_5678u64;
    let arm = bases(&mut st, 10_000);
    let second = revcomp(&mutated(&mut st, &arm, 0.01));
    let mid = bases(&mut st, 30_000);
    let seq = with_flanks(&mut st, &[arm.clone(), mid, second]);
    let inv = inverted_repeats(&seq, &[], &o);
    assert_eq!(inv.len(), 1, "{inv:?}");
    let r = &inv[0];
    assert!(near(r.left.start, FLANK, 3) && near(r.left.end, FLANK + 10_000, 3), "{r:?}");
    assert!(near(r.right.start, FLANK + 40_000, 3) && near(r.right.end, FLANK + 50_000, 3), "{r:?}");
    // without extension the chain ends at the outermost sampled anchors, short of 10 kb
    assert!(inverted_repeats(&seq, &[], &LongOptions { extend_arms: false, ..o.clone() }).is_empty());
    // a 6 kb insertion in the middle of the second copy of a 40 kb pair
    let unit = bases(&mut st, 40_000);
    let mut copy = mutated(&mut st, &unit, 0.01);
    let ins = bases(&mut st, 6_000);
    copy.splice(20_000..20_000, ins);
    let mid = bases(&mut st, 30_000);
    let seq = with_flanks(&mut st, &[unit, mid, revcomp(&copy)]);
    let cut = inverted_repeats(&seq, &[], &o);
    assert_eq!(cut.len(), 2, "{cut:?}");
    assert!(cut.iter().all(|r| near(r.arm_length, 20_000, 300)), "{cut:?}");
    let whole = inverted_repeats(&seq, &[], &LongOptions { pair_max_jump: 10_000, ..o });
    assert_eq!(whole.len(), 1, "{whole:?}");
    assert!(near(whole[0].left.start, FLANK, 3) && near(whole[0].left.end, FLANK + 40_000, 3), "{whole:?}");
}

/// Segment families: three forward and two inverted copies of a 20 kb segment,
/// 2% diverged each, are one family with the right orientations.
#[test]
fn mixed_copies_form_one_family() {
    let o = LongOptions::default();
    let mut st = 0x5151_aaaa_1234_9876u64;
    let seg = bases(&mut st, 20_000);
    let mut seq = bases(&mut st, 30_000);
    let mut truth = Vec::new();
    for (x, orient) in ['+', '-', '+', '+', '-'].into_iter().enumerate() {
        let c = mutated(&mut st, &seg, 0.02);
        let c = if orient == '-' { revcomp(&c) } else { c };
        truth.push((seq.len(), orient));
        seq.extend(c);
        seq.extend(bases(&mut st, 25_000 + 7_000 * x));
    }
    let (inv, fams) = segment_families(&seq, &[], &o);
    assert_eq!(fams.len(), 1, "{fams:?}");
    let f = &fams[0];
    assert_eq!(f.class, FamilyClass::Mixed);
    assert_eq!(f.copies.len(), 5);
    let flip = f.copies[0].orientation != '+';
    for (c, &(start, orient)) in f.copies.iter().zip(&truth) {
        assert!(near(c.start, start, 300) && near(c.end, start + 20_000, 300), "{c:?}");
        assert!((c.orientation == orient) != flip, "{c:?}");
    }
    assert_eq!((f.forward + f.reverse, f.inconsistent_links), (5, 0));
    // the six inverted pairs are all found and point at the family
    assert_eq!(inv.len(), 6);
    assert!(inv.iter().all(|r| r.family == Some(0)));
    assert!(f.copies.iter().enumerate().all(|(i, c)| i == f.reference || c.identity.is_some_and(|x| x > 0.95)));
    // the same at any thread count, and when made together with the long-unit arrays
    let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
    assert_eq!(pool.install(|| segment_families(&seq, &[], &o)), (inv.clone(), fams.clone()));
    let lo = LongOptions { min_period: 20_000, ..o.clone() };
    assert_eq!(long_arrays_and_families(&seq, &[], &lo), (long_arrays(&seq, &[], &lo), inv, fams));
}

/// A BPAF file's records and sequence tables: everything but its metadata,
/// which holds the command line.
fn bpaf_content(b: &[u8]) -> String {
    let r = bpaf_format::v1::Reader::from_vec(b.to_vec()).unwrap();
    let recs: Vec<_> = r.records().map(|x| x.unwrap()).collect();
    format!("{:?} {:?} {:?} {:?}", r.queries().collect::<Vec<_>>(), r.targets().collect::<Vec<_>>(), r.sort_order(), recs)
}

/// `ultrafast --long-units` writes the long arrays and leaves the JSON, TSV and
/// BPAF outputs as they are without it (the BPAF file but for its metadata,
/// where the two command lines differ).
#[test]
fn long_units_leaves_the_other_outputs_unchanged() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("long_units");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let mut st = 0x2468_ace0_1357_9bdfu64;
    let unit = bases(&mut st, 32_000);
    let mut seq = bases(&mut st, 5_000);
    seq.extend(b"CAG".repeat(40));
    seq.extend(bases(&mut st, 5_000));
    let start = seq.len();
    seq.extend(&unit);
    seq.extend(mutated(&mut st, &unit, 0.02));
    seq.extend(bases(&mut st, 5_000));
    let fa = dir.join("in.fa");
    fs::write(&fa, [b">chrT some description\n".as_slice(), &seq, b"\n"].concat()).unwrap();
    let run = |tag: &str, extra: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_ultrafast"))
            .args(["-t", "1", "-p", "10"])
            .args(["-o", dir.join(format!("{tag}.json")).to_str().unwrap()])
            .args(["--tsv", dir.join(format!("{tag}.tsv")).to_str().unwrap()])
            .args(["--bpaf", dir.join(format!("{tag}.bpaf")).to_str().unwrap()])
            .args(extra)
            .arg(&fa)
            .output()
            .unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    };
    let long = dir.join("long_arrays.json");
    run("plain", &[]);
    run("long", &["--long-units", long.to_str().unwrap()]);
    for ext in ["json", "tsv", "bpaf"] {
        let (a, b) = (fs::read(dir.join(format!("plain.{ext}"))).unwrap(), fs::read(dir.join(format!("long.{ext}"))).unwrap());
        assert!(!a.is_empty());
        let same = if ext == "bpaf" { bpaf_content(&a) == bpaf_content(&b) } else { a == b };
        assert!(same, "--long-units changed the {ext} output");
    }
    let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&long).unwrap()).unwrap();
    let calls = j["LongArrays"].as_array().unwrap();
    assert_eq!(calls.len(), 1, "{j}");
    let c = &calls[0];
    assert_eq!(c["SequenceName"], "chrT");
    assert_eq!(c["Class"], "duplication");
    assert!(near(c["Start"].as_u64().unwrap() as usize, start, 300));
    assert!(near(c["End"].as_u64().unwrap() as usize, start + 64_000, 300));
    assert!(near(c["Period"].as_u64().unwrap() as usize, 32_000, 10));
    assert_eq!(c["Units"].as_array().unwrap().len(), 2);
    assert_eq!(c["Units"][0]["Orientation"], "+");
    for key in ["PeriodP10", "PeriodP90", "Copies", "AlignedFraction", "Identity", "MaskedFraction", "Indels", "Representative", "RepresentativeDepth"] {
        assert!(!c[key].is_null(), "{key} missing");
    }
    // the record reads back as the library type
    let back: Vec<LongArray> = serde_json::from_value(j["LongArrays"].clone()).unwrap();
    assert_eq!(back[0].class, LongClass::Duplication);
    // without --long-inverted the file holds the direct calls only, as before the option existed
    let plain_long = fs::read(&long).unwrap();
    assert_eq!(j.as_object().unwrap().len(), 1);
    // --long-inverted adds a key and leaves the direct calls and the other outputs as they were
    let both = dir.join("long_both.json");
    run("inv", &["--long-units", both.to_str().unwrap(), "--long-inverted"]);
    for ext in ["json", "tsv", "bpaf"] {
        let (a, b) = (fs::read(dir.join(format!("plain.{ext}"))).unwrap(), fs::read(dir.join(format!("inv.{ext}"))).unwrap());
        let same = if ext == "bpaf" { bpaf_content(&a) == bpaf_content(&b) } else { a == b };
        assert!(same, "--long-inverted changed the {ext} output");
    }
    let jb: serde_json::Value = serde_json::from_str(&fs::read_to_string(&both).unwrap()).unwrap();
    assert_eq!(jb["LongArrays"], j["LongArrays"]);
    assert_eq!(jb["InvertedRepeats"].as_array().unwrap().len(), 0);
    // the two adjacent copies are one family of two forward copies
    let fams = jb["SegmentFamilies"].as_array().unwrap();
    assert_eq!(fams.len(), 1, "{jb}");
    assert_eq!(fams[0]["Class"], "direct_pair");
    assert_eq!(fams[0]["SequenceName"], "chrT");
    assert_eq!(fams[0]["Copies"].as_array().unwrap().len(), 2);
    run("long", &["--long-units", long.to_str().unwrap()]);
    assert!(fs::read(&long).unwrap() == plain_long);
    let out = Command::new(env!("CARGO_BIN_EXE_ultrafast")).arg("--long-inverted").arg(&fa).output().unwrap();
    assert!(!out.status.success());
    // a longer minimum period leaves nothing, and the options need --long-units
    run("long", &["--long-units", long.to_str().unwrap(), "--long-min-period", "50000"]);
    assert_eq!(fs::read_to_string(&long).unwrap().trim(), r#"{"LongArrays":[]}"#);
    let out = Command::new(env!("CARGO_BIN_EXE_ultrafast")).args(["--long-max-lag", "100000"]).arg(&fa).output().unwrap();
    assert!(!out.status.success());
}
