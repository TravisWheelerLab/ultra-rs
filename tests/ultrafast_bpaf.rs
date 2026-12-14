//! `ultrafast --bpaf`: the file is read back with a reader made from the BPAF
//! specification and checked against the input and the JSON output.

#[path = "common/bpaf_decode.rs"]
mod bpaf_decode;

use ultra_repeats::ultrafast;

use serde_json::Value;
use std::fs;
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
fn bpaf_records_match_the_json_calls() {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("uf_bpaf");
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    let mut st = 99u64;
    // r1: random only; r2: an N run, then (CAG)x40; r3: a period-40 satellite whose
    // unit changes half way (SubRepeats), then a period-90 array with a few edits
    let r1 = bases(&mut st, 3000);
    let mut r2 = bases(&mut st, 1000);
    r2.extend(vec![b'N'; 500]);
    r2.extend(bases(&mut st, 500));
    r2.extend(b"CAG".repeat(40));
    r2.extend(bases(&mut st, 1000));
    let a = bases(&mut st, 40);
    let mut b = a.clone();
    for i in [3, 9, 15, 22, 28, 35] {
        b[i] = if b[i] == b'A' { b'C' } else { b'A' };
    }
    let mut r3 = bases(&mut st, 1500);
    r3.extend(a.repeat(15));
    r3.extend(b.repeat(15));
    r3.extend(bases(&mut st, 1500));
    let unit = bases(&mut st, 90);
    let mut long = unit.repeat(10);
    long.remove(200);
    long.insert(500, b'A');
    long[700] = if long[700] == b'A' { b'C' } else { b'A' };
    r3.extend(long);
    r3.extend(bases(&mut st, 1500));
    let seqs = [("r1", r1), ("r2", r2), ("r3", r3)];
    let fa = d.join("in.fa");
    let mut text = Vec::new();
    for (name, seq) in &seqs {
        text.extend(format!(">{name} more words\n").bytes());
        for line in seq.chunks(80) {
            text.extend(line);
            text.push(b'\n');
        }
    }
    fs::write(&fa, text).unwrap();

    let (json, bpaf) = (d.join("out.json"), d.join("out.bpaf"));
    let out = Command::new(env!("CARGO_BIN_EXE_ultrafast"))
        .args(["-t", "3", "-o"])
        .arg(&json)
        .arg("--bpaf")
        .arg(&bpaf)
        .arg(&fa)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let bytes = fs::read(&bpaf).unwrap();
    let recs = bpaf_decode::read(&bytes);

    // every alignment is consistent with the sequence it is on
    let seq_of = |name: &str| &seqs.iter().find(|s| s.0 == name).expect("known sequence").1;
    let (mut aligned, mut same) = (0, 0);
    for r in &recs {
        let (x, y) = r.walk(seq_of(&r.query));
        aligned += x;
        same += y;
        assert_eq!(r.scoring, "ultra");
    }
    assert!(same as f64 > 0.97 * aligned as f64, "{same} of {aligned} columns agree");

    // one record per call, or per SubRepeat, in order of start (then end) on each sequence
    let j: Value = serde_json::from_slice(&fs::read(&json).unwrap()).unwrap();
    let mut want: Vec<(String, u64, u64, String, f64)> = Vec::new();
    for c in j["Repeats"].as_array().unwrap() {
        let (start, len) = (c["Start"].as_u64().unwrap(), c["Length"].as_u64().unwrap());
        let (name, score) = (c["SequenceName"].as_str().unwrap().to_string(), c["Score"].as_f64().unwrap());
        match c.get("SubRepeats").and_then(|s| s.as_array()) {
            Some(subs) => {
                for (k, s) in subs.iter().enumerate() {
                    let from = s["Start"].as_u64().unwrap();
                    let to = subs.get(k + 1).map_or(len, |n| n["Start"].as_u64().unwrap());
                    want.push((name.clone(), start + from, to - from, s["Consensus"].as_str().unwrap().into(), score));
                }
            }
            None => want.push((name, start, len, c["Consensus"].as_str().unwrap().into(), score)),
        }
    }
    let order = |name: &str| seqs.iter().position(|s| s.0 == name).unwrap();
    want.sort_by_key(|w| (order(&w.0), w.1, w.1 + w.2));
    let got: Vec<(String, u64, u64, String, f64)> = recs
        .iter()
        .map(|r| (r.query.clone(), r.q_start - 1, r.q_len, String::from_utf8(r.unit.clone()).unwrap(), r.score as f64))
        .collect();
    assert_eq!(got.len(), want.len(), "{got:?}\n{want:?}");
    for (g, w) in got.iter().zip(&want) {
        assert_eq!((&g.0, g.1, g.2, &g.3), (&w.0, w.1, w.2, &w.3));
        assert!((g.4 - w.4).abs() <= 1e-3 * w.4.abs().max(1.0), "score {} for {}", g.4, w.4);
    }

    // the cases this input was built for
    let cag = recs.iter().find(|r| r.query == "r2" && r.period() == 3).expect("the CAG array");
    assert_eq!(cag.unit_id, format!("({})n", String::from_utf8_lossy(&cag.unit)));
    assert!((cag.copies() - 40.0).abs() <= 2.0, "{} copies", cag.copies());
    let sat: Vec<_> = recs.iter().filter(|r| r.query == "r3" && r.period() == 40).collect();
    assert_eq!(sat.len(), 2, "the satellite's two parts");
    assert_eq!(sat[0].q_start + sat[0].q_len, sat[1].q_start, "parts follow one another");
    assert_ne!(sat[0].unit, sat[1].unit);
    assert!(sat.iter().all(|r| r.unit_id.starts_with("TR40_")), "{} {}", sat[0].unit_id, sat[1].unit_id);
    let long = recs.iter().find(|r| r.period() == 90).expect("the period-90 array");
    assert_eq!(long.gaps(), (1, 1), "{:?}", long.pairs);
    assert!((long.copies() - 10.0).abs() <= 1.0, "{} copies", long.copies());

    // the satellite's two parts share a call number; no other record has one
    assert!(sat[0].call.is_some() && sat[0].call == sat[1].call);
    assert_eq!(recs.iter().filter(|r| r.call.is_some()).count(), 2);
    assert!(recs.iter().all(|r| !r.unit_is_copy));

    // every sequence is in the file, in FASTA order, with its length and MD5
    let file = bpaf_format::v1::Reader::from_vec(bytes.clone()).unwrap();
    let queries: Vec<_> = file.queries().map(|q| (q.name.clone(), q.length, q.md5, q.length_stated)).collect();
    let want: Vec<_> = seqs
        .iter()
        .map(|(n, s)| (n.to_string(), Some(s.len() as u64), Some(bpaf_format::sequence_md5(s)), false))
        .collect();
    assert_eq!(queries, want);
    assert!(file.meta().iter().any(|(k, v)| k == "program" && v.starts_with("ultrafast (ultra-rs ")));
    assert_eq!(file.query_file(), Some(fa.to_str().unwrap()));

    // the library writes the same records
    let opt = ultrafast::HybridOptions { threads: 3, ..Default::default() };
    let h = ultrafast::hybrid(fa.to_str().unwrap(), &opt).unwrap();
    let mut lib = Vec::new();
    h.write_bpaf(&mut lib).unwrap();
    let key = |r: &bpaf_decode::Rec| {
        (r.query.clone(), r.q_start, r.q_len, r.unit_id.clone(), r.t_start, r.t_len, r.score, r.match0, r.pairs.clone(), r.call)
    };
    assert_eq!(
        bpaf_decode::read(&lib).iter().map(key).collect::<Vec<_>>(),
        recs.iter().map(key).collect::<Vec<_>>(),
        "library and command disagree"
    );
}

/// Calls may overlap, and a call's parts start after the call does, so writing
/// the calls one after another would put a later part before an earlier call.
#[test]
fn bpaf_records_are_in_order_of_start() {
    let rec = |name: &str, start, length, unit: &str, subs: &[(usize, &str)]| ultrafast::UltraRecord {
        sequence_name: name.into(),
        start,
        length,
        period: unit.len(),
        score: 1.0,
        consensus: unit.into(),
        position_score_deltas: Vec::new(),
        matrix: None,
        sub_repeats: subs.iter().map(|&(start, u)| ultrafast::SubRepeat { start, consensus: u.into() }).collect(),
        scored_alignment: None,
        unit_is_copy: false,
    };
    let mut s1 = b"AC".repeat(20);
    s1.extend(b"AG".repeat(20));
    s1.extend(b"CCT".repeat(20));
    let h = ultrafast::Hybrid {
        seqs: vec![
            ultrafast::Record { name: "s1".into(), seq: s1 },
            ultrafast::Record { name: "s2".into(), seq: b"GT".repeat(30) },
        ],
        arrays: Vec::new(),
        // sorted by sequence and start, as `hybrid` returns them
        repeats: vec![
            rec("s1", 0, 80, "AC", &[(0, "AC"), (40, "AG")]),
            rec("s1", 0, 40, "AC", &[]),
            rec("s1", 10, 20, "CA", &[]),
            rec("s1", 60, 80, "AG", &[(0, "AG"), (20, "CCT")]),
            rec("s2", 0, 60, "GT", &[(0, "GT"), (30, "TG")]),
            rec("s2", 4, 20, "GT", &[]),
        ],
        n_ultra: 0,
        n_unmatched: 0,
    };
    let mut bytes = Vec::new();
    h.write_bpaf(&mut bytes).unwrap();
    let got: Vec<(String, u64, u64)> = bpaf_decode::read(&bytes).iter().map(|r| (r.query.clone(), r.q_start - 1, r.q_start - 1 + r.q_len)).collect();
    let s = |n: &str, a, b| (n.to_string(), a, b);
    assert_eq!(
        got,
        [s("s1", 0, 40), s("s1", 0, 40), s("s1", 10, 30), s("s1", 40, 80), s("s1", 60, 80), s("s1", 80, 140), s("s2", 0, 30), s("s2", 4, 24), s("s2", 30, 60)]
    );
}

/// Above `--max-cons-period` a FasTAN array keeps its middle copy as its unit,
/// which the `unit_source` tag says; `--bpaf-embed-repeats` stores the sequence of
/// every call, its letters as they are in the FASTA (soft-masking aside).
#[test]
fn bpaf_copy_units_and_embedded_repeats() {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("uf_bpaf_embed");
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    let mut st = 5u64;
    let unit = bases(&mut st, 60);
    let mut array = unit.repeat(12);
    array[300] = if array[300] == b'A' { b'C' } else { b'A' };
    let mut seq = bases(&mut st, 1000);
    seq.extend(b"TC".repeat(30));
    seq.extend(bases(&mut st, 800));
    seq.extend(&array);
    seq.extend(bases(&mut st, 1000));
    let mut text = b">s1 words\n".to_vec();
    for line in seq.chunks(60) {
        text.extend(line.iter().map(|c| c.to_ascii_lowercase()));
        text.push(b'\n');
    }
    fs::write(d.join("in.fa"), text).unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_ultrafast"))
        .current_dir(&d)
        .args(["--max-cons-period", "30", "--bpaf", "out.bpaf", "--bpaf-embed-repeats", "-o", "out.json", "in.fa"])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let bytes = fs::read(d.join("out.bpaf")).unwrap();
    let file = bpaf_format::v1::Reader::from_vec(bytes.clone()).unwrap();

    // the period-60 array has its middle copy as unit; the (TC)n call a consensus
    let recs: Vec<_> = file.records().map(|r| r.unwrap()).collect();
    let copy = |r: &bpaf_format::Record| r.tags.iter().any(|t| t.0 == "unit_source" && t.1 == bpaf_format::TagValue::Text("copy".into()));
    let long: Vec<_> = recs.iter().filter(|r| file.target_info(&r.target_id).unwrap().length == Some(60)).collect();
    assert_eq!(long.len(), 1, "{recs:?}");
    assert!(copy(long[0]));
    assert!(recs.iter().filter(|r| !std::ptr::eq(*r, long[0])).all(|r| !copy(r)));

    // each record's bases are stored, and are the FASTA's
    let q = file.query_info("s1").unwrap();
    assert!(q.has_letters && q.partial && q.md5 == Some(bpaf_format::sequence_md5(&seq)));
    let stored = file.query_sequences().unwrap();
    use bpaf_format::SequenceSource;
    for r in &recs {
        let got = stored.get("s1", r.query_start, r.query_end, bpaf_format::Strand::Plus).unwrap();
        assert_eq!(got.as_bytes(), &seq[r.query_start as usize - 1..r.query_end as usize]);
    }
    // the file is not stored whole
    let total: u64 = stored.stretches("s1").unwrap().iter().map(|(a, b)| b - a + 1).sum();
    assert!(total < seq.len() as u64 / 2, "{total} of {} bases stored", seq.len());
}

/// Every sequence is listed, empty ones too (as `ultra` lists them), once for
/// each name. An empty record named like a record with sequence is not listed
/// on its own.
#[test]
fn bpaf_lists_empty_sequences() {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("uf_bpaf_empty");
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    let mut st = 9u64;
    let seq = [bases(&mut st, 200), b"CA".repeat(30), bases(&mut st, 200)].concat();
    let fa = format!(">e\n>x\n{}\n>x\n>e\n>f\n", String::from_utf8_lossy(&seq));
    fs::write(d.join("in.fa"), fa).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_ultrafast"))
        .current_dir(&d)
        .args(["--bpaf", "out.bpaf", "-o", "out.json", "in.fa"])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let file = bpaf_format::v1::Reader::from_vec(fs::read(d.join("out.bpaf")).unwrap()).unwrap();
    let table: Vec<(&str, Option<u64>)> = file.queries().map(|q| (q.name.as_str(), q.length)).collect();
    assert_eq!(table, vec![("e", Some(0)), ("x", Some(seq.len() as u64)), ("f", Some(0))]);
    assert_eq!(file.query_info("e").unwrap().md5, Some(bpaf_format::sequence_md5(b"")));
}
