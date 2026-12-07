//! Long-unit tandem arrays through the library, without running ULTRA or FasTAN.
//!
//! ```text
//! cargo run --release --example long_arrays -- genome.fa [mask.bed] [key=value ...] > long.json
//! ```
//! `mask.bed` (optional; `-` for none) lists intervals to mask: name, start, end
//! (0-based, end exclusive), tab-separated. Keys: `threads`, `min_period`,
//! `max_lag`, `max_drift`, `max_gap`, `next`, `max_masked`, `min_arm`, and
//! `copy_overlap`, and `inverted=1` (experimental: also report long inverted
//! repeats and segment families).
//! `direct_pairs=1` prints same-strand copy pairs as TSV instead (a measurement aid).
//! `jumps=1` prints every inverted and same-strand pair chain with its internal diagonal
//! jumps as TSV (a measurement aid); `cut_pairs=0/1`, `pair_max_jump` and `extend_arms=0/1` set how pair
//! chains are cut, joined and extended.

use std::collections::HashMap;
use ultra_repeats::ultrafast::{self, longtan};

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (keys, files): (Vec<&String>, Vec<&String>) = args.iter().partition(|a| a.contains('='));
    let Some(fasta) = files.first() else {
        anyhow::bail!("usage: long_arrays genome.fa [mask.bed] [key=value ...]");
    };
    let mut opt = longtan::LongOptions::default();
    let mut threads = 0;
    let mut inverted = false;
    let mut direct_pairs = false;
    let mut jumps = false;
    for kv in keys {
        let (key, v) = kv.split_once('=').expect("has '='");
        match key {
            "threads" => threads = v.parse()?,
            "min_period" => opt.min_period = v.parse()?,
            "max_lag" => opt.max_lag = v.parse()?,
            "max_drift" => opt.max_drift = v.parse()?,
            "max_gap" => opt.max_gap = v.parse()?,
            "next" => opt.next = v.parse()?,
            "max_masked" => opt.max_masked = v.parse()?,
            "min_arm" => opt.min_arm = v.parse()?,
            "copy_overlap" => opt.copy_overlap = v.parse()?,
            "pair_max_jump" => opt.pair_max_jump = v.parse()?,
            "cut_pairs" => opt.cut_pairs = v == "1",
            "extend_arms" => opt.extend_arms = v == "1",
            "jumps" => jumps = v == "1",
            "inverted" => inverted = v == "1",
            "direct_pairs" => direct_pairs = v == "1",
            _ => anyhow::bail!("unknown key {key}"),
        }
    }
    let recs = ultrafast::read_fasta(fasta)?;
    let mut by_name: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
    if let Some(bed) = files.get(1).filter(|b| b.as_str() != "-") {
        for line in std::fs::read_to_string(bed)?.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() >= 3 && !line.starts_with('#') {
                by_name.entry(f[0].to_string()).or_default().push((f[1].parse()?, f[2].parse()?));
            }
        }
    }
    let masked: Vec<Vec<(usize, usize)>> = recs.iter().map(|r| by_name.remove(&r.name).unwrap_or_default()).collect();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
    if jumps {
        // measurement: diagonal jumps inside each pair chain, as TSV
        for (r, m) in recs.iter().zip(&masked) {
            for (o, a, b, j) in pool.install(|| longtan::pair_jumps(&r.seq, m, &opt)) {
                let list: Vec<String> = j.iter().map(|(p, d, gi, gj)| format!("{p}:{d}:{gi}:{gj}")).collect();
                println!("{}\t{o}\t{}\t{}\t{}\t{}\t{}\t{}", r.name, a.start, a.end, b.start, b.end, j.len(), list.join(","));
            }
        }
        return Ok(());
    }
    if direct_pairs {
        // measurement: same-strand copy pairs without the tandem rule, as TSV
        for (r, m) in recs.iter().zip(&masked) {
            for (a, b) in pool.install(|| longtan::direct_pairs(&r.seq, m, &opt)) {
                println!("{}\t{}\t{}\t{}\t{}", r.name, a.start, a.end, b.start, b.end);
            }
        }
        return Ok(());
    }
    let out = std::io::stdout().lock();
    if inverted {
        let (calls, inv, fams) = pool.install(|| longtan::long_arrays_and_families_in(&recs, &masked, &opt));
        longtan::write_long_json(out, &calls, Some(&inv), Some(&fams))?;
    } else {
        let calls = pool.install(|| longtan::long_arrays_in(&recs, &masked, &opt));
        longtan::write_long_json(out, &calls, None, None)?;
    }
    println!();
    Ok(())
}
