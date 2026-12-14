//! BPAF (Binary Pairwise Alignment Format, version 1) output of tandem
//! repeats aligned to their consensus units, written with the reference
//! library ([`bpaf_format::v1`]) in the layout of the spec's Appendix A.
//!
//! Each repeat, or each part of a repeat where the unit changes, is one
//! record. The repeat on the sequence is the query. The unit is the target:
//! circular, one period long, with its letters stored. `t_start` is the unit
//! column the alignment starts in (1-based, the phase) and `t_len` is the
//! number of unit columns it passes through, so the copy number is
//! `t_len / period`. The sequences the repeats are on are not stored, but
//! their length and MD5 can be, so a reader can tell it has the right FASTA
//! to rebuild the query rows from. With [`BpafOptions::embed_repeats`] the
//! sequence of each repeat (the input's letters over the repeat's span) is
//! stored too, as stretches of the sequence it is on.
//!
//! Tags (Appendix A.4): parts of one split repeat share a `call` number, and
//! a record whose unit is a copy of the repeat rather than a consensus has
//! `unit_source` = `copy`.

use std::collections::{HashMap, HashSet};
use std::io::{self, Write};

use bpaf_format::v1::{self, meta_key, tandem, Alphabet, SortOrder};
use bpaf_format::{Cigar, Pair, Record, TagValue};

use crate::wrap_align::{Alignment, Op};

/// Units up to this long are named `(UNIT)n`; longer ones `TR<period>_<hash>`.
pub const SHORT_UNIT_NAME_MAX: usize = 32;

fn invalid(e: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("BPAF: {e}"))
}

/// A library error as an I/O error. Its message already starts with `BPAF: `.
fn lib(e: bpaf_format::Error) -> io::Error {
    match e {
        bpaf_format::Error::Io(e) => e,
        e => io::Error::new(io::ErrorKind::InvalidData, e.to_string()),
    }
}

/// The record coordinates and CIGAR of a wraparound alignment.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Encoded {
    /// Bases of the repeat the alignment covers.
    pub q_len: u64,
    /// The unit column the alignment starts in, 1-based.
    pub t_start: u64,
    /// Unit columns the alignment passes through.
    pub t_len: u64,
    pub match0: u64,
    /// `(indel, match_after)`: `indel < 0` is that many bases with no column,
    /// `indel > 0` that many columns with no base.
    pub pairs: Vec<(i64, u64)>,
}

/// `a` as BPAF coordinates and CIGAR, or `None` when it has no bases or uses
/// no columns (BPAF has no zero-length spans). Skipped columns at either end
/// are dropped, moving the start column for leading ones, and a run of `n`
/// skipped columns inside is written as `n mod period` (spec A.2): passing
/// whole times around the unit leaves the same columns aligned.
pub fn encode_alignment(a: &Alignment) -> Option<Encoded> {
    if a.period == 0 {
        return None;
    }
    let period = a.period as u64;
    // runs of one kind next to each other as one
    let mut runs: Vec<(Op, u64)> = Vec::with_capacity(a.runs.len());
    for &(op, n) in a.runs.iter().filter(|r| r.1 > 0) {
        match runs.last_mut() {
            Some(last) if last.0 == op => last.1 += n,
            _ => runs.push((op, n)),
        }
    }
    let mut runs = &runs[..];
    let mut phase = a.phase as u64 % period;
    while let Some((&(Op::Skipped, n), rest)) = runs.split_first() {
        phase = (phase + n % period) % period;
        runs = rest;
    }
    while let Some((&(Op::Skipped, _), rest)) = runs.split_last() {
        runs = rest;
    }

    let (mut q_len, mut t_len, mut match0) = (0u64, 0u64, 0u64);
    let mut pairs: Vec<(i64, u64)> = Vec::new();
    for &(op, n) in runs {
        match op {
            Op::Aligned => {
                q_len += n;
                t_len += n;
                match pairs.last_mut() {
                    Some(p) => p.1 += n,
                    None => match0 += n,
                }
            }
            Op::Inserted => {
                q_len += n;
                pairs.push((-(n as i64), 0));
            }
            Op::Skipped => {
                let n = n % period;
                if n > 0 {
                    t_len += n;
                    pairs.push((n as i64, 0));
                }
            }
        }
    }
    if q_len == 0 || t_len == 0 {
        return None;
    }
    Some(Encoded {
        q_len,
        t_start: phase + 1,
        t_len,
        match0,
        pairs,
    })
}

fn fnv1a(data: &[u8]) -> u64 {
    data.iter().fold(0xcbf29ce484222325u64, |h, &b| {
        (h ^ b as u64).wrapping_mul(0x100000001b3)
    })
}

/// The target id of a unit: `(UNIT)n` up to [`SHORT_UNIT_NAME_MAX`] bases,
/// else `TR<period>_<hash>` with a 64-bit hash of the unit, so the same unit
/// has the same id in every file.
pub fn unit_name(unit: &[u8]) -> String {
    if unit.len() <= SHORT_UNIT_NAME_MAX {
        format!("({})n", String::from_utf8_lossy(unit))
    } else {
        format!("TR{}_{:016x}", unit.len(), fnv1a(unit))
    }
}

/// A unit as it is stored: upper-case, with every letter other than `ACGT`
/// as `N`. ULTRA writes `*` for a consensus column it has no base for, and
/// the aligner treats every such column as unknown.
pub fn stored_unit(unit: &[u8]) -> Vec<u8> {
    unit.iter()
        .map(|c| match c.to_ascii_uppercase() {
            c @ (b'A' | b'C' | b'G' | b'T') => c,
            _ => b'N',
        })
        .collect()
}

/// What goes in a BPAF file besides the records.
#[derive(Clone, Debug, Default)]
pub struct BpafOptions {
    /// The `program` metadata entry: the program and its version.
    pub program: String,
    /// The `command` metadata entry: the command line.
    pub command: Option<String>,
    /// The name of the FASTA file the sequences came from.
    pub query_file: Option<String>,
    /// Store the sequence of every repeat (the input's letters over the
    /// repeat's span), as stretches of the sequence it is on.
    pub embed_repeats: bool,
    /// Accept records in any order. The file is then marked sorted by query
    /// only if they came in that order. Without this a record out of order is
    /// an error.
    pub any_order: bool,
}

impl BpafOptions {
    /// `program` with this crate's version, and the command line this
    /// process was started with.
    pub fn for_program(name: &str) -> Self {
        BpafOptions {
            program: format!("{name} (ultra-rs {})", env!("CARGO_PKG_VERSION")),
            command: Some(std::env::args().collect::<Vec<_>>().join(" ")),
            ..Default::default()
        }
    }
}

/// One repeat (or part of one) to write.
pub struct TandemRecord<'a> {
    /// Name of the sequence the repeat is on.
    pub query: &'a str,
    /// First base of the aligned stretch on that sequence, 1-based.
    pub q_start: u64,
    /// The unit, as the alignment's columns.
    pub unit: &'a [u8],
    pub alignment: &'a Alignment,
    pub score: Option<f32>,
    /// What `score` is measured in (the scoring-system name).
    pub scoring: &'a str,
    /// The number shared by the parts of a split repeat (the `call` tag);
    /// `None` for a repeat that is not split.
    pub call: Option<u64>,
    /// The unit is one copy of the repeat, not a consensus.
    pub unit_is_copy: bool,
    /// The bases from `q_start` on (at least as many as the alignment
    /// covers), to store with [`BpafOptions::embed_repeats`].
    pub bases: Option<&'a [u8]>,
}

/// Writes a BPAF file of tandem repeat records. Records must come in order
/// of sequence, then start: the file is marked sorted by query, and a record
/// out of order is an error (unless [`BpafOptions::any_order`] is set).
pub struct TandemWriter<W: Write> {
    w: v1::Writer<W>,
    /// Stored unit -> its target id.
    units: HashMap<Vec<u8>, String>,
    unit_names: HashSet<String>,
    queries: HashSet<String>,
    embed_repeats: bool,
    /// Sequences already warned about letters that cannot be stored.
    warned: HashSet<String>,
}

impl<W: Write> TandemWriter<W> {
    /// Starts a file on `sink` (written front to back), compressed with
    /// Zstandard.
    pub fn new(sink: W, opts: &BpafOptions) -> io::Result<Self> {
        let require_sort = (!opts.any_order).then_some(SortOrder::Query);
        let options = v1::Options { require_sort, ..v1::Options::default() };
        let mut w = v1::Writer::new(sink, options).map_err(lib)?;
        if !opts.program.is_empty() {
            w.set_meta(meta_key::PROGRAM, &opts.program);
        }
        if let Some(c) = &opts.command {
            w.set_meta(meta_key::COMMAND, c);
        }
        if let Some(f) = &opts.query_file {
            w.set_query_file(f);
        }
        Ok(TandemWriter {
            w,
            units: HashMap::new(),
            unit_names: HashSet::new(),
            queries: HashSet::new(),
            embed_repeats: opts.embed_repeats,
            warned: HashSet::new(),
        })
    }

    fn describe(&mut self, query: &str) -> io::Result<()> {
        if !self.queries.contains(query) {
            self.w.describe_query(query, Alphabet::Nucleotide, None).map_err(lib)?;
            self.queries.insert(query.to_string());
        }
        Ok(())
    }

    /// Records the length and MD5 of a sequence from its letters (not stored).
    /// A sequence given this way before its first record has its place in
    /// the sequence table fixed by this call.
    pub fn add_query_sequence(&mut self, name: &str, letters: &[u8]) -> io::Result<()> {
        self.queries.insert(name.to_string());
        self.w.add_query_sequence(name, Alphabet::Nucleotide, letters, false).map_err(lib)
    }

    /// Records the length and MD5 of a sequence, counted while it was read.
    pub fn add_query_digest(&mut self, name: &str, length: u64, md5: [u8; 16]) -> io::Result<()> {
        self.queries.insert(name.to_string());
        self.w.add_query_digest(name, Alphabet::Nucleotide, length, md5).map_err(lib)
    }

    fn target(&mut self, unit: &[u8]) -> io::Result<String> {
        if let Some(name) = self.units.get(unit) {
            return Ok(name.clone());
        }
        // Two different units must not share an id, whatever the hash says.
        let base = unit_name(unit);
        let mut name = base.clone();
        let mut k = 2;
        while !self.unit_names.insert(name.clone()) {
            name = format!("{base}.{k}");
            k += 1;
        }
        self.w.add_target_sequence(&name, Alphabet::Nucleotide, unit, true).map_err(lib)?;
        self.w.set_target_circular(&name).map_err(lib)?;
        self.units.insert(unit.to_vec(), name.clone());
        Ok(name)
    }

    /// Writes one record. Returns `false`, writing nothing, when the
    /// alignment has no bases or uses no unit columns. The unit is stored as
    /// [`stored_unit`] gives it.
    pub fn write_record(&mut self, r: &TandemRecord) -> io::Result<bool> {
        let Some(e) = encode_alignment(r.alignment) else {
            return Ok(false);
        };
        if r.unit.len() != r.alignment.period {
            return Err(invalid(format!(
                "unit of {} bases for an alignment of period {}",
                r.unit.len(),
                r.alignment.period
            )));
        }
        self.describe(r.query)?;
        let target = self.target(&stored_unit(r.unit))?;
        let cigar = Cigar::new(e.match0, e.pairs.iter().map(|&(i, m)| Pair::new(i, m)).collect());
        let mut rec = Record::new(
            r.query,
            target,
            r.q_start,
            r.q_start + e.q_len - 1,
            e.t_start,
            e.t_start + e.t_len - 1,
            false,
            cigar,
        );
        rec.target_circular = true;
        rec.score = r.score;
        rec.scoring_system = Some(r.scoring.to_string());
        if let Some(c) = r.call {
            rec.tags.push((tandem::TAG_CALL.to_string(), TagValue::Int(c as i64)));
        }
        if r.unit_is_copy {
            rec.tags.push((tandem::TAG_UNIT_SOURCE.to_string(), TagValue::Text(tandem::UNIT_SOURCE_COPY.to_string())));
        }
        self.w.write_record(&rec).map_err(lib)?;
        if self.embed_repeats {
            if let Some(b) = r.bases.filter(|b| b.len() as u64 >= e.q_len) {
                // A repeat whose letters BPAF cannot store is left out, with a
                // warning: its letters are not changed to fit.
                let letters = &b[..e.q_len as usize];
                if let Err(err) = self.w.add_query_fragment(r.query, Alphabet::Nucleotide, r.q_start, letters) {
                    if self.warned.insert(r.query.to_string()) {
                        eprintln!("Warning: some repeats on {:?} are not stored in the BPAF file: {err}", r.query);
                    }
                }
            }
        }
        Ok(true)
    }

    /// Writes the tail. Call once, last.
    pub fn finish(self) -> io::Result<W> {
        self.w.finish().map_err(lib)
    }
}

impl TandemWriter<Vec<u8>> {
    /// Moves the bytes written so far to `out`.
    pub fn drain_to(&mut self, out: &mut dyn Write) -> io::Result<()> {
        let buf = self.w.get_mut();
        out.write_all(buf)?;
        buf.clear();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn alignment(period: usize, phase: usize, runs: &[(Op, u64)]) -> Alignment {
        Alignment {
            period,
            phase,
            runs: runs.to_vec(),
            score: 0,
        }
    }

    #[test]
    fn alignments_become_coordinates_and_cigar() {
        use Op::*;
        // Spec A.5: unit ACG, query CGACGTACAC.
        let a = alignment(
            3,
            1,
            &[
                (Aligned, 5),
                (Inserted, 1),
                (Aligned, 2),
                (Skipped, 1),
                (Aligned, 2),
            ],
        );
        assert_eq!(
            encode_alignment(&a),
            Some(Encoded {
                q_len: 10,
                t_start: 2,
                t_len: 10,
                match0: 5,
                pairs: vec![(-1, 2), (1, 2)],
            })
        );
        // Gaps at the ends and next to each other; skipped columns at the
        // ends are dropped and move the start column around the unit.
        let a = alignment(
            4,
            3,
            &[
                (Skipped, 2),
                (Inserted, 3),
                (Skipped, 1),
                (Aligned, 6),
                (Inserted, 1),
                (Skipped, 5),
            ],
        );
        assert_eq!(
            encode_alignment(&a),
            Some(Encoded {
                q_len: 10,
                t_start: 2,
                t_len: 7,
                match0: 0,
                pairs: vec![(-3, 0), (1, 6), (-1, 0)],
            })
        );
        assert_eq!(encode_alignment(&alignment(3, 0, &[(Inserted, 4)])), None);
        assert_eq!(encode_alignment(&alignment(3, 0, &[(Skipped, 4)])), None);
        assert_eq!(encode_alignment(&alignment(3, 0, &[])), None);
        assert_eq!(encode_alignment(&alignment(0, 0, &[(Aligned, 4)])), None);
    }

    #[test]
    fn gaps_of_a_period_or_more_are_reduced() {
        use Op::*;
        // 7 columns skipped in a unit of 3 is the same as 1; 6 is the same as
        // none, and the matches either side join.
        let a = alignment(3, 0, &[(Aligned, 4), (Skipped, 7), (Aligned, 2), (Skipped, 4), (Skipped, 2), (Aligned, 3)]);
        assert_eq!(
            encode_alignment(&a),
            Some(Encoded { q_len: 9, t_start: 1, t_len: 10, match0: 4, pairs: vec![(1, 5)] })
        );
    }

    #[test]
    fn records_read_back() {
        use Op::*;
        let a = alignment(3, 1, &[(Aligned, 5), (Inserted, 1), (Aligned, 2), (Skipped, 1), (Aligned, 2)]);
        let seq = [b"N".repeat(100), b"CGACGTACACGTACAC".to_vec()].concat();
        let rec = |q_start: u64, call, copy| TandemRecord {
            query: "chr1",
            q_start,
            unit: b"ACG",
            alignment: &a,
            score: Some(1.5),
            scoring: "ultra",
            call,
            unit_is_copy: copy,
            bases: Some(&seq[q_start as usize - 1..]),
        };
        let opts = BpafOptions { program: "test".into(), embed_repeats: true, ..Default::default() };
        let mut w = TandemWriter::new(Vec::new(), &opts).unwrap();
        w.add_query_sequence("chr1", &seq).unwrap();
        assert!(w.write_record(&rec(101, None, false)).unwrap());
        assert!(w.write_record(&rec(105, Some(1), true)).unwrap());
        let empty = alignment(3, 0, &[(Inserted, 2)]);
        assert!(!w.write_record(&TandemRecord { alignment: &empty, ..rec(110, None, false) }).unwrap());
        let file = w.finish().unwrap();

        let r = v1::Reader::from_vec(file).unwrap();
        assert_eq!(r.sort_order(), v1::SortOrder::Query);
        let q = r.query_info("chr1").unwrap();
        assert_eq!((q.length, q.md5.is_some(), q.partial, q.length_stated), (Some(116), true, true, false));
        let t = r.target_info("(ACG)n").unwrap();
        assert!(t.circular && t.has_letters && t.length == Some(3));
        let recs: Vec<Record> = r.records().map(|x| x.unwrap()).collect();
        assert_eq!(recs.len(), 2);
        assert_eq!((recs[0].query_start, recs[0].query_end, recs[0].target_start, recs[0].target_end), (101, 110, 2, 11));
        assert!(recs[0].target_circular && recs[0].tags.is_empty());
        assert_eq!(recs[0].score, Some(1.5));
        assert_eq!(recs[0].scoring_system.as_deref(), Some("ultra"));
        assert_eq!(
            recs[1].tags,
            vec![(tandem::TAG_CALL.to_string(), TagValue::Int(1)), (tandem::TAG_UNIT_SOURCE.to_string(), TagValue::Text("copy".into()))]
        );
        // the bases of both records, as one stretch
        let seqs = r.query_sequences().unwrap();
        assert_eq!(seqs.stretches("chr1"), Some(vec![(101, 114)]));
    }

    #[test]
    fn order_and_errors() {
        let a = alignment(2, 0, &[(Op::Aligned, 6)]);
        let rec = |q_start| TandemRecord {
            query: "s",
            q_start,
            unit: b"CA",
            alignment: &a,
            score: None,
            scoring: "ultra",
            call: None,
            unit_is_copy: false,
            bases: None,
        };
        // out of order: refused, with the library's message prefixed once
        let mut w = TandemWriter::new(Vec::new(), &BpafOptions::default()).unwrap();
        w.write_record(&rec(20)).unwrap();
        let e = w.write_record(&rec(1)).unwrap_err().to_string();
        assert!(e.starts_with("BPAF: ") && !e.contains("BPAF: BPAF:"), "{e}");
        // accepted with any_order, and the file is not marked sorted by query
        let mut w = TandemWriter::new(Vec::new(), &BpafOptions { any_order: true, ..Default::default() }).unwrap();
        w.write_record(&rec(20)).unwrap();
        w.write_record(&rec(1)).unwrap();
        let r = v1::Reader::from_vec(w.finish().unwrap()).unwrap();
        assert_ne!(r.sort_order(), v1::SortOrder::Query);
        assert_eq!(r.records().count(), 2);
    }

    #[test]
    fn unit_ids() {
        assert_eq!(unit_name(b"CA"), "(CA)n");
        let long = vec![b'A'; 33];
        assert_eq!(unit_name(&long), format!("TR33_{:016x}", fnv1a(&long)));
        // The same unit is one target; a different unit is another.
        let a = alignment(2, 0, &[(Op::Aligned, 6)]);
        let mut w = TandemWriter::new(Vec::new(), &BpafOptions::default()).unwrap();
        for (k, unit) in [&b"CA"[..], b"TG", b"CA", b"c*"].into_iter().enumerate() {
            let r = TandemRecord {
                query: "s",
                q_start: 1 + 10 * k as u64,
                unit,
                alignment: &a,
                score: None,
                scoring: "ultra",
                call: None,
                unit_is_copy: false,
                bases: None,
            };
            w.write_record(&r).unwrap();
        }
        let r = v1::Reader::from_vec(w.finish().unwrap()).unwrap();
        // A column with no consensus base is stored as N.
        assert_eq!(r.targets().map(|t| t.name.as_str()).collect::<Vec<_>>(), ["(CA)n", "(TG)n", "(CN)n"]);
    }
}
