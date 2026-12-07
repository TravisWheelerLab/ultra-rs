//! Reads the BPAF files `ultra --bpaf` and `ultrafast --bpaf` write, with
//! the format's reference reader, and checks them against the tandem repeat
//! convention (BPAF version 1, Appendix A), for the tests of both tools.

use bpaf_format::v1::{Reader, SortOrder};
use bpaf_format::{SequenceSource, Strand, TagValue};

pub struct Rec {
    pub query: String,
    /// 1-based.
    pub q_start: u64,
    pub q_len: u64,
    pub unit_id: String,
    pub unit: Vec<u8>,
    /// 1-based column of the unit.
    pub t_start: u64,
    pub t_len: u64,
    pub score: f32,
    pub scoring: String,
    pub match0: u64,
    pub pairs: Vec<(i64, u64)>,
    /// The `call` tag: shared by the parts of a split repeat.
    pub call: Option<i64>,
    /// The `unit_source` tag is `copy`.
    pub unit_is_copy: bool,
}

impl Rec {
    pub fn period(&self) -> usize {
        self.unit.len()
    }
    pub fn copies(&self) -> f64 {
        self.t_len as f64 / self.unit.len() as f64
    }
    /// Bases with no unit column, and unit columns with no base.
    pub fn gaps(&self) -> (u64, u64) {
        let ins = self
            .pairs
            .iter()
            .filter(|p| p.0 < 0)
            .map(|p| -p.0 as u64)
            .sum();
        let del = self
            .pairs
            .iter()
            .filter(|p| p.0 > 0)
            .map(|p| p.0 as u64)
            .sum();
        (ins, del)
    }
    /// Walks the alignment over `seq` (the whole sequence the repeat is on)
    /// and the unit laid end to end, checking that the CIGAR uses exactly the
    /// record's spans. Returns (aligned columns, those where the letters agree).
    pub fn walk(&self, seq: &[u8]) -> (u64, u64) {
        let p = self.unit.len() as u64;
        assert!(
            self.t_start >= 1 && self.t_start <= p,
            "t_start {} of {p}",
            self.t_start
        );
        assert!(self.q_len >= 1 && self.t_len >= 1);
        let q = &seq[self.q_start as usize - 1..(self.q_start + self.q_len) as usize - 1];
        let (mut qi, mut x) = (0u64, self.t_start);
        let (mut aligned, mut same) = (0u64, 0u64);
        let mut run = |n: u64, qi: &mut u64, x: &mut u64| {
            for _ in 0..n {
                let (a, b) = (q[*qi as usize], self.unit[((*x - 1) % p) as usize]);
                aligned += 1;
                same += a.eq_ignore_ascii_case(&b) as u64;
                *qi += 1;
                *x += 1;
            }
        };
        run(self.match0, &mut qi, &mut x);
        for &(indel, m) in &self.pairs {
            assert!(indel != 0);
            if indel > 0 {
                x += indel as u64;
            } else {
                qi += (-indel) as u64;
            }
            run(m, &mut qi, &mut x);
        }
        assert_eq!(
            (qi, x - self.t_start),
            (self.q_len, self.t_len),
            "CIGAR and spans"
        );
        // The writer's rules (Appendix A.2).
        if let (Some(first), Some(last)) = (self.pairs.first(), self.pairs.last()) {
            assert!(
                !(self.match0 == 0 && first.0 > 0),
                "starts with skipped columns"
            );
            assert!(!(last.1 == 0 && last.0 > 0), "ends with skipped columns");
        }
        assert!(self.pairs.iter().all(|x| x.0 < p as i64), "skips a whole unit or more");
        (aligned, same)
    }
}

/// Every record of a tandem BPAF file, checking the layout on the way: sorted
/// by query, every query nucleotide with no letters stored, every unit stored
/// whole as a circular target one period long under a distinct id, and
/// `target_circular` with a score on each record.
pub fn read(b: &[u8]) -> Vec<Rec> {
    let r = Reader::from_vec(b.to_vec()).expect("a BPAF version 1 file");
    assert_eq!(r.sort_order(), SortOrder::Query, "sorted by query");
    for q in r.queries() {
        assert!(!q.has_letters, "letters of {} are stored", q.name);
        assert!(!q.circular);
    }
    let units = r.target_sequences().unwrap();
    for t in r.targets() {
        assert!(t.circular && t.has_letters && !t.partial, "unit {} stored whole and circular", t.name);
    }
    let unit = |id: &str| {
        let n = r.target_info(id).unwrap().length.unwrap();
        units.get(id, 1, n, Strand::Plus).unwrap().into_bytes()
    };
    r.records()
        .map(|x| {
            let x = x.unwrap();
            assert!(x.target_circular && !x.orient_c, "circular, forward");
            let cigar = x.cigar.clone().unwrap();
            let tag = |name: &str| x.tags.iter().find(|t| t.0 == name).map(|t| t.1.clone());
            Rec {
                query: x.query_id.clone(),
                q_start: x.query_start,
                q_len: x.query_end - x.query_start + 1,
                unit: unit(&x.target_id),
                unit_id: x.target_id.clone(),
                t_start: x.target_start,
                t_len: x.target_end - x.target_start + 1,
                score: x.score.expect("a score"),
                scoring: x.scoring_system.clone().unwrap(),
                match0: cigar.match0,
                pairs: cigar.pairs.iter().map(|p| (p.indel, p.match_after)).collect(),
                call: tag("call").map(|v| match v {
                    TagValue::Int(n) => n,
                    other => panic!("call tag {other:?}"),
                }),
                unit_is_copy: match tag("unit_source") {
                    None => false,
                    Some(TagValue::Text(t)) if t == "copy" => true,
                    other => panic!("unit_source tag {other:?}"),
                },
            }
        })
        .collect()
}
