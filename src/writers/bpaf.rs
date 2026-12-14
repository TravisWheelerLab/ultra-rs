//! BPAF output: each repeat aligned to its consensus (see [`crate::bpaf`]).
//! Not in upstream ULTRA.

use std::collections::{HashMap, HashSet};
use std::io::{self, Write};

use super::RepeatFileWriter;
use crate::bpaf::{BpafOptions, TandemRecord, TandemWriter};
use crate::cli::Settings;
use crate::fasta_reader::SequenceRead;
use crate::repeat::RepeatRegion;

/// The scoring-system name for ULTRA's repeat score.
pub const ULTRA_SCORING: &str = "ultra";

/// Writes one record per repeat, or per sub-repeat of a split repeat, each
/// with the repeat's score. The alignment is made here, when the repeat is
/// written, so runs without BPAF output do no extra work.
///
/// Records are written in order of start, then end, on each sequence (so the
/// file is marked sorted by query, unless two sequences share a name). Repeats
/// arrive in order of sequence and start, but a repeat's later parts can start
/// after the next repeat does (repeats can overlap), so each part is held back
/// until no repeat still to come can start before it.
#[derive(Default)]
pub struct BPAFFileWriter {
    /// Written into memory and moved to the output on every call: the
    /// reference writer owns its sink, while ULTRA hands each writer its
    /// output call by call.
    writer: Option<TandemWriter<Vec<u8>>>,
    /// Parts not yet written, sorted by (start, end); all on `held_seq`.
    held: Vec<Held>,
    held_seq: u64,
    /// The last `call` number given to a split repeat.
    calls: u64,
    /// Sequence id -> the record it was first seen on, to warn when two records share
    /// an id (their calls then share one query in the file).
    seen: HashMap<String, u64>,
    warned: HashSet<String>,
}

/// A part waiting to be written.
struct Held {
    query: String,
    /// 1-based start and end on the sequence.
    start: u64,
    end: u64,
    part: crate::wrap_align::Part,
    score: f32,
    call: Option<u64>,
}

impl BPAFFileWriter {
    pub fn new() -> Self {
        Self::default()
    }

    fn writer(&mut self) -> &mut TandemWriter<Vec<u8>> {
        self.writer.as_mut().expect("initialize_writer is called first")
    }

    /// Writes the held parts that start before `before` (all of them with `None`).
    fn release(&mut self, before: Option<u64>, out: &mut dyn Write) -> io::Result<()> {
        let n = before.map_or(self.held.len(), |b| self.held.partition_point(|h| h.start < b));
        let held: Vec<Held> = self.held.drain(..n).collect();
        for h in held {
            self.writer().write_record(&TandemRecord {
                query: &h.query,
                q_start: h.start,
                unit: &h.part.consensus,
                alignment: &h.part.alignment,
                score: Some(h.score),
                scoring: ULTRA_SCORING,
                call: h.call,
                unit_is_copy: false,
                bases: None,
            })?;
        }
        self.writer().drain_to(out)
    }
}

pub use super::sequence_id;

impl RepeatFileWriter for BPAFFileWriter {
    fn initialize_writer(&mut self, settings: &Settings, out: &mut dyn Write) -> io::Result<()> {
        let mut opts = BpafOptions::for_program("ultra");
        // Two sequences with one name share a query, and the second one's
        // records start over: the file is then left unsorted rather than refused.
        opts.any_order = true;
        if !settings.in_file.is_empty() {
            opts.query_file = Some(settings.in_file.clone());
        }
        self.writer = Some(TandemWriter::new(Vec::new(), &opts)?);
        self.writer().drain_to(out)
    }

    fn write_repeat(
        &mut self,
        _settings: &Settings,
        repeat: &RepeatRegion,
        out: &mut dyn Write,
    ) -> io::Result<()> {
        let Some(parts) = repeat.consensus_alignment() else {
            return Ok(());
        };
        let query = sequence_id(&repeat.sequence_name);
        let first = *self.seen.entry(query.to_string()).or_insert(repeat.sequence_id);
        if first != repeat.sequence_id && self.warned.insert(query.to_string()) {
            eprintln!("Warning: more than one sequence is named {query:?}; their repeats share one query in the BPAF file, which is then not sorted by query");
        }
        // every held part that starts before this repeat (or is on an earlier
        // sequence) can be written now
        let start = repeat.sequence_start + 1;
        if self.held_seq != repeat.sequence_id {
            self.release(None, out)?;
            self.held_seq = repeat.sequence_id;
        } else {
            self.release(Some(start), out)?;
        }
        let call = (parts.len() > 1).then(|| {
            self.calls += 1;
            self.calls
        });
        for part in parts {
            let (s, e) = (repeat.sequence_start + part.start as u64 + 1, repeat.sequence_start + part.end as u64);
            let at = self.held.partition_point(|h| (h.start, h.end) <= (s, e));
            self.held.insert(at, Held { query: query.to_string(), start: s, end: e, part, score: repeat.region_score, call });
        }
        Ok(())
    }

    fn sequences_read(&mut self, sequences: &[SequenceRead]) {
        // A name used by more than one sequence gets no length or MD5: there
        // is one entry for it, and which sequence it stood for would be a guess.
        let mut count: HashMap<&str, usize> = HashMap::new();
        for s in sequences {
            *count.entry(sequence_id(&s.name)).or_default() += 1;
        }
        for s in sequences {
            let id = sequence_id(&s.name);
            if let (1, Some(md5)) = (count[id], s.md5) {
                if let Err(e) = self.writer().add_query_digest(id, s.length, md5) {
                    eprintln!("Warning: the length and MD5 of {id:?} are not in the BPAF file: {e}");
                }
            }
        }
    }

    fn end_writer(&mut self, _settings: &Settings, out: &mut dyn Write) -> io::Result<()> {
        self.release(None, out)?;
        if let Some(mut w) = self.writer.take() {
            w.drain_to(out)?;
            out.write_all(&w.finish()?)?;
        }
        Ok(())
    }
}
