//! BPAF output: each repeat aligned to its consensus (see [`crate::bpaf`]).
//! Not in upstream ULTRA.

use std::io::{self, Write};

use super::RepeatFileWriter;
use crate::bpaf::{TandemRecord, TandemWriter};
use crate::cli::Settings;
use crate::repeat::RepeatRegion;

/// The `mats` entry for ULTRA's repeat score.
pub const ULTRA_SCORING: &str = "ultra";

/// Writes one record per repeat, or per sub-repeat of a split repeat, each
/// with the repeat's score. The alignment is made here, when the repeat is
/// written, so runs without BPAF output do no extra work.
///
/// Records are written in order of start, then end, on each sequence. Repeats
/// arrive in order of sequence and start, but a repeat's later parts can start
/// after the next repeat does (repeats can overlap), so each part is held back
/// until no repeat still to come can start before it.
#[derive(Default)]
pub struct BPAFFileWriter {
    writer: TandemWriter,
    /// Parts not yet written, sorted by (start, end); all on `held_seq`.
    held: Vec<Held>,
    held_seq: u64,
    /// Sequence id -> the record it was first seen on, to warn when two records share
    /// an id (their calls then share one query in the file).
    seen: std::collections::HashMap<String, u64>,
    warned: std::collections::HashSet<String>,
}

/// A part waiting to be written.
struct Held {
    query: String,
    /// 1-based start and end on the sequence.
    start: u64,
    end: u64,
    part: crate::wrap_align::Part,
    score: f32,
}

impl BPAFFileWriter {
    pub fn new() -> Self {
        Self::default()
    }

    /// Writes the held parts that start before `before` (all of them with `None`).
    fn release(&mut self, before: Option<u64>, out: &mut dyn Write) -> io::Result<()> {
        let n = before.map_or(self.held.len(), |b| self.held.partition_point(|h| h.start < b));
        for h in self.held.drain(..n) {
            self.writer.write_record(
                out,
                &TandemRecord {
                    query: &h.query,
                    q_start: h.start,
                    unit: &h.part.consensus,
                    alignment: &h.part.alignment,
                    score: Some(h.score),
                    scoring: ULTRA_SCORING,
                },
            )?;
        }
        Ok(())
    }
}

pub use super::sequence_id;

impl RepeatFileWriter for BPAFFileWriter {
    fn initialize_writer(&mut self, _settings: &Settings, out: &mut dyn Write) -> io::Result<()> {
        self.writer.write_header(out)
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
            eprintln!("Warning: more than one sequence is named {query:?}; their repeats share one query in the BPAF file");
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
        for part in parts {
            let (s, e) = (repeat.sequence_start + part.start as u64 + 1, repeat.sequence_start + part.end as u64);
            let at = self.held.partition_point(|h| (h.start, h.end) <= (s, e));
            self.held.insert(at, Held { query: query.to_string(), start: s, end: e, part, score: repeat.region_score });
        }
        Ok(())
    }

    fn end_writer(&mut self, _settings: &Settings, out: &mut dyn Write) -> io::Result<()> {
        self.release(None, out)?;
        self.writer.finish(out)
    }
}
