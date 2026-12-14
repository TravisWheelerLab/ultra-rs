# ultrafast

A hybrid tandem-repeat annotator built on this repository's ULTRA library. It writes ULTRA's JSON format.

- **FasTAN** (a Rust port of Gene Myers' tandem-array finder, `src/ultrafast/fastan.rs`) finds arrays of
  any period (up to about 30 kb) quickly. Each array gets a TRF-style iterative consensus unit
  (`src/ultrafast/consensus.rs`) and is split where the unit changes.
- **ULTRA** runs in-process at a short maximum period (`-p`, default 50), alongside FasTAN.
  At short periods its sensitivity matters most and its cost is lowest.
- The two call sets are merged (see [Merging](#merging)).

ULTRA calls keep ULTRA's own units, `Score` and `PositionScoreDeltas`, except calls joined from several
pieces (see [Merging](#merging)), which are scored again over their whole span. FasTAN calls are scored per base on
the same scale (`--delta-model ultra`, bits), so the output works anywhere ULTRA's
`--json --show_delta` output does, e.g. as RepeatMasker Aurora's `-U` input.

## Building
`ultrafast` is a second command in the `ultra-repeats` crate, so installing the crate installs it
along with `ultra` (see the main README):
```
cargo install ultra-repeats            # from crates.io, releases after 0.3.0
cargo build --release                  # or, in a clone: target/release/ultrafast
cargo install --path .                 # or install from the clone
```
The crate depends on `rayon`, `serde`, `serde_json`, `anyhow` and `clap`. Only `ultrafast` uses them
(`src/ultrafast/` and `src/bin/ultrafast.rs`).

## Usage
```
ultrafast -t 16 -o genome.json genome.fa                 # hybrid, ULTRA at periods <= 50
ultrafast -t 16 genome.fa > genome.json                  # the same, JSON on stdout
ultrafast -p 0 genome.fa > fastan_only.json              # FasTAN only (stdin allowed: '-')
ultrafast --tsv arrays.tsv -o genome.json genome.fa      # also FasTAN's arrays as TSV
ultrafast --bpaf genome.bpaf -o genome.json genome.fa    # also each call aligned to its unit (BPAF)
ultrafast --filler ultra_p50.json -o genome.json genome.fa   # use a separate ULTRA run's calls
```
`-t N` is the total thread count (default: all cores), split between ULTRA and FasTAN, which run at the
same time; `-t 1` runs them one after the other. ULTRA's threads cut each sequence into windows of about
4.4 billion model cells of work (about 4.7 Mb at `-p 50`) and join them where their paths meet, as ULTRA 1.4
does, so with more than one ULTRA thread its calls can differ slightly from run to run (scores in their last
digits, rarely a boundary). `ultrafast -h` lists every option. The main groups are:
- **Consensus:** `--rounds`, `--max-cons-period`, `--no-split`, `--split-min-gain`, `--split-min-frac`.
- **Score deltas:** `--delta-model te --matrices all.mat` scores FasTAN calls with Aurora's TE-alignment
  column scores (nats; experimental). `--delta-scale` multiplies every delta and `Score`.
- **Filter:** `-s`, `--min_length` and `--min_unit` are `ultra`'s options and apply to ULTRA's calls and to
  FasTAN's. The defaults are 0, 10 and 2: `ultra`'s, except for the score.
  - **`-s 0` (the default) reports no call that scores below 0.** ULTRA's own calls score above 0 anyway (it only calls a
    repeat where that beats background; the exception is a rare fragment cut at the edge of a read window). FasTAN's calls are found another way and scored afterwards under
    ULTRA's model, and some score below 0; the default holds them to the floor ULTRA's own calls already meet.
    In a mammalian genome most of them are inside transposable elements (the two halves of an Alu, for
    example); a few are old arrays more diverged than ULTRA's model expects.
  - **`-s -inf` means no score cutoff:** it reports FasTAN's calls whatever they score. `ultra`'s own
    default, `-s -100`, is not the same here, because some FasTAN calls score below -100.
  - FasTAN also finds arrays of under two units, which `--min_unit 2` drops. A FasTAN call that is too short
    or has too few units takes no part in the merge.
- **Merging:**
  - `--filler-min-score` sets a score cutoff for ULTRA calls.
  - `--no-join` keeps ULTRA calls that are pieces of one array as separate calls.
  - `--revote-filler` re-votes ULTRA's units with the TRF-style caller.
  - `--rescore-filler` recomputes ULTRA's deltas.
  - `--rescore-only` puts a `--filler` file on the `te` scale without running FasTAN.

Output is `{"Repeats": [...]}` with ULTRA's fields: `SequenceName`, `Start` (0-based), `Length`, `Period`,
`Score`, `Consensus`, `PositionScoreDeltas`, and `SubRepeats` for arrays split where the unit changes.
`--delta-model te` adds `Matrix`. Numbers have at most six decimals, as ULTRA writes them.
- `SequenceName` is the first word of the FASTA header (RepeatMasker's Aurora matches on it); `ultra
  --json` writes the whole header line. The names must be unique: a repeated name is an error.
- `Consensus` starts at the phase of the array's first copy, as ULTRA's units and the `SubRepeats` do.
- ULTRA's calls are taken from the library in memory; no intermediate files are written. ULTRA reads
  the FASTA itself, so stdin works only with `-p 0` or `--filler`. Input must be uncompressed, as for
  `ultra`.
- Any byte other than A/C/G/T (an N, or an IUPAC code such as R) ends a stretch of sequence for FasTAN,
  so a FasTAN array is reported in two parts on either side of one. C FasTAN reads an IUPAC code as
  `A` and keeps going. Each stretch is scanned from its own start, so calls after such a byte can also
  differ slightly from C FasTAN's (on *T. brucei*, with 11 IUPAC bases, about 165 calls had a period
  one base longer or shorter).

### Merging
- A FasTAN call with a period up to `-p` is dropped when ULTRA calls cover more than half of it.
  When such a call is kept and was split where its unit changes, the same rule is applied to each part: a
  part that ULTRA calls cover more than half of is dropped, and what is left of the call is reported in
  pieces. A weak FasTAN call that runs across two microsatellites is otherwise reported with a part that
  repeats one of them.
- A FasTAN call with a longer period, which ULTRA cannot report, is compared with the ULTRA calls it
  overlaps, all scored under ULTRA's model. It is kept when its score over its whole span is higher than
  the ULTRA calls' scores on the bases they share with it, by more than 2 bits for every base its unit is
  longer than the unit of the ULTRA call sharing the most bases. Two bits is the information in one base.
  A longer unit has more bases to fit to the same array, and without this charge ultrafast sometimes
  reports a divergent array at two or three times its period. Otherwise the first rule applies.
- A FasTAN call kept this way replaces each ULTRA call that it covers more than half of and outscores on
  the bases the two share. Other ULTRA calls inside it are reported as well. So a 21-23 bp unit, which
  ULTRA at `-p 20` would call at period 20 with an indel in every copy, is reported at its own period. A
  satellite whose copies each hold a short microsatellite is reported as the satellite, along with any
  microsatellite call that it does not outscore. A long microsatellite that interrupts a satellite is
  reported in addition to the satellite.
- A FasTAN call that is a fragment of one larger ULTRA call (the ULTRA call covers more than half of it,
  and it covers no more than half of the ULTRA call) is never kept this way.
- The ULTRA calls that remain are then joined where they are pieces of one array: two calls of the same
  period whose units differ in at most a tenth of their positions, the second starting no more than two
  units after the first ends, when reading the gap as part of the array costs little. The joined call
  has the longer piece's unit, lists the pieces' units as `SubRepeats` where they differ, and is scored
  again. `--no-join` turns this off.
- Calls can still overlap. `--prefer-fastan` keeps every FasTAN call and drops ULTRA calls covered
  more than half by FasTAN calls. With `--filler`, the cap is the longest period in the file.

### Memory
The consensus and score-delta alignments keep a traceback of 2 bits per cell, in windows of at most 2^28
cells (64 MB) each; windows of one array run in parallel, so peak memory is about 64 MB per busy thread
plus the sequence. Units so long that three copies would pass 2^28 cells (about 9.5 kb) are aligned in
windows shorter than three units.

### Environment
- `ULTRAFAST_WINDOW` (FasTAN's scan window in bp, default 2,000,000; 0 = each stretch whole, as C FasTAN)
  and `ULTRAFAST_SPLIT_DEBUG` (prints split decisions to stderr) are for testing. So are
  `ULTRAFAST_JOIN_DEBUG` (prints each join candidate and its cost) and `ULTRAFAST_JOIN_COST` (the highest
  cost at which two calls are joined).

### Alignments (`--bpaf`)
`--bpaf FILE` also writes every call aligned to its consensus unit, as a BPAF (version 1) file in the layout
`ultra --bpaf` uses (see the main README): one record per call, or per `SubRepeats` entry, with the sequence
as the query and the unit as a circular target. The units are stored in the file, and every sequence is listed
with its length and MD5. Each record carries the call's `Score`; the scoring system is `ultra`, or the matrix
name for calls scored with `--delta-model te`. Records are in order of start, then end, on each sequence, so
where calls overlap a call's parts are not always next to one another; the parts of one call share a number in
the `call` tag. A FasTAN array with a period above `--max-cons-period` has its middle copy as its unit, not a
consensus, and its record has the tag `unit_source` = `copy`. Every FasTAN call is written, whatever its unit.

`--bpaf-embed-repeats` also stores the sequence of every call, the input's letters over the call's span, as
stretches of the sequence it is on, so the alignments can be read without the FASTA. The rest of the sequence
is not stored. The letters are stored as they are in the input, upper-cased. A call whose span holds a letter
BPAF can't store (anything but `ACGT` and the IUPAC codes) gets no bases stored, with a warning; the sequence's
other calls are stored. Letters are never changed to fit.

The alignments are made after the calls, on `-t` threads (about 15 s more on a run of 52 s for a 24 Mb
simulated genome at 8 threads).

## As a library
The hybrid is also in the `ultra_repeats` library, as the module `ultra_repeats::ultrafast`. The command
calls `ultrafast::hybrid` and writes the result. Releases after 0.3.0 on crates.io include the module. To
use the current state of the repository:
```toml
[dependencies]
ultra-repeats = { git = "https://github.com/TravisWheelerLab/ultra-rs", branch = "main" }
```
```rust
use ultra_repeats::ultrafast;
let opt = ultrafast::HybridOptions { ultra_period: 50, threads: 8, ..Default::default() };
let h = ultrafast::hybrid("genome.fa", &opt)?;
for r in &h.repeats {   // ULTRA's JSON records, sorted by sequence and start
    println!("{}\t{}\t{}\t{}\t{}", r.sequence_name, r.start, r.start + r.length, r.period, r.consensus);
}
h.write_json(std::io::stdout())?;   // the same JSON the command writes
h.write_bpaf(std::fs::File::create("genome.bpaf")?)?;   // the alignments, as --bpaf writes them
// or h.write_bpaf_with(file, &ultra_repeats::bpaf::BpafOptions { embed_repeats: true, ..Default::default() })
```
`HybridOptions::default()` matches the command's defaults; its fields correspond to the command-line
options. `Hybrid` also holds the sequences read (`seqs`) and every FasTAN array before merging (`arrays`).
`hybrid` takes a file path because ULTRA reads the FASTA itself. The lower-level steps are public too:
`annotate` (FasTAN + consensus), `run_ultra`, `read_ultra_json` and `to_ultra_json` (merge and score).

## Performance
Benchmarked on the ULTRA paper's nine genomes and their shuffled copies, scored at periods ≤ 500 as in the
paper. Coverage is the fraction of the genome covered; false coverage is the same on the shuffled genome;
FDR is false coverage over coverage. "ultra" is this repository's `ultra -p 500` (0.2.x). All runs used one
thread per sequence; CPU is the total over all jobs.

| genome | ultrafast coverage (FDR) | ultra -p 500 coverage (FDR) |
|---|---|---|
| *C. trachomatis* | 0.66% (0.10) | 0.75% (0.09) |
| *P. torridus* | 2.68% (0.09) | 2.65% (0.09) |
| *T. aquaticus* | 3.79% (0.12) | 4.33% (0.10) |
| *H. marismortui* | 1.33% (0.12) | 1.42% (0.12) |
| *M. tuberculosis* | 4.15% (0.07) | 4.46% (0.07) |
| *S. coelicolor* | 6.37% (0.20) | 7.18% (0.19) |
| *P. falciparum* | 39.61% (0.29) | 40.95% (0.32) |
| *T. brucei* | 6.11% (0.01) | 6.25% (0.01) |
| *N. crassa* | 5.59% (0.03) | 5.49% (0.03) |
| total CPU | 1,749 s | 46,245 s |

- ultrafast covers 87-102% of what `ultra -p 500` covers. Its FDR is within 0.02 of ultra's: higher on six
  genomes, lower on three.
- It uses about 4% of the CPU time. On a synthetic file dense with long-unit arrays the gain is smaller
  (a reviewer measured 1 min 55 s against 4 min 15 s at `-t 8`): it depends on content.
- Against TRF and tantan on the same genomes, ultrafast covers 1.5-2.4 times what TRF covers and 1.6-6
  times what tantan covers. Its FDR is lower than both on every genome except *P. falciparum* (0.29,
  against 0.14 for TRF and 0.09 for tantan).
- On two simulated sets (640 arrays with units of 2-500 bp; 768 short arrays with units of 1-10 bp),
  ultrafast reports the exact unit for 54% and 68% of arrays. That is more than TRF, tantan, ULTRA 1.2.1
  or FasTAN alone. TRF reports the right period more often (85-88% of called arrays, against 78-84%),
  and TRF and FasTAN alone call fewer bases outside the arrays. Some "wrong" periods are multiples of the
  simulated unit in arrays where slippage duplicated several units at once, so the bases match better at
  the multiple (e.g. two near-identical 32 bp blocks of a diverged 8 bp unit); TRF, tantan and ULTRA
  without a period cap report those at the multiple too.

## Provenance and licence
- `src/ultrafast/fastan.rs` is a port of FasTAN 0.8 (`FasTAN.c`, and daligner's `align.c` wave aligner).
  Gene Myers' BSD-style notice is kept in the file and in `LICENSE-FASTAN`, which the crates.io package
  and the release downloads include.
- `src/ultrafast/consensus.rs` and `src/ultrafast/deltas.rs` are new code. The consensus vote follows the rule of TRF's
  `get_consensus` (Benson 1999; TRF 4.09 `tr30dat.c`): a column takes the plurality of A/C/G/T/gap, and
  an insertion is added where at least half the copies have one. That rule was reimplemented, not copied;
  the alignment and windowing around it differ from TRF's.
- The rest of the code is BSD-3-Clause (`LICENSE`).
