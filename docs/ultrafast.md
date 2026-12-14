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

## Long units (`--long-units`)
FasTAN considers no period above 30 kb and reports few above 10 kb, and ULTRA's limit is far lower.
`--long-units FILE` adds a third search, for tandem arrays whose unit is 10 kb to several megabases long,
and writes what it finds to `FILE`. On CHM13 v2.0 the hybrid made 26 calls with a period from 10 to 30 kb,
and this search made 100 more in that range that lie mostly outside the hybrid's calls. It is off by
default. It runs after the hybrid and does not change the `Repeats` JSON, the TSV or
the BPAF file: on CHM13 chr21 at `-t 1` the three files were byte-identical with and without the option.
```
ultrafast -t 16 -o genome.json --long-units genome.long.json genome.fa
```

### What it reports
A call is a stretch made of at least two adjacent copies of a unit, in the same orientation.
- The second copy must be nearly complete and must touch the first. This was tested on constructed
  chains of a 40 kb unit: a second copy 90% complete was called, one 60% complete was not, and two full
  copies with 30 kb of unique sequence between them were not. A gap of up to 15% of the copy distance is
  allowed.
- Copies may differ in length. A copy can carry insertions and deletions of many kilobases, or lack a
  module that other copies have.
- Only same-strand matches are used, so an inverted duplicate is not reported. An array can still hold
  inverted pieces between its forward matches.
- The hybrid's own calls (ULTRA's and FasTAN's) are masked first, and a call that lies more than half
  inside them is dropped. Satellites and their higher-order repeats are in those calls already.

### Options
- `--long-min-period BP` (default 10000): the shortest median period reported. Seeds are paired only with
  copies at least 5 kb apart, and periods under 10 kb have not been tested.
- `--long-max-lag BP` (default 5000000): the largest distance between two matching copies. A unit longer
  than this cannot be found.

- `--long-inverted` (experimental, off by default): adds two keys to the same file. `InvertedRepeats`
  lists long inverted pairs. Each record has a `Left` and a `Right` arm (the left arm matches the reverse
  complement of the right), `Spacer` (the bases between them), `ArmLength` (the shorter arm),
  `AlignedFraction`, `Identity` and `MaskedFraction` as above, `Structure` (`palindrome` when the spacer
  is no longer than the shorter arm, otherwise `dispersed`) and `Family` (an index into
  `SegmentFamilies`). Inverted pairs are found with steps 1 to 4 of "How it works" below, except that
  each seed is paired with later instances of its reverse complement, up to `--long-max-lag` away.
  Unlike a long-unit array, a chain is then cut wherever the offset between its two arms changes by
  more than 2 kb, so that each arm is one co-linear stretch. An insertion of more than 2 kb in one copy
  therefore splits a pair in two, and a piece shorter than the minimum arm is lost. Arm ends are then
  extended base by base, by up to 1 kb, until the arms stop matching. `--long-min-arm BP` (default
  10000) sets the shortest arm. Arms down to 2% shorter are kept, because extended ends were up to
  about 200 bp short on a synthetic benchmark at 10% divergence.

  A segment with m forward and n inverted copies can give up to m × n overlapping pair records. Under
  `SegmentFamilies`, each repeated segment appears once, as a list of `Copies`. Each copy has `Start`,
  `End`, an `Orientation` relative to the family's `Reference` copy, and the `Identity` of the best pair
  found between it and the reference (null when there is none). The families are built from the
  inverted pairs and from same-strand pairs found the same way (chains of 10 kb or more, without the
  tandem test). Two pair arms are treated as one copy when each covers 90% of the other. Pairs that
  share a copy are put in one family. Two families are merged when at least two thirds of the smaller
  family's copies overlap copies of the other by 80% of both, all with the same relative orientation.
  With lower thresholds, unrelated segments on zebra finch chr16 ended up in one family. At these
  values one segment can instead be split over several families when its copies' ends differ by more
  than about 10%.
  `Links` lists the pairs behind a family, and `InconsistentLinks` counts those whose orientation
  disagrees with the copies' (for example, three copies each inverted relative to the other two).
  `Class` is `palindrome` or `inverted_pair` for two copies in opposite orientation (by the spacer rule
  above), `direct_pair`, `mixed` for three or more copies in both orientations, `direct_multicopy`, or
  `self_match`. Same-strand pairs whose two copies overlap by more than 1 kb (a tandem array) are left
  out, so a tandem array appears in `LongArrays` and only partly, if at all, in `SegmentFamilies`.

  Families do not partition the sequence. Pairs over one mosaic of segments have arms of different
  extents, so one stretch can lie in copies of several families. Each family lists them under
  `Relations`: `within` when at least 90% of its copy bases lie in the other family's copies, `contains`
  for the reverse, `same` for both, and `overlaps` when at least 10% are shared. Each relation also has
  the two fractions and the relative orientation of the shared bases. `TopLevel` marks families that
  are within no other. On zebra finch chr16 most of these relations are partial overlaps, not
  containment. Cutting the sequence into atomic segments at pair ends, with one family per segment,
  was tried. On chr16 the segments came out 0.5 to 2 kb long and the largest families joined unrelated
  segments, so the output keeps the overlapping families and lists their relations. This option was added
  to measure inverted duplication, and its records may change.

The other settings are fields of `LongOptions` in the library: the seed length of 20, the 1 in 8
sampling, the local frequency limit, the chaining gap of 10 kb and drift of 30 kb, and the joining of
chains across breaks of up to 20 kb (`join_gap`) where the copy distance changes by up to 40 kb
(`join_drift`) and the chains overlap by up to 2 kb (`join_overlap`). With `--long-inverted` there are
also `cut_pairs` and `pair_max_jump` (cut pairs at offset changes over 2 kb), `extend_arms`,
`min_arm` and `copy_overlap`.

### How it works
1. Mask. Everything ULTRA and FasTAN called is masked, and no seeds are taken from masked bases.
   Satellites and their higher-order repeats are already in those calls. In tests without the mask,
   spurious long calls were made inside them.
2. Seeds. 20-mers are used as seeds, keeping only 1 in 8 to save time and memory. To choose which to
   keep, the tool selects 1/8 of all hash values, so that for any given 20-mer all instances are either
   kept or skipped. A 20-mer is also skipped wherever it occurs more than 16 times within 100 kb. A
   limit on the count over the whole sequence was tried first. It lost the rDNA array on human chr13
   (76 copies of a 47 kb unit), because the array's own seeds went over the limit.
3. Pairs. Each seed is paired with the next 6 instances of the same 20-mer that are 5 kb to
   `--long-max-lag` downstream. Nearer instances, and instances skipped by the frequency limit, do not
   count toward the 6. A pair is one piece of evidence that the sequence at one position occurs again
   a certain distance later.
4. Chains. Pairs are linked into a chain when they follow one another along the sequence and have
   nearly the same distance. Consecutive pairs in a chain can be up to 10 kb apart (masked bases are
   not counted) and can differ in distance by up to 30 kb, so that a copy can carry a large insertion.
   Two chains are then joined across a longer break, of up to 20 kb with a change of distance of up to
   40 kb. The break can be at most twice the length of the shorter chain, and the change of distance
   at most the length of the shorter chain. A chain shows that one long stretch occurs twice, in the
   same order, at a roughly constant distance.
5. Tandem test. Each chain has two stretches, an earlier copy and a later one. Both stretches of every
   chain are marked on the sequence. A chain is kept only if its earlier copy starts, and its later
   copy ends, inside one region that is marked without a break (a gap of 15% of the distance is
   allowed). Each such region becomes a call. Two copies with unique sequence between them fail this
   test.
6. Period and filters. Every 500 bp along a call, the distance to the nearest chained copy downstream
   is measured. The median of those distances is reported as the period, with the 10th and 90th
   percentiles. A call is dropped if its period is under `--long-min-period`, or if more than half of
   it lies inside ULTRA's and FasTAN's calls.
7. Units. Starting at the beginning of the call, the tool steps forward one copy at a time, each time
   following the chain whose distance is closest to the period. Those steps cut the call into units
   (see "Units depend on where tracing starts" below).
8. Alignment and class. Each unit is aligned to the next one, using the 20-mer matches chained between
   them as anchors, and the call is given a class (below).

### The record
`FILE` holds `{"LongArrays": [...]}`. Coordinates are 0-based and `End` is exclusive.

| field | meaning |
|---|---|
| `SequenceName`, `Start`, `End` | the call |
| `Class` | `array`, `duplication` or `partial` (below) |
| `Period`, `PeriodP10`, `PeriodP90` | median, 10th and 90th percentile of the distance from a position to its nearest chained copy downstream, over the call in 500 bp steps |
| `Copies` | (`End` - `Start`) / `Period`. This is the call's length in median periods, not a count of units |
| `AlignedFraction`, `Identity` | medians of the per-unit values below |
| `MaskedFraction` | the fraction of the call inside the hybrid's calls |
| `Units` | one tiling of the call into units: `Start`, `End`, `Orientation` (always `+`), and `AlignedFraction` and `Identity` against the next unit (`null` for the last) |
| `Indels` | stretches of 1 kb or more that do not align between a unit and the next: `Unit` (index of the earlier unit), `Start` and `Length` in it, `NextStart` and `NextLength` in the next unit |
| `Representative` | `Start` and `End` of one unit: the unit, other than the last, with the highest mean `AlignedFraction` x `Identity` to its neighbours |
| `RepresentativeDepth` | for each 5 kb of the representative unit, the number of chains that cover it |

There is no consensus sequence. To get a unit's sequence, cut `Representative` out of the input.

**Units depend on where tracing starts.** The caller steps from `Start` one copy at a time, following the
chain whose copy distance is nearest the period. In an array of equal copies this gives the copies. In a
mosaic array it gives one of several possible tilings. The 3.6 Mb array on mouse chr1 (CM166248.1, near
93.7 Mb) has a unit of about 190 kb made of two modules, and some copies carry an extra module or have
the modules shuffled; its traced units run from 34 kb to 336 kb, and tracing from another point gives
another list. Use `Period`, `PeriodP10` and `PeriodP90` to describe such an array, since they do not
depend on a starting point. When no chain covers the next boundary, tracing stops and the rest of the
call is in no unit.

**Alignment and class.** The caller aligns each unit to the next along the chained 20-mer matches from
the one into the other. It aligns the stretch between two consecutive matches by edit distance when the
two sides differ in length by less than 1 kb. Otherwise, or when more than about a quarter of the bases
differ, it leaves the stretch unaligned and lists it in `Indels`. `AlignedFraction` is the number of bases
of the unit aligned to a base of the next unit (matched or not; bases opposite a gap do not count),
over the length of the shorter of the two units. `Identity` is matches / (matches + mismatches +
gap openings).

| class | rule |
|---|---|
| `array` | `Copies` at least 2.5 and `AlignedFraction` at least 0.5 |
| `duplication` | `Copies` under 2.5 and `AlignedFraction` at least 0.5 |
| `partial` | `AlignedFraction` from 0.2 to 0.5: copies that share only part of the unit |

A call with `AlignedFraction` under 0.2 is not reported. `RepresentativeDepth` counts same-strand matches
to other places in the call, earlier or later. Each seed is paired with at most 6 later copies, so in a
long array the depth stops near 12. A depth of 0 marks a part of the unit with no chained copy.

### Results on two assemblies
On CHM13 v2.0 (24 chromosomes) the default settings gave 161 calls: 61 `array`, 70 `duplication` and
30 `partial`, with periods from 10 kb to 1.6 Mb. Of these, 61 have a period of 30 kb or more. The calls
include the rDNA arrays on the five acrocentric chromosomes (on chr13: 5,770,569-9,347,980, period
46,970, 76 copies). The run took 9 minutes on 64 threads with a peak of 24 GB, nearly all of it the
hybrid. On the mouse T2T chr1 it gave 19 calls, 5 of them with a period of 30 kb or more. The largest is 93,709,113-97,298,780 with a
median period of 191,553 (10th to 90th percentile 114 kb to 469 kb) and class `array`. In a separate
analysis of that array by landmark sequences its ends are at 93,661,482 and 97,298,784, so the call starts
47.6 kb late and ends 4 bp early.

### Limits
- The calls with periods of 30 kb and more on CHM13 were checked one by one against a Python prototype
  and by direct alignment. The calls from 10 to 30 kb have not been checked in that way.
- The search needs exact 20-mer matches between copies. On random sequence with substitutions only, four
  60 kb copies were found in 5 of 5 trials when copies differed at 20% of positions, and in 0 of 5 at
  24%. Real copies with indels and internal repeats are harder: the least similar pair among the
  human calls of 30 kb and more had an `Identity` of 0.80. The Python prototype of this search lost simulated arrays whose
  copies, with indels, differed by more than 10 to 15%. That test has not been repeated with this code.
- The start and end are those of the first and last chained match, so they can fall short of the true
  ends by the distance to the nearest sampled match, or by more where the outer copies are diverged.
- A call needs a median period of at least `--long-min-period`. A call whose period is near the cutoff
  can pass or fail with small changes in the settings: the median period of one mouse call is 31,492
  with `--long-max-lag 2000000` and 29,225 with the default.
- `LongArrays` uses same-strand copies only. Copies in the opposite orientation are reported only with
  `--long-inverted`.
- On CHM13 chr1 (248 Mb) the search alone took 17 s on one thread and 3 s on 16, with a peak of 0.63 GB
  including the sequence. For chr21 at `-t 1`, `--long-units` added 5 s to a run of 197 s and raised
  peak memory from 0.37 GB to 0.53 GB. The result is the same at any thread count.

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

The long-unit search is `Hybrid::long_arrays`, which masks the hybrid's calls as `--long-units` does. It can
also run alone, with any mask or none:
```rust
use ultra_repeats::ultrafast::longtan::{long_arrays, LongOptions};
let masked: Vec<(usize, usize)> = Vec::new();   // intervals to ignore, 0-based, end exclusive
for a in long_arrays(&seq, &masked, &LongOptions::default()) {   // seq: &[u8]
    println!("{}\t{}\t{}\t{:?}", a.start, a.end, a.period, a.class);
}
```
`long_arrays_in` does the same for a list of records and sets each call's `sequence_name`;
`examples/long_arrays.rs` runs it on a FASTA file with an optional BED mask.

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
- `src/ultrafast/longtan.rs` (the long-unit search) is new code, ported from a Python prototype written
  for this project.
- `src/ultrafast/consensus.rs` and `src/ultrafast/deltas.rs` are new code. The consensus vote follows the rule of TRF's
  `get_consensus` (Benson 1999; TRF 4.09 `tr30dat.c`): a column takes the plurality of A/C/G/T/gap, and
  an insertion is added where at least half the copies have one. That rule was reimplemented, not copied;
  the alignment and windowing around it differ from TRF's.
- The rest of the code is BSD-3-Clause (`LICENSE`).
