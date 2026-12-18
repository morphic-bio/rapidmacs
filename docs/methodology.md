# RapidMACS technical methodology

This document describes the implemented paired-end narrow-peak caller, its
relationship to MACS3 3.0.3, and the validation and benchmarking protocol used
for the ATAC-seq, ChIP-seq, and CUT&RUN study. It is intended to be the
technical source for the paper Methods section and for reproducing the command
line results. Historical development plans are not normative; the source code
and the procedures below describe the current implementation.

## 1. Scope and reproducibility target

RapidMACS implements the MACS3 paired-end narrow-peak path for:

- Chromap/10x-style fragment files (`FRAG`);
- paired-end BAM (`BAMPE`); and
- MACS3 three-column or conventional six-column paired-end BED (`BEDPE`).

Treatment-only and treatment-plus-control analyses are supported. A control is
an input library for ChIP-seq or, typically, IgG for CUT&RUN. Version 1 is
deliberately limited to paired-end fragments and narrow peaks. Single-end model
building, cross-correlation-based fragment-length inference, and broad-peak
calling are outside the implemented scope.

The reference behavior is `macs3 callpeak` with the same
post-alignment input, effective genome size, statistical cutoff, local-window
settings, duplicate policy, and scaling direction: version 3.0.3 for the paper
and RapidMACS through 1.1.4, version 3.1.0 by default in RapidMACS 1.2.0 to 1.2.6. From
1.3.0 the default is again 3.0.3 together with MACS2 2.2.9.1, and `--macs3` selects 3.1.0.
The two differ in the
summits of fragment files (§8) and in `--call-summits` (§8.1). Validation is performed on
the final CLI products, not only on internal library objects.

RapidMACS is an independent implementation of that behavior, not a port of
MACS3's Cython sources. It was designed from the published description of the
algorithm and validated by output comparison. MACS3's source was read where
the published description and the output files did not settle the exact
behaviour that byte-for-byte equivalence requires, chiefly the summit
tie-break of §8; the README lists the routines concerned under "Relationship
to MACS3". This distinction matters for
interpreting the performance results: because the codebase is independent, it
selects the representations and control flow described in §§4-9, and the
single-threaded advantage follows from those choices rather than from
compiling an equivalent design in a faster language. See `NOTICE`.

## 2. End-to-end computation

The production path is:

```text
FRAG, BAMPE, or BEDPE
        |
        v
sorted [start,end) fragments grouped by chromosome
        |
        +--> treatment fragment-span pileup T(x)
        |
        +--> treatment-derived or matched-control local lambda L(x)
        |
        v
Poisson score S(x) = -log10 P[X >= T(x) | L(x)]
        |
        +--> genome-wide, base-pair-weighted p-to-q table
        |
        v
threshold + gap merge + minimum-length filter
        |
        v
MACS3-compatible summit selection and narrowPeak/summits output
```

Tracks are piecewise constant. A `Macs3BdgTrack` stores parallel endpoint and
value arrays: value `v[i]` applies from the preceding endpoint through `p[i]`.
The implementation therefore scales with the number of signal changes rather
than allocating a value for every genomic base.

Coordinates are signed 32-bit integers and input fragments use zero-based,
half-open `[start,end)` intervals. Counts and intermediate totals use wider
integer types where accumulation can exceed a chromosome coordinate.

## 3. Input normalization

### 3.1 FRAG

The FRAG reader accepts plain or gzip-compressed records of the form:

```text
chrom  start  end  barcode  count
```

The barcode is ignored and `count` is the fragment multiplicity. The optimized
reader uses 1 MiB `gzread` blocks, manual checked integer conversion, and a
last-chromosome lookup fast path. Malformed coordinates, non-positive counts,
and lines longer than 65,535 bytes are rejected by the strict iterator.

The MACS3-compatible CLI path requires chromosomes to be grouped and fragments
to be non-decreasing by start within a chromosome. It validates this contract,
groups fragments by chromosome, constructs tracks in parallel, and releases
each chromosome's fragment vector after its tracks have been produced. If the
ordering contract is violated, the CLI reopens the file and falls back to the
general event-buffer implementation.

### 3.2 BAMPE

BAMPE is read with htslib. The parser mirrors MACS3 3.0.3
`bampe_pe_binary_parse`:

- retain one record per template by accepting read 1 and rejecting read 2;
- require paired and proper-pair flags;
- reject unmapped, mate-unmapped, secondary, supplementary, and QC-fail
  records;
- retain duplicate-marked alignments; and
- do not impose a MAPQ threshold.

The fragment is the leftmost mate coordinate plus the absolute template length.
After parsing, fragments are sorted by `(chromosome,start,end)` and identical
coordinate intervals are collapsed to reproduce MACS3's default
`--keep-dup 1`. The treatment mean fragment length is calculated before this
coordinate deduplication because MACS3 uses the parser-level mean for its
paired-end `d` window and automatic peak geometry.

With more than one peak-caller thread and a `.bai` or `.csi` index next to a
BAM, the file is read by reference window instead of as one stream. The
reference sequences are cut into 4 Mbp windows; each worker thread owns a file
handle and decodes whole windows serially, and the treatment and control BAMs
share one queue of windows. A record belongs to the window that contains its
own leftmost position, so the windows partition the placed records; a read that
overlaps a boundary is returned by both windows' iterators but accepted by one.
Because each fragment comes from its read-1 record alone, mates in other windows
or on other references need no coordination. Unplaced records are read by one
task from the index's no-coordinate offset. When the last window of a reference
is done, the worker that finished it sorts and deduplicates that reference, so
sorting overlaps decoding. The reader checks the number of records seen per
reference against the index's own mapped and unmapped counters; if they differ
(stale or foreign index, unsorted input, read error) the result is discarded
and the file is read sequentially. Without an index, with one thread, or for
unsorted input, the sequential reader is used (treatment and control then run
concurrently with the thread budget split by file size). Fragments, their order
within each reference and all statistics are the same as the sequential
reader's; this is tested record for record in `test_bampe_indexed`. In the
sequential reader, htslib BGZF workers are enabled when more than one
peak-caller thread is requested. Per-chromosome sorting and coordinate
deduplication are parallelized in both.

### 3.3 BEDPE

Two text representations are accepted:

- MACS3 BEDPE: `chrom,start,end`; and
- conventional BEDPE: two mate intervals in six or more columns.

For six-column input, both mates must be on the same chromosome. The emitted
fragment spans the minimum mate start through the maximum mate end. BEDPE uses
the same lexicographic chromosome ordering, `(start,end)` sorting, and
`--keep-dup 1` coordinate deduplication as BAMPE.

## 4. Treatment pileup

For fragment `j`, with interval `[a_j,b_j)` and effective weight `w_j`, the
treatment pileup is

```text
T(x) = sum_j w_j I(a_j <= x < b_j).
```

Sorted start and end streams are merged directly. Equal-coordinate events are
accumulated before the running pileup changes, and adjacent runs with equal
values are coalesced. This avoids materializing and comparison-sorting two
events for every endpoint when the input is already sorted.

FRAG multiplicities follow MACS3 `PETrackII` behavior, including the optional
maximum-count cap and the compatibility conversion through `uint8_t`. BAMPE
and BEDPE fragments have weight one after default coordinate deduplication.

## 5. Local background lambda

### 5.1 Treatment-only FRAG

Treatment-only analysis follows MACS3's paired-end no-control path. The large
local window defaults to `llocal = 10,000` bp. Endpoint-window events are
constructed from treatment fragments and scaled by the treatment fragment
statistics. The genome-wide floor is

```text
lambda_bg = total treatment fragment bp / effective genome size.
```

At each position, local lambda is the scaled large-window estimate bounded
below by `lambda_bg`. The final lambda track is aligned to the union of
treatment and local-background breakpoints.

### 5.2 Matched-control BAMPE/BEDPE

Controlled analysis follows MACS3's paired-end
`__call_peaks_w_control` calculation. Three endpoint-window pileups are built
from the control sample:

- `d`: the pre-dedup treatment mean fragment length;
- `slocal`: 1,000 bp by default; and
- `llocal`: 10,000 bp by default.

The `slocal` and `llocal` estimates are normalized by `d/window_size`. Control
and treatment depths are normalized using MACS3's paired-end arithmetic. The
default is scale-to-small: the larger library is scaled toward the smaller
library. `--scale-to large` and `--to-large` select the opposite direction.

For every genomic run,

```text
L(x) = max(lambda_bg, lambda_d(x), lambda_slocal(x), lambda_llocal(x)).
```

### 5.3 Window width

A background window is centred on each fragment end. MACS2 since 2.1.0 (2014)
and MACS3 give it these widths, and RapidMACS reproduces them for every window
(`d`, `slocal` and `llocal`, with and without a control):

| Input | Window reaches | Width for an odd `w` |
|---|---|---|
| BAMPE, BEDPE | `w/2` bases to each side, rounded down | `w - 1` |
| FRAG | `w/2` rounded down to the left, the rest of `w` to the right | `w` |
| Single-end | the same as FRAG | `w` |

In every case the count is scaled for a window of `w` bases. The formats agree
for even widths, which include the default `slocal` and `llocal`. `d` is the
mean fragment length without its fraction, so it can be odd in a default call
with a control. The same fragments given as BAMPE and as FRAG then have
slightly different backgrounds, in MACS3 and in RapidMACS.

Without a control, RapidMACS through v1.1.4 used the width `w` for the
background of every format and `w - 1` for the boundaries that decide a
summit. This affected only an odd `--llocal`.

### 5.4 Merging

The four already-sorted endpoint streams for each window are merged directly.
Temporary controlled-lambda tracks use an eight-byte array-of-structures run
representation (`int32_t end`, `float value`). Only the final maximum lambda is
converted into the public track representation. Treatment-only lambda event
buffers and redundant raw endpoint captures are not allocated in controlled
mode.

## 6. Poisson scores and chromosome-local memoization

Treatment and lambda tracks are traversed together over their breakpoint
union. Each merged run is assigned MACS3's Poisson upper-tail score,
`-log10(p)`, using the htslib mathematical routines already linked by the
library.

Many runs reuse the same treatment and lambda values. Recalculating the
Poisson tail for every run is unnecessarily expensive, so each chromosome
calculation scores through a flat khash table:

- the key is one 64-bit integer formed from the exact 32-bit floating-point
  bit patterns of `(treatment,lambda)`;
- the value is the resulting score as a `double`;
- the flat table is initially sized to one bucket per eight merged input runs;
- the pipeline entry points that score whole workspaces share one
  `Macs3PpoisScoreCache` across chromosomes and threads for the duration of
  score construction (a score depends only on the pair, the pseudocount and the
  mode, so sharing cannot change a value). It is a fixed-capacity open-addressing
  table of at most 8 Mi slots (128 MiB), lock-free (relaxed 64-bit atomics; a
  reader that sees a slot whose value is not yet published just recomputes),
  never grows (when full, new pairs are recomputed), and is freed as soon as the
  per-chromosome scores are built. In front of it each call keeps a small
  private direct-mapped cache that stays in the CPU cache. A call that is not
  given a shared cache (or one built for a different pseudocount or mode) falls
  back to the original call-local flat table;
- there are no per-entry node allocations and no process-global score state;
  and
- the call-local table, when used, is destroyed when that chromosome finishes.

On the full ATAC benchmark, 101,027,560 of 113,684,789 scored runs were cache
hits (88.87%). Diagnostic counters are selected through
`RAPIDMACS_PPOIS_CACHE_STATS` (the former
`LIBMACS3_PPOIS_CACHE_STATS` name remains accepted for compatibility); the
counter-free template specialization is used
for normal runs so instrumentation does not remain in the hot loop.

All callpeak-compatible FRAG, BAMPE, and BEDPE paths use the float assignments
and lookup keys made by MACS3's `CallPeakUnit`, including conversions at
rounding boundaries. Local lambda remains float32 in memory for Poisson
scoring; five-decimal conversion is confined to diagnostic bedGraph output.
The lower-level API retains an explicit legacy round-five/double mode for
callers that need old RapidMACS behavior.

## 7. Genome-wide q values and peak construction

The p-to-q conversion is genome-wide, not per chromosome. The implementation
first accumulates the base-pair coverage of every unique p-score, sorts the
unique scores from highest to lowest, and applies MACS3's base-pair-weighted
Benjamini-Hochberg calculation:

```text
-log10(q) = -log10(p) + log10(rank) - log10(total covered bp),
```

followed by MACS3's monotonic adjustment. The eager hash reservation is capped
because the number of signal runs is much larger than the number of unique
scores. The accumulator is released before the ordered lookup table is built.
A duplicate full-genome q-score track is not retained; peak collection uses
the p-to-q lookup table directly when q-value thresholding is requested.

Above-threshold runs are merged when their separation does not exceed
`max-gap`, then filtered by `min-length`. The paired-end presets use the
pre-dedup mean treatment fragment length for MACS3's dynamic minimum length and
maximum gap. ATAC paper runs explicitly use 200 bp and 30 bp, respectively.

For each peak, signal value, p-score, and q-score are evaluated with MACS3's
paired-end float behavior. Output consists of narrowPeak and one BED summit
record per peak.

## 8. Summit parity

MACS3 selects the median member of a tied maximum after subdividing a peak at
positions in its internal `pos_array`. Exported bedGraph tracks can collapse
adjacent equal-valued runs and therefore do not contain every one of these
boundaries.

For fragment files without a control there are two rules. With `--macs3` RapidMACS
follows MACS3 3.0.5 and later: a piece ends where the scaled treatment or the
background value changes. By default it follows the rule of
3.0.4 and earlier, which the paper's fragment-file results use; that was
the default through RapidMACS 1.1.4 and is again from 1.3.0
(`--macs3-frag-summit-parity` names it). It reconstructs `pos_array` per chromosome from
count-duplicated treatment endpoints and the relevant local/control endpoint
windows. For FRAG input, endpoint multiplicities use the count after
`--frag-pileup-max-count`, just as pileups and background totals do; MACS3
applies its equivalent `--max-count` during parsing. The reconstruction takes
their sorted union and splits tied treatment plateaus at every
interior position before applying MACS3's median tie rule. It produced
zero summit-coordinate differences across 50,274 peaks in the full PBMC ATAC
validation and byte-identical controlled-assay summit files.

The option has no effect on other input, or with `--call-summits`. BAMPE, BEDPE
and single-end peaks are divided wherever the depth of any one window changes,
in every MACS3 version. Fragment files with a control follow 3.1.0, which
applies the test of the scaled value to each control window before it takes
their maximum.

### 8.1 Subpeaks (`--call-summits`)

**Two sets of subpeaks.** MACS2 2.2.9.1 and MACS3 through 3.0.4 write one set
of subpeaks, MACS3 3.0.5 and 3.1.0 another, because 3.0.5 corrected five errors
in that code:

1. the square root of the threshold was added twice in the first subregion of a
   peak;
2. a subregion was not clipped to the left of its maximum;
3. the pileup was padded with 20 bp on the left and none on the right, instead
   of 10 bp on each side;
4. the first position after a peak counted as part of it;
5. a maximum in a gap below the cutoff was given to the first piece of the peak.

By default RapidMACS follows MACS2 2.2.9.1 and MACS3 through 3.0.4 (`--macs2`). With
`--macs3` it follows 3.1.0. Both modes compute the smoothed slope with integer weights, and
with `--exact-rounding` as an exact sum on every input (below); with
`--macs3-legacy-summits` the slope is computed in floating point, as MACS3 computes it on one
library. For fragment files without a control the mode also
selects the summit rule, which MACS3 applies when no maximum survives. A fragment file
with a control follows 3.1.0 in both modes.
Peak intervals are the same in both sets. On three human chromosomes (11.9
million fragments) 77% of the rows of the ArchR command and 78% of those of the
pycisTopic command are the same in 3.0.3 and 3.1.0.

**The reason a program can differ from itself.** MACS decides where a maximum is from
the sign of a smoothed derivative:

1. It takes the smoothing coefficients from a singular value decomposition
   (`numpy.linalg.pinv` in `SignalProcessing.savitzky_golay_order2_deriv1`).
   They carry rounding errors that depend on the linear algebra library and the
   processor.
2. It rounds the derivative to 16 decimals and keeps only its sign. Where the
   pileup is flat the exact derivative is 0, so the rounding errors decide
   between plus, zero and minus.
3. A change of that sign is a maximum, which can move, add or remove a subpeak.

On perfectly flat input the rounded derivative is not 0 in 168 of 704
combinations of width and height. The same MACS3 3.1.0 on the same input writes
different files when OpenBLAS is told to use the kernels of another processor
(`OPENBLAS_CORETYPE`): at a width of 73 bp, 13 and 26 of 52,618 rows change with
those of Sandybridge and Prescott. MACS2 2.2.9.1, 3.0.3, 3.0.4 and 3.0.5 do so too,
on a small input.

**Summits where the smoothed slope is exactly 0.** `maxima` marks every fall of
the sign by one or more. At a summit whose smoothed slope is exactly 0 the signs
are `+ 0 -`, so two neighbouring positions are marked. `enforce_peakyness` takes
the threshold of both from the minimum between them, which is the summit itself,
and rejects both. Through 3.0.4 the summit survived, because its region was not
clipped on the left (2 above). From 3.0.5 on the rule drops it. The summit of a
peak that loses all its marks comes from the rule without subpeaks. Whether such
a summit is reported is the rule of the MACS version. Whether a slope is 0 is a
calculation, and there MACS3 depends on rounding errors: a slope of exactly 0
can come out as a small number of either sign, and the summit is then kept. Of
80 symmetric summits in 40 peaks, MACS2 2.2.9.1, 3.0.3 and 3.0.4 report 80, and
3.0.5, 3.1.0 and `main` report 55, 52 or 40, depending on the processor.

**RapidMACS with `--macs3`.** It computes the slope with the integer
weights k (the coefficients are k / sum(k²)) and adds the products in one
running sum in double precision. That sum is exact, so that a slope of 0 is 0
on every machine, on a pileup of whole numbers, and on a scaled pileup unless
the window is wide or the values are far apart. On a smoothing window of
thousands of bases over a scaled pileup it is not exact, and a slope of 0 can
come out as a rounding error of either sign: a summit that the rule of 3.1.0
drops can then be kept, and under MACS2's rules the summit can move by one
base. With `--exact-rounding` (from v1.3.1) the sum is exact on every window
and pileup: the running sum is used where it is exact, and elsewhere a sum that
keeps what each addition rounds away and is rounded once at the end.
Nothing else differs from 3.1.0:
the signs `+ 0 -` are marked twice and both marks are dropped, so every such
summit is dropped, on every machine. Of the 80 symmetric summits it reports 40,
one for each peak. RapidMACS 1.2.0 to 1.2.6 marked `+ 0 -` once and kept these
summits; 1.3.0 leaves the rule to the MACS version that the mode names, and the
default mode keeps them, as MACS2 does.
`paper/macs3-1479c3c-summit-slope.patch` computes the slope with the same
weights in MACS3 (`main` at 1479c3c) and changes nothing else: its output is then
the same with the kernels of four processors, and RapidMACS's output with
`--macs3` is byte-identical to it on every input compared (220 generated inputs
of three formats, the fixtures of all formats, the ArchR and pycisTopic commands
on 100,000 read pairs, and six commands on chr1 to chr3 of a PBMC multiome
sample, 1,052,507 rows).

**`--macs3` against 3.1.0 as released.** The two differ only where the exact
slope is 0 and 3.1.0's rounding error is not. On the fixtures and on the ArchR
and pycisTopic commands on 100,000 read pairs the files are the same (12,900 and
9,164 rows). On the 11.9 million fragments of chr1 to chr3, with 3.1.0 run on the
machine of these tests, 7 of the 550,639 peaks of the ArchR command and 18 of
the 331,192 of the pycisTopic command differ.

**The default mode.** It computes the slope in the same way and applies
MACS2's rules, under which the first of the two marks at a slope of 0 is the
summit. MACS's own value there is a rounding error: the error of its
coefficients times the pileup, plus that of the sum. Where it rounds to 0 at the
sixteenth decimal, or is negative, MACS places the summit where the exact slope
does; where it is positive, one base further. Its size and sign depend on the
smoothing width, the NumPy and OpenBLAS versions and the processor.

Through v1.2.6 the mode that follows MACS2 (the default through v1.1.4, `--macs2`
in v1.2.0 to v1.2.6) computed the slope in floating point, with the coefficients
k / sum(k²) and one running sum over the window. On two whole libraries (the
ArchR command on a PBMC sample, 683,342 summits, and the ENCODE ATAC-seq
pipeline's command on GM12878, 256,600; smoothing width 151 bp) it did not write
44 and 58 of the summits of MACS2 2.2.9.1. In the 116 peaks concerned there are
242 positions where the exact slope is 0. MACS's value rounded to 0 at 204 to
227 of them and was positive at 0 to 21, depending on the build and the kernels
(NumPy 1.24.3 and 2.5.5, each with two settings of `OPENBLAS_CORETYPE`). The
running sum's error is several times larger (a median of 4e-17 and 5e-17 on the
two libraries, against 4e-18 to 2e-17) and was positive at 105 of them. The same
sum with MACS's own coefficients and the order of additions of OpenBLAS's dot
product reproduces the files of four MACS runs byte for byte, so nothing else
differs.

With the exact slope the default mode writes the narrowPeak and summit files of
MACS3 3.0.3 on both libraries, byte for byte, and on the first also those of
MACS2 2.2.9.1 run with OpenBLAS's Haswell or Sandybridge kernels. MACS2 as
installed on the test machine (NumPy 1.24.3 with OpenBLAS 0.3.21, which selects
its Prescott kernels on that processor) differs from those files in 3 and 18
summits. At other widths MACS's files differ more among themselves. On a BEDPE
command on the 11.9 million fragments (width 171 bp, 401,699 rows), MACS2 with
three settings of the kernels and MACS3 3.0.3 with two wrote five files, 2 to 33
rows apart. The default mode is 1 to 32 rows from each, writes every row that
all five write and no row that none of them writes; v1.2.6 with `--macs2` is 25
to 38 rows from each, lacks 15 rows that all five write and writes 16 that none
writes. With `--min-length 50` (width 51 bp, 535,496 rows) the five files are
690 to 3,751 rows apart; the default mode is 133 to 3,555 rows from each and
v1.2.6 with `--macs2` 4,871 to 7,047.

**The option `--macs3-legacy-summits`.** It computes the slope in floating
point as MACS3 does on one library: OpenBLAS 0.3.34.237.2 with its Haswell
kernels, the library in NumPy 2.5.5's package and the kernels it selects on the
test machine. MACS takes the coefficients from `numpy.linalg.pinv`, which
returns k / sum(k²) with rounding errors that depend on the library and its
kernels, and adds the products in the library's dot product. RapidMACS cannot
compute those errors, so it carries the coefficients that NumPy returns on that
library for the odd smoothing widths from 3 to 1001 bp
(`src/savgol_openblas_haswell.inc`, written by
`tools/make_savgol_openblas_table.py`), and adds in the order of that kernel:
sixteen partial sums, each with a fused multiply-add, joined pairwise, then the
remaining products one after the other. `tools/check_savgol_dot.py` compares
that sum with `numpy.convolve` bit for bit: on that library none of the 1,000
odd widths up to 2001 bp differs. A width above 1001 bp is refused.

With the option RapidMACS writes the narrowPeak and summit files of MACS3 3.1.0
run on that library, byte for byte: on the two whole libraries above (610,868
and 247,638 rows, at 1 and at 24 threads), where `--macs3` with the exact slope
differs in 9 of 561,577 and 49 of 164,800 peaks, and on the 80 summits of the
test fixture (55 rows). On other kernels MACS3 writes other files, 40 rows on
the fixture with the Sandybridge kernels and 52 with the Prescott kernels, and
the option still writes the 55. Through v1.2.6 the option used the coefficients
k / sum(k²) and one running sum, the arithmetic of no MACS installation; on the
two libraries that arithmetic differs from MACS3 3.1.0 in 48 and 86 peaks.

**The option `--macs2-legacy-summits`.** The same slope under MACS2's
rules. MACS2 2.2.9.1 and MACS3 3.0.3 compute the smoothed slope by the
statements of 3.1.0; in the container of bioconda's MACS2 with NumPy 1.26.4 and
OpenBLAS 0.3.34, `numpy.linalg.pinv` returns the coefficients of the table
above (the same SHA-256 over all widths), and `tools/check_savgol_dot.py` finds
none of the 1,000 widths different there. With the option RapidMACS writes the
narrowPeak and summit files of MACS2 2.2.9.1 run on that library, byte for
byte: on the two whole libraries (683,342 and 256,600 rows, at 1 and at 24
threads), which the default mode with the exact slope also writes; on the 18
calls that ArchR 1.0.3 made on a 10x PBMC sample (1,578,564 summits), where the
default mode writes 17 of the 18 and differs in one summit of the largest call
(chr18:58,671,976, a slope of exactly 0 between a positive and a negative
value, which MACS2 keeps with the Haswell kernels and drops with the
Sandybridge and Prescott kernels); and on the 80 summits of the test fixture,
where MACS2 and MACS3 3.0.3 with the Haswell kernels place 30 summits one base
from the default mode's. Refused with `--macs3`.

**Builds of RapidMACS.** The dot product of the two legacy options asks for
the fused multiply-add by name (`std::fma`, exact on every machine) in its
sixteen partial sums, and the additions after them must not be fused, so the
Makefile compiles with `-ffp-contract=off`. On x86-64 the routine is also
compiled for processors that have the instruction and is chosen when the
program starts; without it the C library computes the same value. Both wrote
the files of MACS3 3.1.0 on the two libraries, and so did builds with `-mfma`,
with and without the flag. Through v1.2.6 the mode that follows MACS2 computed
the slope in floating point with one running sum, so a slope of exactly 0 was a
rounding error there too, and a compiler that fused a multiplication and an
addition rounded differently: built for x86-64 with `-mfma` and without the
flag, the source of v1.2.6 moves 32 of the 80 summits of the symmetric fixture
by one base with `--macs2`, and with `--macs3-legacy-summits` it writes 54 rows
where its release build writes 62. The default mode and `--macs3` compute the
slope exactly and do not depend on this. Not run on ARM.

To find out whether anything else differs, the exact signals RapidMACS uses were
given to MACS3's own routines. Number of peaks on three chromosomes in which the
two find different maxima:

| Smoothing width | Peaks | Different maxima |
|---:|---:|---:|
| 51 bp | 49,838 | 6,360 |
| 60 bp | 46,654 | 3,092 |
| 100 bp | 36,679 | 112 |
| 171 bp | 24,179 | 132 |
| 200 bp | 20,791 | 13 |

In all 9,709, the exact derivative at the position in question is 0. Where the
maxima are the same, the peak-shape filter gave the same result every time.

Byte identity of `--call-summits` with a released MACS can therefore be stated
only for the input and the machine it was tested on. Intervals are not affected,
and other modes do not use this step.

## 9. Parallel execution and scaling limit

OpenMP uses dynamic scheduling with one work item per chromosome for:

- BAM per-chromosome sorting and deduplication;
- treatment and local-lambda track construction;
- summit-position reconstruction;
- Poisson-score construction; and
- peak-region collection.

The khash score cache belongs to the chromosome work item executing on a
thread. It is not a persistent per-worker or process-global cache.

FRAG decompression/parsing and the genome-wide p-to-q table are serial. BAM
decompression has independent htslib workers, or independent window readers when
the BAM is indexed (Section 3.2). Consequently, chromosome-level
work is effectively bounded by the roughly 24 large human chromosomes; small
alternate contigs add tasks but little useful load balance. At high thread
counts, the final large chromosome and the serial parsing/q-table stages form
the scaling floor. Coordinate-region sharding was evaluated but is not used:
duplicated cache/output setup and repeated score work made it slower than
chromosome scheduling.

## 10. Standalone executable

Build the static library and CLI with:

```bash
git submodule update --init --recursive
make -j
```

The executable is `bin/rapidmacs`. The optimized code paths require no hidden
or experimental flag; thread count is selected with
`--peak-caller-threads`.

### ATAC-seq

For FRAG input, `--macs3-frag-narrowpeak` selects the MACS3-compatible path.
The older FRAG `--out-prefix`-only interface selects a different legacy binned
caller and must not be used for the paper comparison.

```bash
bin/rapidmacs --preset shiftTAG \
  -f FRAG -t fragments.tsv.gz -g hs -n atac_full \
  --peak-caller-threads 24 \
  --macs3-frag-narrowpeak out/atac_full.narrowPeak \
  --macs3-frag-summits out/atac_full.summits.bed \
  -p 1e-5 --bdgpeakcall-min-len 200 --bdgpeakcall-max-gap 30
```

### ChIP-seq

```bash
bin/rapidmacs --preset chip \
  -t treatment.bam -c input_control.bam -g hs -n chipseq_full \
  --peak-caller-threads 24 --out-prefix out/chipseq_full
```

### CUT&RUN

```bash
bin/rapidmacs --preset cutrun \
  -t treatment.bam -c igg_control.bam -g hs -n cutrun_full \
  --peak-caller-threads 24 --out-prefix out/cutrun_full
```

The ChIP-seq and CUT&RUN presets select BAMPE, `-q 0.05`, MACS3 float
score behavior, and dynamic paired-end peak geometry. CUT&RUN may also be run
without a control, in which case the treatment-only background path is used.

## 11. Validation datasets

### 11.1 ATAC-seq

The full ATAC dataset is the 10x Multiome PBMC 3k GRCh38 analysis used by the
existing RapidMACS work. Its post-Chromap input contains 53,969,811 fragment
rows:

```text
data
  chromap_full_dual_20260424_194803/fragments.tsv.gz
```

The committed fast regression fixture contains 100,000 input fragments. Full
validation produces 50,274 peaks and BED3 checksum
`b711b2d62ae08620d480df1b964f98e0`.

### 11.2 ChIP-seq

The full public dataset is ENCODE CTCF ChIP-seq in NCI-H929 with its declared
input-library control:

| Role | Experiment | Alignment | GRCh38 BAM MD5 |
|---|---|---|---|
| Treatment | ENCSR634OAQ | ENCFF686KKV | `bedc2707c0be9f6d61c09edf811d655e` |
| Control | ENCSR409FGC | ENCFF181CXT | `ffec8961e15783bafb161fb7ab534568` |

The smoke fixture is `chr21:20,000,000-30,000,000`. The full comparison
produces 33,985 peaks with BED3 checksum
`129a2a508b271f8f34333147c7de218e` and summit checksum
`82ae9573bb99733e30635cef96da1f69`.

### 11.3 CUT&RUN

The full public dataset is K562 CTCF CUT&RUN with its matched IgG control from
GEO series GSE172236:

| Role | GEO/SRA identifiers | Description |
|---|---|---|
| Treatment | GSM5244531 / SRX10617507 / SRR14255054 | K562 sgLUC CTCF CUT&RUN, 150-bp PE |
| Control | GSM5244530 / SRX10617506 / SRR14255053 | K562 IgG, 150-bp PE |

Both samples are aligned identically with Chromap using the commands recorded
in `tests/fixtures/README.md`. The smoke fixture is
`chr21:20,000,000-30,000,000`. The full comparison produces 9,097 peaks with
BED3 checksum `c7cf0e3b6e46202460a717473bcfec2e` and summit checksum
`1cd24d0c399a5ea0b131f8c6e5fe9c7e`.

Download URLs, input checksums, alignment options, subset commands, and golden
generation commands are maintained in `tests/fixtures/README.md`.

## 12. Correctness validation

Small regression tests are run with:

```bash
make test
```

This executes C++ unit tests, the legacy FRAG regression, the MACS3-compatible
FRAG regression, ChIP-seq treatment/control parity, and CUT&RUN
treatment/control parity. The paired fixtures are compared with goldens made
by stock MACS3 3.0.3.

For every measured execution, the full benchmark records:

1. peak count;
2. full narrowPeak MD5;
3. BED3-only MD5;
4. full summits MD5; and
5. summit-coordinate-only MD5.

For every assay, the benchmark aborts unless the complete narrowPeak and
summits files match the corresponding MACS3 reference. The final full-data
ATAC comparison is byte-identical across all 50,274 records, including names,
intervals, summit offsets and coordinates, signal values, p-scores, q-scores,
and the `-p`-selected summit BED score. Optional bedGraph diagnostics are used
during implementation, but paper performance is measured through complete
`callpeak`-style CLI runs.

## 13. Paper benchmark methodology

The benchmark unit is the standalone executable, including input parsing,
peak calling, and narrowPeak/summits output. Internal library-only timings are
diagnostic and are not used for the primary paper comparison.

### 13.1 Compared commands

MACS3 receives the same post-alignment input and assay parameters:

```bash
# ATAC
macs3 callpeak -t fragments.tsv.gz -f FRAG -g hs -n atac_full \
  -p 1e-5 --min-length 200 --max-gap 30 --outdir OUT

# ChIP-seq or CUT&RUN
macs3 callpeak -t treatment.bam -c control.bam -f BAMPE -g hs \
  -n NAME -q 0.05 --outdir OUT
```

RapidMACS uses the commands in Section 10 at 1, 4, and 24 threads. Alignment is
excluded: both tools consume the exact same FRAG or BAM files.

### 13.2 Repetition and cache policy

For every assay/tool/thread configuration:

1. run one unrecorded warm-up;
2. run three recorded repetitions serially; and
3. report the median wall time and median maximum RSS, retaining the observed
   minimum and maximum as the run-to-run range.

Warm-cache measurement is intentional. Dropping the Linux page cache requires
privileged, host-wide mutation and would disturb unrelated jobs. A full warm-up
for every configuration gives both implementations the same cache state and
avoids treating cold-cache variation as peak-caller performance.

GNU `/usr/bin/time` records elapsed wall time and maximum resident set size.
Each run writes into a separate directory. Standard output, standard error,
timing, outputs, checksums, and optional stage profiles are retained. Stage
profiling is enabled consistently for RapidMACS benchmark runs and its small
overhead is included in the reported RapidMACS wall time.

### 13.3 MACS3 timing reference

The reference version is pinned to MACS3 3.0.3. At the end of
`PETrackI.pileup_a_chromosome_c`, the release writes its internal control
pileup to `tmp_b_c.txt`, one line per breakpoint, and then returns that same
array to its caller. Nothing appears to read the file back and we found no
option that disables it, so it is produced on every run that has a control and
can write gigabytes. `paper/macs3-3.0.3-no-control-dump.patch` removes the
four lines, and `paper/scripts/setup_macs3_reference.sh` builds both the released
and the patched installation.

**The released build is what the paper reports.** Table 1 and Supplementary S3
give released-build times for both configurations with a control, and
Supplementary S4 places the two builds side by side, so the cost of the write
is disclosed rather than removed from the comparison. The three treatment-only
configurations were measured against the patched build, which is sound because
a run without a control never reaches that code; Supplementary S2 states this,
and scATAC 10x was measured both ways to bound the residual at 0.13%.

Released MACS3 3.0.3 remains the source of parity goldens. Both builds must be
verified to produce the same narrowPeak and summits files before either is
timed.

### 13.4 Reproducible harness

```bash
paper/scripts/setup_macs3_reference.sh
make -j
paper/scripts/run_paper_benchmarks.sh
```

`paper/scripts/run_paper_benchmarks.sh` writes:

- `raw.tsv`: every run, wall time, RSS, peak count, and four output hashes;
- `summary.tsv`: medians and ranges by assay/tool/thread count;
- `stages_raw.tsv`: diagnostic stage timings; and
- `stages_summary.tsv`: summarized diagnostic stage timings.

The primary paper table and figures must be generated from `summary.tsv`, not
from one-run optimization diagnostics. After a code change affecting the peak
path, the complete three-repeat matrix must be rerun. In particular, the
single-run khash measurements used during optimization are not final paper
measurements.

Before the final run, archive the source commit, compiler and flags, htslib
version, MACS3 environment, CPU model, RAM, kernel, benchmark input checksums,
and the complete raw result directory. No unrelated CPU- or I/O-intensive jobs
should share the host during measurement.

## 14. Published results

The six input configurations reported in Table 1 of the Applications Note.
RapidMACS timings are v1.0.1; the MACS3 comparators are unchanged by that release.
Complete-program wall time in seconds, medians of three recorded warm-cache
runs after one unrecorded warm-up, on one 13th-generation Intel Core i9-13900KF
host with every input, output, and temporary file on the same NVMe device.
Parenthesised values are speedups against that configuration's own MACS3 time.
Within every row and every run, both programs produced byte-identical
narrowPeak and summit files.

| Configuration | MACS3 v3.0.3 | T=1 | T=4 | T=24 | Peaks |
|---|---:|---:|---:|---:|---:|
| scATAC-seq, 10x fragments | 747.55 | 58.93 (12.7x) | 24.44 (30.6x) | 16.35 (45.7x) | 50,003 |
| scATAC-seq, Chromap fragments | 758.62 | 59.81 (12.7x) | 25.58 (29.7x) | 16.31 (46.5x) | 50,274 |
| Bulk ATAC-seq, ENCODE BAM | 146.63 | 41.94 (3.5x) | 13.21 (11.1x) | 7.47 (19.6x) | 74,000 |
| Bulk ATAC-seq, Chromap BAM | 122.92 | 32.51 (3.8x) | 10.84 (11.3x) | 6.56 (18.7x) | 78,574 |
| ChIP-seq, ENCODE BAM + input control | 616.90 | 97.08 (6.4x) | 27.38 (22.5x) | 12.18 (50.6x) | 33,985 |
| CUT&RUN, GEO BAM + IgG control | 64.74 | 9.94 (6.5x) | 2.99 (21.7x) | 2.01 (32.2x) | 9,097 |

Peak resident set size spans 0.46-5.40 GiB against 0.35-2.74 GiB for MACS3.
Internal T=1 to T=24 scaling spans 3.6-8.0x.

All 72 measured invocations, every repetition with its per-run output
checksums, the stage profiles, host metadata, and the SHA-256 of each MACS3
executable and input are in [`paper/results/`](../paper/results/).
[`paper/results/README.md`](../paper/results/README.md) maps each recorded run
to the table rows it feeds, including which MACS3 build produced which.

## 15. Interpretation and limitations

- Scaling is primarily across chromosomes. The 1/4/24-thread comparison is a
  scaling study, not an assertion of unbounded parallelism.
- Maximum RSS includes input readers, tracks, caches, q-table construction, and
  output buffers for the complete CLI process.
- MACS3 is single-threaded for peak calling, so its reference row is reported
  at one thread. RapidMACS additionally reports one thread for a direct
  algorithm/runtime comparison and 4/24 threads for tool scaling.
- Results apply to paired-end narrow-peak calling with the pinned flags and
  datasets. They do not establish parity for single-end model building or
  broad peaks.
- Performance claims must use the final repeated CLI benchmark. Stage profiles
  may explain behavior but should not be presented as the primary comparison.

## 16. Source map

| Concern | Primary implementation |
|---|---|
| CLI and presets | `cli/rapidmacs.cc` |
| FRAG iterator/parser | `src/fragments.cc` |
| BAMPE/BEDPE normalization | `src/fragment_input.cc` |
| Track, lambda, and p-score construction | `src/macs3_frag_workspace.cc` |
| Pipeline scheduling and release policy | `src/macs3_frag_peak_pipeline.cc` |
| q-table, peak merging, and summit selection | `src/bdgpeakcall.cc` |
| MACS3 `pos_array` reconstruction | `src/macs3_pos_array.cc` |
| Full benchmark driver | `paper/scripts/run_paper_benchmarks.sh` |
| Dataset provenance and fixture creation | `tests/fixtures/README.md` |
