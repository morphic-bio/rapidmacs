# RapidMACS

RapidMACS is a C++ narrow peak caller. In the published paired-end benchmarks,
it produced byte-identical peak and summit files and ran 3.5–51× faster than
MACS3 v3.0.3, depending on the assay, input format, and thread count.

Those benchmarks used RapidMACS v1.0.1. MACS3 v3.1.0, released since, is
multithreaded and much faster than v3.0.3. RapidMACS v1.1 and later stream
coordinate-sorted input without sorting it or keeping an entry per fragment.
[BEDPE measurements](#bedpe-benchmark-against-macs3-310) against MACS3 v3.1.0 are
below; those for the other formats will be published with the revised paper.

**The default is the output of MACS2 2.2.9.1 and MACS3 v3.0.3** (`--macs2`), as it
was before v1.2.0; `--macs3` gives the output of MACS3 v3.1.0, which was the default
of v1.2.0 to v1.2.6. The two differ in the subpeaks of `--call-summits`, in the
genome sizes behind `-g hs`, `mm`, `ce` and `dm`, and in the summits of fragment
files without a control. [Byte identity](#byte-identity) says which MACS version
each mode reproduces on each input; see also the
[v1.3.0 release notes](docs/RELEASE_NOTES_v1.3.0.md).

RapidMACS calls narrow peaks, with or without a matched input or IgG control,
from fragment, BAMPE, BEDPE, or single-end BED or BAM input. It ships both as a
standalone `rapidmacs` executable that replaces `macs3 callpeak`, and as a
static library with no Python or Cython runtime, so an aligner can call peaks
in-process on fragments it already holds.

Identical means literally identical: the same bytes, not the same peaks within
a tolerance. Anything computed from a RapidMACS peak or summit file returns
exactly what it would have returned from the MACS file, because it is handed
the same file.

Where no option gives MACS3's file, the cause is an apparent error in MACS3,
except for BEDPE files with six mate columns. On fragment files with more than
about 8.4 million fragments within 10 kb of one position, MACS3 v3.0.3 and
v3.1.0 lose the local background for the rest of that chromosome, and RapidMACS
does not. The
[v1.1.0 release notes](docs/RELEASE_NOTES_v1.1.0.md) describe it, and it is
reported to the MACS3 project as
[issue 834](https://github.com/macs3-project/MACS/issues/834). With
`--call-summits`, the subpeaks of MACS3 v3.0.5 and later depend on the processor
where the smoothed slope is exactly 0; `--macs3` computes the slope with integer
weights and writes one file on every machine (see the
[v1.3.0 release notes](docs/RELEASE_NOTES_v1.3.0.md)). With `--nolambda` and
`-q`, and for fragment files with fragments near the start of a chromosome, the
q-values and peaks can also differ. [Byte identity](#byte-identity) lists these
cases.

## Scope

RapidMACS implements one of MACS3's fourteen subcommands. It is not a
replacement for MACS3.

- **Implemented:** narrow `callpeak` on paired-end fragment, BAMPE, and BEDPE
  input, and on single-end BED or BAM with `--nomodel` (`-f BED`, `-f BAM`);
  treatment-only or matched control; `--nolambda`; `--call-summits`. `rapidmacs
  callpeak ...` takes the command line of `macs2 callpeak` and `macs3 callpeak`
  ([below](#in-place-of-macs2-callpeak-in-a-pipeline)).
- **Not implemented:** broad peak calling, which is a separate algorithm with
  its own pair of cutoffs and region-linking pass; single-end fragment-size
  model building; every other subcommand. A call that asks for one of these is
  refused; none is accepted and ignored.

BAMPE, BEDPE, and fragment tables give both ends of each fragment. A
single-end read identifies one fragment end. In model-based single-end
calling, MACS3 first estimates the fragment length. Applying that estimate
to earlier reads requires saving their positions or reading them again.
RapidMACS accepts single-end BED or BAM with a fixed extension length
(`--nomodel` and `--extsize`).

On coordinate-sorted single-end input, the caller counts tags by strand and
5' end as it reads them and applies the duplicate cap once the input has
passed each position. Each kept tag adds its windows (the extended tag and
the local background windows) to curves that are written in coordinate
order. The input is not sorted and no array holds one entry per read. An
uncompressed BED file and a BAM, indexed or not, are cut inside chromosomes, so
`--peak-caller-threads` readers work in parallel. Compressed BED and standard
input are read by one reader. An unsorted BED or BAM file, treatment or control,
is sorted in memory, and the caller says so: the file is read again and its tags
are sorted by chromosome, as MACS3 does. This holds every tag in memory, which
sorted input never needs. Unsorted standard input cannot be read again and is
refused. Single-end calls take one treatment and at most one control file.

On coordinate-sorted BAMPE input, the v1.1 peak caller builds pileup and
background counts as it reads the alignments. It stores runs of constant
signal and reuses scores for recurring treatment and background values.

For a pooled BAMPE call, pass all treatment replicates after `-t` and all
control replicates after `-c`, for example `-t T1.bam T2.bam -c C1.bam C2.bam`.
Each group of coordinate-sorted files feeds its own duplicate cap. Indexed
groups are read on several threads in pieces within chromosomes, cut at the
same genomic positions in every file. With unindexed files, the input headers
must agree on the order of shared references.

By default the fragment length is the total treatment fragment bases divided
by the total treatment fragment count before duplicate capping, over all the
files, so the output does not depend on their order and equals that for the
merged file. MACS2 and MACS3 take the length from the last treatment file;
`--reproducible-multifile` does the same and reproduces their output for the
same files in the same order (`--bam-treatment-mean macs3-last` is the older
spelling). Both use all treatment files for pileup and duplicate handling.

## Building

RapidMACS needs a C++11 compiler with OpenMP, htslib, and zlib.

```sh
# Debian / Ubuntu
sudo apt-get install build-essential libhts-dev zlib1g-dev

# macOS (Homebrew). Apple's clang has no OpenMP runtime, so libomp supplies it.
brew install libomp htslib
```

```sh
git submodule update --init --recursive   # first time only
make                                       # lib/librapidmacs.a + bin/rapidmacs
```

On macOS the Makefile finds libomp and htslib through `brew --prefix`. To
build with Homebrew GCC instead of Apple's clang, install `gcc` and run
`make CXX=g++-15` with the version Homebrew installed. Without Homebrew, set
`OPENMP_CXXFLAGS`, `OPENMP_LDFLAGS`, and `HTSLIB_PREFIX` on the `make` command
line. The container below needs none of this and runs on Apple silicon.

The build links against system htslib by default. To build and link the pinned
submodule copy instead:

```sh
(cd third_party/htslib && autoreconf -i && ./configure && make)
make HTSLIB_DIR=third_party/htslib
```

## Usage

`-f FRAG` accepts five-column Cell Ranger / Chromap barcoded fragments
(`chrom,start,end,barcode,count`) and seven-column Chromap bulk fragment BED
(`chrom,start,end,N,mapq,strand,count`), reading the duplicate count from
column 5 or 7 according to the detected schema. As in MACS3, FRAG duplicate
counts are already collapsed, so an explicit non-`all` `--keep-dup` warns and
is overridden to `all`.

```sh
# Single-cell or bulk ATAC from a fragments file, no control.
bin/rapidmacs --preset shiftTAG -f FRAG -t fragments.tsv.gz -g hs \
  -n atac -p 1e-5 --bdgpeakcall-min-len 200 --bdgpeakcall-max-gap 30 \
  --macs3-frag-narrowpeak out/atac.narrowPeak \
  --macs3-frag-summits out/atac.summits.bed

# The same call as MACS3 writes it: macs3 callpeak -f FRAG -t fragments.tsv.gz
# -g hs -q 0.05 -n atac --outdir out. It writes out/atac_peaks.narrowPeak and
# out/atac_summits.bed; the minimum length and the gap are MACS3's defaults.
# Keep the -q: without a cutoff a fragment-file call uses -p 1e-5 here.
bin/rapidmacs -f FRAG -t fragments.tsv.gz -g hs -q 0.05 -n atac --outdir out

# A MACS command line as it is: put rapidmacs in place of macs2 or macs3.
# After the word callpeak the defaults are MACS's too (-f AUTO, -q 0.05, -n NA).
bin/rapidmacs callpeak -t tags.bed.gz -f BED -g hs -n atac --outdir out \
  --nomodel --shift -75 --extsize 150 --keep-dup all --call-summits -B --SPMR

# ChIP-seq: the chip preset requires a control.
bin/rapidmacs --preset chip -t ctcf.bam -c input.bam \
  -n ctcf --out-prefix out/ctcf

# CUT&RUN: matched IgG is optional.
bin/rapidmacs --preset cutrun -t ctcf_cutrun.bam -c igg.bam \
  -n ctcf_cutrun --out-prefix out/ctcf_cutrun

# Standard BEDPE (six mate columns).
bin/rapidmacs -f BEDPE -t fragments.bedpe -q 0.05 \
  -n bedpe --out-prefix out/bedpe
```

Add `-B` (or `--bdg`) to a narrow-peak call to write the scaled treatment
pileup and the local background used for scoring. For example, adding `-B`
to the ChIP-seq call above writes `out/ctcf_treat_pileup.bdg` and
`out/ctcf_control_lambda.bdg`. All five streaming input formats support it,
including calls where the treatment supplies its own background. Use
`-n NAME --outdir DIR` to put the default peak files and both tracks in DIR.
Explicit peak paths determine the directory and stem. [CLI reference](docs/cli.md#output)

Add `--SPMR` to `-B` to write both tracks as signal per million reads, as MACS
does: each value is divided by the depth of the library that both tracks were
scaled to, in millions of fragments or tags. The peak and summit files do not
change. MACS2 and MACS3 write values here that differ in the last digit, and
each mode writes those of its MACS ([Byte identity](#byte-identity)).

`-B` has a cost: one thread formats and writes the tracks. On the CUT&RUN,
ChIP-seq (with and without control), ATAC-seq and LNCaP sets
[below](#bedpe-benchmark-against-macs3-310), where the tracks come to 0.7–15.5 GB
of text, a call at 24 threads takes 3.5–92 s with `-B` (one run each) and
0.25–5.0 s without. With `-B` that is 1.6–3.1 times as fast as MACS3 v3.1.0 at
one thread, and 1.1–2.1 times with both at one thread. Peak files are the
same with and without it.

`--peak-caller-threads N` processes chromosomes concurrently. Presets are
applied first and then overridden by any explicit flag, so place `--preset`
before per-flag overrides.

For streaming peak calls, `--peak-score-mode auto` counts each distinct
normalized (treatment, background) pair across the genome. It selects the
capped memo when the count fits the 4,193,280-key budget and every partition
fits one worker’s share. The worker sizes its khash from the partition’s exact
count. Larger inputs use checkpoint tasks within chromosomes. Both modes
compute each distinct score pair once. To override the choice, pass
`--peak-score-mode pairs` or `--peak-score-mode capped-memo`. The call reports
the count, selected mode and budget on stderr.

As a library, the entry point is
`RunMacs3FragPeakPipelineFromSortedIterator`, which pulls fragments one at a
time through the `FragmentIterator` interface in
[include/rapidmacs/fragments.h](include/rapidmacs/fragments.h), so they can come
from a file or straight out of an array the host already holds.

### Selecting cells on a fragments file

`--barcodes PATH` keeps the fragments whose barcode (column 4) is listed in `PATH`, one
barcode per line (plain or gzip; trailing whitespace and blank lines are ignored,
duplicates count once). It is MACS3's `--barcodes`, and `--cells PATH` is an alias on
`-f FRAG` peak calls. The list applies to the treatment and to a control. A fragment
is tested while its line is parsed and an excluded one is dropped before anything
stores it, so the call stays a single streaming pass and reads no more than a call
without the option.

```sh
# macs3 callpeak -f FRAG -g hs -q 0.05 --max-count 1 -t atac_fragments.tsv.gz \
#   --barcodes cells.txt -n sample --outdir out
rapidmacs -f FRAG -g hs -q 0.05 --frag-pileup-max-count 1 \
  -t atac_fragments.tsv.gz --barcodes cells.txt -n sample --outdir out
```

This writes `out/sample_peaks.narrowPeak` and `out/sample_summits.bed`;
`--macs3-frag-narrowpeak` and `--macs3-frag-summits` name other paths.

As in MACS3, the mean fragment length is taken from every row of the input before the
selection, and it sets the minimum peak length and the maximum gap (both equal to its
integer part) unless `--min-length` or `--max-gap` is given; the selected fragments
give the pileup and the background. The call prints that length. Every fragment-file
peak call has this default, with or without `--barcodes`; through 1.2.6 the defaults
were 200 and 30, which `--min-length 200 --max-gap 30` still gives. The call stops with
an error, and writes no output, if the list is empty or unreadable, if no fragment of
the treatment or the control belongs to it, if the input has no barcode column (a
three-column file or the seven-column Chromap bulk schema), or if `--barcodes` is given
with another input format, with `--input-fragments`, with `--cells`, or with more than
one `-t` or `-c` file. On `--input-fragments`, `--cells` keeps its meaning of an
allow-list for the BED projection.

With a control, the direction of the scaling (the treatment to the control, or the
control to the treatment) depends on the treatment's total compared with twice the
control's total. MACS3 compares the total of the treatment before the selection,
RapidMACS the total of the selected fragments. The calls differ only when the
selection moves the treatment across that threshold (the tests and the comparisons
with MACS3 3.0.4 and 3.1.0 write the same files otherwise).

## Byte identity

Byte-identical means that the narrowPeak and summit files have the same bytes
as those of a named MACS version given the same parameters: every field, the
peak names included, and so the same MD5 sum. MACS2 2.2.9.1, MACS3 v3.0.3 and
MACS3 v3.1.0 do not write the same files as one another on every input, so the
statement is always about one version. RapidMACS has two modes, and each call
reports its mode and its effective genome size on stderr.

| Input | Default (also `--macs2`, `--macs-version 3.0.3`, `--macs-version 2.2.9.1`) | `--macs3` (also `--macs-version 3.1.0`) |
|---|---|---|
| BAMPE, BEDPE, single-end BED or BAM | MACS2 2.2.9.1 and MACS3 v3.0.3 | MACS3 v3.1.0 |
| Fragment file without a control | MACS3 v3.0.3 | MACS3 v3.1.0 |
| Fragment file with a control | MACS3 v3.1.0 | MACS3 v3.1.0 |
| Any of these with `--call-summits` | the subpeaks of the versions above, with their known errors; the smoothed slope is computed with integer weights, and as an exact sum on every input with `--exact-rounding`; with `--macs2-legacy-summits`, in floating point as MACS2 computes it on OpenBLAS's Haswell kernels (MACS2's files byte for byte there) | the subpeaks of MACS3 v3.1.0, with the smoothed slope computed with integer weights, and as an exact sum on every input with `--exact-rounding`; with `--macs3-legacy-summits`, in floating point as v3.1.0 computes it on OpenBLAS's Haswell kernels (v3.1.0's files byte for byte there) |
| Several BAM files per role | MACS on the merged files; with `--reproducible-multifile`, MACS on the same files in the same order | the same |
| `-g hs`, `mm`, `ce`, `dm` stand for | MACS2's sizes: 2.7e9, 1.87e9, 9e7, 1.2e8; on fragment files MACS3's | MACS3's sizes: 2,913,022,398, 2,652,783,500, 100,286,401, 142,573,017 |
| The values of `-B --SPMR` tracks | MACS2 2.2.9.1; on fragment files MACS3's | MACS3 v3.0.3 and v3.1.0, which write the same values |

**Changes made by the mode.** Four things: the subpeaks of `--call-summits`, the
sizes behind the names of `-g`, where the summit of a peak is placed on a
fragment file without a control, and the last digit of the values in `--SPMR`
tracks. Without `--call-summits` and with the genome size given as a number,
both modes write the same peak and summit files from BAMPE, BEDPE and
single-end input, and the same `-B` tracks unless `--SPMR` is given.

**Genome size.** MACS2 and MACS3 v3.0.3 read the names differently: `hs` is
2.7e9 in MACS2 and 2,913,022,398 in MACS3. Given the same number they write the
same files, and the default writes those. With a name, the default writes
MACS2's files; to compare it with MACS3 v3.0.3, give the size as a number.

**Fragment files.** MACS2 does not read them, so the default follows MACS3
v3.0.3 there, with MACS3's sizes for the names of `-g`. With a control both
modes follow v3.1.0, with `--call-summits` too: v3.0.3 reads the control windows
through a strided array, and its output there is not usable.

**Several BAM files per role.** MACS2 and MACS3 take the fragment length from
the last treatment file, so their output depends on the order of the files. By
default RapidMACS takes it from all the files: its output is then the same in
any order and equals MACS's for the merged file. `--reproducible-multifile`
takes it from the last file and reproduces MACS's output for the same files in
the same order. Both hold in both modes.

**`--SPMR`.** MACS2 and MACS3 share the code that writes these tracks, but
MACS2 is compiled with `-ffast-math` and MACS3 is not. The MACS2 build tested
(2.2.9.1 installed with pip, GCC 11.4, x86-64) divides the first value of each
chromosome by the depth and multiplies every later value by the
single-precision reciprocal of the depth; MACS3 divides every value. The
results differ in the last digit of some lines. On 37 calls, 48 of the 74
tracks of MACS2 differed from those of MACS3 v3.0.3: 45 in 2 to 55,966 of their
lines, and 3 in their number of lines, because MACS joins neighbouring lines
whose values are within 1e-5. The default mode writes MACS2's tracks and `--macs3`
writes MACS3's; on fragment files, which MACS2 does not read, both write
MACS3's. What `-ffast-math` does is the compiler's choice, so another build of
MACS2 may write other last digits. To compare tracks with MACS3 v3.0.3, use
`--macs3`: without `--call-summits` and with the genome size given as a number,
its peak and summit files are those of the default mode.

**`--call-summits`.** MACS places subpeaks by the sign of a smoothed slope, and
its smoothing coefficients carry rounding errors that depend on the linear
algebra library and the processor, so the same MACS can write different files
on different machines. RapidMACS computes the slope with integer weights, in
both modes, and writes the same file on all of them. Its sum is exact on a
pileup of whole numbers, and on a scaled pileup (a treatment scaled down to a
smaller control) with a smoothing window of ordinary width. With a window of
thousands of bases over a scaled pileup it is exact only with
`--exact-rounding`, which makes it exact on every window and pileup
([v1.3.1 release notes](docs/RELEASE_NOTES_v1.3.1.md)). Identity with a released MACS under this
option is therefore stated for the inputs and machine tested
([methodology](docs/methodology.md), section 8.1). A summit whose smoothed slope
is exactly 0 is kept by the rules of MACS2 and MACS3 through v3.0.4 and dropped
by the rule of v3.0.5 and later. In MACS a rounding error decides whether a
slope is 0: under MACS2's rules it can move such a summit by one base, and under
those of v3.0.5 and later it decides whether the summit is dropped. The default
mode keeps these summits, as MACS2 does, and places them where MACS2 does when
its rounding error rounds to 0, which it does at most of them. `--macs3` drops
every one of them, on every machine. On two whole libraries (the ArchR command
on a PBMC sample, the ENCODE ATAC-seq pipeline's command on GM12878) the default
mode writes the files of MACS3 v3.0.3 byte for byte; MACS2 2.2.9.1 as installed
on the test machine differs from them in 3 of 683,342 and 18 of 256,600 summits.
Through v1.2.6 the mode that follows MACS2 computed the slope in floating point
with a larger rounding error than MACS's, and differed from MACS2 in 44 and 58.
With `--macs3` the exact slope differs from v3.1.0 in 9 of 561,577 and 49 of
164,800 peaks on these libraries, each at a slope of exactly 0, where the value
v3.1.0 computes is a rounding error. `--macs3-legacy-summits` computes the slope
in floating point as v3.1.0 does on OpenBLAS 0.3.34 with the Haswell kernels
(the library in NumPy 2.5.5's package), with the coefficients NumPy returns
there and that kernel's order of additions, and writes v3.1.0's files byte for
byte on both libraries; on other kernels v3.1.0 itself writes other files. It
carries the coefficients for smoothing windows up to 1001 bp and refuses a
wider one. `--macs2-legacy-summits` is the same slope under MACS2's rules: MACS2
2.2.9.1 and MACS3 v3.0.3 compute it by the same statements, and NumPy 1.26.4
returns the same coefficients on that library. The default mode needs no option
to write MACS2's files on the two libraries. On other data a summit at a slope
of exactly 0 can differ: of the 18 calls ArchR made on a PBMC sample, one
differs from MACS2 in one summit of 142,035, where MACS2 writes one file with
the Haswell kernels and another with the Sandybridge and Prescott kernels. With
the option all 18 are MACS2's files. RapidMACS is compiled without floating-point contraction
(`-ffp-contract=off`), so that every build writes the same file
([release notes](docs/RELEASE_NOTES_v1.3.0.md)).

**Known errors.** The files of a MACS version include its known errors, and a
mode that writes those files writes the errors too. MACS2 and MACS3 through
v3.0.4 have five errors in the code that finds the subpeaks of `--call-summits`,
which MACS3 corrected in v3.0.5 ([methodology](docs/methodology.md), section
8.1). The default mode reproduces them; `--macs3` writes the corrected subpeaks.
The apparent errors of MACS3 in the list below are not reproduced in either
mode.

**Cases in which no option gives MACS's file.**

- Fragment files with more than about 8.4 million fragments within 10 kb of one
  position. MACS3 v3.0.3 and v3.1.0 lose the local background for the rest of
  the chromosome, an apparent error
  ([issue 834](https://github.com/macs3-project/MACS/issues/834)); RapidMACS
  keeps it.
- `--nolambda` with `-q`, when no q-score falls to 0. MACS3 sets the q-score of
  the lowest p-score to 0, an apparent error; MACS2 does not, and RapidMACS
  writes MACS2's file in both modes.
- Fragment files with fragments within a background window of the start of a
  chromosome. MACS3 does not clip the windows there and can write a negative
  start or `nan`; RapidMACS clips them at 0.
- `--call-summits` with `--macs3`, at a summit whose smoothed slope is exactly
  0. MACS3 v3.0.5 and later keep or drop the summit by a rounding error that
  depends on the processor, an apparent error; RapidMACS computes the slope
  with integer weights, so that a slope of 0 is 0, and drops the summit, as the
  rule of those versions does with a slope of 0 (on a smoothing window of
  thousands of bases over a scaled pileup, with `--exact-rounding`).
- BEDPE with six mate columns. MACS takes columns 2 and 3 as the fragment,
  RapidMACS the span of both mates.

Summit BED scores follow MACS3's selected score column: p-score for `-p`,
q-score for `-q`.

Two low-level details had to be matched exactly and are worth knowing about.

**The summit tie-break.** MACS3 takes the summit from the middle one of the
pieces that tie for the highest pileup, so the number of pieces matters. It
marks boundaries in the treatment and in each background window separately,
takes the largest window afterwards, and does not test the result. A window
that is not the largest therefore still divides a plateau, although neither
the treatment nor the background changes there; the bedGraph writer joins such
runs, so an exported `.bdg` does not show them.

| Input | MACS3 3.0.3 | MACS3 3.1.0 | RapidMACS |
|---|---|---|---|
| BAMPE, BEDPE, single-end | where the depth of any one window changes | the same | the same |
| FRAG, no control | the same | where the scaled value of the treatment or the window changes, held at the genome background or above | 3.0.3 by default; 3.1.0 with `--macs3` |
| FRAG with a control | not usable: it reads the windows through a strided array | where any one window's scaled value changes, held at the genome background or above | 3.1.0 in both modes |

MACS3 v3.0.4 has v3.0.3's rules, and v3.0.5 has v3.1.0's. Intervals and
bedGraphs do not depend on the rule; a peak's signal, p-score and q-score are
those of its summit, so they can change with it. The rule of v3.0.3 was the
default through RapidMACS v1.1.4 and is again from v1.3.0; v1.2.0 to v1.2.6 used
that of v3.1.0 by default. `--macs3-frag-summit-parity` and
`--no-macs3-frag-summit-parity` still select the rule alone, for fragment files
without a control and without `--call-summits`.

**Score-table arithmetic.** The callpeak path retains MACS3's float32 lambda
for Poisson scoring and uses its float32 p/q-table arithmetic. The bedGraph
writer rounds each emitted value to five decimal places.

## Test dataset

A public dataset, the exact command to run it on, and the output you should
get. This is the quickest end-to-end check that a build works.

**Test data.** The 10x Genomics Cell Ranger ARC PBMC 3k ATAC fragments,
53,014,107 fragment rows, 537,308,082 bytes,
SHA-256 `0189df1de4894f10f48ffb905da4966cefc2466dc5fdd76ee2905244dd5a8dd7`:

```sh
curl -fLO https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_unsorted_3k/pbmc_unsorted_3k_atac_fragments.tsv.gz
```

**Input.** A fragments TSV, plain or gzipped, exactly as Cell Ranger ARC and
Chromap write it: `chrom`, `start`, `end`, `barcode`, `count`. The seven-column
Chromap bulk form is also accepted; the schema is detected automatically.

**Run.**

```sh
make -j
bin/rapidmacs --preset shiftTAG -f FRAG \
  -t pbmc_unsorted_3k_atac_fragments.tsv.gz \
  -g hs -n atac -p 1e-5 \
  --bdgpeakcall-min-len 200 --bdgpeakcall-max-gap 30 \
  --peak-caller-threads 8 \
  --macs3-frag-narrowpeak atac.narrowPeak \
  --macs3-frag-summits atac.summits.bed
```

**Output.** Two files. `atac.narrowPeak` is ENCODE narrowPeak: chromosome,
start, end, peak name, score, strand, signal, p-score, q-score, summit offset.
`atac.summits.bed` is BED5, one row per summit. Expect **50,003 peaks** and
these exact checksums, which are also what MACS3 v3.0.3 produces from the same
input:

```
$ wc -l < atac.narrowPeak
50003
$ md5sum atac.narrowPeak atac.summits.bed
2077210f5a17e3b3468322f24d58c4d9  atac.narrowPeak
985476e20997e9ed930ed55d9f0a3f1a  atac.summits.bed
```

The checksums cover the whole file, peak names included, so they hold for `-n
atac`. With `-n atac_treatment_only` they are the paper's,
`2c0de7c506514b0afef1e4339c386c9f` and `c3805d1d3744ed78e3d589a523ad0b09`. With
`--macs3` and `-n atac` they are those of MACS3 v3.1.0,
`31426377a2227604b891906a215983cd` and `1b69c8c212810861f92bcd20c38ab050`, which
were the default of RapidMACS v1.2.0 to v1.2.6; 902 of the 50,003 summits differ
between the two, and no peak interval does.

Runtime is about 20 s at 8 threads on the reference host. If the checksums
differ, please open an issue rather than working around it.

More worked examples, including ChIP-seq with a control and calling peaks from
your own C++ program, are in [docs/walkthroughs.md](docs/walkthroughs.md).

## Container

```sh
docker build -t rapidmacs .

docker run --rm -v "$PWD:/data" rapidmacs \
  --preset shiftTAG -f FRAG -t /data/fragments.tsv.gz -g hs -n atac \
  -p 1e-5 --bdgpeakcall-min-len 200 --bdgpeakcall-max-gap 30 \
  --macs3-frag-narrowpeak /data/atac.narrowPeak \
  --macs3-frag-summits /data/atac.summits.bed
```

The default image is about 89 MB and contains only the binary and its runtime
libraries; `rapidmacs` is the entrypoint, so arguments pass straight through.
It links Debian's htslib rather than the pinned submodule, which affects BAM
reading only and not peak output.

Prebuilt multi-arch images (amd64 and arm64) are on Docker Hub as
`biodepot/rapidmacs`, so nothing has to be built:

```sh
docker run --rm -v "$PWD:/data" biodepot/rapidmacs \
  --preset shiftTAG -f FRAG -t /data/fragments.tsv.gz -g hs -n atac \
  -p 1e-5 --bdgpeakcall-min-len 200 --bdgpeakcall-max-gap 30 \
  --macs3-frag-narrowpeak /data/atac.narrowPeak \
  --macs3-frag-summits /data/atac.summits.bed
```

Each tagged release also carries per-architecture tarballs of the binary,
static library, and headers on its GitHub release page.

`--target reproduce` builds a larger image that also carries released MACS3
v3.0.3 and the `paper/` scripts, so the published comparison can be run inside
the container:

```sh
docker build -t rapidmacs:reproduce --target reproduce .
docker run --rm -it -v "$PWD:/data" rapidmacs:reproduce
# $MACS3 and $RAPIDMACS are set; paper/scripts is on disk
```

## Reproducing the published benchmark

`paper/scripts/run_10x_pbmc_example.sh` reproduces the single-cell ATAC row of
Table 1 from a public dataset. It downloads the 10x Cell Ranger ARC PBMC 3k
ATAC fragments, verifies the file against the SHA-256 the paper used, calls
peaks with released MACS3 3.0.3 and with RapidMACS at 1, 4, and 24 threads, and
exits non-zero unless every output file carries the published narrowPeak and
summits MD5 sums:

```sh
make -j
VARIANT=released paper/scripts/setup_macs3_reference.sh
MACS3=.macs3-reference/macs3-3.0.3-venv/bin/macs3 \
  paper/scripts/run_10x_pbmc_example.sh
```

Expect roughly 25 minutes, nearly all of it the one MACS3 run. On the reference
host this configuration is 747.55 s for MACS3 against 58.93, 24.44, and 16.35 s
for RapidMACS v1.0.1, all four producing 50,003 identical peaks. `SKIP_MACS3=1` times
RapidMACS alone against the published checksums; `WARMUPS=1 REPEATS=3`
reproduces the paper's protocol rather than the single timed run the example
defaults to.

[paper/README.md](paper/README.md) covers the complete
six-configuration matrix and both MACS3 reference builds.
[paper/results/](paper/results/) holds every recorded measurement:
medians, all three repetitions with per-run output checksums, stage profiles,
and the SHA-256 of each MACS3 executable and input.

## BEDPE benchmark against MACS3 3.1.0

`callpeak -f BEDPE` of RapidMACS v1.2.0 and MACS3 v3.1.0 on public data, on
2026-12-01. v1.2.6 writes the same peak and summit files as v1.2.0 on the
CUT&RUN and ChIP-seq sets, with and without the control; its times were not
measured again. From v1.3.0 these calls need `--macs3`, for which `-g hs` is
MACS3's size as it was in v1.2.0; the option changes no computation.
368 runs, and 40 in a repeat of one set; none failed. In every set, all runs of
all programs wrote the same peak and summit files.

**Protocol.** Median (minimum–maximum) of the scored runs; one discarded warm-up
run before them, which is not counted. Input in memory at the start. Both
programs got the same arguments, `-g hs -q 0.05 --keep-dup 1` (`all` for the
heart set), otherwise their defaults, and 1, 8 or 24 threads, pinned to 16 CPU
threads for 8 and to 32 for 24 and 1. RapidMACS runs with `--profile-stages` and
explicit output paths. Memory is the peak of anonymous and shared memory, read
every 20 ms. Intel Core i9-13900KF (24 cores, 32 threads), 125 GiB of memory.
The colon set was run twice; both results are shown. RapidMACS 1.1.3, the
release before BEDPE streamed, was run three times at 8 and 24 threads on the sets
that show it. `tiny` is the one-time cost; its times are too close to the 0.01 s
resolution for a ratio.

**Datasets** (GRCh38, paired-end, coordinate-sorted text, three columns). BEDPE
was made from the BAM files with `samtools view -f 3 -F 2828`, one line per
pair: the read with a positive template length, `chrom`, `pos-1`,
`pos-1+tlen`. Where a role has two libraries, they were merged with
`samtools merge` first.

| Name | Treatment | Control | Pairs, treatment / control | Duplicates | Peaks |
|---|---|---|---|---|---|
| tiny | first 20,000 lines of CUT&RUN | – | 20,000 | 1 | 146 |
| CUT&RUN | K562 CTCF, GSE172236, SRR14255054 (Chromap alignment, see [tests/fixtures](tests/fixtures/README.md)) | K562 IgG, SRR14255053 | 16,892,771 / 2,360,877 | 1 | 9,085 |
| ChIP-seq + control | NCI-H929 CTCF, ENCSR634OAQ, ENCFF686KKV | NCI-H929 input, ENCSR409FGC, ENCFF181CXT | 8,565,852 / 39,312,850 | 1 | 33,985 |
| ChIP-seq, no control | the same treatment | – | 8,565,852 | 1 | 31,886 |
| ChIP-seq + control, BGZF | the same, compressed with `bgzip` | the same | as above | 1 | 33,985 |
| ATAC-seq | GM12878, ENCSR095QNB, ENCFF646NWY | – | 24,897,361 | 1 | 74,000 |
| LNCaP ChIP-seq + control | CTCF, ENCSR673WZL, ENCFF662GXR + ENCFF369GEQ | ENCSR300XAV, ENCFF159UUE + ENCFF500LMD | 104,040,795 / 83,317,669 | 1 | 132,633 |
| colon ATAC-seq | colonic mucosa, ENCSR970UNF, ENCFF330QFI + ENCFF639AQK | – | 362,502,229 | 1 | 107,830 |
| heart snATAC fragments | heart, ENCSR051ECW, columns 1–3 of ENCFF986YSP | – | 759,183,925 | all | 286,037 |

ENCODE BAM files are at
[encodeproject.org](https://www.encodeproject.org) under these accessions, and
the CUT&RUN reads at the Sequence Read Archive.

**Results.** Ratio: MACS3 median / RapidMACS median.

| Dataset | Threads | Runs | MACS3 3.1.0, s | RapidMACS 1.2.0, s | Speed ratio | MACS3 memory, GiB | RapidMACS memory, GiB | RapidMACS 1.1.3, s |
|---|---|---|---|---|---|---|---|---|
| tiny | 1 | 3/3 | 0.11 (0.09–0.13) | 0.01 (0.01–0.02) | - | - | - | - |
|  | 8 | 10/10 | 0.09 (0.08–0.13) | 0.01 (0.01–0.02) | - | - | - | - |
|  | 24 | 10/10 | 0.12 (0.10–0.15) | 0.03 (0.02–0.04) | - | - | - | - |
| CUT&RUN | 1 | 3/3 | 7.28 (7.20–7.32) | 1.96 (1.93–1.98) | 3.7× | 0.3 | <0.1 | - |
|  | 8 | 10/10 | 6.70 (6.58–7.24) | 0.30 (0.29–0.35) | 22.3× | 0.4 | <0.1 | 5.20 (5.16–5.21) |
|  | 24 | 10/10 | 6.77 (6.66–7.14) | 0.25 (0.23–0.29) | 27.1× | 0.7 | 0.2 | 5.15 (5.11–5.15) |
| ChIP-seq + control | 1 | 3/3 | 24.0 (23.9–24.0) | 17.4 (17.3–17.4) | 1.4× | 1.2 | 1.3 | - |
|  | 8 | 5/5 | 16.8 (16.7–17.1) | 2.42 (2.40–2.49) | 7.0× | 3.8 | 1.0 | 13.4 (13.4–13.5) |
|  | 24 | 5/5 | 17.9 (17.7–18.6) | 1.66 (1.64–1.78) | 10.8× | 6.0 | 1.2 | 13.3 (13.2–13.4) |
| ChIP-seq, no control | 1 | 3/3 | 4.05 (4.03–4.05) | 2.46 (2.46–2.50) | 1.6× | 0.2 | 0.1 | - |
|  | 8 | 5/5 | 3.19 (3.18–3.27) | 0.41 (0.39–0.42) | 7.8× | 0.6 | 0.2 | - |
|  | 24 | 5/5 | 3.31 (3.26–3.32) | 0.31 (0.30–0.32) | 10.7× | 1.2 | 0.2 | - |
| ChIP-seq + control, BGZF | 1 | 3/3 | 25.8 (25.8–26.1) | 18.4 (18.4–18.4) | 1.4× | 1.2 | 1.3 | - |
|  | 8 | 5/5 | 19.1 (19.0–19.3) | 2.58 (2.55–3.10) | 7.4× | 3.9 | 1.0 | - |
|  | 24 | 5/5 | 19.2 (19.1–19.4) | 1.82 (1.72–1.84) | 10.6× | 6.1 | 1.2 | - |
| ATAC-seq | 1 | 3/3 | 12.0 (11.9–12.0) | 7.79 (7.77–7.81) | 1.5× | 0.6 | 0.5 | - |
|  | 8 | 5/5 | 9.18 (9.12–9.91) | 1.34 (1.30–1.41) | 6.9× | 1.7 | 0.5 | 7.44 (7.42–7.89) |
|  | 24 | 5/5 | 9.33 (9.18–9.90) | 1.09 (1.03–1.19) | 8.6× | 3.1 | 0.7 | 7.40 (7.39–7.50) |
| LNCaP ChIP-seq + control | 1 | 3/3 | 84.9 (83.9–90.3) | 49.8 (45.2–54.7) | 1.7× | 3.1 | 2.5 | - |
|  | 8 | 5/5 | 69.3 (64.9–90.8) | 8.19 (6.57–9.31) | 8.5× | 8.3 | 2.0 | 56.8 (55.0–59.1) |
|  | 24 | 5/5 | 66.4 (66.1–74.8) | 5.00 (4.72–5.24) | 13.3× | 13.2 | 2.4 | 52.9 (52.4–52.9) |
| colon ATAC-seq, first | 1 | 3/3 | 211 (197–277) | 139 (121–139) | 1.5× | 6.5 | 4.5 | - |
|  | 8 | 5/5 | 160 (139–208) | 25.6 (20.2–28.9) | 6.2× | 14.8 | 4.6 | 136 (133–177) |
|  | 24 | 5/5 | 159 (135–218) | 17.1 (13.6–24.6) | 9.3× | 26.5 | 5.0 | 146 (134–151) |
| colon ATAC-seq, second | 1 | 3/3 | 181 (179–182) | 120 (120–120) | 1.5× | 6.6 | 4.5 | - |
|  | 8 | 5/5 | 135 (134–147) | 20.0 (19.7–20.1) | 6.7× | 15.3 | 4.6 | 117 (117–118) |
|  | 24 | 5/5 | 142 (141–144) | 13.8 (13.6–14.1) | 10.3× | 26.3 | 4.9 | 114 (114–115) |
| heart snATAC fragments | 1 | 3/3 | 393 (391–395) | 176 (176–176) | 2.2× | 10.4 | 5.2 | - |
|  | 8 | 5/5 | 274 (273–276) | 29.8 (29.6–29.9) | 9.2× | 20.0 | 5.3 | - |
|  | 24 | 5/5 | 285 (283–286) | 19.2 (19.0–19.6) | 14.8× | 36.7 | 6.3 | - |

What the table does not show: a cold cache, unsorted input (which is collected
and sorted, with a message), and six-column BEDPE, where the two programs read a
different fragment by design.

## Workflow compatibility

The three tools that most often re-call peaks on data a pipeline has already
produced were checked against their exact command lines: Signac, ArchR (BED,
`--nolambda --call-summits`), and SCENIC+/pycisTopic (BEDPE, likewise). All
three run `macs2` by default and can be pointed at `macs3`. On the full PBMC
100K workflow input, RapidMACS reproduces the narrowPeak and summit files byte
for byte. By default they are those of MACS2 2.2.9.1, which MACS3 v3.0.3 and
v3.0.4 also write on these commands given the same genome size. With `--macs3` they are
those of MACS3 v3.1.0 for ArchR (12,900 rows) and pycisTopic (9,164 rows),
whose commands use `--call-summits`; the Signac command does not, and every
version writes the same files for it. MACS2 and MACS3 through v3.0.4 have five errors in their
subpeak code, corrected in v3.0.5; see
[methodology](docs/methodology.md), section 8.1, for what "byte for byte" can
mean for that option.
Commands and checksums are in
[paper/WORKFLOW-COMPATIBILITY.md](paper/WORKFLOW-COMPATIBILITY.md).

The BED compatibility path also covers chromosome strands containing a single
tag under duplicate removal, and writes the summit score selected by
`--pvalue` or `--qvalue`. Small original-MACS3 3.0.3 goldens exercise both modes
with `--keep-dup 1`, `2`, and `all`; see [CHANGELOG.md](CHANGELOG.md) for the
v1.0.1 corrections.

FRAG count caps (`--frag-pileup-max-count N`, equivalent to MACS3
`--max-count N`) apply to pileups, background totals, and summit placement.
Regression goldens cover caps 1, 2, and 5 as well as uncapped input.

Because the files are identical, the substitution can be made part-way through
an established analysis without putting earlier comparisons in question.

## In place of `macs2 callpeak` in a pipeline

Tools that call peaks run `macs2 callpeak ...` or `macs3 callpeak ...` and read
the files MACS names. `rapidmacs callpeak ...` takes that command line as it is
and writes those files, so the program can be put where the tool expects MACS:
as the path the tool is given (ArchR's `pathToMacs2`), or as a file named
`macs2` early on `PATH` (the ENCODE pipelines call `macs2` by name).

```sh
rapidmacs callpeak -t rep1.tagAlign.gz -f BED -n out/rep1 -g hs -p 0.01 \
  --shift -75 --extsize 150 --nomodel -B --SPMR --keep-dup all --call-summits
```

After the word `callpeak`:

- The defaults are MACS's: `-f AUTO` (BAM or BED by content), `-q 0.05`,
  `-n NA`, the working directory.
- The output is `OUTDIR/NAME_peaks.narrowPeak` and `OUTDIR/NAME_summits.bed`, and
  with `-B` `OUTDIR/NAME_treat_pileup.bdg` and `OUTDIR/NAME_control_lambda.bdg`,
  on every input format. `NAME` may hold a directory, as the ENCODE pipelines
  write it, and the peaks are named with it as MACS names them.
- `rapidmacs --version` and `rapidmacs callpeak -h` answer as a tool's check of
  its MACS expects: a version line, and the option list with `--shift SHIFT`.
- Every option of `macs2 callpeak` 2.2.9.1 and `macs3 callpeak` 3.1.0 is either
  supported, or accepted because it does not change what MACS writes on such a
  call (`--verbose`, `--tempdir`, `--buffer-size`, the options of the model with
  `--nomodel`), or refused in one line with exit code 2. The
  [CLI reference](docs/cli.md#rapidmacs-callpeak-the-command-line-of-macs) lists
  each one. No option that changes MACS's output is accepted and ignored.
- The values are those of MACS2 2.2.9.1 and MACS3 v3.0.3 by default and those
  of MACS3 v3.1.0 with `--macs3` ([Byte identity](#byte-identity)).

What a pipeline cannot get from RapidMACS:

- `NAME_peaks.xls`, the model script and `--cutoff-analysis` are not written. A
  tool that reads the `.xls` file needs MACS.
- Single-end input needs `--nomodel`; a command that lets MACS build its model
  is refused.
- `--broad`, `--keep-dup auto`, `--down-sample`, `--ratio`, `--trackline` and
  the formats SAM, ELAND and BOWTIE are refused.
- `callpeak` is the only subcommand. A step that runs `macs2 bdgcmp`, such as
  the signal-track task of the ENCODE ATAC-seq pipeline, or `macs2 bdgpeakcall`,
  `pileup` or `filterdup`, needs MACS; RapidMACS refuses the word in one line.
- An unsorted single-end file is read twice and its tags are held in memory.
  Paired formats and fragment files must be sorted by coordinate, except BAMPE,
  which has its announced fallback.
- Several BAMPE files after one `-t`: add `--reproducible-multifile` for MACS's
  output on the files as given ([Scope](#scope)).

Run inside two tools on 2026-12-13, against MACS2 2.2.9.1 on the same machine:

- **ArchR 1.0.3.** `addReproduciblePeakSet` with RapidMACS as `pathToMacs2`
  (through a script that records each call), on a 10x Multiome PBMC sample of
  2,881 cells in 9 clusters. ArchR's test of the program passes and its 18
  calls end with exit code 0. For 17 of them the summit file, which is the file
  ArchR reads, and the narrowPeak file are those MACS2 writes on the same
  insertions with the same options, byte for byte. For the 18th (10,393,052
  insertions) RapidMACS writes 142,034 of MACS2's 142,035 summits. On that call
  MACS2's own file depends on the processor whose kernels its OpenBLAS uses:
  with `OPENBLAS_CORETYPE=Haswell` it writes 142,035 summits, and with
  `Sandybridge` or `Prescott` it writes RapidMACS's file.
- **The ENCODE ATAC-seq pipeline's MACS2 task** (v2.2.3,
  `src/encode_task_macs2_atac.py`), with `macs2` on `PATH` being RapidMACS, on
  49,794,722 tags in a gzip-compressed tagAlign file that is not sorted by
  coordinate. The task's narrowPeak file (254,780 rows) and the four files it
  takes from `macs2` are those of MACS2 2.2.9.1, byte for byte. Only this task
  was run, not the pipeline, and the pipeline pins MACS2 2.2.4, which was not
  compared.

Signac and pycisTopic have not been run with RapidMACS in place of MACS.

## Testing

```sh
make test                    # unit + ATAC + ChIP-seq + CUT&RUN smokes
make test-unit               # C++ unit tests
make test-singleton-parity   # BED singleton strands, P/q modes and keep-dup
make test-frag-max-count     # FRAG caps 1/2/5 and uncapped original-MACS3 goldens
make test-callpeak           # rapidmacs callpeak: MACS's command line, names and options
make test-macs3-frag-100k    # FRAG golden
make test-chipseq            # public ENCODE BAMPE treatment/input fixture
make test-cutrun             # public GEO BAMPE CTCF/IgG fixture
```

Tests that need a fragments file take one from `$DATA_DIR` (default `./data`)
or from an explicit override:

```sh
FIXTURE_FRAGS=/path/to/fragments.tsv.gz make test-macs3-frag-100k
```

## Documentation

- [CHANGELOG.md](CHANGELOG.md) — version history and correctness fixes.
- [v1.3.1 release notes](docs/RELEASE_NOTES_v1.3.1.md) — `--exact-rounding`: with
  `--call-summits`, the smoothed slope as an exact sum on every window and every pileup.
- [v1.3.0 release notes](docs/RELEASE_NOTES_v1.3.0.md) — the default is again the
  output of MACS2 2.2.9.1 and MACS3 v3.0.3; `--macs3`, `--macs-version` and
  `--reproducible-multifile`.
- [v1.2.6 release notes](docs/RELEASE_NOTES_v1.2.6.md) — corrections to `-B`;
  several BAM files per role and the largest chromosomes on more threads.
- [v1.2.5 release notes](docs/RELEASE_NOTES_v1.2.5.md) — `-B`, the bedGraphs
  (tagged, never released; use v1.2.6).
- [v1.2.0 release notes](docs/RELEASE_NOTES_v1.2.0.md) — changed defaults and how to
  keep the earlier output; BEDPE and single-end streaming; `--macs2`.
- [v1.1.4 release notes](docs/RELEASE_NOTES_v1.1.4.md) — corrects the checksums of
  the test dataset and the reproduction scripts.
- [v1.1.3 release notes](docs/RELEASE_NOTES_v1.1.3.md) — genome sizes such as
  `-g 2.7e9`, which earlier versions misread, and `--llocal` for paired-end input.
- [v1.1.2 release notes](docs/RELEASE_NOTES_v1.1.2.md) cover pooled BAM inputs
  and how to select the treatment fragment mean.
- [docs/RELEASE_NOTES_v1.1.1.md](docs/RELEASE_NOTES_v1.1.1.md) — macOS build,
  container instructions, and how RapidMACS relates to MACS3.
- [docs/RELEASE_NOTES_v1.1.0.md](docs/RELEASE_NOTES_v1.1.0.md) — streaming of
  coordinate-sorted input, the library changes, and a known difference from
  MACS3 on very deep fragment files.
- [docs/RELEASE_NOTES_v1.0.2.md](docs/RELEASE_NOTES_v1.0.2.md) — singleton
  BED strands, P-mode summit scores, and capped FRAG counts.

- [docs/RELEASE_NOTES_v1.0.1.md](docs/RELEASE_NOTES_v1.0.1.md) — correctness
  fixes in the v1.0.1 patch release.
- [docs/walkthroughs.md](docs/walkthroughs.md) — five worked examples, from a
  first run to embedding the library.
- [docs/cli.md](docs/cli.md) — complete `rapidmacs` command-line reference.
- [docs/api.md](docs/api.md) — library API: the fragment interface, the
  parameter struct, and the four entry points.
- [docs/methodology.md](docs/methodology.md) — implemented algorithms, parity
  criteria, and the benchmark protocol.
- [paper/](paper/) — everything behind the published results: reproduction
  scripts, both MACS3 reference builds, and the recorded measurements.
- [NOTICE](NOTICE) — third-party attributions.

## Layout

```
include/rapidmacs/  public headers
src/                library implementation
cli/                standalone CLI
tests/              unit tests and parity smokes
docs/               CLI reference, API reference, walkthroughs, methodology
paper/
  scripts/          every script behind a published number
  results/          every recorded measurement
Dockerfile          slim runtime image; --target reproduce adds MACS3 3.0.3
```

## Relationship to MACS3

RapidMACS is an independent implementation of narrow peak calling as
`macs3 callpeak` performs it. It contains no MACS3 code, in original or
translated form.

**Development.** We designed RapidMACS from MACS3's published
descriptions of the algorithm and checked every stage by comparing peak and
summit files byte for byte with MACS3 v3.0.3. We chose that route for
engineering reasons: a design planned on its own terms is not shaped by the
structure of the existing code, and we can maintain it because we planned it.
It was not a legal precaution. MACS3 is released under the BSD 3-Clause
license, which permits reading, using and modifying its source.

**Consultation of MACS3's source.** Byte-identical output depends on
details that the published descriptions and the output files do not settle.
For those we read, and in places instrumented, MACS3 v3.0.3. They include how
it breaks ties between summit positions and the 32-bit arithmetic of its score
tables. For v1.1 we also read MACS3 v3.1.0 for two details: the arithmetic by
which it scales a matched control, and how it divides a peak into pieces
before taking the summit from the middle one. For streamed single-end input
we read MACS3 v3.0.3's single-end track (`FixWidthTrack`), its single-end
pileup, its single-end scaling in `PeakDetect`, and its BED and BAM parsers.
For streamed BEDPE and fragment files with a control, and for the summit rule
of each input format, we read the window pileups of v3.0.3 and v3.1.0
(`Pileup`, `PileupV2`, `PairedEndTrack`), the pairing and summit code of
`CallPeakUnit`, and the q-value table it fills.

Wherever a part of RapidMACS reproduces the behaviour of a particular MACS3
routine, a comment in our source names that routine. These are the routines
named:

| MACS3 module | Named in RapidMACS comments | RapidMACS files |
|---|---|---|
| `Signal/CallPeakUnit` | `CallerFromAlignments`, `__cal_pvalue_qvalue_table`, `__chrom_pair_treat_ctrl`, `__write_bedGraph_for_a_chromosome`, `__close_peak_with_subpeaks`, `__close_peak_wo_subpeaks`, `apply_multiple_cutoffs`, `get_pscore` | `include/rapidmacs/bdgpeakcall.h`, `include/rapidmacs/macs3_frag_workspace.h`, `include/rapidmacs/macs3_pos_array.h`, `include/rapidmacs/peak_io.h`, `src/bam_stream_peaks.cc`, `src/bdgpeakcall.cc`, `src/macs3_frag_sweep.cc`, `src/macs3_frag_workspace.cc`, `src/peak_io.cc` |
| `Signal/PeakDetect` | `__call_peaks_wo_control`, `__call_peaks_w_control`, the control-scaling arithmetic of `PeakDetect` | `include/rapidmacs/peak_io.h`, `src/bam_stream_peaks.cc`, `src/macs3_control_scales.h`, `src/macs3_frag_workspace.cc` |
| `Signal/FixWidthTrack` | `FWTrack.pileup_a_chromosome`, `FWTrack.pileup_a_chromosome_c`, `FWTrack.filter_dup` | `src/macs3_bed_callpeak.cc`, `src/se_stream.cc` |
| `Signal/PairedEndTrack` | `PETrackI.finalize`, `pileup_a_chromosome`, `pileup_a_chromosome_c`, `PETrackII`, `filter_dup` | `include/rapidmacs/peak_io.h`, `src/macs3_bed_callpeak.cc`, `src/macs3_frag_sweep.cc`, `src/macs3_frag_workspace.cc`, `src/peak_io.cc` |
| `Signal/Pileup`, `Signal/PileupV2` | `quick_pileup`, `se_all_in_one_pileup`, `se_all_in_one_pileup_max3`, `fix_coordinates`, `over_two_pv_array`, `pileup_PV`, `pileup_from_LRC_centers_as_list`, `_pileup_sorted_weighted_as_list` | `include/rapidmacs/macs3_frag_workspace.h`, `include/rapidmacs/macs3_pos_array.h`, `src/bam_stream_peaks.cc`, `src/macs3_bed_callpeak.cc`, `src/macs3_frag_peak_pipeline.cc`, `src/macs3_frag_workspace.cc`, `src/macs3_pos_array.cc`, `src/peak_io.cc`, `src/se_stream.cc` |
| `Signal/SignalProcessing` | `maxima`, `enforce_peakyness`, `hard_clip` | `src/bdgpeakcall.cc` |
| `Signal/BedGraph` | `bedGraphTrackI.call_peaks`, `bedGraphTrackI.add_loc`, `make_ScoreTrackII_for_macs` | `include/rapidmacs/bdgpeakcall.h`, `include/rapidmacs/peak_io.h`, `src/bdgpeakcall.cc`, `src/peak_io.cc` |
| `IO/PeakIO` | `filter_fc` | `include/rapidmacs/macs3_frag_peak_pipeline.h` |
| `IO/Parser` | `bampe_pe_binary_parse`, `BAMPEParser`, `BEDPEParser`, `bam_fw_binary_parse`, `BAMParser.tsize`, `build_fwtrack` | `cli/rapidmacs.cc`, `src/fragment_input.cc`, `src/se_stream.cc` |

## License

RapidMACS is distributed under the **MIT** license — see [LICENSE](LICENSE).

How RapidMACS relates to MACS3, and where we consulted MACS3's source, is set
out in [Relationship to MACS3](#relationship-to-macs3) above.

MACS was originally developed in X. Shirley Liu's group and has been maintained
and extended since by Tao Liu and the MACS3 contributors. This project would not
have been possible without that work, or without its release under a permissive
open-source license: being able to read and run the reference implementation is
what made byte-level parity achievable.
