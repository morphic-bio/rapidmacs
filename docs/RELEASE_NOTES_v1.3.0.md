# RapidMACS v1.3.0

This release changes which MACS the output follows by default, and names the
two choices. By default the peak and summit files are again those of MACS2
2.2.9.1 and MACS3 v3.0.3, as in v1.1.4 and earlier. `--macs3` gives those of
MACS3 v3.1.0, which was the default of v1.2.0 to v1.2.6.

Two computations change on input that v1.2.6 read, both with `--call-summits`
and both at summits whose smoothed slope is exactly 0
([below](#summits-where-the-smoothed-slope-is-exactly-0)). With `--macs3` such a
summit is now dropped, as the rule of MACS3 v3.0.5 and later drops it. In the
default mode the slope is now computed exactly, which places such a summit where
MACS2 places it when its own rounding error rounds to 0; v1.2.6 with `--macs2`
placed some of them one base away. Otherwise each mode writes what v1.2.6 wrote
under its old flags:

| Input | Default = v1.2.6 with | `--macs3` = v1.2.6 with |
|---|---|---|
| BAMPE, BEDPE, single-end BED or BAM | `--macs2` | no flag |
| Fragment file without a control | `--macs3-frag-summit-parity` | no flag |
| Fragment file with a control | no flag | no flag |

The README's section [Byte identity](../README.md#byte-identity) says which
MACS version each mode reproduces on each input, and where no option gives
MACS's file.

## Coming from v1.2.0 to v1.2.6

To keep the output of a v1.2.x command, add `--macs3`. Commands that already
pass `--macs2` or `--macs3-frag-summit-parity` write what they wrote before.
The exception is `--call-summits`. No option of v1.3.0 keeps the summits of
zero slope together with the other subpeak rules of MACS3 v3.1.0, as v1.2.0 to
v1.2.6 did by default. With `--macs2`, a summit of zero slope can lie one base
from where v1.2.x placed it. `--macs3-legacy-summits` now writes the subpeaks
of MACS3 v3.1.0 itself (below), not those it wrote in v1.2.x.

A command with no mode flag writes different files in v1.3.0 in four cases:

- **`-g hs`, `mm`, `ce` or `dm` on BAMPE, BEDPE, BED or BAM.** The names now
  stand for MACS2's sizes (2.7e9, 1.87e9, 9e7, 1.2e8) where they stood for
  MACS3's (2,913,022,398, 2,652,783,500, 100,286,401, 142,573,017). A size given
  as a number is used as given in both modes.
- **`--call-summits`.** The subpeaks are those of MACS2 and MACS3 v3.0.3, where
  they were those of MACS3 v3.1.0 with the summits of zero slope kept. The subpeak
  code of MACS2 and MACS3 through v3.0.4 has five errors that MACS3 corrected in
  v3.0.5
  ([methodology](methodology.md), section 8.1). Byte identity with those
  versions includes them, so the default reproduces them; `--macs3` writes the
  corrected subpeaks.
- **A fragment file without a control.** A summit on a plateau of tied pileup is
  placed as MACS3 v3.0.3 places it. On the two PBMC test files this moves about
  2% of the summits, by a median of 3 bp. Intervals do not change.
- **A fragment file without `--min-length` and `--max-gap`,** in both modes. The
  two default to the mean fragment length of the file, as in MACS3, where they
  were 200 and 30. A command that gives both values (or
  `--bdgpeakcall-min-len` and `--bdgpeakcall-max-gap`) writes what it wrote;
  `--min-length 200 --max-gap 30` keeps the old output of one that gave neither.

Without `--call-summits` and with the genome size given as a number, BAMPE,
BEDPE and single-end output is the same in v1.2.6 and v1.3.0, and in both modes.

Each run reports its mode and its effective genome size on stderr.

## Options

- `--macs2`, `--macs-version 3.0.3` and `--macs-version 2.2.9.1` name the
  default mode. They are aliases.
- `--macs3` and `--macs-version 3.1.0` name the other. A command that names
  both modes is refused.
- `--macs2` no longer refuses fragment files. MACS2 does not read them, so the
  default mode follows MACS3 v3.0.3 there and reads the names of `-g` as MACS3
  does.
- A fragment file with a control follows MACS3 v3.1.0 in both modes, with
  `--call-summits` too.
- `--macs3-legacy-summits` implies `--macs3`.
- `--reproducible-multifile`: with several BAMPE files per role, take the
  fragment length from the last treatment file, as MACS2 and MACS3 do. The
  output is then MACS's for the same files in the same order. The default is
  unchanged: the mean over all the files, which gives MACS's output for the
  merged file in any order. `--bam-treatment-mean macs3-last` is the older
  spelling and still works.
- `--SPMR`, new: with `-B`, both tracks give signal per million reads, as in
  MACS. Earlier releases refused the option.

## Summits where the smoothed slope is exactly 0

With `--call-summits`, MACS marks a maximum where the sign of the smoothed slope
falls. At a summit whose slope is exactly 0 the signs are `+ 0 -`, and two
neighbouring positions are marked. MACS2 and MACS3 through v3.0.4 keep such a
summit. The rule of MACS3 v3.0.5 and later drops both marks, and the summit is
not reported. MACS3 computes the slope with coefficients that carry rounding
errors, so a slope of exactly 0 can come out as a small number of either sign,
and the summit is then kept. Which of these summits MACS3 reports therefore
depends on the processor.

RapidMACS v1.2.0 to v1.2.6 computed the slope exactly and kept every such
summit. v1.3.0 separates the two things. Whether such a summit is reported is
the rule of the MACS version that the mode names: the default mode keeps it, as
MACS2 does, and `--macs3` drops it, as the rule of MACS3 v3.1.0 does. How the
slope is computed does not follow MACS: both modes compute it exactly, so the
default mode places every such summit at the same base on every machine, and
`--macs3` drops every one. `--macs3-legacy-summits` computes it in floating
point as MACS3 v3.1.0 does on one library, and writes that program's files
(next section but one).

Under MACS2's rules the first of the two marks is the summit. MACS computes the
slope in floating point, and at a slope of exactly 0 its result is a rounding
error. It rounds to 0 at most such summits, and MACS then places the summit
where the exact slope does; where it does not, its sign depends on the linear
algebra library and the processor, and a positive one places the summit one
base further. In every earlier release the mode that follows MACS2 (the default
through v1.1.4, `--macs2` in v1.2.0 to v1.2.6) computed the slope in floating
point with one running sum over the window, whose rounding error is several
times that of MACS's calculation and often came out positive. On two whole
libraries (the ArchR command on a PBMC sample, 683,342
summits, and the ENCODE ATAC-seq pipeline's command on GM12878, 256,600) v1.2.6
with `--macs2` did not write 44 and 58 of the summits of MACS2 2.2.9.1. The
default mode of v1.3.0 writes the narrowPeak and summit files of MACS3 v3.0.3
on both, byte for byte. MACS2 as installed on the test machine, where its
OpenBLAS selects the kernels of another processor than MACS3's does, differs
from those files in 3 and 18 summits; told to use the same kernels, it writes
the same file on the first command and differs in one summit on the second
([methodology](methodology.md), section 8.1).

On an input of 40 peaks with two symmetric summits each, MACS2, MACS3 v3.0.3 and
the default mode report all 80 summits. MACS3 v3.1.0 reports 55, 52 or 40,
depending on the processor. `--macs3` reports 40, one for each peak.

[`paper/macs3-1479c3c-summit-slope.patch`](../paper/macs3-1479c3c-summit-slope.patch)
computes the slope exactly in MACS3 (`main` at 1479c3c) and changes nothing
else. MACS3 then writes the same file with the kernels of four processors, and
`--macs3` is byte-identical to it on every input compared: 220 generated inputs
of three formats, the test fixtures, the ArchR and pycisTopic commands on
100,000 read pairs, and six commands on chr1 to chr3 of a PBMC multiome sample
(1,052,507 rows). Against MACS3 v3.1.0 as released, run on the same machine,
`--macs3` writes the same files on the fixtures and on the ArchR and pycisTopic
commands on 100,000 read pairs; on chr1 to chr3 it differs in 2 to 18 peaks of
each command (7 of 550,639 for the ArchR command), and the intervals are the
same.

## MACS2's files at summits of zero slope: `--macs2-legacy-summits`

The default mode computes the smoothed slope exactly. MACS2 2.2.9.1 and MACS3
v3.0.3 compute it in floating point, and where the exact slope is 0 their
result is a rounding error that depends on the linear algebra library and the
processor. On the two whole libraries below the default mode writes MACS2's
files byte for byte. It is not so on every input: of the 18 calls that ArchR
1.0.3 made on a 10x PBMC sample, 17 are MACS2's files and one differs in one
summit of 142,035; MACS2 itself writes that file one way with OpenBLAS's
Haswell kernels and the other way with the Sandybridge and Prescott kernels.

`--macs2-legacy-summits` computes the slope as MACS2 does on OpenBLAS 0.3.34
with the Haswell kernels (the coefficients and the order of additions described
in the next section; NumPy 1.26.4 returns the same coefficients there as NumPy
2.5.5), under MACS2's rules. With it all 18 calls are MACS2's files, and so are
the two whole libraries and the 80 summits of the test fixture. A smoothing
window above 1001 bp is refused, and so is the option together with `--macs3`.

## The files of MACS3 v3.1.0: `--macs3-legacy-summits`

Where the smoothed slope is exactly 0, the value MACS3 computes is a rounding
error, and under the rule of v3.0.5 and later it decides whether the summit is
written. `--macs3` computes the slope exactly and so differs from v3.1.0 at
such summits: in 9 of 561,577 and 49 of 164,800 peaks on two whole libraries
(the ArchR command on a PBMC sample, the ENCODE ATAC-seq pipeline's command on
GM12878).

`--macs3-legacy-summits` reproduces the rounding of one MACS3 installation:
v3.1.0 on OpenBLAS 0.3.34.237.2 with the Haswell kernels, the library in NumPy
2.5.5's package and the kernels it selects on the test machine. Two things make
up that rounding. MACS takes its smoothing coefficients from
`numpy.linalg.pinv`, which returns them with errors that depend on the library
and its kernels; RapidMACS carries the coefficients NumPy returns on that
library for smoothing windows up to 1001 bp. And the library's dot product adds
the products in a fixed order, which RapidMACS follows. With the option
RapidMACS writes the narrowPeak and summit files of that MACS3 on both
libraries, byte for byte (610,868 and 247,638 rows, at 1 and at 24 threads).

On other kernels MACS3 v3.1.0 itself writes other files: on the 80 summits of
the input above, 55 rows with the Haswell kernels, 40 with the Sandybridge
kernels and 52 with the Prescott kernels. The option writes the 55. A smoothing
window above 1001 bp (the minimum peak length: `--min-length`, or the fragment
length) is refused with a message; `--macs3` takes any window. In v1.2.0 to
v1.2.6 the option used the coefficients k / sum(k²) and one running sum, which
is the arithmetic of no MACS installation and differs from v3.1.0 in 48 and 86
peaks on the two libraries.

## The same summits from every build

Through v1.2.6 the mode that follows MACS2, and in v1.2.0 to v1.2.6 also
`--macs3-legacy-summits`, computed the smoothed slope in floating point with
one running sum. Where the slope is exactly 0 the result is a rounding error,
and its sign places the summit. A compiler may fuse a multiplication and an
addition into one instruction where the processor has one, which rounds once
instead of twice. Compilers do this by default on 64-bit ARM, and on x86-64
when given `-mfma` or `-march=native`. Such a build of an earlier release
places these summits one base from where the x86-64 release places them: 32 of
the 80 summits of the input above, and 23 of 561,577 and 29 of 164,800 peaks on
the two whole libraries. The releases tested, v1.0.1, v1.1.1 to v1.1.3, v1.2.0
and v1.2.6, have this.

In v1.3.0 the default mode and `--macs3` compute the slope exactly.
`--macs3-legacy-summits` fuses where the library it follows does, by naming the
operation, and nowhere else: v1.3.0 is compiled with `-ffp-contract=off`, which
the Makefile adds to every compile command, also when `CXXFLAGS` is overridden.
Builds for x86-64 with `-mfma`, with and without the flag, wrote the files of
the release build in all three settings on the 80 summits, and with
`--macs3-legacy-summits` on the two libraries. This was measured on x86-64; it
has not been run on ARM. `make test` compares the place of these summits with
files of MACS: in the default mode those of MACS3 v3.0.3, with
`--macs3-legacy-summits` those of MACS3 v3.1.0.

## Signal per million reads

With `-B --SPMR` each value of both tracks is divided by the depth of the
library that the tracks were scaled to, in millions of fragments or tags. Peak
and summit files do not change. MACS2 and MACS3 share this code but do not
write the same values: MACS2 is compiled with `-ffast-math`, and the build
tested (2.2.9.1 from pip, GCC 11.4, x86-64) multiplies by the single-precision
reciprocal of the depth where MACS3 divides. The values differ in the last
digit of some lines. The default mode writes MACS2's tracks and `--macs3`
writes MACS3's, which are the same in v3.0.3 and v3.1.0; on fragment files both
modes write MACS3's. The README's section
[Byte identity](../README.md#byte-identity) has the details.

## A control with no chromosome of the treatment

With `--nolambda`, a control that shares no chromosome with the treatment made
earlier releases write empty peak files and report success. The call is now
refused, as it already was without `--nolambda`, and as MACS refuses it.

## Unsorted single-end input

A single-end BAM file that is not coordinate-sorted was refused through v1.2.6,
and an unsorted BED file was refused with a control or with `-B` and otherwise
handed to the older single-end path. Both are now read a second time: the tags
are held in memory and sorted by chromosome and position, as MACS3 sorts them,
and the call goes on, for the treatment and the control, plain or
gzip-compressed, with `-B` and with several threads. The files written, `-B`
tracks included, are those of the sorted file, and the run says on stderr that
it sorted. This holds every tag in memory, 12 bytes each, which sorted input
never needs. Unsorted standard input cannot be read a second time and is still
refused.

One thing depends on the order of the file, in MACS as here: the tag size is
the mean length of the first ten tags as the file gives them, and it is the
default of `--max-gap`. A file whose reads differ in length can therefore give
other peaks in another order. `-s N` or `--max-gap N` fixes the value.

## The command line of MACS: `rapidmacs callpeak`

Tools that call peaks run `macs2 callpeak ...` and read the files MACS names.
Through v1.2.6 RapidMACS refused the word `callpeak`, wrote MACS's file names
on BAMPE and BEDPE only when each path was given, and did not know several of
MACS's options, so it reproduced the files of such a command only when someone
rewrote the command. From this release:

- `rapidmacs callpeak ...` takes the command line as it is. After the word the
  defaults are MACS's: `-f AUTO` (BAM or BED by content, never a paired
  format), `-q 0.05` on every format, `-n NA`, the working directory.
- Every input format writes `OUTDIR/NAME_peaks.narrowPeak` and
  `OUTDIR/NAME_summits.bed`, and with `-B` `OUTDIR/NAME_treat_pileup.bdg` and
  `OUTDIR/NAME_control_lambda.bdg`. `NAME` is used as given: `-n out/rep1`
  writes `out/rep1_peaks.narrowPeak` and names the peaks `out/rep1_peak_1`.
  `NAME_peaks.xls` is not written.
- `rapidmacs --version` prints `rapidmacs 1.3.0`, and `rapidmacs callpeak -h`
  the options of MACS with what is done with each. ArchR accepts a MACS2 only
  if that text holds `--shift SHIFT`.
- Every option of `macs2 callpeak` 2.2.9.1 and `macs3 callpeak` 3.1.0 is
  supported, accepted without effect, or refused in one line with exit code 2;
  [docs/cli.md](cli.md#rapidmacs-callpeak-the-command-line-of-macs) has the
  table. An option is accepted without effect only where MACS's own output does
  not depend on it. `--fe-cutoff`, `-s`/`--tsize`, `--max-count`, `--threads`
  and `-f AUTO` are new; `--broad` and `--broad-cutoff`, which earlier releases
  accepted and ignored on paired-end input and fragment files, are refused.
- Without the word, a command keeps its meaning. Three things change there
  too: the options above are known; `-n` or `--outdir` alone asks for the peak
  call on BAMPE and BEDPE as it does on fragment files; and single-end input
  without `--nomodel` is refused with exit code 2 before anything is printed.

The README's section
[In place of `macs2 callpeak` in a pipeline](../README.md#in-place-of-macs2-callpeak-in-a-pipeline)
says what a pipeline cannot get from RapidMACS: the `.xls` file, model
building, broad peaks and the other subcommands, `bdgcmp` among them.

## Library

The API's defaults do not change. The library has no modes; a caller sets the
fields that the command line sets for each mode ([docs/api.md](api.md)).
`Macs3FragPeakPipelineParams` and `Macs3BedCallPeakParams` gain two fields for
`--SPMR`, both false by default: `bedgraph_spmr`, and `bedgraph_spmr_macs2` for
MACS2's values. `Macs3BedCallPeakParams` also gains `tag_size` (MACS's `-s`; 0,
the default, takes the size from the file) and `fold_enrichment_cutoff` (MACS's
`--fe-cutoff`; 1.0 by default, as before). `include/rapidmacs/version.h` holds
the version that `--version` prints.

## Barcode selection on fragment files

`--barcodes PATH` (alias `--cells PATH` on `-f FRAG`) keeps the fragments of the listed
barcodes on a fragments-file peak call, treatment and control, in the single streaming
pass. The mean fragment length comes from the whole input, as in MACS3, and gives the
default minimum peak length and maximum gap. The README section "Selecting cells on a
fragments file" has the rules and the errors. Output was compared with MACS3 3.0.4 (default
mode) and 3.1.0 (`--macs3`), see the test `tests/run_frag_barcodes.sh`.

## MACS3's defaults and names on fragment files

A `macs3 callpeak -f FRAG` command that names its cutoff now carries over with its
own options (without `-q` or `-p` a fragment-file call here uses a p-value of 1e-5,
MACS3 a q-value of 0.05). Without
`--min-length` and `--max-gap`, the minimum peak length and the maximum gap are the
mean fragment length of the file, taken over its rows before any selection by
barcode, as MACS3 takes it; the run prints the value. `-n NAME` or `--outdir DIR`
without an output option asks for the peak call and writes
`DIR/NAME_peaks.narrowPeak` and `DIR/NAME_summits.bed`. MACS3's `--max-count` is
`--frag-pileup-max-count` here.

## Checked

- The first 24-thread run of each configuration and mode of the v1.2.6
  benchmark, 56 runs on its 28 configurations, was repeated with this release
  under the new flag names. All 56 wrote the narrowPeak and summit files of
  v1.2.6, byte for byte.
- `make test`, with new cases for fragment files in each mode, for unsorted
  single-end BAM and BED, for `--SPMR` and for `rapidmacs callpeak`
  (`tests/run_callpeak_cli.sh`).
- `rapidmacs callpeak` against MACS on 25 argument lists given to both word for
  word (MACS2 2.2.9.1, MACS3 v3.0.3 and v3.1.0; BEDPE, BAMPE, fragment files,
  single-end BED and BAM; with and without a control): the 104 files MACS wrote,
  bedGraphs included and `NAME_peaks.xls` left out, byte for byte. Where an
  option is accepted without effect, MACS's own files were the same with and
  without it.
- ArchR 1.0.3 with RapidMACS as its `pathToMacs2`, on a 10x Multiome PBMC sample
  (2,881 cells, 18 calls): ArchR's test of the program passes; 17 of the 18
  summit files are those of MACS2 2.2.9.1, byte for byte. The 18th has 142,034
  of MACS2's 142,035 summits. MACS2 writes that file too when its OpenBLAS uses
  the kernels of Sandybridge or Prescott, and the other with those of Haswell,
  as MACS3 v3.0.3 does on the test machine.
- The MACS2 task of the ENCODE ATAC-seq pipeline v2.2.3 with `macs2` being
  RapidMACS, on 49,794,722 tags in an unsorted gzip-compressed tagAlign file: the
  task's narrowPeak file (254,780 rows) and the four files it takes from `macs2`
  are those of MACS2 2.2.9.1, byte for byte. The pipeline's other tasks were not
  run; its signal-track task needs `macs2 bdgcmp`.
- `-B --SPMR`: both tracks, byte for byte, against MACS2 2.2.9.1 in the default
  mode and against MACS3 v3.1.0 with `--macs3`, on 45 calls of the five input
  formats with and without a control and on 333 small random libraries. On
  fragment files the default mode was compared with MACS3.
- The README's test command, from a clean clone at the tag, in each mode.
- The source built with `-mfma`, with and without `-ffp-contract=off`: without
  it the new test of the summits of zero slope fails, with it every test of
  `tests/run_macs2.sh` passes and the binary holds no fused instruction.

## Published figures

The figures of the revised manuscript were measured with this release, with
every program run in one container. The recipe of the image, the record of
every run and a script that repeats the runs are in `paper/` (see
`paper/README.md`). The figures in the README are older: its paired-end tables
were measured with v1.0.1 and its BEDPE table with v1.2.0. The checksums in the
README's test section are those of v1.3.0's default; the section also gives
those of `--macs3`.
