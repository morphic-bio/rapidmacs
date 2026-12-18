# `rapidmacs` command-line reference

`rapidmacs` replaces `macs3 callpeak` for narrow peak calling. It reads
fragments, BAMPE, BEDPE, or single-end BED or BAM and writes narrowPeak and summit
files byte-identical to those of MACS2 2.2.9.1 and MACS3 v3.0.3 by default, and to
those of MACS3 v3.1.0 with `--macs3` (the README's section on byte identity says
which version each mode reproduces on each input).

`rapidmacs --help` prints the full flag list. This page explains what the
flags mean and which ones you actually need. `rapidmacs --version` prints
`rapidmacs` and the version.

## `rapidmacs callpeak`: the command line of MACS

With `callpeak` as its first word, `rapidmacs` takes the command line of
`macs2 callpeak` and `macs3 callpeak` as it is, so a pipeline that runs
`macs2 callpeak ...` can run RapidMACS in its place:

```sh
rapidmacs callpeak -t tags.tagAlign.gz -f BED -n out/rep1 -g hs -p 0.01 \
  --shift -75 --extsize 150 --nomodel -B --SPMR --keep-dup all --call-summits
```

After the word, the defaults and the output are MACS's, on every input format:

- `-f AUTO` is the default: a BAM file or a BED file, told apart by content, and
  never a paired format, as in MACS. Standard input needs `-f`.
- The files are `OUTDIR/NAME_peaks.narrowPeak` and `OUTDIR/NAME_summits.bed`,
  and with `-B` `OUTDIR/NAME_treat_pileup.bdg` and `OUTDIR/NAME_control_lambda.bdg`.
  `NAME` is `NA` without `-n`, `OUTDIR` the working directory without
  `--outdir`; `OUTDIR` is created with its parents. `NAME` is used as given, so
  `-n out/rep1` writes `out/rep1_peaks.narrowPeak` and names the peaks
  `out/rep1_peak_1`, as MACS does.
- A fragment file without `-q` or `-p` is called at a q-value of 0.05, MACS3's
  default (without the word it is `-p 1e-5`).
- Single-end calls write no `*_chromap_macs_bed_summary.tsv` unless
  `--macs-bed-summary PATH` asks for it.

`NAME_peaks.xls` and the model script are not written. The options of this page
are accepted after the word too, `--macs3` among them.

`rapidmacs callpeak -h` prints this list. Every option of `macs2 callpeak`
2.2.9.1 and `macs3 callpeak` 3.1.0 is in one of three classes:

| Options of MACS | Behaviour of RapidMACS |
|---|---|
| `-t`, `-c`, `-f {AUTO,BAM,BED,BAMPE,BEDPE,FRAG}`, `-g`, `--keep-dup N` or `all`, `--barcodes`, `--outdir`, `-n`, `-B`, `--SPMR`, `--nomodel`, `--shift`, `--extsize`, `-q`, `-p`, `--scale-to`, `--to-large`, `--nolambda`, `--slocal`, `--llocal`, `--max-gap`, `--min-length`, `--call-summits`, `--fe-cutoff`, `--threads`; `-s` on single-end input; `--max-count` on fragment files | Supported, with MACS's meaning. `--threads N` is `--peak-caller-threads N`; the output does not depend on it |
| `--verbose`, `--tempdir`, `--buffer-size`, `--process-backend`; `--seed`; `--bw`, `--d-min`, `-m`/`--mfold`, `--fix-bimodal` on paired-end input or with `--nomodel`; `-s` on paired-end input; `--max-count` on input other than fragment files | Accepted, no effect: they do not change what MACS writes on such a call either. The run names each one that could be mistaken for a setting (`--seed`, the options of the model, `-s`, `--max-count`) |
| `--broad`, `--broad-cutoff`, `--keep-dup auto` (except on fragment files, where MACS3 reads every value as `all`), `--down-sample`, `--ratio`, `--trackline`, `--cutoff-analysis`, `-f SAM`, `ELAND`, `ELANDMULTI`, `ELANDEXPORT` or `BOWTIE`; single-end input without `--nomodel`; the other subcommands (`bdgcmp`, `bdgpeakcall`, `pileup`, ...) | Not implemented: one line on stderr and exit code 2, no output file. With or without the word `callpeak` |

Several files after one `-t` or `-c` are read as MACS reads them where the
format takes several files: BAMPE, and BEDPE as plain or bgzip-compressed text.
The fragment length is then the mean over all the treatment files, which gives
MACS's output for the merged file; `--reproducible-multifile` takes it from the
last file, as MACS does, and the run says which was used.

## Choosing an invocation

There are two output surfaces, and which flags apply depends on which you use.

| You have | Use | Outputs |
|---|---|---|
| A fragments TSV (10x / Cell Ranger ARC / Chromap) | `-f FRAG` with `-n` and `--outdir`, or with `--macs3-frag-narrowpeak` / `--macs3-frag-summits` | `<outdir>/<name>_peaks.narrowPeak` and `<name>_summits.bed`, as MACS3 names them, or narrowPeak + summits at the paths you name |
| A coordinate-sorted paired-end BAM | `--preset chip` or `--preset cutrun` with `--out-prefix` | `<prefix>.narrowPeak` and companions |
| A BEDPE file | `-f BEDPE` with `--out-prefix` | `<prefix>.narrowPeak` and companions |
| Single-end reads as coordinate-sorted BED or BAM | `-f BED` or `-f BAM` with `-t`, optionally `-c`, `-n` and `--outdir` | `<outdir>/<name>_peaks.narrowPeak` and `<name>_summits.bed`, as MACS3 names them |
| A single-end BED tag file from a Signac workflow | `--macs-profile signac-atac` with `--macs-bed-*` | narrowPeak + summits at the paths you name |

## Presets

`--preset NAME` applies a group of MACS3-equivalent defaults and then keeps
parsing, so **any explicit flag placed after it wins**. Put `--preset` first.

| Preset | Sets | Requires |
|---|---|---|
| `shiftTAG` | `--bdgpeakcall-cutoff 2` (= `-p 0.01`), matching `macs3 callpeak --nomodel --extsize 150 --shift -75 --keep-dup all --call-summits -g hs` | — |
| `chip` | BAMPE input, `-q 0.05`, MACS3's dynamic paired-end peak geometry | `-c` |
| `cutrun` | as `chip` | control optional |

## Input

| Flag | Meaning |
|---|---|
| `-t`, `--treatment`, `-i`, `--input` | Required treatment input. For BAMPE peak calls, supply one or more coordinate-sorted BAMs. |
| `-c`, `--control` | Matched input or IgG control. Required by `--preset chip`. For BAMPE peak calls, supply one or more coordinate-sorted BAMs. |
| `--bam-treatment-mean {pooled,macs3-last}` | BAMPE peak calls. The default `pooled` divides total treatment fragment bases by total treatment fragments before duplicate capping. `macs3-last` uses the pre-cap mean of the final treatment path in command-line order. |
| `--reproducible-multifile` | Several BAMPE files: the same as `--bam-treatment-mean macs3-last`. MACS2 and MACS3 take the fragment length from the last treatment file, so this reproduces their output for the same files in the same order. Without it the output equals theirs for the merged file and does not depend on the order. |
| `-f`, `--format {FRAG,BAMPE,BEDPE,BED,BAM,AUTO}` | Input format. Default `FRAG`; after the word `callpeak`, `AUTO` (BAM or BED by content). MACS's other formats (`SAM`, `ELAND`, `ELANDMULTI`, `ELANDEXPORT`, `BOWTIE`) are refused. |
| `-n`, `--name NAME` | Peaks are named `<NAME>_peak_<i>`. Defaults to `NA`, as MACS3 does. |
| `--keep-dup {all,N}` | Keep all duplicate coordinates, or at most `N`. Default `1`. BAMPE/BEDPE/BED only — FRAG counts are already collapsed, so FRAG always keeps all and a non-`all` value warns and is overridden. `--keep-dup auto` is refused on the other formats. |
| `-s`, `--tsize N` | Single-end input: the tag size, in place of the mean length of the first ten tags of the file. As in MACS it is the default of `--max-gap` and nothing else. No effect on paired-end input, where MACS takes the fragment length; the run says so. |

`-f FRAG` auto-detects two schemas and reads the duplicate count from the
right column:

- five-column barcoded: `chrom, start, end, barcode, count` (column 5)
- seven-column Chromap bulk: `chrom, start, end, N, mapq, strand, count` (column 7)

Three- and four-column inputs are accepted with an implied count of 1. Plain or
gzipped. Parsing is strict: a missing or non-numeric field, a negative start,
`end <= start`, `count < 1`, or a line over 65535 bytes is an error reported as
`path:line:reason`. Lines starting with `#` and blank lines are skipped.

## Thresholds and peak geometry

| Flag | Default | Meaning |
|---|---|---|
| `-q`, `--qvalue Q` | 0.05 in `chip`/`cutrun` | q-value cutoff |
| `-p`, `--pvalue P` | — | p-value cutoff; mutually exclusive with `-q` |
| `-g`, `--gsize {hs,mm,ce,dm,N}` | `hs` | effective genome size; `N` may be written as `2700000000` or `2.7e9`. The names stand for MACS2's sizes by default (`hs` 2.7e9, `mm` 1.87e9, `ce` 9e7, `dm` 1.2e8) and for MACS3's with `--macs3` and on fragment files (2913022398, 2652783500, 100286401, 142573017). Each run reports the size it used |
| `--bdgpeakcall-cutoff X` | 5 | `-log10` score cutoff on the FRAG path |
| `--macs3-frag-pvalue P` | 1e-5 | sets the cutoff from a raw p-value |
| `--macs3-frag-qvalue Q` | — | q-value form; mutually exclusive with an explicit p-value |
| `--bdgpeakcall-min-len N` | as `--min-length` | minimum peak length; the same setting as `--min-length`. For `--bdgpeakcall-input` alone the default is 200, MACS3 `bdgpeakcall -l` |
| `--bdgpeakcall-max-gap N` | as `--max-gap` | maximum gap to link; the same setting as `--max-gap`. For `--bdgpeakcall-input` alone the default is 30, MACS3 `bdgpeakcall -g` |
| `--slocal N`, `--frag-lambda-slocal N` | 1000 | small local background window, used with a control; 0 = none |
| `--llocal N`, `--frag-lambda-llocal N` | 10000 | large local background window; 0 = none, with a control and `--llocal` only |
| `--scale-to {small,large}` | `small` | treatment/control depth target |
| `--to-large` | — | alias for `--scale-to large` |
| `--nolambda` | off | genome-wide background only; skips local-window work |
| `--macs2`, `--macs-version 3.0.3`, `--macs-version 2.2.9.1` | the default | the output of MACS2 2.2.9.1 and MACS3 3.0.3: their subpeaks with `--call-summits`, and MACS2's sizes for `-g hs`, `mm`, `ce` and `dm`. Fragment files, which MACS2 does not read, follow MACS3 3.0.3 without a control (its summits and its `-g` sizes) and MACS3 3.1.0 with one. The three spellings are the same mode |
| `--macs3`, `--macs-version 3.1.0` | off | the output of MACS3 3.1.0: its `-g` sizes, its fragment-file summits, and with `--call-summits` its subpeaks, with the smoothed slope computed with integer weights (see `--exact-rounding`). From 1.2.0 to 1.2.6 this mode was the default. Naming both modes in one command is refused |
| `--call-summits` | off | the smoothed-signal subpeak algorithm of the version chosen: MACS2 and MACS3 through 3.0.4 by default, MACS3 3.1.0 with `--macs3`. A summit whose smoothed slope is exactly 0 is kept by the first set of rules and dropped by the second ([methodology](methodology.md), section 8.1); emits `1a`, `1b`, … names |
| `--macs3-legacy-summits` | off | with `--call-summits`: the smoothed slope in floating point as MACS3 3.1.0 computes it on OpenBLAS 0.3.34 with the Haswell kernels, the library in NumPy 2.5.5's package: the coefficients `numpy.linalg.pinv` returns there, which RapidMACS carries for smoothing windows up to 1001 bp, and that kernel's order of additions. RapidMACS then writes the files of MACS3 3.1.0 run on that library, byte for byte; on other kernels MACS3 itself writes other files ([methodology](methodology.md), section 8.1). A wider window is refused. Implies `--macs3`; refused with `--macs2` |
| `--macs2-legacy-summits` | off | with `--call-summits` in the default mode: MACS2's rules with the smoothed slope in floating point as MACS2 2.2.9.1 and MACS3 3.0.3 compute it on OpenBLAS 0.3.34 with the Haswell kernels. They compute it by the statements of 3.1.0, and NumPy 1.26.4 returns there the coefficients that `--macs3-legacy-summits` carries. RapidMACS then writes the files of MACS2 run on that library, byte for byte, also at summits where the exact slope is 0 and MACS2's value is a rounding error. Without the option the slope is exact and such a summit can differ from MACS2's ([methodology](methodology.md), section 8.1). A window above 1001 bp is refused. Refused with `--macs3` |
| `--exact-rounding` | off | with `--call-summits`, in either mode: the smoothed slope as an exact sum on every smoothing window and pileup (from 1.3.1). Without it the products of the integer weights and the pileup are added in one running sum in double precision, which is exact on a pileup of whole numbers and on a scaled pileup (a treatment scaled down to a smaller control) with a window of ordinary width, and not with a window of thousands of bases (`--min-length`) over a scaled pileup: there a slope of exactly 0 can come out as a rounding error. Where the running sum is exact the output is the same with and without the option. Refused with `--macs3-legacy-summits` and `--macs2-legacy-summits`, which compute the slope in floating point |
| `--fe-cutoff X` | 1.0 | lowest fold enrichment of a reported peak, as in MACS: peaks whose summit has a lower one are left out, and the others are numbered in order. Every MACS-style peak call (not the binned caller of `--out-prefix` on a fragment file) |
| `--min-length N`, `--max-gap N` | the fragment length | minimum peak length and largest gap to join, by MACS's names; 0 leaves the default. The same settings as `--bdgpeakcall-min-len` and `--bdgpeakcall-max-gap`, for every input format. The default of both is MACS's: the mean fragment length without its fraction. On BAMPE and BEDPE it is the mean over the treatment's fragments. On a fragment file it is the mean over the rows of the file, whatever their counts and before any selection by barcode, and the run prints it. Through 1.2.6 fragment files defaulted to 200 and 30; `--min-length 200 --max-gap 30` gives that. Single-end defaults: `--extsize` and the tag length |

## Output

| Flag | Meaning |
|---|---|
| `-B`, `--bdg` | Write the scaled treatment and control lambda as `NAME_treat_pileup.bdg` and `NAME_control_lambda.bdg`. |
| `--SPMR` | With `-B`: both tracks as signal per million reads. Each value is divided by the depth that both tracks were scaled to, in millions of fragments or tags. The default mode writes MACS2's values and `--macs3` writes MACS3's, which differ in the last digit ([Byte identity](../README.md#byte-identity)). Peak and summit files do not change. Without `-B` it has no effect, as in MACS, and the run says so. |
| `--out-prefix PATH` | Writes `<PATH>.narrowPeak` and companions. The BAMPE/BEDPE surface. |
| `--macs3-frag-narrowpeak PATH` | narrowPeak output on the FRAG path. |
| `--macs3-frag-summits PATH` | Summits BED5 on the FRAG path, one row per summit. |

On a fragment file, BAMPE or BEDPE, `-n NAME` or `--outdir DIR` without any
output option asks for the peak call and writes `DIR/NAME_peaks.narrowPeak` and
`DIR/NAME_summits.bed`, as MACS3 does (`NA` without `-n`, the working directory
without `--outdir`). `--out-prefix` and explicit paths name other files. Without
the word `callpeak`, a `NAME` with a directory in it is not a path: its `/`
becomes `_` in the file name.

With `-B -n NAME --outdir DIR`, DIR holds the default peak files and both
bedGraphs. The default filename stem without `-n` is `macs_bed` for single-end
calls and `NA` for paired or fragment calls. An explicit peak filename or
`--out-prefix` determines the directory and stem, including when it points
to the current directory. For example, `results/sample_peaks.narrowPeak` and
`results/sample.narrowPeak` both produce `results/sample_control_lambda.bdg`.
When only a paired-end summit path is given, it supplies the stem.

`-B` uses the shared narrow-peak scorer for FRAG, BAMPE, BEDPE, BED and BAM.
Without a control the background comes from the treatment. Each chromosome is
written through its last shared scoring coordinate. Treatment and background
runs merge independently when their levels differ from the start of the run by
at most 0.00001. Values print with five decimal places.

Known differences from the tracks of MACS3 3.1.0:

- Fragment files whose windows reach below position 0: MACS3 writes negative
  coordinates. RapidMACS starts at 0, and the tracks are equal where MACS3's are
  clipped to position 0.
- One-base BEDPE fragments with a control: MACS3's treatment track can end before
  the fragments. RapidMACS writes them.
- Fragment files with more than about 8.4 million fragments, counted with their
  weights, within the large window of one position: MACS3's local background is
  too low there ([issue 834](https://github.com/macs3-project/MACS/issues/834)).
  RapidMACS's is exact.

With `-B`, a call stops before it opens any output if an output file is also an
input, or if two outputs are the same file, whether by name, symbolic link or
hard link. The input is recognised however it is named, also as redirected
standard input. The tracks are written beside their destinations, as
`.rapidmacs-PID-N.tmp`, and renamed over them after the peak files are written,
so a call that fails leaves the earlier tracks as they were; if one cannot be
replaced, the other is put back. A destination that is not a regular file is
refused. The library applies the same rules to the files its readers opened.

Unsorted BEDPE and FRAG require sorting before a `-B` call. Unsorted single-end
BED and BAM files are sorted in memory, with `-B` too. The existing announced
BAMPE fallback and single-end reader retries still apply. RapidMACS rejects
`-B` with barcode groups, Signac projection or profile options,
`--macs-bed-load-sort`, and the separate diagnostic bedGraph options. For treatment-only FRAG use `-n` and `--outdir` or explicit MACS3 peak
paths. Its `--out-prefix` selects the historical binned caller.

## Performance

| Flag | Default | Meaning |
|---|---|---|
| `--peak-caller-threads N`, `--threads N` | 1 | Process chromosomes concurrently. The published scaling is 3.5–8.0× from 1 to 24 threads, bounded by the ~24 large human chromosomes and by input reading. A BGZF fragments file (what bgzip and Cell Ranger write) is inflated and parsed on these threads too; a plain-text or single-stream gzip file is read serially. |
| `--profile-stages PATH` | — | Per-stage timing TSV (wall, user, sys, RSS, rows, bytes). |

Threading is over chromosomes, so more threads than large chromosomes buys
nothing. Input scales when it is made of independently inflatable BGZF blocks: a
BAM, or a BGZF fragments file (`bgzip`, Cell Ranger; check with `file`, which
reports "Blocked GNU Zip Format"). A plain gzip file is one deflate stream that
must be inflated serially, so re-compress it with `bgzip` to use several threads.

## Parity controls

| Flag | Default | Meaning |
|---|---|---|
| `--macs3-frag-summit-parity` | on; off with `--macs3` | Fragment files without a control: summits as MACS3 3.0.4 and earlier place them, instead of 3.0.5 and later. `--no-macs3-frag-summit-parity` selects the later rule. No effect on other input, where RapidMACS says so: MACS3 3.0.3 and 3.1.0 agree on BAMPE, BEDPE and single-end summits, fragment files with a control always follow 3.1.0, and with `--call-summits` the mode alone decides. Intervals and bedGraphs are unaffected; signal and scores are those of the summit. On by default through 1.1.4 and from 1.3.0, off in 1.2.0 to 1.2.6. |
| `--frag-pileup-macs3-uint8-counts` | — | Coerce fragment weights through uint8 as MACS3's PETrackII does. Recommended when comparing against `macs3 pileup`. |
| `--frag-pileup-max-count N`, `--max-count N` | 0 | Cap the count column like MACS3 `--max-count` for FRAG pileups, background totals, and summit endpoints, including the MACS3 peak pipeline and diagnostic bedGraphs. |

The published paper's fragment-file summits are those of MACS3 3.0.3, which the
default mode writes.

## Single-end input

`-t FILE -f BED` (or `-f BAM`) with `--nomodel --extsize N` calls peaks on
single-end reads as `macs3 callpeak` does. Add `-c FILE` for a matched
control. One file per role. Coordinate-sorted files are streamed. An unsorted
BAM or BED file, treatment or control, is read a second time and sorted in
memory, and the run says so; unsorted standard input is refused. The tag size,
which is the default of `--max-gap`, is the mean length of the first ten tags
of the file as it is given, in MACS too, so a file in another order can give
another tag size and other peaks; `-s N` or `--max-gap N` fixes it.

| Flag | Meaning |
|---|---|
| `-t FILE`, `-c FILE` | Treatment and control (`-` reads the treatment from stdin) |
| `-f BED`, `-f BAM` | Single-end format; BED may be gzip- or BGZF-compressed. After `callpeak`, `-f AUTO` (the default there) chooses between the two |
| `-s N`, `--tsize N` | Tag size, the default of `--max-gap`; without it, the mean length of the first ten tags |
| `--nomodel`, `--extsize N`, `--shift N` | Required fixed extension, and the 5' shift of the treatment |
| `-g hs` or `--effective-genome-size N` | Effective genome size |
| `-q`, `-p`, `--keep-dup N` or `all` | As in MACS3 (`--keep-dup auto` is not implemented) |
| `--slocal N`, `--llocal N` | Control background windows (default 1000 and 10000); without a control only `--llocal` is used |
| `--scale-to small` or `large`, `--nolambda`, `--call-summits`, `--fe-cutoff X` | As in MACS3 |
| `--peak-caller-threads N`, `--threads N` | Readers for an uncompressed BED or a BAM, indexed or not, and the scoring threads |
| `--macs-bed-load-sort` | Use the older single-end path, which collects and sorts every tag (diagnostic) |

The Signac profile, fragment projection (`--input-fragments`) and the
single-end bedGraph outputs (`--macs-bed-treat-bdg`, `--macs-bed-lambda-bdg`,
`--macs-bed-ppois-bdg`) still use the older path. That path runs one thread,
takes no control and reads only BED; RapidMACS says so when a flag you gave
has no effect there.

## Single-end BED compatibility

For workflows built around Signac's BED input:

| Flag | Meaning |
|---|---|
| `--macs-profile signac-atac` | Resolves BED, `--nomodel`, `--extsize 200`, `--shift -100`, `-g 2700000000`, `-q 0.05`, `--llocal 10000` |
| `--macs-bed-input PATH` | Existing BED tag input |
| `--macs-input-format BED` | Required on this path |
| `--macs-bed-peaks-out PATH` | narrowPeak output |
| `--macs-bed-summits-out PATH` | Summits output |
| `--macs-bed-summary PATH` | Resolved parameters and projection statistics |
| `--nomodel`, `--extsize N`, `--shift N`, `--llocal N` | Individual overrides |
| `--effective-genome-size N` | `-g` on this path |

Single-end input requires `--nomodel`: MACS3's fragment-size model building is
not implemented.

To project a fragments file into BED first:

| Flag | Meaning |
|---|---|
| `--input-fragments PATH` | Fragments to project |
| `--barcodes PATH` | FRAG peak calls: keep only the fragments of the barcodes listed in PATH (MACS3's `--barcodes`); treatment and control |
| `--cells PATH` | Barcode allow-list of the BED projection (`--input-fragments`); on `-f FRAG` peak calls, an alias of `--barcodes` |
| `--barcode-group-tsv PATH` | Barcode-to-group table for per-group projection |
| `--group-column NAME` | Group column when the table has a header |
| `--macs-bed-out PATH` | Single-sample BED output |
| `--macs-bed-out-dir DIR` | Per-group BED output directory |

## Diagnostics

These write intermediate tracks. They are for inspection and comparison
against MACS3's own subcommands, not part of normal peak calling.

| Flag | Corresponds to |
|---|---|
| `--pileup-bdg PATH` | Binned Tn5-extended *cut* pileup. Differs from `macs3 pileup -f FRAG`. |
| `--frag-span-pileup-bdg PATH` | Fragment-span pileup. Matches `macs3 pileup -f FRAG` when `--frag-pileup-macs3-uint8-counts` is set. |
| `--frag-lambda-bdg PATH` | MACS3 `control_lambda` |
| `--frag-score-ppois-bdg PATH` | `macs3 bdgcmp -m ppois` |
| `--frag-score-fe-bdg PATH` | `macs3 bdgcmp -m FE` |
| `--frag-score-pseudocount X` | `macs3 bdgcmp -p` |
| `--bdgpeakcall-input PATH` / `--bdgpeakcall-output PATH` | `macs3 bdgpeakcall` on an existing score track |

## Exit status

`0` on success. Non-zero on a usage error, a missing or malformed input, or an
I/O failure. Parse errors name the offending file and line.
