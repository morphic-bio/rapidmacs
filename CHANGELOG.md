# Changelog

## 1.3.1 (2026-12-18)

One new option. Without it every call writes what 1.3.0 wrote. See the
[v1.3.1 release notes](docs/RELEASE_NOTES_v1.3.1.md).

- `--exact-rounding` (with `--call-summits`, in either mode): the smoothed slope is an
  exact sum on every smoothing window and every pileup. 1.3.0 says that the default mode
  and `--macs3` compute the slope exactly. They add the products of the integer weights
  and the pileup in one running sum in double precision. That sum is exact on a pileup of
  whole numbers, and on a scaled pileup (a treatment scaled down to a smaller control)
  with an ordinary window. It is not exact with a smoothing window of thousands of bases
  over a scaled pileup, or with values that are very far apart. There a slope of exactly
  0 comes out as a rounding error of either sign: under MACS2's rules the summit can move
  by one base, and under those of MACS3 3.1.0 a summit that the rule drops can be kept.
  With the option the running sum is used only where it is exact, and elsewhere a sum
  that keeps what each addition rounds away and is rounded once at the end. Wherever the
  running sum is exact the output is the same with and without the option. The option is
  refused with `--macs2-legacy-summits` and `--macs3-legacy-summits`, which compute the
  slope in floating point.
- The README, `docs/cli.md`, `docs/methodology.md` and the help text state this limit
  where they said that the slope is computed exactly.
- `rapidmacs --version` prints `rapidmacs 1.3.1`.

## 1.3.0 (2026-12-15)

**The default changes.** By default the output is again that of MACS2 2.2.9.1 and
MACS3 3.0.3, as in 1.1.x and earlier; `--macs3` gives that of MACS3 3.1.0, the default
of 1.2.0 to 1.2.6. One computation changes on input that 1.2.6 read (`--macs3
--call-summits`, below); otherwise each mode writes
what 1.2.6 wrote under its old flags. See the [v1.3.0 release notes](docs/RELEASE_NOTES_v1.3.0.md) and the
README's section on byte identity.

| Input | New default = 1.2.6 with | `--macs3` = 1.2.6 with |
|---|---|---|
| BAMPE, BEDPE, BED, BAM | `--macs2` | no flag |
| Fragment file without a control | `--macs3-frag-summit-parity` | no flag |
| Fragment file with a control | no flag | no flag |

- `--barcodes PATH` selects fragments by barcode on `-f FRAG` peak calls, as MACS3's
  `--barcodes` does, and `--cells PATH` is its alias there (fixes issue #1: `--cells`
  on a FRAG peak call used to be read as the allow-list of the BED projection and the
  call wrote nothing and exited 0). The list applies to the treatment and the control,
  is matched during parsing in the single streaming pass, and the minimum peak length
  and maximum gap default to the mean fragment length of the whole input, as in MACS3.
  Invalid combinations, an unreadable or empty list and an empty selection stop with
  an error and no output.
- **Fragment files take MACS3's default peak length and gap.** A `-f FRAG` peak call
  that gives neither `--min-length` nor `--max-gap` (nor `--bdgpeakcall-min-len`,
  `--bdgpeakcall-max-gap`) uses the mean fragment length of the file for both, as
  MACS3 does: the mean over the rows of the file, whatever their counts and before
  any selection by barcode, without its fraction. Through 1.2.6 such a call used 200
  and 30, so it writes other peaks now; `--min-length 200 --max-gap 30` keeps the
  old output, and a call that gives both values is unchanged. The run prints the
  length it used. The `--bdgpeakcall-input` diagnostic keeps 200 and 30, the
  defaults of MACS3's `bdgpeakcall`.
- On `-f FRAG`, `-n NAME` or `--outdir DIR` without an output option asks for the
  peak call and writes `DIR/NAME_peaks.narrowPeak` and `DIR/NAME_summits.bed`,
  MACS3's names (`NA` without `-n`, the working directory without `--outdir`). Such
  a call used to print the usage text. A call that asks for no output now says so
  after the usage text.
- `--cells` on a call that is neither a FRAG peak call nor a projection is refused
  instead of being ignored.
- A fragments file that is gzip-compressed is read as such by its first bytes in the
  loader of the diagnostic and `--out-prefix` outputs, whatever its name.

- `--macs2`, `--macs-version 3.0.3` and `--macs-version 2.2.9.1` name the default mode;
  `--macs3` and `--macs-version 3.1.0` the other. Two modes in one command are refused.
- In the default mode `-g hs`, `mm`, `ce` and `dm` stand for MACS2's sizes, and for
  MACS3's on fragment files, which MACS2 does not read. With `--macs3` they stand for
  MACS3's. Each run reports its mode and effective genome size.
- `--macs2` no longer refuses fragment files. A fragment file with `--call-summits`
  gives the subpeaks of MACS3 3.0.3 by default. With a control it follows MACS3 3.1.0
  in both modes, with `--call-summits` too.
- `--macs3-legacy-summits` implies `--macs3`.
- New: `--macs2-legacy-summits`, for the default mode. With `--call-summits` it computes
  the smoothed slope in floating point as MACS2 2.2.9.1 and MACS3 3.0.3 do on OpenBLAS
  0.3.34 with the Haswell kernels, with the coefficients and the order of additions that
  `--macs3-legacy-summits` uses (NumPy 1.26.4 returns the same coefficients on that
  library), under MACS2's rules. The default mode computes the slope exactly, and where
  the exact slope is 0 MACS2's own result depends on its library and the processor. On
  the two whole libraries the default mode writes MACS2's files without the option. Of
  the 18 calls ArchR 1.0.3 made on a PBMC sample, the default mode writes MACS2's files
  in 17 and differs by one summit of 142,035 in one; with the option all 18 are MACS2's
  files byte for byte. Refused with `--macs3`; a smoothing window above 1001 bp is
  refused.
- `--macs3 --call-summits` drops a summit whose smoothed slope is exactly 0, as the rule
  of MACS3 3.0.5 and later does; 1.2.0 to 1.2.6 kept it. The slope is still computed
  exactly, so every such summit is dropped on every machine, where MACS3 keeps those
  that a rounding error hides. The default mode keeps these summits, as MACS2 does.
  `--macs3-legacy-summits` computes the slope in floating point as 3.1.0 does on one
  library (next entry).
  `paper/macs3-1479c3c-summit-slope.patch` is now the change of the slope alone.
- `--macs3-legacy-summits` writes the subpeaks of MACS3 3.1.0 as that program computes
  them on OpenBLAS 0.3.34.237.2 with the Haswell kernels, the library in NumPy 2.5.5's
  package. It uses the smoothing coefficients `numpy.linalg.pinv` returns there, carried
  for smoothing windows up to 1001 bp (`src/savgol_openblas_haswell.inc`), and that
  kernel's order of additions. On two whole libraries (the ArchR command on a PBMC
  sample, the ENCODE ATAC-seq pipeline's command on GM12878) it writes the narrowPeak and
  summit files of MACS3 3.1.0 run on that library, byte for byte (610,868 and 247,638
  rows), where `--macs3` with the exact slope differs in 9 of 561,577 and 49 of 164,800
  peaks; on the 80 summits of the test fixture it writes MACS3's 55 rows. On other
  kernels MACS3 writes other files (40 and 52 rows on the fixture with those of two
  other processors). A window above 1001 bp is refused. In 1.2.0 to 1.2.6 the option
  used the coefficients k / sum(k²) and one running sum, the arithmetic of no MACS
  installation, which differs from 3.1.0 in 48 and 86 peaks on the two libraries.
- With `--call-summits` the default mode computes the smoothed slope exactly too.
  Through 1.2.6 the mode that follows MACS2 (the default through 1.1.4, `--macs2` in
  1.2.0 to 1.2.6) computed it in floating point with one running sum over the window.
  Where the slope is exactly 0, MACS's own rounding error rounds to 0 at most summits;
  the running sum's is several times larger, and where it came out positive the summit
  was one base from MACS2's. On two whole libraries (the ArchR command on a PBMC
  sample, the ENCODE ATAC-seq pipeline's command on GM12878) 1.2.6 with `--macs2` did
  not write 44 of 683,342 and 58 of 256,600 summits of MACS2 2.2.9.1. The default mode
  now writes the files of MACS3 3.0.3 there, byte for byte. MACS2 as installed on the
  test machine differs from them in 3 and 18 summits, as it does from itself with the
  kernels of another processor ([docs/methodology.md](docs/methodology.md), section
  8.1).
- The Makefile compiles with `-ffp-contract=off`. Through 1.2.6 the mode that follows
  MACS2, and in 1.2.0 to 1.2.6 also `--macs3-legacy-summits`, computed the smoothed slope
  in floating point with one running sum. A build
  whose compiler fused a multiplication and an addition (the compilers' default on
  64-bit ARM, and on x86-64 with `-mfma` or `-march=native`) placed a summit whose slope
  is exactly 0 one base from where the x86-64 release places it: 32 of the 80 summits
  of the new test fixture, and 23 of 561,577 and 29 of 164,800 peaks on two whole
  libraries. The releases tested (1.0.1, 1.1.1 to 1.1.3, 1.2.0 and 1.2.6) have this.
  In 1.3.0 the default mode and `--macs3` compute the slope exactly, and
  `--macs3-legacy-summits` fuses only where the library it follows does, which the flag
  keeps so. Measured on x86-64 by building with `-mfma`; not run on ARM. `make test`
  compares the place of these summits with files of MACS.
- `--reproducible-multifile`: with several BAMPE files, take the fragment length from
  the last treatment file, as MACS2 and MACS3 do. The default is unchanged (the mean
  over all the files). `--bam-treatment-mean macs3-last` is the older spelling.
- A single-end BAM file that is not coordinate-sorted is no longer refused. It is read
  a second time and its tags are sorted in memory, with a message on stderr; the output
  is that of the sorted file. Unsorted standard input is still refused.
- `--SPMR`, new: with `-B`, both tracks give signal per million reads, as in MACS. The
  default mode writes the values of MACS2 2.2.9.1 and `--macs3` those of MACS3. The two
  differ in the last digit of some lines, because MACS2 is compiled with `-ffast-math`.
  Peak and summit files do not change.
- A control that shares no chromosome with the treatment is now refused with
  `--nolambda` too. Through 1.2.6 such a call wrote empty files and reported success.
- **`rapidmacs callpeak ...` takes the command line of `macs2 callpeak` and `macs3
  callpeak`.** Through 1.2.6 the word was an unknown argument, so a tool that runs
  `macs2 callpeak ...` (ArchR, the ENCODE pipelines) could not run RapidMACS in its
  place. After the word the defaults are MACS's (`-f AUTO`, which tells BAM from BED
  by content; `-q 0.05`, on fragment files too; `-n NA`; the working directory) and
  every input format writes `OUTDIR/NAME_peaks.narrowPeak` and
  `OUTDIR/NAME_summits.bed`, with `-B` also `NAME_treat_pileup.bdg` and
  `NAME_control_lambda.bdg`. `NAME` is used as given, so `-n dir/rep1` writes
  `dir/rep1_peaks.narrowPeak` and names the peaks `dir/rep1_peak_1`, as MACS does;
  `OUTDIR` is created with its parents. Single-end calls write no summary table after
  the word unless `--macs-bed-summary` names one. Without the word nothing changes
  except the next three points.
- `rapidmacs --version` prints `rapidmacs 1.3.0`. `rapidmacs callpeak -h` prints the
  options of MACS and what is done with each; its usage line holds `--shift SHIFT`,
  which ArchR looks for before it accepts a MACS2.
- Every option of `macs2 callpeak` 2.2.9.1 and `macs3 callpeak` 3.1.0 is now
  supported, accepted because it does not change what MACS writes on such a call, or
  refused in one line with exit code 2 ([docs/cli.md](docs/cli.md)). New under MACS's
  names: `--fe-cutoff X` (peaks below the fold enrichment are left out, as in MACS),
  `-s`/`--tsize N` (single-end tag size, the default of `--max-gap`), `--max-count N`
  (= `--frag-pileup-max-count N` on fragment files), `--threads N`
  (= `--peak-caller-threads N`), `-f AUTO`. Accepted without effect: `--verbose`,
  `--tempdir`, `--buffer-size`, `--process-backend`, `--seed`, and, on paired-end
  input or with `--nomodel`, `--bw`, `--d-min`, `-m`/`--mfold` and `--fix-bimodal`.
  Refused: `--broad`, `--broad-cutoff`, `--keep-dup auto`, `--down-sample`, `--ratio`,
  `--trackline`, `--cutoff-analysis`, the formats SAM, ELAND and BOWTIE, and the
  other subcommands of MACS. `--broad` and `--broad-cutoff` were accepted and
  ignored on BAMPE, BEDPE and fragment files through 1.2.6, which wrote narrow
  peaks for them. Single-end input without `--nomodel` is refused before anything
  else is printed, with exit code 2 (it was 1).
- On BAMPE and BEDPE, `-n NAME` or `--outdir DIR` without an output option asks for
  the peak call and writes MACS's file names, as on fragment files. Such a call used
  to print the usage text.
- A single-end BED file that is not coordinate-sorted is read a second time and its
  tags are sorted in memory, as an unsorted BAM file is: plain or gzip-compressed,
  treatment and control, with `-B` and with several threads. The output is that of
  the sorted file given the same tag size. Through 1.2.6 an unsorted BED file fell
  back to the older single-end path, and was refused with a control or with `-B`.
  The tag size is the mean length of the first ten tags of the file as it is given,
  in MACS too, so a file in another order can have another default `--max-gap`; `-s`
  fixes it. Unsorted standard input is still refused.

## 1.2.6 (2026-12-05)

Tag v1.2.5 was pushed but never released, and has been removed: it had no GitHub
release, binaries or container images, and its `-B` had the defects corrected below. 1.2.6 replaces
it. Without `-B`, peak and summit files are those of 1.2.0 and 1.2.5. See the
[v1.2.6 release notes](docs/RELEASE_NOTES_v1.2.6.md).

Corrections to `-B` / `--bdg`, found by reviews of 1.2.5:

- A call with `-B` stops before it opens any output when an output is also an
  input, or when two outputs are the same file, by name, symbolic link or hard
  link, and on a disk that ignores case, names that differ only in case. 1.2.5
  overwrote the input, or mixed two outputs, and reported success.
- The peak and summit files cannot be given one name.
- The same holds in the library, and for redirected standard input.
- Both tracks are written beside their destinations and renamed over them after
  the peak files and the summary are written, together or not at all. In 1.2.5 a
  failed call could leave an earlier track empty or replaced.
- The library refuses `bedgraph_prefix` in calls that do not use the streaming
  scorer. 1.2.5 ignored it there and reported success.
- `--profile-stages` reports the lines and bytes of the two tracks.

Several BAM files per role (`-t A B`, `-c C D`):

- Indexed files are read in pieces within chromosomes, cut at the same genomic
  positions in every file, as one indexed file is. Until now each reader took a
  whole chromosome, so the largest chromosome, or a pile such as chrM read last,
  set the time.
- Files without an index are inflated and parsed in chunks of about 512 KiB on
  the same worker threads. A chunk that cannot be joined to the one before is
  read again from a known record start, so counts, order checks and errors are
  those of the sequential reader. Pipes keep the sequential reader.
- An unmapped mate placed at the first position of a reference no longer stops
  an indexed read with "BAM index piece holds another reference" (seen with
  htslib 1.13).

Every input format, with many threads:

- A chromosome with more than one thread's share of the depth changes is
  compacted in pieces instead of on one thread.
- Score counts are sorted, and q-value ranks computed, in parallel.

Output is unchanged by these changes.

Testing: `make test` runs on macOS with the tools and bash 3.2 that macOS has,
and CI runs it there.

## 1.2.5 (2026-12-01)

A minor addition. No existing output changes and no benchmark needs repeating.

- `-B` / `--bdg` writes MACS3-style treatment pileup and background bedGraphs
  from the completed streaming tracks for all five narrow-peak input formats.
  `--outdir` applies when using the default peak filenames. It is off by
  default; the tracks are formatted on one thread, so it costs time (README).
- README: a BEDPE benchmark against MACS3 3.1.0, with datasets and full table.

## 1.2.0 (2026-12-01)

See the [v1.2.0 release notes](docs/RELEASE_NOTES_v1.2.0.md) for what changes
in existing output and how to keep the earlier output.

Defaults that change output:

- `--call-summits` follows the subpeak rules of MACS3 3.1.0, with one error
  corrected. Through 1.1.4 it followed 3.0.3, whose subpeak code has five errors
  that 3.0.5 corrected. 3.0.5 and later lose summits whose smoothed slope is
  exactly 0, and rounding errors decide which; RapidMACS keeps them and computes
  the slope exactly. `--macs3-legacy-summits` gives the subpeaks of 3.1.0 as
  released, `--macs2` those of MACS2 2.2.9.1 and MACS3 through 3.0.4. Intervals
  do not change. See [docs/methodology.md](docs/methodology.md), section 8.1.
- Fragment files without a control get the summits of MACS3 3.0.5 and later.
  Through 1.1.4 they got those of 3.0.4 and earlier, which
  `--macs3-frag-summit-parity` selects. The paper's fragment-file results need
  that option, and the scripts in `paper/scripts` pass it. The library default,
  `byte_parity_summits = true`, is unchanged.
- Single-end calls, including the Signac profile, drop regions with a fold
  enrichment below 1, as MACS does, which shows with a loose `-p`. The Signac
  profile's default output (`-q 0.05`) on the paper's input is unchanged.

Corrections:

- FRAG with a control: each control window is exactly as wide as asked, the
  fragment length is the mean over the rows whatever their counts, and a peak is
  divided wherever one window's scaled value changes, as in MACS3 3.1.0.
- Without a control, an odd `--llocal` gives each input format the window MACS3
  gives it: one base less for BAMPE and BEDPE, the width asked for FRAG. The
  default, 10000, is unchanged. See [docs/methodology.md](docs/methodology.md),
  section 5.3.
- `--no-macs3-frag-summit-parity` gave BAMPE and BEDPE summits that no MACS3
  version has. It now has no effect there, and neither has
  `--macs3-frag-summit-parity`; RapidMACS says so.
- `--bdgpeakcall-min-len` and `--bdgpeakcall-max-gap` apply to single-end input,
  where they were accepted and ignored. Values that are not whole numbers are
  refused.
- A fragment file that does not stream (bedGraph outputs, library callers) gives
  the same 3.0.5+ summits as one that does.

New:

- BEDPE, and FRAG with a control, stream when only the peak files are asked
  for. Coordinate-sorted input is not sorted. Unsorted input falls back to
  collecting and sorting, with a message. Several BEDPE files per role are
  pooled with one duplicate cap. Malformed BEDPE lines are skipped, counted and
  shown on stderr.
- Single-end BED and BAM stream: tags are counted by strand and 5' end, capped
  when the input has passed them, and turned into window curves in coordinate
  order. `-t FILE -f BED` and `-f BAM` reach this path, `-c FILE` adds a matched
  control, and `--slocal` sets its small window.
- `-g` and `--peak-caller-threads` apply to single-end calls. On the older path
  (the Signac profile, fragment projection and the single-end bedGraphs), where
  they have no effect, RapidMACS says so.
- `--macs2`: the output of MACS2 2.2.9.1, that is its subpeaks and its sizes for
  `-g hs`, `mm`, `ce` and `dm`. RapidMACS reports the genome size it used.
- `--min-length` and `--max-gap`, MACS's names, for every input format.
- `--macs3-legacy-summits`.
- New tests: `make test-single-end`, `test-text-fragments`, `test-macs2`.

## 1.1.4 (2026-12-01)

Documents and scripts only. The program and the library are those of 1.1.3.

- The README, the walkthrough and `paper/scripts/run_10x_pbmc_example.sh` gave,
  for `-n atac`, the checksums of `-n atac_treatment_only`, so the script stopped
  with an error although the peaks were right. The peak names are part of the
  files. The documents now give the checksums of their own command, and the
  script uses the published name. Wrong since 1.0.0 (script, walkthrough) and
  1.0.2 (README).
- Six scripts in `paper/scripts` took `paper/` for the repository, so they did
  not find `bin/rapidmacs`, and the MACS3 reference was built in a directory
  other than the one the README names. `setup_macs3_reference.sh` looked for
  its patch in the wrong directory, and the documents passed it `VARIANT` as an
  argument, which it ignores. Wrong since 1.0.0.

## 1.1.3 (2026-11-30)

- `-g` and `--frag-lambda-effective-genome` read numbers such as `2.7e9`.
  Through 1.1.2 they stopped at the decimal point or the `e`: `-g 2.7e9` was
  read as 2, and the call wrote no peaks and exited with code 0.
- A genome size that is not a name or a number is refused with exit code 2,
  also by `--effective-genome-size`.
- `--llocal` and `--slocal` set the background windows of paired-end input, as
  in MACS3. Through 1.1.2 `--llocal` was accepted there and ignored. Window
  widths that are not whole numbers are refused; `1e4` was read as 1.
- See the [v1.1.3 release notes](docs/RELEASE_NOTES_v1.1.3.md) for what to run
  again and for a known difference with odd widths.

## 1.1.2 (2026-11-30)

- BAMPE peak calls accept multiple coordinate-sorted BAMs per treatment or
  control. RapidMACS streams each group and applies its duplicate cap across
  all files in that group.
- Treatment fragment length defaults to the pooled pre-cap mean. Use
  `--bam-treatment-mean macs3-last` to reproduce MACS3 3.1.0 on separately
  supplied treatment BAMs. See the [v1.1.2 release notes](docs/RELEASE_NOTES_v1.1.2.md).

## 1.1.1 (2026-11-29)

Build and documentation only. Output is unchanged from 1.1.0.

- macOS: the Makefile detects Apple clang, takes OpenMP from Homebrew's
  `libomp` and finds Homebrew's htslib. Stage profiles report peak memory in
  kilobytes on macOS as on Linux. A macOS build is part of the CI workflow.
- README: build requirements for Debian/Ubuntu and macOS; how to run the
  Docker Hub image; a "Relationship to MACS3" section listing the MACS3
  routines named in the source; the known difference from MACS3.
- NOTICE and `docs/methodology.md` describe where MACS3's source was read.
- `docs/api.md` describes what the sorted-iterator entry point does in 1.1.
- `docs/dockerhub-overview.md` holds the text of the Docker Hub page.

## 1.1.0 (2026-11-29)

In the default mode, narrowPeak and summits files are byte-identical to
v1.0.2 on every tested input and thread count.

- Coordinate-sorted paired-end BAM and fragment files are now streamed. The
  input is read once and is not sorted. Each fragment waits in a ring indexed
  by genomic position until the reader has passed it; the treatment pileup
  and the background-window counts are updated as integer runs when it
  leaves, so no array or file holds an entry per fragment. Several readers
  work on separate pieces of one file, and the joins between pieces are
  settled from small records kept at the piece boundaries. The runs are
  compacted into one boundary list per chromosome, and each distinct pair of
  treatment and background values is scored once.
  `RunMacs3FragPeakPipelineFromSortedIterator` runs this method; its
  declaration is unchanged. Requested diagnostic tracks, and input that is
  not in order, use the earlier in-memory workspace.
- Matched-control windows are scaled with MACS3's single-precision
  arithmetic, which restores identical output on a deep library with a
  duplicate cap (`test_control_scale_precision`).
- With the MACS3 3.0.5+ summit rule (`--no-macs3-frag-summit-parity`,
  `byte_parity_summits = false`) a peak is now divided wherever the treatment
  or the background value changes, as MACS3 divides it. Neighbouring runs were
  joined when their scores agreed to five decimals, which could move a summit
  by a few bases when the background stepped by about one part in a million
  inside a plateau of equal pileup. Output in the default mode is unchanged.
- `WrapVectorFragmentIterator` no longer sorts the vector it is given. It
  returns the fragments in the order supplied. Callers of
  `RunMacs3FragPeakPipelineFromSortedIterator` must supply them grouped by
  chromosome and in nondecreasing start order, as an aligner emits them; an
  unordered vector, which earlier releases sorted silently, is now reported
  by that entry point as an error. Output for ordered input is unchanged.
- Pileup quantization takes an exact path for integer depths (previously a
  `snprintf`/`strtof` round trip per run).
- The Poisson score cache is now shared by all chromosomes and threads of one
  pipeline call (`Macs3PpoisScoreCache`: fixed capacity at most 128 MiB,
  lock-free, freed after score construction, no global state). Log-factorial
  tables are shared across threads instead of guarded by a mutex.
- Summit position arrays reuse the endpoints already sorted for the pileup.
- The p-to-q accumulation uses a flat float-keyed table per thread.
- BGZF fragments files (bgzip, Cell Ranger) are inflated and parsed on
  `--peak-caller-threads` threads; at one thread they are read through htslib
  instead of zlib. Single-stream gzip and plain text are unchanged.
  `OpenFileFragmentIterator(path, threads)` and `FragmentIterator::NextBatch()`
  are new, additive entry points. A truncated BGZF file is now reported as an
  error rather than read as far as it goes.
- Controlled calling (ChIP-seq, CUT&RUN with a control) builds the local-lambda
  windows, their maximum and the union with the treatment breakpoints in one
  pass (`RAPIDMACS_UNFUSED_CONTROL_WINDOWS=1` restores the previous structure
  for A/B checks).
- Per-chromosome parallel loops start the largest chromosomes first.
- Coordinate-sorted BAMs with a `.bai`/`.csi` index are read by 4 Mbp reference
  windows on independent readers, with treatment and control sharing one queue;
  other BAMs keep the sequential reader, now run for treatment and control
  concurrently. Reader results and statistics lines are unchanged
  (`LoadFragmentsFromBampeFiles`, `BampeReadOptions`; `RAPIDMACS_BAM_SEQUENTIAL=1`
  restores the old path, `RAPIDMACS_BAM_REGION_BP` sets the window size).
- Lower peak memory on controlled calling: summit position arrays are stored at
  one byte per position and control fragments are released chromosome by
  chromosome (`consumable_control` argument of
  `RunMacs3FragPeakPipelineFromFragments`).
- The event workspace is built across chromosomes in parallel.
- Unit tests: index-driven BAM reading against the sequential reader, packed
  positions, and a randomised comparison of the fused control-lambda pass with
  `RAPIDMACS_UNFUSED_CONTROL_WINDOWS=1`.

## 1.0.2 (2026-10-12)

- Fix the BED single-end background total under numeric duplicate removal.
  In v1.0.1, a chromosome strand containing exactly one tag contributed to
  the filtered total. MACS3 3.0.3 retains that tag in the pileup but excludes
  it from the total used to scale genome-wide background. This could change
  reported fold enrichment, P and q scores, and threshold-dependent results.
  `--keep-dup all` continues to count every tag. BAMPE/BEDPE treatment and
  control singleton fragments already follow MACS3's paired-end rule, which
  includes them in the total.
- Fix BED summit column 5 under `--pvalue`: v1.0.1 wrote minus-log10 q scores
  instead of MACS3's minus-log10 P scores. The shared writer now accepts the
  summit metric explicitly; q-value mode continues to write q scores.
- Fix FRAG summit endpoint multiplicities when `frag_pileup_max_count` (CLI
  `--frag-pileup-max-count`, corresponding to MACS3 `--max-count`) is set.
  In v1.0.1, pileups and background totals used the capped count, while
  endpoints used for summit placement were repeated by the uncapped count.
  This could change summits and their associated fold enrichment, P, q,
  and integer scores. Event, sorted-batch, and sweep workspaces now use the
  same effective count throughout. Uncapped reference outputs are unchanged.

Validation includes original MACS3 3.0.3 narrowPeak and summit goldens for
singleton strands in P and q modes with duplicate limits 1, 2, and `all`.
On a 5,955,396-row BED input, regenerated MACS3 references and RapidMACS are
byte-identical for all 23,932 peaks/summits in P mode and all 30,677 in q mode.
The same five-column input, parsed as FRAG with `--max-count 1`, matches all
19,487 peaks and summits. A 120-row synthetic FRAG fixture matches original
MACS3 for caps 1, 2, 5, and no cap through the CLI and four library entry points.
The cap-1 and cap-2 goldens fail on v1.0.1. Existing 100K legacy/FRAG,
ChIP-seq, and CUT&RUN goldens remain byte-identical.

Consumers must update their RapidMACS source revision to `v1.0.2` and rebuild
the CLI or rebuild and relink `librapidmacs`.
