# Changelog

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
