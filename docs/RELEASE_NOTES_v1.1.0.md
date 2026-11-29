# RapidMACS v1.1.0

v1.1.0 streams coordinate-sorted input. It reads a paired-end BAM or a
fragment file once, does not sort it, and keeps nothing per fragment. In the
default mode its narrowPeak and summit files are byte-identical to v1.0.2 on
every input tested.

## What changed

- **Streaming.** Each fragment waits in a ring indexed by genomic position
  until the reader has passed it. The treatment pileup and the
  background-window counts are updated as integer runs when it leaves. The
  runs are compacted into one boundary list per chromosome, and each distinct
  pair of treatment and background values is scored once.
- **Several readers per file.** A coordinate-sorted BAM with an index, or a
  BGZF fragment file, is read as separate pieces by `--peak-caller-threads`
  readers. The joins between pieces are settled from small records kept at
  the piece boundaries, so the input is still read exactly once.
- **Library.** `RunMacs3FragPeakPipelineFromSortedIterator` runs the streaming
  method. Its declaration is the one in v1.0.2. `FragmentIterator::NextBatch()`
  and `OpenFileFragmentIterator(path, threads)` are new and additive.
- **Summits under the MACS3 3.0.5+ rule.** With
  `--no-macs3-frag-summit-parity` (`byte_parity_summits = false`) a peak is
  divided wherever the treatment or the background value changes, as MACS3
  divides it. Earlier builds joined neighbouring runs whose scores agreed to
  five decimals, which could move a summit by a few bases.
- **Matched control.** Control windows are scaled with MACS3's
  single-precision arithmetic, which restores identical output on a deep
  library with a duplicate cap.

[CHANGELOG.md](../CHANGELOG.md) lists the remaining changes.

## Changes in behaviour

- `WrapVectorFragmentIterator` no longer sorts the vector it is given. Pass
  the fragments grouped by chromosome and in nondecreasing start order, as an
  aligner emits them. An unordered vector, which earlier releases sorted
  silently, is reported as an error by the sorted entry point.
- A truncated BGZF fragment file is reported as an error. Earlier releases
  read it as far as it went.
- Input that is not in coordinate order, and runs that request diagnostic
  tracks, use the earlier in-memory workspace and its memory use.

## A MACS3 bug that RapidMACS does not reproduce

For fragment-file input (`-f FRAG`), MACS3 3.0.3 and 3.1.0 sum the background
windows in single precision, which counts exactly only up to 2^24. Each
fragment contributes two windows. Where more than 8,388,608 fragments lie
within the 10 kb window of one position, MACS3 loses the local background
from that point to the end of the chromosome and uses only the genome-wide
value there. RapidMACS counts the windows as integers and does not reproduce
this.

- Two ENCODE heart snATAC-seq fragment files reach that depth at
  chr1:620,000-640,000. On chromosome 1 MACS3 3.1.0 calls 22,610 peaks where
  RapidMACS calls 14,197 (ENCFF986YSP), and 20,624 where RapidMACS calls
  10,976 (ENCFF535XLW).
- Below that depth the two programs agree. On ENCFF536DXN (spleen, 420
  million fragments) and ENCFF504ASC (K562, 225 million) the outputs are
  byte-identical under the 3.0.5+ summit rule.
- Paired-end BAM input is not affected.

The bug was reported to the MACS3 project on 29 November 2026 as
[issue 834](https://github.com/macs3-project/MACS/issues/834), with a
reproducer that needs no download. This paragraph was added after the
release.

## Validation

At this tag:

- All 24 unit tests pass, and `make test` passes: the duplicate-handling,
  capped-count, ChIP-seq and CUT&RUN checks against their MACS3 references.
  The two 100K fragment smoke tests were skipped because their fixture was
  not present on the build host.
- With the 3.0.5+ summit rule, narrowPeak and summit files are byte-identical
  to MACS3 3.1.0 on the 10x PBMC 3k fragments, on ENCFF536DXN and ENCFF504ASC,
  and on the input that showed the summit difference. A new unit test holds a
  small made-up file on which the earlier code moved seven summits.
- In the default mode the output is identical to that of commit `3a8d072`
  on the 10x PBMC 3k fragments, on bulk ATAC-seq, ChIP-seq and CUT&RUN BAMs,
  and on a 57 GB snATAC-seq BAM.

At commit `3a8d072`, three commits before this tag:

- Default-mode output was byte-identical to MACS3 3.0.3 on the six inputs of
  the paper, and to MACS3 3.1.0 on paired-end BAMs of 52, 102 and 228 GB.

## Installation

v1.1.0 was not published separately. v1.1.1, tagged the same day, is the
first public release of the 1.1 series and carries the containers and
tarballs.

Applications embedding `librapidmacs` must rebuild and relink. Existing
source calls and command-line flags remain supported, with the change to
`WrapVectorFragmentIterator` noted above.
