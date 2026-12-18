# RapidMACS v1.3.1

This release adds one option, `--exact-rounding`, and corrects what the
documents say about the smoothed slope of `--call-summits`. Without the option
every call writes the files of v1.3.0.

## The smoothed slope on a wide window over a scaled pileup

With `--call-summits` a subpeak is written where the smoothed slope of the
pileup changes sign. The slope at a position is a sum over the smoothing
window, which is as wide as the minimum length of a peak (`--min-length`, by
default the fragment length). The notes of v1.3.0 say that the default mode and
`--macs3` compute this sum exactly. They add the products of the integer
weights and the pileup in one running sum in double precision. That sum is
exact on a pileup of whole numbers, and on a scaled pileup (a treatment scaled
down to a smaller control) with a window of ordinary width. It is not exact
with a window of thousands of bases over a scaled pileup, or where the values
of one peak are very far apart.

On such input a slope of exactly 0 comes out as a rounding error of either
sign. Under the rules of MACS2 the summit can then be written one base away,
and under the rules of MACS3 v3.1.0 a summit that the rule drops can be kept.

Example: six symmetric peaks of 3,201 bases in a fragment file, a control with a
twentieth of the fragments, `--call-summits` and a minimum length of 3,200.
Without the option three of the six summits are written one base before the
centre. With `--exact-rounding` all six are written at the centre, in both
modes.

## `--exact-rounding`

With `--call-summits`, in the default mode or with `--macs3`, the option makes
the sum exact on every smoothing window and every pileup. For each peak
RapidMACS reads the values of the pileup and decides whether the running sum is
exact for them. Where it is, the running sum is used, so the output is the same
as without the option. Elsewhere the products are added by a summation that
keeps what each addition rounds away and rounds once at the end (the method of
Python's `math.fsum`). A sum of 0 is then 0, and no other sum is.

The option is refused together with `--macs2-legacy-summits` or
`--macs3-legacy-summits`, which compute the slope in floating point as MACS
does. Without `--call-summits` it has no effect, and RapidMACS says so.

## What was compared

Without the option, v1.3.1 wrote the narrowPeak and summit files of v1.3.0 on
each of the following. With the option it wrote the same files again, and no
peak in them needed the second summation:

- ArchR's `--call-summits` command on 12.0 million fragments of a 10x Multiome
  PBMC sample, and the ENCODE ATAC-seq pipeline's on 24.9 million read pairs of
  GM12878, in the default mode and with `--macs3`;
- six `--call-summits` commands on single-end, BEDPE and fragment input, two of
  them with a control, in both modes;
- 220 generated inputs, in both modes.

The summation itself was compared with 128-bit integer arithmetic on 15.9
million window positions and with `math.fsum` on 400,000 lists, without a
difference.

These comparisons ran on x86-64 Linux. The tests of the repository, which
include peaks of this kind, also run on macOS in CI.
