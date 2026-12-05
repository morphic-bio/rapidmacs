# RapidMACS v1.2.5

A minor addition to v1.2.0. No existing output changes, and no benchmark needs to
be repeated. The number is not a bug-fix release and not a full version step:
the only code change is one optional output.

## New

`-B` (or `--bdg`) writes the treatment pileup and the local background as bedGraph
files, `NAME_treat_pileup.bdg` and `NAME_control_lambda.bdg`, for all five
narrow-peak input formats: fragments, BAMPE, BEDPE, and single-end BED and BAM,
with or without a control. They were compared whole with those of MACS3 v3.1.0 on
public whole-genome data (BEDPE at 1, 8 and 24 threads; BAMPE; single-end BAM)
and on chromosomes 1 to 3 (fragments and single-end BED): identical in every case.
Known differences on other input are listed in [docs/cli.md](cli.md#output).

It is off by default, and without it nothing changes: peak files and run times are
those of v1.2.0. It costs time because the tracks are formatted and written by one
thread; the README gives the range. Combinations it does not support stop with a
message that names them, and unsorted BEDPE, fragments and single-end BED must be
sorted before a `-B` call. See [docs/cli.md](cli.md#output).

The README now has a benchmark of `-f BEDPE` against MACS3 v3.1.0, with the
datasets and the full table.
