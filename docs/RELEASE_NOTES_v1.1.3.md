# RapidMACS v1.1.3

This release fixes two options that earlier versions misread or ignored
without a message. Calls that did not use them write the same files as before.

## `-g` with a decimal point or an exponent

Through v1.1.2, `-g` (`--gsize`) and `--frag-lambda-effective-genome` stopped
reading a number at the decimal point or the `e`. `-g 2.7e9` became a genome of
2 bases and `-g 120e6` a genome of 120. The genome-wide background was then far
too high. The call typically wrote an empty peak file, and it exited with code
0. Background and score bedGraphs from such a call are wrong too. BAMPE, BEDPE
and FRAG input were affected.

Not affected: `-g hs`, `mm`, `ce` and `dm`, whole numbers such as
`-g 2700000000`, the default genome size, and `--effective-genome-size` (the
single-end and Signac option).

These options now read numbers as MACS3 does, including `2.7e9` and `120e6`.
Anything else, such as `2.7e9x` or `2,700,000,000`, is refused with exit code 2
and a message.

## `--llocal` and `--slocal` with paired-end input

Through v1.1.2, `--llocal` was accepted with BAMPE, BEDPE and FRAG input and
had no effect; the background used the default window of 10,000 bp. Only
`--frag-lambda-llocal` set it. `--slocal` was refused.

Both options now set the background windows of paired-end input, as in MACS3.
`--frag-lambda-llocal` and `--frag-lambda-slocal` remain and are the same
settings. For single-end input `--llocal` works as before.

- `--slocal 0` leaves the small window out and, with a control, `--llocal 0`
  leaves the large one out, as in MACS3. Both at once, or `--llocal 0` without
  a control, are refused. Use `--nolambda` for the genome-wide background.
- A value that is not a whole number, such as `1e4`, is refused. The longer
  names read `1e4` as 1 before.
- RapidMACS says so when one of these options has no effect: `--slocal` without
  a control, and either of them with `--nolambda`.
- BEDPE without a control takes a large window below 1,000 bp. Before, such a
  call stopped with an error.

Known difference: an odd `--llocal` without a control gives peaks that differ
from MACS3's, as `--frag-lambda-llocal` does in earlier versions. RapidMACS
prints a message. Even widths match.

## What to do

Run a call again if it

- used an exponent or a fraction after `-g` (`2.7e9`, `120e6`), or
- used `--llocal` with paired-end input and expected it to take effect.
