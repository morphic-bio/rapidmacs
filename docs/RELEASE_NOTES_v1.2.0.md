# RapidMACS v1.2.0

This release changes two defaults from MACS3 v3.0.3 to v3.1.0, corrects an error
of MACS3 v3.0.5 and later in `--call-summits`, and streams BEDPE and single-end
input.

## What changes in existing output

| Call | Through v1.1.4 | v1.2.0 | To keep the earlier output |
|---|---|---|---|
| Fragment file (`-f FRAG`), no control | summits of MACS3 v3.0.4 and earlier | summits of v3.0.5 and later | `--macs3-frag-summit-parity` |
| `--call-summits`, any input | subpeaks of MACS2 2.2.9.1 and MACS3 through v3.0.4 | subpeaks of v3.1.0, with one error corrected | `--macs2`, except for fragment files, which MACS2 does not read (give `-g` as a number: the flag also selects MACS2's sizes for `hs`, `mm`, `ce` and `dm`) |
| Fragment file with a control | windows one base narrower for odd widths, count-weighted mean length, v1.1 summit rule | as MACS3 v3.1.0 | not available; no MACS3 version has it |
| Odd `--llocal` without a control | two different widths | the width MACS3 gives each format | not available; no MACS3 version has it |
| Single-end input, including the Signac profile, with a loose `-p` | regions with a fold enrichment below 1 kept | dropped, as MACS does; peak numbers after such a region shift | not available |

Other BAMPE and BEDPE calls write the same files as before: 432 calls of v1.1.4
and v1.2.0 were compared, and 88 more with the options in the last column. On the
public 10x PBMC 3k fragments, 902 of 50,003 summits differ from v1.1.4's and
no interval does.

**Published results.** The paper used v1.0.1 and MACS3 v3.0.3. Its fragment-file
results need `--macs3-frag-summit-parity`, and its ArchR and pycisTopic files need
`--macs2` (pycisTopic with `-g 2913022398`). The scripts in `paper/scripts` pass
these options.

## `--call-summits` and an error in MACS3 v3.0.5 and later

MACS3 v3.0.5 to v3.1.0 mark a summit whose smoothed slope is exactly 0 twice and
then drop both marks. The summit is lost. Such a slope occurs wherever the
pileup is symmetric within the smoothing window, and a rounding error decides
whether MACS3 sees the 0, so the result depends on the processor. Of 80
symmetric summits, MACS2 2.2.9.1 and MACS3 v3.0.3 and v3.0.4 report 80, and
v3.0.5, v3.1.0 and `main` report 55, 52 or 40.

RapidMACS computes the slope exactly and marks the summit once.
[`paper/macs3-1479c3c-summit-slope.patch`](../paper/macs3-1479c3c-summit-slope.patch)
makes the same change in MACS3; its output is then the same with the linear
algebra kernels of every processor we tried, and RapidMACS's default output is byte-identical to it on every input we
compared. `--macs3-legacy-summits` gives the subpeaks of v3.1.0 as released, as
far as they can be matched. RapidMACS through v1.1.4 did not lose these summits.

Details are in [methodology](methodology.md), section 8.1.

## New

- BEDPE, and fragment files with a control, stream when only the peak files are
  asked for. Several BEDPE files per role are pooled with one duplicate cap.
- Single-end BED and BAM stream, with or without a control: `-t FILE -f BED` or
  `-f BAM`, `--nomodel`, `--extsize N`. Model building is not implemented.
- `--macs2`, `--macs3-legacy-summits`, `--min-length`, `--max-gap`.

## Known differences from MACS3

The README lists them. [CHANGELOG.md](../CHANGELOG.md) has every change.
