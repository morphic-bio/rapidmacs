# RapidMACS

RapidMACS is a C++ narrow peak caller that writes the same narrowPeak and
summit files as MACS, byte for byte on the inputs we have tested: those of MACS2
2.2.9.1 and MACS3 v3.0.3 by default, and those of MACS3 v3.1.0 with `--macs3`. It
reads paired-end fragment files, BAMPE and BEDPE, and
single-end BED and BAM, with or without a matched control. It streams
coordinate-sorted input without sorting it or keeping an entry per fragment.

This image contains the `rapidmacs` program and its runtime libraries. It is
built for `linux/amd64` and `linux/arm64`, so it also runs on Apple silicon.

Source, documentation and licence: <https://github.com/morphic-bio/rapidmacs>

## Quick start

`rapidmacs` is the entrypoint, so arguments pass straight through. Mount the
directory that holds your data and write the output into it.

```sh
docker pull biodepot/rapidmacs

# Single-cell or bulk ATAC-seq from a fragments file, no control
docker run --rm -v "$PWD:/data" biodepot/rapidmacs \
  --preset shiftTAG -f FRAG -t /data/fragments.tsv.gz -g hs -n atac \
  -p 1e-5 --bdgpeakcall-min-len 200 --bdgpeakcall-max-gap 30 \
  --macs3-frag-narrowpeak /data/atac.narrowPeak \
  --macs3-frag-summits /data/atac.summits.bed

# ChIP-seq from paired-end BAM with an input control
docker run --rm -v "$PWD:/data" biodepot/rapidmacs \
  --preset chip -t /data/ctcf.bam -c /data/input.bam \
  -n ctcf --out-prefix /data/ctcf

# CUT&RUN from paired-end BAM; the IgG control is optional
docker run --rm -v "$PWD:/data" biodepot/rapidmacs \
  --preset cutrun -t /data/ctcf_cutrun.bam -c /data/igg.bam \
  -n ctcf_cutrun --out-prefix /data/ctcf_cutrun
```

Add `--peak-caller-threads N` to call chromosomes in parallel. Run the image
with no arguments, or with `--help`, to list every option.

## Inputs

| Format | Flag | What it accepts |
|---|---|---|
| Fragments | `-f FRAG` | Five-column barcoded fragments from Cell Ranger ARC or Chromap, or Chromap's seven-column bulk fragments |
| Paired-end BAM | `-f BAMPE` | Paired-end alignments |
| BEDPE | `-f BEDPE` | Standard BEDPE with six mate columns |

Single-end reads are accepted as BED or BAM (`-f BED`, `-f BAM`) with
`--nomodel` and `--extsize`.

Version 1.3 makes the output of MACS2 2.2.9.1 and MACS3 v3.0.3 the default
again, as before version 1.2. `--macs3` gives the output of MACS3 v3.1.0, which
versions 1.2.0 to 1.2.6 wrote by default. The two differ in the summits of
fragment files without a control, in `--call-summits`, and in the genome sizes
behind `-g hs`, `mm`, `ce` and `dm`.

## Scope

RapidMACS implements one MACS3 subcommand, narrow `callpeak`. It does not
call broad peaks, build the single-end fragment-size model, or provide the
other MACS3 subcommands. Use MACS3 for those; the two can be installed side by
side.

## Tags

Tags follow the release versions, for example `1.1.1`. `latest` is the newest
release.

## Licence

RapidMACS is released under the MIT licence.
