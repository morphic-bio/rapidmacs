# Benchmark container

The recipe of the container image in which RapidMACS v1.3.0 was timed against
MACS2 2.2.9.1, MACS3 3.0.3 and MACS3 3.1.0. All four programs are in one image
so that they run on the same system libraries and, where they can, on the same
Python and the same linear-algebra library.

This directory holds the recipe of the image only: no inputs, benchmark scripts
or run records.

## What the image contains

| Program | In the image | How it is installed |
|---|---|---|
| MACS2 2.2.9.1 | `macs2` | bioconda's container `quay.io/biocontainers/macs2:2.2.9.1--py310h6813faf_6` (Debian 12, Python 3.10.22, OpenBLAS 0.3.34), with NumPy 1.26.4 in place of NumPy 2.2.6 |
| RapidMACS v1.3.0 | `rapidmacs` | compiled in the image with its compiler (conda-forge GCC 16.2), against htslib 1.23 with the image's zlib and libdeflate 1.25 |
| MACS3 3.0.3 | `/opt/macs3-3.0.3/bin/macs3` | from its PyPI source archive, on the Python, NumPy and OpenBLAS of MACS2 |
| MACS3 3.1.0 | `/opt/macs3-3.1.0/bin/macs3` | from its PyPI source archive, on CPython 3.12.14 with NumPy 2.5.5; it requires Python 3.12 or later |

NumPy is changed for compatibility. With the container's NumPy 2.2.6,
MACS2 2.2.9.1 did not complete the paired-end calls of the benchmark that
remove duplicates; with NumPy 1.26.4 it completed every call. NumPy 1.26.4 is
inside the range that the bioconda package declares (`numpy >=1.21,<3`). Its
files are conda-forge's package `numpy 1.26.4 py310hb13e2d6_0`, copied from
bioconda's MACS2 container of June 2024, and it uses the container's OpenBLAS,
as the NumPy it replaces did.

## Building

```bash
paper/container/build.sh
```

This needs Docker 24 or later with Buildx. The script clones this repository,
takes RapidMACS's source at the commit of v1.3.0
(`66009a06ae029b4f5fc846c7eeedf865ca6a7ee8`) and builds two images:

- `macs-all-numpy1:rapidmacs-v1.3.0`, with the four programs;
- `macs2-bioconda-numpy1:2.2.9.1`, the MACS2 container with NumPy 1.26.4 and
  nothing else (the stage `macs2` of the Dockerfile).

Settings, as environment variables: `RAPIDMACS_SRC` (an existing clone to take
the source from, in place of a new one), `TAG` and `MACS2_TAG` (the names of
the two images), `NO_CACHE=1` (build every step again).

Everything the build fetches is fixed in the Dockerfile: the two bioconda
containers by digest; htslib, CPython and the two source archives of MACS3 by
SHA-256; the packages from PyPI by version, in the two constraints files.

The build stops unless the RapidMACS binary that it compiles has the SHA-256
of the binary that was timed:

```
705fc205147c41ed23a2e2b8af8307e85155f1823736ca980684b96feb1d2aab  /usr/local/bin/rapidmacs
```

`build.sh` prints this line when it ends. To compile another version of the
source, pass its checksum, or none, with `--build-arg RAPIDMACS_SHA256=`.

## How the timed image was built

The image that was timed was built in two steps. The first, on 11 December
2026, built MACS2, RapidMACS at an earlier commit and both versions of MACS3
with the instructions of this Dockerfile. The second, on 13 December 2026,
compiled RapidMACS again in that image from the commit of v1.3.0, with the same
compiler, libraries and options, and replaced the binary. The Dockerfile here
does both in one step.

An image built from this directory on 13 December 2026, with `NO_CACHE=1`, was
compared with the timed image. The two have the same RapidMACS binary, the
same versions of every program and Python package, and the same compiled
modules of MACS2, NumPy and both versions of MACS3, by SHA-256.

## Files

| File | What it is |
|---|---|
| `Dockerfile` | the recipe |
| `build.sh` | builds the two images from a clone of this repository |
| `constraints-macs3-3.0.3.txt`, `constraints-macs3-3.1.0.txt` | the versions of the PyPI packages in the two MACS3 environments |
| `zlib-1.3.2/zlib.h`, `zlib-1.3.2/zconf.h` | the headers of zlib 1.3.2, from conda-forge's package `zlib 1.3.2 h25fd6f3_3`: the container has the library without its headers. They are under the zlib licence, which is printed in `zlib.h`. |
