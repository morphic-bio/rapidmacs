# RapidMACS v1.1.1

v1.1.1 is the first public release of the 1.1 series. It adds a macOS build
and documentation to v1.1.0, which was tagged the same day and not published
separately; peak and summit output is unchanged from v1.1.0. The changes of
the 1.1 series itself, streaming of coordinate-sorted input above all, are
described in the [v1.1.0 release notes](RELEASE_NOTES_v1.1.0.md).

- **macOS.** `make` now builds with Apple's clang. Install the two
  dependencies with `brew install libomp htslib`; the Makefile finds both.
  Homebrew GCC also works (`make CXX=g++-15`). On macOS the store that holds
  the compact runs uses a fixed 256 MiB of memory before it writes to disk,
  because it sizes itself from Linux's `/proc/meminfo`.
- **Container.** The README shows how to run the Docker Hub image
  `biodepot/rapidmacs`, and `docs/dockerhub-overview.md` holds the text of
  its Docker Hub page.
- **Relationship to MACS3.** The README has a section of that name. It says
  how RapidMACS was developed, where MACS3's source was read, and which MACS3
  routines the comments in the RapidMACS source name. NOTICE and
  `docs/methodology.md` say the same.
- **API documentation.** `docs/api.md` now describes what
  `RunMacs3FragPeakPipelineFromSortedIterator` does in v1.1. Releases up to
  v1.0.2 described it as streaming with memory bounded by the fragments
  spanning the current position, when it read every fragment into memory.

## Installation

The container supports Linux amd64 and arm64:

```sh
docker pull biodepot/rapidmacs:1.1.1
```

Release tarballs contain the executable, static library, headers, changelog,
and documentation. Verify the matching `.sha256` file before unpacking:

```sh
sha256sum -c rapidmacs-v1.1.1-linux-amd64.tar.gz.sha256
tar xzf rapidmacs-v1.1.1-linux-amd64.tar.gz
```

Use the `arm64` tarball on Linux arm64. Source consumers should update their
pinned revision to `v1.1.1` and rebuild. Applications embedding `librapidmacs`
must rebuild and relink. Existing source calls and command-line flags remain
supported; `WrapVectorFragmentIterator` no longer sorts its input, as the
v1.1.0 notes describe.
