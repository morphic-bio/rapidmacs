# RapidMACS v1.2.6

This release corrects the `-B` bedGraph output added in v1.2.5 and reads several
BAM files of one role, and the largest chromosomes, on more threads. Without
`-B`, peak and summit files are those of v1.2.0.

**v1.2.5 was not released.** Its tag was pushed on 1 December and removed on
5 December; it never had a GitHub release, binaries or container images, and its `-B` had the defects listed below. Use
v1.2.6 instead. v1.2.0 remains the release before this one; for the defaults it
changed, see the [v1.2.0 release notes](RELEASE_NOTES_v1.2.0.md).

## `-B` / `--bdg`

`-B` writes the treatment pileup and the local background as bedGraph files,
`NAME_treat_pileup.bdg` and `NAME_control_lambda.bdg`, for all five narrow-peak
input formats, with or without a control. It is off by default and costs time,
because the tracks are formatted and written by one thread; the README gives the
range. Known differences from the tracks of MACS3 v3.1.0 are listed in
[docs/cli.md](cli.md#output).

Corrected since the v1.2.5 tag:

- A call stops before it opens any output when an output is also an input, or when
  two outputs are the same file, whether by name, symbolic link or hard link, and
  on a disk that ignores case, by names that differ only in case. v1.2.5 could
  overwrite the input, or mix two outputs, and report success.
- The peak and summit files cannot be given one name.
- The same rules hold in the library and for redirected standard input.
- Both tracks are written beside their destinations and renamed over them after the
  peak files and the summary are written, together or not at all, so a call that
  fails leaves earlier tracks as they were.
- The library refuses `bedgraph_prefix` in calls that do not use the streaming
  scorer, where v1.2.5 ignored it and reported success.
- `--profile-stages` reports the lines and bytes of the two tracks.

## Several BAM files per role

For calls such as `-t T1.bam T2.bam -c C1.bam C2.bam`:

- Indexed files are read in pieces within chromosomes, cut at the same genomic
  positions in every file, as a single indexed file already was. Before, each
  reader took a whole chromosome.
- Files without an index are inflated and parsed in chunks on the same worker
  threads. Counts, order checks and error messages are those of the sequential
  reader; pipes still use it.
- An unmapped mate placed at the first position of a reference no longer stops an
  indexed read with "BAM index piece holds another reference".

## Many threads, any input

A chromosome holding more than one thread's share of the depth changes is now
compacted in pieces rather than on one thread, and score counts are sorted and
q-value ranks computed in parallel.

None of these changes alters peak, summit or bedGraph files.

## Testing

`make test` now runs on macOS with the tools and bash 3.2 that macOS has, and CI
runs it there as well as on Linux.
