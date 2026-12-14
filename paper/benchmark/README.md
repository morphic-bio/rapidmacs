# Benchmark runner

`run_benchmark.py` runs the benchmark in which RapidMACS v1.3.0 was timed
against MACS2 2.2.9.1, MACS3 3.0.3 and MACS3 3.1.0, in the container image of
`../container`.

It takes its commands from the run records in
`../results/20261211T120946Z_container_sessions`. A line is one program on one
configuration with one number of threads. The records have 228 current lines,
each with the command that was timed and the MD5 sums of the files that it
wrote. The runner runs the command of a line again, compares the files with
those sums, and gives the time and the memory beside the recorded ones.

| File | What it is |
|---|---|
| `run_benchmark.py` | the runner |
| `inside.sh`, `memstat_sampler.py` | run inside the container around each command: the memory records |
| `small/` | the small set: 56 lines on the fixtures of `tests/fixtures` |
| `fetch_inputs.sh` | downloads the smaller inputs of the benchmark and makes the files derived from them |

## Requirements

- Linux with Docker, and Python 3.8 or later. The memory figures need control
  groups v2; without them a run has times only. `memory_peak_bytes` also needs
  Linux 5.19 or later.
- The image `macs-all-numpy1:rapidmacs-v1.3.0`, which `../container/build.sh`
  builds. Another image is named with `--image`.

## The small set

```bash
paper/benchmark/run_benchmark.py --small --out /tmp/rapidmacs-small
```

This needs no download. It runs 56 lines on seven fixtures of `tests/fixtures`,
which hold 4 to 10 Mb of chromosome 21, and takes about five minutes. The
lines are
those of six configurations of the records, with every command as it is there
except for the names of the input files:

| Configuration | Its commands are those of | Fixtures |
|---|---|---|
| `pe/fixture_chip_small` | `pe/chip_small`: ChIP-seq with a control, paired-end BAM | `chipseq_ENCFF686KKV…bam`, `chipseq_ENCFF181CXT…bam` |
| `pe/fixture_cutrun_small` | `pe/cutrun_small`: CUT&RUN with a control, paired-end BAM | `cutrun_SRR14255054…bam`, `cutrun_SRR14255053…bam` |
| `bedpe/fixture_chip` | `bedpe/chip`: ChIP-seq with a control, BEDPE | `pe_fragments_t…bedpe.gz`, `pe_fragments_c…bedpe.gz` |
| `se/fixture_bedset_ENCFF453EJM` | `se/bedset_ENCFF453EJM`: single-end BED | `se_ENCFF453EJM…bed.gz` |
| `cs/fixture_encode_atac` | `cs/encode_atac`: the `--call-summits` command of the ENCODE ATAC-seq pipeline | `se_ENCFF453EJM…bed.gz` |
| `cs/fixture_encode_atac_bdg` | `cs/encode_atac_bdg`: the same with `-B --SPMR` | `se_ENCFF453EJM…bed.gz` |

The runner copies the fixtures into `inputs/` of the output directory,
decompressing the compressed ones, and checks their MD5 sums against
`small/inputs.tsv`. The sums of the output files in `small/lines.tsv` are those
that the four programs wrote in the image on our host. Times on files of this
size say nothing about the programs; the set shows that the image and the
runner work and which programs write the same files.

## The inputs of the benchmark

`inputs.tsv` in the records lists the 43 input files by name, with their size
and the configurations that read them. `fetch_inputs.sh` gets the smaller ones:

```bash
paper/benchmark/fetch_inputs.sh /data/rapidmacs-inputs            # the sets se, chip, atac and pbmc
paper/benchmark/fetch_inputs.sh /data/rapidmacs-inputs se         # one set
```

| Set | Downloads | Makes | Configurations |
|---|---|---|---|
| `se` | `ENCFF453EJM.bam` (0.7 GB, ENCODE) | `ENCFF453EJM.bed` | `se/set_ENCFF453EJM`, `se/bedset_ENCFF453EJM` |
| `chip` | `ENCFF686KKV.bam`, `ENCFF181CXT.bam` (1.4 and 4.8 GB, ENCODE) | their indexes; `chip.t.bedpe`, `chip.c.bedpe` and the two files compressed with bgzip | `pe/chip_small`, `bedpe/chip`, `bedpe/chip_t`, `bedpe/chip_bgz` |
| `atac` | `ENCFF646NWY.bam` (2.8 GB, ENCODE) | its index; `atac.t.bedpe`, `ENCFF646NWY.tags.bed` | `pe/atac_small`, `bedpe/atac`, `cs/encode_atac`, `cs/encode_atac_bdg` |
| `pbmc` | `pbmc_unsorted_3k_atac_fragments.tsv.gz` (0.5 GB, 10x Genomics) | `pbmc_chr1-3.ends.bed` | `pe/frag_small`, `cs/archr_pbmc` |
| `cutrun-reads` | the reads of GEO series GSE172236: runs SRR14255054 (CTCF) and SRR14255053 (IgG), 3.8 GB, from ENA | nothing | none until the reads are aligned |
| `cutrun` | nothing | the indexes of `SRR14255054.bam` and `SRR14255053.bam`; `cutrun.t.bedpe`, `cutrun.c.bedpe` | `pe/cutrun_small`, `bedpe/cutrun` |

Every downloaded file is checked against its size and MD5 sum. A download that
the server breaks off is continued, and so is an unfinished one when the
script is run again; ENA's server was slow and broke off many times when we
ran it. Every derived file is checked against the MD5 sum of the file that the paper's runs read; the
commands that derive them are in the script. It needs `curl`, `md5sum`,
`samtools`, `bedtools`, `bgzip`, `awk` and GNU `sort` on the host; the files of
the paper's runs were made with samtools 1.13 and bedtools 2.30.0.

The CUT&RUN inputs are our alignments of the reads of GSE172236, and no
archive holds them. `cutrun-reads` downloads the reads. They are then aligned
to GRCh38 with the Chromap command of `tests/fixtures/README.md` and sorted
with samtools, the results are named `SRR14255054.bam` and `SRR14255053.bam`,
and `cutrun` makes the rest. The sums of `cutrun.t.bedpe` and `cutrun.c.bedpe`
are those of our alignments: a file made from another alignment is reported as
different, and so are the output files of its lines.

Of these files, the paired-end BAM files had a `.bai` index beside them in the
paper's runs and the single-end BAM file had none; the script leaves them so. The runner passes
an index (`.bai`, `.csi` or `.tbi`) into the container with its file when it is
there.

The other inputs are larger, up to 102 GB. A file named by an ENCODE accession
is ENCODE's file of that name. A line whose inputs are not in the directory is
left out, and the summary says how many were.

## Running

```bash
paper/benchmark/run_benchmark.py --inputs /data/rapidmacs-inputs --list
paper/benchmark/run_benchmark.py --inputs /data/rapidmacs-inputs --out /data/rapidmacs-session
```

`--list` prints the selected lines with their commands and says which have
their inputs; it runs nothing and needs no image. Without it, every selected
line that has its inputs is run.

| Option | Meaning |
|---|---|
| `--kind`, `--config`, `--program`, `--mode`, `--threads` | select lines; each may be repeated. `--program` takes a part of the name (`rapidmacs`, `"macs3 3.1.0"`); a mode that begins with dashes is written `--mode=--macs3` |
| `--repeats N` | timed runs of each line (default 3) |
| `--pin CPU` | pin every run at one thread to this hardware thread (`taskset -c CPU`) |
| `--gnu-time PATH` | time the runs with this GNU `time` executable of the host, in place of the image's |
| `--tmp DIR` | where the container's `/tmp` is kept during a run (default: in the output directory). MACS writes its temporary files there |
| `--keep-outputs` | keep the output files of every run. Without it they are removed once their sums are taken |
| `--image`, `--records` | another image; another directory of run records |

A session of every line needs the 43 input files. By the recorded medians, one
run of each of the 228 lines adds up to 6.8 hours on our host, and the default
of three runs, with the runs that are not counted, to 26 hours.

## What a run is

Every run has a container of its own:

```
docker run --rm --network none --ipc host -u UID:GID
```

with the input files read-only, the directory of the run as the working
directory, and a directory of the host as `/tmp`. The container has the host's
IPC namespace, as in the paper's sessions: its `/dev/shm` is the host's, and
not the one of 64 MB that Docker gives a container by default.

Before the runs of a configuration, its input files are read once, so that a
run finds them in the page cache. For the kinds `bedpe`, `se` and `cs`, one run
of each line is made first and not counted, as in the records.

Inside the container, `time` runs around the program, and a sampler reads the
container's control group every 20 ms. For each run:

| Column of `runs.tsv` | Meaning |
|---|---|
| `wall_s`, `user_s`, `sys_s`, `max_rss_kib` | from `time`. `max_rss_kib` is that of one process: for a program that starts worker processes it is less than the memory of the run |
| `working_net_bytes` | the peak of anonymous and shared memory of the whole container, less the sampler's own. This is the memory figure of the paper |
| `memory_peak_bytes` | `memory.peak` of the container, which also counts the page cache of the files read and written |
| `read_gb`, `written_gb` | read from and written to the disk. A run whose inputs were in the page cache reads close to nothing |
| `narrowPeak_md5`, `summits_md5`, `treat_pileup_md5`, `control_lambda_md5`, `narrowPeak_rows`, `summits_rows` | of the output files |
| `same_as_record` | `yes` if every sum is that of the records |

## What a session writes

| In the output directory | What it is |
|---|---|
| `runs.tsv` | one row for each run, written as the runs finish |
| `summary.tsv` | one row for each line: the median and the range of the wall time, the median working memory, the recorded medians, the sums, and the three columns below |
| `session.json` | the image and its ID, the versions that the four programs report, the processor, the memory and the kernel of the host, and the options |
| `runs/KIND/LINE/repN/` | of each run: the `docker` command, the program's output (`log.txt`), and the records taken in the container |

| Column of `summary.tsv` | Meaning |
|---|---|
| `runs_agree` | `yes` if every run of the line wrote the same files |
| `same_as_record` | `yes` if they are the files of the records |
| `same_files_as` | the other programs, and the other modes of RapidMACS, that wrote the same narrowPeak and summits files on this configuration in this session |

The runner prints the summary and ends with status 0 if every run finished and
every line wrote the files of the records, and with status 1 otherwise.

The sums of the records are those of our host. With `--call-summits`, the
files that MACS writes can depend on the processor (`docs/methodology.md`), so
on another processor a line of the kind `cs` can differ from the records.
`same_files_as` does not depend on the records: it compares the programs of
one session with each other.

## How this differs from the paper's sessions

The commands, the image, the container settings and the memory records are
those of the paper's sessions. These are not:

- **`time`.** The paper's runs were timed with the host's GNU `time`, passed
  into the container. The runner uses the `time` of the image, which is
  BusyBox's and reports the same quantities, unless `--gnu-time` names another.
- **Placement.** In the paper's sessions a run at 24 threads had the 32
  hardware threads of the host to itself, and the runs at one thread were each
  pinned to a core of their own, several at a time (`cpus` and
  `concurrent_runs` in the records). The runner makes one run at a time and
  pins nothing unless `--pin` is given.
- **Page cache.** The paper's harness checked before and after every run that
  each input was wholly in the page cache. The runner reads the inputs before
  each configuration and records what a run read from the disk.
- **Number of runs.** The lines of the records have 2 to 12 counted runs; the
  runner makes `--repeats` of each.

Times measured on another host are that host's. The record of the host of the
paper's sessions is `metadata.tsv` in the records.
