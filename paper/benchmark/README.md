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
| `make_alignments.sh`, `alignments/` | makes the inputs that are our own alignments from the public reads, in a container |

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
and the configurations that read them. `fetch_inputs.sh` gets the smaller ones
of those that an archive holds:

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

Every downloaded file is checked against its size and MD5 sum. A download that
the server breaks off is continued, and so is an unfinished one when the
script is run again. A download that has its full size and another MD5 sum is
searched for error messages of the server, and those places are downloaded
again. Every derived file is checked against the MD5 sum of the file that the
paper's runs read; the commands that derive them are in the script. It needs
`curl`, the GNU core utilities and `grep`, `samtools`, `bedtools`, `bgzip` and
`awk` on the host; the files of the paper's runs were made with samtools 1.13
and bedtools 2.30.0.

Of these files, the paired-end BAM files had a `.bai` index beside them in the
paper's runs and the single-end BAM file had none; the script leaves them so. The runner passes
an index (`.bai`, `.csi` or `.tbi`) into the container with its file when it is
there.

### Our own alignments

Seven BAM files of the benchmark are our alignments of public reads, and no
archive holds them. Two BEDPE files were made from two of them.
`make_alignments.sh` makes the nine files from the reads:

```bash
paper/benchmark/make_alignments.sh /data/rapidmacs-inputs            # the sets cutrun and atac-chromap
paper/benchmark/make_alignments.sh /data/rapidmacs-inputs tc71       # one set
```

| Set | Reads | Makes | Configurations |
|---|---|---|---|
| `cutrun` | GEO series GSE172236: runs SRR14255054 (CTCF) and SRR14255053 (IgG), 3.8 GB, from ENA | `SRR14255054.bam`, `SRR14255053.bam`, `cutrun.t.bedpe`, `cutrun.c.bedpe` | `pe/cutrun_small`, `bedpe/cutrun` |
| `atac-chromap` | ENCODE experiment ENCSR095QNB: `ENCFF196VAZ`, `ENCFF195FRB`, 4.2 GB, from ENCODE | `ENCSR095QNB.chromap.sorted.bam` | `pe/atac_small_chromap` |
| `tc71` | GEO series GSE144685: runs SRR11006202 and SRR11006203 (EWS/FLI), SRR11006208 and SRR11006209 (control), 56 GB, from ENA | `SRR11006202.bam`, `SRR11006203.bam`, `SRR11006208.bam`, `SRR11006209.bam` | `pe/cutrun_tc71_ewsfli` |

The host needs Docker only. The script builds an image from the recipe in
`alignments/` when it is not there (Chromap Suite 1.2.1 from its release
package and the samtools 1.13 of Ubuntu 22.04, for x86-64) and runs itself in
that image with the directory mounted.

| Option | What it does |
|---|---|
| `--reference FASTA` | aligns to this reference and not to the one that the script makes |
| `--index FILE` | the Chromap index of that reference; without it the index is made in `reference/` of the directory |
| `--threads N` | threads of Chromap (default: all processors) |
| `--keep-reads` | keeps the reads of a run when its alignment has passed its check |
| `--image NAME` | another image |

Without `--reference` the script makes a reference in `reference/` of the
directory, 15 GB with its Chromap index: the primary assembly of GRCh38 from
Ensembl, release 98, with the sequence names `chr1` to `chr22`, `chrX`, `chrY`
and `chrM`; the other sequences keep their names. Aligned to it, the reads
give the alignment records of our files. The release matters: 2.8 Mb of the Y
chromosome that are N in release 98 are sequence in release 110, and the
alignment of ENCSR095QNB to release 110 did not have the records of our file.

For each run the script downloads the reads, aligns them with the command that
made our file, and compares the result with our file by its alignment records:
the MD5 sum of the output of `samtools view`. The header is left out, because
it holds the command line with its paths. The two BEDPE files are compared by
the MD5 sums of the files. A file that is in the directory and passes is not
made again, and the reads of a run are removed when its alignment has passed.
With another reference the files are made all the same; the script says which
of them are not those of the paper's runs and ends with status 3, and the
runner reports the lines that read them as different from the record. The log
of each run of Chromap stays in `logs/` of the directory, with its time and
memory.

We ran the script on a second machine (32 threads, 125 GB of memory), in the
image built from this recipe. The alignments of `cutrun` and `atac-chromap`
had the alignment records of our files with every number of threads that we
tried, from 8 to 32, and the lines of `pe/cutrun_small`, `bedpe/cutrun` and
`pe/atac_small_chromap` then wrote the files of the record.
`ENCSR095QNB.chromap.sorted.bam` and `SRR11006202.bam` were our files byte for
byte. Chromap took 2 to 5 minutes and 27 GB of memory for the index, 5 to 9
minutes and up to 47 GB for SRR14255054, whose mappings it holds in memory,
3 to 7 minutes and 25 GB for ENCSR095QNB, and 29 minutes and 28 GB for
SRR11006202. When the system stops Chromap for want of memory, the script ends
with `Chromap failed`, and the `.time` file of the run in `logs/` says
`Command terminated by signal 9`.

ENA's server gave us 0.3 to 0.5 MB/s on a connection and broke off many times.
In 59 GB of reads, 27 times a downloaded file held an error message of the
server, about 200 bytes, in place of data. Such a file has its full size and
another MD5 sum; the script finds the messages and downloads those places
again.

### The other inputs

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
