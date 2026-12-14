# Container sessions of 11 to 13 December 2026

The run records of the benchmark in which RapidMACS v1.3.0 was timed against
MACS2 2.2.9.1, MACS3 3.0.3 and MACS3 3.1.0. Every program ran in one container
image; its recipe is in `../../container`. `../../benchmark/run_benchmark.py`
runs the commands of these records again in that image.

There were two sessions, on one host, with the same protocol.

| Session | Runs started (UTC) | Programs timed | RapidMACS |
|---|---|---|---|
| `2026-12-11` | 11 December 12:09 to 12 December 04:59 | MACS2 2.2.9.1, MACS3 3.0.3, MACS3 3.1.0, RapidMACS | commit `4353a89`, before RapidMACS took MACS's command line and had the options `--macs2-legacy-summits` and `--macs3-legacy-summits` |
| `2026-12-13` | 13 December 11:38 to 16:04 | RapidMACS | v1.3.0, commit `66009a0` |

The image of the second session is the image of the first with the RapidMACS
executable replaced. The figures of MACS2 and MACS3 are those of the first
session. The figures of RapidMACS are those of the second; its lines of the
first session are kept as they were measured and are marked `superseded`.

## Files

| File | What it is |
|---|---|
| `runs.tsv` | one row for each run: 1,761 runs |
| `medians.tsv` | one row for each line: 343 lines, with the median and range of their runs, as the harness's summary wrote them |
| `inputs.tsv` | the input files by name, with their size in bytes and the configurations that read them |
| `metadata.tsv` | the host, the two sessions, the image IDs, and the commit and SHA-256 of each RapidMACS executable |

The tables are written from the harness's record of each run and from its
summary: the columns below, with the absolute path of each input reduced to
its file name. No time, memory figure, checksum or count has been altered.

The output files of the runs, about 6 GB, are not in the repository. Their MD5
sums are in `runs.tsv`.

## Lines

A line is one program on one configuration with one number of threads. These
columns identify it:

| Column | Meaning |
|---|---|
| `session` | `2026-12-11` or `2026-12-13` |
| `kind` | `pe`: BAM files of paired-end reads, and fragment files. `bedpe`: BEDPE files. `se`: single-end reads, as BED or as BAM. `cs`: the commands with `--call-summits`, on single-end BED files |
| `config` | the configuration: the dataset and its options |
| `program` | the program and its version |
| `mode` | for RapidMACS, the mode read from its command: `default`, `--macs3`, `--macs2-legacy-summits` or `--macs3-legacy-summits`, followed by `--reproducible-multifile` where the command has it. `-` for MACS |
| `genome_size` | the value given with `-g` |
| `threads` | the number of threads. MACS2 and MACS3 3.0.3 have no thread option and run on one |

## Columns of `runs.tsv`

| Column | Meaning |
|---|---|
| `rep` | the number of the run within its line |
| `counted` | `yes` if the run enters the median of its line. `no` for run 0 of a line of kind `bedpe`, `se` or `cs`: there one run was made first and discarded |
| `start_utc` | when the run started |
| `cpus` | the hardware threads given to the run. A run at 24 threads has all 32; a run at one thread is pinned to one |
| `concurrent_runs` | how many runs were made at the same time, this one included. Only runs at one thread were made together, each on a core of its own |
| `exit` | the exit status of the program |
| `wall_s`, `user_s`, `sys_s`, `max_rss_kib` | from GNU `time`, run around the program inside the container |
| `working_net_bytes` | the peak of the anonymous and shared memory of the run's control group, sampled every 20 ms, less the sampler's own memory. It includes the worker processes that a program starts |
| `memory_peak_bytes` | the `memory.peak` of the control group, which also counts the page cache of the files that the run reads and writes |
| `read_gb`, `written_gb` | the file-system input and output that GNU `time` reports, in units of 10^9 bytes |
| `input_bytes` | the total size of the input files |
| `resident_before_bytes` | the bytes of the input files, and of their index files where they have one, that were in the page cache when the run started. It is never below `input_bytes` |
| `narrowPeak_rows`, `narrowPeak_md5`, `summits_rows`, `summits_md5` | the number of rows and the MD5 sum of the narrowPeak file and of the summits file |
| `treat_pileup_md5`, `control_lambda_md5` | the MD5 sums of the two bedGraph files, for the runs with `-B` |
| `command` | the command. `@OUT@` stands for the output directory of the run |

Every run ended with exit status 0.

## Columns of `medians.tsv`

| Column | Meaning |
|---|---|
| `family` | `legacy` for MACS2, MACS3 3.0.3 and the lines of RapidMACS without `--macs3` or `--macs3-legacy-summits`; `v3.1.0` for MACS3 3.1.0 and the lines of RapidMACS with one of those options |
| `runs` | the number of counted runs |
| `wall_median_s`, `wall_min_s`, `wall_max_s` | the median, the shortest and the longest wall time of the counted runs |
| `working_median_GiB` | the median of `working_net_bytes`, in units of 2^30 bytes |
| `written_median_GB` | the median of `written_gb` |
| `read_max_GB` | the largest `read_gb` |
| `narrowPeak_rows` | the number of rows of the narrowPeak file |
| `narrowPeak_md5`, `summits_md5` | the first eight characters of the MD5 sums. All runs of a line wrote the same two files |
| `same_as_untimed_pass` | `True` if these are the files written in a separate pass, made before the first session. The reference is the same command in that pass. For the lines with `--macs3-legacy-summits` and `--macs2-legacy-summits`, which that pass did not have, it is MACS3 3.1.0 at the same number of threads and MACS2 2.2.9.1, on the same configuration |
| `superseded` | `yes` for the 115 lines of RapidMACS in the first session, which were timed again in the second; `no` for the other 228 lines |

A line has between 3 and 12 counted runs. Five lines have two: MACS3 3.1.0
with `-g 2.7e9` at 24 threads, on five configurations with several BAM files.
