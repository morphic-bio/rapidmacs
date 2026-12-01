# RapidMACS v1.1.4

This release corrects documents and scripts. The program and the library are
those of v1.1.3, and every call writes the same files.

## Checksums of the test dataset

The README, the first walkthrough and `paper/scripts/run_10x_pbmc_example.sh`
run the 10x PBMC 3k fragments with `-n atac`, but gave the checksums of
`-n atac_treatment_only`. Peak names are part of both files, so a correct run
did not match, and the script stopped with an error. The walkthrough and the
script had this since v1.0.0, the README since v1.0.2.

The documents now give the checksums of the command they show:

| | narrowPeak | summits |
|---|---|---|
| `-n atac` (README, walkthrough) | `2077210f5a17e3b3468322f24d58c4d9` | `985476e20997e9ed930ed55d9f0a3f1a` |
| `-n atac_treatment_only` (the paper, the script) | `2c0de7c506514b0afef1e4339c386c9f` | `c3805d1d3744ed78e3d589a523ad0b09` |

MACS3 v3.0.3 and RapidMACS v1.1.4 both write these files. Nothing else in them
differs between the two names. If you found a mismatch here with an earlier
version, your output was right.

## Reproduction scripts

Since v1.0.0:

- six scripts in `paper/scripts` took `paper/` for the repository, so they did
  not find `bin/rapidmacs`, and `setup_macs3_reference.sh` built MACS3 in a
  directory other than the one the README names;
- `setup_macs3_reference.sh` looked for its patch in the wrong directory, so
  building both MACS3 variants failed;
- the documents passed `VARIANT` to that script as an argument, which it ignores.

The commands under "Reproducing the published benchmark" now work as written.
They were run from a clean clone, with MACS3 v3.0.3 and with RapidMACS at 1, 4
and 24 threads.
