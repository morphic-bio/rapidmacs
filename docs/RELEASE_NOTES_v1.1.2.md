# RapidMACS v1.1.2

RapidMACS can now call peaks directly from multiple coordinate-sorted paired-end
BAMs. Supply treatment replicates together after `-t` and matched controls
after `-c`. The reader merges alignments in memory as it streams and applies
one duplicate cap per group. Indexed inputs can be processed in parallel by
chromosome. For unindexed inputs, the headers within each group must agree on
the order of shared references.

```sh
rapidmacs --preset chip -f BAMPE -t T1.bam T2.bam -c C1.bam C2.bam \
  -g hs -q 0.05 --keep-dup 1 --out-prefix pooled
```

The default treatment fragment length is the sum of fragment lengths across
all treatment files divided by their fragment count, before duplicate capping.
To reproduce MACS3 3.1.0 when it receives several treatment paths, add
`--bam-treatment-mean macs3-last`. This selects the mean of the final treatment
argument (`T2.bam` above). Both modes use every replicate for pileup and
duplicate handling.

On the public four-BAM LNCaP CTCF test, the pooled mean was 339.15 bp and
produced 132,633 peaks. The last-file mean was 359.85 bp and produced 106,172
peaks. The complete narrowPeak and summit files matched MACS3 3.1.0 byte for
byte in both comparisons. The pooled reference used one coordinate-merged BAM
per group. The last-file reference used the four separate BAMs.
