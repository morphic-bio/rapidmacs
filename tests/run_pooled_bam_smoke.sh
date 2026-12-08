#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
cli="$root/bin/rapidmacs"
a="$root/tests/fixtures/chipseq_ENCFF686KKV.chr21_20m_30m.bam"
b="$root/tests/fixtures/chipseq_ENCFF181CXT.chr21_20m_30m.bam"
control="$b"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
run() {
  local name=$1
  shift
  "$cli" --preset chip -f BAMPE "$@" -c "$control" -g hs -q 0.05 -n check \
    --peak-caller-threads 4 --out-prefix "$tmp/$name" 2>"$tmp/$name.log"
}
totals() {
  sed -nE 's/.*treatment_mean_mode=[^ ]+ fragments=([0-9]+) bases=([0-9]+).*/\1 \2/p' "$tmp/$1.log"
}
run a -t "$a" --bam-treatment-mean pooled
run b -t "$b" --bam-treatment-mean pooled
read -r na ba <<<"$(totals a)"
read -r nb bb <<<"$(totals b)"
[[ $na -ne $nb && $((ba*nb)) -ne $((bb*na)) ]]
run pooled -t "$a" "$b"
run reverse -t "$b" -t "$a" --bam-treatment-mean pooled
run last -t "$a" "$b" --bam-treatment-mean macs3-last
run repro -t "$a" "$b" --reproducible-multifile
run first -t "$b" "$a" --bam-treatment-mean macs3-last
[[ $(totals pooled) == "$((na+nb)) $((ba+bb))" && $(totals reverse) == "$(totals pooled)" ]]
[[ $(totals last) == "$(totals b)" && $(totals first) == "$(totals a)" ]]
# --reproducible-multifile is the same setting under another name.
[[ $(totals repro) == "$(totals last)" ]]
for ext in narrowPeak summits.bed; do cmp "$tmp/repro.$ext" "$tmp/last.$ext"; done
for ext in narrowPeak summits.bed; do
  test -s "$tmp/pooled.$ext"
  cmp "$tmp/pooled.$ext" "$tmp/reverse.$ext"
done
echo "PASS pooled BAM treatment mean, repeated flags and MACS3 last-file selection"

# Indexed files are read in pieces cut at the same genomic positions in every
# file (SPEC_STREAMING.md, requirement 12). Their tracks, peaks and summits
# must equal those of the unindexed coordinate stream, which reads each role's
# files in one merge, at every thread count and cap, with a pooled control
# (CUT&RUN treatment, ChIP-seq control: every configuration calls peaks).
if ! command -v samtools >/dev/null; then
  echo "SKIP pooled indexed pieces: samtools is needed to index the fixtures"
  exit 0
fi
c="$root/tests/fixtures/cutrun_SRR14255053.chr21_20m_30m.bam"
d="$root/tests/fixtures/cutrun_SRR14255054.chr21_20m_30m.bam"
mkdir -p "$tmp/indexed" "$tmp/plain"
for f in "$a" "$b" "$c" "$d"; do
  cp "$f" "$tmp/indexed/"
  cp "$f" "$tmp/plain/"
  samtools index "$tmp/indexed/$(basename "$f")"
done
joints=0
for t in 1 4 8 24; do
  for kd in 1 3 all; do
    for form in indexed plain; do
      dir="$tmp/$form"
      "$cli" --preset cutrun -f BAMPE -t "$dir/$(basename "$c")" "$dir/$(basename "$d")" \
        -c "$dir/$(basename "$a")" "$dir/$(basename "$b")" --keep-dup "$kd" -g hs -q 0.05 -n x \
        -B --peak-caller-threads "$t" --out-prefix "$tmp/$form.t$t.$kd" 2>"$tmp/$form.t$t.$kd.log"
    done
    grep -q "by indexed pieces" "$tmp/indexed.t$t.$kd.log"
    grep -q "by coordinate stream" "$tmp/plain.t$t.$kd.log"
    n=$(sed -nE 's/.* ([0-9]+) joints.*/\1/p' "$tmp/indexed.t$t.$kd.log" | sort -n | tail -1)
    joints=$((joints > n ? joints : n))
    for ext in .narrowPeak .summits.bed _treat_pileup.bdg _control_lambda.bdg; do
      test -s "$tmp/indexed.t$t.$kd$ext"
      cmp "$tmp/indexed.t$t.$kd$ext" "$tmp/plain.t$t.$kd$ext"
    done
  done
done
[[ $joints -gt 0 ]]
echo "PASS pooled indexed pieces equal the coordinate stream (1-24 threads, caps 1, 3, all; up to $joints joints)"
