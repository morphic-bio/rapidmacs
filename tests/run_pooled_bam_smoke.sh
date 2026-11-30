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
run first -t "$b" "$a" --bam-treatment-mean macs3-last
[[ $(totals pooled) == "$((na+nb)) $((ba+bb))" && $(totals reverse) == "$(totals pooled)" ]]
[[ $(totals last) == "$(totals b)" && $(totals first) == "$(totals a)" ]]
for ext in narrowPeak summits.bed; do
  test -s "$tmp/pooled.$ext"
  cmp "$tmp/pooled.$ext" "$tmp/reverse.$ext"
done
echo "PASS pooled BAM treatment mean, repeated flags and MACS3 last-file selection"
