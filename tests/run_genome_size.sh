#!/usr/bin/env bash
# -g takes hs, mm, ce, dm or a positive number, also as 2.7e9. Through 1.1.2
# it read 2.7e9 as 2, called no peaks and exited 0. Single-end calls (-f BED,
# -f BAM) take -g too.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CLI="${RAPIDMACS:-${ROOT}/bin/rapidmacs}"
FIX="${ROOT}/tests/fixtures"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rapidmacs_genome_size.XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT
fail() { echo "FAIL: genome size: $*" >&2; exit 1; }

# The capped-count fragments also serve as BEDPE; the singleton BED is the
# single-end input, whose option is --effective-genome-size.
cut -f1-3 "${FIX}/capped_counts.fragments.tsv" | grep -v '^#' > "${WORK}/t.bedpe"
run() {  # input genome-option value
  local out="${WORK}/out" log="${WORK}/log"
  rm -rf "${out}"; mkdir -p "${out}"
  local files=(--macs3-frag-narrowpeak "${out}/np" --macs3-frag-summits "${out}/sm" -p 0.05)
  case "$1" in
    bampe) "${CLI}" -f BAMPE -t "${FIX}/chipseq_ENCFF686KKV.chr21_20m_30m.bam" "$2" "$3" ${files[@]+"${files[@]}"} ;;
    frag) "${CLI}" -f FRAG -t "${FIX}/summit_plateau_boundary.fragments.tsv" "$2" "$3" ${files[@]+"${files[@]}"} ;;
    bedpe) "${CLI}" -f BEDPE -t "${WORK}/t.bedpe" "$2" "$3" ${files[@]+"${files[@]}"} ;;
    bed) "${CLI}" --macs-bed-input "${FIX}/singleton_strands.bed" --macs-input-format BED --nomodel \
           --extsize 200 -p 0.5 -n x "$2" "$3" --outdir "${out}" ;;
  esac >"${log}" 2>&1
}
files_of() { if [[ "$1" == bed ]]; then cat "${WORK}/out/x_peaks.narrowPeak" "${WORK}/out/x_summits.bed"; else cat "${WORK}/out/np" "${WORK}/out/sm"; fi; }

for spec in "bampe -g 2700000000 2.7e9 2.7E+9 2700000000.0" "frag -g 2700000000 2.7e9 27e8" \
            "bedpe -g 120000000 1.2e8 120e6" "bampe --frag-lambda-effective-genome 2700000000 2.7e9" \
            "bed --effective-genome-size 10000 1e4 1.0e4"; do
  read -r input option plain others <<<"${spec}"
  run "${input}" "${option}" "${plain}" || fail "${input} ${option} ${plain} failed"
  files_of "${input}" > "${WORK}/want"
  [[ -s "${WORK}/want" ]] || fail "${input} ${option} ${plain} gives no peaks, so it tests nothing"
  for value in ${others}; do
    run "${input}" "${option}" "${value}" || fail "${input} ${option} ${value} failed"
    files_of "${input}" | cmp - "${WORK}/want" || fail "${input} ${option} ${value} differs from ${plain}"
  done
  for value in 2.7e9x 2,700,000,000 abc "" 0 -5 0.2 nan inf 1e30; do
    rc=0; run "${input}" "${option}" "${value}" || rc=$?
    [[ "${rc}" == 2 ]] || fail "${input} ${option} '${value}' exits ${rc}, not 2"
    grep -q -- "Invalid genome size for ${option}: " "${WORK}/log" ||
      fail "${input} ${option} '${value}' does not name the option"
  done
done
se() { "${CLI}" -f BAM -t "${FIX}/chipseq_ENCFF686KKV.chr21_20m_30m.bam" -q 0.05 --nomodel --extsize 200 -n x --outdir "${WORK}/$1" "${@:2}" >"${WORK}/log" 2>&1; }
se plain -g 2700000000 || fail "single-end -g 2700000000"
[[ -s "${WORK}/plain/x_peaks.narrowPeak" ]] || fail "single-end: no peaks, so it tests nothing"
for option in -g --effective-genome-size; do for value in 2.7e9 2700000000.0; do
  se sci "${option}" "${value}" || fail "single-end ${option} ${value}"
  cmp "${WORK}/plain/x_peaks.narrowPeak" "${WORK}/sci/x_peaks.narrowPeak" || fail "single-end ${option} ${value} differs"
done; done
for value in 2.7e9x 2,700,000,000 abc "" 0 -5 0.2 nan inf; do
  rc=0; se bad -g "${value}" || rc=$?
  [[ "${rc}" == 2 ]] && grep -q 'Invalid genome size for -g' "${WORK}/log" || fail "single-end -g '${value}' exits ${rc}"
done
for name in hs mm ce dm; do run bampe -g "${name}" || fail "-g ${name}"; done
echo "PASS: genome sizes such as 2.7e9 are read as MACS3 reads them, and the rest is refused"
