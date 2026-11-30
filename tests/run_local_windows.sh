#!/usr/bin/env bash
# --llocal and --slocal set the background windows of paired-end input, as in
# MACS3. Through 1.1.2 --llocal was accepted and ignored there. The references
# are MACS3 3.0.3's; 3.1.0 writes the same files. Regenerate them with
#   UPDATE_GOLDENS=1 MACS3=/path/to/macs3-3.0.3 MACS3_310=/path/to/macs3-3.1.0
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CLI="${RAPIDMACS:-${ROOT}/bin/rapidmacs}"
GOLDEN="${ROOT}/tests/golden/local_windows"
T="${ROOT}/tests/fixtures/chipseq_ENCFF686KKV.chr21_20m_30m.bam"
C="${ROOT}/tests/fixtures/chipseq_ENCFF181CXT.chr21_20m_30m.bam"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rapidmacs_local_windows.XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT
fail() { echo "FAIL: local windows: $*" >&2; exit 1; }
if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
  [[ "$("${MACS3:?}" --version)" == 'macs3 3.0.3' && "$("${MACS3_310:?}" --version)" == 'macs3 3.1.0' ]]
fi
call() {  # output-name arguments...
  local out="${WORK}/$1"; shift; mkdir -p "${out}"
  "${CLI}" "$@" -g hs -q 0.05 -n x --macs3-frag-narrowpeak "${out}/x_peaks.narrowPeak" \
    --macs3-frag-summits "${out}/x_summits.bed" >"${out}/log" 2>&1
}
same() { cmp "$1/x_peaks.narrowPeak" "$2/x_peaks.narrowPeak" && cmp "$1/x_summits.bed" "$2/x_summits.bed"; }

check_case() {  # name control? window options...
  local name=$1 control=(); [[ "$2" == c ]] && control=(-c "${C}"); shift 2
  if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
    for v in MACS3 MACS3_310; do
      # MACS3 3.0.3 leaves a file in the working directory.
      (cd "${WORK}" && "${!v}" callpeak -f BAMPE -t "${T}" "${control[@]}" -g hs -q 0.05 --keep-dup 1 -n x \
        "$@" --outdir "ref_${name}_${v}" >ref.log 2>&1)
    done
    same "${WORK}/ref_${name}_MACS3" "${WORK}/ref_${name}_MACS3_310" || fail "${name}: the two MACS3 versions differ"
    mkdir -p "${GOLDEN}/${name}"
    cp "${WORK}/ref_${name}_MACS3"/x_{peaks.narrowPeak,summits.bed} "${GOLDEN}/${name}/"
  fi
  [[ -s "${GOLDEN}/${name}/x_summits.bed" ]] || fail "${name}: the reference has no peaks"
  for threads in 1 8; do
    call "${name}" -f BAMPE -t "${T}" "${control[@]}" --keep-dup 1 "$@" --peak-caller-threads "${threads}" ||
      fail "${name}: exit $?"
    same "${WORK}/${name}" "${GOLDEN}/${name}" || fail "${name} differs from MACS3 at ${threads} threads"
  done
  ! same "${WORK}/${name}" "${WORK}/default${control:+_c}" >/dev/null 2>&1 ||
    fail "${name} is the same as the default windows, so it tests nothing"
  echo "PASS: ${name} ($*): $(wc -l < "${GOLDEN}/${name}/x_summits.bed") peaks equal MACS3"
}
call default -f BAMPE -t "${T}" --keep-dup 1
call default_c -f BAMPE -t "${T}" -c "${C}" --keep-dup 1
check_case t_llocal t --llocal 5000
check_case tc_llocal c --llocal 5000
check_case tc_slocal c --slocal 300
check_case tc_both c --slocal 500 --llocal 5000
check_case tc_no_slocal c --slocal 0
check_case tc_no_llocal c --llocal 0

# The longer names are the same settings, for every paired-end format. The
# fragments of the capped-count fixture also serve as BEDPE.
cut -f1-3 "${ROOT}/tests/fixtures/summit_plateau_boundary.fragments.tsv" > "${WORK}/t.bedpe"
for spec in "BAMPE ${T}" "BEDPE ${WORK}/t.bedpe" "FRAG ${ROOT}/tests/fixtures/summit_plateau_boundary.fragments.tsv"; do
  read -r format input <<<"${spec}"
  call plain -f "${format}" -t "${input}"
  for width in 500 3000; do  # 500 is below the small window, which is not used without a control
    call short -f "${format}" -t "${input}" --llocal "${width}" || fail "${format} --llocal ${width}: exit $?"
    call long -f "${format}" -t "${input}" --frag-lambda-llocal "${width}" || fail "${format} --frag-lambda-llocal ${width}"
    same "${WORK}/short" "${WORK}/long" || fail "${format}: --llocal and --frag-lambda-llocal ${width} differ"
    ! same "${WORK}/short" "${WORK}/plain" >/dev/null 2>&1 || fail "${format}: --llocal ${width} changes nothing"
  done
done
echo "PASS: --llocal and --frag-lambda-llocal are one setting for BAMPE, BEDPE and FRAG"

refuse() {  # pattern arguments...
  local pattern=$1 rc=0; shift
  call bad "$@" || rc=$?
  [[ "${rc}" == 2 ]] || fail "$* exits ${rc}, not 2"
  grep -q -- "${pattern}" "${WORK}/bad/log" || fail "the refusal of $* does not say '${pattern}'"
}
for option in --llocal --slocal --frag-lambda-llocal --frag-lambda-slocal; do
  for value in 1e4 10000x 5,000 abc "" -5 2.5 99999999999; do
    refuse "Invalid value for ${option}: ${value}" -f BAMPE -t "${T}" -c "${C}" "${option}" "${value}"
  done
done
refuse "given different values" -f BAMPE -t "${T}" --llocal 5000 --frag-lambda-llocal 3000
refuse "given different values" -f BAMPE -t "${T}" -c "${C}" --slocal 500 --frag-lambda-slocal 300
refuse "must not be wider" -f BAMPE -t "${T}" -c "${C}" --slocal 5000 --llocal 3000
refuse "bp) exceeds --slocal 100" -f BAMPE -t "${T}" -c "${C}" --slocal 100
refuse "bp) exceeds --llocal 150" -f BAMPE -t "${T}" -c "${C}" --slocal 0 --llocal 150
refuse "llocal 0 needs a control" -f BAMPE -t "${T}" --llocal 0
refuse "single-end input does not take one" --macs-bed-input "${ROOT}/tests/fixtures/singleton_strands.bed" \
  --macs-input-format BED --nomodel --slocal 300
says() {  # pattern arguments...
  local pattern=$1; shift
  call said "$@" || fail "$*: exit $?"
  grep -q -- "${pattern}" "${WORK}/said/log" || fail "$* does not say '${pattern}'"
}
says "no effect without a control" -f BAMPE -t "${T}" --slocal 300
says "no effect with --nolambda" -f BAMPE -t "${T}" --llocal 5000 --nolambda
says "an odd --llocal without a control" -f BAMPE -t "${T}" --llocal 10001
call even -f BAMPE -t "${T}" --llocal 10002
! grep -q "an odd --llocal" "${WORK}/even/log" || fail "an even --llocal is reported as odd"
echo "PASS: what RapidMACS cannot use, it refuses or reports"
