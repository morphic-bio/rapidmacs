#!/usr/bin/env bash
# Single-end streaming path against frozen MACS3 3.0.3 references (3.1.0
# writes the same files for these cases), at one and four threads; then the
# announced in-memory sort of unsorted files, stdin, and every refusal of SPEC_SINGLE_END.md
# S4. Regenerate the references with MACS3=/path/to/macs3-3.0.3 UPDATE_GOLDENS=1.
set -euo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/portable.sh"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CLI="${RAPIDMACS:-${REPO_ROOT}/bin/rapidmacs}"
GOLDEN="${REPO_ROOT}/tests/golden/single_end"
FIX="${REPO_ROOT}/tests/fixtures"
T_BED="${FIX}/se_ENCFF453EJM.chr21_20m_30m.trimmed.bed.gz"
C_BED="${FIX}/se_control.chr21_20m_30m.bed.gz"
T_BAM="${FIX}/chipseq_ENCFF686KKV.chr21_20m_30m.bam"
C_BAM="${FIX}/chipseq_ENCFF181CXT.chr21_20m_30m.bam"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rapidmacs_single_end.XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT
if [[ "${UPDATE_GOLDENS:-0}" == 1 && -z "${MACS3:-}" ]]; then
  echo "ERROR: UPDATE_GOLDENS requires MACS3 pointing to original MACS3 3.0.3" >&2
  exit 2
fi
if [[ -n "${MACS3:-}" ]]; then
  [[ "$("${MACS3}" --version)" == 'macs3 3.0.3' ]]
fi

# The trimmed BED is plain text for the multi-reader cut and for shuffling.
zcat "${T_BED}" > "${WORK}/t.bed"
zcat "${C_BED}" > "${WORK}/c.bed"

check_case() {  # name format treatment control options...
  local name=$1 fmt=$2 t=$3 c=$4; shift 4
  local cargs=(); [[ "${c}" != - ]] && cargs=(-c "${c}")
  local common=(-f "${fmt}" -g hs --nomodel -q 0.05 -n se "$@")
  if [[ -n "${MACS3:-}" && "${UPDATE_GOLDENS:-0}" == 1 ]]; then
    "${MACS3}" callpeak -t "${t}" ${cargs[@]+"${cargs[@]}"} ${common[@]+"${common[@]}"} --outdir "${WORK}/ref_${name}" \
      >"${WORK}/ref_${name}.log" 2>&1
    mkdir -p "${GOLDEN}/${name}"
    cp "${WORK}/ref_${name}/se_peaks.narrowPeak" "${WORK}/ref_${name}/se_summits.bed" \
      "${GOLDEN}/${name}/"
  fi
  for threads in 1 4; do
    local out="${WORK}/${name}_t${threads}"
    mkdir -p "${out}"
    "${CLI}" -t "${t}" ${cargs[@]+"${cargs[@]}"} ${common[@]+"${common[@]}"} --outdir "${out}" \
      --peak-caller-threads "${threads}" >"${out}/run.log" 2>&1
    for f in se_peaks.narrowPeak se_summits.bed; do
      if ! cmp -s "${out}/${f}" "${GOLDEN}/${name}/${f}"; then
        echo "FAIL: single-end ${name} at ${threads} threads: ${f} differs from MACS3 3.0.3" >&2
        exit 1
      fi
    done
    grep -q "single-end treatment" "${out}/run.log" || {
      echo "FAIL: single-end ${name} did not take the streaming path" >&2; exit 1; }
  done
  # MACS3 3.0.3 and 3.1.0 place the same single-end summits: the option says
  # that it has no effect and changes nothing.
  local out="${WORK}/${name}_opt"
  mkdir -p "${out}"
  "${CLI}" -t "${t}" ${cargs[@]+"${cargs[@]}"} ${common[@]+"${common[@]}"} --outdir "${out}" --peak-caller-threads 4 \
    --no-macs3-frag-summit-parity >"${out}/run.log" 2>&1
  grep -q -- "--no-macs3-frag-summit-parity has no effect on single-end input" "${out}/run.log"
  cmp "${out}/se_peaks.narrowPeak" "${GOLDEN}/${name}/se_peaks.narrowPeak"
  cmp "${out}/se_summits.bed" "${GOLDEN}/${name}/se_summits.bed"
  echo "PASS: single-end ${name}, $(wc -l < "${GOLDEN}/${name}/se_peaks.narrowPeak") peaks; byte-identical at 1 and 4 threads"
}

check_case t_k1 BED "${WORK}/t.bed" - --extsize 200 --keep-dup 1
check_case t_all_shift BED "${WORK}/t.bed" - --extsize 147 --shift -50 --keep-dup all
check_case tc_k1 BED "${WORK}/t.bed" "${WORK}/c.bed" --extsize 200 --keep-dup 1
check_case bam_tc BAM "${T_BAM}" "${C_BAM}" --extsize 200 --keep-dup 1
# A genome size this small puts windows under the genome background, where a
# boundary can leave both treatment and background unchanged.
check_case low_t BED "${WORK}/t.bed" - --extsize 200 --keep-dup 1 -g 5000000
check_case low_tc BED "${WORK}/t.bed" "${WORK}/c.bed" --extsize 200 --keep-dup 1 -g 5000000
check_case bam_t_all BAM "${T_BAM}" - --extsize 200 --shift -50 --keep-dup all

common=(-f BED -g hs --nomodel --extsize 200 -q 0.05 --keep-dup 1 -n se)
# Gzip input and stdin go through one reader and give the same files.
for src in gz stdin; do
  out="${WORK}/src_${src}"; mkdir -p "${out}"
  if [[ "${src}" == gz ]]; then
    "${CLI}" -t "${T_BED}" ${common[@]+"${common[@]}"} --outdir "${out}" >"${out}/run.log" 2>&1
  else
    zcat "${T_BED}" | "${CLI}" -t - ${common[@]+"${common[@]}"} --outdir "${out}" >"${out}/run.log" 2>&1
  fi
  cmp -s "${out}/se_peaks.narrowPeak" "${GOLDEN}/t_k1/se_peaks.narrowPeak"
  cmp -s "${out}/se_summits.bed" "${GOLDEN}/t_k1/se_summits.bed"
done
echo "PASS: single-end gzip and stdin input"

# Unsorted BED, plain or gzip: an announced in-memory sort of the tags gives the files of the
# sorted input. The treatment, the control or both may be out of order; standard input cannot
# be read again. (The ENCODE pipelines pass tagAlign files in read-name order.)
shuf --random-source=<(yes) "${WORK}/t.bed" > "${WORK}/t.shuffled.bed"
shuf --random-source=<(yes) "${WORK}/c.bed" > "${WORK}/c.shuffled.bed"
gzip -c "${WORK}/t.shuffled.bed" > "${WORK}/t.shuffled.bed.gz"
for spec in "t_k1 t.shuffled.bed - 1" "t_k1 t.shuffled.bed.gz - 1" "tc_k1 t.shuffled.bed c.shuffled.bed 2" \
            "tc_k1 - c.shuffled.bed 1"; do
  read -r golden t c announced <<<"${spec}"
  if [[ "${t}" == - ]]; then t="${WORK}/t.bed"; else t="${WORK}/${t}"; fi
  cargs=(); [[ "${c}" != - ]] && cargs=(-c "${WORK}/${c}")
  for threads in 1 4; do
    out="${WORK}/unsorted_${golden}_$(basename "${t}")_${c}_${threads}"; mkdir -p "${out}"
    "${CLI}" -t "${t}" ${cargs[@]+"${cargs[@]}"} ${common[@]+"${common[@]}"} --outdir "${out}" \
      --peak-caller-threads "${threads}" >"${out}/run.log" 2>&1
    n="$(grep -c 'single-end BED records out of coordinate order; reading again and sorting the tags in memory' \
         "${out}/run.log" || true)"
    [[ "${n}" == "${announced}" ]] || {
      echo "FAIL: unsorted BED ${golden} ($(basename "${t}"), ${c}) at ${threads} threads: ${n} announcements, expected ${announced}" >&2
      exit 1; }
    for f in se_peaks.narrowPeak se_summits.bed; do
      cmp -s "${out}/${f}" "${GOLDEN}/${golden}/${f}" || {
        echo "FAIL: unsorted BED ${golden} ($(basename "${t}"), ${c}) at ${threads} threads: ${f} differs from MACS3 3.0.3" >&2
        exit 1; }
    done
  done
done
# The files of the older load-and-sort path, which still serves --macs-bed-load-sort.
out="${WORK}/unsorted_loadsort"; mkdir -p "${out}"
"${CLI}" -t "${WORK}/t.shuffled.bed" ${common[@]+"${common[@]}"} --outdir "${out}" --macs-bed-load-sort \
  >"${out}/run.log" 2>&1
cmp -s "${out}/se_peaks.narrowPeak" "${GOLDEN}/t_k1/se_peaks.narrowPeak"
cmp -s "${out}/se_summits.bed" "${GOLDEN}/t_k1/se_summits.bed"
# -B: the tracks of the unsorted input are those of the sorted input.
for src in sorted unsorted; do
  t="${WORK}/t.bed"; c="${WORK}/c.bed"
  if [[ "${src}" == unsorted ]]; then t="${WORK}/t.shuffled.bed.gz"; c="${WORK}/c.shuffled.bed"; fi
  out="${WORK}/bed_bdg_${src}"; mkdir -p "${out}"
  "${CLI}" -t "${t}" -c "${c}" ${common[@]+"${common[@]}"} -B --SPMR --outdir "${out}" \
    --peak-caller-threads 4 >"${out}/run.log" 2>&1
done
for f in se_peaks.narrowPeak se_summits.bed se_treat_pileup.bdg se_control_lambda.bdg; do
  [[ -s "${WORK}/bed_bdg_sorted/${f}" ]] && cmp -s "${WORK}/bed_bdg_sorted/${f}" "${WORK}/bed_bdg_unsorted/${f}" || {
    echo "FAIL: unsorted BED with -B: ${f} differs from that of the sorted input" >&2; exit 1; }
done
log="${WORK}/unsorted_bed_stdin.log"
if "${CLI}" -t - ${common[@]+"${common[@]}"} --outdir "${WORK}/unsorted_bed_stdin" <"${WORK}/t.shuffled.bed" \
     >"${log}" 2>&1; then
  echo "FAIL: unsorted single-end BED on standard input was not refused" >&2; exit 1
fi
grep -q "not coordinate-sorted (stdin); sort it (sort -k1,1 -k2,2n)" "${log}" || {
  echo "FAIL: the refusal of unsorted BED on standard input does not say so:" >&2; cat "${log}" >&2; exit 1; }
echo "PASS: unsorted single-end BED is sorted in memory with a message and gives MACS3 3.0.3's files, with a control, gzip and -B too; stdin is refused"

# Unsorted BAM: an announced in-memory sort of the tags gives the files of the sorted input.
# The treatment, the control or both may be out of order; standard input cannot be read again.
python3 -I "${REPO_ROOT}/tests/make_unsorted_bam.py" "${T_BAM}" "${WORK}/t.unsorted.bam" >/dev/null
python3 -I "${REPO_ROOT}/tests/make_unsorted_bam.py" "${C_BAM}" "${WORK}/c.unsorted.bam" >/dev/null
bam_common=(-f BAM -g hs --nomodel -q 0.05 -n se --extsize 200)
for spec in "bam_tc t.unsorted.bam c.unsorted.bam 2" "bam_tc - c.unsorted.bam 1" \
            "bam_t_all t.unsorted.bam - 1"; do
  read -r golden t c announced <<<"${spec}"
  if [[ "${t}" == - ]]; then t="${T_BAM}"; else t="${WORK}/${t}"; fi
  cargs=(); [[ "${c}" != - ]] && cargs=(-c "${WORK}/${c}")
  dup=(--keep-dup 1); [[ "${golden}" == bam_t_all ]] && dup=(--shift -50 --keep-dup all)
  for threads in 1 4; do
    out="${WORK}/unsorted_${golden}_${c}_${threads}"; mkdir -p "${out}"
    "${CLI}" -t "${t}" ${cargs[@]+"${cargs[@]}"} "${bam_common[@]}" "${dup[@]}" \
      --outdir "${out}" --peak-caller-threads "${threads}" >"${out}/run.log" 2>&1
    n="$(grep -c 'out of coordinate order; reading again and sorting the tags in memory' \
         "${out}/run.log" || true)"
    [[ "${n}" == "${announced}" ]] || {
      echo "FAIL: unsorted BAM ${golden} (${c}) at ${threads} threads: ${n} announcements, expected ${announced}" >&2
      exit 1; }
    for f in se_peaks.narrowPeak se_summits.bed; do
      cmp -s "${out}/${f}" "${GOLDEN}/${golden}/${f}" || {
        echo "FAIL: unsorted BAM ${golden} (${c}) at ${threads} threads: ${f} differs from MACS3 3.0.3" >&2
        exit 1; }
    done
  done
done
# -B: the tracks of the unsorted input are those of the sorted input.
for src in sorted unsorted; do
  t="${T_BAM}"; c="${C_BAM}"
  if [[ "${src}" == unsorted ]]; then t="${WORK}/t.unsorted.bam"; c="${WORK}/c.unsorted.bam"; fi
  out="${WORK}/bdg_${src}"; mkdir -p "${out}"
  "${CLI}" -t "${t}" -c "${c}" "${bam_common[@]}" --keep-dup 1 -B --outdir "${out}" \
    --peak-caller-threads 4 >"${out}/run.log" 2>&1
done
for f in se_peaks.narrowPeak se_summits.bed se_treat_pileup.bdg se_control_lambda.bdg; do
  cmp -s "${WORK}/bdg_sorted/${f}" "${WORK}/bdg_unsorted/${f}" || {
    echo "FAIL: unsorted BAM with -B: ${f} differs from that of the sorted input" >&2; exit 1; }
done
log="${WORK}/unsorted_stdin.log"
if "${CLI}" -t - "${bam_common[@]}" --outdir "${WORK}/unsorted_stdin" <"${WORK}/t.unsorted.bam" \
     >"${log}" 2>&1; then
  echo "FAIL: unsorted single-end BAM on standard input was not refused" >&2; exit 1
fi
grep -q "not coordinate-sorted (stdin); sort it (samtools sort)" "${log}" || {
  echo "FAIL: the refusal of unsorted BAM on standard input does not say so:" >&2; cat "${log}" >&2; exit 1; }
echo "PASS: unsorted single-end BAM is sorted in memory with a message and gives MACS3 3.0.3's files; stdin is refused"

# Refusals: each stops and names what it refuses.
refuse() {  # pattern args...
  local pattern=$1; shift
  local log="${WORK}/refuse.log"
  if "${CLI}" "$@" --outdir "${WORK}/refuse" >"${log}" 2>&1; then
    echo "FAIL: expected a refusal for: $*" >&2; exit 1
  fi
  grep -q -- "${pattern}" "${log}" || {
    echo "FAIL: refusal for '$*' does not say '${pattern}':" >&2; cat "${log}" >&2; exit 1; }
}
refuse "requires --nomodel" -t "${WORK}/t.bed" -f BED -g hs --extsize 200
refuse "keep-dup" -t "${WORK}/t.bed" -f BED -g hs --nomodel --keep-dup auto
refuse "broad" -t "${WORK}/t.bed" -f BED -g hs --nomodel --broad
refuse "Several single-end files" -t "${WORK}/t.bed" "${WORK}/t.bed" -f BED --nomodel
refuse "only by the streaming path" -t "${WORK}/t.bed" -c "${WORK}/c.bed" -f BED --nomodel \
  --macs-bed-load-sort
refuse "Single-end BAM is read only by the streaming path" -t "${T_BAM}" -f BAM --nomodel \
  --macs-bed-load-sort
refuse "smaller than --extsize" -t "${WORK}/t.bed" -c "${WORK}/c.bed" -f BED --nomodel \
  --extsize 2000 --slocal 1000
refuse "expected BAM input" -t "${WORK}/t.bed" -f BAM --nomodel
echo "PASS: single-end refusals name what they refuse"

# A flag with no effect on the load-and-sort path is reported, and the call runs.
out="${WORK}/noeffect"; mkdir -p "${out}"
"${CLI}" -t "${WORK}/t.bed" ${common[@]+"${common[@]}"} --macs-bed-load-sort --effective-genome-size 2913022398 \
  --outdir "${out}" >"${out}/run.log" 2>&1
"${CLI}" -t "${WORK}/t.bed" -f BED --nomodel --extsize 200 -q 0.05 --keep-dup 1 -n se -g hs \
  --macs-bed-load-sort --peak-caller-threads 4 --outdir "${out}" >"${out}/run2.log" 2>&1
grep -q -- "-g/--gsize has no effect on the single-end load-and-sort path" "${out}/run2.log"
grep -q -- "--peak-caller-threads 4 has no effect" "${out}/run2.log"
cmp -s "${out}/se_peaks.narrowPeak" "${GOLDEN}/t_k1/se_peaks.narrowPeak" || {
  echo "FAIL: the load-and-sort path differs from MACS3 on the trimmed fixture" >&2; exit 1; }
echo "PASS: flags without effect on the load-and-sort path are reported"

# The two announced re-reads (SPEC_SINGLE_END.md): long reads across a reader cut with a finite cap,
# and a BAM whose auxiliary data holds decoy records, so the cut scan picks a wrong place.
python3 -I "${REPO_ROOT}/tests/make_reread_inputs.py" "${WORK}/reread"
for spec in "long.bed BED 1 again" "long.bed BED all once" "long.bam BAM 1 again" "decoy.bam BAM 1 again"; do
  read -r file fmt cap reads <<<"${spec}"
  for threads in 1 4 8; do
    out="${WORK}/reread_${file}_${cap}_${threads}"; mkdir -p "${out}"
    timeout 120 "${CLI}" -t "${WORK}/reread/${file}" -f "${fmt}" -g 10000000 --nomodel --extsize 200 \
      -p 1e-3 --keep-dup "${cap}" -n x --outdir "${out}" --peak-caller-threads "${threads}" \
      >"${out}/run.log" 2>&1
    for f in x_peaks.narrowPeak x_summits.bed; do
      test -s "${GOLDEN}/reread_${file}.${cap}/${f}"
      cmp -s "${out}/${f}" "${GOLDEN}/reread_${file}.${cap}/${f}" || {
        echo "FAIL: re-read ${file} cap ${cap} at ${threads} threads: ${f} differs from MACS3 3.0.3" >&2
        exit 1; }
    done
    want=once; [[ "${reads}" == again && "${threads}" != 1 ]] && want=again
    got=once; grep -q 'reading again' "${out}/run.log" && got=again
    [[ "${got}" == "${want}" ]] || {
      echo "FAIL: ${file} cap ${cap} at ${threads} threads was read ${got}, expected ${want}" >&2; exit 1; }
  done
done
echo "PASS: both single-end re-reads are announced and give MACS3 3.0.3's files"
