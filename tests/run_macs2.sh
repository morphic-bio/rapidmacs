#!/usr/bin/env bash
# The default, --macs2 and --macs-version 3.0.3: the subpeaks and genome-size
# names of MACS2 2.2.9.1; --macs3: the subpeaks of MACS3 3.1.0; both with the
# smoothed slope computed exactly, and with --macs3-legacy-summits in floating
# point as MACS3 3.1.0 computes it on OpenBLAS's Haswell kernels (the references
# of 3.1.0 are from that library: NumPy 2.5.5's package, on a processor for
# which it selects those kernels, or with OPENBLAS_CORETYPE=Haswell); and the
# length options, by RapidMACS's and MACS's names,
# for every format. The references are MACS2's, MACS3 3.1.0's, and for the
# subpeaks of --macs3 those of MACS3 main (1479c3c) with
# paper/macs3-1479c3c-summit-slope.patch. Regenerate them with
#   UPDATE_GOLDENS=1 MACS2=/path/to/macs2-2.2.9.1 MACS3_310=/path/to/macs3-3.1.0 \
#     MACS3_FIXED=/path/to/patched/macs3
# or, for the references of the patched MACS3 alone, with
#   UPDATE_GOLDENS=fixed MACS3_FIXED=/path/to/patched/macs3
# One reference is MACS3 3.0.3's with the Sandybridge kernels
# (symmetric_summits_macs303_sandybridge; UPDATE_GOLDENS=sym303 with MACS3_303),
# one is MACS3 3.1.0's with the Haswell kernels
# (symmetric_summits_macs310_haswell; UPDATE_GOLDENS=sym310 with MACS3_310),
# and one is MACS2 2.2.9.1's with the Haswell kernels, for
# --macs2-legacy-summits (symmetric_summits_macs2_haswell; UPDATE_GOLDENS=sym2
# with MACS2).
set -euo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/portable.sh"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CLI="${RAPIDMACS:-${ROOT}/bin/rapidmacs}"
GOLDEN="${ROOT}/tests/golden/macs2"
FIX="${ROOT}/tests/fixtures"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rapidmacs_macs2.XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT
fail() { echo "FAIL: macs2: $*" >&2; exit 1; }
if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
  [[ "$("${MACS2:?}" --version 2>&1)" == 'macs2 2.2.9.1' && "$("${MACS3_310:?}" --version)" == 'macs3 3.1.0' && -x "${MACS3_FIXED:?}" ]]
fi
zcat "${FIX}/pe_fragments_t.chr21_20m_24m.bedpe.gz" > "${WORK}/t.bedpe"
zcat "${FIX}/pe_fragments_c.chr21_20m_24m.bedpe.gz" > "${WORK}/c.bedpe"
zcat "${FIX}/se_ENCFF453EJM.chr21_20m_30m.trimmed.bed.gz" > "${WORK}/t.bed"
zcat "${FIX}/se_control.chr21_20m_30m.bed.gz" > "${WORK}/c.bed"
cp "${FIX}/chipseq_ENCFF686KKV.chr21_20m_30m.bam" "${WORK}/t.bam"
cp "${FIX}/chipseq_ENCFF181CXT.chr21_20m_30m.bam" "${WORK}/c.bam"
cd "${WORK}"

# case NAME REFERENCE FORMAT CONTROL RAPID-EXTRA -- shared arguments
check_case() {
  local name=$1 ref=$2 fmt=$3 ctl=$4 extra=$5; shift 6
  local x=bam args=(); case "${fmt}" in BEDPE) x=bedpe ;; BED) x=bed ;; esac
  args=(-f "${fmt}" -t "t.${x}"); [[ "${ctl}" == c ]] && args+=(-c "c.${x}")
  [[ "${fmt}" == BED || "${fmt}" == BAM ]] && args+=(--nomodel --extsize 200)
  # A reference of MACS2 is the default, and each name of that mode must give
  # it. A reference of MACS3 3.1.0, as released or patched, needs --macs3
  # (--macs3-legacy-summits implies it).
  local modes=("${extra}") mode
  case "${ref}" in
    MACS2) modes=("" "--macs2" "--macs-version 3.0.3" "--macs-version 2.2.9.1") ;;
    *) [[ "${extra}" == *--macs3* ]] || modes=("${extra} --macs3") ;;
  esac
  if [[ "${UPDATE_GOLDENS:-0}" == 1 || "${UPDATE_GOLDENS:-0}:${ref}" == fixed:fixed ]]; then
    local program="${MACS2:-}"
    case "${ref}" in 3.1.0) program="${MACS3_310}" ;; fixed) program="${MACS3_FIXED:?}" ;; esac
    "${program}" callpeak ${args[@]+"${args[@]}"} "$@" -n x --outdir "ref_${name}" >ref.log 2>&1 || fail "reference for ${name}"
    mkdir -p "${GOLDEN}/${name}"; cp "ref_${name}"/x_{peaks.narrowPeak,summits.bed} "${GOLDEN}/${name}/"
  fi
  [[ -s "${GOLDEN}/${name}/x_peaks.narrowPeak" ]] || fail "${name}: the reference has no peaks"
  local t out files; for mode in "${modes[@]}"; do for t in 1 8; do
    out="${name}_${t}"; rm -rf "${out}"; mkdir -p "${out}"; files=(--outdir "${out}")
    [[ "${fmt}" == BAMPE || "${fmt}" == BEDPE ]] && files=(--macs3-frag-narrowpeak "${out}/x_peaks.narrowPeak" --macs3-frag-summits "${out}/x_summits.bed")
    # shellcheck disable=SC2086
    "${CLI}" ${args[@]+"${args[@]}"} "$@" ${mode} -n x ${files[@]+"${files[@]}"} --peak-caller-threads "${t}" >"${out}/log" 2>&1 || fail "${name}: exit $?"
    cmp "${out}/x_peaks.narrowPeak" "${GOLDEN}/${name}/x_peaks.narrowPeak" &&
      cmp "${out}/x_summits.bed" "${GOLDEN}/${name}/x_summits.bed" || fail "${name} differs from ${ref} at ${t} threads (${mode:-default})"
  done; done
  echo "PASS: ${name} equals ${ref}, $(wc -l < "${GOLDEN}/${name}/x_peaks.narrowPeak") rows"
}
for fmt in BAMPE BEDPE BED BAM; do
  for ctl in t c; do
    check_case "${fmt}_${ctl}_subpeaks" MACS2 "${fmt}" "${ctl}" --macs2 -- -g hs -q 0.05 --keep-dup all --call-summits
  done
done
check_case BED_archr MACS2 BED t --macs2 -- -g hs -q 0.1 --keep-dup all --call-summits --nolambda --shift -75
check_case BEDPE_pycistopic MACS2 BEDPE t --macs2 -- -g hs -q 0.05 --keep-dup all --call-summits --nolambda
check_case BEDPE_many_subpeaks MACS2 BEDPE t --macs2 -- -g 12000000 -p 0.05 --keep-dup all --call-summits --nolambda --min-length 200 --max-gap 150
for g in hs mm ce dm; do check_case "BEDPE_g_${g}" MACS2 BEDPE c --macs2 -- -g "${g}" -p 0.01 --keep-dup 1; done
# With --macs3 the subpeaks follow 3.1.0, with the smoothed slope computed
# exactly unless --macs3-legacy-summits is given. Every format has a case.
for spec in "BAMPE t -g hs -q 0.05 --min-length 100" "BEDPE t -g hs -q 0.05" "BEDPE c -g hs -q 0.05" "BED t -g hs -q 0.05" \
            "BED c -g hs -p 0.05 --min-length 150 --max-gap 75" "BAM t -g hs -p 0.05" "BAM c -g hs -p 0.05"; do
  read -r fmt ctl shared <<<"${spec}"; name="${fmt}_${ctl}"
  # shellcheck disable=SC2086
  check_case "${name}_summits_310" 3.1.0 "${fmt}" "${ctl}" --macs3-legacy-summits -- ${shared} --keep-dup all --call-summits
  # shellcheck disable=SC2086
  check_case "${name}_summits_fixed" fixed "${fmt}" "${ctl}" "" -- ${shared} --keep-dup all --call-summits
done
check_case BEDPE_default_subpeaks 3.1.0 BEDPE c --macs3-legacy-summits -- -g hs -q 0.05 --keep-dup all --call-summits
! cmp -s "${GOLDEN}/BEDPE_default_subpeaks/x_summits.bed" "${GOLDEN}/BEDPE_c_subpeaks/x_summits.bed" || fail "the two versions are not separated"
# Forty islands with two symmetric summits each. At each of the 80 summits the
# smoothed slope is exactly 0. MACS3's rule drops such a summit, and with the
# slope computed exactly every one is dropped on every machine: --macs3 writes
# the 40 rows of the patched MACS3. MACS2's rule keeps them: the default writes
# 80 rows.
zcat "${FIX}/symmetric_summits.bedpe.gz" > s.bedpe
sym=(-f BEDPE -t s.bedpe -g 1000000 -p 0.01 --min-length 50 --max-gap 100 --keep-dup all --nolambda --call-summits)
if [[ "${UPDATE_GOLDENS:-0}" == 1 || "${UPDATE_GOLDENS:-0}" == fixed ]]; then
  "${MACS3_FIXED:?}" callpeak ${sym[@]+"${sym[@]}"} -n x --outdir ref_sym >ref.log 2>&1 || fail "reference for the symmetric summits"
  mkdir -p "${GOLDEN}/symmetric_summits_fixed"; cp ref_sym/x_{peaks.narrowPeak,summits.bed} "${GOLDEN}/symmetric_summits_fixed/"
fi
for t in 1 8; do
  "${CLI}" ${sym[@]+"${sym[@]}"} --macs3 -n x --macs3-frag-narrowpeak sym.np --macs3-frag-summits sym.sm --peak-caller-threads "${t}" >log 2>&1 || fail "symmetric summits: exit $?"
  cmp sym.np "${GOLDEN}/symmetric_summits_fixed/x_peaks.narrowPeak" && cmp sym.sm "${GOLDEN}/symmetric_summits_fixed/x_summits.bed" ||
    fail "symmetric summits: --macs3 differs from the patched MACS3 at ${t} threads"
  "${CLI}" ${sym[@]+"${sym[@]}"} -n x --macs3-frag-narrowpeak sym2.np --macs3-frag-summits sym2.sm --peak-caller-threads "${t}" >log 2>&1 || fail "symmetric summits, default: exit $?"
  [[ "$(wc -l < sym.np)" -eq 40 && "$(wc -l < sym2.np)" -eq 80 ]] || fail "symmetric summits: $(wc -l < sym.np) rows with --macs3 and $(wc -l < sym2.np) by default, not 40 and 80"
done
echo "PASS: summits with a smoothed slope of exactly 0: --macs3 equals the patched MACS3 (40 rows), the default keeps all 80"
# The place of each of the 80 summits. The default mode computes the slope
# exactly, as --macs3 does, and MACS2's rules keep a summit of zero slope at the
# first of its two marks. MACS computes the slope in floating point, and its
# files at such summits depend on its linear algebra library and the processor
# (docs/methodology.md, section 8.1): the reference is the file that MACS3 3.0.3
# writes with OpenBLAS's Sandybridge kernels, one of them. Regenerate it with
#   UPDATE_GOLDENS=sym303 MACS3_303=/path/to/macs3-3.0.3
if [[ "${UPDATE_GOLDENS:-0}" == sym303 ]]; then
  OPENBLAS_CORETYPE=Sandybridge "${MACS3_303:?}" callpeak ${sym[@]+"${sym[@]}"} -n x --outdir ref_sym303 >ref.log 2>&1 || fail "MACS3 3.0.3 on the symmetric summits"
  mkdir -p "${GOLDEN}/symmetric_summits_macs303_sandybridge"; cp ref_sym303/x_{peaks.narrowPeak,summits.bed} "${GOLDEN}/symmetric_summits_macs303_sandybridge/"
fi
for t in 1 8; do
  "${CLI}" ${sym[@]+"${sym[@]}"} -n x --macs3-frag-narrowpeak symd.np --macs3-frag-summits symd.sm --peak-caller-threads "${t}" >log 2>&1 || fail "symmetric summits, default: exit $?"
  cmp symd.np "${GOLDEN}/symmetric_summits_macs303_sandybridge/x_peaks.narrowPeak" && cmp symd.sm "${GOLDEN}/symmetric_summits_macs303_sandybridge/x_summits.bed" ||
    fail "symmetric summits, default: differs from MACS3 3.0.3 with the Sandybridge kernels at ${t} threads"
done
echo "PASS: summits with a smoothed slope of exactly 0: the default mode writes the file of MACS3 3.0.3 with the Sandybridge kernels (80 rows)"
# --macs3-legacy-summits computes the slope in floating point as MACS3 does on
# OpenBLAS 0.3.34 with the Haswell kernels: numpy.linalg.pinv's weights on that
# library (src/savgol_openblas_haswell.inc) and that kernel's order of additions.
# The reference is the file MACS3 3.1.0 writes there, 55 of the 80 summits; with
# the Sandybridge kernels MACS3 3.1.0 writes 40 rows and with the Prescott
# kernels 52. Every build of RapidMACS has to write the 55. Regenerate with
#   UPDATE_GOLDENS=sym310 MACS3_310=/path/to/macs3-3.1.0   (NumPy 2.5.5's package)
if [[ "${UPDATE_GOLDENS:-0}" == sym310 ]]; then
  OPENBLAS_CORETYPE=Haswell "${MACS3_310:?}" callpeak ${sym[@]+"${sym[@]}"} -n x --outdir ref_sym310 >ref.log 2>&1 || fail "MACS3 3.1.0 on the symmetric summits"
  mkdir -p "${GOLDEN}/symmetric_summits_macs310_haswell"; cp ref_sym310/x_{peaks.narrowPeak,summits.bed} "${GOLDEN}/symmetric_summits_macs310_haswell/"
fi
ref="${GOLDEN}/symmetric_summits_macs310_haswell"
for t in 1 8; do
  "${CLI}" ${sym[@]+"${sym[@]}"} --macs3-legacy-summits -n x --macs3-frag-narrowpeak symb.np --macs3-frag-summits symb.sm --peak-caller-threads "${t}" >log 2>&1 || fail "symmetric summits, legacy: exit $?"
  cmp symb.np "${ref}/x_peaks.narrowPeak" && cmp symb.sm "${ref}/x_summits.bed" ||
    fail "symmetric summits, legacy: differs from MACS3 3.1.0 with the Haswell kernels at ${t} threads"
done
[[ "$(wc -l < symb.np)" -eq 55 ]] || fail "symmetric summits, legacy: $(wc -l < symb.np) rows, not 55"
echo "PASS: summits with a smoothed slope of exactly 0: --macs3-legacy-summits writes the file of MACS3 3.1.0 with the Haswell kernels (55 rows)"
# The option carries MACS3's weights for smoothing windows up to 1001 bp. A
# wider window is refused, not computed some other way; --macs3 takes it.
if "${CLI}" ${sym[@]+"${sym[@]}"} --min-length 1500 --macs3-legacy-summits -n x --macs3-frag-narrowpeak wide.np --macs3-frag-summits wide.sm >log 2>&1; then
  fail "--macs3-legacy-summits with a window of 1501 bp was not refused"
fi
grep -q -- "--macs3-legacy-summits: no weights for a smoothing window of 1501 bp" log || fail "no message for a window without weights: $(tail -n 2 log)"
"${CLI}" ${sym[@]+"${sym[@]}"} --min-length 1500 --macs3 -n x --macs3-frag-narrowpeak wide.np --macs3-frag-summits wide.sm >log 2>&1 || fail "--macs3 with a window of 1501 bp: exit $?"
"${CLI}" ${sym[@]+"${sym[@]}"} --min-length 1000 --macs3-legacy-summits -n x --macs3-frag-narrowpeak wide.np --macs3-frag-summits wide.sm >log 2>&1 || fail "--macs3-legacy-summits with a window of 1001 bp: exit $?"
echo "PASS: --macs3-legacy-summits takes windows up to 1001 bp and refuses a wider one in one line"
# --macs2-legacy-summits is the same floating-point slope under MACS2's rules.
# MACS2 2.2.9.1 and MACS3 3.0.3 compute the slope by the statements of 3.1.0,
# and NumPy 1.26.4 returns the same weights on OpenBLAS 0.3.34 with the Haswell
# kernels. The reference is the file MACS2 2.2.9.1 writes there, which is also
# MACS3 3.0.3's: the 80 summits, 30 of them one base from the default mode's.
# Regenerate with
#   UPDATE_GOLDENS=sym2 MACS2=/path/to/macs2   (2.2.9.1 on NumPy 1.26.4 and OpenBLAS 0.3.34)
if [[ "${UPDATE_GOLDENS:-0}" == sym2 ]]; then
  OPENBLAS_CORETYPE=Haswell "${MACS2:?}" callpeak ${sym[@]+"${sym[@]}"} -n x --outdir ref_sym2 >ref.log 2>&1 || fail "MACS2 on the symmetric summits"
  mkdir -p "${GOLDEN}/symmetric_summits_macs2_haswell"; cp ref_sym2/x_{peaks.narrowPeak,summits.bed} "${GOLDEN}/symmetric_summits_macs2_haswell/"
fi
ref="${GOLDEN}/symmetric_summits_macs2_haswell"
for t in 1 8; do
  "${CLI}" ${sym[@]+"${sym[@]}"} --macs2-legacy-summits -n x --macs3-frag-narrowpeak symc.np --macs3-frag-summits symc.sm --peak-caller-threads "${t}" >log 2>&1 || fail "symmetric summits, MACS2 legacy: exit $?"
  cmp symc.np "${ref}/x_peaks.narrowPeak" && cmp symc.sm "${ref}/x_summits.bed" ||
    fail "symmetric summits, MACS2 legacy: differs from MACS2 2.2.9.1 with the Haswell kernels at ${t} threads"
done
[[ "$(wc -l < symc.np)" -eq 80 ]] || fail "symmetric summits, MACS2 legacy: $(wc -l < symc.np) rows, not 80"
! cmp -s symc.sm symd.sm || fail "symmetric summits: --macs2-legacy-summits writes the default mode's file, so the test tests nothing"
echo "PASS: summits with a smoothed slope of exactly 0: --macs2-legacy-summits writes the file of MACS2 2.2.9.1 with the Haswell kernels (80 rows)"
if "${CLI}" ${sym[@]+"${sym[@]}"} --min-length 1500 --macs2-legacy-summits -n x --macs3-frag-narrowpeak wide.np --macs3-frag-summits wide.sm >log 2>&1; then
  fail "--macs2-legacy-summits with a window of 1501 bp was not refused"
fi
grep -q -- "--macs2-legacy-summits: no weights for a smoothing window of 1501 bp" log || fail "no message for a window without weights: $(tail -n 2 log)"
echo "PASS: --macs2-legacy-summits refuses a window wider than 1001 bp in one line"
# The older single-end path, the paths that also write bedGraphs, and no other
# options: --macs3 --call-summits is the same rule everywhere.
for rule in fixed 310; do
  flag=(--macs3); [[ "${rule}" == 310 ]] && flag=(--macs3-legacy-summits)
  "${CLI}" --macs-bed-input t.bed --macs-input-format BED --macs-bed-load-sort --nomodel --extsize 200 --keep-dup all --qvalue 0.05 \
    --effective-genome-size 2913022398 --call-summits ${flag[@]+"${flag[@]}"} --outdir "ls_${rule}" -n x >log 2>&1 || fail "load-and-sort path: exit $?"
  cmp "ls_${rule}/x_peaks.narrowPeak" "${GOLDEN}/BED_t_summits_${rule}/x_peaks.narrowPeak" || fail "load-and-sort path: ${rule} subpeaks"
  "${CLI}" -f BEDPE -t t.bedpe -c c.bedpe -g hs -q 0.05 --keep-dup all --call-summits ${flag[@]+"${flag[@]}"} -n x \
    --frag-lambda-bdg l.bdg --macs3-frag-narrowpeak np --macs3-frag-summits sm >log 2>&1 || fail "path with a bedGraph: exit $?"
  cmp np "${GOLDEN}/BEDPE_c_summits_${rule}/x_peaks.narrowPeak" || fail "path with a bedGraph: ${rule} subpeaks"
done
echo "PASS: the older single-end path and the path with a bedGraph take both rules"
# Length options; MACS2 and MACS3 agree on them.
for fmt in BAMPE BEDPE BED BAM; do
  length=400 gap=300; [[ "${fmt}" == BED ]] && length=250 gap=2000
  check_case "${fmt}_length" 3.1.0 "${fmt}" c "" -- -g hs -p 0.01 --keep-dup 1 --min-length "${length}"
  check_case "${fmt}_gap" 3.1.0 "${fmt}" c "" -- -g hs -p 0.01 --keep-dup 1 --max-gap "${gap}"
  check_case "${fmt}_zero" 3.1.0 "${fmt}" c "" -- -g hs -p 0.01 --keep-dup 1 --min-length 0 --max-gap 0
  for k in length gap; do
    ! cmp -s "${GOLDEN}/${fmt}_${k}/x_peaks.narrowPeak" "${GOLDEN}/${fmt}_zero/x_peaks.narrowPeak" ||
      fail "${fmt}_${k} is the same as the default, so it tests nothing"
  done
done
check_case BED_both_subpeaks MACS2 BED c --macs2 -- -g hs -p 0.01 --keep-dup 1 --min-length 150 --max-gap 75 --call-summits

# RapidMACS's longer names are the same settings.
for fmt in BAMPE BED; do
  x=bam; [[ "${fmt}" == BED ]] && x=bed
  base=(-f "${fmt}" -t "t.${x}" -c "c.${x}" -g hs --macs3 -p 0.01 --keep-dup 1 -n x); files=(--macs3-frag-narrowpeak long.np --macs3-frag-summits long.sm)
  [[ "${fmt}" == BED ]] && { base+=(--nomodel --extsize 200); files=(--outdir long); }
  length=400; [[ "${fmt}" == BED ]] && length=250
  "${CLI}" ${base[@]+"${base[@]}"} --bdgpeakcall-min-len "${length}" ${files[@]+"${files[@]}"} >log 2>&1 || fail "${fmt} --bdgpeakcall-min-len"
  got=long.np; [[ "${fmt}" == BED ]] && got=long/x_peaks.narrowPeak
  cmp "${got}" "${GOLDEN}/${fmt}_length/x_peaks.narrowPeak" || fail "${fmt}: --bdgpeakcall-min-len and --min-length differ"
done
# The Signac profile drops regions with a fold enrichment below 1, as MACS does.
signac=(--nomodel --extsize 200 --shift -100 --llocal 10000 --keep-dup 1 -p 0.1)
if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
  "${MACS2}" callpeak -t t.bed -f BED -g 2700000000 ${signac[@]+"${signac[@]}"} -n x --outdir ref_signac >ref.log 2>&1
  mkdir -p "${GOLDEN}/signac_p"; cp ref_signac/x_{peaks.narrowPeak,summits.bed} "${GOLDEN}/signac_p/"
fi
"${CLI}" --macs-profile signac-atac --macs-input-format BED --macs-bed-input t.bed -p 0.1 -n x --outdir sig \
  --macs-bed-peaks-out sig.np --macs-bed-summits-out sig.sm --macs-bed-summary sig.tsv >log 2>&1
cmp sig.np "${GOLDEN}/signac_p/x_peaks.narrowPeak" && cmp sig.sm "${GOLDEN}/signac_p/x_summits.bed" || fail "Signac profile with -p 0.1"
echo "PASS: the Signac profile with -p 0.1 equals MACS2, $(wc -l < sig.np) rows"
# The Signac profile and the older single-end path take them too.
"${CLI}" --macs-bed-input t.bed --macs-input-format BED --macs-bed-load-sort --nomodel --extsize 200 --qvalue 0.05 --keep-dup 1 \
  --outdir ls0 -n x >log 2>&1; "${CLI}" --macs-bed-input t.bed --macs-input-format BED --macs-bed-load-sort --nomodel --extsize 200 \
  --qvalue 0.05 --keep-dup 1 --min-length 400 --outdir ls1 -n x >log 2>&1
awk '$3-$2 >= 400' ls0/x_peaks.narrowPeak | cut -f1-3 | cmp - <(cut -f1-3 ls1/x_peaks.narrowPeak) || fail "load-and-sort path: --min-length 400"
[[ "$(wc -l < ls1/x_peaks.narrowPeak)" -lt "$(wc -l < ls0/x_peaks.narrowPeak)" ]] || fail "load-and-sort path: --min-length tests nothing"
echo "PASS: the length options reach every path under both names"

refuse() { local pattern=$1 rc=0; shift; "${CLI}" "$@" >log 2>&1 || rc=$?; [[ "${rc}" == 2 ]] && grep -q -- "${pattern}" log || fail "$*: exit ${rc}, message $(tail -1 log)"; }
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"b",1}' t.bedpe > t.frag
refuse "give one of them" -f BEDPE -t t.bedpe -g hs --macs2 --macs3 --macs3-frag-narrowpeak a --macs3-frag-summits b
refuse "give one of them" -f BEDPE -t t.bedpe -g hs --macs3 --macs-version 3.0.3 --macs3-frag-narrowpeak a --macs3-frag-summits b
refuse "--macs-version requires 2.2.9.1, 3.0.3 or 3.1.0" -f BEDPE -t t.bedpe -g hs --macs-version 3.0.4 --macs3-frag-narrowpeak a --macs3-frag-summits b
refuse "give one of them" -f BEDPE -t t.bedpe -g hs --call-summits --macs2 --macs3-legacy-summits --macs3-frag-narrowpeak a --macs3-frag-summits b
refuse "give one of them" -f BEDPE -t t.bedpe -g hs --call-summits --macs3 --macs2-legacy-summits --macs3-frag-narrowpeak a --macs3-frag-summits b
refuse "give one of them" -f BEDPE -t t.bedpe -g hs --call-summits --macs3-legacy-summits --macs2-legacy-summits --macs3-frag-narrowpeak a --macs3-frag-summits b
"${CLI}" -f BEDPE -t t.bedpe -g hs --macs2-legacy-summits --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
grep -q -- "--macs2-legacy-summits has no effect without --call-summits" log || fail "no message for --macs2-legacy-summits alone"
"${CLI}" -f BEDPE -t t.bedpe -g hs --macs3-legacy-summits --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
grep -q -- "--macs3-legacy-summits has no effect without --call-summits" log || fail "no message for --macs3-legacy-summits alone"
"${CLI}" -f BEDPE -t t.bedpe -g hs --call-summits --macs3-legacy-summits --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
! grep -q "no effect" log || fail "a message that --macs3-legacy-summits has no effect where it has one"
# --exact-rounding: the smoothed slope as an exact sum on every window and pileup. It is refused with the two
# options that compute the slope in floating point. On a pileup of whole numbers the running sum is exact, so the
# files are those written without the option.
refuse "give one of them" -f BEDPE -t t.bedpe -g hs --call-summits --exact-rounding --macs2-legacy-summits --macs3-frag-narrowpeak a --macs3-frag-summits b
refuse "give one of them" -f BEDPE -t t.bedpe -g hs --call-summits --exact-rounding --macs3-legacy-summits --macs3-frag-narrowpeak a --macs3-frag-summits b
"${CLI}" -f BEDPE -t t.bedpe -g hs --exact-rounding --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
grep -q -- "--exact-rounding has no effect without --call-summits" log || fail "no message for --exact-rounding alone"
for m in --macs2 --macs3; do
  "${CLI}" -f BEDPE -t t.bedpe -g hs --call-summits "${m}" -n x --macs3-frag-narrowpeak er0.np --macs3-frag-summits er0.sm >log 2>&1 || fail "--call-summits ${m}: exit $?"
  "${CLI}" -f BEDPE -t t.bedpe -g hs --call-summits "${m}" --exact-rounding -n x --macs3-frag-narrowpeak er1.np --macs3-frag-summits er1.sm >log 2>&1 || fail "--call-summits ${m} --exact-rounding: exit $?"
  ! grep -q "no effect" log || fail "a message that --exact-rounding has no effect where it has one"
  [[ -s er0.np ]] || fail "--call-summits ${m}: no peaks, so the test tests nothing"
  cmp er0.np er1.np && cmp er0.sm er1.sm || fail "--call-summits ${m} --exact-rounding: another file on a pileup of whole numbers"
done
echo "PASS: --exact-rounding is refused with the legacy-summits options and writes the same files on a pileup of whole numbers, in both modes"
refuse "not available for single-end input" -f BED -t t.bed -g hs --nomodel --bdgpeakcall-max-gap 0
for o in --min-length --max-gap --bdgpeakcall-min-len --bdgpeakcall-max-gap; do for v in 1e3 10x abc "" -5; do
  refuse "Invalid value for ${o}: ${v}" -f BAMPE -t t.bam -g hs "${o}" "${v}" --macs3-frag-narrowpeak a --macs3-frag-summits b; done; done
# The names of genome sizes: MACS2's by default, MACS3's with --macs3 and for
# fragment files, which MACS2 does not read. The option may stand anywhere.
for spec in "hs 2700000000 2913022398" "mm 1870000000 2652783500" "ce 90000000 100286401" "dm 120000000 142573017" "5e6 5000000 5000000"; do
  read -r g size size3 <<<"${spec}"
  for order in "-g ${g}" "--macs2 -g ${g}" "-g ${g} --macs2" "-g ${g} --macs-version 3.0.3" "--macs-version 2.2.9.1 -g ${g}"; do
    "${CLI}" -f BEDPE -t t.bedpe ${order} -p 0.01 --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
    grep -q "output as MACS2 2.2.9.1 and MACS3 3.0.3 .*effective genome size ${size}\$" log || fail "${order} does not report ${size}: $(head -1 log)"; done
  for order in "--macs3 -g ${g}" "-g ${g} --macs3" "-g ${g} --macs-version 3.1.0"; do
    "${CLI}" -f BEDPE -t t.bedpe ${order} -p 0.01 --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
    grep -q "output as MACS3 3.1.0 .*effective genome size ${size3}\$" log || fail "${order} does not report ${size3}: $(head -1 log)"; done
  for order in "-g ${g}" "--macs2 -g ${g}" "--macs3 -g ${g}"; do
    "${CLI}" -f FRAG -t t.frag ${order} -p 0.01 --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
    grep -q "effective genome size ${size3}\$" log || fail "FRAG ${order} does not report ${size3}: $(head -1 log)"; done
done
"${CLI}" -f BEDPE -t t.bedpe -p 0.01 --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
grep -q "effective genome size 2700000000\$" log || fail "the default genome size is not MACS2's hs"
"${CLI}" -f FRAG -t t.frag -p 0.01 --macs3-frag-narrowpeak a --macs3-frag-summits b >log 2>&1
grep -q "output as MACS3 3.0.3 on fragment files .*effective genome size 2913022398\$" log || fail "a fragment file does not follow MACS3 3.0.3"
echo "PASS: each mode reports its version and genome size; two versions at once are refused"
