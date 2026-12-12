#!/usr/bin/env bash
# Streamed BEDPE, and fragment files with and without a control, against frozen
# MACS3 references. BEDPE: 3.0.3 and 3.1.0 write the same files. Fragment files:
# 3.0.3 by default and 3.1.0 with --macs3; with a control 3.1.0 in both modes,
# because 3.0.3 reads those windows through a strided array. A reference of
# 3.1.0 is called with --macs3. A reference of 3.0.3 is the default; where its
# command has -g hs on BEDPE, RapidMACS gets 2913022398, the size MACS3 reads
# for that name (the default mode reads MACS2's). The
# cases with a small genome size put windows under the genome background, where
# a boundary can leave treatment and background unchanged and still move a
# summit. Regenerate the references with
#   UPDATE_GOLDENS=1 MACS3=/path/to/macs3-3.0.3 MACS3_310=/path/to/macs3-3.1.0 \
#     MACS3_FIXED=/path/to/macs3-main-with-paper/macs3-1479c3c-summit-slope.patch
# or, for the references of the patched MACS3 alone, with
#   UPDATE_GOLDENS=fixed MACS3_FIXED=/path/to/that/macs3
set -euo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/portable.sh"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CLI="${RAPIDMACS:-${REPO_ROOT}/bin/rapidmacs}"
GOLDEN="${REPO_ROOT}/tests/golden/text_fragments"
FIX="${REPO_ROOT}/tests/fixtures"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rapidmacs_text_fragments.XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT
if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
  [[ "$("${MACS3:?}" --version)" == 'macs3 3.0.3' && "$("${MACS3_310:?}" --version)" == 'macs3 3.1.0' ]]
fi
fail() { echo "FAIL: $*" >&2; exit 1; }

zcat "${FIX}/pe_fragments_t.chr21_20m_24m.bedpe.gz" > "${WORK}/t.bedpe"
zcat "${FIX}/pe_fragments_c.chr21_20m_24m.bedpe.gz" > "${WORK}/c.bedpe"
for x in t c; do
  uniq "${WORK}/${x}.bedpe" | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"b",1}' > "${WORK}/${x}.frag"
  shuf --random-source=<(yes) "${WORK}/${x}.bedpe" > "${WORK}/${x}.shuffled.bedpe"
  shuf --random-source=<(yes) "${WORK}/${x}.frag" > "${WORK}/${x}.shuffled.frag"
  # Counts that grow with the fragment length: the mean over rows and the mean
  # over counted fragments are then far apart.
  awk 'BEGIN{OFS="\t"}{$5 = ($3-$2 > 200) ? 2+$3%7 : 1; print}' "${WORK}/${x}.frag" > "${WORK}/${x}.wfrag"
  shuf --random-source=<(yes) "${WORK}/${x}.wfrag" > "${WORK}/${x}.shuffled.wfrag"
done

same() {  # directory golden label
  cmp "$1/x.narrowPeak" "${GOLDEN}/$2/x_peaks.narrowPeak" &&
    cmp "$1/x.summits.bed" "${GOLDEN}/$2/x_summits.bed" || fail "$3 differs from MACS3 ($2)"
}

# check_case golden macs3-version extension control? option? arguments...
check_case() {
  local name=$1 version=$2 ext=$3 ctl=$4 opt=$5; shift 5
  local fmt; fmt="$(printf %s "${ext}" | tr a-z A-Z)"; local extra=() macs=() rapid=() cargs=()
  [[ "${ext}" == wfrag ]] && fmt=FRAG
  # The fragment-file references were made with a minimum length of 200 and a gap of 30,
  # RapidMACS's default through 1.2.6. Both programs are given them; MACS3's own default
  # on fragment files is tested in run_frag_barcodes.sh.
  [[ "${fmt}" == FRAG ]] && { macs=(--min-length 200 --max-gap 30); }
  # MACS3 and RapidMACS name the paired-end window options differently.
  local windows=() w cut=(${CUT:--q 0.05})
  for w in ${WINDOWS:-}; do macs+=("--${w%%=*}" "${w#*=}"); windows+=("--frag-lambda-${w%%=*}" "${w#*=}"); done
  rapid=(${windows[@]+"${windows[@]}"} ${RAPID:-})
  [[ "${fmt}" == FRAG ]] && rapid+=(--min-length 200 --max-gap 30)
  local flag=""
  case "${opt}" in
    old) flag=--macs3-frag-summit-parity; rapid+=("${flag}") ;;
    new) flag=--no-macs3-frag-summit-parity; rapid+=("${flag}") ;;
    def) flag=macs3-frag-summit-parity ;;
    *) fail "unknown option set ${opt}" ;;
  esac
  local rargs=("$@") i
  case "${version}" in
    3.1.0|fixed) [[ "${BOTH_MODES:-0}" == 1 ]] || rapid+=(--macs3) ;;
    *) if [[ "${fmt}" != FRAG ]]; then
         for i in "${!rargs[@]}"; do [[ "${rargs[i]}" == hs ]] && rargs[i]=2913022398; done
       fi ;;
  esac
  if [[ "${UPDATE_GOLDENS:-0}" == 1 || "${UPDATE_GOLDENS:-0}:${version}" == fixed:fixed ]]; then
    local v
    local versions=(3.0.3 3.1.0); [[ "${version}" == fixed ]] && versions=(fixed)
    for v in ${versions[@]+"${versions[@]}"}; do
      local bin="${MACS3:-}"
      case "${v}" in 3.1.0) bin="${MACS3_310}" ;; fixed) bin="${MACS3_FIXED:?}" ;; esac
      [[ "${ctl}" == - ]] || cargs=(-c "${WORK}/c.${ext}")
      # MACS3 3.0.3 leaves a file (tmp_b_c.txt) in the working directory.
      cd "${WORK}"; "${bin}" callpeak -f "${fmt}" -t "${WORK}/t.${ext}" ${cargs[@]+"${cargs[@]}"} ${cut[@]+"${cut[@]}"} -n x "$@" ${macs[@]+"${macs[@]}"} \
        --outdir "${WORK}/ref_${name}_${v}" >"${WORK}/ref.log" 2>&1 || fail "MACS3 ${v} on ${name}"
      cd "${REPO_ROOT}"
    done
    mkdir -p "${GOLDEN}/${name}"
    cp "${WORK}/ref_${name}_${version}/x_peaks.narrowPeak" "${WORK}/ref_${name}_${version}/x_summits.bed" \
      "${GOLDEN}/${name}/"
    # BEDPE references must not depend on the version, except for subpeaks.
    [[ "${fmt}" == FRAG || "$*" == *--call-summits* ]] || cmp "${WORK}/ref_${name}_3.0.3/x_summits.bed" "${WORK}/ref_${name}_3.1.0/x_summits.bed"
  fi
  [[ -s "${GOLDEN}/${name}/x_peaks.narrowPeak" ]] || fail "${name}: the reference has no peaks"
  local variant
  for variant in t1 t4 t24 shuffled tracks; do
    local out="${WORK}/${name}_${opt}_${variant}" t="${WORK}/t.${ext}" c="${WORK}/c.${ext}" more=()
    mkdir -p "${out}"
    case "${variant}" in
      t*[0-9]) more=(--peak-caller-threads "${variant#t}") ;;
      shuffled) t="${WORK}/t.shuffled.${ext}"; c="${WORK}/c.shuffled.${ext}"; more=(--peak-caller-threads 4) ;;
      tracks) more=(--frag-lambda-bdg "${out}/l.bdg" --peak-caller-threads 4) ;;
    esac
    cargs=(); [[ "${ctl}" == - ]] || cargs=(-c "${c}")
    "${CLI}" -f "${fmt}" -t "${t}" ${cargs[@]+"${cargs[@]}"} ${cut[@]+"${cut[@]}"} -n x "${rargs[@]}" ${rapid[@]+"${rapid[@]}"} ${more[@]+"${more[@]}"} \
      --macs3-frag-narrowpeak "${out}/x.narrowPeak" --macs3-frag-summits "${out}/x.summits.bed" \
      >"${out}/log" 2>&1 || fail "${name} ${opt} ${variant}: exit $?"
    same "${out}" "${name}" "${name} ${opt} ${variant}"
    # Only a fragment file without a control and without --call-summits has a
    # second summit rule.
    local want=0 have=0
    [[ "${opt}" != def && ! ( "${fmt}" == FRAG && "${ctl}" == - && "$*" != *--call-summits* ) ]] && want=1
    grep -q -- "${flag} has no effect" "${out}/log" && have=1
    [[ "${want}" == "${have}" ]] || fail "${name} ${opt} ${variant}: message about the option ${have}, want ${want}"
    if [[ "${fmt}" == BEDPE || "${ctl}" != - ]]; then
      case "${variant}" in
        t*[0-9]) grep -q "pieces, [0-9]* readers" "${out}/log" || fail "${name} ${variant} was not streamed" ;;
        shuffled) grep -q "out of coordinate order.*falling back" "${out}/log" || fail "${name}: no fallback message" ;;
      esac
    fi
  done
  echo "PASS: ${fmt} ${name} (MACS3 ${version}) ${opt}: $(wc -l < "${GOLDEN}/${name}/x_peaks.narrowPeak") peaks at 1, 4 and 24 threads, shuffled, and with a bedGraph"
}

for opt in def old; do
  check_case bedpe_t_1 3.0.3 bedpe - "${opt}" -g hs --keep-dup 1
  check_case bedpe_tc_1 3.0.3 bedpe c "${opt}" -g hs --keep-dup 1
  check_case bedpe_tc_3 3.0.3 bedpe c "${opt}" -g hs --keep-dup 3
  check_case bedpe_tc_all 3.0.3 bedpe c "${opt}" -g hs --keep-dup all
  check_case bedpe_t_low 3.0.3 bedpe - "${opt}" -g 1500000 --keep-dup 1
  check_case bedpe_tc_low 3.0.3 bedpe c "${opt}" -g 1500000 --keep-dup 1
  check_case frag_tc 3.1.0 frag c "${opt}" -g hs
  check_case frag_tc_low 3.1.0 frag c "${opt}" -g 1500000
  check_case frag_tc_mid 3.1.0 frag c "${opt}" -g 4000000
  # MACS3 takes the fragment length from the rows, whatever their counts.
  check_case wfrag_tc 3.1.0 wfrag c "${opt}" -g hs
  check_case wfrag_tc_low 3.1.0 wfrag c "${opt}" -g 4000000
done
# Odd windows: twice half the width for BEDPE, exactly the width for fragment
# files, in both MACS3 versions. Through 1.1.2 a call without a control used
# the exact width for BEDPE and BAMPE too, and divided peaks by the other one.
export WINDOWS="llocal=10001"
for opt in def old; do
  check_case bedpe_t_odd 3.0.3 bedpe - "${opt}" -g hs --keep-dup 1
  check_case bedpe_tc_odd 3.0.3 bedpe c "${opt}" -g hs --keep-dup 1
  check_case frag_tc_odd 3.1.0 frag c "${opt}" -g hs
done
CUT="-p 0.01" check_case frag_t_odd_303 3.0.3 frag - old -g hs
CUT="-p 0.01" check_case frag_t_odd_303 3.0.3 frag - def -g hs
CUT="-p 0.01" check_case frag_t_odd_310 3.1.0 frag - def -g hs
WINDOWS="llocal=4999 slocal=999" check_case bedpe_tc_odd2 3.0.3 bedpe c def -g hs --keep-dup 1
unset WINDOWS
BAM="${FIX}/chipseq_ENCFF686KKV.chr21_20m_30m.bam"
if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
  for v in 3.0.3 3.1.0; do
    bin="${MACS3}"; [[ "${v}" == 3.1.0 ]] && bin="${MACS3_310}"
    (cd "${WORK}" && "${bin}" callpeak -f BAMPE -t "${BAM}" -g hs -q 0.05 --keep-dup 1 -n x --llocal 10001 \
      --outdir "ref_bampe_${v}" >ref.log 2>&1)
  done
  cmp "${WORK}/ref_bampe_3.0.3/x_summits.bed" "${WORK}/ref_bampe_3.1.0/x_summits.bed"
  mkdir -p "${GOLDEN}/bampe_t_odd"
  cp "${WORK}"/ref_bampe_3.0.3/x_{peaks.narrowPeak,summits.bed} "${GOLDEN}/bampe_t_odd/"
fi
for threads in 1 8; do
  out="${WORK}/bampe_odd_${threads}"; mkdir -p "${out}"
  "${CLI}" -f BAMPE -t "${BAM}" -g 2913022398 -q 0.05 --keep-dup 1 -n x --frag-lambda-llocal 10001 \
    --peak-caller-threads "${threads}" --macs3-frag-narrowpeak "${out}/x.narrowPeak" \
    --macs3-frag-summits "${out}/x.summits.bed" >"${out}/log" 2>&1
  same "${out}" bampe_t_odd "BAMPE with an odd local window, ${threads} threads"
done
# The background bedGraph written without peaks uses the same window. It is
# computed in double precision, so a last digit may differ.
for with in no yes; do
  files=(); [[ "${with}" == yes ]] && files=(--macs3-frag-narrowpeak "${WORK}/np" --macs3-frag-summits "${WORK}/sm" -q 0.05)
  "${CLI}" -f BEDPE -t "${WORK}/t.bedpe" -g hs --keep-dup 1 --frag-lambda-llocal 10001 \
    --frag-lambda-bdg "${WORK}/lambda_${with}.bdg" ${files[@]+"${files[@]}"} >"${WORK}/log" 2>&1
done
differ="$(diff "${WORK}/lambda_no.bdg" "${WORK}/lambda_yes.bdg" | grep -c '^<' || true)"
(( differ < 20 && $(wc -l < "${WORK}/lambda_yes.bdg") > 10000 )) ||
  fail "the background bedGraph with and without peaks differs in ${differ} lines"
echo "PASS: BAMPE with an odd local window: $(wc -l < "${GOLDEN}/bampe_t_odd/x_peaks.narrowPeak") peaks"

check_case frag_t_low_303 3.0.3 frag - old -g 1500000
check_case frag_t_low_303 3.0.3 frag - def -g 1500000
check_case frag_t_low_310 3.1.0 frag - def -g 1500000
# The option that names the default, where there are two rules and where not.
check_case frag_t_low_310 3.1.0 frag - new -g 1500000
check_case bedpe_tc_low 3.0.3 bedpe c new -g 1500000 --keep-dup 1
check_case frag_tc_low 3.1.0 frag c new -g 1500000
RAPID=--macs3-legacy-summits CUT="-p 0.01" check_case frag_t_sub 3.1.0 frag - new -g 4000000 --call-summits
# The default on a fragment file with --call-summits: the subpeaks of MACS3 3.0.3.
CUT="-p 0.01" check_case frag_t_sub_303 3.0.3 frag - def -g 4000000 --call-summits
# A fragment file with a control follows 3.1.0 in the default mode too, with and
# without --call-summits: MACS2 does not read it, and 3.0.3 differs.
BOTH_MODES=1 check_case frag_tc_low 3.1.0 frag c def -g 1500000
BOTH_MODES=1 check_case frag_tc_sub_fixed fixed frag c def -g hs --call-summits
# --call-summits follows 3.1.0 for every format, with the smoothed slope computed
# exactly unless --macs3-legacy-summits is given; 3.0.3 differs on each of these.
# For fragment files without a control it decides the summit rule alone.
for rule in 3.1.0 fixed; do
  suffix=""; RAPID=--macs3-legacy-summits; [[ "${rule}" == fixed ]] && { suffix=_fixed; RAPID=""; }
  export RAPID
  for opt in def old; do
    check_case "bedpe_t_sub${suffix}" "${rule}" bedpe - "${opt}" -g hs --keep-dup all --call-summits
    check_case "bedpe_tc_sub${suffix}" "${rule}" bedpe c "${opt}" -g hs --keep-dup all --call-summits
    check_case "bedpe_t_sub_nl${suffix}" "${rule}" bedpe - "${opt}" -g 12000000 --keep-dup all --call-summits --nolambda
    check_case "frag_tc_sub${suffix}" "${rule}" frag c "${opt}" -g hs --call-summits
    CUT="-p 0.01" check_case "frag_t_sub${suffix}" "${rule}" frag - "${opt}" -g 4000000 --call-summits
  done
done
unset RAPID
# The two summit rules of fragment files differ on this input, and fragment
# files with a control differ between the two MACS3 versions.
! cmp -s "${GOLDEN}/frag_t_low_303/x_summits.bed" "${GOLDEN}/frag_t_low_310/x_summits.bed" ||
  fail "the fragment case does not separate the two rules"

common=(-f BEDPE -g hs -q 0.05 --keep-dup 1 -n x)
run() {  # name arguments...
  local out="${WORK}/$1"; shift; mkdir -p "${out}"
  "${CLI}" ${common[@]+"${common[@]}"} --macs3-frag-narrowpeak "${out}/x.narrowPeak" \
    --macs3-frag-summits "${out}/x.summits.bed" "$@" >"${out}/log" 2>&1
}
# Gzip, BGZF and standard input.
gzip -c "${WORK}/t.bedpe" > "${WORK}/t.bedpe.gz"
run gz -t "${WORK}/t.bedpe.gz" -c "${FIX}/pe_fragments_c.chr21_20m_24m.bedpe.gz" --peak-caller-threads 4
same "${WORK}/gz" bedpe_tc_1 "gzip"
zcat "${FIX}/pe_fragments_t.chr21_20m_24m.bedpe.gz" | run stdin -t - -c "${WORK}/c.bedpe" --peak-caller-threads 4
same "${WORK}/stdin" bedpe_tc_1 "standard input"
if command -v bgzip >/dev/null; then
  bgzip -c "${WORK}/t.bedpe" > "${WORK}/t.bgz"; bgzip -c "${WORK}/c.bedpe" > "${WORK}/c.bgz"
  run bgz -t "${WORK}/t.bgz" -c "${WORK}/c.bgz" --peak-caller-threads 8
  same "${WORK}/bgz" bedpe_tc_1 "BGZF"
fi
echo "PASS: BEDPE from gzip, BGZF and standard input"

# Several BEDPE files per role are pooled with one duplicate cap.
for x in t c; do
  awk -v o="${WORK}/${x}" '{print > (o (NR % 2) ".bedpe")}' "${WORK}/${x}.bedpe"
done
run pool -t "${WORK}/t0.bedpe" "${WORK}/t1.bedpe" -c "${WORK}/c0.bedpe" "${WORK}/c1.bedpe" --peak-caller-threads 4
same "${WORK}/pool" bedpe_tc_1 "pooled BEDPE files"
if "${CLI}" -f FRAG -t "${WORK}/t.frag" "${WORK}/t.frag" -c "${WORK}/c.frag" -g hs \
  --macs3-frag-narrowpeak "${WORK}/y" --macs3-frag-summits "${WORK}/z" >"${WORK}/log" 2>&1; then
  fail "several fragment files per role were accepted"
fi
grep -q "Several FRAG files per role are not supported" "${WORK}/log"
echo "PASS: several BEDPE files are pooled; several fragment files are refused"

# A malformed line is skipped, counted and shown.
{ sed -n 1,500p "${WORK}/t.bedpe"; printf 'chr21\t20100000\t20099000\nchr21\tx\t5\n'; sed -n '501,$p' "${WORK}/t.bedpe"; } > "${WORK}/bad.bedpe"
run bad -t "${WORK}/bad.bedpe" -c "${WORK}/c.bedpe" --peak-caller-threads 4
same "${WORK}/bad" bedpe_tc_1 "BEDPE with two malformed lines"
grep -q "2 BEDPE lines in the" "${WORK}/bad/log" || fail "malformed lines are not counted"
grep -q "20099000" "${WORK}/bad/log" || fail "malformed lines are not shown"
echo "PASS: malformed BEDPE lines are skipped, counted and shown"
