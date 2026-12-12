#!/usr/bin/env bash
# Selection of fragments by barcode on FRAG peak calls (--barcodes, and --cells as
# its alias on FRAG input) against frozen MACS3 references: 3.0.4 for the default
# mode and 3.1.0 for --macs3 (with a control, 3.1.0 in both modes). MACS3 reads
# the fragment length from every row of the file, before it selects, and uses it
# for the default peak length and gap; the subsets here have means far from it.
# Also: plain, gzip and BGZF input, 1 and 8 threads, unsorted input, counts above
# one with and without --max-count, explicit --min-length and --max-gap, -B (both
# tracks, also with --SPMR), and the calls that must be refused. Without a list:
# MACS3's default length and gap (the mean length of the file's rows) and MACS3's
# output names (-n and --outdir alone ask for the peak call). Regenerate the
# references with
#   UPDATE_GOLDENS=1 MACS3=/path/to/macs3-3.0.4 MACS3_310=/path/to/macs3-3.1.0 tests/run_frag_barcodes.sh
# The fixture (tests/fixtures/frag_barcodes) is synthetic: four groups of barcodes with
# mean fragment lengths of about 110, 320, 190 and 250 bp, counts of 1 to 3.
set -euo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/portable.sh"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CLI="${RAPIDMACS:-${REPO_ROOT}/bin/rapidmacs}"
GOLDEN="${REPO_ROOT}/tests/golden/frag_barcodes"
FIX="${REPO_ROOT}/tests/fixtures/frag_barcodes"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rapidmacs_frag_barcodes.XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT
if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
  [[ "$("${MACS3:?}" --version)" == 'macs3 3.0.4' && "$("${MACS3_310:?}" --version)" == 'macs3 3.1.0' ]]
fi
fail() { echo "FAIL: $*" >&2; exit 1; }

# One treatment and one control file in three encodings, and a shuffled one.
cp "${FIX}/fragments.tsv.gz" "${WORK}/t.bgzf"
cp "${FIX}/control.tsv.gz" "${WORK}/c.bgzf"
for x in t c; do
  src="${FIX}/fragments.tsv.gz"; [[ "${x}" == c ]] && src="${FIX}/control.tsv.gz"
  zcat "${src}" > "${WORK}/${x}.plain"
  gzip -c "${WORK}/${x}.plain" > "${WORK}/${x}.gzip"
  shuf --random-source=<(yes) "${WORK}/${x}.plain" > "${WORK}/${x}.shuffled"
done
# MACS3's d: the mean over the rows of the whole file, truncated.
D="$(awk '{n++; s+=$3-$2} END{printf "%d", s/n}' "${WORK}/t.plain")"
G=(-f FRAG -g 7000000 -q 0.05)

# check_case NAME VERSION LIST MAX_COUNT CONTROL(c or -) [extra arguments for both programs]
check_case() {
  local name=$1 version=$2 list=$3 maxc=$4 ctl=$5; shift 5
  local extra=("$@") macs=() rapid=() cargs=()
  [[ "${maxc}" == 0 ]] || { macs+=(--max-count "${maxc}"); rapid+=(--frag-pileup-max-count "${maxc}"); }
  local modes=("") ; [[ "${version}" == 3.1.0 ]] && modes=(--macs3)
  [[ "${ctl}" == c ]] && modes=("" --macs3)         # a control follows 3.1.0 in both modes
  if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
    local bin="${MACS3}"; [[ "${version}" == 3.1.0 ]] && bin="${MACS3_310}"
    local cref=(); [[ "${ctl}" == c ]] && cref=(-c "${FIX}/control.tsv.gz")
    (cd "${WORK}" && "${bin}" callpeak "${G[@]}" ${macs[@]+"${macs[@]}"} -t "${FIX}/fragments.tsv.gz" ${cref[@]+"${cref[@]}"} \
       --barcodes "${FIX}/bc_${list}.txt" ${extra[@]+"${extra[@]}"} -n x --outdir "${WORK}/ref_${name}" >"${WORK}/ref.log" 2>&1) ||
      fail "MACS3 ${version} on ${name}"
    mkdir -p "${GOLDEN}/${name}"
    cp "${WORK}/ref_${name}/x_peaks.narrowPeak" "${WORK}/ref_${name}/x_summits.bed" "${GOLDEN}/${name}/"
  fi
  [[ -s "${GOLDEN}/${name}/x_peaks.narrowPeak" ]] || fail "${name}: the reference has no peaks"
  local mode variant
  for mode in "${modes[@]}"; do
    for variant in bgzf_t1 bgzf_t8 gzip_t1 gzip_t8 plain_t8 shuffled_t8 alias_t1; do
      local enc=${variant%%_*} thr=${variant##*_t} opt=--barcodes out="${WORK}/${name}_${mode#--}_${variant}"
      mkdir -p "${out}"
      [[ "${enc}" == alias ]] && { enc=bgzf; opt=--cells; }
      cargs=(); [[ "${ctl}" == c ]] && cargs=(-c "${WORK}/c.${enc}")
      "${CLI}" "${G[@]}" ${rapid[@]+"${rapid[@]}"} ${mode:+"${mode}"} --peak-caller-threads "${thr}" -t "${WORK}/t.${enc}" \
        ${cargs[@]+"${cargs[@]}"} "${opt}" "${FIX}/bc_${list}.txt" ${extra[@]+"${extra[@]}"} -n x \
        --macs3-frag-narrowpeak "${out}/x.narrowPeak" --macs3-frag-summits "${out}/x.summits.bed" \
        >"${out}/log" 2>&1 || fail "${name} ${mode} ${variant}: exit $?"
      cmp "${out}/x.narrowPeak" "${GOLDEN}/${name}/x_peaks.narrowPeak" || fail "${name} ${mode} ${variant}: narrowPeak differs from MACS3 ${version}"
      cmp "${out}/x.summits.bed" "${GOLDEN}/${name}/x_summits.bed" || fail "${name} ${mode} ${variant}: summits differ from MACS3 ${version}"
      if [[ "${extra[*]-}" != *--min-length* ]]; then
        grep -q "minimum peak length ${D}, maximum gap ${D}" "${out}/log" ||
          fail "${name} ${mode} ${variant}: the peak length and gap are not those of the whole file (${D})"
      fi
    done
  done
  echo "PASS: ${name} (MACS3 ${version}${ctl:+, control ${ctl}}): $(wc -l < "${GOLDEN}/${name}/x_peaks.narrowPeak") peaks; narrowPeak and summits byte-identical, ${#modes[@]} mode(s) x 7 inputs"
}

# Subsets whose own mean fragment length is far from that of the whole file.
check_case t_A_mc1_304 3.0.4 A 1 -
check_case t_B_mc0_304 3.0.4 B 0 -
check_case t_AC_mc2_304 3.0.4 AC 2 -
check_case t_A_mc1_310 3.1.0 A 1 -
check_case t_B_mc2_310 3.1.0 B 2 -
check_case tc_AC_mc1_310 3.1.0 AC 1 c
check_case tc_B_mc0_310 3.1.0 B 0 c
# Explicit values win over the derived ones.
check_case t_A_mc1_override_304 3.0.4 A 1 - --min-length 150 --max-gap 40
check_case t_B_mc1_override_310 3.1.0 B 1 - --min-length 150
check_case t_A_mc0_summits_304 3.0.4 A 0 - --call-summits

# -B with a list: peaks, summits and both tracks are those of MACS3 on the same call.
# The digests of MACS3's four files are kept, not the files. On fragment files MACS3
# does not end the background window at the start of a chromosome and writes negative
# coordinates in control_lambda there, so these calls take the rows that start at
# 6 kb or more, which the 10 kb window around them does not carry past the start.
TRACK_FILES=(x_peaks.narrowPeak x_summits.bed x_treat_pileup.bdg x_control_lambda.bdg)
TRACK_INPUTS=(gz_1 plain_8)
for x in t c; do
  awk '$2 >= 6000' "${WORK}/${x}.plain" > "${WORK}/${x}6k.plain"
  gzip -c "${WORK}/${x}6k.plain" > "${WORK}/${x}6k.gz"
  if command -v bgzip >/dev/null; then bgzip -c "${WORK}/${x}6k.plain" > "${WORK}/${x}6k.bgzf"; fi
done
if command -v bgzip >/dev/null; then TRACK_INPUTS+=(bgzf_8); fi
sha() {
  python3 -c 'import hashlib, sys
for p in sys.argv[1:]:
    print(hashlib.sha256(open(p, "rb").read()).hexdigest(), p.rsplit("/", 1)[-1])' "$@"
}
# check_tracks NAME VERSION LIST CONTROL(c or -) [extra arguments for both programs]
check_tracks() {
  local name=$1 version=$2 list=$3 ctl=$4; shift 4
  local extra=("$@") modes=("") cargs=() mode variant enc thr out
  [[ "${version}" == 3.1.0 ]] && modes=(--macs3)
  [[ "${ctl}" == c ]] && modes=("" --macs3)         # a control follows 3.1.0 in both modes
  if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
    local bin="${MACS3}"; [[ "${version}" == 3.1.0 ]] && bin="${MACS3_310}"
    local cref=(); [[ "${ctl}" == c ]] && cref=(-c "${WORK}/c6k.gz")
    (cd "${WORK}" && "${bin}" callpeak "${G[@]}" --max-count 1 -t "${WORK}/t6k.gz" ${cref[@]+"${cref[@]}"} \
       --barcodes "${FIX}/bc_${list}.txt" -B ${extra[@]+"${extra[@]}"} -n x --outdir "${WORK}/ref_${name}" >"${WORK}/ref.log" 2>&1) ||
      fail "MACS3 ${version} on ${name}"
    [[ -s "${WORK}/ref_${name}/x_peaks.narrowPeak" ]] || fail "${name}: the reference has no peaks"
    [[ -z "$(awk '$2 < 0 || $3 < 0' "${WORK}/ref_${name}/x_control_lambda.bdg")" ]] || fail "${name}: negative coordinates in MACS3's track"
    sha "${TRACK_FILES[@]/#/${WORK}/ref_${name}/}" > "${GOLDEN}/${name}.sha256"
  fi
  [[ -s "${GOLDEN}/${name}.sha256" ]] || fail "${name}: no reference"
  for mode in "${modes[@]}"; do
    for variant in "${TRACK_INPUTS[@]}"; do
      enc=${variant%_*}; thr=${variant#*_}; out="${WORK}/${name}_${mode#--}_${variant}"
      cargs=(); [[ "${ctl}" == c ]] && cargs=(-c "${WORK}/c6k.${enc}")
      "${CLI}" "${G[@]}" --frag-pileup-max-count 1 ${mode:+"${mode}"} --peak-caller-threads "${thr}" -t "${WORK}/t6k.${enc}" \
        ${cargs[@]+"${cargs[@]}"} --barcodes "${FIX}/bc_${list}.txt" -B ${extra[@]+"${extra[@]}"} -n x --outdir "${out}" \
        >"${out}.log" 2>&1 || fail "${name} ${mode} ${variant}: exit $?"
      cmp <(sha "${TRACK_FILES[@]/#/${out}/}") "${GOLDEN}/${name}.sha256" ||
        fail "${name} ${mode} ${variant}: peaks, summits or tracks differ from MACS3 ${version}"
    done
  done
  echo "PASS: ${name} (MACS3 ${version}): -B with a list, peaks, summits and both tracks byte-identical, ${#modes[@]} mode(s) x ${#TRACK_INPUTS[@]} inputs"
}
check_tracks bdg_A_304 3.0.4 A -
check_tracks bdg_B_spmr_304 3.0.4 B - --SPMR
check_tracks bdg_B_spmr_310 3.1.0 B - --SPMR
check_tracks bdg_AC_control_310 3.1.0 AC c
check_tracks bdg_AC_control_spmr_310 3.1.0 AC c --SPMR

# Without a list too, a FRAG peak call takes MACS3's default length and gap, the mean
# length of the file's rows, and -n with --outdir alone ask for it, under MACS3's names.
D6="$(awk '{n++; s+=$3-$2} END{printf "%d", s/n}' "${WORK}/t6k.plain")"
# check_default NAME VERSION CONTROL(c or -) [extra arguments for both programs]
check_default() {
  local name=$1 version=$2 ctl=$3; shift 3
  local extra=("$@") modes=("") cargs=() mode variant enc thr out
  [[ "${version}" == 3.1.0 ]] && modes=(--macs3)
  [[ "${ctl}" == c ]] && modes=("" --macs3)         # a control follows 3.1.0 in both modes
  if [[ "${UPDATE_GOLDENS:-0}" == 1 ]]; then
    local bin="${MACS3}"; [[ "${version}" == 3.1.0 ]] && bin="${MACS3_310}"
    local cref=(); [[ "${ctl}" == c ]] && cref=(-c "${WORK}/c6k.gz")
    (cd "${WORK}" && "${bin}" callpeak "${G[@]}" -t "${WORK}/t6k.gz" ${cref[@]+"${cref[@]}"} \
       ${extra[@]+"${extra[@]}"} -n x --outdir "${WORK}/ref_${name}" >"${WORK}/ref.log" 2>&1) ||
      fail "MACS3 ${version} on ${name}"
    mkdir -p "${GOLDEN}/${name}"
    cp "${WORK}/ref_${name}/x_peaks.narrowPeak" "${WORK}/ref_${name}/x_summits.bed" "${GOLDEN}/${name}/"
  fi
  [[ -s "${GOLDEN}/${name}/x_peaks.narrowPeak" ]] || fail "${name}: the reference has no peaks"
  for mode in "${modes[@]}"; do
    for variant in "${TRACK_INPUTS[@]}"; do
      enc=${variant%_*}; thr=${variant#*_}; out="${WORK}/${name}_${mode#--}_${variant}"
      cargs=(); [[ "${ctl}" == c ]] && cargs=(-c "${WORK}/c6k.${enc}")
      "${CLI}" "${G[@]}" ${mode:+"${mode}"} --peak-caller-threads "${thr}" -t "${WORK}/t6k.${enc}" \
        ${cargs[@]+"${cargs[@]}"} ${extra[@]+"${extra[@]}"} -n x --outdir "${out}" \
        >"${out}.log" 2>&1 || fail "${name} ${mode} ${variant}: exit $?"
      cmp "${out}/x_peaks.narrowPeak" "${GOLDEN}/${name}/x_peaks.narrowPeak" || fail "${name} ${mode} ${variant}: narrowPeak differs from MACS3 ${version}"
      cmp "${out}/x_summits.bed" "${GOLDEN}/${name}/x_summits.bed" || fail "${name} ${mode} ${variant}: summits differ from MACS3 ${version}"
      if [[ "${extra[*]-}" != *--min-length* ]]; then
        grep -q "minimum peak length ${D6}, maximum gap ${D6}" "${out}.log" ||
          fail "${name} ${mode} ${variant}: the peak length and gap are not the mean length of the rows (${D6})"
      fi
    done
  done
  echo "PASS: ${name} (MACS3 ${version}): no list, -n and --outdir alone, $(wc -l < "${GOLDEN}/${name}/x_peaks.narrowPeak") peaks; narrowPeak and summits byte-identical, ${#modes[@]} mode(s) x ${#TRACK_INPUTS[@]} inputs"
}
check_default d_304 3.0.4 -
check_default d_310 3.1.0 -
check_default dc_310 3.1.0 c
check_default d_200_30_304 3.0.4 - --min-length 200 --max-gap 30
# The default and the 200 and 30 of releases through 1.2.6 must not give the same peaks here.
! cmp -s "${GOLDEN}/d_304/x_peaks.narrowPeak" "${GOLDEN}/d_200_30_304/x_peaks.narrowPeak" ||
  fail "MACS3's default and --min-length 200 --max-gap 30 give the same peaks: the default is not tested"
out="${WORK}/names"; mkdir -p "${out}/cwd"
(cd "${out}/cwd" && "${CLI}" "${G[@]}" -t "${WORK}/t6k.gz" -n x >log 2>&1) || fail "-n alone: exit $?"
cmp "${out}/cwd/x_peaks.narrowPeak" "${GOLDEN}/d_304/x_peaks.narrowPeak" || fail "-n alone: not MACS3's file in the working directory"
"${CLI}" "${G[@]}" -t "${WORK}/t6k.gz" --outdir "${out}/na" >"${out}/na.log" 2>&1 || fail "--outdir alone: exit $?"
cmp <(awk 'BEGIN{FS=OFS="\t"} {sub(/^NA_/, "x_", $4); print}' "${out}/na/NA_peaks.narrowPeak") "${GOLDEN}/d_304/x_peaks.narrowPeak" ||
  fail "--outdir alone: not MACS3's peaks under the name NA"
[[ -s "${out}/na/NA_summits.bed" ]] || fail "--outdir alone: no NA_summits.bed"
rc=0; "${CLI}" "${G[@]}" -t "${WORK}/t6k.gz" >"${out}/none.out" 2>"${out}/none.err" || rc=$?
[[ "${rc}" == 2 ]] && grep -q "No output was asked for" "${out}/none.err" || fail "a call that asks for no output: exit ${rc}"
echo "PASS: -n alone, --outdir alone (NA), and a call that asks for no output (exit 2, with the reason)"

# The subsets' own means differ from the file's: the test is only meaningful then.
for l in A B; do
  m="$(awk 'NR==FNR{a[$1]=1;next} ($4 in a){n++; s+=$3-$2} END{printf "%d", s/n}' "${FIX}/bc_${l}.txt" "${WORK}/t.plain")"
  (( m - D > 60 || D - m > 60 )) || fail "the mean of list ${l} (${m}) is not far from that of the file (${D})"
done

echo "== calls that must be refused, with no output written"
refuse() {  # exit status, description, command...
  local want=$1 desc=$2; shift 2
  local out="${WORK}/refuse"; rm -rf "${out}"; mkdir -p "${out}"
  local rc=0; "$@" >"${out}/stdout" 2>"${out}/stderr" || rc=$?
  [[ "${rc}" == "${want}" ]] || fail "${desc}: exit ${rc}, wanted ${want}: $(tail -c 300 "${out}/stderr")"
  [[ -z "$(ls "${out}" | grep -v '^std')" ]] || fail "${desc}: wrote ${out}"
  echo "PASS: ${desc} (exit ${rc})"
}
O="${WORK}/refuse"
P=(--macs3-frag-narrowpeak "${O}/p.np" --macs3-frag-summits "${O}/p.sm")
printf 'QQQQQQQQQQQQQQQQ-1\n' > "${WORK}/none.txt"
printf '\n  \n' > "${WORK}/empty.txt"
printf 'chr1\t100\t200\n' > "${WORK}/three.frag"
printf 'chr1\t100\t200\tN\t42\t+\t1\n' > "${WORK}/bulk.frag"
refuse 1 "no fragment belongs to the list (BGZF, 8 threads)" "${CLI}" "${G[@]}" --peak-caller-threads 8 -t "${WORK}/t.bgzf" --barcodes "${WORK}/none.txt" "${P[@]}"
refuse 1 "no fragment belongs to the list (plain, 1 thread)" "${CLI}" "${G[@]}" -t "${WORK}/t.plain" --barcodes "${WORK}/none.txt" "${P[@]}"
refuse 1 "no control fragment belongs to the list" "${CLI}" "${G[@]}" --peak-caller-threads 4 -t "${WORK}/t.bgzf" -c "${WORK}/c.bgzf" --barcodes "${WORK}/none.txt" "${P[@]}"
refuse 1 "no fragment belongs to the list (legacy binned caller)" "${CLI}" -f FRAG -t "${WORK}/t.plain" --barcodes "${WORK}/none.txt" --out-prefix "${O}/leg"
refuse 2 "empty list" "${CLI}" "${G[@]}" -t "${WORK}/t.plain" --barcodes "${WORK}/empty.txt" "${P[@]}"
refuse 2 "missing list" "${CLI}" "${G[@]}" -t "${WORK}/t.plain" --barcodes "${WORK}/nope.txt" "${P[@]}"
refuse 2 "--barcodes with -f BAMPE" "${CLI}" -f BAMPE -t "${WORK}/x.bam" --barcodes "${FIX}/bc_A.txt" "${P[@]}"
refuse 2 "--barcodes and --cells together" "${CLI}" "${G[@]}" -t "${WORK}/t.plain" --barcodes "${FIX}/bc_A.txt" --cells "${FIX}/bc_A.txt" "${P[@]}"
refuse 2 "--barcodes with --input-fragments" "${CLI}" "${G[@]}" --input-fragments "${WORK}/t.plain" --barcodes "${FIX}/bc_A.txt" --macs-bed-out "${O}/x.bed"
refuse 2 "--cells on single-end input" "${CLI}" -f BED --nomodel -t "${WORK}/x.bed" --cells "${FIX}/bc_A.txt"
refuse 2 "--barcodes with no peak output" "${CLI}" "${G[@]}" -t "${WORK}/t.plain" --barcodes "${FIX}/bc_A.txt"
refuse 2 "--barcodes with two treatment files" "${CLI}" "${G[@]}" -t "${WORK}/t.plain" "${WORK}/t.gzip" --barcodes "${FIX}/bc_A.txt" "${P[@]}"
refuse 1 "a fragment file with three columns" "${CLI}" "${G[@]}" -t "${WORK}/three.frag" --barcodes "${FIX}/bc_A.txt" "${P[@]}"
refuse 1 "a Chromap bulk fragment file" "${CLI}" "${G[@]}" -t "${WORK}/bulk.frag" --barcodes "${FIX}/bc_A.txt" "${P[@]}"
: > "${WORK}/norows.frag"
refuse 1 "a fragment file without rows" "${CLI}" "${G[@]}" -t "${WORK}/norows.frag" -n x --outdir "${O}"
grep -q "no fragments in the treatment file" "${O}/stderr" || fail "a fragment file without rows: the message does not say so"
refuse 2 "FRAG outputs named next to the BED projection only" "${CLI}" --input-fragments "${WORK}/t.plain" --cells "${FIX}/bc_A.txt" --macs-bed-out "${O}/x.bed" "${P[@]}"

echo "== the call of GitHub issue 1 (the shape of it): preset, --cells, --out-prefix and both outputs"
out="${WORK}/issue"; mkdir -p "${out}"
"${CLI}" --preset shiftTAG -f FRAG -g hs --frag-pileup-max-count 1 --frag-pileup-macs3-uint8-counts -t "${WORK}/t.bgzf" \
  --cells "${FIX}/bc_A.txt" --out-prefix "${out}/o" --macs3-frag-narrowpeak "${out}/d.narrowPeak" \
  --macs3-frag-summits "${out}/d.summits.bed" >"${out}/log" 2>&1 || { tail -5 "${out}/log"; fail "the issue's call: exit $?"; }
for f in d.narrowPeak d.summits.bed o.narrowPeak; do [[ -e "${out}/${f}" ]] || fail "the issue's call did not write ${f}"; done
echo "PASS: the issue's call writes its outputs: $(wc -l < "${out}/d.narrowPeak") peaks"
echo "PASS: FRAG barcode selection"
