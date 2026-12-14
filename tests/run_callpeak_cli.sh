#!/usr/bin/env bash
# `rapidmacs callpeak ...`: the command line of `macs2 callpeak` and `macs3
# callpeak`. The word, --version and the help text that ArchR reads; MACS's
# output names on every input format; and every option of MACS: supported,
# accepted without effect, or refused in one line. The values themselves are
# checked against MACS by the other tests; here each call is compared with the
# same call written with RapidMACS's own options.
set -euo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/portable.sh"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CLI="${RAPIDMACS:-${ROOT}/bin/rapidmacs}"
FIX="${ROOT}/tests/fixtures"
PE_T="${FIX}/pe_fragments_t.chr21_20m_24m.bedpe.gz"
PE_C="${FIX}/pe_fragments_c.chr21_20m_24m.bedpe.gz"
SE_T="${FIX}/se_ENCFF453EJM.chr21_20m_30m.trimmed.bed.gz"
SE_C="${FIX}/se_control.chr21_20m_30m.bed.gz"
BAM_T="${FIX}/chipseq_ENCFF686KKV.chr21_20m_30m.bam"
BAM_C="${FIX}/chipseq_ENCFF181CXT.chr21_20m_30m.bam"
FRAG="${FIX}/frag_barcodes/fragments.tsv.gz"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rapidmacs_callpeak_cli.XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT
fail() { echo "FAIL: callpeak: $*" >&2; exit 1; }
same() {  # file file what
  [[ -s "$1" && -s "$2" ]] || fail "$3: $1 or $2 is missing or empty"
  cmp -s "$1" "$2" || fail "$3: $1 differs from $2"
}
files_of() { (cd "$1" && ls | LC_ALL=C sort | tr '\n' ' '); }

# --- the word, --version, the help text ---------------------------------------
version="$(sed -n 's/^#define RAPIDMACS_VERSION "\(.*\)"$/\1/p' "${ROOT}/include/rapidmacs/version.h")"
[[ -n "${version}" ]] || fail "no version in include/rapidmacs/version.h"
[[ "$("${CLI}" --version)" == "rapidmacs ${version}" ]] || fail "--version"
[[ "$("${CLI}" callpeak --version)" == "rapidmacs ${version}" ]] || fail "callpeak --version"
"${CLI}" callpeak -h > "${WORK}/help.txt" 2> "${WORK}/help.err" || fail "callpeak -h exits $?"
grep -q -- '--shift SHIFT' "${WORK}/help.txt" || fail "callpeak -h lacks '--shift SHIFT', which ArchR looks for"
[[ ! -s "${WORK}/help.err" ]] || fail "callpeak -h writes to standard error"
"${CLI}" -h 2>&1 | grep -q 'rapidmacs callpeak' || fail "-h does not mention callpeak"
rc=0; "${CLI}" bdgcmp -m FE > "${WORK}/sub.log" 2>&1 || rc=$?
[[ "${rc}" == 2 && "$(wc -l < "${WORK}/sub.log")" -eq 1 ]] && grep -q 'bdgcmp is not implemented' "${WORK}/sub.log" ||
  fail "another MACS subcommand is not refused in one line"
rc=0; "${CLI}" callpeak -g hs > "${WORK}/not.log" 2>&1 || rc=$?
[[ "${rc}" == 2 ]] && grep -q 'requires a treatment file' "${WORK}/not.log" || fail "callpeak without -t"
echo "PASS: callpeak: the word, --version ${version} and the help text"

# --- MACS's output names on every format ---------------------------------------
mkdir -p "${WORK}/ref"
# References written with RapidMACS's own output options.
"${CLI}" -f BEDPE -t "${PE_T}" -c "${PE_C}" -g 1e7 --macs3-frag-narrowpeak "${WORK}/ref/pe.np" \
  --macs3-frag-summits "${WORK}/ref/pe.sm" > "${WORK}/ref/pe.log" 2>&1 || fail "BEDPE reference"
[[ "$(wc -l < "${WORK}/ref/pe.np")" -gt 5 ]] || fail "the BEDPE reference has too few peaks to test anything"

# BEDPE: the default name is NA, the directory is created with its parents.
out="${WORK}/pe/a/b"
"${CLI}" callpeak -t "${PE_T}" -c "${PE_C}" -f BEDPE -g 1e7 --outdir "${out}" > "${WORK}/pe.log" 2>&1 || fail "BEDPE"
[[ "$(files_of "${out}")" == "NA_peaks.narrowPeak NA_summits.bed " ]] || fail "BEDPE writes: $(files_of "${out}")"
same "${out}/NA_peaks.narrowPeak" "${WORK}/ref/pe.np" "BEDPE"
same "${out}/NA_summits.bed" "${WORK}/ref/pe.sm" "BEDPE"
# -n with a directory and no --outdir, as the ENCODE pipelines call MACS2: the
# files go where the name points and the peaks carry the whole name.
mkdir -p "${WORK}/enc/out"
(cd "${WORK}/enc" && "${CLI}" callpeak -t "${PE_T}" -c "${PE_C}" -f BEDPE -g 1e7 -n out/rep1 > log 2>&1) || fail "-n with a directory"
[[ "$(files_of "${WORK}/enc/out")" == "rep1_peaks.narrowPeak rep1_summits.bed " ]] || fail "-n out/rep1 writes: $(files_of "${WORK}/enc/out")"
[[ "$(cut -f4 "${WORK}/enc/out/rep1_peaks.narrowPeak" | head -1)" == "out/rep1_peak_1" ]] || fail "-n out/rep1: peak names"
sed 's#out/rep1_peak_#NA_peak_#' "${WORK}/enc/out/rep1_peaks.narrowPeak" | cmp -s - "${WORK}/ref/pe.np" || fail "-n out/rep1: rows"
# Without the word, -n and --outdir alone ask for the peak call on BEDPE and BAMPE too.
"${CLI}" -t "${PE_T}" -c "${PE_C}" -f BEDPE -g 1e7 -n NA --outdir "${WORK}/pe_plain" > "${WORK}/pe_plain.log" 2>&1 || fail "BEDPE with -n and --outdir"
same "${WORK}/pe_plain/NA_peaks.narrowPeak" "${WORK}/ref/pe.np" "BEDPE with -n and --outdir, without the word"
"${CLI}" -f BAMPE -t "${BAM_T}" -c "${BAM_C}" -g 1e7 --macs3-frag-narrowpeak "${WORK}/ref/bam.np" \
  --macs3-frag-summits "${WORK}/ref/bam.sm" -n x > "${WORK}/ref/bam.log" 2>&1 || fail "BAMPE reference"
for word in callpeak ""; do
  out="${WORK}/bam_${word:-plain}"
  "${CLI}" ${word} -t "${BAM_T}" -c "${BAM_C}" -f BAMPE -g 1e7 -n x --outdir "${out}" > "${out}.log" 2>&1 || fail "BAMPE ${word}"
  same "${out}/x_peaks.narrowPeak" "${WORK}/ref/bam.np" "BAMPE ${word}"
  same "${out}/x_summits.bed" "${WORK}/ref/bam.sm" "BAMPE ${word}"
done
# -B beside them.
"${CLI}" callpeak -t "${BAM_T}" -c "${BAM_C}" -f BAMPE -g 1e7 -n x --outdir "${WORK}/bam_b" -B > "${WORK}/bam_b.log" 2>&1 || fail "BAMPE -B"
[[ "$(files_of "${WORK}/bam_b")" == "x_control_lambda.bdg x_peaks.narrowPeak x_summits.bed x_treat_pileup.bdg " ]] ||
  fail "BAMPE -B writes: $(files_of "${WORK}/bam_b")"
same "${WORK}/bam_b/x_peaks.narrowPeak" "${WORK}/ref/bam.np" "BAMPE -B"

# Several treatment files after one -t, as MACS takes them. The fragment length is
# the mean over the files unless --reproducible-multifile is given, and the call says so.
"${CLI}" callpeak -t "${BAM_T}" "${BAM_C}" -f BAMPE -g 1e7 --outdir "${WORK}/bam_two" > "${WORK}/bam_two.log" 2>&1 || fail "two BAMPE files"
grep -q 'several treatment files: .*--reproducible-multifile' "${WORK}/bam_two.log" || fail "two BAMPE files: no word on the fragment length"
"${CLI}" callpeak -t "${BAM_T}" "${BAM_C}" -f BAMPE -g 1e7 --outdir "${WORK}/bam_two_r" --reproducible-multifile \
  > "${WORK}/bam_two_r.log" 2>&1 || fail "two BAMPE files, --reproducible-multifile"
grep -q 'several treatment files' "${WORK}/bam_two_r.log" && fail "--reproducible-multifile still prints the note"
[[ -s "${WORK}/bam_two/NA_peaks.narrowPeak" && -s "${WORK}/bam_two_r/NA_peaks.narrowPeak" ]] || fail "two BAMPE files: no peaks"

# FRAG: MACS's names and, after the word, MACS's default cutoff, -q 0.05.
"${CLI}" -f FRAG -t "${FRAG}" -g 1e7 -q 0.05 -n NA --outdir "${WORK}/ref/frag" > "${WORK}/ref/frag.log" 2>&1 || fail "FRAG reference"
"${CLI}" callpeak -f FRAG -t "${FRAG}" -g 1e7 --outdir "${WORK}/frag" > "${WORK}/frag.log" 2>&1 || fail "FRAG"
[[ "$(files_of "${WORK}/frag")" == "NA_peaks.narrowPeak NA_summits.bed " ]] || fail "FRAG writes: $(files_of "${WORK}/frag")"
same "${WORK}/frag/NA_peaks.narrowPeak" "${WORK}/ref/frag/NA_peaks.narrowPeak" "FRAG"
same "${WORK}/frag/NA_summits.bed" "${WORK}/ref/frag/NA_summits.bed" "FRAG"
# On a fragment file MACS3 reads every value of --keep-dup as all, auto too.
"${CLI}" callpeak -f FRAG -t "${FRAG}" -g 1e7 --outdir "${WORK}/frag_auto" --keep-dup auto > "${WORK}/frag_auto.log" 2>&1 || fail "FRAG --keep-dup auto"
grep -q "will be set as 'all'" "${WORK}/frag_auto.log" || fail "FRAG --keep-dup auto: no word on it"
same "${WORK}/frag_auto/NA_peaks.narrowPeak" "${WORK}/ref/frag/NA_peaks.narrowPeak" "FRAG --keep-dup auto"

# Single-end BED and BAM: two files, no summary table; -f AUTO is the default.
se=(-g hs --nomodel --extsize 200 -q 0.05)
"${CLI}" -f BED -t "${SE_T}" -c "${SE_C}" "${se[@]}" -n NA --outdir "${WORK}/ref/se" > "${WORK}/ref/se.log" 2>&1 || fail "BED reference"
"${CLI}" -f BAM -t "${BAM_T}" "${se[@]}" -n NA --outdir "${WORK}/ref/sebam" > "${WORK}/ref/sebam.log" 2>&1 || fail "BAM reference"
for fmt in "-f BED" "-f AUTO" ""; do
  out="${WORK}/se_${fmt// /_}"
  "${CLI}" callpeak -t "${SE_T}" -c "${SE_C}" ${fmt} "${se[@]}" --outdir "${out}" > "${out}.log" 2>&1 || fail "single-end BED ${fmt}"
  [[ "$(files_of "${out}")" == "NA_peaks.narrowPeak NA_summits.bed " ]] || fail "single-end BED ${fmt} writes: $(files_of "${out}")"
  same "${out}/NA_peaks.narrowPeak" "${WORK}/ref/se/NA_peaks.narrowPeak" "single-end BED ${fmt}"
  same "${out}/NA_summits.bed" "${WORK}/ref/se/NA_summits.bed" "single-end BED ${fmt}"
done
grep -q -- '-f AUTO: .* is read as single-end BED' "${WORK}/se_.log" || fail "-f AUTO does not say what it chose"
"${CLI}" callpeak -t "${BAM_T}" "${se[@]}" --outdir "${WORK}/sebam" > "${WORK}/sebam.log" 2>&1 || fail "single-end BAM by AUTO"
grep -q -- '-f AUTO: .* is read as single-end BAM' "${WORK}/sebam.log" || fail "-f AUTO on a BAM file"
same "${WORK}/sebam/NA_peaks.narrowPeak" "${WORK}/ref/sebam/NA_peaks.narrowPeak" "single-end BAM by AUTO"
rc=0; "${CLI}" callpeak -t - "${se[@]}" --outdir "${WORK}/auto_stdin" < /dev/null > "${WORK}/auto_stdin.log" 2>&1 || rc=$?
[[ "${rc}" == 2 ]] && grep -q 'AUTO cannot tell the format of standard input' "${WORK}/auto_stdin.log" || fail "-f AUTO on standard input"
"${CLI}" callpeak -t "${SE_T}" -f BED "${se[@]}" --outdir "${WORK}/se_sum" --macs-bed-summary "${WORK}/se_sum/s.tsv" \
  > "${WORK}/se_sum.log" 2>&1 || fail "--macs-bed-summary"
[[ -s "${WORK}/se_sum/s.tsv" ]] || fail "--macs-bed-summary names a file that was not written"
echo "PASS: callpeak: MACS's file and peak names on BEDPE, BAMPE, FRAG and single-end BED and BAM; -f AUTO"

# --- options of MACS that change nothing here ---------------------------------
pe=(callpeak -t "${PE_T}" -c "${PE_C}" -f BEDPE -g 1e7)
"${CLI}" "${pe[@]}" --outdir "${WORK}/noeffect" --verbose 0 --tempdir /tmp --buffer-size 100000 \
  --process-backend auto --seed 3 --bw 300 --d-min 20 -m 5 50 --fix-bimodal -s 50 --max-count 2 \
  --nomodel --shift 0 --extsize 200 > "${WORK}/noeffect.log" 2>&1 || fail "options without effect are not accepted"
same "${WORK}/noeffect/NA_peaks.narrowPeak" "${WORK}/ref/pe.np" "options without effect"
same "${WORK}/noeffect/NA_summits.bed" "${WORK}/ref/pe.sm" "options without effect"
for said in '--bw, --d-min, -m, --fix-bimodal have no effect: no model is built for paired-end input' \
            '-s/--tsize has no effect on BEDPE input' '--max-count has no effect on BEDPE input' '--seed has no effect'; do
  grep -q -- "${said}" "${WORK}/noeffect.log" || fail "does not say: ${said}"
done
"${CLI}" callpeak -t "${SE_T}" -c "${SE_C}" -f BED "${se[@]}" --outdir "${WORK}/se_model" --mfold 5 50 --bw 300 \
  > "${WORK}/se_model.log" 2>&1 || fail "model options with --nomodel"
grep -q -- '--mfold, --bw have no effect: no model is built with --nomodel' "${WORK}/se_model.log" || fail "model options with --nomodel: message"
same "${WORK}/se_model/NA_peaks.narrowPeak" "${WORK}/ref/se/NA_peaks.narrowPeak" "model options with --nomodel"
echo "PASS: callpeak: the options of MACS without effect here are accepted and say so"

# --- options of MACS that are supported under MACS's name ---------------------
"${CLI}" "${pe[@]}" --outdir "${WORK}/threads" --threads 4 > "${WORK}/threads.log" 2>&1 || fail "--threads"
same "${WORK}/threads/NA_peaks.narrowPeak" "${WORK}/ref/pe.np" "--threads 4"
# -s on single-end input is the default of --max-gap.
for how in "-s 10" "--tsize 10" "--max-gap 10"; do
  out="${WORK}/tsize_${how// /_}"
  "${CLI}" callpeak -t "${SE_T}" -f BED "${se[@]}" --outdir "${out}" ${how} > "${out}.log" 2>&1 || fail "${how}"
done
same "${WORK}/tsize_-s_10/NA_peaks.narrowPeak" "${WORK}/tsize_--max-gap_10/NA_peaks.narrowPeak" "-s 10 against --max-gap 10"
same "${WORK}/tsize_--tsize_10/NA_peaks.narrowPeak" "${WORK}/tsize_--max-gap_10/NA_peaks.narrowPeak" "--tsize 10 against --max-gap 10"
"${CLI}" callpeak -t "${SE_T}" -f BED "${se[@]}" --outdir "${WORK}/tsize_none" > "${WORK}/tsize_none.log" 2>&1 || fail "single-end BED"
cmp -s "${WORK}/tsize_none/NA_peaks.narrowPeak" "${WORK}/tsize_--max-gap_10/NA_peaks.narrowPeak" &&
  fail "-s 10 gives the peaks of the detected tag size, so the comparison tests nothing"
# An explicit --max-gap wins over -s, as in MACS.
"${CLI}" callpeak -t "${SE_T}" -f BED "${se[@]}" --outdir "${WORK}/tsize_both" -s 1000 --max-gap 10 > "${WORK}/tsize_both.log" 2>&1 || fail "-s with --max-gap"
same "${WORK}/tsize_both/NA_peaks.narrowPeak" "${WORK}/tsize_--max-gap_10/NA_peaks.narrowPeak" "-s with --max-gap"
# --max-count on FRAG is --frag-pileup-max-count: MACS3's own command line of
# tests/run_frag_max_count_parity.sh, word for word, against MACS3's files.
CAPPED="${FIX}/capped_counts.fragments.tsv"
fr=(callpeak -f FRAG -t "${CAPPED}" -g 2913022398 -p 1e-5 --min-length 200 --max-gap 30 -n capped)
for cap in 0 1 2 5; do
  "${CLI}" "${fr[@]}" --max-count "${cap}" --outdir "${WORK}/mc_${cap}" > "${WORK}/mc_${cap}.log" 2>&1 || fail "--max-count ${cap}"
  same "${WORK}/mc_${cap}/capped_peaks.narrowPeak" "${ROOT}/tests/golden/capped_counts/${cap}/capped_peaks.narrowPeak" "--max-count ${cap} against MACS3"
  same "${WORK}/mc_${cap}/capped_summits.bed" "${ROOT}/tests/golden/capped_counts/${cap}/capped_summits.bed" "--max-count ${cap} against MACS3"
done
cmp -s "${WORK}/mc_1/capped_peaks.narrowPeak" "${WORK}/mc_0/capped_peaks.narrowPeak" && fail "--max-count 1 changes nothing, so the comparison tests nothing"
rc=0; "${CLI}" "${fr[@]}" --outdir "${WORK}/mc_bad" --max-count 2 --frag-pileup-max-count 3 > "${WORK}/mc_bad.log" 2>&1 || rc=$?
[[ "${rc}" == 2 ]] && grep -q 'the same setting' "${WORK}/mc_bad.log" || fail "--max-count against --frag-pileup-max-count"
# --fe-cutoff: the rows at or above it, named again in order.
"${CLI}" "${pe[@]}" -p 0.01 --outdir "${WORK}/fe_all" > "${WORK}/fe_all.log" 2>&1 || fail "-p 0.01"
"${CLI}" "${pe[@]}" -p 0.01 --outdir "${WORK}/fe_cut" --fe-cutoff 4 > "${WORK}/fe_cut.log" 2>&1 || fail "--fe-cutoff 4"
"${CLI}" "${pe[@]}" -p 0.01 --outdir "${WORK}/fe_one" --fe-cutoff 1.0 > "${WORK}/fe_one.log" 2>&1 || fail "--fe-cutoff 1.0"
same "${WORK}/fe_one/NA_peaks.narrowPeak" "${WORK}/fe_all/NA_peaks.narrowPeak" "--fe-cutoff 1.0, the default"
awk -F'\t' 'BEGIN{OFS="\t"} $7 >= 4 {$4 = "NA_peak_" (++n); print}' "${WORK}/fe_all/NA_peaks.narrowPeak" > "${WORK}/fe_want"
all="$(wc -l < "${WORK}/fe_all/NA_peaks.narrowPeak")"; kept="$(wc -l < "${WORK}/fe_want")"
[[ "${kept}" -gt 0 && "${kept}" -lt "${all}" ]] || fail "--fe-cutoff 4 keeps ${kept} of ${all} rows, so it tests nothing"
same "${WORK}/fe_cut/NA_peaks.narrowPeak" "${WORK}/fe_want" "--fe-cutoff 4"
[[ "$(wc -l < "${WORK}/fe_cut/NA_summits.bed")" -eq "${kept}" ]] || fail "--fe-cutoff 4: summits"
sep=(-g hs --nomodel --extsize 200 -p 0.01)
"${CLI}" callpeak -t "${SE_T}" -f BED "${sep[@]}" --outdir "${WORK}/fe_se_all" > "${WORK}/fe_se_all.log" 2>&1 || fail "single-end -p 0.01"
"${CLI}" callpeak -t "${SE_T}" -f BED "${sep[@]}" --outdir "${WORK}/fe_se" --fe-cutoff 4 > "${WORK}/fe_se.log" 2>&1 || fail "--fe-cutoff on single-end input"
awk -F'\t' 'BEGIN{OFS="\t"} $7 >= 4 {$4 = "NA_peak_" (++n); print}' "${WORK}/fe_se_all/NA_peaks.narrowPeak" > "${WORK}/fe_se_want"
[[ -s "${WORK}/fe_se_want" ]] && [[ "$(wc -l < "${WORK}/fe_se_want")" -lt "$(wc -l < "${WORK}/fe_se_all/NA_peaks.narrowPeak")" ]] || fail "--fe-cutoff 4 on single-end input tests nothing"
same "${WORK}/fe_se/NA_peaks.narrowPeak" "${WORK}/fe_se_want" "--fe-cutoff 4 on single-end input"
rc=0; "${CLI}" -f FRAG -t "${CAPPED}" --out-prefix "${WORK}/fe_binned" --fe-cutoff 2 > "${WORK}/fe_binned.log" 2>&1 || rc=$?
[[ "${rc}" == 2 ]] && grep -q 'belongs to the MACS peak call' "${WORK}/fe_binned.log" || fail "--fe-cutoff on the binned caller is not refused"
echo "PASS: callpeak: --threads, -s/--tsize, --max-count and --fe-cutoff do what they do in MACS"

# --- options of MACS that are not implemented: one line, exit code 2, no file ---
refuse() {  # words-of-the-message options...
  local said=$1; shift
  rm -rf "${WORK}/refuse"; mkdir -p "${WORK}/refuse"
  local rc=0
  (cd "${WORK}/refuse" && "${CLI}" "$@" > log 2>&1) || rc=$?
  [[ "${rc}" == 2 ]] || fail "'${*: -2}' exits ${rc}, not 2"
  [[ "$(wc -l < "${WORK}/refuse/log")" -eq 1 ]] || fail "'${*: -2}' is not refused in one line: $(head -3 "${WORK}/refuse/log")"
  grep -q -- "${said}" "${WORK}/refuse/log" || fail "'${*: -2}' does not say '${said}': $(cat "${WORK}/refuse/log")"
  [[ "$(files_of "${WORK}/refuse")" == "log " ]] || fail "'${*: -2}' wrote files: $(files_of "${WORK}/refuse")"
}
for word in callpeak ""; do
  base=(${word} -t "${PE_T}" -f BEDPE -g 1e7 -n x)
  refuse '--broad is not implemented' "${base[@]}" --broad
  refuse '--broad-cutoff is not implemented' "${base[@]}" --broad-cutoff 0.1
  refuse '--down-sample is not implemented' "${base[@]}" --down-sample
  refuse '--ratio is not implemented' "${base[@]}" --ratio 1.2
  refuse '--trackline is not implemented' "${base[@]}" --trackline
  refuse '--cutoff-analysis is not implemented' "${base[@]}" --cutoff-analysis
  refuse '--keep-dup auto is not implemented' "${base[@]}" --keep-dup auto
  for fmt in SAM ELAND ELANDMULTI ELANDEXPORT BOWTIE; do
    refuse "-f ${fmt} is not implemented" ${word} -t "${PE_T}" -g 1e7 -n x -f "${fmt}"
  done
  refuse 'Invalid value for --tsize' "${base[@]}" --tsize 1e2
  refuse 'Invalid value for --fe-cutoff' "${base[@]}" --fe-cutoff -1
  refuse '--mfold takes two values' "${base[@]}" --mfold 5
rc=0; "${CLI}" callpeak -t "${PE_T}" -f BEDPE --no-such-option > "${WORK}/unknown.log" 2>&1 || rc=$?
[[ "${rc}" == 2 && "$(wc -l < "${WORK}/unknown.log")" -le 2 ]] && grep -q 'Unknown argument: --no-such-option' "${WORK}/unknown.log" ||
  fail "an unknown option after callpeak prints the whole usage text"
  refuse 'requires --nomodel: model building is not implemented' ${word} -t "${SE_T}" -g hs -n x -f BED
  refuse 'requires --nomodel: model building is not implemented' ${word} -t "${BAM_T}" -g hs -n x -f BAM
done
refuse 'requires --nomodel: model building is not implemented' callpeak -t "${SE_T}" -g hs
echo "PASS: callpeak: what is not implemented is refused in one line, with and without the word"
