#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ASSAY=cutrun
PRESET=cutrun
TREATMENT="${CUTRUN_TREATMENT:-${REPO_ROOT}/tests/fixtures/cutrun_SRR14255054.chr21_20m_30m.bam}"
CONTROL="${CUTRUN_CONTROL:-${REPO_ROOT}/tests/fixtures/cutrun_SRR14255053.chr21_20m_30m.bam}"
GOLDEN_DIR="${CUTRUN_GOLDEN_DIR:-${REPO_ROOT}/tests/golden/cutrun_SRR14255054}"
NAME=cutrun_chr21
source "${REPO_ROOT}/tests/run_paired_smoke_common.sh"

# Regression guard: requesting a diagnostic score track must not change peak
# or summit selection. This exercises the retained-ppois path, while the shared
# smoke above exercises chromosome-at-a-time peak collection.
"${CLI}" --preset "${PRESET}" -f BAMPE -t "${TREATMENT}" -c "${CONTROL}" \
  -g 2913022398 -q 0.05 -n "${NAME}" --out-prefix "${WORK}/candidate_with_ppois" \
  --frag-score-ppois-bdg "${WORK}/candidate.ppois.bdg" \
  >"${WORK}/ppois.stdout" 2>"${WORK}/ppois.stderr"
cmp "${WORK}/candidate_with_ppois.narrowPeak" \
  "${GOLDEN_DIR}/${NAME}_peaks.narrowPeak"
cmp "${WORK}/candidate_with_ppois.summits.bed" \
  "${GOLDEN_DIR}/${NAME}_summits.bed"
awk 'NF != 4 { bad=1 } END { exit bad }' "${WORK}/candidate.ppois.bdg"
echo "PASS: cutrun diagnostic ppois export is observational"

for mode in auto pairs capped-memo; do
  "${CLI}" --preset "${PRESET}" -f BAMPE -t "${TREATMENT}" -c "${CONTROL}" \
    -g 2913022398 -q 0.05 -n "${NAME}" --peak-score-mode "$mode" --peak-caller-threads 4 \
    --out-prefix "${WORK}/$mode" --profile-stages "${WORK}/$mode.tsv" 2>"${WORK}/$mode.log"
  cmp "${WORK}/$mode.narrowPeak" "${GOLDEN_DIR}/${NAME}_peaks.narrowPeak"
  cmp "${WORK}/$mode.summits.bed" "${GOLDEN_DIR}/${NAME}_summits.bed"
  selected=$mode
  if [[ $mode == auto ]]; then selected=capped-memo; fi
  grep -q "score_mode_requested=$mode score_mode_selected=$selected " "${WORK}/$mode.log"
done
echo "PASS: automatic and explicit streaming score modes match the CUT&RUN goldens"
