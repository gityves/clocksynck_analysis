#!/usr/bin/env bash
# A511 part B, full reruns of the A479 designs whose anchor set changes under LR' (a479_stage1/anchor_changes.csv).
# Two lanes; each run through paper/common/run.sh; outputs A479_disease_scan/output_a511/<design>[_cal02]/.
#   RUN_CAP_GB=12 setsid nohup a479_full.sh A|B > /dev/null 2>&1 &
set -u
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
export A479_OUT="$ROOT/paper/exploratory/A479_disease_scan/output_a511"
SCAN="$ROOT/paper/exploratory/A479_disease_scan/scripts/scan.py"
case "$1" in
  A) runs=("lung_natri_ild" "lung_natri_ild --caliper 0.2" "gse266616" "ia_crohn" "ia_crohn --caliper 0.2");;
  B) runs=("lung_hlca_fibrotic" "ckd_kpmp" "ckd_kpmp --caliper 0.2" "heart_myocarditis" "heart_myocarditis --caliper 0.2");;
esac
for r in "${runs[@]}"; do
  RUN_LOG_NAME="a511_a479_$(echo $r | tr ' .' '__')" "$ROOT/paper/common/run.sh" "$SCAN" score $r --jobs 4
done
