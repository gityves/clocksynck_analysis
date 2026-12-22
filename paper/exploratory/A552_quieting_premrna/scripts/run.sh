#!/usr/bin/env bash
# A552: clock-gene counts of the ventilated donors with a living brain, 11 solid tissues (A548's counter, env sccc_bw).
#   RUN_CAP_GB=10 RUN_LOG_NAME=a552_counts paper/common/run.sh paper/exploratory/A552_quieting_premrna/scripts/run.sh
set -e
PY=$(conda info --base)/envs/sccc_bw/bin/python
H=$(cd "$(dirname "$0")/../../A548_volume_premrna/scripts" && pwd)
D=${SCCC_DATA:-/mnt/max8tb/data/CoPhaser_data/cancer_circadian}/recount3_a548
$PY -u "$H/count_clock.py" run --hardy vent --procs "${1:-4}" --subjects "$D/subjects_a552.txt" --tissues "Muscle - Skeletal" "Thyroid" "Artery - Tibial" \
  "Heart - Atrial Appendage" "Adipose - Visceral (Omentum)" "Esophagus - Mucosa" "Nerve - Tibial" "Skin - Not Sun Exposed (Suprapubic)" \
  "Skin - Sun Exposed (Lower leg)" "Adipose - Subcutaneous" "Lung"
