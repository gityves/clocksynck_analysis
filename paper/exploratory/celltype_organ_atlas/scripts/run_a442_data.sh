#!/usr/bin/env bash
# A442 data stages (batch a442): request + genome-wide subsample (census_env, 3 organs at once), companion sets (sccc),
# Census read of clock genes + companions + NR3C1 panel with chunk-wise pseudobulks (census_env).
#   RUN_LOG_NAME=a442_data RUN_CAP_GB=40 paper/common/run.sh paper/exploratory/celltype_organ_atlas/scripts/run_a442_data.sh
set -euo pipefail
cd "$(dirname "$0")"
export A429_BATCH=a442
CENSUS=/home/maxine/miniconda3/envs/census_env/bin/python
SCCC=/home/maxine/miniconda3/envs/sccc/bin/python
$CENSUS -u -c "import a429_common as C; r = C.request(); print(r.groupby('organ').size())"
printf '%s\n' breast adipose pancreas small_intestine muscle | xargs -P 3 -I{} $CENSUS -u a429_subsample.py {}
$SCCC -u a429_sets.py
$CENSUS -u a429_census.py --stage query
