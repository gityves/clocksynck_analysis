#!/usr/bin/env bash
# A532 counts through paper/common/run.sh (a group run.sh; env sccc_bw holds pyBigWig, the sccc env is untouched).
#   RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A532_ccle_lead/scripts/run.sh
set -e
PY=$(conda info --base)/envs/sccc_bw/bin/python
H=$(cd "$(dirname "$0")" && pwd)
$PY -u "$H/count_coverage.py" run --jobs 4
$PY -u "$H/count_coverage.py" assemble
