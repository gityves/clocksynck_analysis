#!/usr/bin/env bash
# A548 clock-gene counts through paper/common/run.sh (a group run.sh: env sccc_bw holds pyBigWig).
#   RUN_CAP_GB=10 paper/common/run.sh paper/exploratory/A548_volume_premrna/scripts/run.sh [fast|vent]
set -e
PY=$(conda info --base)/envs/sccc_bw/bin/python
H=$(cd "$(dirname "$0")" && pwd)
$PY -u "$H/count_clock.py" jobs
$PY -u "$H/count_clock.py" run --hardy "${1:-fast}" --procs 6
$PY -u "$H/count_clock.py" assemble
