#!/usr/bin/env bash
# A553 counts (env sccc_bw holds pyBigWig):  RUN_CAP_GB=10 paper/common/run.sh paper/exploratory/A553_mouse_volume_premrna/scripts/run.sh
set -e
PY=$(conda info --base)/envs/sccc_bw/bin/python
H=$(cd "$(dirname "$0")" && pwd)
$PY -u "$H/count_mouse.py" regions
$PY -u "$H/count_mouse.py" run
