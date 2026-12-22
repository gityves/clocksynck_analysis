#!/usr/bin/env bash
# A560: the six scoring runs, one after the other (4 workers).
cd "$(dirname "$0")/../../../.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH="$HOME/.cache/a558/after/src"
for cells in resident mixed0 mixed1 mixed2 mixed3 mixed4; do
  RUN_CAP_GB=10 RUN_LOG_NAME="a560_$cells" paper/common/run.sh paper/exploratory/A560_crohn_macrophage/scripts/a560.py score --set "$cells" --jobs 4
done
