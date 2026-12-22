#!/usr/bin/env bash
# A561: power, then the scoring run.
cd "$(dirname "$0")/../../../.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH="$HOME/.cache/a558/after/src"
for stage in power score; do
  RUN_CAP_GB=10 RUN_LOG_NAME="a561_$stage" paper/common/run.sh paper/exploratory/A561_lymphocyte_limit/scripts/a561.py "$stage" --jobs 12 || exit 1
done
