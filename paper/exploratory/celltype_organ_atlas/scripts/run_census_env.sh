#!/usr/bin/env bash
# Launcher for the Census steps of A429 (run.sh starts `.sh` files itself; these need `census_env`).
#   RUN_LOG_NAME=a429_subsample RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/celltype_organ_atlas/scripts/run_census_env.sh a429_subsample.py
cd "$(dirname "$0")" && exec /home/maxine/miniconda3/envs/census_env/bin/python -u "$@"
