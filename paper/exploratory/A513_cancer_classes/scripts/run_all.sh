#!/usr/bin/env bash
# A513: per-cancer compass runs, then the per-cohort runs, each through paper/common/run.sh; scoring is run by hand after.
set -u
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"; S="$ROOT/paper/exploratory/A513_cancer_classes/scripts/a513.py"
RUN_LOG_NAME=a513_run "$ROOT/paper/common/run.sh" "$S" run --jobs 6 && \
RUN_LOG_NAME=a513_cohorts "$ROOT/paper/common/run.sh" "$S" cohorts --jobs 6
