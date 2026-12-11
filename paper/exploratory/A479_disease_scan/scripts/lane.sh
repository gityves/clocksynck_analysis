#!/usr/bin/env bash
# A479 lane: scan.py calls one after the other, each through paper/common/run.sh (RAM cap, log, jobs.tsv).
# Usage: RUN_CAP_GB=24 setsid nohup lane.sh "power crohn_inflamed --jobs 4" "score ckd --jobs 4" ... > /dev/null 2>&1 &
set -u
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
for a in "$@"; do
  # shellcheck disable=SC2086
  RUN_LOG_NAME="a479_$(echo "$a" | sed 's/--jobs [0-9]*//' | tr -s ' -' '_' | sed 's/_$//')" \
    "$ROOT/paper/common/run.sh" "$ROOT/paper/exploratory/A479_disease_scan/scripts/scan.py" $a
done
