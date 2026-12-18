#!/usr/bin/env bash
# A510 lane: a510.py rows one after the other, each through paper/common/run.sh (RAM cap, log, jobs.tsv).
#   RUN_CAP_GB=25 LANE_NAME=l1 setsid nohup lane.sh "e5 --cond t2d" "e5 --cond obese" ... > /dev/null 2>&1 &
set -u
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
for a in "$@"; do
  RUN_LOG_NAME="a510_${LANE_NAME:-lane}_$(echo "$a" | tr -s ' -' '_')" \
    "$ROOT/paper/common/run.sh" "$ROOT/paper/exploratory/A510_stage1_lr/scripts/a510.py" $a
done
