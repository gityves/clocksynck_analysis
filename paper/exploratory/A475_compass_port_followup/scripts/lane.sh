#!/usr/bin/env bash
# A475 GTEx lane: runs `p_gtex.py` jobs one after the other, each through paper/common/run.sh (RAM cap, log, jobs.tsv).
# Usage: lane.sh <jobs per run> "<p_gtex args>" ["<p_gtex args>" ...]
#   e.g. RUN_CAP_GB=25 setsid nohup lane.sh 2 "e1" "c3" "e5 --cond htn" > /dev/null 2>&1 &
set -u
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
J="$1"; shift
for a in "$@"; do
  # shellcheck disable=SC2086
  RUN_LOG_NAME="a475_$(echo "$a" | tr -s ' -' '_')" "$ROOT/paper/common/run.sh" "$ROOT/paper/exploratory/A475_compass_port_followup/scripts/p_gtex.py" $a --jobs "$J"
done
