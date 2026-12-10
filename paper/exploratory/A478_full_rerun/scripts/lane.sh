#!/usr/bin/env bash
# A478 lane: rerun.py rows one after the other, each through paper/common/run.sh (RAM cap, log, jobs.tsv).
# Usage: RUN_CAP_GB=20 [LANE_UNTIL="2026-12-11 08:00"] [LANE_NAME=t1] setsid nohup lane.sh "<rerun args>" ... \
#          > /dev/null 2>&1 &
#   e.g. lane.sh "e1 --jobs 4" "e5 --cond htn --jobs 4"
# LANE_UNTIL: no new row starts after this time; the rows not started are written to output/leftover_<LANE_NAME>.txt
# (one per line) for another lane (a temporary worker budget ends at a fixed hour).
set -u
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
LEFT="$ROOT/paper/exploratory/A478_full_rerun/output/leftover_${LANE_NAME:-lane$$}.txt"
until_s=$( [ -n "${LANE_UNTIL:-}" ] && date -d "$LANE_UNTIL" +%s || echo 0 )
args=("$@")
for i in "${!args[@]}"; do
  a="${args[$i]}"
  if [ "$until_s" -gt 0 ] && [ "$(date +%s)" -ge "$until_s" ]; then
    mkdir -p "$(dirname "$LEFT")"
    printf '%s\n' "${args[@]:$i}" > "$LEFT"
    exit 0
  fi
  # shellcheck disable=SC2086
  RUN_LOG_NAME="a478_$(echo "$a" | sed 's/--jobs [0-9]*//' | tr -s ' -' '_' | sed 's/_$//')" \
    "$ROOT/paper/common/run.sh" "$ROOT/paper/exploratory/A478_full_rerun/scripts/rerun.py" $a
done
