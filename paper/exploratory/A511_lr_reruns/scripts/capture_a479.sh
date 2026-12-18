#!/usr/bin/env bash
# A511 part B: the A510 stage-1 capture on every A479 score run (with and without caliper as scored), one after the other,
# each through paper/common/run.sh. Outputs: A511_lr_reruns/output/a479_stage1/<run>/; summary: a510.py summary there.
#   RUN_CAP_GB=10 setsid nohup capture_a479.sh > /dev/null 2>&1 &
set -u
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
A479="$ROOT/paper/exploratory/A479_disease_scan/output"
export A510_BASE="$A479" A510_OUT="$ROOT/paper/exploratory/A511_lr_reruns/output/a479_stage1"
for d in "$A479"/*/; do
  n=$(basename "$d"); [ -f "$d/pattern.csv" ] || continue
  case "$n" in *_cal02) args="a479 ${n%_cal02} --caliper 0.2";; *) args="a479 $n";; esac
  RUN_LOG_NAME="a511_capture_$n" "$ROOT/paper/common/run.sh" "$ROOT/paper/exploratory/A510_stage1_lr/scripts/a510.py" $args
done
