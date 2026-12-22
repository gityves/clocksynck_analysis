#!/usr/bin/env bash
# A558: designs one after another with one version of clocksync. bash lane.sh <before|after> <lane name> <designs ...>
# The versions are frozen copies (git archive of the tag and of main) under ~/.cache/a558.
version=$1; lane=$2; shift 2
export PYTHONPATH=$HOME/.cache/a558/$version/src
for design in "$@"; do
  RUN_CAP_GB=25 RUN_LOG_NAME=a558_${version}_$design paper/common/run.sh paper/exploratory/A558_group_baselines/scripts/a558.py \
    run --version "$version" --designs "$design" --jobs 4
done
echo "$(date '+%F %T') $version $lane done" >> paper/results/logs/a558_lanes.log
