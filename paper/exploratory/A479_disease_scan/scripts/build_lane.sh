#!/usr/bin/env bash
# A479: build standard tables one after the other through run.sh. Args: "name[:twin]" ...
set -u
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
for a in "$@"; do
  name="${a%%:*}"; twin="${a#*:}"
  extra=(); [ "$twin" != "$a" ] && extra=(--twin "$twin")
  RUN_LOG_NAME="a479_build_${name}" "$ROOT/paper/common/run.sh" \
    "$ROOT/paper/exploratory/A479_disease_scan/scripts/build_table.py" "$name" "${extra[@]}"
done
