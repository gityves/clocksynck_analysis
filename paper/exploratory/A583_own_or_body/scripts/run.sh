#!/usr/bin/env bash
# A583: score every group with both programmes, one after the other (GTEx is loaded once per run), then compare
set -euo pipefail
cd "$(dirname "$0")/../../../.."
PY="$(conda info --base)/envs/sccc/bin/python"
S=paper/exploratory/A583_own_or_body/scripts/a583.py
for programme in shared tissue; do
  for group in sudden icu slow; do "$PY" -u $S score --group $group --programme $programme; done
done
"$PY" -u $S compare
