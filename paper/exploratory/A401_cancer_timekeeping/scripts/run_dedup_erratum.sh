#!/usr/bin/env bash
# Erratum rerun (2026-12-01, ledger gap 12): A401-A453 on the pool with the fixed deduplication, same seeds and arguments as
# the original runs (paper/results/logs/jobs.tsv). Pre-erratum outputs: $SCCC_DATA/_snapshots/a401_pre_dedup_2026-12-01.
#   lane a: A401 power -> A401 score -> A423 score (needs A401 score/per_cancer.csv) -> A427 meta
#   lane b: A423 power -> A440 sc -> A441 power (+ Dpsi1) -> score -> resid -> A446 power -> A447 power -> score -> A448
#           -> A453 power -> score
# A423 score (lane a) waits for A423 power (lane b).        usage: run_dedup_erratum.sh a|b [first step to run, e.g. a440_sc]
set -eu
cd "$(dirname "$0")/../../../.."
S=paper/exploratory/A401_cancer_timekeeping/scripts
L=paper/results/logs
FROM=${2:-}
run() {  # log name, cap GB, script, args (steps before FROM are skipped)
  local name=$1 cap=$2; shift 2
  [ "$name" = "$FROM" ] && FROM=
  [ -n "$FROM" ] && return 0
  RUN_CAP_GB=$cap RUN_LOG_NAME=erratum_$name paper/common/run.sh "$@"
}
wait_for() {  # file
  until [ -f "$1" ]; do sleep 60; done
}
case $1 in
  a)
    run a401_power 30 $S/a401.py --stage power --jobs 4 --genome-jobs 2
    run a401_score 30 $S/a401.py --stage score --jobs 4 --genome-jobs 2
    wait_for $L/erratum_a423_power.done
    run a423_score 30 $S/a423.py --stage score --jobs 2 --genome-jobs 2
    run a427 10 paper/exploratory/A427_cancer_meta/scripts/a427.py
    ;;
  b)
    run a423_power 30 $S/a423.py --stage power --jobs 1 --genome-jobs 1  # jobs 2 killed for memory (32.9 GB) beside A401 power; seeds are per task
    touch $L/erratum_a423_power.done
    run a440_sc 30 $S/a440_sc.py --jobs 4
    run a441_power 30 $S/a441.py --stage power --jobs 6
    run a441_power_dpsi1 30 $S/a441.py --stage power --scenario Dpsi1 --jobs 6
    run a441_score 30 $S/a441.py --stage score
    run a441_resid 30 $S/a441.py --stage resid --jobs 1 --genome-jobs 1  # default killed for memory (34.5 GB) beside A401 score
    run a446_power 30 $S/a446.py --stage power --jobs 6
    run a447_power 30 $S/a447.py --stage power --jobs 6 --genome-jobs 2
    run a447_score 30 $S/a447.py --stage score --jobs 6 --genome-jobs 2
    run a448 30 paper/exploratory/A428_clock_levels_stress_cn/scripts/a448.py --jobs 6
    run a453_power 30 $S/a453.py --stage power --jobs 6
    run a453_check 30 $S/a453.py --stage score --check --jobs 6  # LUSC (7 patients) has no compartment after the erratum: score skips it
    run a453_score 30 $S/a453.py --stage score --go --jobs 6
    ;;
esac
