#!/usr/bin/env bash
# A558 extension: the added designs of one version once its disease lane has ended; with "after", then the Figure 4 contrasts.
version=$1
until grep -q "$version disease done" paper/results/logs/a558_lanes.log 2>/dev/null; do sleep 30; done
bash paper/exploratory/A558_group_baselines/scripts/lane.sh "$version" extension mouse_blko mouse_blko_free mouse_feeding islets_t2d_cal02 \
  ckd_kpmp_cal02 heart_myocarditis_cal02 ia_crohn_cal02 lung_natri_ild_cal02 heart_dcm_healthy_pooled heart_dcm_healthy_pooled_cal02 \
  intensive_care_cal02 gtex_obese_auto gtex_obese_cal02 gtex_htn_cal02
if [ "$version" = after ]; then
  PYTHONPATH=$HOME/.cache/a558/after/src RUN_CAP_GB=30 RUN_LOG_NAME=a558_contrasts paper/common/run.sh \
    paper/exploratory/A558_group_baselines/scripts/a558.py contrasts --jobs 4
  echo "$(date '+%F %T') after contrasts done" >> paper/results/logs/a558_lanes.log
fi
