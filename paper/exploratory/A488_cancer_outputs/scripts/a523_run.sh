#!/bin/bash
# A523 scoring runs (registered): Part A K=3 (primary), K=1; Part B K=0 (primary), K=3, and without Navin (sensitivity)
set -e
cd /home/maxine/Documents/paychere/scCircadianOverview
PY=$(conda info --base)/envs/sccc/bin/python
$PY paper/exploratory/A488_cancer_outputs/scripts/a488.py --stage score --pcs 3 --jobs 4
$PY paper/exploratory/A488_cancer_outputs/scripts/a488.py --stage score --pcs 1 --jobs 4
A486_CACHE=/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A488_cancer_outputs/output/a523/cache $PY paper/exploratory/A488_cancer_outputs/scripts/a488.py --stage score --jobs 4
A486_CACHE=/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A488_cancer_outputs/output/a523/cache $PY paper/exploratory/A488_cancer_outputs/scripts/a488.py --stage score --pcs 3 --jobs 4
A486_CACHE=/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A488_cancer_outputs/output/a523_noNavin/cache $PY paper/exploratory/A488_cancer_outputs/scripts/a488.py --stage score --jobs 4
