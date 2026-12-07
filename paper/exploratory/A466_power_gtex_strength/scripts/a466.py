"""A466: the two A464 H464.7 harnesses rerun at GTEx-like clock strength (every compartment's clock amplitude x 2.5 in
`clocksync.simulate`; gene noise 0.35, seeds and counts unchanged). The harness module is imported, its `simulate`
run with `amplitude=AMP` (environment variable A466_AMP, read by the harness at import, so joblib workers get it too)
and its output directory redirected; then its own command line runs.

    RUN_CAP_GB=20 paper/common/run.sh a466.py gene_set_rule --stage sim --reps 30 --jobs 8
    python a466.py gene_set_rule --stage score
    RUN_CAP_GB=20 paper/common/run.sh a466.py mde_check --stage sim --reps 40 --jobs 8
    python a466.py mde_check --stage score
Outputs: ../output/{gene_set_rule,mde_check}/
"""

import importlib
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A464_compass_audit_fixes" / "scripts"))
AMP = 2.5
HARNESS = {"gene_set_rule": "h464_7_gene_set_rule", "mde_check": "h464_7_mde_check"}

if __name__ == "__main__":
    name = sys.argv.pop(1)
    os.environ["A466_AMP"] = str(AMP)
    M = importlib.import_module(HARNESS[name])
    assert M.AMP == AMP
    M.OUT = HERE.parent / "output" / name
    M.main()
