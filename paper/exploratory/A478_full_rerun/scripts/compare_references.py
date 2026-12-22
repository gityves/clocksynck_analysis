"""Mouse rows of A478 read with the human and with the mouse reference on the same package: every reading side by side.
Output: ../output_mouse_human_reference/compare_{reading,comparison}.csv
"""
from pathlib import Path

import pandas as pd

O = Path(__file__).resolve().parents[1]
D = dict(human="output_mouse_human_reference", mouse="output_mouse")
READ = ["coupling", "coupling_lo", "coupling_hi", "log_amp_rel", "offset_h", "capture", "shape_limited", "pattern_LR", "gene_noise_share", "offset_error_h"]
CON = ["d_star", "d_star_lo", "d_star_hi", "call_coupling", "log_z2_ratio", "call_volume", "log_psi_ratio", "call_noise", "offset_diff_h",
       "offset_diff_h_lo", "offset_diff_h_hi", "call_offset", "status"]
out = {"reading": [], "comparison": []}
for run in ("c1_manella_blko", "c1_manella_blko_free", "c2_xin_drf"):
    for ref, d in D.items():
        f = O / d / run / "details"
        r, c, t = (pd.read_csv(f / f"{x}.csv").set_index("compartment") for x in ("reading", "comparison", "timed"))
        out["reading"].append(r.join(t.offset_error_h)[READ].assign(run=run, reference=ref))
        out["comparison"].append(c[[x for x in CON if x in c]].assign(run=run, reference=ref))
for k, v in out.items():
    x = pd.concat(v).reset_index().sort_values(["run", "compartment", "reference"]).set_index(["run", "compartment", "reference"])
    x.to_csv(O / D["human"] / f"compare_{k}.csv")
    print(x.round(2).dropna(how="all", subset=x.columns[:3]).to_string(), "\n")
