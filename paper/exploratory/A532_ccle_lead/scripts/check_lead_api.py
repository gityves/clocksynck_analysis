"""A532 prerequisite: `clocksync.lead` reproduces the A342 scored leads (direct introns).

The A342 driver is rerun for the leads only (`score_a342.run`, no pairing, nothing written to A342's outputs). For every
site x waveform the original `site_stats` and the API (`pre_mrna_lead`, matched and plain; `pergene_lead`) are given
the same generator state and must agree to 1e-10. The two waveform-"all" rows, which precede any pairing draw in the
scored run, must also equal `A342_skin_timed/output/score_direct/leads.csv`. Output: ../output/api_check/check.csv.

    python check_lead_api.py
"""
import copy
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "A342_skin_timed" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import score_a342 as M  # noqa: E402  (sets the A342 import paths)
from clocksync import lead  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import development as dev  # noqa: E402

OUT = HERE.parents[1] / "output" / "api_check"
ORIG = M.site_stats
ROWS = []


def compared(s, u, dd, wf, rng, B):
    r2 = copy.deepcopy(rng)
    out = ORIG(s, u, dd, wf, rng, B)
    vol = dd.vol.to_numpy()
    Z = dev.design(dd.assign(v=dd.vol.astype(str)), age=None, factors=("v",))
    S, U = pd.DataFrame(s, columns=M.A.GENES), pd.DataFrame(u, columns=M.A.GENES)
    r3 = copy.deepcopy(r2)
    api = {"matched": lead.pre_mrna_lead(S, U, wf, dd.depth_s, dd.depth_u, Z, groups=vol, reps=M.REPS,
                                         n_perm=M.N_PERM, boot=B, rng=r2),
           "plain": lead.pre_mrna_lead(S, U, wf, dd.depth_s, dd.depth_u, Z, groups=vol, estimator="plain",
                                       n_perm=M.N_PERM, boot=B, rng=copy.deepcopy(r3))}
    # per-gene: drawn after the matched thinning and permutations, as in site_stats
    equal = len(set(np.bincount(vol)[np.unique(vol)])) == 1
    perm = lead.permutations(vol, r2, 2000)
    boot = M.cluster_boot(vol, r2, M.N_BOOT) if equal else lead.bootstrap(vol, r2, M.N_BOOT)
    idx = [M.A.GENES.index(g) for g in wf.genes]
    ds, du = dd.depth_s.to_numpy(float), dd.depth_u.to_numpy(float)
    api["pergene"] = lead.pergene_lead(lead.log_fractions(s[:, idx], ds, Z), lead.log_fractions(u[:, idx], du, Z),
                                       s[:, idx], wf, perm, boot)[0]
    for est, r in api.items():
        for k in ("kappa", "gate_p", "delta", "lo", "hi"):
            ROWS.append(dict(site=dd.site.iloc[0], waveform=len(wf.genes), estimator=est, stat=k,
                             original=out[f"{est}_{k}"], api=getattr(r, k)))
    return out


def main():
    limit_threads(4)
    M.site_stats = compared
    rng = np.random.default_rng(M.SEED)
    d = M.A.design()
    ex, itd = M.load("exon"), M.load("intron_direct")
    leads, _ = M.run("main", ex[d.run].T, itd[d.run].T, d, rng, pair=False)
    OUT.mkdir(parents=True, exist_ok=True)
    t = pd.DataFrame(ROWS)
    t["abs_diff"] = (t.original - t.api).abs()
    t.to_csv(OUT / "check.csv", index=False)
    ref = pd.read_csv(HERE.parents[2] / "A342_skin_timed" / "output" / "score_direct" / "leads.csv")
    ref = ref[(ref.variant == "main") & (ref.waveform == "all")].set_index("site")
    new = pd.DataFrame(leads)
    new = new[new.waveform == "all"].set_index("site")
    cols = [c for c in ref.columns if c.startswith(("matched_", "plain_", "pergene_"))]
    scored = float((new.loc[ref.index, cols] - ref[cols]).abs().max().max())
    print(f"API vs original, max |diff| {t.abs_diff.max():.3g} over {len(t)} values; "
          f"rerun vs scored A342 (waveform all) max |diff| {scored:.3g}")
    print(t.pivot_table(index=["site", "waveform", "estimator"], columns="stat", values="api").round(4).to_string())


if __name__ == "__main__":
    main()
