"""EXPLORATORY, NOT REGISTERED (user, 2026-12-03). Is the compression of untimed GTEx offsets carried by measured
non-clock sample factors (ischaemic time, RIN)? Each tissue's clock-plane states are residualised on them
(`Dataset.adjust`, per tissue, means kept) before the host is fitted; offsets on the paper's peripheral host are
compared with the timed truth, both on unadjusted and on adjusted states.

    nonclock_adjust_gtex.py     -> output/nonclock_adjust_{summary,tissues}.csv (aggregates only)
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper"))
sys.path.insert(0, str(ROOT / "paper/results/figure_1/scripts/method"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import cli  # noqa: E402
from common.benchmark import evaluate as ev  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402

OUT = HERE.parent / "output"
HOURS = 24 / (2 * np.pi)
REF = "Muscle - Skeletal"


def timed_truth(d, tod):
    """Conformal timed loading of every tissue's states on the time of death, relative to REF (as `model_truth`)."""
    import _shared as S

    z = {k: S.timed_loading(d.beta[d.compartment == k], tod.reindex(d.resection[d.compartment == k]).to_numpy())
         for k in np.unique(d.compartment)}
    z = pd.Series(z)
    r = z / z[REF]
    return pd.DataFrame({"amplitude": np.abs(r), "offset_h": np.angle(r) * HOURS})


def sample_covariates(table):
    import anndata as ad
    from common.gtex import LABELLED

    a = ad.read_h5ad(LABELLED, backed="r")
    o = a.obs[["subject", "tissue", "ischemic_time", "rin"]].copy()
    a.file.close()
    o = o.astype({"subject": str, "tissue": str}).drop_duplicates(["subject", "tissue"])
    o = o.rename(columns={"subject": "donor", "tissue": "compartment"})
    t = table.merge(o, on=["donor", "compartment"], how="left")
    return t


def main():
    ap = cli.parser(__doc__)
    args = ap.parse_args()
    cli.setup(args)
    import compute_gtex_benchmark as B
    import clocksync as cs

    OUT.mkdir(parents=True, exist_ok=True)
    wf = cs.gtex()
    data = B.load(B.working_hours_tissues())
    table = sample_covariates(B.clock_table(data))
    tod = B.donor_times(data)
    print("covariate match:", table[["ischemic_time", "rin"]].notna().mean().round(3).to_dict(), flush=True)
    tissues = sorted(table.compartment.unique())
    per = [t for t in tissues if not t.startswith("Brain -") and t != "Pituitary"]
    rows, summ = [], []
    for design in ("full", "window"):
        keep = tod.index[in_window(tod)] if design == "window" else tod.index
        tab = table[table.donor.isin(keep)]
        cnt = tab.compartment.value_counts()
        tab = tab[tab.compartment.isin(cnt[cnt >= 5].index)].drop(columns="tod")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ds0 = cs.Dataset(tab, anchors=[t for t in per if t in cnt.index], waveform=wf)
            truth0 = timed_truth(ds0.data, tod)
            for adj in ([], ["ischemic_time"], ["rin"], ["ischemic_time", "rin"]):
                ds = ds0.adjust(adj) if adj else ds0
                f = ds.fit(n_boot=0, gate=False, targets=sorted(tab.compartment.unique())).table
                est = pd.DataFrame({"amplitude": f.rel_amplitude, "offset_h": f.offset_h})
                for tname, truth in (("unadjusted truth", truth0), ("adjusted truth", timed_truth(ds.data, tod))):
                    k = est.index.intersection(truth.index)
                    e, t = ev.centred(est, k), ev.centred(truth, k)
                    err = pd.Series(ev.wrap(e.offset_h - t.offset_h), index=k)
                    label = "+".join(adj) or "none"
                    summ.append(dict(design=design, adjusted_for=label, truth=tname,
                                     compression_slope=np.polyfit(t.offset_h, err, 1)[0],
                                     median_abs_err_h=err.abs().median(),
                                     brain_minus_other_h=err[k.str.startswith("Brain")].mean() - err[~k.str.startswith("Brain")].mean(),
                                     median_coupling=float(f.coupling.median())))
                    if tname == "unadjusted truth":
                        rows += [dict(design=design, adjusted_for=label, tissue=x, offset_err_h=err[x],
                                      truth_offset_h=t.loc[x, "offset_h"], coupling=f.loc[x, "coupling"]) for x in k]
                print(design, adj, "done", flush=True)
    pd.DataFrame(rows).to_csv(OUT / "nonclock_adjust_tissues.csv", index=False)
    S_ = pd.DataFrame(summ)
    S_.to_csv(OUT / "nonclock_adjust_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(S_.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
