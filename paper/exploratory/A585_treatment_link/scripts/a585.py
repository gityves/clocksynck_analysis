"""A585 (registered in paper/docs/registered_experiments.md): outputs against their clock after against before treatment, and in
non-responders against responders before treatment. Reading, gates and scoring of A582 (`a582.py`), contrasts `TREATMENT`, `RESPONSE`.

    python a585.py score --jobs 8 --axes 10 | 0
    python a585.py pool --axes 10 | 0          # ../output/{pooled,tests}[_axes10].csv
"""
import argparse
import sys
from argparse import Namespace
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import a582 as A  # noqa: E402
import contrasts as K  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

A.OUT = HERE.parents[1] / "output"
MIN_PERSONS = 15


def pooled(q, comp, prog):
    y, se = np.log(q.gain_ratio.to_numpy()), q.log_gain_se.to_numpy()
    m, s, tau, phet, w = A.random_effects(y, se) if len(q) > 1 else (float(y[0]), float(se[0]), 0.0, np.nan, np.ones(1))
    c = np.array([comp[f"{n}|{prog}"] for n in q.name])
    r = (w[:, None] * c.real).sum(0)
    vs = (np.log(q.clock_var_hi) - np.log(q.clock_var_lo.clip(lower=1e-3))).to_numpy() / 3.92
    v, vse, *_ = A.random_effects(np.log(q.clock_var_ratio.to_numpy()), np.maximum(vs, .05)) if len(q) > 1 else (float(np.log(q.clock_var_ratio.iloc[0])), float(vs[0]))
    h, hse, *_ = A.random_effects(q.shift_h.to_numpy(), q.shift_se.to_numpy()) if len(q) > 1 else (float(q.shift_h.iloc[0]), float(q.shift_se.iloc[0]))
    return dict(contrasts=len(q), persons=int(q.n_case.sum()), gain_ratio=np.exp(m), lo=np.exp(m - 1.96 * s), hi=np.exp(m + 1.96 * s), p_gain_up=float(stats.norm.sf(m / s)), p_gain_down=float(stats.norm.cdf(m / s)),
                upper_95=np.exp(m + 1.645 * s), lower_95=np.exp(m - 1.645 * s), tau=tau, p_het=phet, p_companion_up=float((1 + (r[1:] >= r[0]).sum()) / len(r)), p_companion_down=float((1 + (r[1:] <= r[0]).sum()) / len(r)),
                shift_h=h, shift_lo=h - 1.96 * hse, shift_hi=h + 1.96 * hse, clock_var_ratio=np.exp(v), clock_var_lo=np.exp(v - 1.96 * vse), clock_var_hi=np.exp(v + 1.96 * vse), log_m=m, log_se=s)


def pool(axes):
    tag, rows, tests = f"_axes{axes}" if axes else "", [], []
    kind = {c["name"]: c["kind"] for c in K.TREATMENT}
    load = lambda s: (pd.read_csv(A.OUT / f"contrasts_{s}{tag}.csv"), dict(np.load(A.OUT / f"companions_{s}{tag}.npz").items()))   # noqa: E731
    (T, ct), (R, cr) = load("treatment"), load("response")
    T, R = (t[np.minimum(t.n_case, t.n_control) >= MIN_PERSONS].copy() for t in (T, R))
    T["kind"] = T.name.map(kind)
    for prog in ("shared", "tissue"):
        q = T[(T.programme == prog) & T.readable & T["pool"]]
        sets = {"H585.1 psoriasis, drugs that work": (q.cls == "psoriasis") & (q.kind == "drug"), "H585.2 all diseases, treatments that work": q.kind == "drug",
                "other than psoriasis, treatments that work": (q.cls != "psoriasis") & (q.kind == "drug"), "H585.3 placebo or vehicle": q.kind == "placebo", "weak or unclear": q.kind == "weak"}
        sets |= {f"class: {k}": (q.cls == k) & (q.kind == "drug") for k in sorted(q.cls.unique())}
        got = {}
        for name, k in sets.items():
            if k.sum():
                got[name] = pooled(q[k], ct, prog)
                rows.append(dict(programme=prog, set=name, **got[name]))
        z = R[(R.programme == prog) & R.readable]
        if len(z):
            got["H585.4"] = pooled(z, cr, prog)
            rows.append(dict(programme=prog, set="H585.4 non-responders / responders before treatment", **got["H585.4"]))
        for h in ("H585.1 psoriasis, drugs that work", "H585.2 all diseases, treatments that work"):
            if h in got:
                g = got[h]
                tests.append(dict(programme=prog, test=h, value=g["gain_ratio"], lo=g["lo"], hi=g["hi"], p=g["p_gain_up"], p_companion=g["p_companion_up"], passed=g["p_gain_up"] < 0.05 and g["p_companion_up"] <= 0.05))
        if "H585.3 placebo or vehicle" in got:
            a, b = got["H585.3 placebo or vehicle"], got["H585.2 all diseases, treatments that work"]
            d, s = b["log_m"] - a["log_m"], np.hypot(a["log_se"], b["log_se"])
            tests.append(dict(programme=prog, test="H585.3 drugs / placebo", value=np.exp(d), lo=np.exp(d - 1.96 * s), hi=np.exp(d + 1.96 * s), p=float(stats.norm.sf(d / s)), p_companion=np.nan, passed=a["lo"] <= 1 <= a["hi"] and d / s > 1.645))
        if "H585.4" in got:
            g = got["H585.4"]
            tests.append(dict(programme=prog, test="H585.4", value=g["gain_ratio"], lo=g["lo"], hi=g["hi"], p=g["p_gain_down"], p_companion=g["p_companion_down"], passed=g["p_gain_down"] < 0.05 and g["p_companion_down"] <= 0.05))
    P, H = pd.DataFrame(rows), pd.DataFrame(tests)
    P.to_csv(A.OUT / f"pooled{tag}.csv", index=False)
    H.to_csv(A.OUT / f"tests{tag}.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40, "display.max_colwidth", 60)
    print(P.drop(columns=["log_m", "log_se"]).round(3).to_string(index=False), "\n\n", H.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("score", "pool"))
    ap.add_argument("--axes", type=int, default=10)
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    limit_threads(4)
    A.OUT.mkdir(parents=True, exist_ok=True)
    if a.stage == "score":
        for s in ("treatment", "response"):
            A.stage_score(Namespace(set=s, axes=a.axes, jobs=a.jobs))
    pool(a.axes)
