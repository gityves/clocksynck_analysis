"""Does a gene need the clock of its own organ? Mouse arms of A598 (a clock in this organ only, everywhere but here, in the brain only, nowhere),
read gene by gene. Mouse data only; no human value.

For gene g, organ o and arm a: k_ga = Re(beta_ga conj(beta_g)) / |beta_g|^2, beta_g: daily amplitude (complex) in wild type, arms with a clock of
their own turned by that clock's shift. 1: the whole rhythm at its usual place; 0: none left there.

    python mouse_arms.py       # ../output/{mouse_arms,mouse_agreement}.csv, $SCCC_DATA/a612_cache/mouse_kept.parquet
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A598_clock_in_one_organ/scripts"), str(EXP / "A592_mouse_disease/scripts"), str(EXP / "A580_outputs_calibration/scripts"),
                str(EXP / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import a592 as M  # noqa: E402
import a598 as K  # noqa: E402
import mouse as D  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import mouse as mouse_waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common.paths import DATA  # noqa: E402
from series598 import ARMS, SCALE  # noqa: E402

OUT, CACHE = HERE.parents[1] / "output", DATA / "a612_cache"
MORE = [dict(study="Manella 2021", bundle="manella", organ="Liver", kind="clock missing here only", case="KO", control="WT")]      # hepatocyte Bmal1 knock-out, fed freely (classes of A496)
LOCAL, BODY = "clock here only", ("clock missing here only", "clock in the brain only")
KIND = {"clock here only": "own clock only", "clock missing here only": "body without own clock", "clock in the brain only": "body without own clock",
        "no clock": "no clock", "no clock, feeding rhythm imposed": "no clock, fed by night"}


def fit(X, hours):
    """Per gene: complex daily amplitude, its variance (both axes together); the clock's state amplitude."""
    c = C.cosinor(X.y.to_numpy(float), hours)
    z = C._set_terms(X, C.restrict(mouse_waveform(), X.level.index), np.zeros(len(X.y)))[0]
    q = C.cosinor(np.c_[z.real, z.imag], hours)
    clock = ((q.re[0] + 1j * q.re[1]) - 1j * (q.im[0] + 1j * q.im[1])) / 2              # z(t) = clock e^{iwt}: a clock d hours late has angle -wd, a gene d hours late +wd
    return pd.DataFrame(dict(b=c.re.to_numpy() + 1j * c.im.to_numpy(), v=2 * c.se.to_numpy() ** 2, p=c.p.to_numpy()), index=X.y.columns), complex(clock)


def arm(bundle, name, scale):
    warnings.filterwarnings("ignore")
    limit_threads(1)
    if bundle == "manella":
        X, m = D.load("manella", "Liver")
        k = ((m.genotype == {"WT": "AlbCre", "KO": "BLKO"}[name]) & (m.arm == "AL")).to_numpy()
        return fit(X.rows(k), m.zt[k].to_numpy(float))
    x, m, kind = M.expression("mouse", bundle)
    h = pd.to_numeric(m["zt"], errors="coerce")
    k = ((m.arm == name) & h.notna()).to_numpy()
    return fit(K.expression(x[k], kind, scale), h[k].to_numpy(float))


def main():
    limit_threads(8)
    if "check" in sys.argv:
        X, m = D.load("manella", "Liver")
        print(m.groupby([c for c in ("arm", "genotype", "feeding") if c in m]).size())
        return
    A = [dict(a, organ=a["organ"] or "Epidermis") for a in ARMS + MORE if a["kind"] in KIND]
    jobs = sorted({(a["bundle"], a[w]) for a in A for w in ("case", "control")})
    R = dict(zip(jobs, Parallel(n_jobs=8)(delayed(arm)(b, n, SCALE.get(b)) for b, n in jobs)))
    ref, rows, long = mouse_waveform(), [], []
    for a in A:
        (w, cw), (k, ck) = R[a["bundle"], a["control"]], R[a["bundle"], a["case"]]
        own = KIND[a["kind"]] == "own clock only"
        turn = np.exp(1j * np.angle(ck / cw)) if own else 1.0                          # gene peaks put back by the hours the lone clock runs late
        frame = np.exp(1j * np.angle(cw))                                              # hours against the wild type's clock
        g = w.index.intersection(k.index)
        t = pd.DataFrame(dict(gene=g, organ=a["organ"], study=a["study"], site=a["bundle"].split("_")[-1], arm=a["case"], kind=KIND[a["kind"]], b=(k.b[g] * turn * frame).to_numpy(), v=k.v[g].to_numpy(),
                              b0=(w.b[g] * frame).to_numpy(), v0=w.v[g].to_numpy(), p0=w.p[g].to_numpy(), clock_kept=abs(ck / cw)))
        long.append(t)
        cg = t[t.gene.isin(ref.genes)].set_index("gene")                               # sign check: clock genes at their known hours, in wild type and (own clock only) in the arm
        at = pd.Series(np.exp(1j * np.asarray(ref.psi)), index=list(ref.genes)).reindex(cg.index)
        fit_ = lambda b: float((b * np.conj(at)).sum().real / np.abs(b).sum())           # noqa: E731, B023
        rows.append(dict(organ=a["organ"], study=a["study"], arm=a["case"], kind=KIND[a["kind"]], genes=len(g), rhythmic_wt=int((pd.Series(w.p[g]).rank(method="first") * .05 / len(g) >= w.p[g]).sum()),
                         clock_kept=abs(ck / cw), clock_shift_h=float(np.angle(ck / cw) * 12 / np.pi), clock_genes_wt=fit_(cg.b0), clock_genes_arm=fit_(cg.b)))
    T = pd.concat(long, ignore_index=True)
    CACHE.mkdir(exist_ok=True)
    S = T.assign(re=T.b.apply(np.real), im=T.b.apply(np.imag), re0=T.b0.apply(np.real), im0=T.b0.apply(np.imag)).drop(columns=["b", "b0"])
    S.to_parquet(CACHE / "mouse_kept.parquet")
    pd.DataFrame(rows).to_csv(OUT / "mouse_arms.csv", index=False)
    print(pd.DataFrame(rows).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
