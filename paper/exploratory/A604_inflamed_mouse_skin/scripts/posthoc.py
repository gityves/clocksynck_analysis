"""A604, after its results (POST HOC): what carries the pooled loss? The test of A592 (labels exchanged within the hour, matched genes) on the two epidermis series, the pool
with each series left out, and the two series of aged epidermis together (GSE84580, epidermal stem cells, read in A592).

    python posthoc.py      # ../output/{posthoc_a592_test,posthoc_leave_one_out,posthoc_aged_epidermis}.csv"""
import warnings

import a604 as A  # sets the paths
import numpy as np
import pandas as pd

S, T, C, M, D, OUT = A.S, A.T, A.C, A.M, A.D, A.OUT


def main():
    warnings.filterwarnings("ignore")
    own, shared = A.programmes()
    rows = []
    for i, c in enumerate(A.ARMS[1:3]):
        x, m, kind = M.expression("mouse", c["bundle"])
        X, case = S.expression(x, kind, None), (m.arm == c["case"]).to_numpy()
        for j, (v, w) in enumerate((("shared", shared), ("own", own["Epidermis"]))):
            rows.append(dict(study=c["study"], disturbance=c["disturbance"], layer=v, **T.compare(X, S.mouse_waveform(), w, T.Animals(m.zt, case), m.arm.astype(str).to_numpy(), seed=(604, i, j))))
    P = pd.DataFrame(rows)
    P.to_csv(OUT / "posthoc_a592_test.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 60)
    print(P[["study", "disturbance", "layer", "kappa", "kappa_lo", "kappa_hi", "p_loss", "p_companion", "leave_h", "leave_lo", "leave_hi", "p_leave"]].round(3).to_string(index=False))
    Q = pd.read_csv(OUT / "arms.csv")
    L = pd.concat([D.pooled(Q[Q.study != s]).assign(left_out=s) for s in ("GSE142165", "GSE294336", "GSE294339")])
    L = L[L.what == "outputs / clock"]
    L.to_csv(OUT / "posthoc_leave_one_out.csv", index=False)
    print(L.round(2).to_string(index=False))
    R = pd.read_csv(A.HERE.parents[2] / "A592_mouse_disease/output/mouse.csv")
    R = R[(R.bundle == "GSE84580_epidermal_stem") & (R.case == "aged")].set_index("programme")
    a, out = Q[(Q.study == "GSE294336")].iloc[0], []
    for v in ("shared",):                                                             # own outputs of epidermal stem cells were not read in A592
        y, se = [np.log(a[f"{v}_kappa"]), np.log(R.loc[v, "kappa"])], [a[f"{v}_se"], R.loc[v, "se_log"]]
        p = S.pool(y, se)
        out.append(dict(layer=v, series=2, kappa=np.exp(p["estimate"]), lo=np.exp(p["lo"]), hi=np.exp(p["hi"]), stem_cells=R.loc[v, "kappa"], stem_lo=R.loc[v, "kappa_lo"], stem_hi=R.loc[v, "kappa_hi"], stem_p_loss=R.loc[v, "p_loss"], stem_p_companion=R.loc[v, "p_companion"]))
    Z = pd.DataFrame(out)
    Z.to_csv(OUT / "posthoc_aged_epidermis.csv", index=False)
    print(Z.round(3).to_string(index=False), "\nprogrammes read in GSE84580:", list(R.index))


if __name__ == "__main__":
    main()
