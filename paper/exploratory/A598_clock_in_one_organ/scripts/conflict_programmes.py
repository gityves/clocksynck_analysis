"""A581 read again with outputs learned in other mice (Deota 2023), POST HOC (2026-12-24): meals moved by 12 h (Xin 2021: day- against night-restricted;
Manella 2021: day-fed against ad libitum, control genotype). For clock, shared and own outputs: swing kept, hours moved, and the part that stays at its
usual place against the organ's clock (+) or goes 12 h away with the meal (-).

    python conflict_programmes.py      # ../output/posthoc_conflict.csv
"""
import a598 as S  # sets the paths
import mouse as MM
import numpy as np
import pandas as pd
from no_feeding_rhythm import amplitudes

import timed as T

SERIES = [("xin", "heart", "Heart", "D", "N"), ("xin", "kidney", "Kidney cortex", "D", "N"), ("xin", "liver", "Liver", "D", "N"), ("xin", "VAT", "eWAT", "D", "N"),
          ("manella", "Lung", "Lung", "DF", "AL"), ("manella", "Liver", "Liver", "DF", "AL"), ("manella", "WAT", "eWAT", "DF", "AL")]


def main():
    own, shared = S.layers()
    rows = []
    for source, tissue, organ, case, control in SERIES:
        X, d = MM.load(source, tissue)
        if source == "manella":
            k = (d.genotype == "AlbCre").to_numpy()
            X, d = X.rows(k), d[k]
        R = amplitudes(X, d, [case, control], own[organ], shared)
        q, b = R[case][0] / R[control][0], R[case][1] / R[control][1]
        snr = np.abs(R[control][0]) / np.sqrt(np.mean(np.abs(R[control][1] - R[control][0]) ** 2, 0) / 2)
        for j, what in enumerate(("clock", "shared outputs", "own outputs")):
            with_clock, bw = (q[j] * np.exp(-1j * np.angle(q[0]))).real, (b[:, j] * np.exp(-1j * np.angle(b[:, 0]))).real
            rows.append(dict(source=source, tissue=tissue, what=what, snr_control=snr[j], kept=abs(q[j]), kept_lo=np.quantile(np.abs(b[:, j]), .025), kept_hi=np.quantile(np.abs(b[:, j]), .975), moved_h=float(T.hours_of(q[j])),
                             against_clock_h=float(T.hours_of(q[j] / q[0])), stays=with_clock, stays_lo=np.quantile(bw, .025), stays_hi=np.quantile(bw, .975)))
        dd = (b[:, 1] * np.exp(-1j * np.angle(b[:, 0]))).real - (b[:, 2] * np.exp(-1j * np.angle(b[:, 0]))).real
        rows.append(dict(source=source, tissue=tissue, what="shared - own", stays=rows[-2]["stays"] - rows[-1]["stays"], stays_lo=np.quantile(dd, .025), stays_hi=np.quantile(dd, .975)))
    Q = pd.DataFrame(rows)
    Q.to_csv(S.OUT / "posthoc_conflict.csv", index=False)
    print(Q.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
