"""Is clocksync's internal time closer to CHIRAL's DIP or to the time of death? (post hoc, descriptive; 2026-12-02)

Not registered: a descriptive view of `compute_dip_arm.agreement` (A27 part 2, D5b), asked by the user for a slide.
Per GTEx donor (fast deaths, Hardy 1-2; ventilator cases, Hardy 0): the host clock phase of the 15 `v2_gtex` tissues
(`_shared.host_states`, all tissues anchors), CHIRAL's donor internal phase (DIP, h; `data/chiral_DIP.csv`) and the time of
death (TOD). The host phase is rotated onto the TOD by one constant per group (the clock frame's origin is not identified
without times); the DIP is used as given (CHIRAL's clock hours).
Statistics (donors with all three): R = |mean exp(i (a - b))|, the phase locking of two phases up to a constant offset, for
host-DIP, host-TOD and DIP-TOD; paired donor bootstrap (2,000; host not refitted) of R(host, DIP) - R(host, TOD).
Caveat: host and DIP are read from overlapping GTEx clock-gene data, so their agreement includes shared measurement noise;
TOD is independent of both.
Aggregates only (GTEx controlled access): 2D histogram counts on 3 h x 3 h cells, cells with < 5 donors written as NaN.

    python compute_dip_histogram.py
Outputs (paper/results/figure_3/output/gtex_cues/): dip_hist2d.csv, dip_agreement_boot.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import cli, gtex  # noqa: E402
from common.paths import out_dir  # noqa: E402

import _shared as S  # noqa: E402
from _shared import W  # noqa: E402
from compute_dip_arm import FOLDER, read_dip  # noqa: E402
from compute_glucocorticoid import CK  # noqa: E402

BIN_H, MIN_CELL, N_BOOT, SEED = 3, 5, 2000, 20261202
GROUPS = (("fast deaths", (1, 2)), ("ventilator", (0,)))


def lock(a, b) -> float:
    return float(abs(np.exp(1j * (a - b)).mean()))


def hist(x_h, y_h, group, panel) -> pd.DataFrame:
    e = np.arange(0, 24 + BIN_H, BIN_H)
    n, _, _ = np.histogram2d(x_h % 24, y_h % 24, bins=[e, e])
    xs, ys = np.meshgrid(e[:-1], e[:-1], indexing="ij")
    n = np.where(n >= MIN_CELL, n, np.nan)
    return pd.DataFrame(dict(group=group, panel=panel, x_lo=xs.ravel(), y_lo=ys.ravel(), n=n.ravel(),
                             n_total=len(x_h)))


def main(argv=None):
    args = cli.parser(__doc__).parse_args(argv)
    cli.setup(args)
    out = out_dir(FOLDER, False)
    dip = read_dip()
    pb, don = gtex.load(tissues=S.TISSUES, hardy=(0, 1, 2), genes=CK, depth="library_size", require_tod=False)
    rng = np.random.default_rng(SEED)
    H, rows = [], []
    for lab, hd in GROUPS:
        host = S.host_states(pb[pb.donor.isin(don.index[don.hardy.isin(hd)])], list(S.TISSUES), name=lab)
        s = host.index.intersection(dip.index).intersection(don.index[don.tod.notna()])
        phi = np.angle(host.loc[s, "x"].to_numpy() + 1j * host.loc[s, "y"].to_numpy())
        t = W * don.tod.loc[s].to_numpy(float)
        d = W * dip.loc[s].to_numpy(float)
        phi_t = phi - np.angle(np.exp(1j * (phi - t)).mean())  # host phase on the TOD frame (one constant)
        H += [hist(t / W, d / W, lab, "dip"), hist(t / W, phi_t / W, lab, "host")]
        obs = dict(host_dip=lock(phi, d), host_tod=lock(phi, t), dip_tod=lock(d, t))
        boot = []
        for _ in range(N_BOOT):
            i = rng.integers(0, len(s), len(s))
            boot.append(lock(phi[i], d[i]) - lock(phi[i], t[i]))
        lo, hi = np.quantile(boot, [0.025, 0.975])
        rows.append(dict(group=lab, n=len(s), R_host_dip=obs["host_dip"], R_host_tod=obs["host_tod"],
                         R_dip_tod=obs["dip_tod"], diff_host_dip_minus_host_tod=obs["host_dip"] - obs["host_tod"],
                         diff_lo95=lo, diff_hi95=hi, share_boot_above_0=float(np.mean(np.array(boot) > 0))))
    pd.concat(H, ignore_index=True).to_csv(out / "dip_hist2d.csv", index=False)
    r = pd.DataFrame(rows)
    r.to_csv(out / "dip_agreement_boot.csv", index=False)
    print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
