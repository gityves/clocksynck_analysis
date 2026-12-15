"""A498 post hoc E (2026-12-15, after the score; question from the user): if cancer clock states are detached from host
time and spread around the circle, followers should be found at every phase (bimodal, as clock outputs in tissues), not
in one cluster near 13 h.  Three descriptive tables -> output/posthoc/
  state_shape.csv   per cancer and half: shape of the host-residualised own clock states over patients (|m2| = axial
                    anisotropy, 0 circle, 1 line; isotropic Gaussian median of the same n; long axis in h; R1 = one-sided arc).
  pc1_direction.csv per cancer: PC1 of non-clock expression (oriented so most genes load positively), its complex
                    correlation with the own state and the phase it gives to genes that rise with it.
  gene_phases.csv   first (R1, mean) and second (R2, axis) circular moments of follower acrophases, per screen and gene
                    group; the scrambled check gives the geometry of the estimator alone."""
import warnings

import numpy as np
import pandas as pd

import a498 as A

warnings.filterwarnings("ignore")
OUT = A.OUT / "posthoc"
OUT.mkdir(exist_ok=True)
H = 12 / np.pi
CHIP = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/reference/a498_dl/chipatlas_ARNTL.1.tsv"


def moments(h):
    a = np.asarray(h) / H
    z1, z2 = np.mean(np.exp(1j * a)), np.mean(np.exp(2j * a))
    return dict(n=len(a), R1=abs(z1), mean_h=(np.angle(z1) * H) % 24, R2=abs(z2), axis_h=(np.angle(z2) / 2 * H) % 12,
                frac_8_16h=np.mean((h >= 8) & (h < 16)), frac_20_4h=np.mean((h >= 20) | (h < 4)))


def gene_phases():
    chip = pd.read_csv(CHIP, sep="\t", index_col=0).iloc[:, 0].sort_values(ascending=False).head(500).index
    rows = []
    for s in ("score", "score_pc1", "score_pc3", "check"):
        t = pd.read_csv(A.OUT / s / "genes_pooled.csv.gz")
        t = t[~t.clock_gene]
        for lab, m in (("q<0.1", t.q_phase < 0.1), ("top200", t.p_phase.rank() <= 200), ("p<0.05", t.p_phase < 0.05),
                       ("all", t.p_phase <= 1), ("ARNTL_ChIP p<0.05", t.gene.isin(chip) & (t.p_phase < 0.05))):
            if m.sum():
                rows.append(dict(screen=s, genes=lab, **moments(t.acro_h[m].to_numpy())))
    return pd.DataFrame(rows)


def main():
    halves, host = A.M.load_halves()
    rng = np.random.default_rng(A.SEED)
    shape, pcd = [], []
    for c, h in sorted(halves.items()):
        kA, kB = A.zstate_counts(h, *h.counts(A.BASE.genes), A.BASE)
        iso = np.median([abs(np.sum(z ** 2) / np.sum(abs(z) ** 2)) for z in rng.normal(size=(2000, h.n)) + 1j * rng.normal(size=(2000, h.n))])
        for lab, k in (("A", kA), ("B", kB)):
            kt = A.cres(k, host[c])
            m2 = np.sum(kt ** 2) / np.sum(abs(kt) ** 2)
            shape.append(dict(cancer=c, half=lab, patients=h.n, aniso=abs(m2), aniso_isotropic_median=iso,
                              long_axis_h=(np.angle(m2) / 2 * H) % 12, R1=abs(np.mean(np.exp(1j * np.angle(kt))))))
        cA, cB = h.counts(A.universe(h))
        yS = h.R @ np.log((cA + cB + 0.5) / (h.dA + h.dB)[:, None])
        yS = (yS - yS.mean(0)) / (yS.std(0) + 1e-9)
        U, _, Vt = np.linalg.svd(yS, full_matrices=False)
        sg = np.sign(np.sum(Vt[0]))
        z = U[:, 0] * sg
        z = z - z.mean()
        k = A.cres(kA + kB, host[c])
        r = np.sum(k * z) / np.sqrt(np.sum(abs(k) ** 2) * np.sum(z ** 2))
        pcd.append(dict(cancer=c, patients=h.n, frac_genes_up=np.mean(Vt[0] * sg > 0), rho=abs(r), phase_h=(np.angle(r) * H) % 24))
    for name, d in (("state_shape", pd.DataFrame(shape)), ("pc1_direction", pd.DataFrame(pcd)), ("gene_phases", gene_phases())):
        d.to_csv(OUT / f"{name}.csv", index=False)
        print(name, "\n", d.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
