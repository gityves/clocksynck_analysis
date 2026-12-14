"""A498 characterisation (registered with A498): what do the genes following the cancer cells' own clock have in common?

Input: output/score/genes_pooled.csv.gz and genes_per_cancer.csv.gz (a498.py --stage score).  Clock genes (BASE) are
positive controls and are left out of every set test.
  sets.csv          competitive set tests (a498.set_test): mean T_phase (own clock, common phase) of a set's genes
                    against expression-matched background genes (expression decile x cancers 5-9 / 10-14), with the
                    spread of the set mean under the patient permutations (keeps gene-gene correlation; Gamma tail);
                    BH within each family.
  phase.csv         acrophases of the top genes against GTEx (A100) and the clock genes.
  controls.csv      clock genes: rank percentile and phase error against the GTEx waveform.
  per_cancer_sets.csv  family 1 and hallmark sets per cancer: rank AUC of T_own, set vs rest (descriptive).
  top_genes.csv     pooled top 200 and per-cancer top 30, descriptive.
"""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A488_cancer_outputs/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a488 as R  # noqa: E402
import a498 as A  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES  # noqa: E402

OUT = HERE.parents[1] / "output"
REF = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/reference")
SEED = 498
N_NULL = 10_000  # phase-agreement shuffles
N_TOP = 200
CHIP = ("ARNTL", "CLOCK", "NPAS2", "BHLHE40", "CRY1", "DBP", "NR1D1")
CHIP_TOP = 500
MOTIFS = ("ARNT_01", "ARNT_02", "CACGTG_MYC_Q2", "DBP_Q6", "HLF_01", "TEF_Q6", "RORA1_01", "RORA2_01",
          "DBP_TARGET_GENES", "NR1D1_TARGET_GENES", "RORA_TARGET_GENES")


def gmt(path, keep=None, min_size=0, max_size=10 ** 9):
    op = gzip.open if str(path).endswith(".gz") else open
    out = {}
    with op(path, "rt") as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if (keep is None or x[0] in keep) and min_size <= len(x) - 2 <= max_size:
                out[x[0]] = set(x[2:])
    return out


def chip_sets():
    out = {}
    for tf in CHIP:
        t = pd.read_csv(REF / f"a498_dl/chipatlas_{tf}.1.tsv", sep="\t", index_col=0)
        out[f"ChIP_{tf}_top{CHIP_TOP}"] = set(t.iloc[:, 0].sort_values(ascending=False).index[:CHIP_TOP])
    return out


def families():
    a100 = pd.read_csv(R.A100)
    n = a100.groupby("gene").tissue.nunique()
    cls = pd.read_csv(PAPER / "exploratory/A496_output_classes/output/classes/classes.csv")
    f1 = {**chip_sets(), **{f"motif_{k}": v for k, v in gmt(REF / "a498_dl/c3.tft.v2024.1.Hs.symbols.gmt", set(MOTIFS)).items()},
          "clock_like": set(CLOCK_LIKE)}
    f2 = {"GTEx_rhythmic_ge1": set(n.index[n >= 1]), "GTEx_rhythmic_ge3": set(n.index[n >= 3]), "A488_programme": set(R.programme().gene),
          "mouse_clock_driven": set(cls.gene[cls["class"] == "clock_driven"]), "mouse_system_driven": set(cls.gene[cls["class"] == "system_driven"]),
          "responsive": set(RESPONSIVE_GENES)}
    f3 = gmt(REF / "h.all.v2024.1.Hs.symbols.gmt")
    f4 = gmt(REF / "c5.go.bp.v2024.1.Hs.symbols.gmt", min_size=15, max_size=500)
    return {"1_regulation": f1, "2_rhythm": f2, "3_hallmark": f3, "4_go_bp": f4}


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def run_sets(t, nullT, fam, families_=None):
    """Competitive set tests (`a498.set_test`: matched background, permutation spread of the set mean, Gamma); BH per family."""
    rows = []
    for fname, sets in fam.items():
        if families_ and fname not in families_:
            continue
        r = pd.DataFrame([dict(family=fname, set=k, **A.set_test(t, nullT, v)) for k, v in sets.items()])
        r = r[r["size"] >= 10].copy()
        r["q"] = bh(r.p.to_numpy())
        rows.append(r)
    return pd.concat(rows, ignore_index=True)


def circ_agree(a_h, b_h):
    return float(np.mean(np.cos((np.asarray(a_h) - np.asarray(b_h)) * np.pi / 12)))


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "score"  # "check": the scrambled code check
    src = OUT / which
    out = OUT / ("characterise" if which == "score" else f"characterise_{which}")
    out.mkdir(parents=True, exist_ok=True)
    T = pd.read_csv(src / "genes_pooled.csv.gz")
    nullT_all = np.load(src / "null_T_phase.npy")  # columns aligned with genes_pooled rows
    P = pd.read_csv(src / "genes_per_cancer.csv.gz")
    keep = (~T.clock_gene).to_numpy()
    clock = T[T.clock_gene].copy()
    t = T[keep].reset_index(drop=True)
    nullT = nullT_all[:, keep]
    t["ebin"] = pd.qcut(t.log_mean, 10, labels=False).astype(str) + "_" + np.where(t.cancers >= 10, "hi", "lo")
    fam = families()
    rng = np.random.default_rng(SEED)
    S = run_sets(t, nullT, fam).assign(readout="own_phase")
    S.to_csv(out / "sets.csv", index=False)

    # positive controls
    rk = T.T_phase.rank(pct=True)
    base = R.BASE
    gt = dict(zip(base.genes, (np.asarray(base.psi) * 12 / np.pi) % 24))
    clock = clock.assign(rank_pct=rk[clock.index], gtex_acro_h=clock.gene.map(gt))
    clock["phase_err_h"] = ((clock.acro_h - clock.gtex_acro_h + 12) % 24) - 12
    clock.to_csv(out / "controls.csv", index=False)

    # phases of the top genes
    top = t.sort_values("p_phase").head(N_TOP)
    a100 = pd.read_csv(R.A100)
    a100 = a100.assign(e=np.exp(1j * a100.acro_h.to_numpy() * np.pi / 12)).groupby("gene").agg(z=("e", "mean"), tissues=("tissue", "nunique"))
    a100["gtex_acro_h"] = (np.angle(a100.z) * 12 / np.pi) % 24
    j = top.merge(a100[["gtex_acro_h", "tissues"]], left_on="gene", right_index=True)
    ag = circ_agree(j.acro_h, j.gtex_acro_h)
    nul = np.array([circ_agree(j.acro_h, rng.permutation(j.gtex_acro_h.to_numpy())) for _ in range(N_NULL)])
    # phase clustering against random gene sets of the same size (the noise state is anisotropic: noise phases are not
    # uniform, so a Rayleigh test is invalid)
    z = np.exp(1j * top.acro_h.to_numpy() * np.pi / 12)
    za = np.exp(1j * t.acro_h.to_numpy() * np.pi / 12)
    R1, R2 = abs(np.mean(z)), abs(np.mean(z ** 2))
    draws = np.array([rng.choice(len(za), len(z), replace=False) for _ in range(N_NULL)])
    n1, n2 = abs(za[draws].mean(1)), abs((za[draws] ** 2).mean(1))
    ph = dict(top=len(top), in_gtex=len(j), agreement=ag, agreement_p=float((1 + np.sum(nul >= ag)) / (1 + N_NULL)),
              R1=float(R1), R1_null_median=float(np.median(n1)), R1_p=float((1 + np.sum(n1 >= R1)) / (1 + N_NULL)),
              R2=float(R2), R2_null_median=float(np.median(n2)), R2_p=float((1 + np.sum(n2 >= R2)) / (1 + N_NULL)),
              mean_acro_h=float((np.angle(np.mean(z)) * 12 / np.pi) % 24),
              median_q_top=float(top.q_phase.median()), q_phase_lt_0p1=int((t.q_phase < .1).sum()), q_phase_lt_0p25=int((t.q_phase < .25).sum()))
    pd.DataFrame([ph]).to_csv(out / "phase.csv", index=False)
    j.to_csv(out / "top_in_gtex.csv", index=False)
    hist = np.histogram(top.acro_h, bins=np.arange(0, 25, 2))[0]
    pd.DataFrame(dict(bin_start_h=np.arange(0, 24, 2), top_genes=hist)).to_csv(out / "phase_hist.csv", index=False)

    # per cancer (descriptive)
    from scipy.stats import mannwhitneyu
    rows = []
    for c, g in P[~P.gene.isin(base.genes)].groupby("cancer"):
        for fname in ("1_regulation", "3_hallmark"):
            for k, v in fam[fname].items():
                m = g.gene.isin(v).to_numpy()
                if m.sum() >= 10:
                    u = mannwhitneyu(g.T_own[m], g.T_own[~m], alternative="greater")
                    rows.append(dict(cancer=c, family=fname, set=k, size=int(m.sum()), auc=float(u.statistic / (m.sum() * (~m).sum())),
                                     p_rank=float(u.pvalue), q_own_lt_0p1=int((g.q_own < .1).sum())))
    pd.DataFrame(rows).to_csv(out / "per_cancer_sets.csv", index=False)

    # top genes
    tops = [top.assign(list="pooled_top200")]
    for c, g in P[~P.gene.isin(base.genes)].groupby("cancer"):
        tops.append(g.sort_values("p_own").head(30).assign(list=f"{c}_top30"))
    pd.concat(tops, ignore_index=True).to_csv(out / "top_genes.csv", index=False)

    pd.set_option("display.width", 250)
    print("controls\n", clock[["gene", "T_phase", "q_phase", "rank_pct", "acro_h", "gtex_acro_h", "phase_err_h"]].round(3).to_string(index=False))
    print("phase", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in ph.items()})
    for fm, g in S.groupby("family"):
        print(f"\n{fm}\n", g.sort_values("p").head(12)[["set", "size", "ratio", "p", "q"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
