"""A427: meta-analysis of the cancer arc (which circadian properties of tumours are common across cancer types, which are
type-specific, and is type specificity inherited from the tissue of origin?).

Registered in paper/docs/registered_experiments.md ("## A427"). One scoring run. Every per-cancer input was seen (NOT
BLIND); the pooled estimates, tau, I^2, prediction intervals, Q, leave-one-out flags and the cross-cancer correlations are
blind. Inputs: the per-cancer files named in `SOURCES` below and the inventory (`inventory/estimates.csv`); aggregates only
(no GTEx per-donor rows: the tissue couplings are the A104 tissue table).

Meta-analysis (numpy / scipy): random effects, REML tau^2, Hartung-Knapp-Sidik-Jonkman 95 % interval of the pooled effect
(t with k - 1 df; the Knapp-Hartung floor q >= 1 is reported beside), 95 % prediction interval (t with k - 2 df), Cochran Q,
I^2. Before the real run the functions are validated on simulated meta-analyses with known tau (`validate`).

    RUN_CAP_GB=10 paper/common/run.sh paper/exploratory/A427_cancer_meta/scripts/a427.py

Outputs (output/): per_readout.csv, per_cancer.csv, forest_long.csv, h427.csv, descriptive_clock_genes.csv,
descriptive_other.csv, descriptive_prognosis.csv, moderators.csv, subtype_candidates.csv, implementation_choices.csv.
"""

from __future__ import annotations

import itertools
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
REPO = HERE.parents[3]
OUT = HERE.parent / "output"
INV = HERE.parent / "inventory" / "estimates.csv"
A401 = EXP / "A401_cancer_timekeeping" / "output"
A304 = EXP / "A304_cancer_gain_departure" / "output"
A138 = EXP / "A138_cancer_estimability" / "output"
A104 = REPO / "paper" / "results" / "figure_2" / "output" / "backbone" / "a104_gtex_tissues.csv"
PRO_CACHE = REPO / "paper" / "results" / "figure_5" / "output" / "cancer" / "cache"
SEED = 427
T0 = time.time()

TCGA = {"ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "DLBC", "ESCA", "GBM", "HNSC", "KICH", "KIRC", "KIRP", "LAML", "LGG",
        "LIHC", "LUAD", "LUSC", "MESO", "OV", "PAAD", "PCPG", "PRAD", "READ", "SARC", "SKCM", "STAD", "TGCT", "THCA", "THYM",
        "UCEC", "UCS", "UVM"}
# GTEx tissue of origin (registered mapping); only tissues present in the A104 table carry a coupling
TISSUE = {"BRCA": "Breast - Mammary Tissue", "COAD": "Colon - Transverse", "KIRC": "Kidney - Cortex", "KIRP": "Kidney - Cortex",
          "LIHC": "Liver", "LUAD": "Lung", "LUSC": "Lung", "PRAD": "Prostate", "THCA": "Thyroid", "STAD": "Stomach",
          "ESCA": "Esophagus - Mucosa", "PAAD": "Pancreas", "OV": "Ovary", "BLCA": "Bladder", "CESC": "Uterus", "UCEC": "Uterus"}
Z95 = 1.6448536269514722


def log(*a):
    print(f"[{(time.time() - T0) / 60:6.1f} min]", *a, flush=True)


# ---------------------------------------------------------------------------------------------------------------------
# random-effects meta-analysis
# ---------------------------------------------------------------------------------------------------------------------

def reml_tau2(y: np.ndarray, s: np.ndarray) -> float:
    """REML estimate of tau^2 (>= 0): root of the restricted-likelihood score, 0 if the score is negative at 0."""
    y, v = np.asarray(y, float), np.asarray(s, float) ** 2

    def score(t2):
        w = 1.0 / (v + t2)
        mu = np.sum(w * y) / np.sum(w)
        return np.sum(w ** 2 * (y - mu) ** 2) - (np.sum(w) - np.sum(w ** 2) / np.sum(w))

    if len(y) < 2 or score(0.0) <= 0:
        return 0.0
    hi = max(1.0, 10 * (np.var(y, ddof=1) + v.max()))
    while score(hi) > 0:
        hi *= 10
    return float(optimize.brentq(score, 0.0, hi, xtol=1e-12, rtol=1e-12))


def random_effects(y, s) -> dict:
    """Pooled random-effects estimate with HKSJ interval, prediction interval, Q and I^2."""
    y, s = np.asarray(y, float), np.asarray(s, float)
    k = len(y)
    out = dict(k=k)
    w0 = 1.0 / s ** 2
    mu0 = np.sum(w0 * y) / np.sum(w0)
    q = float(np.sum(w0 * (y - mu0) ** 2))
    out.update(Q=q, Q_df=k - 1, Q_p=float(stats.chi2.sf(q, k - 1)) if k > 1 else np.nan,
               I2=float(max(0.0, (q - (k - 1)) / q)) if q > 0 and k > 1 else 0.0)
    t2 = reml_tau2(y, s)
    w = 1.0 / (s ** 2 + t2)
    mu = float(np.sum(w * y) / np.sum(w))
    se_model = float(1.0 / np.sqrt(np.sum(w)))
    qhk = float(np.sum(w * (y - mu) ** 2) / (k - 1)) if k > 1 else np.nan
    se_hk = float(np.sqrt(qhk) * se_model)
    se_hk_floor = float(np.sqrt(max(1.0, qhk)) * se_model)
    tq = stats.t.ppf(0.975, k - 1)
    out.update(pooled=mu, tau2=t2, tau=float(np.sqrt(t2)), se_model=se_model, se_hksj=se_hk, hksj_q=qhk,
               ci_lo=mu - tq * se_hk, ci_hi=mu + tq * se_hk, ci_lo_floor=mu - tq * se_hk_floor, ci_hi_floor=mu + tq * se_hk_floor,
               p_hksj=float(2 * stats.t.sf(abs(mu) / se_hk, k - 1)) if se_hk > 0 else np.nan)
    if k >= 3:
        tp = stats.t.ppf(0.975, k - 2)
        half = tp * np.sqrt(t2 + se_model ** 2)
        out.update(pi_lo=mu - half, pi_hi=mu + half)
    else:
        out.update(pi_lo=np.nan, pi_hi=np.nan)
    out["weights"] = w / np.sum(w)
    return out


def loo_outliers(y, s) -> pd.DataFrame:
    """Leave-one-out 95 % prediction interval of the other cancers. `outlier` compares the observed estimate with the
    interval widened by its own sampling variance (a new cancer's estimate); `outlier_true_pi` compares it with the
    registered interval of the true effect (tau^2 + se_pooled^2 only)."""
    y, s = np.asarray(y, float), np.asarray(s, float)
    rows = []
    for i in range(len(y)):
        m = np.arange(len(y)) != i
        if m.sum() < 3:
            rows.append(dict(loo_lo=np.nan, loo_hi=np.nan, loo_lo_obs=np.nan, loo_hi_obs=np.nan, outlier=False, outlier_true_pi=False))
            continue
        r = random_effects(y[m], s[m])
        tp = stats.t.ppf(0.975, m.sum() - 2)
        half_obs = tp * np.sqrt(r["tau2"] + r["se_model"] ** 2 + s[i] ** 2)
        rows.append(dict(loo_lo=r["pi_lo"], loo_hi=r["pi_hi"], loo_lo_obs=r["pooled"] - half_obs, loo_hi_obs=r["pooled"] + half_obs,
                         outlier=bool(abs(y[i] - r["pooled"]) > half_obs),
                         outlier_true_pi=bool(y[i] < r["pi_lo"] or y[i] > r["pi_hi"])))
    return pd.DataFrame(rows)


def holm(p) -> np.ndarray:
    """Holm step-down adjusted p-values (NaN kept)."""
    p = np.asarray(p, float)
    adj = np.full(len(p), np.nan)
    idx = np.where(np.isfinite(p))[0]
    o = idx[np.argsort(p[idx])]
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(o) - r) * p[i])
        adj[i] = min(1.0, run)
    return adj


def validate(reps: int = 3000) -> None:
    """Simulated meta-analyses with known tau: bias of the REML tau, coverage of the HKSJ interval of mu and of the
    prediction interval of a new true effect, Q rejection rate at tau = 0. Raises if a tolerance is missed."""
    rng = np.random.default_rng(SEED)
    k, mu = 10, 0.2
    res = {}
    for tau in (0.0, 0.15, 0.3):
        est, cov, picov, qrej, i2 = [], [], [], [], []
        for _ in range(reps):
            s = rng.uniform(0.08, 0.3, k)
            theta = mu + tau * rng.standard_normal(k)
            y = theta + s * rng.standard_normal(k)
            r = random_effects(y, s)
            est.append(r["tau"])
            cov.append(r["ci_lo"] <= mu <= r["ci_hi"])
            new = mu + tau * rng.standard_normal()
            picov.append(r["pi_lo"] <= new <= r["pi_hi"])
            qrej.append(r["Q_p"] < 0.05)
            i2.append(r["I2"])
        res[tau] = dict(tau_mean=np.mean(est), tau_median=np.median(est), ci_cov=np.mean(cov), pi_cov=np.mean(picov),
                        q_reject=np.mean(qrej), I2=np.mean(i2))
        log(f"validate tau={tau}: " + ", ".join(f"{a}={b:.3f}" for a, b in res[tau].items()))
    assert abs(res[0.3]["tau_mean"] - 0.3) < 0.05 and abs(res[0.15]["tau_mean"] - 0.15) < 0.05
    assert all(res[t]["ci_cov"] > 0.93 for t in res), "HKSJ coverage"
    # the t_{k-2} prediction interval with an estimated tau is known to under-cover at k ~ 10 and moderate tau (0.86 here)
    assert all(res[t]["pi_cov"] > 0.82 for t in res), "PI coverage"
    assert abs(res[0.0]["q_reject"] - 0.05) < 0.02, "Q rejection at tau 0"
    # exact check: two equal-variance studies: pooled mean, Q = (y1 - y2)^2 / (2 s^2), REML tau^2 = var(y) - s^2
    r = random_effects([0.1, 0.3], [0.1, 0.1])
    assert abs(r["pooled"] - 0.2) < 1e-12 and abs(r["Q"] - 2.0) < 1e-12 and abs(r["tau2"] - 0.01) < 1e-8
    r = random_effects([0.0, 1.0, 2.0, 3.0], [0.1] * 4)          # tau^2 ~ var(y) - s^2 for equal variances (REML = sample var)
    assert abs(r["tau2"] - (np.var([0, 1, 2, 3], ddof=1) - 0.01)) < 1e-6


# ---------------------------------------------------------------------------------------------------------------------
# readout tables
# ---------------------------------------------------------------------------------------------------------------------

def pooled_label(c: str) -> bool:
    return c in TCGA


def z_table(df: pd.DataFrame, cancer, z, extra=None) -> pd.DataFrame:
    t = pd.DataFrame({"cancer": df[cancer].to_numpy(), "effect": df[z].to_numpy(float), "se": 1.0})
    if extra:
        for k_, v in extra.items():
            t[k_] = df[v].to_numpy()
    return t


def p5_readouts(c2_path: Path, per_cancer_426: Path) -> dict:
    """P5 colder-louder (and A403c alone) from an A403c `c2.csv` and an A426 score `per_cancer.csv` (defaults of `build_readouts`;
    A512 points them at the `_a512` folders)."""
    R = {}
    # P5 colder-louder: phase-free slope of loudness on the immune-hot score; inverse-variance combination of A403c and A426
    c2 = pd.read_csv(c2_path)
    c2 = c2[(c2.readout == "immune_hot") & (c2.loudness == "phase_free") & (c2.cancer != "pooled")]
    b = pd.read_csv(per_cancer_426)
    b = b[(b.readout == "immune_hot") & (b.cancer != "pooled")]
    m = c2[["cancer", "slope", "boot_sd", "matched_median", "matched_q05", "matched_q95", "patients"]].merge(
        b[["cancer", "slope", "boot_sd", "patients"]], on="cancer", how="outer", suffixes=("_403", "_426"))
    w3, w6 = 1 / m.boot_sd_403 ** 2, 1 / m.boot_sd_426 ** 2
    ws = w3.fillna(0) + w6.fillna(0)
    m["effect"] = (w3.fillna(0) * m.slope_403.fillna(0) + w6.fillna(0) * m.slope_426.fillna(0)) / ws
    m["se"] = 1 / np.sqrt(ws)
    m["n"] = m.patients_403.fillna(0) + m.patients_426.fillna(0)
    m["comp_mu"] = m.matched_median
    m["comp_sd"] = (m.matched_q95 - m.matched_q05) / (2 * Z95)
    both = m[["cancer", "effect", "se", "comp_mu", "comp_sd", "n", "slope_403", "slope_426", "boot_sd_403", "boot_sd_426"]]
    R["P5_colder_louder"] = dict(table=both, role="primary", direction=-1, scale="slope of phase-free loudness on immune-hot (SD units)",
                                 z_companion="approx", source=f"{c2_path} (A403c, immune_hot phase_free) combined by inverse variance with "
                                                              f"{per_cancer_426} (A426 blind replication)")
    a = m.dropna(subset=["slope_403"]).assign(effect=lambda d: d.slope_403, se=lambda d: d.boot_sd_403, n=lambda d: d.patients_403)
    R["P5_colder_louder_A403c_alone"] = dict(table=a[["cancer", "effect", "se", "comp_mu", "comp_sd", "n"]], role="beside", direction=-1,
                                             scale="slope (A403c only, post hoc discovery)", z_companion="approx", source=f"{c2_path}")
    return R


def build_readouts() -> dict:
    """name -> dict(table (cancer, effect, se, [companion median/sd/z]), role, direction, scale, source, companion set info)."""
    R = {}
    inv = pd.read_csv(INV, low_memory=False)

    # P1 bulk tumour-normal pairing: Poisson-corrected corr minus the per-cancer matched (14-gene) median; SE = 90 % width / 3.29
    a3 = pd.read_csv(A304 / "score" / "a3_per_cancer.csv")
    rp = pd.read_csv(A138 / "responsive" / "per_cancer.csv")
    un = pd.read_csv(A138 / "score" / "per_unit.csv")
    un = un[un.hypothesis == "H138.4"].set_index("unit").statistic
    t = a3.merge(rp, on="cancer")
    assert np.allclose(t.set_index("cancer")["corr"].sort_index(), un.sort_index(), atol=1e-6), "A304 A3 corr != A138 statistic"
    t["effect"] = t["corr"] - t.matched14_median
    t["se"] = (t.corr_hi - t.corr_lo) / 3.29
    t["comp_mu"] = t.responsive_median - t.matched14_median                       # companion excess (responsive sets)
    t["comp_sd"] = (t.responsive_q95 - t.responsive_median) / Z95
    R["P1_bulk_pairing"] = dict(table=t[["cancer", "effect", "se", "comp_mu", "comp_sd", "n"]], role="primary", direction=1,
                                scale="corr - matched14 median", z_companion="approx",
                                source=f"{A304 / 'score/a3_per_cancer.csv'} (corr, 90 % bootstrap); {A138 / 'responsive/per_cancer.csv'} (matched14 median; responsive median, q95)")

    # P2 stroma keeps the tumour's time: A401 P401 z (14 genes; leave-one-out / pairwise), SE 1
    p = pd.read_csv(A401 / "power" / "p401.csv")
    for rd, nm, role in (("14", "P2_stroma_P401", "primary"), ("core", "P2_stroma_P401_core", "sensitivity")):
        q = p[(p.readout.astype(str) == rd) & (p.status == "ok") & p.z_pooled.notna()]
        R[nm] = dict(table=z_table(q, "cancer", "z_pooled", {"n": "patients"}), role=role, direction=1, scale="z vs 200 matched sets",
                     z_companion="direct", source=f"{A401 / 'power/p401.csv'} (readout {rd}, z_pooled)")
    q = p[(p.readout.astype(str) == "14") & (p.status == "ok") & p.z_pooled.notna() & (p.gate_passes == True)]  # noqa: E712
    R["P2_stroma_P401_gate_pass"] = dict(table=z_table(q, "cancer", "z_pooled", {"n": "patients"}), role="sensitivity", direction=1,
                                         scale="z vs 200 matched sets", z_companion="direct",
                                         source=f"{A401 / 'power/p401.csv'} (readout 14; cancers whose anchors gate passed)")

    # P3 purified cancer cells (A423 c_HIGH), P4 tumour epithelium as labelled (A401 c_mal), P4b A423 c_LOW
    a423 = pd.read_csv(A401 / "a423" / "score" / "per_cancer.csv")
    a423["readout"] = a423.readout.astype(str)
    for rd, sfx, role in (("14", "", "primary"), ("core", "_core", "sensitivity")):
        for tgt, nm, rl in (("epi_high", "P3_cancer_cells_cHIGH", role), ("epi_low", "P4b_epithelium_cLOW", "beside" if rd == "14" else "sensitivity")):
            q = a423[(a423.readout == rd) & (a423.target == tgt) & (a423.patients >= 5)]
            R[nm + sfx] = dict(table=z_table(q, "cancer", "z", {"n": "patients"}), role=rl, direction=1, scale="z vs 200 matched sets",
                               z_companion="direct", source=f"{A401 / 'a423/score/per_cancer.csv'} (readout {rd}, target {tgt}, >= 5 split patients)",
                               sets=("a423", rd, tgt))
    a401 = pd.read_csv(A401 / "score" / "per_cancer.csv")
    a401["readout"] = a401.readout.astype(str)
    for rd, sfx, role in (("14", "", "primary"), ("core", "_core", "sensitivity")):
        q = a401[(a401.readout == rd) & (a401.status == "ok") & a401.z_mal.notna()]
        R["P4_epithelium_as_labelled" + sfx] = dict(table=z_table(q, "cancer", "z_mal", {"n": "patients"}), role=role, direction=1,
                                                    scale="z vs 200 matched sets", z_companion="direct",
                                                    source=f"{A401 / 'score/per_cancer.csv'} (readout {rd}, z_mal)", sets=("a401", rd, None))
    R.update(p5_readouts(A401 / "a403c" / "c2.csv", A401 / "a426" / "score" / "per_cancer.csv"))
    # P6 proliferation and gain (A424): reported, not re-tested
    h = pd.read_csv(A304 / "a424" / "score" / "per_cancer.csv")
    R["P6_prolif_gain_A424"] = dict(table=pd.DataFrame(dict(cancer=h.cancer, effect=h.slope_prolif, se=h.se_prolif, n=h.n)), role="reported",
                                    direction=-1, scale="gain slope on proliferation (adjusted for ABSOLUTE purity)", z_companion="none",
                                    source=f"{A304 / 'a424/score/per_cancer.csv'}")
    return R


# ---------------------------------------------------------------------------------------------------------------------
# companions
# ---------------------------------------------------------------------------------------------------------------------

def pooled_over_sets(Z: np.ndarray, se: np.ndarray) -> np.ndarray:
    """REML pooled effect for every set (rows of Z: sets x cancers)."""
    return np.array([random_effects(z, se)["pooled"] for z in Z])


def per_set_companion(spec, cancers, mean_sd: dict) -> dict | None:
    """Per companion set index: z of the matched set (coupling - matched mean) / matched sd, per cancer, SE 1, pooled by the
    same random-effects model. Sets are independent across cancers, so aligning them by index is arbitrary but valid."""
    kind, rd, tgt = spec
    cols = {}
    for c in cancers:
        f = A401 / ("score" if kind == "a401" else "a423/score") / f"matched_{c}.csv"
        if not f.exists():
            return None
        d = pd.read_csv(f)
        d = d[d.readout.astype(str) == rd]
        if tgt is not None:
            d = d[d.target == f"tumour:{tgt}"]
        mu, sd = mean_sd[c]
        cols[c] = ((d.set_index("set").coupling - mu) / sd).dropna()
    Z = pd.DataFrame(cols).dropna().to_numpy()
    if Z.shape[0] < 20:
        return None
    pooled = pooled_over_sets(Z, np.ones(Z.shape[1]))
    return dict(median=float(np.median(pooled)), q05=float(np.quantile(pooled, 0.05)), q95=float(np.quantile(pooled, 0.95)), n_sets=int(Z.shape[0]))


def approx_companion(mu_c, sd_c, se, direction, nsim=2000) -> dict:
    """NOT the registered per-set check (per-set values per cancer are not on disk for P1 and P5): the companion value of
    each cancer is drawn from a normal with the per-cancer companion median and SD recovered from its q95 (and q05)."""
    rng = np.random.default_rng([SEED, 7])
    Z = mu_c + sd_c * rng.standard_normal((nsim, len(mu_c)))
    pooled = pooled_over_sets(Z, se)
    return dict(median=float(np.median(pooled)), q05=float(np.quantile(pooled, 0.05)), q95=float(np.quantile(pooled, 0.95)), n_sets=nsim)


# ---------------------------------------------------------------------------------------------------------------------
# main analysis of the primary readouts
# ---------------------------------------------------------------------------------------------------------------------

def classify(r: dict, direction: int, clock_specific, n_beyond: int) -> str:
    if r["k"] < 5:
        return "Not decidable"
    beyond0 = (r["ci_lo"] > 0) or (r["ci_hi"] < 0)
    if beyond0 and clock_specific is True:
        return "Common and consistent" if (r["pi_lo"] > 0 or r["pi_hi"] < 0) else "Common but variable"
    if beyond0 and clock_specific is None:
        return "Beyond 0; clock-specificity not decidable (no per-set companions)"
    if r["Q_p"] < 0.05 and n_beyond >= 1:
        return "Type-specific"
    if (not beyond0) and r["Q_p"] >= 0.05:
        return "Bounded absent"
    return "Unclassified (heterogeneous or not beyond companions, no cancer individually beyond)"


def analyse(R: dict):
    pr, pc, forest = [], [], []
    for name, spec in R.items():
        t = spec["table"].copy()
        t["in_pool"] = t.cancer.map(pooled_label)
        t = t.reset_index(drop=True)
        use = t[t.in_pool].reset_index(drop=True)
        d = spec["direction"]
        r = random_effects(use.effect, use.se) if len(use) >= 2 else dict(k=len(use))
        log(f"{name}: k={len(use)} (not pooled: {sorted(t[~t.in_pool].cancer)})")
        # individual tests vs companions
        if spec["z_companion"] == "direct":
            z = use.effect.to_numpy()
        elif spec["z_companion"] == "approx":
            z = ((use.effect - use.comp_mu) / use.comp_sd).to_numpy()
        else:
            z = np.full(len(use), np.nan)
        z_dir = d * z
        p_ind = stats.norm.sf(z_dir)
        padj = holm(p_ind)
        beyond = padj < 0.05
        lo = loo_outliers(use.effect, use.se) if len(use) >= 4 else pd.DataFrame({"outlier": [False] * len(use), "outlier_true_pi": [False] * len(use)})
        # companion check
        comp = None
        comp_src = "none on disk (per-set values per cancer absent)"
        if "sets" in spec:
            ms = {}
            src = (A401 / "score" / "per_cancer.csv") if spec["sets"][0] == "a401" else (A401 / "a423" / "score" / "per_cancer.csv")
            df = pd.read_csv(src)
            df["readout"] = df.readout.astype(str)
            df = df[df.readout == spec["sets"][1]]
            if spec["sets"][2] is not None:
                df = df[df.target == spec["sets"][2]]
            for _, x in df.iterrows():
                ms[x.cancer] = (x.matched_mean, x.matched_sd)
            comp = per_set_companion(spec["sets"], list(use.cancer), ms)
            comp_src = "per-set matched_<cancer>.csv (z of each matched set, pooled per set index)" if comp else comp_src
        approx = None
        if spec["z_companion"] == "approx" and len(use) >= 3:
            approx = approx_companion(use.comp_mu.to_numpy(), use.comp_sd.to_numpy(), use.se.to_numpy(), d)
        if spec["z_companion"] == "direct":
            by_construction = True
        else:
            by_construction = False
        if len(use) >= 2:
            sgn = np.sign(r["pooled"])
            if spec["role"] == "reported":
                cs = None
            elif comp is not None:
                beyond_comp = r["pooled"] > comp["q95"] if sgn > 0 else r["pooled"] < comp["q05"]
                cs = bool(beyond_comp and ((r["ci_lo"] > 0) or (r["ci_hi"] < 0)))
            elif by_construction:
                cs = bool((r["ci_lo"] > 0) or (r["ci_hi"] < 0))
            else:
                cs = None
            cls = "Reported, not re-tested" if spec["role"] == "reported" else classify(r, d, cs, int(np.nansum(beyond)))
            cls_floor = None
            if spec["role"] != "reported":
                rf = dict(r, ci_lo=r["ci_lo_floor"], ci_hi=r["ci_hi_floor"])
                cs_f = cs
                if cs is not None and comp is None:                      # by construction: only the interval matters
                    cs_f = bool(rf["ci_lo"] > 0 or rf["ci_hi"] < 0)
                elif cs is not None:
                    cs_f = bool(cs and (rf["ci_lo"] > 0 or rf["ci_hi"] < 0))
                cls_floor = classify(rf, d, cs_f, int(np.nansum(beyond)))
            row = dict(readout=name, role=spec["role"], scale=spec["scale"], direction=d, k=r["k"], cancers=";".join(use.cancer),
                       pooled=r["pooled"], ci_lo=r["ci_lo"], ci_hi=r["ci_hi"], p_hksj=r["p_hksj"], ci_lo_floor=r["ci_lo_floor"], ci_hi_floor=r["ci_hi_floor"],
                       tau=r["tau"], tau2=r["tau2"], I2=r["I2"], Q=r["Q"], Q_df=r["Q_df"], Q_p=r["Q_p"], pi_lo=r["pi_lo"], pi_hi=r["pi_hi"],
                       direction_match=bool(sgn == d), companion_source=comp_src,
                       companion_n_sets=comp["n_sets"] if comp else np.nan, companion_median=comp["median"] if comp else np.nan,
                       companion_q05=comp["q05"] if comp else np.nan, companion_q95=comp["q95"] if comp else np.nan,
                       approx_companion_median=approx["median"] if approx else np.nan, approx_companion_q05=approx["q05"] if approx else np.nan,
                       approx_companion_q95=approx["q95"] if approx else np.nan,
                       approx_beyond=(None if not approx else bool(r["pooled"] > approx["q95"] if sgn > 0 else r["pooled"] < approx["q05"])),
                       clock_specific=cs, n_individually_beyond=int(np.nansum(beyond)), n_outliers=int(lo.outlier.sum()),
                       classification=cls, classification_floor=cls_floor)
            pr.append(row)
            wts = r["weights"]
            for j in range(len(use)):
                x = use.iloc[j]
                pc.append(dict(readout=name, role=spec["role"], cancer=x.cancer, in_pool=True, n=x.get("n", np.nan), effect=x.effect, se=x.se,
                               z_vs_companion=z[j], z_oriented=z_dir[j], p_one_sided=p_ind[j], holm_within_readout=padj[j],
                               beyond_companions=bool(beyond[j]) if np.isfinite(padj[j]) else None,
                               loo_pi_lo=lo["loo_lo"].iloc[j] if "loo_lo" in lo else np.nan, loo_pi_hi=lo["loo_hi"].iloc[j] if "loo_hi" in lo else np.nan,
                               loo_lo_obs=lo["loo_lo_obs"].iloc[j] if "loo_lo_obs" in lo else np.nan,
                               loo_hi_obs=lo["loo_hi_obs"].iloc[j] if "loo_hi_obs" in lo else np.nan,
                               outlier=bool(lo.outlier.iloc[j]), outlier_true_pi=bool(lo.outlier_true_pi.iloc[j]), re_weight=wts[j]))
                forest.append(dict(readout=name, role=spec["role"], row_type="cancer", label=x.cancer, effect=x.effect, se=x.se,
                                   lo95=x.effect - 1.96 * x.se, hi95=x.effect + 1.96 * x.se, weight=wts[j]))
            forest += [dict(readout=name, role=spec["role"], row_type="pooled_HKSJ", label="pooled", effect=r["pooled"], se=r["se_hksj"], lo95=r["ci_lo"], hi95=r["ci_hi"], weight=1.0),
                       dict(readout=name, role=spec["role"], row_type="prediction", label="prediction interval", effect=r["pooled"], se=np.nan, lo95=r["pi_lo"], hi95=r["pi_hi"], weight=np.nan)]
        for j in range(len(t)):
            x = t.iloc[j]
            if not x.in_pool:
                pc.append(dict(readout=name, role=spec["role"], cancer=x.cancer, in_pool=False, n=x.get("n", np.nan), effect=x.effect, se=x.se))
    pr = pd.DataFrame(pr)
    main = pr.role == "primary"
    pr["holm_adj_p"] = np.nan
    pr.loc[main, "holm_adj_p"] = holm(pr.loc[main, "p_hksj"])
    return pr, pd.DataFrame(pc), pd.DataFrame(forest)


# ---------------------------------------------------------------------------------------------------------------------
# H427.1 / H427.2: tissue-of-origin inheritance
# ---------------------------------------------------------------------------------------------------------------------

def exact_spearman_p(x, y, nperm=100_000, seed=SEED, max_exact=10) -> tuple[float, float, str]:
    """Spearman rho (average ranks) and one-sided p (rho >= observed): all n! permutations for n <= max_exact, else nperm
    random permutations (p = (1 + #{null >= obs}) / (nperm + 1))."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    cx, cy = rx - rx.mean(), ry - ry.mean()
    den = np.sqrt((cx ** 2).sum() * (cy ** 2).sum())
    obs = float((cx * cy).sum() / den)
    if n <= max_exact:
        P = np.array(list(itertools.permutations(range(n))), dtype=np.int8)
        cnt = 0
        for a in range(0, len(P), 500_000):
            s = (cx[None, :] * cy[P[a:a + 500_000]]).sum(1) / den
            cnt += int((s >= obs - 1e-12).sum())
        return obs, cnt / len(P), f"exact ({len(P)} permutations)"
    rng = np.random.default_rng([seed, n])
    cnt = 0
    for _ in range(nperm // 10_000):
        P = np.argsort(rng.random((10_000, n)), axis=1)
        s = (cx[None, :] * cy[P]).sum(1) / den
        cnt += int((s >= obs - 1e-12).sum())
    return obs, (1 + cnt) / (nperm + 1), f"{nperm} random permutations, seed {seed}"


def h427(R: dict) -> pd.DataFrame:
    a104 = pd.read_csv(A104).set_index("tissue").coupling
    rows = []
    for hid, nm, lab in (("H427.1", "P3_cancer_cells_cHIGH", "primary: P3 z (purified cancer cells)"), ("H427.2", "P1_bulk_pairing", "secondary: P1 bulk pairing excess")):
        t = R[nm]["table"]
        t = t[t.cancer.map(pooled_label)]
        unmapped = [c for c in t.cancer if c not in TISSUE]
        no_coup = [c for c in t.cancer if c in TISSUE and TISSUE[c] not in a104.index]
        t = t[[c in TISSUE and TISSUE[c] in a104.index for c in t.cancer]].copy()
        t["coupling"] = [float(a104[TISSUE[c]]) for c in t.cancer]
        rho, p, how = exact_spearman_p(t.coupling, t.effect)
        rows.append(dict(hypothesis=hid, description=lab, n=len(t), cancers=";".join(t.cancer), tissues=";".join(TISSUE[c] for c in t.cancer),
                         rho=rho, p_one_sided=p, method=how, no_tissue_mapping=";".join(unmapped), tissue_not_in_A104=";".join(no_coup)))
    out = pd.DataFrame(rows)
    out["holm_adj_p"] = holm(out.p_one_sided)
    out["pass_holm_05"] = out.holm_adj_p < 0.05
    out["pass_raw_05"] = out.p_one_sided < 0.05
    # critical rho for the sample size (one-sided 0.05), for power context
    return out


# ---------------------------------------------------------------------------------------------------------------------
# moderators, descriptive readouts, subtype candidates
# ---------------------------------------------------------------------------------------------------------------------

def covariates(inv: pd.DataFrame) -> pd.DataFrame:
    pur = pd.read_csv(A401 / "power" / "purity.csv").set_index("tcga").mean_purity.rename("purity_mean_absolute")
    spread = {}
    for f in sorted(PRO_CACHE.glob("tcga_tumours_*.parquet")):
        c = f.stem.replace("tcga_tumours_", "")
        spread[c] = float(pd.read_parquet(f, columns=["prolif"]).prolif.std())
    a83 = inv[(inv.amendment == "A83") & (inv.readout_name == "clock_shaped_share_all_tumours")].set_index("cancer").estimate.rename("a83_share")
    cov = pd.concat([pur, pd.Series(spread, name="proliferation_sd"), a83], axis=1)
    cov["a83_share_minus_null"] = a83 - inv[(inv.amendment == "A83") & (inv.readout_name == "clock_shaped_share_all_tumours")].set_index("cancer").companion_median
    return cov


def moderators(pc: pd.DataFrame, cov: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for name, g in pc[pc.in_pool & pc.readout.str.match(r"P[1-5]")].groupby("readout"):
        g = g.set_index("cancer")
        for c in list(cov.columns) + ["immune_infiltration"]:
            if c == "immune_infiltration":
                rows.append(dict(readout=name, covariate=c, n=0, rho=np.nan, note="no cancer-level immune infiltration on disk (A127 score is centred within cancer); not computed"))
                continue
            d = pd.concat([g.effect, cov[c]], axis=1, keys=["e", "x"]).dropna()
            rho = float(stats.spearmanr(d.x, d.e).statistic) if len(d) >= 4 and d.x.nunique() > 1 else np.nan
            rows.append(dict(readout=name, covariate=c, n=len(d), rho=rho, note="Spearman, descriptive, no test"))
    return pd.DataFrame(rows)


def sign_test(x) -> tuple[int, int, float]:
    x = np.asarray(x, float)
    x = x[np.isfinite(x) & (x != 0)]
    npos = int((x > 0).sum())
    return npos, len(x) - npos, float(stats.binomtest(npos, len(x), 0.5).pvalue) if len(x) else np.nan


def descriptive(inv: pd.DataFrame):
    # clock-gene level changes: sign consistency across projects, binomial per gene, Holm over genes
    g = inv[inv.readout_name.str.startswith("clock_gene_level_lfc_")].copy()
    g["gene"] = g.readout_name.str.replace("clock_gene_level_lfc_", "", regex=False)
    rows = []
    for gene, d in g.groupby("gene"):
        npos, nneg, p = sign_test(d.estimate)
        rows.append(dict(gene=gene, k=len(d), n_up=npos, n_down=nneg, binom_p_two_sided=p, median_log2fc=float(d.estimate.median()),
                         mean_log2fc=float(d.estimate.mean()), projects=";".join(d.cancer)))
    cg = pd.DataFrame(rows)
    cg["holm_adj_p"] = holm(cg.binom_p_two_sided)
    cg["consistent_sign_holm_05"] = cg.holm_adj_p < 0.05
    ie = inv[inv.readout_name == "immediate_early_genes_mean_lfc"]
    npos, nneg, p = sign_test(ie.estimate)
    cg = pd.concat([cg, pd.DataFrame([dict(gene="IEG_mean (companion class, not in Holm)", k=len(ie), n_up=npos, n_down=nneg, binom_p_two_sided=p,
                                            median_log2fc=float(ie.estimate.median()), mean_log2fc=float(ie.estimate.mean()), projects=";".join(ie.cancer))])], ignore_index=True)
    cg = cg.sort_values(["gene"]).reset_index(drop=True)

    oth = []

    def add(name, d, val, note, nullcol=None):
        v = np.asarray(val, float)
        npos, nneg, p = sign_test(v)
        oth.append(dict(readout=name, k=len(v), n_positive=npos, n_negative=nneg, sign_p_two_sided=p, median=float(np.nanmedian(v)),
                        mean=float(np.nanmean(v)), min=float(np.nanmin(v)), max=float(np.nanmax(v)), cancers=";".join(map(str, d.cancer)), note=note))

    a83 = inv[(inv.amendment == "A83") & (inv.readout_name == "clock_shaped_share_all_tumours")]
    add("A83 clock-shaped share minus null mean", a83, a83.estimate - a83.companion_median, "per project: share - permuted-acrophase null mean")
    for am in ("A171", "A172"):
        t = inv[(inv.amendment == am) & (inv.readout_name == "coherence_high_minus_low_proliferation_T")]
        add(f"{am} coherence T (high minus low proliferation)", t, t.estimate, "T < 0: less coherent when proliferative; no SE on disk (null SD in notes)")
    t = inv[inv.readout_name == "coherence_high_minus_low_proliferation_T"]
    nsd = t.notes.str.extract(r"null sd ([0-9.]+)")[0].astype(float)
    add("A171+A172 coherence T / null SD", t, t.estimate / nsd, "z-like ratio per project, descriptive (null SD as precision proxy)")
    a404 = inv[(inv.amendment == "A404") & (inv.readout_name == "immune_coupling_to_normal_stroma") & (inv.gene_set.astype(str) == "14")].copy()
    for comp, d in a404.groupby(a404.subtype.str.replace("compartment: tumour:", "", regex=False)):
        add(f"A404 immune coupling to normal stroma, {comp}", d, d.estimate, "coupling c (not comparable raw across spread); sign test uninformative (c >= 0)")
        oth[-1].update(n_positive=int((d.estimate > 0).sum()), n_negative=int((d.estimate == 0).sum()), sign_p_two_sided=np.nan,
                       note="coupling c >= 0; n_positive = c > 0, n_negative = c at the 0 boundary; no companions on disk")
    for nm in ("myeloid_share_vs_stroma_phase_r_primary", "tnk_share_vs_stroma_phase_r_primary"):
        t = inv[(inv.readout_name == nm)]
        if len(t):
            ex = t.notes.str.extract(r"excess (-?[0-9.]+)")[0].astype(float)
            add(f"A402b {nm} excess r over null", t, ex, "excess = r - null mean; matched q95 per cancer in estimates.csv")
            oth[-1]["n_r_above_matched_q95"] = int((t.estimate > t.companion_q95).sum())
    # A389 tumour minus normal per organ (read the source: the inventory subtype text of this table is garbled)
    o = pd.read_csv(EXP / "A389_class_phase_order" / "output" / "score" / "organs.csv")
    o = o[o.readout.astype(str) == "14"]
    for pair, d in o.groupby("pair"):
        tu, no = d[d["sample"] == "tumour"].set_index("organ"), d[d["sample"] == "normal"].set_index("organ")
        com = sorted(set(tu.index) & set(no.index))
        for org in com:
            diff = tu.loc[org, "peak_h"] - no.loc[org, "peak_h"]
            se = float(np.hypot(tu.loc[org, "se_h"], no.loc[org, "se_h"]))
            oth.append(dict(readout=f"A389 {pair} tumour minus normal, {org}", k=1, median=float(diff), mean=float(diff), min=float(diff - 1.96 * se), max=float(diff + 1.96 * se),
                            cancers=org, note=f"hours, 95 % +-1.96 sqrt(se_t^2 + se_n^2); z {diff / se:.2f}; tumour n {tu.loc[org, 'n']}, normal n {no.loc[org, 'n']} (min/max = interval)"))
    od = pd.DataFrame(oth)
    # prognosis A97
    pg = []
    for nm in ("survival_logHR_off_c", "survival_logHR_off_raw"):
        t = inv[(inv.readout_name == nm)]
        r = random_effects(t.estimate, t.se)
        pg.append(dict(readout=nm, k=r["k"], cancers=";".join(t.cancer), pooled_logHR=r["pooled"], ci_lo=r["ci_lo"], ci_hi=r["ci_hi"], p_hksj=r["p_hksj"],
                       pooled_HR=np.exp(r["pooled"]), tau=r["tau"], I2=r["I2"], Q=r["Q"], Q_p=r["Q_p"], pi_lo=r["pi_lo"], pi_hi=r["pi_hi"]))
    return cg, od, pd.DataFrame(pg)


def subtype_candidates(pr: pd.DataFrame, pc: pd.DataFrame, R: dict) -> pd.DataFrame:
    rows = []
    # (i) outliers (any primary readout) and individually-beyond cancers on a type-specific readout
    prim = pr[pr.role == "primary"].set_index("readout")
    for _, x in pc[pc.in_pool & pc.readout.isin(prim.index)].iterrows():
        cls = prim.loc[x.readout, "classification"]
        if x.outlier:
            rows.append(dict(rule="i", readout=x.readout, readout_class=cls, cancer=x.cancer, basis="leave-one-out prediction-interval outlier",
                             effect=x.effect, arm_info=""))
        if cls == "Type-specific" and x.beyond_companions:
            rows.append(dict(rule="i", readout=x.readout, readout_class=cls, cancer=x.cancer, basis="individually beyond companions (Holm), type-specific readout",
                             effect=x.effect, arm_info=""))
    # (ii) common-but-variable readouts x registered subtype contrasts with >= 20 patients per arm (TCGA tumour counts, A217)
    sub = pd.read_csv(EXP / "A217_subtype_matched" / "output" / "subtypes_tcga.csv", keep_default_na=False)
    cnt = sub[sub.subtype != ""].groupby(["project", "subtype"]).size()

    def arms(project, groups):
        return {g_: int(sum(cnt.get((project, s), 0) for s in members)) for g_, members in groups.items()}

    contrasts = [("BRCA", "PAM50 (LumA, LumB, Basal, Her2)", "BRCA", {k_: [f"BRCA_{k_}"] for k_ in ("LumA", "LumB", "Basal", "Her2")}),
                 ("BRCA", "ER (ER- = Basal+Her2 proxy vs ER+ = LumA+LumB)", "BRCA", {"ER-proxy": ["BRCA_Basal", "BRCA_Her2"], "ER+proxy": ["BRCA_LumA", "BRCA_LumB"]}),
                 ("COAD", "MSI vs CIN", "COAD", {"MSI": ["COAD_MSI"], "CIN": ["COAD_CIN"]}),
                 ("HNSC", "HPV+ vs HPV-", "HNSC", {"HPV+": ["HNSC_HPV+"], "HPV-": ["HNSC_HPV-"]}),
                 ("ESCA", "adenocarcinoma (CIN) vs squamous (ESCC)", "ESCA", {"CIN": ["ESCA_CIN"], "ESCC": ["ESCA_ESCC"]})]
    beside = pr[pr.role.isin(["primary", "beside"])].set_index("readout")      # beside readouts (P4b) are listed, labelled by role
    cbv = beside[beside.classification == "Common but variable"].index.tolist()
    for rd in cbv:
        cset = set(R[rd]["table"].cancer)
        for ca, lab, proj, grp in contrasts:
            a = arms(proj, grp)
            ok = ca in cset and sum(v >= 20 for v in a.values()) >= 2
            rows.append(dict(rule="ii", readout=rd, readout_class=f"Common but variable ({beside.loc[rd, 'role']})", cancer=ca, basis=f"subtype split: {lab}",
                             effect=np.nan, arm_info=f"TCGA tumour arms {a}; cancer in readout: {ca in cset}; eligible (>= 2 arms >= 20): {ok}"))
        if "LUAD" in cset and "LUSC" in cset:
            rows.append(dict(rule="ii", readout=rd, readout_class=f"Common but variable ({beside.loc[rd, 'role']})", cancer="LUAD/LUSC", basis="lung LUAD vs LUSC (separate projects)",
                             effect=np.nan, arm_info=f"TCGA LUAD {int(cnt.get(('LUAD', 'LUAD'), 0))}, LUSC {int(cnt.get(('LUSC', 'LUSC'), 0))}; both in readout"))
        elif "LUAD" in cset:
            rows.append(dict(rule="ii", readout=rd, readout_class=f"Common but variable ({beside.loc[rd, 'role']})", cancer="LUAD/LUSC", basis="lung LUAD vs LUSC (separate projects)",
                             effect=np.nan, arm_info="LUSC not in this readout: contrast not available"))
    return pd.DataFrame(rows, columns=["rule", "readout", "readout_class", "cancer", "basis", "effect", "arm_info"])


CHOICES = [
    ("cancer labels", "Pooled cancers are TCGA project codes only (single-cell labels BRCA, COAD, ... are the TCGA code); lung_mixed, unspecified, other and coarse groups (CRC, LUNG) are listed in per_cancer.csv with in_pool False and never pooled."),
    ("P1 effect and SE", "Effect = Poisson-corrected corr (A304 A3 reproduction of A138, asserted equal to A138 per_unit statistic) minus the per-cancer matched 14-gene median (A138 responsive/per_cancer.csv matched14_median); SE = (hi90 - lo90) / 3.29 of the A304 A3 bootstrap 90 % interval of the corr; the matched median is treated as fixed."),
    ("P2 effect", "z_pooled of the 14-gene readout in A401 power/p401.csv (leave-one-out with >= 3 classes, pairwise with 2); SE 1. All cancers with status ok enter, including gate failures (HNSC, LUSC); a gate-pass-only sensitivity and the core-loop readout run beside."),
    ("P3 / P4 / P4b effect", "z columns of A423 per_cancer (target epi_high, >= 5 split patients), A401 per_cancer z_mal (status ok), A423 epi_low; readout 14 genes primary, core loop as sensitivity; SE 1."),
    ("P5 effect", "A403c immune_hot phase-free slope (c2.csv) and A426 per-cancer immune_hot slope (phase-free loudness), each with its bootstrap SD as SE, combined per cancer by inverse variance; A426 'unspecified' and A403c lung_mixed are not pooled. Direction registered as negative (colder-louder)."),
    ("P6", "A424 per-cancer adjusted proliferation slope (purity-adjusted), model SE; reported, no classification; Q and I^2 recomputed here must equal A424 heterogeneity.csv (7.82, 0)."),
    ("Per-set companions", "Per-set values per cancer exist only for A401 / A423 matched_<cancer>.csv (z readouts). They are converted to z with the per-cancer matched mean / SD and pooled per set index with the same REML model (SE 1), giving the companion q05 / q95 of the pooled effect; clock_specific then requires the pooled effect beyond the HKSJ 0 and beyond that q95 (q05). P2 has no per-set files: clock_specific = beyond 0 on the z scale (beyond matched sets by construction). P1 and P5 have no per-set files per cancer on disk (only per-cancer medians / quantiles): by the registered rule they cannot be labelled clock-specific; classification then reads 'Beyond 0; clock-specificity not decidable' if the pooled effect is beyond 0. The normal-approximation companion (per-cancer companion median and SD from q95 / q05, 2,000 draws, seed [427, 7]) is reported in approx_* columns and is NOT used in the classification."),
    ("Individual tests vs companions", "z > 0 oriented to the registered direction, one-sided p = 1 - Phi(z), Holm within the readout, 'beyond' = Holm-adjusted p < 0.05. P2-P4: the reported z. P1: z = (corr - responsive median) / ((responsive q95 - median) / 1.645), approximation (no per-set values). P5: z = (combined slope - A403c matched median) / ((q95 - q05) / 3.29), approximation, A403c companions applied to the combined estimate."),
    ("HKSJ", "Plain Hartung-Knapp (q not floored) is primary; the interval with q floored at 1 (Knapp-Hartung) is in ci_lo_floor / ci_hi_floor and classification_floor. Prediction interval uses the model-based SE of the pooled estimate (1 / sqrt(sum w)) with t_{k-2}."),
    ("Pooled test and Holm", "Pooled p = two-sided HKSJ t-test (k - 1 df); Holm over P1-P5 primary readouts (m = 5). 'Beyond 0' in the classification = HKSJ 95 % interval excludes 0 (either sign); direction_match records agreement with the registered direction."),
    ("Outliers", "outlier = observed estimate outside the leave-one-out 95 % prediction interval of the other cancers widened by the cancer's own SE (a new cancer's observed estimate); outlier_true_pi = outside the registered interval of the true effect (tau^2 + se^2 only). Primary flag = outlier. Needs >= 4 cancers."),
    ("Prediction interval accuracy", "Simulation (k = 10, tau 0, 0.15, 0.3, 3,000 replicates each): HKSJ coverage 0.94, REML tau mean 0.04 / 0.13 / 0.28, Q rejection at tau 0 0.054; the t_{k-2} prediction interval covers a new true effect 0.985 / 0.86 / 0.92, i.e. it under-covers at moderate tau with small k, so outlier flags are slightly liberal."),
    ("Classification rules", "Applied as registered; two residual cases are labelled rather than forced: 'Beyond 0; clock-specificity not decidable' (P1 / P5 without per-set companions) and 'Unclassified' (not beyond 0 or companions, Q p < 0.05, no cancer individually beyond)."),
    ("H427 tissue couplings", "A104 tissue table (results/figure_2/output/backbone/a104_gtex_tissues.csv, column coupling; the table L.reliability() reads). It has no Pancreas, Ovary, Uterus or Bladder, so PAAD, OV, CESC, UCEC and BLCA have no A104 coupling (A304 gave BLCA / UCEC the median of the mapped tissues, a pseudo-value not used here); HNSC (and SKCM, SARC) unmapped. Spearman with average ranks (ties: KIRC / KIRP, LUAD / LUSC), exact one-sided p for n <= 10 by enumerating permutations, else 100,000 random permutations (seed 427)."),
    ("Moderators", "Covariates: mean ABSOLUTE purity of primaries (A401 power/purity.csv, 12 cancers), SD of the within-cancer centred proliferation score over all TCGA primaries (figure_5 tcga_tumours cache, 11 cancers), A83 share and A83 share minus null (11 projects). Cancer-level immune infiltration is not on disk (the A127 infiltrate score is centred within cancer) and is not computed. Spearman only, n reported, no test."),
    ("Descriptive", "A221 sign test per gene (binomial, zero changes dropped, two-sided) with Holm over the 14 genes; A83, A171 / A172, A404, A402b, A389 and A97 summaries from inventory/estimates.csv (A389 read from its source organs.csv because the inventory's subtype text for that table is garbled); A97 random effects on log HR with the file SE."),
    ("Subtype candidates", "Rule (i): leave-one-out outliers on any primary readout, plus cancers individually beyond companions on a readout classed Type-specific. Rule (ii): readouts classed Common but variable x the registered subtype contrasts; arms counted among TCGA primaries (A217 table) because subtype labels of the readout's own patients (single-cell patients; paired TCGA patients) are not on disk, so 'eligible' is an upper bound that the power stage must re-check."),
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    validate()
    log("validation passed; real run")
    inv = pd.read_csv(INV, low_memory=False)
    R = build_readouts()
    pr, pc, forest = analyse(R)
    # reproduction check of the known A424 heterogeneity (Q 7.82, I^2 0)
    p6 = pr[pr.readout == "P6_prolif_gain_A424"].iloc[0]
    het = pd.read_csv(A304 / "a424" / "score" / "heterogeneity.csv").set_index("slope").loc["prolif"]
    assert abs(p6.Q - het.Q) < 1e-6 and abs(p6.I2 - het.I2) < 1e-9, "A424 Q / I2 not reproduced"
    h = h427(R)
    cov = covariates(inv)
    mod = moderators(pc, cov)
    cg, od, pg = descriptive(inv)
    sc = subtype_candidates(pr, pc, R)
    pr.to_csv(OUT / "per_readout.csv", index=False)
    pc.to_csv(OUT / "per_cancer.csv", index=False)
    forest.to_csv(OUT / "forest_long.csv", index=False)
    h.to_csv(OUT / "h427.csv", index=False)
    cg.to_csv(OUT / "descriptive_clock_genes.csv", index=False)
    od.to_csv(OUT / "descriptive_other.csv", index=False)
    pg.to_csv(OUT / "descriptive_prognosis.csv", index=False)
    mod.to_csv(OUT / "moderators.csv", index=False)
    cov.rename_axis("cancer").to_csv(OUT / "covariates.csv")
    sc.to_csv(OUT / "subtype_candidates.csv", index=False)
    pd.DataFrame(CHOICES, columns=["item", "choice"]).to_csv(OUT / "implementation_choices.csv", index=False)
    log("done; outputs in", OUT)


if __name__ == "__main__":
    main()
