"""A445 (registered in paper/docs/registered_experiments.md, "A445"): why do colon cancer cells show no coherent clock?
Single-cell part: Q1 (normal colon epithelium vs the cancer cells of the same patients), Q2 (replication, descriptive), Q3-sc
(mismatch repair, Pelka 2021 GSE178341 MMRd / MMRp).  The bulk Q3 (TCGA MSI vs CIN) is `A428_.../scripts/a445_bulk.py`, which
imports the two-arm machinery of this file.

Units (all `a441.Unit`: one-hot cohort x chemistry stratum, residualised log fractions, permutations within stratum):
  cancer cells   the A441 COAD frame (`output/a441/cache/mal_COAD.parquet`, 71 patients, 8 cohorts)
  normal         `adjacent_normal:epithelial` of the A431 caches ($SCCC_DATA/cache_a431), >= 50 cells, cohorts of the COAD frame
  cn_normal      `tumour:epithelial_nonmalignant` (copy-number-normal tumour-sample epithelium) of the A432 caches, >= 50 cells (descriptive)
Statistics: Q1 normal = `a441` L1 (C, within-stratum permutation p, both companion q95); paired difference
C_normal - C_cancer on the patients with both, null = swap of the two compartments' (clock-gene counts, depth) within patient (1,000);
Q3 Delta = C_arm1 - C_arm0 (MMRp - MMRd; CIN - MSI), two-sided: shuffle of the arm labels within stratum, and |Delta| above the
q95 of |Delta_j| of the companion gene sets (both families).

  power  BLIND to the clock genes of real normal / cancer / MMR-arm data: counts, companion (non-clock gene) distributions on the
         real designs, and simulations whose clock genes are first permuted within stratum (+ uniform-phase clock, `a441.simulate_counts`).
                                                                                     -> output/a445/power/
  score  Q1, Q2, Q3-sc (written, NOT TO BE RUN before the power note is written)    -> output/a445/score/

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a445.py --stage power --jobs 6
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a401 as U  # noqa: E402
import a441 as P  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from common import development as dev  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = U.OUT / "a445"
BASE, META, log, pval = U.BASE, U.META, U.log, P.pval
C431, C432 = DATA / "cache_a431", DATA / "cache_a432"
PELKA = DATA / "geo" / "GSE178341" / "GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz"
SEED = 445
N_REP, N_SET = 200, 200
N_PERM_SIM = 500      # permutations / shuffles per simulated replicate of the unit and Delta tests (A441 value)
N_SWAP_SIM = 1000     # patient-label swaps per simulated replicate of the paired difference (as registered)
N_PERM_SCORE = 10_000
MIN_CELLS, MIN_ARM = 50, 20
SCEN = [("s0", 0.0), ("s0.75", 0.75), ("D-psi1", np.nan)]
NORM, NONMAL = "adjacent_normal:epithelial", "tumour:epithelial_nonmalignant"
COLON = "COAD"


# ---- data ---------------------------------------------------------------------------------------------------------------

def cancer_frame() -> pd.DataFrame:
    return pd.read_parquet(P.OUT / "cache" / f"mal_{COLON}.parquet")


def pelka_mmr() -> pd.DataFrame:
    """Per-patient labels of the Pelka 2021 tumours (no expression): PID, MMRStatus, MMRMLH1Tumor, and the single-cell chemistry
    of the patient (stratum of patients without a cancer row)."""
    if not PELKA.exists():
        return pd.DataFrame(columns=["PID", "MMRStatus", "MMRMLH1Tumor", "chem"])
    m = pd.read_csv(PELKA, usecols=["PID", "SPECIMEN_TYPE", "SINGLECELL_TYPE", "MMRStatus", "MMRMLH1Tumor"])
    t = m[m.SPECIMEN_TYPE == "T"].drop_duplicates("PID")[["PID", "MMRStatus", "MMRMLH1Tumor"]]
    c = m.groupby("PID").SINGLECELL_TYPE.first().rename("chem")
    return t.merge(c, left_on="PID", right_index=True, how="left")


def epithelium_frame(cache: Path, comp: str, cohorts, strata: dict, chem: pd.Series) -> pd.DataFrame:
    """Epithelial rows (>= MIN_CELLS) of the cohorts, stratum `cohort|chemistry` as the COAD frame (`strata`: donor -> stratum of
    the patient's cancer-cell row; patients without one: the chemistry from the Pelka metadata (GSE178341), else the cohort's
    single stratum)."""
    parts = []
    for s in sorted(cohorts):
        f = cache / f"{s}.parquet"
        if not f.exists():
            continue
        G = pd.read_parquet(f)
        G = G[(G.compartment == comp) & G.n_cells.notna() & (G.n_cells >= MIN_CELLS)].copy()
        if G.empty:
            continue
        G["donor"] = s + "|" + G.donor.astype(str)
        single = sorted({v for k, v in strata.items() if k.startswith(s + "|")})
        G["stratum"] = [strata.get(d) or (f"{s}|{chem.get(d.split('|', 1)[1], '')}" if s == "GSE178341" else
                                          (single[0] if len(single) == 1 else f"{s}|")) for d in G.donor]
        G = G.drop(columns=[c for c in ("cancer", "cells_raw") if c in G.columns])
        parts.append(G)
    return pd.concat(parts, join="inner", ignore_index=True)


def load_designs() -> dict:
    can = cancer_frame()
    cohorts = set(can.donor.str.split("|").str[0])
    strata = dict(zip(can.donor, can.stratum))
    chem = pelka_mmr().set_index("PID").chem
    out = dict(cancer=can, cancer_cohorts=cohorts)
    out["normal"] = epithelium_frame(C431, NORM, cohorts, strata, chem)
    out["cn_normal"] = epithelium_frame(C432, NONMAL, cohorts, strata, chem)
    extra = {}  # colorectal cohorts with cancer cells outside the A441 COAD frame (A431 caches), for Q2
    for f in sorted(C431.glob("*.parquet")):
        if f.stem in cohorts:
            continue
        G = pd.read_parquet(f, columns=["donor", "compartment", "n_cells", "cancer"])
        k = int(((G.compartment == "tumour:malignant") & (G.n_cells >= MIN_CELLS)).sum())
        if G.cancer.iloc[0] == "colorectal" and k:
            extra[f.stem] = k
    out["extra_cohorts"] = extra
    return out


def mmr_labels(can: pd.DataFrame) -> pd.DataFrame:
    """COAD-frame patients of GSE178341 with their MMR status (donor `GSE178341|<PID>`)."""
    m = pelka_mmr().assign(donor=lambda d: "GSE178341|" + d.PID)
    return can[["donor"]].merge(m[["donor", "MMRStatus", "MMRMLH1Tumor"]], on="donor", how="inner")


def sc_arms(D) -> tuple[pd.DataFrame, np.ndarray, pd.DataFrame]:
    """Frame rows of the COAD-frame patients with an MMR label, arm label (1 = MMRp, 0 = MMRd), and the label table."""
    can = D["cancer"]
    mm = mmr_labels(can)
    G = can.set_index("donor").loc[mm.donor].reset_index()
    return G, (mm.MMRStatus.to_numpy() == "MMRp").astype(int), mm


# ---- two-arm statistic (Q3, single cell and bulk) -----------------------------------------------------------------------------

def residualise(Y: np.ndarray, M: np.ndarray) -> np.ndarray:
    """Y minus its projection on the columns of M (rank-safe)."""
    U_, s, _ = np.linalg.svd(M, full_matrices=False)
    U_ = U_[:, s > 1e-9 * s[0]]
    return Y - U_ @ (U_.T @ Y)


class TwoArm:
    """Pooled samples of two arms (`lab` 0 / 1) with strata and an optional covariate. The adjustment of each arm is refitted on
    the arm's own rows (intercept, strata, covariate), so a label shuffle changes the adjustment as well."""

    def __init__(self, G: pd.DataFrame, lab: np.ndarray, extra: np.ndarray | None = None):
        self.G = G.reset_index(drop=True)
        self.n = len(self.G)
        self.lab = np.asarray(lab, int)
        self.depth = self.G.depth.to_numpy(float)
        self.codes = pd.factorize(self.G.stratum.astype(str).to_numpy())[0]
        self.groups = [np.flatnonzero(self.codes == k) for k in range(self.codes.max() + 1)]
        self.D = np.eye(self.codes.max() + 1)[self.codes][:, 1:]
        self.extra = None if extra is None else np.asarray(extra, float).reshape(self.n, -1)

    def counts(self, genes) -> np.ndarray:
        return self.G[list(genes)].to_numpy(float)

    def design(self, idx: np.ndarray) -> np.ndarray:
        Z = self.D[idx]
        if self.extra is not None:
            e = self.extra[idx]
            Z = np.column_stack([Z, e - e.mean(0)])
        Z = Z[:, np.ptp(Z, 0) > 0] if Z.size else Z
        return np.column_stack([np.ones(len(idx)), Z])

    def arm_C(self, counts: np.ndarray, lab: np.ndarray, wf) -> tuple[float, float]:
        out = []
        for k in (0, 1):
            idx = np.flatnonzero(lab == k)
            y = np.log((counts[idx] + 0.5) / self.depth[idx, None])
            out.append(signed_coherence(residualise(y, self.design(idx)), wf))
        return out[0], out[1]

    def delta(self, counts, lab, wf=BASE) -> float:
        c0, c1 = self.arm_C(counts, lab, wf)
        return c1 - c0

    def shuffled(self, rng) -> np.ndarray:
        lab = self.lab.copy()
        for ix in self.groups:
            lab[ix] = lab[ix][rng.permutation(len(ix))]
        return lab

    def null(self, counts, n, rng, wf=BASE) -> np.ndarray:
        return np.array([self.delta(counts, self.shuffled(rng), wf) for _ in range(n)])

    def companions(self, kind, rng, wf=BASE) -> np.ndarray:
        """Per companion gene set (non-clock genes of the pooled samples): rows (C arm 0, C arm 1, Delta) on the real labels."""
        lm = dev.log_mean(self.G[[c for c in self.G.columns if c not in META]], self.depth)
        rows = []
        for w in pseudo_waveforms(lm, N_SET, rng, wf, kind):
            c0, c1 = self.arm_C(self.counts(w.genes), self.lab, w)
            rows.append((c0, c1, c1 - c0))
        return np.array(rows)

    def simulate(self, scale, psi, scenario, clock_arm, rng, wf=BASE) -> np.ndarray:
        """Clock-gene counts: log fraction of each gene permuted across samples within stratum, then a uniform-phase clock in the
        rows of `clock_arm` (None: no clock), radius `scale`, or sqrt(psi) for D-psi1."""
        frac = self.counts(wf.genes) / self.depth[:, None]
        G = frac.shape[1]
        base = np.argsort(self.codes, kind="stable")
        pos = np.argsort(self.codes[:, None] + rng.random((self.n, G)), axis=0)
        idx = np.empty_like(pos)
        idx[base] = pos
        perm = np.round(frac[idx, np.arange(G)] * self.depth[:, None])
        r = np.sqrt(psi) if scenario == "D-psi1" else scale
        if clock_arm is None or r == 0:
            return perm
        rows = np.flatnonzero(self.lab == clock_arm)
        phi = rng.uniform(0, 2 * np.pi, len(rows))
        perm[rows] = thin_clock(perm[rows], wf.X, r * np.column_stack([np.cos(phi), np.sin(phi)]), rng)
        return perm


def pooled_q95(comp: dict) -> dict:
    """q95 of |Delta_j| and of each arm's C over the companion sets, per family."""
    return {k: dict(delta_abs=float(np.quantile(np.abs(v[:, 2]), .95)), c0=float(np.quantile(v[:, 0], .95)),
                    c1=float(np.quantile(v[:, 1], .95))) for k, v in comp.items()}


def tag(s: str) -> int:
    return sum(ord(c) * (31 ** i) for i, c in enumerate(s)) % 1_000_003


_T = {}


def twoarm_task(t):
    """One replicate of one scenario / clock direction of a two-arm design: Delta, shuffle p, above companion q95."""
    name, si, direction, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _T[name]
    ta = S["ta"]
    scen, scale = SCEN[si]
    clock = None if scen == "s0" else direction
    rng = np.random.default_rng([SEED, 31, tag(name), si, direction, rep])
    cnt = ta.simulate(scale, S["psi"], scen, clock, rng)
    d = ta.delta(cnt, ta.lab)
    nul = ta.null(cnt, S["n_perm"], np.random.default_rng([SEED, 32, tag(name), si, direction, rep]))
    p = float((1 + np.sum(np.abs(nul) >= abs(d))) / (1 + len(nul)))
    above = bool(abs(d) > S["q95"]["matched"]["delta_abs"] and abs(d) > S["q95"]["responsive"]["delta_abs"])
    return dict(design=name, scenario=scen, clock_arm="none" if clock is None else str(direction), rep=rep, delta=d, p=p,
                above_q95=above, passed=bool(p < 0.05 and above))


def run_twoarm(name, ta, psi, q95, n_rep, n_perm, jobs, t0):
    """Power of one two-arm design: s0 (type I), s0.75 and D-psi1 with the clock in arm 1 or in arm 0."""
    _T[name] = dict(ta=ta, psi=psi, q95=q95, n_perm=n_perm)
    tasks = [(name, 0, 0, r) for r in range(n_rep)]
    tasks += [(name, si, d, r) for r in range(n_rep) for si in (1, 2) for d in (0, 1)]
    res = []
    with Pool(jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(twoarm_task, tasks, chunksize=1)):
            res.append(r)
            if (i + 1) % 25 == 0 or i + 1 == len(tasks):
                log(f"{name}: {i + 1}/{len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(res)
    S = R.groupby(["design", "scenario", "clock_arm"]).agg(
        n_rep=("rep", "size"), mean_abs_delta=("delta", lambda x: np.abs(x).mean()), p_lt_05=("p", lambda x: (x < .05).mean()),
        above_q95=("above_q95", "mean"), pass_rate=("passed", "mean")).reset_index()
    return R, S


# ---- Q1 simulations -----------------------------------------------------------------------------------------------------------

class Paired:
    """Patients with a normal-epithelium row and a cancer-cell row: indices into the two units, a common residualiser (the two
    rows of a patient share the stratum) and the swap-null difference C_normal - C_cancer."""

    def __init__(self, un: P.Unit, uc: P.Unit):
        self.donors = sorted(set(un.G.donor) & set(uc.G.donor))
        self.n = len(self.donors)
        iu, ic = pd.Series(range(un.n), un.G.donor), pd.Series(range(uc.n), uc.G.donor)
        self.in_, self.ic = iu[self.donors].to_numpy(), ic[self.donors].to_numpy()
        self.same_stratum = bool((un.stratum[self.in_] == uc.stratum[self.ic]).all())
        G = uc.G.iloc[self.ic].reset_index(drop=True)  # strata of the cancer-cell rows
        self.u = P.Unit(G)

    def diff(self, cn, dn, cc, dc, flip=None) -> float:
        """C_normal - C_cancer from counts (pairs x 14) and depths of the normal and cancer rows; `flip` swaps the two rows."""
        if flip is not None:
            cn, cc = np.where(flip[:, None], cc, cn), np.where(flip[:, None], cn, cc)
            dn, dc = np.where(flip, dc, dn), np.where(flip, dn, dc)
        R = self.u.R
        return (signed_coherence(R @ np.log((cn + 0.5) / dn[:, None]), BASE)
                - signed_coherence(R @ np.log((cc + 0.5) / dc[:, None]), BASE))

    def test(self, cn, dn, cc, dc, n_swap, rng) -> tuple[float, float]:
        obs = self.diff(cn, dn, cc, dc)
        nul = np.array([self.diff(cn, dn, cc, dc, rng.random(self.n) < 0.5) for _ in range(n_swap)])
        return obs, float((1 + np.sum(nul >= obs)) / (1 + n_swap))


def q1_task(t):
    """One replicate of the Q1 scenario 'normal epithelium has the clock (s or D-psi1), cancer cells none': unit test of the
    normal epithelium (full design), paired difference, joint pass; unit test of cn_normal (descriptive)."""
    si, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _T["q1"]
    scen, scale = SCEN[si]
    un, uc, uk, pr = S["un"], S["uc"], S["uk"], S["pair"]
    rng = np.random.default_rng([SEED, 41, si, rep])
    name, sc_ = ("Dpsi1", 0.0) if scen == "D-psi1" else ("s", 0.0 if scen == "s0" else scale)
    cn = P.simulate_counts(un, name, sc_, S["psi"], rng)
    cc = P.simulate_counts(uc, "s", 0.0, S["psi"], rng)
    y = un.adjusted(cn)
    C = signed_coherence(y, BASE)
    p = pval(C, un.perm_null(y, BASE, N_PERM_SIM, np.random.default_rng([SEED, 42, si, rep])))
    ab = bool(C > S["q95_n"]["matched"] and C > S["q95_n"]["responsive"])
    obs, pp = pr.test(cn[pr.in_], un.depth[pr.in_], cc[pr.ic], uc.depth[pr.ic], N_SWAP_SIM, np.random.default_rng([SEED, 43, si, rep]))
    ck = P.simulate_counts(uk, name, sc_, S["psi"], rng)
    yk = uk.adjusted(ck)
    Ck = signed_coherence(yk, BASE)
    pk = pval(Ck, uk.perm_null(yk, BASE, N_PERM_SIM, np.random.default_rng([SEED, 44, si, rep])))
    abk = bool(Ck > S["q95_k"]["matched"] and Ck > S["q95_k"]["responsive"])
    return dict(scenario=scen, rep=rep, C_normal=C, p_normal=p, above_q95_normal=ab, pass_normal=bool(p < .05 and ab), diff=obs,
                p_paired=pp, pass_paired=bool(pp < 0.05), pass_joint=bool(p < .05 and ab and pp < 0.05), C_cn=Ck, p_cn=pk,
                pass_cn=bool(pk < .05 and abk))


# ---- power --------------------------------------------------------------------------------------------------------------------

def unit_companions(u: P.Unit, seed) -> dict:
    out = {}
    for j, kind in enumerate(("matched", "responsive"), 1):
        v = u.companions(BASE, kind, np.random.default_rng([*seed, j]))
        out[kind], out[f"{kind}_median"] = float(np.quantile(v, .95)), float(np.median(v))
    return out


def stage_power(args):
    out = OUT / ("power_smoke" if args.smoke else "power")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    n_rep = 4 if args.smoke else N_REP
    D = load_designs()
    can, nor, cnn = D["cancer"], D["normal"], D["cn_normal"]
    psi = float(pd.read_csv(P.OUT / "power" / "psi_used.csv").set_index("cancer").loc[COLON, "psi"])
    uc, un, uk = P.Unit(can), P.Unit(nor), P.Unit(cnn)
    pr = Paired(un, uc)
    coh = lambda G: G.donor.str.split("|").str[0]  # noqa: E731
    cnt = []

    def add(question, unit, G, **kw):
        cnt.append(dict(question=question, unit=unit, patients=G.donor.nunique(), cohorts=coh(G).nunique(),
                        cohort_list=";".join(sorted(coh(G).unique())), strata=G.stratum.nunique(), **kw))

    add("Q1", "cancer_cells (A441 COAD frame)", can)
    add("Q1", "normal (adjacent_normal:epithelial, >= 50 cells, COAD-frame cohorts)", nor)
    add("Q1", "cn_normal (tumour:epithelial_nonmalignant, >= 50 cells; descriptive)", cnn)
    pc = pd.Series([d.split("|")[0] for d in pr.donors]).value_counts()
    cnt.append(dict(question="Q1", unit="paired (normal and cancer-cell rows)", patients=pr.n, cohorts=len(pc), cohort_list=";".join(sorted(pc.index)),
                    strata=pr.u.G.stratum.nunique(), note="by cohort: " + "; ".join(f"{k} {v}" for k, v in pc.items()) +
                    f"; same stratum in both rows: {pr.same_stratum}"))
    Gh = can.assign(half=np.where(coh(can) == "GSE178341", "GSE178341", "rest"))
    for h, G in Gh.groupby("half"):
        add("Q2", f"cancer_cells half: {h}", G.drop(columns="half"))
    cnt.append(dict(question="Q2", unit="colorectal cohorts with cancer cells (>= 50 cells) outside the A441 COAD frame (A431 caches)",
                    patients=sum(D["extra_cohorts"].values()), cohorts=len(D["extra_cohorts"]),
                    cohort_list=";".join(f"{k}({v})" for k, v in D["extra_cohorts"].items()),
                    note="no stromal anchor, so outside the A441 rule"))
    arms, lab, mm = sc_arms(D)
    cnt.append(dict(question="Q3-sc", unit="COAD-frame patients with a Pelka MMR label", patients=len(arms), cohorts=1, cohort_list="GSE178341",
                    note=f"MMRp {int(lab.sum())}, MMRd {int((1 - lab).sum())}; " + ";".join(f"{k}={v}" for k, v in mm.MMRMLH1Tumor.value_counts().items())))
    cnt.append(dict(question="Q3-sc", unit="COAD-frame patients without a label (other cohorts)", patients=int((~can.donor.isin(mm.donor)).sum()),
                    note="no MMR / MSI annotation of these cohorts is read"))
    Cn = pd.DataFrame(cnt)
    Cn.to_csv(out / "counts.csv", index=False)
    log("counts\n" + Cn.to_string(index=False))
    # ---- companions on the real designs (non-clock genes only)
    crow = []

    def comp_row(name, u, seed):
        q = unit_companions(u, seed)
        crow.append(dict(unit=name, n=u.n, matched_q95=q["matched"], responsive_q95=q["responsive"],
                         matched_median=q["matched_median"], responsive_median=q["responsive_median"]))
        return q

    q_n, q_k = comp_row("normal", un, [SEED, 1]), comp_row("cn_normal", uk, [SEED, 2])
    comp_row("cancer_cells", uc, [SEED, 3])
    comp_row("normal_paired_rows", P.Unit(un.G.iloc[pr.in_].reset_index(drop=True).assign(stratum=pr.u.G.stratum.values)), [SEED, 4])
    comp_row("cancer_paired_rows", P.Unit(uc.G.iloc[pr.ic].reset_index(drop=True)), [SEED, 5])
    for h, G in Gh.groupby("half"):
        comp_row(f"cancer_cells half: {h}", P.Unit(G.drop(columns="half")), [SEED, 6, int(h == "rest")])
    tarm = TwoArm(arms, lab)
    qa = pooled_q95({k: tarm.companions(k, np.random.default_rng([SEED, 7, j])) for j, k in enumerate(("matched", "responsive"), 1)})
    crow.append(dict(unit="Q3-sc arms: q95 of |Delta_j| (MMRp - MMRd)", n=tarm.n, matched_q95=qa["matched"]["delta_abs"],
                     responsive_q95=qa["responsive"]["delta_abs"],
                     note=f"arm C q95 matched: MMRd {qa['matched']['c0']:.4f}, MMRp {qa['matched']['c1']:.4f}; responsive: "
                          f"MMRd {qa['responsive']['c0']:.4f}, MMRp {qa['responsive']['c1']:.4f}"))
    CP = pd.DataFrame(crow)
    CP.to_csv(out / "companions.csv", index=False)
    log("companions\n" + CP.round(4).to_string(index=False) + f"\n({(time.time() - t0) / 60:.1f} min)")
    # ---- Q1 simulations
    _T["q1"] = dict(un=un, uc=uc, uk=uk, pair=pr, psi=psi, q95_n=q_n, q95_k=q_k)
    tasks = [(si, r) for r in range(n_rep) for si in range(len(SCEN))]
    res = []
    with Pool(args.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(q1_task, tasks, chunksize=1)):
            res.append(r)
            if (i + 1) % 10 == 0 or i + 1 == len(tasks):
                log(f"Q1 simulations {i + 1}/{len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    R1 = pd.DataFrame(res)
    R1.to_csv(out / "replicates_q1.csv", index=False)
    P1 = R1.groupby("scenario").agg(
        n_rep=("rep", "size"), mean_C_normal=("C_normal", "mean"), mean_diff=("diff", "mean"), pass_normal=("pass_normal", "mean"),
        pass_paired=("pass_paired", "mean"), pass_joint=("pass_joint", "mean"), p_normal_lt_05=("p_normal", lambda x: (x < .05).mean()),
        p_paired_lt_05=("p_paired", lambda x: (x < .05).mean()), pass_cn_normal=("pass_cn", "mean")).reset_index()
    P1["n_normal"], P1["n_paired"], P1["n_cn_normal"] = un.n, pr.n, uk.n
    P1.to_csv(out / "power_q1.csv", index=False)
    log("power Q1\n" + P1.round(3).to_string(index=False))
    # ---- Q3 single cell
    R3, S3 = run_twoarm("q3_sc", tarm, psi, qa, n_rep, N_PERM_SIM, args.jobs, t0)
    R3.to_csv(out / "replicates_q3_sc.csv", index=False)
    S3["n_arm0_MMRd"], S3["n_arm1_MMRp"] = int((1 - lab).sum()), int(lab.sum())
    S3.to_csv(out / "power_q3_sc.csv", index=False)
    log("power Q3-sc\n" + S3.round(3).to_string(index=False))
    write_decision(out, P1, {"Q3-sc": (S3, int((1 - lab).sum()), int(lab.sum()))})
    log(f"done {(time.time() - t0) / 60:.1f} min")


def write_decision(out, P1, q3: dict):
    """decision.csv, one row per question. Scored when the pass rate is >= 0.8 at both D-psi1 and s = 0.75 (Q1: the joint pass of
    the normal-epithelium test and the paired difference; Q3: the lower of the two clock directions) and, for Q3, both arms
    hold >= MIN_ARM patients / tumours."""
    rows = []
    if P1 is not None:
        p = P1.set_index("scenario")
        d, s = p.loc["D-psi1", "pass_joint"], p.loc["s0.75", "pass_joint"]
        rows.append(dict(question="Q1", pass_dpsi1=d, pass_s0_75=s, type1=p.loc["s0", "pass_joint"],
                         pass_normal_dpsi1=p.loc["D-psi1", "pass_normal"], pass_normal_s0_75=p.loc["s0.75", "pass_normal"],
                         pass_paired_dpsi1=p.loc["D-psi1", "pass_paired"], pass_paired_s0_75=p.loc["s0.75", "pass_paired"],
                         type1_normal=p.loc["s0", "pass_normal"], type1_paired=p.loc["s0", "pass_paired"],
                         n=int(p.n_normal.iloc[0]), n_paired=int(p.n_paired.iloc[0]), arms_ok=True, scored=bool(d >= 0.8 and s >= 0.8)))
    for q, (S, n0, n1) in q3.items():
        g = S.set_index(["scenario", "clock_arm"]).pass_rate
        d, s = min(g["D-psi1", "0"], g["D-psi1", "1"]), min(g["s0.75", "0"], g["s0.75", "1"])
        ok = min(n0, n1) >= MIN_ARM
        rows.append(dict(question=q, pass_dpsi1=d, pass_s0_75=s, type1=g["s0", "none"], pass_dpsi1_clock_arm0=g["D-psi1", "0"],
                         pass_dpsi1_clock_arm1=g["D-psi1", "1"], pass_s0_75_clock_arm0=g["s0.75", "0"], pass_s0_75_clock_arm1=g["s0.75", "1"],
                         n_arm0=n0, n_arm1=n1, arms_ok=ok, scored=bool(ok and d >= 0.8 and s >= 0.8)))
    D = pd.DataFrame(rows)
    D.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("decision\n" + D.T.to_string())


# ---- score (written, NOT run) ---------------------------------------------------------------------------------------------------

def scramble(G: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Code check: every clock gene permuted independently across patients within stratum."""
    G = G.copy().reset_index(drop=True)
    rng = np.random.default_rng([SEED, 8, seed])
    for _, ix in G.groupby("stratum").indices.items():
        for g in BASE.genes:
            G.iloc[ix, G.columns.get_loc(g)] = G[g].to_numpy()[rng.permutation(ix)]
    return G


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    pw = OUT / "power" / "decision.csv"
    assert pw.exists(), "run the power stage first"
    dec = pd.read_csv(pw).set_index("question")
    scored = {q: bool(dec.scored.get(q, False)) for q in ("Q1", "Q3-sc")}
    if not any(scored.values()) and not args.descriptive:
        raise SystemExit("no question is scored by the power stage; --descriptive runs the score stage as descriptive")
    status = {q: "scored" if v else "descriptive" for q, v in scored.items()}
    n_perm = 200 if args.check else N_PERM_SCORE
    t0 = time.time()
    D = load_designs()
    if args.check:
        for i, k in enumerate(("cancer", "normal", "cn_normal")):
            D[k] = scramble(D[k], i)
    can, nor, cnn = D["cancer"], D["normal"], D["cn_normal"]
    uc, un, uk = P.Unit(can), P.Unit(nor), P.Unit(cnn)
    arrays = {n: P.unit_arrays(u, BASE, i, n_perm, logo=True, seed=[SEED, 50, i])
              for i, (n, u) in enumerate((("cancer_cells", uc), ("normal", un), ("cn_normal", uk)))}
    rows = []
    for n, a in arrays.items():
        r = dict(unit=n, n=a["n"], C=a["C"], p=pval(a["C"], a["null"]), logo_min=a.get("logo_min"), logo_max=a.get("logo_max"))
        for kind in ("matched", "responsive"):
            r[f"{kind}_q95"], r[f"{kind}_pct"] = float(np.quantile(a[kind], .95)), float(100 * np.mean(a[kind] < a["C"]))
        r["clock_specific"] = bool(a["C"] > r["matched_q95"] and a["C"] > r["responsive_q95"])
        r["pass"] = bool(r["p"] < 0.05 and r["clock_specific"])
        rows.append(r)
    pr = Paired(un, uc)
    cn_, cc_ = un.counts(BASE.genes)[pr.in_], uc.counts(BASE.genes)[pr.ic]
    obs, pp = pr.test(cn_, un.depth[pr.in_], cc_, uc.depth[pr.ic], 1000, np.random.default_rng([SEED, 51]))
    q1 = dict(question="Q1", status=status["Q1"], scored=scored["Q1"], n_normal=un.n, n_cancer=uc.n, n_paired=pr.n, C_normal=arrays["normal"]["C"],
              p_normal=rows[1]["p"], normal_clock_specific=rows[1]["clock_specific"], diff_paired=obs, p_paired=pp,
              pass_Q1=bool(rows[1]["pass"] and pp < 0.05),
              C_normal_paired_rows=signed_coherence(pr.u.R @ np.log((cn_ + .5) / un.depth[pr.in_, None]), BASE),
              C_cancer_paired_rows=signed_coherence(pr.u.R @ np.log((cc_ + .5) / uc.depth[pr.ic, None]), BASE))
    q2 = []  # descriptive: the two halves and the cohorts outside the A441 frame
    half = np.where(can.donor.str.startswith("GSE178341|"), "GSE178341", "rest")
    for h in ("GSE178341", "rest"):
        a = P.unit_arrays(P.Unit(can[half == h]), BASE, 9, n_perm, logo=False, seed=[SEED, 52, int(h == "rest")])
        q2.append(dict(unit=f"cancer_cells half: {h}", n=a["n"], C=a["C"], p=pval(a["C"], a["null"]),
                       matched_q95=float(np.quantile(a["matched"], .95)), responsive_q95=float(np.quantile(a["responsive"], .95))))
    for s_ in D["extra_cohorts"]:
        G = pd.read_parquet(C431 / f"{s_}.parquet")
        G = G[(G.compartment == "tumour:malignant") & G.n_cells.notna() & (G.n_cells >= MIN_CELLS)].copy()
        G["donor"], G["stratum"] = s_ + "|" + G.donor.astype(str), s_
        if len(G) >= 8:
            G = G.drop(columns=[c for c in ("cancer", "cells_raw") if c in G.columns])
            G = G[[c for c in G.columns if c in set(can.columns)]]
            a = P.unit_arrays(P.Unit(G), BASE, 10, n_perm, logo=False, seed=[SEED, 53])
            q2.append(dict(unit=f"cancer_cells cohort outside frame: {s_}", n=a["n"], C=a["C"], p=pval(a["C"], a["null"]),
                           matched_q95=float(np.quantile(a["matched"], .95)), responsive_q95=float(np.quantile(a["responsive"], .95))))
    arms, lab, _ = sc_arms(D)  # Q3 single cell (scrambled frame under --check)
    ta = TwoArm(arms, lab)
    x14 = ta.counts(BASE.genes)
    c0, c1 = ta.arm_C(x14, ta.lab, BASE)
    nul = ta.null(x14, n_perm, np.random.default_rng([SEED, 54]))
    qa = pooled_q95({k: ta.companions(k, np.random.default_rng([SEED, 55, j])) for j, k in enumerate(("matched", "responsive"), 1)})
    d_obs = c1 - c0
    q3 = dict(question="Q3-sc", status=status["Q3-sc"], scored=scored["Q3-sc"], n_MMRd=int((1 - lab).sum()), n_MMRp=int(lab.sum()), C_MMRd=c0, C_MMRp=c1, delta=d_obs,
              p_shuffle=float((1 + np.sum(np.abs(nul) >= abs(d_obs))) / (1 + len(nul))),
              matched_q95_abs_delta=qa["matched"]["delta_abs"], responsive_q95_abs_delta=qa["responsive"]["delta_abs"],
              above_both=bool(abs(d_obs) > qa["matched"]["delta_abs"] and abs(d_obs) > qa["responsive"]["delta_abs"]))
    q3["pass_Q3"] = bool(q3["p_shuffle"] < 0.05 and q3["above_both"] and min(q3["n_MMRd"], q3["n_MMRp"]) >= MIN_ARM)
    pd.DataFrame(rows).to_csv(out / "units.csv", index=False)
    pd.DataFrame([q1]).to_csv(out / "q1.csv", index=False)
    pd.DataFrame(q2).to_csv(out / "q2.csv", index=False)
    pd.DataFrame([q3]).to_csv(out / "q3_sc.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("units\n" + pd.DataFrame(rows).round(4).to_string(index=False) + "\nQ1\n" + pd.DataFrame([q1]).T.to_string() +
        "\nQ2\n" + pd.DataFrame(q2).round(4).to_string(index=False) + "\nQ3-sc\n" + pd.DataFrame([q3]).T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--smoke", action="store_true", help="4 replicates, output/a445/power_smoke")
    ap.add_argument("--descriptive", action="store_true", help="score stage: run although the power stage scored no question (status = descriptive)")
    ap.add_argument("--check", action="store_true", help="score code check: clock genes scrambled, 200 permutations")
    args = ap.parse_args()
    args.jobs = min(args.jobs, 6)
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    {"power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
