"""A449 (registered in `paper/docs/registered_experiments.md`): are the core-loop shifts of the oscillator slopes and of the
sheep and mouse person volume carried by PER1, PER2 and NR1D1, or by lost precision?

Five readouts, each reusing the functions of its original script (same data, design, seeds, code path):
  A395   timed own-noise slope b_t (corrected, GTEx waveform), baboon organs passing the ZT-permutation precondition
  A407   the same b_t with the waveform refitted on the baboon for the gene set read
  A412   kappa, matched design (fast vs ventilated), 14-gene companion medians (GTEx: aggregates only)
  A385b  sheep person leverage, design D1
  A406   mouse person leverage, external Wolff waveform E, variant V2
Per drop of three of the 14 genes the statistic is recomputed on the 11 remaining genes. The trio drop is the core loop.

Stages
  check  scrambled inputs (each gene permuted across samples within compartment, seed [449, 9]): 3 drops and 5 shared
         resamples per readout; prints only that the path runs and shapes. No observed value is computed.
  power  (a) reproduces the stored 14-gene and core values per readout; (b) times 6 non-trio drops per readout in a pool
         (values discarded); projects 364 drops and applies the subset rule; writes output/power.csv.
  score  (NOT to be run before the power note) all drops, paired 14-minus-core differences on shared resamples, tests.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A449_core_drop_nulls/scripts/a449.py --stage power --jobs 6
Outputs (`../output/`): power.csv; score: drops_<readout>.csv, tests.csv. Aggregates only.
"""
import argparse
import sys
import threading
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
EXP = PAPER / "exploratory"
for p in (PAPER, EXP / "A395_baboon_timed_gain" / "scripts", EXP / "A412_icu_own_noise" / "scripts",
          EXP / "A385_sheep_person" / "scripts", EXP / "A400_mouse_person" / "scripts",
          EXP / "A336_two_readouts" / "scripts"):
    sys.path.insert(0, str(p))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a336_common as K  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402

OUT = HERE.parents[1] / "output"
TRIO = list(K.TRIO)
WF = K.WF
NAMES = ("a395", "a407", "a412", "a385b", "a406")
SEEDS = dict(a395=[449, 1], a407=[449, 2], a412=[449, 3], a385b=[449, 4], a406=[449, 5])
N_DRAWS = dict(a395=2000, a407=2000, a412=500, a385b=1000, a406=1000)
SCRAMBLE_SEED = [449, 9]
N_ALL, N_SUBSET, SUBSET_SEED, MAX_H = 364, 100, 336, 4.0
REL = lambda L: 2 * L / (1 + L)  # noqa: E731
S_REL = float(np.sqrt(REL(0.714) / REL(0.765)))  # reliability-predicted core / 14-gene shrinkage (A336 part 2 leverages)
TOL = 1e-6
CHECK = False
R = None  # the current readout (set before the pool forks)


def scramble(df, genes, seed=SCRAMBLE_SEED):
    """Each gene's values permuted across samples within compartment (independently per gene)."""
    rng = np.random.default_rng(seed)
    df = df.copy()
    for _, idx in df.groupby("compartment").indices.items():
        X = df[list(genes)].to_numpy()[idx]
        order = np.argsort(rng.random(X.shape), axis=0)
        df.iloc[idx, [df.columns.get_loc(g) for g in genes]] = np.take_along_axis(X, order, 0)
    return df


def slope_ok(x, y):
    return len(x) >= 2 and np.ptp(x) > 0


class Readout:
    name = ""
    label = ""

    def setup(self, scr):
        raise NotImplementedError

    def stat(self, dropped):
        """Statistic with the genes `dropped` removed (empty: all 14). NaN when undefined by the original's rule."""
        raise NotImplementedError

    def effect(self, v):
        raise NotImplementedError

    def stored(self):
        raise NotImplementedError

    def paired(self, dropped, n, seed):
        """Draws of effect(14 genes) - effect(drop) on resamples shared by both readouts."""
        raise NotImplementedError


# ---- 1 and 2: A395 / A407 (baboon organs) ---------------------------------------------------------------------------
class Oscillator(Readout):
    """Shared by A395 and A407: organ tables and the organ bootstrap."""

    def effect(self, v):
        return 1 - v

    @staticmethod
    def xy(T):
        ok = (T.psi_corr > 0) & (T.amp_corr > 0)
        return pd.DataFrame(dict(x=np.log(T.amp_corr[ok] ** 2), y=np.log(T.psi_corr[ok])))

    def stat(self, dropped):
        T = self.table(dropped)
        if T is None:
            return np.nan
        d = self.xy(T)
        return self.B.slope(d.x.to_numpy(), d.y.to_numpy())

    def paired(self, dropped, n, seed):
        T1, T2 = self.table([]), self.table(dropped)
        assert T1 is not None and T2 is not None
        xy = [self.xy(T1), self.xy(T2)]
        union = np.array(sorted(set(T1.index) | set(T2.index)))
        rng = np.random.default_rng(seed)
        out = []
        self.loop_t0 = time.time()
        for _ in range(n):
            draw = rng.choice(union, len(union))
            b = []
            for d in xy:
                s = d.reindex(draw).dropna()
                b.append(self.B.slope(s.x.to_numpy(), s.y.to_numpy()) if slope_ok(s.x.to_numpy(), s.x.to_numpy()) else np.nan)
            out.append(self.effect(b[0]) - self.effect(b[1]))
        return np.array(out)


class A395(Oscillator):
    name, label = "a395", "A395 b_t corrected, GTEx waveform"

    def setup(self, scr):
        import a395 as B
        self.B = B
        if CHECK:
            B.N_PERM = 30
        pb, per, zt = B.load()
        genes = list(B.A.WF.genes)
        if scr:
            pb = scramble(pb, genes)
        self.pb, self.per, self.zt = pb, per, zt

    def table(self, dropped):
        B = self.B
        wf = B.A.WF.drop(list(dropped)) if dropped else B.A.WF
        ds = B.cs.Dataset(self.pb[B.KEYS + list(wf.genes)], anchors=self.per, waveform=wf, name="a449", min_donors=5)
        passing = B.precondition(ds, self.zt, self.per)
        organs = list(passing.index[passing])
        if CHECK and len(organs) < 8:
            organs = list(self.per)[:8]  # scrambled inputs rarely pass: force the path
        if len(organs) < (3 if CHECK else B.MIN_ORGANS):
            return None
        return B.organ_table(ds, self.zt, organs)

    def stored(self):
        t = pd.read_csv(EXP / "A395_baboon_timed_gain" / "output" / "tests.csv")
        t = t[t.slope == "b_t corrected"].set_index("readout").value
        return float(t["14 genes"]), float(t["core"])


class A407(Oscillator):
    name, label = "a407", "A407 b_t corrected, baboon-fitted waveform"

    def setup(self, scr):
        import a407 as A7
        self.A7, self.B = A7, A7.B
        if CHECK:
            A7.N_PERM = 30
        pb, per, zt, _ = A7.load_genome()
        genes = list(A7.WF.genes)
        pb = pb[A7.KEYS + genes].copy()
        if scr:
            pb = scramble(pb, genes)
        self.pb, self.per, self.zt = pb, per, zt
        self.perms = A7.perms(zt)

    def table(self, dropped):
        A7, B = self.A7, self.B
        g = [x for x in A7.WF.genes if x not in dropped]
        d = self.pb[A7.KEYS + g]
        wf = A7.set_waveform(d, self.per, self.zt, g)
        ds = A7.cs.Dataset(d, anchors=self.per, waveform=wf, name="a449 a407", min_donors=5)
        obs = B.timed(ds, self.zt).abs_amplitude.reindex(self.per)
        null = np.array([B.timed(ds, p).abs_amplitude.reindex(self.per).to_numpy(float) for p in self.perms])
        organs = [self.per[i] for i in np.flatnonzero(obs.to_numpy(float) > np.nanquantile(null, 0.95, axis=0))]
        if CHECK and len(organs) < 8:
            organs = list(self.per)[:8]
        if len(organs) < (3 if CHECK else B.MIN_ORGANS):
            return None
        return B.organ_table(ds, self.zt, organs)

    def stored(self):
        t = pd.read_csv(EXP / "A395_baboon_timed_gain" / "output" / "a407" / "tests_clock.csv")
        t = t[(t.waveform == "baboon-fitted") & (t.slope == "b_t corrected")].set_index("readout").value
        return float(t["14 genes"]), float(t["core"])


# ---- 3: A412 kappa -----------------------------------------------------------------------------------------------------
class A412(Readout):
    name, label = "a412", "A412 kappa, matched design"

    def effect(self, v):
        return 1 - v

    def setup(self, scr):
        sys.modules.pop("_shared", None)  # A263 and A109 each have a different `_shared`; a412 needs the A109 one
        import a412 as I
        self.I = I
        pb, donors, anc, designs, _ = I.setup()
        genes = list(I.WF.genes)
        pb = pb[["donor", "compartment", "depth"] + genes].copy()
        if scr:
            pb = scramble(pb, genes)
        self.pb, self.anc, self.m = pb, anc, designs["matched"]
        self.host = np.union1d(self.m["fast"], self.m["ventilated"])
        self.cm = pd.read_csv(I.OUT / "companions.csv")

    def prep(self, dropped):
        I = self.I
        ds = I.dataset(self.pb, self.anc, None, drop=list(dropped) if dropped else None, name="a449")
        return I.restrict(ds, self.anc, self.host)

    def stat(self, dropped):
        I = self.I
        d, Hs = self.prep(dropped)
        t = I.dtable(I.estimates(d, Hs, self.m))
        cm = I.comp_matrix(self.cm, "matched", list(t.index))
        return I.kappa(t.dpsi, t.dS, np.nanmedian(cm.to_numpy(float), axis=0))

    def stored(self):
        t = pd.read_csv(self.I.OUT / "score_kappa.csv")
        t = t[t.design == "matched"].set_index("gene_set").kappa
        return float(t["14 genes"]), float(t["core"])

    def paired(self, dropped, n, seed):
        """Donor bootstrap within groups (host fixed), the same donor draws and companion 50-set subsample for both."""
        I, H = self.I, self.I.H
        (d1, H1), (d2, H2) = self.prep([]), self.prep(dropped)
        ks = [k for k in H.BODY if H1.get(k) is not None and H2.get(k) is not None and k in set(d1.compartment)
              and k in self.cm.tissue.unique()]
        cm = I.comp_matrix(self.cm, "matched", ks)
        M = cm.to_numpy(float)
        don, rows = {}, {}
        for k in ks:
            a, b = I.tissue_donors(d1, H1, k), I.tissue_donors(d2, H2, k)
            assert a.equals(b), "host donors differ between the 14-gene and drop readouts"
            don[k] = {g: np.intersect1d(ids, a) for g, ids in self.m.items()}
            rows[k] = [{r: np.flatnonzero((d.compartment == k) & (d.resection == r)) for g in I.GROUPS for r in don[k][g]}
                       for d in (d1, d2)]
            assert all(np.array_equal(rows[k][0][r], rows[k][1][r]) for r in rows[k][0]), "sample rows differ"
        rng = np.random.default_rng(seed)
        out = []
        self.loop_t0 = time.time()
        for _ in range(n):
            dp, dS = [[], []], [[], []]
            for k in ks:
                draw = {g: rng.choice(don[k][g], len(don[k][g])) for g in I.GROUPS}
                for r, (d, Hs) in enumerate(((d1, H1), (d2, H2))):
                    e = {g: I.A.on_host_drawn(d, k, Hs[k], draw[g], rows[k][r]) for g in I.GROUPS}
                    dp[r].append(I.lratio(e["fast"]["psi"], e["ventilated"]["psi"]))
                    dS[r].append(I.lratio(e["fast"]["z2"] * e["fast"]["V"], e["ventilated"]["z2"] * e["ventilated"]["V"]))
            sub = rng.choice(M.shape[0], min(I.N_SUB, M.shape[0]), replace=False)
            comp = np.nanmedian(M[sub], axis=0)
            k1, k2 = (I.kappa(dp[r], dS[r], comp) for r in (0, 1))
            out.append(self.effect(k1) - self.effect(k2))
        return np.array(out)


# ---- 4 and 5: person leverage (resample animals once per draw, shared by halvings and readouts) ---------------------------
def resample_states(st, ids):
    """Rows of the drawn animals/mice (with multiplicity) in every halving."""
    out = []
    for j, a, b, cov in st:
        pos = pd.Series(np.arange(len(j)), index=j)
        r = pos.reindex(ids).dropna().to_numpy(int)
        out.append((j[r], a[r], b[r], cov[r]))
    return out


def assert_same_halvings(s1, s2):
    assert len(s1) == len(s2) and all(np.array_equal(x[0], y[0]) for x, y in zip(s1, s2)), \
        "halving donor sets differ between the 14-gene and drop readouts"


class Person(Readout):
    def effect(self, v):
        return v

    def groups(self):
        """Resampling unit: Series animal id -> stratum (project / ZT x arm cell)."""
        raise NotImplementedError

    def states(self, dropped):
        raise NotImplementedError

    def lev(self, st):
        raise NotImplementedError

    def stat(self, dropped):
        return self.lev(self.states(dropped))

    def paired(self, dropped, n, seed):
        s1, s2 = self.states([]), self.states(dropped)
        assert_same_halvings(s1, s2)
        g = self.groups()
        members = [np.asarray(x) for x in g.groupby(g).groups.values()]
        rng = np.random.default_rng(seed)
        out = []
        self.loop_t0 = time.time()
        for _ in range(n):
            ids = np.concatenate([rng.choice(m, len(m)) for m in members])
            out.append(self.lev(resample_states(s1, ids)) - self.lev(resample_states(s2, ids)))
        return np.array(out)


class A385b(Person):
    name, label = "a385b", "A385b sheep leverage D1"

    def setup(self, scr):
        import a385b as RB
        self.RB, self.M = RB, RB.M
        RB.DESIGNS = ("D1",)  # design_stats loops over its module global
        sheep, per, _ = RB.M.load()
        genes = list(RB.WF.genes)
        d = sheep[RB.M.META + genes].copy()
        if scr:
            d = scramble(d, genes)
        RB.S.update(sheep=d, per=per, project=sheep.groupby("donor").stratum.first(),
                    ntis_sheep=sheep.groupby("donor").compartment.nunique())

    def groups(self):
        return self.RB.S["project"]

    def states(self, dropped):
        w = self.RB.WF.drop(list(dropped)) if dropped else self.RB.WF
        return self.RB.sheep_states(w)

    def lev(self, st):
        return self.RB.design_stats(st, self.RB.S["project"], self.RB.S["ntis_sheep"])["D1"][0]

    def stored(self):
        t = pd.read_csv(EXP / "A385_sheep_person" / "output" / "b_tests_deviation.csv").set_index("test").leverage
        return float(t["14 genes (reported)"]), float(t["H385b.1"])


class A406(Person):
    name, label = "a406", "A406 mouse leverage, E, V2"

    def setup(self, scr):
        import a406 as L
        self.L, self.C, self.RB = L, L.C, L.R
        M = L.M
        pb, per, _ = M.mouse_table()
        pb = pb[pb.compartment.isin(per)].reset_index(drop=True)
        pb["donor"] = pb.donor.astype(str)
        genes = list(L.R.WF.genes)
        arm = pb.groupby("donor").stratum.first()
        zt = pd.Series(arm.index.str.extract(r"_ZT(\d+)_", expand=False).astype(float), index=arm.index)
        cell = pd.Series(arm.to_numpy() + "_" + zt.astype(int).astype(str).to_numpy(), index=arm.index)
        d = pb[M.KEYS + genes].copy()
        if scr:
            d = scramble(d, genes)
        L.S.update(mouse=d, per=per, arm=arm, zt=zt, cell=cell, mice=np.asarray(arm.index),
                   halvings=L.R.halves(per, [400, 1]), n_perm=0, n_boot=0)
        L.S["wf"] = {"E": L.external_waveforms()["E"]}

    def groups(self):
        return self.L.S["cell"]

    def waveform(self, dropped):
        E, genes = self.L.S["wf"]["E"], list(self.RB.WF.genes)
        k = [i for i, g in enumerate(genes) if g not in dropped]
        return Waveform(tuple(genes[i] for i in k), np.asarray(E.amp)[k], np.asarray(E.psi)[k], None, None, "E_drop")

    def states(self, dropped):
        st = self.C.states(self.waveform(dropped), self.L.S["mice"])
        return [(j, a, b, np.column_stack([cov, np.zeros(len(j))])) for j, a, b, cov in st]

    def lev(self, st):
        return self.L.lev_rows(st, self.L.V2)

    def stored(self):
        t = pd.read_csv(EXP / "A400_mouse_person" / "output" / "d406_scores.csv")
        t = t[(t.read == "E") & (t.variant == self.L.V2)].set_index("readout").leverage
        return float(t["14 genes"]), float(t["core"])


CLASSES = dict(a395=A395, a407=A407, a412=A412, a385b=A385b, a406=A406)


# ---- tasks -----------------------------------------------------------------------------------------------------------------
def stat_task(dropped):
    """Worker: (statistic, seconds, error). The statistic is only returned to callers that may read it."""
    warnings.filterwarnings("ignore")
    t0 = time.time()
    try:
        return R.stat(list(dropped)), time.time() - t0, ""
    except Exception as e:  # counted, not dropped silently
        return np.nan, time.time() - t0, f"{type(e).__name__}: {e}"[:200]


def make(name, scr):
    global R
    R = CLASSES[name]()
    t0 = time.time()
    R.setup(scr)
    print(f"[{name}] setup done ({time.time() - t0:.0f}s)", flush=True)
    return R


def heartbeat(msg, every=600):
    stop = threading.Event()

    def beat():
        t0 = time.time()
        while not stop.wait(every):
            print(f"[heartbeat] {msg} running {time.time() - t0:.0f}s", flush=True)
    threading.Thread(target=beat, daemon=True).start()
    return stop


def pool_map(fn, items, jobs):
    with Pool(jobs, initializer=limit_threads, initargs=(1,)) as p:
        return p.map(fn, items, chunksize=1)


def three_drops(n=None, seed=SUBSET_SEED):
    """[(label, genes)] of the three-gene drops of the 14 genes (as A336 `drops`), and the trio label."""
    ds, trio = K.drops(WF, n=n, seed=seed)
    return [(lab, lab.split("+")) for lab, _ in ds], trio


def timing_drops(k=6):
    ds, trio = three_drops()
    rng = np.random.default_rng([449, 10])
    pool = [d for d in ds if d[0] != trio]
    return [pool[i] for i in sorted(rng.choice(len(pool), k, replace=False))]


# ---- stage: check ------------------------------------------------------------------------------------------------------------
def check(names, jobs):
    """Scrambled inputs; 3 drops, 5 shared resamples. Only that the path runs and the shapes are printed."""
    global CHECK
    CHECK = True
    drops = timing_drops(3)
    trio_genes = TRIO
    for name in names:
        t0 = time.time()
        make(name, scr=True)
        res = pool_map(stat_task, [g for _, g in drops], min(jobs, 3))
        errs = [e for *_, e in res if e]
        diffs = R.paired(trio_genes, 5, SEEDS[name])
        per_draw = (time.time() - R.loop_t0) / 5
        print(f"[{name}] check: 3 drops run ({sum(np.isfinite(v) for v, *_ in res)} defined, {len(errs)} errors"
              f"{': ' + errs[0] if errs else ''}); paired path on scrambled input, 5 shared resamples -> shape "
              f"{diffs.shape}, {int(np.isfinite(diffs).sum())} defined ({per_draw:.2f}s per resample once the readouts are prepared); "
              f"total {time.time() - t0:.0f}s", flush=True)


# ---- stage: power -------------------------------------------------------------------------------------------------------------
def power(names, jobs):
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in names:
        make(name, scr=False)
        s14, score_ = R.stored()
        stop = heartbeat(f"{name} reproduction")
        res = pool_map(stat_task, [[], TRIO], 2)
        stop.set()
        v14, vcore = res[0][0], res[1][0]
        d14, dcore = abs(v14 - s14), abs(vcore - score_)
        ok = bool(np.isfinite(d14) and np.isfinite(dcore) and d14 <= TOL and dcore <= TOL)
        print(f"[{name}] 14 genes: stored {s14:.14f} reproduced {v14:.14f} |diff| {d14:.2e}; core: stored {score_:.14f} "
              f"reproduced {vcore:.14f} |diff| {dcore:.2e}; errors {[r[2] for r in res if r[2]]} ({time.time() - t0:.0f}s)",
              flush=True)
        row = dict(readout=name, stored_14=s14, reproduced_14=v14, diff_14=d14, stored_core=score_,
                   reproduced_core=vcore, diff_core=dcore, reproduced=ok)
        if ok:
            td = timing_drops(6)
            stop = heartbeat(f"{name} timing")
            tw = time.time()
            res = pool_map(stat_task, [g for _, g in td], jobs)  # values discarded
            wall = time.time() - tw
            stop.set()
            secs = float(np.mean([r[1] for r in res]))
            proj = N_ALL * secs / jobs / 3600
            row.update(seconds_per_drop=secs, wall_6_drops_s=wall, projected_h_364=proj,
                       n_timing_errors=sum(bool(r[2]) for r in res))
            row["n_drops_planned"] = N_ALL if proj <= MAX_H else len(three_drops(N_SUBSET)[0])
            print(f"[{name}] timing: {secs:.0f} s per drop at {jobs} workers, projected {proj:.2f} h for {N_ALL} drops; "
                  f"planned {row['n_drops_planned']}; timing errors {row['n_timing_errors']}", flush=True)
        else:
            row["n_drops_planned"] = 0
            print(f"[{name}] not reproduced: no drop values, reported as not run", flush=True)
        row["gate"] = bool(ok and row["n_drops_planned"] >= 100)
        rows.append(row)
        P = pd.DataFrame(rows)
        P.to_csv(OUT / "power.csv", index=False)  # rewritten after each readout
    print(P.to_string(index=False), f"\n({time.time() - t0:.0f}s)", flush=True)


# ---- stage: score (not run before the power note) -------------------------------------------------------------------------
def similar_mask(labels, trio):
    """Drops whose A336 singular values (GTEx waveform) lie within +-20 % of the trio drop's."""
    sv = {lab: K.sv(WF.drop(lab.split("+"))) for lab in labels}
    t = sv[trio]
    return np.array([bool(np.all(np.abs(sv[lab] / t - 1) <= 0.2)) for lab in labels])


def holm(p, level=0.10):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty(len(p))
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(p) - r) * p[i])
        adj[i] = min(1.0, run)
    return adj


def score(names, jobs):
    t0 = time.time()
    P = pd.read_csv(OUT / "power.csv").set_index("readout")
    rows = []
    for name in names:
        if name not in P.index or not bool(P.loc[name, "gate"]):
            rows.append(dict(readout=name, status="not run (power gate)"))
            continue
        make(name, scr=False)
        n = int(P.loc[name, "n_drops_planned"])
        drops, trio = three_drops(None if n >= N_ALL else N_SUBSET)
        stop = heartbeat(f"{name} drops")
        res = pool_map(stat_task, [g for _, g in drops], jobs)
        stop.set()
        D = pd.DataFrame(dict(drop=[d for d, _ in drops], stat=[r[0] for r in res], error=[r[2] for r in res]))
        D["effect"] = [R.effect(v) for v in D.stat]
        D["valid"] = np.isfinite(D.stat)
        D["similar"] = similar_mask(list(D["drop"]), trio)
        D.to_csv(OUT / f"drops_{name}.csv", index=False)
        v14, vtrio = R.stat([]), D.set_index("drop").loc[trio, "stat"]
        e14, etrio = R.effect(v14), R.effect(vtrio)
        valid = D[D.valid]
        p_drop = float(np.mean(valid.effect <= etrio))
        sim = valid[valid.similar]
        print(f"[{name}] paired draws ({N_DRAWS[name]})", flush=True)
        diff = R.paired(trio.split("+"), N_DRAWS[name], SEEDS[name])
        diff = diff[np.isfinite(diff)]
        rows.append(dict(readout=name, status="run", effect_14=e14, effect_core=etrio, n_drops=len(D), n_valid=len(valid),
                         n_undefined=int((~D.valid).sum()), p_drop=p_drop, n_similar=len(sim),
                         pct_similar=float(100 * np.mean(sim.effect <= etrio)) if len(sim) >= 20 else np.nan,
                         trio_pct_all=100 * p_drop, median_random_drop_effect=float(valid.effect.median()),
                         reliability_predicted_core=e14 * S_REL, s_reliability=S_REL, n_draws=len(diff),
                         diff_median=float(np.median(diff)), diff_lo90=float(np.quantile(diff, 0.05)),
                         diff_hi90=float(np.quantile(diff, 0.95)), p_pair=float(np.mean(diff <= 0))))
    T = pd.DataFrame(rows)
    T["p"] = [min(1.0, 2 * min(a, b)) if s == "run" else 1.0 for a, b, s in zip(T.get("p_drop", np.nan), T.get("p_pair", np.nan), T.status)]
    T["p_holm"] = holm(T.p)
    T["H449"] = (T.p_holm < 0.10) & (T.status == "run")
    T["a336_trio_pct_below_10"] = T.trio_pct_all < 10
    T["paired_interval_excludes_0"] = T.diff_lo90 > 0
    T.to_csv(OUT / "tests.csv", index=False)
    print(T.round(4).to_string(index=False), f"\n({time.time() - t0:.0f}s)", flush=True)


def main():
    warnings.simplefilter("ignore")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["check", "power", "score"], required=True)
    ap.add_argument("--readout", nargs="*", choices=NAMES, default=list(NAMES))
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    limit_threads(1)
    {"check": check, "power": power, "score": score}[a.stage](a.readout, a.jobs)


if __name__ == "__main__":
    main()
