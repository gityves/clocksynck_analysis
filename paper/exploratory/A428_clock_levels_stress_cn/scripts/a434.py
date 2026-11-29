"""A434: is the tumour PER1 deficit promoter hypermethylation?
(registered in paper/docs/registered_experiments.md, A434; stages: power, then one scoring run.)

Data: TCGA HumanMethylation450 beta values (UCSC Xena TCGA hub, `$SCCC_DATA/tcga_methylation/raw`) of the 13 A428 projects.
Promoter probes of a gene = Illumina manifest (GPL13534) CpGs annotated TSS1500, TSS200, 5'UTR or 1stExon of the gene; probes
masked by Zhou et al. 2017 (MASK_general: SNP / mapping / cross-reactivity) are excluded, as are probes with > 20 % missing beta
within a project (tumours + normals). Promoter methylation of a gene in a sample = mean M-value (log2 b/(1-b), b clipped to
[0.001, 0.999]) of its remaining probes.

    --stage power   counts (tumour / normal / paired, methylation and expression), probe annotation and exclusion list written to
                    output/a434/power/probes_<gene>.csv, companion CpG gene sets (non-clock genes matched on normal promoter-
                    methylation decile and probe count) and the non-clock probe cache. NO methylation value of any clock-gene
                    probe is computed, printed or stored (clock probes are dropped on read).
    --stage score   H434.1 / H434.2 (one run, after the power note).

    python -I a434.py --stage power [--smoke] [--out DIR] [--jobs 4]

--smoke replaces every beta value by uniform noise, writes to --out only (and its own cache under --out); prints no result."""
import argparse
import gzip
import io
import os
import sys
import time
import zlib
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--stage", choices=["power", "score"], required=True)
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--out", type=Path, default=HERE.parent / "output" / "a434")
ap.add_argument("--jobs", type=int, default=4)
args = ap.parse_args()
args.jobs = min(args.jobs, 4)
OUT = args.out
if args.smoke:
    assert OUT != HERE.parent / "output" / "a434", "--smoke needs --out DIR"
OUT.mkdir(parents=True, exist_ok=True)
# reuse the A428 data layer; its argparse reads sys.argv, so hand it ours
sys.argv = ["a428", "--jobs", "4"] + (["--smoke", "--out", str(OUT / "_a428_smoke")] if args.smoke else [])
sys.path.insert(0, str(HERE))
import a428 as A  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from a427 import holm, random_effects  # noqa: E402

METH = A.DATA / "tcga_methylation"
RAW, ANN = METH / "raw", METH / "annotation"
CACHE = (OUT / "_cache") if args.smoke else (METH / "cache_a434")
CACHE.mkdir(exist_ok=True)
GENES, PROJECTS, CACHE221 = A.GENES, A.PROJECTS, A.CACHE221
PROMOTER = ("TSS1500", "TSS200", "5'UTR", "1stExon")
MAX_MISSING = 0.20          # probe dropped in a project if > 20 % of its samples are NA
EPS = 1e-3                  # beta clipped to [EPS, 1 - EPS] before the M transform
N_COMP = 200
MIN_PROJ = 8
MIN_NORMALS = 5             # a project contributes to the normal-methylation decile if it has >= 5 normals
PRIMARY, DESCRIPTIVE = ["PER1"], ["RORA", "PER2", "PER3", "CRY2", "TEF"]
SEED = zlib.crc32(b"A434")
say = A.say
ALIAS = A.ALIAS


DTYPE = defaultdict(lambda: np.float32, {"sample": str})   # probe id column stays text


def mval(b):
    b = np.clip(b, EPS, 1 - EPS)
    return np.log2(b / (1 - b))


# ---- annotation ----------------------------------------------------------------------------------------------------------------
def clock_names() -> set:
    return {a for g in GENES for a in ALIAS.get(g, [g])}


def annotation() -> pd.DataFrame:
    """Probe x gene table of promoter assignments (one row per probe-gene-group), with Zhou mask and Illumina SNP flags."""
    with open(ANN / "GPL13534.soft", "rt", errors="replace") as h:
        txt = h.read()
    tab = txt[txt.index("!platform_table_begin\n") + len("!platform_table_begin\n"):txt.index("!platform_table_end")]
    cols = ["ID", "CHR", "MAPINFO", "Strand", "Probe_SNPs", "Probe_SNPs_10", "UCSC_RefGene_Name", "UCSC_RefGene_Group",
            "Relation_to_UCSC_CpG_Island"]
    m = pd.read_csv(io.StringIO(tab), sep="\t", usecols=cols, dtype=str, keep_default_na=False)
    z = pd.read_csv(ANN / "HM450.hg19.manifest.tsv.gz", sep="\t", usecols=["probeID", "MASK_general"], dtype=str)
    mask = z.set_index("probeID").MASK_general.str.upper().eq("TRUE")
    m["masked"] = m.ID.map(mask).fillna(False).astype(bool)           # probes absent from the Zhou manifest are kept, flagged
    m["in_zhou"] = m.ID.isin(mask.index)
    rows = []
    for r in m[m.UCSC_RefGene_Name != ""].itertuples(index=False):
        for g, grp in zip(r.UCSC_RefGene_Name.split(";"), r.UCSC_RefGene_Group.split(";")):
            if grp in PROMOTER:
                rows.append((r.ID, g, grp, r.CHR, int(r.MAPINFO) if r.MAPINFO else -1, r.Strand, r.Relation_to_UCSC_CpG_Island,
                             r.Probe_SNPs, r.Probe_SNPs_10, r.masked, r.in_zhou))
    d = pd.DataFrame(rows, columns=["probe", "gene", "group", "chr", "pos_hg19", "strand", "cpg_island_relation", "illumina_snp",
                                    "illumina_snp_10bp", "masked_zhou", "in_zhou_manifest"]).drop_duplicates(["probe", "gene", "group"])
    return d


def gene_probes(ann: pd.DataFrame, g: str) -> pd.DataFrame:
    return ann[ann.gene.isin(ALIAS.get(g, [g]))].sort_values("pos_hg19")


# ---- samples -------------------------------------------------------------------------------------------------------------------
def header(p) -> list:
    with gzip.open(RAW / f"TCGA-{p}.HumanMethylation450.gz", "rt") as h:
        return h.readline().rstrip("\n").split("\t")[1:]


def split_samples(ids):
    """Tumour (primary solid, code 01) and normal (solid tissue normal, 11) 15-char sample ids; first per patient pairs."""
    ids = np.array(ids)
    code = np.array([s[13:15] for s in ids])
    return ids[code == "01"], ids[code == "11"]


def patient(s):
    return s[:12]


# ---- cache of non-clock promoter probes ----------------------------------------------------------------------------------------
def build_cache(task):
    """Stream one project's matrix; keep rows of `probes` (non-clock promoter probes). Clock-gene rows are never retained."""
    p, probes = task
    f = CACHE / f"{p}.npz"
    if f.exists():
        return p, "cached"
    rng = np.random.default_rng(zlib.crc32(p.encode()))
    probes = set(probes); parts, names = [], []
    for ch in pd.read_csv(RAW / f"TCGA-{p}.HumanMethylation450.gz", sep="\t", index_col=0, chunksize=30000, dtype=DTYPE):
        ch = ch[ch.index.isin(probes)]
        if args.smoke:
            ch = pd.DataFrame(rng.uniform(size=ch.shape).astype(np.float32), index=ch.index, columns=ch.columns)
        parts.append(ch.to_numpy(np.float32)); names.append(ch.index.to_numpy())
        samples = ch.columns.to_numpy()
    np.savez(f, probes=np.concatenate(names).astype(str), samples=samples.astype(str), beta=np.concatenate(parts))
    return p, "built"


def load_cache(p):
    z = np.load(CACHE / f"{p}.npz", allow_pickle=False)
    return pd.DataFrame(z["beta"], index=z["probes"], columns=z["samples"])


def promoter_matrix(B: pd.DataFrame, ann: pd.DataFrame, genes) -> pd.DataFrame:
    """Gene x sample mean M over a gene's promoter probes present in B with <= MAX_MISSING NA (all samples of the project)."""
    ok = B.index[B.isna().mean(axis=1) <= MAX_MISSING]
    sub = ann[ann.probe.isin(ok) & ann.gene.isin(genes) & ~ann.masked_zhou]
    M = pd.DataFrame(mval(B.loc[sub.probe.unique()].to_numpy()), index=sub.probe.unique(), columns=B.columns)
    out = {}
    for g, d in sub.groupby("gene"):
        out[g] = M.loc[d.probe.unique()].mean(axis=0)
    return pd.DataFrame(out).T


# ---- power stage ----------------------------------------------------------------------------------------------------------------
def counts() -> pd.DataFrame:
    rows = []
    for p in PROJECTS:
        z = np.load(CACHE221 / f"{p}.npz", allow_pickle=False)
        tums = np.array([s[:15] for s in z["tum_sample"]]); a428 = tums[z["pair_t"]]
        mt, mn = split_samples(header(p))
        pt = {patient(s) for s in mt}; pn = {patient(s) for s in mn}
        paired_meth = pt & pn
        a_both = [s for s in a428 if s in set(mt) and patient(s) in pn]
        rows.append(dict(project=p, n_tumour_meth=len(mt), n_normal_meth=len(mn), n_patients_paired_meth=len(paired_meth),
                         n_tumour_expr=len(z["tum"]), n_normal_expr=len(z["nor"]), n_pairs_expr_a428=len(a428),
                         n_a428_pairs_tumour_in_meth=int(np.isin(a428, mt).sum()),
                         n_a428_pairs_with_meth_pair=len(a_both),
                         n_tumour_expr_and_meth=int(np.isin(tums, mt).sum())))
    c = pd.DataFrame(rows)
    return pd.concat([c, pd.DataFrame([{"project": "total", **c.drop(columns="project").sum().to_dict()}])], ignore_index=True)


def companion_pool(ann: pd.DataFrame, expr_genes: pd.Index):
    """Normal promoter methylation score (mean over projects of the per-project normal-sample mean M) of every non-clock gene with
    promoter probes in the cache; returns table gene, n_probes (annotation, after mask), n_projects, normal_M, decile."""
    clock = clock_names()
    clock_probes = set(ann[ann.gene.isin(clock)].probe)
    ann2 = ann[~ann.probe.isin(clock_probes) & ~ann.chr.isin(["X", "Y"]) & ann.gene.isin(expr_genes)]
    acc = []
    for p in PROJECTS:
        B = load_cache(p)
        _, nor = split_samples(B.columns)
        if len(nor) < MIN_NORMALS:
            continue
        Mg = promoter_matrix(B, ann2, set(ann2.gene))
        acc.append(Mg[nor].mean(axis=1).rename(p))
    S = pd.concat(acc, axis=1)
    pool = pd.DataFrame(dict(normal_M=S.mean(axis=1), n_projects=S.notna().sum(axis=1)))
    pool = pool[pool.n_projects >= MIN_PROJ].copy()
    pc = ann2[~ann2.masked_zhou].drop_duplicates(["probe", "gene"]).groupby("gene").probe.nunique()
    pool["n_probes"] = pc.reindex(pool.index).to_numpy()
    pool["decile"] = pd.qcut(pool.normal_M.rank(method="first"), 10, labels=False) + 1
    return pool.reset_index(names="gene"), ann2


def pick_companions(pool: pd.DataFrame, k: int, rng) -> pd.DataFrame:
    """Per decile: N_COMP genes with promoter probe count == k (widened by +-1, +-2, ... only if fewer than N_COMP exist)."""
    out = []
    for d in range(1, 11):
        cand = pool[pool.decile == d]
        for w in range(0, 30):
            ok = cand[(cand.n_probes - k).abs() <= w]
            if len(ok) >= N_COMP:
                break
        sel = ok.sample(n=min(N_COMP, len(ok)), random_state=int(rng.integers(2 ** 31)))
        out.append(sel.assign(target_probe_count=k, max_probe_diff=w, decile=d)[["decile", "gene", "n_probes", "target_probe_count", "max_probe_diff"]]
                   .rename(columns={"gene": "companion"}))
    return pd.concat(out, ignore_index=True)


# ---- probe / annotation lists for A435 (fixed here, annotation only: no methylation value) --------------------------------------
A435_GENES = {"glucocorticoid": ["NR3C1", "FKBP5", "TSC22D3", "ZBTB16", "KLF9", "DUSP1"],
              "cimp": ["CACNA1G", "IGF2", "NEUROG1", "RUNX3", "SOCS1"]}


def probe_table() -> pd.DataFrame:
    """Every HM450 probe: chromosome, hg19 position, Zhou mask."""
    with open(ANN / "GPL13534.soft", "rt", errors="replace") as h:
        txt = h.read()
    tab = txt[txt.index("!platform_table_begin\n") + len("!platform_table_begin\n"):txt.index("!platform_table_end")]
    m = pd.read_csv(io.StringIO(tab), sep="\t", usecols=["ID", "CHR", "MAPINFO"], dtype=str, keep_default_na=False).rename(columns={"ID": "probe"})
    z = pd.read_csv(ANN / "HM450.hg19.manifest.tsv.gz", sep="\t", usecols=["probeID", "MASK_general"], dtype=str)
    mask = z.set_index("probeID").MASK_general.str.upper().eq("TRUE")
    m["masked_zhou"] = m.probe.map(mask).fillna(False).astype(bool)
    m["pos_hg19"] = pd.to_numeric(m.MAPINFO, errors="coerce").fillna(-1).astype(int)
    return m.rename(columns={"CHR": "chr"}).drop(columns="MAPINFO")


def cytoband(chrom, pos):
    cb = pd.read_csv(ANN / "cytoBand_hg19.txt.gz", sep="\t", header=None, names=["chr", "beg", "end", "band", "stain"])
    cb = cb[cb.chr == "chr" + str(chrom)]
    r = cb[(cb.beg < pos) & (pos <= cb.end)]
    return str(chrom) + r.band.iloc[0] if len(r) else ""


def a435_lists(ann: pd.DataFrame, pw: Path) -> pd.DataFrame:
    cov = []
    cb = pd.read_csv(ANN / "cytoBand_hg19.txt.gz", sep="\t", header=None, names=["chr", "beg", "end", "band", "stain"])
    cb17 = cb[cb.chr == "chr17"]

    def band17(p):
        r = cb17[(cb17.beg < p) & (p <= cb17.end)]
        return "17" + r.band.iloc[0] if len(r) else ""

    # 17p genes: >= 3 promoter probes after exclusions, all of them on chr17 in a p band
    pr = ann[~ann.masked_zhou & (ann.chr == "17")].copy()
    pr["band"] = pr.pos_hg19.map(band17)
    n_all = ann[~ann.masked_zhou].groupby("gene").probe.nunique()
    n17p = pr[pr.band.str.startswith("17p")].groupby("gene").probe.nunique()
    g17 = [g for g in n17p.index if n17p[g] == n_all[g] and n_all[g] >= 3 and g not in clock_names()]
    d = pr[pr.gene.isin(g17)].sort_values(["gene", "pos_hg19"])
    d.to_csv(pw / "probes_17p_genes.csv", index=False)
    cov.append(dict(set="17p genes (>= 3 promoter probes, all on 17p; clock genes excluded)", n_genes=len(g17), n_probes=d.probe.nunique()))
    cov.append(dict(set="17p genes, same rule but incl. any gene with >= 3 17p probes (not all on 17p)",
                    n_genes=int((n17p >= 3).sum()), n_probes=int(pr[pr.gene.isin(n17p[n17p >= 3].index)].probe.nunique())))
    for name, genes in A435_GENES.items():
        rows = []
        for g in genes:
            q = gene_probes(ann, g).assign(kept=lambda x: ~x.masked_zhou)
            q["band"] = [cytoband(c, p) if c not in ("", "NA") else "" for c, p in zip(q.chr, q.pos_hg19)]
            rows.append(q)
            cov.append(dict(set=f"{name}:{g}", n_genes=1, n_probes=int(q[q.kept].probe.nunique()), n_annotated=int(q.probe.nunique())))
        pd.concat(rows).to_csv(pw / f"probes_{name}.csv", index=False)
    rows = []
    for g in GENES:
        q = gene_probes(ann, g).assign(kept=lambda x: ~x.masked_zhou)
        q["band"] = [cytoband(c, p) if c not in ("", "NA") else "" for c, p in zip(q.chr, q.pos_hg19)]
        rows.append(q.assign(target=g))
    pd.concat(rows).to_csv(pw / "probes_clock14_RORA.csv", index=False)      # RORA is one of the 14 (A428 gene list)
    cov.append(dict(set="clock genes (14, incl. RORA)", n_genes=len(GENES), n_probes=int(pd.concat(rows).query("kept").probe.nunique())))
    allp = probe_table().set_index("probe")
    for name, f, cols in (("epiTOC2", ANN / "epiTOC2_cpgs.csv", ["delta", "beta0"]), ("LUMP", ANN / "LUMP_cpgs.csv", [])):
        t = pd.read_csv(f)
        t = t.join(allp[["chr", "pos_hg19", "masked_zhou"]], on="probe")
        t["on_hm450"] = t.chr.notna()
        t["masked_zhou"] = t.masked_zhou.fillna(False).astype(bool)
        t["kept"] = t.on_hm450 & ~t.masked_zhou
        t.to_csv(pw / f"probes_{name}.csv", index=False)
        cov.append(dict(set=name, n_genes=0, n_probes=int(t.kept.sum()), n_annotated=len(t), n_on_hm450=int(t.on_hm450.sum()),
                        n_masked=int((t.on_hm450 & t.masked_zhou).sum())))
    return pd.DataFrame(cov)


def stage_power():
    t0 = time.time()
    (OUT / "power").mkdir(exist_ok=True)
    pw = OUT / "power"
    ann = annotation(); say("annotation rows", len(ann))
    clock = clock_names()
    # exclusion list: every masked probe of the Zhou manifest (written once, fixed before scoring)
    z = pd.read_csv(ANN / "HM450.hg19.manifest.tsv.gz", sep="\t", usecols=["probeID", "MASK_general"], dtype=str)
    z[z.MASK_general.str.upper() == "TRUE"][["probeID"]].to_csv(pw / "probe_exclusion_zhou_mask_general.csv.gz", index=False)
    # probe tables of the clock genes (annotation only, no values)
    summ = []
    for g in GENES:
        d = gene_probes(ann, g).assign(kept=lambda x: ~x.masked_zhou)
        d.to_csv(pw / f"probes_{g}.csv", index=False)
        summ.append(dict(gene=g, probes_annotated=d.probe.nunique(), probes_masked=int(d[d.masked_zhou].probe.nunique()),
                         probes_kept=int(d[~d.masked_zhou].probe.nunique()),
                         groups=";".join(f"{k}:{v}" for k, v in d[~d.masked_zhou].groupby("group").probe.nunique().items())))
    pd.DataFrame(summ).to_csv(pw / "probe_counts_clock_genes.csv", index=False)
    counts().to_csv(pw / "counts.csv", index=False); say("counts written")
    a435_lists(ann, pw).to_csv(pw / "coverage_a435_lists.csv", index=False); say("A435 lists written")
    # cache: promoter probes of non-clock genes (and not shared with a clock gene)
    clock_probes = set(ann[ann.gene.isin(clock)].probe)
    keep = ann[~ann.probe.isin(clock_probes) & ~ann.masked_zhou].probe.unique()
    with ProcessPoolExecutor(args.jobs) as ex:
        for p, s in ex.map(build_cache, [(p, keep) for p in PROJECTS]):
            say("cache", p, s, f"{(time.time() - t0) / 60:.1f} min")
    expr_genes = pd.Index(np.load(CACHE221 / f"{PROJECTS[0]}.npz")["genes"])
    pool, ann2 = companion_pool(ann, expr_genes)
    pool.to_csv(pw / "companion_pool.csv", index=False)
    rng = np.random.default_rng(SEED)
    # PER1's (or any clock gene's) own decile is unknown here by design: 200 companions per decile are written for every target;
    # the score stage selects the decile of the target's normal methylation.
    cs_rows = []
    for g in GENES:
        k = int(gene_probes(ann, g).query("not masked_zhou").probe.nunique())
        if k == 0:
            continue
        c = pick_companions(pool, k, rng); c.insert(0, "target", g); cs_rows.append(c)
    pd.concat(cs_rows).to_csv(pw / "companions.csv", index=False)
    impl = [
        ("promoter probes", "Illumina GPL13534 UCSC_RefGene_Group in TSS1500, TSS200, 5'UTR, 1stExon (probe-gene pairs aligned by position in the semicolon lists)"),
        ("exclusion", "Zhou et al. 2017 HM450 20180909 MASK_general == TRUE (SNP, mapping, extension-base, cross-reactive); list in probe_exclusion_zhou_mask_general.csv.gz; "
                      "probes absent from the Zhou manifest kept; > 20 % missing beta within a project applied at read (companions here, clock genes at scoring)"),
        ("M-value", f"log2(b/(1-b)) with b clipped to [{EPS}, {1 - EPS}]"),
        ("samples", "tumour = TCGA sample type 01, normal = 11 (15-char ids as in the Xena matrices); pair = patient (12 char) with both"),
        ("companion pool", "non-clock genes present in the A221 expression gene set, autosomal, no probe shared with a clock gene, >= 8 projects with >= 5 normals; "
                           "normal score = mean over projects of the mean M over normals; deciles by rank over the pool"),
        ("companion sets", "for every clock gene as target: 200 genes per decile with promoter probe count (annotation, after mask) equal to the target's "
                           "(window widened by +-1 only if < 200 exist; max_probe_diff recorded); the decile of the target is chosen at scoring"),
        ("clock genes", "no clock-gene probe value read into the cache or any output of this stage"),
        ("smoke", str(args.smoke)),
    ]
    pd.DataFrame(impl, columns=["choice", "value"]).to_csv(OUT / "implementation_choices.csv", index=False)
    say("power done", f"{(time.time() - t0) / 60:.1f} min")


# ---- score stage -----------------------------------------------------------------------------------------------------------------
def clock_matrix(p, ann, genes):
    """Clock-gene promoter M per sample, read directly from the raw matrix (scoring stage only)."""
    pr = ann[ann.gene.isin({a for g in genes for a in ALIAS.get(g, [g])}) & ~ann.masked_zhou]
    ids = set(pr.probe); parts = []
    for ch in pd.read_csv(RAW / f"TCGA-{p}.HumanMethylation450.gz", sep="\t", index_col=0, chunksize=30000, dtype=DTYPE):
        ch = ch[ch.index.isin(ids)]
        if args.smoke:
            ch = pd.DataFrame(np.random.default_rng(zlib.crc32(p.encode())).uniform(size=ch.shape).astype(np.float32), index=ch.index, columns=ch.columns)
        parts.append(ch)
    return pd.concat(parts), pr


def pair_table(B_cols):
    """tumour 15-char id -> normal 15-char id of the same patient (first sorted of each)."""
    tum, nor = split_samples(B_cols)
    first = {}
    for s in sorted(nor):
        first.setdefault(patient(s), s)
    return {t: first[patient(t)] for t in sorted(tum) if patient(t) in first}


def paired_diff(M: pd.Series, pairs: dict):
    t = np.array([M.get(a, np.nan) for a in pairs]); n = np.array([M.get(b, np.nan) for b in pairs.values()])
    d = t - n
    return d[np.isfinite(d)]


def pool_diff(per_project: dict):
    est = [(v.mean(), v.std(ddof=1) / np.sqrt(len(v))) for v in per_project.values() if len(v) >= 3]
    if len(est) < 2:
        return None
    e, s = map(np.array, zip(*est))
    return random_effects(e, s)


def p_one(r, sign):
    t = r["pooled"] / r["se_hksj"]
    return float(stats.t.cdf(t, r["k"] - 1) if sign < 0 else stats.t.sf(t, r["k"] - 1))


def stage_score():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    ann = annotation()
    targets = PRIMARY + DESCRIPTIVE
    sets = pd.read_csv(A.A221 / "random_sets.csv")
    comp = pd.read_csv(OUT / "power" / "companions.csv")
    need = set(A.GENES) | {a for g in A.GENES for a in ALIAS.get(g, [g])} | set(sets.gene)   # as A428: hits the GISTIC cache
    Ps = {p: A.Proj(p, rng) for p in PROJECTS}
    cnd = A.read_gistic(need, [s for p in PROJECTS for s in Ps[p].sample])
    comp_pool = pd.read_csv(OUT / "power" / "companion_pool.csv")
    # ---- per project: methylation of clock targets, companions
    TM = {}      # target -> project -> dict(meth series, pairs)
    CP = {}      # project -> companion promoter M (gene x sample)
    off = 0
    per_proj, slopes, a_fit, probe_rows, pair_meth = [], [], [], [], []
    nor_score = {g: [] for g in targets}
    for p in PROJECTS:
        P = Ps[p]; n_all = len(P.pt)
        cnall = {g: v[off:off + n_all] for g, v in cnd.items()}; off += n_all
        keep_cn = np.asarray(np.any([~np.isnan(cnall[g]) for g in ("PER1", "TP53", "ACTB", "MYC") if g in cnall], axis=0))
        B, pr = clock_matrix(p, ann, targets)
        Mt = promoter_matrix(B, ann, set(pr.gene))
        pairs = pair_table(Mt.columns)
        tum, nor = split_samples(Mt.columns)
        for g in targets:
            M = Mt.loc[g]
            d = paired_diff(M, pairs); ok_d = len(d) >= 3
            per_proj.append(dict(project=p, gene=g, n_pairs=len(d), mean_diff=d.mean() if ok_d else np.nan, sd=d.std(ddof=1) if ok_d else np.nan,
                                 se=d.std(ddof=1) / np.sqrt(len(d)) if ok_d else np.nan, normal_M=M[nor].mean() if len(nor) else np.nan,
                                 tumour_M=M[tum].mean()))
            if len(nor) >= MIN_NORMALS:      # same projects as the companion normal score
                nor_score[g].append(M[nor].mean())
        Bc = load_cache(p); Mc = promoter_matrix(Bc, ann[~ann.probe.isin(set(pr.probe))], set(comp[comp.target.isin(targets)].companion))
        CP[p] = (Mc, pairs)
        # H434.2a: tumours with expression and methylation, expression on promoter methylation
        j = list(A.GENES).index("PER1")
        ex = pd.Series(P.tum[:, P.clock[j]], index=[s[:15] for s in np.array(np.load(A.CACHE221 / f"{p}.npz")["tum_sample"])])
        ex = ex[~ex.index.duplicated()]
        both = ex.index.intersection(tum)
        x, y = Mt.loc["PER1", both].to_numpy(), ex[both].to_numpy()
        m = np.isfinite(x) & np.isfinite(y)
        if m.sum() >= 10:
            r = stats.linregress(x[m], y[m]); slopes.append(dict(project=p, gene="PER1", n=int(m.sum()), slope=r.slope, se=r.stderr,
                                                               spearman=stats.spearmanr(x[m], y[m])[0]))
        # H434.2b: A428 pairs with a methylation pair; PER1 adjusted deficit without / with the methylation difference
        ok = []
        m1 = Mt.loc["PER1"]
        for s_ in P.sample:
            nm = pairs.get(s_)
            ok.append(nm is not None and np.isfinite(m1.get(s_, np.nan)) and np.isfinite(m1.get(nm, np.nan)))
        ok = np.array(ok) & keep_cn
        dm = np.array([m1[s_] - m1[pairs[s_]] if o else np.nan for s_, o in zip(P.sample, ok)])
        cn = cnall.get(A.lookup(cnd, "PER1") or "")
        cnk = None if cn is None else cn[ok]
        y2, di = P.delta[ok][:, P.clock[j]], P.dieg[ok]
        f0 = A.fit(y2, di, cnk) if ok.sum() >= 8 else None
        f1 = A.fit(y2, di, cnk, extra=dm[ok]) if ok.sum() >= 8 else None
        if f0 and f1:
            a_fit.append(dict(project=p, n=int(ok.sum()), a0=f0["a"], se0=f0["se_a"], a1=f1["a"], se1=f1["se_a"],
                              mean_dmeth=np.nanmean(dm[ok])))
        # probe-level PER1 profile (paired mean beta difference per probe)
        pp = gene_probes(ann, "PER1").query("not masked_zhou").drop_duplicates("probe")
        for r_ in pp.itertuples():
            if r_.probe in B.index:
                b = B.loc[r_.probe]
                dd = np.array([b.get(a, np.nan) - b.get(c, np.nan) for a, c in pairs.items()])
                probe_rows.append(dict(project=p, probe=r_.probe, pos_hg19=r_.pos_hg19, group=r_.group, n=int(np.isfinite(dd).sum()),
                                       mean_dbeta=np.nanmean(dd), mean_beta_normal=np.nanmean([b.get(c, np.nan) for c in pairs.values()])))
        say(p, "done", f"{(time.time() - t0) / 60:.1f} min")
    pp_ = pd.DataFrame(per_proj); pp_.to_csv(OUT / "per_project.csv", index=False)
    pd.DataFrame(probe_rows).to_csv(OUT / "per1_probe_level.csv", index=False)
    pd.DataFrame(slopes).to_csv(OUT / "slopes_per1_by_project.csv", index=False)
    pd.DataFrame(a_fit).to_csv(OUT / "a_per1_by_project.csv", index=False)
    # ---- pooled
    tests = []
    pooled = {}
    for g in targets:
        d = pp_[pp_.gene == g]
        d = d[d.se.notna()]
        r = random_effects(d.mean_diff.to_numpy(), d.se.to_numpy())
        pooled[g] = r
    # companions: decile of the target (mean over projects of normal M, ranked into the pool deciles)
    def decile_of(v):
        return int((comp_pool.normal_M < v).sum() * 10 // len(comp_pool)) + 1
    comp_rows = []
    for g in targets:
        dec = min(decile_of(np.nanmean(nor_score[g])), 10)
        names = comp[(comp.target == g) & (comp.decile == dec)].companion.tolist()
        for c in names:
            per = {}
            for p in PROJECTS:
                Mc, pairs = CP[p]
                if c in Mc.index:
                    per[p] = paired_diff(Mc.loc[c], pairs)
            r = pool_diff(per) if len(per) >= MIN_PROJ else None
            comp_rows.append(dict(target=g, decile=dec, companion=c, pooled=np.nan if r is None else r["pooled"]))
    cdf = pd.DataFrame(comp_rows); cdf.to_csv(OUT / "companions_pooled.csv", index=False)
    for g in targets:
        r = pooled[g]; c = cdf[cdf.target == g].pooled.dropna()
        tests.append(dict(hypothesis="H434.1" if g in PRIMARY else "desc", gene=g, pooled_diff=r["pooled"], ci_lo=r["ci_lo"], ci_hi=r["ci_hi"],
                          k=r["k"], p_greater_hksj=p_one(r, +1), tau=r["tau"], I2=r["I2"],
                          comp_q95=c.quantile(0.95), comp_median=c.median(), n_comp=len(c),
                          comp_p_ge=(1 + (c >= r["pooled"]).sum()) / (1 + len(c)), n_projects_diff_positive=int((pp_[pp_.gene == g].mean_diff > 0).sum()),
                          n_projects_diff=int(pp_[pp_.gene == g].mean_diff.notna().sum()), n_pairs_total=int(pp_[pp_.gene == g].n_pairs.sum()),
                          comp_decile=int(cdf[cdf.target == g].decile.iloc[0])))
    sl = pd.DataFrame(slopes); rs = random_effects(sl.slope.to_numpy(), sl.se.to_numpy())
    af = pd.DataFrame(a_fit); r0 = random_effects(af.a0.to_numpy(), af.se0.to_numpy()); r1 = random_effects(af.a1.to_numpy(), af.se1.to_numpy())
    share = 1 - r1["pooled"] / r0["pooled"]
    boots = []
    for _ in range(1000):
        idx = rng.integers(len(af), size=len(af)); b = af.iloc[idx]
        try:
            boots.append(1 - random_effects(b.a1.to_numpy(), b.se1.to_numpy())["pooled"] / random_effects(b.a0.to_numpy(), b.se0.to_numpy())["pooled"])
        except Exception:
            pass
    tests.append(dict(hypothesis="H434.2a", gene="PER1", pooled_diff=rs["pooled"], ci_lo=rs["ci_lo"], ci_hi=rs["ci_hi"], k=rs["k"],
                      p_greater_hksj=p_one(rs, -1), tau=rs["tau"], I2=rs["I2"]))
    tests.append(dict(hypothesis="H434.2b", gene="PER1", pooled_diff=r1["pooled"], ci_lo=r1["ci_lo"], ci_hi=r1["ci_hi"], k=r1["k"],
                      share_shrink=share, share_ci_lo=np.nanpercentile(boots, 2.5), share_ci_hi=np.nanpercentile(boots, 97.5),
                      a_without_meth=r0["pooled"], n_pairs=int(af.n.sum())))
    T = pd.DataFrame(tests)
    prim = T.hypothesis.isin(["H434.1", "H434.2a"])
    T.loc[prim, "p_holm"] = holm(T.loc[prim, "p_greater_hksj"].to_numpy())
    h1 = (T.hypothesis == "H434.1").to_numpy(); h2 = (T.hypothesis == "H434.2a").to_numpy()
    holds = np.full(len(T), "", dtype=object)
    holds[h1] = ((T.pooled_diff > 0) & (T.p_holm < 0.05) & (T.pooled_diff > T.comp_q95)).to_numpy()[h1]
    holds[h2] = ((T.pooled_diff < 0) & (T.p_holm < 0.05)).to_numpy()[h2]
    T["holds"] = holds
    T.to_csv(OUT / "tests.csv", index=False)
    say("score done", f"{(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    {"power": stage_power, "score": stage_score}[args.stage]()
