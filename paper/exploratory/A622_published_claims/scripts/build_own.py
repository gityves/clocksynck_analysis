"""A622, step 3: bundles of the public series that published claims rest on (own_data.csv). Parsing and checks only: no contrast, no correlation is computed.

    python build_own.py <key> [<key> ...] | all      # $SCCC_DATA/outputs_bundles/c622_<tissue>_<gse>/ (format of A582's bundle.py)"""
from __future__ import annotations

import gzip
import struct
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "A582_disease_outputs/scripts"))
import build_common as BC  # noqa: E402
import build_tx_clockfix  # noqa: E402, F401  (keeps clock genes that share a probe)
import bundle as B  # noqa: E402

BUILD = {}


def reg(f):
    BUILD[f.__name__] = f
    return f


def arr(name, acc, plat=None, table=True):
    d = B.series_matrix(name, acc)
    m, x = d[plat] if plat else next(iter(d.values()))
    return (m, B.array_matrix(name, m.platform_id.iloc[0], x)) if table else (m, x)


def done(name, acc, expr, m, *, kind="log2", cls, title, tissue, notes=""):
    m = m[m.arm.isin(["case", "control"])].copy()
    m["tissue"], m["timepoint"] = tissue, ""
    if m.person.duplicated().any():
        raise ValueError("one sample per person")
    B.save(name, expr, m, acc=acc, disease_class=cls, title=title, kind=kind, notes=notes)


pick = lambda s, case, control: s.map(lambda v: "case" if v in case else "control" if v in control else "")          # noqa: E731


@reg
def colon_gse53306():
    n = "c622_colon_gse53306"
    m, x = arr(n, "GSE53306")
    m["arm"], m["condition"], m["person"] = pick(m["disease state"], ["ulcerative colitis active"], ["healthy control"]), m["disease state"], m.title
    done(n, "GSE53306", x, m, cls="ulcerative colitis", title="colon, active ulcerative colitis against people without bowel disease (claim 37762536)", tissue="colon", notes="quiet stage of the same patients left out")


@reg
def muscle_gse182120():
    n = "c622_muscle_gse182120"
    m, x = arr(n, "GSE182120")
    m["arm"], m["condition"], m["person"], m["batch"], m["sex"] = pick(m.disease, ["T2D"], ["NGT"]), m.disease, m.title, m.lab, "male"
    done(n, "GSE182120", x, m, cls="type 2 diabetes", title="thigh muscle, type 2 diabetes against normal glucose, fasting biopsies (claim 34669477)", tissue="skeletal muscle", notes="batch: laboratory")


def chp(path) -> pd.Series:
    """Gene-level signals of an Affymetrix CHP file (Command Console format, big endian; one data set: name, signal, detection)."""
    b = gzip.decompress(Path(path).read_bytes())
    pos = 0

    def num(f):
        nonlocal pos
        v = struct.unpack_from(">" + f, b, pos)[0]
        pos += struct.calcsize(f)
        return v

    def text(wide=True):
        nonlocal pos
        k = num("i") * (2 if wide else 1)
        v = b[pos:pos + k]
        pos += k
        return v.decode("utf-16-be") if wide else v

    if (num("B"), num("B")) != (59, 1):
        raise ValueError("not a Command Console file")
    num("i")
    pos = num("I")                                                             # first group
    num("I")
    pos = num("I")                                                             # its first set
    data, _, name = num("I"), num("I"), text()
    for _ in range(num("i")):
        text(), text(False), text()
    cols = [(text(), num("b"), num("i")) for _ in range(num("I"))]
    rows = num("I")
    if name != "QuantificationDetection" or [c[0] for c in cols] != ["ProbeSetName", "Quantification", "Detection"]:
        raise ValueError(f"unexpected data set {name}: {cols}")
    w = cols[0][2]
    T = np.frombuffer(b, np.dtype([("k", ">i4"), ("id", f"S{w - 4}"), ("signal", ">f4"), ("detection", ">f4")]), rows, data)
    T = T[np.char.startswith(T["id"], b"TC")]                                  # transcript clusters = genes; the other rows are exons and junctions
    return pd.Series(T["signal"].astype(np.float32), index=np.char.decode(T["id"], "ascii"))


@reg
def fat_gse249298():
    n = "c622_fat_gse249298"
    m, _ = arr(n, "GSE249298", table=False)
    kind = m.title.str.replace(r"\s*\d+$", "", regex=True)
    m["arm"], m["condition"], m["person"] = pick(kind, ["over weight type 2 diabetes"], ["normal weight", "over weight"]), kind, m.title
    m = m[m.arm != ""]
    X = {}
    for s in m.index:
        url = m.supplementary_file[s].replace("ftp://", "https://").replace(".CEL.gz", ".sst-rma-combined-dabg.chp.gz")
        X[s] = chp(B.fetch(n, url))
    x = pd.DataFrame(X)
    a = pd.read_csv(annotation(n), comment="#", dtype=str, usecols=["transcript_cluster_id", "gene_assignment"]).drop_duplicates("transcript_cluster_id").set_index("transcript_cluster_id").gene_assignment
    sym = a.fillna("").map(symbol)
    print(f"  {len(x)} genes measured, {x.index.isin(sym.index).sum()} annotated; missing values {int(x.isna().sum().sum())}")
    x = x[x.index.isin(sym.index[sym != ""])].T
    x.columns = B._symbols(sym.reindex(x.columns))
    done(n, "GSE249298", B._collapse(x, "max"), m, cls="type 2 diabetes", title="subcutaneous fat, type 2 diabetes against no diabetes, 7:00 to 8:00 (claim 40057615)", tissue="subcutaneous fat",
         notes="authors' SST-RMA signals of genes; people with pre-diabetes left out")


def symbol(v: str) -> str:
    """Affymetrix gene assignment "accession // SYMBOL // title // ..." /// ...: a clock gene if there is one, else the first symbol."""
    s = [p.split(" // ")[1].strip() for p in v.split(" /// ") if p.count(" // ") >= 1]
    return next((g for g in s if B.canonical(g) in set(B.CLOCK_GENES)), s[0] if s else "")


def annotation(n) -> Path:
    """The array's annotation inside the series' archive: read from the start of the archive only (it is its first file)."""
    out = B.raw(n) / "GPL24539_Clariom_D_Human.na36.hg38.probeset.csv.gz"
    if out.exists():
        return out
    import subprocess
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE249nnn/GSE249298/suppl/GSE249298_RAW.tar"
    head = subprocess.run(["curl", "-fsSL", "--max-time", "900", "-r", f"0-{79974396 + 4096}", url], capture_output=True, check=True).stdout
    name, size = head[:100].rstrip(b"\0").decode(), int(head[124:135].rstrip(b"\0 "), 8)
    if name != out.name:
        raise ValueError(f"first file of the archive is {name}")
    out.write_bytes(head[512:512 + size])
    BC.record_local(n, out, url + " (first file of the archive)")
    return out


@reg
def brain_gse131617():
    n = "c622_brain_gse131617"
    m, x = arr(n, "GSE131617", "GPL5175")
    m = m[m["tissue region"].str.startswith("Frontal")].copy()
    m["arm"], m["condition"], m["person"] = pick(m["braak nft stage"], ["V-VI"], ["0", "I-II"]), "Braak " + m["braak nft stage"], m["subject id"]
    done(n, "GSE131617", x, m, cls="Alzheimer's disease", title="frontal cortex, Braak V-VI against 0-II (claim 40799385)", tissue="frontal cortex", notes="age not deposited")


@reg
def brain_gse138260():
    n = "c622_brain_gse138260"
    m, x = arr(n, "GSE138260", table=False)
    s = B.platform_symbols(n, "GPL27556")
    x = B.array_matrix(n, "GPL27556", x[x.index.isin(s.index[s != ""])])       # 0.9 million probes, 30,000 with a symbol
    m["arm"], m["condition"], m["person"], m["sex"] = pick(m["disease state"], ["AD"], ["Control"]), m["disease state"], m.title, m.gender.map({"w": "female", "m": "male"})
    done(n, "GSE138260", x, m, cls="Alzheimer's disease", title="brain, Alzheimer's disease against no neurological illness (claim 41588460)", tissue="brain")


@reg
def brain_gse29378():
    n = "c622_brain_gse29378"
    m, x = arr(n, "GSE29378")
    m = m[m.regioninhippocampus == "CA1"].copy()
    m["condition"] = m.title.str.split(" - ").str[0]
    m["arm"], m["person"], m["age"], m["sex"], m["batch"] = pick(m.condition, ["AD"], ["Control"]), m.subjectnumber, m["age(years)"], m.gender, m.brainbank
    done(n, "GSE29378", x, m, cls="Alzheimer's disease", title="hippocampus CA1, Alzheimer's disease against no dementia (claim 41588460)", tissue="hippocampus CA1", notes="batch: brain bank")


@reg
def placenta_gse174415():
    n = "c622_placenta_gse174415"
    m, _ = arr(n, "GSE174415", table=False)
    m["arm"], m["condition"], m["person"], m["sex"] = pick(m["gestation age"], ["30 weeks"], ["39 weeks"]), m["gestation age"], m.title, m["placenta sex"]
    done(n, "GSE174415", B.ncbi_counts(n, "GSE174415"), m, kind="counts", cls="spontaneous preterm birth", title="placenta, spontaneous preterm birth against term (claim 36712876)", tissue="placenta", notes="sex: of the placenta")


@reg
def muscle_gse6011():
    n = "c622_muscle_gse6011"
    m, x = arr(n, "GSE6011")
    m["condition"] = np.where(m.source_name_ch1.str.contains("DMD"), "DMD", "control")
    m["arm"], m["person"], m["age"] = pick(m.condition, ["DMD"], ["control"]), m.title, pd.to_numeric(m.age.str.extract(r"(\d+)")[0]) / 12
    done(n, "GSE6011", x, m, cls="Duchenne muscular dystrophy", title="thigh muscle, Duchenne in the first years of life against children without muscle disease (claim 35917173)", tissue="skeletal muscle")


@reg
def brain_gse48350():
    """Deposited as ratios to the median of each gene: logged here; probe of a gene and its level from other cortex data of the same platform."""
    n = "c622_brain_gse48350"
    m, x = arr(n, "GSE48350", table=False)
    other = arr("c622_brain_gse5281", "GSE5281", table=False)[1].mean(axis=1)
    s = B.platform_symbols(n, "GPL570").reindex(x.index).fillna("")
    first = other.reindex(x.index).sort_values(ascending=False, kind="stable").index
    keep = pd.Series(B._symbols(s[first]), index=first)
    keep = keep[(keep != "") & ~keep.duplicated()]
    x = np.log2(x.loc[keep.index].astype(float).clip(lower=.01)).T.set_axis(keep.to_numpy(), axis=1).astype(np.float32)
    m = m[m["brain region"].str.replace("-", "").str.lower() == "postcentral gyrus"].copy()
    m["age"], m["sex"], m["condition"] = pd.to_numeric(m["age (yrs)"]), m.gender.str.lower(), np.where(m.title.str.contains("_AD_"), "AD", "no dementia")
    m = m[(m.condition == "AD") | (m.age >= 60)]
    m["arm"], m["person"] = pick(m.condition, ["AD"], ["no dementia"]), np.where(m.condition == "AD", m.title.str.extract(r"(AD_\d+)")[0], m.individual)
    done(n, "GSE48350", x, m, cls="Alzheimer's disease", title="postcentral gyrus, Alzheimer's disease against no dementia, 60 years or older (claims 40799385, 41588460, 42483877)", tissue="postcentral gyrus", notes="patients added and scanned later than all controls; ratios to the median of each gene")
    (B.ROOT / n / "level.csv").write_bytes((B.ROOT / "brain_pfc_gse33000/level.csv").read_bytes())


@reg
def brain_gse5281():
    n = "c622_brain_gse5281"
    m, x = arr(n, "GSE5281")
    m = m[m["organ region"].str.contains("Visual Cortex", case=False)].copy()
    m["condition"], m["person"] = m["disease state"], m.title
    m["arm"], m["age"] = pick(m.condition, ["Alzheimer's Disease"], ["normal"]), pd.to_numeric(m.age.str.extract(r"(\d+)")[0])
    done(n, "GSE5281", x, m, cls="Alzheimer's disease", title="primary visual cortex, captured neurons, Alzheimer's disease against no dementia (claims 41588460, 42483877)", tissue="visual cortex", notes="patients: 10 ng of RNA, controls: 10 ug")


@reg
def muscle_gse120642():
    n = "c622_muscle_gse120642"
    m, _ = arr(n, "GSE120642", table=False)
    m["arm"], m["condition"], m["person"] = pick(m.diagnosis, ["Critical limb ischemia"], ["Healthy Adult"]), m.diagnosis, m.title
    done(n, "GSE120642", B.ncbi_counts(n, "GSE120642"), m, kind="counts", cls="critical limb ischaemia", title="calf muscle, critical limb ischaemia (amputation) against healthy adults (needle biopsy) (claim 39633575)", tissue="skeletal muscle")


@reg
def synovium_gse55235():
    n = "c622_synovium_gse55235"
    m, x = arr(n, "GSE55235")
    m["condition"] = m.title.str.extract(r"\((ND|OA|RA)_")[0]
    m["arm"], m["person"] = pick(m.condition, ["RA"], ["ND"]), m.title
    done(n, "GSE55235", x, m, cls="rheumatoid arthritis", title="synovium, rheumatoid arthritis against healthy joints (death or injury) (claim 42147794)", tissue="synovium")


@reg
def muscle_gse3307():
    n = "c622_muscle_gse3307"
    d = B.series_matrix(n, "GSE3307")
    parts = []
    for gpl, letter in (("GPL96", "UA"), ("GPL97", "UB")):
        m, x = d[gpl]
        m = m[m.title.str.contains(r"-(?:DMD|NHM)-")]
        e = B.array_matrix(n, gpl, x[m.index])
        e.index = m.title.str.replace(letter + "-", "U-").str.upper().reindex(e.index)
        parts.append(e)
    a, b = parts
    both = a.index.intersection(b.index)
    x = pd.concat([a.loc[both], b.loc[both, [g for g in b.columns if g not in a.columns]]], axis=1)
    m = pd.DataFrame(index=both)
    m["person"], m["condition"] = m.index, np.where(m.index.str.contains("DMD"), "DMD", "healthy")
    m["arm"], m["title"] = pick(m.condition, ["DMD"], ["healthy"]), m.index
    done(n, "GSE3307", x, m, cls="Duchenne muscular dystrophy", title="thigh muscle, Duchenne against healthy volunteers, U133A and B joined (claim 35917173)", tissue="skeletal muscle", notes="genes on both chips: chip A")


@reg
def tendon_emtab11937():
    """Day and night: five healthy men biopsied twice, nine patients once. Counts per gene as deposited (one file per biopsy)."""
    n, X, M = "c622_tendon_emtab11937", {}, []
    for acc, arm in (("E-MTAB-11937", "control"), ("E-MTAB-11938", "case")):
        base = f"https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/{acc[-3:]}/{acc}/Files/"
        s = pd.read_csv(B.fetch(n, f"{base}{acc}.sdrf.txt"), sep="\t", dtype=str)
        for r in s.drop_duplicates("Source Name").to_dict("records"):
            f = r[next(c for c in s.columns if c.startswith("Derived Array Data File"))]
            x = pd.read_csv(B.fetch(n, base + f), index_col=0, sep=";", encoding="utf-8-sig")
            X[r["Source Name"]] = x
            M.append(dict(sample=r["Source Name"], person=r["Characteristics[individual]"], arm=arm, condition=r["Characteristics[disease]"], hour_group=r["Characteristics[type]"].lower(), zt=r.get("Characteristics[ZT time]"),
                          sex=r["Characteristics[sex]"], batch=r["Comment[LIBRARY_SELECTION]"], age=""))
    print("  genes per file", {len(v) for v in X.values()}, "missing", sum(int(v.isna().sum().sum()) for v in X.values()))
    m = pd.DataFrame(M).set_index("sample", drop=False)
    x = pd.DataFrame({k: v.iloc[:, 0] for k, v in X.items()}).fillna(0).T
    x.columns = x.columns.astype(str).str.split(".").str[0]
    x = BC.to_symbols(x.astype(np.float32), n) if x.columns.str.startswith("ENSG").mean() > .5 else B._collapse(x.set_axis(B._symbols(x.columns), axis=1).astype(np.float32), "sum")
    m["tissue"], m["timepoint"] = "patellar tendon", ""
    print(m.groupby(["arm", "hour_group", "batch"]).person.nunique().to_string())
    B.save(n, x, m.drop(columns="sample"), acc="E-MTAB-11937, E-MTAB-11938", disease_class="chronic tendinopathy", title="patellar tendon by day and by night, healthy men (twice) and patients (once) (claim 36810732)", kind="counts", notes="counts of day-night differences only (H622.6); batch: library type")


if __name__ == "__main__":
    for k in (BUILD if sys.argv[1:] == ["all"] else sys.argv[1:]):
        print("==", k, flush=True)
        BUILD[k]()
