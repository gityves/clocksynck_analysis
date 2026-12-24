"""Bundle: trans-iliac bone biopsies of 84 postmenopausal women across the range of bone mineral density (E-MEXP-1618, Affymetrix U133 Plus 2)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "bone_bmd_emexp1618"
U = "https://ftp.ebi.ac.uk/biostudies/fire/E-MEXP-/618/E-MEXP-1618/Files/"
d = pd.read_csv(B.fetch(n, U + "E-MEXP-1618.sdrf.txt"), sep="\t")
x = pd.read_csv(B.fetch(n, U + "Normarrayexpressdata.txt.magetab"), sep="\t", skiprows=[1], index_col=0)
x.columns = x.columns.str.replace(r"\s+Software.*$", "", regex=True)
x = x.loc[:, ~x.columns.duplicated()]
g = lambda c: pd.to_numeric(d[c], errors="coerce")
tmin = pd.concat([g("Characteristics [Total Hip T-score]"), g("Characteristics [Average neck T-score]"), g("Characteristics [Average spine T-score]")], axis=1).min(axis=1)
meta = pd.DataFrame(index=d["Array Data File"].values)
meta["person"] = d["Source Name"].str.replace(r"\s+", "_", regex=True).values
meta["tissue"] = "iliac bone biopsy"
meta["arm"] = np.where(tmin <= -2.5, "case", np.where(tmin >= -1, "control", None))
meta["condition"] = np.where(tmin <= -2.5, "osteoporosis (T <= -2.5)", np.where(tmin >= -1, "normal BMD (T >= -1)", "osteopenia (-2.5 < T < -1)"))
meta["severity"] = -tmin.values                      # higher = lower BMD
meta["age"] = pd.to_numeric(d["Characteristics [Age]"].str.extract(r"(\d+)")[0], errors="coerce").values
meta["sex"] = d["Characteristics [Sex]"].values
meta["batch"] = d["Comment [ArrayExpress FTP file]"].str.extract(r"raw\.(\d)")[0].values
for c in ("Characteristics [Total Hip (g/cm2)]", "Characteristics [L2-L4 (g/cm2)]", "Characteristics [Mean neck (g/cm2)]", "Characteristics [Total body (g/cm2)]"):
    meta[c.split("[")[1].rstrip("]")] = g(c).values
meta["min_t_score"] = tmin.values
e = B.array_matrix(n, "GPL570", x)
B.save(n, e, meta, acc="E-MEXP-1618", disease_class="bone", kind="log2",
       title="Iliac bone biopsies of 84 postmenopausal women across bone mineral density",
       notes="Authors' normalised matrix (ArrayExpress derived file, linear, logged once). Arm is derived here from DXA T-scores (hip, neck, spine; minimum): case <= -2.5 "
             "(osteoporosis), control >= -1, osteopenia arm NaN; severity = -minimum T-score (graded, all 84 women). Fractures in 38 %; no healthy-volunteer collection: all "
             "women are one consecutive series (one collection). batch = raw-file bundle number (1-3, arbitrary file split, probably not a batch). Women only, ages 50-85. "
             "No clock time of sampling.")
