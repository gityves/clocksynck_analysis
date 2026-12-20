"""A536: match literature culture-rhythm labels to A529 models and CCLE recount3 runs. Labels and names only; no expression is read."""
import re
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[0] / "output"
ROOT = HERE.parents[3]
MODELS = ROOT / "paper/exploratory/A529_cell_lines/output/units/models.csv"
QC = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/recount3_a532/qc.csv")
SOLID = ["Lung", "CNS/Brain", "Skin", "Bowel", "Esophagus/Stomach", "Ovary/Fallopian Tube", "Breast", "Head and Neck", "Soft Tissue", "Pancreas", "Kidney",
         "Bone", "Biliary Tract", "Uterus", "Peripheral Nervous System", "Bladder/Urinary Tract", "Liver", "Pleura", "Cervix"]  # as scripts/a529.py


def norm(s):
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())


lab = pd.read_csv(OUT / "line_labels.csv")
mod = pd.read_csv(MODELS)
# model keys: full name, and name before ", clone" / before " (" ; tissue suffix variants such as "A375 SKIN CJ2" are not guessed
keys = {}
for r in mod.itertuples():
    for k in {norm(r.CellLineName), norm(re.split(r",| \(", r.CellLineName)[0])}:
        keys.setdefault(k, set()).add(r.ModelID)
qc = pd.read_csv(QC, usecols=["source", "label"])
has_run = set(qc.loc[qc.source == "ccle", "label"])

info = mod.set_index("ModelID")
ALIAS = {"HEP3B": "HEP3B217"}  # DepMap name "Hep 3B2.1-7"
lab["key"] = lab.line_name.map(norm).replace(ALIAS)
def mid(k):
    s = keys.get(k, set())
    return ";".join(sorted(s))
lab["ModelID"] = lab.key.map(mid)
lab["lineage"] = lab.ModelID.map(lambda m: info.OncotreeLineage.get(m.split(";")[0], "") if m else "")
lab["in_A529_solid"] = lab.lineage.isin(SOLID)
lab["has_recount3_run"] = lab.ModelID.map(lambda m: any(x in has_run for x in m.split(";")) if m else False)
lab.drop(columns="key").to_csv(OUT / "line_labels_matched.csv", index=False)

# consensus per line: all sources agree -> label, otherwise 'conflict'
lines = lab.groupby("key").agg(line_name=("line_name", "first"), labels=("label", lambda s: sorted(set(s))), ModelID=("ModelID", "first"),
                               lineage=("lineage", "first"), in_A529_solid=("in_A529_solid", "first"), has_recount3_run=("has_recount3_run", "first"),
                               n_rows=("label", "size")).reset_index(drop=True)
lines["consensus"] = lines.labels.map(lambda l: l[0] if len(l) == 1 else "conflict")
lines["in_CCLE_models"] = lines.ModelID != ""
lines["labels"] = lines.labels.map("|".join)
lines.to_csv(OUT / "lines_consensus.csv", index=False)

def count(df, scope):
    t = df.groupby("consensus").size().reindex(["rhythmic", "weak_or_damped", "arrhythmic", "conflict"], fill_value=0)
    return [dict(scope=scope, consensus=k, n_lines=int(v)) for k, v in t.items()]
rows = count(lines, "all labelled lines") + count(lines[lines.in_CCLE_models], "in A529 models.csv") + count(lines[lines.in_A529_solid], "in A529 solid lineages") \
    + count(lines[lines.has_recount3_run], "with recount3 CCLE run")
# restrict: A529 solid AND recount3 run
rows += count(lines[lines.in_A529_solid & lines.has_recount3_run], "A529 solid and recount3 run")
for lin, g in lines[lines.in_CCLE_models].groupby("lineage"):
    rows += count(g, f"lineage: {lin} (in models.csv)")
S = pd.DataFrame(rows)
S = S[(S.n_lines > 0) | ~S.scope.str.startswith("lineage")]
S.to_csv(OUT / "summary.csv", index=False)
print(lines[["line_name", "consensus", "labels", "ModelID", "lineage", "in_A529_solid", "has_recount3_run"]].to_string())
print(S[~S.scope.str.startswith("lineage")].pivot(index="scope", columns="consensus", values="n_lines").to_string())
