"""A601 blind bundles: psoriasis trials with skin biopsies before and after treatment. Build only (no rhythm, no contrast).

Usage: python -I build_psoriasis_one.py <gse in lower case>     (one function per series, named b_<gse>)
Output: $SCCC_DATA/outputs_bundles/c601_<gse>/{expr.parquet, meta.csv, bundle.json, PROVENANCE.md, raw/}
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import bundle as B  # noqa: E402
import build_common as C  # noqa: E402
import build_tx_clockfix  # noqa: E402,F401  (keeps clock genes on multi-gene probes)

GTEX = "Skin - Not Sun Exposed (Suprapubic)"
COLS = ["sample", "person", "tissue", "timepoint", "week", "treatment", "response", "severity", "age", "sex", "batch"]
CLK = ["ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "TEF", "CIART", "BHLHE41"]


def name(acc):
    return "c601_" + acc.lower()


def tp(week):
    return "baseline" if week == 0 else f"week {week:g}"


def finish(acc, expr, meta, *, kind, title, notes, cls="psoriasis"):
    """Write the bundle and print the checks."""
    n = name(acc)
    meta = meta.copy()
    meta = meta[meta.index.isin(expr.index)]
    meta["sample"] = meta.index
    for c in COLS:
        if c not in meta:
            meta[c] = np.nan
    assert meta.tissue.isin(["skin lesional", "skin uninvolved", "skin healthy"]).all(), set(meta.tissue)
    assert not meta.duplicated(["person", "tissue", "timepoint"]).any(), "repeated person-tissue-visit"
    expr = expr.loc[meta.index].astype(np.float32)
    d = B.ROOT / n
    expr.to_parquet(d / "expr.parquet")
    meta[COLS].to_csv(d / "meta.csv", index=False)
    (d / "bundle.json").write_text(json.dumps(dict(name=n, acc=acc, kind=kind, title=title, cls=cls, gtex=GTEX, design="treatment", notes=notes), indent=1))
    log = json.loads((B.raw(n) / "downloads.json").read_text())
    (d / "PROVENANCE.md").write_text(f"# {n}: {title}\n\nOpen data, parsed only.\n\n" + "".join(
        f"- {k}: {v['url']} ({v['date']}, {v['bytes']} bytes), sha256 {v['sha256']}\n" for k, v in log.items()))
    report(n, kind)


def report(n, kind):
    d = B.ROOT / n
    x, m = pd.read_parquet(d / "expr.parquet"), pd.read_csv(d / "meta.csv")
    assert (m["sample"].astype(str) == x.index.astype(str)).all() and len(m) == len(x)
    have = [g for g in CLK if g in x.columns or (g == "ARNTL" and "BMAL1" in x.columns)]
    print(f"== {n}: {len(m)} samples, {x.shape[1]} genes, kind {kind}, clock genes {len(have)}/14, missing {sorted(set(CLK) - set(have))}")
    q = np.nanquantile(x.to_numpy(float).ravel()[::97], [0, .01, .5, .99, 1])
    print("  value quantiles 0/1/50/99/100%:", np.round(q, 2))
    l = m[m.tissue == "skin lesional"]
    b = set(l[l.week == 0].person)
    a = set(l[l.week > 0].person)
    both = b & a
    arm = m.drop_duplicates("person").set_index("person").treatment
    print("  persons lesional before and after:", len(both), arm.reindex(list(both)).value_counts().to_dict())
    for t in ["skin uninvolved", "skin healthy"]:
        u = m[m.tissue == t]
        print(f"  {t}: persons {u.person.nunique()}, baseline {u[u.week == 0].person.nunique()}, after {u[u.week > 0].person.nunique()}")
    print("  samples by tissue x visit:\n", m.groupby(["tissue", "timepoint"]).size().unstack(fill_value=0).to_string())
    print("  treatment per person (all visits):", m.groupby("person").treatment.nunique().max(), "max distinct")
    print("  response:", m.drop_duplicates("person").response.value_counts(dropna=False).to_dict())


def seed_array(acc, gpl):
    n = name(acc)
    (m, probes), = [v for v in B.series_matrix(n, acc).values()]
    return n, m, probes


def b_gse106992():
    acc, n = "GSE106992", name("GSE106992")
    (m, probes), = B.series_matrix(n, acc).values()
    ls = m["skin type"].str.startswith("LS")
    m["person"] = m["subject id"]
    m["tissue"] = np.where(ls, "skin lesional", "skin uninvolved")
    m["week"] = m.time.str.extract(r"(\d+)")[0].astype(float)
    m["timepoint"] = m.week.map(tp)
    m["treatment"] = m.treatment.str.lower().str.replace(r"\s*\d+\s*mg", "", regex=True).str.strip()
    m["response"] = m.pasi75resp.map({"Yes": "responder", "No": "non-responder"})
    expr = B.array_matrix(n, "GPL570", probes)
    finish(acc, expr, m, kind="log2", title="Psoriasis skin before and after ustekinumab or etanercept (GSE106992)",
           notes="Ustekinumab 90 mg or etanercept; lesional (LS) skin at week 0 and week 12, non-lesional (NL) skin at week 0 only. response = PASI75 at week 12 as given in GEO (pasi75resp), same value at every visit of a person. "
                 "Week-0 samples are the same patients as GSE30999 (known). Affymetrix HG-U133 Plus 2 (GPL570), log2 values as deposited. No severity, age, sex or batch in GEO.")


def b_gse171012():
    acc, n = "GSE171012", name("GSE171012")
    (m, _), = B.series_matrix(n, acc).values()
    m = m[m["cell type"] == "bulk"].copy()          # whole-tissue libraries only, not the sorted CD8 / Teff / Treg
    st = m["clinical status"]
    m["person"] = m["subject id"]
    m["tissue"] = np.where(st.eq("Healthy"), "skin healthy", "skin lesional")
    m["week"] = st.map({"Healthy": 0, "Psoriasis_PreTreatment": 0, "Psoriasis_SecukinumabTreatmentWeek2": 2,
                        "Psoriasis_SecukinumabTreatmentWeek4": 4, "Psoriasis_SecukinumabTreatmentWeek12": 12}).astype(float)
    m["timepoint"] = m.week.map(tp)
    m["treatment"] = np.where(st.eq("Healthy"), "none", "secukinumab")
    m["batch"] = m["sequencing batch"]
    expr = B.ncbi_counts(n, acc)
    finish(acc, expr, m, kind="counts", title="Psoriasis lesional skin before and during secukinumab, whole-tissue RNA-seq, with healthy skin (GSE171012)",
           notes="Only the 'bulk' libraries (whole skin biopsy); the sorted CD8, Teff and Treg libraries of the same series are left out. Secukinumab (dose not in GEO); lesional skin at baseline (PreTreatment) and weeks 2, 4, 12; "
                 "no uninvolved skin; healthy skin of separate persons (ids N*, one biopsy). No placebo arm. batch = sequencing batch. Counts = NCBI-generated raw counts (GRCh38.p13) summed per symbol. "
                 "Two bulk libraries (PSO13 week 0, PSO25 week 2) carry 'used for analysis = FALSE' in GEO; kept here. Samples missing from the NCBI count table are absent. No response, severity, age or sex in GEO.")


def b_gse212836():
    raise SystemExit("rejected: GEO gives no patient identifier (199 unique sample ids, BioSample has none either), so persons cannot be paired")


def b_gse178228():
    acc, n = "GSE178228", name("GSE178228")
    (m, probes), = B.series_matrix(n, acc).values()
    m["person"] = "P" + m.patient_id
    m["tissue"] = "skin lesional"
    m["week"] = m.time.str.extract(r"week (\d+)")[0].astype(float).fillna(0)
    m["timepoint"] = m.week.map(tp)
    m["treatment"] = "ixekizumab"
    m["severity"] = pd.to_numeric(m.pasi, errors="coerce")
    expr = B.array_matrix(n, "GPL17586", probes)
    finish(acc, expr, m, kind="log2", title="Plaque psoriasis skin before and during ixekizumab (IXORA-R, GSE178228)",
           notes="Ixekizumab 80 mg Q2W; 'psoriatic plaque skin samples' at baseline, weeks 1, 2 and 4 (lesional per the series design; the sample records only say 'skin'). severity = PASI at that visit. "
                 "No uninvolved or healthy skin, no placebo, no response label, age, sex or batch in GEO. Many persons lack some visits. Affymetrix HTA 2.0 (GPL17586), RMA log2 as deposited.")


def days(txt):
    """'Day 14' / 'Week 2' -> (week number, label); day 0 and week 0 = baseline."""
    k, v = txt.split()[0].lower(), float(txt.split()[-1])
    w = v / 7 if k == "day" else v
    return w, ("baseline" if v == 0 else f"{k} {v:g}")


def b_gse136757():
    acc, n = "GSE136757", name("GSE136757")
    (m, probes), = B.series_matrix(n, acc).values()
    m["person"] = m.subjid
    m["tissue"] = m.tissue.map({"lesional skin": "skin lesional", "non-lesional skin": "skin uninvolved"})
    m["time"] = m.time.str.replace(r"(Day)(\d+)", r"\1 \2", regex=True)
    wk = m.time.map(days)
    m["week"], m["timepoint"] = wk.str[0], wk.str[1]
    m["treatment"] = m.treatment.map({"PF.30": "pf-06700841 30 mg", "PF.100": "pf-06700841 100 mg", "Placebo": "placebo"})
    m["severity"] = pd.to_numeric(m.pasi_total, errors="coerce")
    m["age"] = pd.to_numeric(m.age, errors="coerce")
    m["batch"] = m["batch.date"]
    expr = B.array_matrix(n, "GPL570", probes)
    finish(acc, expr, m, kind="log2", title="Psoriasis skin before and during the TYK2/JAK1 inhibitor PF-06700841 or placebo (GSE136757)",
           notes="PF-06700841 (brepocitinib) 30 mg or 100 mg once daily, or placebo, 28 days; lesional skin at baseline, day 14, day 28; non-lesional skin at baseline only. severity = pasi_total at that visit as given in GEO "
                 "(check: not verified against the paper). batch = hybridisation date. GEO values are GCRMA with ComBat batch adjustment already applied (data_processing), so the batch column is informational. "
                 "Week = days / 7. Some persons lack visits. No response label in GEO. Affymetrix U133 Plus 2.")


def b_gse69967():
    acc, n = "GSE69967", name("GSE69967")
    (m, probes), = B.series_matrix(n, acc).values()
    m["person"] = "P" + m.patient
    m["tissue"] = m.tissue.map({"lesional": "skin lesional", "non-lesional": "skin uninvolved"})
    wk = m.time.map(days)
    m["week"], m["timepoint"] = wk.str[0], wk.str[1]
    m["treatment"] = m.treatment.str.lower()
    m["response"] = m.pasi75_w12.map({"R": "responder", "NR": "non-responder"})
    expr = B.array_matrix(n, "GPL570", probes)
    finish(acc, expr, m, kind="log2", title="Psoriasis skin before and during tofacitinib or placebo (GSE69967)",
           notes="Twelve patients randomised 3:1 to tofacitinib 10 mg twice daily (9) or placebo (3) for 12 weeks; lesional skin at baseline, day 1, day 3, weeks 1, 2, 4, 12; non-lesional skin at baseline only. "
                 "response = PASI75 at week 12 (pasi75_w12, R/NR as given in GEO; one patient NA), same at every visit. Only 3 placebo persons. Week = days / 7. Affymetrix U133 Plus 2, log2 as deposited.")


def b_gse197056():
    acc, n = "GSE197056", name("GSE197056")
    (m, _), = B.series_matrix(n, acc).values()
    f = m.title.str.extract(r"SubjectID (\d+), (NL|LS) skin, (BL|W16)")
    assert f.notna().all().all()
    m["person"], m["tissue"] = "S" + f[0], f[1].map({"LS": "skin lesional", "NL": "skin uninvolved"})
    m["week"] = f[2].map({"BL": 0.0, "W16": 16.0})
    m["timepoint"] = m.week.map(tp)
    m["treatment"] = m.treatment.str.lower()
    expr = B.ncbi_counts(n, acc)
    finish(acc, expr, m, kind="counts", title="Psoriasis skin before and after 16 weeks of secukinumab or guselkumab in ustekinumab-refractory patients (ARROW, GSE197056)",
           notes="Randomised open-label secukinumab 300 mg or guselkumab 100 mg, 16 weeks; patients with active plaques despite ustekinumab. Lesional and non-lesional skin at baseline and week 16 where present (see per-visit table). "
                 "No placebo arm. Counts = NCBI-generated raw counts (GRCh38.p13) summed per symbol. Person from the sample title (SubjectID). No response, severity, age, sex or batch in GEO.")


def b_gse137218():
    acc, n = "GSE137218", name("GSE137218")
    (m, probes), = B.series_matrix(n, acc).values()
    f = m.title.str.extract(r"patient(\d+) (nonlesional|lesional) skin day (\d+)")
    assert f.notna().all().all()
    m["person"], m["tissue"] = "P" + f[0], f[1].map({"lesional": "skin lesional", "nonlesional": "skin uninvolved"})
    d = f[2].astype(float)
    m["week"], m["timepoint"] = d / 7, d.map(lambda v: "baseline" if v == 0 else f"day {v:g}")
    m["treatment"] = "secukinumab"
    m["sex"] = m.gender
    expr = B.array_matrix(n, "GPL23126", probes)
    finish(acc, expr, m, kind="log2", title="Psoriasis skin before and during secukinumab (GSE137218)",
           notes="Secukinumab (dose not in GEO); lesional skin at baseline (day 0), 4, 14, 42, 84; non-lesional skin at day 0 only. No placebo, no healthy skin. Person from the sample title. sex from GEO. "
                 "Affymetrix Clariom S (GPL23126); the series matrix is treated as log2 as deposited (see quantiles). No response, severity or age in GEO.")


def b_gse11903():
    acc, n = "GSE11903", name("GSE11903")
    (m, probes), = B.series_matrix(n, acc).values()
    m = m[m.relation.eq("") | m.relation.str.startswith("Reanaly")].copy()
    m["person"] = "P" + m.patient
    m["tissue"] = m.condition.map({"lesional": "skin lesional", "non-lesional": "skin uninvolved"})
    w = m.time.str.extract(r"(\d+)")[0].astype(float)
    m["week"], m["timepoint"] = w, w.map(tp)
    m["treatment"] = "etanercept"
    m["response"] = m.group
    expr = B.array_matrix(n, "GPL571", probes)
    finish(acc, expr, m, kind="log2", title="Psoriasis skin before and during etanercept (GSE11903)",
           notes="Etanercept (dose not in GEO); lesional skin at baseline and weeks 1, 2, 4, 12, non-lesional skin at baseline. response = the series' own responder / non-responder group (definition not in the sample records), same at every visit. "
                 "Affymetrix U133A 2.0 (GPL571). GSE41663 re-analyses the same trial (not used). No placebo, severity, age or sex.")


def b_gse283313():
    acc, n = "GSE283313", name("GSE283313")
    (m, _), = B.series_matrix(n, acc).values()
    f = m.title.str.extract(r"Pt (\d+) W(\d+) (NL|L) (Placebo|Roflumilast)")
    assert f.notna().all().all()
    m["person"], m["tissue"] = "P" + f[0], f[2].map({"L": "skin lesional", "NL": "skin uninvolved"})
    m["week"] = f[1].astype(float)
    m["timepoint"] = m.week.map(tp)
    m["treatment"] = f[3].str.lower()
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283313/suppl/GSE283313_Rawcounts.xlsx"
    x = pd.read_excel(B.fetch(n, url), sheet_name="Sheet1").set_index("GeneID").drop(columns="Length")
    lib = m.description.str.extract(r"Library name: (\d+)")[0].astype(int)
    assert set(x.columns.astype(int)) == set(lib), "library numbers do not match the samples"
    x.columns = x.columns.astype(int)
    x = x[lib.values].T
    x.index = lib.index
    expr = C.ensembl_to_symbol(x.astype(np.float32))
    finish(acc, expr, m, kind="counts", title="Psoriasis skin before and during oral roflumilast or placebo (PSORRO, GSE283313)",
           notes="Roflumilast 500 ug QD or placebo, 1:1; lesional skin at baseline, week 4, week 12; non-lesional skin at baseline only. Counts = authors' raw count table (xlsx, GENCODE Ensembl ids, version stripped, summed per symbol); "
                 "libraries matched to GSM by 'Library name: N' in the sample description. Whether placebo persons cross over to roflumilast is not stated in GEO. No response, severity, age, sex or batch in GEO.")


if __name__ == "__main__":
    globals()["b_" + sys.argv[1].lower()]()
