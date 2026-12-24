"""A601 blind bundles (series 2): skin biopsies before and after treatment. Parsing only, no rhythm computed.

    /home/maxine/miniconda3/envs/sccc/bin/python -I build_skin_two.py <key> [dump]
`dump` downloads the series matrix and prints the sample table; without it the bundle is built.
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import bundle as B  # noqa: E402
import build_tx_clockfix  # noqa: E402,F401
from clocksync.genes import CLOCK_GENES  # noqa: E402

TISSUE = {"L": "skin lesional", "N": "skin uninvolved", "H": "skin healthy"}


def table(acc):
    """Sample table (index GSM) and the probe table of the first series matrix; platform id."""
    out = B.series_matrix("c601_" + acc.lower(), acc)
    return out


def save(acc, expr, m, *, cls, kind, title, notes):
    """Write the bundle in the A601 format. m: index = sample, columns person, tissue (L/N/H), week, treatment + optional."""
    name = "c601_" + acc.lower()
    m = m.copy()
    m["tissue"] = m.tissue.map(lambda t: TISSUE.get(t, t))
    m["timepoint"] = np.where(m.week == 0, "baseline", m.get("unit", "week") + " " + m.week.map(lambda w: f"{w:g}"))
    for c in ["response", "severity", "age", "sex", "batch"]:
        if c not in m:
            m[c] = np.nan
    m["person"] = m.person.astype(str)
    both = [s for s in m.index if s in expr.index]
    m = m.loc[both]
    m = m[~m.duplicated(["person", "tissue", "timepoint"])]   # technical repeats: keep the first
    expr = expr.loc[m.index].astype(np.float32)
    m.insert(0, "sample", m.index)
    d = B.ROOT / name
    expr.to_parquet(d / "expr.parquet")
    cols = ["sample", "person", "tissue", "timepoint", "week", "treatment", "response", "severity", "age", "sex", "batch"]
    m[cols].to_csv(d / "meta.csv", index=False)
    info = dict(name=name, acc=acc, kind=kind, title=title, cls=cls, gtex="Skin - Not Sun Exposed (Suprapubic)", design="treatment", notes=notes)
    (d / "bundle.json").write_text(json.dumps(info, indent=1))
    log = json.loads((d / "raw" / "downloads.json").read_text())
    (d / "PROVENANCE.md").write_text(f"# {name}: {title}\n\nOpen data, parsed only (A601_skin_treatment/scripts/build_skin_two.py).\n\n"
                                     + "".join(f"- {k}: {v['url']} ({v['date']}, {v['bytes']} bytes), sha256 {v['sha256']}\n" for k, v in log.items()))
    check(name, m, expr)


def check(name, m, x):
    d = B.ROOT / name
    here = [g for g in CLOCK_GENES if g in x.columns] + (["ARNTL"] if "ARNTL" not in x.columns and "BMAL1" in x.columns else [])
    miss = [g for g in CLOCK_GENES if g not in x.columns]
    q = np.nanquantile(x.to_numpy(float), [0, .01, .5, .99, 1]).round(2).tolist()
    print(f"{name}: {len(m)} samples = {x.shape[0]} expr rows, {x.shape[1]} genes, clock genes {len(CLOCK_GENES) - len(miss)}/{len(CLOCK_GENES)} missing {miss}; quantiles 0/1/50/99/100 {q}")
    L = m[m.tissue == "skin lesional"]
    base = set(L[L.week == 0].person)
    for t, g in L.groupby("treatment"):
        pb = set(g[g.week == 0].person)
        print(f"  arm {t}: persons lesion baseline {len(pb)}; lesion before and after: " +
              ", ".join(f"{w:g}: {len(pb & set(g[g.week == w].person))}" for w in sorted(set(g.week) - {0})) +
              f"; any after: {len(pb & set(g[g.week > 0].person))}")
    N = m[m.tissue == "skin uninvolved"]
    print("  uninvolved persons per week:", N.groupby("week").person.nunique().to_dict(), " healthy:", m[m.tissue == "skin healthy"].person.nunique())
    print("  samples per tissue/week:", m.groupby(["tissue", "week"]).size().to_dict())
    print("  person-tissue-visit duplicates left:", int(m.duplicated(["person", "tissue", "timepoint"]).sum()))
    print(" ", {k: v for k, v in pd.read_csv(d / "meta.csv").treatment.value_counts().items()})


def arrays(acc, key=None):
    out = table(acc)
    plats = list(out)
    return out, plats


def chars(m, *names):
    return [m[n] if n in m else None for n in names]


def dump(acc):
    out = table(acc)
    for p, (m, x) in out.items():
        print("PLATFORM", p, m.shape, x.shape)
        keep = [c for c in m.columns if c not in ("status", "submission_date", "last_update_date", "type", "channel_count", "molecule_ch1", "extract_protocol_ch1", "label_ch1", "label_protocol_ch1", "taxid_ch1", "hyb_protocol", "scan_protocol", "data_processing", "contact_name", "contact_email", "contact_institute", "contact_address", "contact_city", "contact_zip/postal_code", "contact_country", "supplementary_file", "data_row_count", "treatment_protocol_ch1", "growth_protocol_ch1", "organism_ch1", "contact_department", "contact_laboratory", "contact_state", "contact_phone", "contact_web_link")]
        pd.set_option("display.width", 250, "display.max_rows", 400, "display.max_colwidth", 70, "display.max_columns", 30)
        print(m[keep].drop(columns=[c for c in keep if m[c].nunique() == 1], errors="ignore").to_string())


BUILD = {}


def reg(f):
    BUILD[f.__name__.upper()] = f
    return f


def one(acc, gpl=None):
    """Sample table and symbol x array matrix (log2) of an array series."""
    out = table(acc)
    p = gpl or list(out)[0]
    m, probes = out[p]
    return m, B.array_matrix("c601_" + acc.lower(), p, probes)


def wk(s):
    """'day 1' / 'Week 12' / 'w4' / 'Baseline' -> number of weeks (days / 7)."""
    s = str(s).lower()
    if "base" in s or s in ("pre", "w0", "day1", "day 1", "0"):
        return 0.0
    v = float(re.search(r"[\d.]+", s).group())
    return v / 7 if "day" in s else v


@reg
def gse51440():
    m, x = one("GSE51440")
    d = pd.DataFrame(dict(person=m.subject, tissue=m.skin.map({"LS": "L", "NL": "N"}), week=m.visit.map(wk), treatment="guselkumab"), index=m.index)
    save("GSE51440", x, d, cls="psoriasis", kind="log2", title="Guselkumab in psoriasis (phase 1), skin before and after",
         notes="Guselkumab (first-in-human phase 1 trial; the trial had a placebo arm but GEO does not label arms, every person is labelled guselkumab: unsure). Affymetrix GPL13158, log2 as in the series matrix. Lesional at baseline, week 1 (9 persons) and week 12 (8); uninvolved skin at baseline only. 1005-150002 has no baseline lesional sample (only uninvolved) so is not paired. No severity, response, age, sex in GEO.")


@reg
def gse193128():
    m, x = one("GSE193128")
    d = pd.DataFrame(dict(person=m["patient_no"], tissue=m["disease state (nl/l)"].map({"L": "L", "NL": "N"}), week=m.week.map(wk), treatment="rgrn-305"), index=m.index)
    d = d[d.tissue.notna()]
    save("GSE193128", x, d, cls="psoriasis", kind="log2", title="HSP90 inhibitor RGRN-305 in psoriasis, skin at weeks 0, 4, 8, 12",
         notes="RGRN-305 oral, 250 or 500 mg (dose column in GEO, not kept). Lesional at weeks 0, 4, 8, 12 (not every person at every visit), uninvolved at week 0 only. patient_no used as person (patient_id in GEO is another numbering). Single-arm. Affymetrix GPL23126 (probe-level summary as given in the series matrix, log2). PASI change week 12 vs 0 is a per-person value in GEO, not kept as severity.")


@reg
def gse31652():
    m, x = one("GSE31652")
    d = pd.DataFrame(dict(person=m.patient.str.replace("Patient: ", ""), tissue="L", week=m.time.str.replace("Time: ", "").map(wk),
                          treatment=np.where(m.dosage.str.contains("Placebo"), "placebo", "ixekizumab")), index=m.index)
    save("GSE31652", x, d, cls="psoriasis", kind="log2", title="Ixekizumab (LY2439821) in psoriasis, lesional skin at weeks 0 and 2",
         notes="Randomised placebo-controlled (placebo, 5/15/50/150 mg); GEO holds the 150 mg arm and placebo only (dose recorded in GEO, drug arm written as ixekizumab). Lesional skin only at weeks 0 and 2 (week 6 biopsies not in GEO). Affymetrix GPL571, log2.")


@reg
def gse58558():
    m, x = one("GSE58558")
    d = pd.DataFrame(dict(person=m.title.str.split().str[0], tissue=m.lesions.map({"lesional": "L", "non lesional": "N"}), week=m.time.map(wk),
                          treatment="cyclosporine", response=m.responder.replace("", np.nan), severity=pd.to_numeric(m.scorad, errors="coerce"),
                          age=pd.to_numeric(m.age, errors="coerce"), sex=m.gender), index=m.index)
    save("GSE58558", x, d, cls="atopic dermatitis", kind="log2", title="Cyclosporine in atopic dermatitis, skin at day 1, week 2, week 12",
         notes="Cyclosporine 5 mg/kg/d for 12 weeks, single arm. Lesional and non-lesional at every visit. response as in GEO column 'responder' (definition not stated in GEO; all given persons are labelled responder), severity = SCORAD at that visit. Affymetrix GPL570, log2.")


@reg
def gse133385():
    m, x = one("GSE133385")
    d = pd.DataFrame(dict(person=m.patient_id, tissue=m.tissue.map({"LS": "L", "NL": "N"}), week=m.week.map(wk), treatment=m.treatment.str.lower(), batch=m.batch_date), index=m.index)
    d = d[d.tissue.notna()]
    save("GSE133385", x, d, cls="atopic dermatitis", kind="log2", title="ASN002 (JAK/SYK inhibitor) in atopic dermatitis, skin at day 1, 15, 29",
         notes="ASN002 20, 40, 80 mg or placebo; arm = dose as in GEO (written as 20mg / 40mg / 80mg / placebo). Lesional at day 1, 15, 29, non-lesional (day 1 and some later). Affymetrix GPL570, log2 (28976 symbols; fewer than usual). batch = hybridisation date.")


@reg
def gse59294():
    m, x = one("GSE59294")
    d = pd.DataFrame(dict(person=m.patient, tissue=m.tissue.map({"LS skin": "L", "NL skin": "N"}), week=m.time.map({"Pre": 0.0, "Post": 1.0}),
                          treatment=np.where(m.treatment.str.contains("Placebo"), "placebo", "dupilumab")), index=m.index)
    tt = m.title.str.contains("Non-Lesional", case=False).map({True: "N", False: "L"})
    print("title/column tissue conflicts:", int((tt != d.tissue).sum()), "of", len(d))
    save("GSE59294", x, d, cls="atopic dermatitis", kind="log2", title="Dupilumab in atopic dermatitis, skin pre and post treatment",
         notes="Dupilumab 150 or 300 mg (two trials) or placebo; arm label from GEO treatment column. Only 'Pre' and 'Post' given (post biopsy at about week 4 in the published trial, timing NOT in GEO: written as week 1 = 'post', unsure; week value is a code, not a time). Tissue column of GEO used; in some samples the title says Non-Lesional where the column says LS (counted above). Affymetrix GPL570, log2.")


@reg
def gse27887():
    m, x = one("GSE27887")
    d = pd.DataFrame(dict(person=m.patient, tissue=m.tissue.map({"lesional skin": "L", "non-lesional skin": "N"}), week=m.time.map({"pre-treatment": 0.0, "post-treatment": 1.0}), treatment="nb-uvb", severity=pd.to_numeric(m.scorad, errors="coerce")), index=m.index)
    save("GSE27887", x, d, cls="atopic dermatitis", kind="log2", title="Narrow-band UVB in atopic dermatitis, skin pre and post phototherapy",
         notes="NB-UVB, single arm. Only 'pre' and 'post' treatment given in GEO (duration not in GEO; week value is a code 1 = post, not a time). Lesional and non-lesional at both. severity = SCORAD as in GEO (0 in 'post' samples is as given). Affymetrix GPL570, log2.")


@reg
def gse120899():
    m, x = one("GSE120899")
    m = m[m.tissue.isin(["lesional skin", "non-lesional skin"])]
    x = x
    d = pd.DataFrame(dict(person=m["patient id"], tissue=m.tissue.map({"lesional skin": "L", "non-lesional skin": "N"}), week=m.week.map(wk), treatment=m.treatment.str.replace("APRMST-", "apremilast ").str.lower(), batch=m.batch_date), index=m.index)
    save("GSE120899", x, d, cls="atopic dermatitis", kind="log2", title="Apremilast in atopic dermatitis, skin at weeks 0 and 12",
         notes="Apremilast 30 or 40 mg BID or placebo for 12 weeks (placebo switched to apremilast afterwards; only week 0 and 12 here, so the arm label is the one for weeks 0-12). Normal-skin samples (2) not included as healthy because their persons are unlabelled. Affymetrix GPL570, log2 (6854 symbols only: unusually few, platform subset). batch = hybridisation date.")


@reg
def gse32473():
    m, x = one("GSE32473")
    pt = m.title.str.extract(r"patient (\d+)")[0]
    base = m.title.str.contains("baseline")
    rows, xr = [], []
    for g in m.index:
        arms = ["betamethasone", "pimecrolimus"] if base[g] else ["betamethasone" if "betamethasone" in m.title[g] else "pimecrolimus"]
        for a in arms:   # the shared baseline biopsy is repeated for each arm of the person (same expression, own sample id)
            sid = f"{g}_{a[:4]}" if base[g] else g
            rows.append(dict(sample=sid, person=f"{pt[g]}_{a}", tissue="L", week=0.0 if base[g] else 3.0, treatment=a,
                             severity=pd.to_numeric(m["target lesion score (peasi)"][g], errors="coerce")))
            xr.append(x.loc[g].rename(sid))
    d = pd.DataFrame(rows).set_index("sample")
    save("GSE32473", pd.DataFrame(xr), d, cls="atopic dermatitis", kind="log2", title="Pimecrolimus and betamethasone in atopic dermatitis, lesional skin",
         notes="Within-patient design: one baseline lesional biopsy, then after 3 weeks (day 22) one upper limb treated with 1% pimecrolimus and the other with betamethasone valerate. Each patient therefore appears as two persons (<patient>_betamethasone, <patient>_pimecrolimus), and the single baseline biopsy is repeated in both with the same expression (sample id suffixed). Lesional only. severity = target lesion pEASI where given in GEO (may be empty). Affymetrix GPL570, log2.")


@reg
def gse145127():
    m, x = one("GSE145127")
    pt = m.title.str.extract(r"Patient (\S+)")[0]
    tp = m["time point"]
    tissue = np.where(tp.str.contains("non-lesional"), "N", "L")
    w = np.select([tp.str.contains("baseline"), tp.str.contains("6 days"), tp.str.contains("end of treatment")], [0.0, 6 / 7, 2.5], default=np.nan)
    d = pd.DataFrame(dict(person=pt, tissue=tissue, week=w, treatment="dithranol"), index=m.index)
    d = d[d.week.notna()]
    save("GSE145127", x, d, cls="psoriasis", kind="log2", title="Dithranol in psoriasis, lesions before, day 6 and end of treatment",
         notes="Topical dithranol daily for 2-3 weeks (single arm). End of treatment coded as week 2.5 (GEO says 'week 2-3'), day 6 as week 0.86. Uninvolved at baseline only. Affymetrix GPL17692 (HuGene 2.0 ST), log2 values as in the series matrix.")


@reg
def gse150797():
    m, x = one("GSE150797")
    n = m.title.str.extract(r"Sample (\d+)-(\d)")
    k = n[1].astype(int)
    d = pd.DataFrame(dict(person=n[0], tissue=np.where(k.isin([2, 6]), "N", "L"), week=k.map({1: 0.0, 2: 0.0, 3: 1.0, 4: 0.0, 5: 7.0, 6: 7.0}), treatment="nb-uvb", sex=m.gender.str.lower()), index=m.index)
    d = d[k.isin([1, 2, 3, 5, 6, 4])]
    save("GSE150797", x, d, cls="atopic dermatitis", kind="log2", title="Narrow-band UVB in atopic dermatitis, skin before, after 3 local treatments and after 6-8 weeks",
         notes="NB-UVB, single arm. Visits from the GEO design text: sample number 1 and 4 untreated lesional (4 is a second baseline lesional biopsy: dropped as a repeat), 2 untreated non-lesional, 3 lesional after 3 local treatments (coded week 1: duration not stated, approximate), 5 lesional and 6 non-lesional after 6-8 weeks (coded week 7). Affymetrix Clariom S GPL23159, log2.")


@reg
def gse137430():
    out = table("GSE137430")
    m = [v[0] for v in out.values()][0]
    f = B.fetch("c601_gse137430", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE137nnn/GSE137430/suppl/GSE137430_exp.csv.gz")
    x = pd.read_csv(f, index_col=0).T
    x.index = x.index.str.replace(r"^X", "", regex=True)
    key = m.title.str.replace(r"_(BL|W4|W16)_(NL|LS)$", "", regex=True)
    m = m.assign(key=key).set_index("key")
    m["gsm"] = out and [v[0] for v in out.values()][0].index
    x.columns = B._symbols(x.columns)
    x = B._collapse(x.astype(np.float32), "max")
    x = x.loc[[k for k in m.index if k in x.index]]
    mm = m.loc[x.index]
    d = pd.DataFrame(dict(person=mm.ptid.values, tissue=mm.tissuetype.map({"LS": "L", "NL": "N"}).values,
                          week=mm.timepoint.map({"BL": 0.0, "W4": 4.0, "W16": 16.0}).values,
                          treatment=mm.treatment.str.lower().values), index=x.index)
    save("GSE137430", x, d, cls="atopic dermatitis", kind="log2", title="Secukinumab in atopic dermatitis, skin at baseline, week 4, week 16",
         notes="Secukinumab 300 mg or placebo, 16 weeks. Matrix = authors' normalised log-scale expression (GSE137430_exp.csv.gz, not counts; scale checked in the quantiles). Lesional at baseline, week 4, week 16, non-lesional at some visits. Sample columns matched to GEO titles by the library name.")


@reg
def gse102725():
    m, x = one("GSE102725")
    print(m.iloc[:, :].filter(regex="title|source|skin").head(12).to_string())
    raise SystemExit("inspect")


if __name__ == "__main__":
    k = sys.argv[1]
    if len(sys.argv) > 2 and sys.argv[2] == "dump":
        dump(k)
    else:
        BUILD[k.upper()]()
