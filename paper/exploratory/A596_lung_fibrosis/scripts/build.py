"""Blind bundles of bulk lung tissue with fibrosis (A596 lung fibrosis replication). Parsing only: no gene is related to another.
Usage: python -I build.py GSE213001 [GSE...]"""
import sys
sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import numpy as np
import pandas as pd
import bundle as B
import build_common as C

S = B.GEO + "/series/{f}/{g}/suppl/{n}"
rd = pd.read_csv
KEEP = ["sample", "person", "tissue", "arm", "condition", "timepoint", "response", "severity", "age", "sex", "batch"]


def sm(g):
    (m, x), = B.series_matrix(f"ipf2_{g.lower()}", g).values()
    return m, x


def supp(g, n):
    return B.fetch(f"ipf2_{g.lower()}", S.format(f=B.folder(g), g=g, n=n))


def by_title(x, m):
    """features x titles -> GSM x features"""
    t = pd.Series(m.index, index=m.title)
    assert t.index.is_unique and set(x.columns) <= set(t.index), list(set(x.columns) - set(t.index))[:5]
    x = x.copy(); x.columns = t.reindex(x.columns).values
    return x.T


def num(s):
    return pd.to_numeric(s, errors="coerce")


def finish(g, n, e, m, kind, title, notes):
    m = m.copy(); m["timepoint"] = np.nan
    extra = [c for c in m.columns if c not in KEEP and not c.startswith(("contact", "supplementary", "relation")) and c not in
             ("status", "submission_date", "last_update_date", "type", "channel_count", "organism_ch1", "taxid_ch1", "data_row_count",
              "extract_protocol_ch1", "growth_protocol_ch1", "treatment_protocol_ch1", "data_processing", "description", "platform_id",
              "molecule_ch1", "library_selection", "library_source", "library_strategy", "instrument_model", "label_ch1", "label_protocol_ch1",
              "hyb_protocol", "scan_protocol", "source_name_ch1", "title", "lib.size", "norm.factors")]
    m = m[[c for c in KEEP if c in m.columns] + extra]
    B.save(n, e, m, acc=g, disease_class="lung_fibrosis", kind="tpm" if kind == "fpkm" else kind, title=title, notes=notes)
    if kind == "fpkm":   # bundle.save knows counts | tpm | log2 only
        import json
        j = B.ROOT / n / "bundle.json"; d = json.loads(j.read_text()); d["kind"] = "fpkm"; j.write_text(json.dumps(d, indent=1))
    mm = rd(B.ROOT / n / "meta.csv", low_memory=False)
    print(mm.groupby("arm").agg(persons=("person", "nunique"), samples=("sample", "size")).to_dict("index"),
          "pieces/person", mm.groupby("person").size().median(), "dup samples", int(mm["sample"].duplicated().sum()),
          "dup expr cols", int(pd.read_parquet(B.ROOT / n / "expr.parquet").columns.duplicated().sum()))
    x = pd.read_parquet(B.ROOT / n / "expr.parquet")
    print("quantiles 1,25,50,75,99%:", np.round(np.nanquantile(x.to_numpy(float), [.01, .25, .5, .75, .99]), 2), "kind", kind)
    print("missing clock genes:", [c for c in ["ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "TEF", "CIART", "BHLHE41"] if c not in x.columns])


def gse213001(g, n):
    m, _ = sm(g)
    x = rd(supp(g, "GSE213001_Entrez-IDs-Lung-IPF-GRCh38-p12-raw_counts.csv.gz"), index_col=0)
    e = C.to_symbols(by_title(x, m), n)
    m = m[m.diagnosis.isin(["IPF", "NDC", "ILD"])].copy()   # 10 CLAD (chronic lung allograft dysfunction) samples dropped
    m["severity_stage"] = m["severity"]
    m["severity"] = num(m["fvcprebd perc"]); m["dlco_perc"] = num(m["dlco perc"])
    m["person"] = m.donorid; m["sample_title"] = m.title
    m["tissue"] = m.lunglocation.replace({"NA": "unspecified"}).str.lower()
    m["arm"] = np.where(m.diagnosis.eq("NDC"), "control", "case")
    m["condition"] = m.diseasesubtype
    m["age"] = num(m.age); m["sex"] = m.gender; m["batch"] = m.processingdate; m["smoking"] = m.smokingstatus
    finish(g, n, e, m, "counts", "Whole lung, apex and base, IPF / other ILD / non-diseased donors (Monash)",
           "Raw counts (GEO supplement, GRCh38.p12, Entrez/Ensembl summed to symbols). Controls: NDC = non-diseased donor lungs unsuitable for transplant. "
           "Cases: explanted lungs at transplantation (IPF; other ILD = NSIP, HP, CTD-ILD, CPFE). Pieces: apex and base (2 per person; 2 samples without location); "
           "tissue = apex | base | unspecified. 10 CLAD (chronic lung allograft dysfunction) samples dropped. severity = FVC pre-bronchodilator % predicted "
           "(NA for controls and many cases); severity_stage = categorical stage as given; dlco_perc given. Australian cohort, no known overlap with the three read series.")


def gse134692(g, n):
    m, _ = sm(g)
    des = rd(supp(g, "GSE134692_design.txt.gz"), sep="\t")
    ann = rd(supp(g, "GSE134692_gene_annotation.txt.gz"), sep="\t").set_index("ensembl").GeneName
    x = rd(supp(g, "GSE134692_raw_counts.txt.gz"), sep="\t", index_col=0)
    x.index = B._symbols(ann.reindex(x.index).fillna(""))
    x = B._collapse(x.T.astype(np.float32), "sum")
    x.index = des.set_index("sample_id").SampleName.reindex(x.index).values
    e = x.copy(); e.index = pd.Series(m.index, index=m.title).reindex(e.index).values
    m = m[m.diseasestatus.isin(["IPF", "Normal"])].copy()   # 8 ALI (acute lung injury) samples dropped
    m["person"] = m["sample.property"]
    m["tissue"] = "lung"
    m["arm"] = np.where(m.diseasestatus.eq("Normal"), "control", "case")
    m["condition"] = m.diseasestatus.replace({"Normal": "normal lung", "IPF": "idiopathic pulmonary fibrosis"})
    m["age"] = num(m.age); m["sex"] = m.gender; m["batch"] = m.batch; m["smoking"] = m.tobacco
    finish(g, n, e, m, "counts", "Transplant-stage IPF and normal lung RNA-seq (UPenn/Pfizer)",
           "RSEM expected counts (non-integer; GEO supplement raw_counts). person = Sample.property id (61 distinct ids for 80 samples; repeated ids may be the same lung "
           "sequenced twice or technical repeats, not verified). Source of controls / cases (donor vs explant) not stated in the record. 8 ALI samples dropped. No severity given. "
           "Possible overlap: IPF lungs from UPenn explants, not checked against the three read series.")


def gse92592(g, n):
    m, _ = sm(g)
    x = rd(supp(g, "GSE92592_gene.counts.txt.gz"), sep="\t", index_col=0)
    x.index = [s.rsplit(".chr", 1)[0] for s in x.index]
    x = B._collapse(x.T.astype(np.float32), "sum").T
    e = by_title(x, m)
    m = m.copy()
    m["person"] = m.title; m["tissue"] = "lung"
    m["arm"] = np.where(m["disease state"].eq("Control"), "control", "case")
    m["condition"] = m["disease state"]
    finish(g, n, e, m, "counts", "IPF and control lung RNA-seq, LTRC (Minnesota)",
           "Gene counts (supplement; symbol.chr names, chr suffix stripped, duplicates summed). Obtained through the Lung Tissue Research Consortium: LTRC supplies GSE47460 too, "
           "so persons may overlap with it (sample ids here are anonymised, cannot be checked). Control lung source (LTRC control: donor or non-diseased resection) not stated. "
           "No age, sex, severity in GEO.")


def _fpkm_symbol(x, col):
    s = x.pop(col); x.index = B._symbols(s)
    return x


def gse124685(g, n):
    m, _ = sm(g)
    x = rd(supp(g, "GSE124685_FPKM_Matrix_84_samples.txt.gz"), sep="\t")
    x = x.drop(columns=["tracking_id", "class_code", "nearest_ref_id", "gene_id", "tss_id", "locus", "length"])
    x = x.set_index("gene_short_name")
    e = B._collapse(x.T.astype(np.float32), "sum")
    m = m.copy()
    m["person"] = m.title.str.split(".").str[0]
    m["tissue"] = "piece " + m.title.str.split(".").str[1]
    m["arm"] = np.where(m["disease state"].eq("IPF"), "case", "control")
    m["condition"] = m["disease state"].replace({"healthy donor": "healthy donor lung", "IPF": "idiopathic pulmonary fibrosis"})
    finish(g, n, e, m, "fpkm", "Early, progressive and end-stage IPF regions and healthy donor lung (Yale, mRNA-seq)",
           "FPKM matrix (Cufflinks, GEO supplement). person = text before the dot of the sample title, tissue = piece id after the dot (inferred from titles, GEO does not state it; "
           "the exact mapping is a guess). Several pieces per lung (donor lungs and IPF explants; fibrosis stage from microCT not given in GEO fields). Controls: healthy donor lungs "
           "(unused donors, per the associated paper, not stated in the record). GSE184316 (same group, same platform) reuses IPF samples and perhaps donor lungs of this series. "
           "No age, sex, severity.")


def gse184316(g, n):
    m, _ = sm(g)
    x = rd(supp(g, "GSE184316_fHP_Txome_FPKM_RNAseq.csv.gz"), index_col=0)
    e = B._collapse(by_title(x, m).astype(np.float32), "sum")
    m = m.copy()
    m["person"] = "S" + m.subject; m["tissue"] = "piece " + m.title.str.split("_").str[1]
    m["arm"] = np.where(m.disease.eq("DONOR"), "control", "case")
    m["condition"] = m.disease.replace({"DONOR": "unused donor lung", "HP": "fibrotic hypersensitivity pneumonitis", "IPF": "idiopathic pulmonary fibrosis"})
    m["age"] = num(m["age transplant"]); m["sex"] = m.gender; m["smoking"] = m["smoking ever"]
    finish(g, n, e, m, "fpkm", "Fibrotic hypersensitivity pneumonitis and IPF explants, unused donor lungs, 4 pieces per lung (Yale)",
           "FPKM (GEO supplement). Controls: unused donor lungs; cases: explants at transplantation (fHP 9 lungs, IPF lungs). tissue = piece id taken from the sample title "
           "(inferred). The IPF pieces and possibly donor pieces are probably re-used from GSE124685 (same group, GPL17303, 4 pieces per lung): treat as the same persons. "
           "cluster (microCT fibrosis class) kept as a column. No severity beyond cluster.")


def gse199949(g, n):
    m, _ = sm(g)
    x = rd(supp(g, "GSE199949_raw.counts.txt.gz"), sep="\t")
    x = x.set_index("Symbol").drop(columns=["ENS_ID", "Entrez_ID", "Locus", "Chr", "Start", "End", "Strand", "Length"])
    e = B._collapse(by_title(x, m).astype(np.float32), "sum")
    m = m.copy()
    m["person"] = m.subject; m["tissue"] = m.site
    m["arm"] = np.where(m.diagnosis.eq("Donor"), "control", "case")
    m["condition"] = m.diagnosis.replace({"Donor": "non-IPF donor lung", "IPF": "idiopathic pulmonary fibrosis"})
    m["age"] = num(m.age); m["sex"] = m.sex
    finish(g, n, e, m, "counts", "IPF and donor lung, central and peripheral biopsies (VA)",
           "Raw counts (GEO supplement). Controls: non-IPF donor lungs (biopsied like the IPF explants); cases: IPF explants examined 6-12 h after explant. "
           "Two pieces per person: central (macroscopically non-fibrotic) and peripheral (fibrotic). No severity score in the GEO fields. 38 of 42 samples male.")


def gse231693(g, n):
    m, _ = sm(g)
    e = B.ncbi_counts(n, g)
    m = m.copy()
    m["person"] = m.title; m["tissue"] = "lung"
    d = m["disease state"]
    m["arm"] = np.where(d.eq("normal"), "control", "case")
    m["condition"] = d.replace({"normal": "normal lung", "idiopathic pulmonary fibrosis": "idiopathic pulmonary fibrosis", "systemic sclerosis": "systemic sclerosis ILD (transplant)"})
    finish(g, n, e, m, "counts", "IPF, systemic sclerosis ILD and normal lung RNA-seq (UCSF/Stanford)",
           "NCBI-generated raw counts (GRCh38.p13). 20 / 20 / 20. person = sample title (one sample per person assumed). Source of normal lungs and of cases not stated in the record "
           "(cases: transplant lungs). No age, sex, severity in GEO.")


def gse173355(g, n):
    m, _ = sm(g)
    x = rd(supp(g, "GSE173355_PolyA_Counts.txt.gz"), sep=" ", index_col=0, low_memory=False)
    x.index = B._symbols([s.split("|")[5] for s in x.index])
    x = x.groupby(level=0).sum()
    m = m.copy(); m["person"] = m.title.str.replace("total RNA from ", "", regex=False)
    e = x.T.astype(np.float32).rename(index=dict(zip(m.person, m.index)))
    m["tissue"] = "lung"
    m["arm"] = np.where(m.diagnosis.eq("normal"), "control", "case")
    m["condition"] = m.diagnosis.replace({"normal": "normal lung", "ipf": "idiopathic pulmonary fibrosis"})
    m["age"] = num(m.age); m["sex"] = m.sex.str.upper().str[0]; m["smoking"] = m.smoking; m["tissue_type"] = m["tissue type"]
    finish(g, n, e, m, "counts", "IPF and normal lung RNA-seq, poly-A libraries (LTRC, Colorado)",
           "Transcript-level estimated counts (kallisto-type, non-integer) summed per gene symbol, poly-A library file only (a ribo-depleted count file exists in GEO, not used; "
           "unknown whether it is the same persons). Samples named LTRC_XX...: Lung Tissue Research Consortium, so persons very likely overlap GSE47460 and GSE92592. "
           "tissue_type = explant | biopsy | control as given. No severity.")


def gse110147(g, n):
    m, x = sm(g)
    e = B.array_matrix(n, "GPL6244", x)
    d = m["disease state"]
    m = m.copy(); m["person"] = m.title; m["tissue"] = "lung"
    m["arm"] = np.where(d.eq("Normal control"), "control", "case"); m["condition"] = d
    finish(g, n, e, m, "log2", "IPF, NSIP, mixed IPF/NSIP and normal lung, Affymetrix HuGene 1.0 ST (Ontario)",
           "Series-matrix values (RMA, log2). Controls: normal tissue flanking lung cancer resections (n=11); cases: recipient lungs at transplantation (IPF 22, NSIP 10, mixed 5). "
           "One sample per person. No age, sex, severity in GEO.")


def gse53845(g, n):
    m, x = sm(g)
    e = B.array_matrix(n, "GPL6480", x)
    m = m.copy(); m["person"] = m.title; m["tissue"] = "lung"
    m["arm"] = np.where(m.diagnosis.eq("control"), "control", "case")
    m["condition"] = m.diagnosis.replace({"control": "healthy control lung", "IPF": "idiopathic pulmonary fibrosis"})
    m["sex"] = m.gender.str[0]; m["lung_source"] = m.source
    finish(g, n, e, m, "log2", "IPF and control lung, Agilent two-colour, 40 IPF / 8 controls (UCSF)",
           "Agilent 4x44K two-colour: values are log2 ratios of the sample (Cy5) against Stratagene Universal Human Reference RNA (Cy3), not absolute levels; one array per sample, "
           "all against the same reference. lung_source = transplant | biopsy | necropsy as given (controls 'necropsy' by the table: the 8 necropsy samples coincide with the 8 controls, not verified per sample). "
           "Exactly 8 controls. Titles 'rep' may be unrelated numbering. No age, severity in GEO.")


def gse10667(g, n):
    m, x = sm(g)
    e = B.array_matrix(n, "GPL4133", x)
    m = m.copy(); m["person"] = m.title; m["tissue"] = "lung"
    t = m.title.str.split(",").str[0]
    m["arm"] = np.where(t.eq("control"), "control", "case")
    m["condition"] = t.map({"control": "normal lung margin of cancer resection", "UIP": "UIP/IPF", "AEx": "IPF acute exacerbation"})
    finish(g, n, e, m, "log2", "IPF, acute exacerbation of IPF and control lung, Agilent 4x44K (Pittsburgh)",
           "Agilent Feature Extraction values from the series matrix (log scale as deposited; two-colour reference design not verified). Controls: disease-free margins of lung cancer "
           "resections (15); cases: surgical remnants of biopsies or explants (UIP 23) and acute exacerbation lungs (8). Kaminski lab, University of Pittsburgh tissue bank: "
           "may share persons with GSE24206 / GSE47460 (the latter has a Pittsburgh component), not verifiable. person = sample title. No age, sex, severity.")


def gse48149(g, n):
    m, x = sm(g)
    e = B.array_matrix(n, "GPL16221", x)
    s = m.source_name_ch1
    m = m.copy(); m = m[s.isin(["IPF", "SSc PF", "SSc-PF", "NL"])].copy()
    s = m.source_name_ch1
    m["person"] = m.title.str.replace("lung", "", regex=False); m["tissue"] = "lung"
    m["arm"] = np.where(s.eq("NL"), "control", "case")
    m["condition"] = s.replace({"NL": "normal donor lung", "IPF": "idiopathic pulmonary fibrosis", "SSc PF": "systemic sclerosis pulmonary fibrosis", "SSc-PF": "systemic sclerosis pulmonary fibrosis"})
    finish(g, n, e, m, "log2", "Systemic sclerosis lung fibrosis, IPF and normal lung, Agilent (Pittsburgh)",
           "Series-matrix values on the scale deposited (18.6 k probes; log scale not verified). SSc-PAH and IPAH samples dropped (pulmonary hypertension, not fibrosis). "
           "Controls: 'normal donors' (source not detailed); cases: transplant lungs. person = title minus 'lung'. Pittsburgh: possible shared persons with GSE10667 (IPF) not verifiable.")


if __name__ == "__main__":
    for g in sys.argv[1:]:
        print("#####", g, flush=True)
        try:
            globals()[g.lower()](g, f"ipf2_{g.lower()}")
        except Exception as ex:
            import traceback; traceback.print_exc()
