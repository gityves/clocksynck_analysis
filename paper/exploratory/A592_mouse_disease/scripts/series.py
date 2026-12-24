"""Contrasts of A592 (mouse) and A593 (human), fixed before any of them is scored.

role: disease (enters the pooled test), rescue (treated against healthy; `of` names the untreated contrast), challenge (shown).
tissue: tissue of the healthy reference in which the output programme is learned (none: shared programme only).
"""


def c(name, cls, study, bundle, control, case, tissue=None, role="disease", **kw):
    return dict(name=name, cls=cls, study=study, bundle=bundle, control=control, case=case, tissue=tissue, role=role, **kw)


MOUSE = [
    c("high-fat diet, liver (1)", "diet, obesity", "GSE52333", "GSE52333_liver", "chow", "HFD", "Liver"),
    c("high-fat diet, liver (2)", "diet, obesity", "GSE249343", "GSE249343_liver", "WT_LFD", "WT_HFD", "Liver"),
    c("ketogenic diet, liver", "diet, obesity", "GSE87425", "GSE87425_liver", "chow", "KD", "Liver", role="challenge"),
    c("ketogenic diet, gut", "diet, obesity", "GSE87425", "GSE87425_intestine", "chow", "KD", "Jejunum", role="challenge"),
    c("type 2 diabetes (db/db), kidney", "diabetes", "GSE217853", "GSE217853_kidney", "control", "db/db", "Kidney cortex"),
    c("type 1 diabetes (Akita), retina", "diabetes", "GSE233440", "GSE233440_retina", "control", "Akita"),
    c("ageing, liver (1)", "ageing", "GSE93903", "GSE93903_liver", "YND", "OND", "Liver"),
    c("ageing, caloric restriction, liver (1)", "ageing", "GSE93903", "GSE93903_liver", "YND", "OCR", "Liver", role="rescue", of="ageing, liver (1)"),
    c("ageing, liver (2)", "ageing", "GSE190939", "GSE190939_liver", "AL_6mo", "AL_19mo", "Liver"),
    c("ageing, night-fed restriction 2 h, liver (2)", "ageing", "GSE190939", "GSE190939_liver", "AL_6mo", "CR-night-2h_19mo", "Liver", role="rescue", of="ageing, liver (2)"),
    c("ageing, night-fed restriction 12 h, liver (2)", "ageing", "GSE190939", "GSE190939_liver", "AL_6mo", "CR-night-12h_19mo", "Liver", role="rescue", of="ageing, liver (2)"),
    c("ageing, muscle", "ageing", "GSE75523", "GSE75523_muscle", "young", "old", "Muscle"),
    c("arthritis, liver", "autoimmune", "GSE176095", "GSE176095_arthritis_liver", "control", "arthritis", "Liver"),
    c("arthritis, joint", "autoimmune", "GSE176095", "GSE176095_arthritis_joint", "control", "arthritis"),
    c("arthritis, muscle", "autoimmune", "GSE176095", "GSE176095_arthritis_muscle", "control", "arthritis", "Muscle"),
    c("pancreatic tumour, heart", "tumour elsewhere", "KPC", "GSE337972_kpc_heart", "control", "tumour", "Heart"),
    c("pancreatic tumour, diaphragm", "tumour elsewhere", "KPC", "GSE308727_kpc_diaphragm", "control", "tumour", "Muscle"),
    c("malaria, liver", "infection", "GSE109908", "GSE109908_malaria_liver", "control", "malaria", "Liver"),
    c("Alzheimer model (APP23), hippocampus", "brain", "GSE236731", "GSE236731_app23_hippocampus_trf", "control", "APP23", "DG"),
    c("Alzheimer model, time-restricted feeding, hippocampus", "brain", "GSE236731", "GSE236731_app23_hippocampus_trf", "control", "APP23_TRF", "DG", role="rescue", of="Alzheimer model (APP23), hippocampus"),
    c("lung tumour, liver", "tumour elsewhere", "GSE73222", "GSE73222_lungtumour_liver", "control", "tumour", "Liver"),
    c("fatty liver (methionine-choline deficient), liver", "fatty liver", "GSE252364", "GSE252364_liver", "control", "MCD", "Liver"),
    c("fatty liver (methionine-choline deficient), SCN", "fatty liver", "GSE252364", "GSE252364_scn", "control", "MCD", "SCN"),
    c("fatty liver (choline-deficient high fat), liver", "fatty liver", "GSE217492", "GSE217492_liver", "chow", "cdHFD", "Liver"),
    c("high-fat diet, muscle stem cells", "diet, obesity", "GSE84580", "GSE84580_muscle_stem", "ND", "HFD"),
    c("high-fat diet, epidermal stem cells", "diet, obesity", "GSE84580", "GSE84580_epidermal_stem", "ND", "HFD"),
    c("ageing, muscle stem cells", "ageing", "GSE84580", "GSE84580_muscle_stem", "adult_ND", "aged_ND"),
    c("ageing, caloric restriction, muscle stem cells", "ageing", "GSE84580", "GSE84580_muscle_stem", "adult_ND", "aged_CR", role="rescue", of="ageing, muscle stem cells"),
    c("ageing, epidermal stem cells", "ageing", "GSE84580", "GSE84580_epidermal_stem", "young", "aged"),
    # shown, not pooled
    c("ageing, day-fed restriction 2 h, liver (2)", "ageing", "GSE190939", "GSE190939_liver", "AL_6mo", "CR-day-2h_19mo", "Liver", role="challenge"),
    c("ageing, day-fed restriction 12 h, liver (2)", "ageing", "GSE190939", "GSE190939_liver", "AL_6mo", "CR-day-12h_19mo", "Liver", role="challenge"),
    c("ageing, restriction spread over 24 h, liver (2)", "ageing", "GSE190939", "GSE190939_liver", "AL_6mo", "CR-spread_19mo", "Liver", role="challenge"),
    c("time-restricted feeding under high-fat diet, liver", "diet, obesity", "GSE102072", "GSE102072_liver", "WT_AL", "WT_TRF", "Liver", role="challenge"),
    c("endotoxin, lung", "infection", "GSE59404", "GSE59404_lps_lung", "control", "LPS", "Lung", role="challenge"),
    c("sleep loss, forebrain", "sleep loss", "GSE240689", "GSE240689_sleepdep_forebrain", "control", "sleep_deprivation", "DG", role="challenge"),
    c("sleep loss, cerebellum", "sleep loss", "GSE240689", "GSE240689_sleepdep_cerebellum", "control", "sleep_deprivation", role="challenge"),
    c("sleep loss, liver", "sleep loss", "GSE240689", "GSE240689_sleepdep_liver", "control", "sleep_deprivation", "Liver", role="challenge"),
    c("excess O-GlcNAc, heart", "heart", "GSE301657", "GSE301657_oglcnac_heart", "control", "dnOGAh", "Heart", role="challenge"),
]

HUMAN = [
    c("hepatitis C, human hepatocytes in mice", "infection", "GSE200812", "hcv_chimeric_liver_gse200811", "uninfected", "HCV", "Liver"),
    c("type 2 diabetes, fat", "diabetes", "GSE104674", "adipose_t2d_gse104674", "lean healthy", "T2D", "Adipose - Subcutaneous", unit="person"),
    c("type 2 diabetes, myotubes", "diabetes", "GSE182117", "myotube_t2d_gse182117", "NGT_CTL", "T2D_CTL", "Muscle - Skeletal", unit="person"),
    c("saturated fat, myotubes", "diabetes", "GSE205677", "myotube_palmitate_gse205677", "NGT_CTL", "NGT_PAL", "Muscle - Skeletal", role="challenge", unit="person"),
    c("sun-exposed skin", "skin", "GSE326530", "skin_photoexposed_gse326530", "photoprotected", "photoexposed", "Skin - Sun Exposed (Lower leg)", role="challenge", unit="person"),
    c("MYC on, SHEP neuroblastoma", "cancer", "GSE221103", "shep_nmyc_gse221103", "MYC-OFF", "MYC-ON", None, unit="replicate"),
    c("MYC on, SKNAS neuroblastoma", "cancer", "GSE221103b", "sknas_nmyc_gse221103_gse237608", "MYC-OFF", "MYC-ON", None, unit="replicate"),
    c("MYC on, U2OS osteosarcoma", "cancer", "GSE221173", "u2os_myc_gse221173", "MYC-OFF", "MYC-ON", None, unit="replicate"),
]
