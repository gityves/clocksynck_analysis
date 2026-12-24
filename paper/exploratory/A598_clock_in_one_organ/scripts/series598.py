"""A598: the arms compared, fixed from the metadata before any of them is scored (2026-12-24).

ARMS: one arm against the wild type of the same study, hours, light and feeding. `organ`: organ of Deota 2023 whose own programme is read (None:
only the shared one). `kind`: where the clock is. CUES: a lone clock with and without added cues, both against the same wild type
(`more_bundle`: the richer arm comes from the sister series of the same paper, against its own wild type)."""
HERE, MISSING, NONE, FED = "clock here only", "clock missing here only", "no clock", "no clock, feeding rhythm imposed"
BRAIN, TWO, ARR = "clock in the brain only", "clock here and in one other organ", "clock kept, feeding rhythm removed"
SCALE = {"GSE195724_tibialis": "exp2", "GSE190032_epidermis": "exp2", "GSE190034_epidermis_dd": "exp2",      # log2 of normalised counts
         "GSE43073_heart": "beads", "GSE10045_atria": "beads", "GSE10045_ventricle": "beads"}                 # linear intensities, background removed


def _a(study, bundle, organ, kind, case, control="WT"):
    return dict(study=study, bundle=bundle, organ=organ, kind=kind, case=case, control=control)


ARMS = [
    _a("Koronowski 2019", "GSE117134_liver", "Liver", HERE, "LiverRE"),
    _a("Greco 2021", "GSE158600_liver", "Liver", HERE, "LiverRE"),
    _a("Smith 2023", "GSE197726_muscle", "Muscle", HERE, "MuscleRE"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", HERE, "MuscleRE_10w_ALF", "WT_10w_ALF"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", HERE, "MuscleRE_26w_ALF", "WT_26w_ALF"),
    _a("Mortimer 2024", "GSE190032_epidermis", None, HERE, "EpiRE"),
    _a("Mortimer 2024", "GSE190034_epidermis_dd", None, HERE, "EpiRE"),
    _a("Welz 2019", "GSE115104_epidermis", None, HERE, "EpiRE"),
    _a("Welz 2019", "GSE114943_epidermis_dd", None, HERE, "EpiRE"),
    _a("Guan 2020", "GSE143524_liver", "Liver", MISSING, "HepRevErbKO_adlib", "Control_adlib"),
    _a("tubule Bmal1", "GSE216252_kidney", "Kidney cortex", MISSING, "tubuleKO", "Control"),
    _a("Dyar 2014", "GSE43071_soleus", "Muscle", MISSING, "muscleKO", "Control"),
    _a("Dyar 2014", "GSE43071_tibialis", "Muscle", MISSING, "muscleKO", "Control"),
    _a("Young 2014", "GSE43073_heart", "Heart", MISSING, "cardiomyocyteKO"),
    _a("Bray 2008", "GSE10045_atria", "Heart", MISSING, "cardiomyocyteMutant"),
    _a("Bray 2008", "GSE10045_ventricle", "Heart", MISSING, "cardiomyocyteMutant"),
    _a("Paschos 2012", "GSE35026_inguinalWAT", "iWAT", MISSING, "adipocyteKO", "Control"),
    _a("Greco 2021", "GSE158600_liver", "Liver", FED, "KO_nightfed", "WT_nightfed"),
    _a("Weger 2021, Bmal1", "GSE135898_liver", "Liver", FED, "Bmal1KO_nightfed", "Bmal1WT_nightfed"),
    _a("Weger 2021, Cry", "GSE135898_liver", "Liver", FED, "CryKO_nightfed", "CryWT_nightfed"),
    _a("GSE301899", "GSE301899_liver", "Liver", FED, "KO_nightfed", "WT_nightfed"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", FED, "KO_26w_TRF", "WT_26w_TRF"),
    _a("Koronowski 2019", "GSE117134_liver", "Liver", NONE, "KO"),
    _a("Greco 2021", "GSE158600_liver", "Liver", NONE, "KO"),
    _a("GSE196430", "GSE196430_liver", "Liver", NONE, "KO"),
    _a("Weger 2021, Bmal1", "GSE135898_liver", "Liver", NONE, "Bmal1KO_adlib", "Bmal1WT_adlib"),
    _a("Weger 2021, Cry", "GSE135898_liver", "Liver", NONE, "CryKO_adlib", "CryWT_adlib"),
    _a("Smith 2023", "GSE197726_muscle", "Muscle", NONE, "KO"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", NONE, "KO_10w_ALF", "WT_10w_ALF"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", NONE, "KO_26w_ALF", "WT_26w_ALF"),
    _a("Welz 2019", "GSE115104_epidermis", None, NONE, "KO"),
    _a("Welz 2019", "GSE114943_epidermis_dd", None, NONE, "KO"),
    _a("GSE196430", "GSE196430_liver", "Liver", BRAIN, "SCNRE"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", BRAIN, "BrainRE_10w_ALF", "WT_10w_ALF"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", BRAIN, "BrainRE_26w_ALF", "WT_26w_ALF"),
    _a("Mortimer 2024", "GSE190032_epidermis", None, BRAIN, "BrainRE"),
    _a("Mortimer 2024", "GSE190034_epidermis_dd", None, BRAIN, "BrainRE"),
    _a("Smith 2023", "GSE197455_liver", "Liver", TWO, "BothRE"),
    _a("Smith 2023", "GSE197455_muscle", "Muscle", TWO, "BothRE"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", TWO, "BrainMuscleRE_10w_ALF", "WT_10w_ALF"),
    _a("Kumar 2024", "GSE195724_tibialis", "Muscle", TWO, "BrainMuscleRE_26w_ALF", "WT_26w_ALF"),
    _a("Mortimer 2024", "GSE190032_epidermis", None, TWO, "BrainEpiRE"),
    _a("Mortimer 2024", "GSE190034_epidermis_dd", None, TWO, "BrainEpiRE"),
    _a("GSE301899", "GSE301899_liver", "Liver", ARR, "WT_arrhythmicfed", "WT_nightfed"),
]
CUES = [
    dict(study="Greco 2021", bundle="GSE158600_liver", organ="Liver", cue="night feeding", case="LiverRE", control="WT", more="LiverRE_nightfed", more_control="WT"),
    dict(study="Kumar 2024", bundle="GSE195724_tibialis", organ="Muscle", cue="brain clock", case="MuscleRE_10w_ALF", control="WT_10w_ALF", more="BrainMuscleRE_10w_ALF", more_control="WT_10w_ALF"),
    dict(study="Kumar 2024", bundle="GSE195724_tibialis", organ="Muscle", cue="brain clock", case="MuscleRE_26w_ALF", control="WT_26w_ALF", more="BrainMuscleRE_26w_ALF", more_control="WT_26w_ALF"),
    dict(study="Kumar 2024", bundle="GSE195724_tibialis", organ="Muscle", cue="timed feeding", case="MuscleRE_26w_ALF", control="WT_26w_ALF", more="MuscleRE_26w_TRF", more_control="WT_26w_ALF"),
    dict(study="Smith 2023", bundle="GSE197726_muscle", organ="Muscle", cue="liver clock", case="MuscleRE", control="WT", more="BothRE", more_control="WT", more_bundle="GSE197455_muscle"),
]
