"""Hand-curated labels of human cancer cell lines whose culture rhythmicity was assessed (A536). Labels as stated by each paper.
Sources read through Europe PMC full text / PMC / publisher pages; confidence column flags what was read in full vs only a search snippet."""
import csv
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "output" / "line_labels.csv"
COLS = ["line_name", "label", "assay", "synchronisation", "period_h", "amplitude_damping", "source", "location", "confidence", "notes"]
R, W, A = "rhythmic", "weak_or_damped", "arrhythmic"
NC24 = "10.1038/s41467-024-51611-3"
MSB = "10.1038/s44320-025-00092-7"
CR = "10.1016/j.celrep.2026.116975"
PG14 = "10.1371/journal.pgen.1004338"
CC19 = "10.1080/15384101.2019.1648957"
PNAS23 = "PMC9926257 (PNAS 2023, BMAL1::CLOCK in HCC)"
rows = []
def add(*a): rows.append(dict(zip(COLS, a)))
bl = "Bmal1-Luc + Per2-Luc"
# Nature Communications 2024 (Ector et al.), full text read; rank of global circadian strength in Fig. 2k (bars not readable from text)
for n, lab, per, note in [
    ("U-2 OS", R, "", "highest strength (median AC 0.74, ridge 4.1 d); 'strong clock'"),
    ("MCF7", R, "", "'strong clock'; ridge 3.4-3.8 d"),
    ("MDAMB468", R, "~26", "'strong clock'; ridge 3.4-3.8 d; period ~26 h"),
    ("HCC1806", W, "~21", "'impaired but present clock'"),
    ("GIMEN", W, "", "'impaired but present clock'"),
    ("SH-SY5Y", A, "39.2", "period well above circadian range, excluded from period analysis; paper does not literally say arrhythmic"),
]:
    add(n, lab, "reporter " + bl, "dex 1 uM 30 min", per, "autocorrelation, CWT ridge length, MRA circadian fraction", NC24, "Fig. 2e-k; text of Results", "full text", note)
# Molecular Systems Biology 2025 (Ector et al.)
add("MCF7", R, "reporter " + bl, "dex 1 uM 30 min", "", "high circadian/noise ratio", MSB, "Fig. 2B", "full text", "named with U-2 OS, MCF10A, MDAMB468 as high S/N; k-means phenotype per line (Fig. 3C) not in text: functional = MCF10A + 2 LumA + 2 TNBC-BL1, dysfunctional = 2 lines, weak/unstable others, unnamed")
add("MDAMB468", R, "reporter " + bl, "dex 1 uM 30 min", "", "high circadian/noise ratio", MSB, "Fig. 2B", "full text", "see MCF7 note; per-line phenotype only in Fig. 3C image")
# Cell Reports 2026 neuroblastoma (paywalled; calls from search-engine excerpts of the publisher page, NOT read in full)
for n, lab, note in [
    ("SH-SY5Y", A, "'only SH-SY5Y and CHP212 were arrhythmic'"),
    ("CHP212", A, "'only SH-SY5Y and CHP212 were arrhythmic'"),
    ("GIMEN", R, "chosen as strong-rhythmicity example (conflicts with NC 2024 'impaired')"),
    ("SK-N-SH", R, "chosen as strong-rhythmicity example"),
    ("SK-N-BE(2)", W, "intermediate; excerpt only"),
]:
    add(n, lab, "reporter " + bl, "not retrieved", "", "", CR, "Results (excerpt)", "search snippet only", note + "; other lines of the 12-line panel 'weak or damped' but unnamed in excerpts")
# Relogio et al. 2014 PLoS Genet colon panel (full text read)
sy = "dex 1 uM 1 h"
for n, lab, per, loc, note in [
    ("HCT116", R, "24.4 +/- 0.4", "Fig 1B-C, Table 1", "strong oscillator (clear period, amplitude variation >= 20%)"),
    ("SW480", R, "22.0 +/- 0.1", "Fig 1B-C, Table 1", "strong oscillator"),
    ("U-2 OS", R, "", "Table 1", "strong oscillator reference"),
    ("HT29", W, "", "Fig 1D-G", "weak oscillator"), ("RKO", W, "", "Fig 1D-G", "weak oscillator"),
    ("LIM1215", W, "", "Fig 1D-G", "weak oscillator"), ("CaCo2", W, "", "Fig 1D-G; Fig S5", "weak oscillator"),
    ("SW403", W, "", "Fig S5", "weak oscillator"), ("SW620", W, "", "Fig S5", "weak oscillator"), ("Colo205", W, "", "Fig S5", "weak oscillator"),
]:
    add(n, lab, "reporter (Bmal1 promoter luc, 6 d)", sy, per, "", PG14, loc, "full text", note)
# SW480 vs SW620 transcriptome time series (PMC7226183, Cancers 2020), full text partly read
add("SW480", R, "microarray + RNA-seq time course", "medium change", "24 (fixed in harmonic regression)", "", "10.3390/cancers12040963", "Fig 2-3", "partial text",
    "3426 rhythmic genes; 5 of top 10 are core clock genes")
add("SW620", W, "microarray + RNA-seq time course", "medium change", "24 (fixed)", "", "10.3390/cancers12040963", "Fig 2-3", "partial text",
    "1892 rhythmic genes, no core clock gene in top 10; authors call the clock 'dysregulated'; paper does not use the word weak")
# Breast: Lellupitiyage Don et al. 2019 Cell Cycle
add("MCF7", W, "reporter BMAL1:luc + PER2:luc (RT-qPCR showed no rhythm)", "serum shock 50% FBS 2 h after 12 h starvation", "22.1-23.6", "damped, anti-phase rhythms; loses amplitude over time", CC19, "Fig 2, S2", "full text", "title: oscillations persist in low malignancy breast cancer cells")
add("MDA-MB-231", A, "reporter BMAL1:luc + PER2:luc (RT-qPCR also none)", "serum shock 50% FBS 2 h", "", "1/12 BMAL1:luc and 3/12 PER2:luc recordings significant", CC19, "Fig 3, S4-S5", "full text", "'no circadian rhythms'")
add("MCF10AT.Cl2", R, "reporter + RT-PCR", "serum shock", "16-32 (CWT/DS)", "", "Integr Cancer Ther 2019 (PMC6449806)", "Figs 1-5", "full text", "MCF10 progression model; premalignant")
for n in ["MCF10Ca1h", "MCF10Ca1a"]:
    add(n, R, "reporter + RT-PCR", "serum shock", "23-40", "", "Integr Cancer Ther 2019 (PMC6449806)", "Figs 1-5", "full text", "malignant MCF10; MCF10Ca1a BMAL1 RT-PCR not clearly rhythmic (P=0.055) but luminometry rhythmic")
add("MCF7", W, "reporter SNAIL:luc (not clock reporter)", "not retrieved", "", "weak", "10.3390/clockssleep7040054", "abstract", "search snippet only", "SNAIL oscillations 'present but weak in MCF7'; clock-gene patterns said to track")
add("MDA-MB-231", A, "reporter SNAIL:luc (not clock reporter)", "not retrieved", "", "", "10.3390/clockssleep7040054", "abstract", "search snippet only", "SNAIL arrhythmic in MDA-MB-231")
# Hepatocellular carcinoma, PNAS 2023
for n, lab, note in [("Hep3B", R, "'oscillating most robustly'"), ("Huh7", A, "'not technically cycling according to circadian parameters'")]:
    add(n, lab, "reporter Bmal1-Luc", "dex 100-150 nM (legend and Methods differ)", "", "", PNAS23, "Fig 1A,C; SI Fig S1", "full text", note)
# Glioblastoma
add("LN229", R, "reporter Bmal1-luc, Per2-luc (+ qPCR)", "serum shock (for TMZ assays; not stated for recordings)", "~24", "cosine fit CC > 0.9", "PMC10515960 (Bmal1-dependent TMZ sensitivity in GBM)", "Fig 1a, 3a-c", "full text", "BMAL1-deficient LN229E1 loses cycles (other paper, PMC8309043)")
add("T98G", R, "qPCR / metabolic oscillations", "not retrieved", "", "", "10.1007/s12035-018-1152-3", "abstract", "search snippet only", "'functional clock'")
# Cervical / esophageal, Mol Cancer Res 2020
add("HeLa", R, "reporter PER2-dLUC (and BMAL1)", "dex", "", "", "Mol Cancer Res 2020;18:1340", "abstract", "search snippet only", "dex synchronisation made rhythm robust; unsynchronised fluctuating")
add("WHCO5", R, "reporter PER2-dLUC", "dex", "", "", "Mol Cancer Res 2020;18:1340", "abstract", "search snippet only", "esophageal squamous; same as HeLa")
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, COLS); w.writeheader(); w.writerows(rows)
print(len(rows), "rows,", len({r['line_name'] for r in rows}), "distinct names")
