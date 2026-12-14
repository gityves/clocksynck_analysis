# liang2026circadian
**Ref:** Liang, Liu, Xu et al. (27 authors), bioRxiv 2026 (posted 29 May 2026, v1, not peer reviewed). DOI 10.64898/2026.05.26.726543. Type: biology (mouse) + human reanalysis. Lab: Brown (Dana-Farber) and Kellis (MIT / Broad).
**Source:** full text (bioRxiv PDF, main text and STAR Methods; supplement not read). Not in the Zotero export: quotes checked against a local text extraction of the PDF (2026-12-14); add the PDF to Zotero for `check_quotes.py`.

## Question and design
Does the circadian organisation of the tumour microenvironment align cancer cells and immune cells? Mouse: orthotopic 4T1
(TNBC-like cell line) in female BALB/cJ, single-nucleus multiome (RNA + ATAC) on CD45+ and CD45- fractions, 101,321
nuclei, 14 cell types; IF on n = 4 tumours per time point. **Sampling:** timed, four points only: "four circadian time
points (CT4, CT10, CT16, CT22) 11 days post-implantation" (Fig. 1A legend; the Methods say 10 days in LD then 24 h DD).
Human: reanalysis of "a single-cell transcriptomic dataset comprising 76 human TNBC samples" (Zhang et al., Cancer Cell
2025, chemotherapy and PD-L1 blockade); **sampling times not recorded**.

## Method (if any)
- Mouse rhythms: per-cell-type pseudobulk across the four CTs, DiscoRhythm (ANOVA filter, then 24 h cosinor). Genes are
  binned by acrophase (3 h bins). Cell-type "misalignment" = acrophase offsets of genes rhythmic in both cell types,
  "classified as Aligned (0–3 h), Mismatched (3–8 h), or Reversed (8–12 h)": a comparison of **output-gene phases**, not
  of the clock state of each cell type.
- Human phase: CYCLOPS 2.0 ordering on pseudobulks of CD4+ T, CD8+ T and myeloid cells only, with a seed set "constructed
  by taking the union of strongly correlated circadian genes identified in mouse CD4+ T, CD8+ T, and myeloid
  compartments" mapped to human orthologs; cell type as covariate; a per-patient Donor Internal Phase as the circular
  mean of the immune phases; "a 12-hour phase shift was applied to the predicted human DIPs". Cancer cells are not
  phased in humans. Assumes the samples span the cycle (ordering), yet the authors note the inferred phases "were
  non-uniformly distributed".

## Key results
- Mouse: 6,224 rhythmic genes across eight cell types, 2,912 in cancer epithelium (Results). "Notably, cancer epithelial cells exhibited global acrophase misalignment relative to" immune populations (Summary).
- "This analysis revealed an overall phase misalignment between cancer epithelial cells and both stromal and immune compartments" (Results, Fig. 3A); immune types are mutually concordant (CD8+ / NKT over 95 % of jointly rhythmic genes aligned).
- Three proposed axes: proliferation vs immune activation, antigen presentation vs T-cell recognition, PD-1 vs PD-L1 (Pdcd1 and Cd274 out of phase; IF n = 4 per CT).
- Human: "These results define a daytime-associated (active phase) immune-active state in human TNBC" (Results); a phase mismatch between myeloid antigen presentation and T-cell recognition programmes (Fig. 7L-M).
- Main claim: "Together, these findings establish intercellular circadian misalignment as a mechanism of tumor immune evasion" (Summary). No timing perturbation (shift, timed dosing, clock genetics) in the text read.

## Not addressed / limits
- Misalignment is read from acrophases of output genes per cell type; cell-type-specific output phases are expected even
  under aligned clocks (tissue-specific outputs), and the core-clock phase of cancer cells vs CAFs / immune cells is not
  compared in the text read. So the mouse result does not show that the cancer-cell **clock** is off the host's.
- Four time points for a 24 h cosinor; snMultiome replicates per CT not stated in the main text; 4T1 is a transplanted
  line (cultured cells, 10-11 days in vivo).
- Human part: phases inferred untimed from immune cells only, by an ordering method that needs cycle coverage, from
  hospital-hours surgical / biopsy samples (non-uniform phases acknowledged); lymphocytes carry little readable clock in
  human tumours (our A447: T / NK C 0.071, H447.1 FAIL with power), so the patient phase rests on weak clocks; the 12 h
  mouse-to-human shift is imposed. The human "misalignment" is myeloid vs T-cell output programmes; cancer epithelium vs
  immune is not tested in patients.
- Authors' limits: spatial organisation not studied; "considerable inter-individual variability" in humans; calls for
  methods "to infer each patient’s circadian rhythm".

## Link to us
- **Intro / cancer chapter claim(s):** the closest recent work to our claim that cancer cells are off the host's time (ledger 1.4, 1.5, 5.3c, 5.6). Mouse only for the cancer-vs-host part; it compares output phases, where we read each compartment's clock state against the same patient's stroma host (A440, A441, A447) and then test outputs against that state (A488, A491). Their human analysis is not comparable (untimed immune-only ordering under hospital hours, no cancer-cell phase).
- **Relation to clocksync:** background / contrast for the cancer chapter; cite as convergent mouse evidence that tumour epithelium and immune programmes are not phase-concordant, with the distinction clock state vs output phase stated. Not a priority competitor for the human result.

## Ideas
- Their mouse snMultiome (GEO "upon publication") is a **timed** positive check for our cancer claim: at four CTs, is the 4T1 cancer-cell core clock aligned with the CAF / endothelial clock (host) and do clock-target outputs follow the cancer clock (A488 logic)? Watch for the accession.
- The human source (Zhang et al. 2025 Cancer Cell, TNBC) may already be in or eligible for the A401 pool: check before any use (treatment timepoints per patient; open counts?).
