# Cancer and clock organisation: what we learned, what to re-read, what to test (2026-11-27)

Scope: every registered and post hoc cancer analysis to date (A97-A405; archive A17, A83-A87). Numbers are from
`results_preliminary.md` under the amendment named; claim wording follows the claims-ledger addendum of 2026-11-27.
Status: **A** registered, clock-specific, holds on the core loop or calibrated companions; **B** registered with a stated
limit, or post hoc; **C** descriptive or a lead. Draft for the PI; not reviewed.

## 0. Working picture (revised 2026-11-29 after A427-A436; the 2026-11-28 wording follows below for reference)

**Three-step arc (user, 2026-11-29; wording for the PI).**
1. **Bulk.** Tumours keep their patient's circadian time on average: tumour-normal clock pairing is present but varies by
   cancer type (A427: I^2 0.60; type differences not inherited from the tissue of origin).
2. **Zoom in.** The tumour stroma carries that time in every cancer type (A427 pooled z 3.00, 2.16-3.84; prediction
   interval 0.56-5.45). Cancer cells barely keep it (pooled 0.34, I^2 0); earlier per-cancer cancer-cell coupling was
   largely normal epithelium inside the tumour (A423). Lung adenocarcinoma is the exception (purified 0.56, z 2.33).
   Wording: "cancer cells do not keep the patient's time", not "have no clock": an autonomous but drifted clock is not
   separable from no clock with a host-referenced readout.
3. **A lead to a mechanism.** Cancer cells consistently lose PER1 (13 / 13 TCGA projects; single cell -0.664 vs adjacent
   epithelium, A431), not explained by stress (36 %), 17p13 copy loss (11 %), purity, daytime sampling (14 %) or the
   tumour environment (A432 E excluded at 0.40). A lower glucocorticoid-receptor programme accounts for it (A433: share
   0.94 single cell, 1.01 TCGA; NR3C1 -0.75); promoter methylation adds about 15 %, type-specifically (A434). But how much
   a cancer cell responds does not predict how well it couples (A436, MDE 0.111), so "less input" and "less time" are both
   properties of cancer cells that are not linked patient by patient: an open question, not a mechanism. A439: the lower
   glucocorticoid programme is tumour-wide (fibroblasts lose as much), so it is a property of the tumour bed, not of cancer
   cells; the stroma keeps time despite it. More cancer-cell-specific: NR3C1 and the depth of the PER1 loss.

**Out of the main text:** proliferation (A424), colder-louder (A426, A427 pooled -0.112), per-cancer cancer-cell coupling
(A423), PER3 (sampling, A430), methylation two-hit and clock-gain links (A435), glucocorticoid responsiveness as a
coupling route (A436). Clock readouts do not predict survival (A427 HR 0.977; A435 HR 0.990).

**Wording of 2026-11-28.** A tumour keeps its patient's circadian time. The tumour stroma carries it in every cancer resolved, fibroblasts most
faithfully (in phase with the patient's normal stroma, about 30 % quieter). Cancer cells keep it clearly in lung
adenocarcinoma, also after copy-number purification (A423); thyroid and kidney lean. Elsewhere, epithelium inside tumours
that keeps time is largely non-malignant: copy-number-normal tumour epithelium couples, called cancer cells do not
(colorectal, gastric; A423). Immune cells share a body-wide state with the stroma that stress-responsive genes share too;
lymphocytes carry no readable clock of their own. The TCGA proliferation gain loss is not purity, but it is not
clock-specific per tumour, vanishes within breast subtypes and did not replicate in CPTAC (A304r, A424): proliferation is no
longer a clock statement. The colder-louder lead did not replicate blind (A426; power about 0.5, estimate near zero).
Time-of-day signals in tumour immune programs are seen against the hospital clock, but whether they follow the patient's
internal clock cannot be decided with the time references we have. No clock readout predicts outcome beyond proliferation.

## 1. What we learned

### 1.1 The tumour keeps the patient's time (bulk, tumour-normal pairs)

| Finding | Evidence | Limit | Status |
|---|---|---|---|
| Tumour clock state pairs with the same patient's normal tissue | A138 H138.4: 0.365 vs null 0.122, matched q95 0.261 (517 TCGA pairs, 10 cancers); calibrated (A285, A320) | Core loop 0.252 < matched q95 0.275 (A336: at the line); only a dispersion of 2.4 h or more is detectable | A (14 genes), at the line (core) |
| Not carried by the non-malignant fraction | A138 H138.8: low- minus high-purity D +0.025 (MDE 0.16) | Falls to "not decidable" on the core (A336) | B |
| Published "uncoupling" is a sampling-window artefact | A265 (COFE says "uncoupled" in 7 of 10 coupled simulations), A267 (COFE's pairing is generic patient similarity) | - | A |
| "Disruption" scores coexist with pairing | A207 H207.1-2 PASS (CCD, Grabe order) in the tumours that pair | ΔR² negative for any gene set (in-sample phase) | B |
| Clock genes are lower in tumours, not uniformly | A221: PER1 -1.07, PER3 -0.74 log2; NR1D1 +0.38, NPAS2 +0.30; GTEx-as-normal designs exaggerate and invert ARNTL, NPAS2, NR1D1 | Levels, not rhythm | A |
| Per-cancer coupling to body time | A304 A3 (descriptive): LUAD 0.54, LIHC 0.38, KIRC 0.27, PRAD 0.26, BRCA 0.18, KIRP 0.12, THCA 0.11, COAD 0.06 | Leans on GTEx reliabilities | C |

### 1.2 Proliferation lowers how loudly the tumour expresses that time, not the time itself

| Finding | Evidence | Limit | Status |
|---|---|---|---|
| Gain falls, departure does not rise | A304: gain ratio 0.63 (Q_G -0.462, p 0.0055, below matched and responsive); core -0.668; departure Q_R -0.190 (power 1.00 for a doubling) | Not replicated in CPTAC-3 (A304r); per-pair slope not clock-specific, not purity, absent within breast PAM50 subtypes (A424) | C (descriptive) |
| Pairing drops with proliferation | A175: D +0.158 (TCGA, clock-specific); A186 CPTAC D 0.113, not clock-specific (90th / 85th percentile) | Replicates in size, not in specificity | B |
| Tumour-only coherence falls with proliferation or ER-negativity in some cancers | SCAN-B -0.123 / ER -0.343 (A127); METABRIC ER -0.229 (A166); LUAD -0.242 / -0.293 (A171); gastric -0.187 / -0.533 (A173) | Not pan-cancer (A172: -0.032, MDE 0.087); not METABRIC proliferation, not liver; damping vs rewiring not separable in bulk (A212) | A (where replicated) |
| Proliferation per se does not swamp a clock | Regenerating liver -0.027 (MDE 0.064, A211); no recovery on arrest (A168 -0.010, MDE 0.196; A196) | Moderate rises not excluded | B |
| Genomic states do not add beyond subtype | TP53, MYC, copy-number losses in TCGA (A210, A213, A215) vanish at matched subtype (A217); luminal A advantage +0.276 -> +0.101 after cis copy-number adjustment, not clock-specific (A224) | - | B |
| Where the gain loss sits is open | Tumour stroma not quieter in proliferating tumours, composition unchanged (A391, descriptive); malignant-cell tests not estimable (A187b, A188, A195, A214, A305) | Power and gates, not negatives | - |

### 1.3 Who carries the time inside the tumour (single cell)

| Compartment | Evidence | Status |
|---|---|---|
| Fibroblasts | A346: 0.686 / 0.683 (core), beyond matched, narrow and broad responsive. A387 full model: c 0.439 / 0.403, peak -0.07 h (-0.77 to 0.63), loudness 0.69 (0.51-0.86). Coupled in every cancer resolved (0.37-0.76, A387 note 1) | A |
| Endothelium | Beyond matched on 14 genes only (A346 core 0.510; A387 core c 0.481 < matched q95 0.515). Peaks before fibroblasts in normal organs, -0.49 h (-0.82 to -0.16), inside the matched band; tumours -0.26 / -0.87 h, descriptive (A389) | B / C |
| Myeloid, T cells | Pair with the patient's normal clock beyond matched (A227: 0.581, 0.539), not beyond responsive (A271). Myeloid coupling to normal stroma 0.229, amplitude 0.31 of fibroblasts, offset +0.07 h, not beyond responsive (A404) | B |
| Lymphocytes | No readable own clock (A281; A404: T/NK and B couple weakly, far below companions) | A (as a limit) |
| Cancer cells | Barely coupled overall: c 0.13-0.15, not beyond matched (A388); c 0.100 / 0.032, loudness 0.32 (A387). Per cancer: thyroid 0.392, kidney 0.330, LUAD 0.290 (z 2.37); breast 0.055, ovary 0.011, colorectal 0.004 (A401). LUAD 0.66 beyond matched (A388, descriptive). A423: loose labels carry coupled normal epithelium (Delta 0.095, Holm 0.030; called-normal vs called-malignant COAD 0.405 / 0.001, STAD 0.514 / 0.072); purified halves still couple in LUAD (0.56, z 2.33), THCA / KIRC lean | A overall; LUAD B (A423); others C |

### 1.4 Linking cells to bulk

- Cancer types whose cancer cells keep the tumour's time are those whose tumours keep a clock-shaped structure in bulk:
  A401 H401.2 PASS (secondary) rho 0.659, p 0.043 over 8 cancers; leave-one-out p 0.045-0.118 (fragile); standardised
  coupling against bulk pairing rho 0.667 (descriptive). **B**
- The purity-weighted model (stroma plus cancer cells) does not rank the cancers (H401.1 FAIL, rho 0.02): equal stroma
  terms dilute the cancer-cell term.

### 1.5 Immune context and time of day

| Finding | Evidence | Status |
|---|---|---|
| Louder stromal clocks go with colder, less myeloid tumours | A403 slope -0.102 (p 0.025, Holm 0.050: FAIL), beyond both companion families. A403b: shared across cancers (I² 0.13), not proliferation (-0.105 adjusted), core loop not decided (38.6th percentile of drops), not stromal inflammation (-0.019); myeloid share -0.083 with BRCA -0.419 and CESC -0.556 beyond companions | C (lead) |
| Composition does not follow the stroma clock phase beyond companions | A229 T/NK share (0.378 vs 0.302, borderline) not replicated: A402b excess 0.025 (MDE 0.073). Myeloid leans (excess 0.044, p 0.07); its shared peak hour across cancers is inside the matched sets (92.5th percentile, A402b addendum 1). Programs: A246 omnibus -0.121 (MDE 0.85) | B (bound) |
| Breast tumour programs follow the recorded hour of surgery | A146 H146.2: S 1.339, Holm 0.0012 (T-cell activation t 3.48, PD-1 3.22, MHC-I 2.15); T-cell and myeloid abundance do not | B (one cohort) |
| Hour vs internal time not decidable | A146 addendum 1: estimator error 1.86 h on a 10 h window; programs that follow the hour exactly would give S_internal 0.269 (90 % -0.317 to 0.844); observed -0.056 (18th percentile) | - |
| Stromal glucocorticoid state follows the clock phase | A402b D2: r 0.385 (p 1e-4), beyond matched, inside responsive (expected for rhythmic GC targets) | C |
| The preprint's human TNBC phase result is not supported | A140: immune compartments share a non-clock state (gate fails, clock share 0.025 vs null 0.028) | A (as a limit) |

### 1.6 Clinical readouts

- No clock readout informs outcome beyond proliferation: published signatures (A192), TimeTeller (A194), CYCLOPS
  magnitude (A193), our tumour signal (A191), treatment interaction (A198); hazard ratios 0.92-0.98. **A** (bounds)
- Endocrine therapy does not lower coherence (A168, A169). Anti-PD-1 (BIOKEY): no visible difference at about one SD
  (A405). The chronotherapy window cannot be read from TCGA or CPTAC pairs: the positive control fails (A249, A250).

### 1.7 Lessons of method that every next test must carry

1. **The time reference is the bottleneck.** Per-patient internal time (A200: Spearman 0.558; residual 1.86 h) and the
   single-cell host phases are noisy; a null against them bounds what the reader sees, not the rhythm (A146 addendum 1).
   State the expected attenuation with every internal-time test.
2. **Matched genes are necessary, not sufficient.** Immune pairings pass matched and fail responsive (A271, A404); the
   narrow responsive q95 needs placebo calibration (A285); the broad family is calibrated but lets a hormonal pulse
   through (A320).
3. **Core loop and the gene-drop null.** The tumour pairing is at the line on the core (A336). Random gene sets also share
   a phase across cancers (A402b addendum 1): cross-group phase agreement needs common-axis companions.
4. **Covariates.** Subtype and cis copy number confound tumour-group contrasts (A217, A224); check the direction of any
   purity imbalance (A304).

## 2. Earlier results that tools built since could update

Tools named here exist in `clocksync` (dates from its log) or in the analysis scripts (A304, A401, A402b, A146 addendum).

| # | Earlier result | Read then with | Tool now available | What the re-read would settle | Cost | Priority |
|---|---|---|---|---|---|---|
| U1 | A403 / A403b colder-louder (lead) | log host radius, GTEx waveform | phase harmonics removed from the radius (`elasticity.radius_covariance` with sampling-time covariates, A336c; ellipticity check of A400c) | whether the loudness differences are phase differences seen through a mismatched waveform (A402b: the myeloid share also leans with phase) | hours | high |
| U2 | A304 gain / departure (TCGA only) | A304 scripts, 517 pairs | the same readout on CPTAC-3 (713 pairs on disk, A186) | replication of the main-text proliferation statement in a second paired cohort | hours | high |
| U3 | A246, A402b, A146 part 2 (internal-time nulls) | host phase taken as exact | split-half host-phase reliability (`deviation` split genes), noise injection (A146 addendum 1), `simulate` with a mouse-sized infiltration rhythm at working-hours sampling | what these designs could detect on the true-phase scale: "no relation" vs "unreadable" | 1 day | high |
| U4 | A138 H138.4 tumour pairing (at the line on the core) | pooled pairing, 100 + trio drops | full model (`Dataset.fit`, attenuation `df`, d*), all 364 drops, broad responsive family, `deviation.incoherence` (patient dispersion in hours) | firm or settle the abstract's tumour sentence; a dispersion bound in hours | 1 day | high |
| U5 | A212 / A391 damping vs dephasing (not separable) | bulk plasmode; underpowered contrasts | `orientation` (radial vs tangential own variation, calibrated by simulation, A311) | whether cancer-cell clocks vary between patients in amplitude (damped) or in phase (robust oscillators, dephased) | 1 day | medium-high |
| U6 | A187b, A188, A195 cancer-cell clock and cell cycle (not estimable) | 8-17 early cohorts, malignant gate | A401 pooled table (12 cancers, 574 patients) restricted to cancers with coupled cancer cells; CoPhaser cell-cycle phase where median UMI > 1.5k; `contrast(host_prior='arm')` | whether cycling cancer cells are quieter or less coupled where cancer cells keep time | days | medium |
| U7 | A249 / A250 chronotherapy window (positive control failed) | bulk pairs | single cell with the stroma host in cancers with coupled cancer cells; fibroblast clock-controlled genes as positive control | whether malignant clock output is readable where cancer cells keep time | days | medium |
| U8 | A271 / A404 immune coupling (not beyond responsive) | narrow responsive q95 | placebo-calibrated p (A285), broad family (A320) | little expected change; completes the companion set | hours | low |
| U9 | Tumour-only coherence family (A127-A224) | coherence, matched sets only | core loop with 364 drops, responsive families, `decompose.signed_coherence` (sample-level offsets fitted out) | supplement robustness only; the main text uses A304 | 1 day | low |
| U10 | A191-A198 prognosis | tumour-only signal | per-pair gain or contribution on own normal | expected null beyond proliferation | - | not now |

**For `clocksync`** (useful beyond this project): the noise-injection null for a time reference, common-axis companions for
phase agreement across groups, and the A304 gain / departure readout live in scripts; moving them into the package is a
small task (part of the code hardening the PI schedules).

## 3. Hypotheses and analyses to test, ranked

Each is registered (with a power stage) before its data are scored.

**H1. Cancer cells keep time while they keep their lineage identity.** Links A401 to cell identity.
- Within coupled cancers, the per-patient cancer-cell coupling contribution against a differentiation score (LUAD: AT2
  program; THCA: thyroid differentiation score; KIRC: proximal-tubule program).
- Across cancers, cancer-cell coupling against the similarity of malignant cells to their normal epithelium.
- Precondition: split-half reliability of the per-patient contribution. A197 (bulk coherence vs an ES-like index, null)
  is a different readout.
- A positive result reads "lineage-dependent participation"; a null bounds it.

**H2. The patient's clock loudness reaches the tumour.** Connects the cancer chapter to the GTEx person volume (A360,
A361).
- A387 table, tumour and normal stroma per patient: amplitude elasticity of tumour fibroblasts to the patient's shared
  amplitude (`elasticity`), person-level radius covariance of normal and tumour stroma, glucocorticoid-target state of
  the normal stroma against tumour loudness.
- Also decides whether the A403 myeloid link is systemic (present in normal stroma) or local (tumour only).

**H3. Cancer-cell clocks are damped, not dephased** (U5). Orientation tilt of cancer cells against tumour and normal
fibroblasts. A radial tilt fits a gain loss without departure (A304); a tangential tilt points to phase scatter.

**H4. Proliferation lowers the amplitude of cancer cells where they keep time.** LUAD, THCA, KIRC: cancer-cell loudness or
contribution against the G2M index or the CoPhaser cycling fraction (U6). LUAD now has about 80 patients (A188 failed at
about 27). A single-cell counterpart of A304.

**H5. A304 replicates in CPTAC** (U2). Registered replication: gain ratio and departure, high vs low proliferation, both
companion families, core loop. The CPTAC pairing was scored in A186; its gain and departure were never computed.

**H6. The programs that follow the surgery hour follow the stroma clock phase.** T-cell activation, PD-1 and MHC-I (the
A146 leaders) against the tumour-stroma host in the pooled table, per program in r units (per-program MDE 0.053-0.075,
A402 power), after U3 has said what this time reference can detect.

**H7. Tumour stroma does not desynchronise locally.** Equivalence bound on tumour-fibroblast incoherence in hours against
normal fibroblasts (`deviation.incoherence`), with the psoriatic delay (-1.45 h, A183) as the size a local break reaches.
A clean statement for "where clocks break, they break locally".

**H8. The cell-to-bulk ranking replicates in new cancer types.** Extend the A401 ranking (fragile, 8 cancers) with at least
four cancer types that have an A83 value; data cap raised to 700 GB for tumour data (2026-11-26). Register before
downloading.

**H9. Hour vs internal time, decisively** (needs outside input).
- A second timed cohort: the REMAGUS biopsy times (outward request: user's decision).
- An internal inventory of public tumour cohorts with recorded collection times.
- The lab's Bieler 2014 time-lapse data for damping vs dephasing with division (PI question Q44a).

**Not recommended now:** prognosis re-reads (U10); further tumour-only group contrasts (subtype and copy-number confounding);
glioma (A247: precondition fails).

## 4. Suggested order and decisions

1. **Order:**
   - First the cheap checks of current claims: U1, U2 / H5, U3.
   - Then the new biology on data on disk: H2, H3, H1, H4.
   - H6 and H7 follow U3 and U4.
2. **PI:**
   - The cancer chapter wording (claims-ledger addendum 2026-11-27, rows 6.6, 6.10, 6.13-6.18).
   - Whether the stroma clause returns to the abstract. The core-loop re-test the story audit asked for is done (A346,
     A387): fibroblasts hold beyond all companions; endothelium does not.
3. **User:**
   - The REMAGUS request (outward-facing).
   - Downloads for H8.
   - Access to the Bieler data (Q44a).

## 5. Progress, 2026-11-27 evening (autonomous run on this plan)

| Item | Amendment | Outcome |
|---|---|---|
| U1 | A403c | The colder-louder lead is not a phase effect: on phase-free loudness -0.126 (p 0.006), beyond both families; loudness depends on phase less than random gene sets (4th percentile). The myeloid part weakens (-0.062). |
| U2 / H5 | A304r | The proliferation gain loss does not replicate in CPTAC-3 (ratio 0.89, p 0.16, power 0.97); the TCGA loss sits in cancer types CPTAC lacks. Section 1.2's first row drops to B. |
| U3 | A402c | Tumour-stroma host reliability 0.70 (phase error about 1.8 h). Composition rhythms of about 3-fold are excluded; 2-fold ones detected only at power 0.7. |
| H2 | A409 (+ addendum 1) | Withdrawn: the leverage (0.361) is what shared biopsy time produces (timing-only median 0.62; loudness not readable at this design, as MuTHER A366). The myeloid link stays local to the tumour stroma. |
| H1 | A410 | FAIL with power: lineage retention does not predict cancer-cell coupling within cancer types. |
| H4 | A411 | FAIL with power: proliferation does not predict cancer-cell coupling (coupled cancers lean negative, not significant). |
| H6 | A414 | FAIL x3: no A146 program follows the stroma clock phase beyond companions; T-cell activation leans (p 0.033, Holm 0.099), peak 15.5 h vs A146 13 h. |
| H3 | - | Not run: `orientation` reads random gene sets as strongly radial (A311), so it cannot separate damping from dephasing. |
| H7 | - | Not run: incoherence bounds are 1-3 h and not clock-specific even in GTEx (A259); 60-80 patients would not inform. |
| U4 | - | Not run: A336 already placed the trio drop (100 + trio); the full 364-drop null costs about 18 h here and would not change the core-vs-matched reading. |

**What changed in the picture.** The proliferation statement weakens to a TCGA, cancer-type-dependent observation, and the
single-cell tests find no proliferation or lineage dependence of cancer-cell coupling. One lead firms up: the tumour
stroma's loudness tracks immune coldness locally (A403c, A409 D409). The apparent sharing of loudness between tumour and
normal stroma (A409) is what shared biopsy time produces (addendum 1), as in MuTHER: a person-level amplitude factor is
still not shown in human biopsies. The composition-phase nulls now carry a size: about 3-fold rhythms excluded.

## 6. Scale, atlas and what the negatives bound (2026-11-28)

### 6.1 What was analysed

| Data | Size | Where |
|---|---|---|
| Single-cell tumours with stroma | 660 patients after deduplication (631 with a cancer label in the atlas), 51 sources (47 A388 cohorts, 11 GEO builds, 11 CELLxGENE datasets, BIOKEY), 19 cancer types | A388, A401-A422 |
| Single-cell tumours with adjacent normal | 34 cohorts (A227 list) | A227, A346, A387, A409 |
| Paired tumour-normal bulk | TCGA 517 pairs (10 cancers); CPTAC-3 713 pairs (8 types) | A138, A175, A186, A221, A249, A250, A304, A304r |
| Tumour-only bulk | TCGA 6,024 tumours (23 projects), SCAN-B 3,073, METABRIC 1,980, lung adenocarcinoma 885, gastric 983, liver 465 | A127-A224 |
| Timed and treatment cohorts | breast with recorded surgery hour (42), BIOKEY anti-PD-1 (31), POETIC and letrozole series | A146, A168, A169, A200, A405 |

About 14,000 bulk tumours and 660 single-cell patients: the largest analysis of circadian organisation in human tumours we
know of, and the only one at cell-type resolution against the patient's own clock.

### 6.2 Per-cancer atlas (descriptive assembly of scored outputs; `A401_cancer_timekeeping/scripts/atlas_table.py`)

| cancer | single-cell patients (cohorts) | cancer-cell coupling c (90 %) | z vs matched | cancer-cell amplitude / fibroblast | colder-louder slope (90 %) | TCGA pairs | TCGA tumour-normal corr | coupling to body time | TCGA gain ratio high / low prolif | CPTAC pairs | CPTAC gain ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| BLCA | 10 (4) | 0.00 (0.00 to 1.00) | -0.92 | 0.37 |  | 19 | 0.52 |  | 0.41 |  |  |
| BRCA | 112 (9) | 0.05 (0.02 to 0.18) | -1.52 | 0.31 | -0.22 (-0.43 to -0.05) | 112 | 0.32 | 0.18 | 0.51 |  |  |
| CESC | 20 (2) | 0.26 (0.03 to 0.41) | 1.15 | 0.97 | 0.17 (-0.50 to 0.62) |  |  |  |  |  |  |
| COAD | 71 (8) | 0.00 (0.00 to 0.12) | -0.78 | 0.10 | 0.04 (-0.24 to 0.28) | 41 | 0.21 | 0.06 | 1.93 |  |  |
| ESCA | 67 (3) | 0.15 (0.04 to 0.31) | 1.16 | 0.54 | -0.20 (-0.40 to 0.05) |  |  |  |  |  |  |
| HNSC | 16 (2) | 0.24 (0.00 to 0.60) | 0.72 | 0.86 |  |  |  |  |  | 61 | 1.02 |
| KIRC | 19 (1) | 0.33 (0.09 to 0.63) | 1.37 | 0.39 | 0.29 (-0.18 to 0.76) | 72 | 0.42 | 0.27 | 0.83 | 151 | 0.97 |
| KIRP |  |  |  |  |  | 32 | 0.29 | 0.12 | 2.11 |  |  |
| LIHC | 17 (4) | 0.15 (0.00 to 0.53) | -0.09 | 0.67 |  | 50 | 0.49 | 0.37 | 0.42 |  |  |
| LUAD | 82 (7) | 0.29 (0.17 to 0.41) | 2.37 | 0.52 | -0.19 (-0.40 to 0.06) | 58 | 0.49 | 0.54 | 1.11 | 215 | 0.92 |
| LUSC | 14 (2) | 0.06 (0.03 to 0.74) | -0.38 | 0.59 |  |  |  |  |  | 96 | 0.63 |
| OV | 47 (3) | 0.01 (0.00 to 0.13) | -0.93 | 0.36 | -0.09 (-0.39 to 0.18) |  |  |  |  |  |  |
| PAAD | 33 (3) | 0.17 (0.05 to 0.40) | 0.71 | 0.32 | 0.33 (-0.13 to 0.65) |  |  |  |  | 52 | 0.99 |
| PRAD | 42 (4) | 0.21 (0.05 to 0.45) | 0.65 | 0.69 | -0.34 (-0.61 to 0.02) | 52 | 0.43 | 0.26 | 0.54 |  |  |
| SKCM |  |  |  |  |  |  |  |  |  | 66 | 1.11 |
| STAD | 29 (3) | 0.07 (0.00 to 0.26) | 0.03 | 0.31 | -0.43 (-0.60 to 0.13) |  |  |  |  | 27 | 0.21 |
| THCA | 17 (4) | 0.39 (0.12 to 0.75) | 0.85 | 0.85 | -0.04 (-0.95 to 0.44) | 59 | 0.30 | 0.11 | 0.01 |  |  |
| UCEC |  |  |  |  |  | 22 | 0.08 |  | 0.82 | 45 | 1.03 |
| lung_mixed | 35 (6) | 0.23 (0.07 to 0.47) | 1.00 | 0.59 | 0.02 (-0.39 to 0.43) |  |  |  |  |  |  |

Columns: cancer-cell coupling to the tumour-stroma host and z against 200 matched sets (A401, 14 genes); cancer-cell
amplitude relative to tumour fibroblasts (A401); colder-louder slope (A403b D1); TCGA tumour-normal correlation and
coupling to body time (A304 A3, reproducing A138); gain ratio of high / low proliferation tumours, TCGA (A304) and CPTAC-3
(A304r). Small cancers have wide intervals; per-cancer values are descriptive.

### 6.3 What the negatives bound

| Statement | Size | Bound |
|---|---|---|
| Clock readouts carry no prognostic or treatment information beyond proliferation (published signatures, TimeTeller, CYCLOPS magnitude, our signal) | SCAN-B, METABRIC, TCGA | hazard ratios 0.92-0.98 (A191-A194, A198) |
| Proliferation does not lower coherence pan-cancer | 12 TCGA projects | T -0.032, MDE 0.087 (A172) |
| Subclonal heterogeneity does not lower coherence | 5,499 tumours | MDE 0.058 (A213) |
| Outside breast, subtypes do not differ | 2,388 tumours | MDE 0.025 (A219) |
| The TCGA proliferation gain loss is not general | CPTAC-3, 713 pairs | ratio 0.89 vs 0.63, power 0.97 (A304r) |
| Cancer-cell coupling does not follow proliferation | 560 patients | MDE 0.110 (A411) |
| Cancer-cell coupling does not follow lineage retention | 365 patients | MDE 0.141 (A410) |
| No composition rhythm against the stroma clock phase of about 3-fold | 543 patients | power 0.92-0.96 at 2.8-fold (A402b, A402c) |
| The immune programs that follow the surgery hour do not follow the stroma clock phase | 274-368 patients | per-program MDE 0.065-0.075 (A414) |
| Tumour clock and anti-PD-1 response | BIOKEY 31 | about one SD (A405) |
| Published claims tested at scale and not supported | COFE "uncoupled" (A265, A267); CYCLOPS human TNBC phases (A140); TimeTeller and CYCLOPS prognosis (A193, A194); clock-gene prognosis beyond proliferation (A192) | - |

### 6.4 Framing sentence (draft for the PI)

"Across 19 cancer types, about 14,000 bulk tumours and 660 patients at single-cell resolution, tumours keep their
patient's circadian time through the stroma; cancer cells join only in some cancer types; and no clock readout informs
outcome beyond proliferation."

### 6.5 Status of the colder-louder lead after the highlight checks (2026-11-28)
Holds for the stromal composite (phase-free -0.126; not composition, A416; not dilution, A422; timing unlikely, A403d);
the endothelial clock-specific part was an immune-RNA dilution artefact (A422) and the IFN mechanism is not supported
(A421); not reproduced within person in inflamed gut (A420). Post hoc on seen data: status C until a blind replication.

## 7. Progress, 2026-11-28 (review items 1-3)

| Item | Amendment | Outcome |
|---|---|---|
| Cancer-cell label audit | A423 | Normal epithelium inflates loose labels (Delta 0.095, Holm 0.030); purified cancer cells keep time in LUAD (0.56, z 2.33); THCA, KIRC lean, splits not validated. |
| Proliferation vs purity | A424 | Not purity (ABSOLUTE r 0.037 with proliferation); per-pair slope not clock-specific (21.5th matched percentile); absent within breast PAM50. Erratum: the A127 "purity" proxy is an infiltrate score. |
| Colder-louder blind replication | A426 | FAIL: -0.016 (p 0.41), 222 new patients, power about 0.5; status C, out of the main text; breast leans (-0.196). |

Data use: 445 split patients (A423), 472 TCGA pairs with DNA purity plus 713 CPTAC pairs (A424), 222 never-scored tumours
including 3 newly downloaded public sets (A426).


## 8. Progress, 2026-11-28 / 29 (meta-analysis, PER1 thread, glucocorticoid tests)

| Item | Amendment | Outcome (status) |
|---|---|---|
| Meta-analysis of the cancer arc | A427 | Stroma common (z 3.00, 2.16-3.84; PI 0.56-5.45); purified cancer cells 0.34, I^2 0; less-aberrant epithelium 1.00 beyond companions; colder-louder -0.112 (bounded); bulk pairing heterogeneous (I^2 0.60); not inherited from tissue of origin (H427.1/2 FAIL); PER1 lower in 13 / 13 projects, PER3, RORA 12 / 13; HR 0.977 (A / B) |
| PER1 / RORA deficit: stress, copy number, purity | A428 | PER1 adjusted -0.607 (-0.953 to -0.261); stress 36 %, cis copy number 11 %; purity-adjusted -0.809; RORA -0.576 / -0.767; PER3 not robust to purity (B) |
| Daytime sampling of a damped rhythm | A430 | PER1 -0.525 after removing sampling (14 %); RORA -0.563 (8 %); PER3 deficit 95 % sampling (B) |
| In the cancer cells? | A431 | Cancer cells vs adjacent epithelium -0.664, Holm 0.0001; vs normal epithelium of the same sample -0.260 (not decided); RORA not mapped (A) |
| Tumour environment on epithelium? | A432 | E -0.138 (-0.337 to 0.062), FAIL; 0.40 excluded: deficit mainly in cancer cells (A) |
| Glucocorticoid responsiveness | A433 | GC score -0.824, NR3C1 -0.75 in cancer cells; PER1 tracks GC (b 0.727); share 0.94 / 1.01; partial specificity (non-targets 0.09-0.16 TCGA, NR1D2 0.65 single cell) (A / B) |
| PER1 promoter methylation | A434 | Pan-cancer FAIL (0.408, inside companions); UCEC, LUSC, BRCA, PRAD; reversed THCA; expression falls with methylation (-0.202, Holm 0.0065); ~15 % of deficit (B) |
| Methylation follow-ups | A435 | All null: no 17p two-hit (-0.063), no link to clock gain (-0.080), no GR promoter silencing (0.061), epiTOC2 -0.042 (bounds) |
| GC responsiveness as a coupling route | A436 | Cancer cells vs own stroma -0.051 / NR3C1 -0.070 (MDE 0.111); GTEx tissues vs donor's other tissues -0.013 / +0.019 (MDE 0.034); across tissues not GC-specific; steroid natural experiment unpowered (22 users) (bounds) |
| Neighbours keep the GC response? | A439 | No: tumour fibroblasts lose as much (-0.557 vs cancer cells -0.533; R_fib 0.89), endothelium -0.373, normal tumour epithelium less (-0.151); NR3C1 leans cancer-cell-specific (DiD -0.577, descriptive); PER1 loss deeper in cancer cells (-0.62 vs -0.27) (B) |

**Open question for the chapter.** Cancer cells hear less of a systemic timing signal and do not keep the patient's time,
but the two are not linked between patients (A436). What synchronises the cells that do keep time (stroma; LUAD cancer
cells) is not decided: glucocorticoid responsiveness relative to the same person does not set it, and a body-wide shared
signal cannot be tested with relative scores.

| Purity paradox: stromal vs immune split; single-cell decomposition | A440 | Bulk gain follows neither stromal (0.018, H440.1 FAIL; scenario slope 0.147) nor immune fraction (TCGA, CPTAC-3); cancer cells outside LUAD loud but unaligned (z^2 ~ 0, psi 2-6x fibroblasts) (B / C) |
| Cancer cells alone: is their clock-gene variation clock-shaped? | A441 | Yes: pooled coherence 0.432 (16 cancers, 631 patients; companions q95 0.03; fibroblasts 0.806), robust to stromal ambient RNA; 8 / 16 cancers on their own (post hoc), none in COAD. With A440: cancer cells keep a clock of their own, off the patient's time |

**Tension to state in the chapter (A424, A138, A440).** Bulk clock gain does not follow tumour composition, yet single cells
locate the aligned signal in the stroma. Open: weakly aligned cancer-cell signal summed in bulk, or a tumour-normal shared
component beyond composition; and whether the cancer cells' unaligned variation is a drifted clock (clock-shape test).

**For the PI:** revised framing sentence and claims by category in §9 (2026-11-29).

## 9. Claims of the cancer chapter by category (2026-11-29; replaces CLAIMS_LEDGER_2026-11-03.md for the cancer chapter)

Status: **A** registered and robust; **B** passes with a stated limit (one cohort, at the line on the core, partial
specificity); **C** lead or descriptive; **bound** powered negative (size excluded). A444 (division history vs clock
organisation) scored 2026-11-29 (row 4.5). Numbers from `results_preliminary.md`.

### 9.1 Main arc: whose time does a tumour keep?
| # | Claim | Evidence | Status |
|---|---|---|---|
| 1.1 | Tumours keep their patient's circadian time (tumour clock state pairs with the patient's normal tissue) | A138 0.365 vs matched q95 0.261 (517 TCGA pairs); core at the line (A336) | A / core at the line |
| 1.2 | Pairing strength differs by cancer type, not inherited from the tissue of origin | A427 I^2 0.60; H427.1/2 | B |
| 1.3 | The tumour stroma carries the patient's time in every cancer resolved, fibroblasts most faithfully | A427 z 3.00 (2.16-3.84); A387 fibroblast peak -0.07 h, loudness 0.69 | A |
| 1.4 | Cancer cells do not keep the patient's time, except in lung adenocarcinoma | A427 purified 0.34, I^2 0; A423 label audit; LUAD 0.56, z 2.33 | A overall; B LUAD |
| 1.5 | Cancer-cell clock genes covary between patients with the clock's phase relations (clock-consistent covariation), largely independent of the patient's time | A441 C 0.432 (631 patients; companion q95 0.03; fibroblasts 0.806), robust to stromal ambient RNA; aligned to the patient only in LUAD (A440). A446: running clock vs one clock-shaped axis not decidable (iota 0.552, above the uniform-phase range, inside the one-axis range; descriptive) | A (covariation); "a running clock of their own" not shown (A446); "off the patient's time" rests on A440 (host-residual check partly informative: 0.76 vs fibroblasts 0.53 retained) |
| 1.6 | Cancer cells are loud but unaligned | A440 Part B: z^2 ~ 0, psi 2-6x fibroblasts | C |
| 1.7 | Colon exception: no coherent cancer-cell clock while normal and copy-number-normal epithelium of the same tumours keep one | A445: 0.016 vs 0.743 / 0.632; paired p 0.071; not mismatch repair | C |
| 1.8 | The organisation of tumour timekeeping is shared across cancer types: stromal-vascular cells (fibroblasts, endothelium, mural) carry a coherent clock aligned to the patient, myeloid cells partly, lymphocytes none, cancer cells clock-consistent covariation without the patient's time | A447: C fibroblast 0.806, endothelium 0.696 (H447.1 PASS), mural 0.685, myeloid 0.277, T / NK 0.071 (H447.1 FAIL, power 0.98), B 0.029; median coupling 0.57-0.62 stroma, 0.33 myeloid, 0.13-0.16 T / NK and cancer cells; per-cancer map 7 x 16; organ dependence of the cancer-cell deficit not resolved (H447.2); paired epithelial loss 0.443 vs fibroblast 0.083 (43 patients, descriptive) | A (endothelium, T/NK); C (map) |

### 9.2 Clock-gene levels: the PER1 thread
| # | Claim | Evidence | Status |
|---|---|---|---|
| 2.1 | Clock genes are lower in tumours, not uniformly (PER1, PER3 down; NR1D1, NPAS2 up) | A221 | A |
| 2.2 | PER1 is lower in every cancer type, beyond stress, cis copy number, purity and daytime sampling | 13 / 13 projects (A427); adjusted -0.607 (A428); sampling 14 % (A430) | A |
| 2.3 | The PER1 deficit sits in the cancer cells | A431 -0.664 (Holm 0.0001); environment effect excluded at 0.40 (A432) | A |
| 2.4 | Promoter methylation silences PER1 in some cancer types only (about 15 % of the deficit) | A434 (BRCA, LUSC, PRAD, UCEC); pan-cancer FAIL | B |
| 2.5 | PER1 is not a two-hit tumour suppressor at 17p13 | A435 -0.063 | bound |
| 2.6 | PER1 methylation is not linked to the tumour's gain on the patient's time | A435 -0.080 | bound |

### 9.3 Glucocorticoid signalling
| # | Claim | Evidence | Status |
|---|---|---|---|
| 3.1 | Cancer cells have a lower glucocorticoid-target programme and NR3C1; PER1 tracks it | A433 -0.824 / -0.75; share 0.94-1.01; partial specificity | A / B |
| 3.2 | The lower programme is tumour-wide: fibroblasts lose as much and still keep time | A439 -0.557 vs -0.533 | B |
| 3.3 | NR3C1 loss and the depth of the PER1 loss lean cancer-cell-specific | A439 DiD -0.577; PER1 -0.62 vs -0.27 | C |
| 3.4 | Glucocorticoid responsiveness does not set how well a cell keeps the patient's time (tumours, GTEx) | A436 MDE 0.111 / 0.034 | bound |
| 3.5 | Stromal glucocorticoid state follows the clock phase | A402b r 0.385; beyond matched, not responsive | C |

### 9.4 Proliferation and division
| # | Claim | Evidence | Status |
|---|---|---|---|
| 4.1 | Proliferation per se does not swamp a clock | A211, A168 | B |
| 4.2 | The TCGA proliferation gain loss is not a clock statement | A304, A424, A304r (CPTAC 0.89, power 0.97) | bound |
| 4.3 | Cancer-cell coupling does not follow proliferation or lineage retention | A411 MDE 0.110; A410 MDE 0.141 | bound |
| 4.4 | Division history (epiTOC2) does not lower clock gain | A435 -0.042 | bound |
| 4.5 | Division history does not lower clock organisation (coherence) either | A444 TCGA Delta -0.003 (power 1.00; 4,849 tumours); single-cell copy-number proxy 0.018 (descriptive) | bound |
| 4.6 | Genomic states add nothing beyond subtype | A210-A217, A224 | B |

### 9.5 Composition and the purity paradox
| # | Claim | Evidence | Status |
|---|---|---|---|
| 5.1 | Bulk clock gain does not depend on purity | A424 -0.022 (power 0.994); A138 H138.8 | B |
| 5.2 | Nor on the stromal or immune fraction separately (not immune dilution) | A440 stromal 0.018 (vs 0.147 predicted), immune -0.040; CPTAC-3 | bound |
| 5.3 | Open tension: single cells place the aligned signal in the stroma, bulk gain ignores composition | weak aligned cancer-cell signal vs tumour-normal shared component, not separated | open |

### 9.6 Immune context and time of day
| # | Claim | Evidence | Status |
|---|---|---|---|
| 6.1 | Myeloid and T cells pair with the patient's clock beyond matched, not responsive genes | A227, A271, A404 | B |
| 6.2 | Lymphocytes carry no readable own clock | A281, A404 | A (limit) |
| 6.3 | Composition does not cycle with the stromal clock phase (about 3-fold resolution) | A402b / c, power 0.92-0.96 | bound |
| 6.4 | Breast tumour immune programmes follow the recorded hour of surgery | A146 S 1.339, Holm 0.0012 (one cohort) | B |
| 6.5 | Hour vs internal time not decidable with current references | A146 addendum, A414 | limit |
| 6.6 | Colder, less myeloid tumours have louder stromal clocks | A403 / A403b; blind replication failed (A426) | C, out of main text |

### 9.7 Clinical
| # | Claim | Evidence | Status |
|---|---|---|---|
| 7.1 | No clock readout predicts outcome beyond proliferation | HR 0.92-0.99 (A191-A194, A198, A427, A435) | bound |
| 7.2 | Endocrine therapy does not lower coherence; no visible link with anti-PD-1 response | A168 / A169; A405 (about 1 SD) | bound |
| 7.3 | The chronotherapy window cannot be read from paired bulk | A249 / A250 (positive control fails) | limit |

### 9.8 Published claims tested and not supported
| # | Claim | Evidence | Status |
|---|---|---|---|
| 8.1 | Published tumour "uncoupling" is a sampling-window artefact | A265, A267 | A |
| 8.2 | "Disruption" scores coexist with pairing | A207 | B |
| 8.3 | The human TNBC phase result is not supported (immune compartments share a non-clock state) | A140 | A (limit) |

### 9.9 Framing sentence (revised draft for the PI; supersedes §6.4)
"Across 19 cancer types, about 14,000 bulk tumours and 660 patients at single-cell resolution, tumours keep their
patient's circadian time through the stroma; cancer cells keep clock-consistent covariation of their clock genes but
not the patient's time (except in lung adenocarcinoma); and no clock readout informs outcome beyond proliferation."
The core of the chapter is 1.1, 1.3, 1.4 and 1.5; the PER1 thread (2.2, 2.3) is a robust observation with an open
mechanism; sections 9.4 and 9.7 bound what the clock does not do; 9.8 corrects the literature.

### 9.10 Literature check (2026-11-29; `paper/docs/literature/tumour_clock_novelty_2026-11-29.md`, key DOIs resolved)
No paper found showing (a) stroma keeping the patient's time while cancer cells do not (Shilts 2018 speculates; Broadberry
2018 measures tumour epithelium without stroma) or (c) a tumour-wide, stroma-included loss of the glucocorticoid response
(Shen 2020: bulk dexamethasone-responsive genes down, no cell types). (b) Cancer cells desynchronised from the patient:
bulk only (COFE 2025, PLoS Biol; Vasilyev 2026 bioRxiv TimeTeller, not peer reviewed), without cell-type separation or a
per-patient host. Closest single-cell work scores gene sets per cell type (Qin 2026, Int J Surg), no phase or host.
Colon: Chun 2022 (Sci Adv) matched normal / tumour colon organoids, tumour organoids arrhythmic or low amplitude and
clock-gene correlations lost in the same patients' tumours: consistent with A445. Opposite direction to note: Damato
2025 (Cancer Cell), glioblastoma clocks entrain to the host through glucocorticoids. No paper links mitotic age to clock
coherence. The search could not read several full texts; "first" claims stay "to our knowledge".

## 10. Does the cancer cells' own clock tick? (2026-12-16, discussion with the user after A498 / A499)

**Claim proposed for the chapter.** Cancer cells keep a ticking clock of their own, loosely or not at all set by the
patient's time. The evidence that it ticks is indirect, but the alternative needs a hold that has not been found.
The only timed human tumour data are bulk (GSE233242 breast, 42 patients, recorded surgery hour 08-18 h; A200): the
tumour bulk follows the hour as well as the normal tissue (Spearman 0.517 vs 0.528). That shows the tumour bulk
(stroma included) keeps the patient's time; it does not resolve the cancer cells' own clock.
- **Clock-shaped states are not resting states.** A clock that stops by itself (damping, loss of BMAL1 activity) settles
  at its low-amplitude centre, where clock genes vary between patients without the clock's phase relations. Cancer
  cells instead vary between patients with the 14-gene healthy relations (A441: C 0.432 vs tumour fibroblasts 0.806,
  above matched and responsive companions). A state on the cycle moves unless an input holds it; holding each tumour at
  a different point of the cycle would need a patient-specific cue, and the cues tested do not set the state (A495:
  hypoxia, mTORC1, Wnt all fail).
- **Outputs follow with healthy offsets.** Clock outputs follow the cancer state with the healthy phase relation
  (A488 H488.1; A498 set level: BMAL1 ChIP targets, D-box motifs, phase agreement with GTEx 0.353). Healthy offsets
  include the delays of a moving system (an output peaks hours after its driver); a clock held still would let them
  settle onto the current drive. Supporting, not decisive (phase estimates are coarse).
- **Shared within a tumour, different between patients** (A486: cross-half C_x 0.434, half-difference C_d 0.038): cells
  of a tumour share one state. Needed for, but on its own not specific to, ticking.
- **Detached = not set by the patient, not independent of it.** After removing the patient's time cancer cells keep 0.76
  of their clock-shaped coherence vs 0.53 for tumour fibroblasts (A441 post hoc), and their coupling to the stromal host
  is 0.162 (A447), at the same host spread as the stroma. Some patient time remains (A488 H488.2). A clock that ticks
  but is loosely pulled by the patient has offsets clustered around the patient's phase: its spread across patients is
  wider than the host's without having to cover the whole cycle.

**Spread over the cycle (A499, not decided).** Under hospital hours the host states are centred on a misplaced centre
(the mean of a daytime arc, not the clock's centre), so some stretching along the arc is expected (user, 2026-12-16).
A499 asked whether the host cells of the same tumours show this daytime stretch and the cancer cells do not: both tests
fail. The pooled host index is 0.194 (close to the simulated full circle) because per-cancer host stretches point to
scattered clock times (fibroblasts 1.8-9.7 h); the cancer index 0.466 (robust SD 0.216) fits both a full circle and a
12-h arc. Stretch of the cancer states seen in A498 post hoc E2 lies on the imprecise axis of the 14-gene projection
(2.8 / 14.8 h), so it is not by itself evidence of a daytime arc.

**Open.** The clock's speed (period) and whether it ticks continuously or is reset by events (stress, surgery) need
timed tumour data (Liang 2026 mouse 4T1, timed). Wording to avoid until then: "a free-running clock covering the full
cycle".
