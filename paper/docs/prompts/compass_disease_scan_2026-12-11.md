# Prompt: compass on the diseases read only superficially (disease scan), 2026-12-11

Read `CLAUDE.md` first and follow it throughout: pre-registration, numbers only from output files, long jobs through
`run.sh`, the worker budget, and never `pgrep`/`pkill` by pattern.

## Context

- **The pipeline is ready.** A478 (`exploratory/A478_full_rerun/`, results entry "A478 (scored 2026-12-11)") reran
  every ported result on the current `clocksync.compass` in paper mode: the three positive controls pass, 40 readouts
  agree, the 9 that differ have named causes. Its design questions (`exploratory/A478_full_rerun/QUESTIONS.md`,
  items 9-21) were answered by the user and implemented on 2026-12-11 (clocksync 814208d, 76f7634; analysis 4a51edb).
  What changed for this scan:
  - **Responsive gene sets:** when fewer responsive genes are expressed than there are clock genes, compass draws
    that family from `responsive_broad` and flags "responsive pool small". In A478 this hit the cell-type atlases
    (p23: 5 of 29 expressed) and moved 9 compartment calls from "not beyond gene sets" to "beyond". Panel tables
    have no responsive family at all (calls on the off-plane control only).
  - **Fast mode:** gene-set words rest on fewer than 100 sets and are printed with their rank and "provisional".
    Triage only; nothing is called from fast mode.
  - **Detection bounds** stop early once the detection rate is decided (same bound, shorter runs).
  - **Unbalanced covariates:** comparison rows and body verdicts end in "(unbalanced: <covariate>)" when a covariate
    stays above SMD 0.1 after matching. The reported estimate is then the default run plus the caliper companion
    (user's E1 decision).
  - **Anchors:** the A472 rule stays (anchors without a detected pattern are dropped when >= 3 remain); an anchor
    power check was tried and withdrawn by the user.
  - Open, not needed here: `COMPASS_GAPS_2026-12-11.md` (stratum list, `pairs_by`, acrophase null). Ask if one
    blocks a design; do not settle it yourself.
- **Diseases already read with compass (out of scope):** GTEx chronic conditions (E5: T2D, obesity, hypertension, IHD,
  COPD, depression, smoking), ventilation (E1), brain death (E6), psoriasis (E4), the A254 lesion series
  (periodontitis, osteoarthritis, carotid plaque, fibroid, hidradenitis) and the cancers (E3).
- **Every other disease was read with the A17 anchored model only.** A153 read coupling d* on stromal-vascular rows,
  and A165 phase, amplitude and noise on the same rows: every d* MDE was > 0.2, the median phase MDE 2.2 h, nothing
  was called. Single archive analyses added a few readouts (A14, A38-A45, A53-A55, A82, A167, A230). None had gene-set
  companions, parenchymal cells read on every axis, covariate matching, the exposure route, or the paired route within
  an endoscopy.
- **Aim.** (1) Find which of these diseases give a decidable, clock-specific answer on compass. (2) Keep testing the
  pipeline on new designs, with the A478 standard: run what a typical user would run, with no design-specific tweaks.

## Candidates

Inventory of 2026-12-11; donor counts are from the current tables (`common.data.load`).

### Tier 1: run if the power note allows

1. **Crohn's disease, ileum (IBDverse).**
   - Table: `ibd_ileum_genome` (all genes; twin of `ibd_ileum`, data note of 2026-11-17).
   - Arms: 242 healthy vs 117 Crohn's (65 inflamed, 52 uninflamed); age in decade bins. Check in the IBDverse
     metadata that both arms are endoscopic biopsies of living patients. Sex is in
     `inflammation_scout/E-MTAB-16986/individual_metadata.tsv` if the IDs map.
   - Donors per compartment: enterocyte 343, secretory 340, myeloid 334, stem 329, T 357, plasma 312, B 262, stromal
     106, endothelial 21.
   - Before: A14 (archive, free fit) stroma -0.20 [-0.46, 0.03], p 0.17; A153 not estimable (the learned rule gave
     fewer than 3 anchors).
   - Compass: its exclusion host already passes the gate in the healthy arm (A478 `output/e2a_ibd_ileum`: anchors
     enterocyte, myeloid, secretory, stem, stromal; c 0.71-0.78 for epithelium and stroma). This would be the largest
     single-cell disease contrast of the project.
   - Caveats:
     - the healthy gate's pairing z (38.0) is not above the responsive gene sets (159.3; E2a flag): check the
       specificity of the shared time in each arm before reading a contrast;
     - T and B show no shared time (uninformative): not targets.
   - Replication: `ia_crohn` (Gut Cell Atlas ileum, 39 vs 22; A153: both arm gates pass on stromal-vascular anchors).
     Panel only, so its calls are checked against the off-plane control alone unless a genome-wide table is built.
2. **Inflamed vs non-inflamed gut mucosa, bulk pairs (Crohn's and UC).**
   - Table: `gut_bulk_ibd` (6 series; A55 paired 563 patients in 4).
   - Before: A55 offset -0.35 h (p 0.03) on 14 genes, carried by NR1D1, not robust; no variance change. A82 core
     minus cue +0.22 h.
   - Compass: the paired route of E4 and the lesion series (`pairs={"lesional": "nonlesional"}`, `anchors=None`, one
     run per series), pooled as row 4.6. It adds the core-loop offset and the gene-set companions, in minutes.
   - Question: is there a gut counterpart of the psoriatic lesion delay (core loop -0.958 h, A460 reference row)?
     A tight null would make the delay skin-specific.
   - Blind status: 14-gene offsets NOT BLIND; core-loop offsets BLIND (grep the results to confirm none was
     computed).
   - Sensitivity: same-segment pairs (`same_segment`); the A55 composition genes (EPI / IMM).
3. **Inflamed vs non-inflamed biopsies of one endoscopy, single cell (TAURUS).**
   - Table: `taurus` (216 biopsies of 28 patients, 7 classes, `inflammation_score`, `patient`, `timepoint`).
     Build a genome-wide twin `taurus_genome` from `ibd/TAURUS/pseudobulk/pseudobulk_all.h5ad` (all genes, A45 class
     map), checked against `taurus` on the clock genes.
   - Design: biopsies of one endoscopy share the hour.
     - Proposed primary: `groups` = inflammation, `stratum` = endoscopy (patient x timepoint), `person` = patient
       (clocksync 5f3ad35: permutations keep a patient's biopsies together, the bootstrap draws patients).
       Permutations and intercepts then stay within an endoscopy; restrict to endoscopies with both states.
     - Companion: the paired route per class (the A53 design, absolute rather than host-referenced).
     - Secondary: `exposure` = `inflammation_score` within endoscopy.
     - Stage 5 does not apply (unit = biopsy); with `person=` compass skips it, the organ order and the timed
       amplitude itself and flags what still treats biopsies as independent (gate, stage-3 intervals, paired route).
   - NOT BLIND: A45 coupling (every class), A53 amplitude ratio, A230 epithelial offset, A420 endothelial loudness vs
     IFN-gamma. Blind: the gene-set companions, own noise, and offsets of the non-epithelial classes.
4. **Dilated cardiomyopathy and myocarditis (heart).**
   - Tables:
     - `heart_dcm` (Reichart, within study, 18 vs 50): proposed primary;
     - `heart_dcm_healthy` (cross-study, 45 vs 50): sensitivity;
     - `heart_myocarditis` (18 vs 24).
   - Cardiomyocyte, endothelial, fibroblast and mural are present in every donor.
   - Panel only (68 genes). A genome-wide table needs a Census pull of the source datasets (`_atlas` / `atlas_wg`
     builders, as for `heart_global`).
   - Before: A153's best-powered d* row (dcm_healthy fibroblast, MDE 0.232). A165, descriptive and against its
     registered sign: diseased endothelium was louder relative to its host (myocarditis log z2 +1.14, companion p
     0.001; DCM +0.64; pooled endothelial +0.409 [0.027, 0.792]). Testing it now is NOT BLIND.
   - A165's caveat: a quieter host raises z2, so the compass volume axis and the anisotropy flag decide whether the
     change belongs to the endothelium. The cardiomyocyte was never a primary.
   - Caveat: explant hearts vs donor hearts differ in procurement and host spread. Read d*, z2 and psi.
5. **MASLD (pooled liver snRNA).**
   - Table: `masld_pooled` (126 patients in 4 studies; 14 genes only). A genome-wide build is possible from the raw
     exports on disk (`masld/*`).
   - Arms: D1 58 vs 68; D2 (F0-2 vs F3-4) 82 vs 44; 20 living-donor controls.
   - Before: A44, coupling falls liver-wide and is not hepatocyte-specific, carried by the living-donor controls;
     A167, advanced fibrosis 0 of 12.
   - Proposed design: `exposure` = fibrosis stage, `stratum` = study, living donors excluded. Compass adds the gene-set
     companions and the volume and noise axes. NOT BLIND for coupling.
   - Caveat (A478 p23 liver, Census atlas): with hepatocyte zones as anchors, the gate did not beat the gene sets
     (step 1.4). Check which anchors `auto` picks here and whether the healthy-like arm's pairing beats the gene sets
     before proposing a coupling primary; a non-hepatocyte control (cholangiocyte, A43 / A44) stays the specificity
     companion.

### Tier 2: power note; run what passes it, otherwise descriptive or not run

- **Chronic kidney disease** (`kidney_sc_genome`, KPMP, 26 vs 37): check how source (KPMP 45 / UMICH 18) crosses with
  arm.
- **T2D islets** (`islets_genome`, 17 vs 17): the beta-cell clock in T2D. A153's stellate MDE was 0.671: likely
  descriptive.
- **Endometriosis** (`endometrium`, 25 vs 35; the GSE266265 export holds all genes). Menstrual phase as stratum (A11);
  A126 found a secretory-phase coherence collapse, A11 a stroma identity artefact.
- **Atopic dermatitis skin, single cell** (`skin_ad` 20 vs 42, `skin_ad_nonlesional` 20 vs 35): keratinocytes against
  the dermal host. This is the single-cell side of A347 (atopic lesions -0.26 h on 14 genes). A160 found psoriatic
  keratinocytes not testable at a similar size.
- **Lung fibrosis** (`hlca_fibrotic_genome` 198 vs 71, `lung_natri_genome` 40 vs 61): the Figure 5 T-cell panel
  (A5 / A17 / A98) has no compass version. A286: arm equals study outside 4 strata (97 donors); explants vs donor
  lungs. Run only if the user keeps the panel: it is a port, not a new disease.

### Tier 3: not run unless the user asks

| disease | reason |
|---|---|
| systemic sclerosis skin | control-arm gate failed in A153 (p 0.236); per-arm gate only, stop if it fails again |
| GSE266616 (Crohn's, 17 pairs) | host-only gate failed with 8 eligible patients (A230); gate only, as a blind replication of (3) |
| lupus | blood only (no coherent core clock) |
| Kong Crohn's | 6 cases |
| COVID (Delorey, Melms) | no controls procured like the cases (A109c descriptive) |
| psychiatric multi-region bulk | A253: not readable |
| Parkinson multi-region brain (`parkinson`, 24 vs 73, 41 region:class compartments) | CNS rules (A141); a contrast only after the controls' region pairing beats the companion gene sets (as A253 P253.0); pair-phase rules |
| kidney transplant GSE43974 | no graft id |
| rheumatoid arthritis | no data on disk (`ra/AMP_phase2` empty) |
| PDAC cachexia GSE133979 | 32 patients, two compartments; optional |

## Task

### 1. Inputs (no statistic)

1. Load each tier-1 and tier-2 design.
2. Write `output/inventory.csv`, one row per design:
   - donors per arm and compartment;
   - genes (genome-wide or panel);
   - covariate SMD before matching;
   - the anchors compass's `anchors="auto"` picks: the same rule called without a contrast (`clocksync.anchors`);
   - the number of responsive genes expressed (whether the broad pool will be used).
4. **Anchor-host specificity.** Note designs whose anchors are sub-states of one cell type (zones, subclusters of
   the same lineage). Their units come from the same cells, so random gene sets pair almost as strongly as the clock
   and "beyond gene sets" is hard to clear (A478 p23 liver: anchors hepatocyte CL / MZ / PP, pairing z 9-12 vs matched
   95th percentile 10-12; organ pairing z 2.3, flagged, although every hepatocyte zone's own pattern beat 198-200 of
   200 sets). Report this in the inventory; a flagged gate there is a design limit, not a weak clock. Do not change the
   anchor rule; ask the user if it blocks a primary (MASLD especially).
3. Build the genome-wide twins that tier 1 needs: `taurus_genome`, `masld_pooled_genome`, and the heart tables.
   - Follow the builder conventions: `common.data.save`, a twin check on the clock genes (maximum difference 0), and
     an INDEX entry.
   - Census pulls are processed matrices: PROVENANCE.md (URL, date, sha256), parsed with `python -I`, within the
     700 GB cap.
   - If a build fails, the design's calls rest on the off-plane control only (compass flag "off-plane only"). The
     design is then DESCRIPTIVE, not a primary.

### 2. Power note (blind: no contrast value computed)

1. Per-arm gate: `Dataset.gate` on each arm. Read only its p values and clock share. A design whose arm gate fails is
   uninformative (CLAUDE.md), not "decoupled".
2. Detection limits: `cs.compass(..., power_only=True)` per design (fast mode for triage). It gates each true arm,
   matches on the true labels, permutes the labels once within strata and persons (fixed seed) and keeps only design
   columns (`mde_<axis>`, `detectable`, `alpha_<axis>`, body `mde`, exposure `mde_<axis>`, paired `offset_mde_h`); no
   estimate is written. It replaces the scrambled-label workaround and step 1 (per-arm gates are in
   `settings.json` `arm_gates`). Use `clocksync.power` when a design is borderline.
3. Baseline coupling of each target: from the existing healthy fits (A478 E2a, A17 / A153), with no new per-arm
   reading.
4. Propose primaries against yardsticks taken from the project's own positive controls. The amendment fixes the final
   values:
   - coupling: detectable |d*| <= 0.32 (C1, liver clock knockout, -0.318);
   - volume: detectable log variance ratio <= 0.63 (E1, ventilated vs fast, -0.634; amplitude x0.73);
   - offset: detectable shift <= 1.0 h (psoriatic core-loop delay, -0.958 h).
   - Own noise: secondary only (no positive control).
5. Write `output/power.csv` and a short power note in the amendment.

### 3. Register, then checkpoint with the user

1. Write the amendment under the next free number (A479 or later) in `docs/registered_experiments.md`. Per design, it
   fixes:
   - table, arms, `stratum`, `covariates`;
   - targets and axes, passed to compass as `declared`;
   - the specificity companion of each target:
     - the gene-set companions (moments) always;
     - a `controls` compartment on the same permutations where biology gives one (as hepatocyte vs cholangiocyte in
       A43 / A44);
     - a call that does not beat its companions reads "not clock-specific", not an effect.
   - the multiple-testing family (Holm over the scan's primaries);
   - equivalence readings for powered nulls (the interval against the yardstick);
   - the blind status of every statistic: list what A14, A38-A45, A53-A55, A82, A153, A165, A167, A230, A347 and
     A420 already showed.
2. Covariates:
   - match on age (and sex where present);
   - any covariate above SMD 0.1 after matching (compass marks the call "(unbalanced: ...)") is rerun with
     `match_caliper=0.2`, and both estimates are reported (user's A478 E1 decision: default plus caliper companion);
   - procurement (living donor, explant vs donor, source / study) is matched or stratified, never regressed out
     (CLAUDE.md covariate rule).
3. **Stop and show the user the design table**: designs, primaries, thresholds, companions and blind status.
4. After their answer, commit the amendment, then score. Anything changed after scoring is post hoc (label E).

### 4. Score

- Public API only (`cs.compass`, `cs.pool`), `mode="paper"`, seed 0, `to_dir` into
  `exploratory/A479_disease_scan/output/<design>/`.
- Profile one tier-1 design first. A478 timings at 4 workers: lesion series 1-2 min; TCGA 1-6 min; atlas designs
  without groups 4-25 min (the p23 cell-type atlases 4-65 min, lung with 28 types the longest); GTEx group
  designs 50-115 min.
- Lanes as in A478 (`exploratory/A478_full_rerun/scripts/lane.sh`): `RUN_CAP_GB=.. paper/common/run.sh`, detached,
  with `paper/common/watch_jobs.sh 60` running in the background.
- Budget: at most 16 workers in total and about 120 GB summed `RUN_CAP_GB`. Check `paper/common/jobs.sh` for other
  sessions' runs first.
- Wait on explicit PIDs, `jobs.tsv` lines or output files.
- If a pooled test fails, show it per subgroup (series, CD vs UC, study) descriptively; do not drop it.

### 5. Report

- `output/report.csv`: one row per design x target x axis, with the estimate, interval, p, detectable change, the
  companion thresholds, the verdict word, and a paper label:
  - C, confirmatory;
  - R, registered on partly seen data;
  - D, descriptive;
  - E, exploratory.
- An entry in `docs/results_preliminary.md` with numbers from `report.csv` only. It states:
  - which diseases are now decidable;
  - which give an equivalence ("excludes a knockout-sized change");
  - which stay unreadable, and why (gate, power, procurement).
- `output/friction.csv` and `QUESTIONS.md` as in A478, for anything a new user would stumble on.

## Rules specific to this task

- **Data:** public datasets only. If a design takes GTEx as a reference, the GTEx rules of CLAUDE.md apply:
  aggregates only, and filter "GTEX-" from anything printed from logs.
- **Wording:**
  - compass's "no shared time detected (uninformative)" is never "decoupled";
  - coupling is compared at a common spread (d*) or on z2 / psi;
  - the core loop follows the CLAUDE.md gene-drop rule ("not decided: precision or the removed genes" unless the
    paired difference excludes 0).
- **Code:**
  - do not change scientific defaults (gate, anchor rule, test tiers, thresholds, K11 rules) without asking the user;
  - bug fixes in clocksync are fine, each with a test and the full suite run (`--ignore=tests/test_additions.py`),
    committed with the attribution line;
  - never touch the uncommitted clocksync files of another session: `.gitignore`, `pyproject.toml`,
    `tests/test_additions.py`, `src/clocksync/utils.py`, `tests/__init__.py`.
- **Git:** push after each commit (CLAUDE.md). If the push is refused, list the unpushed commits for the user.
- **Process control:** kill only by explicit PID.
- **Scope:** do not start Phase 8 (naming, tutorials, figures).
- **Ask the user first** for anything outward-facing, and before changing a registered decision.
- **Subagents:** may run clearly bounded lanes. Verify their numbers against the output files before they enter the
  docs.

## Pointers

- **Latest full use of compass:** `exploratory/A478_full_rerun/` (`scripts/rerun.py`, `lane.sh`, `report.py`,
  `QUESTIONS.md`, `output/friction.csv`).
- **Paired designs to copy:**
  - E4: `exploratory/A470_compass_port_check/scripts/e_cells.py`;
  - the lesion series: `exploratory/A475_compass_port_followup/scripts/p1_arrays.py`.
- **Tables and builders:** `common/datasets/INDEX_atlases.md`, `INDEX_bulk.md`, `INDEX_natexp_cancer.md`; the
  genome-wide inputs are in `$SCCC_DATA/atlas_wg/`.
- **The old disease scans:** `exploratory/A153_corrected_contrasts/output/` (`target_status.csv`, `mde_table.csv`)
  and `exploratory/A165_disease_readouts/output/`.
- **Earlier readings:**
  - archive: `/home/maxine/Documents/paychere/scCircadianCancer/docs/RESULTS_preliminary.md` (A14, A38-A45, A52-A55,
    A82);
  - `docs/results_preliminary.md` (A153, A165, A167, A230, A286, A347, A420, A451, A460).
- **Design arguments:** the `compass` docstring in `clocksync/src/clocksync/compass.py` (`groups`, `levels`,
  `exposure`, `pairs`, `controls`, `covariates`, `stratum`, `declared`, `match_caliper`).
