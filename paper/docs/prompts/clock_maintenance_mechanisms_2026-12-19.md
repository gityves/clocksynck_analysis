# Prompt for an agent: what do the cancer-cell differences teach about how cells maintain a clock? (written 2026-12-19)

You work with the user on one question: **what are the intrinsic and extrinsic factors that let a cell keep a clock
pattern and follow the person's time, and what do the differences between cancer types, and between cancer cells and
their own stroma, tell us about them?** You build a mechanistic synthesis from results already in hand and the
literature, then propose registered tests. This prompt is a map. It authorises reading, synthesis and drafting. It does
not authorise any scoring run: draft amendments and let the user decide which to register and run.

## Read first

1. `CLAUDE.md` (pre-registration, statistics, gene drops, covariates, long jobs, data, git) and the memory index, in
   particular `specificity-wording`, `gene-set-null-design`, `amplitude-needs-clock-structure`,
   `bulk-is-cell-population`, `driven-oscillator-highlight`, `failed-pooled-go-descriptive` and `blinding-purpose`.
2. `paper/docs/STORYLINE_2026-12-18.md`: the compass table (manifestations), §3 (damped oscillators driven by systemic
   cues; two routes to desynchrony), §6 (the tumour bed: stroma in phase at lower volume, weaker glucocorticoid signal),
   §7 (cancer cells), Discussion.
3. `paper/docs/METHOD.md`: coupling, volume (shared rhythm), own noise, offset, the fit4 axes ("shared", "variance"),
   and section 3b (damped driven oscillator).
4. The results entries (`paper/docs/results_preliminary.md`) of every amendment you cite, with their src CSVs. Every
   number you write comes from an entry or its CSV, never from this prompt or memory.

## The observations to explain (check each against its entry)

**Across cancer types, cancer cells against the fibroblasts of the same tumours** (A524, A513, A526):
- In all 10 cancers read, cancer cells share less with the patient than their fibroblasts (A524 H524.1). The size
  ranges from about 0 (lung adenocarcinoma) to large (colorectal, ovary, breast, oesophagus).
- Clock specificity is **undecided** (H524.2 fails on Z; in estimate units the loss is larger than in 98 % of off-plane
  planes and every responsive set, post hoc). Write "not shown to be clock-specific", never "not clock-specific".
- Against healthy parenchyma, random gene sets lose as much (A453): part of the loss is a general disengagement.
- Two routes by axis (A524 post hoc, D): **noisier** (own variance up: CESC, ESCA, OV, BRCA) against **quieter** (a
  smaller shared imprint, no extra variance: COAD, STAD, PAAD, LUAD).
- Registered classes (A513): oesophageal cancer cells keep a coherent clock **detached** from the patient (the cohort is
  mostly squamous, A525); pancreatic cancer cells are **coupled**; colorectal, breast, ovarian and cervical cancer cells
  are **unpatterned**; gastric, lung adenocarcinoma, mixed lung, thyroid and liver are unresolved.
- Colorectal: the adjacent normal epithelium and the copy-number-normal tumour epithelium are patterned, while the
  cancer cells are not (A445). This is the one in-tissue contrast of a lost pattern.
- The cancer-cell clock state is tumour-level, not cell-level (A486), and it is shared across sites of one tumour,
  but only at gene-set level (A494).
- Where cancer cells keep a clock, their outputs follow it (A488, A491, A517b; supplement).

**What is excluded as a per-patient cause** (each failed with power; read the entries for MDEs):
- proliferation, lineage retention, division history (A410, A411, A444);
- hypoxia, mTORC1, Wnt (A495);
- glucocorticoid responsiveness and NR3C1 relative to the own stroma (A436);
- tumour-private expression variation (A526: within cancer types it does not set the loss; across types it is larger
  where the loss is noisier, D);
- in bulk, at matched molecular subtype: MYC amplification, aneuploidy (FGA) and TP53 loss (A210, A213, A215, A217).

**Extrinsic signals already characterised:**
- The glucocorticoid-target programme is lower across the whole tumour bed, in fibroblasts as much as in cancer cells
  (A439); it accounts for the PER1 deficit (A433). Being common to both compartments, it cancels in the A524 contrast.
- Healthy tissue references: structural cells carry the body's clock and lymphocytes carry none, though they share
  glucocorticoid and immediate-early states (§2, A275); louder organs follow body time more closely (§3); intensive care
  quiets organs by removing drive (§5); psoriatic lesions shift through a local cue (§5, A518); the fetal heart and
  kidney are not yet patterned while adrenal cortex and lung are (§4).

## The question, made concrete

Use the damped driven oscillator frame (METHOD 3b), read over a population of cells (`bulk-is-cell-population`):
coupling to the person depends on (i) the drive reaching the cell (extrinsic), (ii) the gain with which the cell's clock
genes answer it, (iii) the oscillator's own integrity and damping (intrinsic), and (iv) private variation that adds own
noise. For each observation above, ask which of these it constrains. Examples:
- **Detached (ESCA)**: integrity kept (coherent pattern), gain or drive lost. What intrinsic state keeps a clock coherent
  while it ignores the systemic drive?
- **Unpatterned against patterned neighbours (COAD)**: integrity lost in the cancer cells, while the same niche keeps it
  in normal epithelium, so a cell-intrinsic loss. Which clock components or regulators differ (dosage, mutation,
  chromatin, E-box competitors, differentiation state)?
- **Quieter against noisier cancer types**: one is a lower gain under the same drive, the other dilution by
  tumour-private variation. Is the split a property of the cell of origin (inherited) or of transformation (acquired)?
- **Cancer cells against their own stroma in one bed**: the stroma keeps the patient's time under the same weaker
  glucocorticoid signal. What lets a fibroblast keep coupling where a cancer cell does not: receptor repertoire
  (beyond NR3C1), cell contacts, the vascular niche, metabolic state, temperature sensing?

## What to deliver

1. **A synthesis document** `paper/docs/CLOCK_MAINTENANCE_2026-12-XX.md`:
   - a table of observations, each with its source amendment, label (C / R / D / E) and what it constrains (drive, gain,
     integrity, private noise);
   - candidate intrinsic and extrinsic factors, each with the evidence for and against from our results and from the
     literature (cite primary papers; check every reference). Separate what our data show from what they only allow;
   - the healthy and disease contexts that act as natural experiments for each factor (fetal organs, lymphocytes,
     intensive care, psoriasis, tumour stroma, cancer cells).
2. **Draft amendments** for the two or three most decisive tests, written to the house standard: hypothesis, units,
   statistic, null, gene-set companions, power rule fixed before any estimate, readings for every branch. Do not commit
   them to `registered_experiments.md` before the user agrees. Candidates to weigh, not a list to run:
   - **Cell of origin (inherited or acquired).** Do the healthy counterparts of these epithelia, in atlases with a
     stromal host, already differ in coupling in the same order as their cancers (A524)? That needs per-organ healthy
     epithelium with fibroblasts in the same donors; check availability first (A453 has four organ pairs).
   - **Integrity markers in the unpatterned cancers.** Clock-component dosage (copy number at clock loci, BMAL1 / CLOCK /
     CRY / PER levels relative to the healthy counterpart), clock-gene mutations (TCGA), E-box competitors. Read the
     gene-drop rule first: dropping genes is not evidence that they carry an effect.
   - **Niche (extrinsic).** Does a cancer cell's coupling follow how much of the tumour's stromal-vascular state it
     shares outside the clock (paracrine coupling), within cancer types?
3. **A short answer in chat**: what the cancer differences teach about clock maintenance, at the strength the evidence
   allows, and which test would move it most.

## Rules that matter here

- **Cross-cancer comparisons have about 10 units.** They are descriptive unless a registered test with its power note
  says otherwise. Prefer within-cancer, per-patient designs (244 patients in A524 units), and state the MDE.
- **Specificity.** Every new contrast reports the off-plane and responsive families on the same permutations; a failed
  specificity test is "not shown clock-specific".
- **Covariates.** Purity, depth, cell number, cohort and chemistry can change rhythm strength; balance or stratify them
  (A513 strata), do not only regress them out.
- **Unpatterned compartments are never called detached**; a failed gate is uninformative.
- **ESCA histology.** The single-cell ESCA call is squamous, the TCGA ESCA bulk pairs mostly adenocarcinoma (A525).
- **Compute.** At most 6 workers per amendment, the project budget in `CLAUDE.md`; long jobs through
  `paper/common/run.sh`; never pgrep / pkill by pattern.
- **Data.** Public processed matrices only; GTEx per-donor data stay aggregate; downloads are parsed with `python -I`,
  never executed. New datasets need the user's agreement and a `PROVENANCE.md` row.
- **Outward-facing steps** (data access requests, emails to authors): draft only, ask the user.
- Do not start Phase 8 (figures, naming, hardening, tutorials).
- Commit docs with the attribution lines and push `main` after every commit.
