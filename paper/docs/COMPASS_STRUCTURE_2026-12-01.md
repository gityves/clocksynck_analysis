# Compass structure (2026-12-01): a paper built on the manifestations of internal desynchrony

Prompt: `prompts/compass_structure_2026-12-01.md`. This is a draft for the user and the PI; nothing in it is agreed. Part A
of the ledger, the abstract draft, RP and RE are unchanged, and every change to them is proposed here instead.

Sources:
- Numbers come from the claims ledger (`PAPER_BUILD_2026-11-30.md`), which cites their CSVs. Part A2 rows are cited by
  number (4.5); chapter rows are cited as "ch5 row 3" or "T32".
- The one number the ledger lacks, A408, is read from `exploratory/A408_cell_sampling/output/tests.csv`.
- Classes follow ledger A1:
  - C: confirmatory;
  - R: registered on partly seen data;
  - D: descriptive;
  - E: exploratory.

**Wording, pending the PI.**
- The PI's ruling of 2026-10-30 keeps "internal desynchrony" for phase offsets.
- On 2026-12-01 the user widened the term into an umbrella: internal desynchrony manifests in several ways, and the
  phase shift of mouse work is one of them.
- This document uses the user's wording. The Summary and the titles are also given in the phase-only wording (D1).

## 1. Figure 1: the manifestations compass

**Files and status.**
- Script: `presentation/scripts/compass_manifestations.py`, written as plain SVG.
- Outputs, in `presentation/figures/compass_scheme/`:
  - `compass_hallmarks.{svg,png}`, the clean version;
  - `compass_hallmarks_examples.{svg,png}`, with one example per manifestation, for discussion.
- It replaces the row drawn by `compass_scheme.py`, which was refined and kept as a superseded draft.
- It is the ring version the prompt asked for as `compass_ring.py`, under another name.
- The context grid of prompt task 1, step 3, is not drawn (D8).

**How to read a compass.** Each compass reads one compartment against the body's time (north), across persons:
- the needle's direction is the compartment's phase (offset arg z);
- the needle's length is its volume (relative amplitude |z|);
- the fan is its spread across persons.

Grey is the reference and blue is the condition. The centre plane holds the magnitudes: shared rhythm |z|²V against own
noise 2ψ. Coupling c = |z|²V / (|z|²V + 2ψ) falls towards the top left (METHOD 3b). Phase is read on the compass faces.

| manifestation | what moves | readout | the paper's example (ledger row, class) |
|---|---|---|---|
| unpatterned (entry question) | the clock genes do not covary in the clock's phase relations: there is no clock to read | the gate fails; coherence C stays within companions the fetal heart, C 0.032 across 72 fetuses, a clock of half the adult size excluded (A243, R; kidney C 0.017, three quarters excluded; brain at its null before birth, above it from infancy, A239, descriptive), against the adrenal, lung and liver, which pass (6.1, 6.2). Lymphocytes, own clock below about 0.7 of the fibroblasts' not excluded (2.2, C / R). Both are states with no clock to read, not losses; a negative cannot tell no clock from phases alike in every fetus (A237 limits) |
| quieter | shared rhythm falls; own noise stays | z2 falls at the same ψ | intensive care: shared rhythm about 1.9-fold lower, own noise unchanged (3.3, C, 14 genes; 4.1, R). Tumour fibroblasts: 0.685 of normal stroma's volume (5.1, C; not split into shared rhythm and own noise) |
| noisier | own noise rises; shared rhythm stays | ψ rises at the same z2 | none in the ledger. Obesity's coupling lean (4.3, not decidable) is not yet split into shared rhythm and own noise (`prompts/lung_dedup_obesity_2026-12-01.md`, part 2) |
| detached | the shared rhythm is lost; the clock genes stay coherent between persons | z2 near 0, ψ large, C beyond companions | cancer cells: C 0.432, against 0.806 in fibroblasts (5.3, R). In four cancers, z2 0.000-0.064 against matched 0.105-0.259, and ψ 1.7-6.9 times their fibroblasts' (T32, D). Head and neck and cervical cancers do not fit (T32). The loss is not clock-specific (5.0, A453). Lung adenocarcinoma is the exception (5.3, E) |
| steady | nothing, at stated limits | equivalence bounds | diabetes and ageing (4.3, R / C; 4.4, C); lesions outside skin keep time (4.6, C) |
| shifted | the compartment keeps the body's time at an offset | arg z | psoriatic lesions, about 1 h behind uninvolved skin (4.5, R; the A308 rule is E) |
| reordered | organs keep a shared clock in a changed order | organ-pair arrangement D_rho | brain death (4.2, R; origin E) |
| dispersed (not drawn, user 2026-12-01) | the cells of one tissue disagree in phase | not read at the pseudobulk | Discussion (weak point 3; A408) |

**Proposed legend.** "Manifestations of internal desynchrony.
- Each compass reads one compartment against the body's time (north), across persons. The needle's direction is the
  compartment's phase, its length is its volume, and the fan is its spread across persons. Grey, reference; blue,
  condition.
- The centre holds magnitudes: shared rhythm against own noise. Coupling falls towards the top left.
- Direction is read on the compass faces, where the shifted and reordered manifestations act.
- Top left: is there a clock to read? When the clock genes do not covary in the clock's pattern (unpatterned), nothing
  further is read. This is not a loss of coupling."

**Two label fixes (D6), applied 2026-12-01 (user): noisier reads "not seen at our limits"; detached reads "cancer cells: shared state lost, clock included".**
- The examples variant lists obesity under "noisier", although its lean is not split into shared rhythm and own noise.
- It lists cancer cells under "detached" without saying that their loss is not clock-specific.

## 2. Titles and Summary

### Titles

| # | title | it commits the paper to | risk |
|---|---|---|---|
| 1 | Manifestations of internal circadian desynchrony in human organs | the umbrella wording, with the compass as the paper's concept | needs D1. A reviewer may ask whether the set is complete (weak point 2); manifestations are alternatives, not stages (weak point 9), so no claim that a tissue shows them all |
| 2 | Disease quietens human organ clocks but rarely shifts them | the main message, true under either wording | "rarely" rests on two contexts against the steady and quieter rows; "quietens" holds for intensive care and tumour stroma, not for every disease |
| 3 | Organ clocks fall out of step in several ways, read within the same people | the concept and the method's edge, without the term | the weakest hook; "several ways" needs Figure 1 to land |
| 4 (**chosen, user 2026-12-01**) | Human organ clocks take shape before birth and fall quiet, rarely out of step, in disease | the lifespan (before birth to disease) and the main message; true under either wording ("out of step" = phase, without the term) | "take shape" holds for adrenal, lung and liver, not heart, kidney or brain (the Summary names the organs); it claims a pattern, not an oscillation, so it does not depend on Q43; "fall quiet" holds for intensive care and tumour stroma, not every disease |

### Summary

**Version 3** (abstract draft, unchanged; 148 words):
> Misalignment between organ clocks may contribute to disease but has never been measured within the same people.
> Reading each tissue against the person's other tissues needs no sampling times. Across [N] donors, organs and their
> clock-carrying cells share one body time but express it at different volumes. In four mammals, louder organs follow
> it more closely. Organs behave as damped oscillators that differ mainly in how strongly the body drives them, not in
> their own noise. Disease mostly changes volume, not time: intensive care and tumour stroma lower it; diabetes and
> ageing, predicted from mice to desynchronise organs, change neither detectably. Time moves in psoriatic lesions (about
> 1 h behind uninvolved skin) and in brain-dead organ donors, whose organs share a clock in a new order. Tumour stroma
> keeps the patient's time; cancer cells' coordinated clock genes do not. Before birth, the adrenal already carries a
> clock-like organisation.

**Compass-first** (umbrella wording; 148 words; redrafted 2026-12-01 to match title 4, lifespan order):
> Internal desynchrony may contribute to disease. Clocks could shift, quieten or grow noisy; none has been measured
> within the same people. Reading each tissue against the person's others needs no sampling times. Across [N] donors,
> organs and their clock-carrying cells share one body time at different volumes. In four mammals, louder organs
> follow it more closely; organs behave as damped oscillators that differ mainly in drive, not own noise. Before birth,
> the adrenal and lung already carry the clock's pattern, below adult size; the heart does not. Disease mostly changes
> volume, not time: intensive care and tumour stroma lower it; diabetes and ageing, predicted from mice to shift
> organs, change neither detectably. Time moves in psoriatic lesions (about 1 h behind uninvolved skin) and brain-dead
> donors, whose organs share a clock in a new order. Tumour stroma keeps the patient's time; cancer cells' coordinated
> clock genes do not.

**Changes against version 3.**
- The first two sentences are new.
- The before-birth sentence moves after the healthy baseline (lifespan order, as the title) and names the lung (6.2,
  R) and the negative heart (A243, R: a clock of half the adult size excluded). The liver is left out: not robust
  (6.2). "Below adult size": C at half to three quarters of the adult's (A242, A243). "The clock's pattern", not
  "oscillation" (Q43; the timescale bound is E).
- Tightenings to make room; no claim changes:
  - "the person's other tissues" becomes "the person's others";
  - "share one body time but express it at different volumes" becomes "share one body time at different volumes";
  - the four-mammal and oscillator sentences are joined; "how strongly the body drives them, not in their own noise"
    becomes "mainly in drive, not own noise" ("drive" is the body's drive on the organ, as in the Introduction);
  - "and in brain-dead organ donors" becomes "and brain-dead donors".
- Under the umbrella, "predicted from mice to desynchronise organs" becomes "predicted from mice to shift organs". Mice
  predict a phase shift, and every manifestation is now a form of desynchrony.
- "Quieten" stays British in the draft; Cell copy-edits to US spelling.

**Phase-only wording** (150 words), if the PI keeps the 2026-10-30 ruling:
- The first two sentences read: "Misaligned organ clocks (internal desynchrony) may contribute to disease; clocks could
  quieten or grow noisy. None has been measured within the same people."
- "desynchronise" stays as in version 3.

## 3. Introduction outline

1. **Desynchrony has been treated as one thing.**
   - Clocks in nearly every tissue are kept in step by the body's rhythms. When they fall out of step (internal
     desynchrony), disease is thought to follow.
   - The idea comes from mouse misalignment experiments: restricted feeding, shifted light, high-fat feeding, ageing.
     There it means organs running at different times.
   - In humans the evidence is indirect: shift-work epidemiology and single-tissue phase assays. References still to be
     collected and checked.
2. **Internal order has several axes.**
   - A compartment read against the body's time has a phase, a volume and a fidelity across persons, and organs have an
     order among themselves.
   - A tissue can therefore fall out of step by being shifted, reordered, quieter, noisier or detached (Figure 1).
   - The manifestations point to different causes: a local cue, a lost drive, or a damaged or competing clock.
   - A synchrony score that correlates organs reads volume as much as time, because coupling follows volume (3.1;
     ch1 row 10).
3. **None of these has been read within the same people.**
   - Human tissue is sampled once, at an unknown or hospital hour.
   - Population orderers (CYCLOPS, CHIRAL, TEMPO) infer a phase that mixes the person's time, the sampling hour and the
     tissue offset. They lose the organ map when sampling covers only part of the day (1.1, R).
   - Single-tissue assays (BodyTime, TimeSignature) read one tissue.
   - Comparing organs within a person needs a reading that does not depend on the hour.
   - Do not cite simulations at half a cycle: A145 failed (ledger A5).
4. **Reading each tissue against the same person's other tissues.**
   - Shared offsets cancel, so no sample needs a time.
   - A model-free gate first asks whether there is a clock to read.
   - Each manifestation has its own readout (section 1).
   - The readings match known times (1.1, 1.4) and see a person's clock state, not their genome (1.2).
5. **What the compass shows, context by context.**
   - Health: one body time at threefold different volumes. Louder organs follow it more closely, and organs behave as
     damped oscillators that differ mainly in drive, not in own noise.
   - Before birth: the adrenal already carries the clock's pattern.
   - Disease: mostly quieter (intensive care, tumour stroma) or steady (diabetes, ageing, lesions outside skin).
     Shifted only where a local cue acts (psoriatic lesions) or behaviour is shifted (3.5). Reordered in brain death.
     Detached in cancer cells.
6. **What it means.**
   - A shift, the form that mouse work made the default, is rare in human disease: one local lesion (4.5).
   - The commonest change is quieter. In intensive care it is a lost drive with the clock's own noise intact (3.3).
   - Chronic disease leaves the drives aligned, so time holds (abstract outline, item 6).
   - Separate manifestations call for separate readouts in clinical studies.

## 4. Sections and figures, by context

| section | contexts | manifestations read | figures |
|---|---|---|---|
| 1. Compass and method | none | all (scheme); the method's validation on phase | 1, S1 |
| 2. Healthy baseline | GTEx fast deaths, four mammals, cell atlases | the reference on every axis: pattern, phase, volume, coupling | 2, 3 |
| 3. Before birth | fetal atlases | pattern | 4 |
| 4. Systemic states | night shift, intensive care, brain death, diabetes, ageing, obesity | shifted, quieter, reordered, steady | 5 |
| 5. Local lesions | psoriatic, atopic and other lesions | shifted, steady | 6 |
| 6. Tumours | 16 cancer types | every axis in one tissue: pattern per compartment, quieter, detached | 7 |
| 7. Discussion | none | dispersed (single cells); the lung; cancer cells' general loss of shared state | none |

The tables below give, for each figure:
- what each panel shows;
- the manifestation or axis it speaks to;
- the ledger row and class;
- the existing presentation script that draws it, if any (`presentation/scripts/`);
- main figure or supplement.

### Figure 1. The compass and how it is read

| panel | shows | manifestation / axis | ledger (class) | script | level |
|---|---|---|---|---|---|
| A | the manifestations compass (clean) | all | none (scheme; examples in section 1) | `compass_hallmarks.py` | main |
| B | reading a tissue against the same person's other tissues: clock plane, host, \|z\|, arg z, c = z2 / (z2 + 2ψ) | readouts | METHOD 2-3 | `projection.py`, `fit.py`, `outputs.py` (slides M1, M4); reduce to one panel | main |
| C | the gate: is there a clock to read? | unpatterned | ch1 rows 6-7 (C) | `gate.py` | main (small) |
| D | in hospital hours the orderers lose the GTEx organ map; clocksync keeps it (0.945 against -0.417 to -0.165); over the whole day the clock-gene orderers nearly match it | phase (method) | 1.1 (R) | `gtex_organ_map.py`, `gtex_sweep.py` | main |
| E | untimed offsets equal known ones: living skin layers (-1.58 h untimed against -1.98 h timed); mouse colon and aorta cell types | phase (method) | 1.4 (C / R) | `living_timed.py`, `celltype_controls.py` | main |

Figure S1 holds the rest of the method:
- the out-of-window truth (A123c H123.5 FAIL) and the failed simulation advantage (A145), ch1 rows 2 and 5;
- the gate and companion calibration, ch1 rows 6-12;
- the living person against their own cell line (1.2, `living_tissues.py`);
- the hours between two biopsies (1.3, no script);
- the surgery hour (`living_patients.py`, A200);
- baboon offsets (`baboon_offsets.py`, descriptive);
- the mouse positive controls (`positive_controls.py`, A111 and A129).

### Figure 2. The healthy reference: one body time, many volumes

| panel | shows | manifestation / axis | ledger (class) | script | level |
|---|---|---|---|---|---|
| A | the organ map over the whole day, read untimed (the reference for Figure 5) | phase | 1.1, whole day (R) | `reference_map.py` | main |
| B | the clock-carrying cell types of an organ keep its time within about an hour (spread 0.8-1.6 h) | phase | 2.3 (R) | `celltype_faces.py`, `celltype_organs.py` | main |
| C | organs express the body's time at about threefold different volumes, not set by composition | volume | 2.1 (D) | `organ_gain.py`, `organs_composition.py` | main |
| D | structural cells share the organ's clock state beyond random genes; lymphocytes carry no readable clock but share the systemic state | pattern / unpatterned | 2.2 (C / R) | `celltypes_health.py` | main |
| E | persons differ in a clock volume shared by their organs | volume (person) | 2.4 (R) | `person_loudness.py` | main or supplement |

Supplement:
- the blood exception (`blood_exception.py`);
- the systemic state (`systemic_state.py`);
- the cross-species volume ranking (`species_gain.py`, A384; not an A2 row).

### Figure 3. Coupling in health: louder organs follow the body's time more closely

| panel | shows | manifestation / axis | ledger (class) | script | level |
|---|---|---|---|---|---|
| A | coupling against volume in four mammals, beyond random genes (rho 0.745 human, 0.503 baboon, 0.629 sheep, 0.477 mouse) | coupling, volume | 3.1 (R; mouse C) | `organs_species.py` | main |
| B | each organ's departure from the body's time has a nearly fixed size | coupling | basis of 3.4 (descriptive) | `organs_departure.py` | supplement |
| C | with known times (baboon), an organ's own clock noise grows far less than its volume (b_t 0.219, -0.010 to 0.420), unlike its rhythmic output genes (clock 0.226 against a median of 0.729 over output sets; 0 of 109 as low) | quieter, not noisier | 3.2 (C) | `organs_timed.py` | main |
| D | the model: a driven damped oscillator; its fingerprint slopes are 0 for drive, 0.5 for damping and 1 for readout scale | the plane's two directions | 3.4 (frame E; tests C) | none (new scheme, METHOD 3b) | main |

The in-organ test of the model (3.3, intensive care) is drawn in Figure 5C, where its context sits.

### Figure 4. Before birth: some organs carry the clock's pattern, others are unpatterned

| panel | shows | manifestation / axis | ledger (class) | script | level |
|---|---|---|---|---|---|
| A | what the coherence test checks | pattern | none (scheme) | `fetal_geometry_scheme.py` | main (small) |
| B | organ by organ: adrenal, lung and liver carry the pattern, at half to three quarters of the adult size; heart, kidney and brain are unpatterned at designs where adult tissue passes (heart C 0.032, half the adult size excluded) | pattern / unpatterned | 6.1 (C), 6.2 (R), A243 (R), A239 (R; brain trajectory descriptive) | `development.py` | main |
| B2 | the fetal adrenal's clock genes, core loop included, covary between fetuses in the clock's pattern, replicated blind (C 0.592; core loop 0.803) | pattern | 6.1 (C) | `fetal_clock.py` | main |
| C | not one slow factor (two dimensions), not composition | pattern | 6.1 (C) | `fetal_clock.py` | main |
| D | the fetal lung carries the signal layer; the liver is not robust | pattern | 6.2 (R) | `fetal_signal.py` | supplement |
| E | inside the adrenal: detected in the cortex, not in the medulla | pattern | descriptive (not an A2 row) | `fetal_adrenal_regions.py` | supplement |

Fetal samples carry no sampling times and no body time is estimable (A241), so only the gate is read: pattern present or unpatterned. The fetal size (C at half to three quarters of the adult's) is not the volume axis: C mixes amplitude with the phase spread between fetuses, and A240 leaves both open, so the adrenal is not placed under "quieter". Whether the adrenal's pattern is intrinsic or driven by hormones (A266: the single-cell cortex core loop alone, 0.417, is not significant) does not change its place: either way the clock genes covary in the clock's pattern. The pattern is measured directly; its timescale only under an assumption. If fetal clock mRNAs
live about as long as adult ones (about 1 h, the A339 literature lifetime), the pre-mRNA-to-mRNA lead bounds the input's
period from below (A338): liver at least about 22 h, adrenal core loop at least about 24 h, adrenal 14 genes at least
about 7 h; at least about 10, 11 and 3.6 h if the estimator under-reads the lead about 2-fold, as on Greenwell. So
hourly pulses are excluded in liver and the adrenal core loop, conditional on the lifetime; class E, because the 1 h
lifetime was registered after the leads were seen and A339's own test failed (ledger A3). A slower-than-6 h input is
what the paper can say, conditionally; a 24 h period is not shown. Open: autonomy against a maternal drive. Q43 fixes
the wording.

### Figure 5. Systemic states

| panel | shows | manifestation / axis | ledger (class) | script | level |
|---|---|---|---|---|---|
| A | conflicting drives: after a 12 h behavioural shift, the muscle clock turns about 4 h (core loop) and keeps 0.38-0.56 of its excursion, while its outputs follow behaviour | shifted and quieter, in living people (the positive control for shifted) | 3.5 (R) | `nightshift.py` | main |
| B | intensive care lowers clock volume, clock-specifically | quieter | 4.1 (R) | `icu_amplitude.py` | main |
| C | the loss in intensive care is a lost drive: shared rhythm about 1.9-fold lower, own noise unchanged (κ -0.054, -0.141 to 0.245) | quieter (drive) | 3.3 (C) | none (new: the plane, with each tissue's move) | main |
| D | brain death: organs keep a shared clock in a changed order (D_rho 0.621 against matched q95 0.092), at the volume of ventilated donors (ratio 1.05) | reordered (with B: order and volume dissociate) | 4.2 (R; origin E) | `pair_phases.py`, `intensive_care.py`, `organs_groups.py` | main |
| E | chronic disease moves neither time nor volume at stated limits (phase bounds 0.2-1.1 h); obesity leans towards lower coupling (d* -0.122, -0.209 to -0.036; not decidable) | steady (obesity a lean) | 4.3 (R / C) | `chronic_disease.py` | main |
| F | with age, clock and output amplitudes do not fall once death type is balanced (1.038, 0.995-1.083) | steady | 4.4 (C) | `ageing_sex.py` | main or supplement |

Supplement:
- the intensive-care detection limits: only a single-organ shift of about 6-7 h is detectable (ch5 row 3, D);
- the compression of pair phases (ch5 row 5);
- the loss is largest in the loudest organs (ch5 row 10, D);
- outputs gain shared rhythm (ch5 row 9, D);
- brain-death robustness (A318, A336 part 4, A377);
- mouse conflicting feeding (ch5 row 41);
- the re-alignment time (ch5 row 38, E).

### Figure 6. Local lesions

| panel | shows | manifestation / axis | ledger (class) | script | level |
|---|---|---|---|---|---|
| A | psoriatic lesions run about 1 h behind the same person's uninvolved skin on the core loop: discovery (-0.96 h), held-out series (-0.907 h, p 0.002, 5 of 6 negative) and a blind cohort (-1.00 h) | shifted | 4.5 (R; the A308 rule E) | none (new) | main |
| B | more than atopic lesions (-1.25 h on 14 genes, -0.75 h on the core loop) | shifted (specificity) | 4.5 (R) | none | main |
| C | lesions outside skin keep the person's time (+0.01 h, MDE 0.69 h); their clock variance falls, at the line (ratio 0.66; ch6 row 21) | steady (quieter at the line) | 4.6 (C) | none | main |

Supplement:
- the pre-mRNA delay (ch6 row 26, R);
- the calibration of the psoriasis rule (ch6 row 25);
- keratinocytes not resolved (ch6 row 32, D).

Dropped: hidradenitis (ch6 row 29).

Option: the figure is small; it could join Figure 5 as "disease in the body and in lesions".

### Figure 7. Tumours: every axis in one tissue

| panel | shows | manifestation / axis | ledger (class) | script | level |
|---|---|---|---|---|---|
| A | transition: a tumour keeps the healthy organ's family order of coupling except the parenchyma (0.54 healthy against 0.16 in cancer cells); at a common spread that fall is matched by random genes (A453) | detached, not clock-specific | 5.0 (D) | none (new) | main, descriptive |
| B | inside tumours, stromal-vascular cells carry a coherent clock in nearly every cancer (fibroblasts 0.806, 13 of 13); myeloid cells partly (0.277); T/NK and B cells none | pattern per compartment (unpatterned lymphocytes as in health) | 5.3b (C / D) | `tumours.py`, slide 6.1b, to rebuild on A447 | main |
| C | tumour fibroblasts keep the time of the patient's normal stroma (peak -0.07 h), about 30 % quieter (0.685) | quieter, phase kept | 5.1 (C) | `tumours.py` (A387 panel) | main |
| D | the stroma shares one clock state across cancer types (pooled z 3.00; 10 of 14 cancers on 14 genes, 2 of 14 on the core loop) | coupling within the tumour | 5.2 (C) | none | main or supplement |
| E | cancer cells keep coherent clock genes (C 0.432) but not the patient's time; z2 near 0 with large own noise; the spread across cancers (C 0.02-0.81, c 0.00-0.39); lung adenocarcinoma the exception | detached | 5.3 (R; bound), T32 (D), T51 (D / E) | `tumours.py` (in part) | main |

Supplement:
- the per-cancer matrix (T51);
- PER1 lower in every cancer type (5.5);
- no readout predicts outcome beyond proliferation (5.4);
- colon cancer cells against copy-number-normal epithelium (T33, D);
- running clock not decidable (T30, D);
- the proliferation and lineage bounds (T34, C).

Two things block this figure:
- `tumours.py` slide 6.1a still draws "express less of it as they proliferate" (A304). That is superseded (A304r FAIL
  with power; T38), so the slide must be rebuilt before use.
- Gap 12, the duplicated lung patients, touches panels A and E. No lung number is final until the erratum rerun.

### Discussion (section 7)

- **Single cells (dispersed).**
  - The pseudobulk reads a population, so "quieter" includes cells falling out of phase with each other.
  - The own term is not cell sampling (A408 H408.2 PASS: excess 0.0004, 90 % upper bound 0.0067).
  - No clock-specific incoherence among the cells of a sample is detected (H408.1 FAIL: s² 1.30 against companion q95
    2.05). This is one atlas (lung).
  - Dephasing and per-cell damping cannot be told apart with public data (A334).
- **The lung is distinct** (A9). The pattern was collected post hoc, so write it as a question.
- **Cancer cells disengage from the tumour's shared state in general** (5.0, A453, A9). The clock is one case of that
  loss, while the clock genes stay coherent between patients (5.3).
- **Why disease quietens rather than shifts.**
  - Chronic disease leaves the drives aligned (4.3, 4.4).
  - Time moves where drives conflict (3.5) or a local cue acts (4.5).
  - Each manifestation predicts a mechanism: a lost drive gives quieter, a local cue gives shifted, and a damaged clock gives
    noisier. Noisier was not seen in the contexts tested.
- **Limits**: post-mortem organs, one brain-death resource, reanalysis only (weak points 1 and 7).

## 5. Coverage of the ledger's main claims (A2)

Every A2 row has a place, and none is dropped.

| row | claim (short) | class | compass | place | note |
|---|---|---|---|---|---|
| 1.1 | orderers lose the organ map in working hours; clocksync keeps it | R | method (phase) | Fig 1D; S1 | travels with A123c and A145 (ch1 rows 2, 5) |
| 1.2 | a living person's organs share a clock state their cell line lacks | C / R | method (negative control for coupling) | S1 | narrow responsive family not decidable |
| 1.3 | the clock state turns with the hours between two biopsies | C | method (phase) | S1 | no script |
| 1.4 | untimed offsets equal known ones | C / R | method (phase) | Fig 1E | the perturbation controls are A111 and A129 |
| 2.1 | organs at about threefold different volumes | D | volume | Fig 2C | write "threefold"; blood and testis outside it |
| 2.2 | structural cells share the organ's clock; lymphocytes have no readable clock | C / R | pattern / unpatterned | Fig 2D | lymphocyte bound about 0.7 of fibroblasts |
| 2.3 | cell types keep the organ's time within about an hour | R | phase | Fig 2B | tighter than random genes only in lung (heart marginal) |
| 2.4 | persons differ in a clock volume shared by their organs | R | volume (person) | Fig 2E or S | partly PER1 / PER2 / NR1D1 in sheep and mouse (A449); a GTEx-size volume excluded in living women (A368) |
| 3.1 | louder organs follow more closely, in four mammals | R / C | coupling, volume | Fig 3A | baboon at the responsive line |
| 3.2 | with known times, own noise grows far less than volume | C | quieter, not noisier | Fig 3C | core loop not decided |
| 3.3 | intensive care: drive falls about 1.9-fold, own noise unchanged | C | quieter (drive) | Fig 5C | core loop κ 0.236, not decided |
| 3.4 | organs behave as driven damped oscillators | E (frame); tests C | the plane | Fig 3D | "behave as" |
| 3.5 | a 12 h shift turns the muscle clock about 4 h | R | shifted, quieter | Fig 5A | 11 men |
| 4.1 | intensive care lowers clock volume | R | quieter | Fig 5B | order: "no large disruption" only |
| 4.2 | brain death: shared clock, changed order | R; origin E | reordered | Fig 5D | one resource; no organ-level arrows |
| 4.3 | chronic disease moves neither time nor volume | R / C | steady (obesity a lean) | Fig 5E | obesity equivalence lost after the RIN rematch |
| 4.4 | amplitudes do not fall with age | C | steady | Fig 5F or S | RIN not matched |
| 4.5 | psoriatic lesions about 1 h behind | R (rule E) | shifted | Fig 6A-B | composition not addressed |
| 4.6 | lesions outside skin keep time | C | steady | Fig 6C | volume loss at the line |
| 5.0 | the transition keeps the healthy family order except the parenchyma; not clock-specific | D | detached (general) | Fig 7A | gap 9; A453 |
| 5.1 | tumour fibroblasts keep the patient's time, about 30 % quieter | C | quieter, phase kept | Fig 7C | pooled over cohorts |
| 5.2 | the stroma shares one state across cancer types | C | coupling | Fig 7D or S | "across cancer types", not "in every" |
| 5.3 | cancer cells keep coherent clock genes, not the patient's time | R; bound | detached | Fig 7E | types not compressed; lung adenocarcinoma E; gap 12 |
| 5.3b | the stromal-vascular, myeloid, lymphocyte organisation in every cancer type | C / D | pattern per compartment | Fig 7B | coherence is not alignment |
| 5.4 | no readout predicts outcome beyond proliferation | bound | outside the compass (outcome) | S | none |
| 5.5 | PER1 lower in every cancer type, in the cancer cells | C / R | outside the compass (mean level of one gene) | S | the glucocorticoid deficit depends on the gene set |
| 6.1 | the fetal adrenal carries a clock-like organisation | C / R | pattern | Fig 4B, B2, C | hourly pulses excluded only if fetal clock-mRNA lifetimes are adult-like (about 1 h; E) |
| 6.2 | the fetal lung carries the signal layer; the liver is not robust (its source A243 also gives the unpatterned heart and kidney) | R | pattern / unpatterned | Fig 4B, D (S) | "between half and three quarters of the adult size" |

Two A2 rows sit outside the compass: 5.4 (outcome) and 5.5 (the level of one gene). They stay in the supplement under
the tumour figure.

## 6. Weak points of the framing

1. **The phase axis has few positive results.**
   - Problem: two contexts, psoriasis (R, one step E) and brain death (R, origin E, one resource).
   - Answer: the method reads phase when it moves:
     - untimed offsets equal timed ones (1.4);
     - a 12 h shift turns the muscle clock (3.5);
     - in mice, a 12 h feeding shift moves the untimed liver offset as the timed one moves (A111 H111.1, ch1 row 21,
       C; p at its floor with 4 tissues). The other mouse control, the Bmal1 knockout (A129), tests coupling, not
       phase.
   - Answer: the limits are stated: chronic disease 0.2-1.1 h (4.3), lesions 0.69 h (4.6).
   - Answer: the scarcity is itself the result against the mouse prediction.
   - Gap: in intensive care only a single-organ shift of about 6-7 h is detectable (ch5 row 3), so write "no large
     disruption".
   - Status: answered for the method. Brain death's single resource stays open (gap 4).
2. **The manifestation set was drawn after the results, and several items are E.**
   - Problem: the compass is a frame, like the oscillator frame (3.4, E).
   - E items:
     - brain death's origin (4.2);
     - the psoriasis rule (4.5);
     - the lung adenocarcinoma exception (5.3);
     - the fetal hourly-pulse reading (6.1);
     - the lung pattern (A9).
   - Answer: flag every E item in the text, with Table S1 (registration date and blind status).
   - Status: open. Only a prospective registered test would answer it, for example the in-house jet-lag data (abstract
     draft, risks item 5).
3. **The single-cell axis is not measured.**
   - Problem: "quieter" cannot separate cells that lose amplitude from cells that disperse in phase.
   - Answer: A408 bounds cell sampling (H408.2 PASS) and detects no clock-specific incoherence among cells (H408.1
     FAIL; one atlas). A334 cannot tell dephasing from damping.
   - Status: open. The legend and the text say "quieter" is read at the population level.
4. **The coupling axis mixes drive and noise.**
   - Answer: the plane reads z2 and ψ separately. On 14 genes the split is decided: own noise holds across organs
     (3.2, C) and in intensive care (3.3, C).
   - Answer: on the core loop the slopes are intermediate (b_t 0.30-0.46, κ 0.236) and not decided (A449).
   - Answer: tumour stroma (5.1) and obesity (4.3) are not split.
   - Status: open on the core loop. Hence "mainly" in the Summary, and an x axis named "shared rhythm", not "drive".
5. **"Noisier" has no example.**
   - Answer: no row shows own noise rising. It holds across organs (3.2) and in intensive care (3.3), consistent with
     the oscillator frame.
   - Answer: the obesity lean is not split yet (part 2 of the obesity prompt, which needs registration).
   - Status: open (D5).
6. **"Detached" is not clock-specific.**
   - Answer: cancer cells share less of the tumour's state on any gene set (5.0, A453 FAIL with power).
   - Answer: their clock genes stay coherent beyond companions (5.3), so the pattern is kept.
   - Answer: head and neck and cervical cancers have z2 above matched (T32: 1.66 against 0.13, 0.37 against 0.14), and
     lung adenocarcinoma tracks the host (E).
   - Status: answered in wording: "detached from the shared state, the clock included".
7. **Post-mortem tissue.**
   - Answer, living tissue:
     - two tissues of one person (1.2);
     - biopsies (1.3);
     - skin layers (1.4);
     - muscle (3.5);
     - psoriasis and lesion biopsies (4.5, 4.6);
     - surgical tumours (5.1-5.3).
   - Answer, among the deaths: violent fast deaths keep the person volume (2.4: 0.726), and death type is balanced
     (4.4).
   - Against: a person volume of GTEx size is excluded in living women (A368; 2.4).
   - Status: open at the organ level (gap 5, STARNET; outward-facing, user and PI).
8. **The umbrella term.**
   - Problem: a reviewer, or the PI, may read it as redefining desynchrony so that the paper finds it after all. The
     agreed claim was "loudness, not time".
   - Answer: keep "shifted" as the classical form and say so, or use the phase-only wording.
   - Status: PI (D1).
9. **Manifestations are neither exclusive nor stages.**
   - One context can show several:
     - the night shift is shifted and quieter (3.5);
     - tumour fibroblasts are quieter and in phase (5.1);
     - brain death is reordered at unchanged volume (4.2);
     - cancer cells keep the pattern and lose coupling (5.3).
   - Answer: Figure 1 shows one manifestation per compass for clarity, and the context figures read every axis.
   - Status: answered by design. Say it in the legend.
10. **Coupling contrasts need a common host spread.**
    - Problem: the plane's positions are schematic, and coupling scales with host spread (CLAUDE.md; ch1 row 9, A258).
    - Answer: every drawn contrast sits at d* or on z2 / ψ.
    - Status: the transition (5.0) compares different hosts (gap 9) and stays descriptive until T1.
11. **Duplicated lung patients (gap 12).**
    - Problem: they enter every lung number of the tumour chapter, including the lung adenocarcinoma exception.
    - Status: open. The erratum rerun is part 1 of `prompts/lung_dedup_obesity_2026-12-01.md`.

## 7. Decisions for the user and the PI

1. **Wording (PI).** "Internal desynchrony" as an umbrella (user, 2026-12-01) or phase only (PI, 2026-10-30). The
   Summary and the titles exist in both.
2. **The concept's name.** "Manifestations", as in Figure 1 now, against "compass" or "dimensions of internal order".
   User, 2026-12-01: drop "hallmarks". The hallmarks of cancer are acquired together by every tumour; desynchrony
   shows as one manifestation or another, so the analogy points the wrong way. Proposed: "manifestations" (or
   "faces") of internal desynchrony, the user's own wording. **Decided (user, 2026-12-01): "manifestations"**; title 1,
   the Figure 1 legend and this document reworded.
3. **Title and Summary.** Title decided (user, 2026-12-01): option 4. Summary: compass-first or version 3.
4. **Paper order (ledger A8, item 3).** Three candidates:
   - by context with the compass (this plan, with before birth third);
   - the lifespan order agreed on 2026-11-22;
   - concept-first.
5. **Noisier.** Three options:
   - keep it as a manifestation not seen at our limits;
   - merge it into "detached";
   - register the obesity split first.
6. **Figure 1.** Clean variant in the paper; the examples variant for talks. In the examples variant:
   - remove obesity from "noisier" until the split;
   - label cancer cells "detached from the shared state".
7. **The night shift** (3.5) as Figure 5A, the systemic positive control for "shifted", rather than in Figure 1.
8. **The context grid** (prompt task 1, step 3: one compass per context): draw it as a closing figure or graphical
   abstract, or leave the examples variant to do that job.
9. **Carried over from ledger A8:**
   - brain death in the Summary (item 1);
   - the ageing sentence and the CHIRAL correction (item 2, PI);
   - Q43, the fetal wording (item 5, PI).
10. **"Quieter" is not the commonest outcome of disease (user, 2026-12-01; for the PI).**
   - Quieter: intensive care (a state that flattens the body's cues), tumour stroma, chronic lesions (at the line), the
     12 h behavioural shift and mouse conflicting feeding: none is a chronic disease of an organ.
   - Steady: T2D, obesity (coupling lean, not decidable after the RIN rematch), hypertension, ischaemic heart disease,
     COPD, depression, smoking (coupling within +-0.05, A233; a volume loss beyond 10 % excluded in five, A382), ageing
     (A373), liver fibrosis (A167), normal stroma in single-cell disease cohorts (A165, A180), lesions outside skin (A254).
   - So the Summary ("Disease mostly changes volume, not time") and the chosen title ("... fall quiet, rarely out of step,
     in disease") overstate quieter. Proposed: "Chronic disease leaves organ clocks steady; they fall quiet where the
     body's drive is lost (intensive care) or the tissue is remodelled (tumour stroma, lesions), and rarely shift
     (psoriatic lesions)." The contrast with the mouse prediction (metabolic disease and ageing desynchronise organs)
     becomes the hook. Title and Summary not changed: user and PI to decide.
   - Applied in the talk: the compass "steady" example reads "chronic disease (7 conditions); ageing".
