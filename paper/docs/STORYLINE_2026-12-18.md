# Paper storyline under the compass (2026-12-18)

**Status.** This is a draft for the user and the PI. Agreed with the user on 2026-12-18: the title and the framing
(synchrony preserved through systemic disease, broken locally). Nothing else is agreed.
- It rebuilds the storyline of `COMPASS_STRUCTURE_2026-12-01.md` with two additions:
  - the tumour chapter, corrected in conversation on 2026-12-18 (per-cancer classes instead of a pan-cancer
    "decoupled");
  - the results up to A510.
- RP, RE, the claims ledger (`PAPER_BUILD_2026-11-30.md`, `LEDGER_ADDENDUM_2026-12-14.md`) and
  `ABSTRACT_DRAFT_2026-11-22.md` are unchanged. Every change to them is proposed here.

**Sources and conventions.**
- **Numbers.** Every number comes from a `results_preliminary.md` (RP) entry or its CSV and is cited by amendment.
  The per-cancer tumour values were re-read on 2026-12-18 from:
  - `exploratory/A401_cancer_timekeeping/output/a447/score/matrix.csv`;
  - `.../a423/score/per_cancer.csv`;
  - `.../power/bulk_pairing_added.csv`;
  - `exploratory/A478_full_rerun/output_a509/e3_shape_calls.csv`.
- **Labels (ledger A1).** C: confirmation (registered before the data were seen). R: registered, on partly seen data.
  E: post hoc, chosen after seeing the data. D: descriptive, no test. In the paper, "post hoc" marks any
  result, registered or not, whose readout, samples, null or comparison was shaped by data already seen in a way that could have favoured it; harmless later checks are
  not marked (user, 2026-12-23). The label column of the evidence tables is the record; the paper has no supplementary table of all tests (user, 2026-12-23).
- **Terms.**
  - Volume: the relative amplitude |z|, how loudly a compartment expresses the shared clock state.
  - Shared rhythm: |z|²V.
  - Own noise: ψ.
  - Coupling: c = |z|²V / (|z|²V + 2ψ).
  - Phase: arg z.
  - Host: the clock state a person's anchor compartments share.
- **Figures.**
  - There are seven main figures (Cell's format). Each is between 3/4 of an A4 page and a full page, with 7-8 panels.
  - Supplementary figures are freer.
  - Figures are text proposals only. No plotting script is written, because Phase 8 waits for the PI.
- **"Desynchrony" and "synchrony"** (user, 2026-12-21; replaces the phase-only sense of 2026-10-30). Internal desynchrony is
  every manifestation the compass reads: shifted, reordered, quieter or louder, noisier, detached, and unpatterned where
  the healthy tissue has a pattern. Not counted: a clock shape that differs between tissues, outputs that leave their
  clock, a shift of the whole body against the outside, differences between persons, a changed period. The text always
  names the manifestation. The title does not depend on COPD, whose quieter clocks are seen in GTEx sudden deaths only (A555).

**Changes of 2026-12-22** (user decisions of 2026-12-21, and the amendments scored since; for review).
- **Intensive care** is not a physiological state. It is no longer listed as an exception to the title, and it leaves the
  abstract. It stays in §5 as a perturbation that shows what "quieter, in order" looks like.
- **COPD is the real exception** (superseded by A555, 2026-12-22: not replicated, GTEx sudden deaths only): a lower amplitude across all organs, no organ singled out, coupling and phase kept. That is still
  far from the desynchrony that reviews expect (§5, A545).
- **Brain death**: the result is the new organ order that the donors share, which any run of the present pipeline finds. How far pair
  phases stretch or move is descriptive (§5).
- **Fetal organs** stay a full section: the worked example of going from "patterned" to evidence for a running clock (§4).
- **Cancer cells' own clock** is read as a running clock (§7): fibroblast lines behave the same, pre-mRNA runs ahead, and most
  tumour lines cycle when recorded. The recording paper is Ector et al., *Nature Communications* 2024;15:7205 (not *Nature*).
- **New results.** What intensive care leaves of the shared rhythm does not fade over the following weeks (A547, A550); the donors'
  glucocorticoid and inflammatory states do not account for the loss (A551); with gene-level noise taken out, own noise does not say whether a
  weaker drive, a stronger damping or a weaker signal causes it, in intensive care or in COPD (A549).
- **Intensive care and the drive (corrected on 2026-12-22, user's objection).** A first version of these changes withdrew "a lost drive" for
  intensive care. That went too far: these donors have lost the time of day (§5). A554 then tested the point where daily cues are lost without a
  ventilator, in slow deaths. The shared rhythm is as weak as in intensive care, and the organs' own noise stays: the fingerprint of a weaker drive.
- **Organ volume is set at or before transcription** (A548, C): the threefold differences between organs are there in full in the
  pre-mRNA (§2).
- **Added from 2026-12-20 / 21**: A529, A531, A535, A541-A543, A545, A546.

**Changes of 2026-12-23** (three passages brought up to date, at the user's request).
- **Brain death**: the compass now calls the new order itself (A564); the earlier p of 0.139 came from a correction that simulation rejects (§5).
- **Persons' clock volume**: shown in human sudden deaths and, on 14 genes, in healthy sheep killed quickly (A385b); not seen in living women (A366, A368). The
  text now says so (§2, Discussion).
- **Brain disease**: read with the compass (A565, A566, A568); no loss of coupling holds up (Limits).
- **When a phase is read** (user; A572, A575, A577): two conditions. (1) The clock genes vary together with the reference peak times (LR'). (2) One clock explains
  this better than separate morning and evening programmes (arms test). Labels: "clock" (both hold), "not a clock" (the data contradict the reference clock, whether or not
  separate programmes are rejected too; not that the cells have no clock), "not decided". No phase is read outside "clock".
  Read in animals and atlases as well (A577, descriptive): mouse 20 of 22, fine cell types 54 of 80, stromal-vascular classes 21 of 26, lymphocyte classes 0 of 38, sheep 24 of 45.
  **Sheep is read with LR' alone (user, 2026-12-24; chosen after seeing the 24 of 45)**, because the second condition needs a reference that suits the species: 40 of 45 organs have a clock pattern, in 5 it is not shown
  (cerebral cortex, hippocampus, optic chiasm, pineal, lymph node). Volume and coupling only, no phase. Louder organs couple more among organs with a pattern (post hoc): human 0.71 and sheep 0.63 (34 organs), beyond gene sets;
  mouse 0.42, similar size but not beyond every gene-set family. **Too few samples for the second condition (no more than the clock genes, after centring): LR' alone decides (user, 2026-12-24)**; baboon, 12 animals per organ: 52 of 63 organs pass, hours known; the other 11 (mostly brain) are weakly rhythmic, 8 of them rhythmic with the hours. A failed LR' reads "clock pattern not shown", never "no clock".
  Why sheep fails (post hoc, 2026-12-24): the human reference does not fit sheep. With peaks and amplitudes learned in half the animals, the 10 failing organs that can be scored all read as linked in the other half.
- **Oesophageal cancer** (user): "a detached clock" becomes "clock genes that no longer follow the patient". Its cancer cells read "not a clock": their genes vary
  together, but not as the reference predicts. "Detached" stays as the compass class, about coupling only (§7).
- **Fetal liver**: pattern (condition 1) only, condition 2 not decided; out of the summary, as in the draft. The adrenal cortex alone and the pooled earlier adrenals are "not decided" too:
  the summary says "adrenal and lung".

---

## Abstract

**Title** (chosen by the user on 2026-12-18). *Circadian desynchrony in human disease is local, not systemic*

**Summary** (187 words; cancer sentence after A524 / A525, psoriasis after Q45, fetal liver after A516, 2026-12-19). The temporal organisation of organ clocks is thought to be altered in human disease. However,
whether and how these clocks become desynchronised within individuals remains unknown. We developed an approach to
measure internal circadian synchrony from post-mortem and surgical samples taken in hospital hours. In health, organs
share one ordered body time, whose clock pattern is present before birth in the adrenal and lung. In four
mammals, louder organs follow it more closely, as expected if systemic cues drive damped tissue oscillators. Disease
could then desynchronise organs systemically, by altering cues that organs rely on to different degrees, or locally.
We find that diabetes, ageing and inflammatory bowel disease, often proposed to desynchronise organ clocks, leave
synchrony intact, while intensive care and, in sudden deaths, chronic obstructive pulmonary disease quiet clocks across
the body without reordering them. Instead, desynchrony is local:
psoriatic lesions run about 1.5 h late, more than atopic lesions, and cancer cells loosen the link to the patient that their stroma keeps. In brain death alone, the organs appear to take a different order.

**Proposed summary, 2026-12-22** (linked style chosen by the user over the 146-word version, length accepted; Cell asks for at most 150). The temporal organisation of organ clocks is thought to be altered in human disease. However, whether and how these clocks become
desynchronised within individuals remains unknown. We developed an approach to measure the coupling, strength and phase of the clocks within one
person, from organs to cell types, that works with samples taken during hospital hours. In health, organs share one ordered body time, whose clock pattern is present
before birth in the adrenal and lung. In four mammals, louder organs follow it more closely, as expected if systemic cues drive damped tissue
oscillators. Disease could then desynchronise organs systemically, by altering cues that organs rely on to different degrees, or locally. We find that
diabetes, obesity and ageing, often proposed to desynchronise organs, leave synchrony intact, as do four other chronic conditions and inflammatory bowel
disease, while intensive care quiets organ clocks without reordering them. Instead, desynchrony is local: psoriatic lesions run late, and cancer
cells loosen the link to the patient that their stroma keeps. (The draft, `paper/manuscript/draft/main.tex`, holds the current wording.) In brain death alone, the organs appear to take a different order.

**The six (user, 2026-12-22):** type 2 diabetes, obesity, hypertension, ischaemic heart disease, COPD, smoking (A233, A380; coupling and phase). Depression is
left out of the count: fewest cases (62), mostly ventilated donors; it stays in the forest plot with its limits.

**Highlights** (optional, at most 85 characters each).
- Clocks within one person can be compared from biopsies taken during hospital hours
- Organs share one body time; louder organs follow it more closely in four mammals
- Diabetes, ageing and bowel disease keep organs in step
- Desynchrony is local: psoriatic lesions, and cancer cells but not their stroma

**After A555 (2026-12-22; user: yes).** The COPD quieting is not replicated in the lungs of two independent surgical cohorts (219 against 199). COPD is out of the
summary and the highlight and stays in §5 as a GTEx observation in sudden deaths. The title does not depend on it.

**Change of 2026-12-21 (user: same title, COPD named in the abstract).** A545 (R, registered on seen data): in fast
deaths, COPD lowers the clock amplitude across organs (timed ratio 0.82), not explained by steroid users, while A233 /
A380 keep its organs coupled and in phase. Against the literature (`literature/chronic_disease_synthesis_2026-12-21.md`)
this is a systemic quieting that keeps synchrony, unlike the internal desynchrony reviews expect; it fits the title.
T2D (untimed only) and the other conditions (not decided) are not named.

**Changes from abstract v4 (2026-12-17).**
0. **Framing.** The paper now argues one claim: internal synchrony is preserved through systemic disease and breaks
   locally. v4 led with "disease mostly lowers volume", which the results do not support: most conditions change
   nothing detectable, and volume falls only in intensive care and tumour stroma. The healthy sections (§2-§3) set the
   reference and the mechanism; §3 ends with two routes to desynchrony (systemic, local), and §5-§7 ask which one
   disease takes.
1. **Cancer.** v4 read "cancer cells keep their own clock, read by their output genes and only loosely set by it". It
   now reads in two layers (A513, A524; 2026-12-19):
   - in every cancer read, cancer cells share less with the patient than the fibroblasts of the same tumours, a loss
     that is not shown to be specific to the clock plane (A524 H524.2), though larger than in 98 % of off-plane planes
     in estimate units (post hoc);
   - beyond it, the registered classes (A513): detached in oesophageal (squamous) cancer; coupled in pancreatic cancer;
     no readable clock in colorectal, breast and ovarian cancer; gastric cancer and lung adenocarcinoma unresolved.

   Pooled, cancer cells are coherent but weakly coupled, so "decoupled" is not a pan-cancer statement. The output-gene
   result (A488) moves to the supplement: A489, its replication, is not interpretable.
2. **Before birth.**
   - The lung is added (A243; clock-shaped by LR' as well, A502).
   - The liver was dropped (fragile to the composition model, A438; not clock-shaped by LR', A502); the registered
     re-test with composition removed brings it back (A516, R; named in the abstract, user 2026-12-19).
   - The heart and kidney negatives are stated; both were powered (A243).
3. **Where synchrony breaks.** Locally in two places (psoriatic lesions shifted; cancer cells looser than their
   stroma, detached in oesophageal cancer), across the body as a lower amplitude in COPD, and globally in one
   non-physiological state (brain death reordered).

**Wording limits for the new sentences.**
- **"Local, not systemic" and "resists disease".**
  - Synchrony means phase and order.
  - Chronic disease, ageing and the tumour as a whole (bulk and stroma) keep them within stated margins (about 1 h in phase,
    10 % in volume). COPD in GTEx sudden deaths is quieter (volume only; not replicated, A555).
  - Intensive care and brain death are non-physiological states and are reported apart.
  - Slow deaths and intensive care do not contradict the title (user, 2026-12-22). What weakens the clocks there is read as the conditions, not a
    disease: the time of day is lost, so daily cues are lost, and the frame of §3 predicts a weaker rhythm with unchanged own noise, which is what we see
    (A554). In healthy men a 12 h shift of behaviour, without illness, also lowers the muscle clock's daily excursion to 0.56 (A257). Limit, always
    stated: these donors are also ill and treated, and the data do not separate that from the lost cues. Write "consistent with lost cues", not "caused by".
  - Obesity leaves coupling unchanged across the body (within +-0.15; A546); its skeletal muscle alone couples less (D).
  - The designs are mostly post-mortem or hospital-hours.
- **"Detached"** means four things together:
  - the clock genes covary between patients in the clock's pattern (condition 1 only);
  - they beat the gene sets;
  - the coupling upper bound is below 0.30;
  - the shape is not limiting (A507, A509).

  It is the name of a compass class, for §7, tables and figures. The text says "clock genes that no longer follow the patient" (user, 2026-12-23); the class does not say that a clock runs.

  It is called in one cancer on purified cancer cells: oesophageal (A513), the one cancer whose deficit against its
  fibroblasts is also clock-specific (A524). Gastric cancer, detached on loose labels (A478 E3; p53b under LR', A510),
  is unresolved on purified cells (upper bound 0.321). Never call a
  failed gate or a failed specificity test "decoupled".
- **"Behave as damped oscillators".** The frame is E; its tests are C.
- **"A weaker drive"** may be written of slow deaths, where the fingerprint is shown (rhythm down, own noise kept; A554), and as the reading that fits
  best for intensive care (A549, A554). Not "a lost drive": about half of the shared variance stays for weeks (A547, A550). Not "because cues are
  lost" without "or the illness": the two come together. For COPD and the tumour stroma the cause stays open.
- **"Change neither detectably".** These are equivalence statements at stated limits.
- **Brain death.** State first that the donors share a new order of organs (A317, registered; label p 0.0045 with a baseline
  of its own per group, A558). The compass calls it too ("reordered against fast", p 0.002, 0.008 after Holm; A564, post hoc). The label p assumes
  that both groups' clocks are equally strong, so it is not quoted without the A564 test, which does not. The first sight of it was post hoc (A132b, E), and the text says so. Stretching or compression of pair phases is
  described, never tested.
- **Lung adenocarcinoma.** Its coupled cancer cells are E: the subgroup was chosen after seeing the per-cancer values,
  and the registered pooled pass (A423 H423.2) was dropped under the gene-noise model (A463c).

## Storyline at a glance

| § | claim in one line | manifestations (compass) | main figure |
|---|---|---|---|
| 1 | Reading each tissue against the person's own clock measures internal synchrony, even in hospital-hours samples | the reading itself | 1 |
| 2 | Organs and their structural cells share one ordered body time at different volumes; individuals differ in volume (human sudden deaths, sheep) | reference on every axis; lymphocytes unpatterned | 2 |
| 3 | Louder organs follow body time more closely; organs behave as damped oscillators driven by systemic cues, so disease could desynchronise them systemically (a changed cue, organs shifting by their reliance on it) or locally | coupling, volume; quieter and shifted as positive controls | 3 |
| 4 | Before birth the adrenal and lung, and less certainly the liver, carry the clock's pattern; the heart and kidney do not | unpatterned to patterned | 4 |
| 5 | Systemic disease and inflamed gut keep internal synchrony; psoriatic lesions break it locally; in brain death their order appears changed | steady, quieter (in order), shifted, reordered | 5 |
| 6 | The tumour as a whole keeps the patient's time: bulk pairing, stroma in phase at lower volume, a weaker glucocorticoid signal across the tumour bed | steady phase, quieter | 6 |
| 7 | Within tumours synchrony breaks locally: cancer cells loosen the link to the patient that their stroma keeps | looser than stroma (not shown clock-specific); coupled, detached, unpatterned | 7 |

## The compass: one reading for every context

Every section reads its compartments with the same five questions, the stages of `clocksync.compass`. A manifestation is
the answer pattern, not a separate test. Manifestations are neither stages of a process nor mutually exclusive.

| stage | question | readout | when it fails |
|---|---|---|---|
| 1. Pattern | Do a compartment's clock genes covary between persons in the clock's phase relations? | LR' (offset-corrected likelihood ratio with both nulls; A501, A510; signed C before); core loop beside it; matched and responsive gene sets; shape iota (a turn, i.e. a clock, against a line). Second condition: one clock against separate morning and evening programmes (A572) | "Unpatterned": nothing further is read. "Not a clock" or "not decided": no phase is read |
| 2. Shared time | Do a person's compartments share a clock state? | model-free gate (pairing and acrophase) on the anchors: stromal-vascular cells outside the CNS, microglia and glia in the CNS (A17) | Uninformative, never "decoupled" |
| 3. Reading | How loudly, how closely and at which phase does each compartment follow the host? | volume, phase, coupling, own noise; detached rule; shape-limited flag (A507, A509) | Per-compartment word such as "undecided" |
| 4. Contrast | Does a condition change any of these? | label permutations, fit-free gene-set families (K11, A476), TOST equivalence for "steady", common host spread d*, arrangement D_rho, paired core-loop attribution | "Not detected" with a detection limit, or "undecided" |
| 5. Person | Do persons differ in a body-wide clock volume? | half-host leverage against gene sets | n/a |

| manifestation | what moves | where the paper shows it (section) |
|---|---|---|
| unpatterned | no clock to read | fetal heart and kidney (§4); tissue lymphocytes (§2); colorectal, breast and ovarian cancer cells (A513); in colorectal a loss, because the adjacent epithelium is patterned (§7) |
| quieter | shared rhythm falls | COPD, the whole body in step (§5); intensive care, a non-physiological state (§5); tumour stroma (§6). Whether own noise falls with it is not decidable in any of them (A514, A549) |
| noisier | own noise rises | not seen at our limits |
| detached | clock genes coherent between persons but not following the person's time | oesophageal (squamous) cancer cells (A513; clock-specific against fibroblasts, A524); gastric unresolved (§7) |
| steady | nothing, at stated limits | chronic disease, ageing, non-psoriatic lesions, gut disease cell atlases (§5) |
| shifted | the compartment keeps the body's time at an offset | psoriatic lesions run late: 1.5 h on 14 genes, 0.9 h without NR1D1 (§5); night-shift muscle, the positive control, partial (§3) |
| reordered | the organs' arrangement | brain death (§5) |
| dispersed (not read) | the cells of one tissue disagree in phase | Discussion |

---

## Results

### 1. Reading each tissue against the person's own clock measures internal synchrony, even in hospital-hours samples

**What we show.**
- **The reading.** clocksync reads the clock state a compartment shares with the same person's other compartments (the
  host). No sampling time is needed (an internal phase per person comes out, but is not the aim) and constant offsets cancel, so samples taken in hospital hours can be used.
- **What differs from sample orderers** (CHIRAL, CYCLOPS, CoFE assign times; the question here is whether one person's clocks agree):
  - they do not compute coupling. It would have to be derived from their times in a second step, and the complex SVD that CHIRAL uses for
    amplitudes and phases does not model the measurement noise, which coupling needs separated from the organ's own noise (user, 2026-12-22);
  - the readout is synchrony itself: how closely (coupling), how loudly (volume) and at which phase each compartment
    follows the person's own clock, with its own noise;
  - it needs no spread of sampling times, which hospital and post-mortem designs lack;
  - it works at any level with two or more compartments per person: organs, cell types within a tissue, lesion against
    uninvolved skin, tumour against normal tissue, outputs against their clock;
  - each reading is checked against gene-set families, so a shared non-clock state is not read as synchrony.
- **Hospital hours.** From 111 GTEx donors who all died between 08:00 and 18:00 (hospital hours), the untimed
  reading recovers the 40-tissue phase map that recorded times give (circular r 0.936 with the current compass, Figure 1D; 0.945 in the registered test, first pipeline). Every published untimed orderer
  loses the map in that window (-0.417 to -0.165). Over the whole day, the clock-gene orderers nearly match clocksync.
- **Known-time designs.**
  - Untimed offsets equal timed ones in living skin, between mouse cell types (errors of about 0.3 h) and across 63 baboon tissues (0.45 h).
  - All of it with the human reference: a clock learned from human tissues reads mouse and baboon, down to cell types (A273, A279, A21, A36, A478).
  - A person's clock state rotates with the hours between two biopsies.
  - The clock genes read the hour of death far above random and stress-responsive genes.
  - A person's fat and skin share a clock state; their cultured cell line does not.
- **Differences between two groups of people (A576, 2026-12-23).** An organ replaced by another organ of the same persons in one group: untimed against recorded shift
  r 0.98, median error 0.31 h (S1J). Same organ, no change: the 95 % interval holds 0 in 94-95 % over 200 splits, daytime too (post hoc; the registered daytime criterion
  failed on 6 splits, 0.891). No allowance for shape is needed for one organ compared between groups. Not covered: two tissues of one person.
- **Positive controls for each reading.**
  - A liver without its own clock decouples (hepatocyte Bmal1 knockout, d* -0.287).
  - Inverted feeding moves the untimed liver offset as it moves the timed one.
- **The compass's rules guard each word.**
  - A failed gate is uninformative (the gate is specific, not sensitive).
  - Every reading is compared with expression-matched and stress-responsive gene sets, whose placebo rates are
    calibrated.
  - Every claim is re-read on the core loop, without PER1, PER2 and NR1D1.
  - Stage 1 uses the offset-corrected likelihood ratio (A501, A510).
  - "Detached" needs a shape that does not limit the call (A507, A509).
- **Limits, stated in the text.**
  - Against a truth from night deaths only, offsets reach 0.679, below the registered 0.7 (A123c). Taken out of the text and S1 (user, 2026-12-23: a phase fitted on half the clock is a poor reference); recorded here only:
    that truth is itself imprecise (133 donors on a 14 h arc; it agrees with the whole-day truth at 0.821 only, and untimed reads of all donors reach 0.703), and timed estimates from the window donors reach 0.491.
  - No advantage for coupling over other methods is claimed: in a simulation with clock genes only, coupling computed from their times came close
    (A145; one sentence in Methods, no figure; user, 2026-12-22).
  - Absolute coupling is attenuated by about 10 %, so groups are compared at a common host spread (A162, A163, A258).
- **Full rerun.** A paper-mode rerun of every ported result passes all three positive controls (A478).

**Evidence.**

| amendment | what was tested | result | label | place |
|---|---|---|---|---|
| A123 | untimed GTEx organ map from 111 donors dying 08-18 h, against the whole-day recorded-time truth (40 tissues) | offsets circular r 0.945 [0.907, 0.972], median error 0.35 h; log2 amplitudes r 0.976 | R | 1d |
| A123b | the same window for the published orderers (CHIRAL, CoFE, CYCLOPS); then the whole day | window: CHIRAL -0.165, CoFE -0.417, CYCLOPS -0.296 against 0.945. Whole day: 0.877 / 0.856 / 0.115 against 0.966. H123.4 PASS x3 (Holm 0.0015) | R | 1d |
| A123c | truth from night deaths only (no donor shared with the test set) | offsets 0.679 [0.467, 0.839], below the registered 0.7 (FAIL); amplitudes 0.965 | R | not in the paper |
| A145 | idealised simulation: two-step pipelines against clocksync for coupling | advantage not shown after Holm (nominal p 0.021, Holm 0.064) | C | Methods sentence; no figure |
| A37, A342 | untimed against timed epidermis-dermis offset, living skin | -1.69 h vs -2.14 h (A37); +1.33 h vs +1.57 h (A342 H342.3; pairing not clock-specific in that design) | R / C | 1e |
| A273, A279 | untimed pairwise offsets between cell types against timed ones (mouse colon, 43 pairs; aorta, 6 pairs) | median error 0.31 h, slope 1.005; aorta 0.30 h, slope 1.04 | C / R | 1e |
| A36, A41 | baboon with recorded times, 63 tissues of 12 animals, human reference | untimed offsets within 0.45 h of timed ones (Fisher-Lee r 0.912), animals ordered within 0.39 h; a baboon reference is no better out of sample | R | 1e, S1 |
| A21 | mouse colon after injury, human reference | epithelial shift -8.95 h untimed (-10.87 to -7.04), -9.03 h timed | R | 1e or S1 |
| A252, A256 | rotation of a person's clock state with the hours between two biopsies | rho 1.265 in 15 men (matched q95 0.108, responsive q95 0.738); seven studies 2.970; fresh studies 2.533; core 1.073 | C | 1f |
| A270 | the clock genes read the hour of death beyond gene sets | R 0.631 vs responsive median 0.073 (q95 0.149); cross-fit halves 0.562 / 0.714; core 0.627 | R | 1g |
| A251, A255 | living tissues of one person share a clock state; their cell line does not | skin sites r 0.628 (matched q95 0.380); fat-skin 0.533 vs fat-cell line 0.042 | C | 1g |
| A348 | the same pairing without PER1, PER2 and NR1D1 | skin sites, skin layers and surgical fat-skin pairs pass beyond matched and broad responsive genes (skin sites r 0.628 to 0.573); the MuTHER fat-skin pair falls to the line | R (core blind) | S1 |
| A174 | heart biopsies, morning against afternoon surgery | pairing p 0.0005; PM − AM angle 19.73 h against 18 h expected (error 1.73 h), 16 patients | R (seen data) | S1 |
| A111 H111.3 (A129) | coupling positive control: hepatocyte Bmal1 knockout | liver c 0.967 to 0.676, d* -0.287 [-0.412, -0.118]; WAT -0.009, lung +0.019 | C | 1g |
| A111 H111.1, H111.2 | offset positive control under inverted feeding (Xin); daytime-feeding coupling | untimed liver +8.8 h vs timed +9.2 h, Fisher-Lee 0.988, exact p 0.042; H111.2 FAIL (the timed prediction is not met) | C | S1 |
| A209, A209b, A154 | false claims in simulated no-clock data; gate sensitivity | gate alone 26/150 and 13/150; gate plus matched gene set 0/150, 0/150, 0/300; gate specific (largest false pass 0.085) but not sensitive | C | 1h, S1 |
| A285, A320 | placebo calibration of the gene-set families | matched 0.047-0.060; narrow responsive not calibrated (up to 0.204); broad responsive (376 genes) 0.0495-0.0635 | R | 1h |
| A162, A163, A258 | accuracy of absolute c; contrasts at unequal host spread | c attenuated by about 10 %, intervals undercover at high c; the arm with the narrower spread reads lower, so contrasts are made at d* | R / C | S1 |
| A336 | core-loop re-read of 47 statistics (trio-drop rule) | no statistic "carried by the trio" except the A306 hypertension gain | R | S1 |
| A476 (K4-K6) | gene-set families without a host fitted on random genes (off-plane plus responsive, fit-free moments) | K6 passes H476.1-4 and H476.7; compass default since 2026-12-10 (K11) | calibration (K4 registered; K5-K6 post hoc, user waiver) | Methods |
| A500, A501 | stage-1 statistic in simulation: signed C against LR' | LR' false positives <= 0.055; mean power 0.708 vs C 0.669 (higher in 22 of 28 cells) | C (simulation) | S1 |
| A510 | consequences of switching to LR' on the A478 data (audit) | 32 of 666 stage-1 calls flip; the anchor set changes in 7 runs; one detached call added (p53b STAD) | audit | S1; reruns done (A511: no storyline word changes) |
| A507, A509 | shape-limited rule; donor half-sample interval | H509.1-5 PASS; false shape flags 20/52 before, 1/52 after | C (calibration) | S1 |
| A354 | a high clock-gene correlation between cell types without a clock (Bmal1 knockout aorta) | knockout pairs reach 0.63-0.75; with the clock intact every pair beats both gene-set families | R | S1 (why gene sets) |
| A342, A343, A344 | untimed pre-mRNA lead against the timed lead; acute dexamethasone input | skin and muscle leads recovered untimed; dexamethasone appears in pre-mRNA first (fat D +1.934) | R / C | S1 |
| A478 | paper-mode rerun of every ported result | positive controls pass (liver d* -0.318 [-0.484, -0.152]; offsets r 0.938; intensive care quieter -0.634); 40 readouts agree, 9 differ, each with a named cause | consistency check, not a claim | Methods |

**Figure 1. Reading each tissue against the person's own clock measures internal synchrony without sampling times, even
when every sample was taken in hospital hours.**
Size: full A4 page, 8 panels.
- a. Scheme. Donor x compartment pseudobulks are projected on the clock plane, and the host is fitted on the anchor
  compartments. Each compartment shows its needle (volume, phase) and its scatter (own noise), from which coupling
  follows.
- b. Scheme. The compass of manifestations (unpatterned, quieter, noisier, detached, steady, shifted, reordered;
  dispersed greyed as not read), each labelled with its example in this paper.
- c. Flow diagram. The five compass stages (pattern, shared time, reading, contrast, person) with their stop rules:
  "unpatterned"; a failed gate is uninformative.
- d. Who recovers the phase relations between organs? (Stays in the main figure; user, 2026-12-22.) Scatterplot: untimed offsets from 08-18 h deaths
  against recorded-time offsets, 40 GTEx tissues (A123). Bar chart: circular r of clocksync, CHIRAL, CoFE and CYCLOPS, hospital hours beside the
  whole day (A123b). Order of samples: S1. Wording: "existing methods lose the phase relations between organs in hospital hours"; no claim
  that they cannot be adapted (user, 2026-12-22). Likely reason, one sentence: they take the main variation for the clock, and in hospital hours much
  of it is not (CYCLOPS follows a shared non-clock factor in simulation, A140; the cause of the GTEx failure itself is not tested).
- e. Scatterplot. Untimed against timed offsets in known-time designs: living skin layers (A37, A342), mouse colon
  cell-type pairs and aorta (A273, A279); identity line.
- f. Scatterplot. Change of a person's clock-state angle against the hours between two biopsies (A252, A256), with
  boxplots of the matched and responsive gene sets.
- g. Dot plot over gene-set violins. Positive controls:
  - hour-of-death alignment R, clock against gene sets (A270);
  - fat-skin against fat-cell-line pairing (A255);
  - liver coupling d* after hepatocyte Bmal1 knockout, with WAT and lung (A111).
- h. Bar chart. False-claim rates in simulated no-clock data, gate alone against gate plus gene set (A209); placebo
  rejection rate per gene-set family (A285, A320).

**Figure S1. Method validation and calibration (free format, two pages).**
- **Validation.**
  - The out-of-window truth, reported as a FAIL as scored (A123c).
  - Gate specificity and power maps (A154).
- **Statistics.**
  - LR' against C by design, and the A510 flip table (A500, A501, A510).
  - The shape rules: half-sample capture interval, false flags before and after (A507, A509).
  - Core-loop re-reads (A336).
  - Coupling attenuation and spread bias (A162, A163, A258).
  - Correlated cell types without a clock, in the Bmal1 knockout aorta (A354).
- **Controls and known-time cohorts.**
  - The A478 positive controls.
  - Spike-in detection (V5, archive).
  - Pre-mRNA leads recovered untimed (A342, A343, A344).
  - Mouse controls (A111 H111.1, H111.2; A260).
  - Living hospital cohorts against the recorded surgery hour (A200, A174).
  - **Positive controls in living people:** tissues of one person share a clock state, also on the core loop (skin sites, skin layers,
    surgical fat-skin pairs; A348); heart biopsies taken in the morning against the afternoon are displaced as the hour predicts
    (angle 19.7 h against 18 h, 16 patients; A174).
  - Baboon timed truth (A36, A40, A41).
  - Adipose biopsies over the day (A113).

**Tests for §1.** The method claims need no new test. Pending (not new hypotheses):
1. **Done (A511, audit C): no storyline word changes** (intensive care stays "quieter", -0.640; the brain-death
   arrangement is unchanged, D_rho +0.81; the IBD rectum keeps its words; myocarditis heart endothelium "louder" becomes
   "undecided", and is "louder" again with own group baselines, A558). Full compass reruns of the seven runs whose anchor set changes under LR' (A510): c4 colon C-DC and R-DC,
   e1_icu_timed, e2a ibd rectum, e6_brain_death, p23 colon, p23 heart. Detection bounds and iota are recomputed under
   LR' at the same time.
2. Methods text for LR', K11 and the half-sample shape interval.

Packaging (API, tests, tutorials: Phase 8) waits for the PI.

### 2. Organs and their structural cells share one ordered body time at different volumes

**What we show.**
- **One ordered time.** Organs share an ordered body time. The 40-tissue phase map is read untimed over the whole day
  (circular r 0.966 against recorded times; A123b, design F).
- **Volumes differ.**
  - Organs express this time at different volumes: gain spans 3.1-fold over 25 solid tissues and 9.2-fold with whole
    blood and testis.
  - Composition does not explain the spread (A323: predicted 1.29-fold, observed 2.89-fold).
  - Nor do ischaemic time and RNA quality (A356: at most about 4 % of the spread).
  - Nor does mRNA stability: the differences are there in full in the pre-mRNA (slope 1.05, 90 % 0.98 to 1.12, against the shared clock
    state; 1.06, 0.97 to 1.16, against the hour of death; A548), which runs ahead of the mRNA in all 23 organs. An organ's volume is
    therefore set at or before transcription: by what reaches the clock's promoters, or by how many cells carry the clock in step.
  - Organ gain ranks agree across species beyond matched genes (A384), carried by the baboon-sheep pair.
- **Structural cells carry the clock state.**
  - Stromal-vascular cells share the clock state with a tissue's other cells more than lymphocytes do. This holds
    beyond gene sets, in independent atlases and in living tissue (A272, A274, A280, A282, A283).
  - Tissue lymphocytes show no clock; in gut T cells, even one as weak as in mice is excluded (A281, A561-A563).
  - Yet every class, lymphocytes included, shares the person's glucocorticoid-target and immediate-early states (A275).
- **Cell types near one phase.** The fine cell types of an organ sit close to one phase (SD 0.4-1.6 h; A429, A437).
  Offsets of single types are below the atlases' power (A443), so no lead or lag of a single type is claimed.
- **Individuals differ in volume, in human sudden deaths and in sheep.**
  - In sudden deaths, persons differ in a body-wide clock volume that every organ follows (core-loop leverage 0.714, beyond matched and
    responsive genes; A336).
  - It is not the time of death (A336c).
  - It is present in violent fast deaths (A367).
  - It is present in healthy sheep killed quickly, on 14 genes (0.558, beyond both gene-set families; A385b, D), so it does not need a human death or an
    illness. It is smaller than in GTEx at the same design (0.64-0.72), does not come from the measured glucocorticoid state (A385c) and does not depend
    on the waveform (A385d). It depends partly on PER1, PER2 and NR1D1 (A449). The core loop alone is undecided (0.316; little power there), not negative.
  - It is not seen in living people. In 680 women, what fat and skin share is not beyond matched genes at the same phase (A368), nor beyond what the shared
    biopsy time gives (A366). A volume as large as in the deaths is excluded, one under half that size is not.
  - Persons with a higher glucocorticoid-target state at death have a quieter shared clock (A360, A361). Violent
    fast deaths do not show this link (A367, underpowered), so it reads as agonal.
- **Exceptions.**
  - Whole blood carries little time in either layer (A376), the expected exception: most of living blood's time-of-day
    signal is leukocyte composition (median retained share 0.30 after composition; A520, D). PER1-3 keep 83-90 % of
    theirs, a composition-free morning rhythm.
  - The brain's lower coupling is not specific to the clock genes (A263).
- **Compass.** This section is the reference on every axis:
  - pattern: organs and structural cells are patterned, lymphocytes are not;
  - phase: one ordered map;
  - volume: by organ and by person;
  - coupling: §3.

**Evidence.**

| amendment | what was tested | result | label | place |
|---|---|---|---|---|
| A123b (design F) | untimed whole-day organ map against recorded time | circular r 0.966 | R | 2a |
| A104 (archive table, plan §10) | organ gain spread, from the fitted shared variance S | 3.10-fold over 25 tissues (S 1.075 sun-exposed skin to 10.33 GE junction); 9.24-fold with whole blood and testis | D (arithmetic) | 2b |
| A323 | composition times conserved class gains predicts organ gain | predicted 1.29-fold vs observed 2.89-fold, 8 tissues; rho 0.524, p 0.098 (FAIL) | R | 2c |
| A356 | within-tissue gain against ischaemic time and RIN | ischaemia +0.010 (-0.018 to 0.038), RIN -0.006; at most about 4 % of the organ spread | C | 2c |
| A548 | is an organ's volume set before the mRNA: volume in pre-mRNA against volume in mRNA, 23 organs, 265 donors | slope 1.05 (0.98-1.12); by hour of death 1.06 (0.97-1.16); core loop 0.99 (0.88-1.11); pre-mRNA 0.91 h ahead (0.84-0.99) | C | 2c |
| A553 | the same in 12 organs of mice killed at set times | not read: the control fails (pre-mRNA lead -0.04 h, 95 % -0.41 to 0.36) | R | S2 (limit) |
| A355 | living tissues reproduce the GTEx organ-gain ratios | not shown (pooled T 0.003 vs GTEx 0.232); the fat pair is not decidable | R | S2 (limit) |
| A384, A394 | organ gain ranks agree across species; mouse | T 0.386, p 0.006, matched q95 0.276, carried by baboon-sheep (0.653); the mouse does not rank as the others (D, deviation) | C / D | S2 |
| A272, A274, A280, A283 | stromal-vascular cells share the tissue's clock state more than lymphocytes (no host; calibrated test) | D 0.277 / 0.152 / 0.413; p_cal matched / responsive 0.007 / 0.014, 0.020 / 0.014, 0.004 / 0.016 | R | 2d |
| A282 | the same contrast in living tissue alone | D 0.225, p_cal 0.011 / 0.011 | D | 2d |
| A281, A287, A321, A326 | tissue lymphocytes carry a clock readable between donors; design bound | no readable clock (A321 combined p 0.465); bound about 0.7 of the fibroblasts' (power 0.996 / 1.000 at 0.70) | R | 2d |
| A561, A562, A563 | the same with the current pattern test; clock of mouse size (0.25 of the fibroblasts') | nine atlases: T cells p 0.002, but not beyond gene sets; breast, the main source, not seen in a second atlas (LR' 0, 45 donors; power 0.61). Gut T cells: a clock of 0.25 found in 1.00 of draws, if as regular as the fibroblasts' (post hoc; ileum and rectum). B cells: ileum only | C | 2d, Methods |
| A275 | sharing of clock, glucocorticoid-target and immediate-early states, by class | lymphocytes: clock 0.172 (matched 0.167), GC 0.390, IEG 0.392. Stromal-vascular: clock 0.333 (matched 0.237), GC 0.524, IEG 0.535 | D | 2e |
| A429, A437, A442 | phases of fine cell types within an organ, against gene sets | SD 0.4-1.6 h over ten organs; single-type offsets beyond gene sets in 2 of 81 (lead and lag claims withdrawn) | R / D | 2f |
| A443 | power for per-type offsets at the atlases' donor counts | a 1 h shift detected in 1.2 % of spike-ins, 2 h in 33 %, 3 h in 54 %; recovery unbiased | C (calibration) | 2f legend |
| A293 Part 3, A350 | class gain relative to endothelium across organs | within about 1.4-fold (fibroblast +0.228, epithelium -0.220, myeloid -0.399, log); core holds in 4 of 5 classes (not mural) | R | S2 |
| A295 | composition moves the phase of a sample's clock state | within +-0.13 h per SD | R | S2 |
| A288, A274, A280 | macrophages; cortex cell classes | macrophages share like stromal-vascular cells but are matched by responsive genes; cortex classes pooled PASS, not replicated in the largest cohort | R / C | S2 |
| A336 part 2 | persons differ in a body-wide clock volume (half-host leverage) | core 0.714 (matched q95 0.621, responsive q95 0.692, p 0.001); 14 genes 0.765; 244 donors | R | 2g |
| A336c | person volume is not the time of death | leverage 0.714 unchanged within 2 h bins of the recorded time | D | 2g legend |
| A367 | person volume in violent fast deaths | Hardy 1 core 0.726 (34 donors), beyond both families | D (scored at power 0.775 < 0.8) | 2g |
| A375, A360 H360.2, A312 | batch, centre, composition, genome axes; RIN and ischaemia; elasticity | 81 % of the pairwise leverage kept with all removed; technical partial R² 0.005; every organ follows nearly in proportion (median elasticity 1.19) | R / C | S2 |
| A385b | person volume in rapidly killed sheep | 14 genes 0.558 (beyond both families); core 0.316 (not); the paired difference 0.222 (0.124 to 0.337) excludes 0, so PER1, PER2 and NR1D1 add to it (A449) | D (registered deviation) | 2g |
| A366, A368 | person volume in living women (fat and skin from one biopsy) | A331 withdrawn (shared biopsy time); GTEx-size volume excluded, a smaller one not | R | S2 |
| A360, A361 | higher glucocorticoid-target state, quieter shared clock (deaths with a terminal phase) | -0.235 (-0.352 to -0.109); core -0.184, below all 400 gene sets | C | 2h |
| A367 H367.2, A386 | the glucocorticoid link in violent fast deaths and in sheep | reverses in violent deaths (+0.225; not decidable, power 0.24); not seen in sheep at the GTEx size | D / C | 2h legend, S2 |
| A376 | post-mortem time-of-death signal, by layer | blood carries little in either layer; the clock leads the responsive layer in 19 of 19 other tissues | R | S2 (blood) |
| A520 | living blood: time-of-day genes against leukocyte composition | median retained share 0.297 (IQR 0.18-0.48); PER1 0.90, PER2 0.90, PER3 0.83 | D | S2 (blood) |
| A263, A289 | the brain's lower coupling is specific to the clock genes | no: matched and responsive sets drop as much (clock at the 75th / 88th percentile); the barrier does not explain it | R | S2 |
| A296, A299 | the human adrenal's place in the organ map | +4.42 h from the other organs on its whole clock; moves with the steroidogenic score (-1.10 h per SD) | R | S2 (optional) |

**Figure 2. Organs and their structural cells share one ordered body time and express it at different volumes.** Size:
full A4, 8 panels.
- a. Compass map. 40 GTEx tissues as needles on one clock face (direction: untimed whole-day offset; length: relative
  volume), coloured by organ system (A123b, design F).
- b. Ranked dot plot. Organ gain (square root of S) for 27 tissues, with intervals. Whole blood and testis are marked as
  the outer exceptions, and the 3.1-fold span of the solid tissues is shaded (A104 table).
- c. Scatterplot. Organ gain predicted from composition and conserved class gains against observed gain, 8 tissues
  (A323). Insets: within-tissue slopes of gain on ischaemic time and RIN, with the share of the organ spread they could
  produce (A356); organ volume in pre-mRNA against mRNA, 23 organs on the identity line (A548).
- d. Forest plot. Clock-state sharing of stromal-vascular cells minus lymphocytes (D), per atlas set and in living
  tissue, with calibrated gene-set bands (A272, A274, A280, A282, A283). Side bar: lymphocyte detectability bound
  (A326).
- e. Heatmap. Sharing of clock genes, glucocorticoid-target and immediate-early programmes by cell class, against
  matched genes (A275). Lymphocytes share the systemic programmes but not the clock.
- f. Small multiples. Compasses of the fine cell types of five organs (lung, heart, liver, kidney, colon): needles close
  to one phase; SD of offsets against the gene-set SD (A437, A429).
- g. Dot plot over gene-set distributions. Person-volume leverage: GTEx core and 14 genes (A336), violent fast deaths
  (A367), sheep (A385b). A grey band marks what timing alone gives.
- h. Scatterplot. Shared clock volume against glucocorticoid-target state, in deaths with a terminal phase (A360, A361),
  with violent fast deaths overlaid (A367).

**Figure S2. Healthy reference, details (free format).**
- **Blood and the brain.**
  - The blood exception (A376).
  - Brain coupling, with gene sets (A263, A289).
- **Organ volumes.**
  - Cross-species gain ranks (A384, A394).
  - Living-tissue gain ratios (A355, limit).
  - The adrenal's place in the organ map (A296, A299; optional).
- **Cell classes.**
  - Class gains across organs (A293 Part 3, A350).
  - Macrophages (A288).
  - Cortex classes (A274, A280).
  - Composition does not move phase (A295).
  - Per-type offset power (A443).
- **Person volume.**
  - Controls (A336c, A375, A360 H360.2, A312, A363 part 2).
  - Living women (A366, A368).
  - Sheep (A385b-d, A386).

**Tests for §2.** The claims as worded need no new test. Two sentences need care before they enter the text:
1. **Blood. Done (A520, D):** most of living blood's time-of-day signal is leukocyte composition; the PER genes keep
   theirs.
2. **Organ gains** are measured post mortem only (A355 FAIL in living pairs), and the text says so. Living organ-level
   data (STARNET) would test it; that is an outward-facing request, so the user decides.

### 3. Louder organs follow body time more closely, as damped oscillators set by their drive

**What we show.**
- **Coupling rises with volume.**
  - Across organs, in four mammals: human rho 0.745, baboon 0.503, sheep 0.629, mouse 0.477, each beyond the gene sets
    (A383, A394).
  - Measurement cannot produce it: a perfectly locked tissue reads about 0.97 at every GTEx design (corrected rho 0.717;
    A291).
  - It is robust to a gene-level noise model (A463c B2).
- **Own noise barely grows with volume.**
  - With known sampling times (12 baboons, 33 organs), an organ's own clock noise grows far less than its squared
    gain (b_t 0.219, -0.010 to 0.420; A395).
  - This is specific to the clock: the rhythmic output programmes of the same organs amplify their noise (median slope
    0.729 over 109 sets; none as low as the clock; A407).
  - In untimed GTEx tissues, the own term 2ψ varies 4.6-fold while S varies 9.6-fold over 25 solid tissues and 85-fold
    over 27 (A294b, A291; D).
- **The frame.** Organs therefore behave as damped oscillators driven by the body's rhythm. They differ mainly in how
  strongly the drive reaches them, not in their own fluctuation. Fingerprint slopes: 0 for drive, 0.5 for damping, 1
  for readout scale (METHOD 3b; the frame is E, the tests are C). The difference sits upstream of the mRNA (§2, A548), as a
  difference in drive requires.
- **Within organs: the same fingerprint when the day is lost.** In slow deaths the shared rhythm falls (-1.04 log, 90 % -1.31 to -0.77) and the
  organs' own noise stays (-0.02, -0.25 to 0.21), as a weaker drive leaves it. A stronger damping would lower own noise by half as much as the rhythm
  and is excluded (0.50, 0.26 to 0.74, above 0; A554, C). Intensive care fits the same reading: with one model for donors with a living brain own
  noise stays too (+0.11, -0.21 to 0.42); with the groups fitted apart it is not known well enough (A549). The kappa of A412 (-0.054) contained
  gene-level noise.
- **Experimental drives behave as the frame predicts.**
  - A 12 h behavioural shift for three days turns the human muscle clock by only 2.7 h (core loop 4.1 h). The clock
    keeps about half its daily excursion (0.56; core 0.38), while the rhythmic outputs follow behaviour (11.6 h) (A257,
    A261).
  - In mice, removing the feeding rhythm keeps three quarters of the liver clock's amplitude and moves it 1.6 h, far
    above what additive cues predict (A297).
  - Conflicting feeding drives cost amplitude most where the two drives are balanced (A322, A324).
  - Re-alignment after a shift takes one to two weeks (A201, A257; E). This includes the time the central clock itself needs to move, so it is
    an upper limit for the organs' own time constant.
  - In intensive care, where daily cues are lost, about half of the shared variance remains, and it holds for weeks (rate -0.032 per day, -0.089 to
    0.009, A547; the clock alone, A550). A weakened drive would leave this; a drive that is gone would not.
- **Boundaries of the frame, stated in the text.**
  - The across-organ own-noise law is not replicated in mice (A397, A425).
  - Conflicting mouse drives lower own noise partly (A415).
  - A fitted population-of-oscillators model is inadequate (A310).

**Evidence.**

| amendment | what was tested | result | label | place |
|---|---|---|---|---|
| A383, A394 (A104, A271) | coupling against volume across organs, four mammals, against gene sets | rho: human 0.745 (matched q95 0.276), baboon 0.503 (97th percentile), sheep 0.629, mouse 0.477 (p 0.032) | R (mouse C) | 3a |
| A291 | measurement ceiling of c at each GTEx design | ceiling 0.966-0.977; rho(amplitude, c / ceiling) 0.717 | R | 3a legend |
| A463b, A463c (B1, B2) | the relation under a gene-level noise model | robust on shared variance S: clock S above matched q95 in 26 of 27 tissues | R | S3 |
| A395 | own clock noise against squared gain, 33 timed baboon organs | b_t 0.219 (-0.010 to 0.420) | C | 3b |
| A407 | the same slope for rhythmic output programmes | clock 0.226 (0.029-0.508) vs 109 sets q05 0.487, median 0.729; 0 % at or below the clock | C | 3c |
| A294b (with A291) | personal departure against matched genes; own and shared terms across tissues | departure 2.6-fold matched, above in 27 / 27; 2ψ 4.6-fold vs S 9.6-fold (25 tissues) and 85-fold (27) | R (departure), D (arithmetic) | 3g |
| A412 | intensive care: shared rhythm against own noise, within organs | kappa -0.054 (-0.141 to 0.245); dS 0.625 log (1.9-fold); core loop kappa 0.236, descriptive; 45 % of the own noise is gene-level noise (A549) | C | S3 |
| A549 | the same with gene-level noise taken out; COPD beside it | intensive care a -0.73 (-1.06 to -0.40), own noise -0.27 (-0.74 to 0.19): drive, damping or dilution not decidable; COPD a -0.45 (-0.81 to -0.09), own noise -0.06 (-0.60 to 0.47) | C (not decidable) | S3 |
| A547, A550 | does what is left of the rhythm fade with days on the ventilator? | no: -0.032 per day (-0.089 to 0.009), clock alone -0.030 (-0.099 to 0.014); the rate tested, -0.247, assumed that all drive stops and clocks fade over 8 days | R (FAIL, decidable) | S5 |
| A257 | 12 h behavioural shift: muscle clock shift and excursion (11 men) | shift 2.68 h (1.81-3.59), core 4.06 h (2.57-5.68); excursion 0.561 (0.486-0.661), core 0.376 (0.321-0.465); positive control rho 1.336 | R | 3e |
| A261 | genome-wide rhythmic transcriptome after the shift | follows behaviour: 11.65 h, excursion ratio 0.854 | R | 3e |
| A297 | removing the feeding rhythm, mouse liver | amplitude 0.724 (0.657-0.792) vs additive predictions 0.148 / 0.288; shift +1.575 h | R | 3f inset |
| A322, A324 | conflicting feeding drives: amplitude against a clock-neutral mix | the mix is rejected (Q 31.86 and 185.4, both p 0.0005); liver 0.712 / 0.438, WAT 0.319, VAT 0.111, heart 0.589, kidney 0.648 | R / C | 3f |
| A201, with A257 (post hoc) | re-alignment time constant after a shift (includes the central clock's own shift: an upper limit for organs) | aorta 7.7 d (4.7-14.3); muscle core 8.5 d (5.5-14.5) | E | S3 |
| A397, A425 | the own-noise law across mouse organs | b_t 0.500 (0.286-1.050); not separated from the baboon | C / R | S3 (boundary) |
| A415 | own noise under conflicting mouse drives | kappa 0.498 (0.268-0.794); the two laboratories differ | C | S3 (boundary) |
| A408 | own term against cell sampling; incoherence among cells | excess 0.0004 (upper 0.0067); s² 1.30 vs gene-set q95 2.05 | C | S3, Discussion |
| A413, A417 | baboon outputs follow their organ's own departure; Bmal1 knockout own noise | outputs: rho 0.138 vs q95 0.248 (FAIL); knockout descriptive | C / D | S3 |
| A310 | fit of a driven population-of-oscillators model | inadequate (blocks A-C fail) | R | S3 |
| A319 | forebrain Bmal1 knockout mice: organs drift or reorder | new reproducible order under restricted feeding (6 of 6 organs); post hoc: 4 of 6 organs move 7-10 h relative to the liver with timed food | R / E | S5 (beside brain death) |
| A262, A124, A156 | forced desynchrony in blood; per-subject cue-shift estimators | blood programme damps to about a third, displaced about 4 h; per-subject estimators uninformative (MDE 7.3 h and 13.1 h) | R / C | S3 |

**Figure 3. Louder organs follow body time more closely and behave as damped oscillators that differ in drive, not in
their own noise.** Size: full A4, 7 panels.
- a. Scatterplots (4 small multiples). Coupling against relative volume per organ in human, baboon, sheep and mouse, with
  rho and the matched and responsive gene-set bands (A383, A394). The measurement ceiling is a dashed line (A291).
- b. Log-log scatterplot. Own clock noise against squared gain across 33 timed baboon organs. The fitted slope b_t is
  shown with the reference slopes 0 (drive), 0.5 (damping) and 1 (readout scale) (A395).
- c. Histogram. b_t of 109 rhythmic output-programme sets, with the clock's value marked (A407).
- d. Scheme. A damped oscillator driven by the body's rhythm, drawn on the compass centre plane (shared rhythm against
  own noise). Drive moves an organ along the shared-rhythm axis and damping along the diagonal. An arrow marks the
  across-organ gradient.
- e. Compass pair. Human muscle clock before and after a 12 h behavioural shift (3 days):
  - the clock needle turns 2.7 h (core loop 4.1 h) and shortens to 0.56 (core 0.38);
  - the outputs' needle turns 11.6 h (A257, A261).
- f. Scatterplot. Clock amplitude ratio per mouse tissue under conflicting feeding, against the tissue's weight on the
  feeding drive, with the chord of a clock-neutral mix (A322, A324). Inset bar: amplitude kept when the feeding rhythm
  is removed, against the additive-cue prediction (A297).
- g. Scatterplot (untimed human). Own term 2ψ against shared variance S across 27 GTEx tissues: own noise varies far less
  than shared rhythm (A294b; descriptive).

**Figure S3. Boundaries and controls of the oscillator frame (free format).**
- **Robustness.**
  - The measurement ceiling (A291).
  - Gene-noise robustness (A463b, A463c).
  - Personal departure against matched genes (A294b; the coherent-shift split of A329 is E).
- **Boundaries.**
  - The mouse own-noise law, not replicated (A397, A425).
  - Conflicting mouse drives (A415).
  - The population model (A310).
- **Cells and outputs.**
  - Own term against cell sampling (A408).
  - Outputs against their organ's own departure (A413).
  - Bmal1 knockout own noise (A417, D).
- **Shifts and drives.**
  - Re-alignment time constants (A201 with A257; E).
  - Aortic cell classes shifting together after a 6 h advance (A201, D).
  - Forced desynchrony in blood (A262).
  - Per-subject estimator limits (A124, A156).

**Two routes to desynchrony** (the hinge to §5-§7). If systemic cues (feeding, glucocorticoids, temperature, activity)
drive damped tissue oscillators, disease can desynchronise organs in two ways:
- **Systemically**, by changing a cue. Each organ then shifts according to how much it relies on that cue: an organ
  that follows feeding more, such as the liver, moves more when feeding is mistimed. This is how high-fat feeding
  desynchronises the mouse liver, and how conflicting feeding drives cost amplitude where they balance (A297, A322,
  A324). The route predicts organ-specific offsets, largest in the organs most reliant on the changed cue.
- **Locally**, through a tissue's own cue ("shifted") or a tissue that stops following ("detached"). The route predicts
  offsets confined to one tissue, with the rest of the body in step.
- A systemic change of cue strength rather than timing lowers every organ's shared rhythm together ("quieter"), with
  phase and order kept.
- §5-§7 ask which route disease takes. The routes are stated from the frame (E), after part of the disease data were
  seen, and the text says so.

**Tests for §3.** The claims as worded need no new test. The frame stays labelled interpretive (E), with C tests, and
two limits are stated:
- The human across-organ own-noise statement is untimed (A294b, D); the timed test is in the baboon (A395, C).
- The frame is not replicated in the mouse.

Which cause lies behind a quieter clock was asked in three human states, with no answer at the sizes available: tumour stroma
(A514), intensive care and COPD (A549). The text says "quieter" and names no cause.

### 4. Before birth, organ clocks take shape organ by organ

**Why this section stays whole** (user, 2026-12-21). It is unexpected biology, and the worked example of how a reading climbs from
"the clock genes covary" to "a clock runs", in steps that any reader can apply to their own untimed samples:
1. a pattern beyond shuffled genes and shuffled peak times (gate of stage 1);
2. beyond gene sets that respond to hormones and stress (specificity);
3. replicated blind and in other laboratories;
4. of the size that adult tissue shows at the same design, or a stated smaller size excluded (A240, A535);
5. a turn, not a line (iota);
6. not a mixture of cells;
7. present without the genes that hormones move directly (PER1, PER2, NR1D1);
8. what would settle it: samples with known times, or pre-mRNA running ahead (neither shown before birth: A328b, A338).

The adrenal passes 1 to 6; on 7 its core loop keeps the pattern (A328) but not a measurable size (A535: not decided). The lung passes
1, 2 and 4, and 7 is borderline (A269). The heart and kidney stop at 1. For the adrenal, the
text says (user, 2026-12-22): "The fetal adrenal carries the clock's pattern from the first trimester, in independent laboratories and in the core clock
genes alone, and its states turn rather than move along one line. As the fetal adrenal clock is known to cycle in rats, this is best explained by a clock
already at work before birth. Its period, and how far it depends on the mother, remain open." Limits beside it: the rat work is close to birth, the blind
samples are from weeks 7 to 11; hormones acting on the clock genes stay the alternative; the core loop keeps the pattern (A328) but not a measurable size
(A535). Lung and liver: "pattern" only (condition 2: lung clock, liver not decided; A572). The delay between pre-mRNA and mRNA is quoted as compatible with a daily rhythm and too imprecise for a period
(0.90 h, -0.78 to 2.86, 14 genes; core loop 0.04 h, -1.10 to 0.98; liver 0.60 h, -0.11 to 1.08; A328b), all three in S4.

**What we show.**
- **Only stage 1 is read.** Fetal samples carry no sampling times, and the organs of one fetus are too few to estimate
  a body time (A241; the four-organ gate rests on one fetus, A505). Two questions remain:
  - Do the clock genes covary between fetuses in the clock's pattern?
  - Is the shared state a turn (a clock) rather than a line (a slow factor such as gestational age)?
- **The adrenal.** The fetal adrenal does both:
  - It replicates blind in 32 unseen adrenals (C 0.592; the core loop alone 0.803; A328).
  - It holds before 12 weeks and in cohorts from other laboratories (A242).
  - It sits in the cortex, not the medulla (A244).
  - Its shared state is a two-dimensional turn, not one slow factor (iota 0.414; A340).
  - Cell composition does not explain it (A438).
  - LR' agrees (A502).
- **The lung** carries the pattern too (C 0.530; LR' BH p 0.020; A243, A502). Its glucocorticoid-responsive signal
  layer keeps the clock's phase relations (A307), and its core loop alone is borderline (A269).
- **The liver** joins once cell composition is removed: clock-shaped by LR' and beyond both gene-set families with
  marker-class and genome components (A516, R; p 0.0085 and 0.0080). Without composition removal the call depends on
  the age model (A502, A516 post hoc E), which is why A438 and A502 read it as fragile.
- **Heart and kidney.** Both are unpatterned (heart C 0.032 over 72 fetuses; kidney 0.017), at designs that exclude a
  clock of half (heart) or three quarters (kidney) of the adult size (A243, A240). The same organs pass after birth
  (A237-A239 controls).
- **The brain** is unpatterned before birth and patterned from infancy in one cohort (Kang; A239, A332 D4,
  descriptive). Two cohorts disagree on the exact windows.
- **Mouse.** In the late mouse embryo, hepatocytes are patterned (A309).
- **Not a matter of glucocorticoid responsiveness** (A341, D; user, 2026-12-22). The organs that carry the pattern are not those that respond most: the
  adrenal cortex has the lowest receptor level of six tissues and the strongest pattern, while heart and adrenal medulla vary most in glucocorticoid
  targets and have none. Seven organs are too few to rank (detectable rho 0.90).
- **Not hourly pulses** (A328b, A338, A339; E, conditional on adult-like mRNA lifetimes of about 1 h). The pre-mRNA delay would need an input period of at
  least about 10 h in the adrenal core loop and the liver, also when the estimator's under-reading is allowed for (3.6 h on the 14 adrenal genes).
- **What fetal data cannot say.**
  - Whether the pattern cycles with a 24 h period: there is no timed fetal sample, and the pre-mRNA timescale argument
    is E (A338, A339).
  - Whether it is autonomous or driven by maternal signals.
- **Compass.** This section shows the passage from unpatterned to patterned, organ by organ. A fetal heart's
  "unpatterned" means not yet formed. A colorectal cancer cell's "unpatterned" (§7) is a loss, because its adjacent
  epithelium is patterned.

**Evidence.**

| amendment | what was tested | result | label | place |
|---|---|---|---|---|
| A328 part a | clock genes and core loop covary between fetuses in the clock's pattern, 32 unseen adrenals (7-11.5 wpc) | C 0.592, p 0.0021 (matched q95 0.381, responsive q95 0.408); core 0.803, p 0.0002; leave-one-gene-out 0.492-0.786 | C | 4c |
| A242 | adrenal before 12 weeks and in other laboratories (59 adrenals, none from the discovery cohort) | late 0.552, Schroder 0.651, early 0.732 (PASS x3) | C | 4d |
| A244 | cortex against medulla | cortex C 0.608 (Holm 0.0075); medulla -0.048 (FAIL, powered at the adult size) | R | 4d |
| A340 | two-dimensional turn against a single slow factor (iota) | del Valle 14 genes iota 0.414 (line q05 0.974); core 0.555; liver 0.677 | C | 4e |
| A438 | cell composition explains the covariation | adrenal 0.592 to 0.584, core 0.803 to 0.806 (robust); liver 0.583 to 0.426, lost under broader models | C | 4e, S4 |
| A516 | fetal liver under LR', composition removed | LR' p 0.0085 (marker PCs), 0.0080 (genome PCs), beyond both families; depends on the age model without composition removal (E) | R | 4b, S4 |
| A502 | LR' against C in the fetal compartments | adrenal BH p 0.0010, lung 0.020 (both clock-shaped); liver C 0.030 vs LR' 0.063 (C only); heart and kidney neither | registered audit | 4b marker |
| A535 | organised clock-plane variance against that of adult tissue | lung and adrenal: adult size; liver, kidney and heart: not shown at a size adult tissues always show at hospital hours | C | 4b |
| A243 | pooled open cohorts: lung, liver, heart, kidney | lung 0.530 (Holm 0.026), liver 0.583 (Holm 0.025), heart 0.032 (n 72), kidney 0.017 (n 53) | R | 4b |
| A240, A243 power | detection bounds of the negatives | heart: half the adult size excluded (pass 0.800 at 0.5); kidney: three quarters (0.995 at 0.75) | C (calibration) | 4b |
| A237-A239 | organs of one fetus, gonad classes, prenatal brain; postnatal controls | prenatal FAIL, bounds 0.75-1 x adult; postnatal controls pass (heart 0.841, kidney 0.708, liver 0.714, forebrain 0.539, hindbrain 0.828) | C | 4b, S4 |
| A238 | fetal gonad cell classes | endothelium close to passing (C 0.523, Holm 0.056); other classes negative | C | 4b |
| A239, A332 D4 | brain trajectory (Kang; Cardoso-Moreira) | Kang prenatal -0.166 (n 20); birth to 12 y 0.735 (p 0.003); the cohorts disagree on windows | C (A239) / D (D4) | 4f |
| A307 | the signal layer (glucocorticoid-responsive clock genes) keeps its phase relations to the core | lung W 0.076 (97th percentile), L 0.204 (100th); cortex W only; liver neither | R | 4g |
| A269 | lung and liver after glucocorticoid adjustment; core loop alone | lung:gc 0.572 (Holm 0.0067); lung core 0.473 (p 0.060); liver core not beyond responsive genes | R | S4 |
| A264, A266 | single-cell cortex pseudobulks (34 fetuses); hormone receptors | core alone 0.417 (p 0.057): excludes a core of three quarters of the adult size, not half; MC2R and MRAP high, no melatonin receptor (D) | R / D | S4 |
| A309 | late mouse embryo organs | hepatocytes C 0.642 (Holm 0.0115); heart, kidney, lung, adrenal fail | R | S4 |
| A241, A505, A181 | can fetal organs share a time? | not powered (A241 pass 0.140); the four-organ gate rests on one late fetus (A505, post hoc); whole-organ gates design-limited (A181) | C / E / R | S4 (limit) |
| A338, A339 | input timescale from the pre-mRNA lead | hourly pulses excluded only if fetal mRNA lifetimes are adult-like | E | Discussion |

**Figure 4. Before birth, the adrenal cortex and the lung already carry the clock's pattern, while the heart and kidney
do not.** Size: 3/4 to full A4, 7 panels.
- a. Scheme. What stage 1 tests in fetal tissue:
  - covariation of the clock genes between fetuses in the clock's phase relations (C, LR');
  - the shape of the shared state, a turn (clock) against a line (slow factor) (iota).
- b. Forest plot. Fetal coherence per organ (adrenal, lung, liver, heart, kidney, prenatal brain, gonad endothelium),
  with the matched and responsive q95, the LR' call, and the fraction of the adult clock each negative excludes (A243,
  A240, A237-A239, A238, A502). Postnatal controls in grey.
- c. Dot plot over gene-set distributions. Blind adrenal replication on 14 genes and on the core loop, with the
  leave-one-gene-out range (A328).
- d. Forest plot. Adrenal replication by age (< 12 and >= 12 wpc) and laboratory (A242); cortex against medulla (A244).
- e. Clock-plane scatter. Fetal adrenal states form a two-dimensional turn. Inset: iota against the line and no-clock
  nulls, before and after composition adjustment (A340, A438).
- f. Line plot. Brain coherence by developmental window (prenatal, infancy to childhood, adolescence) in two cohorts
  (A239, A332 D4; descriptive).
- g. Bar chart. The fetal lung's signal layer (W, L) against gene sets, with the cortex and liver beside it (A307).

**Figure S4. Fetal details and limits (free format).**
- **Liver.** Composition sensitivities (A438), the LR' flip (A502) and the composition-removed re-test (A516).
- **Limits.**
  - Leave-one-fetus-out of the four-organ gate (A505).
  - Organs of one fetus (A241).
  - Design-limited gates (A181).
- **Cortex.** Single-cell pseudobulks and hormone receptors (A264, A266).
- **Other organs.**
  - The negatives with their bounds (A237-A239, A240).
  - The lung's core loop and glucocorticoid adjustment (A269).
  - The mouse embryo (A309).
  - Developmental loudness: from 12 wpc, kidney carries large variance that is not clock-shaped (A332 D4).

**Tests for §4.** The claims as worded need no new test.
- The wording waits for the PI (Q43).
- No timed fetal sample exists (open question, Discussion).
- A484, the postnatal cortex, is not reported (user decision, 2026-12-12).
- **Done (A516, R):** the liver re-test robust to composition, under LR', passes. The abstract names it (user, 2026-12-19).

### 5. Systemic disease keeps internal synchrony, psoriatic lesions break it locally, and in brain death their order appears changed

**What we show.** The same compass reads every context, against the expectation of §3.
- **Phase limit per condition (Table 1 of the draft).** Organs together (90 %): smoking 0.1, COPD 0.2, hypertension and heart disease 0.3, diabetes 0.4, obesity 0.5, depression 0.6 h;
  one organ, typically 0.8-1.8 h.
- The systemic route is not seen. Chronic disease and ageing change nothing at stated limits; organ offsets stay
  within about 0.4-0.8 h, the metabolic organs (liver, adipose, muscle: the feeding-cue case) do not move in
  diabetes (+0.02 h, -0.25 to 0.30; A235), and organs that rely more on feeding in mice do not lead in people (a graded lead above 0.53 h in
  diabetes and 0.81 h in obesity is excluded; A543). If human organs weigh meals as mouse organs do, the meal cue itself reaches them at most
  1.0 h (diabetes) or 1.5 h (obesity) earlier than the other cues do (E: the same bounds over the liver-heart difference in weight, 0.548),
  against several hours in mice on a high-fat diet. Inflammatory bowel disease does not move the gut: 563 paired lesions keep
  the patient's time within about half an hour (A479).
- **COPD, an observation in GTEx sudden deaths only.** The clock's amplitude is lower across the body, with organs coupled and in phase. The lungs of
  living patients do not show it (A555), so no claim is built on it.
- Synchrony breaks locally, in psoriatic lesions (a local cue, visible at transcription). Inflamed gut and psoriatic
  skin are both inflamed barrier tissues: one runs about 1.5 h late, the other does not move, so the local break is
  specific to the lesion, not a general effect of inflammation.
- Non-physiological states show how far the system can be pushed. When people die slowly, or lie in intensive care, the body loses the time of day and
  its rhythm weakens, with the organs still in order. Brain death gives the organs a new order that the donors share.

**Steady.** Chronic disease leaves organ clocks steady at stated limits:
- **Coupling.**
  - T2D d* +0.018, within +-0.15 (A164, A202; all numbers of this list with own group baselines, A558).
  - Five more conditions are within +-0.05 (A233).
  - Obesity: +0.007 across the body (-0.067 to 0.082, within +-0.15; A546, fast deaths, ventilated donors and diabetes left out). The
    lean of A450 (-0.195 in the metabolic organs with ventilated donors in) shrinks to -0.016. Skeletal muscle alone couples less
    (-0.51, -0.87 to -0.15; below 95 % of gene sets; registered as descriptive).
- **Organ offsets.** T2D +0.02 h, obesity +0.22 h, which excludes the multi-hour advance of high-fat-fed mice (A235);
  upper bounds 0.4-0.8 h (A380).
- **Arrangement.** Upper bounds 0.22-0.53, against 0.621 in brain death (A379).
- **Volume.** A loss beyond 10 % is excluded in five of seven conditions (A382).
- **Ageing.** After death-type matching, old donors keep the volume of young ones (1.038, 0.995-1.083; outputs 1.030;
  A373) and their coupling and offsets (A231).
- **Inflammatory bowel disease (A479, registered compass scan).**
  - Paired gut lesions against the same patient's non-lesional tissue, pooled over 4 series and 563 pairs (blind
    primary): core-loop offset -0.16 h (-0.48 to +0.16), 14-gene offset -0.32 h (-0.67 to +0.02). Neither shifts; a
    shift beyond about half an hour, half the psoriatic delay, is excluded.
  - Crohn's disease against matched healthy donors (117 / 117, descriptive): epithelial offsets equivalent (enterocyte
    +0.26 h, secretory -0.26 h, stem +0.07 h); body coupling +0.005 (-0.041 to +0.052), steady (A558).
  - Inflamed against non-inflamed biopsies (TAURUS): body coupling steady (+0.027, +0.004 to +0.050; A558); endothelial and
    mural primaries exclude a knockout-sized change; mural offset -0.14 h (-0.71 to +0.44).
  - Limits: the Crohn's stem coupling primary rests on an ileum host that is not clock-specific; the TAURUS fibroblast
    offset stays undecided (95 % interval to -1.03 h); the IBD rectum keeps its words under LR' (A511).
- **Other cell atlases.** The scan calls no primary change in heart and liver atlases either (A479, descriptive).

**Limit of the COPD result (A555).** It rests on GTEx sudden deaths alone. In the lungs of 219 living patients with mostly mild or moderate COPD and 199
controls the clock is not quieter (+0.10, -0.05 to 0.26). The text says "in sudden deaths" and states the failed replication beside it.

**Quieter, in step: COPD in sudden deaths (not replicated in living lungs, A555).** Compared here: sudden deaths with and without COPD (R, registered on seen data).
- **Amplitude.** Against the recorded hour of death the clock keeps 0.82 of its amplitude (A545, p 0.002, Holm 0.004). The untimed clock-plane
  variance falls too (-0.241 log, beyond both gene-set families), and so does the rhythm the organs share (-0.45 log, -0.81 to -0.09; A549,
  largely the same donors).
- **Similar across organs.** 0.81 of the organs lie below 0 (null 95th percentile 0.73), without excess differences between them (p 0.49). In
  A549 15 of 16 organs are down; differences between organs of half a log unit would be found in 0.70 of the data sets only.
- **In step.** Coupling is unchanged (within +-0.05; A233), and so are offsets (A380). Not explained by long-term steroid use (A545).
- **Distance to the literature.** Reviews expect organs out of phase (`literature/chronic_disease_synthesis_2026-12-21.md`). What we find is one volume
  knob turned down by about a fifth for the whole body.
- **Cause: open.** Own noise is not known well enough to tell a weaker drive from a stronger damping or a weaker clock signal (A549), and the
  donors' glucocorticoid and inflammatory states account for about a sixth (0.16, -0.04 to 0.46; A551, D). Whether it arises before the
  mRNA is undecided: the pre-mRNA shows 0.70 of the loss, with wide intervals (A552).
- Diabetes is quieter across organs too, but not in timed amplitude (A545), so it is not named.

**Quieter, in order: where the day is lost, in slow deaths and in intensive care (non-physiological states).** Compared here: donors who died slowly
without a ventilator, and ventilated donors with a living brain, each against sudden deaths.
- **The time of day is lost.** The body's internal time follows the recorded hour of death in sudden deaths (R 0.63, 244 donors) and hardly in
  ventilated donors (0.14, 380 donors; 0.16 with a living brain, 0.17 in brain death; A27, A314). It is gone already in the third ventilated for the
  shortest time (median 1.6 days; A46), and just as much in slow deaths, mostly in hospital and without a ventilator (0.16; A27, A109c). The
  organs still share one time with each other. It is no longer the time outside.
- **Volume, in intensive care.** Clock volume falls clock-specifically: Q* +0.404 on 14 genes and +0.457 on the core loop, beyond every
  matched set (A315, A335).
- **The compass rerun** reads shared rhythm -0.657 (95 % -1.00 to -0.31, Holm 0.004), beyond its gene sets, "quieter (unbalanced: ischaemic
  time)". Matched on ischaemic time it gives nearly the same size, -0.599 (-1.08 to -0.12), also beyond the gene sets, but misses the correction
  at about 40 donors per arm (p 0.015, Holm 0.060; A558). Read without the recorded hours, which these donors' clocks no longer follow.
- **Coupling falls with it.** The organs' median coupling is 0.44 against 0.69 (A349), as it must when the shared rhythm shrinks. At a
  common host spread nothing is left of the difference (d* -0.024, -0.078 to 0.030; A558).
- **Order.** The organ order stays recognisable (rho 0.690; A293).
- **Time course.** What is left holds: over up to three weeks on the ventilator the loss does not grow (-0.03 per day, 90 % -0.09 to 0.01; A547;
  the clock alone, A550). When it begins is not resolved: 20 of 361 donors were ventilated for less than a day, and cues are lost with the
  illness, before the ventilator.
- **The ventilator is not needed (A554, C).** Slow deaths without a ventilator show the same: about a third of the shared variance is left (-1.04
  log, 90 % -1.31 to -0.77, against -0.85 in intensive care), beyond all gene sets, in all 16 organs, and without donors with COPD. The compass
  reads it too (-1.25, own noise and coupling steady; A558). Across the four groups the rhythm is the weaker the more the time of day is lost.
- **Cause: a weaker daily signal.** The organs' own noise stays while the rhythm falls (A554): what reaches the organs is weaker, their clocks are
  not more damped. Meals, light, movement and sleep no longer mark the day. The illness and its drugs come with the loss of cues and are not
  told apart from it.
- **What else was tested.** The glucocorticoid and inflammatory states that go with a quieter clock in sudden deaths predict a sixth of the loss
  (0.16, -0.03 to 0.33; A551). Whether the loss arises before the mRNA is undecided (0.60 of it shows in the pre-mRNA; A552). Sedation, catecholamines, light,
  continuous feeding and temperature control all start at admission and are not recorded.

**Reordered.** Compared here: brain-dead donors against ventilated donors with a living brain.
- **What comes first.** The organs of brain-dead donors share a clock, and its order is new. The registered test shows it (A317; p 0.0045 with
  own group baselines, A558), and the compass calls it on its own: agreement with the order of sudden deaths is 0.74 in ventilated donors and 0.18
  after brain death (p 0.002, 0.008 after Holm; A564, post hoc).
- **Volume.** Brain-dead donors' organs keep a shared clock of the same volume (equivalence within +-0.357; A315, A335).
- **Order.** It is a different order: D_rho 0.621, above every matched and responsive set (A317).
- **What stays descriptive.** Pair phases of ventilated donors are pressed towards 0 or 12 h (A109), as a state along one axis would do
  too. This stretching is shown, not tested. That such a common axis cannot make the new order by itself is tested (A377).
- **Robustness.**
  - It holds on the core loop (0.465) and after adjustment for ischaemic time and RNA quality (0.584; A318, A336).
  - It is not carried by one tissue (E).
  - It is not timed by intubation (A457c).
  - It is not explained by donor-management glucocorticoids (A136).
  - It cannot be produced by the donors' common axial factor (A377).
- **Origin.** The difference was found post hoc (A132b) after the registered tests had failed (A132). A317 and A564 use the same donors: a descriptive statement
  ("appears") until a second cohort exists (user, 2026-12-23). The A564 null was chosen on simulated data by preset criteria and is not itself post hoc.
- **A new shared order can exist: mice without a central clock** (A319, R; re-analysis of the published summaries of Izumo et al., eLife 2014; one sentence in
  Results, panel in S5; user, 2026-12-22). In constant darkness, forebrain *Bmal1* knockouts on timed food have organs spread round the clock, but each at a
  phase shared by all mice (6 of 6 organs); that order accounts for the whole spread within a mouse. Against the same knockouts without timed food,
  kidney, heart, lung and spleen move by 7 to 10 h relative to the liver, the pituitary does not (E, no interval).
  - Sentence: "In mice without a central clock, timed food likewise moves most organs, each by a different amount, into an order shared between animals."
  - Not a full parallel: these clocks also lose amplitude, except in the liver (the authors' figures; no source data), after more than 30 days without light,
    whereas brain-dead donors' organs keep their volume (A315).
  - Not an effect of the dissection (user, 2026-12-22): tissues were cut at the same hour in both conditions (10.5-13, and 12 with timed food), after the same
    time in darkness, so a reset would give the same phases. Only the food differed. The change between conditions carries the argument, not the agreement
    between mice, which without timed food (0.45-0.86, no known daily cue) may partly come from the dissection.
  - Limits: 11 mice, means only; phases recorded in culture, so food may act on the clock's phase in the animal or on how a weak clock (heart, spleen) reacts
    to explantation; the authors read the same data as loss of synchrony within the animal. Which signal could act so in brain-dead donors is unknown.
- **Compass rerun (A564, post hoc).** "Reordered against fast": D_rho 0.555, of which 0.08 is expected from the strength of the clocks alone; z 3.91 against
  gene-set 95th percentiles of 1.13 (matched) and 1.31 (responsive). It holds without blood (p 0.0005) and without any one tissue (p at most 0.0105).
  - The earlier p of 0.139 (A558) came from dividing by the clocks' reliabilities, which simulation rejects. Simulation also rejects permuting labels, as A317
    did, when one group's clocks are weaker. Of the three, only a null that keeps each group's clock strength is admissible.
  - The direct comparison of the two groups' orders, without the sudden deaths as reference, moves with gene sets (p 0.045) and is not called.

**Shifted.** Compared here: psoriatic lesions against the same patient's uninvolved skin.
- **Size.** Pooled over nine series, the lesions run -1.51 h on 14 genes (-0.96 h on the core loop), with nine of nine
  series negative (A347). The paper leads with the 14 genes (user, Q45, 2026-12-19).
  Without NR1D1 0.94 h (0.74 to 1.19), series weighted as for the size above (A623; 1.03 h weighted by patients; user, 2026-12-26); without any other single gene 1.5 to 1.6 h (A574). One message in the paper: they run late (user, 2026-12-23).
- **Replication.**
  - Held-out series: -0.907 h, p 0.002 (A451).
  - A blind cohort: core -1.00 h, at the line (A183, A335).
- **Specificity.** They run later than atopic lesions, by 1.25 h on 14 genes (0.75 h on the core loop; A347).
- **Robustness.**
  - The delay is present in pre-mRNA (A345).
  - It holds under every peripheral-tissue amplitude profile (A460, by the user's decision).
  - **Composition.** It survives adjustment for keratinocyte-state, proliferation and infiltrate scores (core -1.197 h,
    14 genes -1.681 h, beyond both families) and does not grow with the infiltrate: a shift of the same cells, not a
    mixture (A518 H518.1 PASS, H518.2 FAIL with power; R).
  - **The lesion's own profile.** On 14 genes the delay holds when the lesion is read on its own measured amplitude
    profile (-1.17 h). The core loop does not: it reverses under the registered read and shrinks to the atopic level
    with each arm on its own profile (A521, R / E). That untimed profile estimate is unreliable under hospital hours
    (A460 stage 1), so the core loop is "late under a shared skin profile (0.7-1.0 h), fragile to the lesion's own
    measured profile".
  - **Shape and single genes, simulated (A571).** Planted without a delay, no normal organ's shape and no late NR1D1 alone reads as late as the lesions; altered shapes do in at most
    2.5 % on 14 genes (PASS), in up to 18 % on the core loop, when altered more than in any normal organ (FAIL). In the Methods.
  - **Free amplitudes (A570)** are not used: 2.1 h on 14 genes, 0.1 h without NR1D1, the same in atopic skin. Clock targets are 0.4 h late, within matched genes (A487, post hoc; S5M legend).
- **Other lesions keep time.** Chronic lesions of periodontitis, osteoarthritis and carotid plaque keep their person's
  time (+0.01 h, MDE 0.69 h; A254). So do seven other chronic skin diseases, pooled over 13 series (-0.01 h, -0.37 to 0.35), among them
  hidradenitis, an IL-17-driven lesion like psoriasis: psoriasis runs 1.3 h later than it (A542).
- **Treatment.** In patients who clear, a delay of half the psoriatic one is excluded at week 12 (+0.24 h, -0.07 to 0.58 on the core loop); in
  non-responders it stays (-1.00 h). The contrast between the two is not decidable at this size (A541).

**In one sentence.** Synchrony holds in chronic disease, ageing and inflammatory bowel disease (steady), and breaks locally in psoriatic lesions (shifted). In non-physiological states it is quieted
(intensive care) or given a new order (brain death). Tumour stroma (§6) joins "quieter, phase kept".

**Evidence.**

| amendment | what was tested | result | label | place |
|---|---|---|---|---|
| A164, A202 | T2D and obesity: coupling of the metabolic organs (matched donors) | 90 %: T2D d* +0.018 (-0.022 to 0.058); obesity +0.011 (-0.074 to 0.095); equivalence +-0.15; own group baselines (A558) (obesity superseded by A450) | R | 5a |
| A233 | five chronic conditions: body-wide coupling | every 90 % interval within +-0.05 (hypertension +0.003, -0.018 to 0.023; depression the widest, -0.02 to 0.05); own group baselines (A558) | C | 5a |
| A235 | offsets of the metabolic organs in T2D and obesity | +0.02 h (-0.26, 0.30); +0.22 h (-0.21, 0.64); +-1 h equivalence; own group baselines (A558) | C | 5a |
| A379 | arrangement change against the brain-death margin | upper 90 % bounds 0.22-0.53 vs 0.621 (H379.2 PASS x7) | C | 5a |
| A380 | organ movement in hours | upper bounds 0.4-0.8 h (depression detection limit 1.6 h) | R | 5a |
| A382 | clock volume in chronic disease | loss beyond 10 % excluded in 5 of 7 (T2D 0.979, ischaemic heart disease 0.968); COPD and depression not excluded | C | 5a |
| A545 | body-wide dampening in chronic disease, sudden deaths | COPD Q -0.241 (Holm 0.04995), timed amplitude ratio 0.82 (Holm 0.004), no excess organ differences (p 0.49), not steroid users; T2D Q -0.194, timed +0.122 (p 0.73); four others not decided | R (registered on seen data) | 5a, 5c |
| A555 | COPD, lung of living patients, two independent surgical cohorts (219 against 199) | not replicated: log variance ratio +0.10 (-0.05 to 0.26); a loss of the GTEx lung's size (-0.53) excluded; surgery hours only, mostly mild disease | R | 5a, text |
| A552 | is the quieting there before the mRNA: change in pre-mRNA minus change in mRNA | COPD 0.12 (-0.03 to 0.26) for a loss of -0.38; intensive care 0.33 (0.01 to 0.65) for -0.83: undecided (designs just below their gate) | C (not decidable) | text |
| A549 | COPD: shared rhythm and own noise by maximum likelihood | shared -0.45 (-0.81 to -0.09), p 0.003; own noise not decidable; 15 of 16 organs down | R / D | S5 |
| A543 | do organs that rely more on feeding lead in T2D and obesity? | no (FAIL): -0.24 h (-1.01 to 0.53), -0.42 h (-1.66 to 0.81); no equivalence; the meal cue at most 1.0 h / 1.5 h early (E) | C | 5a |
| A546 | obesity: coupling in sudden deaths without diabetes | body-wide +0.007 (-0.067 to 0.082), metabolic organs -0.016 (-0.128 to 0.096); skeletal muscle -0.51 (-0.87 to -0.15), descriptive; own group baselines (A558) | C / D | 5a, S5 |
| A306 | gain and departure of the diseased organ against companion organs | factors of about 1.3-1.5 excluded (5 powered readouts) | R | S5 |
| A450, A455 | every chronic-disease and age verdict with RIN balanced; split of the obesity lean | every verdict stands except obesity in the metabolic organs: equivalence no longer decidable, d* -0.122 (-0.209 to -0.036), a lean towards lower coupling; the split into drive, own noise or offset is not decidable (A455) | R / D | 5a (obesity row), S5 |
| A373 | ageing: clock and output volume after death-type matching | 1.038 (0.995-1.083), core 1.051, outputs 1.030 | C | 5b |
| A231, A208 | ageing and sex: coupling and offsets | age d* +0.005 (MDE 0.037), offset -0.047 h; sex d* +0.022, offset +0.049 h; own group baselines (A558) | R | 5b |
| A101b | CHIRAL's fall in rhythmic genes with age, under death-type matching | -0.58 pooled to -0.20 matched (TMM); the difference narrowly fails | R | S5 |
| A479 | compass disease scan (Crohn's, inflamed colon, gut bulk pairs; heart, MASLD and others descriptive) | no primary called; 4 of 6 exclude a knockout-sized change; pooled gut core offset -0.16 h [-0.48, +0.16] | C / R (secondaries E, D) | 5h, S5 |
| A165, A167, A230 | single-cell disease rows (stromal-vascular), liver fibrosis, inflamed gut | nothing detected at MDE of about 1-1.5 h (phase) and d* 0.29-0.43 | C / R | S5 |
| A315, A335 | intensive care: clock volume against fast deaths (matched gene sets; core; age and sex matched) | Q* +0.404 / +0.457 (core), above all matched sets; matched +0.389 / +0.459 | R | 5c |
| A478 E1, A558 | the same in compass (paper mode, own group baselines, no recorded times), with the caliper companion | shared rhythm -0.657 [-1.004, -0.310], Holm 0.004, "quieter (unbalanced: ischaemic time)"; caliper -0.599 [-1.079, -0.119], Holm 0.060, not called; both beyond the gene sets | consistency check | 5c |
| A27, A314, A46, A109c | does the body's internal time follow the hour of death? | sudden deaths R 0.631 (244); ventilated 0.142 (380), living brain 0.158 (79), brain death 0.174 (301); by third of ventilation time 0.15 / 0.14 / 0.13; slow deaths 0.156 (106) | D (A46: C) | 5d |
| A554 | slow deaths without a ventilator: is the rhythm as weak as in intensive care, and does own noise stay? | shared rhythm -1.04 (-1.31 to -0.77) against -0.85 (-1.14 to -0.56) in intensive care; own noise -0.02 (-0.25 to 0.21); g - a / 2 0.50 (0.26 to 0.74); compass -1.25 (95 % -1.64 to -0.87), beyond its gene sets, own noise and coupling steady (A558) | C (share of the loss: estimate) | 5d |
| A547, A550 | intensive care: does the loss grow with days on the ventilator? | no: total -0.032 per day (-0.089 to 0.009), clock alone -0.030 (-0.099 to 0.014); the value at day 0 (-0.41; -0.69) is an extrapolation (20 of 361 donors below one day) | R (FAIL, decidable) | 5d |
| A551 | do the donors' glucocorticoid and inflammatory states predict the loss? | share 0.16 (-0.03 to 0.33) in intensive care, 0.16 (-0.04 to 0.46) in COPD (D) | R | S5 |
| A412, A549 | intensive care: shared rhythm against own noise | A412: kappa -0.054, with gene-level noise inside the own noise; A549 without it: own noise -0.27 (-0.74 to 0.19) against -0.73 (-1.06 to -0.40): cause not decidable | C (A549 not decidable) | S5 |
| A293 H293.2, A374 | order in ventilated donors with a living brain | rho 0.690 (matched q95 0.108, responsive q95 0.318); organs moved at most 1.8 h | R | 5e |
| A109 H109.1, A349 | shared state of ventilated donors; detection limits; descriptive moves | still clock-shaped (excess 0.310 vs fast 0.469); a single-organ shift is detectable only at 6-7 h; the loss is largest in the loudest organs (D) | C / D | S5 |
| A418 | outputs in intensive care | outputs gain shared rhythm (set dS -0.56 against the clock's +0.63; gate failed) | D | S5 |
| A317, A558 | brain death against ventilated donors with a living brain: arrangement | D_rho 0.621, p 0.0045 (0.0025 before own group baselines), above all matched (q95 0.092) and responsive (q95 0.152) sets | R | 5f |
| A132, A132b | registered brain-death tests; origin of the order result | H132.1-2 FAIL; order difference found post hoc (0.678 vs 0.161) | C (FAIL) / E | 5f legend, S5 |
| A336 part 4, A318 | core loop; adjustment for ischaemic time and RIN | core 0.465 (p 0.036); adjusted 0.584 (p 0.003) | R | 5f |
| A317 post hoc | one tissue carries the change | leave-one-tissue-out 0.50-0.72 | E | S5 |
| A315, A335 part 3 | brain death: volume against ventilated donors with a living brain | Q -0.136 (ratio 0.87), Q* +0.046 (69th percentile); equivalent within +-0.357 | R | 5f inset |
| A377 | the donors' common axial factor produces the loss of order | no: expected rho 0.602 (0.371-0.755) against observed 0.057 | C | S5 |
| A457c | the organ donors' clock state is timed by intubation | no: R_reset 0.010, R_frozen 0.036 against q95 0.10 (decidable) | C | S5 |
| A136, A325, A327 | donor-management glucocorticoids; post-mortem ischaemia; perfusion class | no robust GR difference, the loss stays without PER1 and PER2; ischaemia does not reshape the order; same sign in every perfusion class | R / D | S5 |
| A564 | brain death in compass, with a null that keeps each group's clock strength | agreement with the order of sudden deaths 0.74 (ventilated) vs 0.18 (brain death); D_rho 0.555, p 0.002, Holm 0.008; z 3.91 vs 1.13 / 1.31 | E (post hoc) | 5f, S5 |
| A478 E6, A558 | brain death in compass, earlier test | p 0.139 (0.065 before own group baselines); superseded by A564 | superseded | - |
| A347 | psoriasis pooled over nine series (465 pairs) | core -0.958 h (q 1.9e-10); 14 genes -1.507 h; 9 of 9 series negative | R | 5g |
| A451 | psoriasis, held-out series, core loop | -0.907 h, p 0.002; 5 of 6 negative | R | 5g |
| A183, A335 part 1b | blind single-centre cohort | 14 genes -1.453 h (not clock-specific by the percentile rule: matched 5.5th percentile); core -1.002 h, at the line | C | 5g |
| A518 | psoriatic delay after composition adjustment; dependence on the infiltrate | core -1.197 h, 14 genes -1.681 h, beyond both families (PASS); no infiltrate dose (FAIL with power) | R | 5g, S5 |
| A521 | the lesion's own measured amplitude profile | ellipticity 0.27 (< 0.42, PASS); core delay reverses under it (FAIL); own-profile core -0.12 to -0.47 h; 14 genes -1.17 h | R / E | S5 |
| A347 H347.1-4 | psoriatic against atopic lesions | -1.251 h (14 genes), -0.753 h (core); atopic core -0.205 h (MDE 0.37) | R | 5h |
| A460 stage 2 | robustness of the delay to the lesion's amplitude profile | 14 genes robust (59 of 59 profiles); core holds under every peripheral profile; FRAGILE by the registered rule (brain, blood, testis profiles); not downgraded (user decision, 2026-12-03) | R, with the user's decision | S5 |
| A345 | delay in pre-mRNA | -2.44 h (-4.35 to -1.05); equality with the mRNA delay not shown | R | S5 |
| A308 | the delay against the lesion-wide rotation of random genes | q 0.016 | E (rule set after A183) | Methods |
| A542 | seven other chronic skin diseases, 13 series, 191 pairs | pooled core -0.012 h (-0.367 to 0.352); psoriasis minus hidradenitis -1.317 h (-1.989 to -0.819) | C / R | 5h |
| A541 | does the delay clear with the plaques? (105 patients, week 12) | responders +0.235 h (-0.066 to 0.576), non-responders -1.000 h; contrast not decidable (MDE 1.92 h) | C (not decidable) / D | S5 |
| A254 | other chronic lesions against the person's own tissue | +0.014 h (null SD 0.275, MDE 0.686, 184 persons); clock variance ratio 0.66, at the line | C | 5h |
| A115, A160 | uninvolved psoriatic skin against healthy skin; keratinocytes | uninvolved skin runs late (-1.81 h, D); keratinocytes not resolved (MDE > 1.7 h) | D | S5 |
| A487 (deviation 2), E6s | do the lesion's outputs follow the lesion clock? | partial (Delta +2.49 h excludes the lesion clock, beyond body time); clock-target genes follow the lesion clock, epidermal high-amplitude genes keep body time | R / E | S5 |

**Figure 5. Systemic disease keeps internal synchrony and psoriatic lesions break it locally: steady in chronic disease,
ageing and inflamed gut, shifted in psoriatic lesions; intensive care and brain death, two non-physiological states,
quieten and reorder the organs.** Size: full A4, 8 panels.
- a. Multi-axis forest plot. Chronic conditions (T2D, obesity, hypertension, ischaemic heart disease, COPD, depression,
  smoking), each with its equivalence margin, on four axes (A164, A233, A235, A379, A380, A382):
  - coupling d*, with obesity shown after RIN rematching (A450);
  - organ offset bound (h);
  - arrangement bound, against the brain-death value;
  - volume ratio.
- b. Forest plot. Ageing (old against young) and sex: volume ratio (clock, core, outputs) with a +-10 % band; coupling and
  offset bounds (A373, A231, A208).
- c. COPD in sudden deaths (S5 or a small panel, with A555 beside it; for the user). Left: the clock's amplitude against the recorded hour of death with and without COPD (ratio 0.82), and the change in every
  organ, all on one side. Right: coupling and offsets unchanged (A545, A233, A380).
- d. Scatterplot of the four groups, sudden, intermediate and slow deaths and intensive care: how well internal time follows the hour of death against
  the strength of the shared rhythm, with own noise beside it (A554). Line plot: the shared rhythm against days on the ventilator (A547, A550). Inset: volume change Q* against matched and responsive sets (A315, A335).
- e. Scatterplots. Organ-pair phases in fast deaths against ventilated donors with a living brain (rho 0.690), and
  against brain-dead donors (A293, A317).
- f. Dot plot over gene-set distributions. Brain-death arrangement change D_rho on 14 genes, the core loop and adjusted
  (A317, A336, A318). Inset: volume ratio with the +-0.357 equivalence band (A315, A335).
- g. Forest plot. Psoriatic delay per series (nine series), on the core loop and 14 genes; held-out series and the blind
  cohort marked (A347, A451, A183).
- h. Dot plot. Lesion against own-tissue offset by lesion type, inflamed gut (563 pairs) beside psoriasis, then atopic
  dermatitis, periodontitis, osteoarthritis and carotid plaque, with the psoriatic band and each MDE (A254, A347, A479
  P6). Two inflamed barrier tissues: one shifts, one does not.

**Figure S5. Systemic states and lesions, details (free format, two pages).**
- **Intensive care.**
  - Detection limits (A349).
  - Order intervals (A374).
  - The ventilated shared state and the compression of pair phases towards 0 / 12 h (A109).
  - The loudest organs lose most (A349, D).
  - Outputs gain shared rhythm (A418, D).
  - Ventilator-time tertiles (A315, A132).
  - Alignment to the hour of death (A314).
  - Slow deaths keep the arrangement without alignment to the hour of death (A293 H293.1, rho 0.784; A109c).
  - What the glucocorticoid and inflammatory states predict (A551); own noise and shared rhythm without gene-level noise, beside COPD
    (A412, A549).
- **Brain death.**
  - Intubation timing (A457c).
  - Robustness (A318, A325, A327, A377; leave-one-tissue-out, E).
  - Glucocorticoids (A136).
  - Origin (A132, A132b).
  - The compass reading (A564).
  - Mice without a central clock: organ phases without and with timed food (A319, re-analysis).
- **Chronic disease.**
  - Gain and departure (A306).
  - Obesity: the lean of A450 / A455 and its disappearance once ventilated donors leave (A546); skeletal muscle (D).
  - COPD without steroid users, diabetes beside it (A545); offsets against feeding reliance (A543).
  - The A479 forest of every design: Crohn's, TAURUS, heart, MASLD; heart endothelium is "louder" in myocarditis
    (x1.86, 95 % 1.08 to 3.20; 11 donors per arm, age unbalanced; exploratory, A558; "undecided" in A511). The 12 control hearts are also those of the DCM
    comparison, and come at least in part from organ donors: quieter controls are as good a reading as louder disease.
  - Single-cell disease rows (A165, A167, A230).
  - CHIRAL's age result under matching (A101b).
- **Psoriasis.**
  - Pre-mRNA delay (A345).
  - Amplitude-profile robustness (A460) and the lesion's own profile (A521).
  - Composition adjustment and infiltrate dose (A518).
  - The calibration rule (A308, E).
  - Uninvolved skin (A115).
  - Keratinocytes not resolved (A160).
  - Lesion outputs (A487 deviation 2, E6s).

**Tests for §5.**
1. **Needed before the figure is final.**
   - **Done (A511):** e1_icu_timed and e6_brain_death rerun under LR'; the E1 and E6 words stand.
2. **Decision for the PI.** Which brain-death reading the paper leads with: A317 (registered, PASS) or the compass
   (p 0.002, Holm 0.008; A564, post hoc). Both now give the same answer. A317 leads for now (user, 2026-12-22), with A564 named beside it because
   A317's label p assumes equally strong clocks.
3. **Done (A518 PASS).** Psoriasis composition (recommended). Re-read the delay after composition adjustment, using marker scores for
   keratinocyte states and infiltrates as A438 did for the fetal adrenal. A mixture shift could carry part of the
   delay: A148's deconvolution failed and A160 could not resolve keratinocytes. A reviewer will ask.
4. **Done (A521; Q45 answered: 14 genes lead).** An untimed estimate of the lesion's own amplitude profile (suggested in A460) would settle the
   core-loop profile caveat.

The rest of §5 needs no new test.

### 6. The tumour as a whole keeps the patient's time: the stroma stays in phase at lower volume, in a bed with a weaker glucocorticoid signal

**What we show.**

*The tumour as a whole keeps the patient's time.*
- **Bulk pairing.** In bulk, a tumour's clock state pairs with the same patient's normal tissue beyond expression-matched
  and stress-responsive genes (A138): pairing 0.365, against a null of 0.122 and a matched q95 of 0.261 (517 pairs,
  10 cancers).
  - The pairing holds individually in 7 of 10 cancers (p < 0.01).
  - Four cancers added blind read 0.26-0.51; two of them are beyond their null (A401).
- **Hospital cohort.** In a living hospital cohort, the tumour alone reads the hour of surgery about as well as the
  normal tissue (A200).
- **Variation.** Pairing varies between cancer types (I² 0.60; A427).
- **Published uncoupling.** A published tumour "uncoupling" is not reproduced (A265, A267).

*Inside the tumour, the healthy organisation of clock-carrying cells is kept, except the cancer cells (§7).*
- **Class order.** As in healthy tissue (Figure 2d), fibroblasts, endothelium and mural cells are patterned and coupled,
  myeloid cells partly, T/NK and B cells not (A447).
- **Fibroblasts.** Tumour fibroblasts keep the phase of the patient's normal stroma (peak -0.07 h, -0.77 to 0.63) but
  express it more quietly: loudness 0.69 (0.51-0.86) on the core loop, 0.80 (0.63-0.98) on the 14 genes (A387).
- **Endothelium.** Loudness 0.82; its interval includes 1 (A387).
- **Across cancer types.** The stroma shares one clock state across cancer types (pooled z 2.93; A427 P2). Individually its
  shared time is beyond matched gene sets in 9 of 13 cancers; in breast, pancreas, liver and head and neck it is not shown
  clock-specific (breast z 1.92, raw p 0.027, Holm 0.109), which is not an absence of clock: breast fibroblasts are
  clock-shaped (C 0.668; A492), the stromal classes share one state (A513), and breast tissue reads the surgery hour
  clock-specifically in a timed bulk cohort (A200). Reporting rule: shape = detection, companions = specificity, timed
  data = time (METHOD §2b).
- **Compass.** Tumour stroma is "quieter, phase kept", like intensive care (§5), and unlike psoriatic lesions, which
  shift.

*The tumour bed receives a weaker glucocorticoid signal.*
- **Clock-gene levels.** Clock genes are lower in tumours than in the patient's adjacent normal tissue, but not
  uniformly (A221):
  - PER1, PER3 and RORA are lower in 12-13 of 13 TCGA projects;
  - NR1D1, NPAS2 and CIART lean up.
- **The PER1 deficit.**
  - It survives adjustment for stress, copy number, purity and sampling time (A428, A430).
  - It tracks a lower glucocorticoid-target programme (A433), which accounts for the deficit that remains after the
    stress adjustment: share 0.94 in cancer cells, 1.01 in TCGA.
- **Tumour-wide** (A439). The glucocorticoid-target programme is lower across the whole tumour bed:
  - cancer cells -0.533;
  - fibroblasts -0.557;
  - endothelium -0.373;
  - normal epithelium inside the tumour, less: -0.151.

  Only the receptor NR3C1 leans cancer-cell-specific (descriptive).
- **Three candidate explanations** fit a weaker signal. The data do not decide between them, and the normal
  epithelium's smaller loss argues against delivery alone:
  - poor delivery through the tumour's abnormal vasculature (the user's hypothesis);
  - local cortisol inactivation (HSD11B2 against HSD11B1);
  - lower receptor levels.
- **Not shown to cause the quieter stroma.** How strongly a cell responds to glucocorticoids does not set how closely it
  keeps the patient's time (A436, powered). So the weaker signal is not shown to cause the stroma's lower volume (tests
  below).

**Connections.**
- The class order is the healthy one (§2).
- "Quieter, phase kept" is also the pattern of COPD and of intensive care (§5). In none of them is the cause decidable (A514, A549).
- Glucocorticoid state appears in three places with three meanings:
  - an agonal glucocorticoid state goes with a quieter shared clock at death (§2);
  - a weaker programme runs across the tumour bed (here);
  - glucocorticoid responsiveness does not set coupling (A436).

**Evidence.**

| amendment | what was tested | result | label | place |
|---|---|---|---|---|
| A138 H138.4 | tumour-normal clock-state pairing against the null and gene sets (TCGA, 517 pairs, 10 cancers) | 0.365 vs null 0.122 (q95 0.157), matched q95 0.261. BLCA 0.52, LIHC 0.49, LUAD 0.49, PRAD 0.43, KIRC 0.43, BRCA 0.32, THCA 0.30, KIRP 0.29, COAD 0.21, UCEC 0.08; p < 0.01 in 7 of 10 (COAD, KIRP, UCEC fail) | C | 6a |
| A285, A320, A109 / A138 note | calibrated responsive gene sets for the pairing | narrow responsive p 0.005; p_cal 0.004 / 0.011; broad 0.0055 | R | 6a |
| A336 | pairing on the core loop | 0.252 vs matched q95 0.275: at the line (not decided: precision or the removed genes) | R | S6 |
| A401 (bulk pairing added, blind) | pairing in four more TCGA cancers | STAD 0.263 (34 pairs, p 0.10); ESCA 0.512 (13, p 0.035); HNSC 0.259 (43, p 0.065); LUSC 0.279 (51, p 0.020) | D | 6a, 7e |
| A200 | living breast cohort (42 patients, 08-18 h): per-patient internal time against the recorded surgery hour | rho 0.558 (pseudo-clock q95 0.215); tumour alone 0.517, normal alone 0.528 | R | 6b |
| A427 P1 | heterogeneity of pairing across cancer types | pooled excess 0.166 (0.061-0.270), I² 0.60 | R | S6 |
| A265, A267 | published uncoupling (CoFE) | not reproduced; CoFE's own pairing is generic patient similarity | C / R | S6 |
| A207 | published disruption scores in tumours that pair | present in the same tumours that pair with their normal | R | S6 |
| A138 H138.8 (and erratum) | pairing depends on purity (low minus high purity) | D +0.025, p 0.35, MDE 0.16; per cancer PRAD +0.33, KIRC +0.19, LIHC -0.19, THCA -0.15, LUAD -0.11 | R | 7e marker, S7 |
| A440 Part A | bulk clock gain follows the stromal fraction | no: slope 0.018, against 0.147 expected under dilution | R | S6 |
| A447 (post-erratum) | pattern and coupling per cell class inside tumours (15 cancers) | C / median c: fibroblasts 0.807 / 0.596; endothelium 0.695 / 0.604; mural 0.685 / 0.624; myeloid 0.265 / 0.334; cancer cells 0.424 / 0.171; T/NK 0.072 / 0.165; B/plasma 0.006 / 0.023 | R (H447.1) / D | 6c |
| A387 | tumour fibroblasts and endothelium read on the patient's normal-stroma host (34 cohorts) | fibroblasts c 0.439 (14 genes) / 0.403 (core) vs matched q95 0.265 / 0.315, peak -0.07 h (-0.77 to 0.63), loudness 0.69 (0.51-0.86) core / 0.80 (0.63-0.98) 14 genes; endothelium c 0.564 / 0.481 (core not beyond matched genes), loudness 0.82 (0.65-1.03) | R (loudness D) | 6d |
| A346 | tumour fibroblasts on the patient's normal fibroblasts, core loop | 0.683 against 0.686 on 14 genes, beyond all three gene-set families (93 patients); endothelium falls below matched genes on the core | R (core blind) | 6d, S6 |
| A427 P2 (after the lung de-duplication erratum) | the stroma shares one state across cancer types | pooled z 2.93 (2.02-3.85), prediction interval 0.26-5.60, I² 0.56; 9 of 13 beyond the gene sets (not BRCA, PAAD, LIHC, HNSC); core loop 1.42 (0.76-2.08), 2 of 13 (STAD, THCA) | R | 6e |
| A227, A271, A404 | myeloid and T/NK cells keep the patient's state | beyond matched genes, not beyond the narrow responsive family (passes the broad one, A320) | C / R | S6 |
| A402b, A402c | tumour composition follows the stromal clock phase | no: a 3-fold rhythm is excluded, a 2-fold rhythm is not | R | S6 |
| A403, A426, A427 P5 (A512 after de-duplication) | louder stroma, colder tumours | A403 FAIL (Holm 0.124; no longer beyond matched companions); A403c phase-free -0.106 (p 0.020); blind replication FAIL; P5 bounded absent (-0.100, p 0.089) | C | S6 (descriptive, per cancer) |
| A514, A515 (power notes) | tumour stroma: lost drive or noisier; GC deficit against stromal loudness | not decidable (57 paired patients; volume MDE 0.84 against 0.446; GC MDE >= 0.75) | | §6 limits |
| A221 | clock-gene levels in tumour against adjacent normal tissue (13 TCGA projects) | L -0.330 (Holm 0.010); PER1 -1.07, PER3 -0.74, TEF -0.74, CRY2 -0.67, RORA -0.67; NPAS2 +0.30, NR1D1 +0.38, CIART +0.47 (n.s.) | C | 6f |
| A428, A430 | PER1 and RORA deficits after stress, copy number, purity and sampling time | PER1 -0.607 (stress share 36 %, copy number 11 %); RORA -0.576; PER3 not robust to purity; sampling share PER1 14 %, RORA 8 % | R | S6 |
| A431, A432 | PER1 in cancer cells against adjacent epithelium; an environment effect on epithelium | -0.664 (17 cohorts, 145 patients); within the same sample -0.260 (n.s.); an environment effect of 0.40 excluded | R | S6 |
| A433 | glucocorticoid-target programme and NR3C1 in cancer cells; PER1 tracks the programme | programme -0.824; NR3C1 -0.754; share of the stress-adjusted PER1 deficit 0.942 (cancer cells) / 1.015 (TCGA) | R | 6g inset |
| A439 | glucocorticoid-target programme, tumour against adjacent, by compartment | cancer cells -0.533, fibroblasts -0.557, endothelium -0.373, normal epithelium in the tumour -0.151; NR3C1 DiD -0.577 (p 0.028, D); the cancer-cell deficit depends on the gene set (A136 set -0.072) | R | 6g |
| A436 | glucocorticoid responsiveness sets coupling (tumours; GTEx) | no, with power (MDE 0.111 in cancer cells, 0.034 in GTEx) | C | 6g legend |
| A191-A198, A427 | clock readouts predict outcome | no: single cohorts fail (e.g. METABRIC, HR 0.977 per SD, 0.881-1.083; A191); pooled over 9 cancers HR 0.977 (log HR -0.083 to 0.036), tau 0 (A427) | C | S6 |

**Figure 6. Tumours keep the patient's time: the tumour pairs with the patient's normal tissue, and its stroma keeps the
phase at lower volume in a bed with a weaker glucocorticoid signal.** Size: full A4, 7 panels.
- a. Dot plot. Tumour-normal clock-state pairing per cancer (10 TCGA cancers, plus 4 added blind in open symbols), with
  the null and the matched q95; pooled value (A138, A401).
- b. Scatterplot. Per-patient internal time against the recorded hour of surgery in a living breast cohort, tumour alone
  and normal alone (A200).
- c. Scatterplot. Coherence C against coupling c per cell class inside tumours (fibroblasts, endothelium, mural, myeloid,
  T/NK, B/plasma, cancer cells), with the healthy class values as open symbols (A447; Figure 2d). The class order is kept
  except the parenchyma.
- d. Compass. Tumour fibroblasts and endothelium read on the patient's normal stroma: needle at -0.07 h, length 0.69 of
  normal for fibroblasts (core) and 0.82 for endothelium (A387).
- e. Forest plot. Stromal clock-state sharing per cancer type (13 types), with the random-effects pooled z and its
  prediction interval (A427 P2).
- f. Dot plot. Log2 change of each clock gene, tumour against adjacent normal, across 13 TCGA projects, genes ordered by
  acrophase (A221).
- g. Dot plot with intervals. Glucocorticoid-target programme, tumour minus adjacent, by compartment (cancer cells,
  fibroblasts, endothelium, normal epithelium inside the tumour), with the gene-set q05 (A439). Inset: PER1 deficit
  against glucocorticoid-target deficit (A433).

**Figure S6. Tumour bulk and stroma, details (free format).**
- **Bulk pairing.**
  - Per-cancer pairing with calibrated gene sets (A138, A285, A320).
  - The core loop at the line (A336).
  - Heterogeneity across cancer types (A427 P1).
  - CoFE re-read (A265, A267).
  - Disruption scores (A207).
  - Purity and stromal fraction (A138 H138.8, A440).
- **Clock-gene levels.**
  - PER1 deficit adjustments (A428, A430, A431, A432).
  - The responsiveness bound (A436).
- **Immune and composition.**
  - Immune compartments (A227, A271, A404).
  - Composition-rhythm bound (A402b, A402c).
  - Louder stroma, colder tumours, per cancer type: descriptive, after the registered pooled FAIL (A403, A426, A427 P5;
    user rule, 2026-11-27); de-duplication checked (A512).
- **Outcome.** No clock readout predicts outcome (A191-A198, A427).

**Tests for §6.**
1. **Quieter by drive or by noise.**
   - Design: split tumour against normal fibroblasts into shared rhythm and own noise, as A412 did for intensive care,
     on the A387 data with the K11 gene sets.
   - Reading: a weaker drive if own noise is unchanged, a damaged clock ("noisier") if own noise
     rises.
   - This links §6 to §3 and §5 and is the one missing piece of the "quieter" claim.
   - **Not decidable (A514 power note):** 57 paired patients, volume MDE 0.84 against 0.446 needed. "Quieter" rests on
     A387 / A478 as before; the split is not available for tumours.
2. **Weaker glucocorticoid signal against quieter stroma.**
   - Design: across patients and cancer types, test the fibroblasts' glucocorticoid-target deficit (A439) against
     their loudness ratio (A387).
   - A436 tested responsiveness against coupling, not the deficit against volume.
   - **Not decidable (A515 power note,** MDE >= 0.75): the deficit and the quieter stroma stay separate observations.
3. **Why the signal is weaker.** Three readouts, registered before scoring:
   - local inactivation: HSD11B2 and HSD11B1 by compartment;
   - delivery, the vasculature hypothesis: the deficit against perfusion proxies per patient (hypoxia score, an
     abnormal-endothelium signature);
   - receptor: NR3C1.

   The paper can state the deficit (R) without these. Its interpretation needs them. Not run: the storyline names no
   mechanism.
4. **Core-loop pairing at the line.** No new test: by the gene-drop rule, this is "not decided: precision or the removed
   genes".
5. **Done (A512): no verdict changes.** Hot and cold after the erratum. A403 and A426 were not rerun after the lung de-duplication (A403's LUAD unit holds
   copies of 14 patients). Rerun or check them before the per-cancer forest enters S6 (an audit, not a hypothesis).

The lung de-duplication erratum is already applied: post-erratum A441 and A447 values are used throughout.

### 7. Within tumours synchrony breaks locally: cancer cells loosen the link to the patient that their stroma keeps

**What we show.**

*Pooled, cancer cells are coherent but follow the patient's time weakly.*
- **Coherence.** Over 15 cancers (603 patients), cancer cells' clock genes covary between patients in the clock's
  phase relations, at about half the coherence of tumour fibroblasts (C 0.424 against 0.807; A441).
  - This holds after ambient-RNA adjustment.
  - It is robust to the cancer cells' amplitude profile (A460 stage 3).
- **Weak coupling.** They follow the patient's time weakly:
  - coupling is below expression-matched genes in new cohorts (0.146 against a q95 of 0.242; A388);
  - pooled coupling is bounded absent across cancers (A427 P3).
- **A tumour-level state.** The clock-shaped variation is a property of the tumour, not of cells drifting apart:
  - two random halves of a tumour's cancer cells share it fully (cross-half 0.434 against whole 0.440; A486, D);
  - sites of one patient's tumour share it (cross-site 0.267; A494), but not beyond the patient's time: with the host
    partialled out, 0.190 is within the gene sets.

*Against their own stroma, cancer cells share less with the patient in every cancer* (A524, registered):
- **The paired contrast.** Purified cancer cells minus the fibroblasts of the same tumours, both read on an endothelium
  and mural host at a common spread, net of counting noise: -0.353 (SE 0.061, Z -5.8) over 10 cancers and 244 patients;
  negative in all 10, BH q < 0.05 in 6 (H524.1 PASS). With endothelium as the reference, the same direction in all 10 (D).
- **Not called specific to the clock plane.** Planes of the clock genes with their circadian geometry removed
  (off-plane) reach the same Z in 8.5 % of draws (H524.2 FAIL); the responsive gene sets do not (0.5th percentile). In
  estimate units the clock loses more than 98 % of off-plane planes, which are more precise but have less to lose
  (post hoc, D). The weaker glucocorticoid signal of the tumour bed (§6) is common to cancer cells and fibroblasts, so
  it cancels in this paired contrast; the cancer-cell-specific lower NR3C1 does not set coupling (A436).
- **Not counting depth.** Cancer-cell pseudobulks are deeper than fibroblasts in 9 of 10 cancers.
- **Range.** From lung adenocarcinoma (-0.072, z -0.73) to ovary (-0.659), breast (-0.658) and colorectal (-0.800).

*Per cancer, the registered classes* (A513: purified cancer cells, LR', Table 7.1):
- **Detached.** Oesophageal cancer cells pass the first pattern condition (BH q 0.0035) and beyond both gene-set families, with
  coupling 0.048 (upper 0.256) against anchors at 0.585. Their deficit against fibroblasts is the one beyond both
  families (A524 H524.3). The single-cell patients come mostly from a squamous cohort (GSE160269), so this is an
  oesophageal squamous result (A525).
  - **Limit (A567).** BMAL1 is not shown to run opposite to the morning genes in these cells (r +0.06, 90 % -0.11 to 0.23), as it does in their fibroblasts
    (-0.42): not decided. The pattern test also accepts a programme that moves the morning genes alone. What is shown is that the clock genes vary
    together between patients and hardly with the patient's time, not that a complete clock runs.
  - **Second condition (A572).** "Not a clock": one clock is rejected (p 0.005, clocks off the reference allowed), and so are separate programmes (p 0.025 and 0.005). The two gene groups
    are linked, but not as the reference predicts. No phase is read.
- **Second condition in the other cancer cells** (A572, descriptive). Clock: lung adenocarcinoma, mixed lung, kidney, stomach (one group hardly predicts the other, r 0.01: no claim rests on it). Not decided:
  pancreas. Not a clock: thyroid, prostate (16 and 18 samples). Tumour fibroblasts: clock in all ten cancers. Tumour endothelium: clock except stomach and pancreas; the pancreatic one
  (26 patients) changes when PER2 or ARNTL is left out, so no claim rests on it.
- **Coupled.** In pancreatic cancer cells the clock genes still vary with the patient's, beyond the gene sets, at low coupling (c 0.171, upper 0.469). Whether their pattern is one clock is not decided, and one group of genes shared
  with the patient could give a coupling of this size (about 0.2 in simulation, A569): coupling only, not a kept clock.
- **Unresolved.**
  - Gastric cancer cells: coupling 0.097, upper bound 0.321, just above the 0.30 threshold. On loose labels the compass
    called them detached (A478 E3; p53b under LR', A510).
  - Lung adenocarcinoma: shares time (c 0.475) but not beyond the gene sets, and is the closest to its fibroblasts
    (A524). Stays E.
  - Mixed lung, thyroid and liver (the last two n < 20).
- **No readable clock.** Colorectal, breast, ovarian and cervical cancer cells are unpatterned on purified cells (cervix
  shape-limited). In the colon the loss belongs to the cancer cells: the adjacent normal epithelium (C 0.743) and the
  copy-number-normal tumour epithelium (0.632) of the same cohorts are patterned (A445).
- **Not beyond the gene sets or not readable.** Kidney clear-cell and prostate (n < 20); head and neck (gate fails).
- **Pooled.** Cancer-cell coupling 0.12 (95 % 0.05-0.19) against fibroblasts 0.62 (0.55-0.69); I² 0.58, read per
  cancer.

*Bulk pairing does not follow the cancer cells' class* (A522, A525):
- **No rank at equal purity.** The purified couplings do not rank bulk pairing (partial rho 0.26, 9 cancers; H522.1
  FAIL). The A401 ranking on loose labels (rho 0.667, 8 cancers) stays descriptive.
- **Oesophageal cancer.** Detached in its cancer cells, it pairs most in bulk (0.512, 13 pairs). This is within the
  precision of 13 pairs (minus gastric +0.15, 90 % -0.18 to +0.44; H525.1), and the bulk pairs are mostly
  adenocarcinoma (10 of 13) while the single-cell call is squamous: not two readings of one tumour.
- **Breast cancer** pairs in bulk through its stroma (fibroblasts C 0.748, c 0.712); its cancer cells are unpatterned.
- **Purity** does not change pairing overall (A138 H138.8).

*Part of a broader disengagement; clock specificity undecided.*
- **Against healthy parenchyma (A453).** At a common spread, random gene sets lose as much as the clock genes (M -0.346
  against a companion median of -0.356): here the loss is general, not only "not shown beyond".
- **Against the same tumours' fibroblasts (A524).** The clock genes' loss is not shown to be clock-specific (H524.2 FAIL:
  off-plane planes reach its Z in 8.5 % of draws). In estimate units it is larger than in 98 % of off-plane planes
  (median -0.099) and in every responsive set (median -0.032), post hoc and without correcting for the families'
  lower baseline coupling. Undecided, not absent.
- **Wording.** "Not shown to be clock-specific", never "not clock-specific" or "the clock genes in general", for
  A524. The clock genes stay coherent between patients.
- **Not explained by** proliferation, lineage retention, division history, or hypoxia, mTORC1 and Wnt activity (A410,
  A411, A444, A495), nor, within cancer types, by how much tumour-private variation a patient's cancer cells carry
  (A526, MDE 0.094). Across types, the cancers with more private variation (ESCA, OV, BRCA, CESC) are those whose loss
  came with more own noise (D).
- **Outputs (supplement).** Where cancer cells keep a clock of their own, their pan-tissue clock outputs follow it with
  the healthy phase relation, beyond the patient's time (A488). The output genes of their healthy cell of origin follow
  it too, with no link of their own to the patient's time (A491, a narrow pass). A replication is not interpretable
  (A489).

*What sets the tumour-shared state* (added 2026-12-21; A537, A538):
- **Patient's time, about a third.** Of the clock-shaped state a tumour's cancer cells share (cross-half), the patient's
  time (stroma anchors) accounts for 0.296 (0.222-0.375), beyond random blocks; copy-number proxies (-0.009), cancer-cell
  programmes (0.061) and technical factors (0.021) account for none beyond random blocks. A clock-shaped remainder stays
  (cross-half C 0.407, beyond both families). Fibroblast control: patient's time 0.537, all blocks 0.719 (A537).
- **Clone or tumour level: not decided** (A538, descriptive; E1 post hoc). Copy-number subclones share less than random
  halves (D 0.362, primary 36 patients; 0.435, 141), not explained by a normal-like, host-coupled subclone (E1), but not
  in copy-number-called malignant cells (D -0.024, 16 patients), the one set free of normal epithelium.
- **Open:** whether a clonal property, a cue specific to cancer cells, or a tumour-specific phase of entrainment sets the
  remaining two thirds.

*A running clock* (user, 2026-12-21; four lines of evidence, none of them a recording of our own):
- **Cultured lines keep the state without a patient.** In 1,175 cancer lines harvested at unrelated times, clock genes covary in the clock's
  phase relations beyond both gene-set families (C 0.337), whatever their proliferation, depth, growth or medium (A529, D: the power rule was not
  met). Tumour context does not make the state.
- **Fibroblasts show the same.** Cultured fibroblast lines, whose clocks are known to run, give the same signature, only stronger (C 0.779, as in
  tumour fibroblasts, 0.806).
- **Pre-mRNA runs ahead** of mature mRNA in the lines (0.61 h, 0.43 to 0.80), as only a turning state makes it; the skin control gives 2.04 h
  (A532, D). A state that stands still gives such a lead in 10-14 % of simulations.
- **Most tumour lines cycle when recorded.** With Bmal1 and Per2 reporters, clock strength varies widely between tumour lines, as between
  non-malignant ones (Ector et al., *Nature Communications* 2024;15:7205; 19 lines, most of them triple-negative breast cancer, in *Molecular
  Systems Biology* 2025, doi 10.1038/s44320-025-00092-7). Of 28 human cancer lines with published calls, 13 are rhythmic, 9 weak or damped, 4
  arrhythmic, 2 conflicting (A536 compilation); arrhythmic ones tend to be high-grade or MYC-driven (Lellupitiyage Don 2019; Altman 2015).
- **In tumours** the state has both axes, drives the outputs (A488, A491) and follows the patient's time by about a third (A537).
- **What is left open, and said so.** The lines' state lies mostly along one axis (post hoc). Lines set to one phase by handling and harvested at
  a similar time after it would look like this; so would a graded state that stands still (A529 erratum). Copy number of the clock genes shifts
  the outputs a little, but does not place lines along that axis (A531). A snapshot cannot prove that a clock runs.
- **Wording.** "Cancer cells keep a clock of their own: cultured lines and fibroblasts show the same state, their pre-mRNA runs ahead, and most
  tumour lines cycle when recorded. In the patient it is loosely entrained, at a phase specific to each tumour."

*Bulk clock scores and the literature* (A207; post hoc note 2026-12-21; A539 / A540 simulation):
- **Disrupted is not uncoupled.** In TCGA, clock co-expression is disrupted in tumours (ΔCCD 0.890, replicating Shilts
  2018) in the same cohorts whose tumours pair with their normal tissue (A207, H138.4).
- **One score mixes several desynchronies.** Across 10 TCGA types, ΔCCD follows median purity (Spearman 0.705, post hoc),
  and low ΔCCD partly reflects a poor normal reference (BLCA, PRAD); the types Shilts find least perturbed (PRAD, KIRC,
  THCA) have coupled, clock-shaped cancer cells, the unpatterned ones (COAD, BRCA) are disrupted (descriptive, 7 types).
- **Bulk CCD cannot tell whether cancer cells keep a clock** (simulation): a weaker but clock-shaped cancer state scores
  near the uncorrelated ceiling (5.09 against 5.16), and the bulk analogue barely depends on whether cancer cells are
  structured (4.60 vs 4.65). The counterfactual decomposition into coupling, shape and variance share is not decidable at
  our sizes (A540, power note).
- **Our contribution:** instead of one clock score, the tumour is read as stroma that keeps the patient's time more
  quietly and cancer cells that differ by how much clock structure they keep and how much of the patient's time they
  follow (Table 7.1; a per-cancer structure-by-coupling map is a PI question).

**Connections.**
- An unpatterned cancer cell is a loss; an unpatterned fetal heart is not yet formed (§4).
- "Detached" is the one manifestation seen only in cancer cells.
- The general disengagement (A453) mirrors the lymphocytes:
  - lymphocytes share the person's systemic programmes but carry no readable clock (§2);
  - cancer cells keep coherent clock genes but drop the shared state.

**Table 7.1. Cancer cells per cancer type** (14 genes). Column sources:
- n: cancer-cell pseudobulks, and purified (A423 epi_high) patients.
- Coherence C and "beyond gene sets": A447 matrix (beyond both families).
- E3 pattern p_adj (signed C): A478 E3 / A509, with the LR' change (A510).
- Purified coupling c and its 90 % interval: A423.
- Compass coupling upper bound and detached call: A509.
- Bulk pairing: A138; blind additions from A401.
- Fibroblasts C / c: A447.

| cancer | n (cells / purified) | coherence C (beyond gene sets) | E3 pattern p_adj; LR' (A510) | purified c (90 %) | compass c upper | detached | bulk pairing | fibroblasts C / c | class (A513, registered) |
|---|---|---|---|---|---|---|---|---|---|
| LUAD | 68 / 25 | 0.732 (yes) | 0.0015 | 0.555 (0.31-0.69), beyond matched q95 0.515 | 0.428 | no | 0.49 | 0.892 / 0.452 | unresolved; coupled E |
| KIRC | 19 / 19 | 0.556 (yes) | 0.014 | 0.303 (0.08-0.58) | 0.641 | no | 0.43 | n/a | not beyond gene sets (n < 20) |
| THCA | 17 / 16 | 0.425 (yes; p 0.054) | 0.041 | 0.387 (0.12-0.70) | 0.717 | no | 0.30 | 0.758 / 0.547 | unresolved (n < 20) |
| lung mixed | 35 / 35 | 0.744 (yes) | 0.001 | 0.222 (0.06-0.45) | 0.513 | no | n/a | 0.899 / 0.461 | unresolved |
| STAD | 29 / 29 | 0.461 (yes) | 0.043; p53b run detached under LR' | 0.097 (0-0.33) | 0.284 | **yes** | 0.263 (34 pairs, p 0.10) | 0.901 / 0.596 | unresolved (detached on loose labels) |
| ESCA | 67 / 65 | 0.812 (yes) | 0.0007 | 0.049 (0-0.21) | 0.364 | no | 0.512 (13 pairs, p 0.035) | 0.914 / 0.623 | **detached** |
| LIHC | 17 / 14 | 0.667 (yes) | 0.002 | 0.254 (0-0.64) | 0.662 | no | 0.49 | n/a | unresolved (n < 20) |
| CESC | 20 / 20 | 0.657 (yes) | 0.0025 | 0.147 (0-0.30) | 0.462 | no | n/a | 0.854 / 0.597 | unpatterned (shape-limited) |
| BRCA | 112 / 23 | 0.271 (no; 86th percentile) | 0.051; clock-shaped under LR' (0.011) | 0.000 (0-0.23) | 0.174 | no | 0.32 | 0.748 / 0.712 | unpatterned; bulk time through the stroma |
| OV | 47 / 44 | 0.275 (no) | 0.064 | 0.016 (0-0.13) | 0.114 | no | n/a | 0.740 / 0.529 | unpatterned |
| PRAD | 42 / 18 | 0.272 (no) | 0.133; clock-shaped under LR' (0.013) | 0.330 (0-0.65) | 0.456 | no | 0.43 | 0.710 / 0.308 | not beyond gene sets (n < 20) |
| PAAD | 33 / 33 | 0.392 (no) | 0.049; not clock-shaped under LR' (0.059) | 0.171 (0.04-0.38) | 0.463 | no | n/a | 0.866 / 0.771 | coupled |
| COAD | 71 / 70 | 0.016 (no) | 0.314 | 0.011 (0-0.13) | 0.130 | no | 0.21 | 0.714 / 0.731 | unpatterned; adjacent epithelium patterned (A445) |
| HNSC | 16 / 13 | 0.101 (no) | gate fails | 0.326 (0-0.69) | n/a | n/a | 0.259 (43 pairs, p 0.065) | 0.649 / 0.000 | not readable |
| BLCA | 10 / 8 | -0.070 (no) | gate fails | 0.000 (0-1.00) | n/a | n/a | 0.52 | n/a | not readable |

Notes on Table 7.1:
- **Which LR' p-values refer to which run.** The A510 values quoted for BRCA (0.011), PRAD (0.013) and PAAD (0.059) are
  the E3 run's. The p53b run also flips BRCA (0.117 to 0.024) and PRAD (0.204 to 0.019).
- **Two coupling intervals.** The purified coupling (A423, tumour-stroma host, 90 % bootstrap) and the compass upper
  bound (A478 E3, half-sample interval) come from different hosts and intervals, so they can disagree, as for ESCA.
  Test 1 settles this.
- **Classes** are the registered A513 readings (purified cancer cells, LR'); the columns before them are the earlier
  loose-label and A423 values.
- **Purity signs** (A138 H138.8, low minus high purity): PRAD +0.33, KIRC +0.19, LIHC -0.19, THCA -0.15, LUAD -0.11;
  the others are within +-0.05.

**Evidence.**

| amendment | what was tested | result | label | place |
|---|---|---|---|---|
| A441 (post-erratum) | clock-consistent covariation of cancer cells against fibroblasts | C 0.424 vs 0.807 (core 0.574 / 0.861); kept after ambient adjustment; host-residual retained 0.778 vs 0.528 | R | 7a, 7g |
| A460 stage 3 | robustness of the coherence deficit to the amplitude profile | robust: no plausible profile brings cancer cells near fibroblasts | R | S7 |
| A388 H388.1 | cancer-cell coupling in new cohorts (127 patients) | 0.146 (0.063-0.247) vs matched q95 0.242 (FAIL) | C | 7g |
| A427 P3 | pooled cancer-cell coupling across cancer types | z 0.34 (-0.19 to 0.87), I² 0: bounded absent | R | 7g |
| A423 H423.1 | loosely labelled "cancer cells" are inflated by normal epithelium inside tumours | Delta 0.095 above matched q95 0.064 (Holm 0.020) | R | S7 |
| A423 H423.2, A463c | the purified halves couple in LUAD, THCA and KIRC pooled | 0.430 vs matched 0.180 PASS (Holm 0.020); dropped as clock-specific under the gene-noise model (A463c) | R, then dropped | S7 |
| A486 | is the cancer-cell clock state tumour-level or cell-level? | cross-half C_x 0.434 vs whole 0.440; significant in 9 of 14 cancers | D (power rule) | 7d |
| A494 | do sites of one patient's tumour share it? | cross-site 0.267 (PASS); 0.190 with the host partialled out, within the gene sets; ovary null | R | 7d |
| A447, A423, A478 E3 / A509, A510 | per-cancer pattern, purified coupling and compass reading | Table 7.1 | D (classes post hoc; LUAD E) | 7a, 7b |
| A445 | colon: cancer cells against adjacent and copy-number-normal epithelium | 0.016 vs 0.743 vs 0.632; paired difference 0.607 (p 0.071, 34 patients) | D | 7c |
| A401 H401.1, H401.2, descriptive | bulk pairing against a composition index; cancer-cell excess coupling against the bulk clock-shaped share; against bulk pairing | H401.1 FAIL (rho 0.024); H401.2 PASS, rho 0.659 (p 0.043; leave-one-cancer-out 0.536-0.703, fragile); z_mal against bulk pairing rho 0.667 (p 0.042, D) | R / D | 7e |
| A448 | bulk coherence against cancer-cell coherence across types | rho 0.323 (-0.203 to 0.705), 14 types, not beyond the gene sets | E | S7 |
| A453 | loss of shared state of cancer cells at a common spread, clock against gene sets | M -0.337 (-0.409 to -0.218) vs gene-set median -0.353; per pair COAD -0.76 to LUAD +0.12 | C (FAIL, powered) | 7f |
| A524 | cancer cells minus fibroblasts of the same tumours, at a common spread, against off-plane and responsive families | -0.353 (SE 0.061, Z -5.8), 10 of 10 negative (H524.1 PASS); off-plane 8.5th percentile (H524.2 FAIL); clock-specific in ESCA only (H524.3) | C | 7a, 7f |
| A513 | registered per-cancer classes, purified cancer cells | ESCA detached; PAAD coupled; STAD, LUAD, lung mixed, THCA, LIHC unresolved; BRCA, OV, COAD, CESC unpatterned; pooled c 0.12, I² 0.58 | R | 7a, 7b |
| A522 | classes rank bulk pairing at equal purity | partial rho 0.26 (H522.1 FAIL, 9 cancers) | R | S7 |
| A525 | ESCA bulk pairing tension | ESCA minus STAD excess +0.15 (-0.18 to +0.44): within precision; bulk adenocarcinoma, single-cell squamous | R | S7 |
| A410, A411, A444, A495 | proliferation, lineage retention, division history; hypoxia, mTORC1, Wnt | none sets coupling (all FAIL with power) | C | S7 |
| A529 | cancer cell lines without a patient: do their clock genes covary as a clock's do? | pooled C 0.337 over 1,175 lines, p 0.0001, matched q95 0.023, responsive q95 0.013; fibroblast lines 0.779; mostly one axis (E) | D (power rule not met) | 7 (panel for the user to place), S7 |
| A532 | pre-mRNA lead in the lines | 0.61 h (0.43 to 0.80); skin control 2.04 h (1.77 to 2.35); static states pass in 10-14 % of simulations | D | S7 |
| A531 | clock-gene copy number and the clock's outputs in 1,138 lines | activators raise (0.665), repressors lower (-0.678) the E-box and RORE outputs beyond arm-matched genes; lines do not move along the A529 axis | C | S7 |
| A446, A490, A499 | running clock or one axis; roundness; isotropy | not decided | D | S7 |
| A488 | outputs follow the cancer cells' own clock against the patient's | own 0.250 (q95 0.111), phase -0.07 h; host 0.253 (q95 0.231); own given host 0.203 | C | S7 |
| A491 | outputs of the healthy cell of origin (learned in the Census atlas, 5 organs) follow the cancer cells' own clock (6 cancers, 161 patients) | own given host 0.180 (matched q95 0.168), phase -0.88 h; host given own within companions; narrow (96th percentile), per-cancer phases spread | C | S7 |
| A523 | A488 after patient-level axes; independent breast replication | Part A cancer 0.240 vs q95 0.106 after 3 PCs (PASS); Part B fibroblast control fails (0.190 vs 0.248), not interpretable | R | S7 |
| A517b | orthogonal-phase followers (genes on the projection's imprecise axis) | A 0.220, p 0.0001 (438 genes): they follow with their healthy sign | R | S7 |
| A489, A492 | replication in pseudobulk-only patients | not interpretable: the output-programme readout failed, while the fibroblast clock is readable (C 0.718) | D | S7 |
| A496 | mouse clock-driven outputs in cancer cells | FAIL | C | S7 |
| A498 (and post hoc E2, E3) | gene-level follower screen | BMAL1 targets and healthy phases PASS; the raw list is dominated by a patient-level axis (PC1-3); the one-phase cluster is leakage (E); PI Q24 open | R / E | S7 |

**Figure 7. Within tumours synchrony breaks locally: cancer cells loosen the link to the patient that their stroma
keeps, and some carry no readable clock.**
Size: full A4, 7 panels.
- a. Scatterplot. Per cancer, cancer-cell coherence C (x, with the gene-set q95) against purified coupling c (y, 90 %
  intervals).
  - Points coloured by class: coupled, detached, unresolved, not beyond gene sets, unpatterned.
  - Grey symbols: the same cancers' tumour fibroblasts.
  - A dashed line marks c = 0.30, the detached threshold.
  - LR' changes marked with arrows.
  - Sources: Table 7.1 (A447, A423, A478 E3, A509, A510).
- b. Three compasses, one per behaviour: pancreatic cancer (coupled), oesophageal cancer (detached), colorectal cancer
  (unpatterned) (A513). Cancer cells in blue against the tumour's stroma host; fibroblasts in
  grey (A447, A423, A478 E3).
- c. Bar chart. Colon: coherence of cancer cells, adjacent normal epithelium and copy-number-normal tumour epithelium
  (A445).
- d. Scatterplot. Cross-half against whole-sample coherence per cancer (A486), with the cross-site coherence of
  multi-site tumours (A494). The cancer-cell clock state belongs to the tumour.
- e. Scatterplot. Tumour-normal bulk pairing against cancer-cell standardised coupling per cancer.
  - Bulk pairing from A138, with STAD and ESCA added blind (A401).
  - rho 0.667, descriptive.
  - Points sized by patients and marked with the sign of each cancer's purity slope (A138 H138.8).
- f. Forest plot. Per cancer, cancer cells minus their fibroblasts at a common spread, with the off-plane and responsive
  families (A524), in estimate units and in Z. Beside it, dot plot over a gene-set distribution: loss of shared state
  of cancer cells relative to healthy parenchyma at a common spread, clock against random gene sets, which lose as much
  (A453).
- g. Forest plot. Pooled cancer-cell coherence and coupling (A441, A388, A427 P3) beside the per-cancer intervals. Pooling
  hides the coupled and the detached cancers.

**Figure S7. Cancer cells, details (free format, two pages).**
- **Per-cancer readings.**
  - The full matrix (C, c, gene sets, n; A447, A423, A401 c_mal).
  - E3 calls with half-sample intervals (A509) and the LR' flips (A510).
- **Labels and noise.**
  - Loose against purified labels (A423 H423.1).
  - The drop of H423.2 (A463c).
- **Coherence.**
  - Host-residual check (A441).
  - Amplitude-profile robustness (A460 stage 3).
  - A running clock: cell lines and fibroblasts (A529), the pre-mRNA lead (A532), copy number (A531); tumours alone do not decide it (A446,
    A490, A499).
  - Bulk coherence across types (A448, E).
- **Nulls.** A410, A411, A444, A495.
- **Outputs: what the local clock controls.**
  - Own against host (A488).
  - Outputs of the healthy cell of origin (A491).
  - Follower screen after principal-component removal (A498).
  - Mouse clock-driven outputs (A496, FAIL).
  - Replication attempt (A489, A492).

**Tests for §7.**
1. **Done (A513).** Register the per-cancer classification before the classes enter the main text. Readings: purified cancer cells,
   compass with LR' and the half-sample shape interval, and the pooled per-cancer reading across cohorts
   (`cs.pool`, "detached (pooled)": clock-shaped pool, no anchor, pooled upper bound < 0.30, I² <= 0.5). This decides:
   - STAD and ESCA as detached;
   - LUAD as coupled;
   - the disagreement between the two coupling intervals (Table 7.1).
2. **Breast and ovary.**
   - BRCA: an ER split on cohorts outside A170. Do ER+ and ER- cancer cells differ in pattern or coupling? The bulk
     time is carried by the stroma.
   - OV: the coupling upper bound is 0.114 with a pattern p of 0.064, so OV would read detached if patterned; a pooled
     reading decides.
3. **Done (A522 FAIL, A525 within precision).** Bulk against classes.
   - Register whether the classes predict bulk pairing at equal purity, using the four blind additions (STAD 0.263, ESCA
     0.512 on 13 pairs: a tension to state).
   - Build a within-cancer purity forward model: pairing against purity, from compartment couplings and clock-mRNA
     weights. It resolves the purity tension (the KIRC sign).
4. **Done (A523): PC-robust (Part A PASS), not replicated** (the independent breast control fails); A488 stays in the
   supplement. A488 before the main text. An independent cell-level replication, and the principal-component-removal check
   (the A498 lesson).
5. **Done (A517b PASS):** the cancer-cell coherence is a turning clock, not a one-axis artefact. Shape against
   covariance. An orthogonal-phase follower test: genes near 2.8 / 14.8 h against the clock genes'
   8.8 / 20.8 h axis. It separates a one-axis artefact from a clock in the cancer cells' covariance.
6. **The LUAD exception.** It stays E until an independent cohort reaches the needed size (T3: 10 unseen patients
   against about 25 needed).

---

## Discussion

Here we have shown that circadian desynchrony in human disease is local, not systemic. Reading each tissue's clock
against the same person's other tissues needs no sampling times, so internal synchrony can be measured in post-mortem,
surgical and hospital-hours samples, at every level with two or more compartments per person. One reading, the compass,
places health, development and disease on the same few axes:
- whether a compartment carries the clock's pattern;
- whether it shares the person's time;
- how loudly, how closely and at which phase it follows that time;
- whether a condition changes any of these.

**Health.**
- Organs and their structural cells share one ordered body time.
- They express it at volumes that differ about threefold between solid organs. Neither cell composition, nor post-mortem handling, nor
  the lifetime of the mRNAs explains the spread: it is there in full in the pre-mRNA. Individuals too
  differ in a clock volume that all their organs follow, in human sudden deaths and in healthy sheep; between the fat and skin of living women a volume as
  large as in the deaths is excluded (A366, A368).
- Tissue lymphocytes show no clock (in gut T cells, not even one as weak as in mice), yet share the person's glucocorticoid and immediate-early states.
- In human, baboon, sheep and mouse, louder organs follow the body's time more closely.
- With known sampling times, an organ's own clock noise barely grows with its volume, unlike its rhythmic outputs.
- Organs therefore behave as damped oscillators driven by the body's rhythm, which differ mainly in how strongly the
  drive reaches them. Experimental drives behave accordingly:
  - a 12 h behavioural shift turns the human muscle clock by only 3-4 h and halves its daily excursion, while its
    outputs follow behaviour;
  - in mice, conflicting feeding drives cost clock amplitude most where the two drives are balanced.

**Before birth.**
- The adrenal cortex and the lung already carry the clock's pattern.
- In the adrenal, the pattern is replicated blind, forms a two-dimensional turn rather than a slow factor, and is not
  explained by composition.
- The heart and kidney do not carry it, at designs where adult organs pass.
- Left open: whether the fetal pattern cycles with the day, and whether it belongs to the fetus or follows the mother.

**Disease: synchrony holds through systemic states and breaks locally.**
- **Steady.** Diabetes, hypertension, ischaemic heart disease, smoking and ageing leave coupling, phase, arrangement and
  volume steady within about an hour and 10 %. Inflamed gut keeps the patient's time within about half an hour across
  563 paired lesions, in living biopsies, which answers the post-mortem objection to the GTEx negatives. Diabetes and ageing are among the conditions mice predict to
  desynchronise organs. Obesity leaves coupling, phase, arrangement and volume unchanged across the body; only skeletal muscle couples less
  (descriptive). A compass scan of gut, heart and liver cell atlases calls no change.
- **Quieter, in step: COPD.** Seen in GTEx sudden deaths only, and not in the lungs of two surgical cohorts (A555). There, clocks keep about four fifths of their
  amplitude, in the lung and in distant organs, and stay coupled and in phase. That is a change of volume, not the organs out of phase that
  reviews expect. Low oxygen, inflammation and little daily activity are candidates; the two states we could test, glucocorticoid and
  inflammatory, account for about a sixth.
- **Non-physiological states.** In slow deaths and in intensive care the body loses the time of day, and the variance of the rhythm its organs share
  falls to a half or a third, without a change of order. The daily signal weakens and the organs' own clocks do not. A body without daily cues still
  keeps its organs together.
- **Local breaks.**
  - Psoriatic lesions run behind the patient's uninvolved skin (1.5 h; 0.9 h without NR1D1), more than atopic lesions. This holds in nine of nine series, in
    held-out series and in a blind cohort, unlike atopic and other chronic lesions.
  - Cancer cells share less with the patient than the stroma beside them, in every cancer read; in oesophageal cancer
    their clock genes no longer follow the patient.
- **A new order after brain death.** Brain-dead donors' organs share a clock of unchanged volume in an order of its own. It was first seen
  post hoc and has been re-tested in registered amendments since (A317). The compass calls it too, with a test that allows for clocks of
  different strength (p 0.002, 0.008 after correction; A564, post hoc).

**Tumours.**
- **The whole tumour keeps the patient's time.**
  - In bulk, a tumour's clock state pairs with the patient's normal tissue, and the tumour reads the hour of surgery as
    well as normal tissue does.
  - Its stroma keeps the patient's phase at 70-80 % of the normal volume.
  - The class order of its clock-carrying cells is the healthy one.
- **A weaker glucocorticoid signal.** The whole tumour bed shows a weaker glucocorticoid-target programme, in stroma as
  much as in cancer cells. In cancer cells this programme tracks the lower PER1.
- **Cancer cells are where tumours depart.** Pooled over 15 cancers, their clock genes stay coherent between
  patients but follow the patient's time only weakly. Against healthy parenchyma random genes lose as much (A453);
  against their own fibroblasts the clock genes lose more than most other planes, without a registered call of
  specificity (A524).
- **Against their own fibroblasts**, cancer cells share less with the patient in every cancer read (A524); whether
  the loss is specific to the clock is undecided.
- **Cancer by cancer**, the compass separates behaviours that pooling hides:
  - in pancreatic cancer cells the clock genes still vary with the patient's, at low coupling, and lung adenocarcinoma ones lose the least (E);
  - oesophageal squamous cancer cells have clock genes that vary together but no longer follow it, and not as the reference clock predicts;
  - colorectal, breast and ovarian cancer cells carry no readable clock, although colorectal adjacent epithelium does.

**Why desynchrony is local.** In health, organs behave as damped oscillators driven by systemic cues, differing in how
strongly the drive reaches them. The difference is complete before the mRNA (A548), so it does not come from mRNA lifetimes. Disease could therefore desynchronise organs systemically, by changing a cue that
organs rely on to different degrees, or locally. For timing, the data show the local route only. Chronic disease leaves organ
offsets within about 0.4-0.8 h, including the metabolic organs in diabetes (liver, adipose, muscle: +0.02 h), the
feeding-cue case; organs that rely more on feeding do not lead (a graded lead above half an hour in diabetes is excluded; A543), which leaves
room for a meal cue at most about 1 h early. Either the cues barely change, or they change in ways that keep the organs in step. Each manifestation points to a mechanism:
- a quieter rhythm can come from a weaker drive, a stronger damping or fewer clock-bearing cells. They differ in what happens to the organ's own
  noise, which is not known well enough in COPD, intensive care or tumour stroma (A549, A514). Nor is it decided whether the loss in COPD and
  intensive care arises before the mRNA, although most of it shows there (A552);
- a damaged clock would raise own noise ("noisier"): no context tested showed this;
- conflicting drives cost amplitude and move phase only part of the way, as after the behavioural shift;
- a local cue moves one tissue ("shifted"): psoriatic lesions, where the delay is already visible in pre-mRNA, i.e. at
  transcription.

**Mouse and human agree on the frame.** The same coupling-volume relation holds in mouse (§3). In mice, organs move
out of step when an experiment imposes a conflicting drive: inverted feeding moves the liver offset (A111), and
conflicting feeding drives cost clock amplitude where the two drives balance (A297, A322, A324). The mouse disease
models that desynchronise organs, such as high-fat feeding, may impose such a conflicting feeding drive; human chronic
disease, at our limits, does not. This is a hypothesis, not a result. It reads the mouse-human difference as one of
the disturbance, not of the circadian system.

In the systemic diseases we read, no chronic disease reproducibly changed the organs' clocks; only
a local cue or a cell that stops following moved a tissue out of step. The two routes come from the frame and were
stated after part of the disease data were seen.

**What losing the day says about the frame.** People who die slowly, and patients in intensive care, have lost most daily cues, and the body's internal
time no longer follows the clock on the wall (A27, A314). The frame expects a weaker drive to leave a weaker rhythm and unchanged own noise. Slow deaths
show exactly this (A554), and intensive care fits it (A549). The drive is not all gone: about half of the shared variance stays for weeks on the
ventilator (A547, A550). Illness and drugs come with the loss of cues, so the frame says which signal weakens, not why.

Brain death changes order without changing volume. Its cause is left open: the state of the
central clock cannot be known in these donors, and donor management confounds it. In mice without a central clock, one outside signal is enough to
set such an order (Results, A319); whether one does so in these donors is unknown.

**Tumours as natural dissociations: what a local clock controls.**
- Cancer cells can keep a clock that does not follow the body. That makes it possible to ask what a local clock times
  once it is dissociated from body time.
- Where cancer cells keep their own clock, their pan-tissue clock outputs follow it, with the healthy phase relation
  (A488). The output genes of their healthy cell of origin follow it too, with no link of their own to the patient's
  time (A491).
- In psoriatic lesions, clock-target outputs follow the lesion clock while high-amplitude epidermal genes keep body time
  (A487 deviation 2 and E6s; E).
- Together these suggest that a tissue's own clock times its targets. They are not replicated, so they stay in the
  supplement.
- **The glucocorticoid deficit** offers one reason tumour stroma might fall quiet: a systemic timing cue reaches it
  less.
  - Three mechanisms fit: poor delivery through abnormal vasculature, local cortisol inactivation, or lower receptor.
    The data do not decide between them.
  - Responsiveness to glucocorticoids does not itself set coupling (A436).
- **Chronotherapy** assumes that tumours keep the patient's time. Bulk tissue and stroma do. Cancer cells keep it less than
  their stroma everywhere; in oesophageal cancer their clock genes no longer follow it, and in colorectal cancer they carry no
  readable clock (which is not shown to be uncoupling). Timing treatment by the body's clock may therefore reach the
  stroma everywhere but the cancer cells only where they are coupled. This hypothesis follows from
  the per-cancer reading. No clock readout predicted outcome (A191-A198).

**Structural cells carry the body's clock; lymphocytes and cancer cells depart in opposite ways.**
- Lymphocytes share the person's systemic programmes but carry no readable clock.
- Cancer cells keep a coherent clock but drop the shared state, of which the clock is one part (A453).

**What a bulk sample reads.**
- A pseudobulk reads a population, so "quieter" includes cells falling out of phase with each other ("dispersed", not
  read here).
- Within that limit:
  - the own term is not cell sampling (A408);
  - no clock-specific incoherence among the cells of a lung sample is detected (A408);
  - both halves of a tumour's cancer cells share their clock state (A486), so the cancer-cell coherence is not a sum of
    drifting cells.
- Dephasing and per-cell damping cannot be told apart with public data (A334).

**The lung** stands out in several readings:
- its fine cell types are tighter in phase than random genes, the only organ where this holds (A437);
- the fetal lung carries the signal layer (A307);
- its departure from body time does not follow its glucocorticoid or immediate-early state (A454, FAIL with power).

The pattern was collected post hoc, so the paper raises it as a question.

**Limits.**
- **Post-mortem organs.** Organ volumes come from post-mortem organs (GTEx); their reproduction in living pairs is not
  shown (A355).
- **Brain death** rests on one resource.
- **Brain disease: no loss of coupling holds up** (compass; A565, A566, A568).
  - Alzheimer's disease (163 controls, 160 cases): coupling +0.08 (-0.03 to 0.19), own noise x0.90 (0.72 to 1.13). Lewy body disease, Parkinson's disease,
    vascular dementia and ALS: nothing called, with limits that leave room for a moderate change.
  - Bipolar disorder: less coupled than the controls of its own bank (-0.27), but not than a second bank's (+0.02, -0.20 to 0.24; post hoc). Those first
    controls are the unusual ones. Schizophrenia, read against the same controls, does not replicate in a second cohort (-0.05, -0.17 to 0.08).
  - Between regions of one brain, coupling is kept in psychosis (-0.05, -0.19 to 0.09) and in depression (+0.10, 0.01 to 0.19; not called after Holm).
  - Exploratory, one cohort (36 against 36): in psychosis the time the regions share follows the hour of death less than in controls (0.21 against 0.55,
    p 0.021). Hours recorded less exactly in patients would look the same.
  - In most brain tables other genes share as much time as the clock genes, so these negatives are not shown to be specific to the clock. The title's "human
    disease" therefore does not rest on the brain.
  - Depression in GTEx shows no detected change, with a weak brain readout (A233).
- **Reanalysis only.** All data are public or controlled-access reanalyses; no new samples were collected.
- **Hospital hours.** Most designs were sampled in hospital hours. Against a truth from night deaths, offsets fall
  below the registered bar (A123c).
- **Coupling** is attenuated by about 10 %, so groups are compared at a common host spread.
- **The core loop.** Several readouts are at the line on the core loop. These read "not decided: precision or the
  removed genes", never "carried by PER1, PER2 and NR1D1".
- **The LR' switch** was audited in seven reruns; no storyline word changes (A511).
- **Tumour classes.** The per-cancer classes are registered (A513) on small units (10-65 patients); the
  lung-adenocarcinoma exception is exploratory.
- **Whole body against external time.** At GTEx sizes a shift of the whole body against the wall clock in chronic
  disease cannot be tested (A519: MDE 2.1 h against 1 h needed).
- **GTEx times of death** are controlled access, so only aggregates are reported.
- **Internal, not external, time.** A change that shifted all cues together would move the whole body against external
  time without separating the organs. The readout cancels such a common shift by design, so "local, not systemic"
  refers to internal desynchrony only.

**The compass as a tool.** The compass needs only two or more compartments per person and no sampling times. It ships
as `clocksync` with a public API, tests and tutorials before submission; that packaging (Phase 8) is planned with the
PI.

---

## New tests, in one list (priority order)

Written 2026-12-18. Several have since been registered and scored (A511-A525; see
`MISSING_ANALYSES_STATUS_2026-12-18.md`); rows 2, 6 and 7 (OV) are marked. Each new one needs an amendment, committed
before scoring.

| # | test | section | what it decides | needed for |
|---|---|---|---|---|
| 1 | Full compass reruns of the 7 runs whose anchor set changes under LR' (A510); detection bounds and iota recomputed under LR' | §1, §5 | the compass words for intensive care (E1 timed) and brain death (E6), colon and heart atlases, IBD rectum | Figure 5 (blocking); an audit rerun, not a hypothesis; **done (A511): no word changes** |
| 2 | Registered per-cancer classification: purified cancer cells, LR', half-sample shape interval, pooled reading across cohorts ("detached (pooled)") | §7 | done (A513): ESCA detached, STAD and LUAD unresolved, PAAD coupled | Figure 7a-b (blocking for class words in the main text) |
| 3 | Tumour against normal fibroblasts split into shared rhythm and own noise (A412 design, K11 gene sets) | §6 | whether tumour stroma is quieter by a weaker drive or noisier | the link between §6 and §3 / §5 (recommended); **not decidable (A514)** |
| 4 | Fibroblast glucocorticoid-target deficit against fibroblast loudness ratio, across patients and cancer types | §6 | whether the weaker signal goes with the quieter stroma | the glucocorticoid paragraph (recommended); **not decidable (A515)** |
| 5 | Why the signal is weaker: HSD11B2 / HSD11B1 by compartment, the deficit against perfusion proxies (hypoxia, abnormal endothelium), NR3C1 | §6 | delivery (vasculature) against local inactivation against receptor | needed only if a mechanism is named; **not run (no mechanism named)** |
| 6 | Classes predict bulk pairing at equal purity (with the 4 blind additions); within-cancer purity forward model | §7 | done: no rank (A522 FAIL); ESCA tension within precision (A525) | recommended |
| 7 | BRCA ER split outside A170; OV pooled reading | §7 | OV done: unpatterned (A513); BRCA ER split open | recommended |
| 8 | A488 independent cell-level replication; principal-component-removal check | §7 | whether "outputs follow the cancer cells' own clock" can enter the main text | needed before A488 leaves the supplement; **done (A523): PC-robust, not replicated** |
| 9 | Orthogonal-phase follower test (genes near 2.8 / 14.8 h against the 8.8 / 20.8 h clock axis) | §7 | one-axis artefact against clock in cancer-cell covariance | recommended (reviewer); **done (A517b PASS)** |
| 10 | Composition-adjusted psoriatic delay (marker scores, as in A438) | §5 | shift of the same cells against a mixture shift | recommended (reviewer); **done (A518 PASS)** |
| 11 | Blood time genes against leukocyte composition (descriptive) | §2 | whether the blood exception can be stated as composition | needed only if stated in Results; **done (A520, D)** |
| 12 | LUAD independent cohort (T3: 10 unseen patients against about 25 needed) | §7 | the LUAD exception (now E) | data-limited |
| 13 | Living organ-level data (STARNET) | §2 | organ volumes and coupling in living organs | outward-facing: the user decides |
| 14 | Untimed lesion amplitude profile (A460 suggestion) | §5 | the core-loop profile caveat of the psoriatic delay | optional; **done (A521; Q45: 14 genes lead)** |
| 15 | Fetal liver re-test, robust to composition and using LR' | §4 | whether the liver joins adrenal and lung | optional; **done (A516 PASS)** |
| 16 | A403 / A426 rerun or check after the lung de-duplication | §6 | whether the hot / cold forest can be shown per cancer | needed before S6 shows it; an audit, not a hypothesis; **done (A512): no verdict changes** |

## Decisions for the user and the PI

1. **"Desynchrony"**: every manifestation of the compass (user, 2026-12-21), in place of the PI's phase-only sense (COMPASS_STRUCTURE D1);
   confirm with the PI.
2. **Title**: "Circadian desynchrony in human disease is local, not systemic" (user, 2026-12-18); PI to confirm.
3. **Brain death**: which reading leads, A317 (registered, PASS) or the compass (p 0.002, Holm 0.008; A564, post hoc), which
   now agree. A317 leads for now (user, 2026-12-22), with A564 beside it. PI questions 5 (brain death) and 6 (fetal wording).
4. **The tumour chapter: two main figures** (6 and 7) inside the seven-figure limit, with lesions merged into Figure 5.
   The alternative is to split Figure 5 and give the tumours one denser figure.
5. **Per-cancer classes**: settled, registered in A513 (2026-12-18).
6. **A488 (outputs)**: supplement (A523: PC-robust, not replicated in independent breast patients).
7. **PI question Q24**: settled by A517b (followers keep their healthy sign); see `PI_QUESTIONS_ARCHIVE.md`.
8. **The fetal liver in the abstract**: added (user, 2026-12-19; A516 PASS).
9. **The proposed summary of 2026-12-22** (192 words): intensive care is back in (user's linked version), COPD stays out after A555 and counts among the "four other
   chronic conditions" (with hypertension, ischaemic heart disease and smoking). The rest of the wording is for the user.
10. **Cancer cells' clock as a running clock**: the user counts the cell lines, the pre-mRNA lead and the published recordings as enough for
    "a clock of their own"; the open alternative is stated in §7. PI to confirm (Q46).
11. **Where organ volume is set (A548)**: now in §2 and the Discussion only. It could take the place of a highlight ("Organ clocks differ in
    strength before the mRNA, not through mRNA lifetime", 74 characters). For the user.

---

## Results not used, and why

"Not used" means shown in no main or supplementary figure. Results cited only in Methods or Discussion are marked as such.

| amendment(s) | result | why not used |
|---|---|---|
| **Method and software** | | |
| A458 | one-step NB grid likelihood: worse for tissue offsets in hospital hours (+0.358 h), better for amplitudes | an alternative estimator, not adopted; Methods sentence at most |
| A459, A460 stage 1, A461, A462 | fixed waveform makes brain, testis and muscle states elliptic and predicts the hospital-hours gain bias; untimed map tracks timed ellipses over the whole day only; brain-late gap persists on shared donors | method diagnostics; Methods / limits text |
| A456 | the line of the Hardy 0 host is mostly clock-shaped (H456 not scored) | internal check |
| A457, A457b | intubation-timing power stages (not decidable) | superseded by A457c (shown in S5) |
| A463 stage 1, A463b | gene-level noise model: simulation and real-data shares | internals; the outcome enters through A463c (S3, S7) |
| A464-A477 (incl. A470-A475 ports, A471-A474 anchors, A477 circle fit) | software calibration and anchor rules; the circle fit is too imprecise for absolute phases | Methods and software documentation, not results |
| A480, A481 | time-of-day composition scout; no composition rhythm against the host phase, nulls not interpretable | no statement possible |
| A482 | recovery benchmark: the registered statistic is not a recovery measure; post hoc recovery 0.86 [0.35, 1.45] | benchmark with a post hoc reading; Methods sentence at most |
| A483 | CELLxGENE Census sweep: no new powered tissue disease design | data-availability sentence only |
| A503, A504a, A504b | shape-tolerance check fails calibration; iota leverage rule passes; wobble gate fails narrowly | compass internals (A504a supports the A505 reading) |
| A506 | single-compartment delta | withdrawn before scoring |
| A508 | single-sample clock-plane centre | separate project |
| **Healthy organs, persons, cell types** | | |
| A302, A311, A313 | personal departure: not phase-dominated, not shared by meal-driven or adjacent tissues | FAILs outside the storyline |
| A329 H329.1-2 | departure split | readings withdrawn as projector artefacts; the erratum split is E |
| A357 | a person-level glucocorticoid-like state explains a small clock-specific share of departure (R² 0.027) | small; Discussion clause at most |
| A358, A359, A362, A378 | drive balance, glucocorticoid reception, cue conflict, core against shell: none sets organ gain | Discussion: what sets organ gain is open |
| A396, A399 | sheep gut is quiet, half explained by lymphoid content | species detail (D) |
| A363 | inflammatory correlate of person volume | below power; not shown |
| A364, A365, A369, A370, A371 | living person volume and living organ order | not decidable; one Discussion line |
| A400, A400b, A400c, A406 | mouse person volume | descriptive only, earlier readings superseded; the time-of-day inflation goes into Methods |
| A331 | living fat-skin person volume | withdrawn (shared biopsy time, A366) |
| A234 | internal time runs ahead of the recorded hour of death with age (+0.64 h per decade) | relation to external time, not an internal-order axis; pseudo-clock gene set uninformative at the estimator bound |
| A293 H293.3, A389 | a conserved stromal-vascular phase order; endothelium about 0.5 h before fibroblasts | not beyond the gene sets |
| A437 H437.2, A442 | NR3C1 phase order; louder types lead | not replicated in five new organs |
| A429 H429.1-2 | liver zones; colon crypt against surface | gates failed; descriptive only |
| A152, A284 | residency does not explain the lymphocyte gap | FAILs outside the storyline (S2 optional) |
| A142 (archive) | the "brain exception" | retired: not clock-specific (A263, shown in S2) |
| **Oscillator and perturbations** | | |
| A333 | adult outputs without behaviour | not decidable (MDE log Phi 0.726) |
| A372 | mouse age change of clock amplitude | below power |
| A485 | do intensive-care outputs move against their organ's clock? | closed at the power stage |
| A111 (VIP-Cre descriptive) | SCN-specific Bmal1 knockout: no loss of liver-heart coherence | descriptive; Discussion at most (brain death stays descriptive, user 2026-11-03) |
| A334, A334b | dephasing against quieter cells | not decidable; Discussion |
| **Before birth** | | |
| A184 | mother and cord blood share a clock state | not resolved beyond the shared delivery state |
| A556 | fetal trophoblasts share the clock state of the mother's decidual cells (44 pregnancies, delivery) | not shown; two compartments of one person barely match in this material. Fetal and maternal macrophages match (0.525, post hoc, unconfirmed) |
| A557 | the cell types of the fetus, and those of the mother, share one clock state in the placenta at delivery | not shown on either side; the macrophage match of A556 is then not read as a shared time |
| A189 | first fetal pass (whole adrenal, 7 fetuses) | superseded by the blind A328 replication; Methods sentence on the discovery order |
| A190 | cross-class pass | explained by cortex-RNA contamination (E) |
| A108, A121, A236 | late mouse embryo: a running clock | not shown; H108.1 not clock-specific |
| A341 | glucocorticoid responsiveness ranks the fetal organs | descriptive at 7 organs (detectable rho 0.90) |
| A484 | postnatal cortex from childhood; prenatal astrocytes a line under iota | not reported (user decision, 2026-12-12: a weak null and an expected positive) |
| **Systemic disease** | | |
| A109b | Tabula Sapiens ventilated shared state | underpowered |
| A109c D109c.3-4 | fatal COVID compression | uninformative designs |
| A253 | region relations in psychiatric post-mortem brain | the controls' pairing is matched by responsive genes; not scored; the cohorts are read with the compass in A568 (Limits) |
| A381 | pooled metabolic cases do not change the arrangement | E; adds nothing to A379 |
| A332 D2 | brain death moves three organs by about an hour | descriptive, not stable across gene sets |
| **Lesions** | | |
| A148 | psoriasis bulk deconvolution | stopped at its acceptance check |
| A352 | dependence of the psoriatic delay on cytokine activity | closed at power (MDE 1.19 h against 0.75 h needed) |
| A254 / A347 D347 | hidradenitis leans late (-1.07 h) | descriptive, not clock-specific |
| **Tumours** | | |
| A304, A304r, A424 | proliferating tumours express less of the patient's time | superseded: not replicated in CPTAC-3 (power 0.97), not clock-specific per tumour, gone within breast subtypes |
| A127, A166, A170-A173, A178 | proliferation and ER-linked coherence loss in breast | cancer-type specific; the ER- loss is not clock-specific (A170); the breast series fails on the core (A178) |
| A210-A217, A224, A225 | genomic states (TP53, MYC, copy number); the luminal A advantage | nothing beyond subtype; the attenuation is unexplained |
| A168, A169, A405 | endocrine therapy and anti-PD-1 response | no change, or underpowered |
| A211 | regenerating mouse liver keeps its clock co-expression | supports "proliferation does not swamp a clock"; could join S7 beside A411 |
| A249, A250 | chronotherapy window from paired bulk | the positive control fails |
| A140 | TNBC preprint phase result | the gate fails in the immune compartments |
| A222 | clock-gene mutations and losses | background rates; PER1 / PER3 losses are 17p / 1p36 deletions |
| A434, A435 | promoter methylation; PER1 as a two-hit suppressor | not a general route (about 15 % share); not two-hit |
| A402b D2 | stromal glucocorticoid state follows the clock phase | descriptive; the CSV and RP values disagree |
| A403b-d, A416, A419-A422, A420 | hot / cold follow-ups | post hoc leads; the per-cancer descriptive forest in S6 covers the registered pooled FAIL |
| A559 | T-cell activation in lung adenocarcinoma against the clock phase of the patient's normal lung | not shown; half the A414 size excluded |
| A560 | macrophages of inflamed Crohn's ileum run later with their mix held constant | passes, but rests on PER1, PER2 and NR1D1; same donors as the lead, so not a replication |
| A146, A414 | breast immune programmes follow the recorded hour of surgery | wall-clock time, not internal time (internal not decided) |
| A391 | tumour stroma in proliferating tumours | not decidable |
| A409 | the patient's loudness reaches tumour stroma | withdrawn (shared biopsy time gives a larger leverage) |
| A229 | tumour composition follows the stromal phase | not replicated (A402b, A402c) |
| A440 Part B, A463c B3 | cancer cells "loud but unaligned" | "loud" dropped under the gene-noise model; "unaligned" is covered by A447 / A423 |
| A493, A497 | cancer-clock persistence; myeloid cells follow cancer cells | closed at the power stage |

