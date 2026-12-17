# Abstract draft (2026-11-22)

Working abstract agreed with the user on 2026-11-22. It still needs PI review. Journal choice belongs to the user and
the PI; Cell is the current target.
Fill the bracketed counts from output tables (never from memory) before the draft is used anywhere.

## Abstract (about 180 words; revised 2026-11-23 after the story audit and A346-A349)

> Circadian clocks run in nearly every human tissue, and their misalignment between organs, internal desynchrony, is
> thought to contribute to disease, yet it has never been measured between the organs of the same people. We introduce
> an approach that reads each tissue's clock against the same person's other tissues, so it needs no sampling time,
> and apply it across the human lifespan in [N] tissues from [N] donors and [N] disease cohorts. Before birth, the
> clock genes of selected organs already move together in the clock's pattern. In adults, organs keep their order
> through chronic disease, and the fibroblasts of tumours keep the time of the same patient's normal tissue:
> the desynchrony that mouse models predict for metabolic disease and ageing is absent at our detection limits. In
> humans, baboons, sheep and mice, organs that express the body's time more loudly are more tightly coupled to it,
> beyond random genes; baboons and sheep rank their organs alike in loudness, and with known sampling times in
> baboons, an organ's own clock noise grows much less than its loudness. What changes in disease is how loudly tissues express that time: intensive care, chronic lesions, tumour stroma and proliferating tumours quieten
> tissues without moving their time. Inflamed psoriatic skin is the exception: its lesions run 1 to 1.5 h late against
> the same person's skin, replicated in an independent cohort and more than atopic lesions. At the end of life,
> brain-dead organ donors keep a shared clock but lose the healthy order between organs.

If it must be shortened, cut "and apply it across the human lifespan in [N] tissues..." first; the counts can go in the
highlights.

**Changes from the 2026-11-22 version** (`STORY_AUDIT_2026-11-23.md` sections 1.2, 5 and 7, discussed with the user).
- **Healthy organisation (added 2026-11-26, user, after A383 / A384 / A395).** New sentence on the amplitude-coupling
  rule, the conserved loudness ranking and the timed own noise. "What changes" becomes "What changes in disease". Mouse
  (A394) joins "humans, baboons and sheep" only if A394 is scored and passes. Adds about 50 words.
  Revised the same day after A397 (mouse timed law not decided): "barely grows" -> "grows much less", restricted to
  baboons.
  Revised again after A394 (H394.1 passes in the mouse, H394.2 not decidable): "humans, baboons, sheep and mice" for the
  coupling rule only. After H394.2 (scored as a deviation, fails): the ranking sentence names baboons and sheep.
- **The gap.** Now "never measured between the organs of the same people". The old sentence read as a per-person
  estimate (A259, A344).
- **Before birth.** "Clock genes move together in the clock's pattern" replaces "the clock network moves as a whole".
  The final term waits for Q43; "a driven state whose source is open" is the alternative.
- **Intensive care.** It appears only in the loudness sentence. The order is kept, but at the ventilated design only
  a single-organ shift of about 6-7 h, or a dispersion SD of 2.25 h, is detectable (A349; 5.6 h on the core loop),
  and the offsets are compressed by a shared non-temporal state (A109, A132b). In the text: "no large disruption";
  intensive care serves as the reference for brain death.
- **Tumours (revised 2026-11-25, A387).** "The fibroblasts of tumours keep the time of the same patient's normal
  tissue" replaces "tumours stay paired with their patient's time, carried at least by their fibroblasts": A387 is
  registered and blind, on the full model (coupling c 0.40 on the core loop, 0.44 on 14 genes, beyond matched and
  stress-responsive genes; peak -0.07 h, 90 % -0.77 to 0.63, against the patient's normal fibroblasts; loudness ratio
  0.69, so "tumour stroma quietens" enters the loudness sentence). The bulk pairing (A138) stays in the results, at the
  line on the core loop. Superseded record (A346, kept for the history): "Stay paired" (A138, at the line on the core
  loop), "carried at least by their fibroblasts" (A346: 0.686 → 0.683 on the core loop). Still not "only fibroblasts":
  - tumour endothelium still pairs but is not beyond matched genes on the core loop (A346);
  - cancer cells are not resolved (A346 D346, A138 H138.1, A305);
  - immune pairing is not beyond responsive genes (A271);
  - no independent cohort exists (A226).
- **Cancer cells.** "Cancer cells stay coupled" becomes "proliferating tumours quieten": A304 is bulk, and malignant
  coupling failed (A138 H138.1).
- **New sentence: mouse-predicted desynchrony absent** (A235, A164, A306, A231; with detection limits and positive
  controls).
- **Loudness.** "What disease changes" is restricted to the three conditions that move loudness. Chronic systemic
  disease moves neither.
- **Psoriasis is the exception, more than atopic lesions** (A347, which supersedes the audit's "inflamed skin"
  proposal):
  - psoriasis -1.51 h (14 genes), -0.96 h (core loop);
  - psoriasis minus atopic -1.25 h / -0.75 h;
  - the atopic delay is small (-0.26 h), not clock-specific and not on the core loop.

  Do not write that atopic lesions are on time: the equivalence test failed, and 7 of 8 atopic series lean late.
- **Brain death.** "Keep a shared clock but lose the healthy order" (A317 H317.1-2). It replaces "the only state in
  which the shared time comes apart" and keeps brain death from reading as the climax (Q41).

## Framing decisions (user, 2026-11-22)

- **Plain language.** A Cell abstract must read for non-specialists. Keep it conceptual and leave the details to the
  introduction.
- **Lifespan order:** method, then before birth, then adult life with disease, then brain death at the end of life.
- **The gap is internal desynchrony measured across one person's organs, not missing timestamps.**
  CYCLOPS, CHIRAL and TEMPO already order untimed samples; BodyTime, TimeSignature and hair-follicle assays give
  single-tissue phases. Do not write "no method measures it at the individual level": it is too broad.
- **The method's practical edge belongs in the introduction, not the abstract.** It works on partial-cycle,
  hospital-hours data (surgical and biopsy cohorts, i.e. most disease and tumour data; GTEx deaths cover the full day).
- **Main claim:** "loudness, not time". State it plainly in the adult section.

## Wording limits (what the record supports)

| sentence | evidence | do not write |
|---|---|---|
| fetal clock genes "move together in the clock's pattern" in selected organs | A328 part a (blind; core loop clock-specific in del Valle), A340 (H340.1), organ selectivity in two species | "running", "24 h", "fetal clock", "maternal" / glucocorticoid entrainment (A338 one-sided, conditional on lifetime; A341 descriptive); the core loop is not shown in the cortex, lung or liver (A266, A269) |
| the fibroblasts of tumours keep the time of the same patient's normal tissue | A387 (registered, blind; full model over 34 cohorts: c 0.40 core / 0.44 on 14 genes, beyond matched and narrow responsive genes; peak within 0.8 h of the normal fibroblasts, H387.4; holds without the counterpart in the host, S387; colorectal and lung fibroblasts per cancer, A387 note 1); bulk support A138 H138.4 (at the line on the core loop, A336) | "only fibroblasts"; "stroma carries it" (endothelium coupled on 14 genes, not beyond matched genes on the core loop, A387 H387.3); "cancer cells carry it" (cancer cells c 0.10 / 0.03 on the normal-stroma host, A387; on their own tumour's stroma 0.15 / 0.13 in 127 new patients, not beyond matched genes, A388 H388.1; the clock-keeping vs at-null split leans as predicted but is not specific, H388.2; lung adenocarcinoma cancer cells coupled, 0.66, descriptive); "immune cells carry it" (A271); replicated (same discovery cohorts as A346; no independent cohort, A226) |
| tumour stroma quietens | A387 D387.1 (tumour fibroblasts' loudness ratio 0.69, 0.51-0.86, core; 0.80 on 14 genes; endothelium 0.82, interval including 1) | "the tumour clock is broken"; endothelium "quieter" (interval includes 1) |
| proliferating tumours quieten without drifting | A304 (gain 0.63, departure not raised; holds on the core loop; purity-stratified -0.266) | "cancer cells stay coupled" (A138 H138.1 failed; A304 is bulk) |
| mouse-predicted desynchrony absent | A235 (high-fat-diet liver advance excluded, ±1 h), A164 / A306 (T2D, obesity), A231 (age), A233; positive controls A111, A129, A257 | "human clocks resist desynchrony": the drives stay aligned in these conditions; with conflicting drives time moves (A257) |
| psoriatic lesions 1-1.5 h late, replicated, more than atopic lesions | A183 (blind, -1.45 h; core -1.00 h, A335), A54 held-out, A345 (pre-mRNA delay), A347 (pooled -1.51 / -0.96 h; psoriasis minus atopic -1.25 / -0.75 h) | "atopic lesions are on time" (equivalence failed; 7 of 8 series lean late); "clock-specific" in the abstract; hidradenitis leans late (descriptive) |
| brain-dead donors keep a shared clock, lose the healthy order | A317 H317.1-2, A318, A336 part 4 (core loop), descriptive origin A132b | any cause; "time comes apart"; organ-level arrows (not stable across gene sets, A335) |
| louder organs are more tightly coupled, beyond random genes, in humans, baboons, sheep and mice; organs rank alike in loudness across species; own clock noise barely grows with loudness (known times) | A383 H383.1 (rho 0.745 / 0.503 / 0.629, above matched and responsive q95; baboon at the responsive line), A394 H394.1 (mouse rho 0.477, p 0.032, 96.5-97th companion percentile), A384 H384.1 (T 0.386, p 0.006, above matched q95; baboon-sheep 0.653, human-baboon 0.375, human-sheep 0.132), A395 H395.1 (baboon timed: b_t 0.22, -0.01 to 0.42; phase scatter slope -0.75); A397 H397.1 FAIL in the mouse (b_t 0.50, 0.29 to 1.05; not decided) | "living" animals (healthy, rapid death: euthanasia, slaughter); "in every species pair" or "conserved in humans" (human-sheep 0.13); "the clock's own noise is uniquely constant" or "organs sense time better" (no companion in A395; not replicated in the mouse, A397; random gene sets also give b far below 1 in A383); a cause of the loudness ranking (open; composition explains only 1.3-fold of 2.9-fold, A323); "organs rank alike across species" or "conserved in mammals" (mouse does not share the ranking: A394 H394.2 fails, T_m 0.172, scored as a deviation; human-animal agreement weak) |
| intensive care: loudness falls; no large disruption of the order | A315, A335 (loudness; core loop, age / sex matched), A349 (host-referenced log z2 > 0; loss largest in the strongest clocks), A293 (order) | "time kept" without the limit (single organ about 6-7 h, dispersion SD 2.25 h; A349); "same offsets" (compressed, A132b); "amplitude" for the variance ratio; COVID cohorts (A109c) |

## Introduction outline (agreed)

1. Why internal synchrony matters: mouse phase relationships between organs; misalignment (shift work, jet lag) and
   disease; only indirect evidence in humans.
2. What existing methods do: population phase ordering of untimed samples (CYCLOPS, CHIRAL, TEMPO); credit the GTEx
   consensus.
3. Why that is not enough:
   - an inferred phase mixes the person's time, the sampling hour and the tissue offset;
   - surgical cohorts cover only part of the cycle;
   - comparing organs within a person needs a reading that does not depend on the hour.
   Evidence: simulations at half a cycle, and agreement with GTEx where both approaches apply.
4. What we do: read each tissue against the same person's other tissues, so shared offsets cancel. A model-free gate
   confirms the shared signal is clock-shaped.
5. What we find: "loudness, not time", leading into the chapters in lifespan order.
6. What it means (added 2026-11-23). The mechanism the mouse work established, drives setting time, holds in human
   tissue. The clock's inertia carries time through acute states, and drive strength, phase coherence and composition
   set loudness.
   - That mechanism predicts robust human time under chronic disease and ageing, where the drives stay aligned. It
     predicts shifts only where drives conflict (night shift, A257) or locally (inflamed skin).
   - The desynchrony extrapolated from mouse models and cultured cells (high-fat feeding, metabolic disease, ageing)
     is therefore absent at powered limits.
   - The field's usual synchrony metrics read mostly loudness (A291, A294b).

## Risks at review (ranked; updated 2026-11-23)

1. Brain death: open confound. State it plainly and show the dissociation between order and loudness.
2. Psoriasis: the core-loop delay (-0.96 h) is beyond matched genes in the pooled series (A347), but at the line in the
   blind cohort (A335). Have the psoriasis against atopic figure ready.
3. Fetal evidence comes from single-organ measures, not organ-to-organ offsets.
4. **Mechanism.** It is verified at the systems level in human, and the mouse consensus is credited. The cell-level
   cause of lost loudness (dephasing or per-cell damping) is not decidable with public data (A334). Planned: the
   waveform screen and the cytokine dose-response in skin (`prompts/mechanisms_2026-11-23.md`); in-house single-cell
   time-lapse (PI).
5. **Reanalysis only.** The answer is the record:
   - pre-registration, with 70 blind and 42 partly blind of 219 registered tests (registry 2026-11-19);
   - blind replications on unseen data (A256, A274, A280, A183, A328 part a, A321, A337 Perrin);
   - no new human or animal sampling, which is an ethical strength to state, not to apologise for.

   A prospective blind test on the in-house jet-lag data would still strengthen it.

Possible next step, decided by the user and the PI: a Cell presubmission inquiry (this abstract plus a paragraph on the
cancer result); a Cell Press transfer keeps Cell Genomics open.

## Proposed revision (2026-11-30; paper-build session; not agreed, for the user and the PI)

The agreed version above has 251 words; a Cell Summary allows 150. The proposal states one message instead of a
lifespan list, and takes in the results since 2026-11-26. Numbers below were checked against the output CSVs named.

### Summary (149 words; version 2, after the claims ledger `PAPER_BUILD_2026-11-30.md` section A4)

> Misalignment between organ clocks may contribute to disease but has never been measured within the same people.
> Reading each tissue against the person's other tissues needs no sampling times. Across [N] donors, organs and their
> clock-carrying cells share one body time but express it at different volumes. In four mammals, louder organs follow
> it more closely. Organs behave as damped oscillators that differ mainly in how strongly the body drives them, not in
> their own noise. Disease mostly changes volume, not time: intensive care and tumour stroma lower it; diabetes
> and ageing, predicted from mice to desynchronise organs, change neither detectably. Time moves in psoriatic
> lesions (about 1 h behind uninvolved skin) and in brain-dead organ donors, whose organs share a clock in a new order.
> Tumour stroma keeps the patient's time; cancer cells' coordinated clock genes do not. Before birth, the adrenal
> already carries a clock-like organisation.

Variant without brain death (if Q41's reading is kept): "Time moves only in psoriatic lesions, which run about 1 h
behind uninvolved skin."

Version 3 (2026-12-01), 148 words: "metabolic disease" -> "diabetes". Once RIN is balanced (A450), obese donors'
metabolic organs lean towards lower coupling (d* -0.122, -0.209 to -0.036; equivalence not decidable). T2D and age
still stand.

Tumour sentence, variant B: dropped. A453 H453.1 failed with power: the cancer cells' fall at a common spread is matched
by random gene sets. The current sentence stays, and the text must not call the loss clock-specific. It is followed in
the text by the spread across cancer types and the lung adenocarcinoma exception (user, 2026-11-30: do not compress the
cancer types).

Version 1 (same day) differed in three places: "differ in how strongly" (no "mainly"), "1–1.5 h", and "cancer cells
keep coordinated clock genes but not that time".

### Highlights (85 characters or fewer)

1. Untimed human tissue reveals each organ's circadian time and volume
2. Organ clocks differ mainly in how strongly the body drives them, not in their noise
3. Disease mostly changes clock volume, not time; psoriatic lesions run late
4. Tumour stroma keeps the patient's circadian time; cancer cells do not

Graphical abstract: the clock plane (angle = time, radius = volume); organs at one angle and different radii;
intensive care and tumour stroma as inward arrows; psoriasis and brain death as turns; cancer cells on their own circle.

### Changes from the agreed version, with sources

- **Removed: "proliferating tumours quieten".** A304r does not replicate in CPTAC (H304r.1 FAIL, power 0.97); A424 is not
  clock-specific per tumour (cancer synthesis §0).
- **Tumours.** The patient's time rests on A387: tumour fibroblasts coupled to the patient's normal stroma (core c 0.40,
  beyond matched genes), in phase (-0.07 h, -0.77 to 0.63), at 0.69 of its loudness; pooled over cohorts. Within
  tumours the stroma shares one clock state across cancer types (A427 P2, pooled z 3.00, 2.16-3.84; individually 10 of
  14 cancers on 14 genes, 2 of 14 on the core loop): "across cancer types", not "in every cancer type". Cancer cells keep
  clock-consistent covariation (A441 H441.1, C 0.432 against 0.806 in fibroblasts) but not the patient's time (A427 P3,
  0.34, I^2 0: a bound); lung adenocarcinoma is an exploratory exception (subgroup chosen after A401), text only.
  **Added 2026-11-30 (A447).** The tumour chapter opens with the transition from the healthy organ: tumours keep the
  healthy family order of timekeeping (median coupling to the host, healthy A442 vs tumour A447: stromal-vascular 0.69
  vs 0.57-0.62, myeloid 0.33 vs 0.33, lymphocytes 0.10 vs 0.02-0.13) and only the parenchyma falls (0.54 vs cancer cells
  0.16); in the same 43 patients adjacent epithelium coherence 0.754 -> cancer cells 0.311, fibroblasts 0.840 -> 0.757
  (H447.3, descriptive). Descriptive until compared at a common host spread. The text does not compress the cancer
  types: cancer-cell coherence beyond companions in 8 of 16 cancers (C 0.02-0.81), coupling 0.00-0.39, and in lung
  adenocarcinoma the cancer cells track the tumour's host time (A423 c 0.56, A447 C 0.73; exploratory subgroup).
- **Oscillator sentence (plan §13, user 2026-11-28).** Timed baboon: clock b_t 0.226, below all 109 rhythmic-output
  companion sets (median 0.729; A395 / A407); within organs, intensive care: kappa -0.054 (-0.141 to 0.245; A412).
  "Mainly": both hold on 14 genes; on the core loop the slopes are intermediate (b_t 0.30-0.46, kappa 0.24) and not
  decided (no gene-drop null registered). Deliberately not under "four mammals": mouse is intermediate (A397, A425).
  The model frame was written after the slopes were seen (exploratory); its three tests are registered and blind.
- **"Clock-carrying cells"**, because lymphocytes carry no readable clock (A281, A287, A321).
- **Psoriasis: "about 1 h" (core loop).** A183's blind cohort: -1.45 h on 14 genes, -1.00 h on the core loop (at the
  line); the paired 14-minus-core difference -0.45 h (-1.14 to -0.06) excludes 0 in that cohort. Pooled series (A347):
  -1.51 / -0.96 h, q < 0.001 against matched genes, 9 of 9 series negative on the core loop; the nine series include
  the discovery set, and the A308 rule was chosen after A183's miss. **Held out (A451, 2026-11-30, blind on the core
  loop):** six series never used for discovery, -0.907 h, p 0.002, q matched 0.005, 5 of 6 series negative (H451.1
  PASS); 14 minus core -0.02 h (-0.57 to +0.77), so A183's trio share is not reproduced. "About 1 h" now stands on
  discovery, held-out and blind series. "Replicated" (A183), "already in pre-mRNA" (A345) and "more than atopic lesions" (A347 H347.3) move to the text.
- **Brain death** leaves the closing position (Q41) and joins the "time moves" sentence: organs keep a shared clock
  (A317 H317.2 FAIL) in a changed arrangement (H317.1 PASS, D_rho 0.621 beyond all companions), at the volume of
  equally ventilated donors with a living brain (A315; A335 equivalence). It holds on the core loop (A336 part 4), after
  ischaemic-time and RIN adjustment (A318), without any single tissue (A317 note) and is not the axial factor (A377).
  With intensive care (volume lower, order recognisable) it forms a dissociation of order and volume. The text keeps:
  post hoc origin (A132b), alias with procurement and donor management (A136 not decidable), covariates regressed not
  balanced, no organ-level arrows (A332 D2, A335).
- **Before birth.** "A clock-like organisation" of the adrenal: blind replication (A328 part a: C 0.592 on 14 genes,
  0.803 on the core loop, beyond both companion families), not one slow factor (A340), not composition (A438); all three
  registered and blind. Not claimed: "hourly pulses excluded". The registered tests leave a fast input open (A338's
  calibration gives no lower bound on the timescale; A339 H339.1-2 FAIL, "a fast component is not excluded"). The lead
  bound read with a 1 h mRNA lifetime disfavours hourly pulses, but that lifetime was registered after the leads were
  seen (A339: "seen 2026-11-22, post hoc"): exploratory, Discussion at most. Liver is not robust to the broader
  composition models (A438): lung, not liver, carries the "signal layer" wording. Q43 still open.
- **Ageing in the Summary** states the CHIRAL correction: clock amplitude old / young 1.038 (0.995-1.083) once death
  type is matched, and no fall pooled either (A373); outputs 1.030 (A373 part 3). CHIRAL's rhythmic-gene count
  difference shrinks by about 70 % under death-type matching, a registered test that failed narrowly (archive A101b:
  +0.50, -0.01 to 0.85); "WP0 item 5, unregistered" in the plan is wrong. RIN is matched in none of these designs
  (ledger gap 1). PI decision.
- **Moved to the text:** baboon-sheep ranking (A384), atopic lesions (A347), chronic lesions (A254), lung
  adenocarcinoma, the intensive-care order limit (A349; the text must state it wherever intensive care is "on time").
- **Volume range.** Organ gains span about threefold across the 25 peripheral tissues without whole blood and testis,
  ninefold with them (plan §10, derived from the A104 table): write "threefold" for solid tissues.

## Version 4 (2026-12-17; user: "modify the abstract", after noting that the paper reports departures, not only stability; not agreed with the PI)

### Summary (150 words)

> Misalignment between organ clocks may contribute to disease but has never been measured within the same people. Reading each tissue against the person's other tissues needs no sampling times. Across [N] donors, organs and their clock-carrying cells share one ordered body time but express it at different volumes. In four mammals, louder organs follow it more closely. Organs act as damped oscillators differing mainly in drive strength. Disease mostly changes volume, not time: intensive care and tumour stroma lower it, whereas diabetes and ageing, predicted from mice to desynchronise organs, change neither detectably. Time itself moves in three states. Psoriatic lesions run about 1 h behind uninvolved skin. Tumour stroma keeps the patient's time; cancer cells keep their own clock, read by their output genes and only loosely set by it. Brain-dead donors' organs share a clock in a new order. Before birth, the adrenal already carries a clock-like organisation.

### Highlights (85 characters or fewer)

1. Untimed human tissue reveals each organ's circadian time and volume
2. Organ clocks differ mainly in how strongly the body drives them, not in their noise
3. Disease changes clock volume; psoriasis, cancer cells and brain death move time
4. Tumour stroma keeps the patient's time; cancer cells keep a clock of their own

### Changes from version 3, with sources

- **Framing.** A stable reference with departures: "one ordered body time" and the sentence "Time itself moves in three
  states" replace the closing list, so that the Summary does not read as a null paper.
- **Cancer cells** (cancer synthesis §10):
  - Old wording: "cancer cells' coordinated clock genes do not [keep the patient's time]".
  - New wording: "keep their own clock, read by their output genes and only loosely set by it".
  - Clock-consistent covariation: A441 (C 0.432).
  - Outputs follow the cancer cells' own state with the healthy phase relation: A488 H488.1. They also carry the
    patient's time (H488.2), hence "loosely", not "not at all".
  - The cell-of-origin outputs follow it beyond the patient's time: A491 H491.1 (narrow pass).
  - Bound on coupling to the patient's time: A427 P3 (0.34).
  - That the clock ticks is indirect, and A499 is not decided. Do not write "free-running", "covering the full cycle"
    or "detached at every phase".
  - Lung adenocarcinoma stays the text exception.
- **Tumour stroma.** Rests on A387 as before. The timed breast bulk (A200: tumour alone 0.517, normal 0.528 against
  the surgery hour) goes into the text as timed support for the tumour bulk. It does not resolve the cancer cells.
- **Psoriatic output genes stay out of the Summary.** The registered reading (A487 deviation 2) is "partial": the
  high-amplitude epidermal genes keep body time or beyond. Clock-target genes follow the lesion clock only in a post
  hoc analysis (A487 E6, label E). Text only, with the label.
- **Oscillator sentence shortened** ("differing mainly in drive strength"). "Not in their own noise" was dropped for
  length and can be restored in place of the fetal sentence. Still not claimed for four mammals (mouse intermediate,
  A397 / A425).
- Unchanged from version 3: diabetes and ageing (A164 / A306 / A231 / A373; A450 obesity caveat), psoriasis "about
  1 h" (A183 / A347 / A451), brain death "a new order" (A317), fetal adrenal (A328 / A340 / A438), and
  "clock-carrying cells" (lymphocytes carry no readable clock).
