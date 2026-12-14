# Independent review of PAPER_PLAN_2026-11-19

Reviewer: an agent that did not write the plan (2026-11-19), per `prompts/plan_review_2026-11-19.md`. Read: the nine
sources of the prompt, about 40 cited results entries and 15 output CSVs. "Derived" marks arithmetic on those CSVs. No
analysis was run; no other project file was written.

**Revision (same day, after the user's comments).** Two points of the first version are withdrawn.
1. The time axis is internal organisation by design. Alignment to the external day is out of scope (plan section 7), so
   "body-wide time shifts are invisible" is not a flaw.
2. The host-spread rule does not apply to around-the-clock data. GTEx deaths span the day: fast deaths 140 by day and
   104 by night (`A317_braindeath_confirm/output/a325_hour.csv`), a death-hour concentration of about 0.1 (derived), so
   1 - R^2 is about 0.99. The ventilated groups' internal time is decoupled from the hour (A314).

Sections 1, 2, 4, 6, 7 and 8 are revised accordingly.

**Addendum (2026-11-20).** Section 9 reads A335, the lead agent's run of the checks asked for here. It settles Q41
(Article), withdraws the night-shift masking point (section 2, claim 4 b) and changes the frame in one place: person
loudness is not shown to be a clock property.

## 1. Verdict

1. **Not Cell-ready in substance yet, but closer than the first version said.** The discipline is rare: registration, two companion families, 75 reported FAILs.
   Four human results are strong: the within-person rotation with elapsed hours (A252, A256), cell-class participation
   (A272-A288, A321), the powered disease nulls (A164, A233, A235, A306) and the COFE correction (A265, A267).
2. **The headline outruns the evidence, by less than first stated.** Internal organisation kept through intensive
   care, lesions, tumours and chronic disease holds on around-the-clock GTEx and on paired designs. Not yet shown:
   - that the map's arrows are clock, not signal leaking into PER1, PER2 and NR1D1 (A329);
   - what lost loudness is at the cell level (A334);
   - the person and organ factors;
   - the development reading.
3. **Change 1:** rerun every arrow of the map on the 11-gene core loop: night shift (per subject), psoriasis,
   brain-death organs, person loudness. Hours of work, data on disk.
4. **Change 2:** reword the headline from a law to a pattern at tissue resolution. Draw overall (person) loudness apart
   from the internal organisation (relative loudness, relative time).
5. **Change 3:** correct the development reading ("liver first", "brain none", unpowered organ contrasts), and keep it
   in the Supplement unless S1 is scored blind with a timed control. The route follows from change 1 (section 7).

## 2. Claims (PAPER_PLAN section 4)

| claim | evidence (blind / powered / specific) | strength | problem | fix |
|---|---|---|---|---|
| 1. One time, many volumes | **time:** A273, A279 (mouse calibrations, not blind); A293 H293.3 FAIL; A295 H295.2 PASS. **loudness:** A293 H293.4 PASS; A312 PASS (no companion possible); A331 PASS (blind, powered; beyond matched, not responsive); A323 FAIL; A330 not decidable; A310 FAIL | moderate (class gains, phase bound); weak (person, organ); the factorisation is untested | (a) "No conserved class order" reads a 6-atlas sign test as absence; the pooled endothelium-fibroblast offset is +0.46 h (90 % 0.09-0.90), mouse sign. (b) "Composition moves loudness": the registered test failed (H295.1); only the stromal-vascular effect is seen, descriptively. (c) The 9.2-fold range is set by whole blood (S 0.121) and testis (0.288); the other 25 tissues span 3.1-fold (derived). (d) A310 is inadequate; A312's PASS is a person x organ interaction | "classes within about 1.5 h; pooled endothelial lead 0.46 h"; "composition: time within +-0.13 h per SD; loudness descriptive"; quote 9.2 and 3.1; "approximately separable" |
| 2. Coupling measures loudness | A291, A294b PASS (not blind); A311, A313 FAIL (powered); A329 (blind, core loop) | solid measurement; c = S / (S + 2 psi) is algebra | 2 psi spans 0.90-4.14 (4.6-fold) against 85-fold for S, Spearman 0.34 (derived); the A294b slope 0.22 excludes 0. "Isotropic": matched sets read radial (-0.21), the clock at their 90th percentile. The clock-specific excess sits mostly on PER1, PER2, NR1D1 (2.64 -> 1.28, A329). Attenuation by noise is textbook | "varies 4.6-fold against 85-fold"; "not phase-dominated"; an empirical warning, citing A329 |
| 3. Perturbations move loudness, rarely time | ICU: A293 H293.2 (not blind), A315 descriptive. Brain death: A317, A318 (re-tests of post hoc A132b); A315 H315.1 FAIL. Tumours: A304. Lesions: A254 (powered for time; loudness at the line). Psoriasis: A183 (blind, not clock-specific), A308. Chronic disease: A164, A233, A235, A306 (powered, matched) | strong for the nulls, the lesion time bound and the ICU contrast; the headline waits on the core-loop reruns | (a) The time axis is internal, but the loudness axis also carries the person's overall loudness (ICU: every organ quieter), which has no internal-time counterpart: show relative loudness beside relative time. (b) ICU loudness stands (around the clock; Q* +0.404 above every matched set); covariate balance is not reported (section 4, item 6). (c) "Equal" after brain death reads a failed loss test (raw 90 % -0.30 to +0.01) with no equivalence bound. (d) Tumour and lesion loudness are the model's "receiver changed": given claim 1, "keep time" is not independent. Purity halves the tumour loss (Q_G -0.266); tumour "time" is pairing (A138), blind to a constant offset (+0.60 h, descriptive). (e) Psoriasis is clock-specific only under the A308 rule, adopted after A183's rule failed; the eczema difference rides on NR1D1. (f) "Desynchrony is mostly loudness" is undecidable (A334) | overall vs relative loudness in the map; report covariate balance; equivalence bounds; core-loop reruns; a tumour-normal offset; reword |
| 4. Slow clock behind a fast signal layer | A252 (blind), A256 (partly blind) PASS; A270 (not blind; H270.2 FAIL); A257, A261 (not blind; 11 men; two clock times) | strong that the clock is readable through surgery and dying; weak that it is slow | (a) A270's waveform was fitted on GTEx time of death (METHOD section 1); companions are read on the clock's acrophases. (b) A257's biopsies invert the behavioural state (A261 masking limit): an unshifted clock plus an inverted signal component shortens the chord, as do per-subject shifts of -1.39 to +6.57 h. (c) The frame's inertia predicts no rearrangement in the 1-3 days after brain death without a new drive | A257 on the core loop and per subject; A270 with a held-out-donor waveform; no human time constant claimed |
| 5. Clock built around birth | A242 (blind) PASS; A243, A244 (partly blind); A264, A266, A269, A307, A309 (not blind); A237-A240 (registered negatives, bounds); D4 (descriptive) | suggestive; not blind; no sampling times | (a) Positives are 0.5-0.75 of adult size, but the negatives exclude only >= 0.75 (A240; A242 "not shown that the adrenal starts first"); only heart is powered at 0.5 (A243). (b) "Liver first" is contradicted: liver:early C 0.169 fails, lung:early 0.679 passes (A243); the liver is mostly haematopoietic and pooled. (c) Brain is not uniformly negative: hindbrain and forebrain < 12 wpc C 0.578 and 0.465 (p 0.016, 0.028; D4); postnatal forebrain, birth-12 y, C 0.044. (d) Collection differs before and after birth (terminations vs post mortem; Kang prenatal C -0.50 with RIN). (e) Procedures act on PER1, PER2, NR1D1 (mifepristone blocks the glucocorticoid receptor; procedural ACTH; to verify per cohort) | drop "liver first" and "brain none"; only powered contrasts; record termination method; S1 with a control, else Supplement |
| 6. Corrections | COFE: A265, A267. Prognosis: A191-A194, A220 (blind, powered). CHIRAL age: archive, "not re-verified" (`literature_positioning.md` section 4). T2D: A164 (matched), A306 | strong (COFE, prognosis); weak (CHIRAL, T2D framing) | Correcting the lab's own Science paper from an archive reanalysis invites the question. Timed in vivo obese/T2D data exist (Stenvers 2019 Diabetologia; to verify) | rescore CHIRAL age with companions and death-type matching (data on disk); cite timed in vivo work |

**Human firsts.** "Order held without meals": ICU feeding is unrecorded (often continuous). Maintenance by the brain is
not separated from inertia over a short stay; the D3 remainder separates them.

## 3. Number checks

| plan number | source | found | verdict |
|---|---|---|---|
| departure 2.6 x matched | `A294_floor/output/tests.csv` | 0.9695 (x 2.64); 10/27 above q95 | match |
| organ gains 9.2-fold | `results/figure_2/output/backbone/a104_gtex_tissues.csv` | S 0.121-10.33, sqrt 9.24 | match (source is A104, not A294b) |
| A323 1.29 vs 2.89 | `A323_gain_decomposition/output/tests.csv` | 1.289, 2.889 | match |
| elasticities 0.83-1.77 | `A312_elasticity/output/tissues.csv` | 0.829, 1.771 | match |
| A331 leverage 0.177 | `P1_person_loudness/output/tests.csv` | 0.1770; q95 0.117 / 0.179 | match |
| ICU order rho 0.690 | `A293_organisation_levels/output/part1/groups.csv` | 0.6896 | match |
| ICU log variance ratio 0.404 | `A315_braindeath_gain/output/descriptive.csv` | Q* 0.4038, fast over ventilated | match; sign should be -0.404 |
| brain death D_rho 0.621 | `A317_braindeath_confirm/output/tests.csv` | 0.6209 | match |
| brain death ratio 1.05 | `A315_braindeath_gain/output/tests.csv` | 1.047 | match |
| arrows; "others within 1 h"; loudness 0.92-1.13 | `A317_braindeath_confirm/output/d2_per_organ.csv` | lung -1.58, artery +1.09, nerve +0.99; **whole blood -1.22** (-3.73 to +0.78) | **mismatch** |
| muscle 2.68 h, 0.233, 0.31 | `A257_nightshift_muscle/output/score_tests.csv` | 2.677, 0.2335 (/ cos 40.2 deg = 0.305) | match |
| program 11.65 h, 0.854 | `A261_nightshift_programs/output/tests.csv` | 11.647, 0.854 | match |
| tumour gain 0.63 | `A304_cancer_gain_departure/output/score/tests.csv` | Q_G -0.4625 | match |
| lesions +0.01 h, 0.69, 0.66 | `A254_paired_lesions/output/score_pooled.csv` | 0.014, 0.686, r -0.417 (q05 -0.404) | match |
| mouse shifts and ratios | `A322_conflicting_drives/output/{ratios,xin/ratios}.csv` | as quoted; VAT 23.52 h = -0.48 h | match |
| brain C 0.047, 0.735, 0.663 | `A239_fetal_brain/output/l1.csv` | 0.0471, 0.7351, 0.6625 | match (0.662) |
| D4 prenatal brain | `two_axis_map/output/d4_development.csv` | Kang row ">= 12 wpc", n 19, C -0.234 | **mismatch** (A332 says "13-22 pcw", "reproduces A239") |
| Delta values, section 3 | recomputed from the entries | 0.79 (77 %), 0.37, 0.18, 0.19, 1.71 (3 %), 0.61 (68 %), 0.89 | match |
| bits 0.10-2.77 | `a104_gtex_tissues.csv` | c 0.0669-0.8526 | match |
| core loop excluded at 0.75 and 0.5 | A266, A269 entries | 0.995; 0.840 | match |

Also: the ventilation decline in the section 3 ICU row was measured in brain-dead donors; section 2.1 and Figure 4e
treat N2 as pending, but A329 is scored.

## 4. Alternative explanations and statistical issues (ranked)

1. **Signal leakage.** The model's x = Z + lambda S has lambda large for PER1, PER2, NR1D1 (A329). Conflict,
   inflammation, donor management or a shared biopsy state (A331) can move lambda S with Z fixed. A136 kept the
   brain-death difference without PER1 and PER2 (0.458): cite it, and rescore A257, A183 / A308, D2, A331, A315 that
   way.
2. **Averaging.** Between-subject (A257), between-animal (mouse ZT designs) and between-cell dispersion (A334) all read
   as lost loudness.
3. **Procurement and donor management.** H318.2 gradient, the frame's inertia, A327 at MDE 1.0. State the interval
   from ventilation to procurement.
4. **Composition.** Purity (tumours), infiltrate (lesions), haematopoiesis (fetal liver). In skin the dermis runs 1.6-2 h
   behind the epidermis (A251), so epidermal expansion predicts an advance, the opposite of the psoriatic delay: say
   so, it helps.
5. **Overall against relative loudness (presentation).** The time axis is internal organisation by design. The loudness
   axis also counts the person's overall level, a uniform change with no counterpart on the time axis. Set the organ
   gain pattern beside the organ phase pattern. If the ICU gain pattern holds, ICU reads "organisation kept on both
   axes, overall loudness lower", which sharpens the message.
6. **Covariates in the A315 contrasts.** Ischaemia and RNA quality differ: organ donors 258 min and RIN 7.6, ventilated
   post mortem 561 min and RIN 7.2 (A318), fast deaths 844-1039 min (A325). Age is not reported. The matched-gene
   ratio absorbs what acts on all genes alike; report the balance, and match on age if it differs (CLAUDE.md covariate
   rule).
7. **Donor-level technical scale.** A312 has no possible companion; A331 is one biopsy on one array.
8. **Rescue and selection.** A308 replaced A183's failed rule; the A318 same-pairs restriction selects organ donors
   with post-mortem-range ischaemia.

**Statistics flags.** Failed tests read as findings: H293.3, H315.1, H295.1. H270.2 is registered, but its companion
design favours the clock. Covariate balance not reported: A315. Multiplicity: D2 has 3 of 12 unadjusted 90 % intervals
excluding 0, against 1.2 expected by chance (derived). Host spread is not an issue for the GTEx contrasts (revision
note).

**Coherence.** The evidence carries class time-sharing within about 1.5 h, conserved relative gains, the order kept in
deaths not aligned to the day, and the nulls. The frame is weakest where it generalises: "desynchrony is loudness"
(undecidable), "factorises" (untested) and "time set per organ by its drives" (in human only order kept; weights are
mouse). A simpler frame the data carry: *"At tissue and cell-class resolution, human clocks stay locked to the
person's internal time, within 1-3 h (A259), through surgery, dying, intensive care and chronic disease. Clock signal
varies with cell class, person, condition and composition; its cell-level cause is not decidable with public data."*

**Biology.** The plan never says what peripheral clocks are for. Its question (section 1) and the MODEL "memory of
time" imply that daily programs do not need them while signals are present. Knockouts disagree:
- muscle Bmal1 KO loses 487 of 684 cycling genes with the SCN and feeding intact (Dyar 2014);
- liver, beta-cell and adipocyte knockouts cause local defects (Lamia 2008, Marcheva 2010, Paschos 2012; to verify);
- hepatic BMAL1 gates 442 of 666 feeding-gained rhythms (Greco 2021);
- a lone liver or epidermal clock drives about 10 % of rhythms and loses clock-gene rhythms in DD (Koronowski 2019,
  Welz 2019): slow, not autonomous.

State gating of systemic signals as the function, plus carrying phase through short disruptions. A257 and A261 (two
time points) cannot separate gating from driving.

## 5. Novelty and literature

**New:**
- cell-class participation across human organs, with the lymphocyte bound;
- conserved relative class gains;
- untimed within-person rotation with elapsed hours;
- order kept in ventilated living-brain donors;
- the first multi-organ brain-death arrangement (single-organ precedent: McTiernan 2021);
- powered human nulls between organs;
- the COFE correction;
- fetal signal covariation at organ resolution.

**Known (credit):**
- three layers: Kornmann 2007, Greenwell 2019, Koronowski 2019, Weger 2021, Greco 2021;
- conflict costs amplitude: Manella 2021; Wefers 2018 on the same arrays ("blunted for PER and CRY");
- maternal drive first: Ohta 2008, Torres-Farfan 2006 and 2011, Dolatshad 2010, Umemura 2017, Sladek 2025, Nikhil
  2026;
- persistence after SCN loss: Yoo 2004, Tahara 2012, Husse 2014, Izumo 2014;
- dephasing as damping: Welsh 2004, Nagoshi 2004;
- multi-tissue human offsets and amplitudes: Talamanca 2023 (own lab), Ruben 2018, Wucher 2023 (to verify).

**A reviewer will call already shown:**
- "coupling reads amplitude": Spearman's attenuation;
- "outputs follow behaviour": Wefers 2018, same data;
- "the clock appears after birth": infant cortisol, melatonin and temperature rhythms (to verify).

**Not searched** (PubMed blocked twice; cards mostly from abstracts): clock genes in critical illness; timed in vivo
T2D tissue (Stenvers 2019); TNF suppressing clock genes (Cavadini 2007 PNAS); ischaemia in GTEx (Ferreira 2018 Nat
Commun); infant rhythm emergence. All to verify; they bear on claims 3, 5 and 6.

## 6. Figures

- **Fig 1.** Keep (b) and (c), the strongest human evidence. Move (d) to the perturbation figure after its core-loop
  rerun. Give A123b a main panel: the method is the enabler. Keep "companions separate the layers" out of the schematic.
- **Fig 2.** Sound. Present (c) (Bmal1 KO sharing clock genes without a clock) as why companions are needed.
- **Fig 3.** Supplement unless S1 is scored. If kept: drop "liver first", draw the A240 floor beside the positives, and
  treat (e) as a prediction.
- **Fig 4.** Seven panels, two "open": split into time (a-c) and loudness (d-f), and move (e) and (g) to the Supplement.
  (a) needs the human pooled class offset.
- **Figs 5 and 6.** Merge them. Draw overall loudness apart from the relative pattern, and keep paired apart from group
  designs and timed apart from untimed ones, so readers do not compare arrows that cannot be compared. Brain death: one panel, alias stated. The chronic-disease nulls
  lead. Label psoriasis "rule revised after A183".
- **Fig 7.** Graphical abstract; the tested-parts table goes to the Supplement.

That gives five main figures (six with development).

## 7. Route

**Q41: decide after the core-loop reruns (change 1), not before.** The first version recommended the Resource partly
for the two withdrawn reasons.
- Brain death cannot be the climax (agreed).
- **If the reruns keep the night-shift damping and the psoriatic shift: the Article.** "Internal organisation is kept,
  loudness varies" then stands on around-the-clock GTEx, paired lesions and tumours, cell classes and the powered
  nulls. Brain death and development enter as open questions. A blind test on new data would make it strong, but it is
  not a precondition: procurement biopsies, or the in-house jet lag with weights registered first.
- **If they fail: the Resource.** It needs clocksync released (API, tests, tutorials), the registered dataset sweep
  with denominators and GTEx aggregate tables, with the biology as findings. Realistic transfer: Cell Genomics.

**Q42.**
- **(a) S1 control: yes,** if S1 stays in a main figure; without it a "running loop" call is uninterpretable. First try
  a public timed set with processed spliced / unspliced counts; FASTQ mapping only by PI exception.
- **(b) N1 power: yes** (cheap, on disk). Decide now that it goes to the Supplement unless power is >= 0.8; its
  confounds are the central drive, unrecorded feeding and steroids.
- **(c) D3 remainder: yes, more than the PI note says.** It is the one within-group test of maintenance against
  inertia. Cut the tertiles within hour-of-death strata, as A325 did (ischaemia depends on the hour).
- **(d) Mechanism:** keep "quieter", no new search, and take "desynchrony is mostly loudness" out of title and abstract.

## 8. Questions a Cell reviewer would ask

1. In intensive care, does the organ gain pattern hold while overall loudness falls? Which perturbation changes the
   internal loudness organisation rather than its overall level?
2. Are age, RNA quality and ischaemic time balanced in the ICU and brain-death loudness contrasts? Why accept "equal"
   after brain death without an equivalence bound?
3. Do the night-shift loss, the psoriatic shift and the brain-death arrows hold without PER1, PER2 and NR1D1 (A329)?
4. With inertia of days, how do organs rearrange between brain death and procurement without a new drive? What is that
   interval in GTEx?
5. The fetal negatives exclude only >= 0.75 of adult size; the positives are 0.5-0.75. Which contrast besides heart is
   powered? Was the termination method recorded?
6. Living person loudness is not beyond the responsive genes (A331). By your own separation of the layers, why is it a
   clock property?
7. How much of the 9.2-fold organ range remains without blood and testis? Which tissue-specific post-mortem
   attenuation has been excluded?
8. What are peripheral clocks for, given that tissue knockouts lose local rhythms and physiology with the SCN and
   feeding intact?
9. Of 219 amendments, how were those in the paper chosen, and what share of the cited evidence is blind?
10. The A308 rule was adopted after the registered rule put the psoriatic delay at the 5.5th percentile. What
    pre-specified evidence shows a time shift rather than a local signal acting on NR1D1?

## 9. Addendum (2026-11-20): A335

A335 (registered `c0f714a`, scored `1917bdb`) ran the checks asked for above. Read: its registration, its results
entry, the 14 output CSVs in `exploratory/A335_review_batch/output/` and the scripts of parts 1a and 4. No analysis
was run; "derived" marks arithmetic on those CSVs.

**Conduct.** Registered at 19:51; every output was written between 19:52 and 20:02. The 14-gene originals reproduce
exactly (`repro_14gene.csv`). Every number in the entry matches its CSV, except the fast-death ischaemia SMD before
matching: -1.09 (`balance.csv`), written -1.10.

**Route.** The condition of section 7 is met, so Q41 is the Article. Its spine:
- ICU loudness lost with the order kept;
- cell-class participation;
- the within-person rotation;
- night shift (core loop shifted about 4 h, about half the amplitude kept);
- the powered nulls and the COFE correction.

Psoriasis and brain death are supporting panels. Person loudness leaves the frame as a clock factor unless its GTEx
core-loop test passes. Development goes to the Supplement unless S1 is scored. Section 8 questions 2, 3 and 6 are
answered; 10 is sharpened (item 6 below).

**Stronger than this review assumed.**
1. **Night shift (part 1a).**
   - On the core loop the shift is 4.06 h (90 % 2.57-5.68). All 11 subjects shift the same way (+0.66 to +9.30 h),
     and in all 11 the amplitude ratio is below 1 (`a335_1a_per_subject.csv`).
   - Without PER1, PER2 and NR1D1 the shift grows (2.68 -> 4.06 h), so these genes moved less than the core loop.
     That is the opposite of the masking account in section 2, claim 4 (b), which is withdrawn.
   - With A261 (programs 11.65 h), the same arrays show three speeds: programs, core loop, signal-inducible genes.
     A drive that had not yet moved would explain the slowest, for example the adrenal glucocorticoid rhythm (PER1
     and PER2 are glucocorticoid-inducible). Whether Wefers 2018 measured cortisol is to verify.
2. **ICU loudness (parts 1d, 2).**
   - Raw clock-plane variance is higher in fast deaths (Q +0.174; core +0.228), while the matched sets go the other
     way (median -0.230; core -0.228; `a315_core.csv`). No noise model, additive or multiplicative, removes it.
   - Matched on age and sex, Q* is +0.389 (core +0.459), above every matched set (`matched.csv`).
   - RIN is balanced (SMD 0.14). Ischaemia cannot be balanced, but the group with the longest ischaemia (fast
     deaths) is the loudest. Section 4, item 6 is resolved for this contrast.
3. **A270 with a held-out waveform (part 4).** R is 0.562 and 0.714 against companion maxima of 0.211 and 0.291
   (`part4_tests.csv`). Section 2, claim 4 (a) is resolved for the clock's waveform; the companion half remains
   (below).

**Read differently.**
4. **Night-shift size.** R = rho_mis / rho_ctl projects the misaligned chord on the expected one, so it contains the
   rotation: a 4.06 h shift alone gives cos 60.9 deg = 0.49. Shift-corrected, R is 0.49 (derived), matching the
   per-subject median |dm| / |dc| of 0.47 (0.34-0.92). Fix: "the misaligned muscle clock keeps about half its
   amplitude", not R 0.24.
5. **Brain-death loudness (H315.1, part 3).**
   - It is equal within +-0.357 in all four intervals (`equivalence.csv`), but only relative to matched genes.
     Raw clock-plane variance is 17 % lower in organ donors (core Q -0.186, 90 % -0.307 to -0.006), as is that of
     the matched sets (median -0.181; `a315_core.csv`).
   - Subtracting the matched median is exact if the post-mortem group's extra non-clock variance scales the clock
     variance. If it adds instead, Q* is biased upward by up to that median. The worst-case lower bounds are then
     -0.32, -0.33, -0.33 and -0.36 (derived), at the margin.
   - RIN (SMD -0.78) and ischaemia (1.26) stay unbalanced after matching (`balance.csv`).
   - Fix: "equal relative to expression-matched genes", and report Q beside Q*.
6. **Psoriasis (part 1b): passes at the line.**
   - A third of the offset leaves with the three genes (-1.45 -> -1.00 h).
   - The core offset ranks at the 5.5th percentile of matched sets, as on 14 genes: the rank that failed A183's
     rule. Against the responsive sets it ranks at the 1st percentile.
   - The q's own 90 % interval runs from 0.0003 to 0.13 (`a335_1b_tests.csv`).
   - Fix: call it "suggestive". Figure 6 "inflamed skin shifts it" (`PAPER_PLAN_2026-11-19.md:221`) becomes "may
     delay it"; line 137 ("-1.45 h, clock-specific") becomes the core value, -1.00 h, q 0.049.
7. **Class time (H293.3, part 3): not blind.**
   - The interval 0.09-0.90 h was in A293 and in section 2 before the +-1 h margin was registered
     (`part3_equivalence.csv`: reproduces_A293 True), yet the A335 header calls every equivalence statistic blind.
   - The interval excludes 0.
   - Fix: label it not blind, and write "classes share time within 1 h, with a small endothelial offset of the
     mouse sign (0.46 h)".

**Changes the frame: person loudness.**
- Living person loudness (A331) falls on the core loop: leverage 0.107 against matched q95 0.130
  (`a335_1c_tests.csv`).
- In GTEx the person factor rests on A312, which has no companion and no core-loop run. It is therefore not shown to
  be a clock property anywhere, and claim 1's factorisation loses a leg.
- Either run the A331 leverage on GTEx multi-tissue donors, on the core loop with both companion families (data on
  disk), or restate: "organ and cell class set the clock's loudness; between persons, loudness varies through PER1,
  PER2 and NR1D1, as the departure does (A329; cause open)".
- The restatement is preferred: person-level states acting on the signal layer is what the model's two layers
  predict.

**Still descriptive or open.**
- **D2 (part 1e).** 3 of 12 core intervals exclude 0 (artery, nerve, lower-leg skin), against 1.2 expected by
  chance. The third organ is not the 14-gene one (lung). Heart moves from +0.32 to -1.12 h (organ vectors r 0.81,
  derived; `d2_core.csv`). Keep the arrows descriptive and state the count. The brain-death order statistic (A317
  D_rho) has no core-loop run; A136 gives 0.458 without PER1 and PER2.
- **A270 companions.** They are read with the clock's waveform moved onto their genes
  (`pseudo_waveforms(..., A.WF, ...)` in `a335_4_a270_crossfit.py`), not with their own waveform fitted on the other
  half. "Beyond responsive genes" stays tilted toward the clock; "the clock reads time of death" is unaffected.
- **D3 (part 5).** Not estimable as registered. Maintenance by the brain against inertia stays open, so no sentence
  should claim maintenance (section 2, "Human firsts").
- **Part 1a swap test.** `p_ctl_minus_mis` is 0.0 (`a335_1a_nightshift.csv`), but an exact swap test counts the
  unswapped labelling, so p is at least 1/2048. The observed value and the null are summed in a different order
  (a floating-point tie). The entry's "<= 1/2048" is right in substance. Fix: compare with a tolerance.

**Not addressed by A335.**
- Change 2: the headline as a pattern; overall loudness drawn apart from relative loudness and time.
- Change 3, development: Figure 3 still reads "medulla, heart, kidney and brain none"
  (`PAPER_PLAN_2026-11-19.md:218`), against D4's hindbrain and forebrain before 12 wpc (C 0.578, 0.465).
- The CHIRAL age rescore (claim 6) and the interval from ventilation to procurement (question 4).
