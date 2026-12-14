# Prompt for a lead agent: toward one Cell paper, brain-death checks first (written 2026-11-19)

You continue the paper of the sccc project (method `clocksync`; see `CLAUDE.md`). The user keeps one Cell paper, method
and biology together (decision of 2026-11-19, memory `one-cell-paper`). Two reviews of the same day agree that the paper
is not yet a Cell paper: its most novel claim, that brain death rearranges the order of the organ clocks (A317, A318),
rests on one cohort, was found post hoc, and is aliased with how organ donors are sampled (at procurement, against post
mortem for every other group). Your job: settle that claim as far as public data allow, close the lymphocyte
detectability question, and prepare the decision the user and the PI must take: a Cell Article (brain death as the
climax) or a Cell Resource (method, specificity standard and an atlas of clinical datasets). A negative that removes the
claim is a result: do not tune a design to keep it.

## Read first
1. `CLAUDE.md` and `MEMORY.md`; all entries apply, in particular `one-cell-paper`, `brain-death-framing`,
   `hospital-hours-edge` and `check-done-before-proposing`.
2. `paper/docs/REVIEW_2026-11-19.md`, all of it: section 2.1 (collection mode), 2.5 (text corrections), 5 (checks B1-B4,
   L1, G1) and 7 (refinements agreed with the agent working on the paper). This prompt supersedes its sections 4 and 5
   where they differ: no split, and the order below.
3. `paper/docs/SYNTHESIS_2026-11-19.md`, `MODEL_federation_2026-11-19.md`, `PAPER_TRIAGE_2026-11-18.md`.
4. RP (`results_preliminary.md`): A293 Part 1, A314, A315, A317, A318, A319 (brain death); A251, A255 (living cohorts);
   A273 (offset convention); A281, A287, A321 (lymphocytes); A322, A324 (feeding weights). The A109 registration (fixed
   confound 1: procurement) and the A132 registration; the A132 scout tables
   `paper/exploratory/A132_brain_death/output/scout_{variables,cohort_hardy}.csv` (aggregates).
5. `git log --oneline -30`, `git status`, `paper/common/jobs.sh`. Another session may work on the same branch: check
   whether it has already made the text corrections or started Task 2 before you do either. Commit your own files only;
   never touch another session's uncommitted files or jobs.

## Task 1. Text corrections (no statistic; skip what is already done)
- The five rows of REVIEW_2026-11-19 section 2.5: the 85-fold figure is the shared variance S (gains differ 9.2-fold);
  the psoriasis comparison was not with skin lesions (A254) and not specific against eczema (A183 H183.2); "does not
  require alignment to the day"; "first on the order between organs" (McTiernan 2021 reported clock-gene changes in
  brain-dead donor hearts); "amplitude kept" relative to equally ventilated donors only.
- Section 7 item 5: A323 reads "composition and conserved class gains do not explain the organ gain range"; "organ
  factor" leaves the results (synthesis paragraph and row 4, MODEL part 2, STATUS_2026-11-18, PI_QUESTIONS Q40).
- Align the gap numbering of SYNTHESIS section 3 and PAPER_TRIAGE (gap 2 is the drift timescale in one and the
  responsive genes in the other); call the drift prediction "MODEL prediction 1".
- Literature (Sonnet subagent; verify every number): card McTiernan et al. 2021 from its full text before the synthesis
  cites it; card the Nature Medicine retraction note of the time-of-day immunochemotherapy trial (2026-06-24) and the
  pooled analysis of eight randomized trials from primary sources, if the paper is to cite them. The retraction was for
  design and data integrity: cite it as fragile clinical evidence, never as a hospital-hours false positive.

## Task 2. Same-pairs decomposition of the ischaemic sensitivity (post hoc, descriptive; the first statistic)
A317's common-ischaemic-range sensitivity gave D_rho 0.239 on 36 pairs against 0.621 on 65
(`A317_braindeath_confirm/output/sensitivity.csv`): it mixes pair sets and donor sets. Before computing, add a dated
post hoc note under A318 in `registered_experiments.md` with the readings below and commit it. Then compute, on the same
36 pairs and the A317 draws: U36 (unrestricted), R36 (restricted; reproduce 0.239) and U36 subsampled per pair to R36's
donor counts (20 draws: the noise-matched reference). Report each group's rho with fast deaths, not only D_rho, and list
the 29 dropped pairs.
- R36 below the 5th percentile of the noise-matched draws: the restriction removes the contrast beyond noise; brain
  death weakens. **Stop and ask the user before Tasks 3 and 4.**
- R36 within the noise-matched range: the restriction does not remove it. If U36 is itself near R36, the fall came from
  the dropped pairs: say which pairs carry the change (input to B3).
- Organ donors' rho rising under the restriction is the H318.2 selection (longer-ischaemia samples kept); post-mortem
  rho falling is mostly noise.

**B4 (no run).** Record it as closed, "not available": in the analysis universe 298 of 300 organ donors are Hardy 0 and
no scouted variable records donation after circulatory death (A132 scout). Check the data dictionary
(`paper/data/Gtex_phenotypes/*GTEx_Subject_Phenotypes.data_dict.xml`) for such a field; if one exists, report its
aggregate count only. GTEx's own "Surgical" cohort has 15 donors, none in the analysis universe: not usable.

## Task 3. Living reference for brain death (precondition, then registration)
Living samples, short ischaemia, brain alive, collected the way organ donors are (A255 loaders): GSE73439 (subcutaneous
and omental fat, 51 women at caesarean or gynaecological surgery), GSE133979 (rectus muscle and subcutaneous fat, 32
patients), MuTHER (subcutaneous fat and skin; check its biopsy site against GTEx's two skin sites). Pairs shared with the
12 A109 tissues: subcutaneous-visceral fat, muscle-subcutaneous fat, subcutaneous fat-skin. No pair matches GTEx's sites
on both sides (GTEx subcutaneous fat is from the leg and its muscle is gastrocnemius; omentum is the one matched tissue).
- **Precondition (aggregate run, before registering):** pair-level offsets (phase of the noise-corrected covariance) of
  these pairs in fast deaths, Hardy 4, ventilated post-mortem donors and organ donors (A317 draws). If organ donors and
  post-mortem donors do not differ on these pairs by more than the site bound below, Task 3 cannot decide: stop it and
  report.
- **Registration:** site bound from A251's same-layer site offsets (largest 1.54 h, interval to 2.04 h); a pair decides
  only if its organ-donor minus post-mortem offset exceeds the bound. Readings: living close to post-mortem with organ
  donors apart, brain death; living close to organ donors, collection mode or surgery acting like procurement
  (anaesthesia, fasting, ventilation); otherwise undecided. One sign convention for GTEx pair phases and clocksync
  offsets (A273's: positive = first compartment earlier), checked on one pair before scoring.

## Task 4. Other brain-death checks (register each; power first)
- **B2, does post-mortem ischaemia shape the reference arrangement?** Split fast deaths (secondarily all post-mortem
  deaths) into ischaemic-time tertiles; compare the top and bottom tertiles' arrangements with each other against random
  disjoint splits of the same sizes. Check, and stratify on, the hour of death: in post-mortem donors ischaemic time
  probably tracks it (night deaths wait for working-hours collection). A stable arrangement argues against collection
  mode.
- **B3, pair classes and perfusion.** D_rho and each group's rho by pair class, with a perfusion split fixed over the 12
  tissues before scoring: possibly reached by the cold flush or cardioplegia (atrial appendage, lung, visceral fat,
  oesophagus mucosa) against not reached (tibial artery, tibial nerve, lower-leg skin, gastrocnemius, leg subcutaneous
  fat, thyroid, suprapubic skin); whole blood apart. The classification comes from standard procurement anatomy and is
  unverified: check it in a procurement reference or ask the user before registering. A perfusion dependence of either
  sign points to collection mode; loss of the central drive predicts none. Note: a cold flush to about 4 C slows
  transcription and preserves the state; the slow post-mortem cooling of the other groups is the likelier source of a
  collection component.
- **B1, the baboon as external referee** (A36 scripts in `paper/results/figure_1/scripts/species/`). Power scout first:
  does the fast-death arrangement agree with the baboon's on the shared tissues at all? If not clearly, B1 is
  uninformative: stop it.

## Task 5. L1: could the human design read a mouse-sized lymphocyte clock? (independent of Tasks 2-4)
From a timed mouse atlas with T cells and fibroblasts of the same tissue (scout the colon chrono-atlas of A273 first;
the 2026 small-intestine immune atlas, bioRxiv 10.64898/2026.01.24.701519, only if its data are public and a stromal
reference exists), estimate the T-cell clock amplitude relative to fibroblasts. Insert it at that ratio into the A281,
A287 and A321 designs (donors, depths, the spread of the fibroblast host; `clocksync.simulate`) and compute the power.
Register before scoring. Power >= 0.8: the human negative is a real difference; below: report "weaker than the
fibroblast clock by at least x".

## Reports and stops
- Report after the git check, after Task 2, after each power stage and each scoring.
- **Stop after Tasks 2-5** and write a PI question: the brain-death evidence in one table (A317, A318, Task 2, Task 3,
  B1-B3) with a verdict on the Article route; a one-page sketch of the Resource route: Figure 1 "what hospital-hours
  tissue can and cannot say", and the sweep of public datasets with at least two compartments per person (inclusion rule
  and denominator registered before any run; a public atlas is outward-facing and holds GTEx aggregates only). Wording
  for that figure: only COFE's tumour uncoupling (A265, A267) and the published prognostic signatures (A191-A194, A220)
  are published claims our checks contradict; A123b is a method failing in one sampling regime; A207 shows disruption
  scores coexisting with tumour-normal pairing; state where the edge is (real hospital-hours data, A123b) and that A145
  found none in simulation.
- Outward-facing, draft only, ask first: requests for multi-organ procurement biopsies of donors after brain death and
  after circulatory death (Swiss transplant centres; the UK QUOD biobank, scope to check); archived multi-organ RNA of rat
  brain-death models with ventilated sham controls (no public dataset found); the in-house jet-lag data (Q29). If the
  jet-lag data become available, register an ordinal predictor before opening them: organs with a higher feeding weight
  b (A322, A324) lag the SCN longer after a light shift, and balanced-weight organs dip most in amplitude (the pure mix of
  drives is rejected and cannot predict). The yamazaki2000resetting card is a mixed not-blind check (fits after delays,
  not the first cycle after an advance).
- Not in scope: new exploratory amendments beyond this list (claim freeze); the dataset sweep and Figure 1 before the
  decision; figures (Phase 8); pushing.

## Rules that bite
- Pre-register: hypothesis, statistic, readings and seeds committed before scoring; staged registrations when the design
  depends on counts; state what has been seen (everything here is NOT BLIND for A132b, A293 Part 1, A314-A318).
  Post hoc checks are labelled as such.
- GTEx time of death and phenotypes: aggregates only, never per-donor rows. Pair-level offsets are aggregates over donors.
- Companions on the same permutations; the matched family is calibrated in bulk (A285); report the responsive family.
- Long runs only through `paper/common/run.sh`, detached, with `watch_jobs.sh` running; budget as in CLAUDE.md. Sonnet
  subagents for clearly defined tasks; verify their numbers against the output files.
- Next free amendment number: A325 (check the end of `registered_experiments.md`). After each scoring: RP entry
  (headline with verdicts, design, power, readouts, reading as registered, limits, code line, `<!-- src: -->`), rows in
  `VERDICT_TABLE.md`, the status file when a claim changes tier; commit with the attribution lines.
