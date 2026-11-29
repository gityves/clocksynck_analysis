# Prompt for the next agent: go through all results and build the paper (written 2026-11-30)

You are the lead agent for turning a near-complete analysis project into a paper. Analyses are essentially closed:
your job is to read every result, decide with the user what the paper claims, and build the paper's skeleton and
draft text from the registered verdicts. You do not run new analyses, register amendments, or regenerate figures.
Where a gap needs new work, you write it down as a proposal for the user.

Start with `CLAUDE.md` (project, rules, statistics conventions) and your memory index (`MEMORY.md`). Both bind you.

## How to work

- **Interactive, in stages.** Stop for the user at the end of each stage below. Do not draft prose for a chapter
  whose claim list the user has not seen. The user prefers one section or figure at a time, discussed and then
  edited (memory: presentation step by step). Never batch-edit figures or slides.
- **Verdicts as registered.** Quote each result with its registered verdict (PASS / FAIL / not decided / descriptive /
  post hoc) and its blind status. Check that verdict against `registered_experiments.md`. Errata and later
  amendments supersede earlier ones: always look for a later entry before quoting an old one (`grep -n "A<id>"` across
  `results_preliminary.md`).
- **Numbers.** Every number you write comes from an output table, never from memory or from another summary. The
  `<!-- src: ... -->` comment under each results entry names the files. Spot-check at least the numbers that go into
  the abstract, the highlights and figure titles against those files.
- **Statistics rules (CLAUDE.md) apply to wording:**
  - a failed gate is uninformative, never "decoupled";
  - coupling is compared only at a common spread;
  - gene drops follow the A336 rule;
  - pair-phase orders need organs hours apart;
  - covariates must be balanced, not regressed.
- **Phase 8 is not yours.** Final figure regeneration, the naming audit, the scorecard, package hardening and
  tutorials start only after PI review. You may propose figure content and layout as text or sketches.
- **Outward-facing actions need the user:** journal choice, emails, data requests and public release. Questions
  that need the PI go to `paper/docs/PI_QUESTIONS.md` (Open section: date, question, what is on hold, evidence),
  and you keep going on independent work.
- **Controlled access.** For GTEx time of death and protected phenotypes, quote aggregates only. Never print or
  commit per-donor rows.
- **Subagents.** Delegate well-defined reading tasks: one chapter's evidence table per agent, with the files and
  amendment ranges named. Verify every number they return against the output files before it enters a doc. Give
  each agent a narrow brief: the chapter, the amendment list, the output format, and "verdicts as registered, numbers
  from src files".
- **Git.** Commit docs with the attribution lines and push `main` after every commit. Another session may be appending
  to the same docs, so grep right before you append.

## What to read

**The story so far**
1. `paper/docs/PAPER_PLAN_2026-11-19.md`: the current plan. §1 message, §2.3 health results by level, §2.4
   development, §3 perturbations and disease, §5 figures, §11 framing after the story audit (mechanism table,
   "mouse-predicted desynchrony is absent"), §12 evidence by level, §13 driven damped oscillator highlight, §14
   fine-type maps decision.
2. `paper/docs/ABSTRACT_DRAFT_2026-11-22.md`: agreed working abstract, framing decisions, wording limits.
3. `paper/docs/STORY_AUDIT_2026-11-23.md`: the last audit of story against results, with ranked additions.
4. `paper/docs/CANCER_SYNTHESIS_2026-11-27.md`, §9 especially: the cancer chapter's claims by category, with status
   and framing sentence (revised 2026-11-29, A436-A446).
5. `paper/docs/METHOD.md`: method, §3b the driven-oscillator model, §7 validation table, §8 what is not identified,
   §9 conventions.
6. `paper/docs/PI_QUESTIONS.md`: open and answered PI decisions that constrain wording (e.g. Q41: brain death is not
   the climax; Q43: fetal wording).
7. `paper/docs/literature_positioning.md` and `paper/docs/literature/*.md`: what is known, so that novelty is claimed
   correctly. CYCLOPS, CHIRAL, TEMPO, BodyTime and TimeSignature exist; CHIRAL, CoPhaser and scRitmo are the lab's
   own.
8. Older ledgers, for history only: `CLAIMS_LEDGER_2026-11-03.md` with its audit and addenda, `VERDICT_TABLE.md`,
   `NOTABLE_RESULTS.md`. They are superseded wherever later results differ.

**The evidence**
- `paper/docs/results_preliminary.md` (about 11,400 lines, A109 onwards). Read the headers first
  (`grep -n "^## " paper/docs/results_preliminary.md`); every header carries the verdict.
- `paper/docs/registered_experiments.md`: hypotheses and readings fixed before scoring.
- `paper/docs/AMENDMENT_INDEX.md` and the archive `/home/maxine/Documents/paychere/scCircadianCancer` for A1-A108c.
- The figure scripts and outputs in `paper/results/figure_*`, plus the presentation notebooks in `paper/presentation/`
  (what already exists as a figure).

## State at hand-off (2026-11-30): the healthy chapter is closed

As summarised with the user. Check each item against its entries before you use it.
0. **Positive controls of the method.**
   - Living tissues share one state; a cell line does not (A251, A255).
   - The state turns with elapsed hours (A252, A256).
   - It reads the hour of death (A270).
   - Untimed offsets match known time: baboon A36; mouse colon and aorta A273 / A279, slopes 1.005 / 1.04; skin
     A251 / A342.
   - The organ map is recovered from working-hours deaths (A123).
1. **Organs keep an order, at very different volumes.**
   - Gains span about ninefold, not composition (A104, A323).
   - Louder organs are more coupled, beyond companions, in four mammals (A383, A394); baboon and sheep rank organs
     alike (A384).
   - Highlight: a driven damped oscillator with a fixed own fluctuation (A395, A407, A412; boundary A415; plan §13).
2. **Person-level body-wide scale.**
   - Shared by all tissues of a death (A312), not the time of death (A336c).
   - Replicates in healthy sheep (A385b-d); mouse descriptive (A406).
   - Not shown in living tissue on the core loop (A331, A335).
3. **Signal layer and clock layer.** Systemic signals (glucocorticoid targets, immediate-early genes) are read by
   every cell; the clock is carried by structural cells (A275, A279, A281-A288).
4. **Cell types.**
   - Within an organ, cell types share one phase, tighter than random genes, in ten organs (A429, A437, A442).
   - Class order of coupling and gain is the same in every organ and matches timed mouse (A442 post hoc, A273).
   - Per-type offsets are below resolution (A437 H437.1; A443: a 1 h single-type shift is detected in 1 % of
     spike-ins).
   - NR3C1 ordering and louder-leads do not replicate (A442 FAIL).
   - Immune RNA share is <= about 2 % in most organs, so composition barely moves bulk readouts (A442 post hoc).
5. **Inertia.**
   - Time is carried through surgery (A252, A256).
   - Glucocorticoids reach PER1 pre-mRNA within hours (A343).
   - Re-alignment takes 1-2 weeks (A201, A257 / A335).
6. **Loss of cues.**
   - Slow deaths keep the fast-death order (A293, A374).
   - Intensive care belongs under loudness: organs quieten, the strongest clocks most (A349, A412). Order is "no
     large disruption" only (A349 detection limits).
   - Brain death rearranges the order but keeps a shared state (A317; descriptive by decision).
7. **Ageing.** Clock and outputs keep amplitude to 70 (A373); CHIRAL's age dampening reflects death type (A101b /
   A102b; A102b is cited in the plan, not in `results_preliminary.md`: find it in the archive).
8. **Development.** The fetal adrenal is clock-like (A328, A340); in fetal liver and lung a signal layer moves in the
   clock's pattern (A243, A269, A307); loudness is built around birth (plan §2.4).
- **Not a clock finding.** The brain's lower coupling is shared by random gene sets (A263, erratum to A142): write
  "brain is less coupled to the body's shared state".

**Other chapters.** Disease: chronic disease and mouse-predicted desynchrony absent (plan §11.2); psoriasis delay (A54,
A183, A308, A345, A347); tumour stroma keeps the patient's time (A387); cancer cells keep a coherent clock of their own
off the patient's time (A441, A445; synthesis §9); "loudness, not time". These have not had the closing pass the
healthy chapter got: check them as carefully.

## Stages and deliverables

**Stage 1. Claims ledger (stop for the user).** Write `paper/docs/PAPER_BUILD_2026-11-30.md`. For each chapter (method
and validation; health; loss of cues and end of life; development; chronic disease and ageing; skin; cancer), give one
row per claim:
- claim, in plain words, as it would appear in the paper;
- evidence, as amendment ids;
- verdict and blind status, as registered;
- key numbers, with their source file;
- level: main / supplement / discussion only / drop;
- wording limits: what may not be said.

Then add:
- a list of superseded or contradicted statements still present in the plan, abstract or slides (old claim -> current
  status -> source);
- the remaining gaps, ranked, each marked "needs registration" or "wording only". No new analyses are started.

**Stage 2. Paper architecture (stop for the user).**
- Choose the main message and order (lifespan order: method, before birth, adult life with disease, end of life,
  unless the user changes it).
- Propose the figure list for a Cell Article (about seven main figures plus the supplement): the claim of each panel
  and its source, as text. Reconcile it with plan §5, §11.3, §13 and §14.
- Propose highlights (<= 85 characters) and the graphical abstract idea.
- Re-check the abstract against the ledger and propose edits as a diff, without applying them.

**Stage 3. Draft text, one section at a time with the user.** Results first, in `paper/docs/drafts/`:
- one file per section;
- every sentence traceable to a ledger row;
- numbers with their source in an HTML comment.

Then Methods from `METHOD.md`, the Introduction from the abstract framing and literature positioning, and the
Discussion last, after a literature check for the claims of novelty.

## Do not

- Run, register or rescore analyses; edit `results_preliminary.md` or `registered_experiments.md` entries.
- Promote a reported or post hoc variant to a result because it looks better than the registered test.
- Write "decoupled", "desynchronised" or "disrupted" where the registered reading says "uninformative", "quieter" or
  "not resolved".
- Present fine-type clock faces as an organisation (plan §14), the brain as a clock exception (A263), or
  intensive care as "order kept".
