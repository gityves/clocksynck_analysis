# Prompt for the next agent: audit of results against the story line (written 2026-11-23)

You are reviewing a near-final analysis project before the paper is written. Your job is to read, check and report.
You do not run new analyses, change claims, or edit the plan, abstract or results files. Your deliverable is one
report: `paper/docs/STORY_AUDIT_2026-11-23.md`.

Start with `CLAUDE.md` (project, rules, statistics conventions) and your memory index. Then read the documents below
in this order.

## The story as currently written
1. `paper/docs/ABSTRACT_DRAFT_2026-11-22.md`: the agreed working abstract, its framing decisions, the wording-limits
   table and the introduction outline. This is the current story.
2. `paper/docs/PAPER_PLAN_2026-11-19.md`: the message (section 1), figure plan, claims per figure, and the open
   structural recommendations (section 9).
3. `paper/docs/reviews/plan_review_2026-11-19.md` and `paper/docs/REVIEW_2026-11-19.md`: the independent reviews the
   plan answers.
4. `paper/docs/PI_QUESTIONS.md`: open questions to the PI. Q41 (brain death not the climax) and Q43 (Figure 3 wording
   paused) constrain what may be proposed.

## The evidence
5. `paper/docs/VERDICT_TABLE.md` and `paper/docs/triage/registry_2026-11-19_summary.md` (219-entry registry): the
   overview of verdicts.
6. `paper/docs/results_preliminary.md`: the outcome of every registered amendment. It is long (about 7,800 lines).
   Read the headers first (`grep -n "^## "`) and open the entries you need.
7. `paper/docs/registered_experiments.md`: the registrations (hypotheses and readings fixed before scoring). Use it to
   check that a result is quoted with its registered verdict, not a reinterpretation.
8. `paper/docs/METHOD.md`: method, validation table (section 7), what is not identified (section 8), and conventions
   (section 9: direct introns; loudness vs daily amplitude).

## Results newer than the plan (2026-11-20 to 2026-11-23), not yet in the plan or abstract
- A337 Perrin, A342, A344: in living human tissue, timed against clock time, the pre-mRNA clock state leads mRNA by
  about 1.2-1.75 h. The untimed estimate recovers this lead, also on hospital-hours samples (A344, H344.2).
- A343: acute dexamethasone raises pre-mRNA before mRNA in living fat and liver, a positive control showing that
  intron reads capture a systemic input.
- A328 part b / A338: a pre-mRNA lead could not be decided at fetal depth, so this leaves the fetal "driven vs running
  loop" question open.
- A345: the psoriatic lesional delay is present in pre-mRNA:
  - H345.1 and H345.3 pass, including on the core loop;
  - H345.2 (same size as the mRNA delay) is not shown.
  - Atopic dermatitis on these counts also shows a delay (descriptive), which sits uneasily with A254 ("no delay in
    other chronic lesions") and with the psoriasis-specific framing.
- METHOD.md section 9: variance ratios measure loudness, not daily amplitude. Check that every "amplitude" or "gain"
  claim in the plan and abstract is worded as the readout supports.

## Questions to answer in the report
1. **Coverage.** List each result with a pass or a powered, informative null that bears on the paper's questions
   but appears neither in the plan nor in the abstract. Include the results above. For each, say where it would go
   (figure / panel / supplement / drop), with one line of reason. Also list claims in the plan or abstract that have
   no supporting entry, or whose entry gives a weaker or different verdict than the text implies.
2. **Coherence.**
   - Does the story line (embryo -> adult organisation and disease -> death, with the method as enabler and
     hospital-hours data as its edge) follow from the evidence?
   - Name every contradiction or tension between results and the story. Known candidates:
     - AD delay vs A254;
     - living-person loudness falling on the core loop (A331 / A335);
     - brain-death lung arrow not holding on the core loop;
     - fetal pre-mRNA undecided.
3. **Robustness.** These are the project's two systemic-signal controls:
   - the core loop: no PER1, PER2, NR1D1 (A335 part 1, A266, A269, A294, A307, and the secondary waveform of every
     new amendment);
   - the responsive companion sets.

   For each headline claim, say whether it has been checked under both and with what outcome. Also check the
   statistical rules in `CLAUDE.md`:
   - a failed gate is uninformative;
   - coupling is compared only at common spread or on z2/psi;
   - each disease contrast has a specificity companion;
   - covariates that change rhythm strength are balanced, not regressed.

   List the gaps.
4. **Additions.** Name at most five additions that would most strengthen the paper for Cell. Rank them by gain
   relative to cost.
   - Use only data already on disk or listed in `paper/docs/DATA_ROADMAP_2026-11-20.md`.
   - For each, give the question, the data, the statistic, what a pass and a fail would mean for the story, and a
     rough power argument.
   - Also say what you would *not* add and why. Examples to assess:
     - Lundell 2020 muscle: one tissue per person, so no host-referenced readout;
     - GSE186805 oral mucosa;
     - A260's host-loading reader applied to GTEx.

   These are drafts for the user to decide on. Do not register them.
5. **Wording.** List the sentences of the abstract and plan that overstate or understate a result, each with the
   entry it should follow and a proposed rewording. Keep the project's term definitions:
   - internal desynchrony = phase offset between compartments;
   - blood is a composition exception;
   - brain death stays descriptive;
   - before birth is "a driven state", not "a fetal clock".

## Rules
- Every number in the report comes from an output table or a `results_preliminary.md` entry, with its amendment ID.
  Never quote a number from memory or from this prompt without checking it.
- Anything chosen after seeing results is post hoc. Say so when you propose it.
- GTEx per-donor data are controlled access. Report aggregates only.
- Do not start paper hardening, figure production, naming or tutorials (Phase 8 needs PI review). Do not email anyone.
- You may delegate bounded lookups to at most two Sonnet 5.5 subagents (for example, "extract the core-loop outcome of
  every headline claim from results_preliminary.md"). Verify their numbers against the source before using them.
- Put points that need a PI decision in a final section, "For the PI", phrased as questions. Do not edit
  `PI_QUESTIONS.md` yourself.
- Commit the report with the attribution line from `CLAUDE.md`, push with a standalone `git push origin main`, and
  reply to the user with a summary of at most 15 lines: top coverage gaps, contradictions and the ranked additions.
