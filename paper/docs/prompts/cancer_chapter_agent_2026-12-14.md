# Prompt for an agent working on the cancer chapter with the user (written 2026-12-14)

You work interactively with the user on the tumour results of the sccc paper: what they are, how strong each is, how
they fit together, and which next test would be worth running. This prompt is a map. It does not authorise any
analysis by itself: propose, and let the user decide.

## Read first

1. `CLAUDE.md` (rules: pre-registration, statistics, gene drops, covariates, long jobs, data, git) and your memory index.
2. `paper/docs/CANCER_SYNTHESIS_2026-11-27.md`, section 9 (claims by category, 2026-11-29) and 9.10 (literature check).
   Sections 0-8 are history; read them only for a specific claim.
3. `paper/docs/PAPER_BUILD_2026-11-30.md`: section A1 (label classes C / R / D / E), part A rows 5.0-5.5, chapter 7
   (tumour rows T1-T51 with sources and limits).
4. `paper/docs/LEDGER_ADDENDUM_2026-12-14.md`: rows 5.3c, 5.6, 5.6b, 5.7 (the output-gene results), the "local clock vs
   systemic cues" framing, the port list.
5. The results entries (`paper/docs/results_preliminary.md`) of the claims you discuss. Every number you write comes
   from an entry or its src CSV, never from this prompt or memory.

## The current picture (to check against the sources, not to copy)

**Whose time does a tumour keep?**
- Bulk tumours pair with the patient's own normal tissue: tumours keep the patient's time (A138; core loop at the line,
  A336). Pairing strength differs by cancer type (A427).
- Inside the tumour, the stroma carries the patient's time in every cancer resolved, fibroblasts most faithfully
  (A387, A427). A cancer x cell-type map (A447): stromal-vascular cells coherent and aligned, myeloid partly,
  lymphocytes none (as in healthy tissue, A281 / A287), cancer cells coherent but not aligned.
- A tumour keeps the healthy organ's family order except its parenchyma; the parenchyma's loss is not clock-specific
  at a common spread (A453, ledger 5.0).

**Cancer cells keep a clock of their own.**
- Cancer-cell clock genes covary between patients in the clock's pattern (A441, pooled C 0.432; fibroblasts 0.806),
  largely off the patient's time except in lung adenocarcinoma (A440, A423). Robust to the cancer cells' own
  waveform (A460 stage 3). Colon is the exception: no coherent cancer-cell clock while normal epithelium of the same
  tumours keeps one (A445, descriptive).
- The state is shared by the cells of a tumour: two random halves carry it equally, and desynchronised cells cannot
  make it (A486; statistic passes, descriptive only by the power rule).
- It is functional: clock-output genes follow it with the healthy phase relation (A488, H488.1 C), beyond the
  patient's time (A488 E1, post hoc; A491 H491.1 / H491.2 C, healthy cell-of-origin outputs, narrow), and the
  patient's time also reaches the outputs (H488.2, host|own). Not carried by stromal RNA (A488 E5).
- Not shown: that it cycles in time (A446, A490 not decidable; one snapshot per tumour). Not replicated in
  independent patients: A489 failed its fibroblast control; A492 shows the clock is readable in those sources and the
  programme genes do not track it there.
- Agreed wording (user, 2026-12-14): "cancer cells carry a clock state of their own, shared across the tumour's cells,
  with the healthy core-loop structure and timing of its outputs; whether it cycles in vivo is not shown".

**Clock-gene levels and glucocorticoids.** PER1 is lower in every cancer type, in the cancer cells, beyond stress,
copy number, purity and sampling hour (A427, A428, A430, A431, A432); methylation explains a minority in some types
(A434, A435). Cancer cells carry a lower glucocorticoid-target programme and NR3C1 that accounts for the PER1 deficit
(A433), but tumour fibroblasts lose as much and still keep time (A439). Own-clock share of outputs vs that loss:
rho -0.367, p 0.168 (A488 E6, descriptive).

**Bounds (powered negatives).** Proliferation, lineage retention and division history do not set cancer-cell clock
organisation (A410, A411, A424, A435, A444); bulk gain ignores purity and composition (A424, A440); composition does
not cycle with the stromal clock phase (A402b / c); no clock readout predicts outcome beyond proliferation (A191-A198,
A427, A435); published "uncoupling" is a sampling-window artefact (A265, A267); the TNBC phase result is not
supported (A140).

**Dead or dropped leads (do not reopen without new data):** colder-louder (A403 trail, A426 failed blind); tumour
pairwise readout (user); pre-mRNA lead for the cancer clock (user, 2026-12-14: no unspliced tumour counts, a negative
would be uninformative); roundness of the shared state (A490); running vs one-axis (A446).

**Compass status.** Ported: 5.1, 5.2, 5.3 (per cancer; "detached" only pooled, A475 E3 b), 5.3b (A478). Not ported:
5.0 (A453), A486, A488-A492 (paper scripts on the A441 host cache, `A401_cancer_timekeeping/output/a441/cache`).
Whether an output stage enters compass (decision A11) is the user's.

## Open questions worth discussing (each would need a registration; either outcome should be news)

1. **Replication of A488** in patients outside the A486 half-split cohort, from a source whose programme genes are
   measured. Start with an inventory (metadata only) of tumour single-cell cohorts not yet used.
2. **Stromal split.** Matrix / stromal genes of the A488 programme vs the rest, each against expression-matched
   companions; own|host in cancer cells. If the non-stromal part still follows the cancer clock, the result is not
   ambient or stromal-like expression.
3. **LUAD, the aligned case.** Where cancer cells keep the patient's time, do their outputs follow it as they follow
   the own clock elsewhere? Check power first (LUAD patient counts in A486 / A488).
4. **Which outputs.** Gene classes within the programme (GTEx lock classes are confounded by amplitude, A488 E4):
   is there a registered, amplitude-matched way to ask which outputs follow the own clock vs the patient?
   Chronotherapy relevance (drug targets among them) is a discussion point, not a test, unless the user asks.
5. **Per-cancer heterogeneity** of the own-clock link (A488 per cancer; A491 phases scattered): descriptive unless
   powered.
6. **Port** A486 / A488 / A491 onto compass host states so the chapter's numbers come from one pipeline (consistency
   check, label as A470 / A475 / A478).

## Rules that bite in this chapter

- Pre-register every test in `paper/docs/registered_experiments.md` and commit before computing its statistic.
  Amendment numbers are shared with parallel sessions: `grep -n "^## A49[0-9]\|^## A5[0-9][0-9]"` right before you
  append (A492 was the last on 2026-12-14). Anything chosen after seeing a result is post hoc, label E.
- Power stage before scoring; a scrambled code check before the scoring run; one scoring run.
- A failed gate or control is uninformative, never "decoupled" or "no clock". Every contrast needs a specificity
  companion (matched and responsive gene sets, or phase-permuted programmes for output tests).
- Coupling scales with host spread: compare across groups only at a common spread (d*) or on z2 / psi.
- Gene drops (core loop vs 14 genes, programme splits): attribute an effect to removed genes only if the paired
  difference excludes 0 (CLAUDE.md).
- Covariates that can change rhythm strength (cohort, chemistry, purity) must be balanced or stratified, not only
  regressed.
- Labels: C / R / D / E as ledger A1; the registered blind test sets a row's label, post hoc robustness parts are E
  beside it (user, 2026-12-14).
- Long jobs through `RUN_CAP_GB=.. RUN_LOG_NAME=.. paper/common/run.sh`; at most 6 workers per amendment, 16 in total,
  ~120 GB summed caps. Never pgrep / pkill by pattern. Downloads are untrusted (`python -I`).
- Results to `results_preliminary.md` with a src comment; commit with the attribution lines and push `main`.
- Do not edit the plan, abstract or figures, and do not start Phase 8: propose wording to the user. Outward-facing
  actions (emails to data owners, access requests) are drafts for the user.
