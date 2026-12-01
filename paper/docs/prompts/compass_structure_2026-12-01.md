# Prompt for the next agent: the compass framing (schemes and paper structure), written 2026-12-01

The user wants the paper to open with a conceptual idea, the **compass of internal circadian order**, and then
demonstrate it across many conditions. You work on two things:
1. the compass schemes (Figure 1 and the graphical abstract);
2. a paper structure built on the compass.

These are drafts for the user and the PI. Final figures, naming, the scorecard and hardening are Phase 8 and need PI
review: do not start them.

## Read first

- `CLAUDE.md` and your memory index, in particular:
  - `compass-framing`;
  - `internal-desynchrony-term` (desynchrony = the phase axis only);
  - `presentation-step-by-step` (show figures one at a time to the user, no batch edits);
  - `verify-labels-before-demoting`;
  - `phase8-needs-pi-review`.
- The skill `paper-figures` (house style, palette, text rules). Load it before touching any plotting script.
- `paper/docs/PAPER_BUILD_2026-11-30.md`:
  - part A (claims ledger: A1 label classes, A2 main claims, A3 rulings, A7 gaps, A9 Discussion notes);
  - the chapter ledgers in part B, when you need a number or a status.
- `paper/docs/ABSTRACT_DRAFT_2026-11-22.md`: the "Proposed revision" section, Summary version 3, highlights, change
  log.
- `paper/presentation/scripts/compass_scheme.py` and its output `paper/presentation/figures/compass_scheme/`.
- `paper/docs/METHOD.md` section 3b (driven damped oscillator) and the readout definitions: coupling c, z2, psi,
  relative amplitude, offset, coherence C and the gate.

## The idea

Internal circadian order can vary, or fail, along separate axes. Each axis has its own clocksync readout:

| axis | what varies | readout |
|---|---|---|
| pattern | do the clock genes covary in the clock's phase relations? | gate, coherence C |
| coupling | how closely a compartment follows the body's time across persons, split into drive (z2) and own noise (psi) | c, z2, psi |
| volume | how loud the rhythm is, on time | relative amplitude \|z\| |
| phase | is the compartment at another time? Only this axis is "internal desynchrony" | offset arg z, organ order |
| single cells | do the cells of one tissue disagree? | not measured at the pseudobulk; bounded by A408 |

Health and disease are read on the same axes. The main message stays: **in humans, disease mostly moves coupling and
volume, rarely phase**, against the mouse expectation of desynchrony in metabolic disease and ageing.

Rules for the framing:
- Do not present the axes as a sequence of stages: cancer cells keep the pattern but lose coupling.
- Do not call a coupling or volume change "desynchrony".

## Task 1: schemes

Show each step to the user before the next.

1. **Refine the row** in `compass_scheme.py`. The user's open questions:
   - The pattern panel is the only one not on the clock plane. Try it first as a gate ("is there a clock to read?").
   - Coupling and volume look alike at a glance. Make coupling read as scatter across persons, possibly with drive and
     own noise as two arrows.
   - The grey example lines under the faces are for discussion: keep them in a variant, drop them in the clean one.
2. **Try a ring version**: the clock plane in the centre, the axes around it. This is a graphical-abstract candidate.
   Put it in a separate script, `compass_ring.py`.
3. **Map the paper's contexts onto the compass**: one small face per context (intensive care, brain death, psoriasis,
   tumour stroma, cancer cells, before birth, diabetes / ageing), each showing only the axes that moved and the ones
   bounded as unchanged.
   - This is the "demonstration" overview the user wants, and a candidate closing figure or graphical abstract.
   - Every arrow must match a ledger row and its class. Mark E-class items, or leave them out.

Schemes are illustrative, but any magnitude drawn must not contradict the ledger. If you draw sizes (for example
volume 0.69 in tumour stroma, psoriasis about 1 h), read them from the ledger rows and cite the row in the docstring.

## Task 2: paper structure

Write `paper/docs/COMPASS_STRUCTURE_2026-12-01.md`, containing:

- **Title options (3) and a compass-first Summary** (at most 150 words) beside version 3. Keep the claims of version 3;
  only the opening changes.
- **Introduction outline** (5-6 points). The hook: desynchrony is treated as one thing, mostly from mouse
  misalignment work, but internal order has several axes, and no one has read them within the same people.
- **Section and figure plan**, ordered by context with the compass running through each section:
  1. compass and method (benchmarks brief);
  2. healthy baseline on every axis;
  3. before birth;
  4. systemic states (intensive care, brain death, diabetes / ageing, obesity lean);
  5. local lesions (psoriasis, chronic lesions);
  6. tumours (every axis in one tissue, with the cancer types not compressed and the lung adenocarcinoma exception
     named);
  7. Discussion: single-cell axis, lung, cancer cells' general loss of shared state.

  For each figure, list:
  - the panels;
  - the axis each panel speaks to;
  - the ledger rows (with class C / R / D / E);
  - the existing presentation script that already draws it, if any (`paper/presentation/scripts/`, `results.md`);
  - main or supplement.
- **Coverage table**: every A2 ledger row placed somewhere (main, supplement or Discussion), or listed as dropped with
  the reason. Nothing silently lost.
- **Weak points of the framing** that a reviewer would hit, each with the ledger row or gap that answers it, or "open".
  At least these:
  - the single-cell axis is not measured;
  - the coupling axis mixes drive and noise, and the oscillator split is undecided on the core loop (A449);
  - the phase axis has few positive results;
  - post-mortem tissue;
  - E-class items.
- **Decisions for the user and the PI** (short list).

Do not edit the ledger's part A, the abstract draft, RP or RE. Propose changes in your document. Numbers come from the
ledger, which cites its CSVs; if you need a number the ledger lacks, read it from the output CSV and name the file.

## Git

Commit scripts and the markdown, with the attribution lines; figures and output are gitignored. If the push is blocked,
leave it to the user and say so.

## Report

Report:
- the scheme versions, with their paths, shown one at a time;
- the structure document's path;
- the three main weak points;
- the decisions you need.
