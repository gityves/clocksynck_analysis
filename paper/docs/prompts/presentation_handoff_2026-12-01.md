# Presentation update: hand-off (2026-12-01)

Task: update the talk slides to the results of `docs/PAPER_BUILD_2026-11-30.md` (claims ledger: Part A = main claims,
label classes C / R / D / E, superseded statements, gaps; Part B = chapter ledgers). Work **one slide at a time with
the user** (memory `presentation-step-by-step`): propose, agree, then edit one figure.

## Where things are

| what | where |
|---|---|
| Slide text (live outline; slide numbers 1.1 ... 6.1b, bullets, figure, tags, speaker notes, sources) | `presentation/results_outline_2026-11-23.md` |
| Older slide text still referenced ("kept from R1.x") | `presentation/results.md`; method slides `presentation/method.md`; intro `presentation/introduction.md` |
| Plot scripts (one per figure; `*_compute.py` writes aggregates) | `presentation/scripts/` (`_systems.py`: organ-system colours) |
| Rendered figures (gitignored) | `presentation/figures/<name>/<name>.{png,svg}` |
| Aggregates written by scripts | `presentation/output/` |
| Figure house style (read before any plot edit; add user rules there) | `.claude/skills/paper-figures/SKILL.md` |
| Results and registrations | `docs/results_preliminary.md` (RP), `docs/registered_experiments.md` |
| Model frame (driven damped oscillator) | `docs/METHOD.md` section 3b |

Python: `$(conda info --base)/envs/sccc/bin/python presentation/scripts/<script>.py`; check `pf.collisions(fig) == []`
and look at the PNG; commit scripts + outline only.

## Agreed talk structure

Model description, Model validations, Development of the clock, Organisation in health (closes with the oscillator
frame), Drivers of the clock (tests the frame: intensive care A412, brain death, muscle shift, mouse cues), Systemic
conditions: chronic disease and age (age/sex 3.6 moves here; RIN imbalance, A450 pending), Where clocks break:
locally (psoriasis A451 first, then tumours with the healthy-to-tumour transition, A447; LUAD exception labelled E),
Synthesis: internal desynchrony (= phase offset between compartments).

## Done (2026-11-30 / 12-01; see git log)

- 1.1 organ map: circular r under each face, CHIRAL in best direction (`gtex_organ_map.py`); GTEx sweep: offset
  circular r replaces median offset error (`gtex_sweep.py`).
- 1.5a: user keeps own title "Clocksync detects cell type level induced desynchrony" (regenerating colon, A273).
- 2.1 / 2.2 / conclusion: ledger ch8 wording; composition-adjusted elongation in `fetal_clock.py` panel B (A438);
  fast-pulse bullet conditional on adult mRNA half-life. New 2.1b `fetal_adrenal_regions.py` (cortex / stroma / medulla).
- 3.1: "about threefold" over 25 solid tissues; brain note. 3.2: lymphocyte bullets (sharing strong; own clock open,
  A326 bound). New 3.2a/b `celltype_faces.py` (per-organ clock faces; forest backup `celltype_organs.py`).
- 3.3: title / bullet 4 wording. New 3.3b `species_gain.py` (A384; testis off scale in panel B).
- 3.4a `organs_species.py` (four mammals, A383 / A394). 3.4b `organs_timed.py` (timed baboon, phase scatter in hours,
  companions A407); old GTEx departure slide kept as 3.4b-backup.

## Next

1. **3.4c** (to build): frame slide "organs behave as damped oscillators driven by the body's rhythm; they differ mainly
   in drive" (class E as a model, tests registered): schematic + dictionary, three fingerprints (drive / damping /
   readout scale: own-noise slope 0 / 0.5 / 1, hours -1 / -0.75 / -0.5), baboon clock 0.22 vs outputs 0.73. Open
   question to the user: noise units or hours. Reuse panel 3 in Drivers with A412 (kappa -0.05) and A415 (0.50).
2. METHOD.md 3b still cites "A311: phase share 0.49" (superseded raw fraction; ask before editing).
3. Then 3.5 (person volume), 3.6 (age/sex -> systemic conditions), section 4 Drivers (4.2 muscle excursion: erratum
   0.56 / 0.38), 5 chronic disease, 6 local (6.1a tumour bulk "less time as they proliferate" rests on A304, failed by
   A304r: must change), new psoriasis and synthesis slides.
