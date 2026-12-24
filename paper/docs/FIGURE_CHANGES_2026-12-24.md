# What I would change in the figures (2026-12-24)

Draft of 2026-12-23 (`manuscript/figures/output/`), read panel by panel next to the slides (`presentation/figures/`). Nothing is redrawn.
Largest changes first: Figure 2 shows the method's own map; the cell-type maps come back as a supplementary figure; a new figure asks where misalignment sits.

## Main figures

| Panel | Change | Why |
|---|---|---|
| 1H | one sentence, or S1 | two numbers drawn as 300 dots |
| **2A** | to the supplement | drawn against the recorded hour of death; only its small "volume" column is a result of the method |
| **2B** | main panel, large, with organ names and intervals: slide `reference_map` | this is the method's result: phase and volume of every organ, read without hours (slide: fit of A263, to be refitted with the current compass) |
| 2E | name the cell types of two organs; all ten organs in the supplement | dots without names |
| 2F | S2 | second panel against the hour of death; it validates 2G |
| 3A | name the 27 organs | the line plot cannot be read without them |
| 3C | S3 | gene-set control of 3B |
| 3D | S3, keep 3E | one message: own noise does not grow with volume |
| 3F, G, H | open the new figure on outputs | they are about conflicting cues, not about loud and quiet organs |
| 4B, 4C | S4 | seven robustness rows; the "circle to line" axis is hard to read |
| 5B | only intensive care, slow death and psoriasis | its eight chronic conditions are shown again, with intervals, in 5C |
| 5, new panel | outputs of inflamed skin against the person's time: 0.58 [0.44, 0.74] of uninvolved skin, in new pairs 0.49 [0.13, 0.93] (psoriasis and atopic dermatitis; A582, A600) | psoriasis is then the one lesion that runs late and lets go of its outputs |
| 6C | S6, or keep it instead of 6A | 6A to 6C say one thing: the tumour keeps the patient's hour. 6C is the only one with real hours |
| 6F, 6G | S6 | no test of its own; cortisol genes are aside of the message |
| 7A | drop | same coupling values as the y axis of 7C |
| 7E, 7F | S7 | one cancer; gene-set control |

## New figure: where does misalignment sit?

| Panel | Shows | Table (`exploratory/`) |
|---|---|---|
| A | scheme: day, organ's clock, outputs; the two places where misalignment could sit | |
| B | **the key panel:** hours the clock moved against hours its outputs moved, by what moved the clock (lone clock, food by day, shifted light, disease in mice; night work and psoriasis in people); diagonal: with the clock, flat line: with the body | `A602_disturbed_days/output/hour_for_hour_cases.csv`; people: `A587_human_misalignment/output/nightshift_timed.csv`, `A487_lesion_outputs/output/posthoc_direct/offsets.csv` |
| C | mice with a clock in one organ, in the brain only, nowhere: swing kept by the outputs | `A598_clock_in_one_organ/output/kept.csv` |
| D | meals at the wrong time: outputs stay with the clock of heart, lung, kidney, the clearest genes most | `A580_outputs_calibration/output/conflict_by_rank.csv` |
| E | 40 disease classes: link of outputs and clock, disease / control | `A597_own_outputs/output/coverage.csv` |
| F | psoriasis: link before and after treatment, against uninvolved skin; placebo beside it | `A601_skin_treatment/output/{uninvolved,placebo}.csv` |
| G | night work: the muscle's own outputs 7.5 h off their clock (replaces 3F) | `A587_human_misalignment/output/nightshift.csv` |
| H | cells in a dish: the clock is kept, a tenth of the tissue's own outputs is left | `A594_cells_and_body/output/pairs.csv` |

Supplement of that figure: calibration (A580), mice with a disease at known hours (A592), tumours (A586), forced desynchrony in blood (now S3I).

## Supplement

- **Bring back:** slides `celltype_organs_a` and `_b` (cell types of ten organs, named, with intervals and random gene sets) as a new figure; `gtex_organ_map` (timed, clocksync and CHIRAL side by side) to S1; `baboon_offsets` and `organ_arrangement` (order of organs across species) to S2; `living_timed`, `living_tissues` (living people with known hours) to S1.
- **To the text (one to three marks each, or nothing beyond gene sets):** S2B, S3H, S5A, S6B, S6C, S7E, S7F, S7H.
- **S4J to the text, but keep the sentence:** one fetus carries the agreement of heart and kidney (z 28.6 with it, 1.1 without).
- `cue_removal` is already Figure 3F-H. S8 is fine as it is.
