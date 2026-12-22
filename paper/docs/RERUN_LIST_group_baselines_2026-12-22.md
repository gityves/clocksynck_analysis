# What to rerun after "every group has its own baseline" (clocksync 4b1a7c2, 2026-12-22)

Made by reading the scripts, for the session that runs A558. "Affected" = the shared time was fitted on both groups with one mean per gene.
The fix is automatic only in `compass(groups=...)`. With `cs.Dataset` the group must be passed by hand (`groups.with_group_baselines`).

## 1. Already in A558
17 disease designs of A479; intensive care, seven conditions, brain death, age (A478); slow deaths (A554, compass part); caliper companions; the three
mouse rows (also done here with both references, `A478_full_rerun`); the 36 registered contrasts of A17 (`a558.py contrasts`).

## 2. Not in A558, affected, and used in the storyline (rerun)
All call `Dataset.contrast` on a host fitted with one baseline. The GTEx ones fit it on every donor of the cohort, so donors outside the
comparison need a baseline of their own too (three levels: case, control, other), or must leave the fit.

| priority | analysis | script | what the paper takes from it |
|---|---|---|---|
| 1 | A233, five conditions | `A233_chronic_conditions/scripts/compute_a233.py` (engine `A231_age_coupling/scripts/matched_label.py`) | the "six conditions" of the summary: coupling within +-0.05 |
| 1 | A164, A202: diabetes, obesity | `A164_gtex_metabolic_matched/scripts/compute_a164.py` | the same sentence: d* +0.019 and +0.004 |
| 1 | A231, ageing | `matched_label.py` | "ageing leaves organs in step": d* +0.003 |
| 1 | A111 H111.3 (A129), Bmal1 knockout | `A111_feeding_controls/scripts/compute_feeding_controls.py` | positive control in Figure 1g: d* -0.287 |
| 2 | A235, offsets of the metabolic organs | `compute_a235.py` (same engine) | +0.02 h and +0.20 h |
| 2 | A546, obesity in sudden deaths | `A546_obesity_coupling/scripts/a546.py` | +0.009 body-wide; skeletal muscle -0.51 |
| 2 | A208, sex | `A208_sex_coupling/scripts/compute_a208.py` | d* +0.020 |
| 3 | A450, A455, RIN-balanced versions | `ledger_gaps/scripts/` (same engine) | "every verdict stands" |
| 3 | A306, gain and departure | `A306_disease_gain_departure/scripts/compute_a306.py` | supplement |
| 3 | A349, limits in intensive care | `A349_icu_limits/scripts/a349_part2.py` | median coupling 0.44 against 0.69: check which fit gives it |
| 3 | A165, A167, A230, single-cell disease rows | `A167_liver_fibrosis`, `A230_ibd_local_offset` (A165: find the script) | supplement; superseded by A479 where they overlap |
| 3 | A388 H388.2, malignant cells by class | `A388_malignant_tumour_host/scripts/a388.py` (line 750) | only the comparison of classes, not the coupling 0.146 |

The changes themselves were measured almost correctly in simulation, and these analyses do not use the gene-set step that hid calls in compass.
So their estimates are expected to move little; what may move is the coupling level and the width of the intervals. Not verified here.

## 3. Checked, not affected (groups centred on their own)
- Strength: A382, A545 (`W_arm` centres each arm); A373 (each arm).
- A549, A554 main model: the means may shift with the group.
- A555 (COPD lungs): centred per arm and stratum. A556, A557 (placenta): case-control mean removed.
- A109: each group fitted alone.

## 4. Believed safe from their descriptions, code not read to the end (a quick look each)
A379, A380 (organ order: pair phases within each arm); A315, A317, A318 (brain death); paired skin, gut and tumour designs
(`clocksync.paired` centres each sample type); A21 colon injury (each arm has its own dataset, but one step pools them).

## 5. The same problem without named groups (the fix does not reach it)
A pool of different kinds of donors read as one group has the same bias: couplings too low, a weak clock easier to miss.
- Per-cancer classes (A513): subtypes inside one cancer (breast, for example). It would push towards "detached" or "no readable clock", so the
  detached call of oesophageal cancer deserves a check: does the mean state differ between clinical groups of its 13 or more patients?
- Atlases read for health that also hold diseased donors, and the anchor tables learned from them (`paper/common/anchors_a17.csv`): list which
  used donors of several kinds.

## 6. Superseded, rerun only if quoted
Older scripts in `paper/results/figure_{2,3,4,5}` (COVID, metabolic, sex and BMI, age continuous, mouse ageing, procurement, lung). A153, A188, A232, A391.
