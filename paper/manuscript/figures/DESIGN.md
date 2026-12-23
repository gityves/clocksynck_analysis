# Manuscript figures (first full draft, 2026-12-23)

Source of content: `paper/docs/STORYLINE_2026-12-18.md` (figure lists under "Figure N" and "Figure SN", evidence tables with
amendments). Numbers: only from output tables (CSV), never typed from the storyline or memory. Style: skill
`.claude/skills/paper-figures/SKILL.md`, plus the rules below. Reference for density and tone: the user's CoPhaser paper
(`/home/maxine/Documents/paychere/CoPhaser/paper/figures/*.svg`): pictures of data (profiles against phase with ribbons,
clock faces, scatter clouds, rose histograms), many small clean panels, almost no words.

## Rules
1. A figure makes ONE claim; a panel makes one point that is visible in 3 seconds without the caption. If the point needs a
   sentence inside the panel, the panel is wrong.
2. The hero panel (largest, top-left or full row) shows the claim as a picture. Prefer showing data (profiles, needles,
   points, distributions) over summary intervals. At most two interval (forest) panels per main figure.
3. Text inside panels: axis labels with units in [ ], legends, one-to-three-word titles, short direct labels. No sentences,
   no amendment numbers, no p values or n (those go in the caption).
4. Every claim that is "beyond gene sets" shows the gene sets: grey (#BBBBBB matched, #6E6E6E responsive) behind the
   clock's value. A negative result shows what would have been seen (margin band or detection bound).
5. Width 183 mm (`pf.DOUBLE_COLUMN`), height <= 240 mm, 7 pt (`pf.use_style("journal")`), 6-8 panels, panel letters.
   Same colour = same entity across all figures (`_common.py`).
6. Controlled access: GTEx per-donor values never appear (no point per donor, no table per donor written anywhere).
   Bins/aggregates with >= 5 donors only.
7. No new hypothesis, no new statistic that would count as a result. Drawing an aggregate of an already scored analysis
   (e.g. binned expression against internal phase) is illustration: say so in the caption. If a panel's data do not exist
   and would need a new analysis or > 10 min compute, leave the panel out and report it.

## Files (all in `paper/manuscript/figures/`)
- `figN.py` (main), `figSN.py` (supplementary), each: docstring listing per panel the claim, the source files and the
  status; reads CSVs; `_common.save(fig, "figN")`. Small aggregate computations go to `figN_data.py` writing `data/`.
- `captions/figN.md` and `captions/figSN.md`: title sentence, then one short sentence per panel with n and the numbers
  (from the tables), for the LaTeX.
- `notes/figN.md`: panels cut or changed against the storyline and why; data that is missing; numbers found to disagree with
  the storyline; weak points of the claim noticed while drawing (this is wanted: be critical).
- Existing slide scripts in `paper/presentation/scripts/` already load many of these data: reuse their loaders and ideas.

## paperfig (`/home/maxine/Documents/paychere/paperfig`, see README)
Layout, `scatter`, `forest`, `intervals` (margin band, groups), `null_strip` (value over gene-set null dots), `identity`,
`glyph_matrix` (calls as shape/fill), `clockface` + `needles` (with phase sectors), `polar_phase`, `heatmap`, `box_strip`.
If a generally useful plot type is missing, add a small module function to paperfig (do not edit other modules' behaviour;
append only) and note it in your report.

## Check before reporting
Run the script, READ the PNG (view it), fix overlaps / clipped or tiny text / dead space / unreadable panels, and repeat
until `collisions: none` and you would accept it in a journal. View it at least twice.

## Visual language of the paper (same everywhere; user, 2026-12-23: be creative with the panels)
- **Compass glyph** (`pf.compass_glyph`): needle angle = phase (later = clockwise), needle length = volume, ring arc =
  coupling (full circle = 1), halo at the tip = own noise. A **grey ghost needle is always the reference** (control,
  uninvolved, normal tissue, before). Use it wherever a compartment or a condition is summarised, at any size.
- **Manifestation icons** (`pf.manifestation_icon`): steady, quieter, noisier, shifted, reordered, detached, unpatterned;
  colours in `_common.MANIFESTATION`. Introduced in Figure 1, reused as row/legend marks later.
- **Phase rings** (`pf.phase_rings`): one ring per clock gene, colour = its mean level at each internal phase, genes ordered by
  the reference peak time: a working clock reads as a spiral, a shifted one as a rotated spiral, no clock as grey.
  **Never circular:** the phase used for a gene is computed from the OTHER 13 genes (`rings.leave_one_out`), otherwise noise
  makes a spiral too. Values: mean of the gene's z-score per phase bin, same colour scale in every ring of a figure.
- **Gene sets** are grey dots behind a coloured diamond (`pf.null_strip`), everywhere.
- Prefer: needles over offset bars, slope/dumbbell lines over paired bars, ridgelines of real rhythms over amplitude bars,
  small multiples over legends with many entries.

## Division of labour (2026-12-23, 01:15)
The main session draws the seven main figures. The agents (1) write `notes/data_figN.md` for them and (2) make the
supplementary figures `figSN.py`.
**Data map** `notes/data_figN.md`: one entry per panel, terse: file path (relative to paper/), columns that matter, row
filter, a one-line loader that was actually run, the key numbers it printed, and any disagreement with the storyline. Also
the loaders of the underlying samples (pseudobulk or bulk table per donor / patient) that could show real data.
