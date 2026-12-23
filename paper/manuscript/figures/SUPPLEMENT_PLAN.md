# Supplementary figures, second drawing (2026-12-23)

Why: the first drawing holds the right numbers but reads as a lab notebook (internal words, legends with twelve entries, tall
panels holding one mark). The seven main figures are the standard: open `output/fig2.png`, `fig3.png`, `fig5.png` and `fig6.png`
before drawing. A reader who knows circadian biology but not this project must get each panel's point in five seconds.

## Words (use the right-hand column on every axis, legend and row label)
| never on a figure | write |
|---|---|
| matched sets, expression-matched | matched genes |
| responsive sets, companions | stress genes |
| 95th percentile, q95, matched_q95 | 95 % (tick; legend "95 % of gene sets") |
| gain, loudness, S, shared variance, leverage | volume (as a fold: exponentiate logs, log-scaled axis, ticks such as 0.5, 1, 2) |
| core loop, core | core genes (open marker); all 14 genes: "all clock genes" (filled) |
| pairing r, pairing | agreement of clock states [r] |
| C, coherence | clock pattern [C] |
| departure, psi, own term | own noise |
| ventilated | intensive care |
| LR', gate, host, arm, prior, MDE, d*, Q*, D rho, kappa, b_t, W, L, PC, RIN, T2D, wpc | plain words: "coupling change", "loss of order", "smallest change seen", "diabetes", "weeks" |
| cohort codes (Kang, MuTHER, GSE..., cohort 1) | what they are: "brain arrays", "twins", "surgical", "first cohort" |
| underscores, amendment numbers, table names | nothing |

Cancer codes (LUAD ...) stay; the caption spells them out once.

## Form
1. Width `pf.DOUBLE_COLUMN`, height at most 235 mm, `pf.use_style("journal")`, no text under `pf.small()`.
2. Panels of one row share height and baseline. A panel with one or two marks is not a panel: make it a row of its neighbour or a
   sentence in the caption.
3. One legend per figure for what repeats (clock genes: blue diamond; matched genes: light grey dot; stress genes: dark grey dot; 95 %
   tick; open: core genes), at the top right of the first panel that needs it or as one row on top. Otherwise direct labels next to the mark.
4. Gene sets are drawn as dots (`pf.null_strip`) when the draws are stored; when only their 95 % value is stored, as a light bar from the
   start of the axis to that value with no legend entry other than "95 % of gene sets".
5. A negative result shows the band of what could not be told from zero (light grey, `alpha` 0.4) or the smallest change that would
   have been seen.
6. Same colour for the same thing as in the main figures: clock blue; slow death `#0b5a66`, intensive care
   `#17becf`, brain death red, sudden death grey; psoriasis orange; tumour and cancer cells purple; stroma brown; organ systems from `_systems.py`.
7. Panel titles: one to four plain words, the subject, no statistic. Omit when the axes say it.
8. Prefer the paperfig helpers (`null_strip`, `intervals`, `identity`, `slope`, `dumbbell`, `end_labels`, `clockface`, `needles`); do not copy
   plotting code between panels. Keep the data loading of the old script: numbers must not change. Never type a number.
9. GTEx: aggregates only, no point per donor.

## Per figure: panel, message (what a reader should say after five seconds), form

### S2. Health in detail
- A *blood is the exception*: rank of the clock genes' daily rhythm among all genes [%] per tissue; rows solid tissues, brain, testis, blood; blood in red,
  open red = cell mix removed; band = stress genes.
- B *the brain's lower coupling is shared by other genes*: coupling in brain / other organs [fold], rows human, baboon, sheep, gene-set dots.
- C *volume ratios of post-mortem organs are not shown in the living*: two tissues of one person, volume ratio [fold]; living blue with interval (open: too few
  people), post-mortem black tick.
- D, E *organs keep their rank in volume between species*: volume [fold] baboon against sheep, human against baboon; organ-system colours, legend once.
- F *beyond matched genes for baboon and sheep and for the mean*: rank correlation, gene-set dots.
- G *cell classes differ little in volume*: volume over endothelium [fold], filled all, open core genes.
- H *cell mix does not move the phase*: phase change per SD of the stromal or lymphocyte score [h].
- I *a shift of a single cell type must exceed 3 h to be seen*: share of cell types detected [%] against the shift added [h]; one bold line, organs thin, `end_labels`.
- J *a person's volume is not technical*: volume agreement kept [%] after removing batch, centre, cell mix, main axes, all.
- K *living women: a volume shared by fat and skin as large as in GTEx is excluded*: the two statistics with gene-set dots and the dotted line "if as in GTEx". Rows named
  in words.

### S3. Damping in detail
- A *measurement alone would give high coupling at every volume*: measured (blue) and "if organs followed perfectly" (grey), direct labels.
- B *the shared rhythm exceeds gene sets*: volume of the clock genes against 95 % of gene sets, matched and stress, identity line, direct labels.
- C *organs have more own noise in the clock than in matched genes*: ratio per organ [fold], sorted lollipops from 1, filled where beyond 95 % of gene sets.
- D, E *does own noise grow with volume?*: slopes with intervals, guide lines labelled on top "same noise" (0) and "grows with volume" (1) as in Figure 3E. D across
  organs (baboon; mouse, the registered waveform filled, the three others open and thin), E within organs (intensive care, mouse feeding).
- F *outputs do not follow an organ's own departure beyond gene sets*: one strip, as a short panel.
- G *organs need about a week*: days to re-align, three rows. H *what single persons could show*: smallest shift seen [h], two rows, shaded beyond 12 h.
- I *forced desynchrony*: clock face as Figure 3F (before grey, misaligned orange, sector = interval).

### S4. Before birth in detail
- A *the adrenal pattern survives removal of the cell mix; the liver's does not always*: clock pattern against the correction (none, cell markers, main axes,
  all cell scores, five axes); adrenal purple, liver green, filled where beyond gene sets; grey area up to 95 % of gene sets. The liver's second statistic goes to the caption.
- B *core genes alone*: adrenal, adrenal cortex, lung, liver. C *cortisol score removed*: lung and liver, before and after, `slope`.
- D *cortisol-responsive clock genes follow the core*: only the first of the two statistics (W), gene-set dots.
- E *what a clock would have given*: heart, kidney, forebrain, hindbrain, ovary; fetal diamond against an adult clock at full, three-quarter, half strength.
- F *the same organs after birth*: slope lines, `end_labels`. G *brain by age*: arrays only (forebrain and hindbrain are already in F).
- H *mouse embryo*. I *pre-mRNA before mRNA*: lead [h], direct labels for the two expectations. J *volume of the clock genes by age*. K *one fetus carries the
  heart-kidney agreement* (short panel).

### S5a. Sudden death, slow death, intensive care, brain death
- A *organs moved at most*: intervals [h]. B *loud organs lose most in intensive care*: volume lost [fold] against volume [fold], organ-system colours.
- C *body time and the hour of death*: agreement [R], lollipops, six groups in the order sudden, intermediate, slow, intensive care, living brain, brain death.
- D *order kept*: rank correlation with sudden deaths, gene-set dots. E *brain death keeps its volume*: volume beyond matched genes with the equivalence band.
- F *brain death, order lost whatever organ is left out*: from `exploratory/A564_order_null/output/brain_death.csv` (columns tissues, seed, D_rho, null_mean, null_q95): rows "all organs"
  (five seeds), "without blood" (five), "without one organ" (one per tissue); grey band 0 to the mean null_q95. Replaces the old panel G.
- G *false calls when only the strength of the clocks differs* (new; `exploratory/A564_order_null/output/rates.csv`): share of simulated cohorts called [%] for the old null (labels exchanged, grey)
  and the one used (strength kept, blue); rows same clocks, quieter (0.7), quieter (0.5), noisier, half reordered, all reordered; dashed line at 5 %. Read the script `A564_order_null/scripts/sim.py`
  docstring for the names.
- H *mice without a central clock*: phase shift without and with timed food, `slope` + `end_labels`.
- Drop the old histogram of pair phases (Figure 5E shows the pairs).

### S5b. Chronic disease and lesions
- I volume and own noise of the diseased organs against the person's other organs [fold], band = smallest change seen. J obesity and overweight, coupling change.
- K lungs of living patients with COPD, volume [fold]. L coupling change in every design read, three groups. M the psoriatic delay under every check. N other lesions.

### S6. Tumours in detail
- A *tumour and normal tissue of one patient agree*: per cancer, clock genes against matched and stress genes; keep three marks per row at most (clock diamond, light bar to 95 % matched genes, dark
  tick 95 % stress genes); the four cancers added blind below a line.
- Drop old B (it is Figure 6B). B *pooled, all clock genes and core genes*. C *purity*: low minus high purity, band. D *louder stroma, colder tumours*. E *deficits of PER1, PER3, RORA after each
  correction*. F *cortisol responsiveness does not set coupling*. G *clock readouts do not predict survival*: a row with its prediction interval; fold it into another panel's row if it stands alone.

### S7. Cancer cells in detail
- A clock pattern per cancer, cancer cells and fibroblasts (`dumbbell`), 95 % of matched genes. B coupling per cancer with interval, class by colour as Figure 7C (follow the patient blue, do not follow purple,
  undecided open purple, pattern not shown grey). C the pattern after each correction. D what does not set it (six programmes, band). E cell lines per lineage. F the lines' states lie on one axis (strip).
- G pre-mRNA lead with the range of matched genes. H outputs follow the cells' own clock and the patient's time. I bulk against single cells; old D (labels) goes to the caption.

## Files
`figSN.py` (docstring: per panel the message, the source, the status), `captions/figSN.md` (bold title sentence, then `**A** ...` with the numbers from the tables, amendment numbers in
brackets, cancer codes spelled out once), `notes/figSN.md` (append: what changed and why, weak points seen). Render, READ the PNG, fix, repeat until `collisions: none` and you would accept
it beside the main figures. Do not commit; do not touch other figures, `_common.py`, or paperfig (report what is missing).
