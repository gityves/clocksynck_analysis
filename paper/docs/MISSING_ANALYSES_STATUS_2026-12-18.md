# Missing analyses of the 2026-12-18 storyline: status

Lead prompt: `prompts/missing_analyses_2026-12-18.md`. Test numbers as in the storyline's "New tests, in one list".
Updated as tests are registered and scored; verdicts and numbers only from RP entries (`results_preliminary.md`).

| test | amendment | state | verdict | label | storyline sentence it serves or changes | undecided |
|---|---|---|---|---|---|---|
| 1 LR' reruns (audit) | A511 | scored | no storyline word changes: intensive care "quieter" (-0.640), brain-death arrangement unchanged (D_rho +0.81), IBD rectum unchanged; no A479 primary touched; myocarditis endothelium "louder" -> "undecided" (gene-set q95 rises) | C | Figure 5 words stand; §5 supplement list: myocarditis endothelium softened | 10 A479 original folders overwritten (erratum; words kept in report.csv) |
| 16 A403 / A426 after de-duplication (audit) | A512 | scored | no verdict changes: H403.1 FAIL (Holm 0.050 -> 0.124, no longer beyond matched companions); H426.1 FAIL; P5 bounded absent (-0.100, p 0.089); A403c phase-free -0.106 (p 0.020) | C | S6 hot / cold forest: numbers updated, erratum caveat dropped | |
| 2 per-cancer classes | A513 | scored | ESCA detached (c 0.05, upper 0.26; beyond both families); STAD unresolved (upper 0.32); PAAD coupled; LUAD, lung mixed, THCA, LIHC unresolved; BRCA, OV, COAD, CESC unpatterned; KIRC, PRAD not beyond gene sets; HNSC not readable; pool heterogeneous (c 0.12, I^2 0.58) | R (LUAD E) | §7 / Table 7.1: "detached" holds with ESCA; STAD moves from detached to unresolved; OV unpatterned | STAD |
| 3 tumour stroma: drive or noise | A514 | power note | not decidable (57 paired patients; volume MDE 0.84 vs 0.446 needed; log psi half-width 0.48 vs 0.20) | | §6 "quieter": rests on A387 / A478 p51 as before; the oscillator split is not available for tumours | drive vs noise |
| 4 GC deficit vs stromal loudness | A515 | power note | not decidable (MDE >= 0.75 vs 0.446) | | §6 GC paragraph: the deficit and the quieter stroma stay separate observations | link |
| 6 classes vs bulk pairing | A522 | scored | H522.1 FAIL (partial rho 0.26, exact p 0.26, 9 cancers); forward model reversed (rho -0.66); ESCA, the detached cancer, pairs most in bulk | R | §7 bulk-cell link stays descriptive (A401), not a registered association | ESCA tension |
| 7 BRCA ER split; OV | OV in A513 | BRCA: outside A170 only 4 of 23 patients are ER-low (malignant ESR1 < 10 CPM): not decidable, not registered | | | §7 BRCA stays ambiguous | BRCA |
| 8 A488 replication | A523 | scored | H523.1 PASS (cancer 0.240 vs q95 0.106 after 3 PCs; control passes); Part B (85 independent breast patients): fibroblast control fails (0.190 vs 0.248), cancer readout not interpreted | R | A488 stays supplement: PC-robust, not replicated (control fails in the one independent cancer) | why the programme control fails per cancer |
| 9 orthogonal-phase followers | A517 / A517b | scored | A517 not decidable (6 programme genes); A517b PASS: genes on the imprecise axis follow with their healthy sign (A 0.22, p 1e-4) | R | §7 the cancer-cell coherence is a turning clock, not a one-axis artefact (Q24 updated) | |
| 10 psoriasis composition | A518 | scored | H518.1 PASS (core -1.197 h after composition, beyond both families); H518.2 FAIL with power (no infiltrate dose, D +0.05 h) | R | §5 "a shift of the same cells, not a composition or infiltrate mixture" | keratinocyte state vs clock |
| 14 lesion amplitude profile | A521 | scored + post hoc | H521.1 PASS (lesion ellipticity 0.27 < 0.42); H521.2 FAIL (core delay reverses with the measured lesion profile); post hoc: each arm on its own profile, core -0.12 / -0.47 h, = atopic; 14 genes -1.17 h | R / E | §5 core-loop "about 1 h" not robust to the lesion's measured shape; 14 genes robust. **Q45 answered 2026-12-19**: lead with 14 genes | core-loop wording |
| 15 fetal liver | A516 | scored | H516.1 PASS, H516.2 PASS (LR' p 0.0085 / 0.008 under composition, beyond both families); post hoc: without composition and with linear age only, not beyond responsive sets | R | §4: proposed "the liver joins the adrenal and lung once composition is removed" (storyline currently drops it) | age-model dependence without composition |
| 17 external alignment | A519 | power note | not decidable (T2D 55 sets, MDE 2.1 h vs 1 h); ageing not re-tested (no gene-set companion can make it clock-specific) | | Discussion limit: a whole-body shift against the wall clock cannot be closed at GTEx sizes | |
| 11 blood composition | A520 | scored (descriptive) | median retained rhythm 0.30 after composition (<= 0.5): "most of living blood's time-of-day signal is leukocyte composition"; PER1-3 keep 83-90 % | D | §2 blood sentence may stay, qualified by the composition-free PER rhythm | |
| 5 GC mechanism | | not run: condition (a named mechanism) does not hold in the storyline | | | | |
| 12, 13 | | not for this run (data-limited; outward-facing) | | | | |

Code added to the pipeline (clocksync, reusable): `moments.paired_contrast` (two compartments of the same donors;
within-donor swap null; exposure trend permuted among the donors read); compass stage 1 no longer stops on a compartment
the LR' test cannot read (NaN detection bound). Genome-wide pseudobulks for the 34 A387 cohorts
(`A514_tumour_stroma_split/output/tables/`, built by `cancer_sc.build(genes="all")`).

## Proposed storyline changes (written into `STORYLINE_2026-12-18.md` on 2026-12-19; the fetal liver in the abstract stays a decision, storyline Decisions 8)
Title and abstract unchanged, except where a PI question is open.
- **Abstract, psoriasis (Q45 answered by the user, 2026-12-19).** "psoriatic lesions run about 1.5 h late, more than
  atopic lesions" (14 genes); §5 / Figure 5g core loop: "late under a shared skin profile (0.7-1.0 h), fragile to the
  lesion's own measured profile (A521)".
- **Abstract, cancer (A513, A524, A525; 2026-12-19).** "in some cancers, cancer cells keep a clock detached" rests on ESCA
  alone; "partly detached" is not supported as registered (A524 H524.3: only ESCA's deficit is clock-specific). What holds
  in all 10 cancers read: cancer cells share less with the patient than their fibroblasts (A524 H524.1, -0.35, Z -5.8),
  not shown specific to the clock plane (H524.2 FAIL on Z; in estimate units larger than in 98 % of off-plane planes,
  post hoc). Proposed: "cancer cells loosen the link to the patient that their stroma
  keeps, up to a detached clock in oesophageal cancer". The ESCA bulk-pairing tension is within the precision of 13
  pairs (A525), and bulk (adenocarcinoma) and single-cell (squamous) ESCA are largely different tumour types.
- **§4.** Add: "the liver joins the adrenal cortex and lung once cell composition is removed" (A516, R), with the post hoc
  dependence on the age model stated.
- **§5.** "a shift of the same cells, not a composition or infiltrate mixture" (A518, R). Myocarditis endothelium in the
  supplement list: "louder, not beyond gene sets under LR'" (A511).
- **§6.** Tumour stroma drive vs noise and GC deficit vs loudness: not decidable (A514, A515); keep them as separate
  observations. S6 hot / cold row: Holm 0.124, P5 -0.100 (p 0.089); drop the erratum caveat (A512).
- **§7 / Table 7.1.** Classes as in the A513 RP table (ESCA detached; PAAD coupled; STAD, LUAD, lung mixed, THCA, LIHC
  unresolved; BRCA, OV, COAD, CESC unpatterned; KIRC, PRAD not beyond gene sets; HNSC not readable); bulk-cell link
  descriptive only (A522 FAIL; ESCA tension stated); orthogonal followers (A517b PASS) support a turning cancer-cell clock;
  A488 PC-robust (A523 Part A) but not replicated in independent breast patients (control fails, Part B): supplement.
- **§2 blood.** "most of living blood's time-of-day signal is leukocyte composition; PER1-3 keep most of theirs" (A520, D).
- **Discussion limit.** A whole-body shift against the wall clock cannot be closed at GTEx sizes (A519).

## Closing state (2026-12-18, 22:00)
All tests of the lead prompt are registered and scored or closed with a power note; no job is running. Q45 answered
(2026-12-19: 14 genes lead). The 10 overwritten A479 output folders (A511 erratum) are not restored (user, 2026-12-19). Time used: about 12 h of the 60 h budget.
