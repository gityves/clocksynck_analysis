# Claims ledger addendum and port list (2026-12-14)

Addendum to `PAPER_BUILD_2026-11-30.md` (labels C / R / D / E as in its section A1). Written at the user's request
(2026-12-14) after the clock-organisation programme (A486-A492, A487 deviation 2, post hoc E6s). No analysis was run
for this document; every number is copied from the results entry (RP) named, whose src comment gives the CSV. Proposed
rows and framing are for the user and the PI; nothing here changes a figure (Phase 8 needs the PI).

## 1. What the output-gene results add

- **Cancer.** Cancer cells carry a clock state of their own, shared by the tumour's cells (A441, A486). Clock-output
  genes follow it with the healthy phase relation, beyond the patient's time (A488), and so do the outputs of each
  cancer's healthy cell of origin, a nearly disjoint gene set (A491, narrow). The patient's time also reaches the
  outputs, more weakly (A488 E1, host|own). The cancer-cell clock is detached from the body, not broken. Unreplicated
  (A489 not interpretable); whether the state cycles in time is not shown (A446, A490 not decidable).
- **Psoriasis.** The lesion's core clock runs about 1 h behind the same person's uninvolved skin while systemic cues
  stay on time (ledger 4.5; A78 / A81b). Clock-target outputs (A488 programme) follow the lesion clock (A487 E6, post
  hoc); the high-amplitude epidermal programme does not follow it and sits at or beyond body time (A487 deviation 2,
  "partial", not a finding).
- **Common reading (framing, not a tested claim).** A tissue's rhythmic outputs mix two timers: clock-target genes
  follow the local clock wherever it goes (tumour, lesion); cue-driven genes follow systemic timing (behaviour,
  glucocorticoids, inflammation), as in the muscle shift (A261) and intensive care (Figure 3, A91). This is the mouse
  genetics picture (systemically driven vs clock-driven outputs) seen in human tissue in vivo through natural
  dissociations, and it answers the tier-one question of `paper-target-plans` ("what does internal time control in a
  human tissue?") in part: the local clock controls its targets, systemic time the cue-driven genes, with the balance
  set by the gene class.

## 2. Why the positives are local diseases (discussion note)

1. **By construction.** Every compartment is read against the same person's host; a body-wide shift moves the host
   with the organs and cancels. Systemic disease can show only as coupling or volume changes; a phase change needs a
   contrast inside the person, which only local disease (lesion, tumour) provides.
2. **Design power.** Lesion vs uninvolved skin and cancer cells vs their own stroma are within-person contrasts; the
   systemic contrasts compare groups at the limits A479 measured.
3. **Size of the perturbation.** Tumours change genetics and proliferation; psoriatic epidermis changes its
   differentiation state, which explains part of the delay (A64, A72).
4. **Resilience is a result.** Chronic systemic disease moves neither time nor volume at stated limits (4.3; A479
   excludes knockout-sized changes in four of six primaries).
5. **To state.** Psoriasis was chosen as a pre-specified positive and many disease contrasts were run; the two
   positives are also the best-powered designs.

## 3. Proposed ledger rows

Labels corrected the same day (user: "almost everything was found with a registered test"): the first version
let the post hoc robustness parts set each row's label. The registered, blind tests set it; post hoc parts are
labelled E beside them.

| row | claim | source | verdict | label | key numbers (RP) | main / supplement | limits |
|---|---|---|---|---|---|---|---|
| 5.3c | Cancer cells' clock state is a state of the whole tumour (both random halves of its cells carry it), not finite-cell sampling of desynchronised clocks; whether it cycles is not shown | A486; A446, A490 | H486.1 statistic passes (p 0.0001, about 10 x the companion q95); read descriptively only because the registered power rule was not met; A446, A490 not decidable | D by the power rule (statistic registered, blind, passing) | cross-half C_x 0.434 (matched / responsive q95 0.041 / 0.045), whole pseudobulk 0.440; fibroblasts 0.820; power note: desynchronised cells give C <= 0.03 (q90) | main (one panel, with 5.6) | single snapshot per tumour: a running clock at spread phases and a stalled one at different phases give the same picture; A446 leans to clustered phases (descriptive) |
| 5.6 | Cancer cells' own clock state times clock-output genes with the healthy phase relation; the patient's time also reaches them | A488 (H488.1, H488.2); E1, E2, E5 robustness | H488.1 PASS, H488.2 PASS | **C** (H488.1-2, registered, blind); E for the A488-programme partials and robustness (E1, E2, E5) | own 0.250 (matched q95 0.111), phase -0.07 h; host 0.253 (q95 0.231). E1: own\|host 0.203 (q95 0.110), host\|own 0.239 (q95 0.216); E2: phase-permuted q95 0.133 / 0.135, leave-one-cancer-out own\|host 0.185-0.226; E5 (fibroblast states removed) 0.160 (q95 0.126) | main | not yet replicated in independent patients (A489 not interpretable: its control failed; A492: the clock is readable there, the programme does not track it); one programme from bulk GTEx; lock-class contrast confounded by amplitude (E4) |
| 5.6b | Outputs of each cancer's healthy cell of origin follow the cancer cells' own clock beyond the patient's time, also without the A488 genes | A491 | H491.1 PASS (narrow), H491.2 PASS | **C** (registered primary own\|host, blind; hypothesis follows A488, data and statistic new) | own\|host 0.180 (matched q95 0.168, phase-permuted q95 0.168), phase -0.88 h; without A488 genes 0.179 (q95 0.165); host\|own 0.185 (q95 0.253); 6 organs, 161 patients; with PAAD 0.152, not above. Registered descriptive, same cancers: A488 programme own\|host 0.334 (q95 0.168) | main (with 5.6) | narrow pass (96th percentile); pancreas gate fails; per-cancer phases scattered |
| 4.5b | In psoriatic lesions, high-amplitude epidermal outputs do not follow the delayed lesion clock (registered); clock-target outputs do (post hoc) | A487 deviation 2; A487 E6 | deviation 2: Delta excludes the lesion clock, reading "partial" (an effect size by the deviation-2 rule); E6 "follows lesion clock" | **R** (deviation 2: registered before any lesional value, blind; A487 power stage seen); **E** (E6) | deviation 2: Delta +2.490 h (90 % +1.615 to +3.358), f 1.61, body time B +1.544 h. E6: Delta +0.138 h (-0.392 to +0.612), f 0.09; core loop f 0.58 (0.03 to 1.06); 7 of 9 series within +-1.5 h | main as the psoriasis half of the section-1 framing, gene-class contrast labelled exploratory | E6 defined after deviation 2; no new cohort exists (user); core loop intermediate; f > 1 of deviation 2 not interpreted (composition, inflammation) |
| 5.7 | The A489 patients' tumour fibroblasts carry a readable clock coupled to the patient's time; cancer cells less | A492 | reading "clock readable, A489 failure lies in the output readout" | **C** for fibroblasts (registered, blind for these units); D for cancer cells (registered descriptive) | fibroblasts C 0.718 (q95 0.209), \|rho\| host 0.604 (q95 0.269); cancer cells C 0.360 (0.161), \|rho\| 0.345 (0.201) | supplement | three cancers |
| note | Own-clock share of outputs vs loss of the glucocorticoid-target programme | A488 E6 | descriptive | E | Spearman rho -0.367, exact p 0.168, 9 cancers | note only | not beyond chance |

**Superseded wording to correct.** `provisory_plan_paper.md` (narrative item 6 and Figure 5) still says malignant
cells "keep amplitude but lose coherence"; the ledger's 5.3 (A441) and the rows above replace it: cancer cells keep a
coherent clock of their own, off the patient's time, which drives clock-target outputs.

**Proposed new section (framing; user and PI).** "What the local clock controls": outputs split between the local
clock and systemic cues across tumour (5.6, 5.6b), lesion (4.5b), intensive care (A91) and the behavioural shift
(A261). It would carry the tier-one question; it is not a single tested claim.

## 4. What would strengthen them (not required for the labels above)

1. **Replication of A488** in patients outside the A486 split-half cohort, from a source whose programme genes are
   measured (A489's sources failed on the programme, A492).
2. **Stromal split (to register).** Matrix / stromal genes of the programme vs the rest, each against
   expression-matched companions, own\|host in cancer cells, and the same split in psoriasis. If the non-stromal part
   still follows the cancer clock, the result is not stromal.
3. **Psoriasis.** No independent cohort exists (user, 2026-12-14); the gene-class contrast of 4.5b stays labelled E.
4. **Wording of the clock state.** "A clock state of their own, shared across the tumour's cells, with the healthy
   core-loop structure and timing of its outputs; whether it cycles in vivo is not shown" (agreed in discussion,
   2026-12-14). A pre-mRNA lead test was considered and dropped (no unspliced tumour counts; a negative would be
   uninformative).

## 5. Port list: what is not yet on `clocksync.compass`

Ported and rerun in paper mode (A470, A475, A478): 1.2, 1.4, 2.1, 2.2 (E2a), 2.3, 2.4, 3.1, 3.3 (E1 b), 4.1 (E1 a),
4.2 (E6), 4.3 (E5), 4.4, 4.5 (E4, GSE154200 only), 4.6, 5.1, 5.2, 5.3 (E3), 5.3b, 6.1, 6.2 (E2b), positive controls
C1-C4.

| item | what | compass route | note |
|---|---|---|---|
| 1.3, 3.5 | rotation between biopsies; 12 h behavioural shift (muscle) | `cs.repeated` (A9) | route exists, rows never run |
| 3.2 | timed own noise vs volume | `times=` (A8) | not run |
| 4.5 | held-out and blind psoriasis series, core loop primary | paired route, A1 core loop | only GSE154200 ported |
| 5.0 | tumour keeps the healthy family order except parenchyma (A453) | `cs.pool` + organ order | not run |
| 5.3 | "detached" pooled across cancers | none (no pooled word) | per cancer underpowered (A475 E3 b); pooled c 0.176 descriptive |
| 5.3c (A486) | half-split coherence | outside compass (paper script on compass host states) | currently on the A441 cache |
| 5.6, 5.6b, 4.5b, 5.7 (A488, A491, A487, A492) | outputs on own clock vs host; lesion outputs | outside compass under the 2026-12-05 scope (A11) | rerun as paper scripts on compass host states so all cancer and psoriasis numbers come from one pipeline |
| 1.1, 3.4, 5.4, 5.5 | orderer benchmark, oscillator frame, outcome models, PER1 | outside by design | unchanged |

**Decision for the user: reopen A11?** By the 2026-12-05 entry criterion ("a user with similar data would want that
verdict"), a user with tumour or lesion data would want "do the outputs follow the local clock or the body". If 5.6 /
4.5b become headline claims, an output stage (programme state against own clock and host, partials, matched and
phase-permuted programmes) belongs in compass. Touches Phase 8 scope.

## 6. Pipeline readiness (from `COMPASS_GAPS_2026-12-11.md`)

- **Scientifically:** ready for the ported claims (A478: positive controls pass, point estimates mode-independent,
  every disagreement with a cause).
- **Open decisions (user):** gaps 1.4 (`pairs_by`), 1.6 (`anchor_min_donors`), 1.7 (`adjust_depth="real"`), 2.6
  (acrophase null), 4.3 (thread cap), 5.3 (amendment numbers in docstrings), 5.6 (reference check without a healthy
  arm); A479 `QUESTIONS.md` (18 items); A11 above.
- **Engineering before release:** 32 real-data regression tests (`A478_full_rerun/output/regression_candidates.csv`)
  not in the suite; the tutorial teaches the old `Dataset` API; five uncommitted clocksync files of another session.
- **Phase 8 (PI first):** naming, tutorials, skill, hardening.
