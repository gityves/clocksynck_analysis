# Steps that need data or access not available now (2026-11-20)

Written by the independent reviewer at the user's request. This is the list of steps that would strengthen the paper but
cannot run on what is on disk under the current rules.

**Sources.**
- STATUS_ROADMAP_2026-11-14 phase C (C1-C7); PAPER_PLAN_2026-11-19 sections 6.3-6.4; PI_QUESTIONS Q32, Q41 and Q42;
  A328 (S1); the review `reviews/plan_review_2026-11-19.md`.
- Two dataset scouts of 2026-11-20. **ENA** marks an accession whose runs, layout and open FASTQ were confirmed on the
  ENA portal on 2026-11-20. **to verify** marks one seen only on a mirror or in a search result. GEO pages could not be
  opened by script, so whether a GEO series also holds processed counts is "to verify" throughout.

**Constraints.**
- Processed matrices only. FASTQ mapping was allowed on 2026-11-18 for the open fetal cohorts of the server job, and
  only for those.
- The data folder holds 440 GB of the 500 GB cap.
- Access requests, emails to data owners and collaborations are outward-facing: the user or the PI decides; drafts only
  on request.

## 1. Ranked overview

| # | step | strengthens | blocked by | decides | lead time | value |
|---|---|---|---|---|---|---|
| 1 | STARNET: living multi-organ cohort | Figures 4 and 6; the post-mortem objection | dbGaP access | user | weeks | high |
| 2 | In-house multi-organ jet-lag data | Figure 5; detection limits; per-organ drive weights | the owner's agreement | PI | days to weeks | high |
| 3 | A timed positive control for S1 | Figure 3e | mapping exception, or storage | user | days | high if Figure 3 stays in the main text |
| 4 | S1 server counts (A328), running | Figure 3e | delivery | server agent | pending | high |
| 5 | Fetal lung with open raw reads | Figure 3 (adds lung to S1) | mapping exception; barcode-read check | user | days | medium |
| 6 | Mouse multi-organ feeding desynchrony, second cohort | Figure 5c; detection limits | counts or mapping | user | days | medium |
| 7 | TwinsUK visit times | Figure 1 in living people | a request to TwinsUK | user, PI | weeks | medium |
| 8 | Person key of the bariatric cohort | Figure 4f in living liver and fat | the original authors | PI | uncertain | medium |
| 9 | Procurement biopsies after brain death | Figure 5b | new clinical collection | PI | months to a year | high, slow |
| 10 | Clock knockout with deep timed single cells | Section 3 (lost loudness as dephasing) | new experiment; watch list | PI | months | high, slow |
| 11 | Human meal-timing and sleep-loss biopsies | Figure 1d; human time constants | the authors | PI | uncertain | medium |
| 12 | Animal brain-death time course | Figure 5b (inertia against rearrangement) | new experiment | PI | months | medium |
| 13 | Living Brain Project | the post-mortem objection for brain | Synapse access | user | weeks | low to medium |
| 14 | Heart cohort counts (GSE260643) | heart; disease | the authors | PI | weeks | low to medium |
| 15 | Closed fetal cohorts | Figure 3, only if S1 is underpowered | EGA / dbGaP access | PI | weeks | low |

My order if only three can start now: 1 (longest lead time), 2 (the only known desynchrony across organs), 3 (S1 cannot
be read without it).

## 2. By part of the paper

### Figure 1: a slow clock read from untimed tissue
- **TwinsUK visit times** (roadmap C3) `[ask]`.
  - MuTHER (680 women, fat and skin) has no clock times on disk.
  - The visit times would give a timed check of the host reference in living people, and the external-day term.
- **Human tissue biopsies under shifted meals or sleep loss.** Wehrens 2017 (adipose, meal timing), Lundell 2020
  (muscle, time-restricted feeding; GSE129843, platform to verify) and Cedernaes 2018 (muscle and fat after sleep loss).
  - Wehrens 2017 and Cedernaes 2018: no public deposit found. GSE129843 was not found on ENA, so it may be an array set.
  - They would give a second human point for how fast a tissue clock moves, beside the night shift (A257, A335).
  - Blocked by data release from the authors `[ask]`.

### Figure 3: development
- **S1 counts (A328), server job** (`prompts/server_mapping_fetal_2026-11-18.md`): spliced and unspliced counts of the
  open fetal cohorts (Kameneva 2021, Wang 2022, Cheng 2022, Dong 2020, Knight-Schrijver 2023, Hochane 2019), del Valle
  2023 (blind replication) and the postnatal Cardoso-Moreira reference. Not yet delivered.
- **Timed positive control for S1: missing** (A328). The Duan 2023 skin set of the pipeline needs mapping outside the
  exception. Four alternatives:

  | option | data | what it gives | blocked by | size |
  |---|---|---|---|---|
  | a | GTEx intron and exon coverage from recount3 bigWigs (open, processed) for adrenal gland, lung, liver, heart and kidney, read with the times of death on disk | the expected lead in the same adult human organs, timed; no mapping | storage (bigWigs not downloaded; size to estimate, beyond the 60 GB left) | to estimate |
  | b | Perrin 2018 human muscle, biopsies every 4 h in 10 people (GSE108539, PRJNA427586, **ENA**: 456 runs, paired 2 x 126, about 11 M pairs per run) | a living, timed human control; gene counts already on disk (`muscle_timed/`), FASTQ needed only for introns | mapping exception | 684 GB for all runs; about 150 GB with one or two runs per sample |
  | c | Baboon atlas raw reads (Mure 2018, PRJNA386932 / SRP107218, **ENA**, open): adrenal, lung, liver, heart, kidney at 12 times | an organ-matched, timed primate control | mapping exception | a subset of about 60 runs; to estimate |
  | d | Menet 2012 mouse liver, nascent RNA and RNA-seq on the same animals, ZT0-22 (GSE36916 with GSE36871 and GSE36872, PRJNA157089, **ENA**: 52 runs) | the pre-mRNA lead of the literature fallback, measured with the same statistic | mapping exception | small |

  I would take (a) if storage allows, since it needs no mapping and matches the fetal organs; otherwise (b), with (d)
  as the reference lead.
  - An alternative to (a): GTEx BAMs through the existing dbGaP approval, computed on AnVIL. Check whether the approval
    covers sequence data.
- **Fetal lung, open raw reads** (the 2026-11-18 scout found none).
  - **GSE264407 / PRJNA1102355 (ENA):** 10x, 41 runs, gestational weeks 10-19, about 20 samples. ENA lists one FASTQ per
    run, so the barcode read must come from the SRA technical reads or the submitted files. Test one run first, as the
    server prompt does.
  - **GSE280880 / PRJNA1180968 (ENA):** single nuclei, 9 fetuses pooled into 2 libraries. It cannot give
    between-fetus covariation: not useful.
  - If the barcode read is retrievable, lung enters S1, which A328 lists as "not tested".
- **Closed fetal cohorts** (Cao 2020, Kildisiute, Sountoulidis; PAPER_PLAN 6.3, Q32) `[PI]`: only if S1 is underpowered.
- **Termination method per fetus** (mifepristone acts on the glucocorticoid receptor) `[ask]`: from the authors of the
  open cohorts. It would bound the procedure confound of the fetal signal layer.

### Figure 4: one time, many volumes
- **STARNET** (roadmap C2) `[ask]`.
  - Franzen 2016: about 600 patients during coronary bypass surgery, with up to seven tissues each (blood, internal
    mammary artery, aortic root, subcutaneous and visceral fat, skeletal muscle, liver).
  - Accession: dbGaP phs001203, mirrored at EGA (seen on the mirror; version and access route to verify).
  - What it adds:
    - the organ order in living people, with liver and arteries, which today are post-mortem only;
    - the person factor with up to seven tissues per person, on the core loop (Figure 4f; A336 part 2 is the GTEx
      version);
    - chronic-disease nulls in living tissue (coronary disease, type 2 diabetes);
    - the same hospital-hours design the method is built for.
  - Ask in the application whether the time of surgery is recorded.
- **Person key of the bariatric cohort** (GSE24293, GSE24294, GSE24297: liver and two fat depots, about 650-850 samples
  per tissue, on disk without a person key) `[ask]`. It is the only large living cohort with liver. The key is held by
  Merck or the original authors (REVIEW_2026-11-10: hard).
- **Living Brain Project** `[ask]`: living versus post-mortem prefrontal cortex. Synapse syn26337520, seen in a search
  result only, to verify. It answers the post-mortem objection for brain; brain is secondary in the paper.
- **The organ factor (A330)**: a mouse 8-organ timed set was not downloaded, and power was 0.45. Not worth the storage.

### Figure 5: perturbations
- **In-house multi-organ jet-lag data** (roadmap C1; Q41 option 3) `[PI]`.
  - It is a desynchrony across organs with known baseline phases, so it can be the positive control for the detection
    limits (A336 part 3).
  - It is a blind test of per-organ drive weights, and the only route to time constants.
  - It needs the owner's agreement, and the weights registered before opening.
- **Second mouse feeding-desynchrony cohort.** GSE266543 / PRJNA1107553 (**ENA**: 144 runs, single-end): liver, brown
  fat, epididymal fat and hypothalamus under day versus night time-restricted feeding, with and without caloric
  restriction, CT04-CT44.
  - The scout reports that brown fat stays light-locked while liver and white fat shift. Organs with different drives
    therefore separate in one design: a positive control for Figure 5c beside A322 / A324.
  - Check GEO for processed counts first: if present, this needs no exception.
- **Procurement biopsies after brain death and after circulatory death** (Q41 option 1; PAPER_PLAN 6.4) `[PI]`.
  - Biopsies of two or more organs, with recorded time since brain death, steroid and hormone dosing, and time of day.
  - It separates loss of the brain from donor-management glucocorticoids (A136's gate failed) and from inertia (D3 not
    estimable).
  - The only design that makes brain death decisive.
- **Animal brain-death time course** `[PI]`.
  - The scout found none public. The only sham-controlled set is pig kidney at one time point, 6 h after induction
    (GSE94709, arrays, to verify).
  - What would help: two or more organs at several times after induction, with time of day recorded, from a transplant
    laboratory that runs pig or rat brain-death models. It would show how fast organ clocks rearrange without the brain,
    with procurement controlled.
- **Human brain-death organ data with open reads** (low): GSE245976 / PRJNA1030911 (**ENA**: 46 runs, paired), liver
  from 8 brain-death and 23 circulatory-death donors, before and during perfusion.
  - It is one organ, read after procurement, with no time since brain death.
  - A single-organ loudness contrast at best.
- **Timed ICU tissue** `[PI]`: no public set with sampling times. PRJNA491748 (**ENA**: 13 runs, single-end, 33 nt),
  muscle from 7 ventilated patients and 6 controls, needs mapping and has little power.

### Figure 6: disease
- **Heart cohort GSE260643** (roadmap C4) `[ask]`: ask the authors for counts. It has one tissue per person, and arrest
  and reperfusion act on PER1 and NR1D1, so it is useful mainly as a two-readout test.

### Section 3: lost loudness as dephasing between cells
- The decisive design (PAPER_PLAN 6.2b) is a same-tissue clock knockout with timed sampling and plate-based depth. Not
  public.
- Watch list:
  - GSE331332 / PRJNA1467700: mouse kidney single nuclei across circadian time with a clock mutant. **ENA**: registered,
    0 runs public.
  - GSE292219 (Veltri 2026): mouse liver cell types across time. Release and platform to verify.
- Human single-cell tissue under conflicting drives (night shift; PAPER_PLAN 6.4) `[PI]`: new data only.
- The lab's own FLASH-seq fibroblasts (GSE325045, scRitmo) are deep but unsynchronised and untimed; in-house.

## 3. Public raw reads not yet mapped

Each needs the FASTQ-mapping exception extended. The server prompt's pipeline handles 10x single-cell data; bulk data
need its bulk rule.

| accession | content | ENA check | use | priority |
|---|---|---|---|---|
| GSE108539 / PRJNA427586 | human muscle every 4 h, 10 people | 456 runs, paired 2 x 126, 684 GB in all | S1 timed control (b) | high |
| PRJNA386932 / SRP107218 | baboon atlas, 64 tissues, 12 times | open | S1 organ-matched control (c) | medium |
| GSE36916 / PRJNA157089 | mouse liver nascent RNA and RNA-seq, ZT0-22 | 52 runs | S1 reference lead (d) | medium |
| GSE264407 / PRJNA1102355 | fetal lung 10x, gestational weeks 10-19 | 41 runs, one FASTQ per run | lung in S1 | medium |
| GSE266543 / PRJNA1107553 | mouse liver, brown and white fat, hypothalamus under day versus night feeding | 144 runs | Figure 5c positive control (counts on GEO to check first) | medium |
| GSE245976 / PRJNA1030911 | human liver, brain-death versus circulatory-death donors | 46 runs | single-organ brain-death loudness | low |
| PRJNA491748 | ventilated ICU muscle | 13 runs, 33 nt | living ICU loudness | low |
| GSE243858 / PRJNA1020174 | mouse choroid plexus after SCN lesion, time series | 26 runs | one-organ SCN-loss positive | low |
| GSE280880 / PRJNA1180968 | fetal lung single nuclei, pooled donors | 28 runs | none (pooled) | none |

## 4. Found by the scouts, accessible now (processed data; not blocked)

These need no exception, but verify on GEO that processed data exist and check power before registering.
- **GSE53702** (arrays): critical illness myopathy, 33 ICU patients with an early and a late muscle biopsy, plus 5
  controls. Within-person change of loudness with time in intensive care, through the paired estimator of A254. This is
  the living counterpart of "lower with ventilation time" in organ donors.
- **GSE78929** (arrays): ICU-acquired weakness, muscle at day 7 and month 6. Recovery of loudness after intensive care.
- **GSE13205** (arrays, sepsis muscle) and **GSE18995** (arrays, donor lungs, brain death versus circulatory death):
  small, single-organ.
- **GSE149698** (Weger 2021, liver of clock knockouts under feeding regimens, open reads per the scout): calibration of
  the two readouts in one organ with the clock removed.

## 5. Decisions for the user
1. Apply for STARNET now (the longest lead time); ask in the application whether surgery times are recorded.
2. Ask the PI about the jet-lag data, with the per-organ weights to be registered before opening.
3. Choose the S1 timed control:
   - storage for GTEx recount3 bigWigs of five tissues (option a), or
   - extend the mapping exception to GSE108539 (one or two runs per sample), with Menet 2012 as the reference lead.
4. Extend the mapping exception to GSE264407 (fetal lung) if its barcode read is retrievable.
5. Decide whether to request the TwinsUK visit times, the bariatric person key and the heart counts (drafts on
   request).
