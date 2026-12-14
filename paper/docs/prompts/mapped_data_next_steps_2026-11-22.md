# Prompt for the next agent: scoring the Jed spliced / unspliced deliveries (written 2026-11-22)

You take over the analysis of the read-mapping deliveries from SCITAS Jed. Read first: `CLAUDE.md` (rules: register
and commit before scoring, numbers from output tables, long jobs through `paper/common/run.sh`, GTEx controlled
access), then in `paper/docs/registered_experiments.md` the amendments **A328** (with note 1 and the part a power
note), **A337** (with its code check) and **A338**, and their results in `paper/docs/results_preliminary.md`.
Background for the method choices: `paper/docs/prompts/server_mapping_jed_2026-11-20.md` (what was mapped and why).

## State on 2026-11-22

**Delivery chain (complete).** The hourly cron job that pulled the deliveries was removed on 2026-11-22 once all 24
were in (user request); for any later delivery run `paper/common/mapping/sync_deliveries.sh` once by hand (log `paper/results/logs/mapping_sync.log`). It pulls finished datasets from
Jed over SSH (`jed-batch`, key in the agent `~/.ssh/agent_jed.sock`, 3-day lifetime; if the log says Jed is
unreachable, ask the user to reload the key), verifies sha256 on the NAS (`/mnt/upnae/sccc_mapping`) and copies each
verified dataset to `$SCCC_DATA/sccc_mapping/<dataset>/` (verified again; row in `sccc_mapping/PROVENANCE.md`).
`DELIVERIES.tsv` and the Jed agent's `REPORT.md` are copied beside them. The Jed agent maps only; no analysis there.

**Delivered (all 24 folders incl. the six `_cells200`; 7.99 CHF of the 20 CHF budget; `DELIVERIES.tsv`).** Tsoi 2019
(psoriasis / atopic dermatitis, GSE121212, 147 runs, median 67.3 % uniquely mapped) arrived last, 2026-11-22.
Perrin re-mapped with read trimming (`perrin2018_muscle_trimmed`, delivered 2026-11-22); Tsoi trimmed re-map pending (task 6).

| dataset folder | kind | used by | opened so far |
|---|---|---|---|
| `delvalle2023_fetal_adrenal` | bulk | A328 part a (scored); part b del Valle readout | exon counts; introns never |
| `cardosomoreira2019_prenatal` (`_v2` = same + the KidneyTestis library, user request; use v1, KidneyTestis is out anyway) | bulk | A328 part b, A338 | exon counts (QC agreement); introns never |
| `cardosomoreira2019_postnatal` | bulk | A338 / A328 part b reference | provenance, `qc.tsv`, `samples.tsv` only |
| `mure2018_baboon`, `greenwell2019_mouse_liver` | bulk | A337 (scored) | all |
| `perrin2018_muscle` | bulk | A337 second run (registered, not scored) | nothing |
| `kameneva2021_fetal_adrenal`, `wang2022_fetal_adrenal`, `cheng2022_fetal_adrenal`, `dong2020_fetal_adrenal` | 10x | A328 part b (adrenal cortex), A338 | nothing |
| `knightschrijver2023_fetal_heart`, `hochane2019_fetal_kidney` | 10x | A328 part b (expected negatives) | nothing |
| `lundell2020_muscle`, `gse320593_liver_fat_dex`, `gse326530_skin`, `gse186805_oral_mucosa` | bulk | **no amendment yet** | nothing: do not open |

Bulk folders: `counts_exon`, `counts_intron` (gene body minus exon, the registered definition), `counts_intron_direct`
(sensitivity only, A328 note 1), `counts_genebody`, `star_genecounts`, `samples.tsv`, `qc.tsv`, `PROVENANCE.md`.
10x folders: `filtered_<GSM>.h5ad` (STARsolo CellRanger2.2 cell calls; `X` = Gene, layers `spliced` / `unspliced` /
`ambiguous`; barcodes without the `-1` suffix), `sample_sums.csv.gz`, `samples.tsv` (GSM -> donor and its source
text), `qc.tsv`. The unfiltered matrices stay on Jed (ask the user if re-filtering is ever needed).

**Known QC flags (from the Jed provenance; kept by the Jed agent, judge them before scoring):** Dong GSM4088787 /
GSM4088788 have 26,534 / 22,076 called cells with median 2.6-3.3 k UMI (loose cell calls); Kameneva GSM4734601 and
GSM4446536 56-58 % uniquely mapped; Hochane GSM3509837 has 107 cells; Knight-Schrijver three GSMs 56-65 % uniquely
mapped; oral mucosa 32 % median uniquely mapped (non-human reads, diagnostic in `REPORT.md`); Cardoso-Moreira
postnatal: the SDRF `individual` column has one value, take individuals from
`$SCCC_DATA/natexp/cardoso_moreira2019/library_table.csv`.

**Scored:** A328 part a (H328.1 and H328.2 PASS, Q43 waits for the PI); A337 on baboon and Greenwell (expected fetal
lead 1.27 h, range 0.61-3.00; the untimed statistic is underpowered at n = 12; H328.3's responsive condition misses
running clocks, so A328 reports H328.3 with and without it).

## Cell filtering (user decision, 2026-11-22): keep it simple, improve only on evidence

**Done 2026-11-22 (derived layer).** `paper/common/mapping/derive.py` wrote `$SCCC_DATA/sccc_mapping_derived/`
(README there): per bulk run `sheet.csv` (design, genome-wide depths, size factor), per 10x barcode `cells.parquet`
(donor, age, UMI, genes, spliced / unspliced / ambiguous totals, mito, size factor, A244 class). Load with
`paper/common/mapping/load.py` (`bulk`, `cells`, `adata`, `pseudobulk`). Counts stay raw (clocksync input).
- The first 10x delivery (`filtered_<GSM>.h5ad`, STARsolo CellRanger2.2 calls, cells above ~2-8 k UMI) held only
  27-71 % of the A244 cells; Jed then delivered `<dataset>_cells200/` (every barcode >= 200 UMI, plus `soup_<GSM>`
  ambient profiles). The cells tables are built on `_cells200`: **all A244 cells found** (Kameneva 118,719, Wang
  115,756, Cheng 39,784, Dong 59,460); the A244 rule on the delivered counts agrees with the class from the authors'
  counts for 97.4-99.2 % of cells. Fetuses with >= 200 cortex cells: Kameneva 10, Wang 9, Cheng 3, Dong 3 (A244's
  `sasaki` had 5 because it also used GSE291218 samples, which were not mapped).
- Wang GSM5114030 / GSM5114032 are swapped in the public GEO / SRA deposit (Y genes and the authors' barcodes); the
  `_cells200` files are relabelled on Jed (their `PROVENANCE.md`), the old `filtered_` files are corrected in
  `derive.py` (`SWAP`).

Rule: adrenal cohorts use the A244 cells and classes (`a244_class`, >= 200 cells per fetus and class); heart
(Knight-Schrijver) and kidney (Hochane) one whole-organ pseudobulk per fetus over non-blood cells (`blood` False), with
the same >= 200 UMI floor of `_cells200` raised to the A242 floor of 500 UMI; bulk: the libraries the authors used.
Not now: doublet calling, soup correction, unspliced-fraction gates, stress scores; the soup profiles and
`clocksync.simulate.ambient` are there for a labelled sensitivity if evidence asks for it.

## Tasks, in order

1. **Blind-safe QC of the new deliveries** (extend `exploratory/A328_fetal_running_loop/scripts/qc_deliveries.py`; no
   clock-gene value, no intron count of a clock gene), from the derived tables: agreement of the delivered spliced sums
   over the A244 cells with the A242 whole-adrenal pseudobulks of the same fetuses (Spearman over all genes, as for
   Cardoso-Moreira); genome-wide unspliced fraction per GSM and class.
2. **A328 note 2** (draft, show the user, commit before task 3 reads anything clock-related): the cell rule above,
   the matched-cell counts, the single-cell unspliced definition (`unspliced` layer; `ambiguous` not used), the
   Cardoso-Moreira individuals, how the QC flags are handled, and that Perrin is now delivered for A337.
3. **Power stage** (`scripts/power_a328b.py`): as registered in A328 part b (postnatal reference subsampled to each
   fetal compartment's n and thinned to its spliced and unspliced clock-gene depths, cohort medians, 200 subsamples,
   pass = gate p < 0.05 and lead interval excluding 0; < 0.8 = "not decidable", not scored) plus the A338 power
   (steady and 3 h alternatives; sensitivity >= 0.8, false rate <= 0.1). If the postnatal gate itself is not usable,
   A338 falls back to the A337 timed calibration as registered. Write a power note, commit.
4. **One scoring run** (`scripts/score_a328b.py`, through `run.sh` if > 20 min): H328.3 per powered compartment with
   and without the responsive condition, expected lead 1.27 h (A337), the A338 columns (T_eff, lifetime ratio r from
   summed exon / intron, readings at the 6 h and 96 h thresholds), direct introns as sensitivity, CoPhaser and
   per-gene angles descriptive. Results to `results_preliminary.md`, the S1 row of `PAPER_PLAN_2026-11-19.md`; any
   result that changes the paper's claims goes to `paper/docs/PI_QUESTIONS.md` (do not rewrite Figure 3 wording: it
   is paused on Q43).
5. **A337 Perrin run** on **`perrin2018_muscle_trimmed`** (delivered 2026-11-22, in the derived layer; uniquely mapped
   median 78.8 % vs 59.2 % untrimmed, exon counts x 1.27; direct intron fraction 0.229 vs 0.179, so never mix runs of
   the two folders; the two multi-mapped samples stay at 10-14 % unique and are kept, flagged). First commit a short
   A337 note that the trimmed counts are used, decided before any Perrin intron count was opened. Implement the Perrin loader in `exploratory/A337_timed_lead/scripts/score_a337.py` (currently
   `NotImplementedError`; sum the two lane runs of each sample, times and persons from `samples.tsv` / GEO), run
   `--check` first, then one run; results beside the baboon / Greenwell ones.
6. **Datasets without an amendment: do not open; draft amendments for the user**, each with what is already known (not
   blind) and a power stage first. Roles as planned in `prompts/server_mapping_jed_2026-11-20.md` ("Why", stages 2b-2d):
   - *Timed adult controls, extending A337* (does the untimed lead statistic recover the known pre-mRNA lead in living
     human tissue): GSE326530 skin (20 people x 4 clock times, sun-protected buttock vs sun-exposed forearm; the second
     planned human control beside Perrin) and GSE186805 oral mucosa (11 people, every 4 h; 32 % median uniquely mapped,
     non-human reads: power on the delivered depths before anything else). Sun-protected vs sun-exposed skin can also
     be a perturbation contrast (sun exposure) once the control works.
   - *Living human perturbations* (does a perturbation move transcription, pre-mRNA, before mature mRNA):
     GSE320593 liver and subcutaneous fat, pre- vs intra-operative biopsies with / without dexamethasone (the
     glucocorticoid input); Lundell 2020 muscle over 24 h, time-restricted vs unrestricted feeding (meal timing; also
     timed, so it doubles as a control; the roadmap lists it as a second human point for how fast a tissue clock moves,
     beside the night shift A257 / A335).
   - *Inflammation*: Tsoi 2019 (GSE121212) psoriasis and atopic dermatitis, lesional / non-lesional / healthy. Its
     spliced clock is **not blind**: GSE121212 is one of the four A115 / A148 psoriasis series (psoriatic delay, from the
     authors' counts), and A335 / A336 test the psoriatic shift. Natural question: is the lesional clock shift carried by
     pre-mRNA (a transcriptional, clock-level change) or only by mature mRNA (composition / stability)? Introns are
     blind.
   - Read trimming (user decision 2026-11-22, after the 1 M-read adapter test in `sccc_mapping/REPORT.md`): Perrin
     and Tsoi re-mapped with cutadapt (TruSeq, poly-A/T, Q20, pairs >= 20 nt), delivered as `<dataset>_trimmed`
     beside the untouched untrimmed folders. Adapter test of Lundell, GSE326530 and GSE320593: requested, not yet
     reported.
     - `tsoi2019_skin_trimmed` delivered 2026-11-23 (DELIVERED ok, 10 files sha256 OK, 1.134 CHF, commit 8624d45):
       147 runs, all reverse-stranded; uniquely mapped median 82.1 % of trimmed pairs (34.0-91.6; untrimmed 67.3 %,
       28.0-84.6), runs < 60 %: 4 (38); multi-mapped 13.8 % (10.8); assigned exon 35.9 % (36.3); direct intron
       fraction 0.16 (0.14); assigned_exon_n trimmed / untrimmed median x 1.18 (direct intron x 1.40). Used by A345.
7. **Tsoi:** delivered and verified 2026-11-22 (sha256 OK, 147 runs); not opened, falls under task 6.

## Do not
- open any intron count, unspliced layer or clock-gene value before the relevant note is committed;
- start Phase 8 (figures, naming, hardening) or change figure wording;
- commit the unrelated uncommitted files already in the tree (CLAUDE.md edits, A336 scripts, literature folders):
  stage only your own files.
