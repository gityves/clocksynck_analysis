# Clock-to-output uncoupling: bounded literature search (2026-12-24)

Bounded search, not a systematic review. Europe PMC records and bioRxiv pages were opened (PubMed was blocked); mostly abstracts, not full texts. "Not found" means the searches did not return it.

## 1. Core clock stays, outputs reprogrammed

The pattern is well documented in mice. In humans it is mostly inferred from a few cohorts, and the in-vivo cases are thin.

| Study | Species | Tissue | Perturbation | Clock | Outputs | Design |
|---|---|---|---|---|---|---|
| Eckel-Mahan 2013 [1] | mouse | liver | high-fat diet | remodelled, weaker CLOCK:BMAL1 recruitment | many new oscillating transcripts | timed series, mice |
| Sato 2017 [2] | mouse | liver | ageing, caloric restriction | not the focus | transcriptome reprogrammed; acetylation rhythm lost in old, restored by restriction | timed series |
| Solanas 2017 [3] | mouse | epidermal and muscle stem cells | ageing | strong core clock kept | rhythmic genes rewired towards stress responses; clock deletion did not reproduce it | timed series |
| Masri 2016 [4] | mouse | liver | distant lung tumour | core clock not changed | liver metabolism rewired via STAT3-Socs3 | timed series |
| Archer 2014 [5] | human | blood | forced desynchrony | CLOCK, ARNTL also changed | rhythmic transcripts 6.4% to 1.0% | in-lab, timed |
| Chen 2016 [6] | human | prefrontal cortex, n=146 | ageing | clock genes in step | over 1,000 genes changed rhythm; some rhythmic only in old | untimed, ordered by time of death |
| Hollis 2025 [7] | human | cortex snRNA-seq, n=409 | Alzheimer's | rhythms preserved | cell-type outputs disrupted, ribosome and oxidative phosphorylation dampened; APP/PS1 mice similar | phase inferred informatically from untimed nuclei |
| Gabriel 2021 [8] | human | muscle myotubes (cultured), T2D vs normal | type 2 diabetes | altered (BMAL1, CLOCK, PER3) | fewer, weaker cycling genes | timed series in vitro |

Eckel-Mahan, Solanas and Masri show that a diet, ageing or a distant tumour can change outputs with the clock largely intact; Solanas adds that deleting the clock does not reproduce the rewiring. Hollis is the one human tissue study with the same split (409 donors). The record does not name the phase tool; a secondary summary said CYCLOPS, unconfirmed. The translation explanation is exploratory modelling. Gabriel contradicts the "intact clock" premise for diabetic muscle, but it is cultured myotubes. A 2026 review argues muscle clocks stay intact while rhythms rewire in ageing, cachexia and diabetes [9]; this is a claim from a review. I found no opened human data for dilated cardiomyopathy, liver disease, arthritis, infection, alcohol or exercise; all of those are mouse or not found. Human pancreatic cancer (CYCLOPS) shows a weakened clock, the opposite case [10].

## 2. Share of outputs that needs the local clock

Estimates differ by design, so no single percentage exists.

- Kornmann 2007 [11] (mouse liver, switchable hepatocyte clock): most rhythmic genes needed a working local clock; 31 genes cycled without it. I did not read the exact share.
- Vollmers 2009 [12] (mouse, clock-deficient plus feeding schedules): without food few transcripts stayed rhythmic; timed feeding restored hundreds in clock-deficient mice. Both feeding and clock drive outputs.
- Koronowski 2019 [13] (liver-only Bmal1 rescue): BMAL1 bound most targets, but only about 10% of normally rhythmic transcripts still cycled. Clock-dependent here means cycles with the liver clock alone; the authors conclude that other clocks are needed.
- Greco 2021 [14] (Liver-RE, ad libitum or night feeding, n per group not read): 13.7% of rhythmic genes were autonomous; of 1,236 non-autonomous genes, 666 (53.9%) cycled again with liver clock plus night feeding (442 integrated, 224 feeding-driven) and 441 (34.4%) still did not, i.e. network-dependent on other clocks.
- Guan 2020 [15] (hepatocyte Rev-erb alpha/beta deletion): a subset of liver genes lost rhythm, and the hepatocyte clock operates within and below the feeding environment. No percentage read.
- Mauvoisin 2014 [16]: about half of rhythmic liver proteins had no rhythmic mRNA. Menet 2012 [17]: many rhythmic mRNAs have weak transcriptional rhythms.

Not found: percentages for skin, heart and muscle tissue-specific rescue.

## 3. Why keep a local clock

Only a few hypotheses had a primary source I could open.

- Hold time without cues or under conflicting cues: for, Kornmann 2007 and Koronowski 2019 (clock genes lose rhythm in constant darkness without other clocks) [11,13]. Against: the same papers show systemic signals set most outputs.
- Integrate feeding: for, Greco 2021 (integrated class, two-thirds of recoverable genes) [14] and Guan 2020 [15]. Against: Vollmers 2009 shows feeding alone restores hundreds of genes in clock-deficient liver [12].
- Protein or translation control: Mauvoisin 2014, Menet 2012 [16,17]; Hollis 2025 ribosome result is a hypothesis, not a test [7].
- Gating of hormone or meal response, anticipation, buffering in ageing, separating incompatible processes: not found as opened direct tests.

## 4. Disease and desynchrony, both directions

- Misalignment causes markers. Scheer 2009 [18]: forced desynchrony, n=10, leptin down 17%, glucose up 6%, insulin up 22%, cortisol rhythm reversed. Morris 2016 [19]: randomised crossover in chronic shift workers; misalignment raised postprandial glucose about 5.6% (n not given in abstract). Archer 2014 [5] above.
- Restoring timing treats disease. Time-restricted eating: Lowe 2020 [20], n=116, no difference versus consistent meal timing (-0.26 kg, 95% CI -1.30 to 0.78); Liu 2022 [21], n=139, added to calorie restriction -1.8 kg, CI -4.0 to 0.4, not significant; Manoogian 2022 [22], n=137 firefighters, benefit reported in the high-risk subgroup only (the abstract reports no nulls). Timed drug dosing: TIME trial [23], n=21,104, evening versus morning antihypertensives, HR 0.95 (0.83 to 1.10), no difference. CPAP: SAVE [24], n=2,717, HR 1.10 (0.91 to 1.32), no cardiovascular benefit (CPAP does not target clock timing). Melatonin or light trials with disease endpoints: not found.
- Mendelian randomisation. Jones 2019 [25]: chronotype GWAS, n=697,828; morningness causally linked to better mental health, not to BMI or type 2 diabetes. MR on clock-gene variants or expression: only low-tier 2025 to 2026 records seen, not opened.

## 5. Clock-to-output alignment across many human diseases

Answer: no study found. I found no paper, including preprints to December 2026, that scores clock-to-output alignment across many human diseases. Closest: Hollis 2025 [7] (one disease, one tissue, clock preserved, outputs dampened, within-disease contrast); Palumaa 2026 bioRxiv [26] (GTEx v11, 927 donors, 45 tissues, phase per sample using CHIRAL; healthy donors, no disease-versus-control, no clock-versus-output test; disease-pathway genes are rhythmic in brain); Talamanca 2023 [27] (GTEx, 914 donors, 46 tissues, clock genes synchronised, outputs sex- and age-dependent; no disease); Chen 2025 [28] (rhythmic QTLs, genetic variants rather than disease states). A 2026 liver review [29] proposes recurring features across six liver disease classes and states that temporally resolved human tissue data is nearly absent. Left open: a cross-disease, cross-tissue measure of output-to-clock alignment with a failed-gate rule.

## What is still open

1. Whether disease changes output-clock alignment in organs other than brain; only Alzheimer's cortex is shown in humans.
2. Why the local clock is kept: direct tests for gating, anticipation and buffering were not found.
3. How much of the "outputs follow the clock" share survives when feeding and activity are controlled, in humans.
4. Whether timing treatments work through the clock; the randomised trials above are mostly null.
5. Whether the mouse reprogramming cases (diet, tumour, ageing) replicate in human tissue.

## References

1. Eckel-Mahan KL et al. 2013, Cell, doi 10.1016/j.cell.2013.11.034.
2. Sato S et al. 2017, Cell, doi 10.1016/j.cell.2017.07.042.
3. Solanas G et al. 2017, Cell, doi 10.1016/j.cell.2017.07.035.
4. Masri S et al. 2016, Cell, doi 10.1016/j.cell.2016.04.039.
5. Archer SN et al. 2014, PNAS, doi 10.1073/pnas.1316335111.
6. Chen CY et al. 2016, PNAS, doi 10.1073/pnas.1508249112.
7. Hollis HC et al. 2025, Neuron, doi 10.1016/j.neuron.2025.07.010.
8. Gabriel BM et al. 2021, Sci Adv, doi 10.1126/sciadv.abi9654.
9. Morena F et al. 2026, Life Metab, doi 10.1093/lifemeta/loag021.
10. Schwartz PB et al. 2023, PLoS Genet, doi 10.1371/journal.pgen.1010770.
11. Kornmann B et al. 2007, PLoS Biol, doi 10.1371/journal.pbio.0050034.
12. Vollmers C et al. 2009, PNAS, doi 10.1073/pnas.0909591106.
13. Koronowski KB et al. 2019, Cell, doi 10.1016/j.cell.2019.04.025.
14. Greco CM et al. 2021, Sci Adv, doi 10.1126/sciadv.abi7828.
15. Guan D et al. 2020, Science, doi 10.1126/science.aba8984.
16. Mauvoisin D et al. 2014, PNAS, doi 10.1073/pnas.1314066111.
17. Menet JS et al. 2012, eLife, doi 10.7554/eLife.00011.
18. Scheer FA et al. 2009, PNAS, doi 10.1073/pnas.0808180106.
19. Morris CJ et al. 2016, J Clin Endocrinol Metab, doi 10.1210/jc.2015-3924.
20. Lowe DA et al. 2020, JAMA Intern Med, doi 10.1001/jamainternmed.2020.4153.
21. Liu D et al. 2022, N Engl J Med, doi 10.1056/NEJMoa2114833.
22. Manoogian ENC et al. 2022, Cell Metab, doi 10.1016/j.cmet.2022.08.018.
23. Mackenzie IS et al. 2022, Lancet, doi 10.1016/s0140-6736(22)01786-x.
24. McEvoy RD et al. 2016, N Engl J Med, doi 10.1056/NEJMoa1606599.
25. Jones SE et al. 2019, Nat Commun, doi 10.1038/s41467-018-08259-7.
26. Palumaa T, Cherry JM, Palta P, Burns AC. 2026, bioRxiv, doi 10.64898/2026.03.24.713830.
27. Talamanca L, Gobet C, Naef F. 2023, Science, doi 10.1126/science.add0846.
28. Chen Y, Liu P, Sabo A, Guan D. 2025, Nat Commun, doi 10.1038/s41467-025-59524-5.
29. Tong S et al. 2026, Int J Mol Sci, doi 10.3390/ijms27104571.
