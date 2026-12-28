# Expected against found (2026-12-26)

Repository copy of the document "The human tissue clock: what was expected and what we found"
(<https://claude.ai/artifact/BWZ1wjRt43KSxGw73enp9A>, private to the user), with the entry behind every row at the end. Asked for by the user on
2026-12-26; the first version (35 rows, commit 407ed252) holds more p-values.

- **Order.** A judgement, not a test. Rows 1 to 12a could carry the paper, 13 to 40 are worth a sentence or a supplementary panel, 41 to 52 came out
  as expected. Rows with a letter (12a, 23a to 23e: cell types) were added on 2026-12-27 at the user's request; letters keep the older row numbers valid.
- **Numbers** were checked on 2026-12-26 in the output tables or, for some, only in the entry of `results_preliminary.md`. Go back to the table named
  in the entry before a number enters the paper. Intervals are those of the entries (90 % or 95 %).
- **Literature.** 120 papers looked up in Europe PMC (title, authors, abstract), 30 more for the rows with a letter; most were read as abstracts only. Read
  each before citing.
- **Direction of an offset.** Positive = the tissue runs ahead (its genes peak earlier), negative = late (`clocksync.timed.departures`). The adrenal of
  row 35 is ahead.
- This file changes neither the storyline nor the draft.

## In short

The human tissue clock mostly holds where people expected it to break. In slow deaths and on the ventilator the rhythm weakens and loses the hour of day, yet organs keep their order. In chronic disease and with age, its strength and timing stay close to normal wherever there are enough people to tell.

It does change in four places:

- **Psoriatic plaques** run about 1.5 h late.
- **Brain-dead donors**: their organs take a new order, which the donors share.
- **Cancer cells** keep the clock’s pattern at about half the strength of the tumour’s fibroblasts.
- **Cells in a dish** keep the clock but lose most of their tissue’s own daily genes.

**Order of the rows.** They are sorted by interest: would a reader have guessed otherwise, and how well does the result stand? This is a judgement, not a test. Rows 12a and 23 to 23e belong together: what sets the rhythm of a healthy organ, and which cells carry it.

**Compared** says how a result sits against the literature. *Further* means the same direction but beyond what was known; *new* means that no clear expectation was found.

**Words.** *Strength* is the size of the daily swing of the clock genes. *Order* is the hours at which organs run relative to each other. A tissue has the clock’s *pattern* when its clock genes vary together as in healthy tissue. Brackets give 90 or 95 % intervals. GTEx is the public collection of tissues from deceased donors.

## Could carry the paper

Thirteen results go against the literature or clearly beyond it, and are solid or striking enough for a main figure.

| # | Expected from the literature | What we found | Compared | How sure |
| --- | --- | --- | --- | --- |
| 1 | Without the brain’s clock, mouse organs keep their order while light gives the time. In constant darkness they drift apart ([Husse 2014](https://doi.org/10.1096/fj.14-256594), [Izumo 2014](https://doi.org/10.7554/eLife.04617), [Sinturel 2021](https://doi.org/10.1101/gad.346460.120)). In intensive care, clock genes lose their rhythm in blood ([Maas 2020](https://doi.org/10.1097/CCM.0000000000004697), [Diaz 2020](https://doi.org/10.1177/0885066619876572)) and are less organised in 11 of 25 tissues ([Hollis 2022](https://doi.org/10.3389/fphys.2022.942704)). | In slow deaths and on the ventilator, the body loses the hour of day, and a third to a half of its shared rhythm is left. Yet 38 of 41 and 20 of 22 tissues keep the clock’s pattern. Organs keep their order (agreement with sudden deaths 0.78 and 0.69). What is left does not fade over three weeks on the ventilator (-0.03 per day, -0.09 to 0.01). | Against | Good: two groups of donors. GTEx only. |
| 2 | Desynchrony between organs is an established idea with little direct evidence ([Galinde 2022](https://doi.org/10.12688/f1000research.127234.2)). In mice, a week of fat diet moves the liver 5 h ahead ([Pendergast 2013](https://doi.org/10.1111/ejn.12133)). But 6 h between brain and organs did not make mice obese ([van der Vinne 2018](https://doi.org/10.1073/pnas.1712324115)). | In diabetes, obesity, hypertension, heart disease, COPD, smoking and depression, organs keep their hours. A common shift above 0.1 to 0.6 h is excluded; for a single organ, one above 0.8 to 1.8 h. | Against | Firm for the organs together, less so for one organ. In obesity, muscle goes less closely with the body (exploratory). |
| 3 | Clock genes are altered in psoriatic plaques, in directions that differ between studies. At known hours, most still vary ([Németh 2021](https://doi.org/10.3390/ijms23010121)). We found no report of a late clock. | Plaques run 1.5 h late (465 patients, nine of nine series), and again 1.4 h late in 138 new patients. On the core genes the delay is 1.0 h, against 0.0 h in seven other skin diseases and 0.2 h in inflamed bowel. | New | Firm that they run late. The size depends on the genes: 0.9 h without NR1D1. |
| 4 | Ageing or a distant tumour rewires a tissue’s daily genes while its clock stays, in mice ([Solanas 2017](https://doi.org/10.1016/j.cell.2017.07.035), [Masri 2016](https://doi.org/10.1016/j.cell.2016.04.039)). A rich diet remodels both in mouse liver ([Eckel-Mahan 2013](https://doi.org/10.1016/j.cell.2013.11.034)). In people, Alzheimer’s ([Hollis 2025](https://doi.org/10.1016/j.neuron.2025.07.010)) and fatty liver ([Johanns 2024](https://doi.org/10.1016/j.jhepr.2023.100948), 290 biopsies) change daily genes but not the clock genes. | In 141 cohorts (7,831 patients), the daily genes that organs share stay in step with their tissue’s clock: 0.99 (0.90 to 1.08) of controls. Psoriasis is the exception: 0.55, and 0.49 in seven new series. | Partly against | Good for shared genes. A tissue’s own daily genes are undecided, and most of the literature is about those. |
| 5 | Mouse organ clocks start late in gestation or after birth ([Dolatshad 2010](https://doi.org/10.1371/journal.pone.0009855), [Umemura 2017](https://doi.org/10.1073/pnas.1703170114)). Rat organs taken on day 20 of gestation already cycle in culture ([Nishide 2014](https://doi.org/10.1152/ajpregu.00063.2013)). A fetal adrenal rhythm is known near term in [rats](https://doi.org/10.1210/en.2010-1260) and [capuchins](https://doi.org/10.1210/en.2006-0628). | The human adrenal has the clock’s pattern at 7 to 11.5 weeks of development (32 unseen glands). The fetal lung has it too. Heart and kidney do not: a clock half (heart) or three quarters (kidney) of the adult size would have been seen. | Further | Good for the pattern. A period of 24 h and the mother’s part are not shown. |
| 6 | Clock genes no longer vary together as they should in tumours ([Shilts 2018](https://doi.org/10.7717/peerj.4327)). A patient’s tumour and healthy tissue show unrelated hours ([Ananthasubramaniam 2025](https://doi.org/10.1371/journal.pbio.3003196)), and the tumour ignores the hour of sampling ([Vasilyev 2026](https://doi.org/10.64898/2026.03.15.711880), preprint). Glioblastoma models do follow their host ([Gonzalez-Aponte 2025](https://doi.org/10.1016/j.ccell.2024.11.012)). | A patient’s tumour and normal tissue agree: 0.37 against 0.12 by chance (517 pairs, 10 cancers), in the same tumours that score as disrupted. A breast tumour alone tells the hour of surgery as well as normal tissue does. | Against | Good. Borderline without PER1, PER2 and NR1D1. |
| 7 | Disease disrupts the clock: 73 of 76 papers on clock-gene levels in tissue report a change. Only 12 of 278 papers followed a rhythm in the diseased tissue (our count), and those disagree. It was weaker in diabetic fat ([Stenvers 2019](https://doi.org/10.1007/s00125-019-4813-5)) or unchanged ([Otway 2011](https://doi.org/10.2337/db10-1098)), and unchanged in diseased hearts ([Leibetseder 2009](https://doi.org/10.1080/07420520902924939)). | In 120 comparisons, clock strength is 1.00 (0.95 to 1.06) of controls. Diabetes (0.98), obesity (0.98), COPD (0.94), bowel disease (0.94) and eczema (1.13) are close to normal. | Against | Good on average; 24 of 44 conditions are undecided. Without recorded hours, a loss may show at only about two thirds of its size. |
| 8 | Without the brain’s clock, each organ should drift on its own (row 1). In hearts of brain-dead donors, clock genes shift or lose their rhythm ([McTiernan 2021](https://doi.org/10.1161/CIRCEP.120.009254)). | After brain death, organs take a new order that donors share. It agrees with the normal order at 0.18, against 0.74 in other ventilated donors. Mice without the brain’s clock do the same. In darkness with timed food, all six organs take an hour shared by all mice, and four move 7 to 10 h relative to the liver (our reading of Izumo’s data, 11 mice). | New | Fragile: one resource, seen after the planned tests had failed, not separable from organ procurement. |
| 9 | Rhythms fade with age ([Talamanca 2023](https://doi.org/10.1126/science.add0846), the lab’s own paper). In the cortex, some genes lose their rhythm and others gain one ([Chen 2016](https://doi.org/10.1073/pnas.1508249112)). | Once manner of death is balanced, old over young is 1.04 (1.00 to 1.08) for the clock and 1.03 (0.96 to 1.08) for daily genes. | Against | Good, but word it with care: in the published count of rhythmic genes, the change on balancing narrowly misses significance. |
| 10 | Patients’ tumour cells lose their rhythm: colorectal organoids ([Chun 2022](https://doi.org/10.1126/sciadv.abo2389)), breast epithelium ([Broadberry 2018](https://doi.org/10.1186/s13058-018-1053-4)). Luminal A breast organoids keep a damped one ([Li 2024](https://doi.org/10.1073/pnas.2311854121)). | Over 15 cancers (603 patients), the clock genes of cancer cells still vary together as in a clock, at about half the strength of the tumour’s fibroblasts. Colorectal, breast and ovarian cancer cells show no readable clock. | Partly against | Good for the pattern. Whether it runs in patients is open: of 28 cancer lines recorded in the literature, 13 are rhythmic and 9 weakly so. |
| 11 | Cells carry their own clock, but dishes lose most daily genes ([Hughes 2009](https://doi.org/10.1371/journal.pgen.1000442), [Perrin 2018](https://doi.org/10.7554/eLife.34114)). | Muscle and skin cells keep the whole clock. Per unit of clock, their tissue’s own daily genes keep only 4 to 9 % of their swing; genes shared by organs keep 40 % (28 to 57). | Further | Small series (15 donors). Liver cells differ. |
| 12 | Ordering samples in time takes data from the whole cycle, and biopsies come from the day ([Anafi 2017](https://doi.org/10.1073/pnas.1619320114)). With one sample per person, the recorded hour beats three current methods ([Gorczyca 2026](https://doi.org/10.64898/2026.02.11.705208), preprint). | 111 donors who died between 8:00 and 18:00 give the hours of 40 tissues: r 0.95 (0.91 to 0.97), median error 0.4 h. | Against | Firm, given a reference. |
| 12a | Daily genes differ between organs ([Zhang 2014](https://doi.org/10.1073/pnas.1408886111), [Mure 2018](https://doi.org/10.1126/science.aao0318)), and between the cell types of one organ: in mouse skin, fibroblasts and immune cells share 79 of 2,299 ([Duan 2024](https://doi.org/10.1038/s41467-024-48041-6)). But organs are also built of different cells, and we found no study that separates the two. One hint: the molecules that guide immune cells out of vessels have a different day in each of eight mouse organs ([He 2018](https://doi.org/10.1016/j.immuni.2018.10.007)). | The organ counts most. Of a daily gene’s rhythm, 70 % (61 to 79) goes with the organ, 20 % (11 to 29) with the cell type that makes it, and 10 % (8 to 11) with the gene itself. In other people, donors who died on a ventilator, the cell type again has 23 % (7 to 39) and the organ 53 % (22 to 83). Clock strength differs by organ too, more than cell mix explains (row 23). | New | Good: no single organ decides it. The organ’s share includes errors in who makes what; allowing for them, the cell type has 29 %. The cell type’s part is confirmed in other people; the organ’s lead there is likely, not firm. All from one tissue bank. What in the organ acts is open. |

## Worth a sentence or a supplementary panel

These 32 results also say something a reader may not expect, but each is narrower, less certain or further from the paper’s main line.

| # | Expected from the literature | What we found | Compared | How sure |
| --- | --- | --- | --- | --- |
| 13 | Inflammation suppresses clock genes: TNF in cells and mouse liver ([Cavadini 2007](https://doi.org/10.1073/pnas.0701466104)), endotoxin in human blood cells, most genes by 80 to 90 % ([Haimovich 2010](https://doi.org/10.1097/CCM.0b013e3181cd131c)). They are lower in bowel disease ([Weintraub 2020](https://doi.org/10.1016/j.cgh.2019.04.013)). | Inflamed tissue runs on time. Bowel is 0.2 h late (-0.2 to 0.5; 563 paired biopsies) and seven chronic skin diseases 0.0 h (-0.4 to 0.4). Gum, joint and artery are at 0.0 h, where 0.7 h would have been seen. Bowel disease keeps 0.94 (0.87 to 1.02) of the clock’s strength. | Against | Firm for timing (core genes). Psoriasis is the exception (row 3). |
| 14 | Lymphocytes have a clock, in mouse lymph nodes ([Druzd 2017](https://doi.org/10.1016/j.immuni.2016.12.011)) and human blood ([Bollinger 2011](https://doi.org/10.1371/journal.pone.0029801)). In mouse skin, immune cells show it less than fibroblasts ([Duan 2024](https://doi.org/10.1038/s41467-024-48041-6)). | In human tissue, 0 of 38 lymphocyte classes show the clock’s pattern, against 21 of 26 stromal and vascular ones. They share the person’s hormone and stress states (0.39) but not the clock (0.17, no more than other genes). | Against | Good in the gut, where a clock a quarter of the fibroblasts’ size is excluded. Elsewhere only “not shown”. |
| 15 | In mouse liver tumours the clock runs, but only about 10 % of daily genes are shared with normal liver ([Yang 2023](https://doi.org/10.1016/j.jbc.2023.105251)). | In patients’ cancer cells, the daily genes that organs share go with the cancer cells’ own clock genes, at their healthy hours (0.25 against 0.11 for other gene sets; 14 cancers, 387 patients). | Partly against | Fair: a second set of patients could not be read. |
| 16 | Meals drive the daily genes of the liver ([Vollmers 2009](https://doi.org/10.1073/pnas.0909591106), [Greenwell 2019](https://doi.org/10.1016/j.celrep.2019.03.064)). A week of daytime meals turns the clocks of heart and kidney too ([Damiola 2000](https://doi.org/10.1101/gad.183500)). A normal eating pattern moved by 12 h shifts organs only 0 to 3 h ([Xie 2020](https://doi.org/10.1186/s12915-020-00872-7)). | In mice fed at the wrong time, the daily genes of heart, lung and kidney stay with the organ’s clock, not with the meal (90 to 96 % of the 100 clearest). Those of visceral fat go with the meal. | Partly against | Good: two studies. Weaker genes go less closely. |
| 17 | Tumours silence PER genes by methylation ([Chen 2005](https://doi.org/10.1093/carcin/bgi075)). Clock genes are altered across cancers ([Ye 2018](https://doi.org/10.1016/j.cels.2018.01.013)), but their mutations sit at the background rate ([Civelek 2026](https://doi.org/10.3390/cimb48101009)). | Clock genes are mutated and lost no more often than other genes; 99 % of PER1 losses come with the loss of its neighbour TP53. PER1’s lower level goes with a weaker glucocorticoid programme (94 % of the drop in cancer cells). Methylation explains 15 %. | Partly against | Good, but the 94 % falls to 67 % without one gene, DUSP1. Association, not cause. |
| 18 | Disease rewires daily genes while the clock stays, in mice (row 4). | Across 14 rodent studies, disease moves the clock itself (median 0.75 h, up to 3.4 h). The daily genes go along, at most 1.8 h apart. The same holds when the day is shifted. | Partly against | Good. A small loss of the link is seen (0.91, 0.86 to 0.96). |
| 19 | After a 12 h shift of behaviour, the clock genes of human muscle do not adapt within days ([Wefers 2018](https://doi.org/10.1073/pnas.1722295115)). | The muscle clock moves 2.7 h (1.8 to 3.6) and keeps 0.56 of its swing. Muscle’s own daily genes end 7 to 8 h off it. | Further | One experiment, 11 men. A direct effect of sleep, food and light cannot be told apart. |
| 20 | Changed levels of clock genes are read as a disrupted clock (row 7). | The changes are real: 69 % of 286 published directions return in other patients (at most 56 % by chance). But the rhythm is as strong where levels change most (1.05, 0.95 to 1.22). | New | Good. |
| 21 | Telling a running clock from a still one takes a time series, as in mouse liver ([Menet 2012](https://doi.org/10.7554/eLife.00011)). We found no published test on single samples. | Without hours, the pre-mRNA of clock genes runs 1.2 to 1.4 h ahead of their mRNA in living skin and muscle, close to the timed 1.2 to 1.75 h. Muscle biopsies from 8:00 to 16:00 are enough (1.7 h). | New | Good in two tissues. In muscle, the core genes alone read too low. |
| 22 | Power depends on number, effect size and sampling design ([Zong 2023](https://doi.org/10.1002/sim.9803)). Guidelines give no consensus on design ([Hughes 2017](https://doi.org/10.1177/0748730417728663)). | The number of biopsies decides, more than the recorded hour. Finding a clock 30 % weaker takes a median of 68 biopsies per group without the hour, 84 with it, and 71 if each person is followed over the day. Sampling only in working hours takes 1.4 (muscle) to 3.5 times (dermis) as many. | New | A calculation on 6 to 20 healthy people per tissue, good to a factor of two. |
| 23 | No clear expectation. The usual guesses are cell mix and mRNA lifetime. In mouse colon, the clock is strong in stroma and muscle but weak in epithelium ([Carmona-Alcocer 2026](https://doi.org/10.1038/s41467-026-76318-5)). In culture, stiff surroundings strengthen the clock of fibroblasts and weaken that of epithelium ([Williams 2018](https://doi.org/10.1242/jcs.208223)). Why some mouse organs have more daily genes than others is open ([Littleton 2020](https://doi.org/10.1038/s41598-020-78851-9)). | Clock strength differs threefold between organs, and the whole range is already there in pre-mRNA (slope 1.05, 0.98 to 1.12). Cell mix explains less than half. The pattern of the daily genes also goes mostly with the organ (row 12a), but how much they swing hardly goes with the strength of its clock (row 23e). | New | Good. GTEx only. |
| 23a | In mice, single-cell studies cover one or two organs at a time: colon ([Carmona-Alcocer 2026](https://doi.org/10.1038/s41467-026-76318-5), the lab took part), liver and muscle ([Yang 2026](https://doi.org/10.1093/lifemeta/loag032)), aorta ([Auerbach 2026](https://doi.org/10.64898/2026.09.03.749170), preprint). In people, we found daily genes by cell type only for cortex ([Hollis 2025](https://doi.org/10.1016/j.neuron.2025.07.010)) and blood ([Dobreva 2020](https://doi.org/10.1038/s41598-020-77073-3)). | For 96 % of the daily genes of 27 human tissues, we know which cells make the mRNA. One cell type makes most of it for 62 %; several share it for 34 %. The makers are those of the organ’s other genes: no special cell type keeps the day. Nor do changing cell numbers make it: they go with the clock in 1 of 138 cases. | New | Firm for who makes the mRNA. When several cell types share a gene, we cannot say which of them cycles. |
| 23b | In mice, the cells that support an organ have strong clocks: stroma, muscle and vessels in the colon ([Carmona-Alcocer 2026](https://doi.org/10.1038/s41467-026-76318-5)), smooth muscle and fibroblasts in the aorta ([Auerbach 2026](https://doi.org/10.64898/2026.09.03.749170), preprint). Whether they keep one day from organ to organ was not shown. | Fibroblasts, smooth muscle, endothelium and macrophages have a day of their own, in step with the body in 7 to 12 organs. Genes made by fibroblasts keep 0.54 of their rhythm in another organ where fibroblasts make them, 0.15 where other cells do. In 74 living volunteers, genes of fibroblasts and endothelium peak at the hours learned in other organs (0.4 and 0.5 h apart). The day these four cell types share between organs is also found inside single cells from other laboratories, about as large as in whole tissue, even in the eye and the optic nerve, where it was not learned. | Further | Good for fibroblasts. Endothelium is confirmed in the living but keeps less from organ to organ (0.30 against 0.18). Smooth muscle and macrophages: not shown in the living. Whether single cells also hold what is special to their organ is undecided. |
| 23c | Whole tissue cannot tell whether genes change inside the cells. In people, single cells with recorded hours exist for blood (four people, [Dobreva 2020](https://doi.org/10.1038/s41598-020-77073-3)) and for failing hearts, sampled to study sleep apnoea ([Jia 2024](https://doi.org/10.1093/cvr/cvae212)). | They do. In Jia’s 16 living hearts, the genes each cell type makes differ between morning and afternoon inside those cells, by 0.98 (0.41 to 1.54) of what whole tissue predicts. Heart muscle cells (0.87, 0.17 to 1.56) and fibroblasts (1.78, 0.96 to 2.60) show it on their own. Read without hours, fibroblasts agree in all eight groups of donors. | Further | Good for these two, but the hearts are few and failing. Neurons of the cortex and brain vessels agree in both brain collections. Endothelium, smooth muscle, macrophages and microglia are undecided. |
| 23d | Intensive care changes the clock most in metabolic tissues ([Hollis 2022](https://doi.org/10.3389/fphys.2022.942704)). In mice, endotoxin gives the lung a new set of daily genes ([Haspel 2014](https://doi.org/10.1038/ncomms5753)). We found no study by cell type. | On the ventilator, the daily genes of 11 of 13 kinds of cells stay in step with the patient’s clock. For the same swing of that clock, they keep half to two thirds of theirs. Supporting and working cells lose about alike (0.59 and 0.56 left; difference -0.10 to 0.16). The organs’ clock genes keep theirs (0.95, 0.84 to 1.06), so daily genes fade more than the clock beside them. | Partly against | Good on average. Muscle fibres (0.30) and liver cells (0.17) are lowest, as Hollis would predict, but not beyond chance. New rhythms would be missed. GTEx only. |
| 23e | In mouse liver, the clock of the liver cells shapes the daily genes of the other cells ([Guan 2020](https://doi.org/10.1126/science.aba8984)). We found no study that compares the same cell type between organs with strong and weak clocks. | A stronger organ clock hardly brings a stronger day to the organ’s cells. Where the clock swings twice as much, the daily genes of fibroblasts, endothelium, smooth muscle and macrophages swing 7 % more (16 % less to 37 % more), not 100 %. Those of the organ’s working cells also swing 7 % more (16 % less to 41 % more). This compares 19 human organs, 18 of baboons and 10 of mice. | New | Good that the link is far from full; a weak one is possible. For working cells the species differ: 74 % more in mice (15 to 155 %), no link in baboons. In mice, the cells of one organ agree on how much they swing, but the lung carries much of this. Between the cell types of one human organ, twice the clock goes with 46 % more swing (11 to 100 %), but genes that are not daily go nearly as far (32 %), so this is not credited to the clock. |
| 24 | A mouse liver with the body’s only clock keeps about 10 % of its daily genes ([Koronowski 2019](https://doi.org/10.1016/j.cell.2019.04.025)). Without a liver clock, 31 genes still cycle ([Kornmann 2007](https://doi.org/10.1371/journal.pbio.0050034)). | Measured by swing, a lone clock keeps half for the organ’s own daily genes (0.54, 0.43 to 0.66) and a third for the shared ones (0.35, 0.21 to 0.49). Without any clock little is left (0.06 and 0.11). Timed food then adds to the shared genes only (0.27). | Further | Mice, three and five series. |
| 25 | Body-wide signals set daily genes in peripheral organs: glucocorticoids ([Balsalobre 2000](https://doi.org/10.1126/science.289.5488.2344)) and fasting, through factors such as GR and CREB ([Kinouchi 2018](https://doi.org/10.1016/j.celrep.2018.11.077)). | Of 156 DNA-binding factors, only four mark the daily genes common to organs, and all belong to the clock (CRY1, BMAL1, HLF, TEF). None of nine factors that carry body signals does. | Against | Good for a signal as strong as BMAL1’s. Binding explains only 5 % of the pattern. |
| 26 | Genes that respond to glucocorticoids are lower in bulk tumours ([Shen 2020](https://doi.org/10.21037/atm-20-3650)). | They are as low in the tumour’s fibroblasts as in its cancer cells, and low in its vessels too. | Further | Good; cause open. |
| 27 | A strong tumour clock goes with longer ([Cadenas 2014](https://doi.org/10.4161/15384101.2014.954454)) or shorter survival ([Li 2024](https://doi.org/10.1073/pnas.2311854121), [Vasilyev 2026](https://doi.org/10.64898/2026.03.15.711880)). | No link with survival: hazard ratio 0.98 (0.92 to 1.04), nine cancers. It does not change the benefit of chemotherapy (ratio 1.09, 0.94 to 1.26; 4,612 patients) or endocrine therapy (1.07, 0.91 to 1.25; 3,988). | Against | Firm. Treatment was not randomised. |
| 28 | Clock-gene expression goes with survival in many cancers ([Ye 2018](https://doi.org/10.1016/j.cels.2018.01.013)). But most random signatures predict breast cancer outcome too ([Venet 2011](https://doi.org/10.1371/journal.pcbi.1002240)). | Signatures built from circadian genes do no better than random gene lists in 18 cancers (mean rank 0.52, chance 0.50), nor beyond clinical data (0.48). | Against | Firm. |
| 29 | Women have about twice as many rhythmic genes ([Talamanca 2023](https://doi.org/10.1126/science.add0846), the lab’s own paper). In the cortex the excess depends on the region ([Logan 2022](https://doi.org/10.1016/j.biopsych.2021.03.005)), and clock genes peak earlier in women ([Lim 2013](https://doi.org/10.1177/0748730413478552)). | Half to two thirds of the excess goes once manner of death is balanced; the rest is not shown. Coupling and hour are alike. | Partly against | Fair: the same donors as the paper. |
| 30 | Clock proteins are lower in the lungs of smokers and COPD patients ([Yao 2015](https://doi.org/10.1165/rcmb.2014-0474OC), [Hwang 2014](https://doi.org/10.1096/fj.13-232629)). | The lung clock is not quieter in living patients (219 against 199; log ratio +0.10, -0.04 to 0.26). | Against | Good; mostly mild disease, sampled in surgery hours. |
| 31 | Short eating windows strengthen the clock in mice ([Hatori 2012](https://doi.org/10.1016/j.cmet.2012.04.019)) but left the clock genes of men’s muscle unchanged ([Lundell 2020](https://doi.org/10.1038/s41467-020-18412-w)). Meals 5 h later move PER2 in human fat by 1 h ([Wehrens 2017](https://doi.org/10.1016/j.cub.2017.04.059)). | Eight weeks of meals within 10 h leave the fat clock unchanged (1.05, 0.98 to 1.12). Five days within 8 h make the muscle clock 1.23 times as strong (1.04 to 1.46) and 1.0 h later. | Partly against | Fragile: 12 and 11 men. |
| 32 | In theory, weaker clocks are entrained more easily ([Abraham 2010](https://doi.org/10.1038/msb.2010.92)). | In four mammals, organs with stronger clocks go more closely with the body’s time (correlation 0.48 to 0.75). | Against | Good in human and sheep. The reason is not proven. |
| 33 | Daytime meals shift organ clocks by up to 12 h ([Damiola 2000](https://doi.org/10.1101/gad.183500)), by different amounts and with a smaller swing ([Manella 2021](https://doi.org/10.1038/s42255-021-00395-7)). | Fat pays most: white fat keeps 0.32 of its swing and visceral fat 0.11. Lung, heart and kidney hardly move and keep 0.50 to 0.65. The liver turns fully and keeps 0.71 or 0.44. | Further | Mice, two studies. |
| 34 | T cells enter mouse tumours and act there by the hour ([Wang 2024](https://doi.org/10.1016/j.cell.2024.04.015)). Morning immunotherapy goes with longer survival in patient records ([Gonzalez 2026](https://doi.org/10.1136/jitc-2025-013830): afternoon hazard ratio 1.15, 1.04 to 1.26). A randomised trial was [retracted](https://doi.org/10.1038/s41591-026-04508-1). | In 42 breast tumours, T-cell and PD-1 programmes go with the hour of surgery as mice predict. No link with the tumour’s own clock was seen. Across 287 patients, a threefold daily change in the share of T cells would have been found; a twofold one could be missed. | Same | Fragile: one series. |
| 35 | None found: no published comparison of the adrenal with other organs. | In sudden deaths, the human adrenal runs 4.4 h ahead of the other organs (4.6 h without PER1, PER2 and NR1D1). It does not in mice (-1.0 h), sheep (-0.6 h) or the baboon’s adrenal cortex (+0.9 h). The baboon’s adrenal medulla runs 5.9 h ahead. | New | Good in GTEx. A human trait, the medulla or an effect of dying: open. |
| 36 | None found. | The clock’s own noise hardly grows with its strength (slope 0.22); that of daily genes does (0.73). | New | Fragile: 12 baboons, not confirmed in mice. |
| 37 | Glucocorticoids set peripheral clocks ([Balsalobre 2000](https://doi.org/10.1126/science.289.5488.2344)). In mistimed sleep, their target genes come apart from cortisol ([Archer 2022](https://doi.org/10.3389/fphys.2022.946444)). | In intensive care, the glucocorticoid response carries none of the link between daily genes and the body’s time (0.01, -0.01 to 0.04). Donors’ hormone and inflammation states explain about a sixth of the lost rhythm (0.16, -0.03 to 0.33). | Against | Intensive care only. |
| 38 | In Alzheimer’s, the core clock is kept in the cortex ([Hollis 2025](https://doi.org/10.1016/j.neuron.2025.07.010)). But the pineal loses its rhythm ([Wu 2006](https://doi.org/10.1096/fj.05-4446fje)), and brain regions run out of phase ([Cermakian 2011](https://doi.org/10.1177/0748730410395732)). | The brain’s parts go together as closely as in controls (+0.08, -0.03 to 0.19). The clock’s variance is lower in one brain bank (0.37 of controls) but not in four other collections (1.40, 0.71 to 2.73). A slow death alone lowers it by 30 to 40 %. | Partly against | Good for the link within the brain. |
| 39 | Depression disturbs the timing of brain clocks ([Li 2013](https://doi.org/10.1073/pnas.1305814110)). Daily genes change in schizophrenia ([Seney 2019](https://doi.org/10.1038/s41467-019-11335-1)), and clock genes lose their rhythm in the striatum in psychosis ([Ketchesin 2023](https://doi.org/10.1016/j.biopsych.2022.08.013)). | Brain regions stay in step in both (depression +0.10, 0.01 to 0.19; psychosis -0.05, -0.19 to 0.09). In psychosis the brain’s shared time goes less with the hour of death (0.21 against 0.55), in Ketchesin’s donors. | Partly against | Weak: some other gene sets show the same, and it rests on 36 against 36 donors. |
| 40 | People differ in the overall strength of their rhythms ([Saint-Antoine 2025](https://doi.org/10.1101/2025.11.14.688559), preprint). | A person’s organs share a clock strength in sudden deaths and in sheep. The fat and skin of 680 living women do not show it. | Partly against | Open in living people: an effect less than half that size could be missed. |

## As expected (controls)

Twelve results came out as the literature predicts. They show that the reading works and belong in the methods or the supplement.

| # | Expected from the literature | What we found |
| --- | --- | --- |
| 41 | Rhythms are weaker in intensive care, in tissues ([Hollis 2022](https://doi.org/10.3389/fphys.2022.942704)) and in blood ([Maas 2020](https://doi.org/10.1097/CCM.0000000000004697), [Lachmann 2021](https://doi.org/10.1186/s13613-021-00833-5)). | Down to about half. |
| 42 | Organs share one order of hours, in mice ([Zhang 2014](https://doi.org/10.1073/pnas.1408886111)) and people ([Talamanca 2023](https://doi.org/10.1126/science.add0846)). | They do. |
| 43 | Most daily genes belong to one organ ([Zhang 2014](https://doi.org/10.1073/pnas.1408886111), [Ruben 2018](https://doi.org/10.1126/scitranslmed.aat8806)). | Two thirds of an organ’s daily programme is its own; a third is common to the organs. |
| 44 | One person’s tissues share a clock time (the premise of [Talamanca 2023](https://doi.org/10.1126/science.add0846)). | Seen in living women: skin sites agree at 0.63 (at most 0.42 for other genes), fat and skin at 0.53. A woman’s cultured blood cells do not share it (0.04). |
| 45 | The clock advances with the hours between two biopsies. | It does in fat and muscle. The time of day it implies lies within 2 h of the real one in 17 of 20 groups. |
| 46 | The rhythm is kept in the tumour’s stroma and mostly lost in its cancer cells. | The stroma stays in phase at 70 to 80 % of its normal strength. Cancer cells share less with the patient than their fibroblasts do, in 10 of 10 cancers. |
| 47 | MYC disrupts the clock of cancer cells ([Altman 2015](https://doi.org/10.1016/j.cmet.2015.09.003)). | It leaves 0.27 to 0.41 of the swing in three lines. |
| 48 | Blood cell counts change over the day ([Born 1997](https://doi.org/10.4049/jimmunol.158.9.4454)). | Most of blood’s daily signal is this changing mix: 25 to 30 % is left once it is removed. |
| 49 | Mistimed sleep disrupts blood’s daily genes ([Archer 2014](https://doi.org/10.1073/pnas.1316335111)). | Their programme falls to a third and moves by about 4 h, in the same data. |
| 50 | The clock runs on in dividing cells ([Matsuo 2003](https://doi.org/10.1126/science.1086271), mouse liver). | Regenerating mouse liver keeps its clock (0.93 against 0.95). Fast-dividing cancer cells are not less in time (560 patients). |
| 51 | Delay after death changes many genes ([Ferreira 2018](https://doi.org/10.1038/s41467-017-02772-x)). | It does not change the organs’ order (0.86 between short and long delays, as for random halves) or their differences in strength (at most 4 %). |
| 52 | Mammals share the clock’s machinery, and daily genes run inside single cells. | Read without hours, organ times match the timed ones in the baboon (error 0.45 h, with a clock learned in human tissue) and between mouse cell types (0.3 h). Daily genes of whole tissue also move inside single cell types, though weakly (0.12, 0.09 to 0.16, against 0.03). |

## Left out: undecided results and leads not to claim

None of these supports a conclusion yet, in either direction.

**Too few people, or the wrong controls**

- 24 of the 44 disease conditions.
- Heart failure, pulmonary hypertension, motor neuron disease and rheumatoid arthritis: the only controls are organ donors.
- Loss of an organ’s own daily genes in disease, psoriasis and intensive care.
- Mother and fetus in the placenta. Their macrophages match, but this was seen after the planned test had failed.
- How far one organ of one person departs from that person’s body time: at most 1 to 3 h, and not shown to be the clock.
- Season of death: no effect seen on the hours of lung, skin and oesophagus (66 summer against 53 winter donors), with little power.
- Fatal COVID-19 autopsies (23 donors, four organs): the only data we know of outside GTEx that could test row 1, and too few.

**Open questions behind solid results**

- Whether the clock of cancer cells runs in patients. In 1,175 cancer lines the clock’s pattern is there too, but a still state could give it.
- Whether the fetal pattern has a period of 24 h.
- Why organs with stronger clocks go more closely with the body (row 32). A damped oscillator fits, but so do other models.

**Leads, seen once or also shown by other genes**

- COPD: a body-wide weaker clock in GTEx was not found again in the lungs of living patients.
- Crohn’s disease: macrophages of the inflamed ileum look about 3 h late, but this rests on PER1, PER2 and NR1D1.
- Stress hormones: the clock is quieter in sudden deaths with a high glucocorticoid state. This is not seen in violent deaths.
- Age: internal time runs ahead of the hour of death in older donors. Living cohorts lean the other way.
- Tumours: those with fewer immune cells have a stronger stromal clock. This was not repeated.
- Oesophageal cancer cells: a strong shared signal that is not a clock.
- Organs rank alike by clock strength in human, baboon and sheep (0.39), but not in the mouse.

## What was checked, and what to check before citing

On 26 December 2026, all 636 headed results of the project were gone through, and the literature was searched by theme (about 130 searches, 120 papers looked up). Rows 12a and 23a to 23e were added on 27 December, after about 40 more searches and 30 more papers. Most papers were read as abstracts only, so each needs a full reading before it is cited.

**Already reported in part by others**

- Row 1: [Hollis 2022](https://doi.org/10.3389/fphys.2022.942704) compared intensive care with other deaths in the same GTEx donors. A clock that is only weaker gives about three quarters of their change. They did not read slow deaths or the order between organs.
- Row 4: [Johanns 2024](https://doi.org/10.1016/j.jhepr.2023.100948) found the clock genes kept in fatty liver.
- Row 12a: [del Olmo 2022](https://doi.org/10.1093/nargab/lqac097) found that the two layers of human skin, built of different cells, share two thirds of their daily genes.
- Row 17: [Civelek 2026](https://doi.org/10.3390/cimb48101009) found clock genes mutated at the background rate.
- Row 23c: [Jia 2024](https://doi.org/10.1093/cvr/cvae212) compared morning and afternoon in the same hearts.
- Row 33: [Manella 2021](https://doi.org/10.1038/s42255-021-00395-7) reported the smaller swing under daytime meals.
- Row 39: [Ketchesin 2023](https://doi.org/10.1016/j.biopsych.2022.08.013) reported the loss of rhythm in psychosis, in the same donors.

**Searched for and not found**

- Clock genes in two or more organs of one critically ill person, outside GTEx.
- The order of organs after brain death.
- A late clock in psoriatic plaques.
- Biopsies of two tissues from people working at night.
- Timed tissue studies in COPD, hypertension, bowel disease, eczema, kidney disease, Parkinson’s, Huntington’s, multiple sclerosis, endometriosis, sleep apnoea or osteoarthritis.
- Tumour clock strength against the benefit of a treatment.
- Human fetal organs, other than in a dish.
- The clock’s noise against its strength in tissue.
- The adrenal’s hour against other organs.
- What counts more for a daily gene: the organ or the cell type.
- Why organs differ in clock strength.
- The same cell type compared between organs with strong and weak clocks.
- Single cells with recorded hours from intensive care.

The search engine favours recent reviews, so an older study may have been missed.

**Word with care**

- Rows 9 and 29 go against two statements of the lab’s own 2023 paper.
- Row 3: compare diseases on the same genes. On all 14 clock genes, the other skin diseases lean 0.4 h late.
- Row 7: sizes read without recorded hours are cautious. A true loss of 30 % may read as 18 %.
- Row 8: after brain death the clock is as weak as in other ventilated donors, and weaker than in sudden deaths.
- Row 12a: cell types matter too (row 23b). The organ’s share also holds any difference between, say, the fibroblasts of two organs.
- Rows 23a to 23c: in the “healthy” single-cell collections, all hearts and more than half of the lungs and livers come from organ donors who had been on a ventilator.

**Not in the paper’s draft yet:** rows 4, 7, 11, 12a, 16, 17, 18, 20, 21 (in part), 22, 23a to 23e, 24, 25, 28, 29, 31, 34, 35, 37 and 39.

## Entry behind each row (`results_preliminary.md`)

| Row | Entries | In the draft? |
|---|---|---|
| 1 | A27, A293, A314, A547, A549, A554, A577 | in part (not the count of patterns) |
| 2 | A164, A233, A235, A380, A543, A546, A558; `manuscript/draft/table_phase_limits.tex` | yes |
| 3 | A347, A479, A542, A623 | yes |
| 4 | A582, A597, A600 | no |
| 5 | A240, A242-A244, A328 | yes |
| 6 | A138, A200, A207, A265, A267, A336 | yes |
| 7 | A618, A619, A622; design calculation of 2026-12-26 | no |
| 8 | A317, A319, A564 | yes |
| 9 | A101b, A231, A373 | yes |
| 10 | A441, A513, A536, A537 | yes |
| 11 | A594, A612 | no |
| 12 | A123, A123b | yes |
| 12a | A624, A632 (ventilated donors, 2026-12-28) | no |
| 13 | A254, A479, A542, A619 | yes |
| 14 | A275, A561-A563, A577 | yes |
| 15 | A488, A491, A523 | supplement |
| 16 | A581 | no |
| 17 | A222, A428, A433, A434 | no |
| 18 | A592, A602 | no |
| 19 | A257, A261, A587 | in part |
| 20 | A622 | no |
| 21 | A337, A342, A344, A353 | in part |
| 22 | design calculation of 2026-12-26 (`scouts_2026-12-26`) | no |
| 23 | A323, A548 | yes |
| 23a | A624 | no |
| 23b | A624, A625, A632 (single cells, 2026-12-28) | no |
| 23c | A626 | no |
| 23d | A627 | no |
| 23e | A628, A629 (working cells), A630 (agreement of an organ's cells), A631 (cell types of one organ, 2026-12-28) | no |
| 24 | A598 | no |
| 25 | A613 | no |
| 26 | A439 | yes |
| 27 | A191-A198, A427 | one clause |
| 28 | A220 | no |
| 29 | A208, A231, WP0 item 5 | no |
| 30 | A545, A555 | yes |
| 31 | A587, A603 | no |
| 32 | A383, A394 | yes |
| 33 | A322, A324 | figure |
| 34 | A146, A402c | no |
| 35 | A296, A299, A301, A303 | no |
| 36 | A395, A397, A407 | yes |
| 37 | A551, A606 | no |
| 38 | A565, A589 | in part (not the banks) |
| 39 | A568 | no |
| 40 | A336, A366, A368, A385b | yes |
| 41 | A549, A554, A558, A619 | control |
| 42 | A123, A293 | control |
| 43 | A612 | control |
| 44 | A251, A255 | control |
| 45 | A252, A256 | control |
| 46 | A387, A524 | control |
| 47 | A593 | control |
| 48 | A520 | control |
| 49 | A262 | control |
| 50 | A211, A411 | control |
| 51 | A325, A356 | control |
| 52 | A36, A41, A279, A611 | control |

**Left out.** Conditions without a verdict: A619. Only organ donors as controls: A619. An organ's own daily genes: A597, A612, A616, A617. Placenta:
A556. One person's organ departures: A259. Season: A300. Fatal COVID-19: A105, A109c. Cancer lines: A529, A532. Damped oscillator: calculation of 2026-12-26.
COPD: A545, A555. Crohn's macrophages: A560. Glucocorticoid state in sudden deaths: A551. Immune-poor tumours: A403, A416. Oesophageal cancer cells: A513.
Ranks of organs across species: A384, A394.

**Row 30.** The entry of A555 writes the lower bound as -0.05; the table gives -0.0448.

**Corrections made while checking.** The first version named Damato as first author of the glioblastoma paper; it is Gonzalez-Aponte (Cancer Cell 2025). It
also called row 4 "against": the literature is mostly about a tissue's own daily genes, which we could not decide, so it is "partly against".

**Rows 12a and 23a to 23e (2026-12-27).** Intervals written as value ± error in the entries are given here as 95 % intervals (1.96 errors). In A624 the
three parts are G, C and R; each organ is taken in units of the size of its own programme, so the 70 % says which genes and at what hour, not how
strong the organ's clock is: rows 12a and 23 are two separate facts. Whether the same cell type swings more in an organ with a stronger clock is row 23e
(percentages: 2 ** s, s being the slope of log size on log strength; 0.10 [-0.25, 0.45] for supporting cells, 0.10 [-0.25, 0.50] for working cells, 0.80 [0.20, 1.35]
for working cells in mice). Genes that all cells make go partly with the clock (32 % more, 4 to 68 %), but this was seen after the test (post hoc). Donors of the single-cell collections, by origin: `A626_cells_of_the_day/scripts/settings.py` (organ donors: hearts 50 of 50, lungs 156 of 211 with
known origin, livers 44 of 80).

**Literature behind them.** Read in full text for the statements used: Carmona-Alcocer 2026, Yang 2026, He 2018, del Olmo 2022, Dobreva 2020, Duan 2024.
Abstract only: Mure 2018, Auerbach 2026, Jia 2024, Haspel 2014, Williams 2018, Littleton 2020. Of use when the section is written, not in the table:

- *Why organs differ:* BMAL1 binds mostly at different places, < 6 % of its peaks being common to mouse liver, kidney and heart
  ([Beytebiere 2019](https://doi.org/10.1101/gad.322198.118)), but whole organs were compared, so cell types are not told apart. Feeding in liver, sodium in kidney, and
  tissue factors beside the clock at the same enhancers ([Yeung 2018](https://doi.org/10.1101/gr.222430.117), the lab's own paper). Models of the clock itself need
  other feedback loops in other tissues ([Pett 2018](https://doi.org/10.26508/lsa.201800078)).
- *Surroundings and clock strength:* stiffness in the breast epithelium ([Yang 2017](https://doi.org/10.1038/ncomms14287)); actin and cell-matrix contact
  ([Xiong 2022](https://doi.org/10.1242/jcs.260094)); acidity in macrophages ([Knudsen-Clark 2024](https://doi.org/10.1038/s44319-024-00288-2)).
- *Cell types of one organ, mouse:* the clock of hepatocytes shapes the rhythms of the liver's other cells ([Guan 2020](https://doi.org/10.1126/science.aba8984)); glia of the
  cortex have cell-type-specific programmes ([Sheehan 2025](https://doi.org/10.1038/s41593-025-02067-1)); two more liver studies
  ([Veltri 2026](https://doi.org/10.1177/07487304261453628), [Tong 2026](https://doi.org/10.1093/gpbjnl/qzag050)).
- *To read before row 23c is written up:* a preprint reports a loss of order in some cell types only of diseased human hearts
  ([Zhang 2026](https://doi.org/10.64898/2026.10.18.759931); abstract only, data not checked).
