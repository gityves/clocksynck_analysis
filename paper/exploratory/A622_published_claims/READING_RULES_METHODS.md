# A622: how the passages of a full text are read

For each paper of `output/extracts/ex_XX.txt` one line of JSON in `output/extracts/m_XX.jsonl`. Only the **clock genes or rhythms of RNA in the
patients' own material** matter (tissue, blood, cells grown from patients); mice and cell lines are ignored. The header of each paper names the
disease and the material that is meant.

| key | values |
|---|---|
| `id` | the number after `###` |
| `hours` | when the patients' material was taken: `series in the same people` (the same persons sampled at two or more clock hours), `different people at different hours` (each person once, and the hour of each sample is known and used), `one hour` (all at one hour or in a window of at most 3 hours), `wide window` (a window of more than 3 hours that is stated but not used), `time of death` (post-mortem, hour of death used), `culture series` (cells sampled or recorded over hours after synchronisation), `not stated` |
| `n_hours` | number of different hours per person or per group (integer); `1` for one hour; `null` if not stated or a continuous recording |
| `hours_quote` | words of the text that say it; `""` if not stated |
| `n_cases`, `n_controls` | people with the disease / comparison people in whom the clock genes were measured (integers), else `null` |
| `n_quote` | words of the text that give these numbers; `""` if none |
| `rhythm` | `between groups`: a test compares amplitude, phase, period, fit or the interaction of hour and group **directly between patients and comparison people**; `within each group`: the rhythm was tested or judged in each group on its own and the results set side by side ("rhythmic in controls, not in patients"); `levels only`: only more or less RNA or protein was compared; `not clear` |
| `rhythm_quote` | words of the text that show it (the test, or the statement of the result) |
| `platform` | `qPCR`, `microarray`, `RNA-seq`, `single-cell RNA-seq`, `protein`, `reporter`, `other`; several joined by ` + ` |
| `data` | list of accession numbers of **human patient data** in which the clock genes were read, each as `"GSE12345 own"` or `"GSE12345 others"` (public data of others analysed again); `[]` if none |

Rules
- Use only the text given. If it does not say, write `not stated`, `not clear` or `null`: that is a good answer.
- Several cohorts or materials: take the one named in the header; if there are several of it, the largest.
- Quotes are copied letter by letter from the text given, one contiguous piece, at most 40 words. A program checks them.
- "Samples were collected in the morning after an overnight fast" is `one hour`. "During surgery" without an hour is `not stated`.
- Two hours in the same people (for example 8:00 and 20:00) is `series in the same people` with `n_hours` 2.
- A two-way ANOVA with group and time counts as `between groups` only if the text reports or names the interaction, or a comparison of
  amplitude, phase or period between the groups; differences at single hours are `levels only`.
