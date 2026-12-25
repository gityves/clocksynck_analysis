# A622: how an abstract is read

Fixed 2026-12-26, before any abstract was sorted. Every abstract of `output/screen/part_XX.txt` gets one line of JSON in
`output/screen/read_XX.jsonl`, also when it is left out.

## Does it count?
`"include": "yes"` only if all three hold:
1. **Material from people who have a disease or condition** (tissue, blood cells, hair, swabs, organs after death, or cells grown from
   these people). Not: animals only, commercial cell lines only.
2. **Clock genes measured there**: RNA or protein of at least one core clock gene (CLOCK, BMAL1/ARNTL, NPAS2, PER1-3, CRY1-2,
   NR1D1/2 (REV-ERB), RORA/B/C, DBP, TEF, HLF, NFIL3, CIART, BHLHE40/41 (DEC1/2), TIMELESS, CSNK1D/E), a reporter of the clock, or
   daily rhythms of RNA across many genes.
3. **A comparison** with people without the disease, with unaffected tissue of the same people, or between stages or severity of it.

`"include": "no"` otherwise. In particular: cancer; genotypes or DNA methylation only; hormones, temperature, sleep or behaviour only;
healthy people under an experiment (sleep loss, shift work, jet lag, light, diet, fasting); healthy ageing; drug effects without a
comparison with healthy people; reviews; mouse work that adds no measurement in patients.
`"include": "unclear"` if the abstract does not say (for example "clinical samples" without more). Say why in `why`.

Obesity, insulin resistance, smoking, sleep apnoea, insomnia, addiction, infection, critical illness, infertility and complications of
pregnancy count as conditions.

## What to write down
One JSON object per abstract, on one line, with these keys:

| key | values |
|---|---|
| `id` | the number after `###` |
| `include` | `yes`, `no`, `unclear` |
| `why` | for `no` and `unclear`: at most 8 words; for `yes`: `""` |

and only for `yes` and `unclear`:

| key | values |
|---|---|
| `disease` | short name, e.g. `type 2 diabetes` |
| `group` | one of: `metabolic`, `liver`, `heart and vessels`, `lung and airways`, `gut`, `skin`, `joint, bone, muscle`, `kidney and bladder`, `mood and psychosis`, `neurodegeneration`, `other brain and nerve`, `sleep disorder`, `reproduction and pregnancy`, `infection and critical illness`, `autoimmune, systemic`, `eye`, `addiction`, `other` |
| `material` | `tissue`, `blood`, `cultured cells`, `hair, swab or other` |
| `tissue` | which one, e.g. `subcutaneous fat`, `leukocytes`, `skin fibroblasts` |
| `compared_with` | `people without it`, `own unaffected tissue`, `stages or severity` |
| `readout` | `few genes, RNA`, `genome-wide RNA`, `protein`, `reporter`, `several`, `not stated` |
| `hours` | `series in the same people`, `several hours, different people`, `time of death`, `one hour`, `culture series`, `not stated` |
| `n_cases`, `n_controls` | numbers as written in the abstract, else `null` |
| `result` | `changed`, `unchanged`, `mixed` (about the clock genes or rhythms in the patients' material) |
| `kinds` | list, one or more of: `level` (more or less RNA or protein), `strength` (amplitude, robustness of the rhythm), `count` (fewer or more rhythmic genes), `hour` (phase shift), `period`, `coordination` (clock genes no longer move together), `not stated` |
| `genes_down`, `genes_up` | clock genes the abstract says are lower / higher in the patients (official symbols; `[]` if none named) |
| `reuse` | `true` if the human data are public data of others, analysed again, else `false` |
| `quote` | the sentence, or part of a sentence, that states the finding **in the patients' material**, copied letter by letter from the abstract, at most 45 words |

## Rules
- Use the abstract only. Nothing from memory, nothing guessed: `not stated` or `null` is a good answer.
- `hours`: `one hour` only if the abstract says so (e.g. "in the morning"). A single biopsy without an hour is `not stated`.
- `result` is about what was found, not about what the title promises. A trend that is not significant is `unchanged`.
- A paper with mice and patients is judged by its patients' part only.
- `quote` must be a contiguous piece of the abstract's text: it is checked by a program.
