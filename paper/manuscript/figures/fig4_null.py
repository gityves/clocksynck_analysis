"""Companion gene-set values behind Figure 4: recomputes, with the scoring scripts' own seeds and functions
(`common.development.l1_test` logic), the C of the 200 expression-matched and 200 responsive pseudo-clock sets of each
readout, and checks them against the stored l1.csv (C, matched_q95, responsive_q95).

Writes data/fig4_null.csv (test, family, set, C) and data/fig4_C.csv (test, n, C, p, matched_q95, responsive_q95,
half_size_C, half_size_q05, three_quarter_C, three_quarter_q05, checks). Public data only.
    python fig4_null.py     (1 thread, a few minutes)
"""
import numpy as np
import pandas as pd

from fetal_samples import EXP, WF, _loaded, dev
from clocksync.paired import pseudo_waveforms

# (label, folder, script, test, seed, feasibility file, feasibility columns)
CASES = [(t, "A243_fetal_organs_pooled", "score_a243", t, 243, "feasibility_passrates.csv", ("median_stat", "stat_q05"))
         for t in ("lung:all", "liver:all", "heart:all", "kidney:all")]
CASES += [(t, "A328_fetal_running_loop", "score_a328a", t, 328, "power_a/passrates.csv", ("median_C", "C_q05"))
          for t in ("dv:all", "dv:core", "dv:early", "dv:late")]
CASES += [(t, "A242_fetal_adrenal_replication", "score_a242", t, 242, "feasibility_passrates.csv", ("median_C", "C_q05"))
          for t in ("all", "early", "late", "schroder")]
CASES += [(t, "A244_fetal_adrenal_classes", "score_a244", t, 244, "feasibility_passrates.csv", ("median_stat", "stat_q05"))
          for t in ("cortex", "medulla")]
N_PSEUDO = 200


def setup(script, folder, test):
    m, counts, obs = _loaded(folder, script)
    if script == "score_a328a":
        names = list(m.WAVEFORMS)
        return counts, obs[m.rows(obs, test)], m.cov, m.WAVEFORMS[test], names.index(test), "stage"
    l1, _ = m.tests(obs)
    rows, cov, *strata = l1[test]
    return counts, obs[rows], cov, getattr(m, "WF", WF), list(l1).index(test), (strata[0] if strata else None)


def main():
    null, summary = [], []
    for label, folder, script, test, seed, fe, (cm, cq) in CASES:
        counts, obs, cov, wf, j, strata = setup(script, folder, test)
        genes = list(wf.genes)
        tab, _ = dev.adjust(dev.table(counts, obs, genes), genes, cov)
        c_obs, _, _ = dev.coherence(tab, wf)
        lm = dev.log_mean(counts.loc[obs.index], obs.depth)
        q = {}
        for k, kind in enumerate(("matched", "responsive"), 1):
            rng = np.random.default_rng([seed, 1, j, k])
            vals = []
            for s, w in enumerate(pseudo_waveforms(lm, N_PSEUDO, rng, wf, kind)):
                t, _ = dev.adjust(dev.table(counts, obs, w.genes), w.genes, cov)
                vals.append(dev.coherence(t, w)[0])
                null.append(dict(test=label, family=kind, set=s, C=vals[-1]))
            q[kind] = np.quantile(vals, .95)
        stored_file = {"score_a243": "A243_fetal_organs_pooled/output/l1.csv", "score_a328a": "A328_fetal_running_loop/output/score_a/l1.csv",
                       "score_a242": "A242_fetal_adrenal_replication/output/l1.csv",
                       "score_a244": "A244_fetal_adrenal_classes/output/l1.csv"}[script]
        st = pd.read_csv(EXP / stored_file).set_index("test").loc[test]
        feas = pd.read_csv(EXP / folder / "output" / fe).set_index(["test", "setting"])
        row = dict(test=label, n=len(obs), C=st.C, p=st.p, matched_q95=st.matched_q95, responsive_q95=st.responsive_q95)
        for tag, s in (("half_size", "a0.5"), ("three_quarter", "a0.75")):
            key = (test, s)
            row[f"{tag}_C"], row[f"{tag}_q05"] = (feas.loc[key, cm], feas.loc[key, cq]) if key in feas.index else (np.nan, np.nan)
        row.update(C_recomputed=c_obs, matched_q95_recomputed=q["matched"], responsive_q95_recomputed=q["responsive"],
                   ok=bool(np.isclose(c_obs, st.C, atol=1e-6) and np.isclose(q["matched"], st.matched_q95, atol=1e-6)
                           and np.isclose(q["responsive"], st.responsive_q95, atol=1e-6)))
        summary.append(row)
        print(f"{label:10s} C {st.C:.4f}/{c_obs:.4f}  matched q95 {st.matched_q95:.4f}/{q['matched']:.4f}  "
              f"responsive q95 {st.responsive_q95:.4f}/{q['responsive']:.4f}  ok {row['ok']}", flush=True)
    pd.DataFrame(null).to_csv("data/fig4_null.csv", index=False)
    pd.DataFrame(summary).to_csv("data/fig4_C.csv", index=False)


if __name__ == "__main__":
    main()
