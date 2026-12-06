"""Audit Part 2.5: time of a compass run on the profiling cohort (30 compartments x 150 donors, 1,500 non-clock genes),
stage by stage: fast mode measured (1 and 3 workers), paper mode measured through the stage-2 clock gate and
EXTRAPOLATED beyond it (not a measurement).

Basis per stage (column `paper_basis`):
    measured        paper-mode profile (`profile_compass.py --mode paper --stop-after "stage 2: gate on the gene sets"`)
    fast + delta    fast-mode stage time (1 worker, measured) plus the extra work of paper mode priced at the unit costs
                    of `bench_units.py` / `bench_units2.py`: sum over the stage's repeated operations of
                    (paper count - fast count) x unit cost; counts from `compass.SETTINGS`
    model           unit costs x counts (the real-shape null, which fast mode does not run)
    calibrated      the gene-set loops: unit-cost model x (fast measured / fast model), i.e. the model's error in fast
                    mode carried over (the fast-mode check is printed)
    fast x ratio    fast-mode stage time x (paper units / fast units) (the arrangement: one unit = one relabelling)
The profiling run made no stage-4 call, so the shape bracket and the core-loop bootstraps (which run on called axes only)
did not run; they are priced separately for 3 called compartments (the planted changes) and not added to the totals.
`fast_model_s` is the unit-cost model's prediction of the fast-mode stage (a check of the model against the measurement).

    python extrapolate_paper.py   ->  output/profile/paper_extrapolation.csv, output/profile/paper_extrapolation.txt
"""

import importlib

import pandas as pd

from common import OUT

C = importlib.import_module("clocksync.compass")
P = OUT / "profile"
F, PP = C.SETTINGS["fast"], C.SETTINGS["paper"]
SETS = {"fast": 2 * F["gene_sets"], "paper": 2 * PP["gene_sets"]}
N_PROF = {"fast": F["bracket"], "paper": 30}  # waveform.panel(k=None) has 30 profiles
N_CALLED = 3  # assumed number of called compartments for the bracket and core-loop bootstraps


def unit(tab, name):
    v = tab.loc[tab.unit == name, "seconds"]
    if len(v) != 1:
        raise KeyError(name)
    return float(v.iloc[0])


def stage(st, prefix, exact=False):
    m = st[st.msg == prefix] if exact else st[st.msg.str.startswith(prefix)]
    return float(m.wall_s.sum()) if len(m) else 0.0


def main():
    u1, u2 = pd.read_csv(P / "bench_units.csv"), pd.read_csv(P / "bench_units2.csv")
    speed = float(pd.read_csv(P / "proto_gate_index.csv").speedup.min())
    f1, f3 = pd.read_csv(P / "fast_j1_stages.csv"), pd.read_csv(P / "fast_j3_stages.csv")
    pp = pd.read_csv(P / "paper_j1_to_gatesets_stages.csv")
    h1 = pd.read_csv(P / "fast_j1.csv", index_col=0)
    summ = (P / "fast_j1_summary.txt").read_text()
    order = [ln for ln in summ.splitlines() if ln.strip().startswith("Organ order")]
    arr_sets = bool(order) and "matched" in order[0]
    U = {k: unit(u1, n) for k, n in dict(
        build="dataset_build (one gene set)", gate_fixed="gate fixed cost (n_perm 0)", gate_pp="gate per permutation",
        con_fixed="contrast fixed cost (n_perm 0, arm gates included)", con_pp="contrast per permutation",
        gs_fixed="gene-set contrast fixed cost", gs_pp="gene-set contrast per permutation",
        sh_pp="shared_time per permutation").items()}
    U.update({k: unit(u2, n) for k, n in dict(
        boot="main contrast per bootstrap", one_fixed="one-target contrast fixed cost",
        one_pp="one-target contrast per permutation", spike="spike + rebuild (one refine_mde job)",
        drop="drop bootstrap pair", sn_fixed="shape-null data set fixed cost", sn_pp="shape-null data set per permutation",
        fit_pb="fit per bootstrap", sh_set30="shared time per gene set (30 permutations)").items()})
    h = lambda n: float(h1.wall_s.get(n, 0.0))
    n_contam = int(h1.n_calls.get("stages.contamination_reach", 0))
    contam_ratio = (PP["contamination_rep"] * PP["gene_set_perm"]) / (F["contamination_rep"] * F["gene_set_perm"])
    refine_job = {m: U["spike"] + U["one_fixed"] + max(50, s["perm"] // 5) * U["one_pp"] for m, s in (("fast", F), ("paper", PP))}
    n_refine = h("_refine_mde") / refine_job["fast"]
    arr_units = {m: (s["rho_perm"] + 1) + (SETS[m] * (s["gene_set_perm"] + 1) if arr_sets else 0)
                 for m, s in (("fast", F), ("paper", PP))}
    gs_gate = lambda m, s: SETS[m] * (U["build"] + U["gate_fixed"] + s["gate_perm"] * U["gate_pp"])
    gs_con = lambda m, s: SETS[m] * (U["build"] + U["gs_fixed"] + s["gene_set_perm"] * U["gs_pp"])
    sh_sets = lambda m, s: SETS[m] * (U["sh_set30"] + (s["gene_set_perm"] - 30) * U["sh_pp"])
    rows = []

    def add(name, prefix, paper_s, basis, jobs, exact=False, model_fast=float("nan"), gate_perm=0.0, con_perm=0.0):
        rows.append(dict(stage=name, fast_j1_s=stage(f1, prefix, exact), fast_j3_s=stage(f3, prefix, exact),
                         fast_model_s=model_fast, paper_s=paper_s, paper_basis=basis, n_jobs_honoured=jobs,
                         paper_gate_perm_s=gate_perm, paper_contrast_perm_s=con_perm))

    for name, pre in (("inputs, gene sets drawn", "inputs read"), ("anchors", "30 compartments"),
                      ("stage 1: pattern (2 x C null, own iota, gene sets)", "stage 1: pattern"),
                      ("stage 1: iota", "stage 1: iota")):
        add(name, pre, stage(pp, pre), "measured", "no")
    add("stage 2: gate", "stage 2: gate", stage(pp, "stage 2: gate", True), "measured", "no", exact=True,
        gate_perm=PP["gate_perm"] * U["gate_pp"])
    cal = lambda pre, mf: stage(f1, pre) / mf  # fast measured / fast model
    cg = cal("stage 2: gate on", gs_gate("fast", F))
    add("stage 2: gate on the gene sets", "stage 2: gate on", gs_gate("paper", PP) * cg, "calibrated", "yes",
        model_fast=gs_gate("fast", F), gate_perm=SETS["paper"] * PP["gate_perm"] * U["gate_pp"] * cg)
    f = stage(f1, "stage 3: reading")
    add("stage 3: reading (fit, bootstraps)", "stage 3: reading", f + (PP["fit_boot"] - F["fit_boot"]) * U["fit_pb"],
        "fast + delta", "no")
    f = stage(f1, "stage 3: shared time")
    d = ((PP["gate_perm"] - F["gate_perm"]) * U["sh_pp"] + sh_sets("paper", PP) - sh_sets("fast", F)
         + h("stages.contamination_reach") * (contam_ratio - 1))
    add(f"stage 3: shared time, gene noise, contamination ({n_contam} checks, x{contam_ratio:.1f} in paper)",
        "stage 3: shared time", f + d, "fast + delta", "gene sets only")
    add("stage 4: labels", "stage 4", stage(f1, "stage 4", True), "as fast", "no", exact=True)
    f = stage(f1, "stage 4: contrast (")
    add("stage 4: contrast (permutations, bootstraps, 2 arm gates)", "stage 4: contrast (",
        f + (PP["perm"] - F["perm"]) * U["con_pp"] + (PP["boot"] - F["boot"]) * U["boot"], "fast + delta", "no",
        model_fast=U["con_fixed"] + F["perm"] * U["con_pp"] + F["boot"] * U["boot"],
        con_perm=PP["perm"] * U["con_pp"])
    cc = cal("stage 4: contrast on", gs_con("fast", F))
    add("stage 4: contrast on the gene sets", "stage 4: contrast on", gs_con("paper", PP) * cc, "calibrated", "yes",
        model_fast=gs_con("fast", F), con_perm=SETS["paper"] * PP["gene_set_perm"] * U["gs_pp"] * cc)
    f = stage(f1, "stage 4: detection limits")
    add(f"stage 4: detection limits ({n_refine:.0f} planted re-reads) and per-arm reads", "stage 4: detection limits",
        f + n_refine * (refine_job["paper"] - refine_job["fast"]), "fast + delta", "re-reads only",
        model_fast=n_refine * refine_job["fast"], con_perm=n_refine * max(50, PP["perm"] // 5) * U["one_pp"])
    f = stage(f1, "stage 4: arrangement")
    add(f"stage 4: arrangement (gene sets read: {arr_sets})", "stage 4: arrangement",
        f / arr_units["fast"] * arr_units["paper"], "fast x ratio", "no")
    f = stage(f1, "stage 4: shape bracket")
    add("stage 4: shape bracket and core loop (no call: core-loop contrast only)", "stage 4: shape bracket",
        f + (PP["bracket_perm"] - F["bracket_perm"]) * U["con_pp"], "fast + delta", "no",
        con_perm=PP["bracket_perm"] * U["con_pp"])
    sn = PP["shape_null"] * (U["sn_fixed"] + PP["bracket_perm"] * U["sn_pp"])
    rows.append(dict(stage="stage 4: real-shape null (paper mode only)", fast_j1_s=0.0, fast_j3_s=0.0,
                     fast_model_s=0.0, paper_s=sn, paper_basis="model", n_jobs_honoured="yes", paper_gate_perm_s=0.0,
                     paper_contrast_perm_s=PP["shape_null"] * PP["bracket_perm"] * U["sn_pp"]))
    add("stage 5 and finish", "stage 5", stage(f1, "stage 5") + stage(f1, "done"), "as fast", "no")
    tab = pd.DataFrame(rows)
    reread = {m: U["build"] + U["one_fixed"] + s["bracket_perm"] * U["one_pp"] for m, s in (("fast", F), ("paper", PP))}
    calls = pd.DataFrame([
        dict(stage=f"if {N_CALLED} compartments are called: shape bracket", fast_model_s=N_CALLED * N_PROF["fast"] * reread["fast"],
             paper_s=N_CALLED * N_PROF["paper"] * reread["paper"], paper_basis="model", n_jobs_honoured="yes"),
        dict(stage="if any compartment is called: core-loop bootstraps", fast_model_s=F["drop_boot"] * U["drop"],
             paper_s=PP["drop_boot"] * U["drop"], paper_basis="model", n_jobs_honoured="no")])
    out = pd.concat([tab, calls], ignore_index=True)
    out["paper_h"] = out.paper_s / 3600
    out.to_csv(P / "paper_extrapolation.csv", index=False)

    par = tab.n_jobs_honoured != "no"
    tot = {k: tab[k].sum() for k in ("fast_j1_s", "fast_j3_s", "paper_s")}
    paper8 = tab.paper_s[~par].sum() + tab.paper_s[par].sum() / 8
    gate_s, con_s = tab.paper_gate_perm_s.sum(), tab.paper_contrast_perm_s.sum()
    # gene-set contrasts' fixed cost: about 0.9 of it is the host EM at its cap (0.94 matched, 0.88 responsive set,
    # bench_setfit_cprofile.txt: 16.9 of 18.0 s and 7.7 of 8.8 s); the clock's host fits converge (one-target contrast,
    # hosts included, 0.09 s)
    em_s = SETS["paper"] * U["gs_fixed"] * cc * 0.9
    cut = gate_s * (1 - 1 / speed) + con_s * 0.71 + em_s
    txt = "\n".join([
        "EXTRAPOLATION beyond the stage-2 clock gate (paper mode): unit costs x counts on top of measured fast stages.",
        f"fast mode, measured: {tot['fast_j1_s']:.0f} s on 1 worker ({tot['fast_j1_s'] / 60:.0f} min), "
        f"{tot['fast_j3_s']:.0f} s on 3 workers ({tot['fast_j3_s'] / 60:.0f} min)",
        f"paper mode, estimated: {tot['paper_s'] / 3600:.1f} CPU-hours (no call); with {N_CALLED} called compartments "
        f"+{calls.paper_s.sum() / 3600:.1f} h",
        f"paper mode on 8 workers (stages that honour n_jobs divided by 8; partly-parallel stages counted as fully "
        f"parallel, so a lower bound): {paper8 / 3600:.1f} h",
        f"paper-mode gate permutations: {gate_s / 3600:.1f} h; contrast permutations: {con_s / 3600:.1f} h; gene-set "
        f"contrasts' fixed cost above the clock's: {em_s / 3600:.1f} h",
        f"saved by the index-based gate null (measured speed-up {speed:.1f}): {gate_s * (1 - 1 / speed) / 3600:.1f} h; by "
        f"removing the np.isin share of contrast permutations (71 %, estimated): {con_s * 0.71 / 3600:.1f} h; by "
        f"converged gene-set host fits (0.9 of their fixed cost, estimated): {em_s / 3600:.1f} h; together "
        f"{cut / 3600:.1f} h -> {(tot['paper_s'] - cut) / 3600:.1f} CPU-hours",
        f"model check, fast mode: gene-set gate {tab.fast_model_s[5]:.0f} s modelled vs {tab.fast_j1_s[5]:.0f} s "
        f"measured; gene-set contrasts {tab.fast_model_s[10]:.0f} vs {tab.fast_j1_s[10]:.0f} s; main contrast "
        f"{tab.fast_model_s[9]:.0f} vs {tab.fast_j1_s[9]:.0f} s",
        f"counts backed out of the fast profile: planted re-reads {n_refine:.1f}; contamination checks {n_contam}; "
        f"arrangement gene sets read: {arr_sets}", "", out.round(1).to_string(index=False)])
    (P / "paper_extrapolation.txt").write_text(txt)
    print(txt)


if __name__ == "__main__":
    main()
