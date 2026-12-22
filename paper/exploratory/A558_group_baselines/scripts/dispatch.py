"""A558: what is left, longest first, with a fixed number of runs at a time (each of 4 workers), whichever process started them.

    python dispatch.py --slots 7 [--dry]

Start it with OMP_NUM_THREADS=1 (and OPENBLAS, MKL): otherwise every worker takes several threads.
A run is left when it is neither finished ("ok" in jobs.tsv) nor running (a live state file). Runs of the lanes it replaces are counted.
A failed run is not repeated: it is listed at the end.
"""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
LOGS, SCRIPT = ROOT / "paper/results/logs", "paper/exploratory/A558_group_baselines/scripts/a558.py"
START = "2026-12-22 11:15"
LONGEST_FIRST = ["gtex_htn", "brain_death", "gtex_copd", "gtex_depression", "gtex_t2d", "gtex_ihd", "gtex_smoking", "intensive_care_cal02",
                 "gtex_htn_cal02", "gtex_obese", "gtex_obese_auto", "age", "gtex_obese_cal02", "slow_deaths", "lung_natri_ild",
                 "lung_natri_ild_cal02", "lung_hlca_fibrotic", "masld_d2", "heart_dcm_healthy_pooled", "heart_dcm_healthy_pooled_cal02",
                 "ckd_kpmp", "ckd_kpmp_cal02", "heart_myocarditis_cal02", "islets_t2d", "endometriosis", "skin_ad", "skin_ad_nonlesional",
                 "ia_crohn_cal02", "islets_t2d_cal02", "heart_myocarditis", "heart_dcm_healthy", "heart_dcm", "mouse_feeding", "mouse_blko",
                 "mouse_blko_free", "intensive_care", "crohn_inflamed", "crohn_uninflamed", "crohn_all", "ia_crohn", "taurus_groups", "gse266616"]
WORK = [("after", "contrasts")] + [(v, d) for d in LONGEST_FIRST for v in ("before", "after")]


def key(arguments: str) -> tuple:
    words = arguments.split()
    return ("after", "contrasts") if words[0] == "contrasts" else (words[words.index("--version") + 1], words[words.index("--designs") + 1])


def finished() -> dict:
    """run -> status."""
    out = {}
    for line in (LOGS / "jobs.tsv").read_text().splitlines()[1:]:
        cells = line.split("\t")
        if cells[0] > START and cells[7].endswith("a558.py"):
            out[key(cells[8])] = cells[2]
    return out


def running() -> set:
    """Runs whose a558.py process is alive (from /proc, so a run that has not written its state file yet counts)."""
    out = set()
    for entry in Path("/proc").iterdir():
        if entry.name.isdigit():
            try:
                words = (entry / "cmdline").read_bytes().decode().split("\0")
            except OSError:
                continue
            if "a558.py" in " ".join(words) and "paper/common/run.sh" in words and "bash" in words[0]:
                at = next(i for i, w in enumerate(words) if w.endswith("a558.py"))
                out.add(key(" ".join(words[at + 1:])))
    return out


def start(run: tuple) -> None:
    version, design = run
    env = os.environ | dict(PYTHONPATH=str(Path.home() / f".cache/a558/{version}/src"), RUN_CAP_GB="10",
                            RUN_LOG_NAME="a558_contrasts" if design == "contrasts" else f"a558_{version}_{design}")
    stage = ["contrasts"] if design == "contrasts" else ["run", "--version", version, "--designs", design]
    subprocess.Popen(["bash", "paper/common/run.sh", SCRIPT, *stage, "--jobs", "4"], cwd=ROOT, env=env, start_new_session=True,
                     stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(time.strftime("%H:%M:%S"), "start", *run, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--slots", type=int, default=7)
    parser.add_argument("--dry", action="store_true")
    a = parser.parse_args()
    started = set()
    while True:
        done, now = finished(), running()
        left = [run for run in WORK if run not in done and run not in now and run not in started]
        if a.dry:
            sys.exit(f"running {sorted(now)}\nfinished {len(done)}; left {len(left)} of {len(WORK)}: {left}")
        for run in left[:max(0, a.slots - len(now))]:
            start(run)
            started.add(run)
        if not left and not now:
            break
        time.sleep(20)
    lost = [run for run in WORK if finished().get(run) != "ok"]
    print(time.strftime("%H:%M:%S"), "all runs ended; not ok:", lost, flush=True)
