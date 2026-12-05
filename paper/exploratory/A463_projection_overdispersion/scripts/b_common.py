"""Shared plumbing of the stage B wrappers (b_b3.py, b_b4.py, b_b5.py): the `--extra-poisson` flag, the output tree and the switch."""
from __future__ import annotations

import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
STAGEB = HERE.parent / "output" / "stageB"
A401 = PAPER / "exploratory" / "A401_cancer_timekeeping" / "scripts"
A388 = PAPER / "exploratory" / "A388_malignant_tumour_host" / "scripts"
for p in (str(HERE), str(A401)):
    if p not in sys.path:
        sys.path.insert(0, p)


def add_args(ap):
    ap.add_argument("--extra-poisson", choices=("none", "estimate"), required=True,
                    help="none = E0 (shipped), estimate = E1_est; same code, seeds and companion sets")
    ap.add_argument("--check", action="store_true", help="scrambled-data code check (safe in either mode); outputs go to <mode>_check/")


def setup(args, claim: str) -> Path:
    """Install the switch here and in every worker (fork inherits it; loky via PYTHONPATH + env); return the output directory."""
    out = STAGEB / claim / (args.extra_poisson + ("_check" if args.check else ""))
    out.mkdir(parents=True, exist_ok=True)
    os.environ["A463B_EXTRA_POISSON"] = args.extra_poisson
    os.environ["A463B_EP_LOG"] = str(out / "ep_log")
    sc = str(HERE / "_sc")
    os.environ["PYTHONPATH"] = os.pathsep.join(p for p in (sc, os.environ.get("PYTHONPATH", "")) if p)
    import ep_patch
    ep_patch.install(args.extra_poisson)
    return out


def link(dest: Path, src: Path):
    if not dest.exists() and not dest.is_symlink():
        dest.symlink_to(src)
