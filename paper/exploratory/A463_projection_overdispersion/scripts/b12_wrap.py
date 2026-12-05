"""Thin launcher of the A463b stage B claims: routes the original script's outputs to
`output/stageB/<claim>/{E0,E1_est}[_scrambled_check]/` and passes every other flag through unchanged.

    python b12_wrap.py <claim> [--extra-poisson none|estimate] [--scramble] [original flags: --jobs, --n-sets, --n-rep, --check]
claims: b1_a294 (A294b), b2_a271 (A271 Part B: A104 rho and companions), b2_a291 (A291 ceiling).
`--scramble` (code check only) permutes counts within compartment; no statistic of a scrambled run is read.
"""
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(HERE))
from b12_common import out_dir  # noqa: E402

CLAIMS = {"b1_a294": EXP / "A294_floor/scripts/score_a294.py",
          "b2_a271": EXP / "A271_responsive_companions/scripts/score_a271_a104.py",
          "b2_a291": EXP / "A291_attenuation/scripts/score_a291.py"}


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    claim = argv.pop(0)
    ep = argv[argv.index("--extra-poisson") + 1] if "--extra-poisson" in argv else "none"
    out = out_dir(claim, ep, "--scramble" in argv)
    path = CLAIMS[claim]
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    sys.argv = [str(path), "--out", str(out)] + argv
    mod.main()
    if claim == "b1_a294" and (out / "tissues.csv").exists():
        from b_a294_derived import derived
        derived(out)


if __name__ == "__main__":
    main()
