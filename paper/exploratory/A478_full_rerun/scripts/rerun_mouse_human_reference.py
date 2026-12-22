"""The A478 mouse rows (c1, c1_free, c2) on the current clocksync with the human GTEx reference (the paper's choice: does a clock learned
from human tissues read another species?), beside `rerun.py <row> --out output_mouse` (mouse reference, the package default).

    python rerun_mouse_human_reference.py <row> --jobs 4 --out output_mouse_human_reference
"""
import runpy
import sys
from pathlib import Path

import clocksync.compass  # noqa: F401
from clocksync.waveform import gtex


def human():
    human.used = True
    return gtex()


human.used = False
module = sys.modules["clocksync.compass.prepare"]  # `import ... as` would give the function of the same name
assert callable(module.mouse) and hasattr(module, "prepare")
module.mouse = human  # the reference that `species="mouse"` loads
sys.argv[0] = str(Path(__file__).with_name("rerun.py"))
runpy.run_path(sys.argv[0], run_name="__main__")
assert human.used, "the human reference was not used"
