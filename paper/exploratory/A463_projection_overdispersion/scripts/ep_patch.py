"""A463b stage B plumbing: one switch for `extra_poisson` on every `clocksync.Dataset` built by the original analysis scripts.

The original scripts (A388, A401-A453) build their datasets with `cs.Dataset(...)` in many places, including joblib (loky) and
fork workers. Instead of editing each call, `install(mode)` wraps `Dataset.__init__` so that a construction that does not pass
`extra_poisson` gets `mode`; one that passes a different value raises. `Dataset.subset`, the bootstrap and `resample` pass
the parent's value explicitly (clocksync), so they follow. Loky workers start fresh interpreters: `_sc/sitecustomize.py`
(put on PYTHONPATH by `b_common.setup`) calls `install_from_env()` in each of them. Every process logs how many datasets it
built, per mode, to `$A463B_EP_LOG/<pid>.json` (first construction, powers of two, exit): the evidence that no worker built a
dataset in the wrong mode.
"""
from __future__ import annotations

import atexit
import json
import os
from pathlib import Path

ENV, ENV_LOG = "A463B_EXTRA_POISSON", "A463B_EP_LOG"
_state = {"n": 0, "mode": None}


def _dump():
    d = os.environ.get(ENV_LOG)
    if d and _state["n"]:
        Path(d).mkdir(parents=True, exist_ok=True)
        (Path(d) / f"{os.getpid()}.json").write_text(json.dumps(dict(pid=os.getpid(), mode=_state["mode"], n_datasets=_state["n"])))


def install(mode: str) -> None:
    if mode not in ("none", "estimate"):
        raise ValueError(mode)
    import clocksync as cs
    D = cs.Dataset
    if getattr(D.__init__, "_a463b", None) is not None:
        if D.__init__._a463b != mode:
            raise RuntimeError(f"extra_poisson already installed as {D.__init__._a463b!r}")
        return
    orig = D.__init__

    def init(self, *a, **k):
        if k.setdefault("extra_poisson", mode) != mode:
            raise RuntimeError(f"Dataset built with extra_poisson={k['extra_poisson']!r}, run is {mode!r}")
        orig(self, *a, **k)
        _state["mode"], _state["n"] = mode, _state["n"] + 1
        if _state["n"] & (_state["n"] - 1) == 0:
            _dump()
        assert self.extra_poisson == mode

    init._a463b = mode
    D.__init__ = init
    atexit.register(_dump)


def install_from_env() -> None:
    m = os.environ.get(ENV)
    if m:
        install(m)
