"""A463b stage B plumbing: one switch for `extra_poisson` on every `clocksync.Dataset` built by the original analysis scripts.

The original scripts (A388, A401-A453) build their datasets with `cs.Dataset(...)` in many places, including joblib (loky) and
fork workers. Instead of editing each call, `install(mode)` wraps `Dataset.__init__` so that a construction that does not pass
`extra_poisson` gets `mode`; one that passes a different value raises. `Dataset.subset`, the bootstrap and `resample` pass
the parent's value explicitly (clocksync), so they follow. Loky workers start fresh interpreters: `_sc/sitecustomize.py`
(put on PYTHONPATH by `b_common.setup`) calls `install_from_env()` in each of them. Every process logs how many datasets it
built, per mode, to `$A463B_EP_LOG/<pid>.json` (first construction, powers of two, exit): the evidence that no worker built a
dataset in the wrong mode.

A463c E1_cal: with `$A463C_KAPPA` set (mode "estimate" only), `plane.gene_noise` returns kappa x its estimate, so V gets
kappa tau2_k L_k L_k' (and `Study.gene_noise` stores the scaled value); the log records kappa. Unset: unchanged.
"""
from __future__ import annotations

import atexit
import json
import os
from pathlib import Path

ENV, ENV_LOG, ENV_KAPPA = "A463B_EXTRA_POISSON", "A463B_EP_LOG", "A463C_KAPPA"
_state = {"n": 0, "mode": None, "kappa": None}


def _dump():
    d = os.environ.get(ENV_LOG)
    if d and _state["n"]:
        Path(d).mkdir(parents=True, exist_ok=True)
        (Path(d) / f"{os.getpid()}.json").write_text(json.dumps(dict(pid=os.getpid(), mode=_state["mode"], kappa=_state["kappa"], n_datasets=_state["n"])))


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
    kappa = os.environ.get(ENV_KAPPA)
    if kappa:
        if mode != "estimate":
            raise RuntimeError(f"{ENV_KAPPA} needs extra_poisson 'estimate', not {mode!r}")
        _scale_gene_noise(float(kappa))


def _scale_gene_noise(kappa: float) -> None:
    """E1_cal: kappa x the method-of-moments tau2 (project_groups looks `gene_noise` up in its module at call time)."""
    if not 0 < kappa <= 1:
        raise ValueError(kappa)
    from clocksync._core import plane
    orig = plane.gene_noise

    def scaled(*a, **k):
        return kappa * orig(*a, **k)

    plane.gene_noise = scaled
    _state["kappa"] = kappa


def install_from_env() -> None:
    m = os.environ.get(ENV)
    if m:
        install(m)
