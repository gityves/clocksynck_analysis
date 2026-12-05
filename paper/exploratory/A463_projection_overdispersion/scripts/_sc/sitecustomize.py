"""Runs in every interpreter that has this directory on PYTHONPATH (loky workers): installs the A463b extra_poisson switch."""
import os
import sys

if os.environ.get("A463B_EXTRA_POISSON"):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    try:
        import ep_patch
        ep_patch.install_from_env()
    except Exception as e:  # noqa: BLE001  never break an interpreter start
        sys.stderr.write(f"A463b sitecustomize: {type(e).__name__}: {e}\n")
