"""Shared helpers of the A463b stage B wrappers for B1 / B2 (plumbing only): output routing and the scrambled-data check."""
from pathlib import Path

import numpy as np

STAGE_B = Path(__file__).resolve().parents[1] / "output" / "stageB"


def out_dir(claim: str, extra_poisson: str, scramble: bool = False) -> Path:
    """E0 and E1_est outputs never share a folder with the published outputs."""
    tag = {"none": "E0", "estimate": "E1_est"}[extra_poisson] + ("_scrambled_check" if scramble else "")
    return STAGE_B / claim / tag


def scramble(pb, seed: int = 463):
    """Permute every gene column independently across the rows of each compartment: destroys the shared clock state
    and any gene-gene structure, keeps each gene's marginal counts and every row's depth."""
    rng = np.random.default_rng(seed)
    pb = pb.copy()
    genes = [c for c in pb.columns if c not in ("donor", "compartment", "depth")]
    cols = [pb.columns.get_loc(g) for g in genes]
    for _, idx in pb.groupby("compartment").indices.items():
        block = pb[genes].to_numpy()[idx]
        perm = rng.random(block.shape).argsort(0)
        pb.iloc[idx, cols] = np.take_along_axis(block, perm, 0)
    return pb
