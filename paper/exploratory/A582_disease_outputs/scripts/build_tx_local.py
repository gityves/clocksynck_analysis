"""Re-use a series matrix already on disk: link it into the bundle's raw folder and log its local path and sha256 (no download)."""
import hashlib
import json
import time
from pathlib import Path
import bundle as B

SKIN = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/skin_lesional")


def seed(name: str, acc: str, root: Path = SKIN) -> None:
    src = root / acc / f"{acc}_series_matrix.txt.gz"
    dst = B.raw(name) / src.name
    if not dst.exists():
        dst.symlink_to(src)
    log = B.raw(name) / "downloads.json"
    seen = json.loads(log.read_text()) if log.exists() else {}
    if src.name not in seen:
        seen[src.name] = dict(url=str(src) + " (local copy, not downloaded again)", date=time.strftime("%F"), bytes=src.stat().st_size,
                              sha256=hashlib.sha256(src.read_bytes()).hexdigest())
        log.write_text(json.dumps(seen, indent=1))
