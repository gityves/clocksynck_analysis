"""A401 pool deduplication (erratum 2026-12-01): re-published lung patients under study-prefixed or sample-named ids."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "exploratory" / "A401_cancer_timekeeping" / "scripts"))
import a401 as U  # noqa: E402


def _donors(rows):
    d = pd.DataFrame(rows, columns=["donor", "priority", "cancer", "sample_name"])
    d["source"] = d.donor.str.split("|", n=1).str[0]
    d["id"] = d.donor.str.split("|", n=1).str[1]
    d["nid"] = d.id.map(U.norm_id)
    d["family"] = d.cancer.map(U.family)
    return d


def test_origin_key():
    assert U.origin_key(U.LUCA, "Kim_Lee_2020_P0018") == ("GSE131907", "p0018")
    assert U.origin_key(U.LUCA, "Wu_Zhou_2021_P1") == ("GSE148071", "p1")
    assert U.origin_key(U.LUCA, "He_Fan_2021_P1") == (U.LUCA, "hefan2021p1")
    assert U.origin_key("transcriptionalcon_d41f45c1", "HTA8_1023", "1262C") == ("combinedsamples_576f193c", "ru1262")
    assert U.origin_key("transcriptionalcon_d41f45c1", "HTA8_1005", "Ru1134-CN2;Ru1134_Freeze_thaw") == ("combinedsamples_576f193c", "ru1134")
    assert U.origin_key("GSE148071", "P1") == ("GSE148071", "p1")


def test_dedup_keeps_one_record_per_patient_by_priority():
    d = _donors([
        ("GSE131907|P0018", 0, "lung_mixed", ""),                      # A388 copy: kept
        (f"{U.LUCA}|Kim_Lee_2020_P0018", 2, "LUAD", ""),               # LuCA copy of the same patient
        ("GSE148071|P1", 1, "lung_mixed", ""),                         # GEO copy: kept
        (f"{U.LUCA}|Wu_Zhou_2021_P1", 2, "LUSC", ""),
        (f"{U.LUCA}|He_Fan_2021_P1", 2, "LUAD", ""),                   # generic id of another study: not a copy
        ("GSE200972|P1", 1, "lung_mixed", ""),                         # generic id, another study: not a copy
        ("combinedsamples_576f193c|RU1262", 2, "LUAD", ""),
        ("transcriptionalcon_d41f45c1|HTA8_1023", 2, "LUAD", "1262C"),  # same patient, sample-named
        ("transcriptionalcon_d41f45c1|HTA8_1013", 2, "LUAD", "RU653_TUMOR"),  # RU653 not in the Chan data: kept
        ("GSE176078|CID4535", 1, "BRCA", ""),                          # same non-generic id in two sources (old rule)
        ("globalatlas_x|CID4535", 2, "BRCA", ""),
    ])
    drop, rec = U.dedup(d)
    assert drop == {f"{U.LUCA}|Kim_Lee_2020_P0018", f"{U.LUCA}|Wu_Zhou_2021_P1", "transcriptionalcon_d41f45c1|HTA8_1023",
                    "globalatlas_x|CID4535"}
    kept = {r["removed"]: r["kept"] for r in rec}
    assert kept[f"{U.LUCA}|Wu_Zhou_2021_P1"] == "GSE148071|P1"
    assert kept["transcriptionalcon_d41f45c1|HTA8_1023"] == "combinedsamples_576f193c|RU1262"


def test_same_source_is_never_removed():
    d = _donors([("GSE148071|P1", 1, "lung_mixed", ""), ("GSE148071|p1", 1, "lung_mixed", "")])
    assert U.dedup(d)[0] == set()
