"""A626: where the donors of the healthy atlases come from (the papers of the studies; donor tables where a study is mixed).

organ donor   lungs, hearts, livers, arteries and muscles of deceased organ donors: ventilated in intensive care until the organs were taken
living        operations (tissue away from the lesion, reduction mammoplasty, bariatric surgery), biopsies, living liver donors
after death   brain banks

    units()       one Unit per atlas, setting and cell type (at least 8 donors); a donor in two atlases is used once
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import cells as S  # noqa: E402

DONOR, LIVING, DEATH = "organ donor", "living", "after death"
RULES = {                                                                              # atlas -> setting -> pattern of the stratum (atlas | assay | study); None: every donor
    "lung HLCA": {DONOR: r"Banovich_Kropski|Kaminski|Sun_2020|Gomperts|Seibold|Misharin|Teichmann_Meyer|Meyer_2021|Meyer_2019|Lafyatis|Sheppard|Duong|Sims",
                  LIVING: r"Eils|Nawijn|Schiller|Barbry_Leroy|Krasnow|Schultze|Peer_Massague|Thienpont|Jain|Janssen|Shalek"},
    "lung Natri": {DONOR: None}, "heart": {DONOR: None}, "artery": {DONOR: None},
    "liver MASLD controls": {DONOR: r"GSE202379|GSE244832", LIVING: r"GSE289173"},     # GSE256398: living and deceased donors mixed, not told apart in the record
    "liver Xu": {DONOR: r"MacParland|Andrews", LIVING: r"Guilliams|Aizarani"},
    "muscle": {DONOR: r"Ageing atlas|He et al", LIVING: r"Perez|Micheli"},
    "subcutaneous fat": {LIVING: r"Emont|Nuclei", DONOR: r"Tabula Sapiens"}, "visceral fat": {LIVING: None},
    "breast Kumar": {LIVING: None}, "breast HBCA": {LIVING: None}, "skin": {LIVING: r"Reynolds|Sole", DONOR: r"Tabula Sapiens"}, "thyroid": {LIVING: r"Hong", DONOR: r"Human Cell Landscape"},
    "gullet mucosa": {None: None}, "cortex HBCC": {DEATH: None}, "cortex MSSM": {DEATH: None}, "striatum": {DEATH: None}}
short = lambda d: re.split(r"483747|:", str(d))[-1]                                    # noqa: E731  the donor's name in the original study


def split(atlas):
    """setting -> donors."""
    t = S.table(atlas).drop_duplicates("donor")
    if atlas == "lung Natri":
        t = t[~t.donor.map(short).isin(set(map(short, S.table("lung HLCA").donor.unique())))]
    return {s: list(t.donor if p is None else t.donor[t.stratum.str.contains(p)]) for s, p in RULES[atlas].items() if s}


def units(atlases=None, **k):
    out = []
    for a in atlases or S.ATLASES:
        for s, d in split(a).items():
            if len(d) >= S.MIN_DONORS:
                for u in S.units(a, donors=d, name=f"{a}, {s}", **k):
                    u.setting = s
                    out.append(u)
    return out


if __name__ == "__main__":
    for a in S.ATLASES:
        n = S.table(a).donor.nunique()
        print(a, n, {s: len(d) for s, d in split(a).items()})
