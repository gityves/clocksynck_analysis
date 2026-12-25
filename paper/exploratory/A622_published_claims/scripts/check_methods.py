"""A622: checks what was read from the full texts (READING_RULES_METHODS.md).

    python -I check_methods.py 03       # part 03
    python -I check_methods.py all      # all parts -> ../output/methods.csv"""
import csv
import json
import re
import sys
from pathlib import Path

D = Path(__file__).resolve().parents[1] / "output" / "extracts"
HOURS = {"series in the same people", "different people at different hours", "one hour", "wide window", "time of death", "culture series", "not stated"}
RHYTHM = {"between groups", "within each group", "levels only", "not clear"}
PLATFORM = {"qPCR", "microarray", "RNA-seq", "single-cell RNA-seq", "protein", "reporter", "other"}
KEYS = ("id", "hours", "n_hours", "hours_quote", "n_cases", "n_controls", "n_quote", "rhythm", "rhythm_quote", "platform", "data")
plain = lambda s: re.sub(r"\W+", "", s.lower())                          # noqa: E731


def check(part):
    text = {t.split(" | ")[0].strip(): t for t in re.split(r"(?m)^### (?=\S+ \| \d{4} \| )", (D / f"ex_{part}.txt").read_text())[1:]}
    f, rows, bad = D / f"m_{part}.jsonl", [], []
    if not f.exists():
        return [], ["no file"]
    for n, line in enumerate(filter(str.strip, f.read_text().splitlines()), 1):
        try:
            r = json.loads(line)
        except json.JSONDecodeError as e:
            bad.append(f"line {n}: not JSON ({e})")
            continue
        i = str(r.get("id"))
        if i not in text:
            bad.append(f"line {n}: unknown id {i}")
            continue
        t = plain(text[i])
        bad += [f"{i}: key {k} missing" for k in KEYS if k not in r]
        if r.get("hours") not in HOURS:
            bad.append(f"{i}: hours = {r.get('hours')!r}")
        if r.get("rhythm") not in RHYTHM:
            bad.append(f"{i}: rhythm = {r.get('rhythm')!r}")
        if not set(str(r.get("platform")).split(" + ")) <= PLATFORM:
            bad.append(f"{i}: platform = {r.get('platform')!r}")
        for k in ("hours_quote", "n_quote", "rhythm_quote"):
            q = r.get(k) or ""
            if q and plain(q) not in t:
                bad.append(f"{i}: {k} is not a piece of the text")
        if r.get("hours") not in ("not stated",) and not r.get("hours_quote"):
            bad.append(f"{i}: hours without a quote")
        if r.get("rhythm") in ("between groups", "within each group") and not r.get("rhythm_quote"):
            bad.append(f"{i}: rhythm without a quote")
        for k in ("n_hours", "n_cases", "n_controls"):
            if r.get(k) is not None and not isinstance(r[k], int):
                bad.append(f"{i}: {k} must be an integer or null")
        for a in r.get("data") or []:
            if not re.fullmatch(r"\S+ (own|others)", a) or plain(a.split()[0]) not in t:
                bad.append(f"{i}: data entry {a!r} (not 'ACCESSION own|others', or not in the text)")
        rows.append(r)
    ids = [str(r["id"]) for r in rows]
    bad += [f"{i}: read {ids.count(i)} times" for i in set(ids) if ids.count(i) > 1] + [f"{i}: not read" for i in text if i not in ids]
    return rows, bad


if __name__ == "__main__":
    parts = [f.stem[3:] for f in sorted(D.glob("ex_*.txt"))] if sys.argv[1:] == ["all"] else sys.argv[1:]
    out = []
    for p in parts:
        r, bad = check(p)
        out += r
        print(p, "ok" if not bad else "\n   ".join(["", *bad]))
    if sys.argv[1:] == ["all"]:
        with open(D.parent / "methods.csv", "w", newline="") as f:
            w = csv.DictWriter(f, KEYS, extrasaction="ignore")
            w.writeheader()
            for r in out:
                w.writerow(dict(r, data="; ".join(r.get("data") or [])))
        print(len(out), "papers read")
