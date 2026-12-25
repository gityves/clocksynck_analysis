"""A622: checks what the readers wrote against the abstracts.

    python -I check_read.py 03 07        # these parts; prints every problem, "ok" if there is none
    python -I check_read.py all          # all parts, and ../output/read.csv"""
import json
import re
import sys
from pathlib import Path

D = Path(__file__).resolve().parents[1] / "output" / "screen"
SETS = dict(include={"yes", "no", "unclear"},
            group={"metabolic", "liver", "heart and vessels", "lung and airways", "gut", "skin", "joint, bone, muscle", "kidney and bladder", "mood and psychosis", "neurodegeneration", "other brain and nerve", "sleep disorder",
                   "reproduction and pregnancy", "infection and critical illness", "autoimmune, systemic", "eye", "addiction", "other"},
            material={"tissue", "blood", "cultured cells", "hair, swab or other"}, compared_with={"people without it", "own unaffected tissue", "stages or severity"},
            readout={"few genes, RNA", "genome-wide RNA", "protein", "reporter", "several", "not stated"},
            hours={"series in the same people", "several hours, different people", "time of death", "one hour", "culture series", "not stated"}, result={"changed", "unchanged", "mixed"})
KINDS = {"level", "strength", "count", "hour", "period", "coordination", "not stated"}
KEYS = ["disease", "group", "material", "tissue", "compared_with", "readout", "hours", "n_cases", "n_controls", "result", "kinds", "genes_down", "genes_up", "reuse", "quote"]
plain = lambda s: re.sub(r"\W+", "", s.lower())                          # noqa: E731


def abstracts(part):
    t = (D / f"part_{part}.txt").read_text()
    return {b.split(" | ", 1)[0].strip(): b for b in re.split(r"^### ", t, flags=re.M)[1:]}


def check(part):
    A, bad, rows = abstracts(part), [], []
    f = D / f"read_{part}.jsonl"
    if not f.exists():
        return [f"{part}: no file"], []
    seen = set()
    for i, line in enumerate(f.read_text().splitlines(), 1):
        if not line.strip():
            continue
        try:
            r = json.loads(line)
        except ValueError as e:
            bad.append(f"{part} line {i}: not JSON ({e})")
            continue
        k = str(r.get("id"))
        say = lambda m: bad.append(f"{part} {k}: {m}")                   # noqa: E731, B023
        if k not in A:
            say("id is not in this part")
            continue
        if k in seen:
            say("twice")
        seen.add(k)
        if r.get("include") not in SETS["include"]:
            say("include")
        if r.get("include") != "no":
            for c in KEYS:
                if c not in r:
                    say(f"key {c} is missing")
            for c in list(SETS)[1:]:
                if r.get(c) not in SETS[c]:
                    say(f"{c} = {r.get(c)!r}")
            if not isinstance(r.get("kinds"), list) or not r["kinds"] or set(r["kinds"]) - KINDS:
                say(f"kinds = {r.get('kinds')!r}")
            q = plain(r.get("quote") or "")
            if len(q) < 15 or q not in plain(A[k]):
                say("quote is not in the abstract")
            for c in ("n_cases", "n_controls"):
                v = r.get(c)
                if v is not None and not (isinstance(v, int) and (str(v) in re.sub(r"(?<=\d),(?=\d)", "", A[k]) or v <= 20)):
                    say(f"{c} = {v!r} is not in the abstract")
        rows.append(dict(r, id=k, part=part))
    bad += [f"{part} {k}: not read" for k in A if k not in seen]
    return bad, rows


if __name__ == "__main__":
    parts = sorted(f.stem[5:] for f in D.glob("part_*.txt")) if sys.argv[1:] == ["all"] else sys.argv[1:]
    bad, rows = [], []
    for p in parts:
        b, r = check(p)
        bad += b
        rows += r
    print("\n".join(bad) or "ok", f"\n{len(rows)} abstracts, {sum(r['include'] == 'yes' for r in rows)} yes, {sum(r['include'] == 'unclear' for r in rows)} unclear")
    if sys.argv[1:] == ["all"]:
        import csv
        last = {r["id"]: r for r in rows}                                # parts 24 to 26 hold abstracts read again after their text was repaired: the later reading counts
        again = [(r, last[r["id"]]) for r in rows if r is not last[r["id"]]]
        print(len(last), "papers;", len(again), "read twice, the same yes / not yes in", sum((a["include"] == "yes") == (b["include"] == "yes") for a, b in again))
        rows = list(last.values())
        with open(D.parent / "read.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["id", "part", "include", "why", *KEYS], extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow({k: ("; ".join(map(str, v)) if isinstance(v, list) else v) for k, v in r.items()})
