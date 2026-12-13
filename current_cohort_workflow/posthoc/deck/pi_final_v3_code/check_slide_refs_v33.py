r"""check_slide_refs_v33.py - v3.3 (12-12): the new slide 21 (A12ibi) moved every later slide by one. Every cross-reference
to a deck slide by its number ('slide 38', 'slides 13, 36 and 41', '38번 슬라이드', '13 · 36 · 41번') in the v3 deck as
sent (_sent_v3_20261211\spec_A.json + spec_B.json) and in the v3.1 build (spec_A.json + spec_B.json) is mapped to the
slide id it points to (v3 order / v3.1 order); the two lists must be identical, field by field (titles, messages,
highlights, notes, figure labels; EN + KR). References that name another deck ('PI summary slide 5', 'deck v2 slides')
are listed and skipped. Read only; prints the table and exits 1 on any difference.
Run: <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 code\check_slide_refs_v31.py
"""
import json
import re
import sys
from pathlib import Path

D = Path(__file__).resolve().parent.parent
B_ORDER = ["B1", "B1h", "B2", "B3", "B3w", "B4", "B5", "B5o", "B6", "B6g", "B7", "B8", "B9", "B9h", "B10", "B11", "B11a",
           "B12", "B13"]
A_V3 = ["A1", "A2", "A3", "A3lpm", "A4", "A5", "A6", "A7", "A7m", "A8", "A8pre", "A9", "A9t1", "A9m", "A10", "A10d15",
        "A11", "A11ws", "A12bp", "A12", "A13", "A14"]
A_V31 = A_V3[:5] + ["A4iri"] + A_V3[5:]
A_V33 = A_V31[:A_V31.index("A12bp") + 1] + ["A12ibi"] + A_V31[A_V31.index("A12bp") + 1:]
ORD = {"v3": A_V31 + B_ORDER, "v3.1": A_V33 + B_ORDER}
EN = re.compile(r"(?<!summary )\bslides? (\d+(?:(?:, | and |, and | / )\d+)*)\b")
KR = re.compile(r"(?<![\d·] )\b(\d+(?: · \d+)*)번(?: \(| 슬라이드| )")
OTHER = re.compile(r"PI summary slide|deck v2 slides|summary 5번")


def text_fields(spec):
    for s in spec["slides"]:
        sid = s.get("slide") or s.get("id")
        for k, v in s.items():
            if isinstance(v, str) and len(v) > 3:
                yield sid, k, v
            elif isinstance(v, list) and v and all(isinstance(x, str) for x in v):
                for i, x in enumerate(v):
                    yield sid, f"{k}[{i}]", x


def refs(spec_dir, ver):
    out = {}
    for f in ("spec_A.json", "spec_B.json"):
        spec = json.loads((spec_dir / f).read_text(encoding="utf-8"))
        for sid, k, v in text_fields(spec):
            if k.startswith(("templates", "template")):
                continue
            ids = []
            for m in EN.finditer(v):
                if OTHER.search(v[max(0, m.start() - 12):m.end()]):
                    continue
                ids += [ORD[ver][int(n) - 1] for n in re.findall(r"\d+", m.group(1))]
            for m in KR.finditer(v):
                ns = [int(n) for n in re.findall(r"\d+", m.group(1))]
                if all(1 <= n <= len(ORD[ver]) for n in ns) and ("슬라이드" in v[m.end() - 6:m.end() + 8] or "·" in m.group(1)):
                    ids += [ORD[ver][n - 1] for n in ns]
            if ids:
                out[(sid, k)] = ids
    return out


old = refs(D / "_sent_v3.2_20261212", "v3")
new = refs(D, "v3.1")
keys = sorted(set(old) | set(new))
bad = 0
n_new = 0
for k in keys:
    o, n = old.get(k), new.get(k)
    if o is None and k[0] == "A12ibi":                 # the new slide's own references (not in v3)
        n_new += 1
        print(f"NEW   {k[0]:7s} {k[1]:22s} v3.1 -> {n}")
        continue
    agree = o == n
    bad += not agree
    print(("OK  " if agree else "DIFF") + f"  {k[0]:7s} {k[1]:22s} v3 -> {o}   v3.1 -> {n}")
print(f"{len(keys)} fields with slide references ({n_new} on the new slide A4iri); {bad} differ")
sys.exit(1 if bad else 0)
