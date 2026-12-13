r"""patch_specs_v2.py - the integrator's two wording fixes on spec_A.json / spec_B.json before the decks are built (2026-12-09).

Found by the generator's assertions (make_pi_final_v2.py):
  1  spec_A: bare 'Passive' (rule: 'Passive group'; days 11-18 'Passive group (own PR)') in A1 / A2 messages + notes and
     the A7 notes (day 11). Literal text outside the {{...}} placeholders, changed in the template AND in the rendered
     field the same way, so check_A.py's re-render check (1) and its no-hand-typed-number check (2) still hold.
  2  spec_B: star-11 intake missing from the notes of two days-11-18 comparisons:
       B2 (Straub; the day-18 = Re-exposure family d, new cohort) -> new-cohort day-18 earned drops, read from
          COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv row drops_fam_day18 (registered in spec_B['numbers'],
          so check_B.py re-reads and re-formats them);
       B6 (drug filter on the Equal Access + Re-exposure morphine days) -> the Equal Access / Re-exposure earned drops
          already registered for B1 (same strings, same source rows).
  3  spec_B B13 message: 'On the TRAP day 8 of 9 behaviour measures' read as 'day 8' -> 'On the TRAP day, 8 of 9'.
Idempotent (each change is applied once; a second run changes nothing). The unpatched files are kept once as
spec_A_pre_patch.json / spec_B_pre_patch.json. Run check_A.py and check_B.py after it.
"""
from __future__ import annotations

import json
import re
import shutil
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "code"))
from fmt_A import FMT  # noqa: E402  (the one rounding rule)

PH = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201")
FA, FB = HERE / "spec_A.json", HERE / "spec_B.json"
for f in (FA, FB):
    keep = f.with_name(f.stem + "_pre_patch.json")
    if not keep.exists():
        shutil.copy2(f, keep)

# ------------------------------------------------------------------------------------------------ 1 spec_A bare 'Passive'
REPL_A = {
    # deck v3 (12-11, Part A text pass): no A1 entry - spec_A.py writes 'Passive group' / 'Passive-group' there itself
    # deck v3: no A2 entry - the A2 text (the picture of THE UNIFORM FIGURE RULE) is written in spec_A.py with
    # 'Passive group' / 'Passive-group' already (the bare-'Passive' assert below still checks every template)
    "A7": {"notes_en": [("median Passive change day 11:", "median Passive group (own PR) change day 11:")],
           "notes_kr": [("11일 Passive 변화 중앙값:", "11일 Passive 그룹 (own PR) 변화 중앙값:")]},
}
A = json.loads(FA.read_text(encoding="utf-8"))
nA = 0
for s in A["slides"]:
    for field, pairs in REPL_A.get(s["slide"], {}).items():
        for old, new in pairs:
            for holder, key in ((s, field), (s["templates"], field)):
                if new in holder[key]:
                    continue
                assert holder[key].count(old) == 1, (s["slide"], field, old)
                holder[key] = holder[key].replace(old, new)
                nA += 1
PLACE = re.compile(r"\{\{.*?\}\}")
for s in A["slides"]:
    for k, t in s["templates"].items():
        bare = re.findall(r"Passive(?! group|-group| 그룹)", PLACE.sub(" ", t))
        assert not bare, (s["slide"], k, "bare Passive left")
FA.write_text(json.dumps(A, ensure_ascii=False, indent=1), encoding="utf-8")

# ------------------------------------------------------------------------------------------------ 2 spec_B star-11
B = json.loads(FB.read_text(encoding="utf-8"))
REG = {it["id"]: it for it in B["numbers"]}
CSV = "COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv"
T = pd.read_csv(PH / CSV)


def reg(test_id, col, fmt):
    """register one number of the assays tests table (check_B re-reads it) and return its text"""
    key = f'assays_models/tests.csv|{json.dumps({"test_id": test_id})}|{col}|one|x1'
    v = float(T.loc[T.test_id == test_id, col].iloc[0])
    txt = FMT[fmt](v)
    if key in REG:
        assert REG[key]["text"] == txt and REG[key]["fmt"] == fmt, key
        return txt
    it = dict(id=key, src=dict(csv=CSV, where={"test_id": test_id}, col=col, agg="one", scale=1.0), fmt=fmt, value=v,
              text=txt)
    B["numbers"].append(it)
    REG[key] = it
    return txt


ea = {c: reg("drops_fam_Equal Access", c, f) for c, f in
      (("median_A", "m"), ("median_P", "m"), ("effect", "e"), ("k_pos", "i"), ("n_families", "i"), ("signflip_p", "p"))}
re_ = {c: reg("drops_fam_Re-exposure", c, f) for c, f in
       (("median_A", "m"), ("median_P", "m"), ("effect", "e"), ("k_pos", "i"), ("n_families", "i"), ("signflip_p", "p"))}
d18 = {c: reg("drops_fam_day18", c, f) for c, f in
       (("median_A_new", "m"), ("median_P_new", "m"), ("mean_d_new", "e"), ("k_pos_new", "i"), ("n_fam_new", "i"))}

STAR = {
    "B2": (
        f"[Star-11 intake] Withdrawal (day 16) is natural reward for both groups (in Withdrawal the Passive group earned "
        f"more drops: slide 5). Day 18 (Re-exposure, new cohort only): median Active {d18['median_A_new']} vs Passive group "
        f"(own PR) {d18['median_P_new']} drops in the first 780 s, family d {d18['mean_d_new']}, {d18['k_pos_new']} of "
        f"{d18['n_fam_new']} families A > P. Family pairing does not remove this intake difference, so a day-18 Straub "
        f"gap could partly reflect the higher earned dose.",
        f"[★11 섭취] Withdrawal (16일) 은 두 그룹 모두 natural reward (Withdrawal 에서는 Passive 그룹이 방울을 더 얻음: "
        f"5번 슬라이드). 18일 (Re-exposure, 새 코호트만): 처음 780 s 중앙값 Active {d18['median_A_new']} vs Passive 그룹 (own PR) "
        f"{d18['median_P_new']} 방울, family d {d18['mean_d_new']}, family {d18['n_fam_new']}개 중 {d18['k_pos_new']}개 "
        f"A > P. yoke pair는 이 섭취 차이를 없애지 않으므로 18일 Straub 차이 일부는 더 많이 얻은 양 때문일 수 있음."),
    "B6": (
        f"[Star-11 intake] The morphine days used here are Equal Access and Re-exposure, where Active mice earned more "
        f"drops (first 780 s, mouse phase mean): Equal Access median Active {ea['median_A']} vs Passive group (own PR) "
        f"{ea['median_P']} drops / day, family d {ea['effect']} ({ea['k_pos']} of {ea['n_families']} families, sign-flip "
        f"p {ea['signflip_p']}); Re-exposure {re_['median_A']} vs {re_['median_P']}, family d {re_['effect']} "
        f"({re_['k_pos']} of {re_['n_families']}, p {re_['signflip_p']}). The filters are per-drop curves, but family "
        f"pairing does not remove this intake difference, so a group difference in their shape can partly reflect dose.",
        f"[★11 섭취] 여기 쓴 모르핀 날은 Equal Access 와 Re-exposure 이고, 이 날 Active 쥐가 방울을 더 얻음 (처음 780 s, "
        f"쥐 phase 평균): Equal Access 중앙값 Active {ea['median_A']} vs Passive 그룹 (own PR) {ea['median_P']} 방울 / 날, "
        f"family d {ea['effect']} (family {ea['n_families']}개 중 {ea['k_pos']}개, sign-flip p {ea['signflip_p']}); "
        f"Re-exposure {re_['median_A']} vs {re_['median_P']}, family d {re_['effect']} ({re_['n_families']}개 중 "
        f"{re_['k_pos']}개, p {re_['signflip_p']}). filter 는 방울 하나당 곡선이지만 yoke pair는 이 섭취 차이를 없애지 "
        f"않으므로, 모양의 그룹 차이 일부는 양 때문일 수 있음."),
}
nB = 0
for s in B["slides"]:
    if s["slide"] in STAR:
        en, kr = STAR[s["slide"]]
        for lst, txt in (("notes_en_list", en), ("notes_kr_list", kr)):
            if txt in s[lst]:
                continue
            assert not any(p.startswith(("[Star-11", "[★11")) for p in s[lst]), (s["slide"], "other star-11 note")
            assert s[lst][-1].startswith(("[Sources]", "[출처]")), (s["slide"], lst)
            s[lst].insert(len(s[lst]) - 1, txt)
            nB += 1
        s["notes_en"], s["notes_kr"] = "\n".join(s["notes_en_list"]), "\n".join(s["notes_kr_list"])
# 3  B13 message: 'On the TRAP day 8 of 9 ...' reads as 'day 8' -> comma after 'day' (no number changed)
for s in B["slides"]:
    if s["slide"] == "B13":
        for k in ("message_en", "takehome_en"):
            if s[k].startswith("On the TRAP day 8 of 9"):
                s[k] = s[k].replace("On the TRAP day 8 of 9", "On the TRAP day, 8 of 9", 1)
                nB += 1
        assert s["message_en"] == s["takehome_en"] and s["message_en"].startswith("On the TRAP day, 8 of 9")
FB.write_text(json.dumps(B, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"patch_specs_v2: spec_A {nA} literal changes, spec_B {nB} star-11 notes added "
      f"({len(B['numbers'])} registered numbers)")
