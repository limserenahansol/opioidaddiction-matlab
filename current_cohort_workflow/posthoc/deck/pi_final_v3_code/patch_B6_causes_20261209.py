r"""patch_B6_causes_20261209.py - slide B6 (deck slide 20, stop / pause GLM drug filter) gets the VERIFIED cause-test
result of NEXT_LEVEL_20261207\COHORT_DIFF_CAUSES_20261209 (tests 7-1, 7-3, 7-2; EXPLORATORY; rules sealed before any
result in RULES.md + RULES_v2.md; the package's own check_numbers.py passed 457 / 457 and an independent recompute
confirmed every number). 2026-12-09.

What this file changes in spec_B.json (slide B6 only; every other slide and every number already registered is kept):
  title_en / title_kr     shorter, so each renders in 2 lines (EN was 3): same comparison (morphine drop vs natural-reward
                          drop), the first seconds, and which cohort carries it (clear in the previous, weaker in the new)
  message (= takehome)    the cause result in one line, no p and no test name
  highlight               + the 4th figure panel
  notes (EN = KR)         '[This slide]' + one sentence on the right panel. '[Why the cohorts differ: not settled]':
                          sample size + ridge WAS tested and cannot explain the difference alone (Active only partly);
                          licking vs rig / protocol still not separable; its held-out AUC part is kept word for word.
                          NEW '[Cause tests (exploratory)] (COHORT_DIFF_CAUSES_20261209: RULES.md sealed <time>, ...;
                          RULES_v2.md sealed <date time>, ...)' right after it (7-1 with the Active
                          limitation, 7-3, 7-2, not separable = the package's slide_spec.json notes). '[Sources]' + the
                          cause files. '[Star-11 intake]' and '[Sources]' stay last.
  numbers                 every new number with its source cell in the cause tables (check_B.py style: id, src {csv,
                          where, col, agg, scale}, value, fmt, text; text cells fmt 'str'), formatted by code\fmt_A.py,
                          and cross-checked with the package's own numbers_registry.csv (same value, same rounded text)
  claims                  + 0 subsets as weak (both groups, both lambda rules), weakest subset above the new value, ...
  sources                 + the cause files
  design_tokens           none (fix round 3, 12-10: the seal times are no longer covered by global design tokens; each is
                          written in full after its file name and check_B.py verifies it against the file's .sha256 seal
                          record; the times themselves are read from RULES.sha256 / RULES_v2.sha256 after the sha256 of
                          RULES.md / RULES_v2.md is verified; no time is typed here)
The figure (4th panel 'Previous cohort, 4 mice at a time') is drawn by code\figs_B.py (b6_subsets) from T71_subsets.csv.
Idempotent: a second run changes nothing. spec_B.json as it was before this file is kept once as spec_B_pre_B6.json.

FULL BUILD ORDER of the deck (each step: <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 <file>,
after <PROJECT_ROOT>\tools\posthoc\posthoc_guard.py pins = OK):
  1  code\figs_A.py               compute_A.main() -> figs_A\*.png -> spec_A.json (Part A, A1-A14)
  2  code\figs_B.py               compute_B10.main() -> figs_B\*.png (B6 incl. the 4th panel) -> spec_B.json (B1-B13)
  3  code\patch_specs_v2.py       spec_A bare 'Passive', spec_B star-11 notes (B2, B6), B13 comma (keeps *_pre_patch.json once)
  4  code\patch_B6_causes_20261209.py   THIS FILE (keeps spec_B_pre_B6.json once)
  5  check_A.py, check_B.py       every number re-read from its source and re-formatted (FAIL 0)
  6  make_pi_final_v3.py          PI_FINAL_EN_v3.pptx + PI_FINAL_KR_v3.pptx (runs the fmt_A selftest and both checkers
                                  itself; layout, wording, notes and figure assertions; exit 1 on any FAIL)
  7  render (preview only): set LOCALAPPDATA=<scratchpad>\posthoc\lo_profile_PI, then
     <PROJECT_ROOT>\tools\render_deck_lo.py PI_FINAL_<EN|KR>_v3.pptx --png -> PI_FINAL_<EN|KR>_v3_preview\
Reads only (never written): the cause package (NEXT_LEVEL_20261207\COHORT_DIFF_CAUSES_20261209), the one-cohort
assays_models\tests.csv and spec_B.json's own registry. Writes only spec_B.json (+ spec_B_pre_B6.json once).

FIX ROUND 2 (2026-12-10, the two independent re-checks; the state before is kept in _superseded_pre_fix2_20261209\):
  title / message   name the Passive group (the 'clear in the previous, weaker in the new' first-seconds pattern is the
                    Passive group's; the Active early peak has a higher point estimate in the new cohort - figs_B.py
                    [Per cohort] notes + claim); KR particles attached; KR '원인은 아직 모른다'
  [Cause tests]     RULES.md sealed before any result; RULES_v2.md (its own seal time, read from RULES_v2.sha256 after its
                    sha256 is verified) was written after the 7-2 run and changed only the order of one reproduction check
                    (the old text said both were fixed before any result); 7-2 'partly kept' now gives the lost-lag
                    counts (T72_lost_lags.csv: natural reward = days 4-5 only, Passive group 11 of 19 reference lags at the
                    start incl. the key lag; the other 4 results 2 of 19 to 9 of 56), every count registered + claims
  highlight / [This slide]  the 4th panel = one grey DOT per 4-mouse set (was a blue square, the mouse marker)
The build order below is unchanged (figs_B.py itself carries the other fix-round-2 changes).

FIX ROUND 3 (2026-12-10, the third re-check; the state before is kept in _superseded_pre_fix3_20261210\ with MANIFEST.csv):
  [Cause tests]     the tag no longer carries the seal time; each seal time is written in full right after its package
                    and file name ('COHORT_DIFF_CAUSES_20261209: RULES.md sealed 2026-.. ..:..:..'; RULES_v2.md the same
                    with its own full date and time), so check_B.py can verify it against that file's .sha256 record
                    and strip it before the number check; KR '재현 확인 하나의 순서만 바꿈'
  design_tokens     the seal-time digits are NOT added any more (asserted: '57', '52', '53' are not design tokens);
                    figs_B.py dropped its '4.5' token (check_B.py verifies 'sealed rule N.N' against the sealed
                    ANALYSIS_RULES.md headings instead)
  The edit history of the PI notes (fix round 2 / 12-10 / 'moved here' ...) moved to deck\pi_final_v2\CHANGES_v2.md;
  figs_A.py / figs_B.py / spec_A.py carry the other fix-round-3 changes (slides 3, 4, 5, 12, 17, 21, 24, 26 and the
  notes of slides 1, 5, 10, 15, 18, 20, 24, 25, 26). The FULL BUILD ORDER above is unchanged; step 7 (render) runs
  after the last build of both decks, so the preview PDF / PNGs are newer than the pptx.

FIX ROUND 4 (2026-12-10, the fourth re-check; the state before is kept in _superseded_pre_fix4_20261210\ with MANIFEST.csv):
  this file is unchanged in what it writes. figs_A.py (+ the new helper code\arrow_clear.py), figs_B.py, spec_A.py,
  check_A.py, check_B.py and make_pi_final_v2.py carry the fix-round-4 changes (CHANGES_v2.md). The FULL BUILD ORDER above
  is unchanged; nothing writes spec_*.json after step 4, and step 7 (render) runs after the last build, so the order of
  the files' times is spec -> pptx -> preview. Negative tests run on copies in the scratch folder only.

DECK v3 (2026-12-11, the uniform figure rule): the 4-mouse sets are no longer a 4th panel; they are drawn INSIDE the
  previous-cohort panel, on its right ('the 4th panel' above = this inset). The notes name it 'previous-cohort panel,
  right' and the new '[Figure marks]' paragraph (figs_B.py marks_note) sits between the held-out part and '[Star-11
  intake]'. The FULL BUILD ORDER above is unchanged (step 6 = make_pi_final_v3.py).

DECK v3 FIX ROUND 1 (2026-12-11, the four checkers; state before: deck/pi_final_v3/_superseded_pre_fix1_20261211/,
  log: CHANGES_v3.md section 7): ORDER_EN / ORDER_KR + the audit-H20 paragraph figs_B.py writes after the held-out
  evidence; the message names 'Passive-group (own PR)'; 'dip' -> 'negative lobe' / KR '음의 lobe'; the text pass keeps
  'exact Wilcoxon signed-rank p' (no 'Wilcoxon Wilcoxon'), fixes the KR particle 'yoke pair은 / yoke pair 짝은' -> 'yoke
  pair는' and bans 'dip', 'pauses again', 'meta- RPE', 'lost it', KR '보상 속도', '처음 보는 쥐', 'drop 기울기'. The FULL
  BUILD ORDER above is unchanged.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "code"))
from fmt_A import FMT  # noqa: E402  (the ONE rounding rule of the deck)

FB = HERE / "spec_B.json"
KEEP = HERE / "spec_B_pre_B6.json"
if not KEEP.exists():
    shutil.copy2(FB, KEEP)
B = json.loads(FB.read_text(encoding="utf-8"))
ROOT = Path(B["root"])
CAU = "NEXT_LEVEL_20261207/COHORT_DIFF_CAUSES_20261209"
T71S, T71 = f"{CAU}/T71_summary.csv", f"{CAU}/T71_subsets.csv"
T72, T72L = f"{CAU}/T72_summary.csv", f"{CAU}/T72_lost_lags.csv"
T73G, T73T, T73R = f"{CAU}/T73_group_summary.csv", f"{CAU}/T73_tests.csv", f"{CAU}/T73_reads.csv"
AM = "COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv"
_TAB: dict = {}


def tab(rel):
    if rel not in _TAB:
        _TAB[rel] = pd.read_csv(ROOT / rel)
    return _TAB[rel]


def is_true(series):
    return series.astype(str).str.lower().eq("true")


# ------------------------------------------------------------------------------------------ 0 the seal (read, verified)
_seal_txt = (ROOT / CAU / "RULES.sha256").read_text(encoding="utf-8")
_m = re.match(r"([0-9a-f]{64})\s+RULES\.md\s*\nsealed (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) ", _seal_txt)
assert _m, _seal_txt[:200]
assert hashlib.sha256((ROOT / CAU / "RULES.md").read_bytes()).hexdigest() == _m.group(1), "RULES.md changed since its seal"
SEAL = _m.group(2)
# fix round 2 (12-10): RULES_v2.md has its own seal (after the 7-2 run); read the same way, sha256 verified
_seal2_txt = (ROOT / CAU / "RULES_v2.sha256").read_text(encoding="utf-8")
_m2 = re.match(r"([0-9a-f]{64})\s+RULES_v2\.md\s*\nsealed (\d{4}-\d\d-\d\d) (\d\d:\d\d:\d\d) ", _seal2_txt)
assert _m2, _seal2_txt[:200]
assert hashlib.sha256((ROOT / CAU / "RULES_v2.md").read_bytes()).hexdigest() == _m2.group(1), "RULES_v2.md changed"
assert _m2.group(2) == SEAL[:10] and _m2.group(3) > SEAL[11:], (SEAL, _m2.groups())   # same day, after RULES.md
SEAL2 = _m2.group(3)

# ------------------------------------------------------------------------------------------ 1 registry (check_B.py style)
REG = {it["id"]: it for it in B["numbers"]}
NEW_IDS: list = []
ID: dict = {}       # short name -> registry id


def _key(rel, where, col, agg="one", scale=1.0):
    """the figs_B.py Registry key (same style for every number of Part B)"""
    return f"{Path(rel).parent.name}/{Path(rel).name}|{json.dumps(where, sort_keys=True)}|{col}|{agg}|x{scale:g}"


def _put(name, it):
    if it["id"] in REG:
        old = REG[it["id"]]
        assert (old["src"], old["fmt"], old["text"]) == (it["src"], it["fmt"], it["text"]), it["id"]
        if old["fmt"] != "str":
            assert abs(old["value"] - it["value"]) <= 1e-12 * max(1.0, abs(it["value"])), it["id"]
    else:
        B["numbers"].append(it)
        REG[it["id"]] = it
        NEW_IDS.append(it["id"])
    ID[name] = it["id"]


def num(name, rel, where, col, fmt, agg="one"):
    """register one number of a cause table: the value read here, the text by the ONE rounding rule"""
    df = tab(rel)
    m = pd.Series(True, index=df.index)
    for k, v in where.items():
        m &= df[k].astype(str) == str(v)
    x = df.loc[m, col]
    if agg == "one":
        assert len(x) == 1, (rel, where, col, len(x))
        val = float(x.iloc[0])
    elif agg == "n":
        val = float(pd.to_numeric(x, errors="coerce").notna().sum())
    else:
        raise ValueError(agg)
    _put(name, {"id": _key(rel, where, col, agg), "src": {"csv": rel, "where": where, "col": col, "agg": agg,
                                                          "scale": 1.0}, "fmt": fmt, "value": val, "text": FMT[fmt](val)})


def txt(name, rel, where, col):
    """register one text cell (e.g. '4 v 8'); check_B compares the string itself"""
    df = tab(rel)
    m = pd.Series(True, index=df.index)
    for k, v in where.items():
        m &= df[k].astype(str) == str(v)
    x = df.loc[m, col]
    assert len(x) == 1, (rel, where, col)
    key = f"{Path(rel).parent.name}/{Path(rel).name}|{json.dumps(where, sort_keys=True)}|{col}|str"
    _put(name, {"id": key, "src": {"csv": rel, "where": where, "col": col, "agg": "str"}, "fmt": "str", "value": None,
                "text": str(x.iloc[0])})


WP = {"group": "Passive", "lam_rule": "lam10", "subsets": "all"}
WA = {"group": "Active", "lam_rule": "lam10", "subsets": "all"}
WPs = {"group": "Passive", "lam_rule": "lam_scaled", "subsets": "all"}
WAs = {"group": "Active", "lam_rule": "lam_scaled", "subsets": "all"}
G_PW2 = {"set": "main", "cohort": "new", "group": "Passive", "metric": "D_W2"}
G_PW2p = {"set": "main", "cohort": "prev", "group": "Passive", "metric": "D_W2"}
G_AW3p = {"set": "main", "cohort": "prev", "group": "Active", "metric": "D_W3"}
G_AF3 = {"set": "main", "cohort": "new", "group": "Active", "metric": "f3_mor"}
G_ATM = {"set": "main", "cohort": "new", "group": "Active", "metric": "terminal_mor"}
T_PW2 = {"set": "main", "test": "a_new_vs_prev_MW", "group": "Passive", "metric": "D_W2"}
PC13 = {"dayset": "c_no_day13", "group": "Passive"}
DAYSETS = ("a_natural_4_5_only", "b_no_day14", "c_no_day13")
# 7-1 (T71_summary: the 'all' subset rows of each group x lambda rule)
for nm, w in (("p10", WP), ("a10", WA), ("psc", WPs), ("asc", WAs)):
    num(f"{nm}_k", T71S, w, "k_as_weak", "i")
    num(f"{nm}_n", T71S, w, "n", "i")
for nm, col in (("p10_med", "median"), ("p10_min", "vmin"), ("p10_max", "vmax"), ("p10_new", "new_value"),
                ("p10_prev", "prev_all_mice_value")):
    num(nm, T71S, WP, col, "e")
for nm, col in (("a10_med", "median"), ("a10_max", "vmax"), ("a10_new", "new_value")):
    num(nm, T71S, WA, col, "e")
for nm, col in (("a_pm_min", "pauses_mor_min"), ("a_pm_max", "pauses_mor_max"), ("a_npm", "new_pauses_mor")):
    num(nm, T71S, WA, col, "i")
# 7-3 (T73_group_summary medians over mice, T73_tests exact Mann-Whitney)
num("pW2_new", T73G, G_PW2, "median", "e")
num("pW2_prev", T73G, G_PW2p, "median", "e")
num("pW2_p", T73T, T_PW2, "p", "p")
txt("pW2_n", T73T, T_PW2, "n")
num("aW3_prev", T73G, G_AW3p, "median", "e")
num("af3_new", T73G, G_AF3, "median", "f2")
num("af3_tn", T73G, G_ATM, "median", "f2")
# 7-2 (T72_summary)
num("pc_k", T72, PC13, "k_ref_excluded", "i")
num("pc_n", T72, PC13, "n_ref_lags", "i")
num("n_partly", T72, {"category": "partly kept"}, "key_est", "i", agg="n")
for d in DAYSETS:
    for g in ("Active", "Passive"):
        num(f"ratio_{d}_{g}", T72, {"dayset": d, "group": g}, "key_est_ratio_to_default", "f2")
RATIOS = [f"ratio_{d}_{g}" for d in DAYSETS for g in ("Active", "Passive")]
# fix round 2 (12-10, statistics re-check): the lost reference lags of the 5 'partly kept' day-set results
WLa = {"dayset": "a_natural_4_5_only", "group": "Passive"}
num("la_lost", T72L, WLa, "n_lost", "i")
num("la_ref", T72L, WLa, "n_ref", "i")
num("la_from", T72L, WLa, "lost_from_s", "m")
num("la_to", T72L, WLa, "lost_to_s", "m")
num("la_key", T72L, WLa, "key_lag_s", "m")
for nm, w in (("lb_P", {"dayset": "b_no_day14", "group": "Passive"}), ("la_A", {"dayset": "a_natural_4_5_only", "group": "Active"}),
              ("lb_A", {"dayset": "b_no_day14", "group": "Active", "side": "start"}),
              ("lc_A", {"dayset": "c_no_day13", "group": "Active"})):
    num(f"{nm}_n", T72L, w, "n_lost_total", "i")
    num(f"{nm}_ref", T72L, w, "n_ref", "i")
V = {nm: REG[i]["value"] for nm, i in ID.items()}
N = {nm: REG[i]["text"] for nm, i in ID.items()}
R_LO, R_HI = min(RATIOS, key=V.get), max(RATIOS, key=V.get)
N["r_min"], N["r_max"], V["r_min"], V["r_max"] = N[R_LO], N[R_HI], V[R_LO], V[R_HI]

# ------------------------------------------------------------------------------------------ 2 the reads behind the words
S71 = tab(T71S).set_index(["group", "lam_rule", "subsets"])
SUB = tab(T71)
for g, lr in (("Passive", "lam10"), ("Active", "lam10"), ("Passive", "lam_scaled"), ("Active", "lam_scaled")):
    row = S71.loc[(g, lr, "all")]
    assert row["decision"] == "CANNOT", (g, lr)                                      # the pre-declared verdict
    s_ = SUB[(SUB.group == g) & (SUB.lam_rule == lr)]
    assert len(s_) == int(row["n"]) and not is_true(s_.as_weak_as_new).any(), (g, lr)
    assert abs(s_.value.min() - row["vmin"]) < 1e-12 and abs(s_.value.max() - row["vmax"]) < 1e-12, (g, lr)
AMT = tab(AM).set_index("test_id")
assert abs(V["p10_new"] - float(AMT.loc["DF_shape_Passive_new_peak", "value"])) < 1e-9
assert abs(V["a10_new"] - float(AMT.loc["DF_shape_Active_new_min", "value"])) < 1e-9
assert abs(V["p10_prev"] - float(AMT.loc["DF_shape_Passive_prev_peak", "value"])) < 1e-9
RD = tab(T73R).set_index(["set", "read"])["result"]
assert RD[("main", "Passive_primary_D_W2")] == "smaller_in_new_not_detectable"
assert RD[("main", "Active_primary_D_W3")] == "open_raw_metric_does_not_mirror_filter"
assert RD[("main", "Active_quitting_f3_mor")].startswith("no_last_third_cluster")
S72 = tab(T72).set_index(["dayset", "group"])
for d in DAYSETS:
    for g in ("Active", "Passive"):
        cat = S72.loc[(d, g), "category"]
        assert cat == ("kept" if (d, g) == ("c_no_day13", "Passive") else "partly kept"), (d, g, cat)
        assert S72.loc[(d, g), "key_est_ratio_to_default"] >= 0.5, (d, g)                 # point estimate kept (>= 50 %)
L72 = tab(T72L)
lost = L72[L72.side != "none"]
assert set(lost.side) <= {"start", "end"} and (is_true(lost.band_wider) | is_true(lost.est_smaller)).all()
for (d, g), q_ in lost.groupby(["dayset", "group"]):
    r = S72.loc[(d, g)]
    assert int(q_.n_lost.sum()) == int(r.n_ref_lags - r.k_ref_excluded) == int(q_.n_lost_total.iloc[0]), (d, g)
    for _, x in q_.iterrows():                                     # the lost lags sit at an end of the reference range
        end = r.ref_lag_from if x.side == "start" else r.ref_lag_to
        assert abs((x.lost_from_s if x.side == "start" else x.lost_to_s) - end) < 1e-9, (d, g, x.side)

# cross-check with the package's own registry (same value, same rounded text; its minus sign is U+2212)
PKG = pd.read_csv(ROOT / CAU / "numbers_registry.csv").set_index("key")
MAP = {"p10_k": "p10_k", "p10_n": "p10_n", "a10_k": "a10_k", "a10_n": "a10_n", "psc_k": "psc_k", "psc_n": "psc_n",
       "asc_k": "asc_k", "asc_n": "asc_n", "p10_med": "p10_med", "p10_min": "p10_min", "p10_max": "plam10_max",
       "p10_new": "p10_new", "p10_prev": "p_prevall", "a10_med": "alam10_med", "a10_max": "a10_max",
       "a10_new": "a10_new", "a_pm_min": "a_pm_min", "a_pm_max": "a_pm_max", "a_npm": "a_npm", "pW2_new": "pW2_new",
       "pW2_prev": "pW2_prev", "pW2_p": "pW2_p", "pW2_n": "pW2_n", "aW3_prev": "aW3_prev", "af3_new": "af3_new",
       "af3_tn": "af3_tn", "pc_k": "pc_k", "pc_n": "pc_n", "n_partly": "n_partly", "r_min": "r_min", "r_max": "r_max",
       "ratio_a_natural_4_5_only_Passive": "pa_r", "ratio_b_no_day14_Passive": "pb_r",
       "ratio_a_natural_4_5_only_Active": "aa_r", "ratio_b_no_day14_Active": "ab_r", "ratio_c_no_day13_Active": "ac_r"}
for mine, theirs in MAP.items():
    row = PKG.loc[theirs]
    assert str(row.formatted).replace("\u2212", "-") == N[mine], (mine, row.formatted, N[mine])
    if row.kind != "raw":
        vm = re.fullmatch(r"np\.(?:float|int)64\((.*)\)|(-?\d+(?:\.\d+)?)", str(row.value))
        assert vm, (theirs, row.value)
        assert abs(float(vm.group(1) or vm.group(2)) - V[mine]) < 1e-9, (mine, row.value, V[mine])


def _pkg_value(key):
    vm = re.fullmatch(r"np\.(?:float|int)64\((.*)\)|(-?\d+(?:\.\d+)?)", str(PKG.loc[key].value))
    assert vm, key
    return float(vm.group(1) or vm.group(2))


# fix round 2: the lost-lag numbers against the package registry - VALUES only (the package prints lags with 1 decimal,
# the deck's one rounding rule gives 3 significant digits: 3.79 vs 3.8)
for mine, theirs in (("la_lost", ("ll_a_P_start_n",)), ("la_ref", ("ll_a_P_start_nr",)), ("la_from", ("ll_a_P_start_from",)),
                     ("la_to", ("ll_a_P_start_to",)), ("lb_P_n", ("ll_b_P_start_n",)), ("la_A_n", ("ll_a_A_end_n",)),
                     ("lb_A_n", ("ll_b_A_start_n", "ll_b_A_end_n")), ("lc_A_n", ("ll_c_A_end_n",)),
                     ("lb_P_ref", ("ll_b_P_start_nr",)), ("lc_A_ref", ("ll_c_A_end_nr",))):
    assert abs(sum(_pkg_value(t) for t in theirs) - V[mine]) < 1e-9, (mine, theirs, V[mine])
assert abs(V["la_key"] - _pkg_value("key_p")) < 1e-9 and V["la_from"] <= V["la_key"] <= V["la_to"]   # key lag lost too
_others = ("lb_P", "la_A", "lb_A", "lc_A")
assert len(_others) == V["n_partly"] - 1 == 4
assert min(V[f"{o}_n"] for o in _others) == V["lb_P_n"] and max(V[f"{o}_n"] for o in _others) == V["lc_A_n"] == V["lb_A_n"]

# ------------------------------------------------------------------------------------------ 3 the slide text
s = next(x for x in B["slides"] if x["slide"] == "B6")
# fix round 2 (12-10): the group is named (the first-seconds 'clear, then weaker' pattern is the Passive group's); KR
# particles attached; message = which group's 4-mouse sets; KR '원인은 아직 모른다'
# DECK v3 Part B text pass (12-11): the original terms (deck\PI_TERMS_20261210: 'drug filter', 'pause GLM', 'drop')
TITLE_EN = ("Drug filter (pause GLM): above 0 at 1-8 s after a drop in the Passive group (own PR) - clear in the "
            "previous cohort, weaker in the new")
TITLE_KR = ("drug filter (pause GLM): Passive 그룹 (own PR)에서 drop 뒤 1-8 s에 0 위 - 이전 코호트에서 뚜렷하고, "
            "새 코호트에서는 약하다")
MSG_EN = ("No set of 4 previous Passive-group (own PR) mice is as weak as the new cohort: fewer mice do not explain it; "
          "cause unknown.")
MSG_KR = ("이전 Passive 그룹 (own PR)에서 4마리씩 뽑아도 새 코호트만큼 약한 조합은 없다: 쥐 수만으로는 설명이 안 되고, 원인은 "
          "아직 모른다.")
HL_EN = ("Three panels (previous alone | new alone | both cohorts in one fit); amber band = first 1-8 s; amber arrows = "
         "the Passive-group 1-8 s peak (band above 0 in the previous cohort and in the one fit, includes 0 in the new); "
         "marks = whether the 95 % band excludes 0 at the Passive-group peak and the Active negative lobe; inside the "
         "previous panel, right: one grey dot per 4-mouse set of the previous Passive group (its 1-8 s peak), all above the "
         "dashed new-cohort line; the label 'no set of 4 as weak as new cohort' points at the gap.")
HL_KR = ("세 칸 (이전만 | 새만 | 두 코호트 한 fit); 노란 띠 = 처음 1-8 s; 노란 화살표 = Passive 그룹 1-8 s 봉우리 (이전과 한 fit "
         "에서는 띠가 0 위, 새에서는 0 포함); 표시 = Passive 그룹 봉우리와 Active 음의 lobe 에서 95 % 띠가 0 을 빼는지; 이전 칸 "
         "오른쪽: 이전 Passive 그룹 4마리 조합마다 회색 점 하나 (그 조합의 1-8 s 봉우리), 모두 새 코호트 점선 위; 라벨 'no set of "
         "4 as weak as new cohort' 가 그 틈을 가리킴.")
LK = (REG[f'assays_models/tests.csv|{json.dumps({"test_id": "DF_counts_Passive_mor_prev"})}|value|one|x1']["text"],
      REG[f'assays_models/tests.csv|{json.dumps({"test_id": "DF_counts_Passive_mor_new"})}|value|one|x1']["text"])
WHY_OLD_EN = ("[Why the cohorts differ: not settled] (COHORT_DIFF_EXPLAIN_20261209) The pooled curve leans to the previous "
              f"cohort, which has more licks (Passive group morphine-day licks {LK[0]} vs {LK[1]}); ridge shrinkage on the "
              "smaller new data, different new-cohort licking and the rig / protocol all coincide with cohort and were not "
              "separated. ")
WHY_NEW_EN = ("[Why the cohorts differ: not settled] (COHORT_DIFF_EXPLAIN_20261209, COHORT_DIFF_CAUSES_20261209) The pooled "
              f"curve leans to the previous cohort, which has more licks (Passive group morphine-day licks {LK[0]} vs "
              f"{LK[1]}). Fewer mice with ridge shrinkage on the smaller new data was tested (next paragraph) and cannot "
              "explain the difference alone (for the Active group only partly tested); different new-cohort licking and "
              "the rig / protocol still coincide with cohort and cannot be separated. ")
WHY_OLD_KR = ("[코호트가 왜 다른가: 아직 못 가름] (COHORT_DIFF_EXPLAIN_20261209) 합친 곡선은 lick 이 더 많은 이전 코호트 쪽으로 "
              f"기움 (Passive 그룹 모르핀 날 lick {LK[0]} vs {LK[1]}); 작은 새 자료의 ridge 수축, 새 코호트의 다른 lick 행동, "
              "rig / protocol 이 모두 코호트와 겹쳐 나누지 못함. ")
WHY_NEW_KR = ("[코호트가 왜 다른가: 아직 못 가름] (COHORT_DIFF_EXPLAIN_20261209, COHORT_DIFF_CAUSES_20261209) 합친 곡선은 lick "
              f"이 더 많은 이전 코호트 쪽으로 기움 (Passive 그룹 모르핀 날 lick {LK[0]} vs {LK[1]}). 쥐 수가 적음 + 작은 새 "
              "자료의 ridge 수축은 검사했고 (다음 단락) 그것만으로는 차이를 설명 못 함 (Active 는 일부만 검사); 새 코호트의 "
              "다른 lick 행동과 rig / protocol 은 여전히 코호트와 겹쳐 나눌 수 없음. ")
SPLIT_EN, SPLIT_KR = "Cohort-specific filters gave no detectable held-out gain", "코호트마다 filter 를 따로 주어도"
# fix round 3 (12-10): each seal time is written in full right after its package and file name ('COHORT_DIFF_CAUSES_...:
# RULES.md sealed YYYY-MM-DD HH:MM:SS'), so check_B.py can verify it against that file's .sha256 seal record (sha256 of
# the file first) and strip it before the numeric-token check (no global design tokens for its digits any more)
CAUSE_EN = (
    f"[Cause tests (exploratory)] (COHORT_DIFF_CAUSES_20261209: RULES.md sealed {SEAL}, before any result; RULES_v2.md "
    f"sealed {SEAL[:10]} {SEAL2}, after the 7-2 run, changed only the order of one reproduction check, no result rule; "
    f"no correction for multiple tests) 7-1 fewer mice + ridge: the C02 per-cohort fit was refitted on every "
    f"4-mouse subset of the previous cohort. Subsets as weak as the new cohort: Passive group {N['p10_k']} of "
    f"{N['p10_n']} (1-8 s peak), Active {N['a10_k']} of {N['a10_n']} (5-23 s minimum); with lambda scaled to the pause "
    f"counts also {N['psc_k']} of {N['psc_n']} and {N['asc_k']} of {N['asc_n']}. Passive group subset peaks: median "
    f"{N['p10_med']} (range {N['p10_min']} to {N['p10_max']}) vs new cohort {N['p10_new']} and all 8 previous mice "
    f"{N['p10_prev']} (previous-cohort panel, right): the weakest subset is still above the new cohort, but the subset median is below "
    f"all 8 mice, so part of the size gap may still be sample size (inference). Active subset minimum: median {N['a10_med']} "
    f"(weakest {N['a10_max']}) vs new {N['a10_new']}: every subset keeps a negative lobe. Pre-declared rule: <= 5 % of "
    f"subsets as "
    f"weak -> sample size + ridge cannot explain it alone. Subsets share mice, so the share is descriptive, not a p "
    f"value. Limit: Active subsets keep {N['a_pm_min']}-{N['a_pm_max']} morphine-day pauses vs {N['a_npm']} in the new "
    f"Active; scaling lambda matches only the penalty per pause, so the 'few morphine-day pauses' part of the Active "
    f"difference is not fully tested by 7-1. 7-3 raw data, no model: pause-share excess 3-9 s after a drop (morphine "
    f"minus natural reward), Passive group median new {N['pW2_new']} vs previous {N['pW2_prev']} % points, exact "
    f"Mann-Whitney p {N['pW2_p']} ({N['pW2_n']}): smaller in the new cohort, no detectable difference. Active: the raw "
    f"measure does not mirror the previous negative lobe (previous 9-23 s median {N['aW3_prev']}; a negative lobe would be "
    f"below 0), so it "
    f"cannot separate the causes. New Active morphine-day pauses are not clustered in the last third of the session "
    f"(median share {N['af3_new']}, below the pre-declared cut of one half; terminal-pause share {N['af3_tn']}): no sign "
    f"of end-of-session quitting. 7-2 day sets: without day 13, without day 14, or with natural reward = days 4-5 only "
    f"(days 14-16 out), the new - previous estimate at the key lag stays at ×{N['r_min']}-×{N['r_max']} of C02; the "
    f"band stays below 0 at all {N['pc_k']} of {N['pc_n']} reference lags only for the Passive group without day 13; "
    f"the other {N['n_partly']} day-set results are 'partly kept' (the band touches 0 at the ends of the reference lag "
    f"range: with natural reward = days 4-5 only the Passive group loses {N['la_lost']} of {N['la_ref']} reference lags at "
    f"the start, {N['la_from']}-{N['la_to']} s, including the key lag {N['la_key']} s; the other 4 results lose "
    f"{N['lb_P_n']} of {N['lb_P_ref']} to {N['lc_A_n']} of {N['lc_A_ref']} lags; where lags are lost the band is wider "
    f"and / or the estimate smaller) -> open by the pre-declared rule. "
    f"Not separable with these data: mouse licking vs rig / protocol constants (both coincide with cohort).")
CAUSE_KR = (
    f"[원인 검사 (탐색)] (COHORT_DIFF_CAUSES_20261209: RULES.md 는 {SEAL} 에 봉인, 모든 결과 전; RULES_v2.md 는 7-2 실행 "
    f"뒤 {SEAL[:10]} {SEAL2} 에 봉인, 재현 확인 하나의 순서만 바꿈, 결과 규칙은 안 바뀜; 다중 "
    f"검정 보정 없음) 7-1 쥐 수 + ridge: 이전 코호트의 4마리 조합마다 C02 코호트별 fit 을 다시 함. 새 코호트만큼 약한 "
    f"조합: Passive 그룹 {N['p10_n']}개 중 {N['p10_k']}개 (1-8 s 봉우리), Active {N['a10_n']}개 중 {N['a10_k']}개 "
    f"(5-23 s 최소); pause 수에 맞춘 λ 에서도 {N['psc_n']}개 중 {N['psc_k']}개, {N['asc_n']}개 중 {N['asc_k']}개. "
    f"Passive 그룹 조합 봉우리: 중앙값 {N['p10_med']} (범위 {N['p10_min']} ~ {N['p10_max']}) vs 새 코호트 "
    f"{N['p10_new']}, 이전 8마리 전체 {N['p10_prev']} (이전 코호트 칸 오른쪽): 가장 약한 조합도 새 코호트보다 위이지만, 조합 "
    f"중앙값은 8마리 전체보다 낮아 크기 차이의 일부는 표본 크기 탓일 수 있음 (추론). Active 조합 최소: 중앙값 {N['a10_med']} "
    f"(가장 약한 {N['a10_max']}) vs 새 {N['a10_new']}: 모든 조합에 음의 lobe 가 남음. 사전 규칙: 새 코호트만큼 약한 조합 "
    f"5 % 이하 -> 표본 크기 + ridge 만으로는 설명할 수 없음. 조합은 쥐를 공유하므로 비율은 묘사이고 p 값이 아님. "
    f"한계: Active 조합의 모르핀 날 pause 는 {N['a_pm_min']}-{N['a_pm_max']}개로 새 Active ({N['a_npm']}개) 만큼 "
    f"적지 않음; λ 조정은 pause 하나당 벌점만 맞추므로 Active 차이의 '모르핀 날 pause 가 적음' 부분은 7-1 로 다 검사되지 "
    f"않음. 7-3 원자료 (모델 없음): 방울 뒤 3-9 s 의 pause 비율 초과 (모르핀 − natural reward), Passive 그룹 중앙값 새 "
    f"{N['pW2_new']} vs 이전 {N['pW2_prev']} %p, 정확 Mann-Whitney p {N['pW2_p']} ({N['pW2_n']}): 새 코호트가 작은 쪽, "
    f"차이 안 보임. Active: 원자료 지표가 이전 음의 lobe 를 비추지 않음 (이전 9-23 s 중앙값 {N['aW3_prev']}; 음의 lobe 면 0 아래) "
    f"-> 이 길로는 원인을 못 가름. 새 Active 의 모르핀 날 pause 는 세션 뒤 1/3 에 몰리지 않음 (비율 중앙값 "
    f"{N['af3_new']}, 사전 기준인 절반보다 작음; 끝 pause 비율 {N['af3_tn']}) -> 세션 끝 그만두기의 근거 없음. 7-2 날 "
    f"묶음: 13일 빼기, 14일 빼기, natural reward = 4-5일만 (14-16일 빼기) 에서 대표 lag 의 새 − 이전 = C02 의 "
    f"×{N['r_min']}-×{N['r_max']}; band 가 기준 lag {N['pc_n']}점 중 {N['pc_k']}점 모두에서 0 아래인 것은 13일 빼기의 "
    f"Passive 그룹뿐; 나머지 {N['n_partly']}개는 '일부 유지' (band 가 0 에 닿는 곳은 기준 lag 범위의 끝: natural reward = "
    f"4-5일만의 Passive 그룹은 기준 lag {N['la_ref']}점 중 {N['la_lost']}점을 앞쪽 {N['la_from']}-{N['la_to']} s 에서 잃고, "
    f"대표 lag {N['la_key']} s 도 그 안에 있음; 나머지 4개는 {N['lb_P_ref']}점 중 {N['lb_P_n']}점 ~ {N['lc_A_ref']}점 중 "
    f"{N['lc_A_n']}점을 잃음; 잃은 곳에서 band 가 넓어지거나 / 점 추정이 줄어듦) -> 사전 규칙으로 열림. 이 자료로 못 가름: "
    f"쥐 lick 행동 vs rig / protocol 상수 (둘 다 코호트와 겹침).")
SRC_OLD_EN = ("[Sources] COMBINED/C02_drugfilter/DF_drug_filters_with_bands.csv (curves); COMBINED/PI_ONE_COHORT_20261209/"
              "assays_models/tests.csv (DF_*); NEXT_LEVEL_20261207/COHORT_DIFF_EXPLAIN_20261209/EXPLANATION_KR.md.")
SRC_OLD_KR = ("[출처] COMBINED/C02_drugfilter/DF_drug_filters_with_bands.csv (곡선); COMBINED/PI_ONE_COHORT_20261209/"
              "assays_models/tests.csv (DF_*); NEXT_LEVEL_20261207/COHORT_DIFF_EXPLAIN_20261209/EXPLANATION_KR.md.")
CFILES = ("README.md, RULES.md, RULES_v2.md, T71_subsets.csv ({}), T71_summary.csv, T72_summary.csv, T72_lost_lags.csv, "
          "T73_tests.csv, T73_group_summary.csv, T73_reads.csv, T73_mouse_metrics.csv, numbers_registry.csv, slide_spec.json")
SRC_NEW_EN = SRC_OLD_EN[:-1] + f"; {CAU}/ (cause tests: " + CFILES.format("previous-cohort panel, right") + ")."
SRC_NEW_KR = SRC_OLD_KR[:-1] + f"; {CAU}/ (원인 검사: " + CFILES.format("이전 코호트 칸 오른쪽") + ")."
# (fix 1, 12-11: + the audit-H20 paragraph that figs_B.py writes after the held-out evidence)
ORDER_EN = ("[This slide]", "[Label]", "[Pooled shape]", "[Per cohort]", "[Why the cohorts differ", "[Cause tests",
            "[Held-out evidence, mouse level]", "[Shape under other settings", "[Figure marks]",
            ("[Star-11 intake]", "[★11 intake]"), "[Sources]")
ORDER_KR = ("[이 슬라이드]", "[라벨]", "[합친 모양]", "[코호트별]", "[코호트가 왜 다른가", "[원인 검사", "[held-out 증거, 쥐 단위]",
            "[다른 설정에서의 모양", "[그림 표시]", "[★11 섭취]", "[출처]")


THIS_END_EN, THIS_END_KR = " Lags 1-60 s shown.", " 1-60 s lag 표시."
THIS_ADD_EN = (" Inside the previous-cohort panel, right: one grey dot per 4-mouse set of the previous Passive group (its "
               "1-8 s peak; [Cause tests] 7-1).")
THIS_ADD_KR = " 이전 코호트 칸 안 오른쪽: 이전 Passive 그룹 4마리 조합마다 회색 점 하나 (그 조합의 1-8 s 봉우리; [원인 검사] 7-1)."


def renote(paras, why_old, why_new, split, cause, src_old, src_new, order, this_end, this_add):
    """the notes list after the change, made from the list before OR after it (idempotent)"""
    out = []
    for p in paras:
        if p.startswith(order[5]):                       # the cause paragraph (second run): rebuilt below
            continue
        if p.startswith(order[0]):                       # [This slide] + one sentence on the 4-mouse sets
            if not p.endswith(this_add):
                assert p.endswith(this_end), ("unexpected 'this slide' paragraph", p[-80:])
                p = p + this_add
            out.append(p)
        elif p.startswith(order[4]):
            head, sep, tail = p.partition(split)
            assert sep and head in (why_old, why_new), ("unexpected 'why' paragraph", head[:120])
            out += [why_new + sep + tail, cause]
        elif p.startswith(order[-1]):
            assert p in (src_old, src_new), ("unexpected sources paragraph", p[:120])
            out.append(src_new)
        else:
            out.append(p)
    tags = [next(t for t in order if q.startswith(t)) for q in out]
    assert tags == list(order), tags
    return out


changes = []
for k, v in (("title_en", TITLE_EN), ("title_kr", TITLE_KR), ("message_en", MSG_EN), ("takehome_en", MSG_EN),
             ("message_kr", MSG_KR), ("takehome_kr", MSG_KR), ("highlight_en", HL_EN), ("highlight_kr", HL_KR)):
    if s[k] != v:
        s[k] = v
        changes.append(k)
for lst, args in (("notes_en_list", (WHY_OLD_EN, WHY_NEW_EN, SPLIT_EN, CAUSE_EN, SRC_OLD_EN, SRC_NEW_EN, ORDER_EN,
                                     THIS_END_EN, THIS_ADD_EN)),
                  ("notes_kr_list", (WHY_OLD_KR, WHY_NEW_KR, SPLIT_KR, CAUSE_KR, SRC_OLD_KR, SRC_NEW_KR, ORDER_KR,
                                     THIS_END_KR, THIS_ADD_KR))):
    new = renote(s[lst], *args)
    if new != s[lst]:
        s[lst] = new
        changes.append(lst)
s["notes_en"], s["notes_kr"] = "\n".join(s["notes_en_list"]), "\n".join(s["notes_kr_list"])
for f in ("README.md", "RULES.md", "RULES_v2.md", "T71_subsets.csv", "T71_summary.csv", "T72_summary.csv",
          "T72_lost_lags.csv", "T73_tests.csv", "T73_group_summary.csv", "T73_reads.csv", "numbers_registry.csv"):
    if f"{CAU}/{f}" not in s["sources"]:
        s["sources"].append(f"{CAU}/{f}")
        changes.append(f"sources +{f}")

# claims (expressions on the registered values; check_B.py evaluates them on its own re-read values)
q = lambda name: f"N['{ID[name]}']"  # noqa: E731
ratios = ", ".join(q(r) for r in RATIOS)
CLAIMS = [
    ("cause 7-1: no previous-cohort 4-mouse subset as weak as the new cohort (Passive group and Active, lambda 10 and "
     "lambda scaled)", f"{q('p10_k')} == 0 and {q('a10_k')} == 0 and {q('psc_k')} == 0 and {q('asc_k')} == 0"),
    ("cause 7-1: weakest Passive group subset peak above the new-cohort peak", f"{q('p10_min')} > {q('p10_new')}"),
    ("cause 7-1: every Active subset keeps a dip (weakest minimum below 0 and below the new-cohort minimum)",
     f"{q('a10_max')} < 0 and {q('a10_max')} < {q('a10_new')}"),
    ("cause 7-1: subset median peak below all 8 previous mice (part of the gap may be sample size)",
     f"{q('p10_med')} < {q('p10_prev')}"),
    ("cause 7-1 limit: Active subsets keep more morphine-day pauses than the new Active", f"{q('a_pm_min')} > {q('a_npm')}"),
    ("cause 7-3: Passive group raw post-drop excess smaller in the new cohort, no detectable difference",
     f"{q('pW2_new')} < {q('pW2_prev')} and {q('pW2_p')} >= 0.05"),
    ("cause 7-3: the raw Active measure does not mirror the previous dip (previous median above 0)", f"{q('aW3_prev')} > 0"),
    ("cause 7-3: new Active morphine-day pauses not clustered in the last third (median below one half)",
     f"{q('af3_new')} < 0.5"),
    ("cause 7-2: every day-set estimate inside the stated ratio range and >= 50 % of C02",
     f"min({ratios}) == {q(R_LO)} and max({ratios}) == {q(R_HI)} and min({ratios}) >= 0.5"),
    ("cause 7-2: only the Passive group without day 13 keeps the band at every reference lag; the other 5 partly",
     f"{q('pc_k')} == {q('pc_n')} and {q('n_partly')} == 5"),
    # fix round 2 (12-10)
    ("cause 7-2 (fix round 2): with natural reward = days 4-5 only the Passive group loses most reference lags (more "
     "than half), the key lag inside the lost range",
     f"{q('la_lost')} > {q('la_ref')} / 2 and {q('la_from')} <= {q('la_key')} <= {q('la_to')}"),
    ("cause 7-2 (fix round 2): the other 4 partly-kept results lose between 2 of 19 and 9 of 56 lags",
     f"min({q('lb_P_n')}, {q('la_A_n')}, {q('lb_A_n')}, {q('lc_A_n')}) == {q('lb_P_n')} and "
     f"max({q('lb_P_n')}, {q('la_A_n')}, {q('lb_A_n')}, {q('lc_A_n')}) == {q('lc_A_n')} and {q('n_partly')} - 1 == 4"),
]
have = {c["claim"] for c in s["claims"]}
NV = {it["id"]: it["value"] for it in B["numbers"] if it["fmt"] != "str"}
for text, expr in CLAIMS:
    assert eval(expr, {"abs": abs}, {"N": NV}), text  # noqa: S307
    if text not in have:
        s["claims"].append({"claim": text, "expr": expr})
        changes.append("claim")

# fix round 3 (12-10): NO design tokens for the seal-time digits any more (they let a bare '57' / '52' / '53' anywhere in
# Part B pass the number check). The two seal times are written in full after their file names (CAUSE_EN / CAUSE_KR);
# check_B.py verifies each against the named file's .sha256 record (file sha256 first) and strips it before the token
# check. Asserted here: both full seal times are in both notes, and no seal-time token is a design token.
for _txt in (CAUSE_EN, CAUSE_KR):
    assert f"RULES.md" in _txt and SEAL in _txt and f"{SEAL[:10]} {SEAL2}" in _txt, _txt[:200]
for _t in ("57", "52", "53"):
    assert _t not in B["design_tokens"], ("seal-time digits must not be design tokens", _t)

# EN = KR in content: every number of the B6 EN notes appears at least as often in the KR notes (make_pi_final_v2 rule)
NUM = re.compile(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?:e-\d+)?")
ce = Counter(t.lstrip("+-") for t in NUM.findall("\n".join(s["notes_en_list"])))
ck = Counter(t.lstrip("+-") for t in NUM.findall("\n".join(s["notes_kr_list"])))
short = {t: (n, ck.get(t, 0)) for t, n in ce.items() if ck.get(t, 0) < n}
assert not short, short
assert "\n" not in MSG_EN and len(MSG_EN) <= 125 and TITLE_EN.count("\n") <= 1 and len(TITLE_EN) <= 175
EN_ALL = " ".join([TITLE_EN, MSG_EN, HL_EN] + s["notes_en_list"])
KR_ALL = " ".join([TITLE_KR, MSG_KR, HL_KR] + s["notes_kr_list"])
for bad in (r"\bsame\b", r"\bsimilar", r"\bdid not\b", r"\bwater\b", r"\bdrank\b", r"\bequal\b"):
    assert not re.search(bad, EN_ALL, 0 if bad == r"\bequal\b" else re.I), bad   # as make_pi_final_v2 ('Equal Access')
for bad in ("같음", "같은", "비슷", "먹", "물 "):
    assert bad not in KR_ALL, bad
assert not re.search(r"Passive(?! group|-group| 그룹)", EN_ALL + " " + KR_ALL)

# ------------------------------------------------------------------------------------------ DECK v3 TEXT PASS (12-11)
# ONE original term per measure / model (deck\PI_TERMS_20261210\TERMS.md + terms.csv; the deviations.csv rows of slides
# 15-27 = B1-B13): applied to EVERY Part B slide (title, message / take-home, highlight, notes), after the other patch
# steps so that the texts patch_specs_v2.py adds (B2 / B6 star-11) are covered too. Idempotent (a second run changes
# nothing). check_B.py scans for the old terms again. Package and file names (DOSE_AGENCY, family_values.csv,
# behaviour_stopglm ...) are never touched (case-sensitive rules, word boundaries; 'GLM family' = a family of readouts).
_FAM = "⁣FAM⁣"           # placeholder (an invisible separator) while the yoke-pair rules run
TERMS_EN = [
    (r"\b[Ss]top / pause GLM\b", "pause GLM"), (r"\bstop-GLM\b", "pause GLM"), (r"\bPause model\b", "pause GLM"),
    (r"GLM family", "GLM " + _FAM),
    (r"\byoke families\b", "yoke pairs"), (r"\byoke family\b", "yoke pair"),
    (r"\bfamily-paired(?=,)", "yoke pairs"), (r"\bfamily-paired\b", "yoke-pair"),
    (r"\bFamily pairing\b", "Yoke pairing"), (r"\bfamily pairing\b", "yoke pairing"),
    (r"\bfamily (?=(?:d|test|tests|gap|gaps|difference|differences|change|changes|level|mean|means|sign-flip|values|"
     r"value|count|counts|lines|line|split|signs?)\b)", "yoke-pair "),
    (r"\bfamilies\b", "yoke pairs"), (r"\bFamilies\b", "Yoke pairs"), (r"\bfamily\b", "yoke pair"),
    (r"\bFamily\b", "Yoke pair"), (r"yoke pair pairs\b", "yoke pairs"), (_FAM, "family"),
    (r"\[Star-11 intake\]", "[★11 intake]"), (r"\[Star-11\]", "[★11]"), (r"\b[Ss]tar[- ]11\b", "★11"),
    (r"(?<!Wilcoxon )\bexact signed-rank\b", "exact Wilcoxon signed-rank"),
    (r"(?<!Wilcoxon )\bsigned-rank p\b", "Wilcoxon p"),          # fix 1: 'exact Wilcoxon signed-rank p' stays as it is
    (r"\bexact MWU\b", "exact Mann-Whitney"), (r"\bMWU\b", "Mann-Whitney"),
    (r"\bhot plate\b", "HOT"), (r"\btail immersion\b", "TI"),
    (r"\breceived its partner's drops\b", "was delivered its partner's drops"),
    (r"\bAgency\b", "Choice"), (r"\bagency\b", "choice"),
    (r"\bActive dip\b", "Active negative lobe"), (r"\bthe drop filter\b", "the reward filter"),
    (r"\bState decoder\b", "Substance decoder"), (r"\bstate decoder\b", "substance decoder"),
]
TERMS_KR = [
    (r"멈춤 GLM", "pause GLM"), (r"멈춤 모델", "pause GLM"),
    (r"yoke family", "yoke pair"), (r"family 짝", "yoke pair"),
    (r"(?<![A-Za-z_])family(?![A-Za-z_])", "yoke pair"),         # (Hangul is a word letter: no \b before a particle)
    (r"방울 filter", "reward filter"), (r"방울당", "drop 하나당"), (r"방울", "drop"),
    (r"정확 signed-rank", "정확 Wilcoxon signed-rank"), (r"(?<!Wilcoxon )\bsigned-rank p\b", "Wilcoxon p"),
    (r"\bMWU\b", "Mann-Whitney"), (r"hot plate", "HOT"), (r"꼬리 담금 지연", "TI"), (r"꼬리 담금", "TI"),
    (r"주체성", "선택"), (r"상태 decoder", "substance decoder"), (r"Active dip", "Active 음의 lobe"),
    (r"Star-11", "★11"), (r"star 11", "★11"),
    (r"yoke pair 짝은", "yoke pair는"), (r"yoke pair은", "yoke pair는"),   # fix 1: the particle after 'pair' (13 slides)
]
TERMS_BANNED_EN = (r"(?<!GLM )\bfamil(?:y|ies)\b", r"[Ss]tar[- ]11", r"\bMWU\b", r"\bhot plate\b", r"\btail immersion\b",
                   r"tail-immersion latencies", r"\bagency\b", r"\bActive dip\b", r"\bstate decoder\b", r"\bsimple RPE\b",
                   r"\bMackintosh\b", r"RPE 2-alpha", r"RPE \(t-1\)", r"\balpha[-+]", r"baseline \+ time only",
                   r"\bunseen\b", r"reacts at once", r"learning rule", r"\bwork(?:ed)? hard", r"\bTI (?:gain|loss)\b",
                   r"analgesia (?:gain|loss)", r"received its partner", r"\bdrop filter\b", r"\bPause model\b",
                   # fix 1 (12-11, the four checkers): a lone 'dip', the doubled test name, the split model name
                   r"\bdip\b", r"pauses again", r"Wilcoxon Wilcoxon", r"meta- RPE", r"\blost it\b")
TERMS_BANNED_KR = (r"(?<![A-Za-z_])family(?![A-Za-z_])", r"방울", r"꼬리 담금", r"주체성", r"멈춤 (?:GLM|모델)", r"상태 decoder", r"단순 RPE",
                   r"학습 규칙", r"보지 않은", r"바로 반응", r"더 일할", r"기준선 \+ 시간", r"다시 핥기", r"Star-11",
                   # fix 1 (12-11): the KR paraphrases of reward rate / held out / dose slope, the particle after 'pair'
                   r"보상 속도", r"처음 보는 쥐", r"drop 기울기", r"다시 멈춤", r"yoke pair은", r"(?<![A-Za-z])dip(?![A-Za-z])")


def terms_pass(text, rules):
    for pat, rep in rules:
        text = re.sub(pat, rep, text)
    return text


n_terms = 0
for sl in B["slides"]:
    for k in ("title_en", "takehome_en", "message_en", "highlight_en"):
        new = terms_pass(sl[k], TERMS_EN)
        n_terms += new != sl[k]
        sl[k] = new
    for k in ("title_kr", "takehome_kr", "message_kr", "highlight_kr"):
        new = terms_pass(sl[k], TERMS_KR)
        n_terms += new != sl[k]
        sl[k] = new
    for k, rules in (("notes_en_list", TERMS_EN), ("notes_kr_list", TERMS_KR)):
        new = [terms_pass(p_, rules) for p_ in sl[k]]
        n_terms += sum(a != b for a, b in zip(new, sl[k]))
        sl[k] = new
    sl["notes_en"], sl["notes_kr"] = "\n".join(sl["notes_en_list"]), "\n".join(sl["notes_kr_list"])
    en_all = " ".join([sl["title_en"], sl["takehome_en"], sl["highlight_en"]] + sl["notes_en_list"])
    kr_all = " ".join([sl["title_kr"], sl["takehome_kr"], sl["highlight_kr"]] + sl["notes_kr_list"])
    for bad in TERMS_BANNED_EN:
        assert not re.search(bad, en_all), (sl["slide"], bad, re.findall(r".{0,40}" + bad + r".{0,20}", en_all)[:2])
    for bad in TERMS_BANNED_KR:
        assert not re.search(bad, kr_all), (sl["slide"], bad, re.findall(r".{0,40}" + bad + r".{0,20}", kr_all)[:2])
    assert _FAM not in en_all and sl["message_en"] == sl["takehome_en"] and sl["message_kr"] == sl["takehome_kr"]
changes.append(f"text pass: {n_terms} fields changed")

FB.write_text(json.dumps(B, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"patch_B6_causes_20261209: {len(changes)} changes ({', '.join(changes) if changes else 'none: already patched'}); "
      f"{len(NEW_IDS)} new numbers ({len(B['numbers'])} registered); seal {SEAL}; ratio range {N['r_min']}-{N['r_max']} "
      f"({R_LO} / {R_HI})")
