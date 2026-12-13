r"""spec_A.py - spec_A.json for the final PI deck v2, PART A (slides A1-A14): per slide EN + KR finding title, ONE
message line, the arrow / highlight description, speaker notes EN + KR, the figure path and the figure's annotation
strings. Every number is a placeholder {{SRC:ID:FIELD|FMT}} rendered from a source table with the ONE rounding rule
(fmt_A.py, half-up); templates are stored beside the rendered text, and every title / message claim is listed with
its condition on the tables, so check_A.py can re-render and assert everything.

Sources (read only):
  beh   COMBINED\PI_ONE_COHORT_20261209\behaviour\tests.csv                      (sealed one-cohort rules)
  bsg   COMBINED\TRANSITION_TRAJECTORIES_20261209\behaviour_stopglm\tests.csv     (FIXED tests, 12-09 CHANGES.md)
  mic   COMBINED\ONE_COHORT_EXTRA_20261209\microstructure\tests.csv
  A     deck\pi_final_v2\tables_A\tests_A.csv   (new here: compute_A.py, the sealed rules)
  dir   deck\pi_final_v2\tables_A\cohort_directions.csv (k of n yoke pairs per cohort, from the yoke pair tables)
  pre   NEXT_LEVEL_20261207\TRANSITIONS_PLICK_20261209\tables\preregistered_m18_quoted.csv (m18 json, quoted)
  reeng NEXT_LEVEL_20261207\REENG\contrasts_tests.csv (REENG's own pre-registered P-R2, quoted)
Fix round 4 (2026-12-10): every finding-slide message is ONE sentence of <= 125 characters (binding format; check_A.py):
A4, A6, A7, A8, A10, A11, A12, A13, A14 shortened, the moved clauses are in the notes (A4 the two median ratios, A10 'not
detectable pooled', A13 'in Withdrawal the Passive group came back more'; the others were there already); no claim
changed. A5 KR title breaks before '자기'; the A14 notes tag holds no edit history ('not on the slide or in this figure').
PI deck v3 pilot (2026-12-10): A2 (message, highlight, notes [Panels] / [Highlight]), A3 / A7 / A13 (highlight with
placeholder counts; the figure sentence of [Source]) describe the new panels of THE UNIFORM FIGURE RULE
(code\fig_grammar.py, FIGURE_RULES.md); every statistic and number of the notes is kept; no claim changed.
Deck v3 Part A text pass (2026-12-11): the original terms of deck\PI_TERMS_20261210 (yoke pair, PR, p(lick), licks/min,
REENG P2, ILI peak, bout starts / min, drop, heterogeneity p, ★11; 'Passive group (own PR)' on days 11-18); every
group difference from day 11 read as choice history + dose (READ11_*); six new slides (A3lpm, A8pre, A9t1, A10d15,
A11ws, A12bp) and the audit notes lines (H01, H02, H06, H09, H10, H12-H14, M01-M03, M05-M07, M10, M13-M16); a number
from another table is registered with R() / RT() (spec_A.json 'registry'; check_A.py re-reads every cell).
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fmt_A as F  # noqa: E402

ROOT = HERE.parent
PH = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201")
SRC = {
    "beh": (PH / "COMBINED" / "PI_ONE_COHORT_20261209" / "behaviour" / "tests.csv", "test_id"),
    "bsg": (PH / "COMBINED" / "TRANSITION_TRAJECTORIES_20261209" / "behaviour_stopglm" / "tests.csv", "test_id"),
    "mic": (PH / "COMBINED" / "ONE_COHORT_EXTRA_20261209" / "microstructure" / "tests.csv", "test_id"),
    "A": (ROOT / "tables_A" / "tests_A.csv", "test_id"),
    "dir": (ROOT / "tables_A" / "cohort_directions.csv", None),
    "pre": (PH / "NEXT_LEVEL_20261207" / "TRANSITIONS_PLICK_20261209" / "tables" / "preregistered_m18_quoted.csv",
            None),
    "reeng": (PH / "NEXT_LEVEL_20261207" / "REENG" / "contrasts_tests.csv", "test"),
    # deck v3 (12-11): the minute-by-minute transition package (RULES.md sealed before any result)
    "min": (PH / "COMBINED" / "TRANSITION_MINUTES_20261210" / "tables" / "tests.csv", "test_id"),
    "mpk": (PH / "COMBINED" / "TRANSITION_MINUTES_20261210" / "tables" / "peaks.csv", "transition"),
    # deck v3 (12-11): the lick / pupil pattern package (RULES.md sealed before any result; its tests.csv)
    "lp": (PH / "COMBINED" / "LICK_PUPIL_PATTERNS_20261210" / "tables" / "tests.csv", "test_id"),
    # deck v3.1 (12-12): the interval-between-drops package (RULES.md sealed before any result; its tests.csv)
    "di": (PH / "COMBINED" / "DROP_INTERVAL_20261212" / "tables" / "tests.csv", "test_id"),
    "dt": (PH / "COMBINED" / "DAILY_TRAJECTORY_20261212" / "tables" / "tests.csv", "test_id"),   # v3.4
    # deck v3 (12-11): the marks of the slides drawn here that are not in a source table (BH over the slide's columns,
    # the pre-registered tests' marks); written by figs_A.py, every row recomputed by check_A.py
    "mk": (ROOT / "tables_A" / "sig_marks_A.csv", None),
}
# ------------------------------------------------------------------------------------------------ number registry
# deck v3 (12-11): a number that lives in another source table (one cell picked by a row selector, or an aggregate of
# the selected rows, or a number in a text log line) is written as {{reg:<id>:value|<fmt>}}; R() / RT() record the
# selector in REG (written to spec_A.json 'registry'); check_A.py re-reads every cell with its own code
AN = Path(r"<PROJECT_ROOT>\analysis")
REG = {}
_RCACHE = {}


def _rtable(file):
    if file not in _RCACHE:
        _RCACHE[file] = pd.read_csv(AN / file, low_memory=False)
    return _RCACHE[file]


def reg_value(rid):
    """the value of one registered number (txt: the token string as written in the log, formatted by the code)"""
    r = REG[rid]
    if r["kind"] == "txt":
        lines = (AN / r["file"]).read_text(encoding="utf-8").splitlines()
        hit = [s for s in lines if s.startswith(r["where"])]
        assert len(hit) == 1, (r["file"], r["where"], len(hit))
        s = hit[0]
        j = s.index(r["column"]) + len(r["column"])
        tok = s[j:].split()[0].strip(",;|")
        float(tok)
        return tok
    if r["kind"] == "json":
        if r["file"] not in _RCACHE:
            _RCACHE[r["file"]] = json.loads((AN / r["file"]).read_text(encoding="utf-8"))
        v = _RCACHE[r["file"]]
        for k in r["where"].split("."):
            v = v[k]
        return float(v)
    t = _rtable(r["file"])
    m = np.ones(len(t), bool)
    for c, v in r["where"].items():
        col = t[c].astype(str).to_numpy()
        m &= np.isin(col, [str(x) for x in v]) if isinstance(v, list) else (col == str(v))
    rows = t[m]
    if r["agg"] is None:
        assert len(rows) == 1, (r["file"], r["where"], len(rows))
        v = rows[r["column"]].iloc[0]
    else:
        assert len(rows) >= 1, (r["file"], r["where"])
        x = rows[r["column"]].astype(float)
        v = x.abs().max() if r["agg"] == "absmax" else getattr(x, r["agg"])()
    if r["kind"] == "str":
        return str(v)
    v = float(v)
    return abs(v) if r["absval"] else v


def R(file, where, col, code, agg=None, absval=False, kind="num"):
    """one registered number: file (relative to analysis\\), a row selector {column: value or [values]} (exactly one
    row, or the rows an aggregate 'min' / 'max' / 'mean' / 'median' / 'sum' / 'absmax' runs over), the column, the format
    code; kind 'json' = where is a dotted key path in a JSON file (col None)"""
    key = json.dumps(dict(file=file, where=where, col=col, agg=agg, absval=absval, kind=kind), sort_keys=True)
    rid = "r" + hashlib.sha1(key.encode("utf-8")).hexdigest()[:12]
    REG[rid] = dict(id=rid, file=file, where=where, column=col, agg=agg, absval=absval, kind=kind)
    reg_value(rid)                                      # the selector must work now (asserted)
    return P("reg", rid, "value", code)


def RT(file, prefix, token, code):
    """one registered number from a text log: the line starting with prefix, the number right after token"""
    key = json.dumps(dict(file=file, prefix=prefix, token=token), sort_keys=True)
    rid = "t" + hashlib.sha1(key.encode("utf-8")).hexdigest()[:12]
    REG[rid] = dict(id=rid, file=file, where=prefix, column=token, agg=None, absval=False, kind="txt")
    reg_value(rid)
    return P("reg", rid, "value", code)
PH_RE = re.compile(r"\{\{([a-z]+|A):([^:{}]+):([A-Za-z0-9_]+)\|([a-z0-9]+)\}\}")
FLOOR = {"p_signflip": "p_signflip_floor", "p_wilcoxon": "p_wilcoxon_floor", "p_head": "p_head_floor",
         "p_strat": "p_strat_floor"}


def load_tables():
    T = {}
    for k, (p, idx) in SRC.items():
        d = pd.read_csv(p)
        if k == "dir":
            d.index = d.src + "/" + d.test_id
        elif k == "pre":
            d.index = d.test + "/" + d.cohort
        elif k == "mk":
            d.index = d.slide + "|" + d.panel + "|" + d.column
        else:
            d = d.set_index(idx)
        assert d.index.is_unique, k
        T[k] = d
    return T


TABLES = load_tables()


def value(src, tid, field):
    if src == "reg":
        return reg_value(tid)
    return TABLES[src].loc[tid, field]


def fmt(src, tid, field, code):
    v = value(src, tid, field)
    if code == "x2":                      # log2 ratio -> ratio, 2 decimals
        return F.f_f2(2.0 ** float(v))
    if code in ("pf", "pfk"):
        s = F.f_p(v)
        fl = value(src, tid, FLOOR[field])
        if abs(float(v) - float(fl)) < 1e-9:
            s += " (= floor)" if code == "pf" else " (= 바닥)"
        return s
    if code == "s":                       # text field (e.g. star11_days)
        return str(v)
    return F.FMT[code](v)


def render(s):
    return PH_RE.sub(lambda m: fmt(m.group(1), m.group(2), m.group(3), m.group(4)), s)


def P(src, tid, field, code):
    return "{{" + f"{src}:{tid}:{field}|{code}" + "}}"


# ------------------------------------------------------------------------------------------------ field names per source
NFAM = {"beh": "n_families", "bsg": "n", "mic": "n_families", "A": "n_families", "min": "n_families",
        "lp": "n_families", "di": "n_families", "dt": "n_families"}
PSF = {"beh": "p_signflip", "bsg": "p_head", "mic": "p_signflip", "A": "p_signflip", "min": "p_signflip",
       "lp": "p_head", "di": "p_head", "dt": "p_head"}
PW = {"beh": "p_wilcoxon", "bsg": "p_head", "mic": "p_wilcoxon", "A": "p_wilcoxon", "min": "p_wilcoxon",
      "lp": "p_head", "di": "p_head"}
FLOOR.update({"p_head": "p_head_floor"})


def NW(src, group):
    if src in ("bsg", "A", "min", "lp", "di"):
        return "n"
    return "n_A" if group == "Active" else "n_P"


def dirk(src, tid, c, lang):
    k = f"{src}/{tid}"
    if lang == "en":
        return f"{P('dir', k, f'n_pos_{c}', 'i')} of {P('dir', k, f'n_fam_{c}', 'i')}"
    return f"{P('dir', k, f'n_fam_{c}', 'i')}개 중 {P('dir', k, f'n_pos_{c}', 'i')}개"


def fam(src, tid, unit, lang="en"):
    u = f" {unit}" if unit else ""
    if lang == "en":
        return (f"A − P {P(src, tid, 'effect', 'e')}{u} (95 % CI {P(src, tid, 'ci_lo', 'f2')} to "
                f"{P(src, tid, 'ci_hi', 'f2')}), {P(src, tid, 'n_pos', 'i')} of {P(src, tid, NFAM[src], 'i')} yoke pairs "
                f"A > P (previous {dirk(src, tid, 'prev', 'en')}, new {dirk(src, tid, 'new', 'en')}); sign-flip p "
                f"{P(src, tid, PSF[src], 'pf')}; paired t({P(src, tid, 'df', 'i')}) = {P(src, tid, 't', 'f2')}, p "
                f"{P(src, tid, 'p_t', 'p')}; stratified p {P(src, tid, 'p_strat', 'p')}; heterogeneity p "
                f"{P(src, tid, 'p_het', 'p')} (previous {P(src, tid, 'effect_prev', 'e')}, new "
                f"{P(src, tid, 'effect_new', 'e')})")
    return (f"A − P {P(src, tid, 'effect', 'e')}{u} (95 % CI {P(src, tid, 'ci_lo', 'f2')} ~ "
            f"{P(src, tid, 'ci_hi', 'f2')}), yoke pair {P(src, tid, NFAM[src], 'i')}개 중 {P(src, tid, 'n_pos', 'i')}개 "
            f"A > P (이전 {dirk(src, tid, 'prev', 'kr')}, 새 {dirk(src, tid, 'new', 'kr')}); sign-flip p "
            f"{P(src, tid, PSF[src], 'pfk')}; paired t({P(src, tid, 'df', 'i')}) = {P(src, tid, 't', 'f2')}, p "
            f"{P(src, tid, 'p_t', 'p')}; 층화 p {P(src, tid, 'p_strat', 'p')}; 이질성 p {P(src, tid, 'p_het', 'p')} "
            f"(이전 {P(src, tid, 'effect_prev', 'e')}, 새 {P(src, tid, 'effect_new', 'e')})")


def fam_s(src, tid, lang="en"):
    if lang == "en":
        return (f"A − P {P(src, tid, 'effect', 'e')} ({P(src, tid, 'n_pos', 'i')} of {P(src, tid, NFAM[src], 'i')} "
                f"yoke pairs A > P; sign-flip p {P(src, tid, PSF[src], 'pf')}; stratified p {P(src, tid, 'p_strat', 'p')}"
                f"; heterogeneity p {P(src, tid, 'p_het', 'p')})")
    return (f"A − P {P(src, tid, 'effect', 'e')} (yoke pair {P(src, tid, NFAM[src], 'i')}개 중 "
            f"{P(src, tid, 'n_pos', 'i')}개 A > P; sign-flip p {P(src, tid, PSF[src], 'pfk')}; 층화 p "
            f"{P(src, tid, 'p_strat', 'p')}; 이질성 p {P(src, tid, 'p_het', 'p')})")


def wit(src, tid, group, unit, lang="en"):
    u = f" {unit}" if unit else ""
    g = {"Active": "Active", "Passive": "Passive group" if lang == "en" else "Passive 그룹"}[group]
    if lang == "en":
        return (f"{g} {P(src, tid, 'effect', 'e')}{u} (95 % CI {P(src, tid, 'ci_lo', 'f2')} to "
                f"{P(src, tid, 'ci_hi', 'f2')}), {P(src, tid, 'n_pos', 'i')} of {P(src, tid, NW(src, group), 'i')} up, "
                f"{P(src, tid, 'n_neg', 'i')} down; Wilcoxon p {P(src, tid, PW[src], 'pf')}; t({P(src, tid, 'df', 'i')}) "
                f"p {P(src, tid, 'p_t', 'p')}; heterogeneity p {P(src, tid, 'p_het', 'p')} (previous "
                f"{P(src, tid, 'effect_prev', 'e')}, new {P(src, tid, 'effect_new', 'e')})")
    return (f"{g} {P(src, tid, 'effect', 'e')}{u} (95 % CI {P(src, tid, 'ci_lo', 'f2')} ~ "
            f"{P(src, tid, 'ci_hi', 'f2')}), {P(src, tid, NW(src, group), 'i')}마리 중 {P(src, tid, 'n_pos', 'i')} 증가, "
            f"{P(src, tid, 'n_neg', 'i')} 감소; Wilcoxon p {P(src, tid, PW[src], 'pfk')}; t({P(src, tid, 'df', 'i')}) "
            f"p {P(src, tid, 'p_t', 'p')}; 이질성 p {P(src, tid, 'p_het', 'p')} (이전 "
            f"{P(src, tid, 'effect_prev', 'e')}, 새 {P(src, tid, 'effect_new', 'e')})")


def wit_s(src, tid, group, lang="en"):
    g = {"Active": "Active", "Passive": "Passive group" if lang == "en" else "Passive 그룹"}[group]
    if lang == "en":
        return (f"{g} {P(src, tid, 'effect', 'e')} ({P(src, tid, 'n_pos', 'i')} up / {P(src, tid, 'n_neg', 'i')} down"
                f"; Wilcoxon p {P(src, tid, PW[src], 'pf')})")
    return (f"{g} {P(src, tid, 'effect', 'e')} ({P(src, tid, 'n_pos', 'i')} 증가 / {P(src, tid, 'n_neg', 'i')} 감소"
            f"; Wilcoxon p {P(src, tid, PW[src], 'pfk')})")


# every group difference from day 11 is read as choice history + dose (★11; glossary deck\PI_TERMS_20261210)
READ11_EN = "a group difference from day 11 reads as choice history + dose (★11), not as choice alone"
READ11_KR = "11일부터의 그룹 차이는 선택 이력 + 양 (dose) 으로 읽음 (★11; 선택만으로 읽지 않음)"
NOSUB_EN = f"the yoke-pair comparison does not remove this intake difference: {READ11_EN}"
NOSUB_KR = f"yoke pair 비교는 이 섭취 차이를 없애지 않음: {READ11_KR}"


def star11_when(tid, lang):
    """fix 1 (12-11): the day or phase the ★11 drops of a beh test are from (S4 / S6 / S7 = one day; S3 = a phase)"""
    m = re.search(r"_d(\d+)_AvsP$", tid)
    if m:
        return (f"on day {m.group(1)}", "") if lang == "en" else (f"{m.group(1)}일에", "")
    ph = re.search(r"S3_drops780_(EqualAccess|Withdrawal|Re-exposure)_AvsP$", tid).group(1)     # v3.1: + Withdrawal
    nm = {"EqualAccess": "Equal Access", "Withdrawal": "Withdrawal", "Re-exposure": "Re-exposure"}[ph]
    days = {"EqualAccess": "11-13", "Withdrawal": "14-16", "Re-exposure": "17-18"}[ph]
    return (f"in {nm}", f", mean of days {days}") if lang == "en" else (f"{nm} 동안", f", {days}일 평균")


def star11(tid, lang="en", src="beh"):
    """★11 line from a yoke-pair test of the drops (beh S3 / S6 / S7 or the bsg star11 columns)."""
    if src == "beh":
        if lang == "en":
            w, x = star11_when(tid, "en")
            return (f"[★11 intake] drops earned {w} (first 780 s{x}): Active "
                    f"{P('beh', tid, 'median_A', 'm')} vs Passive "
                    f"group {P('beh', tid, 'median_P', 'm')} (medians); yoke-pair A − P {P('beh', tid, 'effect', 'e')}, "
                    f"{P('beh', tid, 'n_pos', 'i')} of {P('beh', tid, 'n_families', 'i')} yoke pairs, sign-flip p "
                    f"{P('beh', tid, 'p_signflip', 'pf')}. The yoke-pair comparison does not remove this intake difference, "
                    f"so {READ11_EN} (the yoke matched only the drops delivered on days 6-10; from day 11 each mouse "
                    f"earned its own).")
        w, x = star11_when(tid, "kr")
        return (f"[★11 섭취] {w} 얻은 drop (처음 780 s{x}): Active {P('beh', tid, 'median_A', 'm')} vs "
                f"Passive 그룹 "
                f"{P('beh', tid, 'median_P', 'm')} (중앙값); yoke pair A − P {P('beh', tid, 'effect', 'e')}, yoke pair "
                f"{P('beh', tid, 'n_families', 'i')}개 중 {P('beh', tid, 'n_pos', 'i')}개, sign-flip p "
                f"{P('beh', tid, 'p_signflip', 'pfk')}. yoke pair 비교는 이 섭취 차이를 없애지 않으므로 {READ11_KR} (yoke 는 "
                f"6-10일에 받은 drop 만 맞춤; 11일부터 각 쥐가 스스로 얻음).")
    # bsg ★11 columns of a transition row
    if lang == "en":
        return (f"day {P('bsg', tid, 'star11_days', 's')}: Active {P('bsg', tid, 'star11_drops_median_A', 'm')} vs "
                f"Passive group {P('bsg', tid, 'star11_drops_median_P', 'm')} drops, yoke-pair A − P "
                f"{P('bsg', tid, 'star11_drops_d_mean', 'e')}, sign-flip p {P('bsg', tid, 'star11_drops_p_signflip', 'p')}")
    return (f"{P('bsg', tid, 'star11_days', 's')}일: Active {P('bsg', tid, 'star11_drops_median_A', 'm')} vs "
            f"Passive 그룹 {P('bsg', tid, 'star11_drops_median_P', 'm')} drop, yoke pair A − P "
            f"{P('bsg', tid, 'star11_drops_d_mean', 'e')}, sign-flip p {P('bsg', tid, 'star11_drops_p_signflip', 'p')}")


RULES_EN = ("[Label] EXPLORATORY, one cohort (22 mice, 10 yoke pairs; 9 from day 14 because 6099 white died after "
            "day 13). Rules sealed before the tests (COMBINED/PI_ONE_COHORT_20261209/ANALYSIS_RULES.md): headline = "
            "yoke-pair exact sign-flip on d = Active − mean of its own Passive-group partner(s) (all 2^n sign "
            "patterns; floor 2/2^n), paired t and 95 % CI beside it; within-group change = exact Wilcoxon signed-rank + "
            "paired t; sensitivity = cohort-stratified exact test (labels permuted within cohort) and heterogeneity "
            "(cohort labels permuted over yoke pairs / mice). Rounding: one rule, half-up (p 2 significant digits, effects "
            "2 decimals, medians 3 significant digits). No multiplicity claim across slides.")
RULES_KR = ("[Label] 탐색 (EXPLORATORY), 한 코호트 (22마리, yoke pair 10개; 6099 white 가 13일 뒤 죽어 14일부터 9개). "
            "검정 전에 봉인한 규칙 (COMBINED/PI_ONE_COHORT_20261209/ANALYSIS_RULES.md): headline = d = Active − 그 yoke pair "
            "Passive 그룹 쥐 평균의 정확 sign-flip (2^n 부호 모두; 바닥 2/2^n), 옆에 paired t + 95 % CI; 그룹 안 변화 = "
            "정확 Wilcoxon signed-rank + paired t; 민감도 = 코호트 층화 정확 검정 (코호트 안에서만 라벨 바꿈) + 이질성 (yoke pair / "
            "쥐 사이 코호트 라벨 순열). 반올림: 한 규칙, half-up (p 유효숫자 2, 효과 소수 2자리, 중앙값 유효숫자 3). "
            "슬라이드 사이 다중 비교 주장 없음.")

# ------------------------------------------------------------------------------------------------ v3 notes lines (audit)
# deck v3 (12-11): one notes line per finding of the PI content audit (deck\PI_CONTENT_AUDIT_20261210\README_KR.md) that
# the work list puts on a Part A slide; every number registered from its source table (R / RT; check_A.py re-reads it)
PHR = "posthoc/20261201/"
SES = PHR + "I13_preregistered/data/sessions.csv"
C11 = ("posthoc_explore/transition_early_late_20261128/followup_20261128/check-pauseglm-phasedays/out/"
       "c11_stdout.txt")
BRK = PHR + "I13_followup/I13-07/i13_07_break_covariate.csv"
SBS = PHR + "PREV_new_methods/SIDE_BY_SIDE/side_by_side_direction_summary.csv"
D07P, D07T = PHR + "PREV_new_methods/D07/d07_day11_per_mouse.csv", PHR + "PREV_new_methods/D07/d07_day11_tests.csv"
MDLP = PHR + "PREV_new_methods/data/mouse_day_long_prev.csv"
E1J = "exploratory/20261202/results.json"
E1C = "exploratory/20261202/E1_pr_licks_v2_day13_first15m10s/E1_censoring_phase_group_v2.csv"
E1S = "exploratory/20261202/E1_pr_licks_v2_day13_first15m10s/E1_summary_phase_group_v2.csv"
E1P = PHR + "PREV_new_methods/E1_pr_licks/E1_summary_phase_group.csv"
NEW4 = PHR + "BEHAV_items/NEW4/NEW4_phase_group_tests.csv"
XA2S, XA2P = PHR + "BEHAV_items/XA2/XA2_summary_pair_group.csv", PHR + "BEHAV_items/XA2/XA2_pooled_two_cohorts.csv"
RHY = PHR + "COMBINED/ONE_COHORT_EXTRA_20261209/microstructure/rhythm_by_day_group.csv"
I1305 = PHR + "I13_followup/I13-05/lick_pattern/tables/summary_13to14.csv"
E6P, E6N = PHR + "PREV_new_methods/E6_engagement_hmm/", "exploratory/20261202/E6_engagement_hmm/"
I1310G, I1310V = PHR + "I13_followup/I13-10/tables/i13_10_group_summary.csv", PHR + "I13_followup/I13-10/tables/i13_10_values.csv"
DROPT = ("posthoc_explore/transition_early_late_20261128/followup_20261128/transit_compare_20261130/tables/"
         "drop_time_medians.txt")
HELD = PHR + "I13_followup/held_contrasts_d15-16_vs_d14/"
I1303, I1304 = PHR + "I13_followup/I13-03/tables/i13_03_tests.csv", PHR + "I13_followup/I13-04/i13_04_group_tests_all_pairs.csv"
T1T, T1V = (PHR + "I13_preregistered/test1/tables/tests_active_vs_passive.csv",
            PHR + "I13_preregistered/test1/tables/pair_values_per_mouse.csv")
MEMI = PHR + "I13_preregistered/microstructure/tables/memory_index_stats.csv"
T2BG = PHR + "I13_preregistered/microstructure/tables/test2_between_groups_k5.csv"
C4 = PHR + "I13_followup/I13-08/tables/C4_reward_alignment_DiD.csv"
BSGT = PHR + "COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/tests.csv"
TA_V3 = PHR + "deck/pi_final_v3/tables_A/tests_A.csv"


def hrs(coh, day, agg):
    return R(SES, {"task": "PR", "cohort": coh, "day": day}, "hours_since_prev_session", "m", agg=agg)


def hrs_all(coh, day, agg):
    """every mouse of the cohort on that day (day 6: the Active mice ran PR, the Passive group the replay)"""
    return R(SES, {"cohort": coh, "day": day}, "hours_since_prev_session", "m", agg=agg)


def H06(lang):
    """audit H06: the design differences between the cohorts (breaks; 4-OHT on day 13 of the new cohort)"""
    a = dict(d6alo=hrs_all("previous", 6, "min"), d6ahi=hrs_all("previous", 6, "max"),
             d6lo=hrs("previous", 6, "min"), d6hi=hrs("previous", 6, "max"), d14lo=hrs("previous", 14, "min"),
             d14hi=hrs("previous", 14, "max"), n14lo=hrs("current", 14, "min"), n14hi=hrs("current", 14, "max"),
             lk0=RT(C11, "excl. day 14  log2lick", "n neg ", "s"), lkn=RT(C11, "excl. day 14  log2lick", "/ ", "s"),
             lkp=RT(C11, "excl. day 14  log2lick", "sign-flip p ", "p"),
             pa0=RT(C11, "excl. day 14  pct_paused", "n neg ", "s"), pan=RT(C11, "excl. day 14  pct_paused", "/ ", "s"),
             pap=RT(C11, "excl. day 14  pct_paused", "sign-flip p ", "p"),
             rho=R(BRK, {"cohort": "current"}, "spearman_hours_vs_dE", "f2", agg="absmax"))
    if lang == "en":
        return (f"[Design differences between the cohorts (audit H06)] Breaks: in the previous cohort day 6 followed a "
                f"{a['d6alo']}-{a['d6ahi']} h break (Active mice {a['d6lo']}-{a['d6hi']} h) and day 14 a "
                f"{a['d14lo']}-{a['d14hi']} h break (new cohort day 14: "
                f"{a['n14lo']}-{a['n14hi']} h); after every break of >= 40 h the previous Active mice had more licks and "
                f"paused less in the first 5 min, also without day 14 (log2 licks, long minus short break, below 0 in "
                f"{a['lk0']} of {a['lkn']} mice, sign-flip p {a['lkp']}; time paused below 0 in {a['pa0']} of "
                f"{a['pan']}, p {a['pap']}); in the new cohort break length and the first-5-min change are unrelated "
                f"(|Spearman rho| at most {a['rho']}). 4-OHT (TRAP) was given on day 13 of the new cohort only, so a "
                f"next-day effect would fall on its day 14. (I13_preregistered/data/sessions.csv; posthoc_explore/"
                f"transition_early_late_20261128/followup_20261128/check-pauseglm-phasedays/out/c11_stdout.txt; "
                f"I13_followup/I13-07/i13_07_break_covariate.csv)")
    return (f"[코호트 사이 설계 차이 (audit H06)] 쉬는 시간: 이전 코호트의 6일은 {a['d6alo']}-{a['d6ahi']} h (Active 쥐 "
            f"{a['d6lo']}-{a['d6hi']} h), 14일은 "
            f"{a['d14lo']}-{a['d14hi']} h 쉰 뒤 (새 코호트 14일: {a['n14lo']}-{a['n14hi']} h); 40 h 이상 쉰 뒤마다 이전 "
            f"Active 쥐는 처음 5분에 lick 이 많고 pause 가 적었음, 14일을 빼도 (log2 lick, 긴 − 짧은 휴식, 0 아래 "
            f"{a['lkn']}마리 중 {a['lk0']}, sign-flip p {a['lkp']}; pause 시간 0 아래 {a['pan']}마리 중 {a['pa0']}, p "
            f"{a['pap']}); 새 코호트는 쉬는 시간과 처음 5분 변화가 관계 없음 (|Spearman rho| 최대 {a['rho']}). 4-OHT "
            f"(TRAP) 는 새 코호트 13일에만 줌 → 다음날 영향이 있다면 새 코호트 14일에 걸림. (I13_preregistered/data/"
            f"sessions.csv; posthoc_explore/transition_early_late_20261128/followup_20261128/check-pauseglm-phasedays/"
            f"out/c11_stdout.txt; I13_followup/I13-07/i13_07_break_covariate.csv)")


def M16(lang):
    """audit M16: how often the two cohorts agree when the same new methods run on both"""
    a = {c: R(SBS, {}, c, "i", agg="sum") for c in ("n_compared", "n_same", "n_both_p_lt_0.05", "n_same_both_p_lt_0.05",
                                                    "n_either_p_lt_0.05", "n_same_either_p_lt_0.05")}
    if lang == "en":
        return (f"[Both cohorts, one method (audit M16)] one set of new methods run on both cohorts: {a['n_same']} of "
                f"{a['n_compared']} comparable result rows agree in direction; of the rows with p < 0.05 in both cohorts "
                f"{a['n_same_both_p_lt_0.05']} of {a['n_both_p_lt_0.05']} agree; of the rows with p < 0.05 in at least "
                f"one cohort {a['n_same_either_p_lt_0.05']} of {a['n_either_p_lt_0.05']} agree (PREV_new_methods/"
                f"SIDE_BY_SIDE/side_by_side_direction_summary.csv).")
    return (f"[두 코호트, 한 방법 (audit M16)] 새 방법 한 벌을 두 코호트에 돌린 비교 가능한 결과 {a['n_compared']}줄 중 "
            f"{a['n_same']}줄이 방향 일치; 두 코호트 모두 p < 0.05 인 줄은 {a['n_both_p_lt_0.05']}줄 중 "
            f"{a['n_same_both_p_lt_0.05']}줄이 방향 일치; 한 코호트 이상에서 p < 0.05 인 줄은 {a['n_either_p_lt_0.05']}줄 중 "
            f"{a['n_same_either_p_lt_0.05']}줄이 방향 일치 (PREV_new_methods/SIDE_BY_SIDE/side_by_side_direction_summary.csv).")


def M02(lang):
    """audit M02: PR is often a lower bound (sessions still licking at the end); the previous Passive group stopped earlier"""
    gap = lambda part, c: R(NEW4, {"cohort": "prev", "part": part, "measure": "final_lick_gap_s", "window": "whole",  # noqa
                                   "clock": "frame"}, c, "p" if c == "p_mwu" else "m")
    a = dict(rule=R(E1J, "results.E1.rule_holds", None, "i", kind="json"),
             nses=R(E1J, "results.E1.n_sessions", None, "i", kind="json"),
             cens=R(E1J, "results.E1.censored", None, "i", kind="json"),
             cA=R(E1C, {"phase": "Equal Access", "group": "Active"}, "censored", "i"),
             nA=R(E1C, {"phase": "Equal Access", "group": "Active"}, "n", "i"),
             cP=R(E1C, {"phase": "Equal Access", "group": "Passive"}, "censored", "i"),
             nP=R(E1C, {"phase": "Equal Access", "group": "Passive"}, "n", "i"),
             pc=R(E1S, {"measure": "share of sessions still licking at the end (day 13 first 15:10)",
                        "phase": "Equal Access"}, "p_MW_exact", "p"),
             gEA_A=gap("Equal Access", "median_A"), gEA_P=gap("Equal Access", "median_P"), gEA_p=gap("Equal Access", "p_mwu"),
             gRE_A=gap("Re-exposure", "median_A"), gRE_P=gap("Re-exposure", "median_P"), gRE_p=gap("Re-exposure", "p_mwu"),
             pcp=R(E1P, {"measure": "share of sessions still licking at the end", "phase": "Equal Access"}, "p_MW_exact",
                   "p"))
    if lang == "en":
        return (f"[PR is often a lower bound (audit M02)] PR is set by the lick count (n rewards = n(n+1)/2 counted licks in "
                f"{a['rule']} of {a['nses']} new-cohort sessions) and {a['cens']} of {a['nses']} new-cohort sessions were "
                f"still licking at the end (censored); new cohort Equal Access sessions censored: Active {a['cA']} of "
                f"{a['nA']}, Passive group (own PR) {a['cP']} of {a['nP']} (exact Mann-Whitney p {a['pc']}; day 13 = its "
                f"first 15:10); previous cohort: the Passive group stopped earlier (last lick to session end, medians, "
                f"Equal Access Active {a['gEA_A']} vs Passive group {a['gEA_P']} s, p {a['gEA_p']}; Re-exposure "
                f"{a['gRE_A']} vs {a['gRE_P']} s, p {a['gRE_p']}; censored share, mouse level p {a['pcp']}) - so in the "
                f"previous cohort a lower PR also means stopping earlier (exploratory/20261202/results.json E1, "
                f"E1_pr_licks_v2_day13_first15m10s; BEHAV_items/NEW4/NEW4_phase_group_tests.csv; PREV_new_methods/"
                f"E1_pr_licks).")
    return (f"[PR 은 하한일 때가 많음 (audit M02)] PR 은 lick 수로 정해지고 (보상 n 개 = 센 lick n(n+1)/2, 새 코호트 "
            f"{a['nses']} 세션 중 {a['rule']}) 새 코호트 {a['nses']} 세션 중 {a['cens']} 세션이 끝날 때도 lick 중 (censored); "
            f"새 코호트 Equal Access censored 세션: Active {a['nA']} 중 {a['cA']}, Passive 그룹 (own PR) {a['nP']} 중 "
            f"{a['cP']} (정확 Mann-Whitney p {a['pc']}; 13일 = 처음 15:10); 이전 코호트: Passive 그룹이 일찍 그만둠 (마지막 "
            f"lick → 세션 끝, 중앙값, Equal Access Active {a['gEA_A']} vs Passive 그룹 {a['gEA_P']} s, p {a['gEA_p']}; "
            f"Re-exposure {a['gRE_A']} vs {a['gRE_P']} s, p {a['gRE_p']}; censored 비율, 쥐 단위 p {a['pcp']}) → 이전 "
            f"코호트에서 낮은 PR 은 일찍 그만둔 것이기도 함 (exploratory/20261202/results.json E1, "
            f"E1_pr_licks_v2_day13_first15m10s; BEHAV_items/NEW4/NEW4_phase_group_tests.csv; PREV_new_methods/"
            f"E1_pr_licks).")


def M15(lang):
    """audit M15: PR pacing (NEW4, time per requirement step)"""
    t = lambda coh, part, win, c, clock: R(NEW4, {"cohort": coh, "part": part, "measure": "ttr_slope_s_per_req",  # noqa
                                                  "window": win, "clock": clock}, c, "p" if c == "p_mwu" else "m")
    a = dict(nEA_P=t("new", "Equal Access", "910", "median_P", "saleae"), nEA_A=t("new", "Equal Access", "910", "median_A", "saleae"),
             nEA_p=t("new", "Equal Access", "910", "p_mwu", "saleae"),
             nRE_P=t("new", "Re-exposure", "910", "median_P", "saleae"), nRE_A=t("new", "Re-exposure", "910", "median_A", "saleae"),
             nRE_p=t("new", "Re-exposure", "910", "p_mwu", "saleae"),
             pRE_P=t("prev", "Re-exposure", "whole", "median_P", "frame"), pRE_A=t("prev", "Re-exposure", "whole", "median_A", "frame"),
             pRE_p=t("prev", "Re-exposure", "whole", "p_mwu", "frame"), pRE_p780=t("prev", "Re-exposure", "780", "p_mwu", "frame"),
             pEA_P=t("prev", "Equal Access", "whole", "median_P", "frame"), pEA_A=t("prev", "Equal Access", "whole", "median_A", "frame"),
             pEA_p=t("prev", "Equal Access", "whole", "p_mwu", "frame"))
    if lang == "en":
        return (f"[PR pacing (audit M15, NEW4)] time per PR requirement step (Theil-Sen slope, s per step), medians: new "
                f"cohort Equal Access Passive group {a['nEA_P']} vs Active {a['nEA_A']} s (first 910 s, exact Mann-Whitney "
                f"p {a['nEA_p']} = the 4 v 4 floor), Re-exposure {a['nRE_P']} vs {a['nRE_A']} s (p {a['nRE_p']}); "
                f"previous cohort Re-exposure {a['pRE_P']} vs {a['pRE_A']} s (whole session p {a['pRE_p']}; first 780 s p "
                f"{a['pRE_p780']}), Equal Access {a['pEA_P']} vs {a['pEA_A']} s (p {a['pEA_p']}) - in the new cohort the "
                f"Passive group took longer per step (BEHAV_items/NEW4/NEW4_phase_group_tests.csv).")
    return (f"[PR 속도 (audit M15, NEW4)] PR 요구치 한 단계당 시간 (Theil-Sen 기울기, s / 단계), 중앙값: 새 코호트 Equal "
            f"Access Passive 그룹 {a['nEA_P']} vs Active {a['nEA_A']} s (처음 910 s, 정확 Mann-Whitney p {a['nEA_p']} = 4 대 "
            f"4 바닥), Re-exposure {a['nRE_P']} vs {a['nRE_A']} s (p {a['nRE_p']}); 이전 코호트 Re-exposure {a['pRE_P']} vs "
            f"{a['pRE_A']} s (세션 전체 p {a['pRE_p']}; 처음 780 s p {a['pRE_p780']}), Equal Access {a['pEA_P']} vs "
            f"{a['pEA_A']} s (p {a['pEA_p']}) → 새 코호트에서 Passive 그룹이 한 단계에 더 오래 걸림 (BEHAV_items/NEW4/"
            f"NEW4_phase_group_tests.csv).")


def M01(lang):
    """audit M01: both counts of the previous cohort's yoked drops (analysed sessions; with the stopped replays)"""
    ex = {k: R(D07P, {"Unnamed: 0": k}, "extra_drops_aborted_replays_days6_10", "i")
          for k in ("0910_red", "6099_white", "0911_orange", "6100_red")}
    mP = R(D07T, {"measure": "deliveries_days6_10_incl_aborted", "value": "days 6-10"}, "mean_P", "m")
    mA = R(D07T, {"measure": "deliveries_days6_10_incl_aborted", "value": "days 6-10"}, "mean_A", "m")
    d9 = R(MDLP, {"mouse_key": "6100_black", "day": 9}, "rewards_whole", "i")
    d10 = R(MDLP, {"mouse_key": "6100_black", "day": 10}, "rewards_whole", "i")
    pr9 = R(MDLP, {"mouse_key": "6100_black", "day": 9}, "PR_RL", "i")
    pr10 = R(MDLP, {"mouse_key": "6100_black", "day": 10}, "PR_RL", "i")
    if lang == "en":
        return (f"[Yoked drops, both counts (audit M01)] the identical count above uses the analysed sessions; counting "
                f"the drops of stopped (aborted) replay sessions as well, 4 previous Passive-group mice were delivered more "
                f"drops on days 6-10 (0910 red +{ex['0910_red']}, 6099 white +{ex['6099_white']}, 0911 orange "
                f"+{ex['0911_orange']}, 6100 red +{ex['6100_red']}; days 6-10 means with them: Passive group {mP} vs "
                f"Active {mA} drops), and on day 10 the cage-6100 replay used its Active partner's day-9 log (6100 black: "
                f"{d9} drops on day 9, {d10} on day 10; as PR: {pr9} vs {pr10} - the values earlier decks quoted as "
                f"drops) (PREV_new_methods/D07 d07_day11_per_mouse.csv, "
                f"d07_day11_tests.csv; PREV_new_methods/data/mouse_day_long_prev.csv).")
    return (f"[Yoked drop, 두 가지 셈 (audit M01)] 위의 차이 0 개수는 분석한 세션만 셈; 멈춘 (aborted) replay 세션의 drop 까지 "
            f"세면 이전 Passive 그룹 4마리가 6-10일에 drop 을 더 받음 (0910 red +{ex['0910_red']}, 6099 white "
            f"+{ex['6099_white']}, 0911 orange +{ex['0911_orange']}, 6100 red +{ex['6100_red']}; 이를 넣은 6-10일 평균: "
            f"Passive 그룹 {mP} vs Active {mA} drop), 10일 cage 6100 의 replay 는 Active 짝의 9일 log 를 씀 (6100 black: "
            f"9일 {d9} drop, 10일 {d10}; PR 로는 {pr9} vs {pr10} - 예전 덱이 drop 으로 적은 값) (PREV_new_methods/D07 "
            f"d07_day11_per_mouse.csv, d07_day11_tests.csv; "
            f"PREV_new_methods/data/mouse_day_long_prev.csv).")


def M03(lang):
    """audit M03: day 11 = the Passive group's first own licking for morphine (taste vs seeking)"""
    x = lambda coh, meas, c: R(XA2S, {"cohort": coh, "version": "primary", "gap_s": "1.0", "pair": "10->11",  # noqa
                                      "group": "Passive", "measure": meas}, c, "i")
    a = dict(l0=x("new", "licks_0_2s_per_drop", "n_down"), ln=x("new", "licks_0_2s_per_drop", "n_mice"),
             w0=x("new", "within_bout_hz", "n_down"), wn=x("new", "within_bout_hz", "n_mice"),
             b0=x("prev", "bout_starts_min", "n_down"), bn=x("prev", "bout_starts_min", "n_mice"))
    if lang == "en":
        return (f"[Taste caveat (audit M03)] day 11 is the Passive group's first own licking for morphine: from its own "
                f"day 5 to day 11 the licks in 0-2 s after a drop fell in {a['l0']} of {a['ln']} and the within-bout rate "
                f"in {a['w0']} of {a['wn']} new-cohort Passive-group mice, while in the previous cohort mainly the bout "
                f"starts fell ({a['b0']} of {a['bn']}) (BEHAV_items/XA2/XA2_summary_pair_group.csv): the bitter taste of "
                f"morphine and seeking cannot be separated on this day.")
    return (f"[맛 주의 (audit M03)] 11일은 Passive 그룹이 처음으로 스스로 모르핀을 핥는 날: 자기 5일 → 11일에 새 코호트 Passive "
            f"그룹 쥐 {a['ln']}마리 중 {a['l0']}마리의 drop 직후 0-2 s lick, {a['wn']}마리 중 {a['w0']}마리의 within-bout "
            f"rate 가 줄었고, 이전 코호트는 주로 bout 시작이 줄었음 ({a['bn']}마리 중 {a['b0']}) (BEHAV_items/XA2/"
            f"XA2_summary_pair_group.csv) → 이 날은 모르핀의 쓴맛과 seeking 을 나눌 수 없음.")


def M05(lang):
    """audit M05: ILI peak day by day (first 5 min), group medians"""
    r = lambda coh, g, days, agg: R(RHY, {"cohort": coh, "group": g, "day": days}, "py_early5_ili_peak_ms_median",  # noqa
                                    "m", agg=agg)
    a = dict(n35lo=r("new", "Active", [3, 4, 5], "min"), n35hi=r("new", "Active", [3, 4, 5], "max"),
             n6=r("new", "Active", [6], "max"), n78lo=r("new", "Active", [7, 8], "min"), n78hi=r("new", "Active", [7, 8], "max"),
             n1113lo=r("new", "Active", [11, 12, 13], "min"), n1113hi=r("new", "Active", [11, 12, 13], "max"),
             n14=r("new", "Active", [14], "max"), n1516lo=r("new", "Active", [15, 16], "min"),
             n1516hi=r("new", "Active", [15, 16], "max"),
             up=R(I1305, {"cohort": "current", "k": 5, "measure": "ili_mode_ms", "group": "Active"}, "change_early_n_up", "i"),
             upn=R(I1305, {"cohort": "current", "k": 5, "measure": "ili_mode_ms", "group": "Active"}, "change_early_n", "i"),
             p35lo=r("prev", "Active", [3, 4, 5], "min"), p35hi=r("prev", "Active", [3, 4, 5], "max"),
             p612lo=r("prev", "Active", [6, 7, 8, 9, 10, 11, 12], "min"), p612hi=r("prev", "Active", [6, 7, 8, 9, 10, 11, 12], "max"),
             p1314lo=r("prev", "Active", [13, 14], "min"), p1314hi=r("prev", "Active", [13, 14], "max"),
             np13=r("new", "Passive", [13], "max"), np14=r("new", "Passive", [14], "max"))
    if lang == "en":
        return (f"[ILI peak by day (audit M05)] group medians, first 5 min: new Active {a['n35lo']}-{a['n35hi']} ms on days "
                f"3-5, {a['n6']} on day 6, {a['n78lo']}-{a['n78hi']} on days 7-8, {a['n1113lo']}-{a['n1113hi']} on days "
                f"11-13, still {a['n14']} on day 14 (above day 13 in {a['up']} of {a['upn']} mice) and "
                f"{a['n1516lo']}-{a['n1516hi']} on days 15-16; new Passive group {a['np13']} on day 13, {a['np14']} on day "
                f"14; previous Active {a['p35lo']}-{a['p35hi']} on days 3-5, {a['p612lo']}-{a['p612hi']} on days 6-12 and "
                f"already {a['p1314lo']}-{a['p1314hi']} on days 13-14 - so 'still above Baseline in Withdrawal' for the "
                f"Active mice is mostly the new cohort's day 14 (COMBINED/ONE_COHORT_EXTRA_20261209/microstructure/"
                f"rhythm_by_day_group.csv; I13_followup/I13-05/lick_pattern/tables/summary_13to14.csv).")
    return (f"[날짜별 ILI 봉우리 (audit M05)] 그룹 중앙값, 처음 5분: 새 Active 는 3-5일 {a['n35lo']}-{a['n35hi']} ms, 6일 "
            f"{a['n6']}, 7-8일 {a['n78lo']}-{a['n78hi']}, 11-13일 {a['n1113lo']}-{a['n1113hi']}, 14일에도 {a['n14']} (13일보다 "
            f"높음 {a['upn']}마리 중 {a['up']}), 15-16일 {a['n1516lo']}-{a['n1516hi']}; 새 Passive 그룹 13일 {a['np13']}, 14일 "
            f"{a['np14']}; 이전 Active 는 3-5일 {a['p35lo']}-{a['p35hi']}, 6-12일 {a['p612lo']}-{a['p612hi']}, 13-14일에 이미 "
            f"{a['p1314lo']}-{a['p1314hi']} → Active 의 'Withdrawal 에서도 Baseline 위' 는 주로 새 코호트의 14일 (COMBINED/"
            f"ONE_COHORT_EXTRA_20261209/microstructure/rhythm_by_day_group.csv; I13_followup/I13-05/lick_pattern/tables/"
            f"summary_13to14.csv).")


def M06_M07(lang):
    """audit M06 + M07: what flips at the switches (bout starts only), controls, and where the cohorts disagree"""
    x = lambda coh, pair, c, ver="cross-cohort FRM 780 s": R(XA2S, {"cohort": coh, "version": ver, "gap_s": "1.0",  # noqa
                                                                    "pair": pair, "group": "Active",
                                                                    "measure": "bout_starts_min"}, c, "p")
    a = dict(n34=x("new", "3->4", "p_mwu_A_vs_P_delta"), p34=x("prev", "3->4", "p_mwu_A_vs_P_delta"),
             b34=R(XA2P, {"pair": "3->4", "measure": "bout_starts_min", "n": 22}, "p_pooled_A_vs_P", "p"))
    m = lambda tid, f, c="p": P("mic", tid, f, c)  # noqa: E731
    if lang == "en":
        return (f"[What flips at the switches (audit M06, M07)] only the bout starts flip in both cohorts: licks in 0-2 s "
                f"after a drop and the within-bout rate show no detectable yoke-pair difference at 13→14 (sign-flip p "
                f"{m('B_licks_0_2s_per_drop_13to14_AvsP', 'p_signflip')} and {m('B_within_bout_hz_13to14_AvsP', 'p_signflip')}), "
                f"and the Active within-bout change at 13→14 differs between the cohorts (heterogeneity p "
                f"{m('B_within_bout_hz_13to14_Active', 'p_het')}); a floor p in one cohort also occurs on a no-change pair "
                f"(bout starts 3→4: new p {a['n34']}, previous p {a['p34']}, in opposite directions; both cohorts p "
                f"{a['b34']}; BEHAV_items/XA2), so the evidence here is that both cohorts and both switches agree. Bout size "
                f"(licks / bout) and within-bout rate split the cohorts, no pooled claim: Re-exposure bout size "
                f"{fam_s('mic', 'A_bout_size_mean_RE_AvsP')}; Equal Access within-bout rate heterogeneity p "
                f"{m('A_within_bout_hz_EA_AvsP', 'p_het')} (previous {m('A_within_bout_hz_EA_AvsP', 'effect_prev', 'e')}, new "
                f"{m('A_within_bout_hz_EA_AvsP', 'effect_new', 'e')} Hz).")
    return (f"[전환에서 뒤집히는 것 (audit M06, M07)] 두 코호트 모두에서 뒤집히는 것은 bout 시작뿐: drop 직후 0-2 s lick 과 "
            f"within-bout rate 는 13→14 에서 yoke pair 차이 안 보임 (sign-flip p "
            f"{m('B_licks_0_2s_per_drop_13to14_AvsP', 'p_signflip')}, {m('B_within_bout_hz_13to14_AvsP', 'p_signflip')}), "
            f"13→14 Active within-bout 변화는 코호트마다 다름 (이질성 p {m('B_within_bout_hz_13to14_Active', 'p_het')}); 한 "
            f"코호트의 바닥 p 는 변화 없는 쌍에서도 나옴 (bout 시작 3→4: 새 p {a['n34']}, 이전 p {a['p34']}, 방향 반대; 두 코호트 "
            f"p {a['b34']}; BEHAV_items/XA2) → 여기의 근거는 두 코호트 · 두 전환의 방향이 일치한다는 점. bout 크기 (licks / "
            f"bout) 와 within-bout rate 는 코호트마다 달라 합친 주장 없음: Re-exposure bout 크기 "
            f"{fam_s('mic', 'A_bout_size_mean_RE_AvsP', 'kr')}; Equal Access within-bout rate 이질성 p "
            f"{m('A_within_bout_hz_EA_AvsP', 'p_het')} (이전 {m('A_within_bout_hz_EA_AvsP', 'effect_prev', 'e')}, 새 "
            f"{m('A_within_bout_hz_EA_AvsP', 'effect_new', 'e')} Hz).")


def M10(lang):
    """audit M10: share of the session in 30-s pauses (E6) and how well the 30-s rule tracks the drops"""
    s = lambda base, ph, c: R(base + "E6_summary_phase_group.csv", {"measure": "pause30_frac", "phase": ph}, c,  # noqa
                              "p" if c == "p_MW_exact" else "f2")
    rr = lambda base, c: R(base + "E6_rules_vs_rewards_by_phase.csv", {"phase": "all PR days"}, c, "f2")  # noqa
    a = dict(pEA_P=s(E6P, "Equal Access", "median_P"), pEA_A=s(E6P, "Equal Access", "median_A"),
             pEA_p=s(E6P, "Equal Access", "p_MW_exact"), pRE_P=s(E6P, "Re-exposure", "median_P"),
             pRE_A=s(E6P, "Re-exposure", "median_A"), pRE_p=s(E6P, "Re-exposure", "p_MW_exact"),
             pWD_P=s(E6P, "Withdrawal", "median_P"), pWD_A=s(E6P, "Withdrawal", "median_A"), pWD_p=s(E6P, "Withdrawal", "p_MW_exact"),
             nEA_P=s(E6N, "Equal Access", "median_P"), nEA_A=s(E6N, "Equal Access", "median_A"),
             nEA_p=s(E6N, "Equal Access", "p_MW_exact"),
             pr30=rr(E6P, "rho_not_paused30_rewards"), pr1=rr(E6P, "rho_1s_2st_engaged_min_rewards"),
             pr2=rr(E6P, "rho_10s_2st_engaged_min_rewards"), pr3=rr(E6P, "rho_10s_3st_engaged_min_rewards"),
             nr30=rr(E6N, "rho_not_paused30_rewards"), nr1=rr(E6N, "rho_1s_2st_engaged_min_rewards"),
             nr2=rr(E6N, "rho_10s_2st_engaged_min_rewards"), nr3=rr(E6N, "rho_10s_3st_engaged_min_rewards"))
    if lang == "en":
        return (f"[30-s pause share (audit M10, E6)] the Passive group spent more of the session in 30-s pauses on the "
                f"morphine phases (medians, previous Equal Access {a['pEA_P']} vs Active {a['pEA_A']}, exact Mann-Whitney p "
                f"{a['pEA_p']}; Re-exposure {a['pRE_P']} vs {a['pRE_A']}, p {a['pRE_p']}; new Equal Access {a['nEA_P']} vs "
                f"{a['nEA_A']}, p {a['nEA_p']}) and less in Withdrawal (previous {a['pWD_P']} vs {a['pWD_A']}, p "
                f"{a['pWD_p']}); the 30-s rule tracks the drops as well as the HMM engagement states (Spearman rho with the "
                f"drops, previous {a['pr30']} vs HMM {a['pr1']}, {a['pr2']}, {a['pr3']}; new {a['nr30']} vs {a['nr1']}, "
                f"{a['nr2']}, {a['nr3']}), which supports the 30-s unit of REENG (PREV_new_methods/E6_engagement_hmm; "
                f"exploratory/20261202/E6_engagement_hmm).")
    return (f"[30-s pause 비율 (audit M10, E6)] 모르핀 phase 에서 Passive 그룹은 세션의 더 많은 부분을 30-s pause 로 보냄 "
            f"(중앙값, 이전 Equal Access {a['pEA_P']} vs Active {a['pEA_A']}, 정확 Mann-Whitney p {a['pEA_p']}; Re-exposure "
            f"{a['pRE_P']} vs {a['pRE_A']}, p {a['pRE_p']}; 새 Equal Access {a['nEA_P']} vs {a['nEA_A']}, p {a['nEA_p']}), "
            f"Withdrawal 에서는 덜 보냄 (이전 {a['pWD_P']} vs {a['pWD_A']}, p {a['pWD_p']}); 30-s 규칙은 HMM engagement 상태만큼 "
            f"drop 을 잘 따라감 (drop 과의 Spearman rho, 이전 {a['pr30']} vs HMM {a['pr1']}, {a['pr2']}, {a['pr3']}; 새 "
            f"{a['nr30']} vs {a['nr1']}, {a['nr2']}, {a['nr3']}) → REENG 의 30-s 단위를 받침 (PREV_new_methods/"
            f"E6_engagement_hmm; exploratory/20261202/E6_engagement_hmm).")


def M13(lang):
    """audit M13: the minute view of 5 -> 6 (TRANSITION_MINUTES) and the per-cohort details (deck PI_ADD_TRANSITIONS)"""
    m = lambda tid, f, c: P("min", tid, f, c)  # noqa: E731
    lo, hi = hrs("previous", 6, "min"), hrs("previous", 6, "max")
    if lang == "en":
        return (f"[Minute view of 5 → 6 (audit M13)] Active first 2 min {m('T1_E2_Active', 'effect', 'e')} licks/min "
                f"(LD-PY licks) "
                f"({m('T1_E2_Active', 'n_pos', 'i')} up / {m('T1_E2_Active', 'n_neg', 'i')} down, Wilcoxon p "
                f"{m('T1_E2_Active', 'p_wilcoxon', 'p')}; heterogeneity p {m('T1_E2_Active', 'p_het', 'p')}) - no detectable "
                f"change in the first 2 min of the first morphine day; minutes 3-13 {m('T1_RS_Active', 'effect', 'e')} "
                f"({m('T1_RS_Active', 'n_pos', 'i')} up / {m('T1_RS_Active', 'n_neg', 'i')} down, p "
                f"{m('T1_RS_Active', 'p_wilcoxon', 'p')}) (COMBINED/TRANSITION_MINUTES_20261210/tables/tests.csv). The "
                f"per-cohort details of the transition comparison deck (new: lower first minutes from day 7 in 9669m black "
                f"and 9670f white; previous: the Active mice's day 6 after a {lo}-{hi} h break) are one cohort each "
                f"(transition comparison "
                f"deck v2 slides 4, 9).")
    return (f"[5 → 6 분 단위 (audit M13)] Active 처음 2분 {m('T1_E2_Active', 'effect', 'e')} licks/min (LD-PY lick) "
            f"({m('T1_E2_Active', 'n_pos', 'i')} 증가 / {m('T1_E2_Active', 'n_neg', 'i')} 감소, Wilcoxon p "
            f"{m('T1_E2_Active', 'p_wilcoxon', 'p')}; 이질성 p {m('T1_E2_Active', 'p_het', 'p')}) - 첫 모르핀 날 처음 2분에는 "
            f"변화 안 보임; 3-13분 {m('T1_RS_Active', 'effect', 'e')} ({m('T1_RS_Active', 'n_pos', 'i')} 증가 / "
            f"{m('T1_RS_Active', 'n_neg', 'i')} 감소, p {m('T1_RS_Active', 'p_wilcoxon', 'p')}) (COMBINED/"
            f"TRANSITION_MINUTES_20261210/tables/tests.csv). 전환 비교 덱의 코호트별 세부 (새: 7일부터 9669m black 과 9670f "
            f"white 의 처음 몇 분이 낮음; 이전: Active 쥐의 6일은 {lo}-{hi} h 쉰 뒤) 는 코호트 하나씩 (전환 비교 덱 v2 4, 9장).")


def H12_M14(lang):
    """audit H12 + M14 (deck PI_ADD_TRANSITIONS notes_additions, PI slide 10): the no-change range per mouse; drops view"""
    v = lambda mouse, pair, c: R(I1310V, {"cohort": "current", "evar": "main", "mouse": mouse, "pair": pair, "k": 2,  # noqa
                                          "group": "Active"}, c, "f2")
    q05 = v("9669m_black", "13->14", "band_r_q05")
    d = dict(n13_12=RT(DROPT, "13-14 current Active", "d13: #5 0.4, #10 2.2, #12 ", "s"),
             n13_15=RT(DROPT, "13-14 current Active", "d13: #5 0.4, #10 2.2, #12 2.5, #15 ", "s"),
             n14_12=RT(DROPT, "13-14 current Active", "d14: #5 0.7, #10 1.4, #12 ", "s"),
             n14_15=RT(DROPT, "13-14 current Active", "d14: #5 0.7, #10 1.4, #12 2.7, #15 ", "s"),
             p13_15=RT(DROPT, "13-14 previous Active", "d13: #5 0.2, #10 0.5, #12 1.3, #15 ", "s"),
             p14_15=RT(DROPT, "13-14 previous Active", "d14: #5 0.2, #10 0.5, #12 0.8, #15 ", "s"))
    if lang == "en":
        return (f"[Outside the no-change range (audit H12), new cohort, I13-10 0-910 s, k = 2] after minute 2 only 9669m "
                f"black ({v('9669m_black', '13->14', 'r')}) and 9669m green2 ({v('9669m_green2', '13->14', 'r')}) fell "
                f"below the cohort's no-change range (5th percentile {q05}, log2); 9670f green2 "
                f"({v('9670f_green2', '13->14', 'r')}) and 9670f white ({v('9670f_white', '13->14', 'r')}) fell but stayed "
                f"inside (cage, sex and run time are mixed with this 2 vs 2 split; I13_followup/I13-10/tables/"
                f"i13_10_values.csv). [Drops view (audit M14), median minute of drop 12 / drop 15] new cohort day 13 "
                f"{d['n13_12']} / {d['n13_15']} min, day 14 {d['n14_12']} / {d['n14_15']} min: the first 12 drops came at "
                f"the day-13 pace, then the Active mice slowed; previous cohort, drop 15: day 13 {d['p13_15']} vs day 14 "
                f"{d['p14_15']} min (no slowing) (posthoc_explore/transition_early_late_20261128/followup_20261128/"
                f"transit_compare_20261130/tables/drop_time_medians.txt).")
    return (f"[변화 없는 범위 밖 (audit H12), 새 코호트, I13-10 0-910 s, k = 2] 2분 뒤에 코호트의 변화 없는 범위 (5번째 "
            f"백분위 {q05}, log2) 아래로 내려간 것은 9669m black ({v('9669m_black', '13->14', 'r')}) 과 9669m green2 "
            f"({v('9669m_green2', '13->14', 'r')}) 뿐; 9670f green2 ({v('9670f_green2', '13->14', 'r')}) 와 9670f white "
            f"({v('9670f_white', '13->14', 'r')}) 는 줄었지만 범위 안 (cage, 성별, 실행 시각이 이 2 대 2 갈림과 섞임; "
            f"I13_followup/I13-10/tables/i13_10_values.csv). [drop 으로 본 14일 (audit M14), drop 12 / drop 15 의 시각 "
            f"중앙값] 새 코호트 13일 {d['n13_12']} / {d['n13_15']} 분, 14일 {d['n14_12']} / {d['n14_15']} 분: 처음 12개 drop 은 "
            f"13일 속도, 그 뒤 Active 쥐가 느려짐; 이전 코호트 drop 15: 13일 {d['p13_15']} vs 14일 {d['p14_15']} 분 (느려짐 "
            f"없음) (posthoc_explore/transition_early_late_20261128/followup_20261128/transit_compare_20261130/tables/"
            f"drop_time_medians.txt).")


def H13_H14(lang):
    """audit H13 + H14 (deck PI_ADD_TRANSITIONS notes_additions, PI slide 11)"""
    m = lambda tid, f, c: P("mic", tid, f, c)  # noqa: E731
    pp = R(HELD + "held_WD_d15-16_minus_d14_current_C0.csv", {"measure": "p_pause", "X": "E", "contrast": "d1_vs_rest",
                                                               "test": "within", "group": "Active"}, "median", "e")
    ppn = R(HELD + "held_WD_d15-16_minus_d14_current_C0.csv", {"measure": "p_pause", "X": "E", "contrast": "d1_vs_rest",
                                                                "test": "within", "group": "Active"}, "n_pos", "i")
    ppp = R(HELD + "held_WD_d15-16_minus_d14_current_C0.csv", {"measure": "p_pause", "X": "E", "contrast": "d1_vs_rest",
                                                                "test": "within", "group": "Active"}, "p", "p")
    sauc = R(HELD + "held_WD_timing_current.csv", {"measure": "stop30_min", "contrast": "d1_vs_rest", "test": "between"},
             "AUC", "f2")
    sp = R(HELD + "held_WD_timing_current.csv", {"measure": "stop30_min", "contrast": "d1_vs_rest", "test": "between"},
           "p", "p")
    sh = lambda coh, c, code: R(I1303, {"cohort": coh, "k": 5, "contrast": "shape_d15_16_minus_d4_5", "test": "within",  # noqa
                                        "group": "Active"}, c, code)
    sw = lambda coh, pair, c: R(I1304, {"cohort": coh, "pair": pair, "k": 5}, c, "p")  # noqa: E731
    if lang == "en":
        return (f"[First 5 min against own Baseline (audit H13)] licks/min, days 3-5: day 14 yoke pairs "
                f"{fam_s('mic', 'D_E5vsBL_d14_AvsP')} - the cohorts disagree on day 14 (previous "
                f"{m('D_E5vsBL_d14_AvsP', 'effect_prev', 'e')}, new {m('D_E5vsBL_d14_AvsP', 'effect_new', 'e')}); day 16 "
                f"{fam_s('mic', 'D_E5vsBL_d16_AvsP')}; Active day 15 {wit_s('mic', 'D_E5vsBL_d15_Active', 'Active')}, day 16 "
                f"{wit_s('mic', 'D_E5vsBL_d16_Active', 'Active')}. New cohort against day 14 (held contrast, mean of days "
                f"15-16 minus day 14, first 5 min): Active P(pause) {pp} log-odds ({ppn} of 4 up, p {ppp}); the first "
                f">= 30-s pause came earlier in all 4 Active mice but also in 2 of 4 Passive-group mice (Active vs Passive "
                f"group AUC {sauc}, p {sp}) - this 'days 15-16 vs day 14' contrast has the structure of the pre-registered "
                f"P1, which was not replicated in the new cohort (slide 12), so it stays a note "
                f"(I13_followup/held_contrasts_d15-16_vs_d14). [Ordinary shape and window sweep (audit H14)] I13-03 (k = 5, "
                f"last minus first 5 min, mean of days 15-16 minus days 4-5, Active): new {sh('current', 'median', 'e')} "
                f"({sh('current', 'n_pos', 'i')} of 4 up), previous {sh('previous', 'median', 'e')} "
                f"({sh('previous', 'n_pos', 'i')} of 6 up, p {sh('previous', 'p', 'p')}) - the cohorts disagree on the "
                f"ordinary post-morphine shape. I13-04 (k = 5, Active vs Passive group, exact Mann-Whitney): both windows "
                f"split on 13 → 14 in the new cohort (p {sw('current', '13->14', 'dEarly_p')} / "
                f"{sw('current', '13->14', 'dLate_p')}) but not in the previous cohort (p {sw('previous', '13->14', 'dEarly_p')} "
                f"/ {sw('previous', '13->14', 'dLate_p')}), whose no-switch 17 → 18 splits (p "
                f"{sw('previous', '17->18', 'dEarly_p')} / {sw('previous', '17->18', 'dLate_p')}) - 'only the switch pairs "
                f"split in both windows' holds in the new cohort only (I13_followup/I13-03, I13-04).")
    return (f"[처음 5분, 자기 Baseline 대비 (audit H13)] licks/min, 3-5일: 14일 yoke pair "
            f"{fam_s('mic', 'D_E5vsBL_d14_AvsP', 'kr')} - 14일은 코호트가 엇갈림 (이전 {m('D_E5vsBL_d14_AvsP', 'effect_prev', 'e')}, "
            f"새 {m('D_E5vsBL_d14_AvsP', 'effect_new', 'e')}); 16일 {fam_s('mic', 'D_E5vsBL_d16_AvsP', 'kr')}; Active 15일 "
            f"{wit_s('mic', 'D_E5vsBL_d15_Active', 'Active', 'kr')}, 16일 {wit_s('mic', 'D_E5vsBL_d16_Active', 'Active', 'kr')}. "
            f"새 코호트 14일 대비 (18일 뒤로 미룬 대비, 15-16일 평균 − 14일, 처음 5분): Active P(pause) {pp} log-odds (4마리 중 "
            f"{ppn} "
            f"증가, p {ppp}); 첫 30-s 이상 pause 는 Active 4마리 모두 더 일찍 왔지만 Passive 그룹 4마리 중 2마리도 그랬음 "
            f"(Active vs Passive 그룹 AUC {sauc}, p {sp}) - 이 '15-16일 vs 14일' 대비는 사전 등록 P1 의 구조이고 P1 은 새 "
            f"코호트에서 재현 안 됨 (12번 슬라이드) → notes 에만 둠 (I13_followup/held_contrasts_d15-16_vs_d14). "
            f"[평소 모양과 창 sweep (audit H14)] I13-03 (k = 5, 마지막 − 처음 5분, 15-16일 평균 − 4-5일, Active): 새 "
            f"{sh('current', 'median', 'e')} (4마리 중 {sh('current', 'n_pos', 'i')} 증가), 이전 {sh('previous', 'median', 'e')} "
            f"(6마리 중 {sh('previous', 'n_pos', 'i')} 증가, p {sh('previous', 'p', 'p')}) - 모르핀 뒤 평소 모양은 코호트가 엇갈림. "
            f"I13-04 (k = 5, Active vs Passive 그룹, 정확 Mann-Whitney): 새 코호트는 13 → 14 에서 두 창 모두 갈림 (p "
            f"{sw('current', '13->14', 'dEarly_p')} / {sw('current', '13->14', 'dLate_p')}) 이전 코호트는 아님 (p "
            f"{sw('previous', '13->14', 'dEarly_p')} / {sw('previous', '13->14', 'dLate_p')}), 이전은 전환 없는 17 → 18 이 갈림 "
            f"(p {sw('previous', '17->18', 'dEarly_p')} / {sw('previous', '17->18', 'dLate_p')}) - '전환 쌍만 두 창 모두 갈림' 은 "
            f"새 코호트에서만 맞음 (I13_followup/I13-03, I13-04).")


def H03_POINTER(lang):
    """audit H03 (deck PI_ADD_TRANSITIONS notes_additions, PI slide 9): the pre-registered test 1 has its own slide"""
    t = lambda c, code: R(T1T, {"variant": "main", "comparison": "16->17", "cohort": "current", "evar": "own", "k": 5,  # noqa
                                "measure": "lick_LD-PY"}, c, code)
    if lang == "en":
        return (f"[Pre-registered I13 test 1 (audit H03)] this transition's pre-registered test has its own slide (next "
                f"slide): new cohort first / last 5 min AUC {t('dEarly_log2_auc', 'f2')} / {t('dLate_log2_auc', 'f2')}, p "
                f"{t('dEarly_log2_p', 'p')} / {t('dLate_log2_p', 'p')} (I13_preregistered/test1/tables/"
                f"tests_active_vs_passive.csv).")
    return (f"[사전 등록 I13 test 1 (audit H03)] 이 전환의 사전 등록 검정은 따로 한 장 (다음 슬라이드): 새 코호트 처음 / 마지막 "
            f"5분 AUC {t('dEarly_log2_auc', 'f2')} / {t('dLate_log2_auc', 'f2')}, p {t('dEarly_log2_p', 'p')} / "
            f"{t('dLate_log2_p', 'p')} (I13_preregistered/test1/tables/tests_active_vs_passive.csv).")


def hr_range(coh, day):
    """hours since the previous session of a cohort's PR sessions of one day: 'lo-hi' or one value when equal"""
    lo, hi = hrs(coh, day, "min"), hrs(coh, day, "max")
    return lo if render(lo) == render(hi) else f"{lo}-{hi}"


S = []


def slide(**kw):
    S.append(kw)


# ================================================================================================ A1 title
slide(id="A1", topic="title", figure=None,
      title_en="Self-administered vs yoked morphine: 22 mice in 10 yoke pairs",
      title_kr="자가 투여 모르핀 vs yoked 모르핀: yoke pair 10개, 22마리",
      message_en="Previous (Dec-2025) and new (Nov-2026) cohorts analysed as one cohort; each Active mouse is "
                 "compared with the Passive-group partner(s) of its yoke pair.",
      message_kr="이전 (Dec-2025) 과 새 (Nov-2026) 코호트를 한 코호트로 분석; 각 Active 쥐를 자기 yoke pair 의 Passive 그룹 짝과 "
                 "비교.",
      highlight_en="No figure.", highlight_kr="그림 없음.",
      notes_en="[Design] Active mice earned oral morphine drops by licking on a progressive ratio (PR); on days 6-10 "
               "(Yoked) each Passive-group mouse was delivered a replay of its Active partner's drops of that day through "
               "an intraoral spout (its lick signals on those days are not licks). Days 1-5 and 11-18 every mouse "
               "earned its own drops (self-administered) (FR days 1-2, PR from day 3): 'Passive group (own PR)'. "
               "Phases: Baseline days 1-5 (natural reward), Yoked days 6-10 (morphine), Equal Access days 11-13 (morphine), "
               "Withdrawal days 14-16 (natural reward), Re-exposure days 17-18 (morphine). Day 13 of the new "
               "cohort lasted 20 min; every between-cohort number uses the first 780 s unless a slide's notes give "
               "another window. [Cohorts] previous Dec-2025: 6 "
               "Active + 8 Passive group (two yoke pairs with 2 Passive-group mice); new Nov-2026: 4 + 4 (9669m pairs as "
               "from day 6). [Choice history + dose] the yoke matched only the drops delivered on days 6-10; from day 11 "
               "each mouse earned its own, and the Active mice earned more (slide 5), so " + READ11_EN + ". "
               + H06("en") + " " + M16("en") + " " + RULES_EN + " [Reading] Every finding slide shows the two cohorts "
               "side by side and both cohorts together, with each mouse and its yoke-pair line; all statistics are in "
               "these notes. A tag such as '(audit H06)' or '(audit M01)' names the line of the PI content audit "
               "(deck/PI_CONTENT_AUDIT_20261210/README_KR.md) that the notes paragraph answers.",
      notes_kr="[설계] Active 쥐는 progressive ratio (PR) 로 핥아서 경구 모르핀 drop 을 얻음; 6-10일 (Yoked) 에는 Passive "
               "그룹 쥐가 그날 자기 Active 짝의 drop 을 입 안 spout 로 replay 받음 (이 날의 lick 신호는 lick 이 아님). 1-5일, "
               "11-18일에는 모든 쥐가 스스로 drop 을 얻음 (자가 투여) (1-2일 FR, 3일부터 PR): 'Passive 그룹 (own PR)'. "
               "Phase: Baseline 1-5일 (natural reward), Yoked 6-10일 (모르핀), Equal Access 11-13일 (모르핀), Withdrawal "
               "14-16일 (natural reward), Re-exposure 17-18일 (모르핀). 새 코호트 13일은 20분; 코호트 "
               "사이 숫자는 notes 에 다른 창을 적은 슬라이드를 빼면 모두 처음 780 s. [코호트] 이전 Dec-2025: "
               "Active 6 + Passive 그룹 8 (Passive 그룹 쥐가 2마리인 yoke pair 두 개); "
               "새 Nov-2026: 4 + 4 (9669m 은 6일부터의 짝). [선택 이력 + 양] yoke 는 6-10일에 받은 drop 만 맞춤; 11일부터 각 쥐가 "
               "스스로 얻었고 Active 쥐가 더 얻음 (5번 슬라이드) → " + READ11_KR + ". " + H06("kr") + " " + M16("kr")
               + " " + RULES_KR + " [읽기] 모든 결과 슬라이드는 두 코호트를 나란히, 그리고 두 코호트를 함께 보여주며 쥐마다 "
               "표시와 yoke pair 선이 있음; 통계는 모두 이 notes 에. '(audit H06)', '(audit M01)' 등의 꼬리표 = 그 notes "
               "단락이 답하는 PI 내용 점검 (deck/PI_CONTENT_AUDIT_20261210/README_KR.md) 의 줄.",
      claims=[])

# ================================================================================================ A2 how to read
slide(id="A2", topic="how to read", figure="figs_A/A2_how_to_read.png",
      title_en="How to read the figures",
      title_kr="그림 읽는 법",
      # v3 (THE UNIFORM FIGURE RULE): the slide is the one-page picture of the rule (figs_A.fig_a2_v3); its text says
      # the rule; no bare 'Passive' here (patch_specs_v2.py has no A2 entry any more)
      message_en="Result slides: previous cohort | new cohort | both cohorts together on one y axis; one marker "
                 "per mouse, grey line = one yoke pair.",
      message_kr="결과 슬라이드: 이전 코호트 | 새 코호트 | 두 코호트 함께, y 축 하나; 쥐마다 표시 하나, "
                 "회색 선 = yoke pair 하나.",
      highlight_en="One page of the rule: three schematic panels drawn by it (previous cohort | new cohort | both "
                   "cohorts together; random values on the real 22 mice and 10 yoke pairs) with their marks, the legend "
                   "row and the key line of the test on top, and every legend item explained below in plain words; amber "
                   "band + arrow in the both-cohorts panel = where to look; on the yoked days the Passive group is not "
                   "drawn for the lick and PR measures (no blue mean line through the replay band; the drops delivered, "
                   "the assays and the pupil are drawn for both groups).",
      highlight_kr="규칙 한 장: 그 규칙으로 그린 모식도 세 칸 (이전 코호트 | 새 코호트 | 두 코호트 함께; 실제 22마리, yoke "
                   "pair 10개에 임의 값) 과 그 표시, 위에 범례 한 줄과 검정 한 줄, 아래에 범례 항목마다 쉬운 말; 두 코호트 "
                   "칸의 노란 띠 + 화살표 = 볼 곳; yoked 날에는 lick · PR 측정에서 Passive 그룹을 그리지 않음 (replay 띠를 "
                   "지나는 파란 평균선 없음; 받은 drop, assay, 동공은 두 그룹 모두 그림).",
      notes_en="[Yoke pairs] previous cohort: 6100 black → 6100 orange + 6100 red; 0911 red → 0911 orange; 0911 white → "
               "0911 black; 0910 black → 0910 orange + 0910 red; 6099 orange → 6099 red; 6099 black → 6099 white (died "
               "after day 13, so 9 yoke pairs from day 14). New cohort: 9669 black → 9669 white; 9669 green2 → 9669 "
               "green1; 9670 white → 9670 black; 9670 green2 → 9670 green1 (the 9669m pairs as from day 6). → = the "
               "replay direction on days 6-10. [Panels] One rule for every result figure (deck/pi_final_v3/"
               "FIGURE_RULES.md; code/fig_grammar.py): three panels of one size, always previous cohort (Dec-2025) | "
               "new cohort (Nov-2026) | both cohorts together, the subtitle giving the mice and yoke pairs drawn; "
               "one measure on one y axis (one label, one range) and one set of days or phases on the x axis. One "
               "marker per mouse: Active = red circle, Passive group = blue square; filled = previous cohort, open = "
               "new cohort, also in the both-cohorts panel; at each day or phase the Active mice sit on the left, the "
               "Passive group on the right (a marker that would cover another moves a little outward). A thin grey "
               "line joins each Active mouse to its own Passive-group partner(s) at that day or phase (two lines for "
               "the two previous yoke pairs with two Passive-group mice): the pairing the yoke-pair statistics use. "
               "Short thick bar = the group mean at that day or phase; thick line = the group means joined across the "
               "days or phases (descriptive only). Yoked days 6-10: a grey 'replay' band in every panel; on the lick "
               "and PR measures the Passive group is not drawn there (its lick signals are not licks; it has no own "
               "PR), while the drops delivered, the assays (TI, HOT, TST, Straub) and the pupil are drawn for both "
               "groups. Values on this slide are schematic (random values on the real 22 mice and 10 yoke pairs). [Highlight] light amber band "
               "= the days or phases the slide is about; amber arrow from a white label box = where the message is; "
               "the label gives the finding in plain words and the yoke pair count of its registered test; always in "
               "the both-cohorts panel, in a cohort panel only when the message names that cohort. The statistics "
               "(yoke-pair sign-flip and paired t, within-group exact Wilcoxon signed-rank, cohort-stratified test, "
               "heterogeneity, ★11 intake) are in the speaker notes of each slide. [Marks] every compared day or "
               "phase of every panel carries the mark of the slide's own test, computed on the values that test uses: "
               "* p < 0.05, ** p < 0.01, *** p < 0.001, ns p >= 0.05; Active vs Passive group = yoke-pair exact sign-flip "
               "(a bracket from the Active to the Passive-group position), a change inside one group = exact Wilcoxon "
               "signed-rank (a bracket in the group colour: from the reference column to the column of the change, or a "
               "short one over that group at the column of the change, with the reference day named in the line under "
               "the legend); a "
               "slide whose one question has many columns marks BH-adjusted values, and the pre-registered tests are "
               "marked as registered; the line under the legend names the test. In the "
               "both-cohorts panel the mark is the headline test of the notes; in a cohort panel it is that test "
               "inside that cohort. With the yoke-pair sign-flip (or an exact Wilcoxon signed-rank of 4 mice) the new cohort alone (4 "
               "yoke pairs) cannot go below a two-sided p of 2/2^4, so those marks are ns - too few yoke pairs, not 'no "
               "effect'; the registered tests of slide 12 (Welch t) and slides 14, 44 and 49 (exact Mann-Whitney, 4 v "
               "4) can reach p < 0.05 there. Legend words: 'Passive group' on "
               "figures that include the yoked days 6-10, 'Passive group (own PR)' on figures with only days 1-5 / 11-18; "
               "the minute-by-minute slides use the time-course legend (thin line = one mouse, solid = previous, dashed "
               "= new; thick line = group mean, band = 95 % CI). [Exceptions] slides 39, 45, 47, 48 and 49 are not drawn "
               "by this rule (each slide's notes give the reason): 39 = pause GLM drug filter curves (and the 4-mouse "
               "sets of the previous Passive group), 45 = mRPE model fits of the Active mice (the Passive group has no own "
               "licks on the yoked days), 47 = a scatter of TI against drops, 48 = one point per cohort x group, 49 = the "
               "brain plan of the new cohort only.",
      notes_kr="[Yoke pair] 이전 코호트: 6100 black → 6100 orange + 6100 red; 0911 red → 0911 orange; 0911 white → 0911 "
               "black; 0910 black → 0910 orange + 0910 red; 6099 orange → 6099 red; 6099 black → 6099 white (13일 뒤 "
               "죽음 → 14일부터 yoke pair 9개). 새 코호트: 9669 black → 9669 white; 9669 green2 → 9669 green1; 9670 white → "
               "9670 black; 9670 green2 → 9670 green1 (9669m 은 6일부터의 짝). → = 6-10일 replay 방향. [패널] 모든 결과 "
               "그림에 규칙 하나 (deck/pi_final_v3/FIGURE_RULES.md; code/fig_grammar.py): 크기가 일치하는 세 칸, 항상 이전 "
               "코호트 (Dec-2025) | 새 코호트 (Nov-2026) | 두 코호트 함께, 부제 = 그린 쥐와 yoke pair 수; 측정 하나에 "
               "y 축 하나 (이름 하나, 범위 하나), x 축의 날 또는 phase 도 세 칸에 하나. 쥐마다 표시 하나: Active = 빨간 "
               "원, Passive 그룹 = 파란 네모; 채움 = 이전 코호트, 빈 칸 = 새 코호트 (두 코호트 칸에서도); 날 / phase 마다 "
               "Active 쥐는 왼쪽, Passive 그룹은 오른쪽 (다른 표시를 가릴 표시는 조금 바깥으로). 가는 회색 선이 Active "
               "쥐와 자기 Passive 그룹 짝을 그 날 / phase 에서 이음 (Passive 그룹 쥐가 둘인 이전 yoke pair 두 개는 선 두 "
               "개): yoke pair 통계가 쓰는 짝. 짧고 굵은 막대 = 그 날 / phase 의 그룹 평균; 굵은 선 = 그룹 평균을 날 / "
               "phase 사이로 이음 (기술용). Yoked 6-10일: 모든 칸에 회색 'replay' 띠; lick · PR 측정에서는 거기서 Passive "
               "그룹을 그리지 않음 (lick 신호가 lick 이 아님; 자기 PR 없음), 받은 drop, assay (TI, HOT, TST, Straub), "
               "동공은 두 그룹 모두 그림. 이 슬라이드 값은 모식도 (실제 22마리, yoke pair 10개에 임의 값). [표시] 옅은 노란 띠 = 슬라이드가 말하는 날 / phase; 흰 라벨 상자에서 나온 노란 화살표 = 메시지가 "
               "있는 곳; 라벨 = 결과를 쉬운 말로 + 그 등록 검정의 yoke pair 수; 두 코호트 칸에는 항상, 코호트 칸에는 "
               "메시지가 그 코호트를 말할 때만. 통계 (yoke pair sign-flip 과 paired t, 그룹 안 정확 Wilcoxon signed-rank, 코호트 층화 "
               "검정, 이질성, ★11 섭취) 는 각 슬라이드 notes 에. [검정 표시] 모든 칸의 비교하는 날 / phase 마다 그 슬라이드 "
               "자기 검정의 표시, 그 검정이 쓰는 값으로 계산: * p < 0.05, ** p < 0.01, *** p < 0.001, ns p >= 0.05; Active vs "
               "Passive 그룹 = yoke pair 정확 sign-flip (Active 자리에서 Passive 그룹 자리까지 괄호), 한 그룹 안 변화 = 정확 "
               "Wilcoxon signed-rank (그룹 색 괄호: 기준 칸에서 변화의 칸까지, 또는 변화의 칸에서 그 그룹 위 짧은 괄호 - 이때 "
               "기준일은 범례 아래 한 줄에 적음); 한 질문에 칸이 많은 슬라이드는 BH 보정 값을, "
               "사전 등록 검정은 등록된 그대로 표시; 범례 아래 한 줄이 검정 이름. 두 코호트 칸의 표시는 notes 의 headline "
               "검정, 코호트 칸은 그 검정을 그 코호트 안에서. yoke pair sign-flip (또는 4마리 정확 Wilcoxon signed-rank) 으로는 새 코호트만 "
               "(yoke pair 4개) 의 가장 작은 양측 p 가 2/2^4 → 그 표시는 ns - yoke pair 가 적어서이지 '효과 없음' 이 아님; "
               "등록된 검정을 쓰는 12번 (Welch t) 과 14 · 44 · 49번 (정확 Mann-Whitney, 4 대 4) 슬라이드는 거기서도 p < 0.05 가 "
               "될 수 있음. 범례 말: yoked 6-10일이 들어간 그림은 "
               "'Passive group', 1-5 · 11-18일만 있는 그림은 'Passive group (own PR)'; 분 단위 슬라이드는 시간 곡선 범례 (가는 "
               "선 = 쥐 하나, 실선 = 이전, 점선 = 새; 굵은 선 = 그룹 평균, 띠 = 95 % CI). [예외] 39 · 45 · 47 · 48 · 49번 "
               "슬라이드는 이 규칙 그림이 아님 (이유는 각 슬라이드 notes): 39 = pause GLM drug filter 곡선 (와 이전 Passive "
               "그룹 4마리 조합), 45 = Active 쥐의 mRPE 모델 맞춤 (Passive 그룹은 yoked 날에 자기 lick 이 없음), 47 = TI 와 "
               "drop 의 산점도, 48 = 코호트 x 그룹마다 점 하나, 49 = 새 코호트만의 뇌 계획.",
      claims=[])

# ================================================================================================ A3 PR by phase
b = "S2_PR780"
slide(id="A3", topic="PR by phase", figure="figs_A/A3_pr_by_phase.png",
      # days 11-18: the partner is no longer yoked ('Passive group (own PR)'); glossary: PR stays PR
      title_en="On morphine Active mice had the higher PR, in Withdrawal the Passive group (own PR)",
      title_kr="모르핀 날에는 Active 쥐의 PR 이 자기 Passive 그룹 (own PR) 짝보다 높았고, Withdrawal 에서는 Passive 그룹 "
               "(own PR) 의 PR 이 더 높았다",
      message_en="Every yoke pair, both cohorts; the Passive group (own PR) fell below its own Baseline on morphine, "
                 "Active mice in Withdrawal.",
      message_kr="두 코호트의 모든 yoke pair; 모르핀 날에는 Passive 그룹 (own PR) 이, Withdrawal 에서는 Active 쥐가 자기 "
                 "Baseline 아래로 내려감.",
      # v3: THE UNIFORM FIGURE RULE (fig_grammar); the counts below are placeholders (rendered from the tables)
      highlight_en=f"Rule figure (legend 'Passive group': the figure includes the yoked days). Amber band over Equal "
                   f"Access, Withdrawal and Re-exposure; grey replay band on Yoked (Passive group not drawn). Marks: Active "
                   f"vs Passive group per phase, yoke-pair exact sign-flip (Yoked: no test); three brackets in the group "
                   f"colour from Baseline = the change from own Baseline, exact Wilcoxon signed-rank (Passive group to "
                   f"Equal Access and to Re-exposure, Active to Withdrawal; the other within-group changes are in the "
                   f"notes). Both cohorts together: label 'Active higher on morphine: Equal Access "
                   f"{P('beh', b + '_EqualAccess_AvsP', 'n_pos', 'i')} of "
                   f"{P('beh', b + '_EqualAccess_AvsP', 'n_families', 'i')}, Re-exposure "
                   f"{P('beh', b + '_Re-exposure_AvsP', 'n_pos', 'i')} of {P('beh', b + '_Re-exposure_AvsP', 'n_families', 'i')}; "
                   f"Passive group higher in Withdrawal: {P('beh', b + '_Withdrawal_AvsP', 'n_neg', 'i')} of "
                   f"{P('beh', b + '_Withdrawal_AvsP', 'n_families', 'i')} yoke pairs', arrows from below into the three "
                   f"gaps. New cohort: '{P('dir', 'beh/' + b + '_EqualAccess_AvsP', 'n_pos_new', 'i')} "
                   f"of {P('dir', 'beh/' + b + '_EqualAccess_AvsP', 'n_fam_new', 'i')} yoke pairs: Active higher on "
                   f"morphine, Passive group higher in Withdrawal; gaps larger than in the previous cohort', arrows into "
                   f"its three gaps.",
      highlight_kr=f"규칙 그림 (범례 'Passive group': yoked 날이 들어 있음). Equal Access · Withdrawal · Re-exposure 노란 띠; "
                   f"Yoked 회색 replay 띠 (Passive 그룹 안 그림). 표시: phase 마다 Active vs Passive 그룹, yoke pair 정확 "
                   f"sign-flip (Yoked: 검정 없음); Baseline 에서 나오는 그룹 색 괄호 셋 = 자기 Baseline 대비 변화, 정확 Wilcoxon "
                   f"signed-rank (Passive 그룹 → Equal Access, → Re-exposure; Active → Withdrawal; 다른 그룹 안 변화는 notes). "
                   f"두 코호트 함께: 라벨 'Active higher on morphine: Equal Access "
                   f"{P('beh', b + '_EqualAccess_AvsP', 'n_pos', 'i')} of {P('beh', b + '_EqualAccess_AvsP', 'n_families', 'i')}, "
                   f"Re-exposure {P('beh', b + '_Re-exposure_AvsP', 'n_pos', 'i')} of "
                   f"{P('beh', b + '_Re-exposure_AvsP', 'n_families', 'i')}; Passive group higher in Withdrawal: "
                   f"{P('beh', b + '_Withdrawal_AvsP', 'n_neg', 'i')} of {P('beh', b + '_Withdrawal_AvsP', 'n_families', 'i')} yoke "
                   f"pairs', 아래에서 세 틈으로 화살표. 새 코호트: "
                   f"'{P('dir', 'beh/' + b + '_EqualAccess_AvsP', 'n_pos_new', 'i')} of "
                   f"{P('dir', 'beh/' + b + '_EqualAccess_AvsP', 'n_fam_new', 'i')} yoke pairs: Active higher on morphine, "
                   f"Passive group higher in Withdrawal; gaps larger than in the previous cohort', 세 틈으로 화살표.",
      notes_en=f"[Measure] PR = rewards earned in the first 780 s + 1, each mouse's mean over the phase's days "
               f"(Baseline days 3-5; days 1-2 FR not used). Passive group on Yoked days: replay, no own PR. "
               f"[One cohort, yoke-pair] Baseline: {fam('beh', b + '_Baseline_AvsP', 'PR')}. Equal Access: "
               f"{fam('beh', b + '_EqualAccess_AvsP', 'PR')}. Withdrawal (natural reward): "
               f"{fam('beh', b + '_Withdrawal_AvsP', 'PR')}. Re-exposure: {fam('beh', b + '_Re-exposure_AvsP', 'PR')}. "
               f"[Cohorts] every yoke pair in both cohorts on Equal Access, Withdrawal and Re-exposure; the heterogeneity "
               f"p values above say the size differs (larger in the new cohort), never the direction. [Who moved: within "
               f"group, change from own Baseline (audit H01; the figure's brackets)] days 3-5: Passive group (own PR) "
               f"Equal Access {wit('beh', b + '_EqualAccess_vsBL_Passive', 'Passive', 'PR')}; Re-exposure "
               f"{wit('beh', b + '_Re-exposure_vsBL_Passive', 'Passive', 'PR')}. Active: Withdrawal "
               f"{wit('beh', b + '_Withdrawal_vsBL_Active', 'Active', 'PR')}; Equal Access "
               f"{wit('beh', b + '_EqualAccess_vsBL_Active', 'Active', 'PR')}; Re-exposure "
               f"{wit('beh', b + '_Re-exposure_vsBL_Active', 'Active', 'PR')} - the Active Re-exposure change differs "
               f"between cohorts (previous below, new above its Baseline), so no pooled Active statement is made there. "
               f"Passive group in Withdrawal: {wit('beh', b + '_Withdrawal_vsBL_Passive', 'Passive', 'PR')} (clear only in "
               f"the whole session: {wit_s('beh', 'S2_PRwhole_Withdrawal_vsBL_Passive', 'Passive')}). Second Baseline "
               f"window, days 4-5 (tests_A.csv A3_*): Passive group Equal Access "
               f"{wit_s('A', 'A3_PR780_EqualAccess_vsBL45_Passive', 'Passive')}; Re-exposure "
               f"{wit_s('A', 'A3_PR780_Re-exposure_vsBL45_Passive', 'Passive')}; Active Withdrawal "
               f"{wit_s('A', 'A3_PR780_Withdrawal_vsBL45_Active', 'Active')} - the three brackets hold with both windows; "
               f"with days 4-5 the Passive group's Withdrawal rise is also detectable "
               f"({wit_s('A', 'A3_PR780_Withdrawal_vsBL45_Passive', 'Passive')}) and the Active Equal Access change is "
               f"{P('A', 'A3_PR780_EqualAccess_vsBL45_Active', 'effect', 'e')} (previous "
               f"{P('A', 'A3_PR780_EqualAccess_vsBL45_Active', 'effect_prev', 'e')}, new "
               f"{P('A', 'A3_PR780_EqualAccess_vsBL45_Active', 'effect_new', 'e')}; Wilcoxon p "
               f"{P('A', 'A3_PR780_EqualAccess_vsBL45_Active', 'p_wilcoxon', 'p')}; days 3-5: previous "
               f"{P('beh', b + '_EqualAccess_vsBL_Active', 'effect_prev', 'e')}): the previous Active change on morphine "
               f"depends on the Baseline window, the Passive-group fall does not. [Sensitivity, "
               f"whole session PR] Equal Access {fam_s('beh', 'S2_PRwhole_EqualAccess_AvsP')}; Withdrawal "
               f"{fam_s('beh', 'S2_PRwhole_Withdrawal_AvsP')}; Re-exposure {fam_s('beh', 'S2_PRwhole_Re-exposure_AvsP')}. "
               f"{M02('en')} {M15('en')} "
               f"{star11('S3_drops780_EqualAccess_AvsP')} Re-exposure: Active "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_A', 'm')} vs Passive group "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_P', 'm')} drops. [n] yoke pairs 10 (Baseline, Equal "
               f"Access) / 9 (from day 14); mice 22 / 21. [Source] COMBINED/PI_ONE_COHORT_20261209/behaviour/tests.csv "
               f"(S2_*, S3_*); tests_A.csv (A3_*, compute_A.py: days 3-5 reproduced first); figure: the mouse values of "
               f"its mouse_values.csv (Yoked: Active only, COMBINED/P07 combined_mouse_day.csv), the grey yoke-pair lines "
               f"= the yoke pairs of its family_values.csv (the drawn values reproduce every yoke-pair d). " + RULES_EN,
      notes_kr=f"[측정] PR = 처음 780 s 에 얻은 보상 + 1, phase 날들의 쥐별 평균 (Baseline 3-5일; 1-2일 FR 은 안 씀). Yoked "
               f"날 Passive 그룹: replay, 자기 PR 없음. [한 코호트, yoke pair] Baseline: "
               f"{fam('beh', b + '_Baseline_AvsP', 'PR', 'kr')}. Equal Access: {fam('beh', b + '_EqualAccess_AvsP', 'PR', 'kr')}. "
               f"Withdrawal (natural reward): {fam('beh', b + '_Withdrawal_AvsP', 'PR', 'kr')}. Re-exposure: "
               f"{fam('beh', b + '_Re-exposure_AvsP', 'PR', 'kr')}. [코호트] Equal Access · Withdrawal · Re-exposure 에서 두 "
               f"코호트의 모든 yoke pair; 이질성 p 는 크기 차이 (새 코호트가 더 큼) 를 말하고 방향은 두 코호트 일치. [누가 움직였나: "
               f"그룹 안, 자기 Baseline 대비 (audit H01; 그림의 괄호)] 3-5일: Passive 그룹 (own PR) Equal Access "
               f"{wit('beh', b + '_EqualAccess_vsBL_Passive', 'Passive', 'PR', 'kr')}; Re-exposure "
               f"{wit('beh', b + '_Re-exposure_vsBL_Passive', 'Passive', 'PR', 'kr')}. Active: Withdrawal "
               f"{wit('beh', b + '_Withdrawal_vsBL_Active', 'Active', 'PR', 'kr')}; Equal Access "
               f"{wit('beh', b + '_EqualAccess_vsBL_Active', 'Active', 'PR', 'kr')}; Re-exposure "
               f"{wit('beh', b + '_Re-exposure_vsBL_Active', 'Active', 'PR', 'kr')} - Active 의 Re-exposure 변화는 코호트마다 "
               f"다름 (이전은 Baseline 아래, 새는 위) → 합친 Active 문장은 쓰지 않음. Withdrawal 의 Passive 그룹: "
               f"{wit('beh', b + '_Withdrawal_vsBL_Passive', 'Passive', 'PR', 'kr')} (세션 전체에서만 뚜렷: "
               f"{wit_s('beh', 'S2_PRwhole_Withdrawal_vsBL_Passive', 'Passive', 'kr')}). 두 번째 Baseline 창, 4-5일 "
               f"(tests_A.csv A3_*): Passive 그룹 Equal Access {wit_s('A', 'A3_PR780_EqualAccess_vsBL45_Passive', 'Passive', 'kr')}; "
               f"Re-exposure {wit_s('A', 'A3_PR780_Re-exposure_vsBL45_Passive', 'Passive', 'kr')}; Active Withdrawal "
               f"{wit_s('A', 'A3_PR780_Withdrawal_vsBL45_Active', 'Active', 'kr')} - 괄호 셋은 두 창 모두에서 성립; 4-5일 창에서는 "
               f"Passive 그룹의 Withdrawal 증가도 보이고 ({wit_s('A', 'A3_PR780_Withdrawal_vsBL45_Passive', 'Passive', 'kr')}) "
               f"Active 의 Equal Access 변화는 {P('A', 'A3_PR780_EqualAccess_vsBL45_Active', 'effect', 'e')} (이전 "
               f"{P('A', 'A3_PR780_EqualAccess_vsBL45_Active', 'effect_prev', 'e')}, 새 "
               f"{P('A', 'A3_PR780_EqualAccess_vsBL45_Active', 'effect_new', 'e')}; Wilcoxon p "
               f"{P('A', 'A3_PR780_EqualAccess_vsBL45_Active', 'p_wilcoxon', 'p')}; 3-5일: 이전 "
               f"{P('beh', b + '_EqualAccess_vsBL_Active', 'effect_prev', 'e')}): 이전 Active 의 모르핀 날 변화는 Baseline 창에 "
               f"따라 달라지고, Passive 그룹의 감소는 그렇지 않음. [민감도, 세션 전체 PR] Equal Access "
               f"{fam_s('beh', 'S2_PRwhole_EqualAccess_AvsP', 'kr')}; Withdrawal {fam_s('beh', 'S2_PRwhole_Withdrawal_AvsP', 'kr')}; "
               f"Re-exposure {fam_s('beh', 'S2_PRwhole_Re-exposure_AvsP', 'kr')}. {M02('kr')} {M15('kr')} "
               f"{star11('S3_drops780_EqualAccess_AvsP', 'kr')} "
               f"Re-exposure: Active {P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_A', 'm')} vs Passive 그룹 "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_P', 'm')} drop. [n] yoke pair 10 (Baseline, Equal Access) / "
               f"9 (14일부터); 쥐 22 / 21. [출처] COMBINED/PI_ONE_COHORT_20261209/behaviour/tests.csv (S2_*, S3_*); tests_A.csv "
               f"(A3_*, compute_A.py: 3-5일을 먼저 재현); 그림: 그 mouse_values.csv 의 쥐 값 (Yoked: Active 만, COMBINED/P07 "
               f"combined_mouse_day.csv), 회색 yoke pair 선 = 그 family_values.csv 의 yoke pair (그린 값이 yoke pair d 를 모두 "
               f"재현). " + RULES_KR,
      claims=[("beh", b + "_EqualAccess_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_pos == n_families"),
              ("beh", b + "_Re-exposure_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_pos == n_families"),
              ("beh", b + "_Withdrawal_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_neg == n_families"),
              ("dir", "beh/" + b + "_EqualAccess_AvsP", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("dir", "beh/" + b + "_Re-exposure_AvsP", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("dir", "beh/" + b + "_Withdrawal_AvsP", "n_neg_prev == n_fam_prev and n_neg_new == n_fam_new"),
              ("beh", b + "_Baseline_AvsP", "p_signflip >= 0.05 and p_strat >= 0.05"),
              ("beh", b + "_EqualAccess_AvsP", "p_het < 0.05 and effect_new > effect_prev > 0"),
              ("beh", b + "_Withdrawal_AvsP", "p_het < 0.05 and effect_new < effect_prev < 0"),
              ("beh", b + "_Re-exposure_AvsP", "p_het < 0.05 and effect_new > effect_prev > 0"),
              ("beh", b + "_Re-exposure_vsBL_Active", "p_het < 0.05 and effect_prev < 0 < effect_new"),
              # audit H01 (message + brackets): who fell below its own Baseline, both Baseline windows; the others ns
              ("beh", b + "_EqualAccess_vsBL_Passive", "p_wilcoxon < 0.05 and effect < 0"),
              ("beh", b + "_Re-exposure_vsBL_Passive", "p_wilcoxon < 0.05 and effect < 0"),
              ("beh", b + "_Withdrawal_vsBL_Active", "p_wilcoxon < 0.05 and effect < 0"),
              ("A", "A3_PR780_EqualAccess_vsBL45_Passive", "p_wilcoxon < 0.05 and effect < 0"),
              ("A", "A3_PR780_Re-exposure_vsBL45_Passive", "p_wilcoxon < 0.05 and effect < 0"),
              ("A", "A3_PR780_Withdrawal_vsBL45_Active", "p_wilcoxon < 0.05 and effect < 0"),
              ("beh", b + "_EqualAccess_vsBL_Active", "p_wilcoxon >= 0.05"),
              ("beh", b + "_Re-exposure_vsBL_Active", "p_wilcoxon >= 0.05"),
              ("beh", b + "_Withdrawal_vsBL_Passive", "p_wilcoxon >= 0.05"),
              ("beh", b + "_Yoked_vsBL_Active", "p_wilcoxon >= 0.05")])

# ================================================================================================ A3lpm licks/min by phase
# deck v3 (12-11, audit H10): licks/min by phase, Active vs Passive group, the same figure as A3
# (COMBINED\LICK_PUPIL_PATTERNS_20261210, comparison a; RULES.md sealed before any result; EXPLORATORY)
lp = "a_lpm_"
LP_SRC_EN = ("COMBINED/LICK_PUPIL_PATTERNS_20261210 (RULES.md + RULES_v2.md + RULES_v3.md sealed before any result; "
             "EXPLORATORY; tables tests.csv, mouse_phase_values.csv, family_values.csv, mouse_change_values.csv; its own "
             "independent check_numbers.py)")
LP_SRC_KR = ("COMBINED/LICK_PUPIL_PATTERNS_20261210 (RULES.md + RULES_v2.md + RULES_v3.md 를 결과 전에 봉인; 탐색; 표 "
             "tests.csv, mouse_phase_values.csv, family_values.csv, mouse_change_values.csv; 자체 독립 check_numbers.py)")
slide(id="A3lpm", topic="licks/min by phase (audit H10)", figure="figs_A/A3lpm_licks_per_min_by_phase.png",
      title_en="licks/min by phase, as PR: higher in Active mice on morphine, higher in the Passive group (own PR) in "
               "Withdrawal",
      title_kr="phase 별 licks/min 도 PR 처럼: 모르핀 날에는 Active 쥐가, Withdrawal 에서는 Passive 그룹 (own PR) 이 더 "
               "높았다",
      message_en="Every yoke pair on Equal Access, Withdrawal and Re-exposure, in both cohorts; no detectable difference "
                 "at Baseline.",
      message_kr="Equal Access · Withdrawal · Re-exposure 에서 두 코호트의 모든 yoke pair; Baseline 에서는 차이 안 보임.",
      highlight_en=f"Rule figure as A3 (legend 'Passive group': the figure includes the yoked days), y = licks/min in the "
                   f"first 780 s. Amber band over Equal Access, Withdrawal and Re-exposure; grey replay band on Yoked "
                   f"(Passive group not drawn). Marks: Active vs Passive group per phase, yoke-pair exact sign-flip, BH q "
                   f"over the package's 32 Active vs Passive group tests (in each panel). Both "
                   f"cohorts together: label 'Active higher on morphine: Equal Access {P('lp', lp + 'EA', 'n_pos', 'i')} of "
                   f"{P('lp', lp + 'EA', 'n_families', 'i')}, Re-exposure {P('lp', lp + 'RE', 'n_pos', 'i')} of "
                   f"{P('lp', lp + 'RE', 'n_families', 'i')}; Passive group higher in Withdrawal: "
                   f"{P('lp', lp + 'WD', 'n_neg', 'i')} of {P('lp', lp + 'WD', 'n_families', 'i')} yoke pairs', arrows from "
                   f"below into the three gaps.",
      highlight_kr=f"A3 처럼 그린 규칙 그림 (범례 'Passive group': yoked 날이 들어 있음), y = 처음 780 s 의 licks/min. Equal "
                   f"Access · Withdrawal · Re-exposure 노란 띠; Yoked 회색 replay 띠 (Passive 그룹 안 그림). 표시: phase 마다 "
                   f"Active vs Passive 그룹, yoke pair 정확 sign-flip, 패키지의 Active vs Passive 그룹 검정 32개에 BH 한 q (칸마다). "
                   f"두 코호트 함께: 라벨 'Active higher on morphine: Equal "
                   f"Access {P('lp', lp + 'EA', 'n_pos', 'i')} of {P('lp', lp + 'EA', 'n_families', 'i')}, Re-exposure "
                   f"{P('lp', lp + 'RE', 'n_pos', 'i')} of {P('lp', lp + 'RE', 'n_families', 'i')}; Passive group higher in "
                   f"Withdrawal: {P('lp', lp + 'WD', 'n_neg', 'i')} of {P('lp', lp + 'WD', 'n_families', 'i')} yoke pairs', "
                   f"아래에서 세 틈으로 화살표.",
      notes_en=f"[Measure] licks/min = LD-PY licks (every logged lick, contacts never) in the first 780 s / 13 min, each "
               f"mouse's mean over the phase's days (Baseline days 3-5); the D1 previous-method lick measure (audit H10). "
               f"Yoked: Active only (the Passive group's lick signals on days 6-10 are not licks). [One cohort, yoke-pair] "
               f"Baseline: {fam('lp', lp + 'BL', 'licks/min')}. Equal Access: {fam('lp', lp + 'EA', 'licks/min')}. "
               f"Withdrawal (natural reward): {fam('lp', lp + 'WD', 'licks/min')}. Re-exposure: "
               f"{fam('lp', lp + 'RE', 'licks/min')}. [BH over the package's 32 Active vs Passive group tests = the "
               f"marks on the figure] Baseline q "
               f"{P('lp', lp + 'BL', 'q_bh', 'p')}, Equal Access q {P('lp', lp + 'EA', 'q_bh', 'p')}, Withdrawal q "
               f"{P('lp', lp + 'WD', 'q_bh', 'p')}, Re-exposure q {P('lp', lp + 'RE', 'q_bh', 'p')} (the package's sealed "
               f"rule RULES_v3.md: the mark is the BH q; a cohort panel shows this BH over the 32 tests re-computed inside that "
               f"cohort; every mark recomputed by check_A.py). [Within group, change "
               f"from own Baseline] Passive group (own PR): Equal Access {wit_s('lp', 'b_lpm_EA_Passive', 'Passive')}, "
               f"Re-exposure {wit_s('lp', 'b_lpm_RE_Passive', 'Passive')}; Active: Withdrawal "
               f"{wit_s('lp', 'b_lpm_WD_Active', 'Active')}, Equal Access {wit_s('lp', 'b_lpm_EA_Active', 'Active')}, "
               f"Re-exposure {wit_s('lp', 'b_lpm_RE_Active', 'Active')} - the shape of PR (slide 3): the "
               f"Passive group's licks/min fell below its own Baseline on morphine, the Active mice's in Withdrawal. "
               f"{star11('S3_drops780_EqualAccess_AvsP')} Re-exposure: Active "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_A', 'm')} vs Passive group "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_P', 'm')} drops; licks/min and drops cannot be separated "
               f"here (each drop needs licks). [n] yoke pairs 10 (Baseline, Equal Access) / 9 (from day 14). [Source] "
               f"{LP_SRC_EN}: tests a_lpm_*, b_lpm_*; figure = lpm_w of mouse_phase_values.csv, the grey yoke-pair lines = "
               f"the yoke pairs of family_values.csv (the drawn values reproduce every yoke-pair d). " + RULES_EN,
      notes_kr=f"[측정] licks/min = 처음 780 s 의 LD-PY lick (기록된 모든 lick, contact 는 안 씀) / 13분, phase 날들의 쥐별 평균 "
               f"(Baseline 3-5일); D1 이전 방법의 lick 측정 (audit H10). Yoked: Active 만 (6-10일 Passive 그룹의 lick 신호는 "
               f"lick 이 아님). [한 코호트, yoke pair] Baseline: {fam('lp', lp + 'BL', 'licks/min', 'kr')}. Equal Access: "
               f"{fam('lp', lp + 'EA', 'licks/min', 'kr')}. Withdrawal (natural reward): {fam('lp', lp + 'WD', 'licks/min', 'kr')}. "
               f"Re-exposure: {fam('lp', lp + 'RE', 'licks/min', 'kr')}. [패키지의 Active vs Passive 그룹 검정 32개 BH = 그림의 "
               f"표시] Baseline q {P('lp', lp + 'BL', 'q_bh', 'p')}, Equal Access q {P('lp', lp + 'EA', 'q_bh', 'p')}, Withdrawal q "
               f"{P('lp', lp + 'WD', 'q_bh', 'p')}, Re-exposure q {P('lp', lp + 'RE', 'q_bh', 'p')} (패키지의 봉인 규칙 "
               f"RULES_v3.md: 표시 = BH q; 코호트 칸은 그 코호트 안에서 다시 계산한 32개 검정에 BH; 표시는 모두 check_A.py 가 다시 계산). "
               f"[그룹 안, 자기 Baseline "
               f"대비] Passive 그룹 (own PR): Equal Access {wit_s('lp', 'b_lpm_EA_Passive', 'Passive', 'kr')}, Re-exposure "
               f"{wit_s('lp', 'b_lpm_RE_Passive', 'Passive', 'kr')}; Active: Withdrawal {wit_s('lp', 'b_lpm_WD_Active', 'Active', 'kr')}, "
               f"Equal Access {wit_s('lp', 'b_lpm_EA_Active', 'Active', 'kr')}, Re-exposure "
               f"{wit_s('lp', 'b_lpm_RE_Active', 'Active', 'kr')} - PR 의 모양과 일치 (3번 슬라이드): 모르핀 날에는 "
               f"Passive 그룹의, Withdrawal 에서는 Active 쥐의 licks/min 이 자기 Baseline 보다 낮음. "
               f"{star11('S3_drops780_EqualAccess_AvsP', 'kr')} Re-exposure: Active "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_A', 'm')} vs Passive 그룹 "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_P', 'm')} drop; 여기서 licks/min 과 drop 은 나눌 수 없음 "
               f"(drop 마다 lick 이 필요). [n] yoke pair 10 (Baseline, Equal Access) / 9 (14일부터). [출처] {LP_SRC_KR}: 검정 "
               f"a_lpm_*, b_lpm_*; 그림 = mouse_phase_values.csv 의 lpm_w, 회색 yoke pair 선 = family_values.csv 의 yoke pair "
               f"(그린 값이 yoke pair d 를 모두 재현). " + RULES_KR,
      claims=[("lp", lp + "EA", "p_head < 0.05 and p_strat < 0.05 and n_pos == n_families and q_bh < 0.05"),
              ("lp", lp + "RE", "p_head < 0.05 and p_strat < 0.05 and n_pos == n_families and q_bh < 0.05"),
              ("lp", lp + "WD", "p_head < 0.05 and p_strat < 0.05 and n_neg == n_families and q_bh < 0.05"),
              ("lp", lp + "BL", "p_head >= 0.05 and p_strat >= 0.05"),
              ("dir", "lp/" + lp + "EA", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("dir", "lp/" + lp + "RE", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("dir", "lp/" + lp + "WD", "n_neg_prev == n_fam_prev and n_neg_new == n_fam_new"),
              ("lp", "b_lpm_EA_Passive", "p_head < 0.05 and effect < 0"),
              ("lp", "b_lpm_RE_Passive", "p_head < 0.05 and effect < 0"),
              ("lp", "b_lpm_WD_Active", "p_head < 0.05 and effect < 0")])

# ================================================================================================ A4 drops
d = "S3_drops780"
slide(id="A4", topic="drops: matched only while yoked (★11)", figure="figs_A/A4_drops.png",
      title_en="Morphine intake was matched only during the yoked days",
      title_kr="모르핀 섭취는 yoked 날 (6-10일) 에만 맞춰졌다",
      # fix round 2 (12-10, readability nit): one multiplication sign in the deck (×1.74, as ×1.14 on slide 10)
      # fix round 4 (12-10, binding format: one message <= 125 characters): the two median ratios (×1.74, ×2.16) moved to
      # the notes [Group medians, drops]; the morphine phases from day 11 = Equal Access + Re-exposure (figure arrow)
      message_en="From day 11 the Active mouse of every yoke pair earned more morphine drops: later group gaps read as "
                 "choice history + dose.",
      message_kr="11일부터 모든 yoke pair 의 Active 쥐가 모르핀 drop 을 더 얻음\n→ 그 뒤의 그룹 차이는 선택 이력 + 양 (dose) 으로 "
                 "읽음.",
      highlight_en=f"Rule figure (legend 'Passive group'); Yoked = drops DELIVERED to the Passive group by replay, drawn "
                   f"for both groups (grey replay band, yoke-pair lines flat = identical). Amber bands on Equal Access and "
                   f"Re-exposure. Marks: Active vs Passive group per phase (yoke-pair exact sign-flip). Both cohorts "
                   f"together: label 'Yoked (replay): drops delivered identical in {P('beh', d + '_Yoked_AvsP', 'n_zero', 'i')} "
                   f"of {P('beh', d + '_Yoked_AvsP', 'n_families', 'i')} yoke pairs; on morphine Active earned more: Equal "
                   f"Access {P('beh', d + '_EqualAccess_AvsP', 'n_pos', 'i')} of {P('beh', d + '_EqualAccess_AvsP', 'n_families', 'i')}, "
                   f"Re-exposure {P('beh', d + '_Re-exposure_AvsP', 'n_pos', 'i')} of "
                   f"{P('beh', d + '_Re-exposure_AvsP', 'n_families', 'i')}', arrows to the Yoked column and into the Equal "
                   f"Access / Re-exposure gaps (Withdrawal is natural reward: there the Passive group earned more).",
      highlight_kr=f"규칙 그림 (범례 'Passive group'); Yoked = replay 로 Passive 그룹에 받은 (delivered) drop, 두 그룹 모두 그림 "
                   f"(회색 replay 띠, yoke pair 선이 평평 = 차이 0). Equal Access · Re-exposure 노란 띠. 표시: phase 마다 "
                   f"Active vs Passive 그룹 (yoke pair 정확 sign-flip). 두 코호트 함께: 라벨 'Yoked (replay): drops delivered "
                   f"identical in {P('beh', d + '_Yoked_AvsP', 'n_zero', 'i')} of {P('beh', d + '_Yoked_AvsP', 'n_families', 'i')} "
                   f"yoke pairs; on morphine Active earned more: Equal Access {P('beh', d + '_EqualAccess_AvsP', 'n_pos', 'i')} of "
                   f"{P('beh', d + '_EqualAccess_AvsP', 'n_families', 'i')}, Re-exposure {P('beh', d + '_Re-exposure_AvsP', 'n_pos', 'i')} "
                   f"of {P('beh', d + '_Re-exposure_AvsP', 'n_families', 'i')}', Yoked 칸과 Equal Access / Re-exposure 틈으로 "
                   f"화살표 (Withdrawal 은 natural reward: 거기서는 Passive 그룹이 더 얻음).",
      notes_en=f"[Measure] drops per session in the first 780 s (valve pulses): earned on own-PR days, delivered by "
               f"replay to the Passive group on days 6-10; each mouse's mean over the phase's days. [Yoked = DESCRIPTIVE "
               f"design check] {P('beh', d + '_Yoked_AvsP', 'n_zero', 'i')} of {P('beh', d + '_Yoked_AvsP', 'n_families', 'i')} "
               f"yoke pairs identical, mean yoke-pair difference {P('beh', d + '_Yoked_AvsP', 'effect', 'e')} drops (range "
               f"{P('beh', d + '_Yoked_AvsP', 'effect_min', 'e')} to {P('beh', d + '_Yoked_AvsP', 'effect_max', 'e')}); "
               f"whole sessions days 6-10 totals: medians {P('beh', 'S3_drops_whole_d6to10_total_AvsP', 'median_A', 'm')} vs "
               f"{P('beh', 'S3_drops_whole_d6to10_total_AvsP', 'median_P', 'm')} drops, mean yoke-pair difference "
               f"{P('beh', 'S3_drops_whole_d6to10_total_AvsP', 'effect', 'e')}. [One cohort, yoke-pair; EXPLORATORY] "
               f"Baseline (natural reward): {fam('beh', d + '_Baseline_AvsP', 'drops')}. Equal Access: "
               f"{fam('beh', d + '_EqualAccess_AvsP', 'drops')}. Withdrawal (natural reward): "
               f"{fam('beh', d + '_Withdrawal_AvsP', 'drops')}. Re-exposure: {fam('beh', d + '_Re-exposure_AvsP', 'drops')}. "
               f"[Group medians, drops] Equal Access Active {P('beh', d + '_EqualAccess_AvsP', 'median_A', 'm')} vs Passive "
               f"group {P('beh', d + '_EqualAccess_AvsP', 'median_P', 'm')}; Re-exposure Active "
               f"{P('beh', d + '_Re-exposure_AvsP', 'median_A', 'm')} vs {P('beh', d + '_Re-exposure_AvsP', 'median_P', 'm')} "
               f"(half-up rounding everywhere in this deck, so each value prints one way on every slide); the Active "
               f"median is ×{P('beh', d + '_EqualAccess_AvsP', 'ratio_median_A_over_P', 'f2')} (Equal Access) and "
               f"×{P('beh', d + '_Re-exposure_AvsP', 'ratio_median_A_over_P', 'f2')} (Re-exposure) the median of the "
               f"Passive group (own PR). {M01('en')} [★11 intake] "
               f"this slide is the intake check every later Equal Access / Re-exposure comparison refers to: {NOSUB_EN}. "
               f"[Source] behaviour/tests.csv S3_*; figure re-drawn from its mouse_values / family_values. " + RULES_EN,
      notes_kr=f"[측정] 처음 780 s 의 세션당 drop (valve pulse): 자기 PR 날은 얻음 (earned), 6-10일 Passive 그룹은 replay 로 "
               f"받음 (delivered); phase 날들의 쥐별 평균. [Yoked = 기술 (DESCRIPTIVE) 설계 점검] yoke pair "
               f"{P('beh', d + '_Yoked_AvsP', 'n_families', 'i')}개 중 {P('beh', d + '_Yoked_AvsP', 'n_zero', 'i')}개 차이 0, "
               f"yoke pair 차이 평균 {P('beh', d + '_Yoked_AvsP', 'effect', 'e')} drop (범위 "
               f"{P('beh', d + '_Yoked_AvsP', 'effect_min', 'e')} ~ {P('beh', d + '_Yoked_AvsP', 'effect_max', 'e')}); 6-10일 "
               f"세션 전체 합: 중앙값 {P('beh', 'S3_drops_whole_d6to10_total_AvsP', 'median_A', 'm')} vs "
               f"{P('beh', 'S3_drops_whole_d6to10_total_AvsP', 'median_P', 'm')} drop, yoke pair 차이 평균 "
               f"{P('beh', 'S3_drops_whole_d6to10_total_AvsP', 'effect', 'e')}. [한 코호트, yoke pair; 탐색] Baseline (natural "
               f"reward): {fam('beh', d + '_Baseline_AvsP', 'drop', 'kr')}. Equal Access: "
               f"{fam('beh', d + '_EqualAccess_AvsP', 'drop', 'kr')}. Withdrawal (natural reward): "
               f"{fam('beh', d + '_Withdrawal_AvsP', 'drop', 'kr')}. Re-exposure: {fam('beh', d + '_Re-exposure_AvsP', 'drop', 'kr')}. "
               f"[그룹 중앙값, drop] Equal Access Active {P('beh', d + '_EqualAccess_AvsP', 'median_A', 'm')} vs Passive 그룹 "
               f"{P('beh', d + '_EqualAccess_AvsP', 'median_P', 'm')}; Re-exposure Active "
               f"{P('beh', d + '_Re-exposure_AvsP', 'median_A', 'm')} vs {P('beh', d + '_Re-exposure_AvsP', 'median_P', 'm')} "
               f"(이 덱은 모두 half-up 반올림 → 한 값은 모든 슬라이드에서 한 가지로 찍힘); Active 중앙값은 Passive 그룹 (own PR) "
               f"중앙값의 {P('beh', d + '_EqualAccess_AvsP', 'ratio_median_A_over_P', 'f2')}배 (Equal Access), "
               f"{P('beh', d + '_Re-exposure_AvsP', 'ratio_median_A_over_P', 'f2')}배 (Re-exposure). {M01('kr')} [★11 섭취] 이 "
               f"슬라이드가 그 뒤 모든 Equal Access / Re-exposure 비교의 섭취 점검: {NOSUB_KR}. [출처] behaviour/tests.csv S3_*; "
               f"그림은 그 mouse_values / family_values 로 다시 그림. " + RULES_KR,
      claims=[("beh", d + "_Yoked_AvsP", "abs(effect) < 0.5 and n_zero >= n_families - 1 and p_signflip >= 0.05"),
              ("beh", d + "_EqualAccess_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_pos == n_families"),
              ("beh", d + "_Re-exposure_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_pos == n_families"),
              ("dir", "beh/" + d + "_EqualAccess_AvsP", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("dir", "beh/" + d + "_Re-exposure_AvsP", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("beh", d + "_Withdrawal_AvsP", "effect < 0 and n_neg == n_families")])

# ================================================================================================ A4iri interval between drops
# deck v3.1 (12-12): the user's 'iti' = "Interval between drops" (answer 12-12); COMBINED\DROP_INTERVAL_20261212 (RULES.md
# sealed 2026-12-12 08:38 before any result; EXPLORATORY; 11 tests: Active vs Passive group x 4 phases, BH over 4; change
# from own Baseline x 7, BH over 7; independent recompute by another agent: every value equal)
di = "a_iri_d11_"
dib = "b_iri_d11_"
DIR_ = "posthoc/20261201/COMBINED/DROP_INTERVAL_20261212/tables/"
DI_SRC_EN = ("COMBINED/DROP_INTERVAL_20261212 (RULES.md sealed 2026-12-12 before any result; EXPLORATORY; tables "
             "tests.csv, panel_tests.csv, mouse_phase_values.csv, family_values.csv, mouse_change_values.csv, "
             "session_values.csv; checks.csv R1-R7)")
DI_SRC_KR = ("COMBINED/DROP_INTERVAL_20261212 (RULES.md 를 2026-12-12 결과 전에 봉인; 탐색; 표 tests.csv, panel_tests.csv, "
             "mouse_phase_values.csv, family_values.csv, mouse_change_values.csv, session_values.csv; checks.csv R1-R7)")
_r5 = R(DIR_ + "check_R5_replay.csv", {}, "max_abs_diff_s", "m", agg="max")
_nses = R(DIR_ + "session_values.csv", {}, "day", "i", agg="count")
_nnan = R(DIR_ + "session_values.csv", {"n_int_780": [str(i) for i in range(10)]}, "day", "i", agg="count")  # < 10 intervals
_nck = R(DIR_ + "check_independent.csv", {}, "ok", "i", agg="count")
_nok = R(DIR_ + "check_independent.csv", {}, "ok", "i", agg="sum")
_s2min = R(DIR_ + "tests.csv", {"measure": "iri_780"}, "p_head", "p", agg="min")


def di_q(tid):
    return P("di", tid, "q_bh", "p")


slide(id="A4iri", topic="interval between drops by phase (user 12-12)", figure="figs_A/A4iri_interval_between_drops.png",
      title_en="Interval between drops (drops 1-11): longer on morphine than at own Baseline, in both groups",
      title_kr="drop 사이 간격 (drop 1-11): 모르핀 날에 두 그룹 모두 자기 Baseline 보다 길었다",
      message_en=f"In Re-exposure the Active mouse was shorter than its Passive group (own PR) in "
                 f"{P('di', di + 'RE', 'n_neg', 'i')} of {P('di', di + 'RE', 'n_families', 'i')} yoke pairs "
                 f"(choice history + dose).",
      message_kr=f"Re-exposure 에서는 yoke pair {P('di', di + 'RE', 'n_families', 'i')} 중 "
                 f"{P('di', di + 'RE', 'n_neg', 'i')}에서 Active 가 자기 Passive 그룹 (own PR)보다 짧았음 (선택 이력 + 양).",
      highlight_en=f"Rule figure as A3lpm (legend 'Passive group': the figure includes the yoked days), y = interval "
                   f"between drops, median of drops 1-11 (s). Amber band over Re-exposure; grey replay band "
                   f"on Yoked (Passive group not drawn). Black marks: Active vs Passive group per phase, yoke-pair exact "
                   f"sign-flip, BH over the 4 phases; coloured short brackets: the change from own Baseline the title names "
                   f"(Active Yoked, Equal Access, Re-exposure; Passive group Equal Access, Re-exposure), exact Wilcoxon "
                   f"signed-rank, BH over the 7 within-group tests (each panel re-computed inside its cohort). Both cohorts "
                   f"together: label 'Re-exposure: Active shorter than its Passive group in "
                   f"{P('di', di + 'RE', 'n_neg', 'i')} of {P('di', di + 'RE', 'n_families', 'i')} yoke pairs', an "
                   f"arrow from below into that gap.",
      highlight_kr=f"A3lpm 처럼 그린 규칙 그림 (범례 'Passive group': yoked 날이 들어 있음), y = drop 사이 간격, drop 1-11 의 "
                   f"중앙값 (s). Re-exposure 노란 띠; Yoked 회색 replay 띠 (Passive 그룹 안 그림). 검은 표시: phase "
                   f"마다 Active vs Passive 그룹, yoke pair 정확 sign-flip, 4 phase 에 BH; 그룹 색 짧은 괄호: 제목이 말하는 자기 "
                   f"Baseline 대비 변화 (Active Yoked, Equal Access, Re-exposure; Passive 그룹 Equal Access, Re-exposure), 정확 "
                   f"Wilcoxon signed-rank, 그룹 안 검정 7개에 BH (코호트 칸은 그 코호트 안에서 다시 계산). 두 코호트 함께: 라벨 "
                   f"'Re-exposure: Active shorter than its Passive group in {P('di', di + 'RE', 'n_neg', 'i')} of "
                   f"{P('di', di + 'RE', 'n_families', 'i')} yoke pairs', 아래에서 그 틈으로 화살표.",
      notes_en=f"[This slide] Interval between drops = the time from one drop to the next within one session (the user's "
               f"'iti', 12-12). On PR, drop k needs k licks, so later intervals are longer for every mouse; 'drops 1-11' = "
               f"the median of the first 10 intervals, where each next drop needs 2-11 licks for every mouse, day and "
               f"cohort (fixed by the PR rule; and before each of these intervals every mouse had earned 1-10 drops in that "
               f"session). First 780 s; each "
               f"mouse's mean over the phase's days (Baseline days 3-5). Yoked: Active only - the Passive group's drops "
               f"were delivered by replay at its partner's times, so its intervals follow the partner's (design check: the "
               f"replayed intervals differ from the source session's by at most {_r5} s). The lab dashboards call the "
               f"whole-session "
               f"median 'Reward median IRI (s)'. [Within group, change from own Baseline; BH over these 7 = the coloured "
               f"marks] Active: Yoked {wit('di', dib + 'YK_Active', 'Active', 's')}; Equal Access "
               f"{wit('di', dib + 'EA_Active', 'Active', 's')}; Withdrawal {wit('di', dib + 'WD_Active', 'Active', 's')}; "
               f"Re-exposure {wit('di', dib + 'RE_Active', 'Active', 's')}. Passive group (own PR): Equal Access "
               f"{wit('di', dib + 'EA_Passive', 'Passive', 's')}; Withdrawal {wit('di', dib + 'WD_Passive', 'Passive', 's')}; "
               f"Re-exposure {wit('di', dib + 'RE_Passive', 'Passive', 's')}. BH q: Active Yoked {di_q(dib + 'YK_Active')}, "
               f"Equal Access {di_q(dib + 'EA_Active')}, Withdrawal {di_q(dib + 'WD_Active')}, Re-exposure "
               f"{di_q(dib + 'RE_Active')}; Passive group Equal Access {di_q(dib + 'EA_Passive')}, Withdrawal "
               f"{di_q(dib + 'WD_Passive')}, Re-exposure {di_q(dib + 'RE_Passive')}. [Active vs Passive group, yoke pair; "
               f"BH over these 4 = the black marks] Baseline: {fam('di', di + 'BL', 's')}. Equal Access: "
               f"{fam('di', di + 'EA', 's')}. Withdrawal (natural reward): {fam('di', di + 'WD', 's')}. Re-exposure: "
               f"{fam('di', di + 'RE', 's')}. BH q: Baseline {di_q(di + 'BL')}, Equal Access {di_q(di + 'EA')}, Withdrawal "
               f"{di_q(di + 'WD')}, Re-exposure {di_q(di + 'RE')}. [Reading] In each phase the group that earned more drops "
               f"had the shorter interval (Re-exposure: Active; Withdrawal: the Passive group), in the direction of PR "
               f"(slide 3), already in the first 11 drops. The Withdrawal gap is mostly the new cohort (heterogeneity p in "
               f"its line) and weak in drops 1-6 (S1 below), so it is not on the slide. [Checks] S1 (drops 1-6; every "
               f"session has a value): Re-exposure "
               f"{fam_s('di', 'a_iri_d6_RE')}; Withdrawal {fam_s('di', 'a_iri_d6_WD')}; Active vs own Baseline Yoked "
               f"{wit_s('di', 'b_iri_d6_YK_Active', 'Active')}, Equal Access {wit_s('di', 'b_iri_d6_EA_Active', 'Active')}, "
               f"Withdrawal {wit_s('di', 'b_iri_d6_WD_Active', 'Active')}, Re-exposure "
               f"{wit_s('di', 'b_iri_d6_RE_Active', 'Active')}; Passive group Equal Access "
               f"{wit_s('di', 'b_iri_d6_EA_Passive', 'Passive')}, Re-exposure {wit_s('di', 'b_iri_d6_RE_Passive', 'Passive')}. "
               f"[Disagreement, both kept] Active mice in Re-exposure: no detectable change from own Baseline in drops "
               f"1-11 (q {di_q(dib + 'RE_Active')}) but longer in drops 1-6 (Wilcoxon p "
               f"{P('di', 'b_iri_d6_RE_Active', 'p_head', 'p')}) - their Re-exposure change depends on the window; the "
               f"Re-exposure gap (Active shorter) is there in both windows (drops 1-6: "
               f"{P('di', 'a_iri_d6_RE', 'n_neg', 'i')} of {P('di', 'a_iri_d6_RE', 'n_families', 'i')} yoke pairs, "
               f"sign-flip p {P('di', 'a_iri_d6_RE', 'p_head', 'p')}). "
               f"S2 (all intervals in 780 s = the dashboard measure, which mixes in the drop count: a mouse with more drops "
               f"reaches the longer late intervals): no detectable difference or change in any of the 11 tests (smallest p "
               f"{_s2min}). {_nnan} of {_nses} PR sessions had fewer than 11 drops (no value); every mouse still had a value "
               f"in every phase. Independent recompute (another agent, its own code): {_nok} of {_nck} values agree. "
               f"{star11('S3_drops780_Re-exposure_AvsP')} {star11('S3_drops780_Withdrawal_AvsP')} [n] yoke pairs 10 "
               f"(Baseline, Equal Access) / 9 (from day 14). [Source] {DI_SRC_EN}: tests a_iri_d11_*, b_iri_d11_* (S1 and "
               f"S2: the rows of the other two measures, column measure); figure = iri_d11 of mouse_phase_values.csv, the "
               f"grey yoke-pair lines = the "
               f"yoke pairs of family_values.csv (the drawn values reproduce every yoke-pair d). " + RULES_EN,
      notes_kr=f"[이 슬라이드] drop 사이 간격 = 한 세션 안에서 한 drop 에서 다음 drop 까지의 시간 (사용자의 'iti', 12-12). PR "
               f"에서는 drop k 에 lick k 번이 필요해서 뒤 간격은 모든 쥐에서 길어짐; 'drop 1-11' = 처음 10 간격의 중앙값, 그 "
               f"간격마다 다음 drop 에 lick 2-11 번 - 모든 쥐 · 날 · 코호트에 PR 규칙으로 정해진 일 (각 간격 전에 모든 쥐가 그 "
               f"세션에서 drop 1-10 개를 얻었음). 처음 780 s; phase 날들의 쥐별 평균 (Baseline 3-5일). Yoked: Active 만 - "
               f"Passive 그룹의 drop 은 짝의 시각에 replay 로 받아 간격이 짝의 간격을 따름 (설계 확인: replay 간격과 원래 "
               f"세션 간격의 차이 {_r5} s 이하). 실험실 "
               f"dashboard 는 세션 전체 중앙값을 'Reward median IRI (s)' 라고 부름. [그룹 안, 자기 Baseline 대비; 이 7개에 BH = "
               f"그룹 색 표시] Active: Yoked {wit('di', dib + 'YK_Active', 'Active', 's', 'kr')}; Equal Access "
               f"{wit('di', dib + 'EA_Active', 'Active', 's', 'kr')}; Withdrawal {wit('di', dib + 'WD_Active', 'Active', 's', 'kr')}; "
               f"Re-exposure {wit('di', dib + 'RE_Active', 'Active', 's', 'kr')}. Passive 그룹 (own PR): Equal Access "
               f"{wit('di', dib + 'EA_Passive', 'Passive', 's', 'kr')}; Withdrawal "
               f"{wit('di', dib + 'WD_Passive', 'Passive', 's', 'kr')}; Re-exposure "
               f"{wit('di', dib + 'RE_Passive', 'Passive', 's', 'kr')}. BH q: Active Yoked {di_q(dib + 'YK_Active')}, Equal "
               f"Access {di_q(dib + 'EA_Active')}, Withdrawal {di_q(dib + 'WD_Active')}, Re-exposure {di_q(dib + 'RE_Active')}; "
               f"Passive 그룹 Equal Access {di_q(dib + 'EA_Passive')}, Withdrawal {di_q(dib + 'WD_Passive')}, Re-exposure "
               f"{di_q(dib + 'RE_Passive')}. [Active vs Passive 그룹, yoke pair; 이 4개에 BH = 검은 표시] Baseline: "
               f"{fam('di', di + 'BL', 's', 'kr')}. Equal Access: {fam('di', di + 'EA', 's', 'kr')}. Withdrawal (natural "
               f"reward): {fam('di', di + 'WD', 's', 'kr')}. Re-exposure: {fam('di', di + 'RE', 's', 'kr')}. BH q: Baseline "
               f"{di_q(di + 'BL')}, Equal Access {di_q(di + 'EA')}, Withdrawal {di_q(di + 'WD')}, Re-exposure "
               f"{di_q(di + 'RE')}. [읽기] phase 마다 drop 을 더 얻은 그룹의 간격이 짧았음 (Re-exposure: Active; Withdrawal: "
               f"Passive 그룹) - PR 의 방향대로 (3번 슬라이드), 처음 drop 11개에서 이미. Withdrawal 의 차이는 주로 새 코호트 "
               f"(그 줄의 이질성 p) 이고 drop 1-6 에서는 약해서 (아래 S1) 슬라이드에 넣지 않음. [확인] S1 (drop 1-6; 모든 세션에 값이 "
               f"있음): Re-exposure {fam_s('di', 'a_iri_d6_RE', 'kr')}; "
               f"Withdrawal {fam_s('di', 'a_iri_d6_WD', 'kr')}; Active 자기 Baseline 대비 Yoked "
               f"{wit_s('di', 'b_iri_d6_YK_Active', 'Active', 'kr')}, Equal Access "
               f"{wit_s('di', 'b_iri_d6_EA_Active', 'Active', 'kr')}, Withdrawal "
               f"{wit_s('di', 'b_iri_d6_WD_Active', 'Active', 'kr')}, Re-exposure "
               f"{wit_s('di', 'b_iri_d6_RE_Active', 'Active', 'kr')}; Passive 그룹 Equal Access "
               f"{wit_s('di', 'b_iri_d6_EA_Passive', 'Passive', 'kr')}, Re-exposure "
               f"{wit_s('di', 'b_iri_d6_RE_Passive', 'Passive', 'kr')}. [다른 결과, 둘 다 적음] Re-exposure 의 Active 쥐: "
               f"drop 1-11 에서는 자기 Baseline 과 차이 안 보임 (q {di_q(dib + 'RE_Active')}) 이지만 drop 1-6 에서는 길었음 "
               f"(Wilcoxon p {P('di', 'b_iri_d6_RE_Active', 'p_head', 'p')}) - Re-exposure 변화는 창에 따라 달라짐; "
               f"Re-exposure 의 그룹 차이 (Active 가 짧음) 는 두 창 모두에 있음 (drop 1-6: yoke pair "
               f"{P('di', 'a_iri_d6_RE', 'n_families', 'i')}개 중 {P('di', 'a_iri_d6_RE', 'n_neg', 'i')}개, sign-flip p "
               f"{P('di', 'a_iri_d6_RE', 'p_head', 'p')}). S2 (780 s 의 모든 간격 = dashboard 측정, drop 수가 "
               f"섞임: drop 을 더 얻은 쥐가 뒤의 긴 간격까지 감): 11 검정 모두 차이 안 보임 (가장 작은 p {_s2min}). PR 세션 "
               f"{_nses} 개 중 {_nnan} 개는 drop 이 11개보다 적어 값 없음; 그래도 모든 쥐가 모든 phase 에 값이 있음. 독립 재계산 "
               f"(다른 에이전트, 자기 코드): {_nck} 개 중 {_nok} 개 일치. {star11('S3_drops780_Re-exposure_AvsP', 'kr')} "
               f"{star11('S3_drops780_Withdrawal_AvsP', 'kr')} [n] yoke pair 10 (Baseline, Equal Access) / 9 (14일부터). "
               f"[출처] {DI_SRC_KR}: 검정 a_iri_d11_*, b_iri_d11_* (S1 · S2: 나머지 두 측정의 줄, measure 열); 그림 = "
               f"mouse_phase_values.csv 의 iri_d11, 회색 yoke pair 선 = family_values.csv 의 yoke pair (그린 값이 yoke pair d 를 "
               f"모두 재현). " + RULES_KR,
      claims=[("di", dib + "YK_Active", "q_bh < 0.05 and effect > 0"),
              ("di", dib + "EA_Active", "q_bh < 0.05 and effect > 0"),
              ("di", dib + "EA_Passive", "q_bh < 0.05 and effect > 0"),
              ("di", dib + "RE_Passive", "q_bh < 0.05 and effect > 0"),
              ("di", dib + "RE_Active", "q_bh >= 0.05 and p_head >= 0.05"),
              ("di", dib + "WD_Active", "q_bh >= 0.05"),
              ("di", dib + "WD_Passive", "q_bh >= 0.05"),
              ("di", di + "RE", "q_bh < 0.05 and effect < 0"),
              ("di", di + "WD", "q_bh < 0.05 and effect > 0 and p_het < 0.05 and effect_new > effect_prev"),
              ("di", di + "BL", "q_bh >= 0.05"),
              ("di", di + "EA", "q_bh >= 0.05"),
              ("beh", "S3_drops780_Re-exposure_AvsP", "effect > 0 and p_signflip < 0.05"),
              ("beh", "S3_drops780_Withdrawal_AvsP", "effect < 0 and p_signflip < 0.05"),
              ("di", "a_iri_d6_RE", "p_head < 0.05 and effect < 0"),
              ("di", "b_iri_d6_RE_Active", "p_head < 0.05 and effect > 0"),
              ("di", "a_iri_d6_WD", "p_head >= 0.05")])

# ================================================================================================ A5 day 11
slide(id="A5",topic="day 11: Active out-earn from the first 5 minutes", figure="figs_A/A5_day11_first5min.png",
      # fix round 3 (12-10): from day 11 the partner is no longer yoked (user rule: yoked = days 6-10 only)
      title_en="Day 11: from the first 5 minutes, Active mice earned more drops than their Passive-group (own PR) partners",
      # the KR title breaks before '자기' (make_pi_final_v3.py bad_break refuses a line ending on '자기')
      title_kr="11일: Active 쥐는 처음 5분부터\n자기 Passive 그룹 (own PR) 짝보다 drop 을 더 얻었다",
      message_en=f"Right after the matched yoked days every yoke pair split within 0-5 min (+"
                 f"{P('beh', 'S4_drops0to5min_d11_AvsP', 'effect', 'f2')} drops), in both cohorts.",
      message_kr=f"맞춰진 yoked 날 바로 다음, 0-5분 안에 모든 yoke pair 가 갈림 (+"
                 f"{P('beh', 'S4_drops0to5min_d11_AvsP', 'effect', 'f2')} drop), 두 코호트 모두.",
      highlight_en=f"Rule figure, columns = the day-11 blocks 0-5, 5-10, 10-13 min (legend 'Passive group (own PR)': "
                   f"day 11 only). Amber band on 0-5 min. Marks: Active vs Passive group per block (yoke-pair exact "
                   f"sign-flip). Both cohorts together: label 'Active earned more drops in the first 5 min: "
                   f"{P('beh', 'S4_drops0to5min_d11_AvsP', 'n_pos', 'i')} of {P('beh', 'S4_drops0to5min_d11_AvsP', 'n_families', 'i')} "
                   f"yoke pairs', arrow from below into the 0-5 min gap.",
      highlight_kr=f"규칙 그림, 칸 = 11일 블록 0-5, 5-10, 10-13분 (범례 'Passive group (own PR)': 11일만). 0-5분 노란 띠. 표시: "
                   f"블록마다 Active vs Passive 그룹 (yoke pair 정확 sign-flip). 두 코호트 함께: 라벨 'Active earned more drops "
                   f"in the first 5 min: {P('beh', 'S4_drops0to5min_d11_AvsP', 'n_pos', 'i')} of "
                   f"{P('beh', 'S4_drops0to5min_d11_AvsP', 'n_families', 'i')} yoke pairs', 아래에서 0-5분 틈으로 화살표.",
      notes_en=f"[Measure] drops earned per block on day 11, blocks 0-5 / 5-10 / 10-13 min in both cohort panels "
               f"(D07 within-session tables give 0-5 and 5-10 min "
               f"and the previous cohort's 10-13 min; the new cohort's 10-13 min = its drops in the first 780 s "
               f"(COMBINED/P07 combined_mouse_day.csv) minus its two 5-min blocks, an identity checked "
               f"exactly on every previous-cohort mouse in figs_A.py); the last block is 3 min long, so it "
               f"holds fewer drops; day 11 = the first day both groups self-administer morphine (Passive "
               f"group (own PR)). [One cohort, yoke-pair] drops 0-5 min: "
               f"{fam('beh', 'S4_drops0to5min_d11_AvsP', 'drops')}. Drops 0-780 s: "
               f"{fam('beh', 'S4_drops780_d11_AvsP', 'drops')}. PR whole session: {fam('beh', 'S4_PRwhole_d11_AvsP', 'PR')}. "
               f"PR first 780 s: {fam_s('beh', 'S4_PR780_d11_AvsP')}. [Within group, day 11 vs own day 5 (last own-PR day "
               f"of the Passive group), whole-session PR] {wit('beh', 'S4_PRwhole_d11_vs_d5_Passive', 'Passive', 'PR')}; "
               f"{wit('beh', 'S4_PRwhole_d11_vs_d5_Active', 'Active', 'PR')}. Against Baseline days 3-5: "
               f"{wit_s('beh', 'S4_PRwhole_d11_vs_BL_Passive', 'Passive')}; {wit_s('beh', 'S4_PRwhole_d11_vs_BL_Active', 'Active')}. "
               f"[Group medians] drops 0-5 min Active {P('beh', 'S4_drops0to5min_d11_AvsP', 'median_A', 'm')} vs Passive "
               f"group {P('beh', 'S4_drops0to5min_d11_AvsP', 'median_P', 'm')}; PR whole session "
               f"{P('beh', 'S4_PRwhole_d11_AvsP', 'median_A', 'm')} vs {P('beh', 'S4_PRwhole_d11_AvsP', 'median_P', 'm')}. "
               f"[Blocks 5-10 and 10-13 min (figure marks)] 5-10 min: {fam_s('A', 'A5_drops5to10_d11_AvsP')}; 10-13 min: "
               f"{fam_s('A', 'A5_drops10to13_d11_AvsP')} (tests_A.csv, compute_A.py). "
               f"{M03('en')} {M02('en')} Day 11 of the previous cohort: the Passive group's last reward came earlier "
               f"(means {R(D07T, {'measure': 'last reward (min)', 'value': 'day 11'}, 'mean_P', 'm')} vs Active "
               f"{R(D07T, {'measure': 'last reward (min)', 'value': 'day 11'}, 'mean_A', 'm')} min, exact Mann-Whitney p "
               f"{R(D07T, {'measure': 'last reward (min)', 'value': 'day 11'}, 'p_MWU_exact', 'p')}; PREV_new_methods/D07 "
               f"d07_day11_tests.csv). [★11 intake] these day-11 drops ARE the intake difference; it starts in the first 5 "
               f"min, so {READ11_EN}. [Source] behaviour/tests.csv S4_*; FXD/D07 + PREV_new_methods/D07 "
               f"d07_day11_within_session.csv. " + RULES_EN,
      notes_kr=f"[측정] 11일 블록별 얻은 drop, 두 코호트 칸 모두 0-5 / 5-10 / 10-13분 ("
               f"D07 세션 안 표가 0-5, 5-10분과 이전 코호트 10-13분을 줌; 새 코호트 10-13분 = 처음 780 s drop "
               f"(COMBINED/P07 combined_mouse_day.csv) − 두 5분 블록, 이 식이 이전 코호트 모든 쥐에서 정확히 "
               f"맞는지 figs_A.py 에서 assert); 마지막 블록은 3분이라 drop이 더 적음; 11일 = "
               f"두 그룹이 처음으로 스스로 모르핀을 얻는 날 (Passive 그룹 (own PR)). [한 코호트, yoke pair] 0-5분 drop: "
               f"{fam('beh', 'S4_drops0to5min_d11_AvsP', 'drop', 'kr')}. 0-780 s drop: "
               f"{fam('beh', 'S4_drops780_d11_AvsP', 'drop', 'kr')}. 세션 전체 PR: {fam('beh', 'S4_PRwhole_d11_AvsP', 'PR', 'kr')}. "
               f"처음 780 s PR: {fam_s('beh', 'S4_PR780_d11_AvsP', 'kr')}. [그룹 안, 11일 vs 자기 5일 (Passive 그룹의 마지막 자기 "
               f"PR 날), 세션 전체 PR] {wit('beh', 'S4_PRwhole_d11_vs_d5_Passive', 'Passive', 'PR', 'kr')}; "
               f"{wit('beh', 'S4_PRwhole_d11_vs_d5_Active', 'Active', 'PR', 'kr')}. Baseline 3-5일 대비: "
               f"{wit_s('beh', 'S4_PRwhole_d11_vs_BL_Passive', 'Passive', 'kr')}; "
               f"{wit_s('beh', 'S4_PRwhole_d11_vs_BL_Active', 'Active', 'kr')}. [그룹 중앙값] 0-5분 drop Active "
               f"{P('beh', 'S4_drops0to5min_d11_AvsP', 'median_A', 'm')} vs Passive 그룹 "
               f"{P('beh', 'S4_drops0to5min_d11_AvsP', 'median_P', 'm')}; 세션 전체 PR "
               f"{P('beh', 'S4_PRwhole_d11_AvsP', 'median_A', 'm')} vs {P('beh', 'S4_PRwhole_d11_AvsP', 'median_P', 'm')}. "
               f"[블록 5-10분 · 10-13분 (그림 표시)] 5-10분: {fam_s('A', 'A5_drops5to10_d11_AvsP', 'kr')}; 10-13분: "
               f"{fam_s('A', 'A5_drops10to13_d11_AvsP', 'kr')} (tests_A.csv, compute_A.py). "
               f"{M03('kr')} {M02('kr')} 이전 코호트 11일: Passive 그룹의 마지막 보상이 더 일찍 옴 (평균 "
               f"{R(D07T, {'measure': 'last reward (min)', 'value': 'day 11'}, 'mean_P', 'm')} vs Active "
               f"{R(D07T, {'measure': 'last reward (min)', 'value': 'day 11'}, 'mean_A', 'm')} 분, 정확 Mann-Whitney p "
               f"{R(D07T, {'measure': 'last reward (min)', 'value': 'day 11'}, 'p_MWU_exact', 'p')}; PREV_new_methods/D07 "
               f"d07_day11_tests.csv). [★11 섭취] 이 11일 drop 이 바로 섭취 차이; 처음 5분에 시작됨 → {READ11_KR}. [출처] "
               f"behaviour/tests.csv S4_*; FXD/D07 + PREV_new_methods/D07 d07_day11_within_session.csv. " + RULES_KR,
      claims=[("beh", "S4_drops0to5min_d11_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_pos == n_families and effect > 0"),
              ("dir", "beh/S4_drops0to5min_d11_AvsP", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("beh", "S4_drops0to5min_d11_AvsP", "p_het >= 0.05")])


# ================================================================================================ A6-A9 transitions
def tline(T, d, lang, kind="between"):
    tid = f"p_lick|{T}|{d}|{kind}"
    if kind == "between":
        return f"day {d}: {fam('bsg', tid, '', lang)}" if lang == "en" else f"{d}일: {fam('bsg', tid, '', lang)}"
    g = kind.split("_")[1]
    return (f"day {d}: {wit('bsg', tid, g, '', lang)}" if lang == "en" else f"{d}일: {wit('bsg', tid, g, '', lang)}")


def other_meas(T, days, lang, kind="between"):
    out = []
    for m, u_en, u_kr in (("PR_RL_780", "PR", "PR"), ("lpm_780", "licks/min", "licks/min")):
        for d in days:
            tid = f"{m}|{T}|{d}|{kind}"
            if kind == "between":
                s = fam_s("bsg", tid, lang)
            else:
                s = wit_s("bsg", tid, kind.split("_")[1], lang)
            out.append((f"{u_en} day {d}: " if lang == "en" else f"{u_kr} {d}일: ") + s)
    return "; ".join(out)


PL_EN = ("[Measure] p(lick) = share of the first 30 x 30-s bins (0-900 s) with >= 1 lick, own-PR sessions lasting >= "
         "840 s (the user's pre-registered m18 rule; = PI summary slide 5). Change = later day − pre day per mouse; "
         "yoke-pair d = Active change − mean change of its Passive-group partner(s).")
PL_KR = ("[측정] p(lick) = 처음 30 x 30-s bin (0-900 s) 중 lick 이 1개 이상인 bin 의 비율, 840 s 이상 이어진 자기 PR 세션 "
         "(사용자의 사전 등록 m18 규칙; = PI summary 5번). 변화 = 쥐마다 뒤 날 − 앞 날; yoke pair d = Active 변화 − 그 yoke pair "
         "Passive 그룹 쥐 변화 평균.")
SRC_T_EN = ("[Source] COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/tests.csv (sign-flip tie tolerance "
            "1e-7), its mouse_day_values.csv / family_values.csv (p(lick) = NEXT_LEVEL_20261207/"
            "TRANSITIONS_PLICK_20261209 plick_mouse_day.csv, checked to match there). Figure: p(lick) of every mouse on "
            "the days drawn, from that mouse_day_values.csv (on the yoked days 6-10 the Passive group is not drawn); the "
            "grey yoke-pair lines = the yoke pairs of family_values.csv (the drawn changes from the reference day "
            "reproduce every yoke-pair d).")
SRC_T_KR = ("[출처] COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/tests.csv (sign-flip 동점 허용오차 "
            "1e-7), 그 mouse_day_values.csv / family_values.csv (p(lick) = NEXT_LEVEL_20261207/"
            "TRANSITIONS_PLICK_20261209 plick_mouse_day.csv, 거기서 일치 확인). 그림: 그 mouse_day_values.csv 의 쥐마다 "
            "그린 날의 p(lick) (yoked 6-10일에는 Passive 그룹을 그리지 않음); 회색 yoke pair 선 = family_values.csv 의 "
            "yoke pair (그린 기준일 대비 변화가 yoke pair d 를 모두 재현).")
# v3 (THE UNIFORM FIGURE RULE, A7 only for now): the same sources, the figure sentence describes the new panels
SRC_T7_EN = ("[Source] COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/tests.csv (sign-flip tie "
             "tolerance 1e-7), its mouse_day_values.csv / family_values.csv (p(lick) = "
             "NEXT_LEVEL_20261207/TRANSITIONS_PLICK_20261209 plick_mouse_day.csv, checked to match there). Figure: "
             "p(lick) of every mouse on days 5, 10, 11, 12, 13 from that mouse_day_values.csv (day 10 = a replay day: "
             "the Passive group is not drawn); the grey yoke-pair lines = the yoke pairs of family_values.csv (the drawn "
             "changes from the reference days reproduce every yoke-pair d).")
SRC_T7_KR = ("[출처] COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/tests.csv (sign-flip 동점 허용오차 "
             "1e-7), 그 mouse_day_values.csv / family_values.csv (p(lick) = NEXT_LEVEL_20261207/"
             "TRANSITIONS_PLICK_20261209 plick_mouse_day.csv, 거기서 일치 확인). 그림: 그 mouse_day_values.csv 의 쥐마다 "
             "5, 10, 11, 12, 13일 p(lick) (10일 = replay 날: Passive 그룹은 그리지 않음); 회색 yoke pair 선 = "
             "family_values.csv 의 yoke pair (그린 기준일 대비 변화가 yoke pair d 를 모두 재현).")

# ------------------------------------------------------------------------------------------------ minute slides (deck v3)
MINP = PH / "COMBINED" / "TRANSITION_MINUTES_20261210"
_ms = re.search(r"sealed_at: (\d{4}-\d\d-\d\d)T(\d\d:\d\d:\d\d)", (MINP / "RULES.sha256").read_text(encoding="utf-8"))
assert _ms, "TRANSITION_MINUTES RULES.sha256 seal record"
MIN_SEAL = f"{_ms.group(1)} {_ms.group(2)}"        # read from the seal record (check_A.py verifies it and the sha256)
MIN_REF = {"T2": ("Active day 10, Passive group (own PR) its own day 5 (user rule 11-20)",
                  "Active 는 10일, Passive 그룹 (own PR) 은 자기 5일 (사용자 규칙 11-20)"),
           "T3": ("both groups day 13", "두 그룹 모두 13일"), "T4": ("both groups day 16", "두 그룹 모두 16일"),
           "PL": ("both groups day 12", "두 그룹 모두 12일")}


def fam_min(tid, unit, lang="en"):
    """a yoke-pair window test of the minute package (its own per-cohort counts; no cohort_directions row)"""
    u = f" {unit}" if unit else ""
    q = lambda f, c: P("min", tid, f, c)  # noqa: E731
    if lang == "en":
        return (f"A − P {q('effect', 'e')}{u} (95 % CI {q('ci_lo', 'f2')} to {q('ci_hi', 'f2')}), {q('n_pos', 'i')} of "
                f"{q('n_families', 'i')} yoke pairs A > P (previous {q('n_pos_prev', 'i')} of {q('n_fam_prev', 'i')}, new "
                f"{q('n_pos_new', 'i')} of {q('n_fam_new', 'i')}); sign-flip p {q('p_signflip', 'pf')}; paired "
                f"t({q('df', 'i')}) = {q('t', 'f2')}, p {q('p_t', 'p')}; stratified p {q('p_strat', 'p')}; heterogeneity p "
                f"{q('p_het', 'p')} (previous {q('effect_prev', 'e')}, new {q('effect_new', 'e')})")
    return (f"A − P {q('effect', 'e')}{u} (95 % CI {q('ci_lo', 'f2')} ~ {q('ci_hi', 'f2')}), yoke pair "
            f"{q('n_families', 'i')}개 중 {q('n_pos', 'i')}개 A > P (이전 {q('n_fam_prev', 'i')}개 중 {q('n_pos_prev', 'i')}, "
            f"새 {q('n_fam_new', 'i')}개 중 {q('n_pos_new', 'i')}); sign-flip p {q('p_signflip', 'pfk')}; paired "
            f"t({q('df', 'i')}) = {q('t', 'f2')}, p {q('p_t', 'p')}; 층화 p {q('p_strat', 'p')}; 이질성 p {q('p_het', 'p')} "
            f"(이전 {q('effect_prev', 'e')}, 새 {q('effect_new', 'e')})")


def per_minute(tid):
    """d (sign-flip p, BH q over the 13 minutes) of every minute, Active vs Passive group (descriptive)"""
    out = []
    for mi in range(1, 14):
        t = f"{tid}_m{mi:02d}_AvsP"
        out.append(f"m{mi} {P('min', t, 'effect', 'e')} (p {P('min', t, 'p_signflip', 'p')}, q "
                   f"{P('min', t, 'q_bh_signflip', 'p')})")
    return "; ".join(out)


def peak_line(tid, lang="en"):
    q = lambda f, c: P("mpk", tid, f, c)  # noqa: E731
    if lang == "en":
        return (f"minute {q('peak_minute', 'i')}, d {q('peak_effect', 'e')} licks/min, {q('peak_n_pos', 'i')} of "
                f"{q('n_families', 'i')} yoke pairs A > P, {q('peak_n_neg', 'i')} A < P, sign-flip p "
                f"{q('peak_p_signflip', 'p')}, BH q {q('peak_q_bh', 'p')}")
    return (f"{q('peak_minute', 'i')}분, d {q('peak_effect', 'e')} licks/min, yoke pair {q('n_families', 'i')}개 중 "
            f"{q('peak_n_pos', 'i')}개 A > P, {q('peak_n_neg', 'i')}개 A < P, sign-flip p {q('peak_p_signflip', 'p')}, BH q "
            f"{q('peak_q_bh', 'p')}")


def min_notes(tid, lang="en", within=False):
    """the speaker notes of a minute-by-minute slide (TRANSITION_MINUTES_20261210; every number a placeholder); within
    (fix 1, 12-11) = the figure also marks the change inside each group (A7m, A9m)"""
    ref = MIN_REF[tid][0 if lang == "en" else 1]
    wen = (" Red / blue brackets = the change inside the Active mice / the Passive group in each window (exact Wilcoxon "
           "signed-rank of the window means, the within-group numbers above)." if within else "")
    wkr = (" 빨강 / 파랑 괄호 = 창마다 Active 쥐 / Passive 그룹 안의 변화 (창 평균의 정확 Wilcoxon signed-rank, 위의 그룹 안 "
           "숫자)." if within else "")
    if lang == "en":
        return (f"[Question] the user (2026-12-10): at a transition, does the change differ between the Active mice and "
                f"the Passive group minute by minute, e.g. is the gap largest in the first 2 min? [Measure] "
                f"COMBINED/TRANSITION_MINUTES_20261210 (RULES.md sealed {MIN_SEAL}, before any result; EXPLORATORY): "
                f"licks (LD-PY, def_py; contacts never) in 1-min bins, minutes 1-13 (0-780 s; a lick at -1 to 0 s counts in "
                f"minute 1), own-PR sessions; per mouse and minute the change in licks/min = transition day − the day "
                f"before ({ref}). Figure: thin line = one mouse, thick line = group mean, band = 95 % t-interval (drawn cut "
                f"at the y axis where a 4-mouse interval runs beyond it). [Windows, Active vs Passive group] yoke-pair "
                f"exact sign-flip on each mouse's mean change: minutes 1-2 {fam_min(tid + '_E2_AvsP', 'licks/min')}; minutes "
                f"3-13 {fam_min(tid + '_RS_AvsP', 'licks/min')}; first 2 min minus minutes 3-13 "
                f"{fam_min(tid + '_F_AvsP', 'licks/min')}. [Within group] minutes 1-2: "
                f"{wit_s('min', tid + '_E2_Active', 'Active')}; {wit_s('min', tid + '_E2_Passive', 'Passive')}; minutes 3-13: "
                f"{wit_s('min', tid + '_RS_Active', 'Active')}; {wit_s('min', tid + '_RS_Passive', 'Passive')}. [Largest "
                f"gap] the minute with the largest |mean yoke-pair d|: {peak_line(tid)}. [Per minute (BH over 13 minutes)] "
                f"descriptive, d licks/min (sign-flip p, BH q): {per_minute(tid)}. [Figure marks] the two windows in every "
                f"panel; in a cohort panel the window test inside that cohort (descriptive; the new cohort alone has 4 "
                f"yoke pairs: smallest possible p 2/2^4).{wen}")
    return (f"[질문] 사용자 (2026-12-10): 전환에서 Active 쥐와 Passive 그룹의 변화가 분 단위로 다른가, 예를 들어 차이가 처음 2분에 "
            f"가장 큰가? [측정] COMBINED/TRANSITION_MINUTES_20261210 (RULES.md 봉인 {MIN_SEAL}, 결과 전; 탐색): lick (LD-PY, "
            f"def_py; contact 는 안 씀) 을 1분 bin 으로, 1-13분 (0-780 s; -1 ~ 0 s lick 은 1분에), 자기 PR 세션; 쥐 · 분마다 "
            f"licks/min 변화 = 전환일 − 전날 ({ref}). 그림: 가는 선 = 쥐 하나, 굵은 선 = 그룹 평균, 띠 = 95 % t 구간 (쥐 4마리 "
            f"구간이 y 축 밖으로 나가는 곳은 축에서 자름). [창, Active vs Passive 그룹] 쥐마다 평균 변화의 yoke pair 정확 "
            f"sign-flip: 1-2분 {fam_min(tid + '_E2_AvsP', 'licks/min', 'kr')}; 3-13분 {fam_min(tid + '_RS_AvsP', 'licks/min', 'kr')}; "
            f"처음 2분 − 3-13분 {fam_min(tid + '_F_AvsP', 'licks/min', 'kr')}. [그룹 안] 1-2분: "
            f"{wit_s('min', tid + '_E2_Active', 'Active', 'kr')}; {wit_s('min', tid + '_E2_Passive', 'Passive', 'kr')}; 3-13분: "
            f"{wit_s('min', tid + '_RS_Active', 'Active', 'kr')}; {wit_s('min', tid + '_RS_Passive', 'Passive', 'kr')}. [가장 큰 "
            f"차이] 평균 yoke pair d 의 절댓값이 가장 큰 분: {peak_line(tid, 'kr')}. [분마다 (13분 BH)] 기술, d licks/min "
            f"(sign-flip p, BH q): {per_minute(tid)}. [그림 표시] 모든 칸에 두 창; 코호트 칸은 그 코호트 안의 창 검정 (기술; "
            f"새 코호트만은 yoke pair 4개: 가장 작은 p 2/2^4).{wkr}")


MIN_SRC_EN = ("[Source, minute view] COMBINED/TRANSITION_MINUTES_20261210/tables (minute_values.csv, "
              "group_minute_summary.csv, tests.csv, peaks.csv); the drawn group means and intervals = "
              "group_minute_summary.csv (asserted in figs_A.py); the package's independent recompute (check_independent.py) "
              "matched; check_A.py recomputes every number of this slide from the lick table.")
MIN_SRC_KR = ("[출처, 분 단위 그림] COMBINED/TRANSITION_MINUTES_20261210/tables (minute_values.csv, group_minute_summary.csv, "
              "tests.csv, peaks.csv); 그린 그룹 평균과 구간 = group_minute_summary.csv (figs_A.py 에서 assert); 패키지의 독립 "
              "재계산 (check_independent.py) 일치; check_A.py 가 이 슬라이드의 모든 숫자를 lick 표에서 다시 계산.")


t1 = "p_lick|T1|"
slide(id="A6", topic="transition T1: day 5 | 6-8", figure="figs_A/A6_T1_day5_to_6-8.png",
      title_en="Day 5 → 6: on the first yoked morphine day, Active p(lick) rose",
      title_kr="5일 → 6일: 첫 yoked 모르핀 날, Active 쥐의 p(lick) 이 올랐다",
      # fix round 4 (12-10, binding format: one message <= 125 characters): the replay reason is in the notes [No yoke pair
      # test]; the slide keeps the short form
      message_en=f"p(lick) rose in {P('bsg', t1 + '6|within_Active', 'n_pos', 'i')} of "
                 f"{P('bsg', t1 + '6|within_Active', 'n', 'i')} Active mice on day 6 and "
                 f"{P('bsg', t1 + '8|within_Active', 'n_pos', 'i')} of {P('bsg', t1 + '8|within_Active', 'n', 'i')} on day "
                 f"8; no yoke-pair comparison (Passive group: replay only).",
      message_kr=f"6일에 Active {P('bsg', t1 + '6|within_Active', 'n', 'i')}마리 중 "
                 f"{P('bsg', t1 + '6|within_Active', 'n_pos', 'i')}마리의 p(lick) 이 오름 (8일 "
                 f"{P('bsg', t1 + '8|within_Active', 'n', 'i')}마리 중 {P('bsg', t1 + '8|within_Active', 'n_pos', 'i')}); "
                 f"Passive 그룹은 replay drop만 받고 자기 lick 이 없어 여기서는 yoke pair 비교 없음.",
      highlight_en=f"Rule figure, days 5-8 (legend 'Passive group'; days 6-8 = replay: the Passive group is drawn on day "
                   f"5 only). Amber band over days 6-8 on the grey replay band. Marks: the Active change from day 5, exact "
                   f"Wilcoxon signed-rank, one red bracket per day. Both cohorts together: label 'p(lick) up from day 5 in "
                   f"Active: {P('bsg', t1 + '6|within_Active', 'n_pos', 'i')} of {P('bsg', t1 + '6|within_Active', 'n', 'i')} mice "
                   f"on day 6, {P('bsg', t1 + '8|within_Active', 'n_pos', 'i')} of {P('bsg', t1 + '8|within_Active', 'n', 'i')} on "
                   f"day 8', arrows to the Active mice of days 6 and 8.",
      highlight_kr=f"규칙 그림, 5-8일 (범례 'Passive group'; 6-8일 = replay: Passive 그룹은 5일만 그림). 회색 replay 띠 위에 6-8일 "
                   f"노란 띠. 표시: Active 의 5일 대비 변화, 정확 Wilcoxon signed-rank, 날마다 빨간 괄호. 두 코호트 함께: 라벨 "
                   f"'p(lick) up from day 5 in Active: {P('bsg', t1 + '6|within_Active', 'n_pos', 'i')} of "
                   f"{P('bsg', t1 + '6|within_Active', 'n', 'i')} mice on day 6, {P('bsg', t1 + '8|within_Active', 'n_pos', 'i')} of "
                   f"{P('bsg', t1 + '8|within_Active', 'n', 'i')} on day 8', 6일 · 8일 Active 쥐로 화살표.",
      notes_en=f"{PL_EN} [One cohort, within Active, change from day 5] {tline('T1', 6, 'en', 'within_Active')}; "
               f"{tline('T1', 7, 'en', 'within_Active')}; {tline('T1', 8, 'en', 'within_Active')}; mean of days 6-8: "
               f"{wit_s('bsg', t1 + 'later mean|within_Active', 'Active')}. [Cohorts] median change day 6: previous "
               f"{P('bsg', t1 + '6|within_Active', 'change_median_A_prev', 'm')}, new "
               f"{P('bsg', t1 + '6|within_Active', 'change_median_A_new', 'm')} (a shared direction is read only together "
               f"with the heterogeneity p above). [No yoke-pair test] days 6-10 the Passive group's lick signals are not licks "
               f"(intraoral replay), so the yoke-pair headline cannot be run on this transition. [PR and licks/min (frame-sampled Lick_TTL licks, LD-FS), "
               f"Active] {other_meas('T1', [6], 'en', 'within_Active')}. [★11] "
               f"{star11(t1 + '6|within_Active', 'en', 'bsg')} (delivered = matched by design). {M13('en')} {H06('en')} "
               f"{SRC_T_EN} " + RULES_EN,
      notes_kr=f"{PL_KR} [한 코호트, Active 그룹 안, 5일 대비 변화] {tline('T1', 6, 'kr', 'within_Active')}; "
               f"{tline('T1', 7, 'kr', 'within_Active')}; {tline('T1', 8, 'kr', 'within_Active')}; 6-8일 평균: "
               f"{wit_s('bsg', t1 + 'later mean|within_Active', 'Active', 'kr')}. [코호트] 6일 변화 중앙값: 이전 "
               f"{P('bsg', t1 + '6|within_Active', 'change_median_A_prev', 'm')}, 새 "
               f"{P('bsg', t1 + '6|within_Active', 'change_median_A_new', 'm')} (두 코호트 방향 일치는 위 이질성 p 와 함께 "
               f"읽음). "
               f"[yoke pair 검정 없음] 6-10일 Passive 그룹의 lick 신호는 lick 이 아님 (입 안 replay) → 이 전이에서는 yoke pair "
               f"headline 불가. [PR 과 licks/min (frame-sampled Lick_TTL lick, LD-FS), Active] {other_meas('T1', [6], 'kr', 'within_Active')}. [★11] "
               f"{star11(t1 + '6|within_Active', 'kr', 'bsg')} (받은 drop = 설계상 맞춤). {M13('kr')} {H06('kr')} "
               f"{SRC_T_KR} " + RULES_KR,
      claims=[("bsg", t1 + "6|within_Active", "p_head < 0.05 and p_t < 0.05 and effect > 0"),
              ("bsg", t1 + "8|within_Active", "p_head < 0.05 and p_t < 0.05 and effect > 0"),
              ("bsg", t1 + "6|within_Active", "change_median_A_prev > 0 and change_median_A_new > 0 and p_het >= 0.05")])

t2 = "p_lick|T2|"
slide(id="A7", topic="transition T2: day 10 | 11-13 (Passive pre = day 5)", figure="figs_A/A7_T2_day10_to_11-13.png",
      title_en="Day 10 → 11: when both groups self-administered morphine, the Passive group (own PR) p(lick) fell "
               "below its own day 5",
      title_kr="10일 → 11일: 두 그룹이 모두 모르핀을 자가 투여하자, Passive 그룹 (own PR) 의 p(lick) 이 자기 5일보다 낮아졌다",
      # fix round 4 (12-10, binding format: one message <= 125 characters); the caveat stays, shorter (notes [Caveat])
      message_en=f"Both cohorts: yoke pairs split on days 11 ({P('bsg', t2 + '11|between', 'n_pos', 'i')} of "
                 f"{P('bsg', t2 + '11|between', 'n', 'i')}) and 13 ({P('bsg', t2 + '13|between', 'n_pos', 'i')} of "
                 f"{P('bsg', t2 + '13|between', 'n', 'i')}); drug and choice history mix (day 5 = natural reward).",
      message_kr=f"11일 (yoke pair {P('bsg', t2 + '11|between', 'n', 'i')}개 중 {P('bsg', t2 + '11|between', 'n_pos', 'i')}) "
                 f"과 13일 ({P('bsg', t2 + '13|between', 'n', 'i')}개 중 {P('bsg', t2 + '13|between', 'n_pos', 'i')}) 에 두 "
                 f"코호트 모두 갈림; Passive 그룹의 5일은 natural reward 라 약과 선택 이력이 섞임.",
      # v3: THE UNIFORM FIGURE RULE (fig_grammar); the counts below are placeholders (rendered from the tables)
      highlight_en=f"Rule figure, days 5, 10, 11, 12, 13 (legend 'Passive group': day 10 = replay, the Passive group not "
                   f"drawn). Amber band over days 11-13. Marks: Active vs Passive group on the change from the reference "
                   f"day (Active day 10, Passive group day 5), yoke-pair exact sign-flip, days 11, 12, 13; blue brackets "
                   f"from day 5 = the Passive group's change from its own day 5 on days 11 and 13 (the title's claim), "
                   f"exact Wilcoxon signed-rank. Both cohorts "
                   f"together: label 'change from reference day larger in Active: {P('bsg', t2 + '11|between', 'n_pos', 'i')} "
                   f"of {P('bsg', t2 + '11|between', 'n', 'i')} yoke pairs on day 11, {P('bsg', t2 + '13|between', 'n_pos', 'i')} "
                   f"of {P('bsg', t2 + '13|between', 'n', 'i')} on day 13', arrows from below into the gaps of days 11 and 13.",
      highlight_kr=f"규칙 그림, 5, 10, 11, 12, 13일 (범례 'Passive group': 10일 = replay, Passive 그룹 안 그림). 11-13일 노란 띠. "
                   f"표시: 기준일 (Active 10일, Passive 그룹 5일) 대비 변화의 Active vs Passive 그룹, yoke pair 정확 sign-flip, "
                   f"11 · 12 · 13일; 5일에서 나오는 파란 괄호 = 11일 · 13일 Passive 그룹의 자기 5일 대비 변화 (제목의 주장), 정확 "
                   f"Wilcoxon signed-rank. 두 코호트 함께: 라벨 'change from reference day larger in Active: "
                   f"{P('bsg', t2 + '11|between', 'n_pos', 'i')} of {P('bsg', t2 + '11|between', 'n', 'i')} yoke pairs on day 11, "
                   f"{P('bsg', t2 + '13|between', 'n_pos', 'i')} of {P('bsg', t2 + '13|between', 'n', 'i')} on day 13', 아래에서 "
                   f"11일 · 13일 틈으로 화살표.",
      notes_en=f"{PL_EN} Active change from day 10; Passive group (own PR) change from its own day 5 (its last own licks; "
               f"user 11-20). [One cohort, yoke-pair] {tline('T2', 11, 'en')}. {tline('T2', 12, 'en')}. "
               f"{tline('T2', 13, 'en')}. Mean of days 11-13: {fam_s('bsg', t2 + 'later mean|between')}. [Within group] "
               f"{tline('T2', 11, 'en', 'within_Passive')}; {tline('T2', 13, 'en', 'within_Passive')}; Active "
               f"{tline('T2', 11, 'en', 'within_Active')}; {tline('T2', 13, 'en', 'within_Active')} (Active: no "
               f"detectable change from day 10). [Cohorts] median Passive change day 11: previous "
               f"{P('bsg', t2 + '11|within_Passive', 'change_median_P_prev', 'm')}, new "
               f"{P('bsg', t2 + '11|within_Passive', 'change_median_P_new', 'm')}. [Caveat] the Passive group's pre day "
               f"(day 5) was natural reward and day 11 morphine, so this change mixes the reward switch with the first "
               f"own morphine. [PR and licks/min (frame-sampled Lick_TTL licks, LD-FS), yoke-pair] {other_meas('T2', [11, 13], 'en')}. [★11] "
               f"{star11(t2 + '11|between', 'en', 'bsg')}; {star11(t2 + '13|between', 'en', 'bsg')}; {NOSUB_EN}. "
               f"{SRC_T7_EN} " + RULES_EN,
      notes_kr=f"{PL_KR} Active 는 10일 대비, Passive 그룹 (own PR) 은 자기 5일 (마지막 자기 lick 날; 사용자 11-20) 대비. [한 "
               f"코호트, yoke pair] {tline('T2', 11, 'kr')}. {tline('T2', 12, 'kr')}. {tline('T2', 13, 'kr')}. 11-13일 평균: "
               f"{fam_s('bsg', t2 + 'later mean|between', 'kr')}. [그룹 안] {tline('T2', 11, 'kr', 'within_Passive')}; "
               f"{tline('T2', 13, 'kr', 'within_Passive')}; Active {tline('T2', 11, 'kr', 'within_Active')}; "
               f"{tline('T2', 13, 'kr', 'within_Active')} (Active: 10일 대비 변화 안 보임). [코호트] 11일 Passive 변화 중앙값: "
               f"이전 {P('bsg', t2 + '11|within_Passive', 'change_median_P_prev', 'm')}, 새 "
               f"{P('bsg', t2 + '11|within_Passive', 'change_median_P_new', 'm')}. [주의] Passive 그룹의 앞 날 (5일) 은 natural "
               f"reward, 11일은 모르핀 → 이 변화에는 보상 전환과 첫 자기 모르핀이 섞임. [PR 과 licks/min (frame-sampled Lick_TTL lick, LD-FS), yoke pair] "
               f"{other_meas('T2', [11, 13], 'kr')}. [★11] {star11(t2 + '11|between', 'kr', 'bsg')}; "
               f"{star11(t2 + '13|between', 'kr', 'bsg')}; {NOSUB_KR}. {SRC_T7_KR} " + RULES_KR,
      claims=[("bsg", t2 + "11|between", "p_head < 0.05 and p_strat < 0.05 and effect > 0"),
              ("bsg", t2 + "13|between", "p_head < 0.05 and p_strat < 0.05 and effect > 0 and n_pos == n"),
              ("dir", "bsg/" + t2 + "11|between", "n_pos_prev >= n_fam_prev - 1 and n_pos_new >= n_fam_new - 1 and mean_d_prev > 0 and mean_d_new > 0"),
              ("dir", "bsg/" + t2 + "13|between", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("bsg", t2 + "11|within_Passive", "p_head < 0.05 and effect < 0 and change_median_P_prev < 0 and change_median_P_new < 0"),
              ("bsg", t2 + "13|within_Passive", "p_head < 0.05 and effect < 0"),
              ("bsg", t2 + "11|between", "p_het >= 0.05"), ("bsg", t2 + "13|between", "p_het >= 0.05")])

# ================================================================================================ A7m 10 -> 11 minute by minute
slide(id="A7m", topic="transition 10 -> 11 minute by minute (TRANSITION_MINUTES)",
      figure="figs_A/A7m_T2_minutes_10to11.png",
      title_en="Day 10 → 11, minute by minute: in minutes 1-2 the Passive group (own PR) licks/min fell below its own "
               "day 5; no detectable Active change",
      title_kr="10일 → 11일, 분 단위: 1-2분에 Passive 그룹 (own PR) 의 licks/min 이 자기 5일보다 줄었고, Active 의 변화는 "
               "보이지 않았다",
      message_en=f"Largest Active − Passive-group (own PR) gap in minute {P('mpk', 'T2', 'peak_minute', 'i')} (Active "
                 f"higher in {P('mpk', 'T2', 'peak_n_pos', 'i')} of {P('mpk', 'T2', 'n_families', 'i')} yoke pairs); above 0 "
                 f"in both windows.",
      message_kr=f"Active − Passive 그룹 (own PR) 차이는 {P('mpk', 'T2', 'peak_minute', 'i')}분에 가장 큼 (yoke pair "
                 f"{P('mpk', 'T2', 'n_families', 'i')}개 중 {P('mpk', 'T2', 'peak_n_pos', 'i')}개에서 Active 가 높음); 1-2분과 "
                 f"3-13분 모두 0 위.",
      highlight_en=f"Time-course rule (rule 11; legend 'Passive group (own PR)'): change in licks/min per minute, minutes "
                   f"1-13, against the reference day (Active day 10, Passive group day 5); thin line = one mouse (solid "
                   f"previous, dashed new), thick = group mean, band = 95 % CI. Light amber band on minutes 1-2. Marks: the "
                   f"two windows (minutes 1-2, 3-13), yoke-pair exact sign-flip (black), and the change inside each group "
                   f"from its own reference day, exact Wilcoxon signed-rank (red = Active, blue = Passive group; the "
                   f"title's claim), in every panel. Both cohorts together: "
                   f"label 'largest gap: minute {P('mpk', 'T2', 'peak_minute', 'i')}, Active higher in "
                   f"{P('mpk', 'T2', 'peak_n_pos', 'i')} of {P('mpk', 'T2', 'n_families', 'i')} yoke pairs', arrow from below "
                   f"into the gap between the two mean lines at that minute.",
      highlight_kr=f"시간 곡선 규칙 (규칙 11; 범례 'Passive group (own PR)'): 1-13분 분마다 licks/min 변화, 기준일 (Active 10일, "
                   f"Passive 그룹 5일) 대비; 가는 선 = 쥐 하나 (실선 이전, 점선 새), 굵은 선 = 그룹 평균, 띠 = 95 % CI. 1-2분 "
                   f"옅은 노란 띠. 표시: 두 창 (1-2분, 3-13분), yoke pair 정확 sign-flip (검정) 과 자기 기준일 대비 그룹 안 변화, "
                   f"정확 Wilcoxon signed-rank (빨강 = Active, 파랑 = Passive 그룹; 제목의 주장), 모든 칸. 두 코호트 함께: 라벨 "
                   f"'largest gap: minute {P('mpk', 'T2', 'peak_minute', 'i')}, Active higher in "
                   f"{P('mpk', 'T2', 'peak_n_pos', 'i')} of {P('mpk', 'T2', 'n_families', 'i')} yoke pairs', 아래에서 그 분의 두 "
                   f"평균선 사이로 화살표.",
      notes_en=f"{min_notes('T2', within=True)} [Caveat] the Passive group's reference day (day 5) was natural reward "
               f"and day 11 morphine, so its change mixes the reward switch with the first own morphine. {M03('en')} "
               f"{star11('S4_drops780_d11_AvsP')} {MIN_SRC_EN} " + RULES_EN,
      notes_kr=f"{min_notes('T2', 'kr', within=True)} [주의] Passive 그룹의 기준일 (5일) 은 natural reward, 11일은 모르핀 → "
               f"그 변화에는 보상 전환과 첫 자기 모르핀이 섞임. {M03('kr')} {star11('S4_drops780_d11_AvsP', 'kr')} {MIN_SRC_KR} "
               + RULES_KR,
      claims=[("min", "T2_E2_AvsP", "p_signflip < 0.05 and effect > 0"),
              ("min", "T2_RS_AvsP", "p_signflip < 0.05 and effect > 0"),
              ("mpk", "T2", "peak_minute <= 2 and peak_effect > 0"),
              ("min", "T2_E2_Passive", "p_wilcoxon < 0.05 and effect < 0 and effect_prev < 0 and effect_new < 0"),
              ("min", "T2_E2_Active", "p_wilcoxon >= 0.05")])

t3 = "p_lick|T3|"
slide(id="A8", topic="transition T3: day 13 | 14-16", figure="figs_A/A8_T3_day13_to_14-16.png",
      title_en="Day 13 → 14: off morphine every yoke pair split: Passive group (own PR) p(lick) rose at once, Active fell "
               "(clear from day 15)",
      title_kr="13일 → 14일: 모르핀이 끊기자 모든 yoke pair 가 갈렸다: Passive 그룹 (own PR) 의 p(lick) 은 바로 올랐고, "
               "Active 쥐는 내려갔다 (15일부터 뚜렷)",
      # fix round 4 (12-10, binding format: one message <= 125 characters): 'previous 4 of 6' stays in the notes [Within
      # group]
      message_en=f"{P('bsg', t3 + '14|between', 'n_neg', 'i')} of {P('bsg', t3 + '14|between', 'n', 'i')} yoke pairs on "
                 f"days 14-16; the day-14 Active p(lick) fall alone is not detectable pooled (all "
                 f"{P('A', 'A8_plick_13to14_Active', 'n_new', 'i')} new Active mice fell).",
      message_kr=f"14 · 15 · 16일 yoke pair {P('bsg', t3 + '14|between', 'n', 'i')}개 중 "
                 f"{P('bsg', t3 + '14|between', 'n_neg', 'i')}개; 14일 Active 감소 자체는 합치면 보이지 않음 (새 코호트 Active "
                 f"{P('A', 'A8_plick_13to14_Active', 'n_new', 'i')}마리 모두 감소).",
      highlight_en=f"Rule figure, days 13-16 (legend 'Passive group (own PR)'). Amber band over days 14-16. Marks: Active "
                   f"vs Passive group on the change from day 13, yoke-pair exact sign-flip; brackets in the group colour "
                   f"from day 13 = the title's within-group claims, exact Wilcoxon signed-rank (Passive group day 14; "
                   f"Active days 14, 15, 16). Both cohorts together: label "
                   f"'change from day 13 lower in Active: {P('bsg', t3 + '14|between', 'n_neg', 'i')} of "
                   f"{P('bsg', t3 + '14|between', 'n', 'i')} yoke pairs on days 14, 15, 16', arrows into the gaps of days 14, "
                   f"15 and 16 (on day 14 the two group means are close; the change, not the level, carries the split). New "
                   f"cohort (named by the message): 'Active, day 13 → 14: p(lick) down in "
                   f"{P('A', 'A8_plick_13to14_Active', 'n_neg_new', 'i')} of {P('A', 'A8_plick_13to14_Active', 'n_new', 'i')} mice', "
                   f"arrow to its day-14 Active mice.",
      highlight_kr=f"규칙 그림, 13-16일 (범례 'Passive group (own PR)'). 14-16일 노란 띠. 표시: 13일 대비 변화의 Active vs Passive "
                   f"그룹, yoke pair 정확 sign-flip; 13일에서 나오는 그룹 색 괄호 = 제목의 그룹 안 주장, 정확 Wilcoxon "
                   f"signed-rank (Passive 그룹 14일; Active 14 · 15 · 16일). 두 코호트 함께: 라벨 'change from day 13 lower in "
                   f"Active: {P('bsg', t3 + '14|between', 'n_neg', 'i')} of {P('bsg', t3 + '14|between', 'n', 'i')} yoke pairs on "
                   f"days 14, 15, 16', 14 · 15 · 16일 틈으로 화살표 (14일은 두 그룹 평균이 가까움; 갈림은 수준이 아니라 변화). "
                   f"새 코호트 "
                   f"(메시지가 말함): 'Active, day 13 → 14: p(lick) down in {P('A', 'A8_plick_13to14_Active', 'n_neg_new', 'i')} of "
                   f"{P('A', 'A8_plick_13to14_Active', 'n_new', 'i')} mice', 14일 Active 쥐로 화살표.",
      notes_en=f"{PL_EN} [One cohort, yoke-pair] {tline('T3', 14, 'en')}. {tline('T3', 15, 'en')}. "
               f"{tline('T3', 16, 'en')}. [Within group] {tline('T3', 14, 'en', 'within_Passive')}; "
               f"{tline('T3', 14, 'en', 'within_Active')} - not detectable pooled; all "
               f"{P('A', 'A8_plick_13to14_Active', 'n_new', 'i')} new-cohort Active mice fell, previous "
               f"{P('A', 'A8_plick_13to14_Active', 'n_neg_prev', 'i')} of {P('A', 'A8_plick_13to14_Active', 'n_prev', 'i')} "
               f"(median {P('bsg', t3 + '14|within_Active', 'change_median_A_new', 'm')} vs previous "
               f"{P('bsg', t3 + '14|within_Active', 'change_median_A_prev', 'm')}; per-cohort counts re-run in "
               f"compute_A.py = tests_A.csv A8_*, asserted to match the behaviour_stopglm row); "
               f"{tline('T3', 15, 'en', 'within_Active')}; "
               f"{tline('T3', 16, 'en', 'within_Active')}. [Pre-registered, quoted as registered, NOT re-tested; P1 was "
               f"NOT replicated, so it does not back the day-14 Active p(lick) decrease; the registered tests have their own slide "
               f"(next slide)] P1 "
               f"(primary, new cohort alone; Active lag = day 14 − mean of days 15-16): mean "
               f"{P('pre', 'P1/new', 'estimate', 'e')}, one-sample t p {P('pre', 'P1/new', 'p', 'p')} - not replicated at "
               f"n = {P('pre', 'P1/new', 'n', 'i')} (the previous cohort it was built on: mean "
               f"{P('pre', 'P1/prev', 'estimate', 'e')}, p {P('pre', 'P1/prev', 'p', 'p')}). S1 (secondary, both cohorts): "
               f"mean {P('pre', 'S1/pooled', 'estimate', 'e')}, p {P('pre', 'S1/pooled', 'p', 'p')}, Holm p "
               f"{P('pre', 'S1/pooled', 'p_holm', 'p')}. S2 (secondary, new cohort, change 13 → 14 Active − Passive "
               f"group, Welch): {P('pre', 'S2/new', 'estimate', 'e')}, p {P('pre', 'S2/new', 'p', 'p')}, Holm p "
               f"{P('pre', 'S2/new', 'p_holm', 'p')}. [PR and licks/min (frame-sampled Lick_TTL licks, LD-FS), yoke-pair] "
               f"{other_meas('T3', [14], 'en')}. [★11] Withdrawal = natural reward (no morphine); day 13 drops before "
               f"the switch: Active {P('beh', 'S6_drops780_d13_AvsP', 'median_A', 'm')} vs Passive group "
               f"{P('beh', 'S6_drops780_d13_AvsP', 'median_P', 'm')} (yoke pair {fam_s('beh', 'S6_drops780_d13_AvsP')}); "
               f"{NOSUB_EN}. {H06('en')} {SRC_T_EN} " + RULES_EN,
      notes_kr=f"{PL_KR} [한 코호트, yoke pair] {tline('T3', 14, 'kr')}. {tline('T3', 15, 'kr')}. {tline('T3', 16, 'kr')}. "
               f"[그룹 안] {tline('T3', 14, 'kr', 'within_Passive')}; {tline('T3', 14, 'kr', 'within_Active')} - 합치면 "
               f"보이지 않음; 새 코호트 Active {P('A', 'A8_plick_13to14_Active', 'n_new', 'i')}마리 모두 떨어짐, 이전 "
               f"{P('A', 'A8_plick_13to14_Active', 'n_prev', 'i')}마리 중 {P('A', 'A8_plick_13to14_Active', 'n_neg_prev', 'i')} "
               f"(중앙값 {P('bsg', t3 + '14|within_Active', 'change_median_A_new', 'm')} vs 이전 "
               f"{P('bsg', t3 + '14|within_Active', 'change_median_A_prev', 'm')}; 코호트별 개수는 compute_A.py 에서 다시 계산 = "
               f"tests_A.csv A8_*, behaviour_stopglm 행과 일치 assert); {tline('T3', 15, 'kr', 'within_Active')}; "
               f"{tline('T3', 16, 'kr', 'within_Active')}. [사전 등록, 등록된 그대로 인용, 다시 검정 안 함; P1 은 재현 안 됨 -> "
               f"14일 Active p(lick) 감소의 근거가 아님; 등록된 검정은 따로 한 장 (다음 슬라이드)] P1 (주 검정, 새 "
               f"코호트만; Active 지연 = 14일 − 15-16일 평균): 평균 {P('pre', 'P1/new', 'estimate', 'e')}, one-sample t p "
               f"{P('pre', 'P1/new', 'p', 'p')} - n = {P('pre', 'P1/new', 'n', 'i')} 에서 재현 안 됨 (계획의 바탕인 이전 "
               f"코호트: 평균 {P('pre', 'P1/prev', 'estimate', 'e')}, p {P('pre', 'P1/prev', 'p', 'p')}). S1 (보조, 두 "
               f"코호트): 평균 {P('pre', 'S1/pooled', 'estimate', 'e')}, p {P('pre', 'S1/pooled', 'p', 'p')}, Holm p "
               f"{P('pre', 'S1/pooled', 'p_holm', 'p')}. S2 (보조, 새 코호트, 13 → 14 변화 Active − Passive 그룹, Welch): "
               f"{P('pre', 'S2/new', 'estimate', 'e')}, p {P('pre', 'S2/new', 'p', 'p')}, Holm p "
               f"{P('pre', 'S2/new', 'p_holm', 'p')}. [PR 과 licks/min (frame-sampled Lick_TTL lick, LD-FS), yoke pair] {other_meas('T3', [14], 'kr')}. [★11] "
               f"Withdrawal = natural reward (모르핀 없음); 전환 전 13일 drop: Active "
               f"{P('beh', 'S6_drops780_d13_AvsP', 'median_A', 'm')} vs Passive 그룹 "
               f"{P('beh', 'S6_drops780_d13_AvsP', 'median_P', 'm')} (yoke pair {fam_s('beh', 'S6_drops780_d13_AvsP', 'kr')}); "
               f"{NOSUB_KR}. {H06('kr')} {SRC_T_KR} " + RULES_KR,
      claims=[("bsg", t3 + "14|within_Passive", "p_head < 0.05 and effect > 0"),      # fix 1: the brackets drawn
              ("bsg", t3 + "15|within_Active", "p_head < 0.05 and effect < 0"),
              ("bsg", t3 + "16|within_Active", "p_head < 0.05 and effect < 0"),
              ("bsg", t3 + "14|between", "p_head < 0.05 and p_strat < 0.05 and n_neg == n"),
              ("bsg", t3 + "15|between", "p_head < 0.05 and p_strat < 0.05 and n_neg == n"),
              ("bsg", t3 + "16|between", "p_head < 0.05 and p_strat < 0.05 and n_neg == n"),
              ("dir", "bsg/" + t3 + "14|between", "n_neg_prev == n_fam_prev and n_neg_new == n_fam_new"),
              ("bsg", t3 + "14|within_Passive", "p_head < 0.05 and effect > 0 and change_median_P_prev > 0 and change_median_P_new > 0"),
              ("bsg", t3 + "14|within_Active", "p_head >= 0.05 and change_median_A_new < change_median_A_prev < 0"),
              ("A", "A8_plick_13to14_Active", "p_wilcoxon >= 0.05 and n_neg_new == n_new and n_pos_new == 0 and "
                                              "n_neg_prev > n_pos_prev"),
              ("bsg", t3 + "15|within_Active", "p_head < 0.05 and effect < 0 and change_median_A_prev < 0 and change_median_A_new < 0"),
              ("pre", "P1/new", "p >= 0.05")])

# ================================================================================================ A8pre pre-registered P1 / S1-S4
# deck v3 (12-11, audit H02): the user's pre-registered tests (fixed before day 14; run once after day 18), quoted as
# registered from behaviour tests.csv S5_* / S6_* (P1_S1-S4/data_nov2026/m18_planned_tests.json); compute_A.py reproduces
# every p and Holm p from the p(lick) values before use; figs_A.py marks the registered tests on the drawn values
q5 = lambda tid, f, c: P("beh", tid, f, c)  # noqa: E731
slide(id="A8pre", topic="pre-registered P1 / S1-S4 as registered (audit H02)", figure="figs_A/A8pre_preregistered.png",
      title_en="Pre-registered tests: P1 lag (licking falls a day late after the switch) not replicated in the new "
               "cohort; S2 (13 → 14 split) passed",
      title_kr="사전 등록 검정: P1 lag (전환 뒤 lick 이 하루 늦게 줄어듦) 은 새 코호트에서 재현 안 됨, S2 (13 → 14 갈림) 는 "
               "통과",
      message_en=f"lag = p(lick) on day 14 minus days 15-16 (above 0 = falls a day late); new cohort: "
                 f"{q5('S5_P1_new', 'n_pos', 'i')} of {q5('S5_P1_new', 'n_A', 'i')} above 0, not detectable.",
      message_kr=f"lag = 14일 p(lick) − 15-16일 평균 (0 위 = 하루 늦게 줄임); 새 코호트 "
                 f"{q5('S5_P1_new', 'n_A', 'i')}마리 중 {q5('S5_P1_new', 'n_pos', 'i')}마리 0 위, 차이 안 보임.",
      highlight_en="Rule figure, two columns (legend 'Passive group (own PR)'): P1 / S1 lag = p(lick) day 14 − mean of "
                   "days 15-16 (Active mice only: the registered test is about them) and S2 = the p(lick) change from day "
                   "13 to 14 (both groups, grey yoke-pair lines). Amber band over both columns. Marks = the registered "
                   "tests as registered: lag against 0 (one-sample t; previous cohort = the reference the plan was built "
                   "on, new cohort = P1, both cohorts = S1, Holm), S2 Active vs Passive group (Welch t; new cohort Holm, "
                   "previous = reference), both cohorts S2 = the yoke-pair sign-flip of the 13 → 14 slide. New cohort: "
                   "label 'P1: not replicated', arrow to its 4 Active lags; label 'S2: Active down, Passive group up in "
                   "every mouse', arrow into the S2 gap.",
      highlight_kr="규칙 그림, 두 칸 (범례 'Passive group (own PR)'): P1 / S1 lag = p(lick) 14일 − 15-16일 평균 (Active 쥐만: "
                   "등록 검정의 대상) 과 S2 = 13일 → 14일 p(lick) 변화 (두 그룹, 회색 yoke pair 선). 두 칸 노란 띠. 표시 = 등록된 "
                   "검정 그대로: lag 의 0 대비 (one-sample t; 이전 코호트 = 계획의 바탕인 기준, 새 코호트 = P1, 두 코호트 = S1, "
                   "Holm), S2 Active vs Passive 그룹 (Welch t; 새 코호트 Holm, 이전 = 기준), 두 코호트 S2 = 13 → 14 슬라이드의 "
                   "yoke pair sign-flip. 새 코호트: 라벨 'P1: not replicated' 와 Active lag 4개로 화살표; 라벨 'S2: Active "
                   "down, Passive group up in every mouse' 와 S2 틈으로 화살표.",
      notes_en=f"[Definitions] Pre-registered test = a test whose measure, days, mice, statistics and pass rule were written down and fixed before the new cohort's results were seen (the user's plan, P1_S1-S4/ANALYSIS_PLAN_next_cohort_20261126), run once after day 18; 'as registered' = nothing changed after seeing the data. p(lick) = the first 15 min cut into 30 bins of 30 s: the share of bins with at least one lick (1 = a lick in every bin). Lag (P1) = p(lick) on day 14 (the first natural-reward day after morphine) minus the mean of days 15-16, Active mice; above 0 = the mouse kept licking on day 14 and lowered it a day later. P1 = the new cohort's lag against 0 (the primary test, one-sample t); S1 = the lag in both cohorts (OLS with cohort as a factor); S2 = the change in p(lick) from day 13 (the last morphine day) to day 14, Active vs Passive group (Welch t) - 'split' = the two groups moved in opposite directions; S3 = the change from day 16 to 17 (Active); S4 = the size of the 16 → 17 change minus the size of the 13 → 14 change (Active). Holm = the correction for testing S1-S4 together. [Pre-registered tests, quoted as registered] the user's plan (m18_planned_tests.json of the P1_S1-S4 package; "
               f"fixed before the Withdrawal data, run once after day 18; p(lick) = share of the first 30 x 30-s bins with "
               f">= 1 lick, the m18 rule). P1 (primary, new cohort alone; Active lag = day 14 − mean of days 15-16): mean "
               f"{q5('S5_P1_new', 'effect', 'e')}, {q5('S5_P1_new', 'n_pos', 'i')} of {q5('S5_P1_new', 'n_A', 'i')} above 0, "
               f"one-sample t p {q5('S5_P1_new', 'p_prereg', 'p')} - not replicated at n = {q5('S5_P1_new', 'n_A', 'i')}; the "
               f"previous cohort it was built on: mean {q5('S5_P1_prev_ref', 'effect', 'e')}, "
               f"{q5('S5_P1_prev_ref', 'n_pos', 'i')} of {q5('S5_P1_prev_ref', 'n_A', 'i')}, p "
               f"{q5('S5_P1_prev_ref', 'p_prereg', 'p')}. S1 (secondary, both cohorts, OLS with cohort sum-coded): mean "
               f"{q5('S5_S1_pooled', 'effect', 'e')} (95 % CI {q5('S5_S1_pooled', 'ci_lo', 'f2')} to "
               f"{q5('S5_S1_pooled', 'ci_hi', 'f2')}), p {q5('S5_S1_pooled', 'p_prereg', 'p')}, Holm p "
               f"{q5('S5_S1_pooled', 'p_holm', 'p')}. S2 (secondary, new cohort, p(lick) change 13 → 14, Active − Passive "
               f"group, Welch t): {q5('S6_S2_new', 'effect', 'e')} (Active {q5('S6_S2_new_Active', 'effect', 'e')}, "
               f"Passive group {q5('S6_S2_new_Passive', 'effect', 'e')}), p {q5('S6_S2_new', 'p_prereg', 'p')}, Holm p "
               f"{q5('S6_S2_new', 'p_holm', 'p')}; the previous cohort it was built on: {q5('S6_S2_prev_ref', 'effect', 'e')}, "
               f"p {q5('S6_S2_prev_ref', 'p_prereg', 'p')}; both cohorts: reported only, no claim "
               f"({q5('S6_S2_pooled_reported', 'effect', 'e')}, HC3). S3 (secondary, new-cohort Active change 16 → 17): mean "
               f"{q5('S5_S3_new', 'effect', 'e')}, p {q5('S5_S3_new', 'p_prereg', 'p')}, Holm p "
               f"{q5('S5_S3_new', 'p_holm', 'p')}; S4 (new cohort): mean {q5('S5_S4_new', 'effect', 'e')}, p "
               f"{q5('S5_S4_new', 'p_prereg', 'p')}, Holm p {q5('S5_S4_new', 'p_holm', 'p')}. [Caveats (audit H02)] S1 passes "
               f"through the previous cohort (lag {q5('S5_P1_prev_ref', 'effect', 'e')} vs new "
               f"{q5('S5_P1_new', 'effect', 'e')}; the new Active mice had already fallen on day 14). S2 passes Holm as "
               f"planned, but the exact permutation of the 4 v 4 difference gives p "
               f"{P('A', 'A8pre_S2_new_perm', 'p_perm', 'p')} (the smallest possible), and with it neither S2 (Holm p "
               f"{P('A', 'A8pre_S2_new_perm', 'p_holm_perm_S2', 'p')}) nor S1 (Holm p "
               f"{P('A', 'A8pre_S2_new_perm', 'p_holm_perm_S1', 'p')}) would pass; the drops changed in opposite directions "
               f"from day 13 to 14 (new-cohort medians, Active {q5('S6_drops780_d13_AvsP', 'median_A_new', 'm')} → "
               f"{q5('S6_drops780_d14_AvsP', 'median_A_new', 'm')}, Passive group "
               f"{q5('S6_drops780_d13_AvsP', 'median_P_new', 'm')} → {q5('S6_drops780_d14_AvsP', 'median_P_new', 'm')}). "
               f"[Figure] column 1 = the lag of every Active mouse (behaviour mouse_values.csv S5_lag_pooled_desc = "
               f"behaviour_stopglm p(lick)), column 2 = the p(lick) change 13 → 14 of every mouse (its means reproduce S2: "
               f"tests_A.csv A8_*); figs_A.py and compute_A.py re-run every registered test on these values (identical, "
               f"asserted). Marks: one-sample t / OLS + Holm / Welch t as registered; the both-cohorts S2 mark is the "
               f"exploratory yoke-pair sign-flip of the 13 → 14 slide ({fam_s('bsg', 'p_lick|T3|14|between')}). "
               f"{star11('S6_drops780_d13_AvsP')} Day 14 is natural reward: "
               f"{fam_s('beh', 'S6_drops780_d14_AvsP')}. {H06('en')} [Source] COMBINED/PI_ONE_COHORT_20261209/behaviour/"
               f"tests.csv (S5_*, S6_*; quoted), mouse_values.csv; COMBINED/TRANSITION_TRAJECTORIES_20261209/"
               f"behaviour_stopglm mouse_day_values.csv; tests_A.csv (A8pre_*, A8_*). " + RULES_EN,
      notes_kr=f"[정의] 사전 등록 검정 = 새 코호트 결과를 보기 전에 측정 · 날 · 쥐 · 통계 · 통과 기준을 적어 고정한 검정 (사용자 계획, P1_S1-S4/ANALYSIS_PLAN_next_cohort_20261126), 18일 뒤 한 번만 실행; '등록된 그대로' = 자료를 본 뒤 아무것도 바꾸지 않음. p(lick) = 처음 15분을 30초 칸 30개로 나눴을 때 lick 이 한 번이라도 있는 칸의 비율 (1 = 모든 칸에 lick). Lag (P1) = 14일 (모르핀 뒤 첫 natural reward 날) p(lick) − 15-16일 평균, Active 쥐; 0 위 = 14일에는 계속 핥다가 하루 늦게 줄임. P1 = 새 코호트 lag 의 0 대비 (주 검정, one-sample t); S1 = 두 코호트의 lag (코호트를 요인으로 넣은 OLS); S2 = 13일 (마지막 모르핀 날) → 14일 p(lick) 변화, Active vs Passive 그룹 (Welch t) - '갈림' = 두 그룹이 반대로 움직임; S3 = 16일 → 17일 변화 (Active); S4 = 16 → 17 변화 크기 − 13 → 14 변화 크기 (Active). Holm = S1-S4 를 함께 검정해서 하는 보정. [사전 등록 검정, 등록된 그대로 인용] 사용자 계획 (P1_S1-S4 패키지의 m18_planned_tests.json; Withdrawal 자료 "
               f"전에 고정, 18일 뒤 한 번 실행; p(lick) = 처음 30 x 30-s bin 중 lick 이 1개 이상인 비율, m18 규칙). P1 (주 검정, 새 "
               f"코호트만; Active lag = 14일 − 15-16일 평균): 평균 {q5('S5_P1_new', 'effect', 'e')}, "
               f"{q5('S5_P1_new', 'n_A', 'i')}마리 중 {q5('S5_P1_new', 'n_pos', 'i')}마리 0 위, one-sample t p "
               f"{q5('S5_P1_new', 'p_prereg', 'p')} - n = {q5('S5_P1_new', 'n_A', 'i')} 에서 재현 안 됨; 계획의 바탕인 이전 "
               f"코호트: 평균 {q5('S5_P1_prev_ref', 'effect', 'e')}, {q5('S5_P1_prev_ref', 'n_A', 'i')}마리 중 "
               f"{q5('S5_P1_prev_ref', 'n_pos', 'i')}, p {q5('S5_P1_prev_ref', 'p_prereg', 'p')}. S1 (보조, 두 코호트, 코호트를 "
               f"sum-coded 한 OLS): 평균 {q5('S5_S1_pooled', 'effect', 'e')} (95 % CI {q5('S5_S1_pooled', 'ci_lo', 'f2')} ~ "
               f"{q5('S5_S1_pooled', 'ci_hi', 'f2')}), p {q5('S5_S1_pooled', 'p_prereg', 'p')}, Holm p "
               f"{q5('S5_S1_pooled', 'p_holm', 'p')}. S2 (보조, 새 코호트, 13 → 14 p(lick) 변화, Active − Passive 그룹, Welch "
               f"t): {q5('S6_S2_new', 'effect', 'e')} (Active {q5('S6_S2_new_Active', 'effect', 'e')}, Passive 그룹 "
               f"{q5('S6_S2_new_Passive', 'effect', 'e')}), p {q5('S6_S2_new', 'p_prereg', 'p')}, Holm p "
               f"{q5('S6_S2_new', 'p_holm', 'p')}; 계획의 바탕인 이전 코호트: {q5('S6_S2_prev_ref', 'effect', 'e')}, p "
               f"{q5('S6_S2_prev_ref', 'p_prereg', 'p')}; 두 코호트: 보고만, 주장 없음 ({q5('S6_S2_pooled_reported', 'effect', 'e')}, "
               f"HC3). S3 (보조, 새 코호트 Active 16 → 17 변화): 평균 {q5('S5_S3_new', 'effect', 'e')}, p "
               f"{q5('S5_S3_new', 'p_prereg', 'p')}, Holm p {q5('S5_S3_new', 'p_holm', 'p')}; S4 (새 코호트): 평균 "
               f"{q5('S5_S4_new', 'effect', 'e')}, p {q5('S5_S4_new', 'p_prereg', 'p')}, Holm p {q5('S5_S4_new', 'p_holm', 'p')}. "
               f"[주의 (audit H02)] S1 은 이전 코호트 덕에 통과 (lag {q5('S5_P1_prev_ref', 'effect', 'e')} vs 새 "
               f"{q5('S5_P1_new', 'effect', 'e')}; 새 Active 쥐는 14일에 이미 떨어짐). S2 는 계획대로 Holm 을 통과하지만, 4 대 4 "
               f"차이의 정확 순열 p 는 {P('A', 'A8pre_S2_new_perm', 'p_perm', 'p')} (가장 작은 값) 이고, 이것을 쓰면 S2 (Holm p "
               f"{P('A', 'A8pre_S2_new_perm', 'p_holm_perm_S2', 'p')}) 도 S1 (Holm p {P('A', 'A8pre_S2_new_perm', 'p_holm_perm_S1', 'p')}) "
               f"도 통과 못 함; 13일 → 14일 drop 은 두 그룹이 반대로 바뀜 (새 코호트 중앙값, Active "
               f"{q5('S6_drops780_d13_AvsP', 'median_A_new', 'm')} → {q5('S6_drops780_d14_AvsP', 'median_A_new', 'm')}, Passive 그룹 "
               f"{q5('S6_drops780_d13_AvsP', 'median_P_new', 'm')} → {q5('S6_drops780_d14_AvsP', 'median_P_new', 'm')}). [그림] 1칸 = "
               f"Active 쥐마다 lag (behaviour mouse_values.csv S5_lag_pooled_desc = behaviour_stopglm p(lick)), 2칸 = 쥐마다 13 → 14 "
               f"p(lick) 변화 (평균이 S2 를 재현: tests_A.csv A8_*); figs_A.py 와 compute_A.py 가 등록 검정을 이 값으로 모두 다시 "
               f"계산 (일치, assert). 표시: 등록된 대로 one-sample t / OLS + Holm / Welch t; 두 코호트 칸의 S2 표시는 13 → 14 "
               f"슬라이드의 탐색 yoke pair sign-flip ({fam_s('bsg', 'p_lick|T3|14|between', 'kr')}). "
               f"{star11('S6_drops780_d13_AvsP', 'kr')} 14일은 natural reward: {fam_s('beh', 'S6_drops780_d14_AvsP', 'kr')}. "
               f"{H06('kr')} [출처] COMBINED/PI_ONE_COHORT_20261209/behaviour/tests.csv (S5_*, S6_*; 인용), mouse_values.csv; "
               f"COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm mouse_day_values.csv; tests_A.csv (A8pre_*, A8_*). "
               + RULES_KR,
      claims=[("beh", "S5_P1_new", "p_prereg >= 0.05"), ("beh", "S5_P1_prev_ref", "p_prereg < 0.05"),
              ("beh", "S5_S1_pooled", "p_holm < 0.05"), ("beh", "S6_S2_new", "p_holm < 0.05 and effect < 0"),
              ("beh", "S5_S3_new", "p_holm >= 0.05"), ("beh", "S5_S4_new", "p_holm >= 0.05"),
              ("A", "A8_plick_13to14_Active", "n_neg_new == n_new and n_pos_new == 0"),
              ("A", "A8_plick_13to14_Passive", "n_pos_new == n_new and n_neg_new == 0"),
              ("A", "A8pre_S2_new_perm", "p_holm_perm_S2 >= 0.05 and p_holm_perm_S1 >= 0.05"),
              ("beh", "S5_P1_new", "n_pos < n_A")])

t4 = "p_lick|T4|"
slide(id="A9", topic="transition T4: day 16 | 17-18", figure="figs_A/A9_T4_day16_to_17-18.png",
      # fix round 2 (12-10, R16): the title states the yoke pair result (Active change − Passive-group change > 0 in every
      # yoke pair), not 'Active licked more and the Passive group less' (one new Active mouse and two previous Passive-group
      # mice changed 0.00); the message keeps the mouse counts; '\n' = break at the ';' (hand line-break nit)
      title_en="Day 16 → 17: back on morphine, the Active − Passive-group (own PR) change in p(lick) was above 0 in "
               "every yoke pair",
      title_kr="16일 → 17일: 모르핀이 돌아오자 Active − Passive 그룹 (own PR) 의 p(lick) 변화 차이가 모든 yoke pair 에서 "
               "0 위였다",
      message_en=f"Days 17 and 18, both cohorts ({P('bsg', t4 + '17|between', 'n_pos', 'i')} of "
                 f"{P('bsg', t4 + '17|between', 'n', 'i')} yoke pairs);\nActive up in "
                 f"{P('bsg', t4 + '17|within_Active', 'n_pos', 'i')} of {P('bsg', t4 + '17|within_Active', 'n', 'i')} mice, "
                 f"Passive group (own PR) down in {P('bsg', t4 + '17|within_Passive', 'n_neg', 'i')} of "
                 f"{P('bsg', t4 + '17|within_Passive', 'n', 'i')}.",
      message_kr=f"17 · 18일, 두 코호트 (yoke pair {P('bsg', t4 + '17|between', 'n', 'i')}개 중 "
                 f"{P('bsg', t4 + '17|between', 'n_pos', 'i')});\nActive {P('bsg', t4 + '17|within_Active', 'n', 'i')}마리 중 "
                 f"{P('bsg', t4 + '17|within_Active', 'n_pos', 'i')}마리 증가, Passive 그룹 (own PR) "
                 f"{P('bsg', t4 + '17|within_Passive', 'n', 'i')}마리 중 {P('bsg', t4 + '17|within_Passive', 'n_neg', 'i')}마리 "
                 f"감소.",
      highlight_en=f"Rule figure, days 16-18 (legend 'Passive group (own PR)'). Amber band over days 17-18. Marks: Active "
                   f"vs Passive group on the change from day 16, yoke-pair exact sign-flip. Both cohorts together: label "
                   f"'change from day 16 higher in Active: {P('bsg', t4 + '17|between', 'n_pos', 'i')} of "
                   f"{P('bsg', t4 + '17|between', 'n', 'i')} yoke pairs on days 17 and 18', one arrow into each day's gap.",
      highlight_kr=f"규칙 그림, 16-18일 (범례 'Passive group (own PR)'). 17-18일 노란 띠. 표시: 16일 대비 변화의 Active vs Passive "
                   f"그룹, yoke pair 정확 sign-flip. 두 코호트 함께: 라벨 'change from day 16 higher in Active: "
                   f"{P('bsg', t4 + '17|between', 'n_pos', 'i')} of {P('bsg', t4 + '17|between', 'n', 'i')} yoke pairs on days 17 "
                   f"and 18', 날마다 틈으로 화살표 하나씩.",
      notes_en=f"{PL_EN} [One cohort, yoke-pair] {tline('T4', 17, 'en')}. {tline('T4', 18, 'en')}. [Within group] "
               f"{tline('T4', 17, 'en', 'within_Active')}; {tline('T4', 17, 'en', 'within_Passive')}; "
               f"{tline('T4', 18, 'en', 'within_Active')}; {tline('T4', 18, 'en', 'within_Passive')}. [Pre-registered, quoted "
               f"as registered] S3 (secondary, new-cohort Active change 16 → 17, one-sample t): mean "
               f"{P('pre', 'S3/new', 'estimate', 'e')}, p {P('pre', 'S3/new', 'p', 'p')}, Holm p "
               f"{P('pre', 'S3/new', 'p_holm', 'p')} - no detectable change at n = {P('pre', 'S3/new', 'n', 'i')} (previous "
               f"cohort mean {P('pre', 'S3/prev', 'estimate', 'e')}, p {P('pre', 'S3/prev', 'p', 'p')}); S4 (new): mean "
               f"{P('pre', 'S4/new', 'estimate', 'e')}, p {P('pre', 'S4/new', 'p', 'p')}. The one-cohort within-Active test "
               f"above is exploratory. [PR and licks/min (frame-sampled Lick_TTL licks, LD-FS), yoke-pair] {other_meas('T4', [17], 'en')}. [★11] "
               f"{star11(t4 + '17|between', 'en', 'bsg')}; {star11(t4 + '18|between', 'en', 'bsg')}; {NOSUB_EN}. "
               f"{H03_POINTER('en')} {SRC_T_EN} " + RULES_EN,
      notes_kr=f"{PL_KR} [한 코호트, yoke pair] {tline('T4', 17, 'kr')}. {tline('T4', 18, 'kr')}. [그룹 안] "
               f"{tline('T4', 17, 'kr', 'within_Active')}; {tline('T4', 17, 'kr', 'within_Passive')}; "
               f"{tline('T4', 18, 'kr', 'within_Active')}; {tline('T4', 18, 'kr', 'within_Passive')}. [사전 등록, 등록된 그대로 "
               f"인용] S3 (보조, 새 코호트 Active 16 → 17 변화, one-sample t): 평균 {P('pre', 'S3/new', 'estimate', 'e')}, p "
               f"{P('pre', 'S3/new', 'p', 'p')}, Holm p {P('pre', 'S3/new', 'p_holm', 'p')} - n = "
               f"{P('pre', 'S3/new', 'n', 'i')} 에서 변화 안 보임 (이전 코호트 평균 {P('pre', 'S3/prev', 'estimate', 'e')}, p "
               f"{P('pre', 'S3/prev', 'p', 'p')}); S4 (새): 평균 {P('pre', 'S4/new', 'estimate', 'e')}, p "
               f"{P('pre', 'S4/new', 'p', 'p')}. 위 한 코호트 Active 검정은 탐색. [PR 과 licks/min (frame-sampled Lick_TTL lick, LD-FS), yoke pair] "
               f"{other_meas('T4', [17], 'kr')}. [★11] {star11(t4 + '17|between', 'kr', 'bsg')}; "
               f"{star11(t4 + '18|between', 'kr', 'bsg')}; {NOSUB_KR}. {H03_POINTER('kr')} {SRC_T_KR} " + RULES_KR,
      claims=[("bsg", t4 + "17|between", "p_head < 0.05 and p_strat < 0.05 and n_pos == n"),
              ("bsg", t4 + "18|between", "p_head < 0.05 and p_strat < 0.05 and n_pos == n"),
              ("dir", "bsg/" + t4 + "17|between", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("dir", "bsg/" + t4 + "18|between", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("bsg", t4 + "17|within_Active", "p_head < 0.05 and effect > 0 and change_median_A_prev > 0 and change_median_A_new > 0"),
              ("bsg", t4 + "17|within_Passive", "p_head < 0.05 and effect < 0 and change_median_P_prev < 0 and change_median_P_new < 0")])

# ================================================================================================ A9t1 pre-registered I13 test 1
# deck v3 (12-11, audit H03; slide C of deck\PI_ADD_TRANSITIONS_20261210\slide_specs.json): the only pre-registered I13
# test that passed; cohort panels = the pre-registered exact Mann-Whitney (quoted + recomputed), both cohorts = the
# yoke-pair sign-flip (new here, exploratory, NOT pre-registered; tests_A.csv A9t1_*)
def t1(comp, coh, evar, col, code, k=5, meas="lick_LD-PY"):
    return R(T1T, {"variant": "main", "comparison": comp, "cohort": coh, "evar": evar, "k": k, "measure": meas}, col, code)


def rid_of(ph):
    """the registry id inside one {{reg:...}} placeholder (for a claim on a registered number)"""
    m = PH_RE.fullmatch(ph)
    assert m and m.group(1) == "reg", ph
    return m.group(2)


def mk(slide_id, panel, col, field="mark", code="s"):
    return P("mk", f"{slide_id}|{panel}|{col}", field, code)


T1C = ("16 → 17 first 5 min", "16 → 17 last 5 min", "17 → 18 first 5 min", "17 → 18 last 5 min")
_c_ctrl_e, _c_ctrl_l = t1("17->18", "current", "cap780", "dEarly_log2_p", "p"), t1("17->18", "current", "cap780", "dLate_log2_p", "p")
slide(id="A9t1", topic="pre-registered I13 test 1, 16 -> 17 (audit H03, slide C)", figure="figs_A/A9t1_I13_test1.png",
      title_en="Pre-registered I13 test 1: at day 16 → 17 the change in licks (first and last 5 min) split Active from "
               "the Passive group (own PR)",
      title_kr="사전 등록 I13 test 1: 16 → 17일에 lick 변화 (처음 · 마지막 5분) 가 Active 와 Passive 그룹 (own PR) 을 갈랐다",
      # fix 1 (12-11, must_fix of all four checkers): the no-switch control 17 -> 18 ALSO splits in its first 5 min in
      # the previous (* / *) and both-cohorts (**) panels (audit W03 withdrawn); only the new cohort's control is ns
      message_en=f"New cohort: all {P('A', 'A9t1_16to17_first_Active', 'n_new', 'i')} Active up, all "
                 f"{P('A', 'A9t1_16to17_first_Passive', 'n_new', 'i')} Passive-group mice down; the no-switch 17 → 18 first "
                 f"5 min split too (previous, both).",
      message_kr=f"새 코호트: Active {P('A', 'A9t1_16to17_first_Active', 'n_new', 'i')}마리 모두 증가, Passive 그룹 "
                 f"{P('A', 'A9t1_16to17_first_Passive', 'n_new', 'i')}마리 모두 감소; 전환 없는 17 → 18도 처음 5분은 갈림 "
                 f"(이전 · 두 코호트).",
      highlight_en="Rule figure, columns 16 → 17 first / last 5 min and 17 → 18 first / last 5 min (control: no reward "
                   "change), y = change in licks from the day before (log2 ratio, ticks as × ratios; legend 'Passive "
                   "group (own PR)'). Amber band over the two 16 → 17 columns. Marks: cohort panels = the pre-registered "
                   "exact Mann-Whitney, BH over the 2 windows of a day pair; both cohorts = the yoke-pair exact sign-flip, "
                   "BH over the panel's 4 columns. "
                   f"New cohort: label 'pre-registered: all 4 Active above all 4 Passive-group mice, both windows', arrows "
                   f"into the gaps of both 16 → 17 windows; both cohorts together (the part specific to the switch = the "
                   f"last 5 min): label 'last 5 min, Active above its partner(s): "
                   f"{P('A', 'A9t1_16to17_last_AvsP', 'n_pos', 'i')} of {P('A', 'A9t1_16to17_last_AvsP', 'n_families', 'i')} "
                   f"yoke pairs at 16 → 17; no detectable split at 17 → 18 ({P('A', 'A9t1_17to18_last_AvsP', 'n_pos', 'i')} of "
                   f"{P('A', 'A9t1_17to18_last_AvsP', 'n_families', 'i')})', arrows into the two last-5-min gaps.",
      highlight_kr="규칙 그림, 칸 16 → 17 처음 / 마지막 5분, 17 → 18 처음 / 마지막 5분 (대조: 보상 안 바뀜), y = 전날 대비 lick "
                   "변화 (log2 비, 눈금은 × 비; 범례 'Passive group (own PR)'). 16 → 17 두 칸 노란 띠. 표시: 코호트 칸 = "
                   "사전 등록 정확 Mann-Whitney, 한 날 쌍의 두 창에 BH; 두 코호트 = yoke pair 정확 sign-flip, 그 칸의 4칸 "
                   f"모두에 BH. 새 코호트: 라벨 "
                   f"'pre-registered: all 4 Active above all 4 Passive-group mice, both windows' 와 16 → 17 두 창의 틈으로 화살표; "
                   f"두 코호트 함께 (전환에 특이적인 것 = 마지막 5분): 라벨 'last 5 min, Active above its partner(s): "
                   f"{P('A', 'A9t1_16to17_last_AvsP', 'n_pos', 'i')} of {P('A', 'A9t1_16to17_last_AvsP', 'n_families', 'i')} "
                   f"yoke pairs at 16 → 17; no detectable split at 17 → 18 ({P('A', 'A9t1_17to18_last_AvsP', 'n_pos', 'i')} of "
                   f"{P('A', 'A9t1_17to18_last_AvsP', 'n_families', 'i')})' 와 두 마지막 5분 틈으로 화살표.",
      notes_en=f"[Test] pre-registered I13 transition test 1 (analysis/posthoc_plan/TRANSITION_EARLY_LATE_PROPOSAL_20261127.md, "
               f"test 1; fixed 11-28, before the day-15 data: k = 5, LD-PY, new cohort 0-910 s): day 16 (natural reward) → "
               f"17 (morphine), Active vs Passive group (own PR); per mouse change = log2((day-17 licks + 0.5) / (day-16 "
               f"licks + 0.5)) in the first 5 min and in the last 5 min; exact two-sided Mann-Whitney (with 4 vs 4 mice, "
               f"complete separation is the smallest possible p). Run once on day 17 (user 11-30) and again after day 18 "
               f"(identical values). [New cohort, pre-registered main window 0-910 s] first 5 min: median Active "
               f"{t1('16->17', 'current', 'own', 'dEarly_log2_medA', 'e')} vs Passive group "
               f"{t1('16->17', 'current', 'own', 'dEarly_log2_medP', 'e')}, AUC {t1('16->17', 'current', 'own', 'dEarly_log2_auc', 'f2')}, "
               f"p {t1('16->17', 'current', 'own', 'dEarly_log2_p', 'p')}; last 5 min: "
               f"{t1('16->17', 'current', 'own', 'dLate_log2_medA', 'e')} vs {t1('16->17', 'current', 'own', 'dLate_log2_medP', 'e')}, "
               f"AUC {t1('16->17', 'current', 'own', 'dLate_log2_auc', 'f2')}, p {t1('16->17', 'current', 'own', 'dLate_log2_p', 'p')} "
               f"(every Active mouse up, every Passive-group mouse down, both windows). [Figure window 0-780 s = the "
               f"pre-registered 780-s sensitivity, the one window of all three panels] new cohort AUC "
               f"{t1('16->17', 'current', 'cap780', 'dEarly_log2_auc', 'f2')} / {t1('16->17', 'current', 'cap780', 'dLate_log2_auc', 'f2')}, "
               f"p {t1('16->17', 'current', 'cap780', 'dEarly_log2_p', 'p')} / {t1('16->17', 'current', 'cap780', 'dLate_log2_p', 'p')}; "
               f"previous cohort AUC {t1('16->17', 'previous', 'cap780', 'dEarly_log2_auc', 'f2')} (p "
               f"{t1('16->17', 'previous', 'cap780', 'dEarly_log2_p', 'p')}) / {t1('16->17', 'previous', 'cap780', 'dLate_log2_auc', 'f2')} "
               f"(p {t1('16->17', 'previous', 'cap780', 'dLate_log2_p', 'p')}). [Control 17 → 18, reward unchanged] new cohort "
               f"AUC {t1('17->18', 'current', 'cap780', 'dEarly_log2_auc', 'f2')} (p {_c_ctrl_e}) / "
               f"{t1('17->18', 'current', 'cap780', 'dLate_log2_auc', 'f2')} (p {_c_ctrl_l}); previous cohort "
               f"{t1('17->18', 'previous', 'cap780', 'dEarly_log2_auc', 'f2')} (p {t1('17->18', 'previous', 'cap780', 'dEarly_log2_p', 'p')}) / "
               f"{t1('17->18', 'previous', 'cap780', 'dLate_log2_auc', 'f2')} (p {t1('17->18', 'previous', 'cap780', 'dLate_log2_p', 'p')}). "
               f"The previous cohort splits on the no-switch pair too, and the test was built on that cohort, so it is not "
               f"a replication. In the new cohort, k = 3 with LD-CNT licks also splits the 17 → 18 first window (p "
               f"{t1('17->18', 'current', 'own', 'dEarly_log2_p', 'p', k=3, meas='lick_LD-CNT')}), so the part specific to the "
               f"switch is the last 5 min. [Both cohorts together, yoke pairs - new here, exploratory, NOT pre-registered] "
               f"exact sign-flip on yoke-pair d (Active change − mean change of its Passive-group partner(s)), 0-780 s: 16 → 17 "
               f"first 5 min {fam_s('A', 'A9t1_16to17_first_AvsP')}; last 5 min {fam_s('A', 'A9t1_16to17_last_AvsP')}; 17 → 18 "
               f"first 5 min {fam_s('A', 'A9t1_17to18_first_AvsP')}; last 5 min {fam_s('A', 'A9t1_17to18_last_AvsP')}. Within "
               f"group, 16 → 17: Active first 5 min {wit_s('A', 'A9t1_16to17_first_Active', 'Active')}, last 5 min "
               f"{wit_s('A', 'A9t1_16to17_last_Active', 'Active')}; Passive group first 5 min "
               f"{wit_s('A', 'A9t1_16to17_first_Passive', 'Passive')}, last 5 min {wit_s('A', 'A9t1_16to17_last_Passive', 'Passive')}. "
               f"[Pre-registered test 2 (H2 memory index)] not supported - numbers on the day-15 slide. [Caveats] Not blind: "
               f"the user chose on 11-30 to see the per-mouse 16 → 17 changes and to run the test on day 17. The "
               f"late-minus-early group difference vanishes when aligned to drops (new cohort AUC "
               f"{R(C4, {'cohort': 'current', 'pair': '16->17'}, 'DiD_auc', 'f2')} → "
               f"{R(C4, {'cohort': 'current', 'pair': '16->17'}, 'DiD_adj_auc', 'f2')}, I13_followup/I13-08/tables/"
               f"C4_reward_alignment_DiD.csv), which is why the plan tests the two windows separately. Re-exposure, not "
               f"reinstatement (no extinction). [★11 intake] drops in the first 780 s, day 16 "
               f"{fam_s('beh', 'S7_drops780_d16_AvsP')}; day 17 {fam_s('beh', 'S7_drops780_d17_AvsP')}: {NOSUB_EN}. [Marks on "
               f"the plot] cohort panels = the pre-registered exact Mann-Whitney (Active vs Passive group), BH over the 2 "
               f"windows of a day pair; both cohorts = the yoke-pair sign-flip, BH over the panel's 4 columns "
               f"(16 → 17 and the 17 → 18 control, first and last 5 min): new cohort 16 → 17 "
               f"{mk('A9t1', 'new', T1C[0])} / {mk('A9t1', 'new', T1C[1])}, 17 → 18 {mk('A9t1', 'new', T1C[2])} / "
               f"{mk('A9t1', 'new', T1C[3])}; previous 16 → 17 {mk('A9t1', 'prev', T1C[0])} / {mk('A9t1', 'prev', T1C[1])}, "
               f"17 → 18 {mk('A9t1', 'prev', T1C[2])} / {mk('A9t1', 'prev', T1C[3])}; both cohorts 16 → 17 "
               f"{mk('A9t1', 'both', T1C[0])} (q {mk('A9t1', 'both', T1C[0], 'p', 'p')}) / {mk('A9t1', 'both', T1C[1])} (q "
               f"{mk('A9t1', 'both', T1C[1], 'p', 'p')}), 17 → 18 {mk('A9t1', 'both', T1C[2])} (q "
               f"{mk('A9t1', 'both', T1C[2], 'p', 'p')}) / {mk('A9t1', 'both', T1C[3])} (q {mk('A9t1', 'both', T1C[3], 'p', 'p')}) "
               f"(every mark recomputed by check_A.py; matching the slide plan's deck/PI_ADD_TRANSITIONS_20261210/"
               f"marks_pvalues.csv in every panel, asserted in figs_A.py). [n] 16 → 17: 21 mice (previous 6 Active + 7 Passive group, new "
               f"4 + 4), 9 yoke pairs. [Source] I13_preregistered/test1/tables/tests_active_vs_passive.csv (variant main, k 5, "
               f"lick_LD-PY; the new cohort's own window = 0-910 s, the 780-s variant = 0-780 s) and pair_values_per_mouse.csv (figure values); tests_A.csv "
               f"(A9t1_*, compute_A.py); I13_followup/I13-08/tables/C4_reward_alignment_DiD.csv; COMBINED/"
               f"PI_ONE_COHORT_20261209/behaviour/tests.csv (S7_*); deck/PI_ADD_TRANSITIONS_20261210 (slide plan). " + RULES_EN,
      notes_kr=f"[검정] 사전 등록 I13 전환 test 1 (analysis/posthoc_plan/TRANSITION_EARLY_LATE_PROPOSAL_20261127.md, test 1; "
               f"11-28 에, 15일 자료 전에 고정: k = 5, LD-PY, 새 코호트 0-910 s): 16일 (natural reward) → 17일 (모르핀), Active vs "
               f"Passive 그룹 (own PR); 쥐마다 변화 = log2((17일 lick + 0.5) / (16일 lick + 0.5)), 처음 5분과 마지막 5분; 정확 "
               f"양측 Mann-Whitney (4 대 4 에서는 완전 분리가 가장 작은 p). 17일에 한 번 (사용자 11-30), 18일 뒤 다시 (값 일치). "
               f"[새 코호트, 사전 등록 주 창 0-910 s] 처음 5분: 중앙값 Active {t1('16->17', 'current', 'own', 'dEarly_log2_medA', 'e')} "
               f"vs Passive 그룹 {t1('16->17', 'current', 'own', 'dEarly_log2_medP', 'e')}, AUC "
               f"{t1('16->17', 'current', 'own', 'dEarly_log2_auc', 'f2')}, p {t1('16->17', 'current', 'own', 'dEarly_log2_p', 'p')}; "
               f"마지막 5분: {t1('16->17', 'current', 'own', 'dLate_log2_medA', 'e')} vs "
               f"{t1('16->17', 'current', 'own', 'dLate_log2_medP', 'e')}, AUC {t1('16->17', 'current', 'own', 'dLate_log2_auc', 'f2')}, "
               f"p {t1('16->17', 'current', 'own', 'dLate_log2_p', 'p')} (두 창 모두 모든 Active 쥐 증가, 모든 Passive 그룹 쥐 "
               f"감소). [그림 창 0-780 s = 사전 등록 780-s 민감도, 세 칸 모두 이 창] 새 코호트 AUC "
               f"{t1('16->17', 'current', 'cap780', 'dEarly_log2_auc', 'f2')} / {t1('16->17', 'current', 'cap780', 'dLate_log2_auc', 'f2')}, "
               f"p {t1('16->17', 'current', 'cap780', 'dEarly_log2_p', 'p')} / {t1('16->17', 'current', 'cap780', 'dLate_log2_p', 'p')}; "
               f"이전 코호트 AUC {t1('16->17', 'previous', 'cap780', 'dEarly_log2_auc', 'f2')} (p "
               f"{t1('16->17', 'previous', 'cap780', 'dEarly_log2_p', 'p')}) / {t1('16->17', 'previous', 'cap780', 'dLate_log2_auc', 'f2')} "
               f"(p {t1('16->17', 'previous', 'cap780', 'dLate_log2_p', 'p')}). [대조 17 → 18, 보상 안 바뀜] 새 코호트 AUC "
               f"{t1('17->18', 'current', 'cap780', 'dEarly_log2_auc', 'f2')} (p {_c_ctrl_e}) / "
               f"{t1('17->18', 'current', 'cap780', 'dLate_log2_auc', 'f2')} (p {_c_ctrl_l}); 이전 코호트 "
               f"{t1('17->18', 'previous', 'cap780', 'dEarly_log2_auc', 'f2')} (p {t1('17->18', 'previous', 'cap780', 'dEarly_log2_p', 'p')}) / "
               f"{t1('17->18', 'previous', 'cap780', 'dLate_log2_auc', 'f2')} (p {t1('17->18', 'previous', 'cap780', 'dLate_log2_p', 'p')}). "
               f"이전 코호트는 전환 없는 쌍에서도 갈리고 검정이 그 코호트로 만들어졌으므로 재현이 아님. 새 코호트에서 k = 3 과 LD-CNT "
               f"lick 이면 17 → 18 처음 창도 갈림 (p {t1('17->18', 'current', 'own', 'dEarly_log2_p', 'p', k=3, meas='lick_LD-CNT')}) "
               f"→ 전환에만 특이적인 것은 마지막 5분. [두 코호트 함께, yoke pair - 여기서 새로, 탐색, 사전 등록 아님] yoke pair d "
               f"(Active 변화 − 그 Passive 그룹 짝 변화 평균) 의 정확 sign-flip, 0-780 s: 16 → 17 처음 5분 "
               f"{fam_s('A', 'A9t1_16to17_first_AvsP', 'kr')}; 마지막 5분 {fam_s('A', 'A9t1_16to17_last_AvsP', 'kr')}; 17 → 18 처음 "
               f"5분 {fam_s('A', 'A9t1_17to18_first_AvsP', 'kr')}; 마지막 5분 {fam_s('A', 'A9t1_17to18_last_AvsP', 'kr')}. 그룹 안, "
               f"16 → 17: Active 처음 5분 {wit_s('A', 'A9t1_16to17_first_Active', 'Active', 'kr')}, 마지막 5분 "
               f"{wit_s('A', 'A9t1_16to17_last_Active', 'Active', 'kr')}; Passive 그룹 처음 5분 "
               f"{wit_s('A', 'A9t1_16to17_first_Passive', 'Passive', 'kr')}, 마지막 5분 "
               f"{wit_s('A', 'A9t1_16to17_last_Passive', 'Passive', 'kr')}. [사전 등록 test 2 (H2 memory index)] 지지 안 됨 - "
               f"숫자는 15일 슬라이드. [주의] 맹검 아님: 사용자가 11-30 에 쥐별 16 → 17 변화를 보고 17일에 검정하기로 함. 마지막 − "
               f"처음 그룹 차이는 drop 에 맞추면 사라짐 (새 코호트 AUC {R(C4, {'cohort': 'current', 'pair': '16->17'}, 'DiD_auc', 'f2')} "
               f"→ {R(C4, {'cohort': 'current', 'pair': '16->17'}, 'DiD_adj_auc', 'f2')}, I13_followup/I13-08/tables/"
               f"C4_reward_alignment_DiD.csv) → 계획은 두 창을 따로 검정. Re-exposure 이지 reinstatement 아님 (소거 없음). [★11 섭취] "
               f"처음 780 s drop, 16일 {fam_s('beh', 'S7_drops780_d16_AvsP', 'kr')}; 17일 {fam_s('beh', 'S7_drops780_d17_AvsP', 'kr')}: "
               f"{NOSUB_KR}. [그림의 표시] 코호트 칸 = 사전 등록 정확 Mann-Whitney (Active vs Passive 그룹), 한 날 쌍의 창 2개에 BH; "
               f"두 코호트 = yoke pair sign-flip, 그 칸의 4칸 모두에 BH (16 → 17 과 17 → 18 대조, 처음 · 마지막 5분): 새 코호트 "
               f"16 → 17 {mk('A9t1', 'new', T1C[0])} / {mk('A9t1', 'new', T1C[1])}, "
               f"17 → 18 {mk('A9t1', 'new', T1C[2])} / {mk('A9t1', 'new', T1C[3])}; 이전 16 → 17 {mk('A9t1', 'prev', T1C[0])} / "
               f"{mk('A9t1', 'prev', T1C[1])}, 17 → 18 {mk('A9t1', 'prev', T1C[2])} / {mk('A9t1', 'prev', T1C[3])}; 두 코호트 16 → 17 "
               f"{mk('A9t1', 'both', T1C[0])} (q {mk('A9t1', 'both', T1C[0], 'p', 'p')}) / {mk('A9t1', 'both', T1C[1])} (q "
               f"{mk('A9t1', 'both', T1C[1], 'p', 'p')}), 17 → 18 {mk('A9t1', 'both', T1C[2])} (q "
               f"{mk('A9t1', 'both', T1C[2], 'p', 'p')}) / {mk('A9t1', 'both', T1C[3])} (q {mk('A9t1', 'both', T1C[3], 'p', 'p')}) (표시는 "
               f"모두 check_A.py 가 다시 계산; 모든 칸이 슬라이드 계획의 deck/PI_ADD_TRANSITIONS_20261210/marks_pvalues.csv 와 일치, "
               f"figs_A.py 에서 assert). [n] 16 → 17: 쥐 21 (이전 Active 6 + Passive 그룹 7, 새 4 + 4), yoke pair 9. [출처] "
               f"I13_preregistered/test1/tables/tests_active_vs_passive.csv (variant main, k 5, lick_LD-PY; 새 코호트 자기 창 = 0-910 s, "
               f"780-s 변형 = 0-780 s) 와 pair_values_per_mouse.csv (그림 값); tests_A.csv (A9t1_*, compute_A.py); I13_followup/I13-08/tables/"
               f"C4_reward_alignment_DiD.csv; COMBINED/PI_ONE_COHORT_20261209/behaviour/tests.csv (S7_*); deck/"
               f"PI_ADD_TRANSITIONS_20261210 (슬라이드 계획). " + RULES_KR,
      claims=[("A", "A9t1_16to17_first_Active", "n_pos_new == n_new and n_neg_new == 0"),
              ("A", "A9t1_16to17_last_Active", "n_pos_new == n_new and n_neg_new == 0"),
              ("A", "A9t1_16to17_first_Passive", "n_neg_new == n_new and n_pos_new == 0"),
              ("A", "A9t1_16to17_last_Passive", "n_neg_new == n_new and n_pos_new == 0"),
              ("A", "A9t1_16to17_first_AvsP", "n_pos == n_families and p_signflip < 0.05"),
              # fix 1: the message's control clause (previous cohort and both cohorts split on 17 -> 18 first 5 min;
              # the new cohort's control ns) and the figure label (16 -> 17 last 5 min marked, 17 -> 18 last 5 min ns)
              ("reg", rid_of(t1("17->18", "previous", "cap780", "dEarly_log2_p", "p")), "value < 0.05"),
              ("mk", "A9t1|prev|17 → 18 first 5 min", "p < 0.05"), ("mk", "A9t1|both|17 → 18 first 5 min", "p < 0.05"),
              ("mk", "A9t1|both|16 → 17 last 5 min", "p < 0.05"), ("mk", "A9t1|both|17 → 18 last 5 min", "p >= 0.05"),
              ("A", "A9t1_16to17_last_AvsP", "n_pos >= n_families - 1"),
              ("reg", rid_of(_c_ctrl_e), "value >= 0.05"), ("reg", rid_of(_c_ctrl_l), "value >= 0.05")])

# ================================================================================================ A9m 16 -> 17 minute by minute
slide(id="A9m", topic="transition 16 -> 17 minute by minute (TRANSITION_MINUTES)",
      figure="figs_A/A9m_T4_minutes_16to17.png",
      title_en="Day 16 → 17, minute by minute: the Passive group (own PR) licks/min fell below day 16 from minute 1; "
               "Active licks/min rose later",
      title_kr="16일 → 17일, 분 단위: 모르핀이 돌아오자 Passive 그룹 (own PR) 의 licks/min 은 1분부터 자기 16일보다 "
               "줄었고, Active 는 2분 뒤에 늘었다",
      message_en=f"Largest gap in minute {P('mpk', 'T4', 'peak_minute', 'i')} (Active higher in "
                 f"{P('mpk', 'T4', 'peak_n_pos', 'i')} of {P('mpk', 'T4', 'n_families', 'i')} yoke pairs); in minutes 3-13 "
                 f"Active higher in {P('min', 'T4_RS_AvsP', 'n_pos', 'i')} of {P('min', 'T4_RS_AvsP', 'n_families', 'i')} too.",
      message_kr=f"차이는 {P('mpk', 'T4', 'peak_minute', 'i')}분에 가장 큼 (yoke pair {P('mpk', 'T4', 'n_families', 'i')}개 중 "
                 f"{P('mpk', 'T4', 'peak_n_pos', 'i')}개에서 Active 가 높음); 3-13분에도 "
                 f"{P('min', 'T4_RS_AvsP', 'n_families', 'i')}개 중 {P('min', 'T4_RS_AvsP', 'n_pos', 'i')}개.",
      highlight_en=f"Time-course rule (rule 11; legend 'Passive group (own PR)'): change in licks/min per minute against day "
                   f"16. Light amber band on minutes 1-2. Marks: the two windows (minutes 1-2, 3-13), yoke-pair exact "
                   f"sign-flip (black), and the change inside each group from day 16, exact Wilcoxon signed-rank (red = "
                   f"Active, blue = Passive group; the title's claims), in every panel. Both cohorts together: label "
                   f"'largest gap: minute "
                   f"{P('mpk', 'T4', 'peak_minute', 'i')}, Active higher in {P('mpk', 'T4', 'peak_n_pos', 'i')} of "
                   f"{P('mpk', 'T4', 'n_families', 'i')} yoke pairs; minutes 3-13: higher in {P('min', 'T4_RS_AvsP', 'n_pos', 'i')} "
                   f"of {P('min', 'T4_RS_AvsP', 'n_families', 'i')} yoke pairs too', arrow from below into the minute-1 gap.",
      highlight_kr=f"시간 곡선 규칙 (규칙 11; 범례 'Passive group (own PR)'): 16일 대비 분마다 licks/min 변화. 1-2분 옅은 노란 띠. "
                   f"표시: 두 창 (1-2분, 3-13분), yoke pair 정확 sign-flip (검정) 과 16일 대비 그룹 안 변화, 정확 Wilcoxon "
                   f"signed-rank (빨강 = Active, 파랑 = Passive 그룹; 제목의 주장), 모든 칸. 두 코호트 함께: 라벨 'largest gap: "
                   f"minute "
                   f"{P('mpk', 'T4', 'peak_minute', 'i')}, Active higher in {P('mpk', 'T4', 'peak_n_pos', 'i')} of "
                   f"{P('mpk', 'T4', 'n_families', 'i')} yoke pairs; minutes 3-13: higher in {P('min', 'T4_RS_AvsP', 'n_pos', 'i')} "
                   f"of {P('min', 'T4_RS_AvsP', 'n_families', 'i')} yoke pairs too', 아래에서 1분 틈으로 화살표.",
      notes_en=f"{min_notes('T4', within=True)} {star11('S7_drops780_d17_AvsP')} {MIN_SRC_EN} " + RULES_EN,
      notes_kr=f"{min_notes('T4', 'kr', within=True)} {star11('S7_drops780_d17_AvsP', 'kr')} {MIN_SRC_KR} " + RULES_KR,
      claims=[("min", "T4_E2_AvsP", "p_signflip < 0.05 and n_pos == n_families"),
              ("min", "T4_RS_AvsP", "p_signflip < 0.05 and n_pos == n_families"),
              ("mpk", "T4", "peak_minute <= 2 and peak_effect > 0 and peak_n_pos == n_families"),
              ("min", "T4_E2_Passive", "p_wilcoxon < 0.05 and effect < 0 and effect_prev < 0 and effect_new < 0"),
              ("min", "T4_E2_Active", "p_wilcoxon >= 0.05"),
              ("min", "T4_RS_Active", "p_wilcoxon < 0.05 and effect > 0")])

# ================================================================================================ A10 day 14 first 2 min
a10 = "A10_"
slide(id="A10", topic="day 13 -> 14 minute by minute (TRANSITION_MINUTES; the I13-10 ratio form in the notes)",
      figure="figs_A/A10_T3_minutes_13to14.png",
      title_en="Day 13 → 14, licks/min by minute: no detectable Active − Passive-group (own PR) gap in minutes 1-2, a "
               "lower Active change after",
      title_kr="13일 → 14일, 분 단위: 1-2분에는 Active − Passive 그룹 (own PR) 차이가 보이지 않았고, 2분 뒤에는 Active 의 "
               "licks/min 변화가 더 낮았다",
      message_en=f"Minutes 3-13: change vs day 13 lower in Active in {P('min', 'T3_RS_AvsP', 'n_neg', 'i')} of "
                 f"{P('min', 'T3_RS_AvsP', 'n_families', 'i')} yoke pairs (largest gap in minute "
                 f"{P('mpk', 'T3', 'peak_minute', 'i')}).",
      message_kr=f"3-13분: 13일 대비 변화가 yoke pair {P('min', 'T3_RS_AvsP', 'n_families', 'i')}개 중 "
                 f"{P('min', 'T3_RS_AvsP', 'n_neg', 'i')}개에서 Active 가 더 낮음 (차이는 {P('mpk', 'T3', 'peak_minute', 'i')}분에 "
                 f"가장 큼).",
      highlight_en=f"Time-course rule (rule 11; legend 'Passive group (own PR)'): change in licks/min per minute against day "
                   f"13. Light amber band on minutes 3-13. Marks: the two windows (minutes 1-2, 3-13), yoke-pair exact "
                   f"sign-flip, in every panel. Both cohorts together: label 'minutes 3-13: change lower in Active in "
                   f"{P('min', 'T3_RS_AvsP', 'n_neg', 'i')} of {P('min', 'T3_RS_AvsP', 'n_families', 'i')} yoke pairs (largest "
                   f"gap: minute {P('mpk', 'T3', 'peak_minute', 'i')}, {P('mpk', 'T3', 'peak_n_neg', 'i')} of "
                   f"{P('mpk', 'T3', 'n_families', 'i')})', arrow from below into the gap at that minute. The new cohort's "
                   f"4-mouse interval runs beyond the y axis at the last minutes (drawn cut at the axis).",
      highlight_kr=f"시간 곡선 규칙 (규칙 11; 범례 'Passive group (own PR)'): 13일 대비 분마다 licks/min 변화. 3-13분 옅은 노란 띠. "
                   f"표시: 두 창 (1-2분, 3-13분), yoke pair 정확 sign-flip, 모든 칸. 두 코호트 함께: 라벨 'minutes 3-13: change "
                   f"lower in Active in {P('min', 'T3_RS_AvsP', 'n_neg', 'i')} of {P('min', 'T3_RS_AvsP', 'n_families', 'i')} yoke "
                   f"pairs (largest gap: minute {P('mpk', 'T3', 'peak_minute', 'i')}, {P('mpk', 'T3', 'peak_n_neg', 'i')} of "
                   f"{P('mpk', 'T3', 'n_families', 'i')})', 아래에서 그 분의 틈으로 화살표. 새 코호트의 쥐 4마리 구간은 마지막 "
                   f"몇 분에 y 축 밖으로 나감 (축에서 자름).",
      notes_en=f"{min_notes('T3')} [Control 12 → 13 (no reward change)] the two windows: minutes 1-2 "
               f"{fam_min('PL_E2_AvsP', 'licks/min')}; minutes 3-13 {fam_min('PL_RS_AvsP', 'licks/min')}; largest |d|: "
               f"{peak_line('PL')}. {MIN_SRC_EN} "
               f"[Ratio form, I13-10 (not drawn)] the user (11-30): on day 14 do mice start with the day-13 rule and then "
               f"realise? [Measure of the ratio form, EXPLORATORY] per mouse e2 = log2((day-14 licks in 0-2 min + 0.5) / (day-13 licks in 0-2 min + "
               f"0.5)); r2 = this ratio for the rest of the window (2 min to 780 s); D2 = e2 − r2. Licks = LD-PY (every "
               f"logged lick; contacts never), early window from -1 s (start licks), both cohorts 0-780 s (the sealed "
               f"between-cohort window; I13-10 used 0-910 s for the new cohort - its counts were reproduced exactly with "
               f"its windows before use, asserted in compute_A.py). [One cohort, yoke-pair] rest (after minute 2): "
               f"{fam('A', a10 + 'r2_13to14_AvsP', 'log2')}. First 2 min: {fam('A', a10 + 'e2_13to14_AvsP', 'log2')}. "
               f"First 2 min minus rest (D2 = e2 − r2): {fam_s('A', a10 + 'D2_13to14_AvsP')}. [Within group] first 2 min "
               f"(Active median "
               f"×{P('A', a10 + 'e2_13to14_Active', 'effect_median', 'x2')} = 2^median log2; "
               f"mean {P('A', a10 + 'e2_13to14_Active', 'effect', 'e')} log2): "
               f"{wit('A', a10 + 'e2_13to14_Active', 'Active', 'log2')}; rest: "
               f"{wit('A', a10 + 'r2_13to14_Active', 'Active', 'log2')} - not detectable pooled; carried by the new cohort (all "
               f"{P('A', a10 + 'r2_13to14_Active', 'n_new', 'i')} down, median ×"
               f"{P('A', a10 + 'r2_13to14_Active', 'median_new', 'x2')}; previous median ×"
               f"{P('A', a10 + 'r2_13to14_Active', 'median_prev', 'x2')}); D2: "
               f"{wit_s('A', a10 + 'D2_13to14_Active', 'Active')}. Passive group (own PR), first 2 min: "
               f"{wit_s('A', a10 + 'e2_13to14_Passive', 'Passive')}; rest {wit_s('A', a10 + 'r2_13to14_Passive', 'Passive')} "
               f"(it rose from the start and rose more later). [Day 15 against day 13] rest: "
               f"{wit('A', a10 + 'r2_13to15_Active', 'Active', 'log2')}; D2: "
               f"{wit_s('A', a10 + 'D2_13to15_Active', 'Active')}; yoke-pair rest {fam_s('A', a10 + 'r2_13to15_AvsP')}. "
               f"[Reading] the user's idea holds in its yoke-pair form in both cohorts after minute 2; the within-Active "
               f"'first 2 min like day 13, then fall' shape is the new cohort's on day 14 and the previous cohort's on day "
               f"15 (its day 14 followed a longer break than the new cohort's, I13-10; the day-15 rest change is "
               f"above). First minutes of every PR day are cheap (requirement 1, "
               f"2, 3 ...). [★11] day 13 drops Active {P('beh', 'S6_drops780_d13_AvsP', 'median_A', 'm')} vs Passive "
               f"group {P('beh', 'S6_drops780_d13_AvsP', 'median_P', 'm')} (medians); yoke-pair A − P "
               f"{P('beh', 'S6_drops780_d13_AvsP', 'effect', 'e')}, {P('beh', 'S6_drops780_d13_AvsP', 'n_pos', 'i')} of "
               f"{P('beh', 'S6_drops780_d13_AvsP', 'n_families', 'i')} yoke pairs, sign-flip p "
               f"{P('beh', 'S6_drops780_d13_AvsP', 'p_signflip', 'pf')}; {NOSUB_EN}. {H12_M14('en')} {H06('en')} [n] 9 "
               f"yoke pairs (6099 white died after day 13); 21 mice. [Source] I13_preregistered/data licks.csv + "
               f"sessions.csv (frozen build); code deck/pi_final_v3/code/compute_A.py; tests_A.csv. " + RULES_EN,
      notes_kr=f"{min_notes('T3', 'kr')} [대조 12 → 13 (보상 안 바뀜)] 두 창: 1-2분 {fam_min('PL_E2_AvsP', 'licks/min', 'kr')}; "
               f"3-13분 {fam_min('PL_RS_AvsP', 'licks/min', 'kr')}; |d| 가장 큰 분: {peak_line('PL', 'kr')}. {MIN_SRC_KR} "
               f"[비율 형태, I13-10 (그리지 않음)] 사용자 (11-30): 14일에 쥐가 처음에는 13일 규칙대로 하다가 알아채는가? [비율 형태의 "
               f"측정, 탐색] 쥐마다 e2 = log2((14일 0-2분 lick + 0.5) / (13일 0-2분 lick + 0.5)); r2 = 창의 나머지 (2분 ~ 780 s) 로 계산; D2 = e2 − "
               f"r2. Lick = LD-PY (기록된 모든 lick; contact 는 안 씀), 처음 창은 -1 s 부터 (시작 lick), 두 코호트 모두 0-780 s "
               f"(봉인된 코호트 사이 창; I13-10 은 새 코호트에 0-910 s - 그 창으로 I13-10 개수를 정확히 재현한 뒤 사용, "
               f"compute_A.py 에서 assert). [한 코호트, yoke pair] 나머지 (2분 뒤): {fam('A', a10 + 'r2_13to14_AvsP', 'log2', 'kr')}. "
               f"처음 2분: {fam('A', a10 + 'e2_13to14_AvsP', 'log2', 'kr')}. 처음 2분 − 나머지 (D2 = e2 − r2): "
               f"{fam_s('A', a10 + 'D2_13to14_AvsP', 'kr')}. [그룹 안] 처음 2분 (Active 중앙값 "
               f"×{P('A', a10 + 'e2_13to14_Active', 'effect_median', 'x2')} = 2^(log2 중앙값); "
               f"평균 {P('A', a10 + 'e2_13to14_Active', 'effect', 'e')} log2): "
               f"{wit('A', a10 + 'e2_13to14_Active', 'Active', 'log2', 'kr')}; 나머지: "
               f"{wit('A', a10 + 'r2_13to14_Active', 'Active', 'log2', 'kr')} - 합치면 보이지 않음; 새 코호트가 만듦 ("
               f"{P('A', a10 + 'r2_13to14_Active', 'n_new', 'i')}마리 모두 감소, 중앙값 ×"
               f"{P('A', a10 + 'r2_13to14_Active', 'median_new', 'x2')}; 이전 중앙값 ×"
               f"{P('A', a10 + 'r2_13to14_Active', 'median_prev', 'x2')}); D2: "
               f"{wit_s('A', a10 + 'D2_13to14_Active', 'Active', 'kr')}. Passive 그룹 (own PR): 처음 2분 "
               f"{wit_s('A', a10 + 'e2_13to14_Passive', 'Passive', 'kr')}; 나머지 "
               f"{wit_s('A', a10 + 'r2_13to14_Passive', 'Passive', 'kr')} (처음부터 늘고 뒤에 더 늘어남). [15일 vs 13일] "
               f"나머지: {wit('A', a10 + 'r2_13to15_Active', 'Active', 'log2', 'kr')}; D2: "
               f"{wit_s('A', a10 + 'D2_13to15_Active', 'Active', 'kr')}; yoke pair 나머지 {fam_s('A', a10 + 'r2_13to15_AvsP', 'kr')}. "
               f"[읽기] 사용자 생각은 yoke pair 형태로는 두 코호트 모두 2분 뒤에 성립; Active 안의 '처음 2분은 13일처럼, 그 뒤 감소' "
               f"모양은 새 코호트는 14일, 이전 코호트는 15일 (이전 14일은 새 코호트보다 긴 휴식 뒤, I13-10; 15일 나머지 구간 변화는 "
               f"위에 있음). 모든 PR 날의 처음 몇 분은 "
               f"보상이 쌈 (요구 1, 2, 3 ...). [★11] 13일 drop Active {P('beh', 'S6_drops780_d13_AvsP', 'median_A', 'm')} vs "
               f"Passive 그룹 {P('beh', 'S6_drops780_d13_AvsP', 'median_P', 'm')} (중앙값); yoke pair A − P "
               f"{P('beh', 'S6_drops780_d13_AvsP', 'effect', 'e')}, yoke pair {P('beh', 'S6_drops780_d13_AvsP', 'n_families', 'i')}개 "
               f"중 {P('beh', 'S6_drops780_d13_AvsP', 'n_pos', 'i')}개, sign-flip p "
               f"{P('beh', 'S6_drops780_d13_AvsP', 'p_signflip', 'pfk')}; {NOSUB_KR}. {H12_M14('kr')} {H06('kr')} [n] "
               f"yoke pair 9 (6099 white 13일 뒤 죽음); 쥐 21. [출처] I13_preregistered/data licks.csv + sessions.csv (고정 build); "
               f"코드 deck/pi_final_v3/code/compute_A.py; tests_A.csv. " + RULES_KR,
      claims=[("min", "T3_E2_AvsP", "p_signflip >= 0.05"),
              ("min", "T3_RS_AvsP", "p_signflip < 0.05 and effect < 0"),
              ("mpk", "T3", "peak_minute >= 3 and peak_effect < 0"),
              ("min", "PL_E2_AvsP", "p_signflip >= 0.05"), ("min", "PL_RS_AvsP", "p_signflip >= 0.05"),
              ("A", a10 + "r2_13to14_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_neg == n_families"),
              ("dir", "A/" + a10 + "r2_13to14_AvsP", "n_neg_prev == n_fam_prev and n_neg_new == n_fam_new"),
              ("A", a10 + "e2_13to14_Active", "p_wilcoxon >= 0.05 and p_t >= 0.05"),
              ("A", a10 + "r2_13to14_Active", "p_het < 0.05 and n_neg_new == n_new and effect_new < effect_prev"),
              # fix round 2 (12-10): the message says 'not detectable pooled' and gives the new-cohort median below x1
              ("A", a10 + "r2_13to14_Active", "p_wilcoxon >= 0.05 and median_new < 0"),
              ("A", a10 + "r2_13to14_Passive", "p_wilcoxon < 0.05 and effect_prev > 0 and effect_new > 0 and "
                                               "median_prev > 0"),
              ("A", a10 + "r2_13to15_Active", "p_wilcoxon < 0.05 and n_neg_prev == n_prev")])

# ================================================================================================ A10d15 day 15, I13-10
# deck v3 (12-11, audit H12 + H03 test 2; slide A of deck\PI_ADD_TRANSITIONS_20261210\slide_specs.json): day 15 against
# day 13 in both cohorts, within Active (tests_A.csv A10_*, compute_A.py; values_A.csv); marks BH over the 4 columns
# (and the 2 D2 days) of a panel, as the slide plan
g10 = lambda coh, pair, c: R(I1310G, {"cohort": coh, "evar": "main" if coh == "current" else "cap780", "group": "Active",  # noqa
                                      "pair": pair, "k": 2}, c, "i" if c.endswith("npos") else "p")
v10 = lambda mouse, pair, c: R(I1310V, {"cohort": "current", "evar": "main", "mouse": mouse, "pair": pair, "k": 2,  # noqa
                                        "group": "Active"}, c, "f2")
mem = lambda pair, g, c, code: R(MEMI, {"cohort": "current", "pair": pair, "group": g, "k": 5, "measure": "lick_rate"},  # noqa
                                 c, code)
t2b = lambda pair: R(T2BG, {"cohort": "current", "pair": pair, "measure": "lick_rate"}, "p_exact_two_sided", "p")  # noqa
D15C = ("day 14 first 2 min", "day 14 after minute 2", "day 15 first 2 min", "day 15 after minute 2")
slide(id="A10d15", topic="day 15 in both cohorts, I13-10 within Active (audit H12, slide A)",
      figure="figs_A/A10d15_day15_first2min.png",
      title_en="Day 15, in both cohorts: Active licks fell from day 13 after minute 2, with no detectable change in the "
               "first 2 min",
      title_kr="15일, 두 코호트 모두: Active 의 lick 은 2분 뒤에 13일보다 줄었고, 처음 2분에는 변화가 보이지 않았다",
      message_en=f"Both cohorts ({P('A', 'A10_D2_13to15_Active', 'n_pos', 'i')} of "
                 f"{P('A', 'A10_D2_13to15_Active', 'n', 'i')} Active mice); the start with no detectable change lasts about 2 "
                 f"min, not 5: test 2 not supported.",
      message_kr=f"두 코호트 모두 (Active {P('A', 'A10_D2_13to15_Active', 'n', 'i')}마리 중 "
                 f"{P('A', 'A10_D2_13to15_Active', 'n_pos', 'i')}); 변화가 안 보이는 시작은 5분이 아니라 약 2분: 사전 등록 test 2 "
                 f"지지 안 됨.",
      highlight_en=f"Rule figure, columns day 14 first 2 min / after minute 2 and day 15 first 2 min / after minute 2, "
                   f"y = change in licks from day 13 (log2 ratio, ticks ×1/16 ... ×4; legend 'Passive group (own PR)'); the "
                   f"thick mean line joins first 2 min and after minute 2 within each day (its slope = D2). Amber band over "
                   f"the two day-15 columns (and the day-14 columns in the new-cohort panel). Marks: black = yoke pairs A − P "
                   f"(exact sign-flip), red = Active change from day 13 (exact Wilcoxon signed-rank), each BH over the 4 columns; red "
                   f"bracket per day = Active D2 (exact Wilcoxon signed-rank, BH over the 2 days). Both cohorts together: label 'fell more "
                   f"after minute 2: {P('A', 'A10_D2_13to15_Active', 'n_pos', 'i')} of {P('A', 'A10_D2_13to15_Active', 'n', 'i')} "
                   f"Active mice (day 15)', arrow to the day-15 Active mice after minute 2; previous panel 'day 15: "
                   f"{P('A', 'A10_D2_13to15_Active', 'n_pos_prev', 'i')} of {P('A', 'A10_D2_13to15_Active', 'n_prev', 'i')} Active'; "
                   f"new panel 'day 14: {P('A', 'A10_D2_13to14_Active', 'n_pos_new', 'i')} of "
                   f"{P('A', 'A10_D2_13to14_Active', 'n_new', 'i')} Active (2 beyond the no-change range: 9669m)' with a grey "
                   f"'9669m' tag beside the two 9669m Active mice after minute 2 of day 14 (audit H12).",
      highlight_kr=f"규칙 그림, 칸 14일 처음 2분 / 2분 뒤, 15일 처음 2분 / 2분 뒤, y = 13일 대비 lick 변화 (log2 비, 눈금 ×1/16 ... "
                   f"×4; 범례 'Passive group (own PR)'); 굵은 평균선은 하루 안에서 처음 2분과 2분 뒤를 이음 (기울기 = D2). 15일 두 칸 "
                   f"노란 띠 (새 코호트 칸은 14일 두 칸도). 표시: 검정 = yoke pair A − P (정확 sign-flip), 빨강 = Active 의 13일 대비 "
                   f"변화 (정확 Wilcoxon signed-rank), 각각 네 칸에 BH; 날마다 빨간 괄호 = Active D2 (정확 Wilcoxon signed-rank, 두 날에 BH). 두 코호트 함께: "
                   f"라벨 'fell more after minute 2: {P('A', 'A10_D2_13to15_Active', 'n_pos', 'i')} of "
                   f"{P('A', 'A10_D2_13to15_Active', 'n', 'i')} Active mice (day 15)' 와 15일 2분 뒤 Active 쥐로 화살표; 이전 칸 'day "
                   f"15: {P('A', 'A10_D2_13to15_Active', 'n_pos_prev', 'i')} of {P('A', 'A10_D2_13to15_Active', 'n_prev', 'i')} "
                   f"Active'; 새 칸 'day 14: {P('A', 'A10_D2_13to14_Active', 'n_pos_new', 'i')} of "
                   f"{P('A', 'A10_D2_13to14_Active', 'n_new', 'i')} Active (2 beyond the no-change range: 9669m)', 14일 2분 뒤 "
                   f"9669m Active 두 마리 옆에 회색 '9669m' 표시 (audit H12).",
      notes_en=f"[Question] I13-10 (user 11-30): do Active mice start days 14 and 15 with the day-13 rule (first minutes "
               f"unchanged) and change only later? The minute view of day 14 is the previous slide; this slide adds day "
               f"15, the within-mouse check and the pre-registered test 2. [Measure] per mouse, LD-PY licks (every logged "
               f"lick, contacts never), both cohorts 0-780 s: first 2 min = [-1 s, 120 s), after minute 2 = [120 s, 780 s); "
               f"change = log2((day-N licks + 0.5) / (day-13 licks + 0.5)); D2 = first-2-min change minus after-minute-2 "
               f"change (> 0: the session fell more after minute 2). Day 13 of the new cohort = its first 780 s. [Within "
               f"Active, D2] day 15: {wit('A', 'A10_D2_13to15_Active', 'Active', 'log2')}; day 14: "
               f"{wit('A', 'A10_D2_13to14_Active', 'Active', 'log2')} - day 14 is carried by the new cohort, day 15 by both "
               f"cohorts. [Day 15 components] Active first 2 min {wit('A', 'A10_e2_13to15_Active', 'Active', 'log2')} (no "
               f"detectable change); Active after minute 2 {wit('A', 'A10_r2_13to15_Active', 'Active', 'log2')}. Passive "
               f"group (own PR): first 2 min {wit_s('A', 'A10_e2_13to15_Passive', 'Passive')}; after minute 2 "
               f"{wit_s('A', 'A10_r2_13to15_Passive', 'Passive')}; D2 {wit_s('A', 'A10_D2_13to15_Passive', 'Passive')} - the "
               f"Passive group had more licks from the start. [Yoke pairs, day 15] first 2 min "
               f"{fam('A', 'A10_e2_13to15_AvsP', 'log2')}; after minute 2 {fam('A', 'A10_r2_13to15_AvsP', 'log2')}; D2 "
               f"{fam_s('A', 'A10_D2_13to15_AvsP')} - no detectable yoke-pair difference in D2 (the D2 shape is an Active "
               f"pattern); on day 15 the yoke pairs split already in the first 2 min because the Passive group rose there. "
               f"Day 14: first 2 min {fam_s('A', 'A10_e2_13to14_AvsP')}. [Own no-change pairs, I13-10, k = 2; D above the "
               f"mouse's own mean D of 3->4, 4->5, 11->12, 12->13; exact Wilcoxon signed-rank] new cohort (0-910 s) day 14: "
               f"{g10('current', '13->14', 'excess_D_npos')} of 4, p {g10('current', '13->14', 'excess_D_p')} (= the 4-mouse "
               f"floor); new day 15: {g10('current', '13->15', 'excess_D_npos')} of 4, p {g10('current', '13->15', 'excess_D_p')}; "
               f"previous (0-780 s) day 15: {g10('previous', '13->15', 'excess_D_npos')} of 6, p "
               f"{g10('previous', '13->15', 'excess_D_p')}; previous day 14: {g10('previous', '13->14', 'excess_D_npos')} of 6, "
               f"p {g10('previous', '13->14', 'excess_D_p')}. [Below the no-change range (audit H12), new cohort, I13-10 "
               f"0-910 s, k = 2] the after-minute-2 change is below the cohort's no-change range (5th percentile "
               f"{v10('9669m_black', '13->14', 'band_r_q05')}) only in 9669m black (day 14 {v10('9669m_black', '13->14', 'r')}, "
               f"day 15 {v10('9669m_black', '13->15', 'r')}) and 9669m green2 ({v10('9669m_green2', '13->14', 'r')}, "
               f"{v10('9669m_green2', '13->15', 'r')}); 9670f green2 ({v10('9670f_green2', '13->14', 'r')}, "
               f"{v10('9670f_green2', '13->15', 'r')}) and 9670f white ({v10('9670f_white', '13->14', 'r')}, "
               f"{v10('9670f_white', '13->15', 'r')}) stay inside. Cage, sex and run time are mixed with this 2 vs 2 split. "
               f"Day 15: 9669m black is also low in the first 2 min ({v10('9669m_black', '13->15', 'e')}; range from "
               f"{v10('9669m_black', '13->15', 'band_e_q05')}). [Pre-registered test 2 (H2 memory index, k = 5), not "
               f"supported] the first 5 min had already moved more than halfway to the new condition: U_early Active "
               f"{mem('13->14', 'Active', 'U_early_median', 'f2')} on 13->14 and {mem('16->17', 'Active', 'U_early_median', 'f2')} "
               f"on 16->17; dU 13->14 Active {mem('13->14', 'Active', 'dU_median', 'e')} (p {mem('13->14', 'Active', 'p_dU', 'p')}), "
               f"Passive group {mem('13->14', 'Passive', 'dU_median', 'e')} (p {mem('13->14', 'Passive', 'p_dU', 'p')}); between "
               f"groups p {t2b('13->14')} (13->14) and {t2b('16->17')} (16->17) -> the 'day-13 rule first' start lasts about "
               f"2 min, not 5 (I13_preregistered/microstructure/tables). [Breaks] hours since the previous session, day 14: "
               f"previous {hr_range('previous', 14)} h, new {hr_range('current', 14)} h; day 15: previous "
               f"{hr_range('previous', 15)} h, new {hr_range('current', 15)} h (I13_preregistered/data/sessions.csv): the "
               f"previous cohort's day 14 followed a long break and began with more licks; its day-15 shape is the first "
               f"one after an ordinary break. [Caveat] the first minutes of every PR day are cheap (requirement 1, 2, 3 "
               f"...), so a start with no detectable change may partly be the cheap first drops; the Passive group did change its first 2 "
               f"min on day 15 (above), so the first 2 min can change. [★11 intake] drops in the first 780 s (medians): day "
               f"13 (last morphine day) Active {P('bsg', 'rewards_780|T3|15|between', 'pre_median_A', 'm')} vs Passive group "
               f"{P('bsg', 'rewards_780|T3|15|between', 'pre_median_P', 'm')}; day 15 (natural reward) Active "
               f"{P('bsg', 'rewards_780|T3|15|between', 'later_median_A', 'm')} vs Passive group "
               f"{P('bsg', 'rewards_780|T3|15|between', 'later_median_P', 'm')}; yoke-pair change A − P "
               f"{P('bsg', 'rewards_780|T3|15|between', 'effect', 'e')} drops ({P('bsg', 'rewards_780|T3|15|between', 'n_pos', 'i')} "
               f"of {P('bsg', 'rewards_780|T3|15|between', 'n', 'i')} yoke pairs A > P, sign-flip p "
               f"{P('bsg', 'rewards_780|T3|15|between', 'p_head', 'p')}; behaviour_stopglm tests.csv); {NOSUB_EN}. [Marks on "
               f"the plot] both cohorts: red (Active change from day 13) {mk('A10d15', 'both', D15C[0] + ' Active')} / "
               f"{mk('A10d15', 'both', D15C[1] + ' Active')} / {mk('A10d15', 'both', D15C[2] + ' Active')} / "
               f"{mk('A10d15', 'both', D15C[3] + ' Active')} (day 15 after minute 2: q {mk('A10d15', 'both', D15C[3] + ' Active', 'p', 'p')}); "
               f"black (yoke pairs) {mk('A10d15', 'both', D15C[0])} / {mk('A10d15', 'both', D15C[1])} / "
               f"{mk('A10d15', 'both', D15C[2])} / {mk('A10d15', 'both', D15C[3])}; D2 brackets day 14 "
               f"{mk('A10d15', 'both', 'day 14 D2 Active')} (q {mk('A10d15', 'both', 'day 14 D2 Active', 'p', 'p')}), day 15 "
               f"{mk('A10d15', 'both', 'day 15 D2 Active')} (q {mk('A10d15', 'both', 'day 15 D2 Active', 'p', 'p')}). Previous "
               f"cohort D2 day 15: p {mk('A10d15', 'prev', 'day 15 D2 Active', 'p_raw', 'p')} (= the 6-mouse floor), q "
               f"{mk('A10d15', 'prev', 'day 15 D2 Active', 'p', 'p')} after BH with day 14; new cohort D2 day 14: p "
               f"{mk('A10d15', 'new', 'day 14 D2 Active', 'p_raw', 'p')} (= the 4-mouse floor). With 4-6 mice per cohort panel "
               f"no single cohort can pass after BH; the claim rests on the both-cohorts panel. [n] 21 mice (10 Active, 11 "
               f"Passive group), 9 yoke pairs (previous 5, new 4). [Source] tests_A.csv + values_A.csv (A10_*, "
               f"compute_A.py); I13_followup/I13-10/tables (i13_10_group_summary.csv, i13_10_values.csv); "
               f"I13_preregistered/microstructure/tables (memory_index_stats.csv, test2_between_groups_k5.csv); "
               f"I13_preregistered/data/sessions.csv; behaviour_stopglm tests.csv; deck/PI_ADD_TRANSITIONS_20261210 (slide "
               f"plan; its marks_pvalues.csv = the marks here, asserted in figs_A.py). " + RULES_EN,
      notes_kr=f"[질문] I13-10 (사용자 11-30): Active 쥐가 14일과 15일을 13일 규칙으로 시작하고 (처음 몇 분은 그대로) 나중에야 "
               f"바뀌는가? 14일의 분 단위 그림은 앞 슬라이드; 이 슬라이드는 15일, 쥐 안 확인, 사전 등록 test 2 를 더함. [측정] 쥐마다 "
               f"LD-PY lick (기록된 모든 lick, contact 는 안 씀), 두 코호트 0-780 s: 처음 2분 = [-1 s, 120 s), 2분 뒤 = [120 s, "
               f"780 s); 변화 = log2((N일 lick + 0.5) / (13일 lick + 0.5)); D2 = 처음 2분 변화 − 2분 뒤 변화 (> 0: 2분 뒤에 더 "
               f"줄어듦). 새 코호트 13일 = 처음 780 s. [Active 안, D2] 15일: {wit('A', 'A10_D2_13to15_Active', 'Active', 'log2', 'kr')}; "
               f"14일: {wit('A', 'A10_D2_13to14_Active', 'Active', 'log2', 'kr')} - 14일은 새 코호트가, 15일은 두 코호트가 만듦. "
               f"[15일 구성] Active 처음 2분 {wit('A', 'A10_e2_13to15_Active', 'Active', 'log2', 'kr')} (변화 안 보임); Active 2분 뒤 "
               f"{wit('A', 'A10_r2_13to15_Active', 'Active', 'log2', 'kr')}. Passive 그룹 (own PR): 처음 2분 "
               f"{wit_s('A', 'A10_e2_13to15_Passive', 'Passive', 'kr')}; 2분 뒤 {wit_s('A', 'A10_r2_13to15_Passive', 'Passive', 'kr')}; "
               f"D2 {wit_s('A', 'A10_D2_13to15_Passive', 'Passive', 'kr')} - Passive 그룹은 처음부터 lick 이 많음. [yoke pair, 15일] 처음 "
               f"2분 {fam('A', 'A10_e2_13to15_AvsP', 'log2', 'kr')}; 2분 뒤 {fam('A', 'A10_r2_13to15_AvsP', 'log2', 'kr')}; D2 "
               f"{fam_s('A', 'A10_D2_13to15_AvsP', 'kr')} - D2 의 yoke pair 차이는 안 보임 (D2 모양은 Active 의 패턴); 15일에는 "
               f"Passive 그룹이 처음 2분에 올라서 yoke pair 가 처음 2분부터 갈림. 14일: 처음 2분 "
               f"{fam_s('A', 'A10_e2_13to14_AvsP', 'kr')}. [자기 변화 없는 쌍, I13-10, k = 2; D 가 그 쥐의 3->4, 4->5, 11->12, "
               f"12->13 평균 D 보다 큼; 정확 Wilcoxon signed-rank] 새 코호트 (0-910 s) 14일: 4마리 중 {g10('current', '13->14', 'excess_D_npos')}, "
               f"p {g10('current', '13->14', 'excess_D_p')} (= 4마리 바닥); 새 15일: 4마리 중 {g10('current', '13->15', 'excess_D_npos')}, "
               f"p {g10('current', '13->15', 'excess_D_p')}; 이전 (0-780 s) 15일: 6마리 중 {g10('previous', '13->15', 'excess_D_npos')}, "
               f"p {g10('previous', '13->15', 'excess_D_p')}; 이전 14일: 6마리 중 {g10('previous', '13->14', 'excess_D_npos')}, p "
               f"{g10('previous', '13->14', 'excess_D_p')}. [변화 없는 범위 아래 (audit H12), 새 코호트, I13-10 0-910 s, k = 2] 2분 "
               f"뒤 변화가 코호트의 변화 없는 범위 (5번째 백분위 {v10('9669m_black', '13->14', 'band_r_q05')}) 아래인 것은 9669m black "
               f"(14일 {v10('9669m_black', '13->14', 'r')}, 15일 {v10('9669m_black', '13->15', 'r')}) 과 9669m green2 "
               f"({v10('9669m_green2', '13->14', 'r')}, {v10('9669m_green2', '13->15', 'r')}) 뿐; 9670f green2 "
               f"({v10('9670f_green2', '13->14', 'r')}, {v10('9670f_green2', '13->15', 'r')}) 와 9670f white "
               f"({v10('9670f_white', '13->14', 'r')}, {v10('9670f_white', '13->15', 'r')}) 는 범위 안. cage, 성별, 실행 시각이 이 2 "
               f"대 2 갈림과 섞임. 15일: 9669m black 은 처음 2분도 낮음 ({v10('9669m_black', '13->15', 'e')}; 범위는 "
               f"{v10('9669m_black', '13->15', 'band_e_q05')} 부터). [사전 등록 test 2 (H2 memory index, k = 5), 지지 안 됨] 처음 "
               f"5분이 이미 새 조건 쪽으로 반 넘게 바뀜: U_early Active 13->14 {mem('13->14', 'Active', 'U_early_median', 'f2')}, "
               f"16->17 {mem('16->17', 'Active', 'U_early_median', 'f2')}; dU 13->14 Active {mem('13->14', 'Active', 'dU_median', 'e')} "
               f"(p {mem('13->14', 'Active', 'p_dU', 'p')}), Passive 그룹 {mem('13->14', 'Passive', 'dU_median', 'e')} (p "
               f"{mem('13->14', 'Passive', 'p_dU', 'p')}); 그룹 사이 p {t2b('13->14')} (13->14), {t2b('16->17')} (16->17) -> "
               f"'처음엔 13일 규칙' 은 5분이 아니라 약 2분 (I13_preregistered/microstructure/tables). [쉬는 시간] 앞 세션 뒤 시간, "
               f"14일: 이전 {hr_range('previous', 14)} h, 새 {hr_range('current', 14)} h; 15일: 이전 {hr_range('previous', 15)} h, 새 "
               f"{hr_range('current', 15)} h (I13_preregistered/data/sessions.csv): 이전 코호트 14일은 긴 휴식 뒤라 lick 이 많게 "
               f"시작; 15일 모양은 보통 휴식 뒤 첫 모양. [주의] 모든 PR 날의 처음 몇 분은 보상이 쌈 (요구 1, 2, 3 ...) → 변화가 안 보이는 "
               f"시작은 일부 싼 첫 drop 때문일 수 있음; Passive 그룹은 15일 처음 2분이 바뀌었으므로 (위) 처음 2분도 바뀔 수 있음. "
               f"[★11 섭취] 처음 780 s drop (중앙값): 13일 (마지막 모르핀 날) Active "
               f"{P('bsg', 'rewards_780|T3|15|between', 'pre_median_A', 'm')} vs Passive 그룹 "
               f"{P('bsg', 'rewards_780|T3|15|between', 'pre_median_P', 'm')}; 15일 (natural reward) Active "
               f"{P('bsg', 'rewards_780|T3|15|between', 'later_median_A', 'm')} vs Passive 그룹 "
               f"{P('bsg', 'rewards_780|T3|15|between', 'later_median_P', 'm')}; yoke pair 변화 A − P "
               f"{P('bsg', 'rewards_780|T3|15|between', 'effect', 'e')} drop (yoke pair {P('bsg', 'rewards_780|T3|15|between', 'n', 'i')}"
               f"개 중 {P('bsg', 'rewards_780|T3|15|between', 'n_pos', 'i')}개 A > P, sign-flip p "
               f"{P('bsg', 'rewards_780|T3|15|between', 'p_head', 'p')}; behaviour_stopglm tests.csv); {NOSUB_KR}. [그림의 표시] 두 "
               f"코호트: 빨강 (Active 의 13일 대비 변화) {mk('A10d15', 'both', D15C[0] + ' Active')} / "
               f"{mk('A10d15', 'both', D15C[1] + ' Active')} / {mk('A10d15', 'both', D15C[2] + ' Active')} / "
               f"{mk('A10d15', 'both', D15C[3] + ' Active')} (15일 2분 뒤: q {mk('A10d15', 'both', D15C[3] + ' Active', 'p', 'p')}); "
               f"검정 (yoke pair) {mk('A10d15', 'both', D15C[0])} / {mk('A10d15', 'both', D15C[1])} / {mk('A10d15', 'both', D15C[2])} / "
               f"{mk('A10d15', 'both', D15C[3])}; D2 괄호 14일 {mk('A10d15', 'both', 'day 14 D2 Active')} (q "
               f"{mk('A10d15', 'both', 'day 14 D2 Active', 'p', 'p')}), 15일 {mk('A10d15', 'both', 'day 15 D2 Active')} (q "
               f"{mk('A10d15', 'both', 'day 15 D2 Active', 'p', 'p')}). 이전 코호트 D2 15일: p "
               f"{mk('A10d15', 'prev', 'day 15 D2 Active', 'p_raw', 'p')} (= 6마리 바닥), 14일과 BH 뒤 q "
               f"{mk('A10d15', 'prev', 'day 15 D2 Active', 'p', 'p')}; 새 코호트 D2 14일: p "
               f"{mk('A10d15', 'new', 'day 14 D2 Active', 'p_raw', 'p')} (= 4마리 바닥). 코호트 칸은 쥐 4-6마리라 BH 뒤 어느 코호트도 "
               f"통과할 수 없음; 주장은 두 코호트 칸에 기댐. [n] 쥐 21 (Active 10, Passive 그룹 11), yoke pair 9 (이전 5, 새 4). [출처] "
               f"tests_A.csv + values_A.csv (A10_*, compute_A.py); I13_followup/I13-10/tables (i13_10_group_summary.csv, "
               f"i13_10_values.csv); I13_preregistered/microstructure/tables (memory_index_stats.csv, test2_between_groups_k5.csv); "
               f"I13_preregistered/data/sessions.csv; behaviour_stopglm tests.csv; deck/PI_ADD_TRANSITIONS_20261210 (슬라이드 계획; "
               f"그 marks_pvalues.csv = 여기의 표시, figs_A.py 에서 assert). " + RULES_KR,
      claims=[("A", "A10_D2_13to15_Active", "p_wilcoxon < 0.05 and p_het >= 0.05 and effect_prev > 0 and effect_new > 0"),
              ("A", "A10_e2_13to15_Active", "p_wilcoxon >= 0.05"),
              ("A", "A10_r2_13to15_Active", "p_wilcoxon < 0.05 and n_neg == n and effect_prev < 0 and effect_new < 0"),
              ("A", "A10_D2_13to14_Active", "p_het < 0.05 and effect_new > effect_prev"),
              ("reg", rid_of(t2b("13->14")), "value >= 0.05"), ("reg", rid_of(t2b("16->17")), "value >= 0.05")])

# ================================================================================================ A11 first vs last 5 min
slide(id="A11", topic="first vs last 5 min across days (I13-07 / I13-03)", figure="figs_A/A11_first_vs_last5.png",
      title_en="On day 14, Active licks/min fell more from the first to the last 5 min than the Passive group's (own PR)",
      title_kr="14일, Active 의 licks/min (마지막 5분 − 처음 5분) 이 Passive 그룹 (own PR) 보다 더 줄었다",
      # fix round 4 (12-10, binding format: one message <= 125 characters)
      message_en=f"{P('mic', 'D_LmE_d14_AvsP', 'n_neg', 'i')} of {P('mic', 'D_LmE_d14_AvsP', 'n_families', 'i')} "
                 f"yoke pairs, both cohorts; at Baseline licks/min fell in every mouse, with no detectable yoke-pair "
                 f"difference.",
      message_kr=f"yoke pair {P('mic', 'D_LmE_d14_AvsP', 'n_families', 'i')}개 중 {P('mic', 'D_LmE_d14_AvsP', 'n_neg', 'i')}개, "
                 f"두 코호트 모두; Baseline 에서는 모든 쥐의 licks/min 이 줄었고, yoke pair 차이는 보이지 않음.",
      highlight_en=f"Rule figure, columns Baseline and days 14-18 (legend 'Passive group (own PR)'), y = licks/min, last 5 "
                   f"min − first 5 min (every value drawn, one y axis; the lowest is a previous-cohort Passive-group mouse on "
                   f"day 15). Amber band on day 14. Marks: Active vs Passive group per day (yoke-pair exact sign-flip). Both "
                   f"cohorts together: label 'day 14: lower in Active, {P('mic', 'D_LmE_d14_AvsP', 'n_neg', 'i')} of "
                   f"{P('mic', 'D_LmE_d14_AvsP', 'n_families', 'i')} yoke pairs', arrow from below to the day-14 Active mice.",
      highlight_kr=f"규칙 그림, 칸 Baseline 과 14-18일 (범례 'Passive group (own PR)'), y = licks/min, 마지막 5분 − 처음 5분 (모든 "
                   f"값을 그림, y 축 하나; 가장 낮은 값은 15일 이전 코호트 Passive 그룹 쥐). 14일 노란 띠. 표시: 날마다 "
                   f"Active vs Passive 그룹 (yoke pair 정확 sign-flip). 두 코호트 함께: 라벨 'day 14: lower in Active, "
                   f"{P('mic', 'D_LmE_d14_AvsP', 'n_neg', 'i')} of {P('mic', 'D_LmE_d14_AvsP', 'n_families', 'i')} yoke pairs', "
                   f"아래에서 14일 Active 쥐로 화살표.",
      notes_en=f"[Measure] licks/min in the last 5 min (480-780 s) minus the first 5 min (0-300 s) of the session, LD-PY "
               f"licks, both cohorts (I13-07 source; first-5-min values reproduce I13-05 session_windows.csv). < 0 = "
               f"licks/min lower in the last 5 min than in the first 5 min. [One cohort, yoke-pair] day 14: {fam('mic', 'D_LmE_d14_AvsP', 'licks/min')}. "
               f"Baseline: {fam_s('mic', 'D_LmE_BL_AvsP')}. Day 15: {fam_s('mic', 'D_LmE_d15_AvsP')}. Day 16: "
               f"{fam_s('mic', 'D_LmE_d16_AvsP')} (here the Passive group's licks/min fall more, because Active mice start low). Day 17: "
               f"{fam_s('mic', 'D_LmE_d17_AvsP')} - the cohorts disagree (previous Active fall, new Active rise; no pooled "
               f"claim). Day 18: {fam_s('mic', 'D_LmE_d18_AvsP')}. [Within group] day 14 "
               f"{wit('mic', 'D_LmE_d14_Active', 'Active', 'licks/min')}; {wit_s('mic', 'D_LmE_d14_Passive', 'Passive')}, "
               f"heterogeneity p {P('mic', 'D_LmE_d14_Passive', 'p_het', 'p')} (previous "
               f"{P('mic', 'D_LmE_d14_Passive', 'effect_prev', 'e')}, new {P('mic', 'D_LmE_d14_Passive', 'effect_new', 'e')}: "
               f"in the new cohort the Passive group's licks/min rose within day 14, so there the yoke-pair gap comes mostly "
               f"from the Passive group; the relative title holds in both cohorts); "
               f"Baseline (licks/min fall from the first to the last 5 min in both groups): {wit_s('mic', 'D_LmE_BL_Active', 'Active')}; "
               f"{wit_s('mic', 'D_LmE_BL_Passive', 'Passive')} (every mouse; the yoke-pair test at Baseline is above). "
               f"[Sensitivity] new cohort exact Saleae lick set: "
               f"day 14 {fam_s('mic', 'D_LmE_d14_AvsP_SAL')}. [★11 intake] Withdrawal = natural reward; day 14 drops Active "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'median_A', 'm')} vs Passive group "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'median_P', 'm')} (medians); yoke-pair A − P "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'effect', 'e')}, {P('beh', 'S6_drops780_d14_AvsP', 'n_pos', 'i')} of "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'n_families', 'i')} yoke pairs A > P, sign-flip p "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'p_signflip', 'pf')}; {NOSUB_EN}. {H13_H14('en')} {H06('en')} [Source] COMBINED/ONE_COHORT_EXTRA_20261209/"
               f"microstructure/tests.csv (D_*), mouse_change_values.csv, family_values.csv. " + RULES_EN,
      notes_kr=f"[측정] 세션 마지막 5분 (480-780 s) − 처음 5분 (0-300 s) 의 licks/min, LD-PY lick, 두 코호트 (I13-07 출처; 처음 5분 "
               f"값은 I13-05 session_windows.csv 재현). < 0 = 마지막 5분 licks/min 이 처음 5분보다 낮음. [한 코호트, yoke pair] 14일: "
               f"{fam('mic', 'D_LmE_d14_AvsP', 'licks/min', 'kr')}. Baseline: {fam_s('mic', 'D_LmE_BL_AvsP', 'kr')}. 15일: "
               f"{fam_s('mic', 'D_LmE_d15_AvsP', 'kr')}. 16일: {fam_s('mic', 'D_LmE_d16_AvsP', 'kr')} (여기서는 Passive 그룹의 licks/min 이 더 "
               f"줄어듦; Active 가 처음부터 낮아서). 17일: {fam_s('mic', 'D_LmE_d17_AvsP', 'kr')} - 코호트마다 방향 다름 (이전 "
               f"Active 감소, 새 Active 증가; 합친 주장 없음). 18일: {fam_s('mic', 'D_LmE_d18_AvsP', 'kr')}. [그룹 안] 14일 "
               f"{wit('mic', 'D_LmE_d14_Active', 'Active', 'licks/min', 'kr')}; {wit_s('mic', 'D_LmE_d14_Passive', 'Passive', 'kr')}, "
               f"이질성 p {P('mic', 'D_LmE_d14_Passive', 'p_het', 'p')} (이전 "
               f"{P('mic', 'D_LmE_d14_Passive', 'effect_prev', 'e')}, 새 {P('mic', 'D_LmE_d14_Passive', 'effect_new', 'e')}: "
               f"새 코호트에서는 Passive 그룹의 licks/min 이 14일 세션 안에서 늘어서, 거기서는 yoke pair 차이가 주로 Passive 그룹에서 옴; "
               f"상대 비교인 제목은 두 코호트 모두 맞음); "
               f"Baseline (두 그룹 모두 마지막 5분 licks/min 이 더 낮음): {wit_s('mic', 'D_LmE_BL_Active', 'Active', 'kr')}; "
               f"{wit_s('mic', 'D_LmE_BL_Passive', 'Passive', 'kr')} (모든 쥐; Baseline yoke pair 검정은 위). "
               f"[민감도] 새 코호트 exact Saleae lick: 14일 "
               f"{fam_s('mic', 'D_LmE_d14_AvsP_SAL', 'kr')}. [★11 섭취] Withdrawal = natural reward; 14일 drop Active "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'median_A', 'm')} vs Passive 그룹 "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'median_P', 'm')} (중앙값); yoke pair A − P "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'effect', 'e')}, yoke pair {P('beh', 'S6_drops780_d14_AvsP', 'n_families', 'i')}개 "
               f"중 {P('beh', 'S6_drops780_d14_AvsP', 'n_pos', 'i')}개 A > P, sign-flip p "
               f"{P('beh', 'S6_drops780_d14_AvsP', 'p_signflip', 'pfk')}; {NOSUB_KR}. {H13_H14('kr')} {H06('kr')} [출처] COMBINED/ONE_COHORT_EXTRA_20261209/microstructure/"
               f"tests.csv (D_*), mouse_change_values.csv, family_values.csv. " + RULES_KR,
      claims=[("mic", "D_LmE_d14_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and effect < 0 and p_het >= 0.05"),
              # fix round 2 (12-10, statistics nit): the Passive group's day-14 change differs by cohort (new: a rise)
              ("mic", "D_LmE_d14_Passive", "p_het < 0.05 and effect_prev < 0 < effect_new"),
              ("dir", "mic/D_LmE_d14_AvsP", "mean_d_prev < 0 and mean_d_new < 0"),
              ("mic", "D_E5vsBL_d16_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_neg == n_families"),
              ("dir", "mic/D_E5vsBL_d16_AvsP", "n_neg_prev == n_fam_prev and n_neg_new == n_fam_new"),
              ("mic", "D_LmE_d17_AvsP", "p_het < 0.05"),
              ("mic", "D_LmE_BL_Active", "n_neg == n_A and p_wilcoxon < 0.05"),
              ("mic", "D_LmE_BL_Passive", "n_neg == n_P and p_wilcoxon < 0.05"),
              ("mic", "D_LmE_BL_AvsP", "p_signflip >= 0.05 and p_strat >= 0.05")])

# ================================================================================================ A11ws within-session, by phase
# deck v3 (12-11, LICK_PUPIL_PATTERNS 'new finding 1'): licks/min last 5 min - first 5 min against 0, per phase and
# group (comparison c1; marks = BH over the package's 73 within-session tests, in each panel; check_A.py recomputes)
c1 = lambda ph, g: f"c1_lpm_{ph}_{g}"  # noqa: E731
qq = lambda tid: P("lp", tid, "q_bh", "p")  # noqa: E731
slide(id="A11ws", topic="within-session licks/min by phase (LICK_PUPIL_PATTERNS c1)",
      figure="figs_A/A11ws_within_session_by_phase.png",
      title_en="licks/min fell from the first to the last 5 min on natural-reward days in both groups; no detectable "
               "fall on morphine days",
      title_kr="세션 안 licks/min 은 natural reward 날에 두 그룹 모두 처음 5분보다 마지막 5분에 낮았고, 모르핀 날에는 감소가 "
               "보이지 않았다",
      # fix 1 (12-11): the pooled morphine null mixes opposite cohort directions (previous Equal Access fell in 6 of 6
      # Active mice); the phase difference itself stays 'not tested' in the notes
      # fix 2 (12-11, closure): the message says only what the marks show (the previous-cohort Equal Access fall is ns
      # after the panel BH)
      message_en="Baseline and Withdrawal, both groups; morphine: no detectable fall pooled; previous cohort also lower on "
                 "Equal Access (ns).",
      message_kr="Baseline · Withdrawal 두 그룹 모두; 모르핀 phase: 합치면 감소 안 보임; 이전 코호트는 Equal Access에서도 "
                 "감소 방향 (BH 뒤 ns).",
      highlight_en="Rule figure, columns = the five phases (legend 'Passive group': the figure includes the yoked days; "
                   "Yoked = replay, the Passive group not drawn), y = licks/min, last 5 min − first 5 min (< 0 = lower in "
                   "the last 5 min). Amber bands on the natural-reward phases Baseline and Withdrawal. Marks: each group's "
                   "change against 0 (exact Wilcoxon signed-rank), BH over the within-session tests of LICK_PUPIL_PATTERNS "
                   "(comparison c1) in each panel. Both cohorts together: label with the count of mice below 0 per group on Baseline and "
                   "Withdrawal, arrows to those four groups.",
      highlight_kr="규칙 그림, 칸 = phase 다섯 (범례 'Passive group': yoked 날이 들어 있음; Yoked = replay, Passive 그룹 안 그림), "
                   "y = licks/min, 마지막 5분 − 처음 5분 (< 0 = 마지막 5분이 낮음). natural reward phase 인 Baseline 과 Withdrawal 에 "
                   "노란 띠. 표시: 그룹마다 0 대비 변화 (정확 Wilcoxon signed-rank), 각 칸에서 LICK_PUPIL_PATTERNS 의 세션 안 검정 "
                   "(비교 c1) 에 BH. 두 코호트 함께: Baseline · Withdrawal 에서 그룹마다 0 아래인 쥐 수를 적은 라벨, 그 네 그룹으로 화살표.",
      notes_en=f"[Measure] licks/min in the last 5 min (480-780 s) minus the first 5 min (0-300 s) of the session, LD-PY "
               f"licks, each mouse's mean over the phase's days (comparison c1 of {LP_SRC_EN}); Yoked: Active only (the "
               f"Passive group's lick signals on days 6-10 are not licks). [Within group, change against 0; exact Wilcoxon "
               f"signed-rank; BH over the package's {P('lp', c1('BL', 'Active'), 'bh_m', 'i')} within-session tests (comparison c1, every measure, phase and group)] "
               f"natural reward: Baseline {wit_s('lp', c1('BL', 'Active'), 'Active')}, q {qq(c1('BL', 'Active'))}; "
               f"{wit_s('lp', c1('BL', 'Passive'), 'Passive')}, q {qq(c1('BL', 'Passive'))}; Withdrawal "
               f"{wit_s('lp', c1('WD', 'Active'), 'Active')}, q {qq(c1('WD', 'Active'))}; "
               f"{wit_s('lp', c1('WD', 'Passive'), 'Passive')}, q {qq(c1('WD', 'Passive'))}. Morphine: Yoked "
               f"{wit_s('lp', c1('YK', 'Active'), 'Active')}, q {qq(c1('YK', 'Active'))}; Equal Access "
               f"{wit_s('lp', c1('EA', 'Active'), 'Active')}, q {qq(c1('EA', 'Active'))}; "
               f"{wit_s('lp', c1('EA', 'Passive'), 'Passive')}, q {qq(c1('EA', 'Passive'))}; Re-exposure "
               f"{wit_s('lp', c1('RE', 'Active'), 'Active')}, q {qq(c1('RE', 'Active'))}; "
               f"{wit_s('lp', c1('RE', 'Passive'), 'Passive')}, q {qq(c1('RE', 'Passive'))}. [Not after BH] the Passive group "
               f"on Re-exposure (uncorrected p {P('lp', c1('RE', 'Passive'), 'p_head', 'p')}) and on Equal Access (p "
               f"{P('lp', c1('EA', 'Passive'), 'p_head', 'p')}) fell more weakly, not detectable after BH. [Cohorts] the "
               f"previous Active mice fell on Equal Access too, ns after the BH of the previous-cohort panel (previous "
               f"{P('lp', c1('EA', 'Active'), 'effect_prev', 'e')}, new "
               f"{P('lp', c1('EA', 'Active'), 'effect_new', 'e')}; heterogeneity p {P('lp', c1('EA', 'Active'), 'p_het', 'p')}) "
               f"and on Re-exposure the cohorts point opposite ways (previous {P('lp', c1('RE', 'Active'), 'effect_prev', 'e')}, "
               f"new {P('lp', c1('RE', 'Active'), 'effect_new', 'e')}; heterogeneity p {P('lp', c1('RE', 'Active'), 'p_het', 'p')}): "
               f"the pooled 'no detectable fall on morphine days' of the Active mice mixes opposite cohort directions. [Not "
               f"tested] the difference between the phases itself was not tested; each phase is its own test. [Active vs "
               f"Passive group in this change, comparison c2] no detectable yoke-pair difference: Baseline "
               f"{fam_s('lp', 'c2_lpm_BL')}, q {qq('c2_lpm_BL')}; Equal Access {fam_s('lp', 'c2_lpm_EA')}, q {qq('c2_lpm_EA')}; "
               f"Withdrawal {fam_s('lp', 'c2_lpm_WD')}, q {qq('c2_lpm_WD')}; Re-exposure {fam_s('lp', 'c2_lpm_RE')}, q "
               f"{qq('c2_lpm_RE')}. {star11('S3_drops780_EqualAccess_AvsP')} [Source] {LP_SRC_EN}: tests c1_lpm_*, "
               f"c2_lpm_*; figure = the c1 values of mouse_change_values.csv (= lpm_l − lpm_e of mouse_phase_values.csv); "
               f"every mark's q recomputed in each panel by figs_A.py and check_A.py (the both-cohorts q = the package's "
               f"q). " + RULES_EN,
      notes_kr=f"[측정] 세션 마지막 5분 (480-780 s) − 처음 5분 (0-300 s) 의 licks/min, LD-PY lick, phase 날들의 쥐별 평균 "
               f"({LP_SRC_KR} 의 비교 c1); Yoked: Active 만 (6-10일 Passive 그룹의 lick 신호는 lick 이 아님). [그룹 안, 0 대비 변화; "
               f"정확 Wilcoxon signed-rank; 패키지의 세션 안 검정 {P('lp', c1('BL', 'Active'), 'bh_m', 'i')}개 (비교 c1, 모든 측정 · phase · 그룹) 에 BH] natural reward: "
               f"Baseline {wit_s('lp', c1('BL', 'Active'), 'Active', 'kr')}, q {qq(c1('BL', 'Active'))}; "
               f"{wit_s('lp', c1('BL', 'Passive'), 'Passive', 'kr')}, q {qq(c1('BL', 'Passive'))}; Withdrawal "
               f"{wit_s('lp', c1('WD', 'Active'), 'Active', 'kr')}, q {qq(c1('WD', 'Active'))}; "
               f"{wit_s('lp', c1('WD', 'Passive'), 'Passive', 'kr')}, q {qq(c1('WD', 'Passive'))}. 모르핀: Yoked "
               f"{wit_s('lp', c1('YK', 'Active'), 'Active', 'kr')}, q {qq(c1('YK', 'Active'))}; Equal Access "
               f"{wit_s('lp', c1('EA', 'Active'), 'Active', 'kr')}, q {qq(c1('EA', 'Active'))}; "
               f"{wit_s('lp', c1('EA', 'Passive'), 'Passive', 'kr')}, q {qq(c1('EA', 'Passive'))}; Re-exposure "
               f"{wit_s('lp', c1('RE', 'Active'), 'Active', 'kr')}, q {qq(c1('RE', 'Active'))}; "
               f"{wit_s('lp', c1('RE', 'Passive'), 'Passive', 'kr')}, q {qq(c1('RE', 'Passive'))}. [BH 뒤에는 안 보임] Re-exposure "
               f"(보정 전 p {P('lp', c1('RE', 'Passive'), 'p_head', 'p')}) 와 Equal Access (p {P('lp', c1('EA', 'Passive'), 'p_head', 'p')}) "
               f"의 Passive 그룹은 약하게 줄었고, BH 뒤에는 차이 안 보임. [코호트] 이전 Active 쥐는 Equal Access 에서도 줄었고 (이전 "
               f"{P('lp', c1('EA', 'Active'), 'effect_prev', 'e')}, 새 {P('lp', c1('EA', 'Active'), 'effect_new', 'e')}; 이질성 p "
               f"{P('lp', c1('EA', 'Active'), 'p_het', 'p')}), Re-exposure 에서는 코호트 방향이 반대 (이전 "
               f"{P('lp', c1('RE', 'Active'), 'effect_prev', 'e')}, 새 {P('lp', c1('RE', 'Active'), 'effect_new', 'e')}; 이질성 p "
               f"{P('lp', c1('RE', 'Active'), 'p_het', 'p')}): Active 의 합친 '모르핀 날 감소 안 보임' 에는 반대 방향의 두 코호트가 섞임. "
               f"[검정 안 함] phase 사이 차이 자체는 검정하지 않음; phase 마다 따로 검정. [이 변화의 Active vs Passive 그룹, 비교 c2] "
               f"yoke pair 차이 안 보임: Baseline {fam_s('lp', 'c2_lpm_BL', 'kr')}, q {qq('c2_lpm_BL')}; Equal Access "
               f"{fam_s('lp', 'c2_lpm_EA', 'kr')}, q {qq('c2_lpm_EA')}; Withdrawal {fam_s('lp', 'c2_lpm_WD', 'kr')}, q "
               f"{qq('c2_lpm_WD')}; Re-exposure {fam_s('lp', 'c2_lpm_RE', 'kr')}, q {qq('c2_lpm_RE')}. "
               f"{star11('S3_drops780_EqualAccess_AvsP', 'kr')} [출처] {LP_SRC_KR}: 검정 c1_lpm_*, c2_lpm_*; 그림 = "
               f"mouse_change_values.csv 의 c1 값 (= mouse_phase_values.csv 의 lpm_l − lpm_e); 표시의 q 는 figs_A.py 와 check_A.py "
               f"가 칸마다 다시 계산 (두 코호트 q = 패키지 q). " + RULES_KR,
      claims=[("lp", c1("EA", "Active"), "n_neg_prev == n_prev and effect_prev < 0 and q_bh >= 0.05"),     # fix 1
              ("lp", c1("EA", "Passive"), "n_neg_prev >= n_prev - 1 and effect_prev < 0 and q_bh >= 0.05"),
              ("lp", c1("BL", "Active"), "q_bh < 0.05 and n_neg == n and effect < 0"),
              ("lp", c1("BL", "Passive"), "q_bh < 0.05 and n_neg == n and effect < 0"),
              ("lp", c1("WD", "Active"), "q_bh < 0.05 and effect < 0"),
              ("lp", c1("WD", "Passive"), "q_bh < 0.05 and effect < 0"),
              ("lp", c1("YK", "Active"), "q_bh >= 0.05"), ("lp", c1("EA", "Active"), "q_bh >= 0.05"),
              ("lp", c1("EA", "Passive"), "q_bh >= 0.05"), ("lp", c1("RE", "Active"), "q_bh >= 0.05"),
              ("lp", c1("RE", "Passive"), "q_bh >= 0.05"),
              ("lp", "c2_lpm_BL", "q_bh >= 0.05"), ("lp", "c2_lpm_EA", "q_bh >= 0.05"),
              ("lp", "c2_lpm_WD", "q_bh >= 0.05"), ("lp", "c2_lpm_RE", "q_bh >= 0.05")])

# ================================================================================================ A12bp bout starts by phase
# deck v3 (12-11, audit H09): bout starts / min by phase, Active vs Passive group (microstructure A_*, the sealed
# one-cohort rules; exact lick times = headline, frame-sampled = sensitivity); within-bout rate in the notes
bp = "A_bout_starts_min_"
wb = "A_within_bout_hz_"
slide(id="A12bp", topic="bout starts / min by phase (audit H09)", figure="figs_A/A12bp_bout_starts_by_phase.png",
      title_en="Bout starts / min by phase: on morphine Active mice started more bouts than the Passive group (own PR)",
      title_kr="phase 별 분당 bout 시작: 모르핀 날에는 Active 쥐가 Passive 그룹 (own PR) 보다 bout 을 더 자주 시작했다",
      message_en="Every yoke pair on Equal Access and Re-exposure, in both cohorts; within-bout rate: no detectable group "
                 "difference.",
      message_kr="Equal Access · Re-exposure 에서 두 코호트의 모든 yoke pair; within-bout rate 는 그룹 차이 안 보임.",
      highlight_en=f"Rule figure as A3 (legend 'Passive group': the figure includes the yoked days), y = bout starts / min "
                   f"in the first 780 s. Amber band over Equal Access, Withdrawal and Re-exposure; grey replay band on Yoked "
                   f"(Passive group not drawn). Marks: Active vs Passive group per phase, yoke-pair exact sign-flip. Both "
                   f"cohorts together: label 'Active higher on morphine: Equal Access {P('mic', bp + 'EA_AvsP', 'n_pos', 'i')} "
                   f"of {P('mic', bp + 'EA_AvsP', 'n_families', 'i')}, Re-exposure {P('mic', bp + 'RE_AvsP', 'n_pos', 'i')} of "
                   f"{P('mic', bp + 'RE_AvsP', 'n_families', 'i')}; Withdrawal: Passive group higher in "
                   f"{P('mic', bp + 'WD_AvsP', 'n_neg', 'i')} of {P('mic', bp + 'WD_AvsP', 'n_families', 'i')} yoke pairs', "
                   f"arrows from below into the three gaps.",
      highlight_kr=f"A3 처럼 그린 규칙 그림 (범례 'Passive group': yoked 날이 들어 있음), y = 처음 780 s 의 분당 bout 시작. Equal "
                   f"Access · Withdrawal · Re-exposure 노란 띠; Yoked 회색 replay 띠 (Passive 그룹 안 그림). 표시: phase 마다 "
                   f"Active vs Passive 그룹, yoke pair 정확 sign-flip. 두 코호트 함께: 라벨 'Active higher on morphine: Equal "
                   f"Access {P('mic', bp + 'EA_AvsP', 'n_pos', 'i')} of {P('mic', bp + 'EA_AvsP', 'n_families', 'i')}, "
                   f"Re-exposure {P('mic', bp + 'RE_AvsP', 'n_pos', 'i')} of {P('mic', bp + 'RE_AvsP', 'n_families', 'i')}; "
                   f"Withdrawal: Passive group higher in {P('mic', bp + 'WD_AvsP', 'n_neg', 'i')} of "
                   f"{P('mic', bp + 'WD_AvsP', 'n_families', 'i')} yoke pairs', 아래에서 세 틈으로 화살표.",
      notes_en=f"[Measure] bout starts / min = new bouts (a lick after a gap >= 1 s) per min in the first 780 s, exact "
               f"lick times (new cohort Saleae 20 MHz, previous Python log 1 ms) = the microstructure headline; each mouse's "
               f"mean over the phase's days (Baseline days 3-5); Yoked: Active only. [One cohort, yoke-pair] Baseline: "
               f"{fam('mic', bp + 'BL_AvsP', 'bout starts/min')}. Equal Access: {fam('mic', bp + 'EA_AvsP', 'bout starts/min')}. "
               f"Withdrawal (natural reward): {fam('mic', bp + 'WD_AvsP', 'bout starts/min')}. Re-exposure: "
               f"{fam('mic', bp + 'RE_AvsP', 'bout starts/min')}. [Sensitivity, frame-sampled licks] Equal Access "
               f"{fam_s('mic', bp + 'EA_AvsP_FRM')}; Withdrawal {fam_s('mic', bp + 'WD_AvsP_FRM')}; Re-exposure "
               f"{fam_s('mic', bp + 'RE_AvsP_FRM')}. [Within-bout rate (Hz), yoke-pair: no detectable group difference] "
               f"Baseline {fam_s('mic', wb + 'BL_AvsP')}; Equal Access {fam_s('mic', wb + 'EA_AvsP')} (Equal Access: the "
               f"cohorts point opposite ways (previous {P('mic', wb + 'EA_AvsP', 'effect_prev', 'e')}, new "
               f"{P('mic', wb + 'EA_AvsP', 'effect_new', 'e')} Hz), so no pooled claim there, audit M07); Withdrawal "
               f"{fam_s('mic', wb + 'WD_AvsP')}; Re-exposure {fam_s('mic', wb + 'RE_AvsP')} - the group difference is how "
               f"often the mice start a bout, not how fast they lick in it; the within-bout rate fell from Baseline in both "
               f"groups on morphine (Equal Access {wit_s('mic', wb + 'EA_vsBL_Active', 'Active')}; "
               f"{wit_s('mic', wb + 'EA_vsBL_Passive', 'Passive')}). [Within group, bout starts against own Baseline] Passive "
               f"group (own PR): Equal Access {wit_s('mic', bp + 'EA_vsBL_Passive', 'Passive')}, Re-exposure "
               f"{wit_s('mic', bp + 'RE_vsBL_Passive', 'Passive')}; Active: Withdrawal {wit_s('mic', bp + 'WD_vsBL_Active', 'Active')}, "
               f"Equal Access {wit_s('mic', bp + 'EA_vsBL_Active', 'Active')} - the shape of PR and licks/min. "
               f"{star11('S3_drops780_EqualAccess_AvsP')} Re-exposure: Active "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_A', 'm')} vs Passive group "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_P', 'm')} drops. [n] yoke pairs 10 (Baseline, Equal "
               f"Access) / 9 (from day 14). [Source] COMBINED/ONE_COHORT_EXTRA_20261209/microstructure (tests.csv A_*, "
               f"mouse_phase_values.csv h_bout_starts_min, family_values.csv; the drawn values reproduce every yoke-pair "
               f"d). " + RULES_EN,
      notes_kr=f"[측정] 분당 bout 시작 = 처음 780 s 에서 분당 새 bout 수 (1 s 이상 간격 뒤의 lick), exact lick 시각 (새 코호트 "
               f"Saleae 20 MHz, 이전 Python log 1 ms) = microstructure headline; phase 날들의 쥐별 평균 (Baseline 3-5일); Yoked: "
               f"Active 만. [한 코호트, yoke pair] Baseline: {fam('mic', bp + 'BL_AvsP', 'bout starts/min', 'kr')}. Equal Access: "
               f"{fam('mic', bp + 'EA_AvsP', 'bout starts/min', 'kr')}. Withdrawal (natural reward): "
               f"{fam('mic', bp + 'WD_AvsP', 'bout starts/min', 'kr')}. Re-exposure: {fam('mic', bp + 'RE_AvsP', 'bout starts/min', 'kr')}. "
               f"[민감도, frame-sampled lick] Equal Access {fam_s('mic', bp + 'EA_AvsP_FRM', 'kr')}; Withdrawal "
               f"{fam_s('mic', bp + 'WD_AvsP_FRM', 'kr')}; Re-exposure {fam_s('mic', bp + 'RE_AvsP_FRM', 'kr')}. [within-bout rate "
               f"(Hz), yoke pair: 그룹 차이 안 보임] Baseline {fam_s('mic', wb + 'BL_AvsP', 'kr')}; Equal Access "
               f"{fam_s('mic', wb + 'EA_AvsP', 'kr')} (Equal Access: 코호트 방향이 반대 (이전 "
               f"{P('mic', wb + 'EA_AvsP', 'effect_prev', 'e')}, 새 {P('mic', wb + 'EA_AvsP', 'effect_new', 'e')} Hz) → 거기서는 합친 "
               f"주장 없음, audit M07); Withdrawal {fam_s('mic', wb + 'WD_AvsP', 'kr')}; Re-exposure "
               f"{fam_s('mic', wb + 'RE_AvsP', 'kr')} - 그룹 차이는 bout 을 얼마나 자주 시작하는가이지 bout 안에서 얼마나 빨리 "
               f"핥는가가 아님; within-bout rate 는 모르핀 날 두 그룹 모두 Baseline 보다 줄었음 (Equal Access "
               f"{wit_s('mic', wb + 'EA_vsBL_Active', 'Active', 'kr')}; {wit_s('mic', wb + 'EA_vsBL_Passive', 'Passive', 'kr')}). "
               f"[그룹 안, bout 시작의 자기 Baseline 대비] Passive 그룹 (own PR): Equal Access "
               f"{wit_s('mic', bp + 'EA_vsBL_Passive', 'Passive', 'kr')}, Re-exposure {wit_s('mic', bp + 'RE_vsBL_Passive', 'Passive', 'kr')}; "
               f"Active: Withdrawal {wit_s('mic', bp + 'WD_vsBL_Active', 'Active', 'kr')}, Equal Access "
               f"{wit_s('mic', bp + 'EA_vsBL_Active', 'Active', 'kr')} - PR, licks/min 의 모양과 일치. "
               f"{star11('S3_drops780_EqualAccess_AvsP', 'kr')} Re-exposure: Active "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_A', 'm')} vs Passive 그룹 "
               f"{P('beh', 'S3_drops780_Re-exposure_AvsP', 'median_P', 'm')} drop. [n] yoke pair 10 (Baseline, Equal Access) / 9 "
               f"(14일부터). [출처] COMBINED/ONE_COHORT_EXTRA_20261209/microstructure (tests.csv A_*, mouse_phase_values.csv "
               f"h_bout_starts_min, family_values.csv; 그린 값이 yoke pair d 를 모두 재현). " + RULES_KR,
      claims=[("mic", bp + "EA_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_pos == n_families"),
              ("mic", bp + "RE_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_pos == n_families"),
              ("dir", "mic/" + bp + "EA_AvsP", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("dir", "mic/" + bp + "RE_AvsP", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("mic", wb + "BL_AvsP", "p_signflip >= 0.05"), ("mic", wb + "EA_AvsP", "p_signflip >= 0.05"),
              ("mic", wb + "WD_AvsP", "p_signflip >= 0.05"), ("mic", wb + "RE_AvsP", "p_signflip >= 0.05"),
              ("mic", bp + "WD_AvsP", "p_signflip < 0.05 and effect < 0")])

# ================================================================================================ A12ibi inter-bout interval
# deck v3.3 (12-12): user "bout interval?" -> "Yes, add it". COMBINED\LICK_PUPIL_PATTERNS_20261210 (comparison a, b, c1;
# RULES.md sealed before any result; EXPLORATORY); marks = the package's BH q over its 32 Active vs Passive group tests
ib = "a_ibi_s_"
slide(id="A12ibi", topic="inter-bout interval by phase (user 12-12)", figure="figs_A/A12ibi_inter_bout_interval.png",
      title_en="Inter-bout interval by phase: shorter in Active mice on Equal Access; no detectable group difference in "
               "the other phases",
      title_kr="phase 별 inter-bout interval: Equal Access 에서 Active 쥐가 더 짧았고, 다른 phase 에서는 그룹 차이 안 보임",
      message_en=f"Equal Access: shorter in {P('lp', ib + 'EA', 'n_neg', 'i')} of {P('lp', ib + 'EA', 'n_families', 'i')} "
                 f"yoke pairs; the Active mice also earned more drops there (choice history + dose).",
      message_kr=f"Equal Access 에서 yoke pair {P('lp', ib + 'EA', 'n_families', 'i')} 중 {P('lp', ib + 'EA', 'n_neg', 'i')}에서 "
                 f"Active 가 짧았음; 그 phase 에서 Active 가 drop 도 더 얻음 (선택 이력 + 양).",
      highlight_en=f"Rule figure as A3lpm (legend 'Passive group': the figure includes the yoked days), y = inter-bout "
                   f"interval in the first 780 s (s). Amber band over Equal Access; grey replay band on Yoked (Passive group "
                   f"not drawn). Marks: Active vs Passive group per phase, yoke-pair exact sign-flip, BH q over the "
                   f"package's 32 Active vs Passive group tests (in each panel). Both cohorts together: label 'Equal Access: "
                   f"Active shorter in {P('lp', ib + 'EA', 'n_neg', 'i')} of {P('lp', ib + 'EA', 'n_families', 'i')} yoke "
                   f"pairs', an arrow from below into that gap.",
      highlight_kr=f"A3lpm 처럼 그린 규칙 그림 (범례 'Passive group': yoked 날이 들어 있음), y = 처음 780 s 의 inter-bout "
                   f"interval (s). Equal Access 노란 띠; Yoked 회색 replay 띠 (Passive 그룹 안 그림). 표시: phase 마다 Active vs "
                   f"Passive 그룹, yoke pair 정확 sign-flip, 패키지의 Active vs Passive 그룹 검정 32개에 BH 한 q (칸마다). 두 코호트 "
                   f"함께: 라벨 'Equal Access: Active shorter in {P('lp', ib + 'EA', 'n_neg', 'i')} of "
                   f"{P('lp', ib + 'EA', 'n_families', 'i')} yoke pairs', 아래에서 그 틈으로 화살표.",
      notes_en=f"[Definitions] Bout = a run of licks; a pause of 1 s or more starts a new bout. Inter-bout interval = the "
               f"pause from the last lick of one bout to the first lick of the next (1 s or more by definition); per session "
               f"the median over the first 780 s; each mouse's mean over the phase's days (Baseline days 3-5). Yoked: Active "
               f"only (the Passive group's lick signals on days 6-10 are not licks). Marks = BH over the package's 32 Active "
               f"vs Passive group tests (its sealed rule RULES_v3). [One cohort, yoke-pair] Baseline: {fam('lp', ib + 'BL', 's')}. "
               f"Equal Access: {fam('lp', ib + 'EA', 's')}. Withdrawal (natural reward): {fam('lp', ib + 'WD', 's')}. "
               f"Re-exposure: {fam('lp', ib + 'RE', 's')}. BH q: Baseline {P('lp', ib + 'BL', 'q_bh', 'p')}, Equal Access "
               f"{P('lp', ib + 'EA', 'q_bh', 'p')}, Withdrawal {P('lp', ib + 'WD', 'q_bh', 'p')}, Re-exposure "
               f"{P('lp', ib + 'RE', 'q_bh', 'p')} (Withdrawal and Re-exposure: p < 0.05 before BH, ns after). [Within group, "
               f"against own Baseline] Active: Equal Access {wit_s('lp', 'b_ibi_s_EA_Active', 'Active')}, Withdrawal "
               f"{wit_s('lp', 'b_ibi_s_WD_Active', 'Active')}, Re-exposure {wit_s('lp', 'b_ibi_s_RE_Active', 'Active')} (BH q "
               f"{P('lp', 'b_ibi_s_RE_Active', 'q_bh', 'p')}); Passive group (own PR): Equal Access "
               f"{wit_s('lp', 'b_ibi_s_EA_Passive', 'Passive')}, Re-exposure {wit_s('lp', 'b_ibi_s_RE_Passive', 'Passive')}. "
               f"[Within session, last − first 5 min] longer late on natural-reward days: Baseline Active "
               f"{wit_s('lp', 'c1_ibi_s_BL_Active', 'Active')}, Baseline Passive group "
               f"{wit_s('lp', 'c1_ibi_s_BL_Passive', 'Passive')}, Withdrawal Passive group "
               f"{wit_s('lp', 'c1_ibi_s_WD_Passive', 'Passive')} - the other side of the late fall in licks/min (slide 19). "
               f"{star11('S3_drops780_EqualAccess_AvsP')} [n] yoke pairs 10 (Baseline, Equal Access) / 9 (from day 14). "
               f"[Source] {LP_SRC_EN}: tests a_ibi_s_*, b_ibi_s_*, c1_ibi_s_*; figure = ibi_s_w of mouse_phase_values.csv, "
               f"the grey yoke-pair lines = the yoke pairs of family_values.csv (the drawn values reproduce every yoke-pair "
               f"d). " + RULES_EN,
      notes_kr=f"[정의] bout = 이어진 lick 묶음; 1 s 이상 쉬면 새 bout. inter-bout interval = 한 bout 의 마지막 lick 에서 다음 "
               f"bout 의 첫 lick 까지 쉰 시간 (정의상 1 s 이상); 세션마다 처음 780 s 의 중앙값; phase 날들의 쥐별 평균 (Baseline "
               f"3-5일). Yoked: Active 만 (6-10일 Passive 그룹의 lick 신호는 lick 이 아님). 표시 = 패키지의 Active vs Passive 그룹 "
               f"검정 32개에 BH (패키지 봉인 규칙 RULES_v3). [한 코호트, yoke pair] Baseline: {fam('lp', ib + 'BL', 's', 'kr')}. "
               f"Equal Access: {fam('lp', ib + 'EA', 's', 'kr')}. Withdrawal (natural reward): {fam('lp', ib + 'WD', 's', 'kr')}. "
               f"Re-exposure: {fam('lp', ib + 'RE', 's', 'kr')}. BH q: Baseline {P('lp', ib + 'BL', 'q_bh', 'p')}, Equal Access "
               f"{P('lp', ib + 'EA', 'q_bh', 'p')}, Withdrawal {P('lp', ib + 'WD', 'q_bh', 'p')}, Re-exposure "
               f"{P('lp', ib + 'RE', 'q_bh', 'p')} (Withdrawal · Re-exposure: BH 전 p < 0.05, BH 뒤 ns). [그룹 안, 자기 Baseline "
               f"대비] Active: Equal Access {wit_s('lp', 'b_ibi_s_EA_Active', 'Active', 'kr')}, Withdrawal "
               f"{wit_s('lp', 'b_ibi_s_WD_Active', 'Active', 'kr')}, Re-exposure {wit_s('lp', 'b_ibi_s_RE_Active', 'Active', 'kr')} "
               f"(BH q {P('lp', 'b_ibi_s_RE_Active', 'q_bh', 'p')}); Passive 그룹 (own PR): Equal Access "
               f"{wit_s('lp', 'b_ibi_s_EA_Passive', 'Passive', 'kr')}, Re-exposure {wit_s('lp', 'b_ibi_s_RE_Passive', 'Passive', 'kr')}. "
               f"[세션 안, 마지막 − 처음 5분] natural reward 날에 뒤쪽이 김: Baseline Active "
               f"{wit_s('lp', 'c1_ibi_s_BL_Active', 'Active', 'kr')}, Baseline Passive 그룹 "
               f"{wit_s('lp', 'c1_ibi_s_BL_Passive', 'Passive', 'kr')}, Withdrawal Passive 그룹 "
               f"{wit_s('lp', 'c1_ibi_s_WD_Passive', 'Passive', 'kr')} - 세션 뒤쪽 licks/min 감소의 다른 면 (19번 슬라이드). "
               f"{star11('S3_drops780_EqualAccess_AvsP', 'kr')} [n] yoke pair 10 (Baseline, Equal Access) / 9 (14일부터). "
               f"[출처] {LP_SRC_KR}: 검정 a_ibi_s_*, b_ibi_s_*, c1_ibi_s_*; 그림 = mouse_phase_values.csv 의 ibi_s_w, 회색 yoke "
               f"pair 선 = family_values.csv 의 yoke pair (그린 값이 yoke pair d 를 모두 재현). " + RULES_KR,
      claims=[("lp", ib + "EA", "q_bh < 0.05 and effect < 0"), ("lp", ib + "BL", "q_bh >= 0.05"),
              ("lp", ib + "WD", "q_bh >= 0.05 and p_head < 0.05"), ("lp", ib + "RE", "q_bh >= 0.05 and p_head < 0.05"),
              ("lp", "b_ibi_s_RE_Active", "q_bh < 0.05 and effect < 0"),
              ("lp", "c1_ibi_s_BL_Active", "q_bh < 0.05 and effect > 0"),
              ("lp", "c1_ibi_s_BL_Passive", "q_bh < 0.05 and effect > 0"),
              ("lp", "c1_ibi_s_WD_Passive", "q_bh < 0.05 and effect > 0"),
              ("beh", "S3_drops780_EqualAccess_AvsP", "effect > 0 and p_signflip < 0.05")])

# ================================================================================================ A12 bout starts
g8 = "S8_bouts780_"
slide(id="A12", topic="bout starts / min flip at 13->14 and 16->17 (XA2)",
      figure="figs_A/A12_bout_starts_switch.png",
      title_en="Bout starts / min flipped at both reward switches",
      title_kr="분당 bout 시작이 두 보상 전환에서 모두 뒤집혔다",
      # fix round 4 (12-10, binding format: one message <= 125 characters); the two no-switch pairs (12→13, 15→16) are
      # named in the notes (Controls, no reward change)
      message_en="Every yoke pair below 0 off morphine (13→14), above 0 back on it (16→17),\nboth cohorts; no detectable split "
                 "without a switch.",                     # ('\n' = the spec's own break: '(16→17)' stays on line 1)
      message_kr="모르핀이 끊길 때 (13→14) 모든 yoke pair 가 0 아래, 돌아올 때 (16→17) 모두 0 위, 두 코호트 모두; 보상이 안 바뀐 "
                 "두 날 쌍은 갈림 안 보임.",
      highlight_en=f"Rule figure, columns 12→13, 13→14, 15→16, 16→17 (legend 'Passive group (own PR)'), y = change in "
                   f"bout starts / min. Amber bands on 13→14 and 16→17. Marks: Active vs Passive group per day pair "
                   f"(yoke-pair exact sign-flip). Both cohorts together: label 'change lower in Active off morphine (13→14): "
                   f"{P('beh', g8 + '13to14_AvsP', 'n_neg', 'i')} of {P('beh', g8 + '13to14_AvsP', 'n_families', 'i')} yoke pairs; "
                   f"higher back on morphine (16→17): {P('beh', g8 + '16to17_AvsP', 'n_pos', 'i')} of "
                   f"{P('beh', g8 + '16to17_AvsP', 'n_families', 'i')}', arrows from below into the two gaps.",
      highlight_kr=f"규칙 그림, 칸 12→13, 13→14, 15→16, 16→17 (범례 'Passive group (own PR)'), y = 분당 bout 시작 변화. 13→14 · "
                   f"16→17 노란 띠. 표시: 날 쌍마다 Active vs Passive 그룹 (yoke pair 정확 sign-flip). 두 코호트 함께: 라벨 "
                   f"'change lower in Active off morphine (13→14): {P('beh', g8 + '13to14_AvsP', 'n_neg', 'i')} of "
                   f"{P('beh', g8 + '13to14_AvsP', 'n_families', 'i')} yoke pairs; higher back on morphine (16→17): "
                   f"{P('beh', g8 + '16to17_AvsP', 'n_pos', 'i')} of {P('beh', g8 + '16to17_AvsP', 'n_families', 'i')}', 아래에서 "
                   f"두 틈으로 화살표.",
      notes_en=f"[Definitions] Bout = a run of licks; a pause of 1 s or more starts a new bout. Bout starts per min = the number of bouts in the first 780 s / 13. Change = later day − earlier day, per mouse; yoke-pair d = the Active mouse's change − its Passive-group partner's change. 'Flipped' = the sign of d reversed between the two reward switches: below 0 in every yoke pair when morphine stopped (13→14), above 0 in every yoke pair when it came back (16→17). [Measure] bout starts per min in the first 780 s (a new bout after a gap >= 1 s; frame-sampled licks = "
               f"the XA2 / NC2-07 pre-set rule); change = later day − earlier day per mouse. [One cohort, yoke-pair] "
               f"13→14: {fam('beh', g8 + '13to14_AvsP', 'bout starts/min')}. 16→17: "
               f"{fam('beh', g8 + '16to17_AvsP', 'bout starts/min')}. Controls (no reward change): 12→13 "
               f"{fam_s('beh', g8 + '12to13_AvsP')}; 15→16 {fam_s('beh', g8 + '15to16_AvsP')}. [Within group] 13→14 "
               f"{wit_s('beh', g8 + '13to14_Active', 'Active')}, {wit_s('beh', g8 + '13to14_Passive', 'Passive')}; 16→17 "
               f"{wit_s('beh', g8 + '16to17_Active', 'Active')}, {wit_s('beh', g8 + '16to17_Passive', 'Passive')}. "
               f"[Sensitivity, exact lick times (new Saleae 20 MHz, previous Python log 1 ms)] 13→14 "
               f"{fam_s('mic', 'B_bout_starts_min_13to14_AvsP')}; 16→17 {fam_s('mic', 'B_bout_starts_min_16to17_AvsP')}. "
               f"{M06_M07('en')} [★11 intake] day 13 {fam_s('beh', 'S6_drops780_d13_AvsP')}; day 17 "
               f"{fam_s('beh', 'S7_drops780_d17_AvsP')}: {NOSUB_EN}. [Source] behaviour/tests.csv S8_* (checked "
               f"against COMBINED/XA2 pooled_transition_rows.csv), microstructure/tests.csv B_*. " + RULES_EN,
      notes_kr=f"[정의] bout = 이어진 lick 묶음; 1 s 이상 쉬면 새 bout. 분당 bout 시작 = 처음 780 s 안 bout 수 / 13. 변화 = 쥐마다 뒤 날 − 앞 날; yoke pair d = Active 쥐 변화 − 자기 Passive 그룹 짝 변화. '뒤집힘' = 두 보상 전환에서 d 의 부호가 반대: 모르핀이 끊길 때 (13→14) 모든 yoke pair 가 0 아래, 돌아올 때 (16→17) 모든 yoke pair 가 0 위. [측정] 처음 780 s 의 분당 bout 시작 (1 s 이상 간격 뒤 새 bout; frame-sampled lick = XA2 / NC2-07 사전 규칙); "
               f"변화 = 쥐마다 뒤 날 − 앞 날. [한 코호트, yoke pair] 13→14: {fam('beh', g8 + '13to14_AvsP', 'bout starts/min', 'kr')}. "
               f"16→17: {fam('beh', g8 + '16to17_AvsP', 'bout starts/min', 'kr')}. 대조 (보상 안 바뀜): 12→13 "
               f"{fam_s('beh', g8 + '12to13_AvsP', 'kr')}; 15→16 {fam_s('beh', g8 + '15to16_AvsP', 'kr')}. [그룹 안] 13→14 "
               f"{wit_s('beh', g8 + '13to14_Active', 'Active', 'kr')}, {wit_s('beh', g8 + '13to14_Passive', 'Passive', 'kr')}; "
               f"16→17 {wit_s('beh', g8 + '16to17_Active', 'Active', 'kr')}, {wit_s('beh', g8 + '16to17_Passive', 'Passive', 'kr')}. "
               f"[민감도, exact lick 시각 (새 Saleae 20 MHz, 이전 Python log 1 ms)] 13→14 "
               f"{fam_s('mic', 'B_bout_starts_min_13to14_AvsP', 'kr')}; 16→17 {fam_s('mic', 'B_bout_starts_min_16to17_AvsP', 'kr')}. "
               f"{M06_M07('kr')} [★11 섭취] 13일 {fam_s('beh', 'S6_drops780_d13_AvsP', 'kr')}; 17일 "
               f"{fam_s('beh', 'S7_drops780_d17_AvsP', 'kr')}: {NOSUB_KR}. [출처] behaviour/tests.csv S8_* (COMBINED/XA2 "
               f"pooled_transition_rows.csv 로 확인), "
               f"microstructure/tests.csv B_*. " + RULES_KR,
      claims=[("beh", g8 + "13to14_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_neg == n_families"),
              ("beh", g8 + "16to17_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and n_pos == n_families"),
              ("dir", "beh/" + g8 + "13to14_AvsP", "n_neg_prev == n_fam_prev and n_neg_new == n_fam_new"),
              ("dir", "beh/" + g8 + "16to17_AvsP", "n_pos_prev == n_fam_prev and n_pos_new == n_fam_new"),
              ("beh", g8 + "12to13_AvsP", "p_signflip >= 0.05 and p_strat >= 0.05"),
              ("beh", g8 + "15to16_AvsP", "p_signflip >= 0.05 and p_strat >= 0.05"),
              ("mic", "B_bout_starts_min_13to14_AvsP", "p_signflip < 0.05 and p_strat < 0.05"),
              ("mic", "B_bout_starts_min_16to17_AvsP", "p_signflip < 0.05 and p_strat < 0.05")])

# ================================================================================================ A13 REENG
slide(id="A13", topic="REENG P2 (30-s pauses that end within 2 min)", figure="figs_A/A13_returns_after_pause.png",
      title_en="REENG P2 (30-s pauses that end within 2 min): in Re-exposure higher in Active mice, lower in the "
               "Passive group (own PR)",
      title_kr="30-s pause 뒤 REENG P2 (2분 안에 끝나는 pause 비율): Re-exposure 에서 Active 쥐는 높고, Passive 그룹 "
               "(own PR) 은 낮았다",
      # fix round 4 (12-10, binding format: one message <= 125 characters): 'in Withdrawal the Passive group came back
      # more' moved to the notes (after the levels)
      message_en=f"From Withdrawal to Re-exposure the yoke-pair difference flipped from below to above 0 in "
                 f"{P('A', 'A13_dP2_AvsP', 'n_pos', 'i')} of {P('A', 'A13_dP2_AvsP', 'n_families', 'i')} yoke pairs, in both "
                 f"cohorts.",
      message_kr=f"Withdrawal → Re-exposure 에서 yoke pair 차이가 0 아래에서 위로 뒤집힘 (yoke pair "
                 f"{P('A', 'A13_dP2_AvsP', 'n_families', 'i')}개 중 {P('A', 'A13_dP2_AvsP', 'n_pos', 'i')}, 두 코호트 모두).",
      # v3: THE UNIFORM FIGURE RULE (fig_grammar); the label says what the test counts (the change, Withdrawal ->
      # Re-exposure); the counts below are placeholders (rendered from the tables)
      highlight_en=f"Rule figure (legend 'Passive group (own PR)'), y = REENG P2. Amber band over Withdrawal and "
                   f"Re-exposure. Marks: Active vs Passive group at each phase and, bracket over Withdrawal → Re-exposure, on "
                   f"the change (the slide's headline test), yoke-pair exact sign-flip. Both cohorts together: label 'change "
                   f"from Withdrawal to Re-exposure larger in Active: {P('A', 'A13_dP2_AvsP', 'n_pos', 'i')} of "
                   f"{P('A', 'A13_dP2_AvsP', 'n_families', 'i')} yoke pairs', arrows from below to the Active mice of Withdrawal "
                   f"and Re-exposure (their rise is the change).",
      highlight_kr=f"규칙 그림 (범례 'Passive group (own PR)'), y = REENG P2. Withdrawal · Re-exposure 노란 띠. 표시: phase 마다 "
                   f"Active vs Passive 그룹, 그리고 Withdrawal → Re-exposure 괄호 = 변화 (슬라이드의 headline 검정), yoke pair "
                   f"정확 sign-flip. 두 코호트 함께: 라벨 'change from Withdrawal to Re-exposure larger in Active: "
                   f"{P('A', 'A13_dP2_AvsP', 'n_pos', 'i')} of {P('A', 'A13_dP2_AvsP', 'n_families', 'i')} yoke pairs', 아래에서 "
                   f"Withdrawal · Re-exposure 의 Active 쥐로 화살표 (그 증가가 변화).",
      notes_en=f"[Measure] REENG P2 = share of 30-s pauses (a lick followed by >= 30 s without a lick) that end within 2 min "
               f"after the 30-s mark (Kaplan-Meier, per mouse x phase; REENG pr2_per_mouse.csv; own-PR sessions days 3-18, "
               f"new cohort first 910 s Saleae licks, previous first 780 s frame licks = REENG's sealed design). [One "
               f"cohort, yoke-pair, new here] change Withdrawal → Re-exposure: "
               f"{fam('A', 'A13_dP2_AvsP', '')}. Levels: Withdrawal {fam_s('A', 'A13_P2_WD_AvsP')}; Re-exposure "
               f"{fam_s('A', 'A13_P2_RE_AvsP')}; Equal Access {fam_s('A', 'A13_P2_EA_AvsP')}; Baseline "
               f"{fam_s('A', 'A13_P2_BL_AvsP')} (n yoke pairs with values: Baseline / Equal Access "
               f"{P('A', 'A13_P2_BL_AvsP', 'n_families', 'i')}, Withdrawal / Re-exposure "
               f"{P('A', 'A13_P2_WD_AvsP', 'n_families', 'i')}); in Withdrawal the Passive group's REENG P2 was higher (the "
               f"Withdrawal level: A − P below 0). [Within group, change] "
               f"{wit('A', 'A13_dP2_Active', 'Active', '')}; {wit('A', 'A13_dP2_Passive', 'Passive', '')}. [REENG's own "
               f"pre-registered test, quoted as registered] P-R2 (cohort-stratified exact label permutation, one-sided A > "
               f"P): T = {P('reeng', 'P-R2', 'effect', 'f2')} (95 % CI {P('reeng', 'P-R2', 'ci_lo', 'f2')} to "
               f"{P('reeng', 'P-R2', 'ci_hi', 'f2')}), p {P('reeng', 'P-R2', 'p', 'p')}, Holm p "
               f"{P('reeng', 'P-R2', 'p_holm', 'p')}. P-R1 (shape of the REENG hazard) was NOT tested (its recovery gate "
               f"failed); P-R3 (switch days): p {P('reeng', 'P-R3', 'p', 'p')}. [Caveat] Withdrawal comes before "
               f"Re-exposure (day order is inside the within-group change). {M10('en')} [★11 intake] Re-exposure drops "
               f"{fam_s('beh', 'S3_drops780_Re-exposure_AvsP')}; {NOSUB_EN} (dose and history cannot be split here). "
               f"[Source] NEXT_LEVEL_20261207/REENG (pr2_per_mouse.csv, "
               f"contrasts_tests.csv); tests_A.csv (compute_A.py); figure: the P2 values of pr2_per_mouse.csv, the grey "
               f"yoke-pair lines = the yoke pairs of family_A.csv (the drawn values reproduce every yoke-pair d). " + RULES_EN,
      notes_kr=f"[측정] REENG P2 = 30초 pause (lick 뒤 30 s 이상 lick 없음) 가 30초 표시 뒤 2분 안에 끝나는 비율 (Kaplan-Meier, 쥐 x "
               f"phase; REENG pr2_per_mouse.csv; 3-18일 자기 PR 세션, 새 코호트 처음 910 s Saleae lick, 이전 처음 780 s frame lick = "
               f"REENG 의 봉인 설계). [한 코호트, yoke pair, 여기서 새로] Withdrawal → Re-exposure 변화: "
               f"{fam('A', 'A13_dP2_AvsP', '', 'kr')}. 수준: Withdrawal {fam_s('A', 'A13_P2_WD_AvsP', 'kr')}; Re-exposure "
               f"{fam_s('A', 'A13_P2_RE_AvsP', 'kr')}; Equal Access {fam_s('A', 'A13_P2_EA_AvsP', 'kr')}; Baseline "
               f"{fam_s('A', 'A13_P2_BL_AvsP', 'kr')} (값이 있는 yoke pair: Baseline / Equal Access "
               f"{P('A', 'A13_P2_BL_AvsP', 'n_families', 'i')}, Withdrawal / Re-exposure "
               f"{P('A', 'A13_P2_WD_AvsP', 'n_families', 'i')}); Withdrawal 에서는 Passive 그룹의 REENG P2 가 더 높음 (Withdrawal "
               f"수준: A − P 가 0 아래). [그룹 안, 변화] {wit('A', 'A13_dP2_Active', 'Active', '', 'kr')}; "
               f"{wit('A', 'A13_dP2_Passive', 'Passive', '', 'kr')}. [REENG 자체 사전 등록 검정, 등록된 그대로 인용] P-R2 (코호트 "
               f"층화 정확 라벨 순열, 단측 A > P): T = {P('reeng', 'P-R2', 'effect', 'f2')} (95 % CI "
               f"{P('reeng', 'P-R2', 'ci_lo', 'f2')} ~ {P('reeng', 'P-R2', 'ci_hi', 'f2')}), p {P('reeng', 'P-R2', 'p', 'p')}, Holm "
               f"p {P('reeng', 'P-R2', 'p_holm', 'p')}. P-R1 (REENG hazard 의 모양) 은 검정 안 함 (recovery 관문 실패); P-R3 "
               f"(전환일): p {P('reeng', 'P-R3', 'p', 'p')}. [주의] Withdrawal 다음 Re-exposure (날 순서가 그룹 안 변화에 섞임). "
               f"{M10('kr')} [★11 섭취] Re-exposure drop {fam_s('beh', 'S3_drops780_Re-exposure_AvsP', 'kr')}; {NOSUB_KR} (양과 "
               f"이력은 여기서 나눌 수 없음). [출처] NEXT_LEVEL_20261207/REENG (pr2_per_mouse.csv, contrasts_tests.csv); "
               f"tests_A.csv (compute_A.py); 그림: pr2_per_mouse.csv 의 P2 값, 회색 yoke pair 선 = family_A.csv 의 yoke pair (그린 "
               f"값이 yoke pair d 를 모두 재현). " + RULES_KR,
      claims=[("A", "A13_dP2_AvsP", "p_signflip < 0.05 and p_strat < 0.05 and effect > 0 and p_het >= 0.05"),
              ("dir", "A/A13_dP2_AvsP", "mean_d_prev > 0 and mean_d_new > 0"),
              ("A", "A13_P2_WD_AvsP", "p_signflip < 0.05 and effect < 0"),
              ("A", "A13_P2_RE_AvsP", "p_signflip < 0.05 and effect > 0"),
              ("A", "A13_dP2_Active", "p_wilcoxon < 0.05 and effect_prev > 0 and effect_new > 0"),
              ("A", "A13_dP2_Passive", "p_wilcoxon < 0.05 and effect_prev < 0 and effect_new < 0")])

# ================================================================================================ A14 rhythm
c5 = "C_early5_"
slide(id="A14", topic="ILI peak rises on morphine; within day 17 (I13-05)", figure="figs_A/A14_lick_rhythm.png",
      # merge 12-11 (V3_TODO C2, audit M05): the title no longer says the ILI peak stayed higher in Withdrawal in both
      # cohorts - the Active Withdrawal rise is mainly the new cohort's day 14 (claims: WD_vsBL_Active effect_new >
      # effect_prev, p_het < 0.05; the M05 day medians in the notes); the message says so
      title_en="ILI peak rose on morphine days in both cohorts",
      title_kr="ILI 봉우리는 두 코호트 모두 모르핀 날에 높아졌다",
      # fix round 4 (12-10, binding format: one message <= 125 characters): the mouse counts per phase are on the figure
      # (labels) and in the notes
      message_en="Active ILI peak was above Baseline in every morphine phase; in Withdrawal, mainly on the new cohort's "
                 "day 14.",
      message_kr="Active 쥐의 ILI 봉우리는 모든 모르핀 phase 에서 자기 Baseline 보다 높았고, Withdrawal 에서는 주로 새 "
                 "코호트의 14일에 높았다.",
      highlight_en=f"Rule figure (legend 'Passive group': Yoked = replay, the Passive group not drawn), y = ILI peak change "
                   f"from own Baseline (ms; higher = longer inter-lick interval). Amber bands on the morphine phases (Yoked, Equal Access, "
                   f"Re-exposure). Marks: each group's change against 0, exact Wilcoxon signed-rank (red = Active, blue = "
                   f"Passive group). Both cohorts together: label 'above own Baseline: Active "
                   f"{P('mic', c5 + 'YK_vsBL_Active', 'n_pos', 'i')}, {P('mic', c5 + 'EA_vsBL_Active', 'n_pos', 'i')} and "
                   f"{P('mic', c5 + 'RE_vsBL_Active', 'n_pos', 'i')} of {P('mic', c5 + 'YK_vsBL_Active', 'n_A', 'i')} mice on "
                   f"morphine; Withdrawal: Active {P('mic', c5 + 'WD_vsBL_Active', 'n_pos', 'i')} of "
                   f"{P('mic', c5 + 'WD_vsBL_Active', 'n_A', 'i')}, Passive group {P('mic', c5 + 'WD_vsBL_Passive', 'n_pos', 'i')} of "
                   f"{P('mic', c5 + 'WD_vsBL_Passive', 'n_P', 'i')}', arrows to the Active mice of the three morphine phases and "
                   f"to the Withdrawal Active and Passive-group mice.",
      highlight_kr=f"규칙 그림 (범례 'Passive group': Yoked = replay, Passive 그룹 안 그림), y = 자기 Baseline 대비 ILI peak 변화 "
                   f"(ms; 높을수록 lick 사이 간격이 김). 모르핀 phase (Yoked, Equal Access, Re-exposure) 노란 띠. 표시: 그룹마다 0 대비 "
                   f"변화, 정확 Wilcoxon signed-rank (빨강 = Active, 파랑 = Passive 그룹). 두 코호트 함께: 라벨 'above own "
                   f"Baseline: Active {P('mic', c5 + 'YK_vsBL_Active', 'n_pos', 'i')}, {P('mic', c5 + 'EA_vsBL_Active', 'n_pos', 'i')} "
                   f"and {P('mic', c5 + 'RE_vsBL_Active', 'n_pos', 'i')} of {P('mic', c5 + 'YK_vsBL_Active', 'n_A', 'i')} mice on "
                   f"morphine; Withdrawal: Active {P('mic', c5 + 'WD_vsBL_Active', 'n_pos', 'i')} of "
                   f"{P('mic', c5 + 'WD_vsBL_Active', 'n_A', 'i')}, Passive group {P('mic', c5 + 'WD_vsBL_Passive', 'n_pos', 'i')} of "
                   f"{P('mic', c5 + 'WD_vsBL_Passive', 'n_P', 'i')}', 모르핀 phase 셋의 Active 쥐와 Withdrawal 의 Active · "
                   f"Passive 그룹 쥐로 화살표.",
      notes_en=f"[Measure] ILI peak = peak of the ILI (inter-lick interval) density (KDE mode, 0.06-0.40 s, >= 20 ILIs), "
               f"first 5 min (0-300 s), LD-PY licks; higher ILI peak = longer interval between licks. [Pooling allowed] the previous Python log times "
               f"resolve the ILI peak (microstructure RULES_v2: Python vs exact time, median peak difference about 1 ms), "
               f"so the two cohorts are one here. [Within group, change from own Baseline (days 3-5)] Yoked "
               f"{wit('mic', c5 + 'YK_vsBL_Active', 'Active', 'ms')}; Equal Access "
               f"{wit('mic', c5 + 'EA_vsBL_Active', 'Active', 'ms')} (larger in the new cohort); "
               f"{wit_s('mic', c5 + 'EA_vsBL_Passive', 'Passive')}; Re-exposure "
               f"{wit('mic', c5 + 'RE_vsBL_Active', 'Active', 'ms')}; {wit_s('mic', c5 + 'RE_vsBL_Passive', 'Passive')}; "
               f"Withdrawal (natural reward, ILI peak still above Baseline; shown on the slide): "
               f"{wit('mic', c5 + 'WD_vsBL_Active', 'Active', 'ms')} - for Active mice mostly the new cohort; "
               f"{wit('mic', c5 + 'WD_vsBL_Passive', 'Passive', 'ms')} - so the ILI-peak rise is not specific to morphine days, "
               f"it is smaller in Withdrawal. [Yoke-pair] Equal Access "
               f"{fam_s('mic', c5 + 'EA_AvsP')}; Re-exposure {fam_s('mic', c5 + 'RE_AvsP')} (not robust: stratified p above "
               f"0.05, not claimed) - the ILI-peak rise is a within-group change, not a group difference. [Within day 17, new "
               f"here; not on the slide or in this figure] last 5 min − first 5 min ILI peak, Active: "
               f"{wit('A', 'A14_wchg_d17_Active', 'Active', 'ms')} - no detectable pooled change, heterogeneity p "
               f"{P('A', 'A14_wchg_d17_Active', 'p_het', 'p')}; all {P('A', 'A14_wchg_d17_Active', 'n_new', 'i')} new-cohort Active mice had a higher ILI peak late in day 17 "
               f"({P('A', 'A14_wchg_d17_Active', 'n_pos_new', 'i')} of {P('A', 'A14_wchg_d17_Active', 'n_new', 'i')} up, "
               f"median {P('A', 'A14_wchg_d17_Active', 'median_new', 'm')} ms), previous "
               f"{P('A', 'A14_wchg_d17_Active', 'n_pos_prev', 'i')} of {P('A', 'A14_wchg_d17_Active', 'n_prev', 'i')} "
               f"(median {P('A', 'A14_wchg_d17_Active', 'median_prev', 'm')} ms). First 5 min of day 17 against Baseline, "
               f"pooled: {wit_s('mic', c5 + 'd17_vsBL_Active', 'Active')} (previous "
               f"{P('mic', c5 + 'd17_vsBL_Active', 'effect_prev', 'e')}, new "
               f"{P('mic', c5 + 'd17_vsBL_Active', 'effect_new', 'e')} ms: the previous cohort starts day 17 with a high "
               f"ILI peak, the new cohort's ILI peak rises later in the session, I13-05). Against the own Baseline "
               f"within-session change: {wit_s('A', 'A14_wchg_d17_vsBL_Active', 'Active')}. Other morphine days: day 13 "
               f"{wit_s('A', 'A14_wchg_d13_Active', 'Active')}; day 18 {wit_s('A', 'A14_wchg_d18_Active', 'Active')}; "
               f"Baseline {wit_s('A', 'A14_wchg_BL_Active', 'Active')}. {M05('en')} [★11 intake] Equal Access drops "
               f"{fam_s('beh', 'S3_drops780_EqualAccess_AvsP')}; Re-exposure {fam_s('beh', 'S3_drops780_Re-exposure_AvsP')}; "
               f"{NOSUB_EN}. [Source] COMBINED/ONE_COHORT_EXTRA_20261209/"
               f"microstructure (tests.csv C_*, mouse_phase_values.csv, mouse_change_values.csv, mouse_day_values.csv); "
               f"I13-05; tests_A.csv (A14_*). " + RULES_EN,
      notes_kr=f"[측정] ILI 봉우리 = ILI (lick 사이 간격) 밀도의 봉우리 (KDE mode, 0.06-0.40 s, ILI 20개 이상), 처음 5분 (0-300 s), "
               f"LD-PY lick; ILI 봉우리가 높을수록 lick 사이 간격이 김. [합침 가능] 이전 Python log 시각이 ILI 봉우리를 구분함 (microstructure RULES_v2: Python vs exact "
               f"시각, 봉우리 차이 중앙값 약 1 ms) → 여기서는 두 코호트를 하나로. [그룹 안, 자기 Baseline (3-5일) 대비] Yoked "
               f"{wit('mic', c5 + 'YK_vsBL_Active', 'Active', 'ms', 'kr')}; Equal Access "
               f"{wit('mic', c5 + 'EA_vsBL_Active', 'Active', 'ms', 'kr')} (새 코호트가 더 큼); "
               f"{wit_s('mic', c5 + 'EA_vsBL_Passive', 'Passive', 'kr')}; Re-exposure "
               f"{wit('mic', c5 + 'RE_vsBL_Active', 'Active', 'ms', 'kr')}; {wit_s('mic', c5 + 'RE_vsBL_Passive', 'Passive', 'kr')}; "
               f"Withdrawal (natural reward, ILI 봉우리가 아직 Baseline 위; 슬라이드에 표시): "
               f"{wit('mic', c5 + 'WD_vsBL_Active', 'Active', 'ms', 'kr')} - Active 는 주로 새 코호트; "
               f"{wit('mic', c5 + 'WD_vsBL_Passive', 'Passive', 'ms', 'kr')} - ILI 봉우리 증가는 모르핀 날에만 있는 것이 아니고, "
               f"Withdrawal 에서는 더 작음. [yoke pair] Equal Access {fam_s('mic', c5 + 'EA_AvsP', 'kr')}; "
               f"Re-exposure {fam_s('mic', c5 + 'RE_AvsP', 'kr')} (튼튼하지 않음: 층화 p 가 0.05 위, 주장 안 함) - ILI 봉우리 증가는 그룹 안 "
               f"변화이지 그룹 차이가 아님. [17일 세션 안, 여기서 새로; 슬라이드와 이 그림에는 없음] 마지막 5분 − 처음 5분 ILI "
               f"봉우리, Active: {wit('A', 'A14_wchg_d17_Active', 'Active', 'ms', 'kr')} - 합치면 변화 안 보임, 이질성 p "
               f"{P('A', 'A14_wchg_d17_Active', 'p_het', 'p')}; 새 코호트 Active {P('A', 'A14_wchg_d17_Active', 'n_new', 'i')}마리 모두 17일 세션 뒤쪽에서 ILI 봉우리가 높아짐 "
               f"({P('A', 'A14_wchg_d17_Active', 'n_new', 'i')}마리 중 {P('A', 'A14_wchg_d17_Active', 'n_pos_new', 'i')} 증가, "
               f"중앙값 {P('A', 'A14_wchg_d17_Active', 'median_new', 'm')} ms), 이전 "
               f"{P('A', 'A14_wchg_d17_Active', 'n_prev', 'i')}마리 중 {P('A', 'A14_wchg_d17_Active', 'n_pos_prev', 'i')} "
               f"(중앙값 {P('A', 'A14_wchg_d17_Active', 'median_prev', 'm')} ms). "
               f"17일 처음 5분 vs Baseline, 합침: {wit_s('mic', c5 + 'd17_vsBL_Active', 'Active', 'kr')} (이전 "
               f"{P('mic', c5 + 'd17_vsBL_Active', 'effect_prev', 'e')}, 새 "
               f"{P('mic', c5 + 'd17_vsBL_Active', 'effect_new', 'e')} ms: 이전 코호트는 17일을 이미 높은 ILI 봉우리로 시작, 새 코호트는 "
               f"세션 뒤쪽에서 ILI 봉우리 증가, I13-05). 자기 Baseline "
               f"세션 안 변화 대비: {wit_s('A', 'A14_wchg_d17_vsBL_Active', 'Active', 'kr')}. 다른 모르핀 날: 13일 "
               f"{wit_s('A', 'A14_wchg_d13_Active', 'Active', 'kr')}; 18일 {wit_s('A', 'A14_wchg_d18_Active', 'Active', 'kr')}; "
               f"Baseline {wit_s('A', 'A14_wchg_BL_Active', 'Active', 'kr')}. {M05('kr')} [★11 섭취] Equal Access drop "
               f"{fam_s('beh', 'S3_drops780_EqualAccess_AvsP', 'kr')}; Re-exposure {fam_s('beh', 'S3_drops780_Re-exposure_AvsP', 'kr')}; "
               f"{NOSUB_KR}. [출처] COMBINED/ONE_COHORT_EXTRA_20261209/microstructure (tests.csv C_*, "
               f"mouse_phase_values.csv, mouse_change_values.csv, mouse_day_values.csv); I13-05; tests_A.csv (A14_*). " + RULES_KR,
      claims=[("mic", c5 + "YK_vsBL_Active", "p_wilcoxon < 0.05 and p_t < 0.05 and effect > 0 and effect_prev > 0 and effect_new > 0"),
              ("mic", c5 + "EA_vsBL_Active", "p_wilcoxon < 0.05 and p_t < 0.05 and effect > 0 and effect_prev > 0 and effect_new > 0"),
              ("mic", c5 + "RE_vsBL_Active", "p_wilcoxon < 0.05 and p_t < 0.05 and effect > 0 and effect_prev > 0 and effect_new > 0"),
              ("A", "A14_wchg_d17_Active", "p_wilcoxon >= 0.05 and n_pos_new == n_new and median_new > median_prev "
                                           "and p_het >= 0.05"),
              ("mic", c5 + "WD_vsBL_Active", "p_wilcoxon < 0.05 and effect_prev > 0 and effect_new > effect_prev and "
                                             "p_het < 0.05"),
              ("mic", c5 + "WD_vsBL_Passive", "p_wilcoxon < 0.05 and effect_prev > 0 and effect_new > 0"),
              ("mic", c5 + "d17_vsBL_Active", "effect_prev > effect_new > 0"),
              ("mic", c5 + "RE_AvsP", "p_strat >= 0.05"), ("mic", c5 + "EA_AvsP", "p_signflip >= 0.05")])



# ================================================================================================ v3.4 day by day (6 slides)
# user 12-12: "also add daily trajectory as well day by day" + "add daily trajectory PR. lick frequency , bout freq,
# bout iti, p(lick)"; COMBINED\DAILY_TRAJECTORY_20261212 (RULES.md + RULES_v2.md sealed before the results; EXPLORATORY)
DT_SRC_EN = ("COMBINED/DAILY_TRAJECTORY_20261212 (RULES.md + RULES_v2.md sealed 2026-12-12 before the results; "
             "EXPLORATORY; tables day_values.csv, tests.csv, family_values.csv, panel_tests.csv)")
DT_SRC_KR = ("COMBINED/DAILY_TRAJECTORY_20261212 (RULES.md + RULES_v2.md 를 2026-12-12 결과 전에 봉인; 탐색; 표 "
             "day_values.csv, tests.csv, family_values.csv, panel_tests.csv)")
DT_TESTED = {m: sorted(int(t.split("_d")[-1]) for t in TABLES["dt"].index if t.startswith(f"d_{m}_d"))
             for m in ("pr", "p_lick", "lpm", "bout_starts", "ibi_s", "iri_d11")}


def dt_days(m, lang):
    out = []
    for d in DT_TESTED[m]:
        t = f"d_{m}_d{d}"
        if lang == "en":
            out.append(f"day {d}: A − P {P('dt', t, 'effect', 'e')} ({P('dt', t, 'n_pos', 'i')} of "
                       f"{P('dt', t, 'n_families', 'i')} A > P; sign-flip p {P('dt', t, 'p_head', 'pf')}; BH q "
                       f"{P('dt', t, 'q_bh', 'p')})")
        else:
            out.append(f"{d}일: A − P {P('dt', t, 'effect', 'e')} (yoke pair {P('dt', t, 'n_families', 'i')}개 중 "
                       f"{P('dt', t, 'n_pos', 'i')}개 A > P; sign-flip p {P('dt', t, 'p_head', 'pfk')}; BH q "
                       f"{P('dt', t, 'q_bh', 'p')})")
    return "; ".join(out)


def dt_notes(m, def_en, def_kr, lang):
    nd = len(DT_TESTED[m])
    if lang == "en":
        extra = " (p(lick): days 5 and 11-18; its source table has no days 3-4)" if m == "p_lick" else ""
        return (f"[Definitions] {def_en} Day by day = each mouse's value on each day (no phase mean). Test = Active vs "
                f"Passive group on each tested day{extra}: yoke-pair exact sign-flip on d = Active − mean of its Passive-group "
                f"partner(s), BH over the {nd} tested days of this measure (a cohort panel: the same tests inside the cohort, "
                f"BH inside it). Days 6-10: Active only (the Passive group's drops were replays and its lick signals are not "
                f"licks). Thin line = one mouse (solid previous, dashed new), thick line = group mean, band = 95 % t-interval. "
                f"[Day by day, yoke-pair] {dt_days(m, 'en')}. {star11('S3_drops780_EqualAccess_AvsP')} "
                f"{star11('S3_drops780_Re-exposure_AvsP')} [n] yoke pairs 10 (days 3-13) / 9 (from day 14). [Source] "
                f"{DT_SRC_EN}. " + RULES_EN)
    extra = " (p(lick): 5일과 11-18일; 출처 표에 3-4일 값이 없음)" if m == "p_lick" else ""
    return (f"[정의] {def_kr} 하루씩 = 날마다 쥐의 값 (phase 평균 아님). 검정 = 검정한 날마다 Active vs Passive 그룹{extra}: "
            f"d = Active − 그 yoke pair Passive 그룹 쥐 평균의 정확 yoke pair sign-flip, 이 측정의 검정한 {nd}일에 BH (코호트 칸: "
            f"그 코호트 안에서 같은 검정, 그 안에서 BH). 6-10일: Active 만 (Passive 그룹의 drop 은 replay, lick 신호는 lick 이 "
            f"아님). 가는 선 = 쥐 하나 (실선 이전, 점선 새), 굵은 선 = 그룹 평균, 띠 = 95 % t 구간. [하루씩, yoke pair] "
            f"{dt_days(m, 'kr')}. {star11('S3_drops780_EqualAccess_AvsP', 'kr')} {star11('S3_drops780_Re-exposure_AvsP', 'kr')} "
            f"[n] yoke pair 10 (3-13일) / 9 (14일부터). [출처] {DT_SRC_KR}. " + RULES_KR)


def dt_claims_big(m, base_days):
    c = [("dt", f"d_{m}_d{d}", "q_bh < 0.05 and effect > 0") for d in (11, 12, 13, 17, 18)]
    c += [("dt", f"d_{m}_d{d}", "q_bh < 0.05 and effect < 0") for d in (15, 16)]
    c += [("dt", f"d_{m}_d{d}", "q_bh >= 0.05") for d in [14] + base_days]
    return c


DEF = {
    "pr": ("PR = drops earned in the first 780 s + 1.", "PR = 처음 780 s 에 얻은 drop + 1."),
    "p_lick": ("p(lick) = the first 15 min cut into 30 bins of 30 s: the share of bins with at least one lick (the user's "
               "m18 rule).", "p(lick) = 처음 15분을 30초 칸 30개로 나눠 lick 이 한 번이라도 있는 칸의 비율 (사용자 m18 규칙)."),
    "lpm": ("licks/min = licks in the first 780 s / 13 (LD-PY licks, as the licks/min phase slide).",
            "licks/min = 처음 780 s 의 lick / 13 (LD-PY lick, licks/min phase 슬라이드와 같은 정의)."),
    "bout_starts": ("Bout = a run of licks; a pause of 1 s or more starts a new bout. Bout starts / min = new bouts per "
                    "min in the first 780 s (LD-PY licks, as licks/min; the bout-start phase slide uses exact-time licks, "
                    "so its numbers can differ slightly).",
                    "bout = 이어진 lick 묶음; 1 s 이상 쉬면 새 bout. 분당 bout 시작 = 처음 780 s 에서 분당 새 bout 수 (LD-PY lick, "
                    "licks/min 과 같은 정의; 분당 bout 시작 phase 슬라이드는 exact-time lick 이라 숫자가 조금 다를 수 있음)."),
    "ibi_s": ("Inter-bout interval = the pause from the last lick of one bout to the first lick of the next (1 s or "
              "more); per session the median over the first 780 s.",
              "inter-bout interval = 한 bout 의 마지막 lick 에서 다음 bout 의 첫 lick 까지 쉰 시간 (1 s 이상); 세션마다 처음 "
              "780 s 의 중앙값."),
    "iri_d11": ("Interval between drops, drops 1-11 = the median of the first 10 intervals of the session (each next "
                "drop needs 2-11 licks, the same work for every mouse).",
                "drop 사이 간격, drop 1-11 = 세션 처음 10 간격의 중앙값 (다음 drop 마다 lick 2-11 번, 모든 쥐에 PR 규칙으로 "
                "정해진 일)."),
}
BIG = {"A15pr": ("pr", "PR", "PR"), "A15pl": ("p_lick", "p(lick)", "p(lick)"), "A15lpm": ("lpm", "licks/min", "licks/min"),
       "A15bs": ("bout_starts", "Bout starts / min", "분당 bout 시작")}
for _sid, (_m, _en, _kr) in BIG.items():
    _base = [5] if _m == "p_lick" else [3, 4, 5]
    _bl_en = "Baseline day 5" if _m == "p_lick" else "Baseline days 3-5"
    _bl_kr = "Baseline 5일" if _m == "p_lick" else "Baseline 3-5일"
    slide(id=_sid, topic=f"{_en} day by day (user 12-12)", figure=f"figs_A/{_sid}_day_by_day.png",
          title_en=f"{_en} day by day: Active higher on every morphine day from day 11, the Passive group (own PR) on days "
                   f"15-16",
          title_kr=f"하루씩 본 {_kr}: 11일부터 모든 모르핀 날에 Active 가, 15-16일에는 Passive 그룹 (own PR) 이 더 높았다",
          message_en=f"Day 14 (the first natural-reward day) and {_bl_en}: no detectable difference; from day 11 = choice "
                     f"history + dose.",
          message_kr=f"14일 (첫 natural reward 날) 과 {_bl_kr}: 차이 안 보임; 11일부터의 차이 = 선택 이력 + 양.",
          highlight_en=f"Time-course rule figure, days 3-18 on x (legend of the variant); grey band = days 6-10 (Active "
                       f"only); amber band over days 11-18. Marks: Active vs Passive group per tested day, yoke-pair exact "
                       f"sign-flip, BH over the tested days. Both cohorts together: label 'day 14 (the switch): no "
                       f"detectable difference', an arrow into the day-14 gap.",
          highlight_kr=f"시간 곡선 규칙 그림, x = 3-18일 (변형의 범례); 회색 띠 = 6-10일 (Active 만); 11-18일 노란 띠. 표시: 검정한 "
                       f"날마다 Active vs Passive 그룹, yoke pair 정확 sign-flip, 검정한 날에 BH. 두 코호트 함께: 라벨 'day 14 "
                       f"(the switch): no detectable difference', 14일 틈으로 화살표.",
          notes_en=dt_notes(_m, DEF[_m][0], DEF[_m][1], "en"), notes_kr=dt_notes(_m, DEF[_m][0], DEF[_m][1], "kr"),
          claims=dt_claims_big(_m, _base))
slide(id="A15ibi", topic="inter-bout interval day by day (user 12-12)", figure="figs_A/A15ibi_day_by_day.png",
      title_en="Inter-bout interval day by day: shorter in Active mice only on day 12; no detectable difference on the "
               "other days",
      title_kr="하루씩 본 inter-bout interval: 12일에만 Active 쥐가 짧았고, 다른 날은 차이 안 보임",
      message_en=f"Day 12: Active shorter in {P('dt', 'd_ibi_s_d12', 'n_neg', 'i')} of "
                 f"{P('dt', 'd_ibi_s_d12', 'n_families', 'i')} yoke pairs (choice history + dose).",
      message_kr=f"12일: yoke pair {P('dt', 'd_ibi_s_d12', 'n_families', 'i')} 중 {P('dt', 'd_ibi_s_d12', 'n_neg', 'i')}에서 "
                 f"Active 가 짧았음 (선택 이력 + 양).",
      highlight_en="Time-course rule figure, days 3-18 on x; grey band = days 6-10 (Active only); amber band over day 12. "
                   "Marks: per tested day, yoke-pair exact sign-flip, BH over the tested days. Label 'day 12: Active "
                   "shorter in ... yoke pairs', an arrow into the day-12 gap.",
      highlight_kr="시간 곡선 규칙 그림, x = 3-18일; 회색 띠 = 6-10일 (Active 만); 12일 노란 띠. 표시: 검정한 날마다 yoke pair 정확 "
                   "sign-flip, 검정한 날에 BH. 라벨 'day 12: Active shorter in ... yoke pairs', 12일 틈으로 화살표.",
      notes_en=dt_notes("ibi_s", DEF["ibi_s"][0], DEF["ibi_s"][1], "en"),
      notes_kr=dt_notes("ibi_s", DEF["ibi_s"][0], DEF["ibi_s"][1], "kr"),
      claims=[("dt", "d_ibi_s_d12", "q_bh < 0.05 and effect < 0")]
      + [("dt", f"d_ibi_s_d{d}", "q_bh >= 0.05") for d in (3, 4, 5, 11, 13, 14, 15, 16, 17, 18)])
slide(id="A15iri", topic="interval between drops day by day (user 12-12)", figure="figs_A/A15iri_day_by_day.png",
      title_en="Interval between drops day by day: no day with a detectable group difference after BH",
      title_kr="하루씩 본 drop 사이 간격: BH 뒤 그룹 차이가 보이는 날은 없음",
      message_en=f"Closest: day 17, Active shorter in {P('dt', 'd_iri_d11_d17', 'n_neg', 'i')} of "
                 f"{P('dt', 'd_iri_d11_d17', 'n_families', 'i')} yoke pairs (ns after BH); phase means are steadier.",
      message_kr=f"가장 가까운 날: 17일, yoke pair {P('dt', 'd_iri_d11_d17', 'n_families', 'i')} 중 "
                 f"{P('dt', 'd_iri_d11_d17', 'n_neg', 'i')}에서 Active 가 짧았음 (BH 뒤 ns); phase 평균이 더 안정적.",
      highlight_en="Time-course rule figure, days 3-18 on x; grey band = days 6-10 (Active only); amber band over day 17. "
                   "Marks: per tested day, yoke-pair exact sign-flip, BH over the tested days. Label 'day 17: Active "
                   "shorter in ... yoke pairs, ns after BH', an arrow into the day-17 gap.",
      highlight_kr="시간 곡선 규칙 그림, x = 3-18일; 회색 띠 = 6-10일 (Active 만); 17일 노란 띠. 표시: 검정한 날마다 yoke pair 정확 "
                   "sign-flip, 검정한 날에 BH. 라벨 'day 17: Active shorter in ... yoke pairs, ns after BH', 17일 틈으로 화살표.",
      notes_en=dt_notes("iri_d11", DEF["iri_d11"][0], DEF["iri_d11"][1], "en"),
      notes_kr=dt_notes("iri_d11", DEF["iri_d11"][0], DEF["iri_d11"][1], "kr"),
      claims=[("dt", f"d_iri_d11_d{d}", "q_bh >= 0.05") for d in (3, 4, 5, 11, 12, 13, 14, 15, 16, 17, 18)]
      + [("dt", "d_iri_d11_d17", "effect < 0 and p_head < 0.05")])

# ------------------------------------------------------------------------------------------------ build
FIELDS = ("title_en", "title_kr", "message_en", "message_kr", "highlight_en", "highlight_kr", "notes_en", "notes_kr")

# fix round 2 (12-10, readability S16): on the slide (KR title + message) a Korean particle sits directly on the Latin
# word, number or closing bracket before it ('family에서', '(own PR)이', 'PR과'), as in standard Korean; the notes keep
# their spacing. Same rule as figs_B.py kr_attach (and the make_pi_final_v2.py check).
KR_PART = (r"(?:에서는|에서도|에서만|에서|에는|에도|에만|에게|으로|부터|까지|보다|처럼|마다|이라|은|는|이|가|을|를|에|의|"
           r"와|과|로|도|만|라)")
KR_ATTACH = re.compile(r"(?<=[A-Za-z0-9)\]%'’])[ ]+(" + KR_PART + r")(?=[\s,.;:)\]]|$)")


def kr_attach(s):
    return KR_ATTACH.sub(r"\1", s)


def build(labels=None):
    out = []
    for s in S:
        rec = dict(slide=s["id"], topic=s["topic"], figure=s["figure"],
                   figure_path=str(ROOT / s["figure"]) if s["figure"] else None, templates={}, sources=set())
        for k in FIELDS:
            tpl = kr_attach(s[k]) if k in ("title_kr", "message_kr") else s[k]
            rec["templates"][k] = tpl
            rec[k] = render(tpl)
            rec["sources"] |= {f"{m.group(1)}:{m.group(2)}" for m in PH_RE.finditer(tpl)}
        rec["sources"] = sorted(rec["sources"])
        rec["claims"] = [dict(src=a, id=b_, cond=c) for a, b_, c in s["claims"]]
        rec["figure_labels"] = (labels or {}).get(s["id"], [])
        if s["figure"]:
            assert (ROOT / s["figure"]).exists(), s["figure"]
        out.append(rec)
    meta = dict(made_by="code/figs_A.py -> code/spec_A.py", verify="check_A.py",
                rules="COMBINED/PI_ONE_COHORT_20261209/ANALYSIS_RULES.md (sha256 70aaf637...)",
                rounding="one rule, half-up (fmt_A.py): p 2 significant digits (< 0.001 as 4.9e-04); effects 2 decimals "
                         "with sign; medians / means 3 significant digits; x2 = 2^(log2 value), 2 decimals",
                format="every finding slide: big title + one message + one figure; statistics only in the notes; no "
                       "header / footer. v3: every Part A figure (A2-A14 + A7m, A9m and, 12-11, A3lpm, A8pre, A9t1, A10d15, A11ws, A12bp; v3.1 12-12: A4iri) "
                       "is drawn by THE UNIFORM FIGURE RULE "
                       "(FIGURE_RULES.md, code/fig_grammar.py: previous | new | both cohorts together, one y axis, one "
                       "marker per mouse, grey line = one yoke pair, group mean bar + line, amber band + arrow, one "
                       "legend row; rule 10 = significance marks of the slide's own test with one key line; rule 11 = the "
                       "time-course variant of the minute slides A7m, A10, A9m)",
                sources={k: str(v[0]) for k, v in SRC.items()}, slides=out,
                registry=[REG[k] for k in sorted(REG)])
    (ROOT / "spec_A.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"spec_A.json: {len(out)} slides")
    return meta


if __name__ == "__main__":
    lab = ROOT / "tables_A" / "figure_labels_A.json"
    build(json.loads(lab.read_text(encoding="utf-8")) if lab.exists() else None)
