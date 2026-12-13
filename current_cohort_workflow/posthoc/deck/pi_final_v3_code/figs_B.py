r"""figs_B.py - PART B of the final PI deck v2 (slides B1-B13): one figure per slide + the slide spec (spec_B.json).

Every finding figure = previous cohort | new cohort side by side + both cohorts as ONE cohort (family-paired panel, or the
one-cohort model / test where a family test does not exist), with arrows / boxes / shaded spans marking where to look.
Reads only verified tables (README of each package); nothing is re-fitted. Small re-plots (family differences, cohort
means) are recomputed from the per-mouse tables and asserted against the packages' tests.csv.
Every number written into spec_B.json goes through the registry R (source file + row + column + format); check_B.py
re-reads each one from its source and re-formats it with the ONE rounding rule (code\fmt_A.py, shared with Part A).

Run: <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 figs_B.py
Fix round 4 (2026-12-10): B10 message 'Rule-simulated mice were not recognised' (the old 'Simulated learners' overstated
the scope: mice simulated with simple RPE ARE recognised - registered in the notes from the m11 matrices, with a claim)
and a notes sentence on the left panel's sign (it draws null minus model, up = better); B4 drop-spacing tag names the
main version (the independent checker's definition, RULES_v2 S1) and the notes also report the other S1 version
(first_drop_out, registered; claim: all eight d below 0), conclusion in the S1 interpretation rule's words; B13 legend
and notes 'yoke family', and the BRAIN_PREREG seal time in full (read from prereg.sha256 after the sha256 of prereg.md is
verified; check_B.py verifies it again). The text drawn on each figure goes to tables_B\figure_text_B.json (PNG sha1).
Deck v3 (2026-12-10 / 12-11): every Part B figure is drawn by THE UNIFORM FIGURE RULE (code\fig_grammar.py, shared with
Part A, read only here; deck\pi_final_v3\FIGURE_RULES.md): three panels previous | new | both cohorts, one y axis, the
one legend row, one point per mouse (B5 = yoke-pair sides, B12 = cohort x group strata, B6 = model curves), the yoke-pair
lines, group means, the amber band + arrow + label box; rule 10 = a mark (* ** *** ns) at every compared column /
estimate from the slide's own test, computed here from the values the test uses (the both-cohorts p asserted = the
registered p), one row each in tables_B\marks_B.csv, re-computed by check_B.py with its own code; one sig_key line.
B4 leads with the lick-regressor GLM (the user's choice 'Lick-adjusted first'; tables_B\b4_lick_model_tests.csv).
"""
# v3.4 (12-12): deck cross-references renumbered for the 6 new day-by-day slides 25-30: N >= 25 -> N + 6
# v3.3 (12-12): deck cross-references renumbered for the new slide 21 (A12ibi): N >= 21 -> N + 1
# v3.1 (12-12): deck cross-references renumbered for the new slide 6 (A4iri): every 'slide N' / 'N번 슬라이드' with N >= 6 is N + 1
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.text  # noqa: E402,F401  (fix round 4: figure text record)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402  (fix 1: the B12 legend's two-colour group bar)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fmt_A import FMT  # noqa: E402  (the ONE rounding rule, shared with Part A)
import fig_grammar as G  # noqa: E402  (v3: THE UNIFORM FIGURE RULE, shared with Part A; read only here)
import stats_A as S  # noqa: E402  (the sealed one-cohort functions + the yoke-pair table, shared with Part A)
import arrow_clear as AC  # noqa: E402  (marker outlines, shared with Part A; read only here)

import os as _os  # noqa: E402
OUT = Path(_os.environ["PI_V4_OUT"]) if _os.environ.get("PI_V4_OUT") else HERE.parent   # v4 build: own folder
V4_PLAIN_PUPIL = _os.environ.get("PI_V4_PLAIN_PUPIL") == "1"          # v4 (user 12-12 'Plain pupil first')
V4_HUMAN = _os.environ.get("PI_V4_HUMAN") == "1"                      # v4 (user 12-12): no 'above 0' label words
V41 = _os.environ.get("PI_V4_WITHIN") == "1"     # v4.1 (user 12-12): red / blue within-group marks (WITHIN_MARKS RULES)
W41B, W41BP, W41BM = [], [], []                 # v4.1 within tests: both-cohorts rows / every panel / per-mouse changes
FIGS = OUT / "figs_B"
FIGS.mkdir(exist_ok=True)
ROOT = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201")
REL = OUT.relative_to(ROOT).as_posix()        # 'deck/pi_final_v3' (this deck's own folder, relative to ROOT; v4: its build)
TABS = OUT / "tables_B"
TABS.mkdir(exist_ok=True)

# ------------------------------------------------------------------------------------------------ sources (read only)
P_AM = "COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv"
P_AMV = "COMBINED/PI_ONE_COHORT_20261209/assays_models/mouse_values.csv"
P_PE = "COMBINED/ONE_COHORT_EXTRA_20261209/pupil_events/tests.csv"
P_PEV = "COMBINED/ONE_COHORT_EXTRA_20261209/pupil_events/mouse_phase_values.csv"
P_PESP = "COMBINED/ONE_COHORT_EXTRA_20261209/pupil_events/spacing_sensitivity.csv"
P_SG = "COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/tests.csv"
P_SGV = "COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/mouse_day_values.csv"
P_SGF = "COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/family_values.csv"
P_DE = "COMBINED/TRANSITION_TRAJECTORIES_20261209/decoders_efa/tests.csv"
P_DEV = "COMBINED/TRANSITION_TRAJECTORIES_20261209/decoders_efa/mouse_day_values.csv"
P_DF = "COMBINED/C02_drugfilter/DF_drug_filters_with_bands.csv"
P_PA = "NEXT_LEVEL_20261207/PUPIL_AGENCY/tests.csv"
P_PAF = "NEXT_LEVEL_20261207/PUPIL_AGENCY/family_values.csv"
P_DA = "NEXT_LEVEL_20261207/DOSE_AGENCY/tests.csv"
P_DAS = "NEXT_LEVEL_20261207/DOSE_AGENCY/prediction_by_slope.csv"
P_DAF = "NEXT_LEVEL_20261207/DOSE_AGENCY/predicted_vs_observed_family_day.csv"
P_DAG = "NEXT_LEVEL_20261207/DOSE_AGENCY/observed_gap_by_cohort.csv"
P_DAC = "NEXT_LEVEL_20261207/DOSE_AGENCY/calib_6to10_fits.csv"
P_RP = "NEXT_LEVEL_20261207/RE_PREDICT/tests.csv"
P_RPC = "NEXT_LEVEL_20261207/RE_PREDICT/cohort_split.csv"
P_RPX = "NEXT_LEVEL_20261207/RE_PREDICT/exact_p.csv"
P_BPC = "NEXT_LEVEL_20261207/BRAIN_PACK/brain_covariates_v1.csv"
P_BPI = "NEXT_LEVEL_20261207/BRAIN_PACK/identifiability_table.csv"
P_BPP = "NEXT_LEVEL_20261207/BRAIN_PACK/power_sim_tests.csv"
P_BRJ = "NEXT_LEVEL_20261207/BRAIN_PREREG_20261209/analysis_plan.json"
P_BPN = "NEXT_LEVEL_20261207/BRAIN_PACK/numbers_used.json"
P_BRS = "NEXT_LEVEL_20261207/BRAIN_PREREG_20261209/prereg_seal.json"
P_X1J = "MRPE/XA1/xa1_days6to10.json"
P_X1C = "MRPE/XA1/xa1_heldout_negll.csv"
P_RECN = "MRPE/E8b/data/m11_group_recovery.json"
P_RECP = "MRPE/ref_dec2025/m11_group_recovery.json"
P_RECB = "MRPE/E8d/data/m11_group_recovery.json"
P_ASYN = "MRPE/E8b/data/m08_bootstrap_asymmetry.json"
P_ASYP = "MRPE/ref_dec2025/m08_bootstrap_asymmetry.json"
P_ASYB = "MRPE/E8d/data/m08_bootstrap_asymmetry.json"
P_B10 = f"{REL}/tables_B/b10_heldout_mouse_tests.csv"  # compute_B10.py (v3: this deck's own folder)
# v3 rule 10 (12-10): every significance mark drawn on a Part B figure, one row each (figs_B.py writes it; check_B.py
# re-computes every one from the source tables with its own code); B4 lick-model tests (E7 / NEW5, computed here)
P_MARKS = f"{REL}/tables_B/marks_B.csv"
P_B4L = f"{REL}/tables_B/b4_lick_model_tests.csv"
P_E7S = "PREV_new_methods/E7_pupil_glm/E7_phase_group_summary.csv"
P_E7M = "PREV_new_methods/E7_pupil_glm/E7_per_mouse_phase.csv"
P_N5G = "BEHAV_items/NEW5/baseline_days3-5_20261207/NEW5_phase_group_versions.csv"
P_N5M = "BEHAV_items/NEW5/baseline_days3-5_20261207/NEW5_mouse_phase_versions.csv"
P_PAD = "NEXT_LEVEL_20261207/PUPIL_AGENCY/family_day_values.csv"
# B6 4th panel (12-09): cause test 7-1 = previous-cohort 4-mouse subsets (verified package, read only)
P_T71 = "NEXT_LEVEL_20261207/COHORT_DIFF_CAUSES_20261209/T71_subsets.csv"
P_T71S = "NEXT_LEVEL_20261207/COHORT_DIFF_CAUSES_20261209/T71_summary.csv"

_CACHE: dict = {}


def csv(rel):
    if rel not in _CACHE:
        _CACHE[rel] = pd.read_csv(ROOT / rel)
    return _CACHE[rel]


def jload(rel):
    if rel not in _CACHE:
        _CACHE[rel] = json.loads((ROOT / rel).read_text(encoding="utf-8"))
    return _CACHE[rel]


# ------------------------------------------------------------------------------------------------ number registry
class Registry:
    """every number of the spec: value read from a source table, formatted by the shared rule"""

    def __init__(self):
        self.items: dict[str, dict] = {}

    def _put(self, key, src, fmt, value):
        text = FMT[fmt](value)
        if key in self.items:
            assert self.items[key]["text"] == text, key
            # fix 1 (12-11): one id = one source table (two tables with the same folder + file name must not share it)
            assert self.items[key]["src"].get("csv") == src.get("csv"), ("registry key used by another table", key)
        else:
            self.items[key] = {"id": key, "src": src, "fmt": fmt, "value": float(value), "text": text}
        return text

    def c(self, rel, where, col, fmt, agg="one", scale=1.0, key=None):
        df = csv(rel)
        m = pd.Series(True, index=df.index)
        for k, v in where.items():
            m &= (df[k].astype(str) == str(v)) if isinstance(v, str) else np.isclose(df[k].astype(float), float(v))
        x = df.loc[m, col]
        if agg == "one":
            assert len(x) == 1, (rel, where, col, len(x))
            val = float(x.iloc[0])
        elif agg.startswith("prefix:"):         # fix 1 (12-11): rows whose text cell starts with the given text
            assert len(x) >= 1, (rel, where, col)
            val = float(x.astype(str).str.startswith(agg[len("prefix:"):]).sum())
        elif agg in ("min", "max"):             # fix 1 (12-11)
            assert len(x) >= 1, (rel, where, col)
            val = float(getattr(x.astype(float), agg)())
        elif agg == "mean":
            val = float(x.astype(float).mean())
        elif agg == "count_pos":
            val = float((x.astype(float) > 0).sum())
        elif agg == "count_neg":
            val = float((x.astype(float) < 0).sum())
        elif agg == "n":
            val = float(x.notna().sum())
        else:
            raise ValueError(agg)
        val *= scale
        key = key or f"{Path(rel).parent.name}/{Path(rel).name}|{json.dumps(where, sort_keys=True)}|{col}|{agg}|x{scale:g}"
        return self._put(key, {"csv": rel, "where": where, "col": col, "agg": agg, "scale": scale}, fmt, val)

    def s(self, rel, where, col, key=None):
        """a text cell copied from a source table (e.g. a band 'a-b s'); check_B compares the string; key (fix 1, 12-11) =
        an explicit id when two tables share the folder + file name (PREV_new_methods/D05 vs FXD/D05)"""
        df = csv(rel)
        m = pd.Series(True, index=df.index)
        for k, v in where.items():
            m &= df[k].astype(str) == str(v)
        x = df.loc[m, col]
        assert len(x) == 1, (rel, where, col)
        text = str(x.iloc[0])
        key = key or f"{Path(rel).parent.name}/{Path(rel).name}|{json.dumps(where, sort_keys=True)}|{col}|str"
        assert key not in self.items or self.items[key]["src"]["csv"] == rel, ("registry key used by another table", key)
        self.items[key] = {"id": key, "src": {"csv": rel, "where": where, "col": col, "agg": "str"}, "fmt": "str",
                           "value": None, "text": text}
        return text

    def j(self, rel, path, fmt, default=None, scale=1.0):
        d = jload(rel)
        for p in path:
            if isinstance(d, dict) and p not in d and default is not None:
                d = default
                break
            d = d[p]
        val = float(d) * scale
        key = f"{rel}|{'/'.join(map(str, path))}|x{scale:g}"
        return self._put(key, {"json": rel, "path": path, "default": default, "scale": scale}, fmt, val)

    def raw(self, key):
        return self.items[key]["value"]


R = Registry()

# column maps: family-paired rows and within-group rows of each package's tests.csv
FAMC = {
    "AM": dict(rel=P_AM, id="test_id", eff="effect", lo="ci_lo", hi="ci_hi", n="n_families", kpos="k_pos", p="signflip_p",
               t="t", df="df", tp="t_p", strat="strat_p", het="het_p", ep="mean_d_prev", en="mean_d_new", kpp="k_pos_prev",
               kpn="k_pos_new", np="n_fam_prev", nn="n_fam_new"),
    "PE": dict(rel=P_PE, id="test_id", eff="effect", lo="ci_lo", hi="ci_hi", n="n_families", kpos="k_pos", p="signflip_p",
               t="t", df="df", tp="t_p", strat="strat_p", het="het_p", ep="mean_d_prev", en="mean_d_new", kpp="k_pos_prev",
               kpn="k_pos_new", np="n_prev", nn="n_new"),
    "SG": dict(rel=P_SG, id="test_id", eff="effect", lo="ci_lo", hi="ci_hi", n="n", kpos="n_pos", p="p_head",
               t="t", df="df", tp="p_t", strat="p_strat", het="p_het", ep="effect_prev", en="effect_new", kpp=None,
               kpn=None, np="n_prev", nn="n_new"),
    "DE": dict(rel=P_DE, id="test_id", eff="effect", lo="effect_lo", hi="effect_hi", n="n_families", kpos="n_pos",
               p="p_signflip", t="t", df="df", tp="p_t", strat="p_strat", het="p_het", ep="effect_prev", en="effect_new",
               kpp=None, kpn=None, np=None, nn=None),
}


def F(src, tid, key, fmt):
    c = FAMC[src]
    return R.c(c["rel"], {c["id"]: tid}, c[key], fmt)


def fam_en(src, tid, unit="", who="A > P"):
    """one family-paired result line (EN)"""
    u = f" {unit}" if unit else ""
    s = (f"d {F(src, tid, 'eff', 'e')}{u} (95 % CI {F(src, tid, 'lo', 'f2')} to {F(src, tid, 'hi', 'f2')}), "
         f"{F(src, tid, 'kpos', 'i')} of {F(src, tid, 'n', 'i')} families {who}, sign-flip p {F(src, tid, 'p', 'p')}, "
         f"paired t({F(src, tid, 'df', 'i')}) = {F(src, tid, 't', 'f2')}, p {F(src, tid, 'tp', 'p')}")
    c = FAMC[src]
    if c["strat"]:
        s += f"; stratified p {F(src, tid, 'strat', 'p')}"
    s += f"; heterogeneity p {F(src, tid, 'het', 'p')} (previous mean d {F(src, tid, 'ep', 'e')}"
    if c["kpp"]:
        s += f", {F(src, tid, 'kpp', 'i')} of {F(src, tid, 'np', 'i')} A > P"
    s += f"; new {F(src, tid, 'en', 'e')}"
    if c["kpn"]:
        s += f", {F(src, tid, 'kpn', 'i')} of {F(src, tid, 'nn', 'i')} A > P"
    return s + ")"


def fam_kr(src, tid, unit="", who="A > P"):
    u = f" {unit}" if unit else ""
    s = (f"d {F(src, tid, 'eff', 'e')}{u} (95 % CI {F(src, tid, 'lo', 'f2')} ~ {F(src, tid, 'hi', 'f2')}), "
         f"family {F(src, tid, 'n', 'i')}개 중 {F(src, tid, 'kpos', 'i')}개 {who}, sign-flip p {F(src, tid, 'p', 'p')}, "
         f"paired t({F(src, tid, 'df', 'i')}) = {F(src, tid, 't', 'f2')}, p {F(src, tid, 'tp', 'p')}")
    c = FAMC[src]
    if c["strat"]:
        s += f"; 층화 p {F(src, tid, 'strat', 'p')}"
    s += f"; 이질성 p {F(src, tid, 'het', 'p')} (이전 평균 d {F(src, tid, 'ep', 'e')}"
    if c["kpp"]:
        s += f", {F(src, tid, 'np', 'i')}개 중 {F(src, tid, 'kpp', 'i')}개 A > P"
    s += f"; 새 {F(src, tid, 'en', 'e')}"
    if c["kpn"]:
        s += f", {F(src, tid, 'nn', 'i')}개 중 {F(src, tid, 'kpn', 'i')}개 A > P"
    return s + ")"


WITC = {
    "AM": dict(rel=P_AM, eff="effect", lo="ci_lo", hi="ci_hi", n="n_mice", up="k_pos", p="signrank_p", t="t", df="df",
               tp="t_p", het="het_p", ep="mean_d_prev", en="mean_d_new"),
    "PE": dict(rel=P_PE, eff="effect", lo="ci_lo", hi="ci_hi", n="n_mice", up="k_pos", p="signrank_p", t="t", df="df",
               tp="t_p", het="het_p", ep="mean_d_prev", en="mean_d_new"),
    "SG": dict(rel=P_SG, eff="effect", lo="ci_lo", hi="ci_hi", n="n", up="n_pos", p="p_head", t="t", df="df", tp="p_t",
               het="p_het", ep="effect_prev", en="effect_new"),
}


def W(src, tid, key, fmt):
    c = WITC[src]
    return R.c(c["rel"], {"test_id": tid}, c[key], fmt)


def _has(src, tid, key):
    c = WITC[src]
    return pd.notna(csv(c["rel"]).set_index("test_id").loc[tid, c[key]])


def wit_en(src, tid, unit=""):
    u = f" {unit}" if unit else ""
    s = (f"{W(src, tid, 'eff', 'e')}{u} (95 % CI {W(src, tid, 'lo', 'f2')} to {W(src, tid, 'hi', 'f2')}; "
         f"{W(src, tid, 'up', 'i')} of {W(src, tid, 'n', 'i')} mice up; signed-rank p {W(src, tid, 'p', 'p')}; "
         f"paired t({W(src, tid, 'df', 'i')}) = {W(src, tid, 't', 'f2')}, p {W(src, tid, 'tp', 'p')}")
    if _has(src, tid, "het"):
        s += f"; heterogeneity p {W(src, tid, 'het', 'p')}: previous {W(src, tid, 'ep', 'e')}, new {W(src, tid, 'en', 'e')}"
    else:
        s += "; one cohort only"
    return s + ")"


def wit_kr(src, tid, unit=""):
    u = f" {unit}" if unit else ""
    s = (f"{W(src, tid, 'eff', 'e')}{u} (95 % CI {W(src, tid, 'lo', 'f2')} ~ {W(src, tid, 'hi', 'f2')}; "
         f"{W(src, tid, 'n', 'i')}마리 중 {W(src, tid, 'up', 'i')}마리 증가; signed-rank p {W(src, tid, 'p', 'p')}; "
         f"paired t({W(src, tid, 'df', 'i')}) = {W(src, tid, 't', 'f2')}, p {W(src, tid, 'tp', 'p')}")
    if _has(src, tid, "het"):
        s += f"; 이질성 p {W(src, tid, 'het', 'p')}: 이전 {W(src, tid, 'ep', 'e')}, 새 {W(src, tid, 'en', 'e')}"
    else:
        s += "; 한 코호트만"
    return s + ")"


def star11(tid_ea="drops_fam_Equal Access", tid_re="drops_fam_Re-exposure"):
    en = (f"[Star-11 intake] From day 11 the Active mouse earned more drops (first 780 s, mouse phase mean): Equal Access "
          f"median Active {R.c(P_AM, {'test_id': tid_ea}, 'median_A', 'm')} vs Passive group (own PR) "
          f"{R.c(P_AM, {'test_id': tid_ea}, 'median_P', 'm')} drops / day, family d {F('AM', tid_ea, 'eff', 'e')} "
          f"({F('AM', tid_ea, 'kpos', 'i')} of {F('AM', tid_ea, 'n', 'i')} families, sign-flip p {F('AM', tid_ea, 'p', 'p')}); "
          f"Re-exposure {R.c(P_AM, {'test_id': tid_re}, 'median_A', 'm')} vs {R.c(P_AM, {'test_id': tid_re}, 'median_P', 'm')}, "
          f"family d {F('AM', tid_re, 'eff', 'e')} ({F('AM', tid_re, 'kpos', 'i')} of {F('AM', tid_re, 'n', 'i')}, "
          f"p {F('AM', tid_re, 'p', 'p')}). Family pairing does not remove this intake difference (yoking matched only the "
          f"delivered drops of days 6-10).")
    kr = (f"[★11 섭취] 11일부터 Active 쥐가 방울을 더 얻음 (처음 780 s, 쥐 phase 평균): Equal Access 중앙값 Active "
          f"{R.c(P_AM, {'test_id': tid_ea}, 'median_A', 'm')} vs Passive 그룹 (own PR) "
          f"{R.c(P_AM, {'test_id': tid_ea}, 'median_P', 'm')} 방울 / 날, family d {F('AM', tid_ea, 'eff', 'e')} "
          f"(family {F('AM', tid_ea, 'n', 'i')}개 중 {F('AM', tid_ea, 'kpos', 'i')}개, sign-flip p {F('AM', tid_ea, 'p', 'p')}); "
          f"Re-exposure {R.c(P_AM, {'test_id': tid_re}, 'median_A', 'm')} vs {R.c(P_AM, {'test_id': tid_re}, 'median_P', 'm')}, "
          f"family d {F('AM', tid_re, 'eff', 'e')} ({F('AM', tid_re, 'n', 'i')}개 중 {F('AM', tid_re, 'kpos', 'i')}개, "
          f"p {F('AM', tid_re, 'p', 'p')}). yoke pair는 이 섭취 차이를 없애지 않음 (yoke 는 6-10일에 받은 방울만 맞춤).")
    return en, kr


P_BEH = "COMBINED/PI_ONE_COHORT_20261209/behaviour/tests.csv"   # fix round 2 (12-10): day-13 / day-17 earned drops


def star11_day(day, kr=False):
    """fix round 2 (12-10, ANALYSIS_RULES 4.6): the earned-drop line of ONE day beside a day-level comparison - group
    medians + family d + k of n + exact sign-flip p (first 780 s). Day 13 = assays_models drops_fam_day13 (Part B's
    own table), day 17 = behaviour/tests.csv S7_drops780_d17_AvsP (the row Part A prints for day 17)."""
    if day == 13:
        t = "drops_fam_day13"
        mA, mP = R.c(P_AM, {"test_id": t}, "median_A", "m"), R.c(P_AM, {"test_id": t}, "median_P", "m")
        d, k, n, p = F("AM", t, "eff", "e"), F("AM", t, "kpos", "i"), F("AM", t, "n", "i"), F("AM", t, "p", "p")
    else:
        assert day == 17, day
        w = {"test_id": "S7_drops780_d17_AvsP"}
        mA, mP = R.c(P_BEH, w, "median_A", "m"), R.c(P_BEH, w, "median_P", "m")
        d, k, n, p = (R.c(P_BEH, w, "effect", "e"), R.c(P_BEH, w, "n_pos", "i"), R.c(P_BEH, w, "n_families", "i"),
                      R.c(P_BEH, w, "p_signflip", "p"))
    if kr:
        return (f"{day}일: 얻은 방울 중앙값 Active {mA} vs Passive 그룹 (own PR) {mP}, family d {d} (family {n}개 중 {k}개, "
                f"sign-flip p {p})")
    return (f"day {day}: earned drops median Active {mA} vs Passive group (own PR) {mP}, family d {d} ({k} of {n} "
            f"families, sign-flip p {p})")


# fix round 2 (12-10, readability S16): on the slide (KR title + message) a Korean particle sits directly on the Latin
# word, number or closing bracket before it ('family에서', '(own PR)이', 'PR과'), as in standard Korean; the notes keep
# their spacing. Same rule as spec_A.py kr_attach (and the make_pi_final_v2.py check).
KR_PART = (r"(?:에서는|에서도|에서만|에서|에는|에도|에만|에게|으로|부터|까지|보다|처럼|마다|이라|은|는|이|가|을|를|에|의|"
           r"와|과|로|도|만|라)")
KR_ATTACH = re.compile(r"(?<=[A-Za-z0-9)\]%'’])[ ]+(" + KR_PART + r")(?=[\s,.;:)\]]|$)")


def kr_attach(s):
    return KR_ATTACH.sub(r"\1", s)


RULES_EN = ("[Label] EXPLORATORY unless marked pre-registered. Statistics follow the sealed one-cohort rules "
            "(COMBINED/PI_ONE_COHORT_20261209/ANALYSIS_RULES.md): mouse or family = unit; headline = family-paired exact "
            "sign-flip (d = Active - mean of its Passive-group mice; all 2^n sign patterns) with the paired t beside it; "
            "within group = exact signed-rank + paired t; sensitivity = cohort-stratified exact test and cohort x group "
            "heterogeneity (cohort label permuted across families). No multiplicity claim across slides.")
RULES_KR = ("[라벨] 사전 등록 표시가 없으면 탐색 분석. 통계 = 봉인된 한 코호트 규칙 (COMBINED/PI_ONE_COHORT_20261209/ANALYSIS_RULES.md): "
            "쥐 또는 family = 단위; headline = family 짝 정확 sign-flip (d = Active − 그 family Passive 그룹 쥐 평균; 2^n 부호 모두) "
            "+ 옆에 paired t; 그룹 안 = 정확 signed-rank + paired t; 민감도 = 코호트 층화 정확 검정 + 코호트 x 그룹 이질성 "
            "(family 사이 cohort 라벨 순열). 슬라이드 사이 다중 비교 주장 없음.")

# ------------------------------------------------------------------------------------------------ style
C_A, C_P = "#C0392B", "#2E6DB4"
GCOL, GMK = {"Active": C_A, "Passive": C_P}, {"Active": "o", "Passive": "s"}
INK, INK2, AXIS, GRID, FAM, HI = "#1F1F1F", "#454545", "#8C8C8C", "#E6E6E6", "#A8A8A8", "#F5B700"
W_IN, H_IN, DPI = 12.3, 5.3, 200
plt.rcParams.update({
    "font.family": ["Arial", "DejaVu Sans"], "font.size": 12.5, "axes.edgecolor": AXIS, "axes.linewidth": 0.9,
    "axes.labelcolor": INK, "axes.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.labelsize": 12, "ytick.labelsize": 12, "xtick.color": INK2, "ytick.color": INK2, "legend.frameon": False,
    "legend.fontsize": 12, "figure.facecolor": "white", "savefig.facecolor": "white", "axes.titlesize": 13.5,
    "axes.titleweight": "bold", "axes.titlecolor": INK})
MV = csv(P_AMV)
FAMOF = MV.drop_duplicates("mouse_key").set_index("mouse_key")["fam"].to_dict()
COHOF = MV.drop_duplicates("mouse_key").set_index("mouse_key")["cohort"].to_dict()
FAMS = sorted(set(FAMOF.values()), key=lambda f: (not f.startswith("prev"), f))
FOFF = {f: (i - (len(FAMS) - 1) / 2) * 0.022 for i, f in enumerate(FAMS)}
DX = 0.2
FIGLOG: list = []


def new_fig(ratios, top=0.80, bottom=0.17, left=0.07, right=0.99, wspace=0.28, h=H_IN):
    fig = plt.figure(figsize=(W_IN, h))
    gs = fig.add_gridspec(1, len(ratios), width_ratios=ratios, left=left, right=right, top=top, bottom=bottom,
                          wspace=wspace)
    axes = [fig.add_subplot(gs[0, i]) for i in range(len(ratios))]
    for ax in axes:
        ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
        ax.set_axisbelow(True)
    return fig, axes


def dot(g, hollow, ms=8.5):
    return Line2D([], [], ls="", marker=GMK[g], ms=ms, mfc="white" if hollow else GCOL[g], mec=GCOL[g], mew=1.6)


def legend_std(fig, extra=(), ncol=4, y=0.995, own_pr=False):
    items = [(dot("Active", False), "Active"),
             (dot("Passive", False), "Passive group (own PR from day 11)" if own_pr else "Passive group"),
             (Line2D([], [], ls="", marker="o", ms=8.5, mfc="#777777", mec="#777777"), "previous cohort = filled"),
             (Line2D([], [], ls="", marker="o", ms=8.5, mfc="white", mec="#777777", mew=1.6), "new cohort = open"),
             (Line2D([], [], color=FAM, lw=1.2), "yoke family"),
             (Line2D([], [], color=INK2, lw=4), "group median")] + list(extra)
    fig.legend([a for a, _ in items], [b for _, b in items], loc="upper center", ncol=ncol, bbox_to_anchor=(0.5, y),
               handlelength=1.6, columnspacing=1.5, handletextpad=0.5, borderaxespad=0.1, fontsize=11.5)


# fix round 12-09 (readability check): the SAME encoding as slide 2 'How to read' and every Part A slide - one diamond
# per yoke family (filled = previous, open = new), black bar = mean of the families with its 95 % CI, amber band = where
# the finding is (the A amber #F8D57E at alpha 0.38)
FAMD = "#4A4A4A"
HL_BAND, HL_ALPHA = "#F8D57E", 0.38
ITEM_CI = (Line2D([], [], color="black", lw=3), "mean ± 95 % CI")
ITEM_FD = (Line2D([], [], ls="", marker="D", ms=8, mfc=FAMD, mec=FAMD), "one family (A − P)")


def famd(vals: pd.DataFrame):
    """family differences d = Active - mean(Passive group) from per-mouse rows (mouse_key, group, value)"""
    v = vals.copy()
    v["fam"] = v.mouse_key.map(FAMOF)
    v["cohort"] = v.mouse_key.map(COHOF)
    out = []
    for fam in FAMS:
        a = v[(v.fam == fam) & (v.group == "Active")].value.dropna()
        p = v[(v.fam == fam) & (v.group == "Passive")].value.dropna()
        if len(a) and len(p):
            out.append((fam, "new" if fam.startswith("new") else "prev", float(a.iloc[0] - p.mean())))
    return out


def draw_mice(ax, k, vals, cohort, ms=8.0, median=True):
    """dots of one cohort at category k (Active left, Passive group right) + family lines + group median bars"""
    v = vals.copy()
    v["fam"] = v.mouse_key.map(FAMOF)
    v = v[v.mouse_key.map(COHOF) == cohort].dropna(subset=["value"])
    hollow = cohort == "new"
    pos = {}
    for r in v.itertuples():
        x = k + (-DX if r.group == "Active" else DX) + FOFF[r.fam]
        pos[r.mouse_key] = (x, r.value, r.group, r.fam)
    for fam in FAMS:
        a = [p for p in pos.values() if p[3] == fam and p[2] == "Active"]
        for p in [p for p in pos.values() if p[3] == fam and p[2] == "Passive"]:
            if a:
                ax.plot([a[0][0], p[0]], [a[0][1], p[1]], color=FAM, lw=1.0, alpha=0.8, zorder=2)
    for x, y, g, _ in pos.values():
        ax.plot(x, y, ls="", marker=GMK[g], ms=ms, mfc="white" if hollow else GCOL[g], mec=GCOL[g],
                mew=1.5 if hollow else 0.8, zorder=4)
    if median:
        for g, sgn in (("Active", -1), ("Passive", 1)):
            vv = v[v.group == g].value
            if len(vv):
                m = float(np.median(vv))
                ax.plot([k + sgn * DX - 0.14, k + sgn * DX + 0.14], [m, m], color=GCOL[g], lw=4, solid_capstyle="butt",
                        zorder=5)
    return v


def mean_bar(ax, x, eff, lo, hi, half=0.09):
    """Part A encoding of a mean with its 95 % CI: vertical black line lo-hi + a short thick black bar at the mean"""
    ax.plot([x, x], [lo, hi], color="black", lw=2.2, zorder=5)
    ax.plot([x - half, x + half], [eff, eff], color="black", lw=3.5, zorder=5, solid_capstyle="butt")


def draw_famd(ax, k, fd, eff=None, lo=None, hi=None, spread=2.4, ms=7.5):
    for fam, coh, d in fd:
        ax.plot(k + FOFF[fam] * spread - 0.08, d, ls="", marker="D", ms=ms, mfc="white" if coh == "new" else FAMD,
                mec=FAMD, mew=1.6 if coh == "new" else 1.0, zorder=4)
    if eff is not None:
        mean_bar(ax, k + (0.28 if spread > 2 else 0.2), eff, lo, hi, half=0.09 if spread > 2 else 0.07)


def zero(ax, ls="--"):
    ax.axhline(0, color="#7A7A7A", lw=1.0, ls=ls, zorder=1)


def cats(ax, labels, fs=12):
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=fs)
    ax.set_xlim(-0.6, len(labels) - 0.4)
    ax.tick_params(axis="x", length=0)


def note(ax, xy, xytext, text, color=INK, fs=12.5, ha="center", coords="data", rad=0.0):
    ax.annotate(text, xy=xy, xytext=xytext, xycoords=coords, textcoords=coords, ha=ha, va="center", fontsize=fs,
                fontweight="bold", color=color, zorder=8,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.8, shrinkA=2, shrinkB=3,
                                connectionstyle=f"arc3,rad={rad}"))


def label(ax, x, y, text, color=INK, fs=12.5, ha="center", va="center", coords="data", bold=True):
    ax.text(x, y, text, ha=ha, va=va, fontsize=fs, fontweight="bold" if bold else "normal", color=color, zorder=8,
            transform=ax.transAxes if coords == "axes" else ax.transData)


def hspan(ax, x0, x1, color=None, alpha=None):
    """highlight band: default = the Part A amber band (fix round 12-09)"""
    ax.axvspan(x0, x1, color=color or HL_BAND, alpha=HL_ALPHA if alpha is None else alpha, lw=0, zorder=0)


def box(ax, x0, y0, x1, y1, color=HI, lw=2.4):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec=color, lw=lw, zorder=7))


def check_fd(fd, src, tid):
    c = FAMC[src]
    row = csv(c["rel"]).set_index(c["id"]).loc[tid]
    d = np.array([x[2] for x in fd])
    assert len(d) == int(row[c["n"]]), (tid, len(d), row[c["n"]])
    assert abs(d.mean() - float(row[c["eff"]])) < 1e-6, (tid, d.mean(), row[c["eff"]])
    return float(row[c["eff"]]), float(row[c["lo"]]), float(row[c["hi"]])


FIGTEXT: dict = {}     # fix round 4: every text drawn on each figure (make_pi_final_v2.py checks the wording on it)


def save(fig, name):
    p = FIGS / name
    fig.canvas.draw()
    FIGTEXT[name] = [t.get_text() for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    fig.savefig(p, dpi=DPI)
    plt.close(fig)
    FIGLOG.append(name)
    print("wrote", p)
    return f"figs_B/{name}"


def mvals(tid):
    v = MV[MV.test_id == tid][["mouse_key", "group", "value"]]
    assert len(v), tid
    return v


SLIDES: list = []


def slide(sid, topic, fig, title_en, take_en, title_kr, take_kr, notes_en, notes_kr, claims, sources):
    SLIDES.append(dict(slide=sid, topic=topic, figure=fig, title_en=title_en, takehome_en=take_en, title_kr=title_kr,
                       takehome_kr=take_kr, notes_en=notes_en, notes_kr=notes_kr, claims=claims, sources=sources))


def claim(text, expr):
    return {"claim": text, "expr": expr}


def K(rel, where, col, agg="one", scale=1.0):
    """registry key of a csv number (for claims)"""
    return f"{Path(rel).parent.name}/{Path(rel).name}|{json.dumps(where, sort_keys=True)}|{col}|{agg}|x{scale:g}"


def KF(src, tid, key):
    c = FAMC[src]
    return K(c["rel"], {c["id"]: tid}, c[key])


# =============================================================================================== v3: THE UNIFORM FIGURE RULE
# (2026-12-10; deck\pi_final_v3\FIGURE_RULES.md, code\fig_grammar.py = the one drawing module of the deck, read only
# here). Every Part B figure: three panels previous | new | both cohorts, one y axis, the one legend row, the amber band
# + arrow + label box where the message is (rules 1-9), and rule 10: a mark (* ** *** ns) at every compared column /
# estimate from the slide's own test, computed here from the values that test uses (never typed). Each mark is one row
# of tables_B\marks_B.csv (with the source of its values); check_B.py re-computes every one from the source tables with
# its own code. The figure words are the original terms (deck\PI_TERMS_20261210\terms.csv); the design unit is the
# 'yoke pair' (1 Active mouse + its 1 or 2 Passive-group partners; user's glossary, mrpe_hjort2026 docs\10_glossary.md).
# Helpers that the grammar does not have are written here with the grammar's own visual spec (its constants).
MARKS: list = []
PANEL_EN = {"prev": "previous", "new": "new", "both": "both cohorts"}
PANEL_KR = {"prev": "이전", "new": "새", "both": "두 코호트"}


AM_T = csv(P_AM).set_index("test_id")


def rule_pairs(lay, i, rows, src=None, tid=None):
    """rule 4 = the pairing of the statistics: at column i the yoke-pair d of the DRAWN values (Active - mean of its drawn
    Passive-group partners) equals the d from the source rows (famd), pair by pair, for the panel's cohort(s); with a
    registered test (src, tid) the both-cohorts mean d also equals its registered effect (check_fd)"""
    got = G.family_d(lay, i)
    want = {f: d for f, c, d in famd(rows) if lay.panel == "both" or c == lay.panel}
    assert sorted(got) == sorted(want), (lay.panel, i, sorted(got), sorted(want))
    assert all(abs(got[f] - want[f]) < 1e-6 for f in got), (lay.panel, i)
    if src is not None and lay.panel == "both":
        check_fd(famd(rows), src, tid)
    return len(got)


def mv_s(tid):
    """per-mouse values of one assays_models test (mouse_key -> value)"""
    v = MV[MV.test_id == tid].set_index("mouse_key").value.astype(float)
    assert len(v) and v.index.is_unique, tid
    return v


def add_mark(sid, panel, col, col_label, kind, test, p, src, group="", adj="", p_raw=None, reg=None, n=None,
             drawn="mark", what=""):
    """one rule-10 mark (the row check_B.py re-computes); returns the mark text ('' = no test)"""
    mid = f"{sid}|{panel}|{col}|{kind}|{group}"
    assert mid not in {m["mark_id"] for m in MARKS}, mid
    MARKS.append(dict(mark_id=mid, slide=sid, panel=panel, col=col, col_label=" ".join(str(col_label).split()), kind=kind,
                      group=group, test=test, n=n, p_raw=float(p if p_raw is None else p_raw), adj=adj, p=float(p),
                      mark=G.sig_text(p), src=json.dumps(src, sort_keys=True), reg=json.dumps(reg, sort_keys=True) if reg
                      else "", drawn=drawn, what=what))
    return MARKS[-1]["mark"]


def v41_within_b(sid, axs, lays, vals, spec, names, src_of, ref=0):
    """v4.1 (user 12-12 'all others as well having red / blue stars if necessary'; COMBINED/WITHIN_MARKS_20261212/RULES.md,
    sealed): every (column j, group g) of spec vs the reference column ref: exact signed-rank of the drawn per-mouse
    changes (rounded to 6 decimals: the stored values carry 9), BH over the spec inside each panel, drawn as group-colour
    short brackets (G.stars_group) one row above the marks already over each column; one marks_B row each"""
    k_ = G.DPI / 72.0
    for ax, lay in zip(axs, lays):
        tests = []
        for j, g in spec:
            ks = [m for m in vals[j].index if S.GROUP[m] == g and m in vals[ref].index
                  and np.isfinite(float(vals[j][m])) and np.isfinite(float(vals[ref][m]))]
            delta = pd.Series({m: float(vals[j][m]) - float(vals[ref][m]) for m in ks}, dtype=float).round(6)
            p, n, fl = G.within_signrank(delta, g, lay.panel)
            tests.append((j, g, delta, p, n, fl))
        ps = np.asarray([t[3] for t in tests], float)
        o = np.argsort(ps)
        q, run = np.empty(len(ps)), 1.0
        for rank in range(len(ps), 0, -1):
            run = min(run, ps[o[rank - 1]] * len(ps) / rank)
            q[o[rank - 1]] = run
        rows = {}
        for (j, g, delta, p, n, fl), qq in zip(tests, q):
            if j not in rows:
                ax.figure.canvas.draw()
                tp = [t.get_window_extent().y1 for a, t, kd in G.BOXES
                      if a is ax and kd in ("sig mark", "band label") and abs(t.get_position()[0] - j) <= 0.55]
                rows[j] = float(ax.transData.inverted().transform((0, max(tp) + 7.0 * k_))[1])
            G.stars_group(ax, lay, j, g, float(qq), y=rows[j], what=f"{g}: {names[j]} vs {names[ref]}, BH over {len(tests)}")
            add_mark(sid, lay.panel, f"{ref}-{j}", f"{names[j]} vs {names[ref]}", "within", "exact Wilcoxon signed-rank",
                     float(qq), src_of(j), group=g, adj="BH", p_raw=p, n=n, what=f"{g}: change from {names[ref]}")
            W41BP.append(dict(slide=sid, panel=lay.panel, column=j, column_name=names[j], group=g, ref=names[ref], p=p,
                              n=n, p_floor=fl, q_bh=float(qq), bh_m=len(tests), mark=G.sig_text(qq)))
            if lay.panel == "both":
                r = S.within(f"{sid}|{j}|{g}", delta, g)
                r.update(slide=sid, column=j, column_name=names[j], group=g, ref=names[ref], q_bh=float(qq),
                         bh_m=len(tests), mark=G.sig_text(qq))
                W41B.append(r)
                for m, v in delta.items():
                    W41BM.append(dict(slide=sid, column=j, column_name=names[j], group=g, ref=names[ref], mouse_key=m,
                                      cohort=S.COHORT[m], delta=float(v)))


def flush_marks():
    """write tables_B\\marks_B.csv (all marks so far) so the notes can register their p values from it"""
    pd.DataFrame(MARKS).to_csv(TABS / "marks_B.csv", index=False, encoding="utf-8")
    _CACHE.pop(P_MARKS, None)


def MP(mid):
    """the registered text of one mark's p (read back from tables_B\\marks_B.csv)"""
    return R.c(P_MARKS, {"mark_id": mid}, "p", "p")


def mark_ids(sid, kind=None):
    return [m["mark_id"] for m in MARKS if m["slide"] == sid and (kind is None or m["kind"] == kind)]


def bh(ps):
    """Benjamini-Hochberg adjusted p of a list (step-up, monotone, capped at 1)"""
    ps = np.asarray(ps, float)
    n = len(ps)
    o = np.argsort(ps, kind="mergesort")
    adj = np.empty(n)
    run = 1.0
    for r in range(n - 1, -1, -1):
        run = min(run, ps[o[r]] * n / (r + 1))
        adj[o[r]] = run
    return [float(x) for x in adj]


def holm(ps):
    ps = np.asarray(ps, float)
    n = len(ps)
    o = np.argsort(ps, kind="mergesort")
    adj = np.empty(n)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, min(1.0, ps[i] * (n - r)))
        adj[i] = run
    return [float(x) for x in adj]


def signflip_greater(d):
    """exact one-sided sign-flip (mean d > 0), all 2^n patterns (PUPIL_AGENCY Q1 'greater')"""
    d = np.asarray(d, float)
    Sg = np.array(list(__import__("itertools").product([-1.0, 1.0], repeat=len(d))))
    m = (Sg * d).mean(1)
    return float(np.mean(m >= d.mean() - 1e-7))


def mwu_exact(a, b):
    """exact two-sided Mann-Whitney (Wilcoxon rank-sum) p: every split of the pooled ranks enumerated"""
    import itertools
    from scipy.stats import rankdata
    a, b = [float(x) for x in a], [float(x) for x in b]
    r = rankdata(np.r_[a, b])
    n1, N = len(a), len(a) + len(b)
    w0 = r[:n1].sum()
    mu = n1 * (N + 1) / 2.0
    ws = np.array([r[list(c)].sum() for c in itertools.combinations(range(N), n1)])
    return float(np.mean(np.abs(ws - mu) >= abs(w0 - mu) - 1e-9))


def grey_band(ax, i0, i1=None, text="replay\nd6-10", y=None):
    """rule 7 band of the yoked days 6-10 for an assay / pupil measure: the grammar's grey band and its text (fig_grammar
    draw(replay=)), but the Passive group stays drawn - its tail immersion, Straub and pupil on days 6-10 are measured
    (only its lick signals are not licks)"""
    i1 = i0 if i1 is None else i1
    ax.axvspan(i0 - 0.5, i1 + 0.5, color=G.REPLAY_C, zorder=0.2, lw=0)
    yb = ax.spines["left"].get_bounds()[0] if y is None else y
    t = ax.text((i0 + i1) / 2, yb, text, ha="center", va="bottom", fontsize=G.FS["band"], color=G.REPLAY_TXT,
                fontweight="bold", linespacing=1.05, zorder=6)
    G.BOXES.append((ax, t, "band label"))
    return t


def zero_line(ax):
    """thin reference line at 0 for a change / difference measure (below every data mark)"""
    ax.axhline(0, color=G.SPINE, lw=1.0, zorder=1.0)


def _mtext(ax, x, ypx, s, color):
    """a mark in the grammar's look (fig_grammar._mark): bold star(s) in the given colour, 'ns' smaller in grey"""
    yb = ax.transData.inverted().transform((0, ypx))[1]
    ns = s == "ns"
    return ax.text(x, yb, s, ha="center", va="bottom", fontsize=G.FS["sig_ns"] if ns else G.FS["sig"],
                   fontweight="normal" if ns else "bold", color=G.INK2 if ns else color, zorder=6.5)


def mark_group(ax, lay, i, group, p, pad_pt=2.5, what="", floor_y=None):
    """rule 10, one group's drawn values at column i against 0 / its own reference: fig_grammar.stars_group (a short
    bracket in the group colour + the mark), raised until it is clear of every data mark / line over its width"""
    assert any(g == group for _, g, _, _ in lay.pts[i]), (lay.panel, i, group)
    x = i - G.OFF if group == "Active" else i + G.OFF
    ypx = clear_px(ax, x - 0.13 - 0.03, x + 0.13 + 0.03, pad_pt + 3.0)
    if floor_y is not None:
        ypx = max(ypx, ax.transData.transform((0, floor_y))[1])
    return G.stars_group(ax, lay, i, group, p, y=float(ax.transData.inverted().transform((0, ypx))[1]),
                         what=what or None)


def mark_at(ax, x, y, p, color=None, what="", va_px=0.0):
    """rule 10 mark at a given place (data units: x, y = the bottom of the text), e.g. a model estimate"""
    s = G.sig_text(p)
    if not s:
        return None
    ypx = ax.transData.transform((x, y))[1] + va_px
    t = _mtext(ax, x, ypx, s, color or G.INK)
    G.BOXES.append((ax, t, "sig mark"))
    G.SIGS.append((ax, x, s, float(p), what))
    return t


def clear_px(ax, x0, x1, pad_pt=0.0, floor=None, below=False):
    """display y (px) just above (below=True: just below) every data mark of ax whose x-extent meets [x0, x1] (data
    units): data markers (their outline) and data lines (yoke-pair lines, mean bars, mean lines, curves; + half their
    width) - so a mark / bracket placed there is clear of the data (fig_grammar.check measures the same marks)"""
    ax.figure.canvas.draw()
    T = ax.transData
    px0, px1 = sorted((T.transform((x0, 0))[0], T.transform((x1, 0))[0]))
    sg = -1.0 if below else 1.0
    top = -1e9 if floor is None else sg * T.transform((0, floor))[1]
    for q in AC.marker_outlines(ax):
        if q[:, 0].max() >= px0 and q[:, 0].min() <= px1:
            top = max(top, float((sg * q[:, 1]).max()))
    for xy, hw in G._data_lines_px(ax):
        for a, b in zip(xy[:-1], xy[1:]):
            lo, hi = sorted((a[0], b[0]))
            if hi < px0 or lo > px1:
                continue
            if hi - lo < 1e-9:
                top = max(top, max(sg * a[1], sg * b[1]) + hw)
                continue
            for xs in (max(lo, px0), min(hi, px1)):
                top = max(top, sg * (a[1] + (xs - a[0]) / (b[0] - a[0]) * (b[1] - a[1])) + hw)
    return sg * (top + pad_pt * ax.figure.dpi / 72.0)


def stars_c(ax, lay, i, p, pad_pt=2.5, what="Active vs Passive group", floor_y=None):
    """fig_grammar.stars at column i, its bracket raised until the bracket and the mark are clear of every data mark /
    line over the bracket's width (a group-mean line can cross a column above its markers)"""
    k = ax.figure.dpi / 72.0
    ypx = clear_px(ax, i - G.OFF - 0.05, i + G.OFF + 0.05, pad_pt + 3.0)
    if floor_y is not None:
        ypx = max(ypx, ax.transData.transform((0, floor_y))[1])
    y = float(ax.transData.inverted().transform((0, ypx))[1])
    return G.stars(ax, lay, i, p, y=y, what=what)


def stars_within_c(ax, lay, i, j, group, p, pad_pt=2.5, floor_y=None, what=None):
    """fig_grammar.stars_within (a change inside one group from column i to j), raised clear of the data in between"""
    sg = -1 if group == "Active" else 1
    ypx = clear_px(ax, min(i, j) + sg * G.OFF - 0.05, max(i, j) + sg * G.OFF + 0.05, pad_pt + 3.0)
    if floor_y is not None:
        ypx = max(ypx, ax.transData.transform((0, floor_y))[1])
    y = float(ax.transData.inverted().transform((0, ypx))[1])
    return G.stars_within(ax, lay, i, j, group, p, y=y, what=what)


def mean_lines_upto(ax, lay, last):
    """the grammar's thick group-mean lines (same style and gid as fig_grammar.draw / mean_line_gaps), drawn only between
    neighbouring columns up to column 'last' (a summary column after it, e.g. the days 6-10 mean, is not joined)"""
    for g, sgn in (("Active", -1), ("Passive", 1)):
        for ln in [x for x in ax.lines if x.get_gid() == f"data:meanline:{g}"]:
            ln.remove()
        cols = [i for i in range(last + 1) if (i, g) in lay.means]
        for a, b in [(a, b) for a, b in zip(cols[:-1], cols[1:]) if b == a + 1]:
            ax.plot([a + sgn * G.OFF, b + sgn * G.OFF], [lay.means[(a, g)], lay.means[(b, g)]], color=G.C[g],
                    lw=G.LW_MEAN, alpha=0.9, zorder=3.2, solid_capstyle="round", gid=f"data:meanline:{g}")


def key_fit(fig, t):
    """the one sig_key line stays inside the figure width (asserted on the drawn text)"""
    fig.canvas.draw()
    bb = t.get_window_extent()
    W = fig.get_window_extent()
    assert bb.x0 >= W.x0 + 2 and bb.x1 <= W.x1 - 2, ("sig key wider than the figure", t.get_text()[:80])
    return t


def stack_floor(ax, placed, x0, x1, pad_pt=2.0):
    """data y above the marks already placed whose bracket span meets [x0, x1] (None = none): stacked brackets"""
    arts = [a for (a0, a1, a) in placed if a is not None and a1 >= x0 - 0.02 and a0 <= x1 + 0.02]
    return y_above(ax, arts, pad_pt) if arts else None


def y_above(ax, arts, pad_pt=2.0):
    """data y just above the highest of the given text artists (+ pad); for a bracket: its tips reach 3 pt below y"""
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    tops = [a.get_window_extent().y1 for a in arts if a is not None]
    if not tops:
        return None
    return float(ax.transData.inverted().transform((0, max(tops) + (pad_pt + 3.0) * k))[1])


def y_top(ax, lay, cols, groups=("Active", "Passive"), pad_pt=4.0):
    """data y just above the markers / mean bars of the given columns (the grammar's bracket height)"""
    ax.figure.canvas.draw()
    k = ax.figure.dpi / 72.0
    T = ax.transData
    r = (G.MS / 2 + G.MEW_NEW) * k
    ys = [T.transform((x, y))[1] for i in cols for _, g, x, y in lay.pts.get(i, []) if g in groups]
    ys += [T.transform((i, lay.means[(i, g)]))[1] for i in cols for g in groups if (i, g) in lay.means]
    return float(T.inverted().transform((0, max(ys) + r + pad_pt * k))[1])


def ap_marks(sid, axs, lays, vals, cols, src_of, reg_of=None, names=None, test="yoke-pair exact sign-flip"):
    """rule 10, Active vs Passive group at every column of every panel: the yoke-pair exact sign-flip of the drawn values
    (fig_grammar.family_sign_flip = the sealed rule 4.1 functions); the both-cohorts p is asserted = the registered
    headline p (reg_of(col) -> (p, {csv, where, col}) per panel, 'prev' / 'new' where the package has them)"""
    out = {}
    for ax, lay in zip(axs, lays):
        for i in cols:
            p, n, _ = G.family_sign_flip(vals[i], lay.panel)
            if not n:
                continue
            reg = None
            if reg_of is not None:
                r = reg_of(i, lay.panel)
                if r is not None:
                    want, reg = r
                    assert abs(p - want) < 1e-9, (sid, lay.panel, i, p, want)
            add_mark(sid, lay.panel, i, names[i] if names else lay.cats[i], "AvsP", test, p, src_of(i), n=n, reg=reg,
                     what="Active vs Passive group")
            out[(lay.panel, i)] = (ax, lay, p)
    return out


def within_p(sid, lay, i, j, group, delta, src, name, reg_want=None, kind="within", test="exact Wilcoxon signed-rank",
             reg=None, what=""):
    """the within-group exact signed-rank of per-mouse changes in one panel (+ the registered both-cohorts p asserted)"""
    p, n, _ = G.within_signrank(delta, group, lay.panel)
    if not n:
        return None, 0
    if reg_want is not None:
        assert abs(p - reg_want) < 1e-9, (sid, lay.panel, i, j, group, p, reg_want)
    add_mark(sid, lay.panel, f"{i}-{j}" if j is not None else i, name, kind, test, p, src, group=group, n=n, reg=reg,
             what=what)
    return p, n


def custom_titles(axs, subs):
    """rule 1 panel titles (fig_grammar TITLE, the same font / place as fig_grammar.titles) with a subtitle written here
    where the drawn unit is not a mouse (B5 yoke-pair sides, B10 Active mice only, B12 cohort x group strata)"""
    nl = max(s.count("\n") + 1 for s in subs)
    for ax, pn, s in zip(axs, G.PANELS, subs):
        ax.set_title(G.TITLE[pn], fontsize=G.FS["title"], fontweight="bold", color=G.INK, pad=7 + 16.5 * nl)
        t = ax.text(0.5, 1.014, s, transform=ax.transAxes, ha="center", va="bottom", fontsize=G.FS["sub"], color=G.INK2,
                    linespacing=1.12)
        ax.figure.canvas.draw()
        assert t.get_window_extent().width <= 1.10 * ax.get_window_extent().width, ("subtitle too wide", s)
    return subs


def lab_arrows(ax, text, xy, tips, starts=None):
    """one label box (fig_grammar.label) with one amber arrow per tip; each arrow starts inside the box (default: at the
    tip's x, the box's y)"""
    t = G.label(ax, text, xy)
    ax.figure.canvas.draw()
    bb = t.get_bbox_patch().get_window_extent()
    Ti = ax.transData.inverted()
    k8 = 8.0 * ax.figure.dpi / 72.0
    xlo, xhi = Ti.transform((bb.x0 + k8, 0))[0], Ti.transform((bb.x1 - k8, 0))[0]
    for k, tp in enumerate(tips):
        st = starts[k] if starts else (tp[0], xy[1])
        st = (min(max(st[0], xlo), xhi), st[1])            # the start stays inside the box (asserted by G.arrow)
        G.arrow(ax, t, tp, start=st)
    return t


def kofn(k, n):
    return f"{int(k)} of {int(n)}"


# fix 1 (12-11, terms checker): the KR '[그림 표시]' paragraph is Korean - the test names, 'what' labels and column
# labels of the marks table are translated phrase by phrase (the glossary's KR terms: 'Passive 그룹', 'yoke pair 정확
# sign-flip', '정확 Wilcoxon signed-rank'; days as 'N일'); every number is kept as it is
KR_MARK_PHRASES = (
    ("95 % mouse-bootstrap band at the estimate (model curve, no p)", "추정값에서의 95 % 쥐 bootstrap 띠 (모델 곡선, p 없음)"),
    ("Pearson r, exact permutation inside each cohort, BH q", "Pearson r, 코호트 안 정확 순열, BH q"),
    ("exact Mann-Whitney (one-sided, A > P)", "정확 Mann-Whitney (단측, A > P)"),
    ("exact Mann-Whitney (two-sided)", "정확 Mann-Whitney (양측)"),
    ("pre-registered one-sided yoke-pair exact sign-flip", "사전 등록 단측 yoke pair 정확 sign-flip"),
    ("pre-registered two-sided yoke-pair exact sign-flip", "사전 등록 양측 yoke pair 정확 sign-flip"),
    ("registered yoke-pair exact sign-flip (two-sided)", "등록된 yoke pair 정확 sign-flip (양측)"),
    ("within-stratum permutation (two-sided)", "층 안 순열 (양측)"),
    ("yoke-pair exact sign-flip of the gap left after b", "b 로 설명하고 남은 차이의 yoke pair 정확 sign-flip"),
    ("yoke-pair exact sign-flip", "yoke pair 정확 sign-flip"),
    ("exact Wilcoxon signed-rank", "정확 Wilcoxon signed-rank"),
    ("exact Mann-Whitney", "정확 Mann-Whitney"),
    ("0-5 s change (Active vs Passive group)", "0-5 s 변화 (Active vs Passive 그룹)"),
    ("GLM with lick regressors (label)", "lick 회귀 변수를 넣은 GLM (라벨)"),
    ("addiction score (label)", "addiction score (라벨)"),
    ("change inside the group vs 0", "그룹 안 변화 vs 0"),
    ("change inside the group", "그룹 안 변화"),
    ("drug-filter estimate", "drug filter 추정값"),
    ("held-out gain over no learning vs 0", "'no learning' 대비 held-out 이득 vs 0"),
    ("last 5 min − first 5 min vs 0", "마지막 5분 − 처음 5분 vs 0"),
    ("pooled rank correlation (4 strata)", "합친 순위 상관 (층 4개)"),
    ("r, morphine drops vs TI", "r, 모르핀 drop vs TI"),
    ("vs own Baseline (0)", "자기 Baseline 대비 (0)"),
    ("(held out)", "(held out)"), ("(residual)", "(남는 차이)"), ("(window)", "(창)"),
    ("Passive-group 1-8 s peak", "Passive 그룹 1-8 s 봉우리"), ("Active negative lobe 5-23 s", "Active 음의 lobe 5-23 s"),
    ("TI vs drops, Passive group", "TI vs drop, Passive 그룹"), ("TI vs drops, Active", "TI vs drop, Active"),
    ("D (TI day 5 - mean TI days 14-16)", "D (5일 TI - 14-16일 평균 TI 의 코호트 안 z)"),
    ("S (TI day 6 - TI day 5)", "S (6일 TI - 5일 TI)"),
    ("natural-reward -> morphine days", "natural reward 날 -> 모르핀 날"),
    ("drops 20 min", "drop 20분"), ("drops 15:10", "drop 15:10"), ("bout starts", "bout 시작"),
    ("Passive group", "Passive 그룹"),
)


def kr_mark(s):
    """one marks-table text (test, 'what', column label) in Korean (KR_MARK_PHRASES, then the day words)"""
    for a, b in KR_MARK_PHRASES:
        s = s.replace(a, b)
    s = re.sub(r"\bprevious day (\d+)", r"이전 \1일", s)
    s = re.sub(r"\bnew day (\d+)", r"새 \1일", s)
    s = re.sub(r"\bdays (\d+)-(\d+)", r"\1-\2일", s)
    s = re.sub(r"\bday (\d+)", r"\1일", s)
    s = re.sub(r"\bd(\d+)-(\d+)\b", r"\1-\2일", s)
    s = re.sub(r"\bd(\d+)\b", r"\1일", s)
    s = s.replace("pupil", "동공").replace("licks", "lick")
    return s


def marks_note(sid, en_extra="", kr_extra=""):
    """the '[Figure marks]' notes paragraph (EN, KR) of one slide, built from its marks rows: which test each mark is,
    and every p value per panel (registered from tables_B\\marks_B.csv; the both-cohorts p = the registered package p)"""
    flush_marks()
    rows = [m for m in MARKS if m["slide"] == sid]
    groups: dict = {}
    for m in rows:
        groups.setdefault((m["kind"], m["test"], m["group"], m["adj"], m["what"]), []).append(m)
    en, kr = [], []
    for (kind, test, grp, adj, what), ms in groups.items():
        cols = []
        for m in ms:
            if m["col"] not in cols:
                cols.append(m["col"])
        items_en, items_kr = [], []
        for c in cols:
            cm = {m["panel"]: m for m in ms if m["col"] == c}
            lab = next(iter(cm.values()))["col_label"]
            # a model-curve mark (kind 'band') has no p: its mark ('*' = band excludes 0) is written instead
            ps = [("-" if p not in cm else (cm[p]["mark"] if kind == "band" else MP(cm[p]["mark_id"]))) for p in G.PANELS]
            items_en.append(f"{lab} {' / '.join(ps)}")
            items_kr.append(f"{kr_mark(lab)} {' / '.join(ps)}")
        g_en = {"Active": "Active", "Passive": "Passive group", "": ""}[grp]
        g_kr = {"Active": "Active", "Passive": "Passive 그룹", "": ""}[grp]
        a_en = f", {adj}-adjusted" if adj else ""
        a_kr = f", {adj} 보정" if adj else ""
        w_en = f"{what}{': ' if what else ''}"
        pw_en, pw_kr = ("mark", "표시") if kind == "band" else ("p", "p")
        w_kr = f"{kr_mark(what)}{': ' if what else ''}"
        en.append(f"{w_en}{g_en + ' ' if g_en else ''}{test}{a_en}, {pw_en} previous / new / both cohorts: "
                  + "; ".join(items_en))
        kr.append(f"{w_kr}{g_kr + ' ' if g_kr else ''}{kr_mark(test)}{a_kr}, {pw_kr} 이전 / 새 / 두 코호트: "
                  + "; ".join(items_kr))
    e = "[Figure marks] " + ". ".join(en) + ("." if en else "") + (f" {en_extra}" if en_extra else "")
    k = "[그림 표시] " + ". ".join(kr) + ("." if kr else "") + (f" {kr_extra}" if kr_extra else "")
    return e.strip(), k.strip()


PH5 = ["Baseline", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]
PHL = {"Baseline": "Base-\nline", "Yoked": "Yoked", "Equal Access": "Equal\nAccess", "Withdrawal": "With-\ndrawal",
       "Re-exposure": "Re-ex-\nposure"}


# =============================================================================================== B1 tail immersion
def b1():
    """B1 TI by phase, THE RULE: per mouse, Active vs Passive group, the yoke-pair line, group means; the yoked days 6-10
    keep both groups (TI is measured in every mouse; the Passive group got its partner's drops by replay)"""
    tid = {p: f"TI_fam_{p}" for p in PH5}
    sid = "B1"
    cats = ["Base-\nline\nd5", "Yoked\nd6-10", "Equal\nAccess\nd11-13", "With-\ndrawal\nd14-16", "Re-ex-\nposure\nd17-18"]
    names = ["Baseline d5", "Yoked d6-10", "Equal Access d11-13", "Withdrawal d14-16", "Re-exposure d17-18"]
    units = ["Baseline", "Yoked", "Equal Access", "day 14", "day 17"]
    vals = [mv_s(tid[p]) for p in PH5]
    assert all(v.between(0, 8).all() for v in vals)
    fig, axs = G.figure("TI latency (s)", ylim=(-4.6, 10.6) if V41 else (-4.6, 9.2), ybounds=(0, 8),
                        yticks=range(0, 9, 2))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 2.5)
        G.band(ax, 3.5, 4.5)
        lays.append(G.draw(ax, pn, cats, vals, units))
        G.mean_line_gaps(ax, lays[-1])
        G.replay_band(ax, 1)
    G.titles(axs, lays)
    for lay in lays:                                # rule 4: the drawn values give the registered yoke-pair d
        for i, p in enumerate(PH5):
            rule_pairs(lay, i, mvals(tid[p]), "AM", tid[p])

    def reg_of(i, pn):
        col = {"both": "signflip_p", "prev": "p_prev", "new": "p_new"}[pn]
        return float(AM_T.loc[tid[PH5[i]], col]), {"csv": P_AM, "where": {"test_id": tid[PH5[i]]}, "col": col}

    mk = ap_marks(sid, axs, lays, vals, range(5), lambda i: {"kind": "mv", "test_id": tid[PH5[i]]}, reg_of, names)
    for (pn, i), (ax, lay, p) in mk.items():
        stars_c(ax, lay, i, p)
    if V41:      # v4.1: both groups, each phase vs own Baseline day 5 (TI is measured in every mouse), BH 8
        v41_within_b(sid, axs, lays, vals, [(j, g) for j in (1, 2, 3, 4) for g in ("Active", "Passive")], names,
                     lambda j: {"kind": "mv", "test_id": tid[PH5[j]], "ref": tid[PH5[0]]})
    ea, re_ = AM_T.loc[tid["Equal Access"]], AM_T.loc[tid["Re-exposure"]]
    both, new = lays[2], lays[1]
    assert ea.k_pos == ea.n_families and re_.k_pos == re_.n_families
    assert both.means[(2, "Active")] > both.means[(2, "Passive")] and both.means[(4, "Active")] > both.means[(4, "Passive")]
    lab_arrows(axs[2], f"TI longer in Active:\nEqual Access {kofn(ea.k_pos, ea.n_families)},\n"
                       f"Re-exposure {kofn(re_.k_pos, re_.n_families)}\nyoke pairs", (2.95, -2.6),
               [G.tip(axs[2], both, 2, frm="below"), G.tip(axs[2], both, 4, frm="below")])
    # the message names the new cohort: larger gaps there (heterogeneity p < 0.05, the notes), every new yoke pair
    assert ea.mean_d_new > ea.mean_d_prev > 0 and re_.mean_d_new > re_.mean_d_prev > 0 and ea.het_p < 0.05
    assert ea.k_pos_new == ea.n_fam_new and re_.k_pos_new == re_.n_fam_new
    lab_arrows(axs[1], f"{kofn(ea.k_pos_new, ea.n_fam_new)} yoke pairs; gaps\nlarger than in the\nprevious cohort",
               (2.95, -2.5), [G.tip(axs[1], new, 2, frm="below"), G.tip(axs[1], new, 4, frm="below")])
    fl = G.family_sign_flip(vals[2], "new")[2]
    key_fit(fig, G.sig_key(fig, f"yoke-pair sign-flip; coloured: vs own day 5, signed-rank, BH 8; new cohort alone "
                                f"({int(ea.n_fam_new)} pairs): smallest p {fl:.3f}" if V41 else
                           f"Active vs Passive group: yoke-pair exact sign-flip; new cohort alone "
                           f"({int(ea.n_fam_new)} yoke pairs): smallest possible p {fl:.3f}"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B1_tail_immersion.png")
    s11e, s11k = star11()
    T = lambda p: tid[p]  # noqa: E731
    mk_en, mk_kr = marks_note(sid, "Cohort panels = this exact test inside one cohort (tests.csv p_prev / p_new); "
                                   "with 4 new yoke pairs the new cohort alone cannot reach p < 0.05.",
                              "코호트 칸 = 이 정확 검정을 한 코호트 안에서 (tests.csv p_prev / p_new); 새 yoke pair 는 "
                              "4개라 새 코호트만으로는 p < 0.05 에 닿을 수 없음.")
    notes_en = [
        "[This slide] TI = tail-immersion latency (s; timed by the user; longer = analgesic effect), mouse mean over the days of each phase; Baseline = day 5 "
        "(first TI day). 22 mice = 10 yoke families (6 previous, 4 new; previous families 1 and 4 have 2 Passive-group mice); "
        "9 families from day 14 (previous 6099 white died after day 13). Yoked = days 6-10 (the Passive group received its "
        "partner's drops by replay); from day 11 both groups self-administer (Passive group (own PR)). Grey band = the "
        "yoked days 6-10 (drops matched by yoking; both groups are drawn: TI is measured in every mouse); amber bands = "
        "the two phases with a gap in every family. Yoked (drops "
        "matched): no detectable family gap (exploratory, so it is a remark, not part of the finding).",
        RULES_EN,
        f"[One cohort, family-paired, d in s] Baseline: {fam_en('AM', T('Baseline'), 's')}. Yoked: {fam_en('AM', T('Yoked'), 's')}. "
        f"Equal Access: {fam_en('AM', T('Equal Access'), 's')}. Withdrawal: {fam_en('AM', T('Withdrawal'), 's')}. "
        f"Re-exposure: {fam_en('AM', T('Re-exposure'), 's')}.",
        "[Both cohorts] The Equal Access and Re-exposure gaps are positive in every family of both cohorts and larger in the "
        "new cohort (heterogeneity p above). Yoked and Withdrawal: no detectable family difference in either cohort.",
        f"[Day sets] Equal Access without day 11 (days 12-13): {fam_en('AM', 'TI_fam_days12-13', 's')} - this "
        f"part rests mainly on the new cohort; in the previous cohort the Equal Access gap is mostly day 11 (day 11: "
        f"{fam_en('AM', 'TI_fam_day11', 's')}). Day 13 alone: {fam_en('AM', 'TI_fam_day13', 's')} -> no detectable "
        f"difference on day 13 alone.",
        f"[Within group, change from day 5] Yoked: Active {wit_en('AM', 'TI_within_Active_Yoked', 's')}; Passive group "
        f"{wit_en('AM', 'TI_within_Passive_Yoked', 's')}. Equal Access: Active {wit_en('AM', 'TI_within_Active_Equal Access', 's')}; "
        f"Passive group (own PR) {wit_en('AM', 'TI_within_Passive_Equal Access', 's')}. Re-exposure: Active "
        f"{wit_en('AM', 'TI_within_Active_Re-exposure', 's')}; Passive group (own PR) "
        f"{wit_en('AM', 'TI_within_Passive_Re-exposure', 's')}.",
        s11e + " So from day 11 the TI gap reads as choice history + dose; how much of it is dose cannot be determined yet (slide 46).",
        mk_en,
        "[Sources] COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (TI_fam_*, TI_within_*, "
        "drops_fam_*); figure re-plots mouse_values.csv, family d asserted = tests.csv.",
    ]
    notes_kr = [
        "[이 슬라이드] TI (tail-immersion latency, s; 사용자가 잼; 길수록 진통 효과), phase 날들의 쥐 평균; Baseline = 5일 (첫 TI 날). 22마리 = yoke family 10개 "
        "(이전 6, 새 4; 이전 family 1, 4 는 Passive 그룹 쥐 2마리); 14일부터 family 9개 (이전 6099 white 13일 뒤 죽음). Yoked = "
        "6-10일 (Passive 그룹은 짝의 방울을 replay 로 받음); 11일부터 두 그룹 모두 자가 투여 (Passive 그룹 (own PR)). 회색 띠 = "
        "yoke 로 방울이 맞춰진 6-10일 (두 그룹 모두 그림: TI 는 모든 쥐에서 잼); 노란 띠 = 모든 family 에서 차이가 있는 두 "
        "phase. Yoked (방울 맞춤): family 차이 안 "
        "보임 (탐색 결과라 덧붙이는 말일 뿐, 결과의 일부가 아님).",
        RULES_KR,
        f"[한 코호트, family 짝, d 단위 s] Baseline: {fam_kr('AM', T('Baseline'), 's')}. Yoked: {fam_kr('AM', T('Yoked'), 's')}. "
        f"Equal Access: {fam_kr('AM', T('Equal Access'), 's')}. Withdrawal: {fam_kr('AM', T('Withdrawal'), 's')}. "
        f"Re-exposure: {fam_kr('AM', T('Re-exposure'), 's')}.",
        "[두 코호트] Equal Access 와 Re-exposure 차이는 두 코호트의 모든 family 에서 양수이고 새 코호트에서 더 큼 (위 이질성 p). "
        "Yoked 와 Withdrawal: 어느 코호트에서도 family 차이 안 보임.",
        f"[날 묶음] 11일을 뺀 Equal Access (12-13일): {fam_kr('AM', 'TI_fam_days12-13', 's')} - 이 부분은 주로 "
        f"새 코호트가 받침; 이전 코호트의 Equal Access 차이는 대부분 11일 (11일: {fam_kr('AM', 'TI_fam_day11', 's')}). 13일만: "
        f"{fam_kr('AM', 'TI_fam_day13', 's')} -> 13일만으로는 차이 안 보임.",
        f"[그룹 안, 5일 대비 변화] Yoked: Active {wit_kr('AM', 'TI_within_Active_Yoked', 's')}; Passive 그룹 "
        f"{wit_kr('AM', 'TI_within_Passive_Yoked', 's')}. Equal Access: Active {wit_kr('AM', 'TI_within_Active_Equal Access', 's')}; "
        f"Passive 그룹 (own PR) {wit_kr('AM', 'TI_within_Passive_Equal Access', 's')}. Re-exposure: Active "
        f"{wit_kr('AM', 'TI_within_Active_Re-exposure', 's')}; Passive 그룹 (own PR) "
        f"{wit_kr('AM', 'TI_within_Passive_Re-exposure', 's')}.",
        s11k + " 그래서 11일부터의 TI 차이는 선택 이력 + 양으로 읽음; 그 가운데 양의 몫은 아직 정할 수 없음 (46번 슬라이드).",
        mk_kr,
        "[출처] COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (TI_fam_*, TI_within_*, drops_fam_*); "
        "그림은 mouse_values.csv 를 다시 그림, family d 는 tests.csv 와 일치 확인.",
    ]
    cl = [claim("Equal Access: Active > Passive group in every family, headline and stratified p < 0.05",
                f"N['{KF('AM', T('Equal Access'), 'p')}'] < 0.05 and N['{KF('AM', T('Equal Access'), 'strat')}'] < 0.05 and "
                f"N['{KF('AM', T('Equal Access'), 'kpos')}'] == N['{KF('AM', T('Equal Access'), 'n')}']"),
          claim("Re-exposure: every family", f"N['{KF('AM', T('Re-exposure'), 'p')}'] < 0.05 and "
                f"N['{KF('AM', T('Re-exposure'), 'kpos')}'] == N['{KF('AM', T('Re-exposure'), 'n')}']"),
          claim("gap positive in both cohorts (EA, RE)", f"N['{KF('AM', T('Equal Access'), 'ep')}'] > 0 and "
                f"N['{KF('AM', T('Equal Access'), 'en')}'] > 0 and N['{KF('AM', T('Re-exposure'), 'ep')}'] > 0 and "
                f"N['{KF('AM', T('Re-exposure'), 'en')}'] > 0"),
          claim("larger in the new cohort (heterogeneity p < 0.05, new > previous)",
                f"N['{KF('AM', T('Equal Access'), 'het')}'] < 0.05 and N['{KF('AM', T('Equal Access'), 'en')}'] > "
                f"N['{KF('AM', T('Equal Access'), 'ep')}']"),
          claim("Yoked: no detectable family difference", f"N['{KF('AM', T('Yoked'), 'p')}'] >= 0.05")]
    slide("B1", "tail immersion by phase", f,
          "Morphine analgesia: longer TI latency in Active mice in Equal Access and Re-exposure,\n"
          "in every yoke pair",
          "No detectable difference while drops were matched (Yoked); from day 11 the gap reads as choice history + dose.",
          "모르핀 진통: Equal Access 와 Re-exposure 에서 Active 쥐의 TI 지연이\n모든 yoke pair 에서 더 길었다",
          "drop 이 맞춰진 Yoked 에서는 차이 안 보임; 11일부터의 차이는 선택 이력 + 양으로 읽는다.",
          notes_en, notes_kr, cl, [P_AM, P_AMV])


# =============================================================================================== B2 Straub
def b2():
    """B2 Straub tail, THE RULE: Yoked (previous day 10, new day 9; replay days, both groups filmed) | Withdrawal day 16 |
    Re-exposure day 18 (filmed in the new cohort only: the previous panel has no values there)"""
    sid = "B2"
    cats = ["Yoked\nd10 (prev.)\nd9 (new)", "With-\ndrawal\nd16", "Re-ex-\nposure\nd18"]
    names = ["Yoked (previous day 10, new day 9)", "Withdrawal day 16", "Re-exposure day 18"]
    units = ["Yoked", "day 16", "day 18"]
    tids = ["ST_fam_Yoked", "ST_fam_Withdrawal", "ST_fam_Reexposure18"]
    vals = [mv_s(t) for t in tids]
    assert all(v.between(0, 100).all() for v in vals)
    assert all(S.COHORT[k] == "new" for k in vals[2].index)            # day 18 = new cohort only
    fig, axs = G.figure("Straub tail (% of the\nfirst 5 min)", ylim=(-77, 163), ybounds=(0, 100),
                        yticks=range(0, 101, 20))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 0.5, 1.5)                                            # Yoked -> Withdrawal: the loss
        lays.append(G.draw(ax, pn, cats, vals if pn != "prev" else vals[:2] + [None], units))
        G.mean_line_gaps(ax, lays[-1])
        G.replay_band(ax, 0)
    # rule 1 subtitles counted from the drawn values; written here in short form (the grammar's long form of three
    # different column counts does not fit one panel width)
    subs = []
    for lay in lays:
        c = lay.counts
        s_ = f"{c[0][0]} mice, {c[0][1]} yoke pairs"
        if c[1] != c[0] or c[2] != c[0]:
            d18 = "not filmed" if c[2] is None else f"{c[2][0]} mice"
            s_ += f"\n(day 16: {c[1][0]} mice; day 18: {d18})"
        subs.append(s_)
    custom_titles(axs, subs)
    for lay in lays:
        for i, t in enumerate(tids):
            if lay.vals.get(i):
                rule_pairs(lay, i, mvals(t), "AM", t)
    t = axs[0].text(2, 6, "not filmed", ha="center", va="bottom", fontsize=G.FS["band"], color=G.REPLAY_TXT,
                    fontweight="bold", zorder=6)
    G.BOXES.append((axs[0], t, "band label"))

    def reg_of(i, pn):
        col = {"both": "signflip_p", "prev": "p_prev", "new": "p_new"}[pn]
        v = AM_T.loc[tids[i], col]
        return (float(v), {"csv": P_AM, "where": {"test_id": tids[i]}, "col": col}) if pd.notna(v) else None

    mk = ap_marks(sid, axs, [L for L in lays], [vals[0], vals[1], vals[2]], range(3),
                  lambda i: {"kind": "mv", "test_id": tids[i]}, reg_of, names)
    placed = {}
    for (pn, i), (ax, lay, p) in mk.items():
        placed.setdefault(pn, []).append((i - G.OFF, i + G.OFF, stars_c(ax, lay, i, p)))
    # the change inside each group Yoked -> Withdrawal (the message): coloured brackets; the day 16 -> 18 change (new
    # cohort only, not in the message) stays in the notes
    for ax, lay in zip(axs, lays):
        for (i, j, tw) in ((0, 1, "YtoW"),):
            if not lay.vals.get(j):
                continue
            for g in ("Active", "Passive"):
                t_ = f"ST_within_{g}_{tw}"
                col = {"both": "signrank_p", "prev": "p_prev", "new": "p_new"}[lay.panel]
                want = AM_T.loc[t_, col]
                p, n = within_p(sid, lay, i, j, g, mv_s(t_), {"kind": "mv", "test_id": t_},
                                f"{names[i]} -> {names[j]}", reg_want=float(want) if pd.notna(want) else None,
                                reg={"csv": P_AM, "where": {"test_id": t_}, "col": col} if pd.notna(want) else None,
                                what="change inside the group")
                if not n:
                    continue
                sg = -1 if g == "Active" else 1
                x0, x1 = i + sg * G.OFF, j + sg * G.OFF
                art = stars_within_c(ax, lay, i, j, g, p, floor_y=stack_floor(ax, placed.get(lay.panel, []), x0, x1))
                placed.setdefault(lay.panel, []).append((x0, x1, art))
    yw = [AM_T.loc[f"ST_within_{g}_YtoW"] for g in ("Active", "Passive")]
    assert all(r.k_pos == 0 and r.k_neg == r.n_mice for r in yw)        # every mouse lost it
    both = lays[2]
    lab_arrows(axs[2], f"fell from Yoked to Withdrawal\nin every mouse: Active "
                       f"{kofn(yw[0].k_neg, yw[0].n_mice)},\nPassive group {kofn(yw[1].k_neg, yw[1].n_mice)}",
               (1.0, -47), [G.tip(axs[2], both, 1, "below:Active"), G.tip(axs[2], both, 1, "below:Passive")],
               starts=[(0.75, -47), (1.25, -47)])
    key_fit(fig, G.sig_key(fig, "black: Active vs Passive group, yoke-pair sign-flip; colour: within a group, Wilcoxon"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B2_straub.png")
    lost = R.c(P_AM, {"test_id": "ST_lost_most"}, "k_pos", "i")
    ratio = R.c(P_AM, {"test_id": "ST_lost_most"}, "value", "pct")
    mk_en, mk_kr = marks_note(sid, "The day-18 column has no previous-cohort values (not filmed), so no previous-cohort "
                                   "mark there; cohort panels = these exact tests inside one cohort (tests.csv p_prev / "
                                   "p_new).",
                              "18일 칸은 이전 코호트 값이 없어 (촬영 안 함) 이전 코호트 표시 없음; 코호트 칸 = 이 정확 "
                              "검정을 한 코호트 안에서 (tests.csv p_prev / p_new).")
    notes_en = [
        "[This slide] Straub tail = Straub time / all of the first 5 min (the user's one rule, 12-03). Yoked = previous day 10 "
        "/ new day 9; Withdrawal = day 16 (natural reward); Re-exposure day 18 was filmed only in the new cohort (4 families), "
        "so the day-18 column holds new-cohort mice only (empty in the previous panel; the both-cohorts panel shows these "
        "4 families). Scorers differ (previous hand > 30 deg, new automatic v9.1 > 25 "
        "deg): the family difference d is inside one cohort, so a scorer offset cancels; heterogeneity checks it.",
        RULES_EN,
        f"[Within group, Yoked -> Withdrawal; both cohorts] Active {wit_en('AM', 'ST_within_Active_YtoW', '% points')}; Passive "
        f"group {wit_en('AM', 'ST_within_Passive_YtoW', '% points')}. All {lost} mice tested on both days kept at most "
        f"{ratio} % of their Yoked Straub time (largest Withdrawal / Yoked ratio).",
        f"[One cohort, family-paired] Yoked: {fam_en('AM', 'ST_fam_Yoked', '% points')}. Withdrawal: "
        f"{fam_en('AM', 'ST_fam_Withdrawal', '% points')} -> no detectable family difference in either phase.",
        f"[9669m black day 9 scoring] automatic score: {fam_en('AM', 'ST_fam_Yoked_9669black_automatic', '% points')}; hand "
        f"score over all frames: {fam_en('AM', 'ST_fam_Yoked_9669black_hand_all_frames', '% points')} - the Yoked reading "
        f"does not depend on this mouse.",
        f"[Day 18, new cohort only] family d {F('AM', 'ST_fam_Reexposure18', 'eff', 'e')} % points, "
        f"{F('AM', 'ST_fam_Reexposure18', 'kpos', 'i')} of {F('AM', 'ST_fam_Reexposure18', 'n', 'i')} families A > P, "
        f"sign-flip p {F('AM', 'ST_fam_Reexposure18', 'p', 'p')} (floor with 4 families); the unpaired exact MWU "
        f"(4 v 4, p {R.c(P_AM, {'test_id': 'ST_fam_Reexposure18'}, 'strat_p', 'p')}) and the family test disagree here -> "
        f"not claimed. Day 16 -> 18: Active {wit_en('AM', 'ST_within_Active_16to18', '% points')}; Passive group (own PR) "
        f"{wit_en('AM', 'ST_within_Passive_16to18', '% points')}.",
        mk_en,
        "[Sources] COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (ST_*).",
    ]
    notes_kr = [
        "[이 슬라이드] Straub = 처음 5분 전체 중 Straub 시간 (사용자의 한 규칙, 12-03). Yoked = 이전 10일 / 새 9일; Withdrawal = 16일 "
        "(natural reward); 18일 Re-exposure 는 새 코호트만 촬영 (family 4개) - 18일 칸에는 새 코호트 쥐만 있음 (이전 칸은 비어 있고, 두 코호트 칸도 그 family 4개). 채점자가 다름 "
        "(이전 손 > 30도, 새 자동 v9.1 > 25도): family 차이 d 는 한 코호트 안이라 채점자 차이가 빠짐; 이질성으로 확인.",
        RULES_KR,
        f"[그룹 안, Yoked -> Withdrawal; 두 코호트] Active {wit_kr('AM', 'ST_within_Active_YtoW', '% 점')}; Passive 그룹 "
        f"{wit_kr('AM', 'ST_within_Passive_YtoW', '% 점')}. 두 날 모두 잰 {lost}마리 모두 Yoked Straub 시간의 {ratio} % 이하만 "
        f"남음 (가장 큰 Withdrawal / Yoked 비).",
        f"[한 코호트, family 짝] Yoked: {fam_kr('AM', 'ST_fam_Yoked', '% 점')}. Withdrawal: {fam_kr('AM', 'ST_fam_Withdrawal', '% 점')} "
        f"-> 두 phase 모두 family 차이 안 보임.",
        f"[9669m black 9일 채점] 자동: {fam_kr('AM', 'ST_fam_Yoked_9669black_automatic', '% 점')}; 손 (모든 frame): "
        f"{fam_kr('AM', 'ST_fam_Yoked_9669black_hand_all_frames', '% 점')} - Yoked 읽기는 이 쥐에 달리지 않음.",
        f"[18일, 새 코호트만] family d {F('AM', 'ST_fam_Reexposure18', 'eff', 'e')} % 점, family "
        f"{F('AM', 'ST_fam_Reexposure18', 'n', 'i')}개 중 {F('AM', 'ST_fam_Reexposure18', 'kpos', 'i')}개 A > P, sign-flip p "
        f"{F('AM', 'ST_fam_Reexposure18', 'p', 'p')} (family 4개의 바닥); 짝 없는 정확 MWU (4 대 4, p "
        f"{R.c(P_AM, {'test_id': 'ST_fam_Reexposure18'}, 'strat_p', 'p')}) 와 family 검정이 엇갈림 -> 주장 안 함. 16 -> 18일: "
        f"Active {wit_kr('AM', 'ST_within_Active_16to18', '% 점')}; Passive 그룹 (own PR) {wit_kr('AM', 'ST_within_Passive_16to18', '% 점')}.",
        mk_kr,
        "[출처] COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (ST_*).",
    ]
    W_ = lambda t, c: K(P_AM, {"test_id": t}, WITC["AM"][c])  # noqa: E731
    cl = [claim("Active Straub fell Yoked -> Withdrawal in every mouse, both cohorts",
                f"N['{W_('ST_within_Active_YtoW', 'p')}'] < 0.05 and N['{W_('ST_within_Active_YtoW', 'up')}'] == 0 and "
                f"N['{W_('ST_within_Active_YtoW', 'ep')}'] < 0 and N['{W_('ST_within_Active_YtoW', 'en')}'] < 0"),
          claim("Passive group fell in every mouse, both cohorts",
                f"N['{W_('ST_within_Passive_YtoW', 'p')}'] < 0.05 and N['{W_('ST_within_Passive_YtoW', 'up')}'] == 0 and "
                f"N['{W_('ST_within_Passive_YtoW', 'ep')}'] < 0 and N['{W_('ST_within_Passive_YtoW', 'en')}'] < 0"),
          claim("no detectable family gap Yoked / Withdrawal", f"N['{KF('AM', 'ST_fam_Yoked', 'p')}'] >= 0.05 and "
                f"N['{KF('AM', 'ST_fam_Withdrawal', 'p')}'] >= 0.05")]
    slide("B2", "Straub tail (Yoked -> Withdrawal loss; day 18 new cohort only)", f,
          f"Straub tail fell in Withdrawal in both groups, in every mouse of both cohorts (each kept at most {ratio} % "
          f"of its Yoked level)",
          "No detectable difference within yoke pairs while yoked or in Withdrawal; day 18 was filmed only in the new cohort.",
          f"Straub tail: Withdrawal 에서 두 그룹 모두, 두 코호트의 모든 쥐에서 줄었다 (Yoked 의 {ratio} % 이하)",
          "Yoked 와 Withdrawal 에서 yoke pair 차이 안 보임; 18일은 새 코호트만 촬영했다.",
          notes_en, notes_kr, cl, [P_AM, P_AMV])


# =============================================================================================== B3 session pupil
def b3():
    """B3 session pupil, THE RULE: % vs each mouse's own days 3-5 (0 = own Baseline), Yoked | Equal Access | Withdrawal |
    Re-exposure; marks = each group vs its own Baseline (coloured) and Active vs Passive group (black bracket)"""
    sid = "B3"
    ph = PH5[1:]
    tid = {p: f"PU_fam_{p}" for p in ph}
    cats = ["Yoked\nd6-10", "Equal\nAccess\nd11-13", "With-\ndrawal\nd14-16", "Re-ex-\nposure\nd17-18"]
    names = ["Yoked d6-10", "Equal Access d11-13", "Withdrawal d14-16", "Re-exposure d17-18"]
    units = ["Yoked", "Equal Access", "day 14", "day 17"]
    vals = [mv_s(tid[p]) for p in ph]
    assert sum(len(v) for v in vals[:1]) == 20 and all(v.between(-20, 80).all() for v in vals)
    fig, axs = G.figure("session pupil (% vs own\ndays 3-5 mean)", ylim=(-66, 122), ybounds=(-20, 80),
                        yticks=range(-20, 81, 20))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 2.5)                                            # Withdrawal: 'also in Withdrawal'
        zero_line(ax)
        lays.append(G.draw(ax, pn, cats, vals, units))
        G.mean_line_gaps(ax, lays[-1])
        G.replay_band(ax, 0, y=94)                                     # above the marks (the labels sit below)
    G.titles(axs, lays)
    for lay in lays:
        for i, p in enumerate(ph):
            rule_pairs(lay, i, mvals(tid[p]), "AM", tid[p])
    placed = {}
    for ax, lay in zip(axs, lays):                                     # each group vs its own Baseline (0)
        for i, p in enumerate(ph):
            for g in ("Active", "Passive"):
                t_ = f"PU_within_{g}_{p}"
                col = {"both": "signrank_p", "prev": "p_prev", "new": "p_new"}[lay.panel]
                pp, n = within_p(sid, lay, i, None, g, mv_s(t_), {"kind": "mv", "test_id": t_}, names[i],
                                 reg_want=float(AM_T.loc[t_, col]), reg={"csv": P_AM, "where": {"test_id": t_}, "col": col},
                                 kind="vs0", what="vs own Baseline (0)")
                if n:
                    x = i - G.OFF if g == "Active" else i + G.OFF
                    placed.setdefault(lay.panel, []).append((x - 0.1, x + 0.1, mark_group(ax, lay, i, g, pp)))

    def reg_of(i, pn):
        col = {"both": "signflip_p", "prev": "p_prev", "new": "p_new"}[pn]
        return float(AM_T.loc[tid[ph[i]], col]), {"csv": P_AM, "where": {"test_id": tid[ph[i]]}, "col": col}

    mk = ap_marks(sid, axs, lays, vals, range(4), lambda i: {"kind": "mv", "test_id": tid[ph[i]]}, reg_of, names)
    for (pn, i), (ax, lay, p) in mk.items():
        stars_c(ax, lay, i, p, floor_y=stack_floor(ax, placed.get(pn, []), i - G.OFF, i + G.OFF))
    wa, wp = AM_T.loc["PU_within_Active_Withdrawal"], AM_T.loc["PU_within_Passive_Withdrawal"]
    assert wa.k_pos == wa.n_mice and wp.k_pos == wp.n_mice and wa.signrank_p < 0.05 and wp.signrank_p < 0.05
    both, new = lays[2], lays[1]
    lab_arrows(axs[2], f"above own Baseline in Withdrawal:\nActive {kofn(wa.k_pos, wa.n_mice)}, Passive group\n"
                       f"{kofn(wp.k_pos, wp.n_mice)} mice", (1.75, -45),
               [G.tip(axs[2], both, 2, "below:Active"), G.tip(axs[2], both, 2, "below:Passive")],
               starts=[(1.75, -45), (2.25, -45)])
    ra, rp = AM_T.loc["PU_within_Active_Re-exposure"], AM_T.loc["PU_within_Passive_Re-exposure"]
    assert ra.het_p < 0.05 and rp.het_p < 0.05 and ra.mean_d_new < ra.mean_d_prev and rp.mean_d_new < rp.mean_d_prev
    lab_arrows(axs[1], "smaller rise at Re-exposure\nthan in the previous cohort", (2.05, -45),
               [G.tip(axs[1], new, 3, "below:Active"), G.tip(axs[1], new, 3, "below:Passive")],
               starts=[(2.72, -45), (3.15, -45)])
    key_fit(fig, G.sig_key(fig, "colour: each group vs its own Baseline, Wilcoxon; black: Active vs Passive group, "
                                "yoke-pair sign-flip"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B3_session_pupil.png")
    s11e, s11k = star11()
    mk_en, mk_kr = marks_note(sid, "Cohort panels = these exact tests inside one cohort (tests.csv p_prev / p_new).",
                              "코호트 칸 = 이 정확 검정을 한 코호트 안에서 (tests.csv p_prev / p_new).")
    wl_en = "; ".join(f"{p}: Active {wit_en('AM', f'PU_within_Active_{p}', '%')}, Passive group"
                      f"{'' if p == 'Yoked' else ' (own PR)'} {wit_en('AM', f'PU_within_Passive_{p}', '%')}" for p in ph)
    wl_kr = "; ".join(f"{p}: Active {wit_kr('AM', f'PU_within_Active_{p}', '%')}, Passive 그룹"
                      f"{'' if p == 'Yoked' else ' (own PR)'} {wit_kr('AM', f'PU_within_Passive_{p}', '%')}" for p in ph)
    notes_en = [
        "[This slide] Session pupil in the first 780 s as % change against each mouse's own days 3-5 mean (0 = own Baseline; "
        "Baseline itself is 0 by definition and is not tested). 20 pupil mice: the 2 whole-eye mice (9669 black = Active, "
        "9670 black = Passive group) are left out, so 8 families (7 from day 14); noisy sessions kept.",
        RULES_EN,
        f"[Within group, vs own Baseline] {wl_en}.",
        "[Both cohorts] Every within-group change is a rise in both cohorts; at Re-exposure the rise is smaller "
        "in the new cohort (heterogeneity p < 0.05 in both groups, values above).",
        f"[One cohort, family-paired, % points] " + " ".join(f"{p}: {fam_en('AM', tid[p], '% points')}." for p in ph)
        + " -> no detectable family difference in any phase.",
        s11e,
        mk_en,
        "[Sources] COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (PU_fam_*, PU_within_*); "
        "these values are rebuilt in ONE_COHORT_EXTRA_20261209/pupil_events (validation.csv).",
    ]
    notes_kr = [
        "[이 슬라이드] 처음 780 s 세션 동공, 자기 3-5일 평균 대비 % 변화 (0 = 자기 Baseline; Baseline 은 정의상 0 이라 검정 안 함). "
        "동공 쥐 20마리: whole-eye 2마리 (9669 black = Active, 9670 black = Passive 그룹) 뺌 -> family 8개 (14일부터 7개); "
        "noisy 세션 넣음.",
        RULES_KR,
        f"[그룹 안, 자기 Baseline 대비] {wl_kr}.",
        "[두 코호트] 두 코호트 모두 그룹 안 변화가 증가; Re-exposure 에서는 새 코호트의 증가가 더 작음 (두 그룹 모두 이질성 "
        "p < 0.05, 위 값).",
        f"[한 코호트, family 짝, % 점] " + " ".join(f"{p}: {fam_kr('AM', tid[p], '% 점')}." for p in ph)
        + " -> 어느 phase 에서도 family 차이 안 보임.",
        s11k,
        mk_kr,
        "[출처] COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (PU_fam_*, PU_within_*); 이 값을 "
        "ONE_COHORT_EXTRA_20261209/pupil_events 가 다시 만듦 (validation.csv).",
    ]
    W_ = lambda t, c: K(P_AM, {"test_id": t}, WITC["AM"][c])  # noqa: E731
    expr = " and ".join(f"N['{W_(f'PU_within_{g}_{p}', 'p')}'] < 0.05 and N['{W_(f'PU_within_{g}_{p}', 'eff')}'] > 0 and "
                        f"N['{W_(f'PU_within_{g}_{p}', 'ep')}'] > 0 and N['{W_(f'PU_within_{g}_{p}', 'en')}'] > 0"
                        for g in ("Active", "Passive") for p in ph)
    cl = [claim("both groups above own Baseline in every phase from day 6, a rise in both cohorts", expr),
          claim("Re-exposure rise smaller in the new cohort (both groups)",
                f"N['{W_('PU_within_Active_Re-exposure', 'het')}'] < 0.05 and N['{W_('PU_within_Passive_Re-exposure', 'het')}'] < 0.05 "
                f"and N['{W_('PU_within_Active_Re-exposure', 'en')}'] < N['{W_('PU_within_Active_Re-exposure', 'ep')}'] and "
                f"N['{W_('PU_within_Passive_Re-exposure', 'en')}'] < N['{W_('PU_within_Passive_Re-exposure', 'ep')}']"),
          claim("no detectable family gap", " and ".join(f"N['{KF('AM', tid[p], 'p')}'] >= 0.05" for p in ph))]
    slide("B3", "session pupil", f,
          "Session pupil: both groups stayed above their own Baseline from day 6 on, also in Withdrawal",
          "No detectable difference within yoke pairs; the Re-exposure rise was smaller in the new cohort.",
          "세션 동공: 6일부터 두 그룹 모두 자기 Baseline 보다 컸고, Withdrawal 에서도 그랬다",
          "yoke pair 안에서는 차이 안 보임; Re-exposure 의 증가는 새 코호트에서 더 작았다.",
          notes_en, notes_kr, cl, [P_AM, P_AMV])


# =============================================================================================== B4 event-locked pupil
def b4_lick_model():
    """B4, the user's choice 'Lick-adjusted first' (2026-12-11): the reward-locked pupil with lick regressors in the GLM,
    per cohort, from the two packages that fitted it (read only): previous cohort = PREV_new_methods\\E7_pupil_glm
    (E7_per_mouse_phase.csv, first 780 s, version 'all usable sessions'), new cohort = BEHAV_items\\NEW5 (Baseline days 3-5
    build; NEW5_mouse_phase_versions.csv, version 'A all usable sessions', the E7 design on the 3 + 3 pupil mice, first
    910 s). Tests = the packages' exact Mann-Whitney (mouse = unit); this file re-computes each registered p from the
    per-mouse values (asserted) and adds the one the E7 README quotes without a table row: Equal Access with the
    pre-drop level removed (lick-adjusted peak minus lick-adjusted pre-drop level; README '... p 0.95'). Writes
    tables_B\\b4_lick_model_tests.csv (check_B.py re-computes every row)."""
    E7 = csv(P_E7M)
    E7 = E7[E7.version == "all usable sessions"]
    E7S = csv(P_E7S)
    E7S = E7S[E7S.version == "all usable sessions"]
    N5 = csv(P_N5M)
    N5 = N5[N5.version == "A all usable sessions"]
    N5G = csv(P_N5G)
    N5G = N5G[(N5G.version == "A all usable sessions") & (N5G.cohort == "new")]
    rows = []

    def one(src, phase, measure, a, p, reg=None):
        r = dict(source=src, phase=phase, measure=measure, n_A=len(a), n_P=len(p), median_A=float(np.median(a)),
                 median_P=float(np.median(p)), p_mwu=mwu_exact(a, p))
        if reg is not None:
            assert abs(r["p_mwu"] - reg) < 1e-9, (src, phase, measure, r["p_mwu"], reg)
        rows.append(r)
        return r

    for ph in ("Equal Access", "Re-exposure", "Withdrawal"):        # fix 1: + Withdrawal (notes; E7 found a gap there)
        x = E7[E7.phase == ph]
        for meas in ("reward_peak_no_lick_model", "reward_peak_lick_adjusted", "reward_pre_lick_adjusted"):
            reg = E7S[(E7S.measure == meas) & (E7S.phase == ph)]
            assert len(reg) == 1, (meas, ph)
            one("E7", ph, meas, x[x.group == "Active"][meas].to_numpy(float), x[x.group == "Passive"][meas].to_numpy(float),
                float(reg.p_MW_exact.iloc[0]))
        d = x.reward_peak_lick_adjusted - x.reward_pre_lick_adjusted
        one("E7", ph, "peak_minus_pre_lick_adjusted", d[x.group == "Active"].to_numpy(float),
            d[x.group == "Passive"].to_numpy(float))
        y = N5[N5.part == ph]
        for meas in ("reward_peak_no_lick", "glm_lick_adjusted"):
            reg = N5G[(N5G.measure == meas) & (N5G.part == ph)]
            assert len(reg) == 1, (meas, ph)
            one("NEW5", ph, meas, y[y.group == "Active"][meas].to_numpy(float), y[y.group == "Passive"][meas].to_numpy(float),
                float(reg.p_mwu.iloc[0]))
    T = pd.DataFrame(rows)
    ea = T[(T.source == "E7") & (T.phase == "Equal Access") & (T.measure == "peak_minus_pre_lick_adjusted")].iloc[0]
    assert FMT["p"](ea.p_mwu) == "0.95", ea.p_mwu                     # the E7 README's 'removed: p 0.95'
    T.to_csv(TABS / "b4_lick_model_tests.csv", index=False)
    _CACHE.pop(P_B4L, None)
    return T


def b4():
    """B4 reward-locked pupil per drop, THE RULE, lick-adjusted first (user 12-11): the label boxes lead with the GLM that
    has lick regressors (E7 previous, NEW5 new); the drawn values are PU06 (both cohorts, per-mouse lick count beta),
    next to it, with their yoke-pair marks"""
    PV = csv(P_PEV)

    def pv(measure, phase):
        v = PV[(PV.measure == measure) & (PV.phase == phase)][["mouse_key", "group", "value"]]
        return v

    sid = "B4"
    LM = b4_lick_model().set_index(["source", "phase", "measure"])
    cats = ["Base-\nline\nd3-5", "Yoked\nd6-10", "Equal\nAccess\nd11-13", "With-\ndrawal\nd14-16", "Re-ex-\nposure\nd17-18"]
    names = ["Baseline d3-5", "Yoked d6-10", "Equal Access d11-13", "Withdrawal d14-16", "Re-exposure d17-18"]
    units = ["Baseline", "Yoked", "Equal Access", "day 14", "day 17"]
    vals = [pv("b_adj", p).set_index("mouse_key").value.astype(float) for p in PH5]
    assert all(v.between(-4, 6.4).all() for v in vals)
    fig, axs = G.figure("reward-locked pupil (PU06),\n% points", ylim=(-11.2, 8.9), ybounds=(-4, 6),
                        yticks=range(-4, 7, 2))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 2.5)
        G.band(ax, 3.5, 4.5)
        zero_line(ax)
        lays.append(G.draw(ax, pn, cats, vals, units))
        G.mean_line_gaps(ax, lays[-1])
        G.replay_band(ax, 1, y=-4.0)
    G.titles(axs, lays)
    for lay in lays:
        for i, p in enumerate(PH5):
            rule_pairs(lay, i, pv("b_adj", p), "PE", f"b_adj_fam_{p}")
    PT = csv(P_PE).set_index("test_id")

    def reg_of(i, pn):
        if pn != "both":
            return None
        t_ = f"b_adj_fam_{PH5[i]}"
        return float(PT.loc[t_, "signflip_p"]), {"csv": P_PE, "where": {"test_id": t_}, "col": "signflip_p"}

    mk = ap_marks(sid, axs, lays, vals, range(5), lambda i: {"kind": "pev", "measure": "b_adj", "phase": PH5[i]}, reg_of,
                  names)
    for (pn, i), (ax, lay, p) in mk.items():
        stars_c(ax, lay, i, p)
    # the lead: the lick-regressor GLM per cohort (exact Mann-Whitney; marks in the label text, rows of marks_B.csv)
    e7e = LM.loc[("E7", "Equal Access", "peak_minus_pre_lick_adjusted")]
    e7r = LM.loc[("E7", "Re-exposure", "reward_peak_lick_adjusted")]
    n5e, n5r = LM.loc[("NEW5", "Equal Access", "glm_lick_adjusted")], LM.loc[("NEW5", "Re-exposure", "glm_lick_adjusted")]
    lead = {}
    for pn, col, row, src, reg in (
            ("prev", 2, e7e, {"kind": "e7", "measure": "peak_minus_pre_lick_adjusted", "phase": "Equal Access"}, None),
            ("prev", 4, e7r, {"kind": "e7", "measure": "reward_peak_lick_adjusted", "phase": "Re-exposure"},
             {"csv": P_E7S, "where": {"measure": "reward_peak_lick_adjusted", "phase": "Re-exposure",
                                      "version": "all usable sessions"}, "col": "p_MW_exact"}),
            ("new", 2, n5e, {"kind": "new5", "measure": "glm_lick_adjusted", "part": "Equal Access"},
             {"csv": P_N5G, "where": {"measure": "glm_lick_adjusted", "part": "Equal Access", "cohort": "new",
                                      "version": "A all usable sessions"}, "col": "p_mwu"}),
            ("new", 4, n5r, {"kind": "new5", "measure": "glm_lick_adjusted", "part": "Re-exposure"},
             {"csv": P_N5G, "where": {"measure": "glm_lick_adjusted", "part": "Re-exposure", "cohort": "new",
                                      "version": "A all usable sessions"}, "col": "p_mwu"})):
        lead[(pn, col)] = add_mark(sid, pn, f"glm{col}", names[col], "mwu", "exact Mann-Whitney", float(row.p_mwu), src,
                                   n=f"{int(row.n_A)} v {int(row.n_P)}", reg=reg, drawn="label",
                                   what="GLM with lick regressors (label)")
    assert all(v == "ns" for v in lead.values())
    both, new, prev = lays[2], lays[1], lays[0]
    lab_arrows(axs[0], f"E7 GLM with lick regressors:\nEqual Access: a pre-drop\noffset (removed: "
                       f"{lead[('prev', 2)]});\nRe-exposure: gone ({lead[('prev', 4)]})", (2.5, -7.4),
               [G.tip(axs[0], prev, 2, frm="below"), G.tip(axs[0], prev, 4, frm="below")])
    lab_arrows(axs[1], f"lick regressors in the GLM\n(NEW5, {int(n5e.n_A)} v {int(n5e.n_P)} mice): Equal\n"
                       f"Access {lead[('new', 2)]}, Re-exposure {lead[('new', 4)]}", (2.75, -7.0),
               [G.tip(axs[1], new, 2, frm="below"), G.tip(axs[1], new, 4, frm="below")])
    ea, re_ = PT.loc["b_adj_fam_Equal Access"], PT.loc["b_adj_fam_Re-exposure"]
    assert ea.effect < 0 and re_.effect < 0
    lab_arrows(axs[2], f"PU06, lick count β per\nmouse: Active smaller,\nEqual Access "
                       f"{kofn(ea.k_neg, ea.n_families)},\nRe-exposure {kofn(re_.k_neg, re_.n_families)} yoke pairs",
               (2.45, -7.4), [G.tip(axs[2], both, 2, frm="below"), G.tip(axs[2], both, 4, frm="below")])
    key_fit(fig, G.sig_key(fig, "brackets: PU06, Active vs Passive group, yoke-pair sign-flip; labels: GLM, Mann-Whitney"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B4_event_pupil.png")
    LMr = lambda ph, meas, c, fmt, src="E7": R.c(P_B4L, {"source": src, "phase": ph, "measure": meas}, c, fmt)  # noqa: E731
    E7r = lambda ph, meas, c, fmt: R.c(P_E7S, {"measure": meas, "phase": ph, "version": "all usable sessions"}, c,  # noqa: E731
                                       fmt)
    N5r = lambda ph, meas, c, fmt: R.c(P_N5G, {"measure": meas, "part": ph, "cohort": "new",  # noqa: E731
                                               "version": "A all usable sessions"}, c, fmt)
    EA_, RE_, KA, KP, KR_, KM = ("Equal Access", "Re-exposure", "reward_peak_lick_adjusted", "reward_pre_lick_adjusted",
                                 "reward_peak_no_lick_model", "peak_minus_pre_lick_adjusted")
    lick_en = (
        f"[Lick model first] (the user's choice for this slide) The pupil GLM with lick regressors (E7 design: a reward "
        f"kernel fitted together with a lick kernel, % of the session median; mouse = unit, exact Mann-Whitney). Previous "
        f"cohort (PREV_new_methods/E7_pupil_glm, first 780 s): Equal Access lick-adjusted peak median Active "
        f"{E7r(EA_, KA, 'median_A', 'm')} vs Passive group (own PR) {E7r(EA_, KA, 'median_P', 'm')} % (p "
        f"{E7r(EA_, KA, 'p_MW_exact', 'p')}) = a pre-drop offset (lick-adjusted pre-drop level {E7r(EA_, KP, 'median_A', 'm')} "
        f"vs {E7r(EA_, KP, 'median_P', 'm')}, p {E7r(EA_, KP, 'p_MW_exact', 'p')}); with that level removed "
        f"{LMr(EA_, KM, 'median_A', 'm')} vs {LMr(EA_, KM, 'median_P', 'm')}, p {LMr(EA_, KM, 'p_mwu', 'p')} -> no detectable "
        f"difference. Re-exposure: reward-only kernel {E7r(RE_, KR_, 'median_A', 'm')} vs {E7r(RE_, KR_, 'median_P', 'm')} "
        f"(p {E7r(RE_, KR_, 'p_MW_exact', 'p')}); with licks in the model {E7r(RE_, KA, 'median_A', 'm')} vs "
        f"{E7r(RE_, KA, 'median_P', 'm')}, p {E7r(RE_, KA, 'p_MW_exact', 'p')} -> the gap goes away with licks in the model. "
        f"Withdrawal (natural reward; not on the figure's labels): with licks in the model the previous Active response is "
        f"smaller ({E7r('Withdrawal', KA, 'median_A', 'm')} vs {E7r('Withdrawal', KA, 'median_P', 'm')} %, p "
        f"{E7r('Withdrawal', KA, 'p_MW_exact', 'p')}, uncorrected), not a pre-drop offset (pre-drop level p "
        f"{E7r('Withdrawal', KP, 'p_MW_exact', 'p')}; with that level removed p {LMr('Withdrawal', KM, 'p_mwu', 'p')}); "
        f"new cohort (NEW5) p {N5r('Withdrawal', 'glm_lick_adjusted', 'p_mwu', 'p')}. "
        f"New cohort (BEHAV_items/NEW5, the E7 design on the {LMr(EA_, 'glm_lick_adjusted', 'n_A', 'i', 'NEW5')} + "
        f"{LMr(EA_, 'glm_lick_adjusted', 'n_P', 'i', 'NEW5')} pupil mice, first 910 s): Equal Access "
        f"{N5r(EA_, 'glm_lick_adjusted', 'median_A', 'm')} vs {N5r(EA_, 'glm_lick_adjusted', 'median_P', 'm')} % (p "
        f"{N5r(EA_, 'glm_lick_adjusted', 'p_mwu', 'p')}), Re-exposure {N5r(RE_, 'glm_lick_adjusted', 'median_A', 'm')} vs "
        f"{N5r(RE_, 'glm_lick_adjusted', 'median_P', 'm')} (p {N5r(RE_, 'glm_lick_adjusted', 'p_mwu', 'p')}) -> no detectable "
        f"difference (3 v 3 cannot reach p < 0.05). The figure draws PU06 next to it (both cohorts; a per-mouse lick count "
        f"beta, not a lick kernel): Equal Access d {F('PE', 'b_adj_fam_Equal Access', 'eff', 'e')} % points, sign-flip p "
        f"{F('PE', 'b_adj_fam_Equal Access', 'p', 'p')} (below). Agency, drop rate and licking movement stay mixed.")
    lick_kr = (
        f"[lick 모델 먼저] (이 슬라이드에 대한 사용자 선택) lick 회귀 변수를 넣은 동공 GLM (E7 설계: 보상 kernel 과 lick kernel 을 "
        f"함께 맞춤, 세션 중앙값 대비 %; 쥐 = 단위, 정확 Mann-Whitney). 이전 코호트 (PREV_new_methods/E7_pupil_glm, 처음 780 s): "
        f"Equal Access lick 보정 peak 중앙값 Active {E7r(EA_, KA, 'median_A', 'm')} vs Passive 그룹 (own PR) "
        f"{E7r(EA_, KA, 'median_P', 'm')} % (p {E7r(EA_, KA, 'p_MW_exact', 'p')}) = drop 전 offset (lick 보정 drop 전 수준 "
        f"{E7r(EA_, KP, 'median_A', 'm')} vs {E7r(EA_, KP, 'median_P', 'm')}, p {E7r(EA_, KP, 'p_MW_exact', 'p')}); 그 수준을 "
        f"빼면 {LMr(EA_, KM, 'median_A', 'm')} vs {LMr(EA_, KM, 'median_P', 'm')}, p {LMr(EA_, KM, 'p_mwu', 'p')} -> 차이 안 "
        f"보임. Re-exposure: 보상만 kernel {E7r(RE_, KR_, 'median_A', 'm')} vs {E7r(RE_, KR_, 'median_P', 'm')} (p "
        f"{E7r(RE_, KR_, 'p_MW_exact', 'p')}); lick 을 모델에 넣으면 {E7r(RE_, KA, 'median_A', 'm')} vs "
        f"{E7r(RE_, KA, 'median_P', 'm')}, p {E7r(RE_, KA, 'p_MW_exact', 'p')} -> lick 을 넣으면 차이가 사라짐. Withdrawal "
        f"(natural reward; 그림 라벨에는 없음): lick 을 모델에 넣으면 이전 Active 반응이 작음 ({E7r('Withdrawal', KA, 'median_A', 'm')} "
        f"vs {E7r('Withdrawal', KA, 'median_P', 'm')} %, p {E7r('Withdrawal', KA, 'p_MW_exact', 'p')}, 보정 없음), drop 전 offset "
        f"아님 (drop 전 수준 p {E7r('Withdrawal', KP, 'p_MW_exact', 'p')}; 그 수준을 빼도 p {LMr('Withdrawal', KM, 'p_mwu', 'p')}); "
        f"새 코호트 (NEW5) p {N5r('Withdrawal', 'glm_lick_adjusted', 'p_mwu', 'p')}. 새 코호트 "
        f"(BEHAV_items/NEW5, E7 설계를 동공 쥐 {LMr(EA_, 'glm_lick_adjusted', 'n_A', 'i', 'NEW5')} + "
        f"{LMr(EA_, 'glm_lick_adjusted', 'n_P', 'i', 'NEW5')} 마리에, 처음 910 s): Equal Access "
        f"{N5r(EA_, 'glm_lick_adjusted', 'median_A', 'm')} vs {N5r(EA_, 'glm_lick_adjusted', 'median_P', 'm')} % (p "
        f"{N5r(EA_, 'glm_lick_adjusted', 'p_mwu', 'p')}), Re-exposure {N5r(RE_, 'glm_lick_adjusted', 'median_A', 'm')} vs "
        f"{N5r(RE_, 'glm_lick_adjusted', 'median_P', 'm')} (p {N5r(RE_, 'glm_lick_adjusted', 'p_mwu', 'p')}) -> 차이 안 보임 "
        f"(3 대 3 은 p < 0.05 에 닿을 수 없음). 그림은 그 옆에 PU06 을 그림 (두 코호트; 쥐마다 lick 수 beta, lick kernel 아님): "
        f"Equal Access d {F('PE', 'b_adj_fam_Equal Access', 'eff', 'e')} % 점, sign-flip p "
        f"{F('PE', 'b_adj_fam_Equal Access', 'p', 'p')} (아래). 주체성 · drop 빈도 · 핥는 움직임은 여전히 섞여 있음.")
    mk_en, mk_kr = marks_note(sid, "The lick-model marks are written in the label boxes (exact Mann-Whitney, the packages' "
                                   "tests; tables_B/b4_lick_model_tests.csv); the PU06 cohort panels = this yoke-pair "
                                   "sign-flip inside one cohort (2 new yoke pairs with pupil on both sides: no new-cohort "
                                   "mark can be below 0.05).",
                              "lick 모델 표시는 라벨 상자 안에 씀 (정확 Mann-Whitney, 패키지의 검정; "
                              "tables_B/b4_lick_model_tests.csv); PU06 코호트 칸 = 이 yoke pair sign-flip 을 한 코호트 "
                              "안에서 (새 코호트는 두 쪽 모두 동공이 있는 yoke pair 가 2개라 0.05 아래 표시가 나올 수 없음).")
    ph_ = PH5
    sp = {}
    for ph2 in ("Equal Access", "Re-exposure"):
        for g in (4, 8):
            w = {"variant": "checker", "kind": "family_paired", "phase": ph2, "min_gap_s": g}
            sp[(ph2, g)] = (R.c(P_PESP, w, "effect", "e"), R.c(P_PESP, w, "k_pos", "i"), R.c(P_PESP, w, "n_families", "i"),
                            R.c(P_PESP, w, "signflip_p", "p"))
    # fix round 4 (12-10, truth nit): RULES_v2 S1 reports BOTH versions - main = the independent checker's definition
    # (variant 'checker', above), the other = the first run that also left out each session's first drop
    # ('first_drop_out'); the conclusion uses the S1 interpretation rule's own words (same direction = 'the overlap
    # explanation is not supported')
    sp2 = {}
    for ph2 in ("Equal Access", "Re-exposure"):
        for g in (4, 8):
            w = {"variant": "first_drop_out", "kind": "family_paired", "phase": ph2, "min_gap_s": g}
            sp2[(ph2, g)] = (R.c(P_PESP, w, "effect", "e"), R.c(P_PESP, w, "k_pos", "i"), R.c(P_PESP, w, "n_families", "i"),
                             R.c(P_PESP, w, "signflip_p", "p"))
    gapA = R.c(P_PESP, {"row": "gap_median_Active"}, "gap_median_pooled_s", "m")
    gapP = R.c(P_PESP, {"row": "gap_median_Passive"}, "gap_median_pooled_s", "m")
    S11P = lambda ph, c, fmt: R.c(P_PE, {"test_id": f"b_adj_fam_{ph}"}, c, fmt)  # noqa: E731  (fix round 2: family d)
    # deck v3 (12-11, audit H16): XA5, the day-14 first natural-reward drop, both cohorts pooled, lick-adjusted
    X5 = lambda c, fm: R.c(P_XA5, {"version": "all usable sessions", "cohort": "pooled",  # noqa: E731
                                   "contrast": "W1 - M0 (14 - 13)", "measure": "lick_adjusted"}, c, fm)
    notes_en = [
        "[This slide] The label boxes lead with the lick GLM (E7 previous, NEW5 new; [Lick model first] below). PU06 = the "
        "0-2 s readout of the drop-locked pupil change with a per-mouse lick-count adjustment; the drop-locked pupil trace "
        "of the next two slides is this event-locked signal without the lick adjustment. The points = "
        "the reward-locked pupil (PU06) without the lick GLM: pupil change 0-2 s after each drop minus -2 to 0 s, % of own "
        "days 3-5, with a per-mouse lick-count adjustment; one value per mouse and phase (drops in the first 780 s; days 6-10 Passive group = delivered "
        "drops, no lick adjustment). Re-engagement (first lick after a >= 30-s pause) and bout onset (first lick, inter-lick "
        "gap >= 1 s), 0-5 s minus -2 to 0 s, are in these notes only (not drawn; no detectable family gap, below). 20 pupil "
        "mice (whole-eye mice out), 7-8 families per phase (5-8 for re-engagement). Shaded = Equal Access and Re-exposure "
        "(both groups self-administer morphine).",
        lick_en,
        RULES_EN,
        f"[One cohort, family-paired, drop 0-2 s, % points] " + " ".join(
            f"{p}: {fam_en('PE', f'b_adj_fam_{p}', '% points')}." for p in ph_),
        "[Both cohorts] Equal Access and Re-exposure: the mean family d is negative in both cohorts (the new cohort has only "
        "2 pupil families; values above). The difference builds on both sides: within group against own Baseline neither "
        f"change is detectable alone (Active Equal Access {wit_en('PE', 'b_adj_within_Active_Equal Access', '% points')}; "
        f"Passive group (own PR) Equal Access {wit_en('PE', 'b_adj_within_Passive_Equal Access', '% points')}).",
        f"[Window] Over 0-5 s after the drop (c_drop) the family test shows no detectable difference (Equal Access "
        f"{fam_en('PE', 'c_drop_fam_Equal Access', '% points')}; Re-exposure {fam_en('PE', 'c_drop_fam_Re-exposure', '% points')}) "
        f"- the gap is in the first 2 s.",
        f"[Drop spacing; post-seal sensitivity, main = the independent checker's definition (RULES_v2 S1)] median gap to "
        f"the previous drop Active {gapA} s vs Passive group (own PR) {gapP} s; keeping drops >= 4 s from the previous one "
        f"(a session's first drop kept): Equal Access d {sp[('Equal Access', 4)][0]} "
        f"({sp[('Equal Access', 4)][1]} of {sp[('Equal Access', 4)][2]} families A > P, p {sp[('Equal Access', 4)][3]}), "
        f"Re-exposure {sp[('Re-exposure', 4)][0]} ({sp[('Re-exposure', 4)][1]} of {sp[('Re-exposure', 4)][2]}, p "
        f"{sp[('Re-exposure', 4)][3]}); >= 8 s: {sp[('Equal Access', 8)][0]} (p {sp[('Equal Access', 8)][3]}), "
        f"{sp[('Re-exposure', 8)][0]} (p {sp[('Re-exposure', 8)][3]}). The other version in RULES_v2 S1 (each session's "
        f"first drop also left out): >= 4 s Equal Access {sp2[('Equal Access', 4)][0]} (p {sp2[('Equal Access', 4)][3]}), "
        f"Re-exposure {sp2[('Re-exposure', 4)][0]} (p {sp2[('Re-exposure', 4)][3]}); >= 8 s Equal Access "
        f"{sp2[('Equal Access', 8)][0]} (p {sp2[('Equal Access', 8)][3]}), Re-exposure {sp2[('Re-exposure', 8)][0]} "
        f"({sp2[('Re-exposure', 8)][1]} of {sp2[('Re-exposure', 8)][2]} families A > P, p {sp2[('Re-exposure', 8)][3]}). "
        f"All eight d are below 0 -> the explanation 'overlap with the previous drop' is not supported.",
        f"[Re-engagement / bout onset, family-paired] Re-engagement Equal Access {fam_en('PE', 'c_reeng_fam_Equal Access', '% points')}; "
        f"Re-exposure {fam_en('PE', 'c_reeng_fam_Re-exposure', '% points')}. Bout onset Equal Access "
        f"{fam_en('PE', 'c_bout_fam_Equal Access', '% points')}; Re-exposure {fam_en('PE', 'c_bout_fam_Re-exposure', '% points')} "
        f"-> no detectable family difference.",
        f"[Day 14, first natural-reward drop (XA5, lick-adjusted)] the reward-locked pupil change from day 13 to day 14 "
        f"rose in both groups (both cohorts: Active {X5('Active_n_up', 'i')} of {X5('Active_n', 'i')} mice up, Wilcoxon p "
        f"{X5('Active_p_signrank', 'p')}; Passive group (own PR) {X5('Passive_n_up', 'i')} of {X5('Passive_n', 'i')}, p "
        f"{X5('Passive_p_signrank', 'p')}); Active vs Passive group exact Mann-Whitney p {X5('p_mwu_A_vs_P', 'p')} -> no "
        f"detectable group difference: 'the Active mice notice the switch first' is not supported.",
        f"[Star-11 intake] Equal Access earned drops median Active {R.c(P_PE, {'test_id': 'b_adj_fam_Equal Access'}, 'star11_median_A', 'm')} "
        f"vs Passive group (own PR) {R.c(P_PE, {'test_id': 'b_adj_fam_Equal Access'}, 'star11_median_P', 'm')}, family d "
        f"{S11P('Equal Access', 'star11_fam_d', 'e')} ({S11P('Equal Access', 'star11_k_pos', 'i')} of "
        f"{S11P('Equal Access', 'star11_n_fam', 'i')} pupil families, sign-flip p {S11P('Equal Access', 'star11_fam_p', 'p')}); "
        f"Re-exposure {R.c(P_PE, {'test_id': 'b_adj_fam_Re-exposure'}, 'star11_median_A', 'm')} vs "
        f"{R.c(P_PE, {'test_id': 'b_adj_fam_Re-exposure'}, 'star11_median_P', 'm')}, family d "
        f"{S11P('Re-exposure', 'star11_fam_d', 'e')} ({S11P('Re-exposure', 'star11_k_pos', 'i')} of "
        f"{S11P('Re-exposure', 'star11_n_fam', 'i')}, p {S11P('Re-exposure', 'star11_fam_p', 'p')}). Family pairing does not "
        f"remove this intake difference. This design cannot say why: agency, drop rate and licking movement are mixed.",
        mk_en,
        "[Sources] COMBINED/ONE_COHORT_EXTRA_20261209/pupil_events/tests.csv, mouse_phase_values.csv, spacing_sensitivity.csv "
        "(RULES.md sealed + RULES_v2.md post-seal S1).",
    ]
    notes_kr = [
        "[이 슬라이드] 라벨 상자가 lick GLM 결과를 먼저 말함 (E7 이전, NEW5 새; 아래 [lick 모델 먼저]). PU06 = drop 에 맞춘 동공 "
        "변화의 0-2 s 값에 쥐마다 lick 수 보정을 한 것; 다음 두 슬라이드의 drop 에 맞춘 동공 trace 는 lick 보정 없는 이 사건 고정 "
        "신호. 점 = lick GLM 없는 보상 동공 "
        "(PU06): drop 마다 0-2 s 변화 − -2~0 s, 자기 3-5일 평균 대비 %, 쥐마다 lick 수 보정; "
        "쥐 x phase 값 하나 (처음 780 s 방울; 6-10일 Passive 그룹 = 받은 방울, lick 보정 없음). re-engagement (30 s 이상 pause "
        "뒤 첫 lick) 과 bout onset (첫 lick, 간격 1 s 이상), 0-5 s − -2~0 s 는 이 notes 에만 있음 (그림에 없음; family 차이 안 보임, "
        "아래). 동공 쥐 20마리 (whole-eye 뺌), phase 마다 family 7-8개 (re-engagement 5-8개). 칠한 칸 = Equal Access 와 Re-exposure "
        "(두 그룹 모두 모르핀 자가 투여).",
        lick_kr,
        RULES_KR,
        f"[한 코호트, family 짝, 방울 0-2 s, % 점] " + " ".join(
            f"{p}: {fam_kr('PE', f'b_adj_fam_{p}', '% 점')}." for p in ph_),
        "[두 코호트] Equal Access 와 Re-exposure: family 평균 d 가 두 코호트 모두 음수 (새 코호트 동공 family 는 2개; 위 값). 차이는 "
        f"양쪽에서 조금씩 생김: 자기 Baseline 대비 그룹 안 변화는 각각 차이 안 보임 (Active Equal Access "
        f"{wit_kr('PE', 'b_adj_within_Active_Equal Access', '% 점')}; Passive 그룹 (own PR) Equal Access "
        f"{wit_kr('PE', 'b_adj_within_Passive_Equal Access', '% 점')}).",
        f"[창] 방울 뒤 0-5 s (c_drop) 로는 family 검정 차이 안 보임 (Equal Access {fam_kr('PE', 'c_drop_fam_Equal Access', '% 점')}; "
        f"Re-exposure {fam_kr('PE', 'c_drop_fam_Re-exposure', '% 점')}) - 차이는 처음 2 s 에 있음.",
        f"[방울 간격; 봉인 뒤 민감도, 주 판 = 독립 점검자의 정의 (RULES_v2 S1)] 앞 방울과의 간격 중앙값 Active {gapA} s vs Passive "
        f"그룹 (own PR) {gapP} s; 앞 방울과 4 s 이상 떨어진 방울만 (세션 첫 방울은 남김): Equal Access d {sp[('Equal Access', 4)][0]} "
        f"(family {sp[('Equal Access', 4)][2]}개 중 {sp[('Equal Access', 4)][1]}개 A > P, p {sp[('Equal Access', 4)][3]}), "
        f"Re-exposure {sp[('Re-exposure', 4)][0]} ({sp[('Re-exposure', 4)][2]}개 중 {sp[('Re-exposure', 4)][1]}개, p "
        f"{sp[('Re-exposure', 4)][3]}); 8 s 이상: {sp[('Equal Access', 8)][0]} (p {sp[('Equal Access', 8)][3]}), "
        f"{sp[('Re-exposure', 8)][0]} (p {sp[('Re-exposure', 8)][3]}). RULES_v2 S1 의 다른 판 (세션 첫 방울도 뺌): 4 s 이상 "
        f"Equal Access {sp2[('Equal Access', 4)][0]} (p {sp2[('Equal Access', 4)][3]}), Re-exposure {sp2[('Re-exposure', 4)][0]} "
        f"(p {sp2[('Re-exposure', 4)][3]}); 8 s 이상 Equal Access {sp2[('Equal Access', 8)][0]} (p {sp2[('Equal Access', 8)][3]}), "
        f"Re-exposure {sp2[('Re-exposure', 8)][0]} (family {sp2[('Re-exposure', 8)][2]}개 중 {sp2[('Re-exposure', 8)][1]}개 A > P, "
        f"p {sp2[('Re-exposure', 8)][3]}). d 여덟 개가 모두 0 아래 -> '앞 방울 반응이 섞여서 생긴 차이' 라는 설명은 지지되지 않음.",
        f"[re-engagement / bout onset, yoke pair] re-engagement Equal Access {fam_kr('PE', 'c_reeng_fam_Equal Access', '% 점')}; Re-exposure "
        f"{fam_kr('PE', 'c_reeng_fam_Re-exposure', '% 점')}. bout onset Equal Access {fam_kr('PE', 'c_bout_fam_Equal Access', '% 점')}; "
        f"Re-exposure {fam_kr('PE', 'c_bout_fam_Re-exposure', '% 점')} -> family 차이 안 보임.",
        f"[14일, 첫 natural reward drop (XA5, lick 보정)] 13일에서 14일로의 보상 동공 변화는 두 그룹 모두 커짐 (두 코호트: Active "
        f"{X5('Active_n', 'i')}마리 중 {X5('Active_n_up', 'i')}마리 증가, Wilcoxon p {X5('Active_p_signrank', 'p')}; Passive 그룹 "
        f"(own PR) {X5('Passive_n', 'i')}마리 중 {X5('Passive_n_up', 'i')}마리, p {X5('Passive_p_signrank', 'p')}); Active vs Passive "
        f"그룹 정확 Mann-Whitney p {X5('p_mwu_A_vs_P', 'p')} -> 그룹 차이 안 보임: 'Active 쥐가 전환을 먼저 알아챔' 은 지지되지 않음.",
        f"[★11 섭취] Equal Access 얻은 방울 중앙값 Active {R.c(P_PE, {'test_id': 'b_adj_fam_Equal Access'}, 'star11_median_A', 'm')} vs "
        f"Passive 그룹 (own PR) {R.c(P_PE, {'test_id': 'b_adj_fam_Equal Access'}, 'star11_median_P', 'm')}, family d "
        f"{S11P('Equal Access', 'star11_fam_d', 'e')} (동공 family {S11P('Equal Access', 'star11_n_fam', 'i')}개 중 "
        f"{S11P('Equal Access', 'star11_k_pos', 'i')}개, sign-flip p {S11P('Equal Access', 'star11_fam_p', 'p')}); Re-exposure "
        f"{R.c(P_PE, {'test_id': 'b_adj_fam_Re-exposure'}, 'star11_median_A', 'm')} vs "
        f"{R.c(P_PE, {'test_id': 'b_adj_fam_Re-exposure'}, 'star11_median_P', 'm')}, family d "
        f"{S11P('Re-exposure', 'star11_fam_d', 'e')} ({S11P('Re-exposure', 'star11_n_fam', 'i')}개 중 "
        f"{S11P('Re-exposure', 'star11_k_pos', 'i')}개, p {S11P('Re-exposure', 'star11_fam_p', 'p')}). yoke pair는 이 섭취 차이를 "
        f"없애지 않음. 이 설계로는 이유를 알 수 없음: 주체성 · 방울 빈도 · 핥는 움직임이 섞여 있음.",
        mk_kr,
        "[출처] COMBINED/ONE_COHORT_EXTRA_20261209/pupil_events/tests.csv, mouse_phase_values.csv, spacing_sensitivity.csv "
        "(RULES.md 봉인 + RULES_v2.md 봉인 뒤 S1).",
    ]
    cl = [claim("Equal Access + Re-exposure: Active < Passive group, headline and stratified p < 0.05",
                " and ".join(f"N['{KF('PE', f'b_adj_fam_{p}', 'p')}'] < 0.05 and N['{KF('PE', f'b_adj_fam_{p}', 'strat')}'] < 0.05 "
                             f"and N['{KF('PE', f'b_adj_fam_{p}', 'eff')}'] < 0" for p in ("Equal Access", "Re-exposure"))),
          claim("mean d negative in both cohorts",
                " and ".join(f"N['{KF('PE', f'b_adj_fam_{p}', c)}'] < 0" for p in ("Equal Access", "Re-exposure")
                             for c in ("ep", "en"))),
          claim("Withdrawal: no detectable", f"N['{KF('PE', 'b_adj_fam_Withdrawal', 'p')}'] >= 0.05"),
          # fix round 4 (12-10): drop spacing, both RULES_v2 S1 versions - all eight family d below 0 (notes)
          claim("drop spacing (RULES_v2 S1): all eight d < 0 in both versions (checker + first_drop_out, >= 4 / 8 s)",
                " and ".join(f"N['{K(P_PESP, {'variant': v, 'kind': 'family_paired', 'phase': ph2, 'min_gap_s': g}, 'effect')}'] < 0"
                             for v in ("checker", "first_drop_out") for ph2 in ("Equal Access", "Re-exposure")
                             for g in (4, 8))),
          claim("re-engagement, bout: no detectable", " and ".join(
              f"N['{KF('PE', f'{m}_fam_{p}', 'p')}'] >= 0.05" for m in ("c_reeng", "c_bout") for p in ("Equal Access", "Re-exposure")))]
    # 12-11 (the user chose 'Lick-adjusted first'): the title leads with the lick-regressor GLM, the message gives PU06
    KB = lambda ph, meas: K(P_B4L, {"source": "E7", "phase": ph, "measure": meas}, "p_mwu")  # noqa: E731
    KE = lambda ph, meas: K(P_E7S, {"measure": meas, "phase": ph, "version": "all usable sessions"}, "p_MW_exact")  # noqa: E731
    KN = lambda ph: K(P_N5G, {"measure": "glm_lick_adjusted", "part": ph, "cohort": "new",  # noqa: E731
                              "version": "A all usable sessions"}, "p_mwu")
    cl += [claim("lick model first: E7 Equal Access with the pre-drop level removed, E7 Re-exposure lick-adjusted, NEW5 "
                 "Equal Access + Re-exposure: all p >= 0.05; the E7 Equal Access lick-adjusted peak itself is p < 0.05 "
                 "(the pre-drop offset)",
                 f"N['{KB('Equal Access', 'peak_minus_pre_lick_adjusted')}'] >= 0.05 and "
                 f"N['{KE('Re-exposure', 'reward_peak_lick_adjusted')}'] >= 0.05 and "
                 f"N['{KN('Equal Access')}'] >= 0.05 and N['{KN('Re-exposure')}'] >= 0.05 and "
                 f"N['{KE('Equal Access', 'reward_peak_lick_adjusted')}'] < 0.05 and "
                 f"N['{KE('Equal Access', 'reward_pre_lick_adjusted')}'] < 0.05")]
    slide("B4", "reward-locked pupil per drop: lick-regressor GLM first, PU06 next to it", f,
          "Reward-locked pupil: with licks in the model, the Equal Access gap is a pre-drop offset\n"
          "and the Re-exposure gap is not detectable",
          "Without the lick GLM (PU06, per-mouse lick-count adjustment): smaller Active drop response in Equal Access "
          "and Re-exposure.",
          "보상 동공: lick 을 모델에 넣으면 Equal Access 차이는 drop 전 offset이고\nRe-exposure 차이는 보이지 않는다",
          "lick GLM 없이 (PU06, 쥐마다 lick 수 보정) 보면 Equal Access 와 Re-exposure 에서 drop 마다 Active 반응이 더 작았다.",
          notes_en, notes_kr, cl, [P_PE, P_PEV, P_PESP, P_E7S, P_E7M, P_N5G, P_N5M, P_B4L])


# =============================================================================================== B5 PUPIL_AGENCY
def b5():
    """B5 (deck v3, 12-11): the drop-locked pupil traces of the yoked days 6-10 (COMBINED/PUPIL_EVENT_LOCKED_20261210),
    earned (Active) vs delivered (Passive group, replay through the intraoral spout), rule 11 (time course); the marks =
    B5's registered tests as windows: PUPIL_AGENCY Q1 (pre-drop slope, -3 to 0 s, one-sided) and Q2 (post-drop peak, 0-4 s,
    Active lick-adjusted) with their Holm p in the both-cohorts panel, and the registered 0-5 s drop-locked change
    (pupil_events c_drop_fam_Yoked, uncorrected as registered); cohort panels = the same tests inside one cohort"""
    sid = "B5"
    xs, Y = _traces("Yoked")
    fig, axs, lays = _curve_fig(xs, Y, own_pr=False)
    PF = csv(P_PAF)
    QT = csv(P_PA).set_index("test_id")
    q_holm = holm([float(QT.loc[q, "p"]) for q in ("Q1", "Q2", "Q3")])
    assert all(abs(a - float(QT.loc[q, "p_holm"])) < 1e-9 for a, q in zip(q_holm, ("Q1", "Q2", "Q3")))
    PEV = csv(P_PEV)
    cd = PEV[(PEV.measure == "c_drop") & (PEV.phase == "Yoked")].set_index("mouse_key").value.astype(float)
    for ax, lay in zip(axs, lays):
        placed = []
        for (x0, x1, met, q, nm, sided) in ((-3.0, 0.0, "a_slope_pre", "Q1", "Q1", "greater"),
                                            (0.0, 4.0, "b_peak_lickadj", "Q2", "Q2", "two")):
            fv = PF[(PF.metric == met) & PF.valid & ((PF.cohort == lay.panel) | (lay.panel == "both"))]
            d = S.rv(np.asarray(fv.value, float))
            p_raw = signflip_greater(d) if sided == "greater" else float(S.signflip_exact(d)[0])
            if lay.panel == "both":
                assert abs(p_raw - float(QT.loc[q, "p"])) < 1e-9, (q, p_raw)
                p_use, adj, reg = q_holm[("Q1", "Q2").index(q)], "Holm", {"csv": P_PA, "where": {"test_id": q},
                                                                         "col": "p_holm"}
            else:
                p_use, adj, reg = p_raw, "", None
            src = {"kind": "pa_fam", "metric": met}
            if sided != "greater":
                src["sided"] = "two"
            t, yb = _wmark(sid, ax, lay, x0 + 0.05, x1 - 0.05, p_use, q, nm, "AvsP",
                           f"pre-registered {'one-sided' if sided == 'greater' else 'two-sided'} yoke-pair exact sign-flip",
                           src, adj=adj, p_raw=p_raw, reg=reg, n=len(d), what=f"PUPIL_AGENCY {q} (Active vs Passive group)",
                           side="left" if q == "Q1" else "right")
            placed.append(t)
        p, n, _ = G.family_sign_flip(cd, lay.panel)
        reg = None
        if lay.panel == "both":
            assert abs(p - float(csv(P_PE).set_index("test_id").loc["c_drop_fam_Yoked", "signflip_p"])) < 1e-9
            reg = {"csv": P_PE, "where": {"test_id": "c_drop_fam_Yoked"}, "col": "signflip_p"}
        _wmark(sid, ax, lay, 0.05, 4.95, p, "W05", "0-5 s", "AvsP", "registered yoke-pair exact sign-flip (two-sided)",
               {"kind": "pev", "measure": "c_drop", "phase": "Yoked"}, reg=reg, n=n,
               what="0-5 s change (Active vs Passive group)", floor_y=y_above(ax, placed[1:], pad_pt=3.0))
    c0 = csv(P_PE).set_index("test_id").loc["c_drop_fam_Yoked"]
    assert float(c0.signflip_p) >= 0.05 and q_holm[0] >= 0.05 and q_holm[1] >= 0.05
    lab_arrows(axs[2], "earned (Active) vs delivered (Passive\ngroup): no detectable difference;\n0-5 s: Active higher in "
                       f"{kofn(c0.k_pos, c0.n_families)} yoke pairs", (2.4, -9.9),
               [G.tip_curve(axs[2], lays[2], 2.0, frm="below")], starts=[(2.0, -9.9)])
    key_fit(fig, G.sig_key(fig, "yoke-pair sign-flip per window; both cohorts: Q1, Q2 Holm (pre-registered), 0-5 s "
                                "registered"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B5_yoked_drop_traces.png")
    mk_en, mk_kr = marks_note(sid, "Cohort panels = these tests inside one cohort, not pre-registered (2 new yoke pairs "
                                   "cannot reach p < 0.05). Q3 (within-session drift) has no window and is in the notes.",
                              "코호트 칸 = 이 검정을 한 코호트 안에서, 사전 등록 아님 (새 yoke pair 2개는 p < 0.05 에 닿을 수 "
                              "없음). Q3 (세션 안 drift) 는 창이 없어 notes 에만.")
    P = lambda q, c, fmt: R.c(P_PA, {"test_id": q}, c, fmt)  # noqa: E731

    def q_en(q, unit):
        return (f"{P(q, 'effect_mean', 'e')} {unit} (95 % CI {P(q, 'ci95_low', 'f2')} to {P(q, 'ci95_high', 'f2')}), "
                f"{P(q, 'n_positive', 'i')} of {P(q, 'n', 'i')} families A > P, exact sign-flip p {P(q, 'p', 'p')}, Holm "
                f"{P(q, 'p_holm', 'p')}")

    def q_kr(q, unit):
        return (f"{P(q, 'effect_mean', 'e')} {unit} (95 % CI {P(q, 'ci95_low', 'f2')} ~ {P(q, 'ci95_high', 'f2')}), "
                f"family {P(q, 'n', 'i')}개 중 {P(q, 'n_positive', 'i')}개 A > P, 정확 sign-flip p {P(q, 'p', 'p')}, Holm "
                f"{P(q, 'p_holm', 'p')}")

    cm = {}
    for met in ("a_slope_pre", "b_peak_lickadj", "c_delta_slope"):
        for coh in ("prev", "new"):
            cm[(met, coh)] = R.c(P_PAF, {"metric": met, "cohort": coh, "valid": True}, "value", "e", agg="mean")
    QQ = lambda coh, src, meas, c: R.c(P_PELQ, {"cohort": coh, "source": src, "phase": "Yoked", "measure": meas}, c,  # noqa: E731
                                       "p" if c == "p" else "m")
    m01 = m01_counts()
    glm_en = (f"[Lick GLM first] (E7 previous, NEW5 new; % of session median; mouse = unit, group medians, exact "
              f"Mann-Whitney) with the Active lick part removed: previous Active (earned) "
              f"{QQ('prev', 'E7', 'reward_peak_lick_adjusted', 'median_A')} vs Passive group (delivered) "
              f"{QQ('prev', 'E7', 'reward_peak_lick_adjusted', 'median_P')} %, p {QQ('prev', 'E7', 'reward_peak_lick_adjusted', 'p')}; "
              f"new {QQ('new', 'NEW5', 'glm_lick_adjusted', 'median_A')} vs {QQ('new', 'NEW5', 'glm_lick_adjusted', 'median_P')} "
              f"%, p {QQ('new', 'NEW5', 'glm_lick_adjusted', 'p')} (= the smallest possible p for 3 v 3) -> the delivered "
              f"response is larger in direction in both cohorts, no detectable difference. The Passive group cannot lick on "
              f"these days (replay through the intraoral spout), so licking cannot make the delivered response larger; "
              f"licking only adds to the Active (earned) trace.")
    glm_kr = (f"[lick GLM 먼저] (E7 이전, NEW5 새; 세션 중앙값 대비 %; 쥐 = 단위, 그룹 중앙값, 정확 Mann-Whitney) Active 의 lick "
              f"몫을 빼면: 이전 Active (얻은) {QQ('prev', 'E7', 'reward_peak_lick_adjusted', 'median_A')} vs Passive 그룹 (받은) "
              f"{QQ('prev', 'E7', 'reward_peak_lick_adjusted', 'median_P')} %, p {QQ('prev', 'E7', 'reward_peak_lick_adjusted', 'p')}; "
              f"새 {QQ('new', 'NEW5', 'glm_lick_adjusted', 'median_A')} vs {QQ('new', 'NEW5', 'glm_lick_adjusted', 'median_P')} %, "
              f"p {QQ('new', 'NEW5', 'glm_lick_adjusted', 'p')} (3 대 3 의 가장 작은 p) -> 두 코호트 모두 받은 drop 반응이 큰 방향, "
              f"차이 안 보임. 이 날 Passive 그룹은 핥을 수 없어 (입 안 spout 으로 replay) lick 이 받은 drop 의 반응을 키울 수 없음; "
              f"lick 은 Active (얻은) trace 에만 더해짐.")
    notes_en = [
        "[This slide] Yoked days 6-10 only: within a yoke pair the drop count and the drop times from session start match, "
        "because the Passive group was delivered its partner's drops by replay through an intraoral spout. Figure = the "
        "drop-locked pupil trace (COMBINED/PUPIL_EVENT_LOCKED_20261210, EXPLORATORY): % of the mouse's own days 3-5 mean minus "
        "its -2 to -0.1 s mean, no lick adjustment; one trace per mouse (mean of its days), thick line = group mean, band "
        "= 95 % t-interval across mice (cut at the axis). Window marks = the registered tests: PUPIL_AGENCY Q1 (slope "
        "over -3 to 0 s, one-sided A > P) and Q2 (0-4 s peak minus -1 to 0 s, Active lick-adjusted) with their Holm p, "
        "and the pupil_events 0-5 s change. PUPIL_AGENCY was pre-registered before results (PUPIL_AGENCY/prereg.md, "
        "sha256 eaef1c8bf71fee5d..., 2026-12-08). 8 yoke pairs with pupil on both sides (6 previous, 2 new); the 2 "
        "whole-eye pairs are described only. [Term] drop-locked pupil trace = this PUPIL_EVENT_LOCKED raw trace (no lick "
        "adjustment); PU06 (slide 36) = its 0-2 s readout with a per-mouse lick-count adjustment.",
        f"[Replay exceptions (audit M01)] inside a yoke pair the analysed sessions match; the drops of the previous cohort's "
        f"stopped replays ({m01_en(m01)} drops over days 6-10; cage-6100 day 10 replayed day 9's log, slide 5) are left "
        f"out of these traces (PUPIL_EVENT_LOCKED RULES.md) and their yoke-pair days out of the PUPIL_AGENCY tests (its "
        f"prereg).",
        glm_en,
        f"[Raw trace 0-5 s, registered] {fam_en('PE', 'c_drop_fam_Yoked', '% points')}. PU06 0-2 s (Active lick-adjusted): "
        f"{fam_en('PE', 'b_adj_fam_Yoked', '% points')}.",
        f"[Q1 before the drop, slope over -3 to 0 s] {q_en('Q1', '% / s')} (one-sided, A > P): no detectable expectation "
        f"signal. Cohort means: previous {cm[('a_slope_pre', 'prev')]}, new {cm[('a_slope_pre', 'new')]}.",
        f"[Q2 after the drop, 0-4 s peak minus -1 to 0 s, Active lick-adjusted] {q_en('Q2', '%')}: direction only (Passive "
        f"group larger), not detectable after the 3-test Holm correction. Without lick adjustment (S1) "
        f"{P('S1', 'effect_mean', 'e')} %, p {P('S1', 'p', 'p')}. Cohort means: previous {cm[('b_peak_lickadj', 'prev')]}, new "
        f"{cm[('b_peak_lickadj', 'new')]}.",
        f"[Q3 within session, quiet-pupil difference per cumulative drop] {q_en('Q3', '% per drop')}: no detectable drift. "
        f"Cohort means: previous {cm[('c_delta_slope', 'prev')]}, new {cm[('c_delta_slope', 'new')]}.",
        f"[Movement control S2] Active drop slope minus lick-matched bout ends without a drop: {P('S2', 'effect_mean', 'e')} "
        f"% / s, p {P('S2', 'p', 'p')}.",
        "[Cannot be separated] choice vs delivery route (intraoral vs licked spout) vs movement vs tracking noise; only 2 new "
        "yoke pairs. The post-drop peak is a per-event maximum, so part of its size is noise difference (README). Yoked days "
        "only: from day 11 Active mice earn more drops (★11), so it is not extended.",
        mk_en,
        "[Sources] NEXT_LEVEL_20261207/PUPIL_AGENCY/tests.csv, family_values.csv, README.md, prereg.md; "
        "COMBINED/PUPIL_EVENT_LOCKED_20261210/tables/mouse_phase_traces.csv, lick_adjusted_quotes.csv; "
        "COMBINED/ONE_COHORT_EXTRA_20261209/pupil_events/tests.csv, mouse_phase_values.csv (c_drop, b_adj).",
    ]
    notes_kr = [
        "[이 슬라이드] yoked 6-10일만: yoke pair 안에서 drop 수와 세션 시작 기준 drop 시각이 맞음 - Passive 그룹은 짝의 drop 을 "
        "입 안 spout 으로 replay 받음. 그림 = drop에 맞춘 동공 trace (COMBINED/PUPIL_EVENT_LOCKED_20261210, 탐색): 자기 3-5일 평균 대비 "
        "%, 그 -2 ~ -0.1 s 평균을 뺌, lick 보정 없음; 쥐마다 trace 하나 (그 날들의 평균), 굵은 선 = 그룹 평균, 띠 = 쥐 사이 95 % t 구간 "
        "(축에서 자름). 창 표시 = 등록된 검정: PUPIL_AGENCY Q1 (-3 ~ 0 s 기울기, 단측 A > P) 과 Q2 (0-4 s peak − -1 ~ 0 s, Active "
        "lick 보정) 의 Holm p, 그리고 pupil_events 0-5 s 변화. PUPIL_AGENCY 는 결과 전에 사전 등록 (PUPIL_AGENCY/prereg.md, sha256 "
        "eaef1c8bf71fee5d..., 2026-12-08). 두 쪽 모두 동공이 있는 yoke pair 8개 (이전 6, 새 2); whole-eye 짝 2개는 기술만. "
        "[용어] drop 에 맞춘 동공 trace = 이 PUPIL_EVENT_LOCKED raw trace (lick 보정 없음); PU06 (36번 슬라이드) = 그 0-2 s 값에 쥐마다 "
        "lick 수 보정을 한 것.",
        f"[replay 예외 (audit M01)] 분석한 세션에서는 yoke pair 안이 맞음; 이전 코호트의 멈춘 replay drop ({m01_kr(m01)} drop, "
        f"6-10일 합; cage 6100 의 10일은 9일 log 를 replay, 5번 슬라이드) 은 이 trace 에서 뺐고 (PUPIL_EVENT_LOCKED RULES.md) "
        f"그 yoke pair 날은 PUPIL_AGENCY 검정에서 뺌 (그 prereg).",
        glm_kr,
        f"[raw trace 0-5 s, 등록] {fam_kr('PE', 'c_drop_fam_Yoked', '% 점')}. PU06 0-2 s (Active lick 보정): "
        f"{fam_kr('PE', 'b_adj_fam_Yoked', '% 점')}.",
        f"[Q1 drop 직전, -3~0 s 기울기] {q_kr('Q1', '% / s')} (단측, A > P): 기대 신호 차이 안 보임. 코호트 평균: 이전 "
        f"{cm[('a_slope_pre', 'prev')]}, 새 {cm[('a_slope_pre', 'new')]}.",
        f"[Q2 drop 직후, 0-4 s peak − -1~0 s, Active lick 보정] {q_kr('Q2', '%')}: 방향만 (Passive 그룹 쪽이 큼), 검정 3개 Holm 보정 "
        f"뒤 가려낼 수 없음. lick 보정 없이 (S1) {P('S1', 'effect_mean', 'e')} %, p {P('S1', 'p', 'p')}. 코호트 평균: 이전 "
        f"{cm[('b_peak_lickadj', 'prev')]}, 새 {cm[('b_peak_lickadj', 'new')]}.",
        f"[Q3 세션 안, 누적 drop 당 조용한 동공 차이] {q_kr('Q3', '% per drop')}: 차이 안 보임. 코호트 평균: 이전 "
        f"{cm[('c_delta_slope', 'prev')]}, 새 {cm[('c_delta_slope', 'new')]}.",
        f"[움직임 대조 S2] Active drop 직전 기울기 − lick 수를 맞춘 'drop 없이 끝난 bout' 끝: {P('S2', 'effect_mean', 'e')} % / s, "
        f"p {P('S2', 'p', 'p')}.",
        "[나눌 수 없는 것] 선택 vs 전달 방식 (입 안 spout vs 핥는 spout) vs 움직임 vs 추적 잡음; 새 yoke pair 2개뿐. 직후 peak 는 "
        "사건마다 최댓값이라 크기 일부는 흔들림 차이 (README). yoked 날만: 11일부터 Active 가 drop 을 더 얻어 (★11) 넓히지 않음.",
        mk_kr,
        "[출처] NEXT_LEVEL_20261207/PUPIL_AGENCY/tests.csv, family_values.csv, README.md, prereg.md; "
        "COMBINED/PUPIL_EVENT_LOCKED_20261210/tables/mouse_phase_traces.csv, lick_adjusted_quotes.csv; "
        "COMBINED/ONE_COHORT_EXTRA_20261209/pupil_events/tests.csv, mouse_phase_values.csv (c_drop, b_adj).",
    ]
    KP = lambda q, c: K(P_PA, {"test_id": q}, c)  # noqa: E731
    KQ = lambda coh, src, meas: K(P_PELQ, {"cohort": coh, "source": src, "phase": "Yoked", "measure": meas}, "p")  # noqa: E731
    cl = [claim("Q1 not detectable (pre-registered one-sided)", f"N['{KP('Q1', 'p')}'] >= 0.05"),
          claim("Q2: 6 of 8 Passive larger (2 positive), Holm >= 0.05",
                f"N['{KP('Q2', 'n_positive')}'] == 2 and N['{KP('Q2', 'p_holm')}'] >= 0.05 and N['{KP('Q2', 'effect_mean')}'] < 0"),
          claim("Q3 not detectable", f"N['{KP('Q3', 'p')}'] >= 0.05"),
          claim("raw 0-5 s registered test not detectable", f"N['{KF('PE', 'c_drop_fam_Yoked', 'p')}'] >= 0.05"),
          claim("lick GLM: delivered larger in direction, no detectable difference in both cohorts",
                f"N['{KQ('prev', 'E7', 'reward_peak_lick_adjusted')}'] >= 0.05 and "
                f"N['{KQ('new', 'NEW5', 'glm_lick_adjusted')}'] >= 0.05")]
    slide("B5", "drop-locked pupil on the yoked days, earned vs delivered (PUPIL_EVENT_LOCKED + PUPIL_AGENCY)", f,
          "Limit: on the yoked days, no detectable difference in the drop-locked pupil trace\n"
          "between earned (Active) and delivered (Passive group) drops",
          "Pre-registered tests, 8 yoke pairs; the Passive group cannot lick on these days, so licking cannot enlarge "
          "its response.",
          "한계: yoked 날 drop 에 맞춘 동공 trace 는 얻은 (Active) drop 과\n받은 (Passive 그룹) drop 사이에 차이가 보이지 않았다",
          "사전 등록 검정, yoke pair 8개; 이 날 Passive 그룹은 핥을 수 없어 lick 이 그 반응을 키울 수 없다.",
          notes_en, notes_kr, cl, [P_PA, P_PAF, P_PELT, P_PELQ, P_PE, P_PEV])



# =============================================================================================== B6 drug filter
def b6_subsets(ax, yl):
    """B6, cause test 7-1 of NEXT_LEVEL_20261207/COHORT_DIFF_CAUSES_20261209 (verified there by its check_numbers.py and
    an independent recompute), drawn INSIDE the previous-cohort panel (v3 rule: no 4th panel): the 1-8 s peak of the
    drug filter refitted on every 4-mouse subset of the previous Passive group (C(8,4) subsets, lambda 10 = the C02
    rule), on the panel's own y axis, against the new-cohort peak (dashed line). Values read from T71_subsets.csv (no
    refit), asserted against T71_summary.csv and the one-cohort tests.csv. One small grey dot per subset in a strip at the
    right of the panel (a deterministic swarm), clear of the curves there. The Active subsets stay in the notes."""
    T = csv(P_T71)
    sub = T[(T.group == "Passive") & (T.lam_rule == "lam10")]
    sm = csv(P_T71S).set_index(["group", "lam_rule", "subsets"]).loc[("Passive", "lam10", "all")]
    am = csv(P_AM).set_index("test_id")
    pk = np.sort(sub.peak_1_8s.to_numpy(float))
    new_pk = float(sm["new_value"])
    weak = sub.as_weak_as_new.astype(str).str.lower().eq("true")
    assert len(sub) == int(sm["n"]) and (sub.metric == "peak_1_8s").all(), len(sub)
    assert (sub.value.to_numpy(float) == sub.peak_1_8s.to_numpy(float)).all()
    assert abs(pk.min() - float(sm["vmin"])) < 1e-12 and abs(pk.max() - float(sm["vmax"])) < 1e-12
    assert abs(float(np.median(pk)) - float(sm["median"])) < 1e-12
    assert abs(new_pk - float(am.loc["DF_shape_Passive_new_peak", "value"])) < 1e-9
    assert abs(float(sm["prev_all_mice_value"]) - float(am.loc["DF_shape_Passive_prev_peak", "value"])) < 1e-9
    assert int(sm["k_as_weak"]) == int((pk <= new_pk).sum()) == int(weak.sum()) == 0
    assert yl[0] < new_pk < pk.min() and pk.max() < yl[1]
    ins = ax.inset_axes([0.69, 0.0, 0.30, 1.0])
    ins.set_ylim(*yl)
    ins.set_xlim(-1, 1)
    ins.set_facecolor("none")
    ins.patch.set_alpha(0.0)
    for s_ in ins.spines.values():
        s_.set_visible(False)
    ins.set_xticks([])
    ins.set_yticks([])
    fig = ax.figure
    fig.canvas.draw()
    bb = ins.get_window_extent()
    w_in, h_in = bb.width / fig.dpi, bb.height / fig.dpi
    ms = 3.2
    d = ms / 72.0 + 0.007                                     # smallest centre distance between two dots (in)
    placed = []
    for y in (pk - yl[0]) / (yl[1] - yl[0]) * h_in:           # lowest first; the free place nearest the centre line
        near = [px for px, py in placed if abs(y - py) < d]
        x = next(c for c in [0.0] + [s * k * d / 2 for k in range(1, 400) for s in (1, -1)]
                 if all(abs(c - px) >= d for px in near))
        placed.append((x, y))
    xs = np.array([x for x, _ in placed]) * 2.0 / w_in
    assert np.abs(xs).max() < 0.9, np.abs(xs).max()
    ins.plot(xs, pk, ls="", marker="o", ms=ms, mfc="#5E5E5E", mec="#5E5E5E", mew=0.3, zorder=4, gid="data:subsets")
    ins.plot([-0.95, 0.95], [new_pk, new_pk], color=G.C["Passive"], lw=1.3, ls=(0, (4.0, 2.5)), zorder=5,
             gid="data:newpeak")
    # (what one dot is = the legend item, fix 1 (12-11, figures checker): '1-8 s peak of one set of 4 ...', so the dots
    # are not read as drug-filter values at 20-60 s; the dashed line is named in the label box below it)
    return ins, xs, pk, new_pk


def b6():
    """B6 drug filter of the pause GLM (model slide, THE RULE): the three panels previous cohort alone | new cohort alone
    | both cohorts fitted together, the group colours, one y axis, the amber band = the first 1-8 s, labels with amber
    arrows; marks at the two estimates the slide is about (Passive-group 1-8 s peak, Active negative lobe 5-23 s): the
    model curves have no p, so a mark = the registered 95 % mouse-bootstrap band at the estimate's lag ('*' = the band
    excludes 0, 'ns' = it includes 0). The 4-mouse subsets of cause test 7-1 sit inside the previous-cohort panel."""
    sid = "B6"
    B = csv(P_DF)
    B = B[(B.tau_s >= 1) & (B.tau_s <= 60)]
    yl = (-1.3, 1.72)
    fig, axs = G.figure("drug filter (pause GLM):\nmorphine − natural reward", ylim=yl, ybounds=(-1.0, 1.5),
                        yticks=[-1, -0.5, 0, 0.5, 1, 1.5], xlabel="time after a drop (s)")
    for lg in list(fig.legends):                     # the model-curve legend (same place, font and colours)
        lg.remove()
    hl = [Line2D([], [], color=G.C["Active"], lw=3.2), Line2D([], [], color=G.C["Passive"], lw=3.2),
          Patch(color="#9A9A9A", alpha=0.35, lw=0), Patch(color=G.HL, alpha=0.6, lw=0),
          Line2D([], [], ls="", marker="o", ms=5, mfc="#5E5E5E", mec="#5E5E5E")]
    fig.legend(handles=hl, labels=["Active", "Passive group (own PR)", "95 % mouse-bootstrap band",
                                   "first 1-8 s after a drop", "1-8 s peak of one set of 4 previous Passive-group mice"],
               loc="upper center", bbox_to_anchor=(0.5, 0.997), ncol=5, fontsize=G.FS["leg"], frameon=False,
               handletextpad=0.4, columnspacing=0.6, handlelength=1.5)
    fig.canvas.draw()                                # fix 1: the longer item still fits the figure width
    _lb = fig.legends[-1].get_window_extent()
    assert _lb.x0 >= 4 and _lb.x1 <= fig.bbox.width - 4, ("B6 legend too wide", _lb.x0, _lb.x1)
    am = csv(P_AM).set_index("test_id")
    keys = {"prev": "prev", "new": "new", "both": "pooled"}
    subs = []
    for ax, pn in zip(axs, G.PANELS):
        key = keys[pn]
        G.band(ax, 1, 8)
        zero_line(ax)
        for g in ("Active", "Passive"):
            lo, hi = B[f"{g}_{key}_lo95"].clip(*yl), B[f"{g}_{key}_hi95"].clip(*yl)
            ax.fill_between(B.tau_s, lo, hi, color=G.C[g], alpha=0.16, lw=0, zorder=2)
            for e in (lo, hi):                              # band edges = invisible data lines (labels keep off them)
                ax.plot(B.tau_s, e, lw=0.0, alpha=0.0, gid=f"data:ciedge:{g}")
            ax.plot(B.tau_s, B[f"{g}_{key}"], color=G.C[g], lw=3.2, zorder=4, gid=f"data:curve:{g}")
            assert B[f"{g}_{key}"].between(*yl).all(), (g, key)
        ax.set_xscale("log")
        ax.set_xlim(1, 60)
        ax.set_xticks([1, 3, 10, 30, 60])
        ax.set_xticklabels(["1", "3", "10", "30", "60"], fontsize=G.FS["xcat"], color=G.INK2)
        ax.minorticks_off()
        nA, nP = (int(float(am.loc[f"DF_counts_{g}_mor_{key}", "band"])) for g in ("Active", "Passive"))
        subs.append(f"{'this cohort fitted alone' if pn != 'both' else 'both cohorts in one fit'}\n"
                    f"{nA} Active, {nP} Passive-group mice")
    custom_titles(axs, subs)
    # rule 10 at the two estimates (the registered DF_shape rows: value at lag at_s; the band of C02_drugfilter)
    est = {}
    for ax, pn in zip(axs, G.PANELS):
        key = keys[pn]
        for g, kind, tid in (("Passive", "peak", f"DF_shape_Passive_{key}_peak"), ("Active", "min",
                                                                                    f"DF_shape_Active_{key}_min")):
            r = am.loc[tid]
            j = int(np.argmin(np.abs(B.tau_s.to_numpy(float) - float(r.at_s))))
            lo, hi, v = (float(B[f"{g}_{key}{c}"].iloc[j]) for c in ("_lo95", "_hi95", ""))
            assert abs(v - float(r.value)) < 0.02, (tid, v, r.value)
            excl = (lo > 0) if kind == "peak" else (hi < 0)
            mark = "*" if excl else "ns"
            mid = f"{sid}|{pn}|{kind}|band|{g}"
            MARKS.append(dict(mark_id=mid, slide=sid, panel=pn, col=kind, col_label=(
                "Passive-group 1-8 s peak" if kind == "peak" else "Active negative lobe 5-23 s"), kind="band",
                group=g, test="95 % mouse-bootstrap band at the estimate (model curve, no p)", n="", p_raw=float("nan"),
                adj="", p=float("nan"), mark=mark, src=json.dumps({"kind": "band", "group": g, "fit": key, "tid": tid},
                                                                  sort_keys=True),
                reg=json.dumps({"csv": P_AM, "where": {"test_id": tid}, "col": "band"}, sort_keys=True), drawn="mark",
                what="drug-filter estimate"))
            # the mark: just outside every curve / band edge over its own width at the estimate's lag (above a peak,
            # below a negative lobe)
            k = fig.dpi / 72.0
            xa, xb = float(r.at_s) / 1.2, float(r.at_s) * 1.2
            if kind == "peak":
                t = _mtext(ax, float(r.at_s), clear_px(ax, xa, xb, 3.0), mark, G.C[g])
            else:
                t = _mtext(ax, float(r.at_s), clear_px(ax, xa, xb, 3.0, below=True) - G.FS["sig"] * k * 1.2, mark,
                           G.C[g])
            G.BOXES.append((ax, t, "sig mark"))
            G.SIGS.append((ax, float(r.at_s), mark, float("nan"), tid))
            est[(pn, kind)] = (float(r.at_s), v, mark)
    assert est[("prev", "peak")][2] == "*" and est[("new", "peak")][2] == "ns" and est[("both", "peak")][2] == "*"
    assert est[("prev", "min")][2] == "*" and est[("new", "min")][2] == "ns"
    ins, xs, pk, new_pk = b6_subsets(axs[0], yl)
    # where to look: the Passive-group 1-8 s peak in each panel; the 4-mouse sets vs the new-cohort peak
    def on_curve(key, g, x):
        return float(np.interp(np.log(x), np.log(B.tau_s.to_numpy(float)), B[f"{g}_{key}"].to_numpy(float)))

    xp, yp, _ = est[("prev", "peak")]
    t1 = G.label(axs[0], "Passive group: more\npausing at 1-8 s" if V4_HUMAN else
                 "Passive-group 1-8 s\npeak: band above 0", (10.5, 1.48))
    G.arrow(axs[0], t1, (xp * 1.12, on_curve("prev", "Passive", xp * 1.12) + 0.04), start=(5.2, 1.48))
    t2 = G.label(axs[1], "Passive group: weaker,\nno clear peak" if V4_HUMAN else
                 "Passive-group peak\nweaker: band includes 0", (3.85, -0.97))
    xb = 1.6
    lo_b = float(np.interp(np.log(xb), np.log(B.tau_s.to_numpy(float)), B["Passive_new_lo95"].to_numpy(float)))
    assert lo_b < 0                                          # the new band reaches below 0 there
    G.arrow(axs[1], t2, (xb, lo_b - 0.04), start=(1.75, -0.97))
    xq, yq, _ = est[("both", "peak")]
    t3 = G.label(axs[2], "one fit: Passive group,\nmore pausing at 1-8 s" if V4_HUMAN else
                 "one fit: Passive-group\npeak, band above 0", (10.5, 1.48))
    G.arrow(axs[2], t3, (xq * 1.12, on_curve("pooled", "Passive", xq * 1.12) + 0.04), start=(6.8, 1.48))
    t4 = G.label(ins, "no set\nof 4 as\nweak as\nnew cohort", (0.0, -0.86))
    G.arrow(ins, t4, (xs[0], new_pk), start=(xs[0] if abs(xs[0]) < 0.3 else 0.0, -0.62), max_shrink_pt=4.0)
    key_fit(fig, G.sig_key(fig, ("model curves have no p: * = 95 % mouse-bootstrap band clear of the no-change line at "
                                 "the mark, ns = not clear") if V4_HUMAN else
                                ("model curves have no p: * = 95 % mouse-bootstrap band excludes 0 at the marked "
                                 "estimate, ns = includes 0")))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B6_drug_filter.png")
    mk_en, mk_kr = marks_note(sid, "The drug-filter curves are group fits with a 95 % mouse-bootstrap band and no p (no "
                                   "family or group test on model curves, sealed rule 4.5), so a mark says whether that "
                                   "registered band excludes 0 at the estimate; the mouse-level tests are the held-out "
                                   "AUC rows above (not drawn).",
                              "drug filter 곡선은 95 % 쥐 bootstrap 띠가 있는 그룹 fit 이고 p 가 없음 (모델 곡선에는 family · "
                              "그룹 검정 없음, 봉인 규칙 4.5) -> 표시는 등록된 띠가 그 추정값에서 0 을 빼는지만 말함; 쥐 단위 "
                              "검정은 위의 held-out AUC (그림에 없음).")
    D = lambda t, c, fmt: R.c(P_AM, {"test_id": t}, c, fmt)  # noqa: E731
    band = lambda t: R.s(P_AM, {"test_id": t}, "band")  # noqa: E731

    def shape(t):
        return f"{D(t, 'value', 'e')} at {D(t, 'at_s', 'm')} s (band {band(t)})"

    # fix round 2 (12-10, statistics nit): 'k of n mice' says in which direction (the mice where the first model of the
    # comparison is better), and the held-out tests are on morphine days (DF_heldout_tests.csv)
    def ho(t, who):
        return (f"{D(t, 'effect', 'e')} AUC (95 % CI {D(t, 'ci_lo', 'f2')} to {D(t, 'ci_hi', 'f2')}; {who} better in "
                f"{D(t, 'k_pos', 'i')} of {D(t, 'n_mice', 'i')} mice; signed-rank p {D(t, 'signrank_p', 'p')}; paired "
                f"t({D(t, 'df', 'i')}) = {D(t, 't', 'f2')}, p {D(t, 't_p', 'p')}; heterogeneity p {D(t, 'het_p', 'p')})")

    def ho_kr(t, who):
        return (f"{D(t, 'effect', 'e')} AUC (95 % CI {D(t, 'ci_lo', 'f2')} ~ {D(t, 'ci_hi', 'f2')}; {who} 가 나은 쥐 "
                f"{D(t, 'n_mice', 'i')}마리 중 {D(t, 'k_pos', 'i')}마리; signed-rank p {D(t, 'signrank_p', 'p')}; paired "
                f"t({D(t, 'df', 'i')}) = {D(t, 't', 'f2')}, p {D(t, 't_p', 'p')}; 이질성 p {D(t, 'het_p', 'p')})")

    for t in ("DF_heldout_cohortspecific_vs_shared_Active", "DF_heldout_cohortspecific_vs_shared_Passive",
              "DF_heldout_filters_vs_rate_Active", "DF_heldout_filters_vs_rate_Passive"):
        assert str(csv(P_AM).set_index("test_id").loc[t, "measure"]).startswith("morphine days:"), t

    lk = (D("DF_counts_Passive_mor_prev", "value", "i"), D("DF_counts_Passive_mor_new", "value", "i"))
    # fix 1 (12-11, audit H20): the shape robustness of the previous vs the new cohort (D04 basis / window variants, D05
    # ridge lambda), registered: count of variants whose Passive-group band above 0 starts at 1.0 s
    # (the previous and the new tables share the folder + file name, so the new ones get an explicit registry id)
    h20 = (R.c(P_D04P, {"group": "Passive"}, "band_above_0", "i", agg="prefix:1.0-"),
           R.c(P_D04P, {"group": "Passive"}, "peak_1_8s", "i", agg="n"),     # = the variants (one numeric row each)
           R.c(P_D04N, {"group": "Passive"}, "band_above_0", "i", agg="prefix:1.0-",
               key=f"{P_D04N}|{json.dumps({'group': 'Passive'})}|band_above_0|prefix:1.0-|x1"),
           R.c(P_D04N, {"group": "Passive"}, "peak_1_8s", "i", agg="n",
               key=f"{P_D04N}|{json.dumps({'group': 'Passive'})}|peak_1_8s|n|x1"),
           R.s(P_D05P, {"group": "Passive", "variant": "lambda_1"}, "band_above_0"),
           R.s(P_D05N, {"group": "Passive", "variant": "lambda_1"}, "band_above_0",
               key=f"{P_D05N}|{json.dumps({'group': 'Passive', 'variant': 'lambda_1'}, sort_keys=True)}|band_above_0|str"))
    notes_en = [
        "[This slide] Stop / pause GLM (the user's previous-cohort method): for each lick, does a pause (no lick for >= 30 s) "
        "start? Predictors = the past 900 s of drops and licks (8 raised-cosine bumps, ridge lambda 10). Drug filter = the "
        "drop filter on morphine days (11-13, 17-18) MINUS the drop filter on natural-reward days (4-5, 14-16): above 0 = more "
        "pausing after a morphine drop than after a natural-reward drop. Days 6-10 are not used, so both groups self-administer "
        "on every day used (Passive group (own PR)). Both cohorts in the first 780 s (C02_drugfilter). Lags 1-60 s shown.",
        "[Label] EXPLORATORY; model curves = group fits with a mouse bootstrap band (400), the one exception to mouse-level "
        "tests in the sealed rules; no family test and no between-group test of the filters. Why there is no family view: "
        "each filter is one fit per group and cohort (sealed rule 4.5: no family test on model curves), so there is no "
        "per-mouse or per-family filter value to pair; the mouse-level evidence is the held-out AUC per mouse (below).",
        f"[Pooled shape] Passive group (own PR) peak {shape('DF_shape_Passive_pooled_peak')}; Active peak "
        f"{shape('DF_shape_Active_pooled_peak')}, Active dip {shape('DF_shape_Active_pooled_min')}.",
        f"[Per cohort] Passive group previous {shape('DF_shape_Passive_prev_peak')}; new {shape('DF_shape_Passive_new_peak')} "
        f"- the new band does not leave 0 in 1-8 s. New minus previous (Passive group): {shape('DF_shape_Passive_new_minus_prev_min')} "
        f"(band below 0). Active first-seconds peak (the title names the Passive group, because 'clear in the "
        f"previous cohort, weaker in the new' is not the Active pattern): previous {shape('DF_shape_Active_prev_peak')}; new "
        f"{shape('DF_shape_Active_new_peak')} - a higher point estimate in the new cohort, but its band does not leave 0 in "
        f"1-8 s. Active negative lobe previous {shape('DF_shape_Active_prev_min')}; new cohort has no negative lobe (minimum "
        f"{shape('DF_shape_Active_new_min')}); new minus previous (Active) {shape('DF_shape_Active_new_minus_prev_peak')} "
        f"(band above 0).",
        f"[Why the cohorts differ: not settled] (COHORT_DIFF_EXPLAIN_20261209) The pooled curve leans to the previous cohort, "
        f"which has more licks (Passive group morphine-day licks {lk[0]} vs {lk[1]}); ridge shrinkage on the smaller new data, "
        f"different new-cohort licking and the rig / protocol all coincide with cohort and were not separated. "
        f"Cohort-specific filters gave no detectable held-out gain over the shared filter (morphine days): Active "
        f"{ho('DF_heldout_cohortspecific_vs_shared_Active', 'cohort-specific')}; Passive group (own PR) "
        f"{ho('DF_heldout_cohortspecific_vs_shared_Passive', 'cohort-specific')}.",
        f"[Held-out evidence, mouse level] morphine days: filters beat reward rate alone for held-out mice: Active "
        f"{ho('DF_heldout_filters_vs_rate_Active', 'filters')}; Passive group (own PR) "
        f"{ho('DF_heldout_filters_vs_rate_Passive', 'filters')}.",
        f"[Shape under other settings (audit H20)] the previous Passive-group drug filter keeps a band above 0 from 1.0 s "
        f"in {h20[0]} of {h20[1]} basis / window variants (PREV_new_methods/D04; also with ridge lambda 1: band {h20[4]}); in "
        f"the new cohort the band starts at 1.0 s in only {h20[2]} of {h20[3]} variants (FXD/D04, its own build; lambda 1: "
        f"{h20[5]}): the previous shape does not depend on the settings, the new one moves with them.",
        mk_en,
        "[Sources] COMBINED/C02_drugfilter/DF_drug_filters_with_bands.csv (curves); COMBINED/PI_ONE_COHORT_20261209/"
        "assays_models/tests.csv (DF_*); NEXT_LEVEL_20261207/COHORT_DIFF_EXPLAIN_20261209/EXPLANATION_KR.md.",
    ]
    notes_kr = [
        "[이 슬라이드] 멈춤 GLM (사용자의 이전 코호트 방법): lick 마다 그 뒤 pause (30 s 이상 lick 없음) 가 시작되나? 설명 변수 = 앞 "
        "900 s 의 방울과 lick 이력 (raised-cosine 8개, ridge λ 10). drug filter = 모르핀 날 (11-13, 17-18) 방울 filter − natural "
        "reward 날 (4-5, 14-16) 방울 filter: 0 보다 큼 = natural reward drop 뒤보다 모르핀 drop 뒤에 pause 가 더 많이 시작됨. "
        "6-10일은 안 씀 -> 쓰는 "
        "날 모두 두 그룹 자가 투여 (Passive 그룹 (own PR)). 두 코호트 처음 780 s (C02_drugfilter). 1-60 s lag 표시.",
        "[라벨] 탐색 분석; 모델 곡선 = 그룹 fit + 쥐 bootstrap 띠 (400), 봉인 규칙에서 쥐 단위 검정의 유일한 예외; family 검정과 "
        "filter 의 그룹 사이 검정 없음. family 그림이 없는 이유: filter 는 그룹 x 코호트마다 fit 하나 (봉인 규칙 4.5: 모델 곡선에는 "
        "family 검정 없음) 라서 짝지을 쥐별 / family 별 filter 값이 없음; 쥐 단위 증거는 쥐마다의 held-out AUC (아래).",
        f"[합친 모양] Passive 그룹 (own PR) 봉우리 {shape('DF_shape_Passive_pooled_peak')}; Active 봉우리 "
        f"{shape('DF_shape_Active_pooled_peak')}, Active dip {shape('DF_shape_Active_pooled_min')}.",
        f"[코호트별] Passive 그룹 이전 {shape('DF_shape_Passive_prev_peak')}; 새 {shape('DF_shape_Passive_new_peak')} - 새 띠는 "
        f"1-8 s 에서 0 위로 안 감. 새 − 이전 (Passive 그룹): {shape('DF_shape_Passive_new_minus_prev_min')} (띠가 0 아래). Active "
        f"처음 몇 초 봉우리 ('이전에 뚜렷, 새 코호트에서 약함' 은 Active 의 모양이 아니라서 제목이 Passive 그룹을 가리킴): 이전 "
        f"{shape('DF_shape_Active_prev_peak')}; 새 {shape('DF_shape_Active_new_peak')} - 새 코호트의 점 추정이 더 높지만 띠는 1-8 s "
        f"에서 0 위로 안 감. Active 음의 lobe 이전 {shape('DF_shape_Active_prev_min')}; 새 코호트는 음의 lobe 없음 (최소 "
        f"{shape('DF_shape_Active_new_min')}); 새 − 이전 (Active) {shape('DF_shape_Active_new_minus_prev_peak')} (띠가 0 위).",
        f"[코호트가 왜 다른가: 아직 못 가름] (COHORT_DIFF_EXPLAIN_20261209) 합친 곡선은 lick 이 더 많은 이전 코호트 쪽으로 기움 (Passive "
        f"그룹 모르핀 날 lick {lk[0]} vs {lk[1]}); 작은 새 자료의 ridge 수축, 새 코호트의 다른 lick 행동, rig / protocol 이 모두 코호트와 "
        f"겹쳐 나누지 못함. 코호트마다 filter 를 따로 주어도 모르핀 날에 held-out 쥐를 더 잘 맞히지 못함: Active "
        f"{ho_kr('DF_heldout_cohortspecific_vs_shared_Active', '코호트별 filter')}; Passive 그룹 (own PR) "
        f"{ho_kr('DF_heldout_cohortspecific_vs_shared_Passive', '코호트별 filter')}.",
        f"[held-out 증거, 쥐 단위] 모르핀 날: held-out 쥐에서 filter 가 reward rate 만보다 나음: Active "
        f"{ho_kr('DF_heldout_filters_vs_rate_Active', 'filter')}; Passive 그룹 (own PR) "
        f"{ho_kr('DF_heldout_filters_vs_rate_Passive', 'filter')}.",
        f"[다른 설정에서의 모양 (audit H20)] 이전 Passive 그룹 drug filter 는 basis / window 변형 {h20[1]}개 중 {h20[0]}개에서 "
        f"1.0 s 부터 띠가 0 위 (PREV_new_methods/D04; ridge λ 1 에서도 띠 {h20[4]}); 새 코호트는 {h20[3]}개 중 {h20[2]}개에서만 "
        f"띠가 1.0 s 에서 시작 (FXD/D04, 자체 build; λ 1: {h20[5]}) -> 이전 모양은 설정에 달리지 않고, 새 모양은 설정 따라 바뀜.",
        mk_kr,
        "[출처] COMBINED/C02_drugfilter/DF_drug_filters_with_bands.csv (곡선); COMBINED/PI_ONE_COHORT_20261209/assays_models/"
        "tests.csv (DF_*); NEXT_LEVEL_20261207/COHORT_DIFF_EXPLAIN_20261209/EXPLANATION_KR.md.",
    ]
    KD = lambda t, c: K(P_AM, {"test_id": t}, c)  # noqa: E731
    cl = [claim("previous Passive group early peak > 0 with a band above 0 at 1 s",
                f"N['{KD('DF_shape_Passive_prev_peak', 'value')}'] > 0"),
          claim("new Passive peak smaller than previous", f"N['{KD('DF_shape_Passive_new_peak', 'value')}'] < "
                f"N['{KD('DF_shape_Passive_prev_peak', 'value')}']"),
          claim("new Active: no dip (minimum above 0)", f"N['{KD('DF_shape_Active_new_min', 'value')}'] > 0"),
          claim("fix round 2: the Active early peak is higher (point estimate) in the new cohort, so the title names the "
                "Passive group", f"N['{KD('DF_shape_Active_new_peak', 'value')}'] > N['{KD('DF_shape_Active_prev_peak', 'value')}']"),
          claim("cohort-specific filters: no detectable held-out gain", f"N['{KD('DF_heldout_cohortspecific_vs_shared_Active', 'signrank_p')}'] >= 0.05 "
                f"and N['{KD('DF_heldout_cohortspecific_vs_shared_Passive', 'signrank_p')}'] >= 0.05")]
    assert "1.0-9.2" in band("DF_shape_Passive_prev_peak") and "1.0" not in band("DF_shape_Passive_new_peak").split("-")[0][:3]
    slide("B6", "stop / pause GLM drug-filter shape", f,
          "Pause model: after a morphine drop, compared with a natural-reward drop, mice paused more\n"
          "in the first seconds - clear in the previous cohort, weaker in the new cohort",
          "Why the new cohort is weaker is not settled: fewer licks, different licking and the rig all change with cohort.",
          "멈춤 모델: natural reward 방울과 비교해 모르핀 방울 뒤 처음 몇 초에 더 멈췄다 -\n이전 코호트에서 뚜렷하고, 새 코호트에서는 약하다",
          "새 코호트가 왜 약한지는 아직 못 가린다: lick 수, lick 행동, rig 가 모두 코호트와 함께 바뀐다.",
          notes_en, notes_kr, cl, [P_DF, P_AM, "NEXT_LEVEL_20261207/COHORT_DIFF_EXPLAIN_20261209/EXPLANATION_KR.md"])


# =============================================================================================== B7 stop-GLM readout
B7_PAIRS = ((11, 12), (12, 13), (13, 14), (14, 15), (15, 16), (16, 17), (17, 18))      # one-day pairs (13->14, 16->17 =
                                                                                        # the reward switches)


def b7_controls(P):
    """fix 1 (12-11, audit H05): the readout's one-day change for every day pair 11->12 ... 17->18 (the switches 13->14 and
    16->17 and the no-switch pairs), per mouse; Active vs Passive group = yoke-pair exact sign-flip of d (Active change -
    mean change of its Passive-group partners), each group's change vs 0 = exact signed-rank; the two switch pairs are
    asserted equal to the package's registered one-day rows (T3|14, T4|17). Writes tables_B/b7_control_pairs.csv."""
    ST = csv(P_SG).set_index("test_id")
    rows = []
    for a, b in B7_PAIRS:
        ch = (P[b] - P[a]).dropna()
        v = pd.Series({k: (float(ch[k]) if k in ch.index else np.nan) for k in S.MICE})
        fd = S.family_d(S.rv(v))
        pf, _ = S.signflip_exact(fd.d.values)
        rows.append(dict(pair=f"{a}->{b}", kind="between", effect=float(fd.d.mean()), n_pos=int((fd.d > 0).sum()),
                         n_neg=int((fd.d < 0).sum()), n=len(fd), p=float(pf)))
        for g in ("Active", "Passive"):
            x = np.array([float(ch[k]) for k in ch.index if S.GROUP[k] == g])
            r = S.signrank_exact(S.rv(x))
            rows.append(dict(pair=f"{a}->{b}", kind=f"within_{g}", effect=float(x.mean()), n_pos=int((x > 0).sum()),
                             n_neg=int((x < 0).sum()), n=len(x), p=float(r["p"])))
    T = pd.DataFrame(rows)
    for (a, b), tt in (((13, 14), "T3|14"), ((16, 17), "T4|17")):            # = the registered package rows
        for kind in ("between", "within_Active", "within_Passive"):
            r = T[(T.pair == f"{a}->{b}") & (T.kind == kind)].iloc[0]
            reg = ST.loc[f"postdrop_pause_0_10|{tt}|{kind}"]
            assert abs(r.p - float(reg.p_head)) < 1e-9 and abs(r.effect - float(reg.effect)) < 1e-9, (a, b, kind)
            assert r.n == int(reg.n) and r.n_pos == int(reg.n_pos), (a, b, kind)
    T.to_csv(TABS / "b7_control_pairs.csv", index=False)
    _CACHE.pop(P_B7C, None)
    return T


def b7():
    """B7 post-drop pause 0-10 s (pause GLM day readout), THE RULE: one value per mouse = its change at each transition
    (mean of the later days minus the reference day: T2 Active day 10 / Passive group day 5 -> days 11-13, T3 day 13 ->
    14-16, T4 day 16 -> 17-18), the yoke-pair line, group means; marks = Active vs Passive group on the change (black
    bracket, the registered 'later mean|between' test) and each group's change against 0 (coloured, 'within_*')"""
    sid = "B7"
    meas = "postdrop_pause_0_10"
    V = csv(P_SGV)
    FV = csv(P_SGF)
    ST = csv(P_SG).set_index("test_id")
    P = V.pivot_table(index="mouse_key", columns="day", values=meas, aggfunc="first")
    trs = [("T2", 10, 5, [11, 12, 13]), ("T3", 13, 13, [14, 15, 16]), ("T4", 16, 16, [17, 18])]
    vals = []
    for t, preA, preP, later in trs:
        ch = {}
        for k in S.MICE:
            pre = preA if S.GROUP[k] == "Active" else preP
            if k in P.index and pre in P.columns and np.isfinite(P.loc[k, pre]) and P.loc[k, later].notna().any():
                ch[k] = float(P.loc[k, later].mean() - P.loc[k, pre])
        vals.append(pd.Series(ch))
    for (t, *_), v in zip(trs, vals):                          # rule 4: = the registered family changes
        fd = S.family_d(S.rv(v.reindex(S.MICE)))
        f = FV[FV.test_id == f"{meas}|{t}|later mean|between"].set_index("family")
        assert sorted(fd.family) == sorted(f.index) and np.allclose(fd.set_index("family").d, f.d.reindex(fd.family), atol=1e-9)
    cats = ["d10 (A) / d5 (P)\n→ d11-13", "d13 →\nd14-16", "d16 →\nd17-18"]
    names = ["day 10 (Active) / day 5 (Passive group) -> days 11-13", "day 13 -> days 14-16", "day 16 -> days 17-18"]
    units = ["T2", "day 14", "day 17"]
    assert all(v.between(-0.85, 0.65).all() for v in vals)
    fig, axs = G.figure("post-drop pause 0-10 s, change\n(later days − reference day)", ylim=(-1.62, 1.24),
                        ybounds=(-0.8, 0.6), yticks=np.round(np.arange(-0.8, 0.61, 0.2), 1))
    # fix 1 (12-11): every value of the Passive group here is an own-PR day (reference day 5, days 11-18): own-PR legend,
    # as the minute slide with the same reference days (slide 10)
    G.use_own_pr_legend(fig)
    CT = b7_controls(P)
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 0.5, 1.5)                                       # fix 1: the switch the title names (13 -> 14-16)
        zero_line(ax)
        lays.append(G.draw(ax, pn, cats, vals, units))
    G.titles(axs, lays)
    placed = {}
    for ax, lay in zip(axs, lays):                                 # each group's change against 0
        for i, (t, *_) in enumerate(trs):
            for g in ("Active", "Passive"):
                tid = f"{meas}|{t}|later mean|within_{g}"
                pp, n = within_p(sid, lay, i, None, g, vals[i], {"kind": "sg_change", "measure": meas, "T": t},
                                 names[i], reg_want=float(ST.loc[tid, "p_head"]) if lay.panel == "both" else None,
                                 reg={"csv": P_SG, "where": {"test_id": tid}, "col": "p_head"} if lay.panel == "both" else None,
                                 kind="vs0", what="change inside the group vs 0")
                if n:
                    x = i - G.OFF if g == "Active" else i + G.OFF
                    placed.setdefault(lay.panel, []).append((x - 0.1, x + 0.1, mark_group(ax, lay, i, g, pp)))

    def reg_of(i, pn):
        if pn != "both":
            return None
        tid = f"{meas}|{trs[i][0]}|later mean|between"
        return float(ST.loc[tid, "p_head"]), {"csv": P_SG, "where": {"test_id": tid}, "col": "p_head"}

    mk = ap_marks(sid, axs, lays, vals, range(3), lambda i: {"kind": "sg_change", "measure": meas, "T": trs[i][0]},
                  reg_of, names)
    for (pn, i), (ax, lay, p) in mk.items():
        stars_c(ax, lay, i, p, floor_y=stack_floor(ax, placed.get(pn, []), i - G.OFF, i + G.OFF))
    r3, r4 = ST.loc[f"{meas}|T3|later mean|between"], ST.loc[f"{meas}|T4|later mean|between"]
    assert r3.effect > 0 and r4.effect < 0 and r3.n_pos == r3.n and r4.n_neg == r4.n - 1
    both = lays[2]
    assert both.means[(1, "Active")] > both.means[(1, "Passive")] and both.means[(2, "Active")] < both.means[(2, "Passive")]
    # fix 1 (12-11, audit H05): the label states the title's claim (the Passive group's fall after day 13); the one-day
    # no-switch pairs are in the notes
    w3 = ST.loc[f"{meas}|T3|later mean|within_Passive"]
    assert w3.effect < 0 and w3.p_head < 0.05
    lab_arrows(axs[2], f"day 13 → 14-16: Passive group\n(own PR) down in {kofn(w3.n_neg, w3.n)} mice", (1.25, -1.27),
               [G.tip(axs[2], both, 1, "below:Passive")], starts=[(1.25, -1.27)])
    key_fit(fig, G.sig_key(fig, "black: Active vs Passive group change, yoke-pair sign-flip; colour: change vs 0, Wilcoxon"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B7_stopglm_readout.png")
    # fix 1 (12-11, audit H05): the no-change control pairs, registered from this deck's table (check_B.py re-computes)
    C7 = lambda pr, kind, c, fm: R.c(P_B7C, {"pair": pr, "kind": kind}, c, fm)  # noqa: E731
    PL = {"11->12": "11→12", "12->13": "12→13", "13->14": "13→14 (switch)", "14->15": "14→15", "15->16": "15→16",
          "16->17": "16→17 (switch)", "17->18": "17→18"}
    PLK = {"11->12": "11→12", "12->13": "12→13", "13->14": "13→14 (전환)", "14->15": "14→15", "15->16": "15→16",
           "16->17": "16→17 (전환)", "17->18": "17→18"}
    ctl_en = (
        "[No-change control pairs (audit H05)] this readout as a one-day change for every day pair (computed here, "
        "tables_B/b7_control_pairs.csv, re-computed by check_B.py; the switch pairs = the package's day rows): Active − "
        "Passive group, yoke-pair exact sign-flip: " + "; ".join(
            f"{PL[pr]} d {C7(pr, 'between', 'effect', 'e')} ({C7(pr, 'between', 'n_pos', 'i')} of "
            f"{C7(pr, 'between', 'n', 'i')} A > P, p {C7(pr, 'between', 'p', 'p')})" for pr in PL)
        + ". Passive group (own PR), change vs 0: " + "; ".join(
            f"{PL[pr]} {C7(pr, 'within_Passive', 'effect', 'e')} ({C7(pr, 'within_Passive', 'n_pos', 'i')} of "
            f"{C7(pr, 'within_Passive', 'n', 'i')} up, p {C7(pr, 'within_Passive', 'p', 'p')})" for pr in PL)
        + ". Active: " + "; ".join(
            f"{PL[pr]} {C7(pr, 'within_Active', 'effect', 'e')} (p {C7(pr, 'within_Active', 'p', 'p')})" for pr in PL)
        + ". -> The Passive-group fall at 13→14 has no match among the no-switch pairs, but its rise at 16→17 has one at "
          "12→13, and the Active − Passive-group change also reached p < 0.05 at the no-switch pairs 12→13 and 14→15: of "
          "this readout only the Passive-group fall when morphine stopped is specific to a switch (exploratory, chosen "
          "after seeing several readouts).")
    ctl_kr = (
        "[변화 없는 날 대조 (audit H05)] 이 측정을 날 쌍마다 하루 변화로 (여기서 계산, tables_B/b7_control_pairs.csv, check_B.py 가 "
        "다시 계산; 전환 쌍 = 패키지의 날 행): Active − Passive 그룹, yoke pair 정확 sign-flip: " + "; ".join(
            f"{PLK[pr]} d {C7(pr, 'between', 'effect', 'e')} ({C7(pr, 'between', 'n', 'i')}개 중 "
            f"{C7(pr, 'between', 'n_pos', 'i')}개 A > P, p {C7(pr, 'between', 'p', 'p')})" for pr in PLK)
        + ". Passive 그룹 (own PR), 변화 vs 0: " + "; ".join(
            f"{PLK[pr]} {C7(pr, 'within_Passive', 'effect', 'e')} ({C7(pr, 'within_Passive', 'n', 'i')}마리 중 "
            f"{C7(pr, 'within_Passive', 'n_pos', 'i')}마리 증가, p {C7(pr, 'within_Passive', 'p', 'p')})" for pr in PLK)
        + ". Active: " + "; ".join(
            f"{PLK[pr]} {C7(pr, 'within_Active', 'effect', 'e')} (p {C7(pr, 'within_Active', 'p', 'p')})" for pr in PLK)
        + ". -> 13→14 의 Passive 그룹 감소는 전환 없는 쌍에 짝이 없지만, 16→17 의 증가는 12→13 에도 있고, Active − Passive 그룹 "
          "변화도 전환 없는 12→13 · 14→15 에서 p < 0.05: 이 측정에서 전환에 특이한 것은 모르핀이 끊길 때의 Passive 그룹 감소뿐 "
          "(탐색, 여러 측정을 본 뒤 고름).")
    mk_en, mk_kr = marks_note(sid, "Both cohorts = the registered 'later mean' tests above (between = yoke-pair sign-flip, "
                                   "within = Wilcoxon); cohort panels = these exact tests inside one cohort.",
                              "두 코호트 = 위의 등록된 'later mean' 검정 (between = yoke pair sign-flip, within = Wilcoxon); "
                              "코호트 칸 = 이 정확 검정을 한 코호트 안에서.")
    sid = lambda t, c, g: f"{meas}|{t}|later mean|{c if c != 'within' else 'within_' + g}"  # noqa: E731
    lines_en, lines_kr = [], []
    for t, nm, nm_kr in (("T2", "Yoked -> Equal Access (Active day 10, Passive group (own PR) day 5 -> days 11-13)",
                          "Yoked -> Equal Access (Active 10일, Passive 그룹 (own PR) 5일 -> 11-13일)"),
                         ("T3", "Equal Access -> Withdrawal (day 13 -> days 14-16)",
                          "Equal Access -> Withdrawal (13일 -> 14-16일)"),
                         ("T4", "Withdrawal -> Re-exposure (day 16 -> days 17-18)",
                          "Withdrawal -> Re-exposure (16일 -> 17-18일)")):
        lines_en.append(f"[{t} {nm}] family-paired: {fam_en('SG', sid(t, 'between', ''), '', 'A > P (change)')}; within "
                        f"Active {wit_en('SG', sid(t, 'within', 'Active'))}; within Passive group (own PR) "
                        f"{wit_en('SG', sid(t, 'within', 'Passive'))}.")
        # fix round 12-09: the KR tag carries the same day definitions as the EN tag
        lines_kr.append(f"[{t} {nm_kr}] family 짝: {fam_kr('SG', sid(t, 'between', ''), '', 'A > P (변화)')}; 그룹 안 Active "
                        f"{wit_kr('SG', sid(t, 'within', 'Active'))}; Passive 그룹 (own PR) {wit_kr('SG', sid(t, 'within', 'Passive'))}.")
    s4 = sid("T4", "between", "")
    # fix round 2 (12-10, ANALYSIS_RULES 4.6): T2 (days 11-13) and T3 (from day 13) are Equal Access comparisons too ->
    # the full star-11 line (Equal Access + Re-exposure, medians + family d + k of n + p) and the day-13 line
    s11e_, s11k_ = star11()
    # fix round 12-09 (statistics check): per-cohort direction of the family mean, read from family_values.csv
    s3_ = sid("T3", "between", "")
    k3 = R.c(P_SGF, {"test_id": s3_, "cohort": "new"}, "d", "i", agg="count_pos")
    n3 = R.c(P_SGF, {"test_id": s3_, "cohort": "new"}, "d", "i", agg="n")
    k4 = R.c(P_SGF, {"test_id": s4, "cohort": "new"}, "d", "i", agg="count_neg")
    n4 = R.c(P_SGF, {"test_id": s4, "cohort": "new"}, "d", "i", agg="n")
    notes_en = [
        "[This slide] One day-level readout of the pause GLM, chosen after its other readouts had been seen (exploratory; "
        "the other readouts are listed below): the share of drops (first 727 s) after which a "
        "pause (>= 30 s without a lick) starts within 10 s. Its family mean points the expected way in both cohorts at "
        f"both reward switches (new cohort {k3} of {n3} families at 13 -> 14-16, {k4} of {n4} at 16 -> 17-18); a "
        "4-family cohort alone cannot reach p < 0.05 with the exact sign-flip test, so neither cohort passes on its own. "
        "Figure: one point per mouse = its change (mean of the later days minus the pre day) at each transition; amber "
        "band = the switch off morphine (13 -> 14-16, the title's claim); family d = Active change - mean Passive-group change.",
        RULES_EN,
    ] + lines_en + [
        "[Reading] At 13 -> 14-16 the family difference is positive in both cohorts (Active up, Passive group (own PR) down); at "
        "16 -> 17-18 it is negative in both cohorts (the Passive group's post-drop pause share rises again; the Active change "
        "alone is not detectable). At T2 the family difference is carried by the previous cohort only (new cohort's mean opposite), so it "
        "is not claimed for both cohorts.",
        f"{s11e_} T3 starts from {star11_day(13)}. The share is per drop, but drop counts differ (T2 = Equal Access, "
        f"T4 = Re-exposure).",
        "[Other stop-GLM readouts] pauses / min, 5-23 s post-drop pausing, drug-filter push, morphine-pattern preference and "
        "reward-rate grip are in TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm (README one-line answers).",
        ctl_en,
        "[Related check] a day-by-day drug-filter check (I13 v3 deck) found the previous Passive-group 1-8 s peak falling as "
        "much at the no-change pair 11->12 as at 13->14, so a day-to-day change alone is not specific to the switch.",
        mk_en,
        "[Sources] COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/tests.csv (fixed tests, tie tolerance 1e-7; "
        "CHANGES.md), family_values.csv, mouse_day_values.csv.",
    ]
    notes_kr = [
        "[이 슬라이드] pause GLM 의 날 단위 측정 하나 - 다른 측정을 본 뒤에 고름 (탐색; 다른 측정은 아래): 방울 "
        "(처음 727 s) 뒤 10 s 안에 pause (lick 없이 30 s 이상) 가 시작한 비율. family 평균은 두 보상 전환에서 두 코호트 모두 "
        f"기대한 방향 (새 코호트: 13 -> 14-16 에서 family {n3}개 중 {k3}개, 16 -> 17-18 에서 {n4}개 중 {k4}개); family 4개 "
        "코호트 혼자서는 정확 sign-flip 으로 p < 0.05 에 닿을 수 없어, 어느 코호트도 혼자서는 통과하지 못함. 그림: 쥐마다 점 하나 = "
        "전환마다의 변화 (나중 날 평균 − 기준 날); 노란 띠 = 모르핀이 끊긴 전환 (13 -> 14-16, 제목의 주장); family d = Active 변화 − "
        "Passive 그룹 변화 평균.",
        RULES_KR,
    ] + lines_kr + [
        "[읽기] 13 -> 14-16 의 family 차이는 두 코호트 모두 양수 (Active 증가, Passive 그룹 (own PR) 감소); 16 -> 17-18 은 두 코호트 "
        "모두 음수 (Passive 그룹의 drop 직후 pause 비율이 다시 늘어남; Active 변화만으로는 차이 안 보임). T2 의 family 차이는 이전 코호트만 받침 (새 코호트 "
        "평균은 반대) -> 두 코호트 결과로 주장 안 함.",
        f"{s11k_} T3 의 기준 날 {star11_day(13, kr=True)}. 비율은 방울당이지만 방울 수가 다름 (T2 = Equal Access, "
        f"T4 = Re-exposure).",
        "[다른 pause GLM 측정] 분당 pause, 방울 뒤 5-23 s pause, drug-filter 밀림, 모르핀 패턴 선호, reward rate grip 은 "
        "TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm (README 한 줄 답).",
        ctl_kr,
        "[관련 점검] 날짜별 drug filter 점검 (I13 v3 덱) 에서는 이전 Passive 그룹 1-8 s 봉우리가 변화 없는 11->12 에서도 13->14 "
        "만큼 줄었으므로, 날마다의 변화만으로는 전환에 특이하다고 할 수 없음.",
        mk_kr,
        "[출처] COMBINED/TRANSITION_TRAJECTORIES_20261209/behaviour_stopglm/tests.csv (고친 검정, 동점 허용 1e-7; CHANGES.md), "
        "family_values.csv, mouse_day_values.csv.",
    ]
    KS = lambda t, c: K(P_SG, {"test_id": t}, c)  # noqa: E731
    b3_, b4_, b2_ = sid("T3", "between", ""), sid("T4", "between", ""), sid("T2", "between", "")
    cl = [claim("T3 family difference positive, headline + stratified p < 0.05, both cohorts positive",
                f"N['{KS(b3_, 'p_head')}'] < 0.05 and N['{KS(b3_, 'p_strat')}'] < 0.05 and N['{KS(b3_, 'effect_prev')}'] > 0 and "
                f"N['{KS(b3_, 'effect_new')}'] > 0"),
          claim("T4 family difference negative, both cohorts negative",
                f"N['{KS(b4_, 'p_head')}'] < 0.05 and N['{KS(b4_, 'p_strat')}'] < 0.05 and N['{KS(b4_, 'effect_prev')}'] < 0 and "
                f"N['{KS(b4_, 'effect_new')}'] < 0"),
          claim("T3 Passive down, T4 Passive up", f"N['{KS(sid('T3', 'within', 'Passive'), 'p_head')}'] < 0.05 and "
                f"N['{KS(sid('T4', 'within', 'Passive'), 'p_head')}'] < 0.05"),
          claim("T2 previous only (opposite signs)", f"N['{KS(b2_, 'effect_prev')}'] * N['{KS(b2_, 'effect_new')}'] < 0"),
          # fix 1 (12-11, audit H05): the title (Passive group down 13 -> 14-16) and the message / notes (the no-switch
          # pairs 12->13 and 14->15 also reach p < 0.05 for Active - Passive group; only 13->14 shows a Passive fall)
          claim("title: Passive group down after day 13 (later mean), Wilcoxon p < 0.05",
                f"N['{KS(sid('T3', 'within', 'Passive'), 'effect')}'] < 0 and N['{KS(sid('T3', 'within', 'Passive'), 'p_head')}'] < 0.05"),
          claim("message: the no-switch pairs 12->13 and 14->15 reach p < 0.05 for the Active - Passive group change",
                " and ".join(f"N['{K(P_B7C, {'pair': pr, 'kind': 'between'}, 'p')}'] < 0.05" for pr in ("12->13", "14->15"))),
          claim("notes: of the one-day pairs only 13->14 has a Passive-group fall with p < 0.05; 16->17 and 12->13 rises",
                " and ".join(f"not (N['{K(P_B7C, {'pair': f'{a}->{b}', 'kind': 'within_Passive'}, 'p')}'] < 0.05 and "
                             f"N['{K(P_B7C, {'pair': f'{a}->{b}', 'kind': 'within_Passive'}, 'effect')}'] < 0)"
                             for a, b in B7_PAIRS if (a, b) != (13, 14))
                + f" and N['{K(P_B7C, {'pair': '13->14', 'kind': 'within_Passive'}, 'p')}'] < 0.05"
                + f" and N['{K(P_B7C, {'pair': '13->14', 'kind': 'within_Passive'}, 'effect')}'] < 0"
                + f" and N['{K(P_B7C, {'pair': '12->13', 'kind': 'within_Passive'}, 'p')}'] < 0.05"
                + f" and N['{K(P_B7C, {'pair': '12->13', 'kind': 'within_Passive'}, 'effect')}'] > 0"),
          claim("new cohort: T3 every family positive, T4 all but one family negative (the notes' counts)",
                f"N['{K(P_SGF, {'test_id': s3_, 'cohort': 'new'}, 'd', 'count_pos')}'] == "
                f"N['{K(P_SGF, {'test_id': s3_, 'cohort': 'new'}, 'd', 'n')}'] and "
                f"N['{K(P_SGF, {'test_id': s4, 'cohort': 'new'}, 'd', 'count_neg')}'] == "
                f"N['{K(P_SGF, {'test_id': s4, 'cohort': 'new'}, 'd', 'n')}'] - 1")]
    # fix round 2 (12-10, S10): EN title in 2 lines - the 'flipped at both reward switches' clause is the message;
    # message with the minus sign (−) used on every other slide
    slide("B7", "stop-GLM day-level readout across the transitions", f,
          "Post-drop pause (0-10 s; pause GLM day readout): in the Passive group (own PR) it fell when\n"
          "morphine stopped (day 13 → 14-16)",
          "Exploratory readout; the Active − Passive-group (own PR) change was also detectable at the no-switch pairs 12→13 and 14→15.",
          "drop 직후 (0-10 s) pause (pause GLM 날 측정): Passive 그룹 (own PR) 은 모르핀이 끊기자\n줄었다 (13일 → 14-16일)",
          "탐색 측정; Active − Passive 그룹 (own PR) 변화는 전환 없는 12→13 · 14→15 에서도 보였다.",
          notes_en, notes_kr, cl, [P_SG, P_SGF, P_SGV, P_AM])


# =============================================================================================== B8/B9 decoders
def dec_vals(measure, model="main", prep="cohortz"):
    D = csv(P_DEV)
    return D[(D.measure == measure) & (D.model == model) & (D.prep == prep)][["mouse_key", "cohort", "group", "day", "value"]]


def dec_lines(ax, v, coh, days_A, days_P):
    for g, dd in (("Active", days_A), ("Passive", days_P)):
        vv = v[(v.cohort == coh) & (v.group == g) & v.day.isin(dd)]
        for mk, m in vv.groupby("mouse_key"):
            m = m.sort_values("day")
            for seg in _segments(m.day.values):
                mm = m[m.day.isin(seg)]
                ax.plot(mm.day, mm.value, color=GCOL[g], lw=0.8, alpha=0.28, zorder=2)
        med = vv.groupby("day").value.median()
        for seg in _segments(med.index.values):
            mm = med.loc[seg]
            ax.plot(mm.index, mm.values, color=GCOL[g], lw=3, marker=GMK[g], ms=6.5,
                    mfc="white" if coh == "new" else GCOL[g], mec=GCOL[g], mew=1.5, zorder=4)


def _segments(days):
    days = sorted(days)
    out, cur = [], [days[0]]
    for d in days[1:]:
        if d == cur[-1] + 1:
            cur.append(d)
        else:
            out.append(cur)
            cur = [d]
    out.append(cur)
    return out


def phase_bg(ax, ymax):
    ax.axvspan(5.5, 10.5, color="#EEEEEE", lw=0, zorder=0)
    ax.axvspan(13.5, 16.5, color="#DDDDDD", alpha=0.55, lw=0, zorder=0)


def b8():
    """B8 substance decoder P(morphine) (main model, cohort-z), THE RULE on the switch days 13 | 14 | 16 | 17: per mouse,
    the yoke-pair line, group means; marks = Active vs Passive group on each day (the registered level tests) and each
    group's change 13 -> 14 and 16 -> 17 (the registered change_d14 / change_d17 within tests, coloured brackets)"""
    sid = "B8"
    v = dec_vals("P_morphine_like")
    DT = csv(P_DE).set_index("test_id")
    days = [13, 14, 16, 17]
    lvl = {13: "T3", 14: "T3", 16: "T4", 17: "T4"}
    Pm = v.pivot_table(index="mouse_key", columns="day", values="value", aggfunc="first")
    vals = [Pm[d].dropna() for d in days]
    for d in (13, 16):                                             # the day is in two transitions: the same test
        alt = "T2" if d == 13 else "T3"
        assert abs(DT.loc[f"P_morphine_like|main|cohortz|{alt}|level_d{d}", "p_signflip"]
                   - DT.loc[f"P_morphine_like|main|cohortz|{lvl[d]}|level_d{d}", "p_signflip"]) < 1e-12
    cats = ["day 13\nmorphine", "day 14\nnatural\nreward", "day 16\nnatural\nreward", "day 17\nmorphine"]
    names = [f"day {d}" for d in days]
    units = [f"day {d}" for d in days]
    assert all(x.between(0, 1).all() for x in vals)
    fig, axs = G.figure("substance decoder:\nP(morphine)", ylim=(-0.7, 1.66), ybounds=(0, 1),
                        yticks=np.round(np.arange(0, 1.01, 0.2), 1))
    G.use_own_pr_legend(fig)                                       # glossary: only days 1-5 / 11-18 -> 'Passive group (own PR)'
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 2.5, 3.5)                                       # day 17: back on, weaker in the Passive group
        lays.append(G.draw(ax, pn, cats, vals, units))
        G.mean_line_gaps(ax, lays[-1])
    G.titles(axs, lays)
    for lay in lays:
        for i, d in enumerate(days):
            rows = v[v.day == d][["mouse_key", "group", "value"]]
            rule_pairs(lay, i, rows, "DE", f"P_morphine_like|main|cohortz|{lvl[d]}|level_d{d}")

    def reg_of(i, pn):
        if pn != "both":
            return None
        tid = f"P_morphine_like|main|cohortz|{lvl[days[i]]}|level_d{days[i]}"
        return float(DT.loc[tid, "p_signflip"]), {"csv": P_DE, "where": {"test_id": tid}, "col": "p_signflip"}

    mk = ap_marks(sid, axs, lays, vals, range(4), lambda i: {"kind": "de_level", "measure": "P_morphine_like",
                                                              "day": days[i]}, reg_of, names)
    placed = {}
    for (pn, i), (ax, lay, p) in mk.items():
        placed.setdefault(pn, []).append((i - G.OFF, i + G.OFF, stars_c(ax, lay, i, p)))
    for ax, lay in zip(axs, lays):                                 # the switch: off 13 -> 14, back on 16 -> 17
        for (i, j, tt) in ((0, 1, "T3|change_d14"), (2, 3, "T4|change_d17")):
            ch = (Pm[days[j]] - Pm[days[i]]).dropna()
            for g, a in (("Active", "A"), ("Passive", "P")):
                tid = f"P_morphine_like|main|cohortz|{tt}"
                pp, n = within_p(sid, lay, i, j, g, ch, {"kind": "de_change", "measure": "P_morphine_like",
                                                          "from": days[i], "to": days[j]},
                                 f"day {days[i]} -> day {days[j]}",
                                 reg_want=float(DT.loc[tid, f"p_wilcoxon_{a}"]) if lay.panel == "both" else None,
                                 reg={"csv": P_DE, "where": {"test_id": tid}, "col": f"p_wilcoxon_{a}"}
                                 if lay.panel == "both" else None, what="change inside the group")
                if not n:
                    continue
                sg = -1 if g == "Active" else 1
                x0, x1 = i + sg * G.OFF, j + sg * G.OFF
                art = stars_within_c(ax, lay, i, j, g, pp, floor_y=stack_floor(ax, placed.get(lay.panel, []), x0, x1))
                placed.setdefault(lay.panel, []).append((x0, x1, art))
    r17 = DT.loc["P_morphine_like|main|cohortz|T4|level_d17"]
    assert r17.n_pos == r17.n_families and r17.effect > 0
    both = lays[2]
    lab_arrows(axs[2], f"back on day 17, weaker in\nthe Passive group (own PR):\n"
                       f"{kofn(r17.n_pos, r17.n_families)} yoke pairs", (1.9, -0.37),
               [G.tip(axs[2], both, 3, frm="below")], starts=[(2.95, -0.37)])
    key_fit(fig, G.sig_key(fig, "black: Active vs Passive group, yoke-pair sign-flip; colour: change in a group, Wilcoxon"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B8_state_decoder.png")
    mk_en, mk_kr = marks_note(sid, "Both cohorts = the registered level tests (yoke-pair sign-flip) and change_d14 / "
                                   "change_d17 tests (Wilcoxon; the notes' switch tests use the day means 14-16 and 17-18); "
                                   "cohort panels = these exact tests inside one cohort.",
                              "두 코호트 = 등록된 level 검정 (yoke pair sign-flip) 과 change_d14 / change_d17 검정 (Wilcoxon; "
                              "노트의 전환 검정은 14-16 · 17-18일 평균을 씀); 코호트 칸 = 이 정확 검정을 한 코호트 안에서.")
    T = lambda s: f"P_morphine_like|{s}"  # noqa: E731
    GD = lambda s, c, fmt: R.c(P_DE, {"test_id": T(s)}, c, fmt)  # noqa: E731

    def wg(s, g, kr=False):
        a = g[0]
        up = "up" if not kr else "증가"
        n = GD(s, f"n_{a}", "i")
        if kr:
            return (f"{GD(s, f'mean_{a}', 'e')} (95 % CI {GD(s, f'lo_{a}', 'f2')} ~ {GD(s, f'hi_{a}', 'f2')}; {n}마리 중 "
                    f"{GD(s, f'up_{a}', 'i')}마리 {up}; signed-rank p {GD(s, f'p_wilcoxon_{a}', 'p')}; paired t({GD(s, f'df_{a}', 'i')}) = "
                    f"{GD(s, f't_{a}', 'f2')}, p {GD(s, f'p_t_{a}', 'p')}; 이질성 p {GD(s, f'p_het_{a}', 'p')}: 이전 "
                    f"{GD(s, f'mean_{a}_prev', 'e')}, 새 {GD(s, f'mean_{a}_new', 'e')})")
        return (f"{GD(s, f'mean_{a}', 'e')} (95 % CI {GD(s, f'lo_{a}', 'f2')} to {GD(s, f'hi_{a}', 'f2')}; {GD(s, f'up_{a}', 'i')} of "
                f"{n} mice up; signed-rank p {GD(s, f'p_wilcoxon_{a}', 'p')}; paired t({GD(s, f'df_{a}', 'i')}) = {GD(s, f't_{a}', 'f2')}, "
                f"p {GD(s, f'p_t_{a}', 'p')}; heterogeneity p {GD(s, f'p_het_{a}', 'p')}: previous {GD(s, f'mean_{a}_prev', 'e')}, new "
                f"{GD(s, f'mean_{a}_new', 'e')})")

    s17 = "main|cohortz|T4|level_d17"
    notes_en = [
        "[This slide] State decoder (stacking RF + SVM + LR), trained on the self-administration days of the other 21 mice "
        "(natural reward days 3-5, 14-16 vs morphine days 6-13, 17-18; Passive-group days 6-10 not used), leave-one-mouse-out, "
        "cohort-z fitted inside each fold; features = own behaviour + physiology without cumulative PR (32; RULES_v4). The "
        "Passive group has no own licks on days 6-10 (replay), so its days 6-10 are not scored by this model. Figure: the "
        "switch days 13, 14, 16 and 17, one point per mouse.",
        RULES_EN,
        f"[Switch on, day 5 -> 6-8, physiology-only model so both groups are scored] Active {wg('shared|cohortz|T1|change_mean', 'Active')}; "
        f"Passive group {wg('shared|cohortz|T1|change_mean', 'Passive')}.",
        f"[Switch off, day 13 -> 14-16] Active {wg('main|cohortz|T3|change_mean', 'Active')}; Passive group (own PR) "
        f"{wg('main|cohortz|T3|change_mean', 'Passive')}.",
        f"[Back on, day 16 -> 17-18] Active {wg('main|cohortz|T4|change_mean', 'Active')}; Passive group (own PR) "
        f"{wg('main|cohortz|T4|change_mean', 'Passive')}.",
        f"[One cohort, family-paired level] day 17: {fam_en('DE', T(s17))}; median Active {GD(s17, 'median_A', 'm')} vs Passive "
        f"group (own PR) {GD(s17, 'median_P', 'm')}; day 18: {fam_en('DE', T('main|cohortz|T4|level_d18'))}. Day 14: "
        f"{fam_en('DE', T('main|cohortz|T3|level_d14'))} (cohorts differ: the new cohort's Active mice stay higher on day 14).",
        f"[Physiology only (pupil, TI, TST, hot plate), day 16 -> 17-18; not drawn in this figure] Active "
        f"{wg('shared|cohortz|T4|change_mean', 'Active')}; Passive group (own PR) "
        f"{wg('shared|cohortz|T4|change_mean', 'Passive')} -> by physiology alone the Active return is clear "
        f"({GD('shared|cohortz|T4|change_mean', 'up_A', 'i')} of {GD('shared|cohortz|T4|change_mean', 'n_A', 'i')} mice); "
        f"the Passive group's return is not detectable.",
        f"[Star-11] drops are decoder inputs and Active mice earned more drops from day 11, so part of the day-17 gap may be "
        f"intake: {star11_day(17)}; the family pairing does not remove this intake difference.",
        mk_en,
        "[Sources] COMBINED/TRANSITION_TRAJECTORIES_20261209/decoders_efa/tests.csv (rules RULES_v4.md), mouse_day_values.csv.",
    ]
    notes_kr = [
        "[이 슬라이드] 상태 decoder (stacking RF + SVM + LR), 다른 21마리의 자가 투여 날로 학습 (natural reward 3-5, 14-16일 vs 모르핀 "
        "6-13, 17-18일; Passive 그룹 6-10일은 안 씀), 쥐 하나씩 빼기, cohort-z 는 fold 안에서; 특징 = 자기 행동 + 생리, 누적 PR 뺌 "
        "(32개; RULES_v4). Passive 그룹은 6-10일에 자기 lick 이 없어 (replay) 그 6-10일은 이 모델로 점수를 안 줌. 그림: "
        "전환 날 13, 14, 16, 17일, 쥐마다 점 하나.",
        RULES_KR,
        f"[켜짐, 5일 -> 6-8일, 생리 특징만 모델이라 두 그룹 모두 점수] Active {wg('shared|cohortz|T1|change_mean', 'Active', True)}; "
        f"Passive 그룹 {wg('shared|cohortz|T1|change_mean', 'Passive', True)}.",
        f"[꺼짐, 13일 -> 14-16일] Active {wg('main|cohortz|T3|change_mean', 'Active', True)}; Passive 그룹 (own PR) "
        f"{wg('main|cohortz|T3|change_mean', 'Passive', True)}.",
        f"[다시 켜짐, 16일 -> 17-18일] Active {wg('main|cohortz|T4|change_mean', 'Active', True)}; Passive 그룹 (own PR) "
        f"{wg('main|cohortz|T4|change_mean', 'Passive', True)}.",
        f"[한 코호트, family 짝 수준] 17일: {fam_kr('DE', T(s17))}; 중앙값 Active {GD(s17, 'median_A', 'm')} vs Passive 그룹 (own PR) "
        f"{GD(s17, 'median_P', 'm')}; 18일: {fam_kr('DE', T('main|cohortz|T4|level_d18'))}. 14일: {fam_kr('DE', T('main|cohortz|T3|level_d14'))} "
        f"(코호트가 다름: 새 코호트 Active 는 14일에 더 높게 남음).",
        f"[생리 특징만 (동공, TI, TST, hot plate), 16일 -> 17-18일; 이 그림에는 없음] Active "
        f"{wg('shared|cohortz|T4|change_mean', 'Active', True)}; Passive 그룹 (own PR) "
        f"{wg('shared|cohortz|T4|change_mean', 'Passive', True)} -> 생리만으로는 Active 의 복귀가 뚜렷하고 "
        f"({GD('shared|cohortz|T4|change_mean', 'n_A', 'i')}마리 중 {GD('shared|cohortz|T4|change_mean', 'up_A', 'i')}마리), "
        f"Passive 그룹의 복귀는 보이지 않음.",
        f"[★11] 방울은 decoder 입력이고 11일부터 Active 가 방울을 더 얻음 -> 17일 차이의 일부는 섭취량 차이일 수 있음: "
        f"{star11_day(17, kr=True)}; yoke pair는 이 섭취 차이를 없애지 않음.",
        mk_kr,
        "[출처] COMBINED/TRANSITION_TRAJECTORIES_20261209/decoders_efa/tests.csv (규칙 RULES_v4.md), mouse_day_values.csv.",
    ]
    KD = lambda s, c: K(P_DE, {"test_id": T(s)}, c)  # noqa: E731
    cl = [claim("on at day 6 in both groups (physiology model)", f"N['{KD('shared|cohortz|T1|change_mean', 'p_wilcoxon_A')}'] < 0.05 and "
                f"N['{KD('shared|cohortz|T1|change_mean', 'p_wilcoxon_P')}'] < 0.05 and N['{KD('shared|cohortz|T1|change_mean', 'mean_P')}'] > 0"),
          claim("off at day 14 in both groups, both cohorts", f"N['{KD('main|cohortz|T3|change_mean', 'p_wilcoxon_A')}'] < 0.05 and "
                f"N['{KD('main|cohortz|T3|change_mean', 'p_wilcoxon_P')}'] < 0.05 and N['{KD('main|cohortz|T3|change_mean', 'mean_A_new')}'] < 0 "
                f"and N['{KD('main|cohortz|T3|change_mean', 'mean_P_new')}'] < 0 and N['{KD('main|cohortz|T3|change_mean', 'mean_A_prev')}'] < 0 "
                f"and N['{KD('main|cohortz|T3|change_mean', 'mean_P_prev')}'] < 0"),
          claim("day 17 weaker in Passive group: every family, both cohorts", f"N['{KD(s17, 'p_signflip')}'] < 0.05 and "
                f"N['{KD(s17, 'p_strat')}'] < 0.05 and N['{KD(s17, 'n_pos')}'] == N['{KD(s17, 'n_families')}'] and "
                f"N['{KD(s17, 'effect_prev')}'] > 0 and N['{KD(s17, 'effect_new')}'] > 0"),
          claim("physiology only: Passive no detectable return", f"N['{KD('shared|cohortz|T4|change_mean', 'p_wilcoxon_P')}'] >= 0.05"),
          claim("physiology only: Active return clear in every mouse",
                f"N['{KD('shared|cohortz|T4|change_mean', 'p_wilcoxon_A')}'] < 0.05 and "
                f"N['{KD('shared|cohortz|T4|change_mean', 'up_A')}'] == N['{KD('shared|cohortz|T4|change_mean', 'n_A')}']")]
    # fix round 12-09: the message says what the figure shows (day-17 family panel); the physiology-only result moved
    # to the notes with the n.s. wording for the Passive group
    k17, n17 = F('DE', T(s17), 'kpos', 'i'), F('DE', T(s17), 'n', 'i')
    # fix round 2 (12-10, S10): EN title in 2 lines; KR wording nit ('방울이 decoder 입력이라 ... 섭취량 차이일 수 있다')
    slide("B8", "state decoder: morphine-like by day around the transitions", f,
          "Substance decoder P(morphine): off on day 14 and back on day 17 in both groups; the Passive group (own PR) "
          "came back weaker in every yoke pair",
          f"Day 17: Active − Passive-group gap above 0 in {k17} of {n17} yoke pairs; drops are decoder inputs, so part of it may "
          f"be intake.",
          "substance decoder P(morphine): 두 그룹 모두 14일에 꺼지고 17일에 다시 켜졌다;\n17일에는 모든 yoke pair 에서 "
          "Passive 그룹 (own PR) 이 더 약했다",
          f"17일: yoke pair {n17}개 중 {k17}개에서 Active 가 더 높음; drop 이 decoder 입력이라 일부는 섭취 차이일 수 있다.",
          notes_en, notes_kr, cl, [P_DE, P_DEV, P_BEH])


def b9():
    """B9 group decoder P(Active) (main model, cohort-z), THE RULE on day 5 and days 11-18 (the days both groups
    self-administer): per mouse, the yoke-pair line, group means; marks = Active vs Passive group per day (the registered
    level tests, BH over the 9 days: one question, 'on which days do the groups separate'); the addiction score (EFA, one
    held-out value per mouse, another measure) is the label box with its own registered mark"""
    sid = "B9"
    v = dec_vals("P_Active")
    DT = csv(P_DE).set_index("test_id")
    days = [5, 11, 12, 13, 14, 15, 16, 17, 18]
    trn = {5: "T2", 11: "T2", 12: "T2", 13: "T2", 14: "T3", 15: "T3", 16: "T3", 17: "T4", 18: "T4"}
    Pm = v.pivot_table(index="mouse_key", columns="day", values="value", aggfunc="first")
    vals = [Pm[d].dropna() for d in days]
    cats = [str(d) for d in days]
    names = [f"day {d}" for d in days]
    units = [f"day {d}" for d in days]
    assert all(x.between(0, 1).all() for x in vals)
    fig, axs = G.figure("group decoder:\nP(Active)", ylim=(-0.98, 1.38), ybounds=(0, 1),     # fix 1: room for the 6-line label
                        yticks=np.round(np.arange(0, 1.01, 0.2), 1), xlabel="day")
    G.use_own_pr_legend(fig)                                       # glossary: only days 1-5 / 11-18 -> 'Passive group (own PR)'
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 0.5, 3.5)                                       # days 11-13 (morphine, both self-administer)
        G.band(ax, 6.5, 8.5)                                       # days 17-18
        lays.append(G.draw(ax, pn, cats, vals, units))
        G.mean_line_gaps(ax, lays[-1])
    G.titles(axs, lays)
    for lay in lays:
        for i, d in enumerate(days):
            rule_pairs(lay, i, v[v.day == d][["mouse_key", "group", "value"]], "DE",
                       f"P_Active|main|cohortz|{trn[d]}|level_d{d}")
    for ax, lay in zip(axs, lays):                                 # one question over the 9 days: BH inside the panel
        raw = []
        for i, d in enumerate(days):
            p, n, _ = G.family_sign_flip(vals[i], lay.panel)
            tid = f"P_Active|main|cohortz|{trn[d]}|level_d{d}"
            if lay.panel == "both":
                assert abs(p - float(DT.loc[tid, "p_signflip"])) < 1e-9, (d, p)
            raw.append((i, d, p, n, tid))
        adj = bh([r[2] for r in raw])
        for (i, d, p, n, tid), pa in zip(raw, adj):
            if lay.panel == "both" and d == 5:
                q5 = pa                                            # fix 1: the reverse day-5 gap, named in the label
            add_mark(sid, lay.panel, i, names[i], "AvsP", "yoke-pair exact sign-flip", pa,
                     {"kind": "de_level", "measure": "P_Active", "day": d}, adj="BH", p_raw=p, n=n,
                     reg={"csv": P_DE, "where": {"test_id": tid}, "col": "p_signflip"} if lay.panel == "both" else None,
                     what="Active vs Passive group")
            stars_c(ax, lay, i, pa)
    lv = [DT.loc[f"P_Active|main|cohortz|{trn[d]}|level_d{d}"] for d in (11, 12, 13, 17, 18)]
    kmin = min(int(r.n_pos) for r in lv)
    assert all(r.effect > 0 for r in lv)
    both = lays[2]
    # the addiction score (EFA): another measure (0-100 points), so it is a line of the label with its registered mark
    asr = AM_T.loc["AS_fam_LOMO"]
    assert asr.k_pos == asr.n_families
    s_as = add_mark(sid, "both", "AS", "addiction score (EFA, held out)", "AvsP", "yoke-pair exact sign-flip",
                    float(asr.signflip_p), {"kind": "mv", "test_id": "AS_fam_LOMO"}, n=int(asr.n_families),
                    reg={"csv": P_AM, "where": {"test_id": "AS_fam_LOMO"}, "col": "signflip_p"}, drawn="label",
                    what="addiction score (label)")
    d5 = DT.loc["P_Active|main|cohortz|T2|level_d5"]
    assert d5.effect < 0 and G.sig_text(q5) != "ns"            # day 5, before morphine: Passive group higher
    lab_arrows(axs[2], f"Active higher on days\n11-13 and 17-18 (at least\n{kmin} yoke pairs a day); addiction\n"
                       f"score (EFA): {kofn(asr.k_pos, asr.n_families)} ({s_as});\nday 5 (before morphine):\n"
                       f"reverse, Passive group higher ({G.sig_text(q5)})", (4.0, -0.47),
               [G.tip(axs[2], both, 2, "below:Passive"), G.tip(axs[2], both, 8, "below:Passive")],
               starts=[(2.28, -0.47), (7.55, -0.47)])
    key_fit(fig, G.sig_key(fig, "Active vs Passive group, yoke-pair sign-flip, BH over the 9 days of a panel"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B9_group_decoder_addiction_score.png")
    dd = list(range(11, 19))                                       # the days of the notes' family-level list
    mk_en, mk_kr = marks_note(sid, "BH over the 9 day columns of each panel (one question: on which days the groups "
                                   "separate); the both-cohorts raw p = the registered level tests above; the addiction "
                                   "score mark (label) = its registered sign-flip p.",
                              "각 칸의 9개 날 칸에 BH (질문 하나: 어느 날 두 그룹이 갈리나); 두 코호트의 보정 전 p = 위의 등록된 "
                              "level 검정; addiction score 표시 (라벨) = 등록된 sign-flip p.")
    s11e9, s11k9 = star11()      # fix round 2 (12-10, ANALYSIS_RULES 4.6): the registered earned-drop numbers
    T = lambda d: f"P_Active|main|cohortz|{trn[d]}|level_d{d}"  # noqa: E731
    auc = lambda d: R.c(P_DE, {"test_id": T(d)}, "auc_pooled", "m")  # noqa: E731
    notes_en = [
        "[This slide] Figure: group decoder P(Active) (stacking RF + SVM + LR, 22-fold leave-one-mouse-out, cohort-z inside "
        "each fold, 32 own features WITHOUT cumulative PR; trained on days 3-5 and 11-18, when both groups self-administer) on "
        "day 5 and days 11-18, one point per mouse. Label: pooled addiction score (C02_multivariate EFA composite, each mouse "
        "held out, 22-fold). Both are built from PR / lick / "
        "drop changes, so they summarize the intake-linked phenotype and are NOT independent evidence for it.",
        RULES_EN,
        f"[Group decoder, family-paired level] " + " ".join(f"day {d}: {fam_en('DE', T(d))}, pooled AUC {auc(d)}." for d in dd),
        f"[Withdrawal, days 14-16] no detectable family separation by the headline sign-flip test on any of the three "
        f"days; but the cohort-stratified test is below 0.05 on day 16 (stratified p {F('DE', T(16), 'strat', 'p')}, "
        f"sign-flip p {F('DE', T(16), 'p', 'p')}), and day 14 differs between the cohorts (heterogeneity p "
        f"{F('DE', T(14), 'het', 'p')}: previous {F('DE', T(14), 'ep', 'e')}, new {F('DE', T(14), 'en', 'e')}). So "
        f"Withdrawal is reported only as 'no detectable family separation', not as a finding.",
        f"[Group decoder, Baseline day 5: the REVERSE direction] {fam_en('DE', 'P_Active|main|cohortz|T2|level_d5')} - "
        f"before any morphine the Passive group scores higher (sign-flip p below 0.05).",
        "[Shortcut check, RULES_v4] cumulative PR was removed (the Passive group has no own PR on days 6-10, so cumulative PR "
        "separates the groups by construction); with it, Withdrawal looked separated - the shortcut, not a Withdrawal signal.",
        f"[Addiction score, family-paired] {fam_en('AM', 'AS_fam_LOMO', 'points')}; without previous family 6 (6099 white "
        f"imputed after day 13): {fam_en('AM', 'AS_fam_LOMO_no_fam6', 'points')}.",
        s11e9 + " Drop features are decoder / score inputs, so part of every Equal Access / Re-exposure separation may be "
        "intake.",
        mk_en,
        "[Sources] COMBINED/TRANSITION_TRAJECTORIES_20261209/decoders_efa/tests.csv + mouse_day_values.csv (P_Active, main, "
        "cohortz); COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (AS_fam_LOMO*).",
    ]
    notes_kr = [
        "[이 슬라이드] 그림: 그룹 decoder P(Active) (stacking RF + SVM + LR, 22-fold 쥐 하나씩 빼기, fold 안 cohort-z, 누적 PR 을 뺀 "
        "자기 특징 32개; 두 그룹 모두 자가 투여하는 3-5, 11-18일로 학습) 의 5일과 11-18일, 쥐마다 점 하나. 라벨: 합친 addiction score "
        "(C02_multivariate EFA composite, 쥐마다 held-out, 22-fold). 둘 다 PR / lick / 방울 변화로 만들어서 섭취와 연결된 표현형을 "
        "요약할 뿐, 그 증거로 독립적이지 않음.",
        RULES_KR,
        f"[그룹 decoder, family 짝 수준] " + " ".join(f"{d}일: {fam_kr('DE', T(d))}, 합친 AUC {auc(d)}." for d in dd),
        f"[Withdrawal, 14-16일] 세 날 모두 headline sign-flip 검정으로는 family 분리가 보이지 않음; 다만 16일의 코호트 층화 "
        f"검정은 0.05 아래 (층화 p {F('DE', T(16), 'strat', 'p')}, sign-flip p {F('DE', T(16), 'p', 'p')}), 14일은 두 코호트가 "
        f"다름 (이질성 p {F('DE', T(14), 'het', 'p')}: 이전 {F('DE', T(14), 'ep', 'e')}, 새 {F('DE', T(14), 'en', 'e')}). 그래서 "
        f"Withdrawal 은 결과가 아니라 'family 분리 안 보임' 으로만 적음.",
        f"[그룹 decoder, Baseline 5일: 반대 방향] {fam_kr('DE', 'P_Active|main|cohortz|T2|level_d5')} - 모르핀 전에는 Passive "
        f"그룹이 더 높게 나옴 (sign-flip p 0.05 아래).",
        "[지름길 확인, RULES_v4] 누적 PR 을 뺌 (Passive 그룹은 6-10일에 자기 PR 이 없어 누적 PR 이 구성상 그룹을 가름); 넣으면 Withdrawal "
        "도 갈려 보였음 - 지름길 때문이지 Withdrawal 신호가 아님.",
        f"[addiction score, family 짝] {fam_kr('AM', 'AS_fam_LOMO', 'points')}; 이전 family 6 (6099 white, 13일 뒤 대체값) 빼고: "
        f"{fam_kr('AM', 'AS_fam_LOMO_no_fam6', 'points')}.",
        s11k9 + " 방울 특징이 decoder / score 입력이라 Equal Access / Re-exposure 분리의 일부는 섭취량 차이일 수 있음.",
        mk_kr,
        "[출처] COMBINED/TRANSITION_TRAJECTORIES_20261209/decoders_efa/tests.csv + mouse_day_values.csv (P_Active, main, cohortz); "
        "COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (AS_fam_LOMO*).",
    ]
    KD = lambda d, c: K(P_DE, {"test_id": T(d)}, c)  # noqa: E731
    cl = [claim("separate on days 11-13 and 17-18 (headline + stratified), both cohorts positive",
                " and ".join(f"N['{KD(d, 'p_signflip')}'] < 0.05 and N['{KD(d, 'p_strat')}'] < 0.05 and N['{KD(d, 'effect_prev')}'] > 0 "
                             f"and N['{KD(d, 'effect_new')}'] > 0" for d in (11, 12, 13, 17, 18))),
          claim("Withdrawal days: no Active-higher gap", " and ".join(f"N['{KD(d, 'p_signflip')}'] >= 0.05" for d in (14, 15, 16))),
          claim("addiction score: all 10 families, both cohorts", f"N['{KF('AM', 'AS_fam_LOMO', 'kpos')}'] == 10 and "
                f"N['{KF('AM', 'AS_fam_LOMO', 'p')}'] < 0.05 and N['{KF('AM', 'AS_fam_LOMO', 'kpp')}'] == 6 and "
                f"N['{KF('AM', 'AS_fam_LOMO', 'kpn')}'] == 4"),
          claim("notes: day 16 stratified p < 0.05 while the sign-flip is not; day 14 heterogeneity p < 0.05",
                f"N['{KD(16, 'p_strat')}'] < 0.05 and N['{KD(16, 'p_signflip')}'] >= 0.05 and N['{KD(14, 'p_het')}'] < 0.05"),
          claim("notes: Baseline day 5 reverse direction (Passive group higher), sign-flip p < 0.05",
                f"N['{K(P_DE, {'test_id': 'P_Active|main|cohortz|T2|level_d5'}, 'effect')}'] < 0 and "
                f"N['{K(P_DE, {'test_id': 'P_Active|main|cohortz|T2|level_d5'}, 'p_signflip')}'] < 0.05")]
    # fix round 12-09 (statistics check): the title names the two measures, claims only what holds (the morphine
    # self-administration days for the decoder; one held-out value per mouse for the addiction score) and no longer
    # states the n.s. Withdrawal result as a finding (notes: day-16 stratified p, reverse Baseline difference)
    slide("B9", "group decoder and EFA addiction score (not independent evidence)", f,
          "Group decoder: Active mice separated from their partners on every day both groups self-administered "
          "morphine; addiction score: all 10 yoke pairs",
          "They are built from the PR / lick / drop data themselves, so they restate the intake phenotype - not independent evidence.",
          "그룹 decoder 는 두 그룹이 모두 모르핀을 자가 투여한 모든 날에 Active 쥐를 짝과 갈랐고,\naddiction score 는 yoke pair 10개를 "
          "모두 갈랐다",
          "PR / lick / drop 자료로 만들어서 섭취 표현형을 다시 말할 뿐 - 독립 증거가 아니다.",
          notes_en, notes_kr, cl, [P_DE, P_DEV, P_AM, P_AMV])


# =============================================================================================== B10 mRPE
def b10():
    # fix round 12-09 (statistics check must_fix + readability check): no 'HELD / FAILED / WEAK' verdicts; the
    # held-out fit gets its mouse-level test (compute_B10.py: exact signed-rank per model, sealed rule 4.2)
    # v3 rule (12-11): the per-mouse held-out gain of each model over the 'no learning' null (pooled XA1 fit, Active mice
    # only: the Passive group has no own licks on the yoked days 6-10), three panels = that fit split by cohort + both;
    # marks = exact Wilcoxon signed-rank of the gains vs 0, BH over the 7 models of a panel (compute_B10.py); recovery
    # and the learning-rate asymmetry stay compact (one label; the notes)
    import compute_B10  # noqa: PLC0415
    compute_B10.main()
    _CACHE.pop(P_B10, None)
    sid = "B10"
    X = csv(P_X1C)
    B10 = csv(P_B10).set_index("model")
    xa = X[X.run == "pooled"]
    nl = xa[xa.model == "no learning"].set_index("mouse").heldout_negLL_days6_10
    TS = "today" + chr(39) + "s outcome"
    MODELS = [TS, "RPE2a", "mRPE", "RPE", "eMack", "RPEt-1", "PH"]
    assert list(B10.index) == MODELS, list(B10.index)
    MLAB = {TS: "instant\nswitch", "RPE2a": "RPE\n2α", "mRPE": "meta-\nRPE", "RPE": "RPE", "eMack": "eMack",
            "RPEt-1": "RPE\nt-1", "PH": "PH"}
    vals = []
    for m in MODELS:
        g = (nl - xa[xa.model == m].set_index("mouse").heldout_negLL_days6_10).round(9)   # > 0 = better than null
        assert all(k in S.MICE and S.GROUP[k] == "Active" for k in g.index), m
        vals.append(g)
    cats = [MLAB[m] for m in MODELS]
    names = [" ".join(MLAB[m].replace("-\n", "-").split()) for m in MODELS]      # fix 1: 'meta-RPE', not 'meta- RPE'
    assert all(v.between(-10, 22).all() for v in vals)
    fig, axs = G.figure("held-out negLL gain over\n'no learning' (days 6-10)", ylim=(-37, 32), ybounds=(-10, 20),
                        yticks=range(-10, 21, 10))
    # fix 1 (12-11, figures checker): Active mice only, no yoke-pair line -> a non-rule slide (make_pi NON_RULE); the
    # legend names only what is drawn (no Passive-group or yoke-pair item)
    for lg in list(fig.legends):
        lg.remove()
    hl = [Line2D([], [], ls="", marker=G.MK["Active"], ms=8.5, mfc=G.C["Active"], mec=G.C["Active"], mew=G.MEW_PREV),
          Line2D([], [], ls="", marker=G.MK["Active"], ms=8.5, mfc="white", mec=G.C["Active"], mew=G.MEW_NEW),
          Line2D([], [], color=G.C["Active"], lw=G.LW_BAR)]
    fig.legend(handles=hl, labels=["Active, previous", "Active, new", "Active mean (bar)"], loc="upper center",
               bbox_to_anchor=(0.5, 0.997), ncol=3, fontsize=G.FS["leg"], frameon=False, handletextpad=0.4,
               columnspacing=1.2, handlelength=1.5)
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, -0.5, 0.5)                                      # the instant switch (lowest summed held-out negLL)
        zero_line(ax)
        lays.append(G.draw(ax, pn, cats, vals, ["model"] * len(cats)))
        mean_lines_upto(ax, lays[-1], -1)                          # models are not an ordered axis: no mean line
        for tl in ax.get_xticklabels():                            # 7 model names in one panel: 10.5 pt (>= 10.5)
            tl.set_fontsize(10.5)
    subs = []
    for lay in lays:
        n = lay.counts[0][0]
        subs.append(f"{n} Active mice{' (one fit of both cohorts)' if lay.panel != 'both' else ''}"
                    if lay.panel != "both" else f"{n} Active mice, one fit")
    custom_titles(axs, subs)
    col = {"prev": "_prev", "new": "_new", "both": ""}
    for ax, lay in zip(axs, lays):
        raw = []
        for i, m in enumerate(MODELS):
            p, n, _ = G.within_signrank(vals[i], "Active", lay.panel)
            assert abs(p - float(B10.loc[m, f"p_signrank{col[lay.panel]}"])) < 1e-9, (m, lay.panel, p)
            raw.append(p)
        adj = bh(raw)
        for i, (m, p, pa) in enumerate(zip(MODELS, raw, adj)):
            assert abs(pa - float(B10.loc[m, f"p_bh{col[lay.panel]}"])) < 1e-9, (m, lay.panel, pa)
            add_mark(sid, lay.panel, i, names[i], "vs0", "exact Wilcoxon signed-rank", pa,
                     {"kind": "xa1_gain", "model": m}, group="Active", adj="BH", p_raw=p,
                     n=int(sum(1 for k in vals[i].index if lay.panel == "both" or S.COHORT[k] == lay.panel)),
                     reg={"csv": P_B10, "where": {"model": m}, "col": f"p_bh{col[lay.panel]}"},
                     what="held-out gain over no learning vs 0")
            mark_group(ax, lay, i, "Active", pa)
    kb_all = B10.loc[TS, "k_better"]
    assert all(int(B10.loc[m, "k_better"]) == int(kb_all) for m in MODELS) and (B10.p_bh >= 0.05).all()
    both = lays[2]
    lab_arrows(axs[2], f"every model better than 'no\nlearning' in {int(kb_all)} of {int(B10.loc[TS, 'n'])} mice; instant"
                       f"\nswitch as good as the learning\nmodels; none detectable after BH", (3.0, -25.0),
               [G.tip(axs[2], both, 0, "below:Active")], starts=[(0.9, -25.0)])
    rc = {nm: jload(rel)["confusion"]["Active"]["mRPE"].get("mRPE", 0.0) for nm, rel in
          (("prev", P_RECP), ("new", P_RECN), ("pooled", P_RECB))}
    assert rc["pooled"] < 0.005 and all(v < 0.5 for v in rc.values())
    G.label(axs[1], f"model recovery of meta-RPE:\nprevious {FMT['pct'](rc['prev'])} %, new {FMT['pct'](rc['new'])} %, "
                    f"both\n{FMT['pct'](rc['pooled'])} % (the plan needs ≥ 50 %)", (3.0, -25.0))
    key_fit(fig, G.sig_key(fig, "Active mice only: gain vs 0, exact Wilcoxon signed-rank, BH over the 7 models of a panel"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B10_mrpe_plain.png")
    kb = R.c(P_B10, {"model": "RPE"}, "k_better", "i")
    kbp = R.c(P_B10, {"model": "RPE"}, "k_better_prev", "i")
    npv = R.c(P_B10, {"model": "RPE"}, "n_prev", "i")
    kbn = R.c(P_B10, {"model": "RPE"}, "k_better_new", "i")
    nnw = R.c(P_B10, {"model": "RPE"}, "n_new", "i")
    nn_ = R.c(P_B10, {"model": "RPE"}, "n", "i")
    mk_en, mk_kr = marks_note(sid, "Active mice only (the Passive group has no own licks on days 6-10); one value per mouse "
                                   "= the pooled XA1 fit; BH over the 7 models of each panel; the recovery label = the m11 "
                                   "numbers in [Model recovery, m11] above.",
                              "Active 쥐만 (Passive 그룹은 6-10일에 자기 lick 이 없음); 쥐마다 값 하나 = 합친 XA1 fit; 각 칸의 "
                              "모델 7개에 BH; recovery 라벨 = 위의 [recovery, m11] 숫자.")
    J = lambda run, *p: R.j(P_X1J, [run] + list(p), "e")  # noqa: E731
    Ji = lambda run, *p: R.j(P_X1J, [run] + list(p), "i")  # noqa: E731
    TS = "today" + chr(39) + "s outcome"
    MODELS = [TS, "RPE2a", "mRPE", "RPE", "eMack", "RPEt-1", "PH"]
    MNAME = {TS: "instant switch", "RPE2a": "RPE 2α", "mRPE": "meta-RPE", "RPE": "RPE", "eMack": "eMack",
             "RPEt-1": "RPE t-1", "PH": "PH"}
    B = lambda m, c, fmt: R.c(P_B10, {"model": m}, c, fmt)  # noqa: E731
    srk = "; ".join(f"{MNAME[m]} {B(m, 'p_signrank', 'p')} (t p {B(m, 'p_t', 'p')}; {B(m, 'k_better', 'i')} of "
                    f"{B(m, 'n', 'i')} better)" for m in MODELS)
    sums = "; ".join(f"{MNAME[m]} {J('pooled', 'heldout_minus_null', m)}" for m in MODELS)
    rc = {nm: R.j(rel, ["confusion", "Active", "mRPE", "mRPE"], "pct", default=0.0)
          for nm, rel in (("prev", P_RECP), ("new", P_RECN), ("pooled", P_RECB))}
    rc2 = {nm: R.j(rel, ["confusion", "Active", "RPE2a", "RPE2a"], "pct", default=0.0)
           for nm, rel in (("prev", P_RECP), ("new", P_RECN), ("pooled", P_RECB))}
    # fix round 4 (12-10, truth should_fix on the message scope): only the mice simulated with the meta-RPE rule go
    # unrecognised; mice simulated with simple RPE are recognised (m11, same confusion matrices)
    rc1 = {nm: R.j(rel, ["confusion", "Active", "RPE", "RPE"], "pct", default=0.0)
           for nm, rel in (("prev", P_RECP), ("new", P_RECN), ("pooled", P_RECB))}
    # round 5 (12-10, final closure should_fix): meta-RPE-simulated mice are also read as simple RPE in the same m11
    # tables -> the fit leans toward simple RPE, so a good simple-RPE fit does not single out a simple rule
    rc3 = {nm: R.j(rel, ["confusion", "Active", "mRPE", "RPE"], "pct", default=0.0)
           for nm, rel in (("prev", P_RECP), ("new", P_RECN), ("pooled", P_RECB))}
    asv = {nm: R.j(rel, ["Active", "frac_a_minus_less_than_a_plus"], "m") for nm, rel in
           (("prev", P_ASYP), ("new", P_ASYN), ("pooled", P_ASYB))}
    am = {nm: (R.j(rel, ["Active", "full_fit", "a_minus"], "m"), R.j(rel, ["Active", "full_fit", "a_plus"], "m"))
          for nm, rel in (("prev", P_ASYP), ("new", P_ASYN))}
    X1n = lambda m, c: R.j(P_X1J, ["Nov2026", "day6_vs_day17", m, "day6_obs_minus_pred", c], "e")  # noqa: E731
    nc = lambda *p_, fm="m": R.j(P_NC6, ["pooled", "Active"] + list(p_), fm)  # noqa: E731
    ct = lambda c, fm: R.j(P_E8DC, ["cohort_term", "Active", "RPE2a", c], fm)  # noqa: E731
    x8 = lambda c, fm: R.j(P_X8, ["pooled_within_cohort_z", "lag", "Straub_WD", c], fm)  # noqa: E731
    ee = lambda coh, *p_, fm="m": R.j(P_E8E, ["day6_first_morphine_Active", coh] + list(p_), fm)  # noqa: E731
    qf = R.c(P_E8F, {"model": "RPE2a"}, "Q_leaving_day13", "f2", agg="mean")

    def h17(m, key="g_deg_start"):
        """fix 1 (12-11, audit H17): the calibrated p of the day-14 Active timing against each model's simulations"""
        return R.j(P_M15, ["Active", "models", m, "timing", key, "calibrated", "p"], "p")

    def h18(m):
        """fix 1 (12-11, audit H18): held-out negLL with the Dec-2025 rates (E8c) vs the new mice's own LOMO (E8b)"""
        return (R.j(P_E8C, ["heldout_negLL_total", "Active_P", m], "f2"), R.j(P_E8BL, ["Active", "total_test_negLL", m], "f2"))
    qn = R.c(P_E8F, {"model": "RPE2a"}, "Q_leaving_day13", "i", agg="n")
    notes_en = [
        "[mRPE terms] mRPE models fit each Active mouse's choice = a lick in a 30-s bin (p(lick), first 15 min): the mouse "
        "keeps a value Q of the drug it expects from the spout; after every drop Q moves toward the outcome (morphine 1 / "
        "natural reward 0) by a learning rate (RPE). meta-RPE = the learning rate itself follows the recent average error; "
        "RPE 2α = different learning rates for worse-than-expected (α−) and better-than-expected (α+) outcomes "
        "(learning-rate asymmetry: α− < α+); RPE t-1, PH (Pearce-Hall) and eMack are the other compared models; instant "
        "switch ('today's outcome' in the package) = no gradual learning, the expected value is 1 on morphine days and 0 on "
        "natural-reward days from the first bin (m04); no learning = the null: baseline and time-in-session terms only (b0 "
        "+ time; XA1 README).",
        "[Label] EXPLORATORY model work (MRPE E8a-E8f, XA1-XA8). Active mice only: the Passive group has no own licks on the "
        "yoked days (replay), so there is no yoke-pair test here; mouse = unit; model recovery is checked before any model "
        "is read (plan docs/12 section 8).",
        f"[Held-out yoked days 6-10, XA1; the figure] models fitted on days 11-18 were scored on the held-out days 6-10 "
        f"(held-out negLL minus no learning; negative = better; the figure draws these per-mouse values with the sign "
        f"flipped, no learning minus model, so up = better). One cohort (pooled fit, {nn_} Active mice): RPE "
        f"{J('pooled', 'heldout_minus_null', 'RPE')} summed, better in {kb} of {nn_} mice (previous {kbp} of {npv}, new "
        f"{kbn} of {nnw}: 9669 black and 9670 green2 are worse; the new gain is mostly 9669 green2), mouse-level exact "
        f"Wilcoxon signed-rank p {B('RPE', 'p_signrank', 'p')}, paired t p {B('RPE', 'p_t', 'p')} -> not detectable at the "
        f"mouse level. On the held-out yoked days the instant switch has the lowest summed held-out negLL (summed "
        f"{J('pooled', 'heldout_minus_null', TS)}, {B(TS, 'k_better', 'i')} of {nn_} mice, Wilcoxon p "
        f"{B(TS, 'p_signrank', 'p')}; the model ranks were not tested), so it fits as well as any learning model and a "
        f"better held-out negLL does not show learning.",
        f"[All models, one cohort pooled fit] summed held-out negLL minus no learning: {sums}. Mouse-level exact Wilcoxon "
        f"signed-rank p (paired t p): {srk}. Every model is better in {B(TS, 'k_better', 'i')} of {B(TS, 'n', 'i')} mice; "
        f"no model passes the paired t; "
        f"code/compute_B10.py -> tables_B/b10_heldout_mouse_tests.csv (re-computed in check_B.py).",
        f"[Previous / new cohort own fits, XA1] previous RPE {J('Dec2025', 'heldout_minus_null', 'RPE')} "
        f"({Ji('Dec2025', 'n_mice_better_than_null', 'RPE')} of 6 mice); new {J('Nov2026', 'heldout_minus_null', 'RPE')} "
        f"({Ji('Nov2026', 'n_mice_better_than_null', 'RPE')} of 4).",
        f"[Model recovery, m11; label of the new-cohort panel] meta-RPE recovery {rc['prev']} % (previous), {rc['new']} % "
        f"(new) and {rc['pooled']} % (one cohort) of 50 sets; the plan needs >= 50 % -> meta-RPE cannot be claimed with "
        f"any of the data. RPE 2α recovery {rc2['prev']} / {rc2['new']} / {rc2['pooled']} %. RPE recovery {rc1['prev']} / "
        f"{rc1['new']} / {rc1['pooled']} %, but {rc3['prev']} / {rc3['new']} / {rc3['pooled']} % of the meta-RPE data are "
        f"also classified as RPE (previous / new / one cohort): the fit leans toward RPE, so a good RPE fit does not show "
        f"which model fits best.",
        f"[Learning-rate asymmetry, m08 bootstrap; notes only] share of the bootstrap fits with α− < α+ (1,000 resamples of "
        f"the mice per group: m08_bootstrap_asymmetry.py, E8b README; the E8d one-cohort run uses this script too): previous "
        f"{asv['prev']}, new {asv['new']}, one cohort {asv['pooled']} (clear would be >= 0.95). Point fits: previous α− "
        f"{am['prev'][0]} (at its lower bound) < α+ {am['prev'][1]}; new α− {am['new'][0]} > α+ {am['new'][1]} (direction "
        f"unclear). XA4 verdict: 'write it more weakly' (noise-aware hierarchical P below 0.95).",
        f"[Other mRPE results, exploratory] NC2-06 (both cohorts, 10 Active mice): the switch morphine -> natural reward "
        f"ends later than the reverse (per-mouse sigmoid midpoints {nc('per_mouse', 'deg_mid_mean')} vs "
        f"{nc('per_mouse', 'enh_mid_mean')} trials, {nc('per_mouse', 'n_deg_later', fm='i')} of {nc('n', fm='i')} later, "
        f"paired t p {nc('per_mouse', 'p_t', fm='p')}, uncorrected). E8d (the cohorts pooled): the Active RPE 2α fit needs "
        f"cohort-specific learning rates (ΔBIC {ct('dBIC_cohort_specific_minus_shared', 'e')}, likelihood ratio "
        f"{ct('LR_2dnegLL', 'f2')}); the pooled LOMO best model is RPE t-1. XA1 (new cohort): models fitted on days 11-18 "
        f"over-predict the day-6 rise (observed {X1n('RPE2a', 'mean_a')} vs predicted {X1n('RPE2a', 'mean_b')} (RPE 2α) to "
        f"{X1n('mRPE', 'mean_b')} (meta-RPE)), so something beyond the value Q is needed. XA8: the P1 lag is not related to "
        f"the intake / withdrawal measures (largest rho {x8('rho', 'f2')}, Straub in Withdrawal; Holm p {x8('p_holm', 'p')}). "
        f"E8f: on the TRAP day the RPE 2α value Q is {qf} in all {qn} mice, so a brain difference cannot be read as a model-"
        f"state difference. E8e (savings, new cohort): the Active lick rise is gradual on day 6 and at once on day 17 "
        f"(group-curve midpoint {ee('Nov2026', 'groupcurve', 'day6_mid')} vs {ee('Nov2026', 'groupcurve', 'day17_mid')} "
        f"trials; per mouse {ee('Nov2026', 'midpoint_per_mouse', 'paired', 'n_a_greater', fm='i')} of "
        f"{ee('Nov2026', 'midpoint_per_mouse', 'paired', 'n', fm='i')} later on day 6, Wilcoxon p "
        f"{ee('Nov2026', 'midpoint_per_mouse', 'paired', 'p_wilcoxon', fm='p')} = floor); previous cohort p "
        f"{ee('Dec2025', 'midpoint_per_mouse', 'paired', 'p_wilcoxon', fm='p')} (no detectable difference).",
        f"[Day-14 timing (audit H17, E8d m15, Active)] the Active group curve starts to fall at 30-s bin "
        f"{R.j(P_M15, ['Active', 'obs_timing', 'g_deg_start'], 'm')} ({R.j(P_M15, ['Active', 'obs_timing', 'g_deg_start'], 'm', scale=0.5)} "
        f"min), later than the simulations of every model (calibrated p: instant switch {h17(TS)}, RPE {h17('RPE')}, RPE 2α "
        f"{h17('RPE2a')}, meta-RPE {h17('mRPE')}); per mouse the starts lie inside the simulated range (calibrated p "
        f"{h17(TS, 'deg_start_pm_mean')} / {h17('RPE', 'deg_start_pm_mean')} / {h17('RPE2a', 'deg_start_pm_mean')} / "
        f"{h17('mRPE', 'deg_start_pm_mean')}), so no model is rejected (rule 14).",
        f"[Dec-2025 learning rates on the new mice (audit H18, E8c)] held-out negLL of the new Active mice with the previous "
        f"cohort's rates: RPE {h18('RPE')[0]}, RPE 2α {h18('RPE2a')[0]}, meta-RPE {h18('mRPE')[0]}, vs their own "
        f"leave-one-mouse-out fits {h18('RPE')[1]} / {h18('RPE2a')[1]} / {h18('mRPE')[1]} (E8b m11_lomo_cv.json): the "
        f"previous cohort's learning rates do not transfer (lower is better).",
        "[What this means] These data cannot tell which mRPE model fits best: meta-RPE is not recovered, and on the held-out "
        "yoked days the instant switch fits as well as any learning model. The strongest transition result is behavioural "
        "(bout starts / min reverse at 13->14 and 16->17; slide 22), not the model. The pre-registered S2 result is quoted "
        "on slide 12 as registered.",
        mk_en,
        "[Sources] MRPE/XA1/xa1_days6to10.json + xa1_heldout_negll.csv; MRPE/ref_dec2025, E8b/data, E8d/data "
        "(m11_group_recovery.json, m08_bootstrap_asymmetry.json); MRPE/NC2-06/nc2_06_midpoints.json, "
        "E8d/e8d_cohort_term.json, XA8/xa8_lag_covariates.json, E8f/e8f_day13_model_state.csv, E8e/e8e_extensions.json; "
        "tables_B/b10_heldout_mouse_tests.csv; model names: MRPE/XA1/README.md and "
        "tools/mrpe_hjort2026/project/m04_fit_user_data.py.",
    ]
    MNAME_KR = MNAME
    srk_kr = "; ".join(f"{MNAME_KR[m]} {B(m, 'p_signrank', 'p')} (t p {B(m, 'p_t', 'p')}; {B(m, 'n', 'i')}마리 중 "
                       f"{B(m, 'k_better', 'i')} 나음)" for m in MODELS)
    sums_kr = "; ".join(f"{MNAME_KR[m]} {J('pooled', 'heldout_minus_null', m)}" for m in MODELS)
    notes_kr = [
        "[mRPE 용어] mRPE 모델은 Active 쥐마다 선택 = 30-s bin 의 lick (p(lick), 처음 15분) 을 맞춤: 쥐가 spout 에서 기대하는 약의 "
        "값 Q 를 가지고, drop 마다 Q 가 결과 (모르핀 1 / natural reward 0) 쪽으로 학습률만큼 움직임 (RPE). meta-RPE = 학습률 자체가 "
        "최근 평균 오류를 따름; RPE 2α = 기대보다 나쁠 때 (α−) 와 좋을 때 (α+) 학습률이 다름 (학습률 비대칭: α− < α+); RPE t-1, PH "
        "(Pearce-Hall), eMack = 다른 비교 모델; instant switch (패키지의 'today's outcome') = 점진 학습 없음, 기대값이 첫 bin 부터 모르핀 "
        "날 1, natural reward 날 0 (m04); no learning = null: 기준선과 세션 안 시간 항만 (b0 + 시간; XA1 README).",
        "[라벨] 탐색 모델 분석 (MRPE E8a-E8f, XA1-XA8). Active 쥐만: Passive 그룹은 yoked 날에 자기 lick 이 없어 (replay) yoke pair "
        "검정 없음; 쥐 = 단위; 모델을 읽기 전에 model recovery 를 먼저 확인 (계획 docs/12 8절).",
        f"[held-out yoked 6-10일, XA1; 그림] 11-18일로 맞춘 모델을 held-out 6-10일에 점수 매김 (held-out negLL − no learning; 음수 = "
        f"나음; 그림은 이 쥐별 값의 부호를 바꿔 그림, 곧 no learning − 모델이라 위 = 나음). 한 코호트 (합친 fit, Active {nn_}마리): RPE "
        f"합 {J('pooled', 'heldout_minus_null', 'RPE')}, {nn_}마리 중 {kb}마리에서 나음 (이전 {npv}마리 중 {kbp}, 새 {nnw}마리 중 "
        f"{kbn}: 9669 black 과 9670 green2 는 더 나쁨; 새 코호트 이득은 대부분 9669 green2), 쥐 단위 정확 Wilcoxon signed-rank p "
        f"{B('RPE', 'p_signrank', 'p')}, paired t p {B('RPE', 'p_t', 'p')} -> 쥐 단위로는 보이지 않음. held-out yoked 날은 instant "
        f"switch 의 held-out negLL 합이 가장 낮음 (합 {J('pooled', 'heldout_minus_null', TS)}, {nn_}마리 중 {B(TS, 'k_better', 'i')}마리, "
        f"Wilcoxon p {B(TS, 'p_signrank', 'p')}; 모델 순위는 검정 안 함) -> 어느 학습 모델만큼 잘 맞고, held-out negLL 이 낫다고 학습을 "
        f"보여 주는 것은 아님.",
        f"[모든 모델, 한 코호트 합친 fit] held-out negLL 합 − no learning: {sums_kr}. 쥐 단위 정확 Wilcoxon signed-rank p (paired t "
        f"p): {srk_kr}. 모든 모델이 {B(TS, 'n', 'i')}마리 중 {B(TS, 'k_better', 'i')}마리에서 나음; paired t 를 넘는 모델 없음; "
        f"code/compute_B10.py -> "
        f"tables_B/b10_heldout_mouse_tests.csv (check_B.py 가 다시 계산).",
        f"[이전 / 새 코호트 각자 fit, XA1] 이전 RPE {J('Dec2025', 'heldout_minus_null', 'RPE')} "
        f"(6마리 중 {Ji('Dec2025', 'n_mice_better_than_null', 'RPE')}); 새 {J('Nov2026', 'heldout_minus_null', 'RPE')} "
        f"(4마리 중 {Ji('Nov2026', 'n_mice_better_than_null', 'RPE')}).",
        f"[recovery, m11; 새 코호트 칸의 라벨] meta-RPE recovery: 이전 {rc['prev']} %, 새 {rc['new']} %, 한 코호트 {rc['pooled']} % "
        f"(50 세트); 계획 기준 50 % 이상 -> 어느 자료로도 meta-RPE 를 주장할 수 없음. RPE 2α recovery {rc2['prev']} / {rc2['new']} / "
        f"{rc2['pooled']} %. RPE recovery {rc1['prev']} / {rc1['new']} / {rc1['pooled']} % 이지만, meta-RPE 자료도 {rc3['prev']} / "
        f"{rc3['new']} / {rc3['pooled']} % 가 RPE 로 분류됨 (이전 / 새 / 한 코호트): fit 이 RPE 쪽으로 기울어 있어서, RPE 가 잘 맞아도 "
        f"어떤 모델이 가장 잘 맞는지 보여 주지 않음.",
        f"[학습률 비대칭, m08 bootstrap; 노트에만] α− < α+ 인 bootstrap fit 의 비율 (그룹마다 쥐를 1,000번 다시 뽑음: "
        f"m08_bootstrap_asymmetry.py, E8b README; E8d 한 코호트 실행도 이 스크립트): 이전 {asv['prev']}, 새 {asv['new']}, 한 코호트 "
        f"{asv['pooled']} (뚜렷하려면 0.95 이상). 점 추정: 이전 α− {am['prev'][0]} (하한에 붙음) < α+ {am['prev'][1]}; 새 α− "
        f"{am['new'][0]} > α+ {am['new'][1]} (방향 분명하지 않음). XA4 판정: '더 약하게 쓰기' (noise-aware 계층 P 가 0.95 아래).",
        f"[다른 mRPE 결과, 탐색] NC2-06 (두 코호트, Active 10마리): 모르핀 -> natural reward 전환이 반대보다 늦게 끝남 (쥐별 sigmoid "
        f"중간점 {nc('per_mouse', 'deg_mid_mean')} vs {nc('per_mouse', 'enh_mid_mean')} trial, {nc('n', fm='i')}마리 중 "
        f"{nc('per_mouse', 'n_deg_later', fm='i')}마리가 늦음, paired t p {nc('per_mouse', 'p_t', fm='p')}, 보정 없음). E8d (코호트 합침): "
        f"Active RPE 2α fit 에는 코호트별 학습률이 필요 (ΔBIC {ct('dBIC_cohort_specific_minus_shared', 'e')}, 우도비 "
        f"{ct('LR_2dnegLL', 'f2')}); 합친 LOMO 최선 모델은 RPE t-1. XA1 (새 코호트): 11-18일로 맞춘 모델은 6일 증가를 과대 예측 (관찰 "
        f"{X1n('RPE2a', 'mean_a')} vs 예측 {X1n('RPE2a', 'mean_b')} (RPE 2α) ~ {X1n('mRPE', 'mean_b')} (meta-RPE)) -> 가치 Q 밖의 "
        f"무언가가 필요. XA8: P1 lag 는 섭취 / 금단 측정과 관련 안 보임 (가장 큰 rho {x8('rho', 'f2')}, Withdrawal Straub; Holm p "
        f"{x8('p_holm', 'p')}). E8f: TRAP 날 RPE 2α 의 값 Q 가 {qn}마리 모두 {qf} -> 뇌 차이를 모델 상태 차이로 읽을 수 없음. E8e "
        f"(savings, 새 코호트): Active lick 증가가 6일에는 서서히, 17일에는 바로 (그룹 곡선 중간점 {ee('Nov2026', 'groupcurve', 'day6_mid')} "
        f"vs {ee('Nov2026', 'groupcurve', 'day17_mid')} trial; 쥐별 {ee('Nov2026', 'midpoint_per_mouse', 'paired', 'n', fm='i')}마리 중 "
        f"{ee('Nov2026', 'midpoint_per_mouse', 'paired', 'n_a_greater', fm='i')}마리가 6일에 늦음, Wilcoxon p "
        f"{ee('Nov2026', 'midpoint_per_mouse', 'paired', 'p_wilcoxon', fm='p')} = 바닥); 이전 코호트 p "
        f"{ee('Dec2025', 'midpoint_per_mouse', 'paired', 'p_wilcoxon', fm='p')} (차이 안 보임).",
        f"[14일 시점 (audit H17, E8d m15, Active)] Active 그룹 곡선은 30-s bin "
        f"{R.j(P_M15, ['Active', 'obs_timing', 'g_deg_start'], 'm')} ({R.j(P_M15, ['Active', 'obs_timing', 'g_deg_start'], 'm', scale=0.5)}"
        f"분) 에 줄기 시작해 모든 모델의 모의실험보다 늦음 (calibrated p: instant switch {h17(TS)}, RPE {h17('RPE')}, RPE 2α "
        f"{h17('RPE2a')}, meta-RPE {h17('mRPE')}); 쥐별 시작은 모의 범위 안 (calibrated p {h17(TS, 'deg_start_pm_mean')} / "
        f"{h17('RPE', 'deg_start_pm_mean')} / {h17('RPE2a', 'deg_start_pm_mean')} / {h17('mRPE', 'deg_start_pm_mean')}) -> 모델 기각 "
        f"아님 (rule 14).",
        f"[Dec-2025 학습률을 새 쥐에 (audit H18, E8c)] 이전 코호트 학습률로 본 새 Active 쥐의 held-out negLL: RPE {h18('RPE')[0]}, "
        f"RPE 2α {h18('RPE2a')[0]}, meta-RPE {h18('mRPE')[0]}, 새 쥐 자기 leave-one-mouse-out fit 은 {h18('RPE')[1]} / "
        f"{h18('RPE2a')[1]} / {h18('mRPE')[1]} (E8b m11_lomo_cv.json): 이전 코호트 학습률은 옮겨지지 않음 (낮을수록 좋음).",
        "[뜻] 이 자료로는 어떤 mRPE 모델이 가장 잘 맞는지 가를 수 없음: meta-RPE 가 recovery 되지 않고, held-out yoked 날은 instant "
        "switch 가 어느 학습 모델만큼 잘 맞음. 전환에서 가장 강한 결과는 모델이 아니라 행동 (13->14, 16->17 에서 분당 bout 시작이 반대로 "
        "바뀜; 22번 슬라이드). 사전 등록 S2 는 12번 슬라이드에 등록된 그대로 인용.",
        mk_kr,
        "[출처] MRPE/XA1/xa1_days6to10.json + xa1_heldout_negll.csv; MRPE/ref_dec2025, E8b/data, E8d/data (m11_group_recovery.json, "
        "m08_bootstrap_asymmetry.json); MRPE/NC2-06/nc2_06_midpoints.json, E8d/e8d_cohort_term.json, XA8/xa8_lag_covariates.json, "
        "E8f/e8f_day13_model_state.csv, E8e/e8e_extensions.json; tables_B/b10_heldout_mouse_tests.csv; 모델 이름: MRPE/XA1/README.md "
        "와 tools/mrpe_hjort2026/project/m04_fit_user_data.py.",
    ]
    Kj = lambda rel, path, sc=1.0: f"{rel}|{'/'.join(path)}|x{sc:g}"  # noqa: E731
    KB = lambda m, c: K(P_B10, {"model": m}, c)  # noqa: E731
    NK = lambda key: f"N[{key!r}]"  # noqa: E731  (repr: model names such as today's outcome hold an apostrophe)
    cl = [claim("held-out: pooled RPE better than null in 8 of 10 (= XA1's own count, asserted in compute_B10.py)",
                f"{NK(Kj(P_X1J, ['pooled', 'heldout_minus_null', 'RPE']))} < 0 and {NK(KB('RPE', 'k_better'))} == 8"),
          claim("held-out RPE: new cohort 2 of 4, previous 6 of 6",
                f"{NK(KB('RPE', 'k_better_new'))} == 2 and {NK(KB('RPE', 'n_new'))} == 4 and "
                f"{NK(KB('RPE', 'k_better_prev'))} == {NK(KB('RPE', 'n_prev'))} == 6"),
          claim("mouse-level: RPE not detectable (signed-rank and t p >= 0.05)",
                f"{NK(KB('RPE', 'p_signrank'))} >= 0.05 and {NK(KB('RPE', 'p_t'))} >= 0.05"),
          claim("no model passes the paired t", " and ".join(f"{NK(KB(m, 'p_t'))} >= 0.05" for m in MODELS)),
          claim("best held-out model = instant switch (no learning delay): lowest summed negLL",
                " and ".join(f"{NK(Kj(P_X1J, ['pooled', 'heldout_minus_null', TS]))} < "
                             f"{NK(Kj(P_X1J, ['pooled', 'heldout_minus_null', m]))}" for m in MODELS[1:])),
          claim("every model better in 8 of 10 mice", " and ".join(f"{NK(KB(m, 'k_better'))} == 8" for m in MODELS)),
          claim("meta-RPE recovery below 50 % everywhere, 0 % in one cohort", " and ".join(
              f"{NK(Kj(rel, ['confusion', 'Active', 'mRPE', 'mRPE']))} < 0.5" for rel in (P_RECP, P_RECN, P_RECB))
                + f" and {NK(Kj(P_RECB, ['confusion', 'Active', 'mRPE', 'mRPE']))} < 0.005"),
          # fix round 4 (12-10): the message names the rule-simulated (meta-RPE) mice; simple-RPE mice ARE recognised
          # round 5 (12-10): ... but meta-RPE mice are also read as simple RPE (>= 30 % in every fit) -> the fit leans to RPE
          claim("simple-RPE simulated mice recognised >= 50 % in all three fits, and meta-RPE simulated mice read as "
                "simple RPE >= 30 % in all three (the fit leans toward simple RPE)", " and ".join(
              [f"{NK(Kj(rel, ['confusion', 'Active', 'RPE', 'RPE']))} >= 0.5" for rel in (P_RECP, P_RECN, P_RECB)]
              + [f"{NK(Kj(rel, ['confusion', 'Active', 'mRPE', 'RPE']))} >= 0.3 - 1e-9" for rel in (P_RECP, P_RECN, P_RECB)])),
          claim("asymmetry clear only in previous", f"{NK(Kj(P_ASYP, ['Active', 'frac_a_minus_less_than_a_plus']))} >= 0.95 and "
                f"{NK(Kj(P_ASYN, ['Active', 'frac_a_minus_less_than_a_plus']))} < 0.95 and "
                f"{NK(Kj(P_ASYB, ['Active', 'frac_a_minus_less_than_a_plus']))} < 0.95")]
    # fix round 2 (12-10, S07): plain words on the slide; 'meta-RPE', 'RPE', 'instant switch' stay in the notes
    # fix round 3 (12-10): the two reference models get two different plain names (null = 'baseline + time only' on the
    # axis; instant switch = 'reacts at once to today's reward'); the KR message breaks after the comma (spec's own line)
    # fix round 4 (12-10, truth should_fix): 'Simulated learners' overstated the scope (simple-RPE mice are recognised)
    # -> 'Rule-simulated mice' = mice simulated with the learning rule (meta-RPE), as the panel and the KR message say
    slide("B10", "mRPE models (held-out yoked days, model recovery)", f,
          "mRPE models: these data cannot tell which model fits best",
          f"meta-RPE model recovery {rc['pooled']} % (one cohort); on the held-out yoked days the instant switch did as well "
          f"as any learning model.",
          "mRPE 모델: 이 자료로는 어떤 모델이 가장 잘 맞는지 가를 수 없다",
          f"meta-RPE recovery {rc['pooled']} % (한 코호트); held-out yoked 6-10일에는 instant switch 가 어느 학습 모델만큼 잘 "
          f"맞았다.",
          notes_en, notes_kr, cl, [P_X1J, P_X1C, P_RECP, P_RECN, P_RECB, P_ASYP, P_ASYN, P_ASYB, P_B10, P_NC6, P_E8DC,
                                   P_X8, P_E8F, P_E8E])


# =============================================================================================== B11 dose vs agency
def b11():
    """B11 DOSE_AGENCY, THE RULE: TI latency per mouse in Equal Access and Re-exposure (the B1 values), the yoke-pair
    line, group means; the dashed lines = the Active level that the dose alone predicts (mean over the yoke pairs of
    the Passive-group partners' TI + slope x the pair's drop difference), with the yoked-day slope b (lower) and the slope
    refitted inside Equal Access b_EA (upper). Marks = the pre-registered residual tests (gap left after the b
    prediction; yoke-pair exact sign-flip; both cohorts: P4 / P5 with Holm over 5; cohort panels: the same test inside
    one cohort, not pre-registered)"""
    sid = "B11"
    PF = csv(P_DAF)
    PS = csv(P_DAS)
    DT = csv(P_DA).set_index("test_id")
    tids = ["TI_fam_Equal Access", "TI_fam_Re-exposure"]
    phs = [("Equal Access", "Equal Access (11-13)", "P4"), ("Re-exposure", "Re-exposure (17-18)", "P5")]
    vals = [mv_s(t) for t in tids]
    cats = ["Equal\nAccess\nd11-13", "Re-ex-\nposure\nd17-18"]
    names = ["Equal Access d11-13", "Re-exposure d17-18"]
    units = ["Equal Access", "day 17"]
    assert all(v.between(0, 8).all() for v in vals)
    fig, axs = G.figure("TI latency (s)", ylim=(-5.4, 9.4), ybounds=(0, 8), yticks=range(0, 9, 2))
    G.use_own_pr_legend(fig)                                       # glossary: only days 1-5 / 11-18 -> 'Passive group (own PR)'
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        lays.append(G.draw(ax, pn, cats, vals, units))
    G.titles(axs, lays)
    for lay in lays:
        for i, t in enumerate(tids):
            rule_pairs(lay, i, mvals(t), "AM", t)
    act = {r.mouse_key: r.pair for r in S.FAM[S.FAM.group == "Active"].itertuples()}
    s0, s2 = "b (days 6-10, point estimate)", "b_EA (refitted on days 11-13, A12)"
    fam = {}
    for ph, phl, _ in phs:                                         # per yoke pair: mean over its days (DOSE_AGENCY)
        f = PF[PF.phase == ph].groupby(["family", "cohort"]).agg(
            P=("TI_Passive_mean_s", "mean"), pb=("pred_delta_s", "mean"), pe=("pred_delta_bEA_s", "mean"),
            res=("resid_s", "mean"), obs=("obs_delta_s", "mean")).reset_index()
        f["pair"] = f.family.map(act)
        assert f.pair.notna().all()
        fam[ph] = f
        for sname, c in ((s0, "pb"), (s2, "pe")):                  # = the registered mean predictions (both cohorts)
            want = float(PS[(PS.phase == phl) & (PS.slope_name == sname)].mean_pred_delta_s.iloc[0])
            assert abs(f[c].mean() - want) < 1e-9, (ph, sname)
    for ax, lay in zip(axs, lays):
        for i, (ph, phl, ptest) in enumerate(phs):
            f = fam[ph] if lay.panel == "both" else fam[ph][fam[ph].cohort == lay.panel]
            got = G.family_d(lay, i)                               # the drawn pair d = DOSE_AGENCY's observed gap
            assert all(abs(got[r.pair] - r.obs) < 1e-6 for r in f.itertuples()) and len(got) == len(f)
            for c, ls, colr in (("pb", (0, (4.5, 2.6)), G.INK2), ("pe", (0, (1.6, 1.8)), G.INK2)):
                y = float((f.P + f[c]).mean())
                ax.plot([i - 0.44, i + 0.44], [y, y], color=colr, lw=1.6, ls=ls, zorder=3.0, gid=f"data:pred:{c}")
            res = S.rv(f.res.to_numpy(float))
            p_raw, _ = S.signflip_exact(res)
            if lay.panel == "both":
                assert abs(p_raw - float(DT.loc[ptest, "p"])) < 1e-9, (ptest, p_raw)
                p_use, adj = float(DT.loc[ptest, "p_holm"]), "Holm"
                reg = {"csv": P_DA, "where": {"test_id": ptest}, "col": "p_holm"}
            else:
                p_use, adj, reg = p_raw, "", None
            add_mark(sid, lay.panel, i, names[i], "AvsP", "yoke-pair exact sign-flip of the gap left after b", p_use,
                     {"kind": "da_resid", "phase": ph}, adj=adj, p_raw=p_raw, reg=reg, n=len(res),
                     what="Active vs Passive group (residual)")
            stars_c(ax, lay, i, p_use)
    both = lays[2]
    yb, ye = float((fam["Equal Access"].P + fam["Equal Access"].pb).mean()), float(
        (fam["Equal Access"].P + fam["Equal Access"].pe).mean())
    assert ye > yb
    lab_arrows(axs[2], "Active level the dose alone predicts:\ndashed = dose slope b (days 6-10):\nalmost "
                       "none of the gap; dotted =\nb_EA (inside Equal Access): more", (0.5, -2.75),
               [(-0.1, yb - 0.08), (0.1, ye - 0.08)], starts=[(-0.1, -2.75), (0.1, -2.75)])
    key_fit(fig, G.sig_key(fig, "gap left after b, yoke-pair sign-flip; both cohorts: pre-registered, Holm over 5"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B11_dose_agency.png")
    slopes = [(s0, "", ""), ("b 95 % CI high (fixed slope)", "", ""), (s2, "", "")]    # the notes' three slopes
    mk_en, mk_kr = marks_note(sid, "Both cohorts = the pre-registered residual tests P4 / P5 (Holm over 5; they assume "
                                   "the yoked-day slope b is right); cohort panels = this exact test inside one cohort, "
                                   "not pre-registered. The dashed lines are the b and b_EA predictions of [Equal Access] / "
                                   "[Re-exposure] above, per panel.",
                              "두 코호트 = 사전 등록 남는 차이 검정 P4 / P5 (Holm 5개; 6-10일 기울기 b 가 맞다는 가정); 코호트 칸 = "
                              "이 정확 검정을 한 코호트 안에서, 사전 등록 아님. 점선 = 위 [Equal Access] / [Re-exposure] 의 b · "
                              "b_EA 예측, 칸마다.")
    T = lambda t, c, fmt: R.c(P_DA, {"test_id": t}, c, fmt)  # noqa: E731
    SS = lambda ph, s, c, fmt: R.c(P_DAS, {"phase": ph, "slope_name": s}, c, fmt)  # noqa: E731
    EA, RE = "Equal Access (11-13)", "Re-exposure (17-18)"
    s0, s1, s2 = (s for s, _, _ in slopes)
    GG = lambda ph, d, coh, c, fmt: R.c(P_DAG, {"phase": ph, "days": d, "cohorts": coh}, c, fmt)  # noqa: E731
    s11e_b11, s11k_b11 = star11()      # fix round 2 (12-10, ANALYSIS_RULES 4.6): the registered earned-drop line
    for ph_ in (EA, RE):               # the whole-session dose difference is the same on every slope row (asserted)
        assert PS[PS.phase == ph_].mean_delta_dose.nunique() == 1, ph_

    def pr_en(ph):
        return (f"observed {SS(ph, s0, 'mean_obs_delta_s', 'm')} s; predicted with b {SS(ph, s0, 'mean_pred_delta_s', 'm')} s "
                f"(95 % CI {SS(ph, s0, 'pred_ci_low', 'm')} to {SS(ph, s0, 'pred_ci_high', 'm')}), left {SS(ph, s0, 'mean_resid_s', 'm')} s "
                f"({SS(ph, s0, 'n_families_resid_pos', 'i')} of {SS(ph, s0, 'n_families', 'i')} families > 0); with b's upper "
                f"limit {SS(ph, s1, 'mean_pred_delta_s', 'm')} s (left {SS(ph, s1, 'mean_resid_s', 'm')}, "
                f"{SS(ph, s1, 'n_families_resid_pos', 'i')} of {SS(ph, s1, 'n_families', 'i')}); with b_EA "
                f"{SS(ph, s2, 'mean_pred_delta_s', 'm')} s (95 % CI {SS(ph, s2, 'pred_ci_low', 'm')} to {SS(ph, s2, 'pred_ci_high', 'm')}), "
                f"left {SS(ph, s2, 'mean_resid_s', 'm')} s ({SS(ph, s2, 'n_families_resid_pos', 'i')} of {SS(ph, s2, 'n_families', 'i')})")

    def pr_kr(ph):
        return (f"관측 {SS(ph, s0, 'mean_obs_delta_s', 'm')} s; b 로 예측 {SS(ph, s0, 'mean_pred_delta_s', 'm')} s (95 % CI "
                f"{SS(ph, s0, 'pred_ci_low', 'm')} ~ {SS(ph, s0, 'pred_ci_high', 'm')}), 남는 차이 {SS(ph, s0, 'mean_resid_s', 'm')} s "
                f"(family {SS(ph, s0, 'n_families', 'i')}개 중 {SS(ph, s0, 'n_families_resid_pos', 'i')}개 > 0); b 의 CI 상한으로 "
                f"{SS(ph, s1, 'mean_pred_delta_s', 'm')} s (남는 차이 {SS(ph, s1, 'mean_resid_s', 'm')}, {SS(ph, s1, 'n_families', 'i')}개 중 "
                f"{SS(ph, s1, 'n_families_resid_pos', 'i')}개); b_EA 로 {SS(ph, s2, 'mean_pred_delta_s', 'm')} s (95 % CI "
                f"{SS(ph, s2, 'pred_ci_low', 'm')} ~ {SS(ph, s2, 'pred_ci_high', 'm')}), 남는 차이 {SS(ph, s2, 'mean_resid_s', 'm')} s "
                f"({SS(ph, s2, 'n_families', 'i')}개 중 {SS(ph, s2, 'n_families_resid_pos', 'i')}개)")

    AMp = lambda t, c, fm: R.c(P_AM, {"test_id": t}, c, fm)  # noqa: E731  (deck v3, audit M12)
    m01 = m01_counts()
    notes_en = [
        "[This slide] DOSE_AGENCY: how much of the Active - Passive group TI gap (slide 31) is just the larger earned "
        "dose? The dose slope b (s of latency per drop) is measured on the yoked days 6-10, where the drops are matched inside "
        "each family in the analysed sessions, and then used to predict the later gap from the family drop difference. Pre-registered (DOSE_AGENCY/"
        "prereg.md + addendum 2026-12-08); results quoted as registered, Holm over 5 tests. "
        f"Dose here = drops in the WHOLE session (the DOSE_AGENCY pre-registered x; the new cohort's day 13 = its full 20 "
        f"min), not the first 780 s used on the other slides: mean family drop difference "
        f"{SS(EA, s0, 'mean_delta_dose', 'e')} (Equal Access) and {SS(RE, s0, 'mean_delta_dose', 'e')} (Re-exposure); in "
        f"the first 780 s {F('AM', 'drops_fam_Equal Access', 'eff', 'e')} and {F('AM', 'drops_fam_Re-exposure', 'eff', 'e')} "
        f"(star-11 below).",
        f"[The three slopes] b (days 6-10) = {T('P1', 'estimate', 'f2')} s / drop (95 % CI {T('P1', 'ci_low', 'f2')} to "
        f"{T('P1', 'ci_high', 'f2')}; DOSE_AGENCY P1 one-sided p {T('P1', 'p', 'p')}, Holm {T('P1', 'p_holm', 'p')}); its upper limit "
        f"{SS(EA, s1, 'slope_s_per_drop', 'f2')}; b_EA refitted inside Equal Access = {SS(EA, s2, 'slope_s_per_drop', 'f2')} s / drop "
        f"(descriptive). Group x drops on days 6-10 (DOSE_AGENCY P2): {T('P2', 'estimate', 'f2')} (95 % CI {T('P2', 'ci_low', 'f2')} to "
        f"{T('P2', 'ci_high', 'f2')}), p {T('P2', 'p', 'p')}. Placebo, natural-reward days (DOSE_AGENCY P3): {T('P3', 'estimate', 'f2')}, p "
        f"{T('P3', 'p', 'p')}.",
        f"[Equal Access] {pr_en(EA)}. [Re-exposure] {pr_en(RE)}.",
        f"[Stop rule] b's CI is wider than twice |b|, so the share explained by dose is 'undetermined'; the size of the gap left "
        f"over is uncertain too. Pre-registered residual tests: Equal Access (DOSE_AGENCY P4) {T('P4', 'estimate', 'm')} s, p "
        f"{T('P4', 'p', 'p')}, Holm {T('P4', 'p_holm', 'p')}; Re-exposure (DOSE_AGENCY P5) {T('P5', 'estimate', 'm')} s, p {T('P5', 'p', 'p')}, "
        f"Holm {T('P5', 'p_holm', 'p')} - these assume the yoked-day slope b is right.",
        f"[Per cohort, observed gap] Equal Access previous {GG('Equal Access', '11-13', 'prev', 'mean_obs_delta_s', 'm')} s vs new "
        f"{GG('Equal Access', '11-13', 'new', 'mean_obs_delta_s', 'm')} s; Re-exposure previous "
        f"{GG('Re-exposure', '17-18', 'prev', 'mean_obs_delta_s', 'm')} s vs new {GG('Re-exposure', '17-18', 'new', 'mean_obs_delta_s', 'm')} s "
        f"(previous day 13 alone {GG('Equal Access', '13', 'prev', 'mean_obs_delta_s', 'm')} s). The dashed lines in each panel "
        f"= the Passive-group partners' TI + b or b_EA times each yoke pair's drop difference, averaged over that panel's "
        f"pairs (re-plot).",
        f"[Previous day 13, a remark] the previous Active mice earned {AMp('drops_fam_day13', 'median_A_prev', 'm')} vs "
        f"{AMp('drops_fam_day13', 'median_P_prev', 'm')} drops (first 780 s, group medians) on day 13, but their TI showed "
        f"no detectable difference ({AMp('TI_fam_day13', 'median_A_prev', 'm')} vs {AMp('TI_fam_day13', 'median_P_prev', 'm')} "
        f"s; yoke-pair d {AMp('TI_fam_day13', 'mean_d_prev', 'e')} s, sign-flip p {AMp('TI_fam_day13', 'p_prev', 'p')}): an "
        f"observation against 'dose alone'.",
        f"[Replay exceptions (audit M01)] the drops are matched inside each yoke pair in the analysed sessions; DOSE_AGENCY's "
        f"dose also counts the drops of stopped replays, so 4 previous Passive-group mice were delivered more over days 6-10 "
        f"({m01_en(m01)}), and the cage-6100 day 10 replayed day 9's log (slide 5 notes); these delivered totals are used "
        f"(DOSE_AGENCY prereg).",
        "[Caution] the gap left over = days 6-10 history (earned vs delivered) + cumulative dose / tolerance after day 11, not "
        "present agency; b was measured at higher daily drop counts than the Passive group earned in Equal Access - if the "
        "slope is steeper at low doses, the dose share is underestimated.",
        s11e_b11,
        mk_en,
        "[Sources] NEXT_LEVEL_20261207/DOSE_AGENCY/tests.csv, prediction_by_slope.csv, predicted_vs_observed_family_day.csv, "
        "observed_gap_by_cohort.csv, onepage.md; COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv (drops_fam_*).",
    ]
    notes_kr = [
        "[이 슬라이드] DOSE_AGENCY: Active − Passive 그룹 꼬리 담금 차이 (31번 슬라이드) 가운데 얼마가 더 많이 얻은 양 때문인가? 양 기울기 "
        "b (방울당 지연 s) 를 분석한 세션에서 family 안 방울이 맞는 6-10일에 재고, family 방울 차이로 뒤의 차이를 예측함. 사전 등록 (DOSE_AGENCY/prereg.md + "
        "2026-12-08 addendum); 등록된 그대로 인용, 검정 5개 Holm. "
        f"여기서 양 = 세션 전체의 방울 (DOSE_AGENCY 사전 등록의 x; 새 코호트 13일은 20분 전체) 이고, 다른 슬라이드의 처음 780 s 가 "
        f"아님: family 방울 차이 평균 {SS(EA, s0, 'mean_delta_dose', 'e')} (Equal Access), "
        f"{SS(RE, s0, 'mean_delta_dose', 'e')} (Re-exposure); 처음 780 s 로는 {F('AM', 'drops_fam_Equal Access', 'eff', 'e')}, "
        f"{F('AM', 'drops_fam_Re-exposure', 'eff', 'e')} (아래 ★11).",
        f"[세 기울기] b (6-10일) = {T('P1', 'estimate', 'f2')} s / 방울 (95 % CI {T('P1', 'ci_low', 'f2')} ~ {T('P1', 'ci_high', 'f2')}; DOSE_AGENCY P1 "
        f"단측 p {T('P1', 'p', 'p')}, Holm {T('P1', 'p_holm', 'p')}); CI 상한 {SS(EA, s1, 'slope_s_per_drop', 'f2')}; Equal Access 안에서 다시 "
        f"맞춘 b_EA = {SS(EA, s2, 'slope_s_per_drop', 'f2')} s / 방울 (기술). 6-10일 그룹 x drop (DOSE_AGENCY P2): {T('P2', 'estimate', 'f2')} (95 % CI "
        f"{T('P2', 'ci_low', 'f2')} ~ {T('P2', 'ci_high', 'f2')}), p {T('P2', 'p', 'p')}. 위약, natural reward 날 (DOSE_AGENCY P3): "
        f"{T('P3', 'estimate', 'f2')}, p {T('P3', 'p', 'p')}.",
        f"[Equal Access] {pr_kr(EA)}. [Re-exposure] {pr_kr(RE)}.",
        f"[멈춤 규칙] b 의 CI 폭이 2|b| 보다 커서 양의 몫은 '정할 수 없음'; 남는 차이의 크기도 불확실. 사전 등록 남는 차이 검정: Equal Access "
        f"(DOSE_AGENCY P4) {T('P4', 'estimate', 'm')} s, p {T('P4', 'p', 'p')}, Holm {T('P4', 'p_holm', 'p')}; Re-exposure (DOSE_AGENCY P5) {T('P5', 'estimate', 'm')} s, "
        f"p {T('P5', 'p', 'p')}, Holm {T('P5', 'p_holm', 'p')} - 6-10일 기울기 b 가 맞다는 가정 위의 값.",
        f"[코호트별 관측 차이] Equal Access 이전 {GG('Equal Access', '11-13', 'prev', 'mean_obs_delta_s', 'm')} s vs 새 "
        f"{GG('Equal Access', '11-13', 'new', 'mean_obs_delta_s', 'm')} s; Re-exposure 이전 {GG('Re-exposure', '17-18', 'prev', 'mean_obs_delta_s', 'm')} s "
        f"vs 새 {GG('Re-exposure', '17-18', 'new', 'mean_obs_delta_s', 'm')} s (이전 13일만 {GG('Equal Access', '13', 'prev', 'mean_obs_delta_s', 'm')} s). "
        f"각 칸의 점선 = Passive 그룹 짝의 TI + b 또는 b_EA x yoke pair 마다의 방울 차이, 그 칸의 짝들로 평균 (다시 그림).",
        f"[이전 13일, 덧붙임] 이전 Active 쥐는 13일에 drop 을 {AMp('drops_fam_day13', 'median_A_prev', 'm')} vs "
        f"{AMp('drops_fam_day13', 'median_P_prev', 'm')} 개 (처음 780 s, 그룹 중앙값) 얻었지만 TI 는 차이 안 보임 "
        f"({AMp('TI_fam_day13', 'median_A_prev', 'm')} vs {AMp('TI_fam_day13', 'median_P_prev', 'm')} s; yoke pair d "
        f"{AMp('TI_fam_day13', 'mean_d_prev', 'e')} s, sign-flip p {AMp('TI_fam_day13', 'p_prev', 'p')}): '양만으로' 설명에 반대되는 "
        f"관찰.",
        f"[replay 예외 (audit M01)] 분석한 세션에서는 yoke pair 안 drop 이 맞음; DOSE_AGENCY 의 양은 멈춘 replay 의 drop 도 세므로 이전 "
        f"Passive 그룹 4마리가 6-10일에 더 받았고 ({m01_kr(m01)}), cage 6100 의 10일은 9일 log 를 replay 함 (5번 슬라이드 notes); "
        f"이 받은 합을 씀 (DOSE_AGENCY prereg).",
        "[주의] 남는 차이 = 6-10일 이력 (얻음 vs 받음) + 11일 뒤 누적 양 · 내성 (지금의 주체성 아님); b 는 Equal Access 에서 Passive 그룹이 얻은 "
        "것보다 많은 하루 방울 수에서 잰 값 - 적은 양에서 더 가파르면 양의 몫을 작게 잡음.",
        s11k_b11,
        mk_kr,
        "[출처] NEXT_LEVEL_20261207/DOSE_AGENCY/tests.csv, prediction_by_slope.csv, predicted_vs_observed_family_day.csv, "
        "observed_gap_by_cohort.csv, onepage.md; COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv (drops_fam_*).",
    ]
    KT = lambda t, c: K(P_DA, {"test_id": t}, c)  # noqa: E731
    KS_ = lambda ph, s, c: K(P_DAS, {"phase": ph, "slope_name": s}, c)  # noqa: E731
    cl = [claim("stop rule: b CI wider than 2|b| -> undetermined", f"(N['{KT('P1', 'ci_high')}'] - N['{KT('P1', 'ci_low')}']) > "
                f"2 * abs(N['{KT('P1', 'estimate')}'])"),
          claim("b_EA predicts much more than b", f"N['{KS_(EA, s2, 'mean_pred_delta_s')}'] > 5 * N['{KS_(EA, s0, 'mean_pred_delta_s')}']"),
          claim("P1 not detectable", f"N['{KT('P1', 'p')}'] >= 0.05")]
    slide("B11", "dose vs agency (DOSE_AGENCY)", f,
          "How much of the TI gap is just the larger earned dose cannot be determined yet",
          "The yoked-day dose slope b predicts almost none of the TI gap; b_EA (refitted inside Equal Access) predicts much "
          "more.",
          "TI 차이 가운데 더 많이 얻은 양의 몫은 아직 정할 수 없다",
          # merge 12-11 (KR readability rule S16): the particle '로는' sits directly on 'b' / 'b_EA' (make_pi KR_SPACED
          # now also lists 로는 / 으로는 / 로도 / 으로도)
          "yoked 날 양 기울기 b로는 TI 차이를 거의 예측하지 못하고, Equal Access 안에서 다시 구한 b_EA로는 훨씬 많이 예측한다.",
          notes_en, notes_kr, cl, [P_DA, P_DAS, P_DAF, P_DAG])


# =============================================================================================== B12 RE_PREDICT
def b12():
    """B12 RE_PREDICT, THE RULE where the estimate is a rank correlation INSIDE each group (the mice enter as ranks within
    cohort x group strata, so one point = one stratum, not one mouse): Active = red circle, Passive group = blue square,
    filled = previous, open = new (the grammar's markers and colours); both cohorts: the 4 strata + the registered
    per-group weighted mean (bar). No yoke-pair line (the question is within group, pairs are not compared) and no line
    across the columns (4 different predictors). Mark = the registered two-sided within-stratum permutation p of the
    pooled rho-bar (both cohorts); no per-cohort test was registered (the cohort panels have no mark)"""
    sid = "B12"
    RT = csv(P_RP).set_index("id")
    ids_ = ["A1_RE_V", "A1_RE_B", "A1_RE_D", "A1_RE_S"]
    cats = ["V\nEqual Access\nPR", "B\nBaseline\nPR", "D\nTI d5 − mean\nTI d14-16", "S\nTI d6 −\nTI d5"]
    names = ["V (Equal Access PR)", "B (Baseline PR)", "D (TI day 5 - mean TI days 14-16)", "S (TI day 6 - TI day 5)"]
    fig, axs = G.figure("rank correlation with\nRe-exposure PR (inside groups)", ylim=(-1.78, 1.5), ybounds=(-1, 1),
                        yticks=[-1, -0.5, 0, 0.5, 1], geom=dict(bottom=0.255))
    # fix 1 (12-11, figures checker): the legend names what is drawn (strata markers, the group bar, the pooled estimate
    # with its 95 % interval; no yoke-pair line is drawn, so no yoke-pair item) - a non-rule slide (make_pi NON_RULE)
    for lg in list(fig.legends):
        lg.remove()
    hl = []
    for g in ("Active", "Passive"):
        hl.append(Line2D([], [], ls="", marker=G.MK[g], ms=8.5, mfc=G.C[g], mec=G.C[g], mew=G.MEW_PREV))
        hl.append(Line2D([], [], ls="", marker=G.MK[g], ms=8.5, mfc="white", mec=G.C[g], mew=G.MEW_NEW))
    hl.append((Line2D([], [], color=G.C["Active"], lw=G.LW_BAR), Line2D([], [], color=G.C["Passive"], lw=G.LW_BAR)))
    hl.append(Line2D([], [], color=G.INK, lw=1.6, marker="_", ms=12, mew=3.2))
    # (marker words as the rule's legend; one marker = one cohort x group stratum here, said in the panel subtitles)
    lg = fig.legend(handles=hl, labels=["Active, previous", "Active, new", "Passive group, previous",
                                        "Passive group, new", "group mean (bar)", "pooled rho-bar ± 95 % CI"],
                    loc="upper center", bbox_to_anchor=(0.5, 0.997), ncol=6, fontsize=G.FS["leg"], frameon=False,
                    handletextpad=0.4, columnspacing=0.9, handlelength=1.5,
                    handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)})
    fig.canvas.draw()
    assert lg.get_window_extent().x1 <= fig.bbox.width - 4 and lg.get_window_extent().x0 >= 4, "B12 legend too wide"
    k = fig.dpi / 72.0
    subs = []
    for ax, pn in zip(axs, G.PANELS):
        zero_line(ax)
        cohs = ["prev", "new"] if pn == "both" else [pn]
        for i, m in enumerate(ids_):
            r = RT.loc[m]
            for g, sg in (("Active", -1), ("Passive", 1)):
                ys = []
                for c in cohs:
                    y = float(r[f"rho_{c}_{g}"])
                    ys.append(y)
                    new = c == "new"
                    off = 0.0 if len(cohs) == 1 else (-0.06 if c == "prev" else 0.06) * sg   # prev inward, new outward
                    ax.plot(i + sg * G.OFF + off, y, ls="", marker=G.MK[g], ms=G.MS, mfc="white" if new else G.C[g],
                            mec=G.C[g], mew=G.MEW_NEW if new else G.MEW_PREV, zorder=4.6 if new else 4.4,
                            gid=f"data:stratum:{c}_{g}")
                mbar = float(r[f"rho_bar_{g}"]) if pn == "both" else ys[0]
                ax.plot([i + sg * G.OFF - G.BAR, i + sg * G.OFF + G.BAR], [mbar, mbar], color=G.C[g], lw=G.LW_BAR,
                        solid_capstyle="butt", zorder=3.6, gid=f"data:meanbar:{g}")
        ax.set_xticks(range(4))
        ax.set_xticklabels(cats, fontsize=10.5, color=G.INK2, linespacing=1.05)
        ax.set_xlim(-0.6, 3.6)
        na = {c: int(RT.loc["A1_RE_V", f"n_{c}_Active"]) for c in ("prev", "new")}
        npp = {c: int(RT.loc["A1_RE_V", f"n_{c}_Passive"]) for c in ("prev", "new")}
        if pn == "both":
            subs.append(f"4 cohort x group strata\n({sum(na.values()) + sum(npp.values())} mice, ranks inside each)")
        else:
            subs.append(f"ranks inside each group\n({na[pn]} Active, {npp[pn]} Passive-group mice)")
    custom_titles(axs, subs)
    ax = axs[2]
    for i, m in enumerate(ids_):          # fix 1: the pooled rho-bar + its registered 95 % interval (black), both cohorts
        r = RT.loc[m]
        ax.plot([i, i], [float(r.ci_lo), float(r.ci_hi)], color=G.INK, lw=1.6, zorder=3.8, solid_capstyle="butt",
                gid="data:ci:pooled")
        ax.plot([i - 0.07, i + 0.07], [float(r.rho_bar), float(r.rho_bar)], color=G.INK, lw=3.2, zorder=3.9,
                solid_capstyle="butt", gid="data:ci:pooledbar")
    for i, m in enumerate(ids_):                                       # the registered pooled test (both cohorts)
        r = RT.loc[m]
        assert r.ci_lo < 0 < r.ci_hi and r.sided == "two-sided"
        add_mark(sid, "both", i, names[i], "column", "within-stratum permutation (two-sided)", float(r.p),
                 {"kind": "rp", "id": m}, n=int(r.n_total), reg={"csv": P_RP, "where": {"id": m}, "col": "p"},
                 what="pooled rank correlation (4 strata)")
        y_ = float(ax.transData.inverted().transform((0, clear_px(ax, i - 0.45, i + 0.45, 3.0)))[1])
        mark_at(ax, i, y_, float(r.p), what=m)
    s_ = RT.loc["A1_RE_S"]
    assert s_.rho_prev_Active * s_.rho_new_Active < 0 and s_.rho_prev_Passive * s_.rho_new_Passive < 0
    # fix 2 (12-11, closure): the arrow ran up the S column's own 95 % interval (x = 3) and hid its lower part -> it now
    # runs just right of the interval and ends at the side of the pooled bar
    lab_arrows(ax, "every 95 % interval (black)\nincludes 0; the cohorts point\nopposite ways (e.g. S)", (1.75, -1.32),
               [(3.10, float(s_.rho_bar))], starts=[(3.10, -1.32)])
    defs = ("D = within-cohort z of (TI day 5 − mean TI days 14-16): > 0 = shorter latency in Withdrawal = more pain "
            "sensitivity;   S = TI day 6 − TI day 5 (s): > 0 = longer latency on day 6 = analgesic effect")
    td = fig.text(0.5, 0.012, defs, ha="center", va="bottom", fontsize=10.5, color=G.INK2)
    key_fit(fig, td)
    key_fit(fig, G.sig_key(fig, "both cohorts: two-sided within-stratum permutation of the pooled rank correlation"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B12_re_predict.png")
    ms = [(i_, "") for i_ in ids_]                             # (id, label) pairs of the notes below
    mk_en, mk_kr = marks_note(sid, "One mark per predictor: the registered simple-correlation test of the 4 strata together "
                                   "(both cohorts); the cohort panels have no mark (no per-cohort test was pre-registered; "
                                   "a rank correlation inside 4 mice cannot reach p < 0.05).",
                              "측정마다 표시 하나: 층 4개를 함께 쓴 등록된 단순 상관 검정 (두 코호트); 코호트 칸은 표시 없음 (코호트별 "
                              "검정은 사전 등록되지 않음; 4마리 안의 순위 상관은 p < 0.05 에 닿을 수 없음).")
    T = lambda i, c, fmt: R.c(P_RP, {"id": i}, c, fmt)  # noqa: E731
    C = lambda i, c: R.c(P_RPC, {"id": i}, c, "f2")  # noqa: E731
    X = lambda i, c, fmt="p": R.c(P_RPX, {"id": i}, c, fmt)  # noqa: E731
    nm = {"A1_RE_V": "V (Equal Access PR)", "A1_RE_B": "B (Baseline PR)", "A1_RE_D": "D (within-cohort z of TI day 5 - mean TI days 14-16: > 0 = shorter latency in Withdrawal = more pain sensitivity than Baseline)",
          "A1_RE_S": "S (TI day 6 - TI day 5: > 0 = longer latency on day 6 = analgesic effect)"}
    nm_kr = {"A1_RE_V": "V (Equal Access PR)", "A1_RE_B": "B (Baseline PR)", "A1_RE_D": "D (5일 TI − 14-16일 평균 TI 의 코호트 안 z: > 0 = Withdrawal 에서 지연이 짧음 = Baseline 보다 통증에 더 민감)",
             "A1_RE_S": "S (6일 TI − 5일 TI: > 0 = 6일 지연이 김 = 진통 효과)"}
    simp = "; ".join(f"{nm[i]} {T(i, 'rho_bar', 'f2')} [{T(i, 'ci_lo', 'f2')}, {T(i, 'ci_hi', 'f2')}], p {T(i, 'p', 'p')} "
                     f"(previous {C(i, 'rho_bar_prev')}, new {C(i, 'rho_bar_new')})" for i, _ in ms)
    simp_kr = "; ".join(f"{nm_kr[i]} {T(i, 'rho_bar', 'f2')} [{T(i, 'ci_lo', 'f2')}, {T(i, 'ci_hi', 'f2')}], p {T(i, 'p', 'p')} "
                        f"(이전 {C(i, 'rho_bar_prev')}, 새 {C(i, 'rho_bar_new')})" for i, _ in ms)
    prim = "; ".join(f"{t} {T(t, 'rho_bar', 'f2')}, p {T(t, 'p', 'p')}, Holm {T(t, 'p_holm', 'p')} (exact p {X(t, 'p_exact_undef0')})"
                     for t in ("T1", "T2", "T3"))
    notes_en = [
        "[This slide] RE_PREDICT: inside each group, does an earlier measure tell which mice will have the highest "
        "Re-exposure PR (PR days 17-18, first 780 s)? D = within-cohort z of (TI day 5 − mean TI days 14-16) (> 0 = shorter latency in "
        "Withdrawal = more pain sensitivity than at Baseline); S = TI day 6 − TI day 5 (> 0 = longer latency on day 6 = the "
        "analgesic effect of the first morphine day); V = Equal Access PR; B = Baseline PR. Ranks inside cohort x group strata (21 mice; strata 6 / 7 / 4 / 4), weighted mean rank "
        "correlation rho-bar. Pre-registered (RE_PREDICT/prereg.md, sha256 c1bb8389f66d..., 2026-12-08); results quoted as "
        "registered. A family test does not apply (the question is within group). Figure: one point per cohort x group "
        "stratum (the rank correlation inside that group; red circle = Active, blue square = Passive group, filled = "
        "previous, open = new); both-cohorts panel: the 4 strata + the registered per-group weighted mean (bar); the label "
        "points at S (TI day 6 - TI day 5), the opposite pair farthest apart; 3 of the 4 plotted measures point opposite "
        "ways ([Cohorts] below).",
        f"[Simple correlations, two-sided, 100,000 within-stratum permutations] {simp}.",
        f"[Primary tests, one-sided, Holm over 3] T1 = rho(RE, D | V), T2 = rho(RE, V | B), T3 = rho(V, S | day-6 drops): {prim}. "
        f"T3 (S vs Equal Access PR, not Re-exposure) is positive in both cohorts but does not pass Holm.",
        f"[Cohorts] 3 of the 4 plotted measures point opposite ways between the cohorts (B, D and S; V is positive in both; "
        f"among the primary tests T1 also points opposite ways: previous {C('T1', 'rho_bar_prev')}, new "
        f"{C('T1', 'rho_bar_new')}; T2 {C('T2', 'rho_bar_prev')} / {C('T2', 'rho_bar_new')} and T3 "
        f"{C('T3', 'rho_bar_prev')} / {C('T3', 'rho_bar_new')} do not); the previous-cohort rule showed no detectable "
        f"transfer to the new 8 mice (transport, README). The rho-bar intervals (above) are weighted over the "
        f"four cohort x group strata (ranks inside each group), not per group.",
        "[Star-11] from day 11 Active mice earn more drops; ranks are inside each group, so the group intake gap does not enter.",
        mk_en,
        "[Sources] NEXT_LEVEL_20261207/RE_PREDICT/tests.csv, cohort_split.csv, exact_p.csv, onepage.md.",
    ]
    notes_kr = [
        "[이 슬라이드] RE_PREDICT: 그룹 안에서, 앞선 측정이 Re-exposure PR (17-18일 PR, 처음 780 s) 이 가장 높을 쥐를 알려 주나? "
        "D = 5일 TI − 14-16일 평균 TI 의 코호트 안 z (> 0 = Withdrawal 에서 지연이 짧음 = Baseline 보다 통증에 더 민감); S = 6일 TI − 5일 TI "
        "(> 0 = 6일에 지연이 김 = 첫 모르핀 날의 진통 효과); V = Equal Access PR; B = Baseline PR. 코호트 x 그룹 "
        "층 안 순위 (21마리; 층 6 / 7 / 4 / 4), 가중 평균 순위 상관 ρ̄. 사전 등록 (RE_PREDICT/prereg.md, sha256 c1bb8389f66d..., "
        "2026-12-08); 등록된 그대로 인용. 그룹 안 질문이라 family 검정은 해당 없음. 그림: 코호트 x 그룹 층마다 점 하나 (그 그룹 "
        "안 순위 상관; 빨간 원 = Active, 파란 네모 = Passive 그룹, 채움 = 이전, 빈 = 새); 두 코호트 칸: 층 4개 + 등록된 그룹별 가중 "
        "평균 (막대); 라벨은 S (6일 TI − 5일 TI) 를 가리킴 - 엇갈리는 짝 가운데 가장 멀리 떨어진 것; 그림에 그린 측정 4개 가운데 "
        "3개가 엇갈림 (아래 [코호트]).",
        f"[단순 상관, 양측, 층 안 순열 100,000] {simp_kr}.",
        f"[주 검정, 단측, Holm 3개] T1 = ρ(RE, D | V), T2 = ρ(RE, V | B), T3 = ρ(V, S | 6일 방울): "
        + prim.replace("exact p", "정확 p") + ". T3 (S vs Equal Access PR; Re-exposure 아님) 는 두 코호트 모두 양수지만 Holm 을 넘지 못함.",
        f"[코호트] 그림에 그린 측정 4개 가운데 3개 (B, D, S) 는 두 코호트의 방향이 엇갈림 (V 는 두 코호트 모두 양수; 주 검정 가운데 "
        f"T1 도 엇갈림: 이전 {C('T1', 'rho_bar_prev')}, 새 {C('T1', 'rho_bar_new')}; T2 {C('T2', 'rho_bar_prev')} / "
        f"{C('T2', 'rho_bar_new')} 와 T3 {C('T3', 'rho_bar_prev')} / {C('T3', 'rho_bar_new')} 은 아님); 이전 코호트 규칙은 새 "
        f"8마리로 옮겨지지 않음 (transport, README). ρ̄ 구간 (위) 은 코호트 x 그룹 4개 층 (그룹 안 순위) 을 가중 평균한 "
        f"것이지, 그룹별 구간이 아님.",
        "[★11] 11일부터 Active 가 방울을 더 얻음; 순위는 그룹 안이라 그룹 섭취 차이는 들어가지 않음.",
        mk_kr,
        "[출처] NEXT_LEVEL_20261207/RE_PREDICT/tests.csv, cohort_split.csv, exact_p.csv, onepage.md.",
    ]
    KR_ = lambda i, c: K(P_RP, {"id": i}, c)  # noqa: E731
    cl = [claim("every simple CI includes 0", " and ".join(f"N['{KR_(i, 'ci_lo')}'] < 0 < N['{KR_(i, 'ci_hi')}']" for i, _ in ms)),
          claim("no Re-exposure primary passes Holm", f"N['{KR_('T1', 'p_holm')}'] >= 0.05 and N['{KR_('T2', 'p_holm')}'] >= 0.05 "
                f"and N['{KR_('T3', 'p_holm')}'] >= 0.05"),
          claim("notes: 3 of the 4 plotted measures opposite between cohorts (B, D, S), V both positive; T1 opposite, "
                "T2 / T3 both positive",
                " and ".join(f"N['{K(P_RPC, {'id': i}, 'rho_bar_prev')}'] * N['{K(P_RPC, {'id': i}, 'rho_bar_new')}'] < 0"
                             for i in ("A1_RE_B", "A1_RE_D", "A1_RE_S", "T1"))
                + " and " + " and ".join(f"N['{K(P_RPC, {'id': i}, c)}'] > 0" for i in ("A1_RE_V", "T2", "T3")
                                         for c in ("rho_bar_prev", "rho_bar_new"))),
          # fix round 3 (12-10): the dashed-ring example S = the opposite pair farthest apart (notes [This slide])
          claim("notes / figure: S is the opposite-direction pair farthest apart (vs B and D)",
                " and ".join(f"abs(N['{K(P_RPC, {'id': 'A1_RE_S'}, 'rho_bar_new')}'] - "
                             f"N['{K(P_RPC, {'id': 'A1_RE_S'}, 'rho_bar_prev')}']) > abs(N['{K(P_RPC, {'id': i}, 'rho_bar_new')}'] "
                             f"- N['{K(P_RPC, {'id': i}, 'rho_bar_prev')}'])" for i in ("A1_RE_B", "A1_RE_D")))]
    # fix round 2 (12-10, S11): a non-detection is never the finding -> framed as a limit
    slide("B12", "what predicts Re-exposure (RE_PREDICT)", f,
          "Limit: none of the four earlier measures could be shown to predict Re-exposure PR (ranked inside each group)",
          "Ranked inside each group, every 95 % interval includes 0, and the two cohorts often point opposite ways.",
          "한계: 앞선 측정 네 가지 모두 어느 쥐의 Re-exposure PR 이 높을지 보여 주지 못했다",
          "그룹 안에서 순위를 매기면 95 % 구간이 모두 0 을 포함하고, 두 코호트의 방향도 자주 엇갈린다.",
          notes_en, notes_kr, cl, [P_RP, P_RPC, P_RPX])


# =============================================================================================== B13 brain plan
def b13():
    """B13 brain plan (no brain data yet), the rule's visual language, content unchanged: left = the 9 day-13 behaviour
    measures of BRAIN_PACK (new cohort 4 + 4; each scaled lowest -> highest of the 8 mice), the grammar's markers (open =
    new cohort), yoke-pair lines and group-mean bars, the amber band over the 8 measures with no overlap, a label + arrow;
    marks = exact two-sided Mann-Whitney of the raw values per measure (4 v 4, pupil 3 v 3; the design check's AUC = 1
    is the smallest possible p); right = the sealed primary test's detection chance (simulation: no test, no mark)"""
    sid = "B13"
    BC = csv(P_BPC)
    BI = csv(P_BPI)
    BI = BI[(BI["sample"] == "brain_new") & (BI.block == "a")]
    cols = [("d13_drops_whole1210s", "drops\n20 min"), ("d13_drops_first910s", "drops\n15:10"),
            ("d13_licks_first910s", "licks"), ("d13_boutstarts_first910s", "bout\nstarts"),
            ("d13_plick_first900s", "p(lick)"), ("d13_TI_s", "TI"), ("d13_HOT_pct", "HOT"), ("d13_TST_pct", "TST"),
            ("d13_pupil_pct_first910s", "pupil")]
    # the 9 BRAIN_PACK candidates = block a without d13_RL_whole1210s (requirement steps = drops + 1)
    assert set(c for c, _ in cols) == set(BI.column) - {"d13_RL_whole1210s"}, set(BI.column) ^ set(c for c, _ in cols)
    assert sum(bool(BI.set_index("column").loc[c, "complete_separation"]) for c, _ in cols) == int(jload(P_BPN)["n_sep"]["value"])
    b = BC[(BC.cohort == "new") & (BC.brain.astype(str).str.lower().isin(["yes", "true"]))].copy()
    assert len(b) == 8 and set(b.mouse_key) == {k for k in S.MICE if S.COHORT[k] == "new"}, len(b)
    b["g"] = b.group.map(lambda g_: "Active" if g_ == "Active" else "Passive")
    assert all(S.GROUP[r.mouse_key] == r.g for r in b.itertuples())
    vals, raw = [], []
    for c, _ in cols:
        x = b.set_index("mouse_key")[c].astype(float).dropna()
        vals.append((x - x.min()) / (x.max() - x.min()))
        raw.append(x)
    fig = plt.figure(figsize=(G.W, G.H), dpi=G.DPI)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(1, 2, width_ratios=(2.6, 1.0), left=0.095, right=0.985, top=0.745, bottom=0.19, wspace=0.2)
    ax, ax2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    for a_ in (ax, ax2):
        for s_ in ("top", "right"):
            a_.spines[s_].set_visible(False)
        for s_ in ("left", "bottom"):
            a_.spines[s_].set_color(G.SPINE)
        a_.grid(axis="y", color=G.GRID, lw=0.8)
        a_.set_axisbelow(True)
        a_.tick_params(axis="y", labelsize=G.FS["tick"], colors=G.INK2)
    G.use_own_pr_legend(fig)                                       # day 13 only -> 'Passive group (own PR)'
    ax.set_ylim(-0.62, 1.42)
    ax.set_yticks([0, 0.5, 1])
    ax.set_yticklabels(["lowest", "", "highest"])
    ax.spines["left"].set_bounds(0, 1)
    sep = [bool(BI.set_index("column").loc[c, "complete_separation"]) for c, _ in cols]
    assert sep == [True] * 8 + [False]
    G.band(ax, -0.5, 7.5)                                          # the 8 measures with no overlap
    lay = G.draw(ax, "new", [lab for _, lab in cols], vals, [lab for _, lab in cols])
    mean_lines_upto(ax, lay, -1)                                   # 9 different measures: no line across them
    for tl in ax.get_xticklabels():
        tl.set_fontsize(10.5)
    ax.set_ylabel("day-13 value\n(scaled within the 8 mice)", fontsize=G.FS["ylab"], color=G.INK)
    n_sep = int(jload(P_BPN)["n_sep"]["value"])
    ax.set_title("New cohort (Nov-2026): day 13 (TRAP day)", fontsize=G.FS["title"], fontweight="bold", color=G.INK,
                 pad=7 + 16.5)
    ax.text(0.5, 1.014, f"{lay.counts[0][0]} mice, {lay.counts[0][1]} yoke pairs (brain data: new cohort only)",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=G.FS["sub"], color=G.INK2)
    for i, (c, _) in enumerate(cols):                              # exact two-sided Mann-Whitney per measure
        x = raw[i]
        a = [float(x[k]) for k in x.index if S.GROUP[k] == "Active"]
        p_ = [float(x[k]) for k in x.index if S.GROUP[k] == "Passive"]
        p = mwu_exact(a, p_)
        auc = float(BI.set_index("column").loc[c, "AUC"])
        if sep[i]:
            assert abs(auc - 1.0) < 1e-12 and abs(p - 2.0 / 70.0) < 1e-12, (c, p, auc)
        add_mark(sid, "new", i, " ".join(cols[i][1].split()), "mwu", "exact Mann-Whitney (two-sided)", p,
                 {"kind": "brain", "column": c}, n=f"{len(a)} v {len(p_)}", what="Active vs Passive group")
        stars_c(ax, lay, i, p)
    lab_arrows(ax, f"{n_sep} of 9 measures: no overlap\nbetween the groups", (3.6, -0.33),
               [G.tip(ax, lay, 3, frm="below"), G.tip(ax, lay, 4, frm="below")], starts=[(3.0, -0.33), (4.0, -0.33)])
    lab_arrows(ax, "pupil:\noverlaps", (8.0, -0.33), [G.tip(ax, lay, 8, frm="below")], starts=[(8.0, -0.33)])
    PP = csv(P_BPP)
    sel = PP[(PP.covariate == "d13_drops_whole1210s") & np.isclose(PP.CV, 0.4) & (PP.n == "4+4") & (PP.sided == "one-sided")
             & (PP.test == "T_group") & (PP.world == "choice")]
    pw = {float(r.R): float(r.reject_rate) for r in sel.itertuples()}
    for i, rr in enumerate([1.5, 2.0]):
        ax2.bar(i, 100 * pw[rr], width=0.6, color="#333333" if rr == 2.0 else "#9E9E9E", zorder=3)
        ax2.text(i, 100 * pw[rr] + 3, f"{FMT['pct'](pw[rr])} %", ha="center", fontsize=G.FS["label"], fontweight="bold",
                 color=G.INK)
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels(["1.5-fold", "2-fold"], fontsize=G.FS["xcat"], color=G.INK2)
    ax2.set_xlabel("true Active / Passive group ratio", fontsize=G.FS["xlab"], color=G.INK)
    ax2.set_ylim(0, 112)
    ax2.set_yticks(range(0, 101, 25))
    ax2.spines["left"].set_bounds(0, 100)
    ax2.set_ylabel("chance the sealed test\ndetects it (%)", fontsize=G.FS["ylab"], color=G.INK)
    ax2.set_title("Sealed primary: ORBm", fontsize=G.FS["title"], fontweight="bold", color=G.INK, pad=7 + 16.5)
    ax2.text(0.5, 1.014, "simulation, before brain data", transform=ax2.transAxes, ha="center", va="bottom",
             fontsize=G.FS["sub"], color=G.INK2)
    # fix 1 (12-11): + '(pupil 3 v 3)' (the whole-eye mice have no pupil); 'no overlap = smallest p' moved to the notes
    key_fit(fig, G.sig_key(fig, "Active vs Passive group per measure, exact Mann-Whitney 4 v 4 (pupil 3 v 3); right: "
                                "simulation, no test"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B13_brain_plan.png")
    mk_en, mk_kr = marks_note(sid, "Brain data exist for the new cohort only, so the left panel has one cohort; the marks are "
                                   "computed here from the drawn raw values (BRAIN_PACK reports the AUC only; AUC 1 = no "
                                   "overlap = the smallest possible exact p with 4 v 4); the right panel is a simulation of "
                                   "the sealed test (no test, no mark).",
                              "뇌 자료는 새 코호트에만 있어 왼쪽 칸은 코호트 하나; 표시는 그린 원값에서 여기서 계산 (BRAIN_PACK 은 AUC 만 "
                              "보고; AUC 1 = 겹침 없음 = 4 대 4 정확 검정의 가장 작은 p); 오른쪽 칸은 봉인된 검정의 모의실험 (검정 없음, "
                              "표시 없음).")
    def I(c, k, fmt):  # noqa: E743
        # fix round 12-09 (one rounding rule): counts (drops, licks) print as integers; measured values with units
        # (TI s, hot-plate %) always with 3 significant digits, also when whole (hot plate 90 -> 90.0)
        if fmt == "m":
            v = float(BI.set_index("column").loc[c, k])
            fmt = "i" if (abs(v - round(v)) < 1e-9 and ("drops" in c or "licks" in c)) else "m"
        return R.c(P_BPI, {"sample": "brain_new", "block": "a", "column": c}, k, fmt)
    nsep = R.j(P_BPN, ["n_sep", "value"], "i")
    qf13 = R.c(P_E8F, {"model": "RPE2a"}, "Q_leaving_day13", "f2", agg="mean")        # fix 1 (12-11, audit H19 = E8f)
    qn13 = R.c(P_E8F, {"model": "RPE2a"}, "Q_leaving_day13", "i", agg="n")
    pw_t = {rr: R.c(P_BPP, {"covariate": "d13_drops_whole1210s", "CV": 0.4, "n": "4+4", "sided": "one-sided",
                            "test": "T_group", "world": w, "R": rr}, "reject_rate", "pct")
            for rr in (1.5, 2.0) for w in ("choice",)}
    pw_d = {rr: R.c(P_BPP, {"covariate": "d13_drops_whole1210s", "CV": 0.4, "n": "4+4", "sided": "one-sided",
                            "test": "T_group", "world": "dose", "R": rr}, "reject_rate", "pct") for rr in (1.5, 2.0)}
    floor = R.j(P_BRJ, ["primary", "floor_one_sided_4v4"], "p")
    narr = R.j(P_BRJ, ["primary", "arrangements_4v4"], "i")
    # fix round 4 (12-10, truth nit): the seal time in full ('YYYY-MM-DD HH:MM:SS', was HH:MM only and so not checked),
    # read from prereg.sha256 ('# sealed_at: ...') after the sha256 of prereg.md is verified against it and against
    # prereg_seal.json; check_B.py verifies the printed time against the same record
    _brd = ROOT / Path(P_BRS).parent
    _rec = (_brd / "prereg.sha256").read_text(encoding="utf-8")
    _sha = hashlib.sha256((_brd / "prereg.md").read_bytes()).hexdigest()
    _m = re.search(r"^#\s*sealed_at:\s*(\d{4}-\d\d-\d\d)T(\d\d:\d\d:\d\d)", _rec, re.M)
    assert _m and re.search(rf"^{_sha}\s+\*?prereg\.md\s*$", _rec, re.M), "prereg.md changed since its seal"
    assert jload(P_BRS)["files"]["prereg.md"] == _sha and jload(P_BRS)["sealed_at"].startswith(f"{_m.group(1)}T{_m.group(2)}")
    seal_brain = f"{_m.group(1)} {_m.group(2)}"
    rng = lambda c: (f"Active {I(c, 'A_min', 'm')}-{I(c, 'A_max', 'm')} vs Passive group (own PR) {I(c, 'P_min', 'm')}-"  # noqa: E731
                     f"{I(c, 'P_max', 'm')}")
    rng_kr = lambda c: (f"Active {I(c, 'A_min', 'm')}-{I(c, 'A_max', 'm')} vs Passive 그룹 (own PR) {I(c, 'P_min', 'm')}-"  # noqa: E731
                        f"{I(c, 'P_max', 'm')}")
    notes_en = [
        "[This slide] Brain data (TRAP on day 13 + Xenium) exist only for the new cohort (4 Active + 4 Passive group (own PR)), "
        "so this slide has no cohort comparison. 4-OHT was given on day 13, the last Equal Access day, when both groups "
        "self-administer. Left: the 9 day-13 behaviour measures of BRAIN_PACK (each scaled from the lowest to the highest of "
        "the 8 mice; lines = yoke families); right: the sealed primary test's chance to detect a true group ratio.",
        f"[Separation, BRAIN_PACK EXPLORATORY design check] {nsep} of 9 measures separate the groups completely (AUC 1.00): "
        f"drops in 20 min {rng('d13_drops_whole1210s')}; drops in the first 15:10 {rng('d13_drops_first910s')}; licks "
        f"{rng('d13_licks_first910s')}; tail immersion {rng('d13_TI_s')} s; hot plate {rng('d13_HOT_pct')} % non-moving. "
        f"Pupil overlaps (3 + 3 mice, AUC {I('d13_pupil_pct_first910s', 'AUC', 'f2')}).",
        "[Meaning] Because behaviour separates the groups completely, a brain difference between groups will read as 'choice "
        "history + dose' (star 11: Active mice earned about twice the drops), never 'choice' alone; the within-group dose "
        "slope cannot split dose from individual seeking either (the dose a mouse earns is self-chosen). "
        f"E8f: on the TRAP day the RPE 2α value Q is {qf13} in all {qn13} mice (MRPE/E8f/e8f_day13_model_state.csv), so a "
        "brain difference cannot be read as a model-state difference either (audit H19).",
        f"[Sealed plan, BRAIN_PREREG_20261209: prereg.md sealed {seal_brain}] primary = ORBm TRAPed cell fraction, Active > Passive group "
        f"(own PR), one-sided exact Mann-Whitney over {narr} arrangements (floor {floor}); fixed sequence ORBm -> BMAp -> COAa; "
        f"primary covariate = day-13 drops in the whole 20 min; alternatives (day 6-13 cumulative drops, day-13 licks, other "
        f"regions, Xenium cell types) are pre-registered as secondary / sensitivity / exploratory. Seal: prereg.md sha256 "
        f"e18c6128d78d..., analysis_plan.json d176373bf111....",
        f"[Detection chance, simulated, CV 40 %, 4 + 4] true ratio 2: {pw_t[2.0]} % ('choice' world; {pw_d[2.0]} % 'dose' world); "
        f"ratio 1.5: {pw_t[1.5]} % ({pw_d[1.5]} %). Detection does not tell the cause (it is detected in both worlds). The "
        f"previous TRAP rate ratio for ORBm was {R.j(P_BPN, ['rr_ORBm', 'value'], 'f2')}. When the true cause is dose, the "
        f"best 4 + 4 design calls it 'dose' in {R.j(P_BPN, ['head_dose_0', 'value'], 'pct')} % and wrongly 'choice' in "
        f"{R.j(P_BPN, ['iib_choice_in_dose', 'value'], 'pct')} % of the simulations, so a brain gap cannot be read as choice.",
        mk_en,
        "[Sources] NEXT_LEVEL_20261207/BRAIN_PACK/brain_covariates_v1.csv, identifiability_table.csv, power_sim_tests.csv, "
        "onepage.md; NEXT_LEVEL_20261207/BRAIN_PREREG_20261209/analysis_plan.json, prereg_seal.json, README.md.",
    ]
    notes_kr = [
        "[이 슬라이드] 뇌 자료 (13일 TRAP + Xenium) 는 새 코호트에만 있음 (Active 4 + Passive 그룹 (own PR) 4) -> 코호트 비교 없음. 4-OHT 는 "
        "두 그룹 모두 자가 투여하는 마지막 Equal Access 날인 13일. 왼쪽: BRAIN_PACK 의 13일 행동 측정 9개 (8마리의 최저~최고로 맞춤; 선 = "
        "yoke family); 오른쪽: 봉인된 주 검정이 참 그룹 비를 검출할 확률.",
        f"[분리, BRAIN_PACK 탐색 설계 점검] 9개 가운데 {nsep}개가 두 그룹을 완전히 가름 (AUC 1.00): 20분 방울 {rng_kr('d13_drops_whole1210s')}; "
        f"처음 15:10 방울 {rng_kr('d13_drops_first910s')}; lick {rng_kr('d13_licks_first910s')}; 꼬리 담금 {rng_kr('d13_TI_s')} s; hot plate "
        f"{rng_kr('d13_HOT_pct')} % non-moving. 동공은 겹침 (3 + 3 마리, AUC {I('d13_pupil_pct_first910s', 'AUC', 'f2')}).",
        f"[E8f (audit H19)] TRAP 날 RPE 2α 의 값 Q 가 {qn13}마리 모두 {qf13} (MRPE/E8f/e8f_day13_model_state.csv) -> 뇌 차이를 모델 "
        f"상태 차이로도 읽을 수 없음.",
        "[뜻] 행동이 두 그룹을 완전히 가르므로, 그룹 사이 뇌 차이는 '선택 이력 + 양' (★11: Active 가 방울을 약 두 배 얻음) 으로만 읽고 '선택' "
        "만으로 읽지 않음; 그룹 안 양 기울기도 양과 개인의 추구 성향을 나누지 못함 (얻는 양을 쥐가 스스로 정함).",
        f"[봉인된 계획, BRAIN_PREREG_20261209: prereg.md 는 {seal_brain} 에 봉인] 주 = ORBm TRAPed 세포 비율, Active > Passive 그룹 (own PR), 단측 정확 "
        f"Mann-Whitney {narr} 배치 (바닥 {floor}); 고정 순서 ORBm -> BMAp -> COAa; 주 공변량 = 13일 20분 전체 방울; 대안 (6-13일 누적 방울, "
        f"13일 lick, 다른 영역, Xenium 세포 종류) 은 보조 · 민감도 · 탐색으로 사전 등록. 봉인: prereg.md sha256 e18c6128d78d..., "
        f"analysis_plan.json d176373bf111....",
        f"[검출 확률, 모의실험, CV 40 %, 4 + 4] 참 비 2: {pw_t[2.0]} % ('선택' 세계; '양' 세계 {pw_d[2.0]} %); 비 1.5: {pw_t[1.5]} % "
        f"({pw_d[1.5]} %). 검출돼도 원인은 알 수 없음 (두 세계 모두 검출됨). 이전 TRAP 의 ORBm 율비는 "
        f"{R.j(P_BPN, ['rr_ORBm', 'value'], 'f2')}. 참 원인이 양이면 가장 좋은 4 + 4 설계도 '양' 을 "
        f"{R.j(P_BPN, ['head_dose_0', 'value'], 'pct')} % 만 맞히고 {R.j(P_BPN, ['iib_choice_in_dose', 'value'], 'pct')} % 는 "
        f"'선택' 으로 잘못 읽음 -> 뇌 차이를 '선택' 으로 읽을 수 없음.",
        mk_kr,
        "[출처] NEXT_LEVEL_20261207/BRAIN_PACK/brain_covariates_v1.csv, identifiability_table.csv, power_sim_tests.csv, onepage.md; "
        "NEXT_LEVEL_20261207/BRAIN_PREREG_20261209/analysis_plan.json, prereg_seal.json, README.md.",
    ]
    cl = [claim("8 of 9 separate completely", f"N['{P_BPN}|n_sep/value|x1'] == 8"),
          claim("pupil overlaps", f"N['{K(P_BPI, {'sample': 'brain_new', 'block': 'a', 'column': 'd13_pupil_pct_first910s'}, 'AUC')}'] < 1")]
    assert jload(P_BRJ)["primary"]["region"] == "ORBm" and jload(P_BRS)["sealed_at"].startswith("2026-12-09T13:17")
    slide("B13", "brain plan fixed before brain data (BRAIN_PACK, BRAIN_PREREG sealed)", f,
          "The brain test was fixed before any brain data: ORBm, Active vs Passive group (own PR)",
          "On the TRAP day 8 of 9 behaviour measures fully separate the groups, so a brain gap will read as choice history + dose.",
          "뇌 검정은 뇌 자료 전에 고정했다: ORBm, Active vs Passive 그룹 (own PR)",
          "TRAP 날 행동 측정 9개 중 8개가 두 그룹을 완전히 가르므로, 뇌 차이는 선택 이력 + 양으로 읽게 된다.",
          notes_en, notes_kr, cl, [P_BPC, P_BPI, P_BPP, P_BRJ, P_BRS])


# =============================================================================================== v3 Part B: NEW SLIDES (12-11)
# deck\PI_V3_PLAN_20261211\V3_TODO.md section C + audit H07 / H08 / H11 (deck\PI_CONTENT_AUDIT_20261210): the new Part B
# slides of deck v3, drawn by THE RULE (code\fig_grammar.py; time-course variant = rule 11 for the event-locked pupil
# traces) with rule-10 marks from each slide's own test. Every number is registered from its source table (check_B.py
# re-reads it) and every mark is one row of tables_B\marks_B.csv (check_B.py re-computes it with its own code).
#   B1h  HOT % non-moving on the test days (D4 PI version F04)            after B1
#   B3w  pupil, last 5 min - first 5 min of the session (LICK_PUPIL_PATTERNS) after B3
#   B5   (figure replaced) drop-locked pupil traces of the yoked days, earned vs delivered (PUPIL_EVENT_LOCKED)
#   B5o  drop-locked pupil traces, Equal Access (lick GLM first; the other phases + bout onset in the notes) after B5
#   B6g  pause GLM held out: reward rate predicts pauses less on morphine days (grip loss, H08) after B6
#   B9h  the previous-cohort EFA addiction score applied to the 8 new mice (N12 frozen transfer, H11) after B9
#   B11a TI vs morphine drops on the yoked days (ASSAY_MORPHINE; not a column-rule figure) after B11
P_P07 = "COMBINED/P07/combined_mouse_day.csv"
P_SUP = "deck/D4_PI_VERSION_20261210/_support/computed_tests.csv"
P_N2 = "COMBINED/NEW2/NEW2_side_by_side.csv"
P_HU = "PREV_new_methods/HOT_TST_frames_and_pct_20261206/tables/group_tests_per_day_and_phase.csv"
P_E4 = "PREV_new_methods/HOT_mat_E4_samewindow_20261207/tables/E4_group_tests_per_day_phase.csv"
P_SW = "PREV_new_methods/HOT_mat_E4_samewindow_20261207/tables/SW_all_tests_both_windows_units_classes.csv"
PEL = "COMBINED/PUPIL_EVENT_LOCKED_20261210/tables"
P_PELT, P_PELW, P_PELM = f"{PEL}/mouse_phase_traces.csv", f"{PEL}/window_tests.csv", f"{PEL}/mouse_phase_windows.csv"
P_PELQ, P_PELS = f"{PEL}/lick_adjusted_quotes.csv", f"{PEL}/star11.csv"
AMO = "COMBINED/ASSAY_MORPHINE_20261210/tables"
P_AMR, P_AMC, P_AMA = f"{AMO}/results_all.csv", f"{AMO}/per_mouse_cells.csv", f"{AMO}/addendum01_checks.csv"
LPP = "COMBINED/LICK_PUPIL_PATTERNS_20261210/tables"
P_LPT, P_LPC = f"{LPP}/tests.csv", f"{LPP}/mouse_change_values.csv"
P_DFH, P_DFA = "COMBINED/C02_drugfilter/DF_heldout_tests.csv", "COMBINED/C02_drugfilter/DF_lomo_auc_per_mouse.csv"
P_N12P, P_N12H = "PYD/heldout/N12_previous_fit_scores.csv", "PYD/heldout/N12_heldout_addiction_scores.csv"
P_N12J, P_N13D = "PYD/heldout/heldout_results_n12_n13_prevlomo_newlomo_fx03.json", "PYD/heldout/N13_heldout_decoders.csv"
P_XA5 = "BEHAV_items/XA5/XA5_contrast_tests.csv"
P_E8E, P_E8DC, P_NC6 = "MRPE/E8e/e8e_extensions.json", "MRPE/E8d/e8d_cohort_term.json", "MRPE/NC2-06/nc2_06_midpoints.json"
P_X8, P_E8F = "MRPE/XA8/xa8_lag_covariates.json", "MRPE/E8f/e8f_day13_model_state.csv"
P_LOMO = "MRPE/E8d/data/m11_lomo_cv.json"
# fix 1 (12-11): sources of the notes lines the four checkers asked for (M01, H17, H18, H20, M09, the B4 / B11a
# Withdrawal and replay-exception lines, the B11a slope comparison)
P_D07P = "PREV_new_methods/D07/d07_day11_per_mouse.csv"                    # M01: drops of stopped replays, days 6-10
P_AMS = f"{AMO}/sensitivity.csv"                                         # ASSAY_MORPHINE sensitivity (b) = no extra drops
P_E8C, P_E8BL = "MRPE/E8c/e8c_heldout.json", "MRPE/E8b/data/m11_lomo_cv.json"     # H18
P_M15 = "MRPE/E8d/data/m15_summary.json"                                 # H17
P_D04P, P_D04N = "PREV_new_methods/D04/D04_drug_filter_shape.csv", "FXD/D04/D04_drug_filter_shape.csv"         # H20
P_D05P, P_D05N = "PREV_new_methods/D05/D05_drug_filter_shape_lambda.csv", "FXD/D05/D05_drug_filter_shape_lambda.csv"
P_M09 = "I13_followup/I13-06/pause_glm/tables/s10_recovery_simulation.csv"  # M09
P_DAE = "NEXT_LEVEL_20261207/DOSE_AGENCY/explained_fraction.csv"           # the slope that would explain the whole gap
P_B7C = f"{REL}/tables_B/b7_control_pairs.csv"                            # H05: the no-switch day pairs (this deck)


def m01_counts():
    """M01: the extra drops of stopped replays per previous Passive-group mouse, days 6-10 (registered, D07 table)"""
    return {k: R.c(P_D07P, {"Unnamed: 0": k}, "extra_drops_aborted_replays_days6_10", "i")
            for k in ("0910_red", "6099_white", "0911_orange", "6100_red")}


def m01_en(m):
    return f"0910 red +{m['0910_red']}, 6099 white +{m['6099_white']}, 0911 orange +{m['0911_orange']}, 6100 red +{m['6100_red']}"


def m01_kr(m):
    return f"0910 red +{m['0910_red']}, 6099 white +{m['6099_white']}, 0911 orange +{m['0911_orange']}, 6100 red +{m['6100_red']}"
# M04: the separate previous PK cohort (brain morphine on a yoked day); the matched table lives outside this analysis root
PK_SRC = Path(r"<DRIVE_X>:\Data\PrevCohort_Dec2025_0910_0911_6099_6100\02_addiction_for_model_drive\addiction_for_model\run_009"
              r"\figs\VTTA_PK1\PK_matched_data.csv")
P_M04 = f"{REL}/tables_B/m04_pk_pairs.csv"
FAMC["SUP"] = dict(rel=P_SUP, id="test_id", eff="effect", lo="ci_lo", hi="ci_hi", n="n_families", kpos="k_pos",
                   p="signflip_p", t="t", df="df", tp="t_p", strat="strat_p", het="het_p", ep="mean_d_prev",
                   en="mean_d_new", kpp="k_pos_prev", kpn="k_pos_new", np="n_fam_prev", nn="n_fam_new")
WITC["SUP"] = dict(rel=P_SUP, eff="effect", lo="ci_lo", hi="ci_hi", n="n_mice", up="k_pos", p="signrank_p", t="t",
                   df="df", tp="t_p", het="het_p", ep="mean_d_prev", en="mean_d_new")


def m04_table():
    """M04 (audit): the PK cohort's brain morphine, Active vs its Passive-group partner (5 pairs). 'published' = the pairing
    of the presented value (113 vs 141 ng/g, paired t p 0.341: 2705's blue Passive mouse); 'yoke_pair_mean' = this deck's
    yoke-pair rule (the mean of 2705's two Passive mice). Written to tables_B\\m04_pk_pairs.csv (check_B.py re-computes)."""
    from scipy.stats import ttest_rel
    pk = pd.read_csv(PK_SRC)
    act = pk[pk.Group == "Active"].set_index("PR_lastDay").Brain_Morphine.astype(float)
    rows = []
    for name, pick in (("published", "2705_blue"), ("yoke_pair_mean", None)):
        pas = {}
        for pr, g in pk[pk.Group == "Passive"].groupby("PR_lastDay"):
            if len(g) > 1 and pick is not None:
                g = g[g.matched_mouse == pick]
            pas[pr] = float(g.Brain_Morphine.astype(float).mean())
        P_ = pd.Series(pas).reindex(act.index)
        rows.append(dict(pairing=name, n_pairs=len(act), mean_A=float(act.mean()), mean_P=float(P_.mean()),
                         p_paired_t=float(ttest_rel(act.values, P_.values).pvalue)))
    out = pd.DataFrame(rows)
    out.to_csv(TABS / "m04_pk_pairs.csv", index=False, encoding="utf-8")
    _CACHE.pop(P_M04, None)
    assert abs(out.loc[0, "p_paired_t"] - 0.341) < 0.0005 and round(out.loc[0, "mean_P"]) == 141, out
    return out


def mwu_greater(a, b):
    """exact one-sided Mann-Whitney (rank sum of a >= the observed), every split of the pooled ranks enumerated"""
    import itertools
    from scipy.stats import rankdata
    r = rankdata(np.r_[list(map(float, a)), list(map(float, b))])
    n1 = len(a)
    w0 = r[:n1].sum()
    ws = np.array([r[list(c)].sum() for c in itertools.combinations(range(len(r)), n1)])
    return float(np.mean(ws >= w0 - 1e-9))


def _traces(phase, lock="drop"):
    """per-mouse pupil traces of one lock and phase (PUPIL_EVENT_LOCKED mouse_phase_traces.csv; -5 to +10 s by 0.1 s)"""
    T = csv(P_PELT)
    tc = [c for c in T.columns if re.fullmatch(r"t[+-]\d+\.\d", c)]
    Y = T[(T.lock == lock) & (T.phase == phase)].set_index("mouse_key")[tc].astype(float)
    Y.columns = [round(float(c[1:]), 1) for c in tc]
    assert Y.index.is_unique and np.isfinite(Y.to_numpy()).all() and len(tc) == 151, (lock, phase)
    return list(Y.columns), Y


def _curve_fig(xs, Y, own_pr, band=(0.0, 5.0), ylim=(-13.2, 15.6)):
    """rule 11 figure of a drop-locked pupil trace: three panels, one y axis, the curve legend row, the amber band over
    the window of the result, x ticks every 5 s"""
    fig, axs = G.figure_curves("pupil change from the pre-drop\nbaseline (% points)", ylim=ylim,
                               ybounds=(-6, 6), yticks=range(-6, 7, 3), xlabel="time from the drop (s)", own_pr=own_pr)
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band_over(ax, *band, alpha=0.22)
        zero_line(ax)
        lay = G.draw_curves(ax, pn, xs, Y, unit="s", clip=(-6.0, 6.0))
        ax.set_xticks([-5, 0, 5, 10])
        ax.set_xticklabels(["−5", "0", "5", "10"], fontsize=G.FS["xcat"], color=G.INK2)
        ax.set_xlim(-5.6, 10.6)
        ax.axvline(0, color=G.SPINE, lw=0.9, zorder=1.0)
        lays.append(lay)
    G.titles(axs, lays)
    return fig, axs, lays


def _wmark(sid, ax, lay, x0, x1, p, col, name, kind, test, src, adj="", p_raw=None, reg=None, n=None, what="",
           floor_y=None, side="right"):
    """one rule-10 window mark (bracket over x0..x1 just above every data line there, or above floor_y) + the window's
    name beside it (a band-style text, checked like a band label); returns (mark text, bracket y)"""
    add_mark(sid, lay.panel, col, name, kind, test, p, src, adj=adj, p_raw=p_raw, reg=reg, n=n, what=what)
    y = float(ax.transData.inverted().transform((0, clear_px(ax, x0, x1, 5.5)))[1])
    if floor_y is not None:
        y = max(y, floor_y)
    t = G.window_stars(ax, x0, x1, p, y, what=what)
    yn = y_above(ax, [t], pad_pt=0.0)                # the window name just above its mark (no data there)
    nt = ax.text((x0 + x1) / 2, yn, name, ha="center", va="bottom", fontsize=G.FS["band"], color=G.REPLAY_TXT,
                 fontweight="bold", zorder=6)
    G.BOXES.append((ax, nt, "band label"))
    return nt, y


def legend_scatter(fig, y=0.997):
    """B11a legend row: the rule's marker items + one yoke pair + the within-cohort fit line (group colours)"""
    from matplotlib.legend_handler import HandlerTuple
    for lg in list(fig.legends):
        lg.remove()
    h = []
    for g in ("Active", "Passive"):
        h.append(Line2D([], [], ls="", marker=G.MK[g], ms=8.5, mfc=G.C[g], mec=G.C[g], mew=G.MEW_PREV))
        h.append(Line2D([], [], ls="", marker=G.MK[g], ms=8.5, mfc="white", mec=G.C[g], mew=G.MEW_NEW))
    h.append(Line2D([], [], color=G.FAM_C, lw=1.4))
    h.append((Line2D([], [], color=G.C["Active"], lw=G.LW_MEAN), Line2D([], [], color=G.C["Passive"], lw=G.LW_MEAN)))
    labels = ["Active, previous", "Active, new", "Passive group, previous", "Passive group, new", "one yoke pair",
              "group slope inside each cohort (line)"]
    lg = fig.legend(handles=h, labels=labels, loc="upper center", bbox_to_anchor=(0.5, y), ncol=6, fontsize=G.FS["leg"],
                    frameon=False, handletextpad=0.45, columnspacing=1.0, handlelength=1.9,
                    handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)})
    fig.canvas.draw()
    bb = lg.get_window_extent()
    assert bb.x0 >= 4 and bb.x1 <= fig.bbox.width - 4, "B11a legend row wider than the figure"
    return lg


# ----------------------------------------------------------------------------------------------- B1h HOT
def b1h():
    """B1h HOT % non-moving (audit H07; D4 PI version F04): the user's hand scores on the test days 5, 10, 13, 16, 18
    (P07 HOT_pct: new cohort the first 30 s, previous = the user's processed whole-video values); THE RULE; marks =
    yoke-pair exact sign-flip per column, asserted = the registered D4 computed_tests.csv p (both / p_prev / p_new)"""
    sid = "B1h"
    days = [5, 10, 13, 16, 18]
    tid = {d: f"HOT_fam_d{d}" for d in days}
    cats = ["Base-\nline\nd5", "Yoked\nd10", "Equal\nAccess\nd13", "With-\ndrawal\nd16", "Re-ex-\nposure\nd18"]
    names = ["Baseline d5", "Yoked d10", "Equal Access d13", "Withdrawal d16", "Re-exposure d18"]
    units = ["day 5", "day 10", "day 13", "day 16", "day 18"]
    P7 = csv(P_P07)
    vals = [P7[P7.day == d].set_index("mouse_key").HOT_pct.astype(float).dropna() for d in days]
    assert all(v.index.is_unique and v.between(0, 100).all() for v in vals)
    fig, axs = G.figure("HOT (% non-moving)", ylim=(-34, 146) if V41 else (-34, 128), ybounds=(20, 100),
                        yticks=range(20, 101, 20))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 3.5, 4.5)
        lays.append(G.draw(ax, pn, cats, vals, units))
        G.mean_line_gaps(ax, lays[-1])
        G.replay_band(ax, 1)
    G.titles(axs, lays)
    ST = csv(P_SUP).set_index("test_id")
    for lay in lays:                                     # rule 4: the drawn values give the registered yoke-pair d
        for i, d in enumerate(days):
            v = vals[i]
            rule_pairs(lay, i, pd.DataFrame({"mouse_key": v.index, "group": [S.GROUP[k] for k in v.index],
                                             "value": v.values}), "SUP", tid[d])

    def reg_of(i, pn):
        col = {"both": "signflip_p", "prev": "p_prev", "new": "p_new"}[pn]
        return float(ST.loc[tid[days[i]], col]), {"csv": P_SUP, "where": {"test_id": tid[days[i]]}, "col": col}

    mk = ap_marks(sid, axs, lays, vals, range(5), lambda i: {"kind": "p07", "col": "HOT_pct", "day": days[i]}, reg_of,
                  names)
    for (pn, i), (ax, lay, p) in mk.items():
        stars_c(ax, lay, i, p)
    if V41:      # v4.1: both groups, each test day vs own day 5, BH 8
        v41_within_b(sid, axs, lays, vals, [(j, g) for j in (1, 2, 3, 4) for g in ("Active", "Passive")], names,
                     lambda j: {"kind": "p07", "col": "HOT_pct", "day": days[j], "ref_day": days[0]})
    r18 = ST.loc["HOT_fam_d18"]
    assert int(r18.k_pos) == int(r18.n_families) and int(r18.k_pos_prev) == int(r18.n_fam_prev) \
        and int(r18.k_pos_new) == int(r18.n_fam_new)
    both = lays[2]
    lab_arrows(axs[2], f"day 18: Active higher\nin {kofn(r18.k_pos, r18.n_families)} yoke pairs", (2.7, -14),
               [G.tip(axs[2], both, 4, frm="below")])
    fl = G.family_sign_flip(vals[4], "new")[2]
    key_fit(fig, G.sig_key(fig, f"yoke-pair sign-flip; coloured: vs own day 5, signed-rank, BH 8; new cohort alone "
                                f"({int(r18.n_fam_new)} pairs): smallest p {fl:.3f}" if V41 else
                           f"Active vs Passive group: yoke-pair exact sign-flip; new cohort alone "
                           f"({int(r18.n_fam_new)} yoke pairs): smallest possible p {fl:.3f}"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B1h_hot.png")
    N2 = lambda ph, c: R.c(P_N2, {"job_id": "NEW2|HOT_pct|assay", "phase": ph}, c, "p" if "_p_" in c else "e")  # noqa: E731
    T2 = lambda ph, c, fm: R.c(P_N2, {"job_id": "NEW2|TST_pct|assay", "phase": ph}, c, fm)  # noqa: E731  (fix 1: TST line)
    HU = lambda coh, unit, day: R.c(P_HU, {"cohort": coh, "variant": "table", "assay": "HOT", "unit": unit,  # noqa: E731
                                           "day": day}, "p_exact_mwu", "p")
    E4 = lambda coh, day, c: R.c(P_E4, {"cohort": coh, "day": day, "measure": "lat_reflexive__30s"}, c,  # noqa: E731
                                 "p" if c.startswith("p_") else "m")
    SWw = {"cohort": "previous", "window": "30s", "unit": "pct", "cls": "Non_moving", "test": "group_mwu", "day": 18.0}
    AD = lambda t, c, fm: R.c(P_AM, {"test_id": t}, c, fm)  # noqa: E731
    mk_en, mk_kr = marks_note(sid, "Cohort panels = this exact test inside one cohort (computed_tests.csv p_prev / "
                                   "p_new); with 4 new yoke pairs the new cohort alone cannot reach p < 0.05.",
                              "코호트 칸 = 이 정확 검정을 한 코호트 안에서 (computed_tests.csv p_prev / p_new); 새 yoke "
                              "pair 는 4개라 새 코호트만으로는 p < 0.05 에 닿을 수 없음.")
    s13 = ("SUP", "HOT_fam_d13")
    s16 = ("SUP", "HOT_fam_d16")
    notes_en = [
        "[This slide] HOT = hot plate test, % of the scored frames with no pain response (no paw licking, rearing, "
        "flinching, hind-paw licking or jump = the lab manual scorer's Non-moving): higher = fewer pain responses. Scored "
        "by hand by the user: new cohort the first 30 s; previous cohort = the user's processed whole-video values (frame 0 "
        "= placement). Test days 5 (Baseline), 10 (Yoked: the Passive group was delivered its partner's drops by replay; "
        "both groups are drawn, HOT is measured in every mouse), 13 (Equal Access), 16 (Withdrawal, natural reward) and "
        "18 (Re-exposure). 22 mice = 10 yoke pairs (9 from day 14).",
        RULES_EN,
        "[One cohort, yoke pairs, d in % points] " + " ".join(
            f"{nm}: {fam_en('SUP', tid[d], '% points')}." for nm, d in zip(names, days)),
        f"[Reading] Day 18 is the finding: Active higher in every yoke pair of both cohorts. Day 13 is not claimed: its "
        f"pooled sign-flip p is below 0.05 but the cohort-stratified p is not, and the gap is the new cohort's "
        f"(heterogeneity p {F(*s13, 'het', 'p')}).",
        f"[Each cohort alone, exact Mann-Whitney] day 13: previous A − P {N2('Post', 'prev_diff_means')} % points, p "
        f"{N2('Post', 'prev_p_MWU')}; new {N2('Post', 'new_diff_means')}, p {N2('Post', 'new_p_MWU')} (= floor). Day 18: "
        f"previous {N2('Re-exposure', 'prev_diff_means')}, p {N2('Re-exposure', 'prev_p_MWU')}; new "
        f"{N2('Re-exposure', 'new_diff_means')}, p {N2('Re-exposure', 'new_p_MWU')} (= floor).",
        f"[Within group, change from day 5] day 18: Active {wit_en('SUP', 'HOT_within_Active_d18', '% points')}; Passive "
        f"group (own PR) {wit_en('SUP', 'HOT_within_Passive_d18', '% points')}.",
        f"[Units and window, day 18] previous: non-moving frames p {HU('previous', 'frames', 18)}, % p "
        f"{HU('previous', 'pct', 18)}; new: frames p {HU('new', 'frames', 18)}, % p {HU('new', 'pct', 18)}; the previous "
        f"cohort re-scored on the new cohort's first 30 s: {R.c(P_SW, SWw, 'median_active', 'm')} vs "
        f"{R.c(P_SW, SWw, 'median_passive', 'm')} %, p {R.c(P_SW, SWw, 'p', 'p')} (reference only; the user's processed "
        f"whole-video value is the main previous value).",
        f"[Not claimed: the rest of HOT and TST] Equal Access (day 13): the gap is the new cohort's (previous mean d "
        f"{F(*s13, 'ep', 'e')}, new {F(*s13, 'en', 'e')}). Withdrawal (day 16): the cohorts point opposite ways (previous "
        f"{F(*s16, 'ep', 'e')}, new {F(*s16, 'en', 'e')}; heterogeneity p {F(*s16, 'het', 'p')}); the previous day 16 "
        f"reaches p < 0.05 only in frames (frames p {HU('previous', 'frames', 16)}, % p {HU('previous', 'pct', 16)}). First "
        f"response latency (E4, first 30 s, exploratory): previous day 18 Active {E4('previous', 18, 'median_active')} vs "
        f"{E4('previous', 18, 'median_passive')} s, p {E4('previous', 18, 'p_exact_mwu')}, but this previous gap was "
        f"already there on day 5 ({E4('previous', 5, 'median_active')} vs {E4('previous', 5, 'median_passive')} s, p "
        f"{E4('previous', 5, 'p_exact_mwu')}); new day 13 {E4('new', 13, 'median_active')} vs "
        f"{E4('new', 13, 'median_passive')} s, p {E4('new', 13, 'p_exact_mwu')}. TST: day 13 (Equal Access) differs only in "
        f"the new cohort (AUC {T2('Post', 'new_AUC', 'f2')}, exact Mann-Whitney p {T2('Post', 'new_p_MWU', 'p')} = the 4 v 4 "
        f"floor; previous p {T2('Post', 'prev_p_MWU', 'p')}); Withdrawal and Re-exposure reach p < 0.05 only pooled "
        f"(stratified p {T2('Withdrawal', 'pooled_p_strat_exact', 'p')} / {T2('Re-exposure', 'pooled_p_strat_exact', 'p')}), "
        f"and the scorers differ (new automatic, previous by hand).",
        f"[★11 intake] earned drops (first 780 s), day 18: median Active {AD('drops_fam_day18', 'median_A', 'm')} vs "
        f"Passive group (own PR) {AD('drops_fam_day18', 'median_P', 'm')}, yoke-pair d {F('AM', 'drops_fam_day18', 'eff', 'e')} "
        f"({F('AM', 'drops_fam_day18', 'kpos', 'i')} of {F('AM', 'drops_fam_day18', 'n', 'i')} yoke pairs, sign-flip p "
        f"{F('AM', 'drops_fam_day18', 'p', 'p')}); {star11_day(13)}. From day 11 the HOT gap reads as choice history + "
        f"dose: it cannot be separated from the earned dose.",
        mk_en,
        "[Sources] deck/D4_PI_VERSION_20261210/_support/computed_tests.csv (HOT_fam_d5-d18, HOT_within_*; computed with "
        "the sealed one-cohort rules and validated against NEW2 there); COMBINED/P07/combined_mouse_day.csv (HOT_pct); "
        "COMBINED/NEW2/NEW2_side_by_side.csv; PREV_new_methods/HOT_TST_frames_and_pct_20261206 and "
        "HOT_mat_E4_samewindow_20261207 tables; COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv (drops_fam_day13, "
        "drops_fam_day18).",
    ]
    notes_kr = [
        "[이 슬라이드] HOT = hot plate 검사, 채점한 frame 가운데 통증 반응 (발 핥기, rearing, flinch, 뒷발 핥기, jump) 이 없는 "
        "frame 의 % (lab manual scorer 의 Non-moving): 높을수록 통증 반응이 적음. 사용자가 손으로 채점: 새 코호트는 처음 30 s, "
        "이전 코호트는 사용자가 처리한 영상 전체 값 (frame 0 = 올려놓은 때). 검사 날 5일 (Baseline), 10일 (Yoked: Passive 그룹은 "
        "짝의 drop 을 replay 로 받음; 두 그룹 모두 그림, HOT 는 모든 쥐에서 잼), 13일 (Equal Access), 16일 (Withdrawal, "
        "natural reward), 18일 (Re-exposure). 22마리 = yoke pair 10개 (14일부터 9개).",
        RULES_KR,
        "[한 코호트, yoke pair, d 단위 % 점] " + " ".join(
            f"{nm}: {fam_kr('SUP', tid[d], '% 점')}." for nm, d in zip(names, days)),
        f"[읽기] 18일이 결과: 두 코호트 모든 yoke pair 에서 Active 가 더 높음. 13일은 주장하지 않음: 합친 sign-flip p 는 0.05 "
        f"아래지만 코호트 층화 p 는 아니고, 차이는 새 코호트의 것 (이질성 p {F(*s13, 'het', 'p')}).",
        f"[코호트마다, 정확 Mann-Whitney] 13일: 이전 A − P {N2('Post', 'prev_diff_means')} % 점, p {N2('Post', 'prev_p_MWU')}; "
        f"새 {N2('Post', 'new_diff_means')}, p {N2('Post', 'new_p_MWU')} (= 바닥). 18일: 이전 "
        f"{N2('Re-exposure', 'prev_diff_means')}, p {N2('Re-exposure', 'prev_p_MWU')}; 새 {N2('Re-exposure', 'new_diff_means')}, "
        f"p {N2('Re-exposure', 'new_p_MWU')} (= 바닥).",
        f"[그룹 안, 5일 대비 변화] 18일: Active {wit_kr('SUP', 'HOT_within_Active_d18', '% 점')}; Passive 그룹 (own PR) "
        f"{wit_kr('SUP', 'HOT_within_Passive_d18', '% 점')}.",
        f"[단위와 창, 18일] 이전: non-moving frame 수 p {HU('previous', 'frames', 18)}, % p {HU('previous', 'pct', 18)}; 새: "
        f"frame 수 p {HU('new', 'frames', 18)}, % p {HU('new', 'pct', 18)}; 이전 코호트를 새 코호트의 처음 30 s 로 다시 채점: "
        f"{R.c(P_SW, SWw, 'median_active', 'm')} vs {R.c(P_SW, SWw, 'median_passive', 'm')} %, p {R.c(P_SW, SWw, 'p', 'p')} "
        f"(참고만; 이전 주 값은 사용자가 처리한 영상 전체 값).",
        f"[주장 안 함: HOT 나머지와 TST] Equal Access (13일): 차이는 새 코호트의 것 (이전 평균 d {F(*s13, 'ep', 'e')}, 새 "
        f"{F(*s13, 'en', 'e')}). Withdrawal (16일): 두 코호트 방향이 반대 (이전 {F(*s16, 'ep', 'e')}, 새 {F(*s16, 'en', 'e')}; "
        f"이질성 p {F(*s16, 'het', 'p')}); 이전 16일은 frame 수로만 p < 0.05 (frame p {HU('previous', 'frames', 16)}, % p "
        f"{HU('previous', 'pct', 16)}). 첫 반응 지연 (E4, 처음 30 s, 탐색): 이전 18일 Active {E4('previous', 18, 'median_active')} "
        f"vs {E4('previous', 18, 'median_passive')} s, p {E4('previous', 18, 'p_exact_mwu')} 이지만 이 이전 차이는 5일에도 있었음 "
        f"({E4('previous', 5, 'median_active')} vs {E4('previous', 5, 'median_passive')} s, p {E4('previous', 5, 'p_exact_mwu')}); "
        f"새 13일 {E4('new', 13, 'median_active')} vs {E4('new', 13, 'median_passive')} s, p {E4('new', 13, 'p_exact_mwu')}. "
        f"TST: 13일 (Equal Access) 은 새 코호트에서만 다름 (AUC {T2('Post', 'new_AUC', 'f2')}, 정확 Mann-Whitney p "
        f"{T2('Post', 'new_p_MWU', 'p')} = 4 대 4 바닥; 이전 p {T2('Post', 'prev_p_MWU', 'p')}); Withdrawal 과 Re-exposure 는 합쳐야만 "
        f"p < 0.05 (층화 p {T2('Withdrawal', 'pooled_p_strat_exact', 'p')} / {T2('Re-exposure', 'pooled_p_strat_exact', 'p')}) 이고, "
        f"채점자가 다름 (새 자동, 이전 손).",
        f"[★11 섭취] 얻은 drop (처음 780 s), 18일: 중앙값 Active {AD('drops_fam_day18', 'median_A', 'm')} vs Passive 그룹 "
        f"(own PR) {AD('drops_fam_day18', 'median_P', 'm')}, yoke pair d {F('AM', 'drops_fam_day18', 'eff', 'e')} (yoke pair "
        f"{F('AM', 'drops_fam_day18', 'n', 'i')}개 중 {F('AM', 'drops_fam_day18', 'kpos', 'i')}개, sign-flip p "
        f"{F('AM', 'drops_fam_day18', 'p', 'p')}); {star11_day(13, kr=True)}. 11일부터 HOT 차이는 선택 이력 + 양으로 읽음: "
        f"얻은 양과 나눌 수 없음.",
        mk_kr,
        "[출처] deck/D4_PI_VERSION_20261210/_support/computed_tests.csv (HOT_fam_d5-d18, HOT_within_*; 봉인된 한 코호트 규칙으로 "
        "계산, 그곳에서 NEW2 와 대조 확인); COMBINED/P07/combined_mouse_day.csv (HOT_pct); COMBINED/NEW2/NEW2_side_by_side.csv; "
        "PREV_new_methods/HOT_TST_frames_and_pct_20261206, HOT_mat_E4_samewindow_20261207 표; "
        "COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv (drops_fam_day13, drops_fam_day18).",
    ]
    KS = lambda t, c: K(P_SUP, {"test_id": t}, c)  # noqa: E731
    KN = lambda ph, c: K(P_N2, {"job_id": "NEW2|HOT_pct|assay", "phase": ph}, c)  # noqa: E731
    t18 = "HOT_fam_d18"
    cl = [claim("day 18: Active > Passive group in every yoke pair of both cohorts; sign-flip and stratified p < 0.05",
                f"N['{KS(t18, 'signflip_p')}'] < 0.05 and N['{KS(t18, 'strat_p')}'] < 0.05 and "
                f"N['{KS(t18, 'k_pos')}'] == N['{KS(t18, 'n_families')}'] and N['{KS(t18, 'k_pos_prev')}'] == "
                f"N['{KS(t18, 'n_fam_prev')}'] and N['{KS(t18, 'k_pos_new')}'] == N['{KS(t18, 'n_fam_new')}']"),
          claim("days 5 and 10: no detectable difference", f"N['{KS('HOT_fam_d5', 'signflip_p')}'] >= 0.05 and "
                f"N['{KS('HOT_fam_d10', 'signflip_p')}'] >= 0.05"),
          claim("day 13 not claimed: pooled p < 0.05, stratified p >= 0.05, heterogeneity p < 0.05",
                f"N['{KS('HOT_fam_d13', 'signflip_p')}'] < 0.05 and N['{KS('HOT_fam_d13', 'strat_p')}'] >= 0.05 and "
                f"N['{KS('HOT_fam_d13', 'het_p')}'] < 0.05"),
          claim("day 18 in each cohort alone: exact Mann-Whitney p < 0.05",
                f"N['{KN('Re-exposure', 'prev_p_MWU')}'] < 0.05 and N['{KN('Re-exposure', 'new_p_MWU')}'] < 0.05")]
    slide("B1h", "HOT % non-moving on the test days (D4 PI version F04, audit H07)", f,
          "HOT % non-moving (higher = fewer pain responses): Active mice higher on day 18 (Re-exposure),\n"
          "in every yoke pair of both cohorts",
          "Days 5 and 10: no detectable difference; day 18 goes the way of the TI gap and reads as choice history + dose.",
          "HOT % non-moving (높을수록 통증 반응이 적음): 18일 (Re-exposure) 에\n두 코호트 모든 yoke pair 에서 Active 쥐가 더 높았다",
          "5일과 10일에는 차이 안 보임; 18일 차이는 TI 차이와 방향이 맞고, 선택 이력 + 양으로 읽는다.",
          notes_en, notes_kr, cl, [P_SUP, P_P07, P_N2, P_HU, P_E4, P_SW, P_AM])


# ----------------------------------------------------------------------------------------------- B3w within-session pupil
C1QB = {}


def c1_q_panel(panel):
    """fix 1 (12-11): the exact signed-rank p of every one of the package's within-session tests (comparison c1) inside a
    panel and the BH q over them (the rule of slide 19, A11ws); both cohorts = the package's p_head / q_bh (asserted)"""
    if panel in C1QB:
        return C1QB[panel]
    LC, LT = csv(P_LPC), csv(P_LPT).set_index("test_id")
    c1 = LT[LT.comparison == "c1"]
    rows = []
    for tid in c1.index:
        v = LC[LC.test_id == tid]
        x = v.value.to_numpy(float) if panel == "both" else v[v.cohort == panel].value.to_numpy(float)
        rows.append((tid, float(S.signrank_exact(S.rv(x))["p"])))
    q = bh([r[1] for r in rows])
    out = {tid: (float(qq), p) for (tid, p), qq in zip(rows, q)}
    if panel == "both":
        assert all(abs(out[t][1] - float(c1.loc[t, "p_head"])) < 1e-9 and abs(out[t][0] - float(c1.loc[t, "q_bh"])) < 1e-9
                   for t in c1.index)
    C1QB[panel] = out
    return out


def b3w():
    """B3w (LICK_PUPIL_PATTERNS c1): pupil of the last 5 min (480-780 s) minus the first 5 min (0-300 s) per mouse and
    phase; THE RULE (the yoked column keeps both groups: the Passive group pupil is measured on the replay days); marks =
    each group vs 0, exact Wilcoxon signed-rank, BH over the package's within-session tests (comparison c1) in every panel
    (both cohorts = the package's q_bh; fix 1, 12-11: the cohort panels this BH inside the cohort, as slide 19)"""
    sid = "B3w"
    ph = [("BL", "Baseline"), ("YK", "Yoked"), ("EA", "Equal Access"), ("WD", "Withdrawal"), ("RE", "Re-exposure")]
    LC, LT = csv(P_LPC), csv(P_LPT).set_index("test_id")

    def series(code):
        s = LC[LC.test_id.isin([f"c1_pupil_win_{code}_{g}" for g in ("Active", "Passive")])].set_index(
            "mouse_key").value.astype(float)
        assert s.index.is_unique, code
        return s

    vals = [series(c) for c, _ in ph]
    lo_, hi_ = min(float(v.min()) for v in vals), max(float(v.max()) for v in vals)
    assert -16 <= lo_ and hi_ <= 26, (lo_, hi_)
    cats = ["Base-\nline\nd3-5", "Yoked\nd6-10", "Equal\nAccess\nd11-13", "With-\ndrawal\nd14-16", "Re-ex-\nposure\nd17-18"]
    names = [nm for _, nm in ph]
    units = ["Baseline", "Yoked", "Equal Access", "day 14", "day 17"]
    fig, axs = G.figure("pupil, last 5 min − first\n5 min (% points)", ylim=(-43, 41), ybounds=(-16, 26),
                        yticks=range(-10, 21, 10))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 1.5, 2.5)
        G.band(ax, 3.5, 4.5)
        zero_line(ax)
        lays.append(G.draw(ax, pn, cats, vals, units))
        G.mean_line_gaps(ax, lays[-1])
        G.replay_band(ax, 1, y=31)
    G.titles(axs, lays)
    for ax, lay in zip(axs, lays):
        for i, (code, nm) in enumerate(ph):
            for g in ("Active", "Passive"):
                t_ = f"c1_pupil_win_{code}_{g}"
                p_raw, n, _ = G.within_signrank(vals[i], g, lay.panel)
                if not n:
                    continue
                qq, pp = c1_q_panel(lay.panel)[t_]
                assert abs(p_raw - pp) < 1e-9, (t_, lay.panel, p_raw, pp)
                p_use, adj = qq, "BH-c1"
                if lay.panel == "both":
                    assert abs(p_raw - float(LT.loc[t_, "p_head"])) < 1e-9, (t_, p_raw)
                    reg = {"csv": P_LPT, "where": {"test_id": t_}, "col": "q_bh"}
                else:
                    reg = None
                add_mark(sid, lay.panel, i, nm, "vs0", "exact Wilcoxon signed-rank", p_use, {"kind": "lpp", "test_id": t_},
                         group=g, adj=adj, p_raw=p_raw, reg=reg, n=n, what="last 5 min − first 5 min vs 0")
                mark_group(ax, lay, i, g, p_use)
    ra = LT.loc["c1_pupil_win_RE_Active"]
    assert float(ra.q_bh) < 0.05 and float(LT.loc["c1_pupil_win_EA_Active", "q_bh"]) >= 0.05
    assert all(float(LT.loc[f"c1_pupil_win_{c}_Passive", "q_bh"]) >= 0.05 for c, _ in ph)
    both = lays[2]
    lab_arrows(axs[2], f"Re-exposure: Active pupil larger in\nthe last 5 min, {kofn(ra.n_pos, ra.n)} mice", (2.2, -31),
               [G.tip(axs[2], both, 4, "below:Active")], starts=[(3.0, -31)])
    n_c1 = int((LT.comparison == "c1").sum())
    n3 = max(sum(1 for k in v.index if S.COHORT[k] == "new" and S.GROUP[k] == g) for v in vals for g in ("Active", "Passive"))
    key_fit(fig, G.sig_key(fig, f"exact Wilcoxon signed-rank vs 0, BH over {n_c1} within-session tests; new cohort alone "
                                f"({n3} mice): smallest p {FMT['m'](2.0 / 2 ** n3)}"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B3w_pupil_within_session.png")
    s11e, s11k = star11()
    L = lambda t, c, fm: R.c(P_LPT, {"test_id": t}, c, fm)  # noqa: E731

    def wl(code, g, kr=False):
        t = f"c1_pupil_win_{code}_{g}"
        if kr:
            return (f"{L(t, 'effect', 'e')} % 점 ({L(t, 'n', 'i')}마리 중 {L(t, 'n_pos', 'i')}마리 증가; Wilcoxon p "
                    f"{L(t, 'p_head', 'p')}, BH q {L(t, 'q_bh', 'p')})")
        return (f"{L(t, 'effect', 'e')} % points ({L(t, 'n_pos', 'i')} of {L(t, 'n', 'i')} mice up; Wilcoxon p "
                f"{L(t, 'p_head', 'p')}, BH q {L(t, 'q_bh', 'p')})")

    c2 = "; ".join(f"{nm} q {L(f'c2_pupil_win_{c}', 'q_bh', 'p')}" for c, nm in ph)
    # fix 1 (12-11): the message's numbers registered (the smallest Active - Passive-group q; the Equal Access count)
    q2min = R.c(P_LPT, {"comparison": "c2", "metric": "pupil_win"}, "q_bh", "p", agg="min")
    eaA_k, eaA_n = L("c1_pupil_win_EA_Active", "n_pos", "i"), L("c1_pupil_win_EA_Active", "n", "i")
    mk_en, mk_kr = marks_note(sid, "Every panel = the BH q over the package's within-session test set (comparison c1), "
                                   "as on slide 19: both cohorts = the package's q_bh; a cohort panel = this BH over the "
                                   "tests re-computed inside that cohort (3 new pupil mice per group cannot reach p < 0.05).",
                              "모든 칸 = 패키지의 세션 안 검정 묶음 (비교 c1) 에 BH 한 q (19번 슬라이드의 방식): 두 코호트 = 패키지의 "
                              "q_bh; 코호트 칸 = 그 코호트 안에서 다시 계산한 검정에 BH (새 코호트는 그룹마다 동공 쥐 3마리라 "
                              "p < 0.05 에 닿을 수 없음).")
    notes_en = [
        "[This slide] Pupil in 5-min windows inside the session: mean of the last 5 min (480-780 s) minus the first 5 min "
        "(0-300 s), in % points of the session pupil (% of each mouse's own days 3-5 mean); one value per mouse and phase "
        "(mean of its days). 20 pupil mice (whole-eye mice out; noisy sessions kept); on the yoked days the Passive group "
        "pupil is measured (drops delivered by replay). EXPLORATORY: COMBINED/LICK_PUPIL_PATTERNS_20261210 (RULES.md, "
        "RULES_v2.md, RULES_v3.md sealed before the tests); BH-FDR over the package's within-session test set (comparison "
        "c1), in every panel.",
        "[Within group, last − first 5 min, both cohorts] Active: " + "; ".join(
            f"{nm} {wl(c, 'Active')}" for c, nm in ph) + ". Passive group: " + "; ".join(
            f"{nm} {wl(c, 'Passive')}" for c, nm in ph) + ".",
        f"[Cohorts] Re-exposure Active: previous {L('c1_pupil_win_RE_Active', 'effect_prev', 'e')}, new "
        f"{L('c1_pupil_win_RE_Active', 'effect_new', 'e')} (heterogeneity p {L('c1_pupil_win_RE_Active', 'p_het', 'p')}); "
        f"Equal Access Active: previous {L('c1_pupil_win_EA_Active', 'effect_prev', 'e')}, new "
        f"{L('c1_pupil_win_EA_Active', 'effect_new', 'e')}; Passive group Re-exposure: previous "
        f"{L('c1_pupil_win_RE_Passive', 'effect_prev', 'e')}, new {L('c1_pupil_win_RE_Passive', 'effect_new', 'e')} "
        f"(heterogeneity p {L('c1_pupil_win_RE_Passive', 'p_het', 'p')}): the Passive-group rise at Re-exposure is the "
        f"previous cohort's.",
        f"[Active vs Passive group, the change] yoke-pair exact sign-flip, BH q: {c2} -> no detectable difference between "
        f"the groups.",
        "[Reading] A rise of the pupil within the morphine sessions, clear in the Active group at Re-exposure; the Passive "
        "group rises in direction (uncorrected p < 0.05 on the yoked days, Equal Access and Re-exposure) but not after "
        "BH, and the Active - Passive-group difference of the change is not detectable (q above), so 'detectable after BH "
        "in one group, not in the other' is not a group difference. The 5-min windows average every finite frame (noisy sessions kept), so a change of tracking quality within "
        "a session can be mixed in.",
        s11e,
        mk_en,
        "[Sources] COMBINED/LICK_PUPIL_PATTERNS_20261210/tables/tests.csv (c1_pupil_win_*, c2_pupil_win_*), "
        "mouse_change_values.csv; README_KR.md.",
    ]
    c2k = "; ".join(f"{nm} q {L(f'c2_pupil_win_{c}', 'q_bh', 'p')}" for c, nm in ph)
    notes_kr = [
        "[이 슬라이드] 세션 안 5분 창 동공: 마지막 5분 (480-780 s) 평균 − 처음 5분 (0-300 s) 평균, 세션 동공 (자기 3-5일 평균 대비 %) "
        "의 % 점; 쥐 x phase 마다 값 하나 (그 날들의 평균). 동공 쥐 20마리 (whole-eye 뺌; noisy 세션 넣음); yoked 날 Passive 그룹 "
        "동공도 잼 (replay 로 받은 drop). 탐색: COMBINED/LICK_PUPIL_PATTERNS_20261210 (RULES.md, RULES_v2.md, RULES_v3.md 를 검정 "
        "전에 봉인); BH-FDR 은 패키지의 세션 안 묶음 (c1) 안에서.",
        "[그룹 안, 마지막 − 처음 5분, 두 코호트] Active: " + "; ".join(
            f"{nm} {wl(c, 'Active', True)}" for c, nm in ph) + ". Passive 그룹: " + "; ".join(
            f"{nm} {wl(c, 'Passive', True)}" for c, nm in ph) + ".",
        f"[코호트] Re-exposure Active: 이전 {L('c1_pupil_win_RE_Active', 'effect_prev', 'e')}, 새 "
        f"{L('c1_pupil_win_RE_Active', 'effect_new', 'e')} (이질성 p {L('c1_pupil_win_RE_Active', 'p_het', 'p')}); Equal Access "
        f"Active: 이전 {L('c1_pupil_win_EA_Active', 'effect_prev', 'e')}, 새 {L('c1_pupil_win_EA_Active', 'effect_new', 'e')}; "
        f"Passive 그룹 Re-exposure: 이전 {L('c1_pupil_win_RE_Passive', 'effect_prev', 'e')}, 새 "
        f"{L('c1_pupil_win_RE_Passive', 'effect_new', 'e')} (이질성 p {L('c1_pupil_win_RE_Passive', 'p_het', 'p')}): Re-exposure "
        f"의 Passive 그룹 증가는 이전 코호트의 것.",
        f"[Active vs Passive 그룹, 변화] yoke pair 정확 sign-flip, BH q: {c2k} -> 그룹 사이 차이 안 보임.",
        "[읽기] 모르핀 세션 안에서 동공이 커짐, Re-exposure 의 Active 그룹에서 분명; Passive 그룹도 커지는 쪽이지만 (yoked 날, "
        "Equal Access, Re-exposure 에서 보정 전 p < 0.05) BH 뒤에는 아니고, 변화의 Active − Passive 그룹 차이도 안 보임 (위 q) -> "
        "'한 그룹은 BH 뒤 보이고 다른 그룹은 아님' 은 그룹 차이가 아님. 5분 창은 모든 유한 frame 의 평균이라 (noisy 세션 "
        "넣음) 세션 안 추적 질의 변화가 섞일 수 있음.",
        s11k,
        mk_kr,
        "[출처] COMBINED/LICK_PUPIL_PATTERNS_20261210/tables/tests.csv (c1_pupil_win_*, c2_pupil_win_*), "
        "mouse_change_values.csv; README_KR.md.",
    ]
    KL = lambda t, c: K(P_LPT, {"test_id": t}, c)  # noqa: E731
    cl = [claim("Re-exposure Active: last > first 5 min, BH q < 0.05",
                f"N['{KL('c1_pupil_win_RE_Active', 'q_bh')}'] < 0.05 and N['{KL('c1_pupil_win_RE_Active', 'effect')}'] > 0"),
          claim("Equal Access Active: up in direction, BH q >= 0.05",
                f"N['{KL('c1_pupil_win_EA_Active', 'q_bh')}'] >= 0.05 and N['{KL('c1_pupil_win_EA_Active', 'effect')}'] > 0"),
          claim("Passive group: no BH q below 0.05 in any phase",
                " and ".join(f"N['{KL(f'c1_pupil_win_{c}_Passive', 'q_bh')}'] >= 0.05" for c, _ in ph)),
          claim("Active vs Passive group change: no detectable difference",
                " and ".join(f"N['{KL(f'c2_pupil_win_{c}', 'q_bh')}'] >= 0.05" for c, _ in ph))]
    slide("B3w", "pupil within the session, last 5 min - first 5 min (LICK_PUPIL_PATTERNS)", f,
          "At Re-exposure the Active pupil was larger in the last than in the first 5 min; Passive group (own PR):\n"
          "no detectable change after BH",
          f"No detectable Active − Passive-group difference (q ≥ {q2min}); Equal Access: {eaA_k} of {eaA_n} Active up, not "
          f"after BH.",
          "Re-exposure 세션 안에서 Active 동공은 처음 5분보다 마지막 5분에 더 컸다;\nPassive 그룹 (own PR) 은 BH 뒤 변화 안 보임",
          f"Active − Passive 그룹 차이 안 보임 (q ≥ {q2min}); Equal Access: Active {eaA_n}마리 중 {eaA_k}마리 증가, BH 뒤 안 보임.",
          notes_en, notes_kr, cl, [P_LPT, P_LPC, P_AM])


# ----------------------------------------------------------------------------------------------- B5o other phases
def b5o():
    """B5o (PUPIL_EVENT_LOCKED): drop-locked pupil traces in Equal Access (days 11-13, every drop earned), rule 11;
    marks = the two windows 0-5 s and 5-10 s, Active vs Passive group, yoke-pair exact sign-flip of the per-mouse window
    values (both cohorts asserted = window_tests.csv; uncorrected on the figure, BH q in the notes); the lick GLM leads
    the label (E7 / NEW5); the other phases and the bout-onset-locked traces are in the notes"""
    sid = "B5o"
    ph = "Equal Access"
    xs, Y = _traces(ph)
    fig, axs, lays = _curve_fig(xs, Y, own_pr=True, ylim=(-16.4, 14.2))
    WT, MW = csv(P_PELW), csv(P_PELM)
    mw = MW[(MW.lock == "drop") & (MW.phase == ph)].set_index("mouse_key")
    for ax, lay in zip(axs, lays):
        y_prev = None
        for (x0, x1, wc, wn) in ((0.0, 5.0, "W05", "0-5 s"), (5.0, 10.0, "W510", "5-10 s")):
            v = mw[wc].astype(float)
            p, n, _ = G.family_sign_flip(v, lay.panel)
            row = WT[(WT.lock == "drop") & (WT.window == wc) & (WT.phase == ph)].iloc[0]
            reg = None
            if lay.panel == "both":
                assert abs(p - float(row.signflip_p)) < 1e-9, (wc, p, row.signflip_p)
                reg = {"csv": P_PELW, "where": {"lock": "drop", "window": wc, "phase": ph}, "col": "signflip_p"}
            _wmark(sid, ax, lay, x0 + 0.1, x1 - 0.1, p, wc, wn, "AvsP", "yoke-pair exact sign-flip",
                   {"kind": "pel_win", "lock": "drop", "phase": ph, "col": wc}, reg=reg, n=n,
                   what="Active vs Passive group (window)", side="left" if wc == "W05" else "right")
    Q = csv(P_PELQ)
    qv = lambda coh, src, meas, c: float(Q[(Q.cohort == coh) & (Q.source == src) & (Q.phase == ph)  # noqa: E731
                                           & (Q.measure == meas)][c].iloc[0])
    assert qv("prev", "E7 (D3 v6 s13 rule)", "lick_adjusted_minus_pre", "p") >= 0.05
    assert qv("new", "NEW5", "glm_lick_adjusted", "p") >= 0.05
    w05 = WT[(WT.lock == "drop") & (WT.window == "W05") & (WT.phase == ph)].iloc[0]
    assert float(w05.signflip_p) >= 0.05
    if V4_PLAIN_PUPIL:                            # v4: the plain trace first (the lick GLM stays in the notes)
        lab_arrows(axs[2], "raw trace, 0-5 s after a drop:\nActive higher in "
                           f"{kofn(w05.k_pos, w05.n_families)} yoke pairs,\nno detectable difference",
                   (2.4, -12.6), [G.tip_curve(axs[2], lays[2], 2.5, frm="below")], starts=[(2.5, -12.6)])
    else:
        lab_arrows(axs[2], "lick GLM first: previous gap = a\npre-drop offset (removed: ns), new ns;\nraw trace 0-5 s: Active "
                           f"higher in\n{kofn(w05.k_pos, w05.n_families)} yoke pairs, no detectable difference",
                   (2.4, -12.6), [G.tip_curve(axs[2], lays[2], 2.5, frm="below")], starts=[(2.5, -12.6)])
    key_fit(fig, G.sig_key(fig, "Active vs Passive group per window, yoke-pair exact sign-flip, uncorrected (BH q in "
                                "the notes)"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B5o_drop_traces_equal_access.png")
    QQ = lambda coh, src, meas, c: R.c(P_PELQ, {"cohort": coh, "source": src, "phase": p_, "measure": meas}, c,  # noqa: E731
                                       "p" if c == "p" else "m")
    WW = lambda lock, w, p2, c, fm: R.c(P_PELW, {"lock": lock, "window": w, "phase": p2}, c, fm)  # noqa: E731
    lines_en, lines_kr = [], []
    for p_ in ("Baseline", "Equal Access", "Withdrawal", "Re-exposure"):
        e7 = [("reward_peak_no_lick_model", "reward-only kernel", "보상만 kernel"),
              ("reward_peak_lick_adjusted", "with licks in the model", "lick 을 모델에 넣으면"),
              ("reward_pre_lick_adjusted", "pre-drop level (lick model)", "drop 전 수준 (lick 모델)")]
        pe = "; ".join(f"{nm} {QQ('prev', 'E7', m, 'median_A')} vs {QQ('prev', 'E7', m, 'median_P')} (p "
                       f"{QQ('prev', 'E7', m, 'p')})" for m, nm, _ in e7)
        pk = "; ".join(f"{nk} {QQ('prev', 'E7', m, 'median_A')} vs {QQ('prev', 'E7', m, 'median_P')} (p "
                       f"{QQ('prev', 'E7', m, 'p')})" for m, _, nk in e7)
        off = f"{QQ('prev', 'E7 (D3 v6 s13 rule)', 'lick_adjusted_minus_pre', 'p')}"
        nw = (f"{QQ('new', 'NEW5', 'glm_lick_adjusted', 'median_A')} vs {QQ('new', 'NEW5', 'glm_lick_adjusted', 'median_P')} "
              f"(p {QQ('new', 'NEW5', 'glm_lick_adjusted', 'p')})")
        lines_en.append(f"{p_}: previous (E7) {pe}; lick-adjusted minus the pre-drop level p {off}; new (NEW5) "
                        f"lick-adjusted {nw}")
        lines_kr.append(f"{p_}: 이전 (E7) {pk}; lick 보정 − drop 전 수준 p {off}; 새 (NEW5) lick 보정 {nw}")
    raw_en = "; ".join(
        f"{p2} 0-5 s d {WW('drop', 'W05', p2, 'effect', 'e')} ({WW('drop', 'W05', p2, 'k_pos', 'i')} of "
        f"{WW('drop', 'W05', p2, 'n_families', 'i')}, p {WW('drop', 'W05', p2, 'signflip_p', 'p')}, BH q "
        f"{WW('drop', 'W05', p2, 'bh_q', 'p')}), 5-10 s d {WW('drop', 'W510', p2, 'effect', 'e')} (p "
        f"{WW('drop', 'W510', p2, 'signflip_p', 'p')}, BH q {WW('drop', 'W510', p2, 'bh_q', 'p')})"
        for p2 in ("Baseline", "Equal Access", "Withdrawal", "Re-exposure"))
    raw_kr = "; ".join(
        f"{p2} 0-5 s d {WW('drop', 'W05', p2, 'effect', 'e')} ({WW('drop', 'W05', p2, 'n_families', 'i')}개 중 "
        f"{WW('drop', 'W05', p2, 'k_pos', 'i')}개, p {WW('drop', 'W05', p2, 'signflip_p', 'p')}, BH q "
        f"{WW('drop', 'W05', p2, 'bh_q', 'p')}), 5-10 s d {WW('drop', 'W510', p2, 'effect', 'e')} (p "
        f"{WW('drop', 'W510', p2, 'signflip_p', 'p')}, BH q {WW('drop', 'W510', p2, 'bh_q', 'p')})"
        for p2 in ("Baseline", "Equal Access", "Withdrawal", "Re-exposure"))
    bout = "; ".join(f"{p2} 0-5 s q {WW('bout', 'W05', p2, 'bh_q', 'p')}, 5-10 s q {WW('bout', 'W510', p2, 'bh_q', 'p')}"
                     for p2 in ("Baseline", "Equal Access", "Withdrawal", "Re-exposure"))
    SS = lambda p2, c, fm: R.c(P_PELS, {"lock": "drop", "phase": p2}, c, fm)  # noqa: E731
    s11 = "; ".join(f"{p2} median Active {SS(p2, 'median_A', 'm')} vs Passive group (own PR) {SS(p2, 'median_P', 'm')}, "
                    f"yoke-pair d {SS(p2, 'fam_d', 'e')} ({SS(p2, 'k_pos', 'i')} of {SS(p2, 'n_fam', 'i')} pupil yoke "
                    f"pairs, sign-flip p {SS(p2, 'fam_p', 'p')})" for p2 in ("Equal Access", "Re-exposure"))
    s11k = "; ".join(f"{p2} 중앙값 Active {SS(p2, 'median_A', 'm')} vs Passive 그룹 (own PR) {SS(p2, 'median_P', 'm')}, "
                     f"yoke pair d {SS(p2, 'fam_d', 'e')} (동공 yoke pair {SS(p2, 'n_fam', 'i')}개 중 {SS(p2, 'k_pos', 'i')}개, "
                     f"sign-flip p {SS(p2, 'fam_p', 'p')})" for p2 in ("Equal Access", "Re-exposure"))
    mk_en, mk_kr = marks_note(sid, "The figure marks are uncorrected; the package's BH q (8 tests of this lock) are in "
                                   "[Raw traces] above.",
                              "그림 표시는 보정 없음; 패키지의 BH q (이 lock 의 검정 8개) 는 위 [raw trace] 에.")
    notes_en = [
        "[This slide] Pupil around each earned drop in Equal Access (days 11-13), first 780 s: % of the mouse's own days "
        "3-5 mean, minus its -2 to -0.1 s mean (no lick adjustment); one trace per mouse (mean of its days, >= 3 valid "
        "events per day); thick line = group mean, band = 95 % t-interval across mice (cut at the axis). 20 pupil mice, "
        "8 yoke pairs with pupil on both sides (6 previous, 2 new). EXPLORATORY: COMBINED/PUPIL_EVENT_LOCKED_20261210 "
        "(RULES.md sealed before the results; RULES_v2.md = the user's 'lick-adjusted first'). Equal Access is drawn; the "
        "other phases are below.",
        "[Lick GLM first] (E7 previous, all usable sessions, % of session median; NEW5 new, baseline days 3-5; mouse = unit, "
        "group medians, exact Mann-Whitney, uncorrected) " + ". ".join(lines_en) + ". Reading: in Equal Access the previous "
        "gap is a pre-drop offset (it goes away when the pre-drop level is removed); at Re-exposure the previous gap goes "
        "away with licks in the model; at Withdrawal (natural reward) the previous lick-adjusted Active response is smaller "
        "and is not a pre-drop offset (uncorrected p above); the new cohort shows no detectable difference in any phase "
        "(3 v 3 mice).",
        f"[Raw traces, yoke-pair exact sign-flip, BH q over the 8 tests of this lock] {raw_en} -> no detectable difference "
        f"in any phase or window.",
        f"[Lick-bout-locked traces (bout onset)] Active vs Passive group, BH q: {bout} -> no detectable difference; bout "
        f"onset is itself a lick, so movement and pupil cannot be separated (no lick-adjusted version).",
        "[Next to slide 36] PU06 (0-2 s after a drop, without the lick GLM: per-mouse lick-count adjustment) reads Equal "
        "Access and Re-exposure as Active smaller (slide 36); the lick GLM and these raw 0-5 s traces do not.",
        f"[★11 intake] earned drops (first 780 s, pupil yoke pairs): {s11}. Yoke pairing does not remove this intake "
        f"difference: from day 11 a gap reads as choice history + dose.",
        mk_en,
        "[Sources] COMBINED/PUPIL_EVENT_LOCKED_20261210/tables/mouse_phase_traces.csv, mouse_phase_windows.csv, "
        "window_tests.csv, lick_adjusted_quotes.csv (E7 = PREV_new_methods/E7_pupil_glm, NEW5 = BEHAV_items/NEW5), "
        "star11.csv; README_KR.md.",
    ]
    notes_kr = [
        "[이 슬라이드] Equal Access (11-13일) 의 얻은 drop 마다의 동공, 처음 780 s: 자기 3-5일 평균 대비 %, 그 -2 ~ -0.1 s 평균을 "
        "뺌 (lick 보정 없음); 쥐마다 trace 하나 (그 날들의 평균, 날마다 유효 사건 3개 이상); 굵은 선 = 그룹 평균, 띠 = 쥐 사이 "
        "95 % t 구간 (축에서 자름). 동공 쥐 20마리, 두 쪽 모두 동공이 있는 yoke pair 8개 (이전 6, 새 2). 탐색: "
        "COMBINED/PUPIL_EVENT_LOCKED_20261210 (RULES.md 는 결과 전 봉인; RULES_v2.md = 사용자의 'lick 보정 먼저'). 그림은 "
        "Equal Access; 다른 phase 는 아래.",
        "[lick GLM 먼저] (E7 이전, 쓸 수 있는 모든 세션, 세션 중앙값 대비 %; NEW5 새, baseline 3-5일; 쥐 = 단위, 그룹 중앙값, "
        "정확 Mann-Whitney, 보정 없음) " + ". ".join(lines_kr) + ". 읽기: Equal Access 의 이전 차이는 drop 전 offset (drop 전 "
        "수준을 빼면 사라짐); Re-exposure 의 이전 차이는 lick 을 모델에 넣으면 사라짐; Withdrawal (natural reward) 에서는 이전 코호트 "
        "lick 보정 Active 반응이 더 작고 drop 전 offset 이 아님 (위의 보정 전 p); 새 코호트는 모든 phase 에서 차이 안 보임 "
        "(3 대 3).",
        f"[raw trace, yoke pair 정확 sign-flip, 이 lock 의 검정 8개 BH q] {raw_kr} -> 어느 phase · 창에서도 차이 안 보임.",
        f"[lick-bout 에 맞춘 trace (bout onset)] Active vs Passive 그룹, BH q: {bout} -> 차이 안 보임; bout onset 자체가 lick "
        f"이라 움직임과 동공을 나눌 수 없음 (lick 보정 판 없음).",
        "[36번 슬라이드 옆] PU06 (drop 뒤 0-2 s, lick GLM 없이: 쥐마다 lick 수 보정) 은 Equal Access 와 Re-exposure 에서 Active 가 "
        "작다고 읽음 (36번 슬라이드); lick GLM 과 이 raw 0-5 s trace 는 그렇게 읽지 않음.",
        f"[★11 섭취] 얻은 drop (처음 780 s, 동공 yoke pair): {s11k}. yoke pair는 이 섭취 차이를 없애지 않음: 11일부터 차이는 "
        f"선택 이력 + 양으로 읽음.",
        mk_kr,
        "[출처] COMBINED/PUPIL_EVENT_LOCKED_20261210/tables/mouse_phase_traces.csv, mouse_phase_windows.csv, window_tests.csv, "
        "lick_adjusted_quotes.csv (E7 = PREV_new_methods/E7_pupil_glm, NEW5 = BEHAV_items/NEW5), star11.csv; README_KR.md.",
    ]
    KW = lambda lock, w, p2: K(P_PELW, {"lock": lock, "window": w, "phase": p2}, "signflip_p")  # noqa: E731
    KQ = lambda coh, src, p2, meas: K(P_PELQ, {"cohort": coh, "source": src, "phase": p2, "measure": meas}, "p")  # noqa: E731
    cl = [claim("raw traces: no detectable difference in any phase or window (uncorrected sign-flip p >= 0.05)",
                " and ".join(f"N['{KW('drop', w, p2)}'] >= 0.05" for w in ("W05", "W510")
                             for p2 in ("Baseline", "Equal Access", "Withdrawal", "Re-exposure"))),
          claim("bout-onset-locked: no detectable difference (BH q >= 0.05)", " and ".join(
              f"N['{K(P_PELW, {'lock': 'bout', 'window': w, 'phase': p2}, 'bh_q')}'] >= 0.05" for w in ("W05", "W510")
              for p2 in ("Baseline", "Equal Access", "Withdrawal", "Re-exposure"))),
          claim("lick GLM: previous Equal Access gap = pre-drop offset (offset removed p >= 0.05), new no detectable "
                "difference in any phase",
                f"N['{KQ('prev', 'E7 (D3 v6 s13 rule)', 'Equal Access', 'lick_adjusted_minus_pre')}'] >= 0.05 and "
                f"N['{KQ('prev', 'E7', 'Equal Access', 'reward_pre_lick_adjusted')}'] < 0.05 and " + " and ".join(
                    f"N['{KQ('new', 'NEW5', p2, 'glm_lick_adjusted')}'] >= 0.05"
                    for p2 in ("Baseline", "Equal Access", "Withdrawal", "Re-exposure")))]
    slide("B5o", "drop-locked pupil traces, Equal Access (PUPIL_EVENT_LOCKED; lick GLM first)", f,
          "Equal Access, drop-locked pupil trace: with licks in the GLM, the drop response shows\n"
          "no detectable Active − Passive-group (own PR) difference",
          "Lick GLM: the previous-cohort gap is a pre-drop offset (new: ns); raw and lick-bout-locked traces: no detectable "
          "difference.",
          "Equal Access, drop 에 맞춘 동공 trace: lick GLM 으로 보면 drop 반응에서\nActive 쥐와 Passive 그룹 (own PR) 사이 "
          "차이가 보이지 않는다",
          "lick GLM: 이전 코호트 차이는 drop 전 offset (새: ns); raw trace 와 lick-bout 에 맞춘 trace: 차이 안 보임.",
          notes_en, notes_kr, cl, [P_PELT, P_PELW, P_PELM, P_PELQ, P_PELS])


# ----------------------------------------------------------------------------------------------- B6g grip loss (H08)
def b6g():
    """B6g (audit H08; C02_drugfilter held-out tests): held-out AUC of the pause GLM with reward rate only, natural-reward
    days vs morphine days, per mouse; THE RULE (two columns, own-PR days only); marks = the change inside each group,
    exact Wilcoxon signed-rank (both cohorts asserted = DF_heldout_tests.csv pooled; cohort panels = its prev / new)"""
    sid = "B6g"
    A = csv(P_DFA)
    A = A[A.model == "reward rate + cohort"]
    vals = [A[A.days == d].set_index("mouse").auc.astype(float) for d in ("free", "mor")]
    assert all(v.index.is_unique and len(v) == 22 for v in vals)
    for g in ("Active", "Passive"):
        dd = mv_s(f"DF_heldout_griploss_{g}")
        assert all(abs((vals[0][k] - vals[1][k]) - x) < 1e-9 for k, x in dd.items()), g
    lo_, hi_ = min(float(v.min()) for v in vals), max(float(v.max()) for v in vals)
    assert 0.3 <= lo_ and hi_ <= 0.95, (lo_, hi_)
    cats = ["natural-reward\ndays 4-5, 14-16", "morphine days\n11-13, 17-18"]
    units = ["natural reward", "morphine"]
    fig, axs = G.figure("held-out AUC of reward rate\n(pauses, pause GLM)", ylim=(0.0, 1.3), ybounds=(0.3, 0.95),
                        yticks=[0.3, 0.5, 0.7, 0.9])
    G.use_own_pr_legend(fig)
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, 0.5, 1.5)
        lays.append(G.draw(ax, pn, cats, vals, units))
    G.titles(axs, lays)
    DH = csv(P_DFH)
    gl = DH[DH.comparison.str.startswith("grip loss")]
    for ax, lay in zip(axs, lays):
        placed = []
        for g in ("Active", "Passive"):
            scope = {"both": "pooled", "prev": "prev", "new": "new"}[lay.panel]
            row = gl[(gl.group == g) & (gl.scope == scope)]
            assert len(row) == 1
            reg = {"csv": P_DFH, "where": {"group": g, "comparison": row.comparison.iloc[0], "scope": scope},
                   "col": "p_signrank_exact"}
            p, n = within_p(sid, lay, 0, 1, g, mv_s(f"DF_heldout_griploss_{g}"),
                            {"kind": "mv", "test_id": f"DF_heldout_griploss_{g}"}, "natural-reward -> morphine days",
                            reg_want=float(row.p_signrank_exact.iloc[0]), reg=reg, what="change inside the group")
            sg = -1 if g == "Active" else 1
            x0, x1 = sg * G.OFF, 1 + sg * G.OFF
            placed.append((x0, x1, stars_within_c(ax, lay, 0, 1, g, p, floor_y=stack_floor(ax, placed, x0, x1))))
    ga = gl[(gl.group == "Active") & (gl.scope == "pooled")].iloc[0]
    gp = gl[(gl.group == "Passive") & (gl.scope == "pooled")].iloc[0]
    assert ga.p_signrank_exact < 0.05 and gp.p_signrank_exact < 0.05
    both = lays[2]
    lab_arrows(axs[2], f"lower on morphine days:\nActive {kofn(ga.n_a_gt_b, ga.n_mice)}, Passive group\n"
                       f"{kofn(gp.n_a_gt_b, gp.n_mice)} mice", (0.5, 0.135),
               [G.tip(axs[2], both, 1, "below:Active"), G.tip(axs[2], both, 1, "below:Passive")],
               starts=[(0.5, 0.135), (0.9, 0.135)])
    key_fit(fig, G.sig_key(fig, "colour: the change inside each group, natural-reward -> morphine days, Wilcoxon"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B6g_grip_loss.png")
    s11e, s11k = star11()
    D = lambda g, comp, scope, c, fm: R.c(P_DFH, {"group": g, "comparison": comp, "scope": scope}, c, fm)  # noqa: E731
    GL = ga.comparison
    FL, RF, RR = ("morphine days: + lick filter vs reward filter", "morphine days: reward filter vs reward rate",
                  "morphine days: reward + lick filters vs reward rate")

    def gline(g, kr=False):
        parts = []
        for sc, nm_en, nm_kr in (("pooled", "both cohorts", "두 코호트"), ("prev", "previous", "이전"), ("new", "new", "새")):
            a, b = D(g, GL, sc, "mean_a", "f2"), D(g, GL, sc, "mean_b", "f2")
            k, n, p = D(g, GL, sc, "n_a_gt_b", "i"), D(g, GL, sc, "n_mice", "i"), D(g, GL, sc, "p_signrank_exact", "p")
            parts.append(f"{nm_kr} {a} vs {b} ({n}마리 중 {k}마리 낮아짐, Wilcoxon p {p})" if kr else
                         f"{nm_en} {a} vs {b} ({k} of {n} mice lower on morphine days, Wilcoxon p {p})")
        return "; ".join(parts)

    def fline(kr=False):
        out = []
        for comp, en, ko in ((RR, "reward + lick filters vs reward rate", "reward + lick filter vs reward rate"),
                             (RF, "reward filter vs reward rate", "reward filter vs reward rate"),
                             (FL, "+ lick filter over the reward filter", "reward filter 위에 lick filter 더하기")):
            sub = []
            for g, ge, gk in (("Active", "Active", "Active"), ("Passive", "Passive group (own PR)", "Passive 그룹 (own PR)")):
                k, n, p = (D(g, comp, "pooled", "n_a_gt_b", "i"), D(g, comp, "pooled", "n_mice", "i"),
                           D(g, comp, "pooled", "p_signrank_exact", "p"))
                kn, nn = D(g, comp, "new", "n_a_gt_b", "i"), D(g, comp, "new", "n_mice", "i")
                sub.append(f"{gk} {n}마리 중 {k}마리 (p {p}; 새 {nn}마리 중 {kn})" if kr else
                           f"{ge} {k} of {n} mice (p {p}; new {kn} of {nn})")
            out.append(f"{ko}: " + ", ".join(sub) if kr else f"{en}: " + ", ".join(sub))
        return "; ".join(out)

    def gm(g):
        """fix 1 (12-11): the mean held-out AUC of reward rate, + reward filter, + lick filter (morphine days, pooled);
        the '+ lick filter' row's reference (mean_b) is the reward-filter AUC (asserted; registered for the claim)"""
        assert D(g, FL, "pooled", "mean_b", "f2") == D(g, RF, "pooled", "mean_a", "f2")
        return (D(g, RF, "pooled", "mean_b", "f2"), D(g, RF, "pooled", "mean_a", "f2"), D(g, FL, "pooled", "mean_a", "f2"))

    m09 = (R.c(P_M09, {"scenario": "clock_only"}, "share_absorbed_by_matched_H", "pct", agg="min"),
           R.c(P_M09, {"scenario": "clock_only"}, "share_absorbed_by_matched_H", "pct", agg="max"),
           R.c(P_M09, {"scenario": "clock_only"}, "share_recovered_time_HT", "pct", agg="min"),
           R.c(P_M09, {"scenario": "clock_only"}, "share_recovered_time_HT", "pct", agg="max"))
    mk_en, mk_kr = marks_note(sid, "Both cohorts = DF_heldout_tests.csv pooled; cohort panels = its prev / new rows (4 new "
                                   "mice per group cannot reach p < 0.05).",
                              "두 코호트 = DF_heldout_tests.csv pooled; 코호트 칸 = 그 prev / new 행 (새 코호트는 그룹마다 "
                              "4마리라 p < 0.05 에 닿을 수 없음).")
    notes_en = [
        "[This slide] pause GLM, held out (COMBINED/C02_drugfilter; leave one mouse out inside its group): how well reward "
        "rate alone predicts the pauses (>= 30 s without a lick) of the held-out mouse, AUC, on the natural-reward days "
        "(4-5, 14-16) vs the morphine days (11-13, 17-18); one value per mouse and day set. The package calls the decrease "
        "from natural-reward to morphine days 'grip loss' (reward rate, drug-free vs morphine days).",
        f"[Within group, AUC natural-reward vs morphine days] Active: {gline('Active')}. Passive group (own PR): "
        f"{gline('Passive')}.",
        f"[Registered, assays_models] Active {wit_en('AM', 'DF_heldout_griploss_Active', 'AUC')}; Passive group (own PR) "
        f"{wit_en('AM', 'DF_heldout_griploss_Passive', 'AUC')}.",
        f"[Held-out gain, which filter] on the morphine days: {fline()}; mean AUC, Active: reward rate {gm('Active')[0]} -> "
        f"reward filter {gm('Active')[1]} -> + lick filter {gm('Active')[2]}; Passive group (own PR): {gm('Passive')[0]} -> "
        f"{gm('Passive')[1]} -> {gm('Passive')[2]} -> for the Active mice the reward filter adds more than the lick filter, "
        f"for the Passive group the lick filter adds more; the Passive-group gain is mainly the previous cohort's.",
        "[Reading] Reward rate tracks the pauses less on morphine days in both groups (the drug filter of slide 39 captures "
        "the part tied to each drop). The Active vs Passive group comparison of this loss is not tested here.",
        f"[Time in session (audit M09)] whether the late-session rise of pauses is 'explained by history' cannot be said: "
        f"in simulations a planted clock-time effect was largely absorbed by the history GLM (share absorbed "
        f"{m09[0]}-{m09[1]} %), and a time term recovered only {m09[2]}-{m09[3]} % of it (I13_followup/I13-06/pause_glm/"
        f"tables/s10_recovery_simulation.csv).",
        s11e,
        mk_en,
        "[Sources] COMBINED/C02_drugfilter/DF_heldout_tests.csv, DF_lomo_auc_per_mouse.csv (model 'reward rate + cohort'); "
        "COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (DF_heldout_griploss_*).",
    ]
    notes_kr = [
        "[이 슬라이드] pause GLM, held out (COMBINED/C02_drugfilter; 그룹 안에서 쥐 하나씩 빼기): reward rate 만으로 뺀 쥐의 pause "
        "(lick 없이 30 s 이상) 를 얼마나 맞히나, AUC, natural reward 날 (4-5, 14-16) vs 모르핀 날 (11-13, 17-18); 쥐 x 날 묶음마다 "
        "값 하나. 패키지는 natural reward 날에서 모르핀 날로의 감소를 'grip loss' (reward rate, drug-free vs morphine days) 라 부름.",
        f"[그룹 안, natural reward 날 vs 모르핀 날 AUC] Active: {gline('Active', True)}. Passive 그룹 (own PR): "
        f"{gline('Passive', True)}.",
        f"[등록, assays_models] Active {wit_kr('AM', 'DF_heldout_griploss_Active', 'AUC')}; Passive 그룹 (own PR) "
        f"{wit_kr('AM', 'DF_heldout_griploss_Passive', 'AUC')}.",
        f"[held-out 이득, 어느 filter] 모르핀 날: {fline(True)}; 평균 AUC, Active: reward rate {gm('Active')[0]} -> reward filter "
        f"{gm('Active')[1]} -> + lick filter {gm('Active')[2]}; Passive 그룹 (own PR): {gm('Passive')[0]} -> {gm('Passive')[1]} "
        f"-> {gm('Passive')[2]} -> Active 쥐는 reward filter 가 lick filter 보다 더 더하고, Passive 그룹은 lick filter 가 더 더함; "
        f"Passive 그룹 이득은 주로 이전 코호트의 것.",
        "[읽기] 두 그룹 모두 모르핀 날에는 reward rate 가 pause 를 덜 따라감 (39번 슬라이드의 drug filter 가 drop 마다 묶인 부분을 "
        "잡음). 이 감소의 Active vs Passive 그룹 비교는 여기서 검정하지 않음.",
        f"[세션 안 시간 (audit M09)] 세션 후반 pause 증가가 '이력으로 설명됨' 인지는 말할 수 없음: 모의실험에서 심은 시계 시간 효과를 "
        f"이력 GLM 이 대부분 흡수했고 (흡수 비율 {m09[0]}-{m09[1]} %), 시간 항은 그 {m09[2]}-{m09[3]} % 만 회복 "
        f"(I13_followup/I13-06/pause_glm/tables/s10_recovery_simulation.csv).",
        s11k,
        mk_kr,
        "[출처] COMBINED/C02_drugfilter/DF_heldout_tests.csv, DF_lomo_auc_per_mouse.csv (model 'reward rate + cohort'); "
        "COMBINED/PI_ONE_COHORT_20261209/assays_models/tests.csv + mouse_values.csv (DF_heldout_griploss_*).",
    ]
    KD = lambda g, sc: K(P_DFH, {"group": g, "comparison": GL, "scope": sc}, "p_signrank_exact")  # noqa: E731
    KD2 = lambda g, sc, c: K(P_DFH, {"group": g, "comparison": GL, "scope": sc}, c)  # noqa: E731
    cl = [claim("both groups: AUC lower on morphine days, pooled Wilcoxon p < 0.05",
                f"N['{KD('Active', 'pooled')}'] < 0.05 and N['{KD('Passive', 'pooled')}'] < 0.05"),
          claim("in direction in both cohorts (mean a > mean b)", " and ".join(
              f"N['{KD2(g, sc, 'mean_a')}'] > N['{KD2(g, sc, 'mean_b')}']" for g in ("Active", "Passive")
              for sc in ("prev", "new"))),
          # fix 1 (12-11): the message's 'every Passive-group mouse'; which filter adds more (notes)
          claim("every Passive-group mouse lower on morphine days", f"N['{KD2('Passive', 'pooled', 'n_a_gt_b')}'] == "
                f"N['{KD2('Passive', 'pooled', 'n_mice')}']"),
          claim("Active: the reward filter adds more than the lick filter; Passive group: the lick filter adds more",
                " and ".join(f"(N['{K(P_DFH, {'group': g, 'comparison': RF, 'scope': 'pooled'}, 'mean_a')}'] - "
                             f"N['{K(P_DFH, {'group': g, 'comparison': RF, 'scope': 'pooled'}, 'mean_b')}']) {op} "
                             f"(N['{K(P_DFH, {'group': g, 'comparison': FL, 'scope': 'pooled'}, 'mean_a')}'] - "
                             f"N['{K(P_DFH, {'group': g, 'comparison': FL, 'scope': 'pooled'}, 'mean_b')}'])"
                             for g, op in (("Active", ">"), ("Passive", "<"))))]
    slide("B6g", "pause GLM held out: reward rate predicts pauses less on morphine days (grip loss, audit H08)", f,
          "Pause GLM, held out: reward rate predicted pauses less on morphine days than on natural-reward days,\n"
          "in both groups",
          f"Every Passive-group (own PR) mouse and {D('Active', GL, 'pooled', 'n_a_gt_b', 'i')} of "
          f"{D('Active', GL, 'pooled', 'n_mice', 'i')} Active mice; both cohorts point this way.",
          "pause GLM, held out: 모르핀 날에는 natural reward 날보다 reward rate 가 pause 를\n덜 예측했다, 두 그룹 모두",
          f"Passive 그룹 (own PR) 모든 쥐와 Active {D('Active', GL, 'pooled', 'n_mice', 'i')}마리 중 "
          f"{D('Active', GL, 'pooled', 'n_a_gt_b', 'i')}마리; 두 코호트 모두 이 방향.",
          notes_en, notes_kr, cl, [P_DFH, P_DFA, P_AM, P_AMV])


# ----------------------------------------------------------------------------------------------- B9h frozen transfer (H11)
def b9h():
    """B9h (audit H11; PYD heldout N12 / N13 / FX03): the EFA addiction score fitted on the previous cohort (in-sample)
    and applied unchanged to the 8 new mice (held out); one column, THE RULE; marks = previous: yoke-pair sign-flip of the
    in-sample scores; new: the registered held-out test (exact Mann-Whitney, one-sided); both cohorts: yoke-pair
    sign-flip on the one scale (descriptive)"""
    sid = "B9h"
    PV, HV = csv(P_N12P), csv(P_N12H)
    v = pd.concat([PV.set_index("mouse_key").score_0to100.astype(float),
                   HV.set_index("mouse_key").heldout_score_0to100.astype(float)])
    assert v.index.is_unique and len(v) == 22
    assert all(S.COHORT[k] == "prev" for k in PV.mouse_key) and all(S.COHORT[k] == "new" for k in HV.mouse_key)
    assert v.between(0, 140).all()
    vals = [v]
    cats = ["addiction score"]
    fig, axs = G.figure("addiction score (0-100 = the\nrange of the previous fit)", ylim=(-82, 176), ybounds=(0, 140),
                        yticks=range(0, 141, 20))
    lays = []
    for ax, pn in zip(axs, G.PANELS):
        G.band(ax, -0.5, 0.5)
        lays.append(G.draw(ax, pn, cats, vals, ["score"]))
    custom_titles(axs, ["14 mice, 6 yoke pairs\n(fitted here: in-sample)", "8 mice, 4 yoke pairs\n(held out: not fitted)",
                        "22 mice, 10 yoke pairs\n(on the previous scale)"])
    for lay, want in zip(lays, ((14, 6), (8, 4), (22, 10))):
        assert lay.counts[0] == want, (lay.panel, lay.counts[0])
    J = jload(P_N12J)["N12"]["heldout_test"]
    for ax, lay in zip(axs, lays):
        if lay.panel == "new":
            a = [v[k] for k in G.panel_mice("new") if S.GROUP[k] == "Active"]
            b = [v[k] for k in G.panel_mice("new") if S.GROUP[k] == "Passive"]
            p = mwu_greater(a, b)
            assert abs(p - float(J["p_one_sided"])) < 1e-9 and min(a) > max(b)
            add_mark(sid, "new", 0, "addiction score (held out)", "mwu", "exact Mann-Whitney (one-sided, A > P)", p,
                     {"kind": "n12", "alt": "greater"}, n=len(a) + len(b), what="Active vs Passive group (held out)")
        else:
            p, n, _ = G.family_sign_flip(v, lay.panel)
            add_mark(sid, lay.panel, 0, "addiction score", "AvsP", "yoke-pair exact sign-flip", p, {"kind": "n12"}, n=n,
                     what="Active vs Passive group")
        stars_c(ax, lay, 0, p)
    fd = G.family_d(lays[2], 0)
    kpos = sum(1 for d in fd.values() if d > 0)
    lab_arrows(axs[1], "frozen previous model:\nall 4 new Active above\nall 4 Passive-group mice", (0.0, -42),
               [G.tip(axs[1], lays[1], 0, frm="below")])
    lab_arrows(axs[2], f"one scale: Active\nhigher in {kofn(kpos, len(fd))}\nyoke pairs", (0.0, -42),
               [G.tip(axs[2], lays[2], 0, frm="below")])
    key_fit(fig, G.sig_key(fig, "Active vs Passive group: yoke-pair sign-flip; new (held out): exact Mann-Whitney, "
                                "one-sided (registered)"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B9h_frozen_addiction_score.png")
    s11e, s11k = star11()
    Jn = lambda *p_, fm="m": R.j(P_N12J, ["N12"] + list(p_), fm)  # noqa: E731
    N13 = lambda c, fm: R.c(P_N13D, {"config": "nopupil", "variant": "all", "task": "group"}, c, fm)  # noqa: E731
    fx = lambda c: R.j(P_N12J, ["FX03", c], "i")  # noqa: E731
    mk_en, mk_kr = marks_note(sid, "The new-cohort mark = the registered held-out test (N12 heldout_test); the previous "
                                   "panel is in-sample (the model was fitted on these mice) and the both-cohorts panel "
                                   "mixes fitted and held-out mice: both descriptive.",
                              "새 코호트 표시 = 등록된 held-out 검정 (N12 heldout_test); 이전 칸은 in-sample (이 쥐들로 "
                              "모델을 맞춤), 두 코호트 칸은 맞춘 쥐와 뺀 쥐가 섞임: 둘 다 기술.")
    notes_en = [
        "[This slide] N12 frozen transfer (PYD/heldout, HELDOUT_DECISIONS_20261202): an EFA addiction score (2 factors of "
        "the day-level PR / lick / drop features, composite scaled 0-100 on the previous fit) was fitted on the 14 previous "
        "mice and applied unchanged to the 8 new mice, which were not used in the fit. Previous panel = the fitted scores; "
        "new panel = the held-out scores; both cohorts = all 22 mice on the previous scale.",
        f"[Held-out test, registered] new Active median {Jn('heldout_active_median')} vs Passive group "
        f"{Jn('heldout_passive_median')}; exact Mann-Whitney one-sided U {Jn('heldout_test', 'U', fm='i')}, p "
        f"{Jn('heldout_test', 'p_one_sided', fm='p')} (= the floor for 4 v 4), AUC {Jn('heldout_test', 'AUC', fm='f2')}. "
        f"Refitted on the 8 new mice alone: {Jn('refit_active_median')} vs {Jn('refit_passive_median')}, AUC "
        f"{Jn('refit_test', 'AUC', fm='f2')}, p {Jn('refit_test', 'p_one_sided', fm='p')} -> the frozen previous model "
        f"separates the new mice better than a refit on them.",
        f"[Previous fit] Active median {Jn('prev_scores_active_median')} vs Passive group {Jn('prev_scores_passive_median')} "
        f"(in-sample).",
        f"[Frozen group decoder, N13] trained on the previous cohort and applied to the new mice: accuracy "
        f"{N13('accuracy', 'f2')} (no pupil features), mean P(Active) one-sided p {N13('meanPActive_p_one_sided', 'p')}, "
        f"AUC {N13('meanPActive_AUC', 'f2')}; without the yoked-day features {N13('acc_without_During', 'f2')}. k-means "
        f"(FX03): the previous high-motivation cluster holds {fx('new_active_in_high_motivation')} of 4 new Active and "
        f"{fx('new_passive_in_high_motivation')} of 4 new Passive-group mice.",
        "[Caution] the features are the intake phenotype (PR, licks, drops), so this out-of-sample separation restates the "
        "intake difference (★11 below) and reads as choice history + dose, not as independent evidence (slide 43).",
        s11e,
        mk_en,
        "[Sources] PYD/heldout/N12_previous_fit_scores.csv, N12_heldout_addiction_scores.csv, "
        "heldout_results_n12_n13_prevlomo_newlomo_fx03.json, N13_heldout_decoders.csv.",
    ]
    notes_kr = [
        "[이 슬라이드] N12 고정 적용 (PYD/heldout, HELDOUT_DECISIONS_20261202): EFA addiction score (날 단위 PR / lick / drop "
        "특징의 요인 2개, 합성 점수는 이전 fit 에서 0-100) 를 이전 14마리로 맞춘 뒤, fit 에 쓰지 않은 새 8마리에 그대로 적용. 이전 칸 "
        "= 맞춘 점수; 새 칸 = held-out 점수; 두 코호트 = 22마리 모두 이전 척도로.",
        f"[held-out 검정, 등록] 새 Active 중앙값 {Jn('heldout_active_median')} vs Passive 그룹 {Jn('heldout_passive_median')}; "
        f"정확 Mann-Whitney 단측 U {Jn('heldout_test', 'U', fm='i')}, p {Jn('heldout_test', 'p_one_sided', fm='p')} (4 대 4 의 "
        f"바닥), AUC {Jn('heldout_test', 'AUC', fm='f2')}. 새 8마리만으로 다시 맞추면: {Jn('refit_active_median')} vs "
        f"{Jn('refit_passive_median')}, AUC {Jn('refit_test', 'AUC', fm='f2')}, p {Jn('refit_test', 'p_one_sided', fm='p')} -> "
        f"고정한 이전 모델이 새 쥐를 다시 맞춘 모델보다 잘 가름.",
        f"[이전 fit] Active 중앙값 {Jn('prev_scores_active_median')} vs Passive 그룹 {Jn('prev_scores_passive_median')} "
        f"(in-sample).",
        f"[고정 그룹 decoder, N13] 이전 코호트로 학습해 새 쥐에 적용: 정확도 {N13('accuracy', 'f2')} (동공 특징 없음), 평균 "
        f"P(Active) 단측 p {N13('meanPActive_p_one_sided', 'p')}, AUC {N13('meanPActive_AUC', 'f2')}; yoked 날 특징을 빼면 "
        f"{N13('acc_without_During', 'f2')}. k-means (FX03): 이전 high-motivation 군집에 새 Active 4마리 중 "
        f"{fx('new_active_in_high_motivation')}마리, 새 Passive 그룹 4마리 중 {fx('new_passive_in_high_motivation')}마리.",
        "[주의] 특징이 섭취 표현형 (PR, lick, drop) 이라 이 out-of-sample 분리는 섭취 차이 (아래 ★11) 를 다시 말하는 것이고, "
        "선택 이력 + 양으로 읽음; 독립 증거가 아님 (43번 슬라이드).",
        s11k,
        mk_kr,
        "[출처] PYD/heldout/N12_previous_fit_scores.csv, N12_heldout_addiction_scores.csv, "
        "heldout_results_n12_n13_prevlomo_newlomo_fx03.json, N13_heldout_decoders.csv.",
    ]
    Kj = lambda path: f"{P_N12J}|{'/'.join(path)}|x1"  # noqa: E731
    cl = [claim("held out: exact Mann-Whitney one-sided p < 0.05, AUC 1",
                f"N[{Kj(['N12', 'heldout_test', 'p_one_sided'])!r}] < 0.05 and N[{Kj(['N12', 'heldout_test', 'AUC'])!r}] == 1"),
          claim("frozen model separates better than the refit", f"N[{Kj(['N12', 'refit_test', 'AUC'])!r}] < "
                f"N[{Kj(['N12', 'heldout_test', 'AUC'])!r}]")]
    slide("B9h", "previous-cohort addiction score model applied to the new mice (N12 frozen transfer, audit H11)", f,
          "Held out: the addiction score fitted on the previous cohort separated the 4 new Active mice\n"
          "from the 4 new Passive-group mice",
          "It rests on the intake phenotype, so it reads as choice history + dose; the frozen group decoder also "
          "separated them.",
          "held-out: 이전 코호트로 맞춘 addiction score 가 새 Active 4마리를\n새 Passive 그룹 4마리와 갈랐다",
          "섭취 표현형에 기대므로 선택 이력 + 양으로 읽는다; 고정한 그룹 decoder 도 새 쥐를 갈랐다.",
          notes_en, notes_kr, cl, [P_N12P, P_N12H, P_N12J, P_N13D, P_AM])


# ----------------------------------------------------------------------------------------------- B11a assay vs morphine
def b11a():
    """B11a (ASSAY_MORPHINE): TI latency vs the morphine drops per session on the yoked days 6-10, one point per mouse
    (the rule's markers and yoke-pair lines; a correlation, so x = drops instead of the rule's day columns, and the
    thick line = each group's slope inside the cohort through its mean); marks = the registered BH q of each group's r
    (exact permutation p inside each cohort, BH over the 4 assays of the family); Equal Access in the notes"""
    sid = "B11a"
    C = csv(P_AMC)
    C = C[(C.phase == "YK") & (C.assay == "TI") & (C.in_cell.astype(str).str.lower() == "true")].set_index("mouse_key")
    assert C.index.is_unique and len(C) == 22
    x, y = C.x.astype(float), C.y.astype(float)
    RA = csv(P_AMR)

    def rrow(g, coh):
        r = RA[(RA.phase == "YK") & (RA.assay == "TI") & (RA.group == g) & (RA.cohort_set == coh)]
        assert len(r) == 1, (g, coh)
        return r.iloc[0]

    def centred(g, coh):
        ks = [k for k in S.MICE if k in x.index and S.GROUP[k] == g and (coh == "both" or S.COHORT[k] == coh)]
        xx, yy = np.array([x[k] for k in ks]), np.array([y[k] for k in ks])
        cc = np.array([S.COHORT[k] for k in ks])
        for c in set(cc):
            xx[cc == c] -= xx[cc == c].mean()
            yy[cc == c] -= yy[cc == c].mean()
        return ks, xx, yy

    for g in ("Active", "Passive"):
        for coh in ("prev", "new", "both"):
            ks, xx, yy = centred(g, coh)
            assert abs(float(np.corrcoef(xx, yy)[0, 1]) - float(rrow(g, coh).r)) < 1e-9, (g, coh)
            assert len(ks) == int(rrow(g, coh).n)
    xlo, xhi = float(x.min()), float(x.max())
    fig, axs = G.figure("TI latency (s), yoked\ndays 6-10 mean", ylim=(-5.6, 10.4), ybounds=(0, 8), yticks=range(0, 9, 2),
                        xlabel="morphine drops per session, yoked days 6-10\n(Active earned, Passive group delivered)")
    legend_scatter(fig)
    subs = []
    for ax, pn in zip(axs, G.PANELS):
        ks = [k for k in G.panel_mice(pn) if k in x.index]
        ax.set_xlim(xlo - 2.5, xhi + 5.5)
        ax.spines["bottom"].set_bounds(np.floor(xlo / 5) * 5, np.ceil(xhi / 5) * 5)
        ax.set_xticks(range(int(np.floor(xlo / 5) * 5), int(np.ceil(xhi / 5) * 5) + 1, 5))
        ax.tick_params(axis="x", labelsize=G.FS["tick"], colors=G.INK2)
        nf = 0
        for fam_ in S.FAM_ORDER:
            fm = S.FAM[S.FAM.pair == fam_]
            a = [k for k in fm[fm.group == "Active"].mouse_key if k in ks]
            ps = [k for k in fm[fm.group == "Passive"].mouse_key if k in ks]
            if a and ps:
                nf += 1
                for p_ in ps:
                    ax.plot([x[a[0]], x[p_]], [y[a[0]], y[p_]], color=G.FAM_C, lw=G.LW_FAM, zorder=2.4, gid="data:family")
        for k in ks:
            g, new = S.GROUP[k], S.COHORT[k] == "new"
            ax.plot(x[k], y[k], ls="", marker=G.MK[g], ms=G.MS, mfc="white" if new else G.C[g], mec=G.C[g],
                    mew=G.MEW_NEW if new else G.MEW_PREV, zorder=4.6 if new else 4.4, gid=f"data:mouse:{k}")
        for g in ("Active", "Passive"):
            kg, xx, yy = centred(g, pn)
            b = float(np.polyfit(xx, yy, 1)[0])
            assert abs(b - float(rrow(g, pn).slope_y_per_drop)) < 1e-9, (g, pn, b)
            xm, ym = float(np.mean([x[k] for k in kg])), float(np.mean([y[k] for k in kg]))
            xa, xb = min(x[k] for k in kg) - 1.5, max(x[k] for k in kg) + 1.5   # the slope line, 1.5 drops past the mice
            ax.plot([xa, xb], [ym + b * (xa - xm), ym + b * (xb - xm)], color=G.C[g], lw=G.LW_MEAN, alpha=0.9, zorder=3.4,
                    solid_capstyle="round", gid=f"data:fit:{g}")
            rw = rrow(g, pn)
            q = float(rw.bh_q)
            add_mark(sid, pn, f"r_{g}", f"TI vs drops, {'Active' if g == 'Active' else 'Passive group'}", "corr",
                     "Pearson r, exact permutation inside each cohort, BH q", q, {"kind": "rp"}, group=g, p_raw=q,
                     reg={"csv": P_AMR, "where": {"phase": "YK", "assay": "TI", "group": g, "cohort_set": pn},
                          "col": "bh_q"}, n=int(rw.n), what="r, morphine drops vs TI")
            yend = ym + b * (xb - xm)
            mark_at(ax, xb + 0.9, yend + (0.25 if g == "Active" else -1.05), q, color=G.C[g],
                    what=f"{g} r")
        subs.append(f"{len(ks)} mice, {nf} yoke pairs")
    custom_titles(axs, subs)
    rp = rrow("Passive", "both")
    assert float(rp.bh_q) < 0.05 and float(rrow("Active", "both").bh_q) >= 0.05 and float(rrow("Active", "both").r) > 0
    kg, _, _ = centred("Passive", "both")
    xm = float(np.mean([x[k] for k in kg]))
    ym = float(np.mean([y[k] for k in kg]))
    xt = max(x[k] for k in kg) + 1.0                     # on the drawn slope line, past the last mouse
    tipy = ym + float(rp.slope_y_per_drop) * (xt - xm) - 0.3
    lab_arrows(axs[2], "secondary test - Passive group:\nmore delivered drops, longer TI\n(between yoke pairs)", ((xlo + xhi) / 2 + 1.5, -2.8),
               [(xt, tipy)], starts=[(xt, -2.8)])
    key_fit(fig, G.sig_key(fig, "colour: each group's r (Pearson, inside each cohort), exact permutation, BH q over "
                                "the 4 assays"))
    G.check(fig, sid)
    G.check_sig(fig, sid)
    f = save(fig, "B11a_assay_morphine.png")
    RR = lambda ph, a, g, coh, c, fm: R.c(P_AMR, {"phase": ph, "assay": a, "group": g, "cohort_set": coh}, c, fm)  # noqa: E731

    def rline(ph, a, g, coh, kr=False):
        n = RR(ph, a, g, coh, "n", "i")
        mice = f"{n}마리" if kr else f"{n} mice"
        return (f"r {RR(ph, a, g, coh, 'r', 'e')} (95 % CI {RR(ph, a, g, coh, 'ci_lo', 'f2')} "
                f"{'~' if kr else 'to'} {RR(ph, a, g, coh, 'ci_hi', 'f2')}), {mice}, permutation p "
                f"{RR(ph, a, g, coh, 'p_perm', 'p')}, BH q {RR(ph, a, g, coh, 'bh_q', 'p')}")

    def ea(kr=False):
        parts = []
        for a in ("TI", "HOT", "TST"):
            parts.append(f"{a}: Active {rline('EA', a, 'Active', 'both', kr)}; "
                         f"{'Passive 그룹 (own PR)' if kr else 'Passive group (own PR)'} {rline('EA', a, 'Passive', 'both', kr)}")
        parts.append(f"Straub {'18일 (새 코호트만)' if kr else 'day 18 (new cohort only)'}: Active "
                     f"{rline('EA', 'Straub', 'Active', 'new', kr)}; {'Passive 그룹 (own PR)' if kr else 'Passive group (own PR)'} "
                     f"{rline('EA', 'Straub', 'Passive', 'new', kr)}")
        return ". ".join(parts)

    AA = lambda i, c, fm: R.c(P_AMA, {"check": csv(P_AMA).check.iloc[i]}, c, fm)  # noqa: E731
    # fix 1 (12-11): the slope comparison of the message and the [Reading] line (registered)
    slP, slA = RR("YK", "TI", "Passive", "both", "slope_y_per_drop", "f2"), RR("YK", "TI", "Active", "both", "slope_y_per_drop", "f2")
    bb = R.c(P_DA, {"test_id": "P1"}, "estimate", "f2")
    bci = (R.c(P_DA, {"test_id": "P1"}, "ci_low", "f2"), R.c(P_DA, {"test_id": "P1"}, "ci_high", "f2"))
    imp = {c: R.c(P_DAE, {"phase": "Equal Access (11-13)", "slope": "b (days 6-10, both cohorts)", "cohorts": "both"}, c, "f2")
           for c in ("implied_slope", "implied_ci_low", "implied_ci_high")}
    nox = R.c(P_AMS, {"sensitivity": "(b) Yoked x = session drops only (aborted-replay drops left out)", "phase": "YK",
                      "assay": "TI", "group": "Passive", "cohort_set": "both"}, "r", "e")
    m01 = m01_counts()
    M4 = lambda pr, c, fm: R.c(P_M04, {"pairing": pr}, c, fm)  # noqa: E731
    s11e, s11k = star11()
    mk_en, mk_kr = marks_note(sid, "Each mark = the registered BH q of that group's r in results_all.csv (the package's "
                                   "exact permutation p, BH over TI, HOT, TST, Straub of the yoked-day test set).",
                              "표시마다 = results_all.csv 의 그 그룹 r 의 등록 BH q (패키지의 정확 순열 p, yoked 날 묶음의 TI, "
                              "HOT, TST, Straub 에 BH).")
    notes_en = [
        "[This slide] ASSAY_MORPHINE (EXPLORATORY; RULES.md sealed before the results, RULES_ADDENDUM_01.md sealed before "
        "its check): Pearson r between the morphine drops per session and an assay, mouse = unit, inside each group; both "
        "cohorts = r of x and y centred inside each cohort; exact permutation p (all orders inside each cohort); BH over "
        "the assays of one test set. Figure = the SECONDARY test (the yoked days 6-10; the primary test = Equal Access, "
        "below, not drawn): x = drops per session (Active earned, Passive group delivered by replay; matched in the "
        "analysed sessions), y = TI latency (s, mean of days 6-10; longer = analgesic effect). Thick lines = each group's "
        "slope inside the cohort through the group mean; grey lines = yoke pairs. The figure is a scatter (x = drops), not "
        "the rule's day columns, because the question is a correlation.",
        f"[Replay exceptions (audit M01)] x includes the drops of stopped replays (the DOSE_AGENCY definition), so 4 "
        f"previous Passive-group mice have more x than their partner ({m01_en(m01)} drops over days 6-10); without these "
        f"extra drops the Passive-group r is {nox} (sensitivity.csv (b)).",
        f"[Yoked TI] Passive group: {rline('YK', 'TI', 'Passive', 'both')} (previous r "
        f"{RR('YK', 'TI', 'Passive', 'prev', 'r', 'e')}, new r {RR('YK', 'TI', 'Passive', 'new', 'r', 'e')}). Active: "
        f"{rline('YK', 'TI', 'Active', 'both')} -> in this direction too, no detectable relationship after BH.",
        f"[Addendum check, descriptive] yoke-pair level (the Passive-group mice of a pair averaged): r {AA(0, 'r', 'e')}, "
        f"permutation p {AA(0, 'p_perm', 'p')}; leaving one yoke pair out: r {AA(1, 'r', 'e')} to {AA(2, 'r', 'e')}.",
        f"[Primary, Equal Access days 11-13; Straub day 18] {ea()} -> no detectable relationship for TI, HOT, TST or "
        f"Straub in either group.",
        f"[Reading with slide 46] Between yoke pairs on the yoked days, more drops went with a longer TI: the Passive-group "
        f"slope here is {slP} s per drop (Active {slA}). The slope that would explain the whole Equal Access TI gap is "
        f"{imp['implied_slope']} s per drop ({imp['implied_ci_low']}-{imp['implied_ci_high']}; DOSE_AGENCY "
        f"explained_fraction.csv), and the dose slope b of slide 46 is {bb} s per drop (95 % CI {bci[0]} to {bci[1]}), "
        f"estimated from the day differences inside yoke pairs (cohort x day centred, yoke-pair and mouse intercepts). "
        f"The between-pair slope mixes in cage, pair and tolerance differences, so it cannot fix the dose share either "
        f"(slide 46: undetermined).",
        f"[PK cohort, separate previous design] brain morphine on a yoked day (5 yoke pairs): Active {M4('published', 'mean_A', 'm')} "
        f"vs Passive group {M4('published', 'mean_P', 'm')} ng/g, paired t p {M4('published', 'p_paired_t', 'p')} (the "
        f"presented pairing: one Passive-group mouse per pair); with this deck's yoke-pair mean "
        f"{M4('yoke_pair_mean', 'mean_A', 'm')} vs {M4('yoke_pair_mean', 'mean_P', 'm')}, p "
        f"{M4('yoke_pair_mean', 'p_paired_t', 'p')} -> no detectable difference in yoked exposure (this does not show that the "
        f"exposures matched).",
        s11e + " (the Equal Access part of this slide).",
        mk_en,
        "[Sources] COMBINED/ASSAY_MORPHINE_20261210/tables/results_all.csv, per_mouse_cells.csv, addendum01_checks.csv; "
        "README_KR.md; PK: PrevCohort_Dec2025 run_009 figs/VTTA_PK1/PK_matched_data.csv -> tables_B/m04_pk_pairs.csv "
        "(figs_B.py m04_table; check_B.py re-computes).",
    ]
    notes_kr = [
        "[이 슬라이드] ASSAY_MORPHINE (탐색; RULES.md 는 결과 전 봉인, RULES_ADDENDUM_01.md 는 그 점검 계산 전 봉인): 세션당 모르핀 "
        "drop 과 assay 사이 Pearson r, 쥐 = 단위, 그룹 안; 두 코호트 = 코호트 안에서 x 와 y 를 중심화한 r; 정확 순열 p (코호트 안 "
        "모든 순서); 검정 묶음 안 assay 끼리 BH. 그림 = 2차 검정 (yoked 6-10일; 주 검정 = Equal Access, 아래, 그림에 없음): x = 세션당 "
        "drop (Active 는 얻은, Passive 그룹은 replay 로 받은; 분석한 세션에서 맞춰짐), y = TI (s, 6-10일 평균; 길수록 진통 효과). "
        "굵은 선 = 그룹마다 코호트 안 기울기를 그룹 평균에 지나게; 회색 선 = yoke pair. 질문이 상관이라 그림은 규칙의 날 칸이 아니라 "
        "산점도 (x = drop).",
        f"[replay 예외 (audit M01)] x 는 멈춘 replay 의 drop 도 셈 (DOSE_AGENCY 정의) -> 이전 Passive 그룹 4마리는 짝보다 x 가 큼 "
        f"({m01_kr(m01)} drop, 6-10일 합); 이 추가분을 빼면 Passive 그룹 r {nox} (sensitivity.csv (b)).",
        f"[Yoked TI] Passive 그룹: {rline('YK', 'TI', 'Passive', 'both', True)} (이전 r {RR('YK', 'TI', 'Passive', 'prev', 'r', 'e')}, "
        f"새 r {RR('YK', 'TI', 'Passive', 'new', 'r', 'e')}). Active: {rline('YK', 'TI', 'Active', 'both', True)} -> 이 방향이지만 "
        f"BH 뒤 관계 안 보임.",
        f"[addendum 점검, 기술] yoke pair 단위 (한 pair 의 Passive 그룹 쥐 평균): r {AA(0, 'r', 'e')}, 순열 p {AA(0, 'p_perm', 'p')}; "
        f"yoke pair 하나씩 빼기: r {AA(1, 'r', 'e')} ~ {AA(2, 'r', 'e')}.",
        f"[주 검정, Equal Access 11-13일; Straub 18일] {ea(True)} -> TI, HOT, TST, Straub 모두 어느 그룹에서도 관계 안 보임.",
        f"[46번 슬라이드와 함께 읽기] yoked 날 yoke pair 사이에서는 drop 이 많을수록 TI 가 길었음: 여기 Passive 그룹 기울기는 drop당 "
        f"{slP} s (Active {slA}). Equal Access TI 차이 전체를 설명하려면 필요한 기울기는 drop당 {imp['implied_slope']} s "
        f"({imp['implied_ci_low']}-{imp['implied_ci_high']}; DOSE_AGENCY explained_fraction.csv) 이고, 46번 슬라이드의 양 기울기 b 는 "
        f"drop당 {bb} s (95 % CI {bci[0]} ~ {bci[1]}) - yoke pair 안 날 차이로 추정 (코호트 x 날 중심화, yoke pair · 쥐 절편). "
        f"yoke pair 사이 기울기에는 cage · 짝 · 내성 차이가 섞여 있어 이것으로도 양의 몫을 정할 수 없음 (46번 슬라이드: 정할 수 없음).",
        f"[PK 코호트, 따로 한 이전 설계] yoked 날 뇌 모르핀 (yoke pair 5개): Active {M4('published', 'mean_A', 'm')} vs Passive 그룹 "
        f"{M4('published', 'mean_P', 'm')} ng/g, paired t p {M4('published', 'p_paired_t', 'p')} (발표한 짝: pair 마다 Passive 그룹 "
        f"쥐 하나); 이 덱의 yoke pair 평균으로는 {M4('yoke_pair_mean', 'mean_A', 'm')} vs {M4('yoke_pair_mean', 'mean_P', 'm')}, p "
        f"{M4('yoke_pair_mean', 'p_paired_t', 'p')} -> yoked 노출 차이 안 보임 (노출이 맞았다는 뜻은 아님).",
        s11k + " (이 슬라이드의 Equal Access 부분).",
        mk_kr,
        "[출처] COMBINED/ASSAY_MORPHINE_20261210/tables/results_all.csv, per_mouse_cells.csv, addendum01_checks.csv; README_KR.md; "
        "PK: PrevCohort_Dec2025 run_009 figs/VTTA_PK1/PK_matched_data.csv -> tables_B/m04_pk_pairs.csv (figs_B.py m04_table; "
        "check_B.py 가 다시 계산).",
    ]
    KR_ = lambda ph, a, g, coh, c: K(P_AMR, {"phase": ph, "assay": a, "group": g, "cohort_set": coh}, c)  # noqa: E731
    cl = [claim("yoked TI, Passive group, both cohorts: BH q < 0.05, r > 0",
                f"N['{KR_('YK', 'TI', 'Passive', 'both', 'bh_q')}'] < 0.05 and N['{KR_('YK', 'TI', 'Passive', 'both', 'r')}'] > 0"),
          claim("yoked TI, Active: r > 0, BH q >= 0.05", f"N['{KR_('YK', 'TI', 'Active', 'both', 'r')}'] > 0 and "
                f"N['{KR_('YK', 'TI', 'Active', 'both', 'bh_q')}'] >= 0.05"),
          claim("Equal Access TI / HOT / TST and Straub day 18: every BH q >= 0.05", " and ".join(
              [f"N['{KR_('EA', a, g, 'both', 'bh_q')}'] >= 0.05" for a in ("TI", "HOT", "TST") for g in ("Active", "Passive")]
              + [f"N['{KR_('EA', 'Straub', g, 'new', 'bh_q')}'] >= 0.05" for g in ("Active", "Passive")])),
          claim("PK: no detectable difference in both pairings", f"N['{K(P_M04, {'pairing': 'published'}, 'p_paired_t')}'] "
                f">= 0.05 and N['{K(P_M04, {'pairing': 'yoke_pair_mean'}, 'p_paired_t')}'] >= 0.05"),
          # fix 1 (12-11): the message - the between-pair slope is far steeper than b (> 10 x) and above the slope the
          # whole gap would need; the implied slope is above b
          claim("between-yoke-pair Passive slope > 10 x b and > the slope the Equal Access gap needs",
                f"N['{KR_('YK', 'TI', 'Passive', 'both', 'slope_y_per_drop')}'] > 10 * N['{K(P_DA, {'test_id': 'P1'}, 'estimate')}'] "
                f"and N['{KR_('YK', 'TI', 'Passive', 'both', 'slope_y_per_drop')}'] > N['" +
                K(P_DAE, {"phase": "Equal Access (11-13)", "slope": "b (days 6-10, both cohorts)", "cohorts": "both"},
                  "implied_slope") + "']")]
    slide("B11a", "TI vs morphine drops (ASSAY_MORPHINE; read with B11)", f,
          "Yoked days: more delivered drops, longer TI in the Passive group (between yoke pairs);\n"
          "Equal Access (primary): no detectable relationship",
          # fix 1 (12-11, must_fix): the figure's between-yoke-pair slope is far steeper than the previous slide's dose
          # slope b (inside yoke pairs): the two slopes differ because pair differences mix into this one (notes)
          f"This between-yoke-pair slope ({slP} s per drop) is far steeper than b ({bb}) of the previous slide: pair "
          f"differences mix in.",
          "yoked 날: Passive 그룹은 받은 모르핀 drop 이 많을수록 TI 가 길었다 (yoke pair 사이);\nEqual Access (주 검정): "
          "관계 안 보임",
          f"이 yoke pair 사이 기울기 (drop당 {slP} s)는 앞 슬라이드의 b ({bb})보다 훨씬 가파르다: yoke pair 사이 차이가 섞임.",
          notes_en, notes_kr, cl, [P_AMR, P_AMC, P_AMA, P_M04])


# =============================================================================================== main
DESIGN_TOKENS = {
    # numeric tokens in the slide text that are design facts (days, windows, settings, ids, dates), not results
    **{str(d): "day number / design count (days 1-18, 'k of n' totals are registered separately)" for d in range(0, 19)},
    "20": "20-min session / 20 sets", "21": "21 mice (from day 14)", "22": "22 mice", "23": "5-23 s window",
    "25": "Straub angle threshold (deg)", "30": "30-s pause / 30-s bins / angle threshold (deg)", "32": "32 decoder features",
    "40": "simulation CV 40 %", "50": "50 % recovery criterion / 50 simulated sets", "60": "lags 1-60 s shown",
    "100": "100 %", "000": "from '100,000 permutations' / '1,000 resamples'", "600": "2-600 s basis",
    "400": "400 mouse-bootstrap draws of the drug-filter bands (B6)", "480": "480-780 s = the last 5 min of the first 780 s",
    "300": "0-300 s = the first 5 min", "0.1": "pre-drop baseline -2 to -0.1 s", "06": "package name NC2-06",
    "727": "drops up to 727 s", "780": "first 780 s window", "900": "900 s history / first 900 s", "910": "first 910 s",
    "1210": "1210-s day-13 session", "2025": "cohort year", "2026": "cohort year / date", "08": "date 12-08",
    "0910": "mouse id", "0911": "mouse id", "6099": "mouse id", "6100": "mouse id", "9669": "mouse id", "9670": "mouse id",
    "95": "95 % CI / 95 % band", "1.5": "simulated true ratio 1.5 (setting)", "09": "date 12-09", "03": "date 12-03", "0.95": "'clear' threshold for a bootstrap share (plan)", "0.01": "b label = registered b rounded", "0.05": "alpha",
    # fix round 3 (12-10): NO global token for seal times ('57', '52', '53') or rule sections ('4.5'): check_B.py verifies
    # every 'YYYY-MM-DD HH:MM:SS' against the named file's .sha256 seal record and every 'sealed rule N.N' against the
    # headings of the sealed ANALYSIS_RULES.md, strips them, and only then checks the remaining numeric tokens
}


HIGHLIGHT = {
    # v3 rule (12-11): what the figure shows and where the amber marks point (the encoding is the same on every slide:
    # three panels previous | new | both cohorts, one point per mouse, red circle = Active, blue square = Passive group,
    # filled = previous, open = new, grey line = one yoke pair, thick bar + line = group mean)
    "B1": ("TI latency per mouse by phase; grey band = yoked days 6-10 (both groups drawn); amber bands + arrows = the Equal "
           "Access and Re-exposure gaps; marks = yoke-pair sign-flip per column.",
           "phase 별 쥐마다 TI 지연; 회색 띠 = yoked 6-10일 (두 그룹 모두 그림); 노란 띠 + 화살표 = Equal Access 와 Re-exposure 차이; "
           "표시 = 칸마다 yoke pair sign-flip."),
    "B1h": ("HOT % non-moving per mouse on the test days; grey band = day 10 (yoked, both groups drawn); amber band + "
            "arrow = day 18; marks = yoke-pair sign-flip per column.",
            "검사 날마다 쥐별 HOT % non-moving; 회색 띠 = 10일 (yoked, 두 그룹 모두 그림); 노란 띠 + 화살표 = 18일; 표시 = 칸마다 "
            "yoke pair sign-flip."),
    "B2": ("Straub tail per mouse; amber band = Yoked -> Withdrawal; coloured brackets = the loss inside each group "
           "(Wilcoxon); black brackets = Active vs Passive group; day 18 = new cohort only.",
           "쥐마다 Straub tail; 노란 띠 = Yoked -> Withdrawal; 색 괄호 = 그룹 안 감소 (Wilcoxon); 검은 괄호 = Active vs Passive 그룹; "
           "18일 = 새 코호트만."),
    "B3": ("Session pupil per mouse; coloured marks = each group vs its own Baseline (Wilcoxon); black brackets = Active vs "
           "Passive group; amber band = Withdrawal; arrows = above own Baseline (both cohorts) and the smaller Re-exposure "
           "rise (new).",
           "쥐마다 세션 동공; 색 표시 = 그룹마다 자기 Baseline 대비 (Wilcoxon); 검은 괄호 = Active vs Passive 그룹; 노란 띠 = "
           "Withdrawal; 화살표 = 자기 Baseline 위 (두 코호트) 와 더 작은 Re-exposure 증가 (새)."),
    "B3w": ("Pupil change from the first to the last 5 min of the session per mouse and phase; amber bands = Equal "
            "Access and Re-exposure; coloured marks = each group vs 0 (Wilcoxon; both cohorts BH q); arrow = Active at "
            "Re-exposure.",
            "phase 별 쥐마다 세션 처음 5분에서 마지막 5분으로의 동공 변화; 노란 띠 = Equal Access 와 Re-exposure; 색 표시 = 그룹마다 "
            "0 대비 (Wilcoxon; 두 코호트 BH q); 화살표 = Re-exposure 의 Active."),
    "B4": ("The label boxes lead with the GLM that has lick regressors (E7 previous, NEW5 new: no detectable difference); "
           "the points = PU06 per mouse (both cohorts) with yoke-pair marks; amber bands = Equal Access and Re-exposure.",
           "라벨 상자가 lick 회귀 변수를 넣은 GLM 결과를 먼저 말함 (E7 이전, NEW5 새: 차이 안 보임); 점 = 쥐마다 PU06 (두 코호트) 과 "
           "yoke pair 표시; 노란 띠 = Equal Access 와 Re-exposure."),
    "B5": ("Drop-locked pupil trace per mouse on the yoked days (earned vs delivered); amber band = 0-5 s; window "
           "brackets = the registered tests (Q1, Q2 Holm; 0-5 s); label = lick GLM first.",
           "yoked 날 drop 에 맞춘 쥐마다 동공 trace (얻은 vs 받은); 노란 띠 = 0-5 s; 창 괄호 = 등록된 검정 (Q1, Q2 Holm; 0-5 s); "
           "라벨 = lick GLM 먼저."),
    "B5o": ("Drop-locked pupil trace per mouse in Equal Access; amber band = 0-5 s; window brackets = Active vs Passive "
            "group (yoke-pair sign-flip); label = lick GLM first.",
            "Equal Access 의 drop 에 맞춘 쥐마다 동공 trace; 노란 띠 = 0-5 s; 창 괄호 = Active vs Passive 그룹 (yoke pair "
            "sign-flip); 라벨 = lick GLM 먼저."),
    "B6": ("Drug-filter curves: previous alone | new alone | both cohorts in one fit; amber band = first 1-8 s; arrows = the "
           "Passive-group peak; marks = 95 % band excludes 0 or not; previous panel, right: the 4-mouse sets.",
           "drug filter 곡선: 이전만 | 새만 | 두 코호트 한 fit; 노란 띠 = 처음 1-8 s; 화살표 = Passive 그룹 봉우리; 표시 = 95 % 띠가 "
           "0 을 빼는지; 이전 칸 오른쪽: 4마리 조합."),
    "B6g": ("Held-out AUC of reward rate per mouse, natural-reward vs morphine days; amber band = morphine days; "
            "coloured brackets = the change inside each group (Wilcoxon); arrows = lower on morphine days.",
            "쥐마다 reward rate 의 held-out AUC, natural reward 날 vs 모르핀 날; 노란 띠 = 모르핀 날; 색 괄호 = 그룹 안 변화 "
            "(Wilcoxon); 화살표 = 모르핀 날에 낮아짐."),
    "B7": ("One point per mouse = its change at each transition; amber band = the switch off morphine (day 13 -> 14-16); "
           "black brackets = Active vs Passive group change; coloured marks = each group's change vs 0; arrow = the "
           "Passive-group fall.",
           "쥐마다 점 하나 = 전환마다의 변화; 노란 띠 = 모르핀이 끊긴 전환 (13일 -> 14-16일); 검은 괄호 = Active vs Passive 그룹 "
           "변화; 색 표시 = 그룹마다 변화 vs 0; 화살표 = Passive 그룹의 감소."),
    "B8": ("Switch days 13 | 14 | 16 | 17; coloured brackets = off 13 -> 14 and back on 16 -> 17 inside each group; black "
           "brackets = Active vs Passive group; amber band + arrow = day 17.",
           "전환 날 13 | 14 | 16 | 17; 색 괄호 = 그룹 안 13 -> 14 꺼짐, 16 -> 17 다시 켜짐; 검은 괄호 = Active vs Passive 그룹; "
           "노란 띠 + 화살표 = 17일."),
    "B9": ("Day 5 and days 11-18; amber bands = days 11-13 and 17-18; marks = Active vs Passive group (BH over the 9 days); "
           "the label adds the addiction score.",
           "5일과 11-18일; 노란 띠 = 11-13일, 17-18일; 표시 = Active vs Passive 그룹 (9개 날에 BH); 라벨에 addiction score."),
    "B9h": ("Addiction score per mouse on the previous-cohort scale: previous = fitted, new = held out; marks = "
            "yoke-pair sign-flip (new: the registered one-sided Mann-Whitney); arrows = the held-out separation.",
            "이전 코호트 척도의 쥐마다 addiction score: 이전 = 맞춤, 새 = held out; 표시 = yoke pair sign-flip (새: 등록된 단측 "
            "Mann-Whitney); 화살표 = held-out 분리."),
    "B10": ("Active mice only: held-out negLL gain of each model over 'no learning'; marks = Wilcoxon vs 0 with BH over the "
            "7 models; amber band + arrow = the instant switch; label = model recovery of meta-RPE.",
            "Active 쥐만: 모델마다 'no learning' 대비 held-out negLL 이득; 표시 = 0 대비 Wilcoxon, 모델 7개에 BH; 노란 띠 + "
            "화살표 = instant switch; 라벨 = meta-RPE 의 model recovery."),
    "B11": ("TI per mouse in Equal Access and Re-exposure with the Active level the dose alone predicts (dashed = b, "
            "dotted = b_EA); marks = the gap left after b (pre-registered P4 / P5).",
            "Equal Access 와 Re-exposure 의 쥐마다 TI 와 양만으로 예측한 Active 수준 (점선 = b, 짧은 점선 = b_EA); 표시 = b 뒤에 "
            "남는 차이 (사전 등록 P4 / P5)."),
    "B11a": ("TI vs morphine drops per mouse on the yoked days; grey lines = yoke pairs; thick lines = each group's "
             "slope inside the cohort; marks = BH q of each group's r; arrow = the Passive group.",
             "yoked 날 쥐마다 TI vs 모르핀 drop; 회색 선 = yoke pair; 굵은 선 = 그룹마다 코호트 안 기울기; 표시 = 그룹마다 r 의 "
             "BH q; 화살표 = Passive 그룹."),
    "B12": ("One point per cohort x group stratum (rank correlation inside the group); both cohorts: the 4 strata + the "
            "per-group weighted mean; marks = the registered pooled test; label + arrow = S, cohorts opposite.",
            "코호트 x 그룹 층마다 점 하나 (그룹 안 순위 상관); 두 코호트: 층 4개 + 그룹별 가중 평균; 표시 = 등록된 합친 검정; 라벨 + "
            "화살표 = S, 두 코호트가 엇갈림."),
    "B13": ("Left: day-13 measures scaled within the 8 mice, one point per mouse, yoke-pair lines, group means; amber band = "
            "no overlap; marks = exact Mann-Whitney per measure; right: detection chance of the sealed ORBm test "
            "(simulation).",
            "왼쪽: 8마리 안에서 맞춘 13일 측정, 쥐마다 점 하나, yoke pair 선, 그룹 평균; 노란 띠 = 겹침 없음; 표시 = 측정마다 정확 "
            "Mann-Whitney; 오른쪽: 봉인된 ORBm 검정의 검출 확률 (모의실험)."),
}


def main():
    m04_table()                         # deck v3 Part B (12-11): the M04 PK table read by B11a's notes
    for fn in (b1, b1h, b2, b3, b3w, b4, b5, b5o, b6, b6g, b7, b8, b9, b9h, b10, b11, b11a, b12, b13):
        fn()
    for sl in SLIDES:  # Part A field names (message / highlight / figure_path / notes as one text) kept beside the old ones
        sl["title_kr"], sl["takehome_kr"] = kr_attach(sl["title_kr"]), kr_attach(sl["takehome_kr"])   # fix round 2, S16
        sl["message_en"], sl["message_kr"] = sl["takehome_en"], sl["takehome_kr"]
        sl["highlight_en"], sl["highlight_kr"] = HIGHLIGHT[sl["slide"]]
        sl["figure_path"] = str(OUT / sl["figure"])
        sl["figure_labels"] = []
        sl["notes_en_list"], sl["notes_kr_list"] = sl["notes_en"], sl["notes_kr"]
        sl["notes_en"], sl["notes_kr"] = "\n".join(sl["notes_en"]), "\n".join(sl["notes_kr"])
    spec = {
        "part": "B",
        "made_by": "code/figs_B.py",
        "verify": "check_B.py",
        "rules": "COMBINED/PI_ONE_COHORT_20261209/ANALYSIS_RULES.md (sealed 2026-12-09 08:59); package rules per slide in notes",
        "rounding": "code/fmt_A.py (ONE rule, shared with Part A): half-up; p 2 significant digits (e-notation below 0.001); "
                    "effects 2 decimals; medians / means 3 significant digits",
        "format": "slide = big finding title + ONE message line (takehome) + ONE figure (figure area 12.3 x 5.3 in); no tables, "
                  "no bullets, no header / footer; all statistics in notes",
        "root": str(ROOT),
        "slides": SLIDES,
        "numbers": list(R.items.values()),
        "design_tokens": DESIGN_TOKENS,
    }
    (OUT / "spec_B.json").write_text(json.dumps(spec, ensure_ascii=False, indent=1), encoding="utf-8")
    # fix round 4 (12-10): the text drawn on each figure, with the PNG sha1 (the record belongs to this very file)
    (OUT / "tables_B" / "figure_text_B.json").write_text(json.dumps(
        {f"figs_B/{k}": dict(sha1=hashlib.sha1((FIGS / k).read_bytes()).hexdigest(), text=v) for k, v in FIGTEXT.items()},
        ensure_ascii=False, indent=1), encoding="utf-8")
    # v3 rule 10: every mark drawn (check_B.py re-computes each one) + the clearance log of every arrow / label / mark
    flush_marks()
    assert len({m["mark_id"] for m in MARKS}) == len(MARKS)
    assert {m["slide"] for m in MARKS} == {s["slide"] for s in SLIDES}, "a Part B figure without a mark"
    pd.DataFrame(AC.LOG).to_csv(OUT / "tables_B" / "arrow_clearance_B.csv", index=False, encoding="utf-8")
    if V41:
        pd.DataFrame(W41B).to_csv(OUT / "tables_B" / "within_v41_B.csv", index=False, encoding="utf-8")
        pd.DataFrame(W41BP).to_csv(OUT / "tables_B" / "within_v41_B_panels.csv", index=False, encoding="utf-8")
        pd.DataFrame(W41BM).to_csv(OUT / "tables_B" / "within_v41_B_mouse.csv", index=False, encoding="utf-8")
    print("spec_B.json:", len(SLIDES), "slides,", len(R.items), "numbers;", len(MARKS), "marks")


if __name__ == "__main__":
    main()
