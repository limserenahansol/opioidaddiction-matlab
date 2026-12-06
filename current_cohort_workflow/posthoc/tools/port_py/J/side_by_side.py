# PORT 2026-12-02 (agent J): NEW script. Side-by-side table of every new-method result, new cohort vs previous cohort.
r"""side_by_side.py - reads the saved outputs of both cohorts (never re-runs anything) and writes
PREV_new_methods\SIDE_BY_SIDE\side_by_side_new_vs_prev.csv (+ a short summary csv, a figure, README by README.md writer).

New cohort (8 mice, 4 Active + 4 Passive): analysis\exploratory\20261202 (agent H, E1-E7), analysis\posthoc\20261201\FXD
(agent G, FX01, D01-D05, D07). Previous cohort (14 mice, 6 + 8; 7 Passive from day 14): analysis\posthoc\20261201\
PREV_new_methods (agent J, same code). Columns: effect = A - P (group rows), rho (correlation rows) or the change / gain
(within-group rows); same_direction = sign(new effect) == sign(previous effect); p = the exact mouse-level p of each
table (new 4 vs 4 floor 0.029, previous 6 vs 8 floor 0.00067 / 6 vs 7 0.0012; within group n 4 floor 0.125, n 6 0.031,
n 8 0.0078).
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

P = Path(r"<PROJECT_ROOT>")
NEWE = P / "analysis" / "exploratory" / "20261202"
NEWF = P / "analysis" / "posthoc" / "20261201" / "FXD"
PREV = P / "analysis" / "posthoc" / "20261201" / "PREV_new_methods"
OUT = PREV / "SIDE_BY_SIDE"
OUT.mkdir(parents=True, exist_ok=True)
ROWS = []


def sgn(x):
    return np.nan if (x is None or not np.isfinite(x) or x == 0) else float(np.sign(x))


def num(x):
    try:
        x = float(x)
        return x if np.isfinite(x) else np.nan
    except (TypeError, ValueError):
        return np.nan


def add(id_, analysis, measure, condition, new=None, prev=None, kind="A-P", note=""):
    """new / prev: dict(A=, P=, effect=, n=, p=, detail=)."""
    new, prev = new or {}, prev or {}
    r = dict(id=id_, analysis=analysis, measure=measure, condition=condition, effect_kind=kind)
    for tag, d in (("new", new), ("prev", prev)):
        A, Pv = num(d.get("A")), num(d.get("P"))
        eff = num(d.get("effect")) if d.get("effect") is not None else (A - Pv if np.isfinite(A) and np.isfinite(Pv) else np.nan)
        r.update({f"{tag}_A": A, f"{tag}_P": Pv, f"{tag}_effect": eff, f"{tag}_n": d.get("n", ""),
                  f"{tag}_p": num(d.get("p")), f"{tag}_detail": d.get("detail", "")})
    sn, sp = sgn(r["new_effect"]), sgn(r["prev_effect"])
    directional = kind not in ("F", "share", "%", "-", "ratio")          # an F or a share has no direction to compare
    r["same_direction"] = "" if (np.isnan(sn) or np.isnan(sp) or not directional) else ("yes" if sn == sp else "NO")
    pn, pp = r["new_p"], r["prev_p"]
    r["p_lt_0.05"] = ("both" if (pn < 0.05 and pp < 0.05) else "new only" if pn < 0.05 else "previous only" if pp < 0.05
                      else ("neither" if (np.isfinite(pn) and np.isfinite(pp)) else ""))
    r["note"] = note
    ROWS.append(r)


def mwrow(df, measure, phase, mcol="measure", pcol="phase"):
    z = df[(df[mcol] == measure) & (df[pcol] == phase)]
    if not len(z):
        return {}
    z = z.iloc[0]
    return dict(A=z.median_A, P=z.median_P, n=f"{int(z.n_A) if np.isfinite(num(z.n_A)) else 0} v "
                f"{int(z.n_P) if np.isfinite(num(z.n_P)) else 0}", p=z.p_MW_exact)


PHASES = ["Baseline", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]
rn = json.loads((NEWE / "results.json").read_text(encoding="utf-8"))["results"]
rp = json.loads((PREV / "results_E1-E7.json").read_text(encoding="utf-8"))["results"]

# ================================================================== E1
add("E1", "PR = f(counted licks)", "+1 schedule rule holds (sessions)", "all PR sessions",
    dict(effect=rn["E1"]["rule_holds"] / rn["E1"]["n_sessions"], n=rn["E1"]["n_sessions"],
         detail=f"{rn['E1']['rule_holds']}/{rn['E1']['n_sessions']}"),
    dict(effect=rp["E1"]["rule_holds"] / rp["E1"]["n_sessions"], n=rp["E1"]["n_sessions"],
         detail=f"{rp['E1']['rule_holds']}/{rp['E1']['n_sessions']}"), kind="share")
add("E1", "PR = f(counted licks)", "RequirementLast = rewards + 1 (sessions)", "all PR sessions",
    dict(effect=rn["E1"]["RL_equals_rewards_plus_1"] / rn["E1"]["n_sessions"],
         detail=f"{rn['E1']['RL_equals_rewards_plus_1']}/{rn['E1']['n_sessions']} (9669m white d17: RL = rewards)"),
    dict(effect=rp["E1"]["RL_equals_rewards_plus_1"] / rp["E1"]["n_sessions"],
         detail=f"{rp['E1']['RL_equals_rewards_plus_1']}/{rp['E1']['n_sessions']}"), kind="share")
add("E1", "PR = f(counted licks)", "Spearman licks vs rewards", "all PR sessions",
    dict(effect=rn["E1"]["rho_licks_rewards"]), dict(effect=rp["E1"]["rho_licks_rewards"]), kind="rho")
s1n = pd.read_csv(NEWE / "E1_pr_licks" / "E1_summary_phase_group.csv")
s1p = pd.read_csv(PREV / "E1_pr_licks" / "E1_summary_phase_group.csv")
pairs = [("PR (RequirementLast; day 13 whole session)", "PR (RequirementLast; whole session)", "PR (RequirementLast)"),
         ("rewards earned (day 13 whole)", "rewards earned (whole session)", "rewards earned"),
         ("share of sessions still licking at the end", "share of sessions still licking at the end",
          "share of sessions still licking at the end (censored)"),
         ("quit time (min), sessions that quit", "quit time (min), sessions that quit", "quit time (min)")]
for mn, mp_, lab in pairs:
    for ph in PHASES:
        a, b = mwrow(s1n, mn, ph), mwrow(s1p, mp_, ph)
        if a or b:
            add("E1", "phase x group (mouse means)", lab, ph, a, b,
                note="new: day 13 = whole 20 min; previous: hand-stopped 13-17 min" if lab.startswith("PR") else "")
e1n = pd.read_csv(NEWE / "E1_pr_licks" / "E1_pr_licks.csv")
mo = e1n[e1n.reward_type == "morphine"]
for g in ("Active", "Passive"):
    zn = mo[mo.group == g]
    vp = rp["E1"]["N03_quit_share_morphine_days_whole"].get(g, {})
    add("E1", "N03 check: quit before the end (30-s pause rule)", "share of morphine-day PR sessions that end in a quit", g,
        dict(effect=100 * zn.quit.mean(), n=len(zn), detail=f"{int(zn.quit.sum())}/{len(zn)}"),
        dict(effect=vp.get("pct"), n=vp.get("n"), detail=f"{vp.get('quit')}/{vp.get('n')}"), kind="%",
        note="Nov deck N03 (previous cohort, quit definition CHECK): Active ~3 %, Passive ~58 %")

# ================================================================== E2
for key, lab in (("within_mouse_phase_rho_time_rewards", "start time vs rewards (own PR)"),
                 ("within_mouse_phase_rho_time_PR", "start time vs PR"),
                 ("within_mouse_phase_rho_time_pupil", "start time vs pupil")):
    pk = {"within_mouse_phase_rho_time_rewards": "p_rewards", "within_mouse_phase_rho_time_PR": "p_PR",
          "within_mouse_phase_rho_time_pupil": "p_pupil"}[key]
    add("E2", "time of day (within mouse x phase)", lab, "all phases", dict(effect=rn["E2"][key], p=rn["E2"][pk]),
        dict(effect=rp["E2"][key], p=rp["E2"][pk]), kind="rho")
_e2n = pd.read_csv(NEWE / "E2_time_of_day" / "E2_within_mouse_phase_rho.csv").to_dict("records")   # unrounded
_e2p = pd.read_csv(PREV / "E2_time_of_day" / "E2_within_mouse_phase_rho.csv").to_dict("records")
for rn_, rp_ in zip(_e2n, _e2p):
    assert rn_["phase"] == rp_["phase"]
    add("E2", "time of day (within mouse x phase)", "start time vs rewards (own PR)", rn_["phase"],
        dict(effect=rn_["rho_time_rewards"], p=rn_["p_rewards"], n=rn_["n_rewards"]),
        dict(effect=rp_["rho_time_rewards"], p=rp_["p_rewards"], n=rp_["n_rewards"]), kind="rho")
    add("E2", "time of day (within mouse x phase)", "start time vs pupil", rn_["phase"],
        dict(effect=rn_["rho_time_pupil"], p=rn_["p_pupil"], n=rn_["n_pupil"]),
        dict(effect=rp_["rho_time_pupil"], p=rp_["p_pupil"], n=rp_["n_pupil"]), kind="rho")
pn = {r["phase"]: r for r in rn["E2"]["pair_passive_minus_active_min"]}
pp_ = {r["phase"]: r for r in rp["E2"]["pair_passive_minus_active_min"]}
for ph in PHASES:
    add("E2", "run order within a yoke pair / family", "Passive-group start minus Active start (min, median)", ph,
        dict(effect=pn.get(ph, {}).get("median"), n=pn.get(ph, {}).get("size")),
        dict(effect=pp_.get(ph, {}).get("median"), n=pp_.get(ph, {}).get("size"),
             detail=rp["E2"]["pair_passive_after_active"].get(ph, "")), kind="min")
cn = pd.read_csv(NEWE / "E2_time_of_day" / "E2_cage_sex_timeblock_by_phase.csv")
cp = pd.read_csv(PREV / "E2_time_of_day" / "E2_cage_sex_timeblock_by_phase.csv")
for ph in PHASES:
    a = cn[cn.phase == ph]
    b = cp[cp.phase == ph]
    add("E2", "sex = cage = time block (descriptive)", "PR median F vs M (F - M)", ph,
        dict(A=a.PR_median_9670f.iloc[0], P=a.PR_median_9669m.iloc[0], p=a.p_MW_exact.iloc[0],
             n=f"{int(a.n_9670f.iloc[0])} v {int(a.n_9669m.iloc[0])}", detail="9670f (F) vs 9669m (M)") if len(a) else {},
        dict(A=b.PR_median_F.iloc[0], P=b.PR_median_M.iloc[0], p=b.p_MW_exact.iloc[0],
             n=f"{int(b.n_F.iloc[0])} v {int(b.n_M.iloc[0])}", detail="0911 + 6100 (F) vs 0910 + 6099 (M)") if len(b) else {},
        kind="F-M")

# ================================================================== E3
add("E3", "lick clusters (ILI < 0.5 s)", "rewards vs number of clusters (Spearman)", "all PR sessions",
    dict(effect=rn["E3"]["rho_clusters_rewards_all_pr"], p=rn["E3"]["p_clusters"], n=rn["E3"]["n_pr_sessions"]),
    dict(effect=rp["E3"]["rho_clusters_rewards_all_pr"], p=rp["E3"]["p_clusters"], n=rp["E3"]["n_pr_sessions"]), kind="rho")
add("E3", "lick clusters (ILI < 0.5 s)", "rewards vs cluster size (Spearman)", "all PR sessions",
    dict(effect=rn["E3"]["rho_cluster_size_rewards_all_pr"], p=rn["E3"]["p_size"]),
    dict(effect=rp["E3"]["rho_cluster_size_rewards_all_pr"], p=rp["E3"]["p_size"]), kind="rho")
_e3n = pd.read_csv(NEWE / "E3_lick_clusters" / "E3_rewards_vs_number_size_by_phase.csv").to_dict("records")  # unrounded
_e3p = pd.read_csv(PREV / "E3_lick_clusters" / "E3_rewards_vs_number_size_by_phase.csv").to_dict("records")
for k, (rn_, rp_) in enumerate(zip(_e3n, _e3p)):
    assert rn_["phase"] == rp_["phase"]
    add("E3", "lick clusters, within mouse", "rewards vs number (within-mouse rho)", rn_["phase"],
        dict(effect=rn_["rho_within_mouse_number"], p=rn_["p_within_number"]),
        dict(effect=rp_["rho_within_mouse_number"], p=rp_["p_within_number"]), kind="rho")
    add("E3", "lick clusters, within mouse", "rewards vs size (within-mouse rho)", rn_["phase"],
        dict(effect=rn_["rho_within_mouse_size"], p=rn_["p_within_size"]),
        dict(effect=rp_["rho_within_mouse_size"], p=rp_["p_within_size"]), kind="rho")
mvn = pd.read_csv(NEWE / "E3_lick_clusters" / "E3_morphine_vs_natural_summary.csv")
mvp = pd.read_csv(PREV / "E3_lick_clusters" / "E3_morphine_vs_natural_summary.csv")
mvf = pd.read_csv(PREV / "E3_lick_clusters" / "LD-FS_sensitivity" / "E3_lick_clusters" / "E3_morphine_vs_natural_summary.csv")
for ref in ("all natural-reward PR days (3-5 + 14-16)", "Baseline PR days 3-5"):
    for g in ("Active", "Passive"):
        a = mvn[(mvn.reference == ref) & (mvn.group == g)]
        b = mvp[(mvp.reference == ref) & (mvp.group == g)]
        f = mvf[(mvf.reference == ref) & (mvf.group == g)]
        for col, pcol, upcol, lab in (("median_dlog_clusters", "p_clusters", "n_clusters_up", "number of clusters"),
                                      ("median_dlog_size", "p_size", "n_size_up", "licks per cluster")):
            if len(a) and len(b):
                add("E3", f"morphine vs natural reward ({ref})", f"log change: {lab}", g,
                    dict(effect=a[col].iloc[0], p=a[pcol].iloc[0], n=int(a.n.iloc[0]),
                         detail=f"{int(a[upcol].iloc[0])}/{int(a.n.iloc[0])} up"),
                    dict(effect=b[col].iloc[0], p=b[pcol].iloc[0], n=int(b.n.iloc[0]),
                         detail=f"{int(b[upcol].iloc[0])}/{int(b.n.iloc[0])} up; LD-FS {f[col].iloc[0]:+.2f} "
                                f"({int(f[upcol].iloc[0])}/{int(f.n.iloc[0])} up, p {f[pcol].iloc[0]:.3f})" if len(f) else ""),
                    kind="change")
dn = pd.read_csv(NEWE / "E3_lick_clusters" / "E3_phase_decomposition_summary.csv")
dp = pd.read_csv(PREV / "E3_lick_clusters" / "E3_phase_decomposition_summary.csv")
for step in dn.step.unique():
    for g in ("Active", "Passive"):
        a = dn[(dn.step == step) & (dn.group == g)]
        b = dp[(dp.step == step) & (dp.group == g)]
        if len(a) and len(b):
            for col in ("dlog_licks", "dlog_clusters", "dlog_size"):
                add("E3", "phase decomposition (group median)", f"{step}: {col}", g, dict(effect=a[col].iloc[0]),
                    dict(effect=b[col].iloc[0]), kind="change")

# ================================================================== E4
add("E4", "hot plate reflexive vs affective", "first-response LATENCIES (the core of E4)", "days 5/10/13/16/18",
    dict(detail="computed (40 hand scores, first 30 s)"),
    dict(detail="NOT AVAILABLE: per-frame hand scores (.mat) are not on this PC"), kind="-",
    note="latency vs TI rows exist only for the new cohort (E4_per_day_summary.csv there)")
h4n = pd.read_csv(NEWE / "E4_hp_latency" / "E4_hp_latency_days5-10-13-16-18.csv")
h4p = pd.read_csv(PREV / "E4_hp_latency" / "E4_hp_partial_days5-10-13-16-18.csv")
from scipy.stats import spearmanr  # noqa: E402
import sys  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent / "fx"))
import fxd_common as FC  # noqa: E402


def sp(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 4:
        return np.nan, np.nan, int(ok.sum())
    r, p = spearmanr(x[ok], y[ok])
    return float(r), float(p), int(ok.sum())


for day in (5, 10, 13, 16, 18):
    zn, zp = h4n[h4n.day == day], h4p[h4p.day == day]
    for coln, colp, lab in (("pct_Flinching", "pct_reflexive_flinch", "% frames flinching (reflexive)"),
                            ("pct_affective", "pct_affective", "% frames affective (lick / hindlimb lick / rear)")):
        a, b = sp(zn[coln], zn.tail_immersion_s), sp(zp[colp], zp.tail_immersion_s)
        add("E4", "hot plate vs tail immersion (same day)", f"Spearman {lab} vs TI", f"day {day}",
            dict(effect=a[0], p=a[1], n=a[2]), dict(effect=b[0], p=b[1], n=b[2]), kind="rho",
            note="new: first 30 s; previous: whole scored video (877-1318 frames)")
        ra, rb = (FC.mwu_exact(zn[zn.group == "Active"][coln].values, zn[zn.group == "Passive"][coln].values),
                  FC.mwu_exact(zp[zp.group == "Active"][colp].values, zp[zp.group == "Passive"][colp].values))
        add("E4", "hot plate, Active vs Passive", lab, f"day {day}",
            dict(A=zn[zn.group == "Active"][coln].median(), P=zn[zn.group == "Passive"][coln].median(), p=ra["p"],
                 n=f"{ra['n_a']} v {ra['n_b']}"),
            dict(A=zp[zp.group == "Active"][colp].median(), P=zp[zp.group == "Passive"][colp].median(), p=rb["p"],
                 n=f"{rb['n_a']} v {rb['n_b']}"))

# ================================================================== E5
for ver, fname in (("all", "E5_icc31_measure_by_phase.csv"), ("group-centred", "E5_icc31_group_centred_measure_by_phase.csv")):
    a = pd.read_csv(NEWE / "E5_reliability" / fname).set_index("measure")
    b = pd.read_csv(PREV / "E5_reliability" / fname).set_index("measure")
    for m in a.index.intersection(b.index):
        for ph in PHASES:
            add("E5", f"day-to-day reliability ICC(3,1), {ver}", m, ph, dict(effect=a.loc[m, ph]), dict(effect=b.loc[m, ph]),
                kind="ICC")

# ================================================================== E6
cmpn = pd.read_csv(NEWE / "E6_engagement_hmm" / "E6_rules_vs_rewards_by_phase.csv").set_index("phase")
cmpp = pd.read_csv(PREV / "E6_engagement_hmm" / "E6_rules_vs_rewards_by_phase.csv").set_index("phase")
for ph in ["all PR days"] + PHASES:
    for col, lab in (("rho_not_paused30_rewards", "30-s pause rule (time not paused)"),
                     ("rho_1s_2st_engaged_min_rewards", "HMM 1-s 2 states"),
                     ("rho_10s_2st_engaged_min_rewards", "HMM 10-s 2 states"),
                     ("rho_10s_3st_engaged_min_rewards", "HMM 10-s 3 states")):
        add("E6", "engagement measure vs rewards (sessions)", f"Spearman {lab}", ph,
            dict(effect=cmpn.loc[ph, col], n=int(cmpn.loc[ph, "n"])), dict(effect=cmpp.loc[ph, col], n=int(cmpp.loc[ph, "n"])),
            kind="rho")
    add("E6", "3 vs 2 states (10-s bins)", "sessions where 3 states have the lower BIC", ph,
        dict(effect=cmpn.loc[ph, "n_3st_better_bic"] / cmpn.loc[ph, "n"], detail=f"{int(cmpn.loc[ph, 'n_3st_better_bic'])}/{int(cmpn.loc[ph, 'n'])}"),
        dict(effect=cmpp.loc[ph, "n_3st_better_bic"] / cmpp.loc[ph, "n"], detail=f"{int(cmpp.loc[ph, 'n_3st_better_bic'])}/{int(cmpp.loc[ph, 'n'])}"),
        kind="share")
s6n = pd.read_csv(NEWE / "E6_engagement_hmm" / "E6_summary_phase_group.csv")
s6p = pd.read_csv(PREV / "E6_engagement_hmm" / "E6_summary_phase_group.csv")
for m in ("pause30_frac", "10s_2st_engaged_frac", "10s_3st_engaged_frac", "10s_2st_dwell_top_s"):
    for ph in PHASES:
        a, b = mwrow(s6n, m, ph), mwrow(s6p, m, ph)
        if a or b:
            add("E6", "phase x group (mouse means)", m, ph, a, b)

# ================================================================== E7
s7n = pd.read_csv(NEWE / "E7_pupil_glm" / "E7_phase_group_summary.csv")
s7p = pd.read_csv(PREV / "E7_pupil_glm" / "E7_phase_group_summary.csv")
s7n, s7p = s7n[s7n.version == "all usable sessions"], s7p[s7p.version == "all usable sessions"]
for m in ("reward_peak_no_lick_model", "reward_peak_lick_adjusted", "fraction_left", "lick_kernel_peak"):
    for ph in PHASES:
        a, b = mwrow(s7n, m, ph), mwrow(s7p, m, ph)
        if a or b:
            add("E7", "pupil GLM, phase x group (mouse means)", m, ph, a, b,
                note="new: 3 v 3 (whole-eye mice out), floor 0.10; previous: 6 v 8 (7), floor 0.0007")
dn7, dp7 = rn["E7"]["days3to5_now"], rp["E7"]["days3to5_now"]
for k, lab in (("median_of_mouse_ratios", "median of mouse ratios"), ("pooled_ratio", "sum ratio"),
               ("ratio_of_medians", "ratio of group medians")):
    add("E7", "share of the reward-locked dilation left once licks are modelled (days 3-5)", lab, "days 3-5 own PR",
        dict(effect=dn7[k], n=dn7["n_mice"]), dict(effect=dp7[k], n=dp7["n_mice"]), kind="ratio",
        note="the new cohort's '~84 % is licking' (11-19) = 1 - ratio")

# ================================================================== FX01
fn = pd.read_csv(NEWF / "FX01" / "fx01_group_by_phase_mouse_vs_lmm.csv")
fp_ = pd.read_csv(PREV / "FX01" / "fx01_group_by_phase_mouse_vs_lmm.csv")
for _, r in fn.iterrows():
    q = fp_[(fp_.outcome == r.outcome) & (fp_.phase == r.phase)]
    if not len(q) or not np.isfinite(num(r.p_MWU_exact)):
        continue
    q = q.iloc[0]
    lmm_n = r.LMMA_p if np.isfinite(num(r.LMMA_p)) else r.LMMC_p
    add("FX01", "mouse phase means, Active vs Passive", r.outcome, r.phase,
        dict(A=r.mean_A, P=r.mean_P, p=r.p_MWU_exact, n=f"{int(r.n_A)} v {int(r.n_P)}",
             detail=f"pairs A>P {int(r.pairs_A_gt_P)}/{int(r.pairs_n)}; LMM p {num(lmm_n):.2g}"),
        dict(A=q.mean_A, P=q.mean_P, p=q.p_MWU_exact, n=f"{int(q.n_A)} v {int(q.n_P)}",
             detail=f"families A>P {int(q.pairs_A_gt_P)}/{int(q.pairs_n)}; LMM p {num(q.LMMA_p):.2g}"),
        note=("licks / pupil: new first 910 s, previous first 780 s" if r.outcome in ("lpm_frame", "pupil_frame") else ""))
an = pd.read_csv(NEWF / "FX01" / "fx01_lmm_anova_satterthwaite.csv")
ap = pd.read_csv(PREV / "FX01" / "fx01_lmm_anova_satterthwaite.csv")
for o in fn.outcome.unique():
    a = an[(an.outcome == o) & (an.model == "A") & (an.term == "group:phase")]
    b = ap[(ap.outcome == o) & (ap.model == "A") & (ap.term == "group:phase")]
    if len(a) and len(b):
        add("FX01", "LMM A group x phase interaction (F)", o, "all phases in the model",
            dict(effect=a.F.iloc[0], p=a.p.iloc[0], detail=f"F({a.DF1.iloc[0]:.0f}, {a.DF2.iloc[0]:.0f})"),
            dict(effect=b.F.iloc[0], p=b.p.iloc[0], detail=f"F({b.DF1.iloc[0]:.0f}, {b.DF2.iloc[0]:.0f})"), kind="F",
            note="day-level DF; report the mouse-level rows")

# ================================================================== D01-D05 (drug filter)
for did, fname, tname in (("D01", "D01_drug_filter_shape.csv", "D01_tests.csv"), ("D02", "D02_drug_filter_shape.csv", "D02_tests.csv"),
                          ("D03", "D03_drug_filter_shape.csv", None), ("D04", "D04_drug_filter_shape.csv", "D04_tests.csv"),
                          ("D05", "D05_drug_filter_shape_lambda.csv", "D05_tests.csv")):
    fnew, fprev = NEWF / did / fname, PREV / did / fname
    if not fprev.exists():
        add(did, "drug filter", "previous-cohort output missing", "", {}, {}, kind="-", note=str(fprev))
        continue
    a, b = pd.read_csv(fnew), pd.read_csv(fprev)
    for _, r in a.iterrows():
        q = b[(b.variant == r.variant) & (b.group == r.group)]
        if not len(q):
            continue
        q = q.iloc[0]
        add(did, "drug filter shape", "early peak 1-8 s (log-odds)", f"{r.variant} / {r.group}",
            dict(effect=r.peak_1_8s, detail=f"at {r.peak_1_8s_at_s:.1f} s; band > 0: {r.get('band_above_0', '')}"),
            dict(effect=q.peak_1_8s, detail=f"at {q.peak_1_8s_at_s:.1f} s; band > 0: {q.get('band_above_0', '')}"), kind="log-odds")
        add(did, "drug filter shape", "minimum 5-23 s (log-odds)", f"{r.variant} / {r.group}",
            dict(effect=r.min_5_23s, detail=f"at {r.min_5_23s_at_s:.1f} s; band < 0: {r.get('band_below_0', '')}"),
            dict(effect=q.min_5_23s, detail=f"at {q.min_5_23s_at_s:.1f} s; band < 0: {q.get('band_below_0', '')}"), kind="log-odds")
    if tname:
        a, b = pd.read_csv(NEWF / did / tname), pd.read_csv(PREV / did / tname)
        for _, r in a.iterrows():
            q = b[(b.variant == r.variant) & (b.group == r.group) & (b.comparison == r.comparison)]
            if not len(q):
                continue
            q = q.iloc[0]
            add(did, "held-out AUC (leave one mouse out), paired by mouse", r.comparison, f"{r.variant} / {r.group}",
                dict(effect=r.mean_a - r.mean_b, p=r.p_signrank_exact, n=int(r.n_mice),
                     detail=f"{r.mean_a:.3f} vs {r.mean_b:.3f}; {int(r.n_a_gt_b)}/{int(r.n_mice)} mice"),
                dict(effect=q.mean_a - q.mean_b, p=q.p_signrank_exact, n=int(q.n_mice),
                     detail=f"{q.mean_a:.3f} vs {q.mean_b:.3f}; {int(q.n_a_gt_b)}/{int(q.n_mice)} mice"), kind="AUC gain")
am_n, am_p = NEWF / "D03" / "D03_A_minus_P_shape.csv", PREV / "D03" / "D03_A_minus_P_shape.csv"
if am_p.exists():
    a, b = pd.read_csv(am_n).iloc[0], pd.read_csv(am_p).iloc[0]
    add("D03", "Active - Passive drug filter (pair / family bootstrap)", "lags where the 95 % band excludes 0", "",
        dict(detail=f"> 0: {a.band_above_0}; < 0: {a.band_below_0}"), dict(detail=f"> 0: {b.band_above_0}; < 0: {b.band_below_0}"),
        kind="-")
wb = PREV / "D_common" / "window780" / "D_base"
if wb.exists():
    t = pd.read_csv(wb / "base_tests.csv")
    s = pd.read_csv(wb / "base_drug_filter_shape.csv")
    for _, r in t.iterrows():
        add("D_common", "previous cohort only: drug filter in the first 780 s", r.comparison, f"780 s / {r.group}", {},
            dict(effect=r.mean_a - r.mean_b, p=r.p_signrank_exact, n=int(r.n_mice),
                 detail=f"{r.mean_a:.3f} vs {r.mean_b:.3f}; {int(r.n_a_gt_b)}/{int(r.n_mice)} mice"), kind="AUC gain")
    for _, r in s.iterrows():
        add("D_common", "previous cohort only: drug filter in the first 780 s", "early peak / min 5-23 s", f"780 s / {r.group}",
            {}, dict(effect=r.peak_1_8s if r.group == "Passive" else r.min_5_23s,
                     detail=f"peak {r.peak_1_8s:+.2f} at {r.peak_1_8s_at_s:.1f} s, min {r.min_5_23s:+.2f} at "
                            f"{r.min_5_23s_at_s:.1f} s; band > 0 {r.band_above_0}; < 0 {r.band_below_0}"), kind="log-odds")

# ================================================================== D07
tn = pd.read_csv(NEWF / "D07" / "d07_day11_tests.csv")
tp = pd.read_csv(PREV / "D07" / "d07_day11_tests.csv")
mapm = {"PR (RequirementLast)": "PR (RequirementLast, whole session)",
        "rewards = morphine doses": "rewards = morphine doses (whole session)",
        "licks/min (frame)": "licks/min (frame, first 780 s)", "licks/min (Saleae)": "licks/min (Python log, first 780 s)",
        "first lick (s)": "first lick (s)", "last reward (min)": "last reward (min)",
        "median time to reward (s)": "median time to reward (s, first 780 s)",
        "median inter-lick interval (ms)": "median inter-lick interval (ms, first 780 s)",
        "bouts / min": "bouts / min (first 780 s)", "licks / bout": "licks / bout (first 780 s)",
        "licks / reward": "licks / reward (first 780 s)", "pupil (px; whole-eye mice out)": "pupil (px; first 780 s)",
        "rewards in 0-5 min": "rewards in 0-5 min", "rewards in 5-10 min": "rewards in 5-10 min",
        "rewards in 10-15 min": "rewards in 10-13 min"}
for _, r in tn.iterrows():
    mp_ = mapm.get(r.measure)
    q = tp[(tp.measure == mp_) & (tp.value == r.value)] if mp_ else tp.iloc[0:0]
    within = "within" in str(r.value)
    if within:
        g = "Active" if "Active" in r.value else "Passive"
        dn_ = dict(effect=r.mean_A if g == "Active" else r.mean_P, p=r.p_signrank_within,
                   detail=f"{int(num(r.mice_up)) if np.isfinite(num(r.mice_up)) else ''} mice up")
        dp_ = (dict(effect=q.mean_A.iloc[0] if g == "Active" else q.mean_P.iloc[0], p=q.p_signrank_within.iloc[0],
                    detail=f"{int(num(q.mice_up.iloc[0]))} mice up") if len(q) else {})
        add("D07", "day 11 only", r.measure, r.value, dn_, dp_, kind="change")
    else:
        dn_ = dict(A=r.mean_A, P=r.mean_P, p=r.p_MWU_exact,
                   detail=f"pairs A>P {int(num(r.pairs_A_gt_P))}/{int(num(r.pairs_n))}" if np.isfinite(num(r.pairs_n)) else "")
        dp_ = (dict(A=q.mean_A.iloc[0], P=q.mean_P.iloc[0], p=q.p_MWU_exact.iloc[0],
                    detail=f"families A>P {int(num(q.pairs_A_gt_P.iloc[0]))}/{int(num(q.pairs_n.iloc[0]))}"
                    if np.isfinite(num(q.pairs_n.iloc[0])) else "") if len(q) else {})
        add("D07", "day 11 only", r.measure, r.value, dn_, dp_,
            note="previous: lick / time measures in the first 780 s; new: whole 910-s session" if mp_ and "780" in mp_ else "")

T = pd.DataFrame(ROWS)
T.to_csv(OUT / "side_by_side_new_vs_prev.csv", index=False)
# summary: per ID, rows with both effects, how many agree in direction
C_ = T[T.same_direction.isin(["yes", "NO"])]
S = (C_.groupby(["id", "analysis"]).same_direction
     .agg(n_compared="size", n_same=lambda s: int((s == "yes").sum())).reset_index())
S["n_opposite"] = S.n_compared - S.n_same
for lab, sel in (("either_p_lt_0.05", C_["p_lt_0.05"].isin(["both", "new only", "previous only"])),
                 ("both_p_lt_0.05", C_["p_lt_0.05"] == "both")):
    g = C_[sel].groupby(["id", "analysis"]).same_direction
    S = S.merge(g.agg(**{f"n_{lab}": "size", f"n_same_{lab}": lambda s: int((s == "yes").sum())}).reset_index(),
                on=["id", "analysis"], how="left")
S = S.fillna({c: 0 for c in S.columns if c.startswith("n_")})
for c in [c for c in S.columns if c.startswith("n_")]:
    S[c] = S[c].astype(int)
S.to_csv(OUT / "side_by_side_direction_summary.csv", index=False)
print(S.to_string())

# figure: FX01 + D07 A - P effects (scaled by the new cohort's |effect|) and the direction agreement per ID
fig, axs = plt.subplots(1, 2, figsize=(16, 7), dpi=130)
f = T[(T.id == "FX01") & (T.effect_kind == "A-P")].copy()
lab = f.measure + " | " + f.condition
y = np.arange(len(f))
sc = np.maximum(np.abs(f.new_effect), np.abs(f.prev_effect)).replace(0, 1)
axs[0].barh(y - 0.2, f.new_effect / sc, height=0.38, color="#7f7f7f", label="new cohort (4 v 4)")
axs[0].barh(y + 0.2, f.prev_effect / sc, height=0.38, color="#e69f00", label="previous cohort (6 v 8 / 6 v 7)")
for yy, (pn_, pp2) in enumerate(zip(f.new_p, f.prev_p)):
    axs[0].text(1.05, yy, f"p {pn_:.2g} | {pp2:.2g}", va="center", fontsize=6.5)
axs[0].set_yticks(y)
axs[0].set_yticklabels(lab, fontsize=7)
axs[0].axvline(0, color="k", lw=0.8)
axs[0].set_xlim(-1.1, 1.6)
axs[0].invert_yaxis()
axs[0].set_xlabel("Active - Passive, scaled by the larger |effect| of the two cohorts")
axs[0].set_title("FX01: mouse phase means, Active - Passive (p = exact MWU new | previous)", fontsize=10)
axs[0].legend(fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False)
ss = S.copy()
yy = np.arange(len(ss))
axs[1].barh(yy, ss.n_same, color="#2c7fb8", label="same direction")
axs[1].barh(yy, ss.n_opposite, left=ss.n_same, color="#d95f0e", label="opposite")
axs[1].set_yticks(yy)
axs[1].set_yticklabels(ss.id + " " + ss.analysis.str.slice(0, 48), fontsize=7)
axs[1].invert_yaxis()
axs[1].set_xlabel("number of compared results")
axs[1].set_title("direction agreement per analysis (rows with an effect in both cohorts)", fontsize=10)
axs[1].legend(fontsize=8)
fig.suptitle("New cohort (Nov 2026, 8 mice) vs previous cohort (Dec 2025, 14 mice): same new methods. EXPLORATORY", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(OUT / "side_by_side_overview.png", facecolor="white")
print("rows", len(T), "->", OUT)

# ---- a short comparison section in every previous-cohort README (rows where at least one cohort has p < 0.05)
FOLDER = {"E1": "E1_pr_licks", "E2": "E2_time_of_day", "E3": "E3_lick_clusters", "E4": "E4_hp_latency",
          "E5": "E5_reliability", "E6": "E6_engagement_hmm", "E7": "E7_pupil_glm", "FX01": "FX01", "D01": "D01",
          "D02": "D02", "D03": "D03", "D04": "D04", "D05": "D05", "D07": "D07"}
NL = chr(10)
MARK = NL + "## 새 코호트와 비교 (자동, side_by_side.py)" + NL


def fmtv(v, nd=3):
    v = num(v)
    return "NA" if not np.isfinite(v) else (f"{v:.{nd}g}" if abs(v) < 1e4 else f"{v:.0f}")


for id_, folder in FOLDER.items():
    f = PREV / folder / "README.md"
    if not f.exists():
        continue
    z = T[(T.id == id_)]
    key = z[z["p_lt_0.05"].isin(["both", "new only", "previous only"])]
    if id_ in ("E5",):
        key = z[(z.measure.isin(["rewards", "licks", "n_clusters", "pupil_median_px"])) & z.analysis.str.contains("all")]
    lines = [MARK, f"- 전체 표: `../SIDE_BY_SIDE/side_by_side_new_vs_prev.csv` (id = {id_}: {len(z)} 줄). 여기는 한쪽 이상에서 "
             f"p < 0.05 인 줄{' (E5: 주요 측정의 ICC)' if id_ == 'E5' else ''}만. 방향 = A - P (그룹), rho, 변화 / 이득의 부호.",
             "", "| 측정 | 조건 | 새 코호트 (효과, p) | 이전 코호트 (효과, p) | 같은 방향 |", "|---|---|---|---|---|"]
    for r in key.head(40).itertuples():
        en = f"{fmtv(r.new_effect)}" + (f" ({fmtv(r.new_A)} vs {fmtv(r.new_P)})" if np.isfinite(num(r.new_A)) else "")
        ep = f"{fmtv(r.prev_effect)}" + (f" ({fmtv(r.prev_A)} vs {fmtv(r.prev_P)})" if np.isfinite(num(r.prev_A)) else "")
        lines.append(f"| {r.measure} | {r.condition} | {en}, p {fmtv(r.new_p, 2)} | {ep}, p {fmtv(r.prev_p, 2)} | "
                     f"{r.same_direction or '-'} |")
    if len(key) > 40:
        lines.append(f"| ... | {len(key) - 40} 줄 더 (전체 표) | | | |")
    txt = f.read_text(encoding="utf-8")
    if MARK in txt:
        txt = txt[: txt.index(MARK)]
    f.write_text(txt.rstrip(NL) + NL + NL.join(lines) + NL, encoding="utf-8")
print("README comparison sections written")

# ---- SIDE_BY_SIDE README (numbers from the tables above)
both_same = T[(T["p_lt_0.05"] == "both") & (T.same_direction == "yes")]
both_opp = T[(T["p_lt_0.05"] == "both") & (T.same_direction == "NO")]
one_opp = T[T["p_lt_0.05"].isin(["new only", "previous only"]) & (T.same_direction == "NO")]
R = ["# SIDE_BY_SIDE - 새 코호트 vs 이전 코호트, 같은 새 방법 (agent J, 2026-12-02)", "",
     "`tools\\posthoc\\port_py\\J\\side_by_side.py` 가 두 코호트의 저장된 결과만 읽어 만듦 (아무것도 다시 돌리지 않음). "
     "새 코호트 = `analysis\\exploratory\\20261202` (agent H, E1-E7) + `analysis\\posthoc\\20261201\\FXD` (agent G, FX01, "
     "D01-D05, D07); 이전 코호트 = `PREV_new_methods` (agent J, 같은 코드의 사본). EXPLORATORY.", "",
     "## 열", "- `new_*` / `prev_*`: A, P = 그룹 값 (중앙값 또는 평균, 원래 표 그대로), effect = A - P (그룹 줄), rho "
     "(상관 줄), 변화 / 이득 (그룹 안 줄), F (모델 줄); n; p = 그 표의 정확한 쥐 단위 p; detail = 쌍 / family 수 등.",
     "- `same_direction` = 두 effect 의 부호가 같은가 (F, 비율, % 줄은 비교하지 않음). `p_lt_0.05` = 어느 코호트에서 p < 0.05 인가.",
     "- floor: 새 4 대 4 = 0.029 (쌍 0.125), 이전 6 대 8 = 0.00067 (6 대 7 0.0012; family 6 = 0.031). p 크기를 직접 비교하지 마세요.",
     "- 창: 새 = 처음 910 s (13일 PR 은 20분 전체), 이전 = 처음 780 s (PR 은 손으로 멈춘 세션 전체).", "",
     "## 방향 일치 요약 (`side_by_side_direction_summary.csv`)", "",
     "| id | 분석 | 비교 | 같은 방향 | 반대 | 한쪽 이상 p<0.05 (같은 방향) | 둘 다 p<0.05 (같은 방향) |", "|---|---|---|---|---|---|---|"]
for r in S.itertuples():
    R.append(f"| {r.id} | {r.analysis} | {r.n_compared} | {r.n_same} | {r.n_opposite} | "
             f"{getattr(r, '_6')} ({getattr(r, '_7')}) | {getattr(r, '_8')} ({getattr(r, '_9')}) |")
R += ["", f"## 두 코호트 모두 p < 0.05 이고 같은 방향 ({len(both_same)} 줄)", ""]
for r in both_same.itertuples():
    R.append(f"- {r.id} {r.measure} | {r.condition}: 새 {fmtv(r.new_effect)} (p {fmtv(r.new_p, 2)}), 이전 "
             f"{fmtv(r.prev_effect)} (p {fmtv(r.prev_p, 2)})")
R += ["", f"## 두 코호트 모두 p < 0.05 인데 방향이 반대 ({len(both_opp)} 줄)", ""]
for r in both_opp.itertuples():
    R.append(f"- {r.id} {r.measure} | {r.condition}: 새 {fmtv(r.new_effect)} (p {fmtv(r.new_p, 2)}), 이전 "
             f"{fmtv(r.prev_effect)} (p {fmtv(r.prev_p, 2)})")
R += ["", f"## 한 코호트만 p < 0.05 이고 방향도 반대 ({len(one_opp)} 줄)", ""]
for r in one_opp.itertuples():
    R.append(f"- {r.id} {r.measure} | {r.condition}: 새 {fmtv(r.new_effect)} (p {fmtv(r.new_p, 2)}), 이전 "
             f"{fmtv(r.prev_effect)} (p {fmtv(r.prev_p, 2)})")
R += ["", "## 비교할 수 없는 것", "- E4 hot plate 의 첫 반응 지연: 이전 코호트의 프레임별 손 점수 (.mat) 가 이 PC 에 없음 "
      "(다른 PC 의 <DRIVE_H>:\\addiction_dec29\\dayN\\hot\\output). 같은 % 측정만 비교.",
      "- E2 의 cage 순서: 새 코호트는 cage 2개 (9670f 먼저), 이전은 4개 (순서가 날마다 바뀜). 성별 비교는 설명용.",
      "- E7: 새 코호트 동공은 3 대 3 (whole-eye 2마리 뺌), 이전은 6 대 8; 장비 / 추적기 / lick 정의 (Saleae vs frame-sampled) 가 다름.",
      "", "## 파일", "`side_by_side_new_vs_prev.csv` (모든 줄), `side_by_side_direction_summary.csv`, `side_by_side_overview.png` "
      "(왼쪽: FX01 A - P, 두 코호트의 큰 쪽으로 나눔; 오른쪽: 분석별 방향 일치 수)."]
(OUT / "README.md").write_text(NL.join(R) + NL, encoding="utf-8")
print("SIDE_BY_SIDE README written")
