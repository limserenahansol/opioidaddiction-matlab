r"""Baseline-window sensitivity for two PI-summary slides (2026-12-06). Adds files only; changes no other file.

Why: the knowledge file (PROJECT_KNOWLEDGE_IMPORTANT.md, 'Baseline windows by analysis') says
  - PR/lick baselines: days 3-5 (April, cohort_plots) and days 4-5 (Nov N01, drug filter, Step 10), shown side by side;
  - Pupil %: the mouse's own days 1-5 mean.
COMBINED/NEW2 used days 3-5 ('Pre') for both. This script recomputes, from the same input table
(COMBINED/P07/combined_mouse_day.csv), with both windows:
  A. PR (RequirementLast, whole session) change from the mouse's own Baseline, Baseline = days 3-5 vs days 4-5;
  B. session pupil (first 780 s, px) as % change from the mouse's own Baseline, Baseline = days 3-5 vs days 1-5.
Days-3-5 rows must reproduce NEW2_change_from_pre.csv / NEW2_mouse_tests.csv (checked in validation.csv).

Tests (as in NEW2): mouse = unit; within group exact two-sided Wilcoxon signed-rank; between groups exact two-sided
Mann-Whitney per cohort; pooled between groups = stratified exact test (van Elteren weights 1/(n_s+1), labels
permuted only within cohort, all relabellings enumerated).
"""
import itertools
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
COMB = HERE.parent
SRC = COMB / "P07" / "combined_mouse_day.csv"
PHASES = {"During": range(6, 11), "Post": range(11, 14), "Withdrawal": range(14, 17), "Re-exposure": range(17, 19)}
PHASE_USER = {"During": "Yoked", "Post": "Equal Access", "Withdrawal": "Withdrawal", "Re-exposure": "Re-exposure"}


def signrank_p(x):
    """exact two-sided Wilcoxon signed-rank by full enumeration of the 2^n sign patterns, zeros dropped, mid-ranks for
    ties (the MATLAB signrank 'exact' rule that NEW2 used; scipy's 'exact' ignores ties and differs when |d| tie)."""
    x = np.asarray([v for v in x if np.isfinite(v)], float)
    x = x[np.abs(x) > 1e-9]
    n = len(x)
    if n == 0:
        return 1.0
    r = stats.rankdata(np.abs(np.round(x, 9)))
    w_obs = r[x > 0].sum()
    e = r.sum() / 2
    signs = np.array(list(itertools.product([0, 1], repeat=n)), float)
    w = signs @ r
    return float(np.mean(np.abs(w - e) >= abs(w_obs - e) - 1e-9))


def mwu_p(a, b):
    return float(stats.mannwhitneyu(a, b, alternative="two-sided", method="exact").pvalue)


def strat_exact(data):
    """data = list of (values_A, values_P) per cohort. van Elteren T = sum_s R_A,s / (n_s + 1); two-sided p over all
    within-stratum relabellings: P(|T - E| >= |T_obs - E|)."""
    per_stratum = []
    for a, p in data:
        v = np.concatenate([a, p])
        ranks = stats.rankdata(v)
        n, na = len(v), len(a)
        sums = np.array([ranks[list(c)].sum() for c in itertools.combinations(range(n), na)]) / (n + 1)
        per_stratum.append((ranks[:na].sum() / (n + 1), sums))
    t_obs = sum(s[0] for s in per_stratum)
    tot = per_stratum[0][1]
    for s in per_stratum[1:]:
        tot = (tot[:, None] + s[1][None, :]).ravel()
    e = tot.mean()
    p = float(np.mean(np.abs(tot - e) >= abs(t_obs - e) - 1e-12))
    return p, len(tot)


def phase_mean(d, col, days):
    return d[d.day.isin(list(days))].groupby("mouse_key")[col].mean()


def main():
    d = pd.read_csv(SRC)
    rows_pr, rows_pu, val = [], [], []
    info = d.drop_duplicates("mouse_key").set_index("mouse_key")[["cohort", "group", "whole_eye"]]

    # ---------- A. PR change from own Baseline (3-5 vs 4-5) ----------
    for win, days in (("days 3-5", range(3, 6)), ("days 4-5", range(4, 6))):
        base = phase_mean(d, "PR_RL", days)
        for ph in ("Post", "Withdrawal", "Re-exposure"):
            pm = phase_mean(d, "PR_RL", PHASES[ph])
            chg = (pm - base).dropna()
            for coh in ("prev", "new"):
                for grp in ("Active", "Passive"):
                    keys = [k for k in chg.index if info.loc[k, "cohort"] == coh and info.loc[k, "group"] == grp]
                    x = chg[keys]
                    rows_pr.append(dict(measure="PR_RL whole session", baseline=win, phase=ph, phase_user=PHASE_USER[ph],
                                        cohort=coh, group=grp, n=len(x), base_mean=float(base[keys].mean()),
                                        phase_mean=float(pm[keys].mean()), median_change=float(x.median()),
                                        n_up=int((x > 0).sum()), n_down=int((x < 0).sum()), p_signrank=signrank_p(x)))

    # ---------- B. pupil % of own Baseline (3-5 vs 1-5); whole-eye mice left out (as NEW2) ----------
    dp = d[d.whole_eye.fillna(0).astype(int) == 0] if d.whole_eye.dtype != object else d[d.whole_eye.astype(str).str.lower().isin(["0", "false", "nan"])]
    for win, days in (("days 3-5", range(3, 6)), ("days 1-5", range(1, 6))):
        base = phase_mean(dp, "pupil_px_780", days)
        dd = dp[["mouse_key", "day", "pupil_px_780"]].copy()
        dd["pct"] = 100.0 * (dd.pupil_px_780 / dd.mouse_key.map(base) - 1.0)
        for ph, pdays in PHASES.items():
            pm = dd[dd.day.isin(list(pdays))].groupby("mouse_key")["pct"].mean().dropna()
            strata = []
            for coh in ("prev", "new"):
                ka = [k for k in pm.index if info.loc[k, "cohort"] == coh and info.loc[k, "group"] == "Active"]
                kp = [k for k in pm.index if info.loc[k, "cohort"] == coh and info.loc[k, "group"] == "Passive"]
                a, p = pm[ka].values, pm[kp].values
                strata.append((a, p))
                for grp, x in (("Active", a), ("Passive", p)):
                    rows_pu.append(dict(measure="pupil % of own Baseline (first 780 s)", baseline=win, phase=ph,
                                        phase_user=PHASE_USER[ph], cohort=coh, group=grp, n=len(x),
                                        median_pct=float(np.median(x)), mean_pct=float(np.mean(x)),
                                        n_up=int((x > 0).sum()), p_signrank=signrank_p(x),
                                        AvsP_diff_means=float(a.mean() - p.mean()), AvsP_p_MWU=mwu_p(a, p)))
            pooled_p, nrel = strat_exact(strata)
            for grp, idx in (("Active", 0), ("Passive", 1)):
                x = np.concatenate([s[idx] for s in strata])
                rows_pu.append(dict(measure="pupil % of own Baseline (first 780 s)", baseline=win, phase=ph,
                                    phase_user=PHASE_USER[ph], cohort="pooled", group=grp, n=len(x),
                                    median_pct=float(np.median(x)), mean_pct=float(np.mean(x)), n_up=int((x > 0).sum()),
                                    p_signrank=signrank_p(x), AvsP_diff_means=np.nan, AvsP_p_MWU=np.nan,
                                    pooled_p_strat_exact=pooled_p, pooled_relabellings=nrel))

    pr = pd.DataFrame(rows_pr)
    pu = pd.DataFrame(rows_pu)

    # per-mouse values (so every number above can be checked by hand)
    pm_rows = []
    for win, days in (("days 3-5", range(3, 6)), ("days 4-5", range(4, 6))):
        base = phase_mean(d, "PR_RL", days)
        for ph in ("Post", "Withdrawal", "Re-exposure"):
            pm = phase_mean(d, "PR_RL", PHASES[ph])
            for k in pm.dropna().index:
                pm_rows.append(dict(measure="PR_RL whole session", baseline=win, phase=ph, mouse_key=k,
                                    cohort=info.loc[k, "cohort"], group=info.loc[k, "group"],
                                    baseline_value=base[k], phase_value=pm[k], change=pm[k] - base[k]))
    for win, days in (("days 3-5", range(3, 6)), ("days 1-5", range(1, 6))):
        base = phase_mean(dp, "pupil_px_780", days)
        dd = dp[["mouse_key", "day", "pupil_px_780"]].copy()
        dd["pct"] = 100.0 * (dd.pupil_px_780 / dd.mouse_key.map(base) - 1.0)
        for ph, pdays in PHASES.items():
            pm = dd[dd.day.isin(list(pdays))].groupby("mouse_key")["pct"].mean().dropna()
            for k in pm.index:
                pm_rows.append(dict(measure="pupil % of own Baseline (first 780 s)", baseline=win, phase=ph,
                                    mouse_key=k, cohort=info.loc[k, "cohort"], group=info.loc[k, "group"],
                                    baseline_value=base[k], phase_value=pm[k], change=pm[k]))
    pd.DataFrame(pm_rows).to_csv(HERE / "per_mouse_values.csv", index=False)

    # ---------- validation against NEW2 (days 3-5 must match) ----------
    chg = pd.read_csv(COMB / "NEW2" / "NEW2_change_from_pre.csv")
    tests = pd.read_csv(COMB / "NEW2" / "NEW2_mouse_tests.csv")
    for job, tab, col in (("NEW2|PR_RL|whole", pr, "median_change"), ("NEW2|pupil_pct_pre|780s", pu, "median_pct")):
        sub = chg[chg.job_id == job]
        for _, r in sub.iterrows():
            for coh in ("prev", "new", "pooled"):
                for grp in ("Active", "Passive"):
                    mine = tab[(tab.baseline == "days 3-5") & (tab.phase == r.phase) & (tab.cohort == coh) & (tab.group == grp)]
                    if mine.empty:
                        continue
                    for theirs_col, mine_col in ((f"{coh}_{grp}_median_chg", col), (f"{coh}_{grp}_n_up", "n_up"),
                                                 (f"{coh}_{grp}_p_signrank", "p_signrank")):
                        a, b = float(r[theirs_col]), float(mine.iloc[0][mine_col])
                        val.append(dict(job=job, phase=r.phase, cohort=coh, group=grp, value=mine_col, NEW2=a, here=b,
                                        match=bool(abs(a - b) < 1e-6 * max(1, abs(a)))))
    sub = tests[tests.job_id == "NEW2|pupil_pct_pre|780s"]
    for _, r in sub.iterrows():
        if r.phase not in PHASES:
            continue
        for coh, theirs_col in (("prev", "prev_p_MWU"), ("new", "new_p_MWU")):
            mine = pu[(pu.baseline == "days 3-5") & (pu.phase == r.phase) & (pu.cohort == coh) & (pu.group == "Active")]
            a, b = float(r[theirs_col]), float(mine.iloc[0]["AvsP_p_MWU"])
            val.append(dict(job="NEW2|pupil_pct_pre|780s", phase=r.phase, cohort=coh, group="A vs P", value="p_MWU",
                            NEW2=a, here=b, match=bool(abs(a - b) < 1e-9)))
        mine = pu[(pu.baseline == "days 3-5") & (pu.phase == r.phase) & (pu.cohort == "pooled") & (pu.group == "Active")]
        a, b = float(r["pooled_p_strat_exact"]), float(mine.iloc[0]["pooled_p_strat_exact"])
        val.append(dict(job="NEW2|pupil_pct_pre|780s", phase=r.phase, cohort="pooled", group="A vs P",
                        value="pooled_p_strat_exact", NEW2=a, here=b, match=bool(abs(a - b) < 1e-9)))
    v = pd.DataFrame(val)

    pr.to_csv(HERE / "pr_change_by_baseline_window.csv", index=False)
    pu.to_csv(HERE / "pupil_pct_by_baseline_window.csv", index=False)
    v.to_csv(HERE / "validation_vs_NEW2.csv", index=False)
    print(f"validation: {v.match.sum()}/{len(v)} match")
    if not v.match.all():
        print(v[~v.match].to_string())
    pd.set_option("display.width", 220)
    print(pr.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    print(pu.drop(columns=["measure"]).to_string(index=False, float_format=lambda x: f"{x:.4g}"))


if __name__ == "__main__":
    main()
