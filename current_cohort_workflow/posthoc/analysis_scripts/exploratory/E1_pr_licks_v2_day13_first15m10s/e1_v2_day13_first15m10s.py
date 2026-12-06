r"""E1 summary tables again, with day 13 in the user's window (2026-12-06). Adds files only; changes no other file.

The user's answer (2026-12-06, to the question of 12-05 'which window for the day-13 E1 still licking at the end /
quit time?'): '처음 15:10' (the first 15:10). This matches the day-13 rule (PROJECT_KNOWLEDGE star-8: PR = the whole
20-min session; every other measure = the first 15:10) and the knowledge file line 'censoring at 910 s'.

The original E1 run (tools/exploratory/explore_days1to18.py, 2026-12-02) put day 13 in its summary tables with the whole
1210-s session for every measure, and kept the first-15:10 values beside them in E1_pr_licks.csv (columns *_first910).
This script reads that per-session table (unchanged) and rebuilds the two summary tables with
  - PR (RequirementLast): day 13 = the whole session (PR rule, unchanged);
  - rewards, censored ('still licking at the end'), quit time, final gap after the last reward, licks in the last 60 s:
    day 13 = the first 15:10 (*_first910 columns); every other day is the same as before (their window is 910 s).
The helpers mw_exact and by_phase_group are copied unchanged from explore_days1to18.py (mouse = unit: mean over the
mouse's sessions in the phase, group medians, two-sided exact Mann-Whitney over all label assignments, mid-ranks).
Checks: every row without day 13 equals the original table; the PR rows equal it in every phase.
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "E1_pr_licks"
PHASES = ["Baseline", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]
_COMBOS = {}


def _combos(n, k):
    if (n, k) not in _COMBOS:
        _COMBOS[(n, k)] = np.array(list(itertools.combinations(range(n), k)), dtype=int)
    return _COMBOS[(n, k)]


def lab(m):
    return m.replace("_", " ")


def mw_exact(x, y):
    """two-sided exact Mann-Whitney over all label assignments (midranks). AUC = P(x > y) + 0.5 P(tie)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    x, y = x[np.isfinite(x)], y[np.isfinite(y)]
    nx, ny = len(x), len(y)
    if nx == 0 or ny == 0:
        return np.nan, np.nan, nx, ny
    r = rankdata(np.concatenate([x, y]))
    R = r[_combos(nx + ny, nx)].sum(axis=1)
    mu = nx * (nx + ny + 1) / 2.0
    robs = r[:nx].sum()
    p = float(np.mean(np.abs(R - mu) >= abs(robs - mu) - 1e-9))
    auc = float((robs - nx * (nx + 1) / 2.0) / (nx * ny))
    return p, auc, nx, ny


def by_phase_group(df, col, phase_col="phase", phases=PHASES, extra_cols=(), label=None):
    rows = []
    for ph in phases:
        sub = df[(df[phase_col] == ph) & df[col].notna()]
        if not len(sub):
            continue
        pm = sub.groupby(["mouse", "group"])[[col] + [c for c in extra_cols if c in sub and c != col]].mean().reset_index()
        a = pm[pm.group == "Active"]
        b = pm[pm.group == "Passive"]
        p, auc, na, nb = mw_exact(a[col], b[col])
        r = dict(measure=label or col, phase=ph, n_A=na, median_A=float(a[col].median()) if na else np.nan,
                 n_P=nb, median_P=float(b[col].median()) if nb else np.nan, AUC_A_gt_P=auc, p_MW_exact=p,
                 values_A="; ".join(f"{lab(m)} {v:.4g}" for m, v in zip(a.mouse, a[col])),
                 values_P="; ".join(f"{lab(m)} {v:.4g}" for m, v in zip(b.mouse, b[col])))
        for c in extra_cols:
            if c in pm:
                r[f"{c}_median_A"] = float(a[c].median()) if na else np.nan
                r[f"{c}_median_P"] = float(b[c].median()) if nb else np.nan
        rows.append(r)
    return rows


def summary(E, labels):
    E = E.copy()
    E["censored_f"] = E.censored.astype(float)
    S = []
    for c, lb in labels:
        S += by_phase_group(E, c, extra_cols=("rewards",), label=lb)
    cens = E.groupby(["phase", "group"]).agg(n=("censored", "size"), censored=("censored", "sum"),
                                              quit_min_median=("quit_min", "median"),
                                              final_gap_median_s=("final_gap_s", "median")).reset_index()
    return pd.DataFrame(S), cens


def main():
    E = pd.read_csv(SRC / "E1_pr_licks.csv")
    # ---- the original tables, rebuilt from the same rows (must equal the saved ones: proves the copy of the helpers)
    old_labels = (("PR_RL", "PR (RequirementLast; day 13 whole session)"), ("rewards", "rewards earned (day 13 whole)"),
                  ("censored_f", "share of sessions still licking at the end"),
                  ("quit_min", "quit time (min), sessions that quit"),
                  ("final_gap_s", "final gap after the last reward (s)"), ("licks_last60s", "licks in the last 60 s"))
    S_old, C_old = summary(E, old_labels)
    saved = pd.read_csv(SRC / "E1_summary_phase_group.csv")
    saved_c = pd.read_csv(SRC / "E1_censoring_phase_group.csv")
    num = ["n_A", "median_A", "n_P", "median_P", "AUC_A_gt_P", "p_MW_exact", "rewards_median_A", "rewards_median_P"]
    a = S_old[num].to_numpy(float)
    b = saved[num].to_numpy(float)
    assert S_old.measure.tolist() == saved.measure.tolist() and S_old.phase.tolist() == saved.phase.tolist()
    assert np.allclose(a, b, equal_nan=True, atol=1e-9), "rebuilt original summary differs from the saved one"
    assert np.allclose(C_old[["n", "censored", "quit_min_median", "final_gap_median_s"]].to_numpy(float),
                       saved_c[["n", "censored", "quit_min_median", "final_gap_median_s"]].to_numpy(float),
                       equal_nan=True, atol=1e-9), "rebuilt original censoring table differs from the saved one"

    # ---- day 13 in the user's window: PR whole session, everything else the first 15:10
    V = E.copy()
    d13 = V.day == 13
    for c in ("rewards", "censored", "quit", "quit_min", "final_gap_s", "licks_last60s", "licks", "counted_licks",
              "last_lick_s"):
        V.loc[d13, c] = V.loc[d13, f"{c}_first910"]
    V.loc[d13, "window_end_s"] = 910.0
    V["censored"] = V.censored.astype(bool)
    V["quit"] = V.quit.astype(bool)
    new_labels = (("PR_RL", "PR (RequirementLast; day 13 whole session)"),
                  ("rewards", "rewards earned (day 13 first 15:10)"),
                  ("censored_f", "share of sessions still licking at the end (day 13 first 15:10)"),
                  ("quit_min", "quit time (min), sessions that quit (day 13 first 15:10)"),
                  ("final_gap_s", "final gap after the last reward (s) (day 13 first 15:10)"),
                  ("licks_last60s", "licks in the last 60 s (day 13 first 15:10)"))
    S_new, C_new = summary(V, new_labels)
    # rows without day 13 (every phase but Equal Access) must equal the original; the Equal Access PR row keeps its PR
    # values (PR = whole session) - only the rewards beside it change (day-13 rewards = first 15:10)
    same = (S_new.phase != "Equal Access").values
    assert np.allclose(S_new.loc[same, num].to_numpy(float), saved.loc[same, num].to_numpy(float),
                       equal_nan=True, atol=1e-9), "a row without day 13 changed"
    pr_ea = ((S_new.phase == "Equal Access") & S_new.measure.str.startswith("PR ")).values
    pr_cols = ["n_A", "median_A", "n_P", "median_P", "AUC_A_gt_P", "p_MW_exact"]
    assert np.allclose(S_new.loc[pr_ea, pr_cols].to_numpy(float), saved.loc[pr_ea, pr_cols].to_numpy(float),
                       atol=1e-9), "the Equal Access PR values changed"
    S_new.insert(0, "day13_window", np.where(S_new.measure.str.startswith("PR "), "whole 20 min (PR rule)",
                                             "first 15:10 (user 2026-12-06)"))
    S_new.to_csv(HERE / "E1_summary_phase_group_v2.csv", index=False)
    C_new.to_csv(HERE / "E1_censoring_phase_group_v2.csv", index=False)
    V.to_csv(HERE / "E1_pr_licks_day13_first15m10s.csv", index=False)

    # ---- old vs new, Equal Access and day 13 alone (for the README and the decks)
    rows = []
    for (m_old, lb_old), (m_new, lb_new) in zip(old_labels, new_labels):
        o = S_old[(S_old.measure == lb_old) & (S_old.phase == "Equal Access")].iloc[0]
        n = S_new[(S_new.measure == lb_new) & (S_new.phase == "Equal Access")].iloc[0]
        rows.append(dict(measure=m_new, phase="Equal Access", old_A=o.median_A, old_P=o.median_P, old_p=o.p_MW_exact,
                         new_A=n.median_A, new_P=n.median_P, new_p=n.p_MW_exact, old_nA=o.n_A, old_nP=o.n_P,
                         new_nA=n.n_A, new_nP=n.n_P))
    cmp_ = pd.DataFrame(rows)
    cmp_.to_csv(HERE / "E1_equal_access_old_vs_new.csv", index=False)
    d = E[E.day == 13][["mouse", "group", "PR_RL", "rewards", "rewards_first910", "censored", "censored_first910",
                        "quit_min", "quit_min_first910"]]
    d.to_csv(HERE / "E1_day13_both_windows.csv", index=False)
    ea_old = C_old[C_old.phase == "Equal Access"]
    ea_new = C_new[C_new.phase == "Equal Access"]
    pd.set_option("display.width", 220)
    print(cmp_.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    print(ea_old.to_string(index=False))
    print(ea_new.to_string(index=False))
    print(d.to_string(index=False))
    print("checks OK: original tables rebuilt exactly; rows without day 13 and the PR rows unchanged")


if __name__ == "__main__":
    main()
