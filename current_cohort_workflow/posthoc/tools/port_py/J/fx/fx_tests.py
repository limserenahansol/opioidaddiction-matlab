# PORT_SOURCE: analysis\posthoc\20261201\FXD\code\fx_tests.py sha256=55fc47f53b21de1bdc56a3aba988044fa100ae87bffa6dbc2212d03cde57f284 (agent G; unchanged); copied 2026-12-02 by agent J
# PORT NOTES (agent J, previous cohort): OUTCOMES = the previous cohort's columns of mouse_day_long_prev.csv
#   (licks/min = frame-sampled Lick_TTL in the first 780 s; pupil = frame mean in the first 780 s, all 14 mice);
#   phase_table / mouse_tests / lmm_rows unchanged (pairs = yoke families through fxd_common.pair_diffs).
r"""fx_tests.py (agent J copy) - mouse-level phase tables and exact tests. Mouse = the statistical unit.

phase_table(df, col, ...)   one value per mouse x phase (mean, or median, of that mouse's days in the phase)
mouse_tests(mp, man, ...)   per phase: Active vs Passive exact Mann-Whitney (6 vs 8: p >= 0.00067; 6 vs 7: 0.0012),
                            family-wise Active - median(Passive) exact signed-rank (6 families: p >= 0.031; 5: 0.0625);
                            per group: phase - Pre exact signed-rank (6 mice: p >= 0.031; 8: 0.0078; 7: 0.016);
                            Active vs Passive on the change from Pre (exact Mann-Whitney)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import fxd_common as C

OUTCOMES = {
    # name: (column, allowed days, phases in the group model, unit label, note)   PORT J: previous-cohort columns
    "PR_RL": ("PR_RL", list(range(3, 19)), ["Pre", "Post", "Withdrawal", "Re-exposure"], "RequirementLast",
              "PR = RequirementLast (rewards + 1), whole session (hand-stopped, 795-1026 s); Passive days 6-10 NaN (P09) -> "
              "During not in the group model"),
    "lpm_frame": ("lpm_frame", list(range(3, 19)), ["Pre", "Post", "Withdrawal", "Re-exposure"], "licks / min",
                  "frame-sampled Lick_TTL 0->1 (the previous cohort's published definition), first 780 s; "
                  "Passive days 6-10 NaN (P09) -> During not in the group model"),
    "pupil_frame": ("pupil_frame", list(range(3, 19)), C.PHASES, "pupil (px)",
                    "mean Diameter_px of the frame table (Step 02 run_009), first 780 s; all 14 mice (no whole-eye mice)"),
    "TI_s": ("TI_s", list(range(5, 19)), C.PHASES, "tail immersion latency (s)",
             "Immersion_Latency_s of the previous table, days 5-18 (Pre = day 5 only; day 8: 10 of 14 mice)"),
    "TST_pct": ("TST_pct", [5, 10, 13, 16, 18], C.PHASES, "TST % non-moving",
                "days 5 / 10 / 13 / 16 / 18 = one value per mouse-phase (previous hand / auto score as in run_009)"),
    "HOT_pct": ("HOT_pct", [5, 10, 13, 16, 18], C.PHASES, "hot plate % non-moving",
                "days 5 / 10 / 13 / 16 / 18 = one value per mouse-phase (hand score, whole video)"),
}


def select(df, col, days, exclude=(), pre_days=None, drop_sessions=()):
    d = df[df.day.isin(days) & ~df.day.isin(list(exclude))].copy()
    if pre_days is not None:
        d = d[~((d.phase == "Pre") & ~d.day.isin(pre_days))]
    for mk, dy in drop_sessions:
        d = d[~((d.mouse_key == mk) & (d.day == dy))]
    d = d[d.phase.notna()]
    d["y"] = d[col].astype(float)
    return d


def phase_table(d, agg="mean"):
    g = d.dropna(subset=["y"]).groupby(["mouse_key", "phase"])["y"]
    mp = (g.mean() if agg == "mean" else g.median()).unstack("phase")
    return mp.reindex(columns=[p for p in C.PHASES if p in mp.columns])


def mouse_tests(mp, man, phases=None, ref="Pre"):
    grp = dict(zip(man.mouse_key, man.group))
    phases = phases or list(mp.columns)
    rows = []
    for p in phases:
        if p not in mp.columns:
            continue
        a = [mp.loc[m, p] for m in mp.index if grp[m] == "Active" and np.isfinite(mp.loc[m, p])]
        b = [mp.loc[m, p] for m in mp.index if grp[m] == "Passive" and np.isfinite(mp.loc[m, p])]
        r = C.mwu_exact(a, b)
        pdiff = [x for _, x in C.pair_diffs(mp, p, man)]
        sr = C.signrank_exact(pdiff)
        rows.append({"test": "Active vs Passive", "phase": p, "group": "", "n_A": len(a), "n_P": len(b),
                     "mean_A": np.mean(a) if a else np.nan, "mean_P": np.mean(b) if b else np.nan,
                     "median_A": np.median(a) if a else np.nan, "median_P": np.median(b) if b else np.nan,
                     "p_MWU_exact": r["p"], "p_min_possible": r["p_min"],
                     "pairs_n": sr["n"], "pairs_A_gt_P": int(np.sum(np.asarray([x for x in pdiff if np.isfinite(x)]) > 0)),
                     "p_pairs_signrank": sr["p"], "p_pairs_min_possible": sr["p_min"]})
    if ref in mp.columns:
        for p in phases:
            if p == ref or p not in mp.columns:
                continue
            ch = mp[p] - mp[ref]
            for g in ("Active", "Passive"):
                v = [ch[m] for m in ch.index if grp[m] == g]
                sr = C.signrank_exact(v)
                fin = np.asarray([x for x in v if np.isfinite(x)])
                rows.append({"test": f"{p} - {ref} (within group)", "phase": p, "group": g, "n_A": len(fin) if g == "Active" else np.nan,
                             "n_P": len(fin) if g == "Passive" else np.nan,
                             "mean_A": fin.mean() if g == "Active" and len(fin) else np.nan,
                             "mean_P": fin.mean() if g == "Passive" and len(fin) else np.nan,
                             "median_A": np.median(fin) if g == "Active" and len(fin) else np.nan,
                             "median_P": np.median(fin) if g == "Passive" and len(fin) else np.nan,
                             "n_up": int((fin > 0).sum()), "p_signrank_exact": sr["p"], "p_min_possible": sr["p_min"]})
            a = [ch[m] for m in ch.index if grp[m] == "Active" and np.isfinite(ch[m])]
            b = [ch[m] for m in ch.index if grp[m] == "Passive" and np.isfinite(ch[m])]
            r = C.mwu_exact(a, b)
            rows.append({"test": f"Active vs Passive on {p} - {ref}", "phase": p, "group": "", "n_A": len(a), "n_P": len(b),
                         "mean_A": np.mean(a) if a else np.nan, "mean_P": np.mean(b) if b else np.nan,
                         "median_A": np.median(a) if a else np.nan, "median_P": np.median(b) if b else np.nan,
                         "p_MWU_exact": r["p"], "p_min_possible": r["p_min"]})
    return pd.DataFrame(rows)


def lmm_rows(job_id, d, phases):
    x = d[d.phase.isin(phases)].dropna(subset=["y"])
    return pd.DataFrame({"job_id": job_id, "mouse": x.mouse_key, "pair": x.pair_id, "group": x.group,
                         "phase": x.phase, "day": x.day, "y": x.y})
