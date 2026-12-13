r"""compute_B10.py - fix round 12-09 (statistics check, must_fix on slide B10 mRPE): the mouse-level test of the held-out
yoked-day fit, which the slide needs and which did not exist yet (XA1 reports only summed negLL and a count of mice).

Per Active mouse of the pooled XA1 fit (one cohort, 10 Active mice): d = held-out negLL on days 6-10 of a model minus
that of the 'no learning' model (negative = the model fits the unseen yoked days better). Test = the sealed within-group
rule (COMBINED\PI_ONE_COHORT_20261209\ANALYSIS_RULES.md 4.2: mouse = unit): exact two-sided Wilcoxon signed-rank over all
2^n sign patterns (stats_A.signrank_exact, copied unchanged from the one-cohort code) with the paired t beside it; counts
of better mice per cohort. EXPLORATORY.
v3 rule 10 (2026-12-11): the B10 figure draws these same per-mouse values in three panels (previous | new | both
cohorts, the pooled fit split by cohort), so the table also holds the same exact signed-rank inside each cohort
(p_signrank_prev, p_signrank_new) and the Benjamini-Hochberg adjusted p over the 7 models of each panel (p_bh, p_bh_prev,
p_bh_new: one question per panel - does a model fit the unseen days better than 'no learning').
Reads MRPE\XA1\xa1_heldout_negll.csv and xa1_days6to10.json (read only; the sums and counts must reproduce the json's
heldout_minus_null and n_mice_better_than_null before use). Writes tables_B\b10_heldout_mouse_tests.csv of this deck.
check_B.py re-computes every row with its own bit-mask enumeration.
Run: called by figs_B.py (b10); alone: <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 compute_B10.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stats_A as S  # noqa: E402  (sealed one-cohort functions, copied unchanged)

XA1 = S.PH / "MRPE" / "XA1"
OUT = HERE.parent / "tables_B"
COH = {"Dec2025": "prev", "Nov2026": "new"}


def bh(ps):
    """Benjamini-Hochberg adjusted p (step-up, monotone, capped at 1)"""
    ps = np.asarray(ps, float)
    n = len(ps)
    o = np.argsort(ps, kind="mergesort")
    adj = np.empty(n)
    run = 1.0
    for r in range(n - 1, -1, -1):
        run = min(run, ps[o[r]] * n / (r + 1))
        adj[o[r]] = run
    return adj


def main():
    X = pd.read_csv(XA1 / "xa1_heldout_negll.csv")
    xa = X[X.run == "pooled"]
    nl = xa[xa.model == "no learning"].set_index("mouse").heldout_negLL_days6_10
    J = json.loads((XA1 / "xa1_days6to10.json").read_text(encoding="utf-8"))["pooled"]
    rows = []
    for m in [mm for mm in xa.model.unique() if mm != "no learning"]:
        g = xa[xa.model == m].set_index("mouse")
        assert sorted(g.index) == sorted(nl.index) and len(g) == 10, m
        d = (g.heldout_negLL_days6_10 - nl.reindex(g.index)).round(9)
        coh = g.cohort.map(COH)
        assert coh.notna().all(), m
        sr = S.signrank_exact(d.values)
        ts = S.t_stats(d.values)
        r = dict(model=m, n=len(d), sum_d=float(d.sum()), mean_d=ts["mean"], ci_lo=ts["lo"], ci_hi=ts["hi"], t=ts["t"],
                 df=ts["df"], p_t=ts["p_t"], median_d=float(np.median(d)), k_better=int((d < 0).sum()),
                 k_worse=int((d > 0).sum()), p_signrank=sr["p"], p_signrank_floor=sr["p_min"])
        for c in ("prev", "new"):
            dc = d[coh == c]
            r[f"n_{c}"] = len(dc)
            r[f"k_better_{c}"] = int((dc < 0).sum())
            r[f"p_signrank_{c}"] = S.signrank_exact(dc.values)["p"]
        # reproduction of XA1's own summary before use
        assert abs(r["sum_d"] - J["heldout_minus_null"][m]) < 0.006, (m, r["sum_d"], J["heldout_minus_null"][m])
        assert r["k_better"] == J["n_mice_better_than_null"][m], m
        if m == "RPE":   # the mice the B10 notes name: the 2 worse new-cohort mice and the largest gain
            assert set(d[d > 0].index) == {"9669_black", "9670_green2"} and d.idxmin() == "9669_green2", d.to_dict()
        rows.append(r)
    T = pd.DataFrame(rows).sort_values("sum_d").reset_index(drop=True)
    assert T.model.iloc[0] == "today's outcome" and J["heldout_minus_best"]["today's outcome"] == 0
    for suf in ("", "_prev", "_new"):
        T[f"p_bh{suf}"] = bh(T[f"p_signrank{suf}"].to_numpy(float))
    OUT.mkdir(exist_ok=True)
    T.to_csv(OUT / "b10_heldout_mouse_tests.csv", index=False)
    print(f"b10_heldout_mouse_tests.csv: {len(T)} models")
    return T


if __name__ == "__main__":
    main()
