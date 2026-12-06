# PORT 2026-12-01: NEW analysis file (not in PP; made 2026-12-02 by agent F). FX10 of the post-hoc plan.
r"""efa_split_half_fx10.py - FX10: split-half stability of the EFA addiction index for 8 mice.

The original (prepare_efa.evaluate_stability, used by pipeline_efa.py) draws random halves of n // 2 mice: 7 + 7 for
the previous 14 mice, 4 + 4 here. With 8 mice there are only C(8,4) / 2 = 35 different 4 + 4 splits, so the 200
random draws repeat them. This file reports, on the same scaled 8 x 18 delta matrix as pipeline_efa.py:
  a  the original: evaluate_stability(..., n_splits=200) (= pipeline_efa's METRIC stability) and n_splits=500
     (= visualize_efa's histogram)
  b  all 35 distinct 4 + 4 splits once each
  c  the 18 group-balanced splits (2 Active + 2 Passive in each half)
  d  a structure-free reference: every column permuted independently across mice (100 draws), then b again
Per split: mean over the 2 factors of |Spearman r| between the two halves' loadings (the original's statistic).
Output: <POSTHOC_PYD_OUT>\output\efa_fx10\ (efa_split_half_fx10.json, splits_all35.csv, null_colperm.csv)
"""
import itertools
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.decomposition import FactorAnalysis
from sklearn.preprocessing import RobustScaler

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import newcohort_paths_d as npth  # noqa: E402
from prepare_efa import load_mouse_level_data, evaluate_stability  # noqa: E402
import pipeline_efa  # noqa: E402

FEATURES = ['RequirementLast', 'lick_freq_per_min', 'bout_n', 'rew_n', 'rew_freq_per_min', 'Requirement_speed_per_min']
PAIRS = [('Post', 'Pre'), ('Re-exposure', 'Pre'), ('Withdrawal', 'Pre')]
N_FACTORS = 2


def scaled_matrix():
    """Steps 1-4 of pipeline_efa.run(), unchanged."""
    X_raw, mice, groups, col_names = load_mouse_level_data(features=FEATURES, delta_pairs=PAIRS)
    keep = np.mean(np.isnan(X_raw), axis=0) < 0.50
    X_raw = X_raw[:, keep]
    col_names = [c for c, k in zip(col_names, keep) if k]
    X = X_raw.copy()
    for j in range(X.shape[1]):
        m = np.isnan(X[:, j])
        if m.any():
            med = np.nanmedian(X[:, j])
            X[m, j] = med if np.isfinite(med) else 0.0
    return RobustScaler().fit_transform(X), mice, groups, col_names


def loadings_func(X_sub):
    f = FactorAnalysis(n_components=N_FACTORS, rotation='quartimax', random_state=42)
    f.fit(X_sub)
    return f.components_.T


def split_corr(X, ia, ib):
    try:
        La, Lb = loadings_func(X[list(ia)]), loadings_func(X[list(ib)])
    except Exception:
        return np.nan
    cs = []
    for f in range(La.shape[1]):
        r, _ = spearmanr(La[:, f], Lb[:, f])
        cs.append(abs(r) if np.isfinite(r) else 0.0)
    return float(np.mean(cs))


def all_splits(n):
    out = []
    for a in itertools.combinations(range(n), n // 2):
        if 0 not in a:            # each split once (half containing mouse 0 = 'a')
            continue
        b = tuple(i for i in range(n) if i not in a)
        out.append((a, b))
    return out


def main():
    warnings.filterwarnings("ignore")
    out = npth.OUTPUT / "efa_fx10"
    out.mkdir(parents=True, exist_ok=True)
    print(npth.describe())
    Xs, mice, groups, cols = scaled_matrix()
    n = len(mice)
    ref = pipeline_efa.run()            # the original pipeline (prints its METRIC lines)
    assert np.allclose(np.abs(ref['loadings']), np.abs(loadings_func(Xs))), "scaled matrix differs from pipeline_efa"
    print(f"\n{n} mice x {Xs.shape[1]} delta columns; groups {dict(pd.Series(groups).value_counts())}")
    s200, sd200, c200 = evaluate_stability(loadings_func, Xs, n_splits=200)
    s500, sd500, c500 = evaluate_stability(loadings_func, Xs, n_splits=500)
    sp = all_splits(n)
    rows = []
    for ia, ib in sp:
        ga, gb = groups[list(ia)], groups[list(ib)]
        rows.append(dict(half_a=" ".join(mice[list(ia)]), half_b=" ".join(mice[list(ib)]),
                         n_active_a=int(np.sum(ga == 'Active')), balanced=bool(np.sum(ga == 'Active') == n // 4),
                         split_corr=split_corr(Xs, ia, ib)))
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "splits_all35.csv", index=False)
    bal = tab[tab.balanced]
    tc, bc = tab['split_corr'], bal['split_corr']
    rng = np.random.default_rng(20261202)
    null = []
    for _ in range(100):
        Xp = np.column_stack([rng.permutation(Xs[:, j]) for j in range(Xs.shape[1])])
        null.append(float(np.nanmean([split_corr(Xp, ia, ib) for ia, ib in sp])))
    null = np.array(null)
    pd.DataFrame({'mean_corr_all35_colperm': null}).to_csv(out / "null_colperm.csv", index=False)
    res = dict(input=str(npth.FEATURES_CSV), n_mice=n, half=n // 2, n_columns=int(Xs.shape[1]),
               original_200=dict(mean=s200, sd=sd200, n_used=len(c200)),
               original_500=dict(mean=s500, sd=sd500, n_used=len(c500)),
               all35=dict(n=int(tc.notna().sum()), mean=float(tc.mean()), median=float(tc.median()),
                          min=float(tc.min()), max=float(tc.max())),
               balanced18=dict(n=int(bc.notna().sum()), mean=float(bc.mean()),
                               median=float(bc.median()), min=float(bc.min()), max=float(bc.max())),
               colperm_null_all35=dict(n=len(null), mean=float(null.mean()), q95=float(np.quantile(null, 0.95)),
                                       p_obs_vs_null=float((1 + np.sum(null >= tc.mean())) / (1 + len(null)))),
               previous_cohort_reference=dict(stability_7plus7=0.791, source="PP autoresearch README (200 splits)"),
               pipeline_efa=dict(stability=ref['stability'], var_explained=ref['var_explained'],
                                 quality=ref['quality_score'], n_high_loading=ref['n_high_loading']))
    with open(out / "efa_split_half_fx10.json", "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'input'}, indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
