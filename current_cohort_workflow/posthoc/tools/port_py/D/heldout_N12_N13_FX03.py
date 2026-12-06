# PORT 2026-12-01: NEW analysis file (not in PP; made 2026-12-02 by agent F). Held-out tests N12 / N13 / FX03 of the
# post-hoc plan. Uses the ported PP functions unchanged where they exist (prepare_efa.load_mouse_level_data,
# run_all_classifiers.build_features / make_stacking_model / run_lomo_classifier, prepare.evaluate_classification).
r"""heldout_N12_N13_FX03.py - models fitted on the PREVIOUS cohort only (14 mice, frozen files), applied unchanged to
the 8 new mice. How: analysis\posthoc\20261201\PYD\heldout\HELDOUT_DECISIONS_20261202.md (fixed before running);
directions: analysis\posthoc\20261201\I01\predictions.md (2026-12-01, unchanged).

  N12   previous EFA (medians, RobustScaler, FA loadings, composite weights, 0-100 min / max) -> new-mouse addiction
        scores; Active > Passive one-sided exact Mann-Whitney (perfect separation p = 1 / 70); refit next to it
  N13   previous stacking decoders (period / substance / group; variants all / no_cum / no_nanind / no_shortcuts;
        primary no pupil, secondary + pupil_reward_peak) -> new mouse-days; permutation p (group: 70 balanced
        relabelings; period / substance: period-block relabelings); previous-cohort LOMO with the same preprocessing
  FX03  previous k-means (S10 design A: Step 10 5 features x days 4-5, 11-18) -> nearest-centroid cluster of each new
        mouse (descriptive); refit (Python, same design) + the MATLAB S10 port result next to it
Inputs (read only): previous features / pupil_reward_peak (BT original) / Step 10 reference table; new features
(newcohort_paths_d), new pupil_reward_peak (D1 port output), new Step 10 table (env POSTHOC_STEP10_TABLE, else
final\S10\out_step10_sens_excl6_10).
Output: <POSTHOC_PYD_OUT>\heldout\ (CSV + JSON + 3 figures).
  + previous-cohort LOMO (prevlomo) and new-cohort LOMO (newlomo) of every variant, incl. the Nov deck's period
        ablation without is_active (deck_no_nanind / deck_no_shortcuts)
usage: python -X utf8 heldout_N12_N13_FX03.py [--parts n12 n13 prevlomo newlomo fx03] [--jobs 12] [--n-mc 10000]
"""
import argparse
import itertools
import json
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ["PYTHONPATH"] = str(HERE) + os.pathsep + os.environ.get("PYTHONPATH", "")
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402
from sklearn.cluster import KMeans  # noqa: E402
from sklearn.decomposition import FactorAnalysis  # noqa: E402
from sklearn.preprocessing import LabelEncoder, RobustScaler, StandardScaler  # noqa: E402

import newcohort_paths_d as npth  # noqa: E402
import prepare  # noqa: E402
import prepare_efa as pe  # noqa: E402
from prepare import evaluate_classification, PERIOD_ORDER  # noqa: E402
import run_all_classifiers as rac  # noqa: E402
import run_all_classifiers_with_pupil as racp  # noqa: E402

assert npth.COHORT == "new", "run with POSTHOC_COHORT=new (the new cohort is the test set)"
PREV_FEAT = Path(r"<DRIVE_C>:\Data\PrevCohort_Dec2025_0910_0911_6099_6100\02_addiction_for_model_drive\addiction_for_model"
                 r"\run_009\figs\modules_5_to_11\stats\features_day_level.csv")
BT_OUT = Path(r"<DRIVE_C>:\Data\prev_cohort_reference\behavior_task_zip\behavior_task\autoresearch\output")
PREV_PUPIL = BT_OUT / "pupil_reward_peak.csv"            # original output (the prev-mode D1 port reproduces it)
BT_SCORES = BT_OUT / "addiction_scores.csv"
PREV_STEP10 = Path(r"<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\opioid_posthoc_portable\data\derived"
                   r"\reference_step10_pr_licking_mouse_by_day.csv")
S10_NEW_DIR = Path(os.environ.get("POSTHOC_S10_DIR") or npth.FINAL_DIR / "S10" / "out_step10_sens_excl6_10")
NEW_STEP10 = Path(os.environ.get("POSTHOC_STEP10_TABLE") or S10_NEW_DIR / "pr_licking_mouse_by_day.csv")
NEW_S10_CLUSTERS = S10_NEW_DIR / "pr_licking_trajectory_clusters.csv"
NEW_PUPIL = npth.OUTPUT / "pupil_reward_peak.csv"
OUT = npth.OUT_ROOT / "heldout"

EFA_FEATURES = ['RequirementLast', 'lick_freq_per_min', 'bout_n', 'rew_n', 'rew_freq_per_min',
                'Requirement_speed_per_min']
EFA_PAIRS = [('Post', 'Pre'), ('Re-exposure', 'Pre'), ('Withdrawal', 'Pre')]
VARIANTS = ['all', 'no_cum', 'no_nanind', 'no_shortcuts']
CUM = {'Requirement_cum', 'log_Requirement_cum', 'nan_Requirement_cum'}
MORPHINE = {'During', 'Post', 'Re-exposure'}
CLASSES = {'period': PERIOD_ORDER, 'substance': ['morphine', 'water'], 'group': ['Active', 'Passive']}
S10_FNS = ['pr_breakpoint', 'total_lick_count', 'mean_within_hz', 'mean_between_hz', 'mean_iti_lick_freq_hz']
S10_DAYS = [4, 5, 11, 12, 13, 14, 15, 16, 17, 18]          # days >= 4 without 6-10 (design A)


# ------------------------------------------------------------------------------------------------ data
def load_feat(path, cohort):
    df = pd.read_csv(path)
    df['mouse_key'] = df['mouse_key'].astype(str)
    df['Group'] = df['Group'].astype(str)
    df['Period'] = pd.Categorical(df['Period'], categories=PERIOD_ORDER, ordered=True)
    df['day_index'] = df['day_index'].astype(int)
    if cohort == 'new':
        npth.check_groups(df)
    return df


def substance_of(periods):
    return np.array(['morphine' if p in MORPHINE else 'water' for p in periods])


def labels_for(task, periods, groups):
    return {'period': np.asarray(periods).astype(str), 'substance': substance_of(np.asarray(periods).astype(str)),
            'group': np.asarray(groups).astype(str)}[task]


def mwu_greater(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    r = mannwhitneyu(a, b, alternative='greater', method='exact')
    auc = r.statistic / (len(a) * len(b))
    return dict(U=float(r.statistic), p_one_sided=float(r.pvalue), AUC=float(auc), rank_biserial=float(2 * auc - 1),
                n_active=len(a), n_passive=len(b))


def mwu_two(a, b):
    r = mannwhitneyu(np.asarray(a, float), np.asarray(b, float), alternative='two-sided', method='exact')
    return dict(U=float(r.statistic), p_two_sided=float(r.pvalue))


# ------------------------------------------------------------------------------------------------ N12
def efa_deltas(df):
    """prepare_efa.load_mouse_level_data on a given frame (the ported function, unchanged)."""
    orig = pe.load_day_level
    pe.load_day_level = lambda: df
    try:
        return pe.load_mouse_level_data(features=EFA_FEATURES, delta_pairs=EFA_PAIRS)
    finally:
        pe.load_day_level = orig


def efa_fit(X_raw):
    """pipeline_efa.run() steps 2-5 + generate_addiction_score composite / 0-100, keeping every fitted piece."""
    keep = np.mean(np.isnan(X_raw), axis=0) < 0.50
    X = X_raw[:, keep].copy()
    med = np.zeros(X.shape[1])
    for j in range(X.shape[1]):
        m = np.nanmedian(X[:, j])
        med[j] = m if np.isfinite(m) else 0.0
        X[np.isnan(X[:, j]), j] = med[j]
    scaler = RobustScaler().fit(X)
    Xs = scaler.transform(X)
    fa = FactorAnalysis(n_components=2, rotation='quartimax', random_state=42)
    scores = fa.fit_transform(Xs)
    var = np.var(scores, axis=0)
    w = var / np.sum(var)
    comp = w[0] * scores[:, 0] + w[1] * scores[:, 1]
    cmin, cmax = comp.min(), comp.max()
    return dict(keep=keep, med=med, scaler=scaler, fa=fa, w=w, cmin=cmin, cmax=cmax, scores=scores, comp=comp,
                norm=(comp - cmin) / (cmax - cmin) * 100)


def efa_apply(mdl, X_raw):
    X = X_raw[:, mdl['keep']].copy()
    for j in range(X.shape[1]):
        X[np.isnan(X[:, j]), j] = mdl['med'][j]
    s = mdl['fa'].transform(mdl['scaler'].transform(X))
    comp = mdl['w'][0] * s[:, 0] + mdl['w'][1] * s[:, 1]
    return s, comp, (comp - mdl['cmin']) / (mdl['cmax'] - mdl['cmin']) * 100


def part_n12(prev, new, res):
    print("\n=== N12: previous-cohort EFA weights -> new-mouse addiction scores")
    Xp, mp, gp, cols = efa_deltas(prev)
    Xn, mn, gn, cols_n = efa_deltas(new)
    assert cols == cols_n
    mdl = efa_fit(Xp)
    bt = pd.read_csv(BT_SCORES).set_index('mouse')
    chk = float(np.max(np.abs(bt.loc[mp, 'addiction_score_0to100'].values - np.round(mdl['norm'], 1))))
    print(f"  check: previous refit vs the original addiction_scores.csv (BT): max |diff| = {chk:.3f} (0-100 scale)")
    s, comp, norm = efa_apply(mdl, Xn)
    ref = efa_fit(Xn)                                   # refit on the 8 new mice alone (= the D7 port)
    d7 = npth.OUTPUT / "addiction_scores.csv"
    d7chk = None
    if d7.exists():
        t = pd.read_csv(d7).set_index('mouse')
        d7chk = float(np.max(np.abs(t.loc[mn, 'addiction_score_0to100'].values - np.round(ref['norm'], 1))))
        print(f"  check: refit here vs the D7 port output addiction_scores.csv: max |diff| = {d7chk:.3f}")
    tab = pd.DataFrame(dict(mouse_key=mn, group=gn, heldout_F1=s[:, 0], heldout_F2=s[:, 1], heldout_composite=comp,
                            heldout_score_0to100=norm, refit_F1=ref['scores'][:, 0], refit_F2=ref['scores'][:, 1],
                            refit_score_0to100=ref['norm']))
    tab = tab.sort_values('heldout_score_0to100', ascending=False)
    tab.to_csv(OUT / "N12_heldout_addiction_scores.csv", index=False)
    prev_tab = pd.DataFrame(dict(mouse_key=mp, group=gp, F1=mdl['scores'][:, 0], F2=mdl['scores'][:, 1],
                                 score_0to100=mdl['norm']))
    prev_tab.to_csv(OUT / "N12_previous_fit_scores.csv", index=False)
    a, p = tab[tab.group == 'Active'], tab[tab.group == 'Passive']
    test = mwu_greater(a.heldout_score_0to100, p.heldout_score_0to100)
    refit_test = {**mwu_greater(a.refit_score_0to100, p.refit_score_0to100),
                  'p_two_sided': mwu_two(a.refit_score_0to100, p.refit_score_0to100)['p_two_sided']}
    f_tests = {f: mwu_greater(a[f], p[f]) for f in ('heldout_F1', 'heldout_F2', 'refit_F1', 'refit_F2')}
    loads = pd.DataFrame(mdl['fa'].components_.T, index=[c for c, k in zip(cols, mdl['keep']) if k],
                         columns=['F1', 'F2'])
    loads_ref = pd.DataFrame(ref['fa'].components_.T, index=[c for c, k in zip(cols, ref['keep']) if k],
                             columns=['F1_refit', 'F2_refit'])
    loads.join(loads_ref).to_csv(OUT / "N12_loadings_previous_vs_refit.csv")
    res['N12'] = dict(check_prev_refit_vs_BT_max_absdiff=chk, check_refit_vs_D7=d7chk,
                      prev_weights=mdl['w'].tolist(), prev_composite_min_max=[float(mdl['cmin']), float(mdl['cmax'])],
                      prev_scores_active_median=float(np.median(mdl['norm'][gp == 'Active'])),
                      prev_scores_passive_median=float(np.median(mdl['norm'][gp == 'Passive'])),
                      heldout_active_median=float(a.heldout_score_0to100.median()),
                      heldout_passive_median=float(p.heldout_score_0to100.median()),
                      heldout_median_difference=float(a.heldout_score_0to100.median() - p.heldout_score_0to100.median()),
                      heldout_test=test, refit_weights=ref['w'].tolist(),
                      refit_active_median=float(a.refit_score_0to100.median()),
                      refit_passive_median=float(p.refit_score_0to100.median()), refit_test=refit_test,
                      factor_tests_descriptive=f_tests, per_mouse=tab.round(4).to_dict('records'),
                      new_columns_kept=int(mdl['keep'].sum()), n_new_nan_cells=int(np.isnan(Xn[:, mdl['keep']]).sum()))
    print(tab.round(2).to_string(index=False))
    print(f"  held-out: Active median {a.heldout_score_0to100.median():.1f} vs Passive {p.heldout_score_0to100.median():.1f}; "
          f"U = {test['U']:.0f}, one-sided exact p = {test['p_one_sided']:.4f}, AUC = {test['AUC']:.3f}")
    print(f"  refit:    Active median {a.refit_score_0to100.median():.1f} vs Passive {p.refit_score_0to100.median():.1f}; "
          f"U = {refit_test['U']:.0f}, one-sided p = {refit_test['p_one_sided']:.4f}, two-sided p = {refit_test['p_two_sided']:.4f}")
    # figure
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, col, title in ((axes[0], 'heldout_score_0to100', 'Held-out (previous-cohort EFA, frozen)'),
                           (axes[1], 'refit_score_0to100', 'Refit on the 8 new mice')):
        for k, (g, c) in enumerate((('Active', '#E53935'), ('Passive', '#1E88E5'))):
            v = tab[tab.group == g]
            ax.scatter(np.full(len(v), k) + np.linspace(-0.08, 0.08, len(v)), v[col], s=70, color=c, edgecolor='k', zorder=3)
            for _, r in v.iterrows():
                ax.annotate(r.mouse_key, (k + 0.1, r[col]), fontsize=7, va='center')
            ax.hlines(v[col].median(), k - 0.25, k + 0.25, color=c, lw=2)
        tt = test if col.startswith('heldout') else refit_test
        ax.set_xticks([0, 1], ['Active (n=4)', 'Passive (n=4)'])
        ax.set_xlim(-0.5, 1.9)
        ax.set_ylabel('addiction score (previous 0-100 scale)' if col.startswith('heldout') else 'addiction score 0-100')
        ax.set_title(f"{title}\nU = {tt['U']:.0f}, one-sided exact p = {tt['p_one_sided']:.3f}", fontsize=10)
        ax.grid(axis='y', alpha=0.2)
    fig.suptitle('N12: EFA addiction score of the new mice (mouse = unit)', fontweight='bold')
    fig.tight_layout()
    fig.savefig(OUT / "N12_heldout_addiction_scores.png", dpi=160)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------ N13
def build_like(df, feat_names, groups):
    """The same columns, in the same order, as build_features made for the previous cohort."""
    cols = []
    for f in feat_names:
        if f == 'is_active':
            cols.append((np.asarray(groups) == 'Active').astype(float))
        elif f.startswith('nan_'):
            base = f[4:]
            cols.append(np.isnan((np.asarray(groups) == 'Active').astype(float)) if base == 'is_active'
                        else np.isnan(df[base].values.astype(float)).astype(float))
        elif f.startswith('log_'):
            cols.append(np.log1p(np.abs(df[f[4:]].values.astype(float))))
        else:
            cols.append(df[f].values.astype(float))
    return np.column_stack(cols)


def variant_cols(feat_names, variant, task):
    drop = set()
    if task == 'group' or variant.startswith('deck_'):
        drop |= {'is_active', 'nan_is_active'}
    if variant in ('no_cum', 'no_shortcuts', 'deck_no_shortcuts'):
        drop |= CUM
    if variant in ('no_nanind', 'no_shortcuts', 'deck_no_nanind', 'deck_no_shortcuts'):
        drop |= {f for f in feat_names if f.startswith('nan_')}
    return [i for i, f in enumerate(feat_names) if f not in drop]


# The Nov-deck period / substance ablation also left is_active out (checked 2026-12-02 on the previous cohort, + pupil,
# unmasked: no nan_* and no is_active = 0.8839, + no Requirement_cum = 0.7837 = the deck's 0.884 / 0.784; with
# is_active kept 0.9286 / 0.7946). For the group task these two equal no_nanind / no_shortcuts.
DECK_VARIANTS = ['deck_no_nanind', 'deck_no_shortcuts']


def variant_tasks():
    out = [(v, t) for v in VARIANTS for t in ('period', 'substance', 'group')]
    return out + [(v, t) for v in DECK_VARIANTS for t in ('period', 'substance')]


def fit_full(X, y):
    """run_lomo_classifier's per-fold procedure with train = all previous mice."""
    med = np.nanmedian(X, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    Xi = np.where(np.isnan(X), med, X)
    sc = StandardScaler().fit(Xi)
    mdl = rac.make_stacking_model()
    mdl.fit(sc.transform(Xi), y)
    return med, sc, mdl


def predict_full(fitted, Xn):
    med, sc, mdl = fitted
    Xi = np.where(np.isnan(Xn), med, Xn)
    Z = sc.transform(Xi)
    return mdl.predict(Z), mdl.predict_proba(Z)


def per_mouse_acc(y_true, y_pred, mk):
    return float(np.mean([np.mean(y_true[mk == m] == y_pred[mk == m]) for m in np.unique(mk)]))


def block_perm_labels(periods, mk, perm_by_mouse):
    out = periods.copy()
    for m, perm in perm_by_mouse.items():
        idx = mk == m
        out[idx] = [perm[p] for p in periods[idx]]
    return out


def _fit_predict(Xp, yp, Xn):
    f = fit_full(Xp, yp)
    return predict_full(f, Xn)


def _lomo(X, y, mk):
    y_pred, _ = rac.run_lomo_classifier(X, y, mk, rac.make_stacking_model)
    r = evaluate_classification(y, y_pred, mk)
    return r['per_mouse_acc'], r['accuracy']


def part_n13(prev_m, new_m, prev_raw, res, jobs, n_mc):
    from joblib import Parallel, delayed
    print("\n=== N13: previous-cohort decoders -> new mouse-days")
    out_rows, per_mouse_rows, perm_rows, pred_rows = [], [], [], []
    new_mk = new_m['mouse_key'].values.astype(str)
    new_g = new_m['Group'].values.astype(str)
    new_per = new_m['Period'].values.astype(str)
    mice = np.unique(new_mk)
    gmouse = {m: new_g[new_mk == m][0] for m in mice}
    true_active = {m for m in mice if gmouse[m] == 'Active'}
    configs = {}
    # feature sets: primary = run_all_classifiers.build_features; secondary = + pupil_reward_peak
    Xp, mkp, gp, pp, dp, fnp = rac.build_features(prev_m)
    Xn = build_like(new_m, fnp, new_g)
    chk = build_like(prev_m, fnp, gp)
    assert np.array_equal(np.isnan(chk), np.isnan(Xp)) and np.allclose(np.nan_to_num(chk), np.nan_to_num(Xp))
    configs['nopupil'] = (Xp, fnp, Xn, prev_m, new_m)
    pupil_p = pd.read_csv(PREV_PUPIL)
    pupil_n = pd.read_csv(NEW_PUPIL)
    prev_pu = prev_m.merge(pupil_p[['mouse_key', 'day_index', 'pupil_reward_peak']].assign(
        mouse_key=lambda d: d.mouse_key.astype(str)), on=['mouse_key', 'day_index'], how='left')
    new_pu = new_m.merge(pupil_n[['mouse_key', 'day_index', 'pupil_reward_peak']].assign(
        mouse_key=lambda d: d.mouse_key.astype(str)), on=['mouse_key', 'day_index'], how='left')
    assert len(prev_pu) == len(prev_m) and len(new_pu) == len(new_m)
    Xpu, _, gpu, _, _, fnpu = racp.build_features(prev_pu)
    Xnu = build_like(new_pu, fnpu, new_pu['Group'].values.astype(str))
    configs['pupil'] = (Xpu, fnpu, Xnu, prev_pu, new_pu)
    res['N13'] = dict(new_feature_scale_note={}, configs={})
    # cohort scale check (non-During rows, medians of the raw features)
    sc_rows = []
    for f in [c for c in prepare.ALL_CANDIDATE_FEATURES if c in prev_m.columns]:
        a = prev_m.loc[prev_m.Period != 'During', f].median()
        b = new_m.loc[new_m.Period != 'During', f].median()
        sc_rows.append(dict(feature=f, prev_median=a, new_median=b, ratio_new_over_prev=(b / a) if a else np.nan))
    pd.DataFrame(sc_rows).to_csv(OUT / "N13_feature_scale_prev_vs_new.csv", index=False)
    t0 = time.time()
    jobs_list = []
    for cfg in ('nopupil', 'pupil'):
        Xp_, fn_, Xn_, pm_, nm_ = configs[cfg]
        for v, task in variant_tasks():
            cols = variant_cols(fn_, v, task)
            le = LabelEncoder().fit(CLASSES[task])
            yp = le.transform(labels_for(task, pm_['Period'].values, pm_['Group'].values))
            jobs_list.append((cfg, v, task, cols, le, yp))
    fits = Parallel(n_jobs=jobs, backend="loky")(
        delayed(_fit_predict)(configs[c][0][:, cols], yp, configs[c][2][:, cols]) for c, v, task, cols, le, yp in jobs_list)
    print(f"  {len(fits)} previous-cohort fits done [{time.time() - t0:.0f} s]", flush=True)
    rng = np.random.default_rng(20261202)
    mc_perms = [{m: dict(zip(PERIOD_ORDER, rng.permutation(PERIOD_ORDER))) for m in mice} for _ in range(n_mc)]
    consistent = [dict(zip(PERIOD_ORDER, p)) for p in itertools.permutations(PERIOD_ORDER)]
    combos = list(itertools.combinations(mice, 4))
    for (cfg, v, task, cols, le, yp), (pred_i, proba) in zip(jobs_list, fits):
        pred = le.inverse_transform(pred_i)
        y_true = labels_for(task, new_per, new_g)
        r = evaluate_classification(y_true, pred, new_mk)
        rec = dict(config=cfg, variant=v, task=task, n_features=len(cols), per_mouse_acc=r['per_mouse_acc'],
                   accuracy=r['accuracy'], f1_macro=r['f1_macro'])
        for p in PERIOD_ORDER:
            s = new_per == p
            rec[f'acc_{p}'] = float(np.mean(pred[s] == y_true[s]))
        if task == 'group':
            stats = []
            for act in combos:
                yt = np.array(['Active' if m in act else 'Passive' for m in new_mk])
                stats.append(per_mouse_acc(yt, pred, new_mk))
            stats = np.array(stats)
            rec['perm_p_exact_70'] = float(np.mean(stats >= r['per_mouse_acc'] - 1e-12))
            pa = proba[:, list(le.classes_).index('Active')]
            mp = {m: float(np.mean(pa[new_mk == m])) for m in mice}
            t = mwu_greater([mp[m] for m in mice if gmouse[m] == 'Active'], [mp[m] for m in mice if gmouse[m] == 'Passive'])
            rec.update(meanPActive_U=t['U'], meanPActive_p_one_sided=t['p_one_sided'], meanPActive_AUC=t['AUC'])
            nond = new_per != 'During'
            rec['acc_without_During'] = float(np.mean(pred[nond] == y_true[nond]))
            rec['per_mouse_acc_without_During'] = per_mouse_acc(y_true[nond], pred[nond], new_mk[nond])
            # the During rows carry the Passive missing-value pattern (NaN indicators, or the median-imputed block
            # when they are dropped), so the same mouse-level test without them:
            mp_nd = {m: float(np.mean(pa[(new_mk == m) & nond])) for m in mice}
            t2 = mwu_greater([mp_nd[m] for m in mice if gmouse[m] == 'Active'],
                             [mp_nd[m] for m in mice if gmouse[m] == 'Passive'])
            rec.update(meanPActive_noDuring_U=t2['U'], meanPActive_noDuring_p_one_sided=t2['p_one_sided'],
                       meanPActive_noDuring_AUC=t2['AUC'])
            for m in mice:
                s = new_mk == m
                d = dict(config=cfg, variant=v, mouse_key=m, group=gmouse[m], mean_P_Active=mp[m],
                         mean_P_Active_without_During=mp_nd[m],
                         frac_days_pred_Active=float(np.mean(pred[s] == 'Active')),
                         acc=float(np.mean(pred[s] == y_true[s])))
                for p in PERIOD_ORDER:
                    s2 = s & (new_per == p)
                    d[f'acc_{p}'] = float(np.mean(pred[s2] == y_true[s2])) if s2.any() else np.nan
                per_mouse_rows.append(d)
        else:
            obs = r['per_mouse_acc']
            cons = []
            for perm in consistent:
                yt = labels_for(task, np.array([perm[p] for p in new_per]), new_g)
                cons.append(per_mouse_acc(yt, pred, new_mk))
            cons = np.array(cons)
            mc = []
            for pm in mc_perms:
                yt = labels_for(task, block_perm_labels(new_per, new_mk, pm), new_g)
                mc.append(per_mouse_acc(yt, pred, new_mk))
            mc = np.array(mc)
            rec['perm_p_consistent_120'] = float(np.mean(cons >= obs - 1e-12))
            rec['perm_p_mc_per_mouse'] = float((1 + np.sum(mc >= obs - 1e-12)) / (1 + len(mc)))
            rec['perm_null_mc_mean'] = float(mc.mean())
            rec['guess_most_common'] = float(pd.Series(y_true).value_counts(normalize=True).iloc[0])
        for m in mice:
            s = new_mk == m
            pred_rows.append(dict(config=cfg, variant=v, task=task, mouse_key=m, group=gmouse[m],
                                  acc=float(np.mean(pred[s] == y_true[s]))))
        out_rows.append(rec)
        print(f"  {cfg:7s} {v:12s} {task:9s} per_mouse_acc {r['per_mouse_acc']:.3f}  acc {r['accuracy']:.3f}  " +
              (f"perm p(70) {rec['perm_p_exact_70']:.4f}; meanP(Active) U {rec['meanPActive_U']:.0f} p {rec['meanPActive_p_one_sided']:.4f}; "
               f"acc w/o During {rec['acc_without_During']:.3f}; meanP(Active) w/o During U {rec['meanPActive_noDuring_U']:.0f} "
               f"p {rec['meanPActive_noDuring_p_one_sided']:.4f}" if task == 'group' else
               f"perm p consistent {rec['perm_p_consistent_120']:.4f} / per-mouse MC {rec['perm_p_mc_per_mouse']:.4f}"),
              flush=True)
    summary = pd.DataFrame(out_rows)
    summary.to_csv(OUT / "N13_heldout_decoders.csv", index=False)
    pd.DataFrame(per_mouse_rows).to_csv(OUT / "N13_heldout_group_per_mouse.csv", index=False)
    pd.DataFrame(pred_rows).to_csv(OUT / "N13_heldout_per_mouse_accuracy.csv", index=False)
    res['N13']['summary'] = summary.round(4).to_dict('records')
    # sensitivity: previous model fitted on its UNMASKED file (no pupil, group + period, variants all / no_shortcuts)
    sens = []
    Xr, _, gr, prr, _, fnr = rac.build_features(prev_raw)
    Xnr = build_like(new_m, fnr, new_g)
    for v in ('all', 'no_cum', 'no_shortcuts'):
        for task in ('group', 'period'):
            cols = variant_cols(fnr, v, task)
            le = LabelEncoder().fit(CLASSES[task])
            yp = le.transform(labels_for(task, prev_raw['Period'].values, prev_raw['Group'].values))
            pred_i, proba = _fit_predict(Xr[:, cols], yp, Xnr[:, cols])
            pred = le.inverse_transform(pred_i)
            y_true = labels_for(task, new_per, new_g)
            sens.append(dict(variant=v, task=task, per_mouse_acc=per_mouse_acc(y_true, pred, new_mk),
                             n_features=len(cols), note='previous model fitted on its unmasked file'))
    pd.DataFrame(sens).to_csv(OUT / "N13_sensitivity_prev_unmasked.csv", index=False)
    res['N13']['sensitivity_prev_unmasked'] = sens
    print("  sensitivity (previous model from its unmasked file):", [(s['variant'], s['task'], round(s['per_mouse_acc'], 3)) for s in sens])
    # figure: group per-mouse mean P(Active), primary config
    pm = pd.DataFrame(per_mouse_rows)
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.5), sharey=True)
    for ax, v in zip(axes, VARIANTS):
        d = pm[(pm.config == 'nopupil') & (pm.variant == v)]
        for k, (g, c) in enumerate((('Active', '#E53935'), ('Passive', '#1E88E5'))):
            dd = d[d.group == g]
            ax.scatter(np.full(len(dd), k) + np.linspace(-0.08, 0.08, len(dd)), dd.mean_P_Active, s=60, color=c,
                       edgecolor='k', zorder=3)
        rr = summary[(summary.config == 'nopupil') & (summary.variant == v) & (summary.task == 'group')].iloc[0]
        ax.axhline(0.5, color='gray', ls='--', lw=1)
        ax.set_xticks([0, 1], ['Active', 'Passive'])
        ax.set_title(f"{v}\nper-mouse acc {rr.per_mouse_acc:.2f}, perm p {rr.perm_p_exact_70:.3f}\n"
                     f"mean P(Active): U {rr.meanPActive_U:.0f}, p {rr.meanPActive_p_one_sided:.3f}", fontsize=9)
    axes[0].set_ylabel('mean P(Active) over the 16 days')
    fig.suptitle('N13: previous-cohort group decoder applied to the 8 new mice (no pupil)', fontweight='bold')
    fig.tight_layout()
    fig.savefig(OUT / "N13_heldout_group_decoder.png", dpi=160)
    plt.close(fig)


def part_prevlomo(prev_m, prev_raw, res, jobs):
    """The previous cohort's own LOMO (14 folds) with the same preprocessing, next to the held-out numbers."""
    from joblib import Parallel, delayed
    print("\n=== previous-cohort LOMO (reference for N13)")
    pupil_p = pd.read_csv(PREV_PUPIL)
    rows, jl = [], []
    for data_name, dfx in (('masked', prev_m), ('unmasked', prev_raw)):
        for cfg in ('nopupil', 'pupil'):
            d = dfx if cfg == 'nopupil' else dfx.merge(pupil_p[['mouse_key', 'day_index', 'pupil_reward_peak']].assign(
                mouse_key=lambda t: t.mouse_key.astype(str)), on=['mouse_key', 'day_index'], how='left')
            X, mk, g, per, _, fn = (rac.build_features(d) if cfg == 'nopupil' else racp.build_features(d))
            for v, task in [vt for vt in variant_tasks() if vt[1] in ('period', 'group')]:
                cols = variant_cols(fn, v, task)
                le = LabelEncoder().fit(CLASSES[task])
                y = le.transform(labels_for(task, per, g))
                jl.append((data_name, cfg, v, task, X[:, cols], y, np.asarray(mk).astype(str)))
    t0 = time.time()
    out = Parallel(n_jobs=jobs, backend="loky")(delayed(_lomo)(X, y, mk) for _, _, _, _, X, y, mk in jl)
    for (dn, cfg, v, task, X, y, mk), (pma, acc) in zip(jl, out):
        rows.append(dict(data=dn, config=cfg, variant=v, task=task, n_features=X.shape[1], per_mouse_acc=pma,
                         accuracy=acc))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "N13_previous_cohort_LOMO_reference.csv", index=False)
    res['prev_LOMO'] = t.round(4).to_dict('records')
    print(t.round(4).to_string(index=False))
    print(f"  [{time.time() - t0:.0f} s]  deck N13 reference (previous, + pupil, unmasked): all 0.93 / 0.81; "
          f"ablation 0.884 / 0.797 then 0.784 / 0.699 (period / group)")


def part_newlomo(new_m, res, jobs):
    """The new cohort's own LOMO (8 folds), every variant incl. the deck ones, observed only (the permutation tests
    of the 4 main variants are in decoder_permutation_fx.py; this also cross-checks its observed values)."""
    from joblib import Parallel, delayed
    print("\n=== new-cohort LOMO refit, all variants (observed)")
    X, mk, g, per, _, fn = rac.build_features(new_m)
    jl = []
    for v, task in variant_tasks():
        cols = variant_cols(fn, v, task)
        le = LabelEncoder().fit(CLASSES[task])
        jl.append((v, task, X[:, cols], le.transform(labels_for(task, per, g)), np.asarray(mk).astype(str)))
    out = Parallel(n_jobs=jobs, backend="loky")(delayed(_lomo)(Xv, y, m) for _, _, Xv, y, m in jl)
    t = pd.DataFrame([dict(variant=v, task=task, n_features=Xv.shape[1], per_mouse_acc=pma, accuracy=acc)
                      for (v, task, Xv, _, _), (pma, acc) in zip(jl, out)])
    t.to_csv(OUT / "N13_new_cohort_LOMO_refit_all_variants.csv", index=False)
    res['new_LOMO'] = t.round(4).to_dict('records')
    print(t.round(4).to_string(index=False))


# ------------------------------------------------------------------------------------------------ FX03
def s10_matrix(tab, mice=None):
    tab = tab.copy()
    tab['mouse_key'] = tab['mouse_key'].astype(str)
    mks = list(dict.fromkeys(tab['mouse_key'])) if mice is None else list(mice)
    X = np.full((len(mks), len(S10_FNS) * len(S10_DAYS)), np.nan)
    for i, m in enumerate(mks):
        sub = tab[tab.mouse_key == m]
        for t, d in enumerate(S10_DAYS):
            r = sub[np.abs(sub.day_index.astype(float) - d) < 1e-9]
            for k, f in enumerate(S10_FNS):
                if len(r) and f in r:
                    v = r[f].astype(float).values
                    X[i, k * len(S10_DAYS) + t] = np.nanmean(v) if np.isfinite(v).any() else np.nan
    labs = [f"{f}_d{d}" for f in S10_FNS for d in S10_DAYS]
    return X, mks, labs


def s10_prep_fit(X):
    """pr_step10_impute_col_means + pr_step10_zrows (MATLAB S10), keeping the fitted pieces."""
    mu0 = np.array([np.nanmean(X[:, c]) if np.isfinite(X[:, c]).any() else 0.0 for c in range(X.shape[1])])
    Xi = np.where(np.isfinite(X), X, mu0)
    v = np.var(Xi, axis=0, ddof=1)
    keep = v >= 1e-12
    Xk = Xi[:, keep]
    mu, sd = Xk.mean(axis=0), Xk.std(axis=0, ddof=1)
    Z = (Xk - mu) / (sd + np.finfo(float).eps)
    Z[~np.isfinite(Z)] = 0
    return Z, dict(mu0=mu0, keep=keep, mu=mu, sd=sd)


def s10_prep_apply(X, p):
    Xi = np.where(np.isfinite(X), X, p['mu0'])
    Z = (Xi[:, p['keep']] - p['mu']) / (p['sd'] + np.finfo(float).eps)
    Z[~np.isfinite(Z)] = 0
    return Z


def kmeans_fit(Z, seed):
    return KMeans(n_clusters=2, n_init=30, max_iter=2000, init='k-means++', random_state=seed).fit(Z)


def part_fx03(res):
    print("\n=== FX03: previous-cohort k-means (S10 design A) -> new mice")
    prev_tab = pd.read_csv(PREV_STEP10)
    new_tab = pd.read_csv(NEW_STEP10)
    prev_groups = pd.read_csv(PREV_FEAT).groupby('mouse_key')['Group'].first().astype(str).to_dict()
    Xp, mp, labs = s10_matrix(prev_tab)
    Xn, mn, _ = s10_matrix(new_tab, mice=sorted(npth.GROUP_OF))
    gp = np.array([prev_groups[m] for m in mp])
    gn = np.array([npth.GROUP_OF[m] for m in mn])
    Zp, prep = s10_prep_fit(Xp)
    # stability over 50 seeds (the checklist: Dec-2025 K = 2 split 14/14 correctly, 50/50 seeds)
    parts, correct = [], []
    for seed in range(50):
        km = kmeans_fit(Zp, seed)
        lab = km.labels_
        maj = {c: pd.Series(gp[lab == c]).value_counts().idxmax() for c in np.unique(lab)}
        correct.append(int(np.sum(np.array([maj[c] for c in lab]) == gp)))
        parts.append(frozenset(frozenset(np.where(lab == c)[0]) for c in np.unique(lab)))
    n_partitions = len(set(parts))
    km = kmeans_fit(Zp, 0)
    lab = km.labels_
    maj = {c: pd.Series(gp[lab == c]).value_counts().idxmax() for c in (0, 1)}
    pr_cols = [i for i, l in enumerate(np.array(labs)[prep['keep']]) if l.startswith('pr_breakpoint_d') and
               int(l.split('_d')[-1]) in (11, 12, 13, 17, 18)]
    hm = int(np.argmax([km.cluster_centers_[c, pr_cols].mean() for c in (0, 1)]))
    Zn = s10_prep_apply(Xn, prep)
    dist = np.linalg.norm(Zn[:, None, :] - km.cluster_centers_[None, :, :], axis=2)
    assign = dist.argmin(axis=1)
    # refit on the 8 new mice (same design)
    Zr, _ = s10_prep_fit(Xn)
    kr = kmeans_fit(Zr, 0)
    rparts = len({frozenset(frozenset(np.where(kmeans_fit(Zr, s).labels_ == c)[0]) for c in (0, 1)) for s in range(50)})
    rmaj = {c: pd.Series(gn[kr.labels_ == c]).value_counts().idxmax() for c in (0, 1)}
    matlab = pd.read_csv(NEW_S10_CLUSTERS) if NEW_S10_CLUSTERS.exists() else None
    tab = pd.DataFrame(dict(mouse_key=mn, group=gn, prev_cluster=assign,
                            prev_cluster_mapped_group=[maj[c] for c in assign],
                            in_high_motivation_cluster=(assign == hm),
                            dist_to_prev_cluster0=dist[:, 0], dist_to_prev_cluster1=dist[:, 1],
                            refit_cluster=kr.labels_, refit_cluster_majority_group=[rmaj[c] for c in kr.labels_],
                            n_missing_cells=np.isnan(Xn).sum(axis=1)))
    if matlab is not None:
        mm = matlab.set_index(matlab.mouse_key.astype(str))['trajectory_phenotype_cluster'].to_dict()
        tab['matlab_S10_refit_cluster'] = [mm.get(m) for m in mn]
    tab.to_csv(OUT / "FX03_heldout_kmeans.csv", index=False)
    prev_out = pd.DataFrame(dict(mouse_key=mp, group=gp, cluster=lab, n_missing_cells=np.isnan(Xp).sum(axis=1)))
    prev_out.to_csv(OUT / "FX03_previous_kmeans_fit.csv", index=False)
    feat_shift = []
    for k, f in enumerate(S10_FNS):
        blk = slice(k * len(S10_DAYS), (k + 1) * len(S10_DAYS))
        feat_shift.append(dict(feature=f, prev_mean=float(np.nanmean(Xp[:, blk])), new_mean=float(np.nanmean(Xn[:, blk]))))
    pd.DataFrame(feat_shift).to_csv(OUT / "FX03_feature_shift_prev_vs_new.csv", index=False)
    n_act_hm = int(np.sum((assign == hm) & (gn == 'Active')))
    n_pas_hm = int(np.sum((assign == hm) & (gn == 'Passive')))
    res['FX03'] = dict(prev_seeds_correct_14=[int(c) for c in correct], prev_n_distinct_partitions_50_seeds=n_partitions,
                       prev_cluster_majority=maj, prev_cluster_sizes=[int(np.sum(lab == c)) for c in (0, 1)],
                       prev_cluster_group_table={int(c): pd.Series(gp[lab == c]).value_counts().to_dict() for c in (0, 1)},
                       high_motivation_cluster=hm, high_motivation_cluster_majority=maj[hm],
                       new_active_in_high_motivation=n_act_hm, new_passive_in_high_motivation=n_pas_hm,
                       new_assignment=tab.round(3).to_dict('records'), refit_n_distinct_partitions_50_seeds=rparts,
                       refit_cluster_group_table={int(c): pd.Series(gn[kr.labels_ == c]).value_counts().to_dict() for c in (0, 1)},
                       n_columns_used=int(prep['keep'].sum()), feature_shift=feat_shift)
    print(f"  previous fit: {[int(np.sum(lab == c)) for c in (0, 1)]} mice per cluster, majority {maj}; "
          f"correct over 50 seeds: min {min(correct)} / 14, {n_partitions} distinct partition(s)")
    print(tab.round(2).to_string(index=False))
    print(f"  high-motivation cluster = {hm} ({maj[hm]}-majority): new Active {n_act_hm} / 4, new Passive {n_pas_hm} / 4")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", nargs="+", default=["n12", "n13", "prevlomo", "newlomo", "fx03"])
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--n-mc", type=int, default=10000)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    print(npth.describe())
    print(f"previous features: {PREV_FEAT}\nprevious pupil peak: {PREV_PUPIL}\nprevious Step 10: {PREV_STEP10}\n"
          f"new Step 10: {NEW_STEP10}\nnew pupil peak: {NEW_PUPIL}")
    prev_raw = load_feat(PREV_FEAT, 'prev')
    new_raw = load_feat(npth.FEATURES_CSV, 'new')
    prev_m, n_prev, _ = npth.p09_mask_features(prev_raw)
    new_m, n_new, cols = npth.p09_mask_features(new_raw)
    chk_new = prepare.load_data()
    assert chk_new[cols].equals(new_m[cols]), "new-cohort frame differs from prepare.load_data()"
    print(f"P09 mask rows: previous {n_prev}, new {n_new}; columns {len(cols)}")
    res = dict(inputs=dict(prev_features=str(PREV_FEAT), new_features=str(npth.FEATURES_CSV), prev_pupil=str(PREV_PUPIL),
                           new_pupil=str(NEW_PUPIL), prev_step10=str(PREV_STEP10), new_step10=str(NEW_STEP10),
                           p09_rows_prev=n_prev, p09_rows_new=n_new), decisions="HELDOUT_DECISIONS_20261202.md")
    if "n12" in a.parts:
        part_n12(prev_m, new_m, res)
    if "n13" in a.parts:
        part_n13(prev_m, new_m, prev_raw, res, a.jobs, a.n_mc)
    if "prevlomo" in a.parts:
        part_prevlomo(prev_m, prev_raw, res, a.jobs)
    if "newlomo" in a.parts:
        part_newlomo(new_m, res, a.jobs)
    if "fx03" in a.parts:
        part_fx03(res)
    tag = "_".join(a.parts)
    with open(OUT / f"heldout_results_{tag}.json", "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
