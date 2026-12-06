# PORT 2026-12-02 (agent M): functions COPIED (code unchanged unless marked 'PORT M') from agent F's ports in
#   tools\posthoc\port_py\D (read only, not edited):
#   prepare.py               sha256=5c1ec45bb0a16cfa434400a782b8bcf0deb3f7555cc05e2acf4039d5ff99068d
#                            (feature lists, get_feature_matrix, evaluate_classification)
#   run_all_classifiers.py   sha256=409962b3974aa7d2f68345b7d97bd19577b38ecc24ea619ad54e9b231b728cee
#                            (build_features, make_stacking_model, run_lomo_classifier)
#   heldout_N12_N13_FX03.py  sha256=b83d50d758ade3b086b6cc71f9c7713e3eedd360f61bfdf4cbdab4358100d400
#                            (efa_fit, efa_apply, build_like, variant_cols, fit_full, predict_full, per_mouse_acc,
#                             block_perm_labels, s10_matrix, s10_prep_fit, s10_prep_apply, kmeans_fit, constants)
#   prepare_efa.py           sha256=d51695d3db44b59a0573b865cba1725fd3cd2c8e6a60573a5ca4b8d818f9b2e3
#                            (load_mouse_level_data -> efa_deltas(df), evaluate_stability)
#   newcohort_paths_d.py     sha256=397a87fc4e10cccaabd62073073d863311c0cc84d1b272b83a6f41539636528c (p09_mask_features)
# New here (PORT M): cohort-z (label-free within-cohort standardisation of the feature columns), cohort-scaled EFA,
# factor alignment to reference loadings, pooled data loader for the two cohorts.
r"""m05_mv_lib.py - decoders / EFA / k-means pieces for the combined-cohort multivariate step (C02) of agent M."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.cluster import KMeans
from sklearn.decomposition import FactorAnalysis
from sklearn.ensemble import RandomForestClassifier, StackingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import RobustScaler, StandardScaler
from sklearn.svm import SVC

from pathlib import Path

PREV_FEAT = Path(r"<DRIVE_C>:\Data\PrevCohort_Dec2025_0910_0911_6099_6100\02_addiction_for_model_drive\addiction_for_model"
                 r"\run_009\figs\modules_5_to_11\stats\features_day_level.csv")
NEW_FEAT = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201\final\work_run_032\figs\modules_5_to_11\stats"
                r"\features_day_level.csv")
BT_SCORES = Path(r"<DRIVE_C>:\Data\prev_cohort_reference\behavior_task_zip\behavior_task\autoresearch\output\addiction_scores.csv")
NEW_D7_SCORES = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201\PYD\output\addiction_scores.csv")
PREV_STEP10 = Path(r"<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\opioid_posthoc_portable\data\derived"
                   r"\reference_step10_pr_licking_mouse_by_day.csv")
NEW_STEP10 = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201\final\S10\out_step10_sens_excl6_10"
                  r"\pr_licking_mouse_by_day.csv")
F_HELDOUT = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201\PYD\heldout")

# ------------------------------------------------------------------ prepare.py (copied)
BEHAVIORAL_FEATURES = [
    'RequirementLast', 'lick_freq_per_min', 'lick_meanDur_s',
    'lick_medianIEI_s', 'lick_totalDur_s',
    'bout_n', 'bout_meanDur_s', 'bout_totalDur_s',
    'rew_n', 'rew_freq_per_min', 'rew_totalDur_s', 'rew_medianIRI_s',
    'Requirement_cum', 'Requirement_speed_per_day', 'Requirement_speed_per_min',
]
PUPIL_FEATURES = ['pupil_mean']
PHARMA_FEATURES = [
    'Immersion_Latency_s',
    'TST_Pct_Non_moving', 'TST_Pct_Licking', 'TST_Pct_Rearing',
    'TST_Pct_Flinching', 'TST_Pct_HindlimbLicking', 'TST_Pct_Jump',
    'HOT_Pct_Non_moving', 'HOT_Pct_Licking', 'HOT_Pct_Rearing',
    'HOT_Pct_Flinching', 'HOT_Pct_HindlimbLicking', 'HOT_Pct_Jump',
]
ALL_CANDIDATE_FEATURES = BEHAVIORAL_FEATURES + PUPIL_FEATURES + PHARMA_FEATURES
PERIOD_ORDER = ['Pre', 'During', 'Post', 'Withdrawal', 'Re-exposure']


def get_feature_matrix(df, feature_cols=None):
    if feature_cols is None:
        feature_cols = [c for c in ALL_CANDIDATE_FEATURES if c in df.columns]
    else:
        feature_cols = [c for c in feature_cols if c in df.columns]
    X = df[feature_cols].values.astype(float)
    return (X, df['mouse_key'].values, df['Group'].values, df['Period'].values.astype(str), df['day_index'].values,
            feature_cols)


def evaluate_classification(y_true, y_pred, mouse_keys):
    y_true, y_pred = np.asarray(y_true), np.asarray(y_pred)
    accuracy = np.mean(y_true == y_pred)
    mice = np.unique(mouse_keys)
    per_mouse_acc = np.mean([np.mean(y_true[mouse_keys == m] == y_pred[mouse_keys == m])
                             for m in mice if np.any(mouse_keys == m)])
    classes = np.unique(y_true)
    f1s = []
    for c in classes:
        tp = np.sum((y_pred == c) & (y_true == c))
        fp = np.sum((y_pred == c) & (y_true != c))
        fn = np.sum((y_pred != c) & (y_true == c))
        prec = tp / max(1, tp + fp)
        rec = tp / max(1, tp + fn)
        f1s.append(2 * prec * rec / max(1e-12, prec + rec) if prec + rec > 0 else 0.0)
    return {'accuracy': accuracy, 'per_mouse_acc': per_mouse_acc, 'f1_macro': np.mean(f1s)}


# ------------------------------------------------------------------ run_all_classifiers.py (copied)
def build_features(df):
    X, mouse_keys, groups, periods, days, feat_names = get_feature_matrix(df, ALL_CANDIDATE_FEATURES)
    is_active = (groups == 'Active').astype(float).reshape(-1, 1)
    X = np.column_stack([X, is_active])
    feat_names = list(feat_names) + ['is_active']
    nan_indicators = np.isnan(X).astype(float)
    nan_with_var = np.std(nan_indicators, axis=0) > 0
    if nan_with_var.any():
        nan_names = [f'nan_{feat_names[i]}' for i in range(len(feat_names))
                     if i < len(nan_with_var) and nan_with_var[i]]
        X = np.column_stack([X, nan_indicators[:, nan_with_var]])
        feat_names = feat_names + nan_names
    skewed = ['RequirementLast', 'lick_freq_per_min', 'bout_n', 'rew_n', 'rew_freq_per_min', 'Requirement_cum']
    for col in skewed:
        if col in feat_names:
            idx = feat_names.index(col)
            X = np.column_stack([X, np.log1p(np.abs(X[:, idx])).reshape(-1, 1)])
            feat_names = feat_names + [f'log_{col}']
    return X, mouse_keys, groups, periods, days, feat_names


def make_stacking_model():
    return StackingClassifier(
        estimators=[
            ('rf', RandomForestClassifier(n_estimators=200, max_depth=8, random_state=42)),
            ('svm', SVC(kernel='rbf', C=10, gamma='scale', probability=True, random_state=42)),
            ('lr', LogisticRegression(max_iter=1000, C=1.0, random_state=42)),
        ],
        final_estimator=LogisticRegression(max_iter=1000),
        cv=3,
    )


def run_lomo_classifier(X, y, mouse_keys, model_factory):
    mice = np.unique(mouse_keys)
    y_pred = np.full_like(y, -1)
    n_classes = len(np.unique(y))
    y_proba = np.full((len(y), n_classes), np.nan)
    for mouse in mice:
        test_mask = mouse_keys == mouse
        train_mask = ~test_mask
        X_train, X_test = X[train_mask].copy(), X[test_mask].copy()
        col_medians = np.nanmedian(X_train, axis=0)
        for j in range(X_train.shape[1]):
            med = col_medians[j] if np.isfinite(col_medians[j]) else 0.0
            X_train[np.isnan(X_train[:, j]), j] = med
            X_test[np.isnan(X_test[:, j]), j] = med
        scaler = StandardScaler()
        X_train = scaler.fit_transform(X_train)
        X_test = scaler.transform(X_test)
        model = model_factory()
        model.fit(X_train, y[train_mask])
        y_pred[test_mask] = model.predict(X_test)
        if hasattr(model, 'predict_proba'):
            try:
                proba = model.predict_proba(X_test)
                y_proba[test_mask, :proba.shape[1]] = proba
            except Exception:
                pass
    return y_pred, y_proba


# ------------------------------------------------------------------ heldout_N12_N13_FX03.py (copied)
EFA_FEATURES = ['RequirementLast', 'lick_freq_per_min', 'bout_n', 'rew_n', 'rew_freq_per_min',
                'Requirement_speed_per_min']
EFA_PAIRS = [('Post', 'Pre'), ('Re-exposure', 'Pre'), ('Withdrawal', 'Pre')]
VARIANTS = ['all', 'no_cum', 'no_nanind', 'no_shortcuts']
CUM = {'Requirement_cum', 'log_Requirement_cum', 'nan_Requirement_cum'}
MORPHINE = {'During', 'Post', 'Re-exposure'}
CLASSES = {'period': PERIOD_ORDER, 'substance': ['morphine', 'water'], 'group': ['Active', 'Passive']}
S10_FNS = ['pr_breakpoint', 'total_lick_count', 'mean_within_hz', 'mean_between_hz', 'mean_iti_lick_freq_hz']
S10_DAYS = [4, 5, 11, 12, 13, 14, 15, 16, 17, 18]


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


def efa_fit(X_raw):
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


def build_like(df, feat_names, groups):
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


def fit_full(X, y):
    med = np.nanmedian(X, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    Xi = np.where(np.isnan(X), med, X)
    sc = StandardScaler().fit(Xi)
    mdl = make_stacking_model()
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


# ------------------------------------------------------------------ prepare_efa.py (copied; PORT M: takes the frame)
def efa_deltas(df, features=EFA_FEATURES, delta_pairs=EFA_PAIRS):
    """prepare_efa.load_mouse_level_data on a given day-level frame (body unchanged)."""
    features = [f for f in features if f in df.columns]
    mouse_period = df.groupby(['mouse_key', 'Group', 'Period'], observed=True)[features].median().reset_index()
    mice = sorted(mouse_period['mouse_key'].unique())
    all_deltas = []
    col_names = []
    for phase_a, phase_b in delta_pairs:
        for feat in features:
            delta_vals = []
            for m in mice:
                a_rows = mouse_period[(mouse_period['mouse_key'] == m) & (mouse_period['Period'] == phase_a)]
                b_rows = mouse_period[(mouse_period['mouse_key'] == m) & (mouse_period['Period'] == phase_b)]
                val_a = a_rows[feat].values[0] if len(a_rows) > 0 else np.nan
                val_b = b_rows[feat].values[0] if len(b_rows) > 0 else np.nan
                delta_vals.append(val_a - val_b)
            all_deltas.append(delta_vals)
            col_names.append(f"{feat}_{phase_a}-{phase_b}")
    X_delta = np.array(all_deltas).T
    groups_arr = np.array([mouse_period[mouse_period['mouse_key'] == m]['Group'].values[0] for m in mice])
    return X_delta, np.array(mice), groups_arr, col_names


def evaluate_stability(loadings_func, X, n_splits=100, random_state=42):
    rng = np.random.RandomState(random_state)
    n = X.shape[0]
    all_corrs = []
    for _ in range(n_splits):
        idx = rng.permutation(n)
        half = n // 2
        X_a, X_b = X[idx[:half]], X[idx[half:2 * half]]
        try:
            L_a = loadings_func(X_a)
            L_b = loadings_func(X_b)
        except Exception:
            continue
        if L_a.shape != L_b.shape or L_a.shape[1] == 0:
            continue
        n_factors = L_a.shape[1]
        factor_corrs = []
        for f in range(n_factors):
            r, _ = spearmanr(L_a[:, f], L_b[:, f])
            factor_corrs.append(abs(r) if np.isfinite(r) else 0.0)
        all_corrs.append(np.mean(factor_corrs))
    if len(all_corrs) == 0:
        return 0.0, 0.0, []
    return float(np.mean(all_corrs)), float(np.std(all_corrs)), all_corrs


# ------------------------------------------------------------------ newcohort_paths_d.py (copied: P09 mask)
P09_PREFIXES = ("lick_", "bout_")
P09_PR_COLS = ("RequirementLast", "Requirement_speed_per_day", "Requirement_speed_per_min")


def p09_mask_features(df, groups=None):
    df = df.copy()
    g = (df["Group"] if groups is None else groups).astype(str)
    rows = (g == "Passive").values & df["day_index"].astype(int).between(6, 10).values
    cols = [c for c in df.columns if c.startswith(P09_PREFIXES) or c in P09_PR_COLS]
    df.loc[rows, cols] = np.nan
    return df, int(rows.sum()), cols


# ------------------------------------------------------------------ PORT M: new helpers
def load_feat(path):
    df = pd.read_csv(path)
    df['mouse_key'] = df['mouse_key'].astype(str)
    df['Group'] = df['Group'].astype(str)
    df['Period'] = pd.Categorical(df['Period'], categories=PERIOD_ORDER, ordered=True)
    df['day_index'] = df['day_index'].astype(int)
    return df


def load_both():
    """(prev, new, pooled) day-level feature frames, P09-masked on BOTH cohorts (agent F's held-out preprocessing)."""
    p, n_p, _ = p09_mask_features(load_feat(PREV_FEAT))
    n, n_n, _ = p09_mask_features(load_feat(NEW_FEAT))
    p['cohort'] = 'prev'
    n['cohort'] = 'new'
    pool = pd.concat([p, n], ignore_index=True)
    pool['Period'] = pd.Categorical(pool['Period'].astype(str), categories=PERIOD_ORDER, ordered=True)
    return p, n, pool, (n_p, n_n)


def cohort_z(X, feat_names, cohort):
    """PORT M: label-free harmonisation - every non-binary column (not nan_* / is_active) z-scored within its cohort
    (mean / SD of all rows of that cohort, NaN ignored)."""
    X = X.copy()
    cohort = np.asarray(cohort)
    for j, f in enumerate(feat_names):
        if f.startswith('nan_') or f == 'is_active':
            continue
        for c in np.unique(cohort):
            s = cohort == c
            v = X[s, j]
            mu, sd = np.nanmean(v) if np.isfinite(v).any() else 0.0, np.nanstd(v) if np.isfinite(v).any() else 1.0
            X[s, j] = (v - mu) / (sd if sd > 0 else 1.0)
    return X


def align_to(L, Lref):
    """PORT M: order + sign of the 2 factors of loadings L (features x 2) matched to Lref (Pearson r of loadings).
    Returns (perm, signs, r of the matched pairs)."""
    best = None
    for perm in ((0, 1), (1, 0)):
        r = [np.corrcoef(L[:, perm[k]], Lref[:, k])[0, 1] for k in range(2)]
        s = sum(abs(x) for x in r)
        if best is None or s > best[0]:
            best = (s, perm, r)
    _, perm, r = best
    signs = np.array([1.0 if x >= 0 else -1.0 for x in r])
    return perm, signs, [abs(x) for x in r]


def efa_fit_cz(X_raw, coh):
    """PORT M: EFA with median imputation and RobustScaler fitted WITHIN each cohort, then one pooled FA."""
    keep = np.mean(np.isnan(X_raw), axis=0) < 0.50
    X = X_raw[:, keep].copy()
    coh = np.asarray(coh)
    prep = {}
    Xs = np.zeros_like(X)
    for c in np.unique(coh):
        s = coh == c
        Xc = X[s].copy()
        med = np.array([np.nanmedian(Xc[:, j]) if np.isfinite(Xc[:, j]).any() else 0.0 for j in range(Xc.shape[1])])
        Xc = np.where(np.isnan(Xc), med, Xc)
        sc = RobustScaler().fit(Xc)
        Xs[s] = sc.transform(Xc)
        prep[c] = (med, sc)
    fa = FactorAnalysis(n_components=2, rotation='quartimax', random_state=42)
    scores = fa.fit_transform(Xs)
    var = np.var(scores, axis=0)
    w = var / np.sum(var)
    return dict(keep=keep, prep=prep, fa=fa, w=w, scores=scores, comp=w[0] * scores[:, 0] + w[1] * scores[:, 1])


def efa_apply_cz(mdl, X_raw, coh):
    X = X_raw[:, mdl['keep']].copy()
    out = np.zeros((len(X), 2))
    for i, c in enumerate(np.asarray(coh)):
        med, sc = mdl['prep'][c]
        x = np.where(np.isnan(X[i]), med, X[i])
        out[i] = mdl['fa'].transform(sc.transform(x[None, :]))[0]
    return out, mdl['w'][0] * out[:, 0] + mdl['w'][1] * out[:, 1]


def lomo_job(X, y, mk):
    """one leave-one-mouse-out run (for joblib): per-mouse accuracy, accuracy, predictions, probabilities."""
    yp, pr = run_lomo_classifier(X, y, mk, make_stacking_model)
    r = evaluate_classification(y, yp, mk)
    return r['per_mouse_acc'], r['accuracy'], yp, pr


def lomo_stat_only(X, y, mk):
    yp, _ = run_lomo_classifier(X, y, mk, make_stacking_model)
    r = evaluate_classification(y, yp, mk)
    return r['per_mouse_acc'], r['accuracy']


def fit_predict_job(Xtr, ytr, Xte):
    return predict_full(fit_full(Xtr, ytr), Xte)
