# PORT 2026-12-01: NEW analysis file (not in PP; made 2026-12-02 by agent F). Uses the ported run_all_classifiers.py
# functions unchanged (build_features, make_stacking_model, run_lomo_classifier, evaluate_classification).
r"""decoder_permutation_fx.py - permutation tests for the leave-one-mouse-out decoders of THIS cohort (PP D2 has none;
Nov-deck item D06 'decoder permutation test') + the Nov-deck shortcut ablation (N13: Passive-During NaN pattern and
the cumulative requirement), mouse = unit.

Variants (feature columns of build_features): all | no_cum (no Requirement_cum, log_, nan_) | no_nanind (no nan_*) |
no_shortcuts (neither). Group task always without is_active / nan_is_active (as the original).
Nulls (every permutation = a full 8-fold LOMO refit on permuted labels):
  group      all 70 balanced 4 / 4 relabelings of the 8 mice (exact, p = #>= / 70, the true one included; a
             relabeling and its mirror often give nearly the same accuracy, so p is often >= 2 / 70 = 0.029)
  period     per-mouse independent relabeling of the 5 period blocks (Monte Carlo, N_PERM; p = (1 + #>=) / (N + 1))
  substance  the same block relabelings, substance taken from the relabeled period (morphine = During / Post /
             Re-exposure names)
Statistic = per_mouse_acc (mean of per-mouse accuracies; the original's headline metric); accuracy also stored.
Output: <POSTHOC_PYD_OUT>\output\permutation_fx\ (decoder_permutation_summary.csv, per_mouse_*.csv, null_*.csv, json)
usage: python -X utf8 decoder_permutation_fx.py [--n-perm 200] [--jobs 16] [--quick]
"""
import argparse
import itertools
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ["PYTHONPATH"] = str(HERE) + os.pathsep + os.environ.get("PYTHONPATH", "")  # joblib workers find the ports
from sklearn.preprocessing import LabelEncoder  # noqa: E402

import newcohort_paths_d as npth  # noqa: E402
from prepare import load_data, evaluate_classification  # noqa: E402
from run_all_classifiers import build_features, make_stacking_model, run_lomo_classifier  # noqa: E402

PERIODS = ['Pre', 'During', 'Post', 'Withdrawal', 'Re-exposure']
MORPHINE = {'During', 'Post', 'Re-exposure'}
VARIANTS = ['all', 'no_cum', 'no_nanind', 'no_shortcuts']
CUM = {'Requirement_cum', 'log_Requirement_cum', 'nan_Requirement_cum'}


def variant_cols(feat_names, variant, task):
    drop = set()
    if task == 'group':
        drop |= {'is_active', 'nan_is_active'}
    if variant in ('no_cum', 'no_shortcuts'):
        drop |= CUM
    if variant in ('no_nanind', 'no_shortcuts'):
        drop |= {f for f in feat_names if f.startswith('nan_')}
    return [i for i, f in enumerate(feat_names) if f not in drop]


def lomo_stat(X, labels, mouse_keys, classes):
    le = LabelEncoder().fit(classes)
    y = le.transform(labels)
    y_pred, y_proba = run_lomo_classifier(X, y, mouse_keys, make_stacking_model)
    r = evaluate_classification(y, y_pred, mouse_keys)
    return r, le.inverse_transform(y_pred), y_proba


def _one(X, labels, mouse_keys, classes):
    r, _, _ = lomo_stat(X, labels, mouse_keys, classes)
    return r['per_mouse_acc'], r['accuracy']


def block_relabel(periods, mouse_keys, rng):
    """Per mouse: a random permutation of the 5 period names over its 5 period blocks."""
    out = periods.copy()
    for m in np.unique(mouse_keys):
        idx = mouse_keys == m
        perm = dict(zip(PERIODS, rng.permutation(PERIODS)))
        out[idx] = [perm[p] for p in periods[idx]]
    return out


def substance_of(periods):
    return np.array(['morphine' if p in MORPHINE else 'water' for p in periods])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-perm", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--quick", action="store_true", help="observed values only (no nulls)")
    a = ap.parse_args()
    from joblib import Parallel, delayed
    out = npth.OUTPUT / "permutation_fx"
    out.mkdir(parents=True, exist_ok=True)
    print(npth.describe())
    df = load_data()
    X, mouse_keys, groups, periods, days, feat_names = build_features(df)
    mouse_keys = np.asarray(mouse_keys).astype(str)
    groups = np.asarray(groups).astype(str)
    periods = np.asarray(periods).astype(str)
    mice = np.unique(mouse_keys)
    gmouse = {m: groups[mouse_keys == m][0] for m in mice}
    print(f"{len(df)} rows, {len(mice)} mice {dict(pd.Series(gmouse).value_counts())}, {X.shape[1]} columns")
    t0 = time.time()

    rows, permouse, nulls, meta = [], [], {}, {}
    # ---------------- observed, every variant x task
    for v in VARIANTS:
        for task in ('period', 'substance', 'group'):
            cols = variant_cols(feat_names, v, task)
            labels = {'period': periods, 'substance': substance_of(periods), 'group': groups}[task]
            classes = {'period': PERIODS, 'substance': ['morphine', 'water'], 'group': ['Active', 'Passive']}[task]
            r, pred, proba = lomo_stat(X[:, cols], labels, mouse_keys, classes)
            guess = pd.Series(labels).value_counts(normalize=True).iloc[0]
            rec = dict(variant=v, task=task, n_features=len(cols), per_mouse_acc=r['per_mouse_acc'],
                       accuracy=r['accuracy'], f1_macro=r['f1_macro'], guess_most_common=guess)
            for p in PERIODS:
                sel = periods == p
                rec[f'acc_{p}'] = float(np.mean(pred[sel] == labels[sel]))
            rows.append(rec)
            for m in mice:
                sel = mouse_keys == m
                d = dict(variant=v, task=task, mouse_key=m, group=gmouse[m],
                         acc=float(np.mean(pred[sel] == labels[sel])))
                if task == 'group':
                    d['mean_P_Active'] = float(np.nanmean(proba[sel, 0]))   # LabelEncoder: Active = class 0
                    for p in PERIODS:
                        s2 = sel & (periods == p)
                        d[f'acc_{p}'] = float(np.mean(pred[s2] == labels[s2])) if s2.any() else np.nan
                permouse.append(d)
            print(f"  observed {v:13s} {task:9s} per_mouse_acc={r['per_mouse_acc']:.4f} acc={r['accuracy']:.4f} "
                  f"({len(cols)} cols, guess {guess:.3f})  [{time.time() - t0:.0f} s]", flush=True)
    obs = pd.DataFrame(rows)
    pd.DataFrame(permouse).to_csv(out / "per_mouse_observed.csv", index=False)
    obs.to_csv(out / "observed_by_variant.csv", index=False)
    if a.quick:
        print("quick: observed only")
        return

    par = Parallel(n_jobs=a.jobs, backend="loky", verbose=0)
    # ---------------- group: 70 balanced relabelings (exact)
    combos = list(itertools.combinations(mice, 4))
    assert len(combos) == 70
    for v in VARIANTS:
        cols = variant_cols(feat_names, v, 'group')
        labs = []
        for act in combos:
            gm = {m: ('Active' if m in act else 'Passive') for m in mice}
            labs.append(np.array([gm[m] for m in mouse_keys]))
        res = par(delayed(_one)(X[:, cols], lab, mouse_keys, ['Active', 'Passive']) for lab in labs)
        null = np.array([r[0] for r in res])
        null_acc = np.array([r[1] for r in res])
        is_true = [set(act) == {m for m in mice if gmouse[m] == 'Active'} for act in combos]
        o = obs[(obs.variant == v) & (obs.task == 'group')].iloc[0]
        p = float(np.mean(null >= o.per_mouse_acc - 1e-12))
        nulls[f'group_{v}'] = null.tolist()
        meta[f'group_{v}'] = dict(obs=float(o.per_mouse_acc), p_exact=p, n=70, n_ge=int(np.sum(null >= o.per_mouse_acc - 1e-12)),
                                  null_mean=float(null.mean()), null_max=float(null.max()),
                                  true_relabeling_stat=float(null[int(np.argmax(is_true))]),
                                  obs_accuracy=float(o.accuracy),
                                  p_exact_accuracy=float(np.mean(null_acc >= o.accuracy - 1e-12)))
        print(f"  group {v:13s}: per_mouse_acc {o.per_mouse_acc:.4f}; exact p = {p:.4f} "
              f"({meta[f'group_{v}']['n_ge']}/70); null mean {null.mean():.3f} max {null.max():.3f}  "
              f"[{time.time() - t0:.0f} s]", flush=True)
    # ---------------- period / substance: per-mouse block relabelings (Monte Carlo)
    rng = np.random.default_rng(20261202)
    relabs = [block_relabel(periods, mouse_keys, rng) for _ in range(a.n_perm)]
    for v in ('all', 'no_shortcuts'):
        for task in ('period', 'substance'):
            cols = variant_cols(feat_names, v, task)
            classes = PERIODS if task == 'period' else ['morphine', 'water']
            labs = relabs if task == 'period' else [substance_of(rl) for rl in relabs]
            res = par(delayed(_one)(X[:, cols], lab, mouse_keys, classes) for lab in labs)
            null = np.array([r[0] for r in res])
            o = obs[(obs.variant == v) & (obs.task == task)].iloc[0]
            nge = int(np.sum(null >= o.per_mouse_acc - 1e-12))
            p = (1 + nge) / (1 + len(null))
            nulls[f'{task}_{v}'] = null.tolist()
            meta[f'{task}_{v}'] = dict(obs=float(o.per_mouse_acc), p_mc=p, n=len(null), n_ge=nge,
                                       null_mean=float(null.mean()), null_q95=float(np.quantile(null, 0.95)),
                                       null_max=float(null.max()))
            print(f"  {task:9s} {v:13s}: per_mouse_acc {o.per_mouse_acc:.4f}; MC p = {p:.4f} ({nge}/{len(null)}); "
                  f"null mean {null.mean():.3f} q95 {np.quantile(null, 0.95):.3f}  [{time.time() - t0:.0f} s]", flush=True)
    summ = []
    for k, m in meta.items():
        task, v = k.split('_', 1)
        summ.append(dict(task=task, variant=v, **{kk: vv for kk, vv in m.items()}))
    pd.DataFrame(summ).to_csv(out / "decoder_permutation_summary.csv", index=False)
    pd.DataFrame({k: pd.Series(v) for k, v in nulls.items()}).to_csv(out / "null_distributions.csv", index=False)
    with open(out / "decoder_permutation_fx.json", "w", encoding="utf-8") as f:
        json.dump(dict(input=str(npth.FEATURES_CSV), n_perm=a.n_perm, seed=20261202, meta=meta,
                       observed=obs.to_dict("records")), f, indent=1)
    print(f"wrote {out}  ({(time.time() - t0) / 60:.1f} min)")


if __name__ == "__main__":
    main()
