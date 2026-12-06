# PORT 2026-12-02 (agent M): NEW script (not a copy); the model pieces are agent F's ports copied into m05_mv_lib.py.
r"""m05_mv.py - C02 multivariate step on the combined cohorts (22 mice) + the held-out test in the OTHER direction.

Inputs (read only): features_day_level.csv of both cohorts (previous run_009, new final work_run_032; = agent F's
held-out inputs), P09 mask on both (Passive days 6-10: lick_* / bout_* / RequirementLast / Requirement_speed_* NaN);
Step 10 tables (previous PP reference, new final S10 sens_excl6_10); agent F's held-out outputs (PYD\heldout) for the
side-by-side. Python: tools\.venv_pkg313 (sklearn). Decisions: COMBINED\DECISIONS_20261202.md.

parts
  pooled   22-fold leave-one-mouse-out (LOMO) decoders, period / substance / group x variants all / no_cum / no_nanind /
           no_shortcuts x features raw / cohort-z (label-free within-cohort z of every non-binary column)
  perm     group: labels permuted WITHIN cohort (mouse level; Monte Carlo N_PERM full LOMO refits);
           period / substance: per-mouse period-block relabelling (Monte Carlo) for 'all' / 'no_shortcuts' raw
  efa      EFA addiction score (pipeline_efa settings) on 22 mice; factors aligned to the previous cohort's frozen fit;
           22-fold LOMO scores; cohort-scaled variant; split-half stability 11 + 11
  reverse  fit on the 8 NEW mice -> applied unchanged to the 14 PREVIOUS mice: EFA (N12r), decoders (N13r), k-means S10
           design A (FX03r); next to agent F's previous -> new results
usage: python -X utf8 m05_mv.py [--parts pooled perm efa reverse] [--jobs 24] [--n-perm 200]
Output: COMBINED\C02_multivariate\
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ["PYTHONPATH"] = str(HERE) + os.pathsep + os.environ.get("PYTHONPATH", "")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.preprocessing import LabelEncoder  # noqa: E402

import m05_mv_lib as L  # noqa: E402
import m_common as C  # noqa: E402

OUTD = C.OUT / "C02_multivariate"
OUTD.mkdir(parents=True, exist_ok=True)
PREPS = ["raw", "cohortz"]
TASKS = ["period", "substance", "group"]


def task_matrix(pool, prep):
    X, mk, g, per, days, fn = L.build_features(pool)
    coh = pool.cohort.values.astype(str)
    if prep == "cohortz":
        X = L.cohort_z(X, fn, coh)
    return X, np.asarray(mk).astype(str), np.asarray(g).astype(str), np.asarray(per).astype(str), days, fn, coh


def mouse_tests_prob(pm, col):
    """per cohort exact MWU (two-sided, one-sided greater) + pooled stratified exact (van Elteren) on a mouse value."""
    out = {}
    strata = []
    for coh in C.COHORTS:
        a = pm[(pm.cohort == coh) & (pm.group == "Active")][col].to_numpy(float)
        b = pm[(pm.cohort == coh) & (pm.group == "Passive")][col].to_numpy(float)
        r2 = C.mwu_exact(a, b)
        r1 = C.mwu_exact(a, b, alternative="greater")
        out.update({f"{coh}_AUC": r2["AUC"], f"{coh}_p_two": r2["p"], f"{coh}_p_greater": r1["p"]})
        strata.append((a, b))
    v2 = C.van_elteren(strata)
    v1 = C.van_elteren(strata, alternative="greater")
    out.update(pooled_AUC_strat=v2["AUC_strat"], pooled_p_two=v2["p"], pooled_p_greater=v1["p"])
    return out


# ------------------------------------------------------------------------------------------------ pooled LOMO
def part_pooled(pool, jobs):
    from joblib import Parallel, delayed
    t0 = time.time()
    jl = []
    mats = {prep: task_matrix(pool, prep) for prep in PREPS}
    for prep in PREPS:
        X, mk, g, per, days, fn, coh = mats[prep]
        for v in L.VARIANTS:
            for task in TASKS:
                cols = L.variant_cols(fn, v, task)
                le = LabelEncoder().fit(L.CLASSES[task])
                y = le.transform(L.labels_for(task, per, g))
                jl.append((prep, v, task, cols, le, y))
    res = Parallel(n_jobs=jobs, backend="loky")(
        delayed(L.lomo_job)(mats[prep][0][:, cols], y, mats[prep][1]) for prep, v, task, cols, le, y in jl)
    rows, pmr = [], []
    for (prep, v, task, cols, le, y), (pma, acc, yp, pr) in zip(jl, res):
        X, mk, g, per, days, fn, coh = mats[prep]
        yt = le.inverse_transform(y)
        ypl = le.inverse_transform(yp)
        rec = dict(prep=prep, variant=v, task=task, n_features=len(cols), per_mouse_acc=pma, accuracy=acc)
        for c in C.COHORTS:
            s = coh == c
            rec[f"per_mouse_acc_{c}"] = L.per_mouse_acc(yt[s], ypl[s], mk[s])
        for p in L.PERIOD_ORDER:
            s = per == p
            rec[f"acc_{p}"] = float(np.mean(ypl[s] == yt[s]))
        if task == "group":
            pa = pr[:, list(le.classes_).index("Active")]
            nond = per != "During"
            rec["per_mouse_acc_without_During"] = L.per_mouse_acc(yt[nond], ypl[nond], mk[nond])
            pm = []
            for m in np.unique(mk):
                s = mk == m
                pm.append(dict(prep=prep, variant=v, mouse_key=m, cohort=coh[s][0], group=g[s][0],
                               acc=float(np.mean(ypl[s] == yt[s])), mean_P_Active=float(np.nanmean(pa[s])),
                               mean_P_Active_without_During=float(np.nanmean(pa[s & nond])),
                               acc_without_During=float(np.mean(ypl[s & nond] == yt[s & nond]))))
            pm = pd.DataFrame(pm)
            pmr.append(pm)
            for col, tag in (("mean_P_Active", "meanP"), ("mean_P_Active_without_During", "meanP_noDuring")):
                rec.update({f"{tag}_{k}": val for k, val in mouse_tests_prob(pm, col).items()})
        rows.append(rec)
        print(f"  pooled {prep:7s} {v:12s} {task:9s} per-mouse acc {pma:.3f} (prev {rec['per_mouse_acc_prev']:.3f}, "
              f"new {rec['per_mouse_acc_new']:.3f})", flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(OUTD / "pooled_LOMO_decoders.csv", index=False)
    pd.concat(pmr, ignore_index=True).to_csv(OUTD / "pooled_LOMO_group_per_mouse.csv", index=False)
    print(f"  pooled LOMO done [{time.time() - t0:.0f} s]")
    return S


def part_perm(pool, jobs, n_perm):
    from joblib import Parallel, delayed
    t0 = time.time()
    obs = pd.read_csv(OUTD / "pooled_LOMO_decoders.csv")
    rng = np.random.default_rng(20261202)
    out, nulls = [], {}
    for prep in PREPS:
        X, mk, g, per, days, fn, coh = task_matrix(pool, prep)
        mice = np.unique(mk)
        gm = {m: g[mk == m][0] for m in mice}
        cm = {m: coh[mk == m][0] for m in mice}
        # group: within-cohort relabellings of the mice (6 of 14 / 4 of 8 stay Active)
        relab = []
        for _ in range(n_perm):
            new_g = {}
            for c in C.COHORTS:
                ms = [m for m in mice if cm[m] == c]
                acts = set(rng.choice(ms, sum(gm[m] == "Active" for m in ms), replace=False))
                new_g.update({m: ("Active" if m in acts else "Passive") for m in ms})
            relab.append(np.array([new_g[m] for m in mk]))
        le = LabelEncoder().fit(L.CLASSES["group"])
        for v in L.VARIANTS:
            cols = L.variant_cols(fn, v, "group")
            res = Parallel(n_jobs=jobs, backend="loky")(delayed(L.lomo_stat_only)(X[:, cols], le.transform(lab), mk) for lab in relab)
            nl = np.array([r[0] for r in res])
            o = obs[(obs.prep == prep) & (obs.variant == v) & (obs.task == "group")].iloc[0]
            p = float((1 + np.sum(nl >= o.per_mouse_acc - 1e-12)) / (1 + len(nl)))
            nulls[f"group|{prep}|{v}"] = nl.tolist()
            out.append(dict(prep=prep, variant=v, task="group", observed=o.per_mouse_acc, n_perm=len(nl), p_perm=p,
                            null_mean=float(nl.mean()), null_q95=float(np.quantile(nl, 0.95)), null_max=float(nl.max()),
                            relabelling="group labels permuted within cohort (mouse level), Monte Carlo"))
            print(f"  perm group {prep:7s} {v:12s} obs {o.per_mouse_acc:.3f} null mean {nl.mean():.3f} q95 "
                  f"{np.quantile(nl, 0.95):.3f} p {p:.4f} [{time.time() - t0:.0f} s]", flush=True)
        if prep != "raw":
            continue
        # period / substance: per-mouse period-block relabelling
        perms = [{m: dict(zip(L.PERIOD_ORDER, rng.permutation(L.PERIOD_ORDER))) for m in mice} for _ in range(max(50, n_perm // 2))]
        for v in ("all", "no_shortcuts"):
            for task in ("period", "substance"):
                cols = L.variant_cols(fn, v, task)
                le2 = LabelEncoder().fit(L.CLASSES[task])
                labs = [le2.transform(L.labels_for(task, L.block_perm_labels(per.copy(), mk, pp), g)) for pp in perms]
                res = Parallel(n_jobs=jobs, backend="loky")(delayed(L.lomo_stat_only)(X[:, cols], lab, mk) for lab in labs)
                nl = np.array([r[0] for r in res])
                o = obs[(obs.prep == prep) & (obs.variant == v) & (obs.task == task)].iloc[0]
                p = float((1 + np.sum(nl >= o.per_mouse_acc - 1e-12)) / (1 + len(nl)))
                nulls[f"{task}|{prep}|{v}"] = nl.tolist()
                out.append(dict(prep=prep, variant=v, task=task, observed=o.per_mouse_acc, n_perm=len(nl), p_perm=p,
                                null_mean=float(nl.mean()), null_q95=float(np.quantile(nl, 0.95)), null_max=float(nl.max()),
                                relabelling="per-mouse period-block relabelling, Monte Carlo"))
                print(f"  perm {task} {prep} {v}: obs {o.per_mouse_acc:.3f} null mean {nl.mean():.3f} p {p:.4f} "
                      f"[{time.time() - t0:.0f} s]", flush=True)
    P = pd.DataFrame(out)
    P.to_csv(OUTD / "pooled_LOMO_permutation.csv", index=False)
    (OUTD / "pooled_LOMO_permutation_nulls.json").write_text(json.dumps(nulls), encoding="utf-8")
    return P


# ------------------------------------------------------------------------------------------------ EFA
def part_efa(prev, new, pool):
    t0 = time.time()
    Xp, mp, gp, cols = L.efa_deltas(prev)
    Xn, mn, gn, cols_n = L.efa_deltas(new)
    assert cols == cols_n
    mdl_p = L.efa_fit(Xp)
    bt = pd.read_csv(L.BT_SCORES).set_index("mouse")
    chk_bt = float(np.max(np.abs(bt.loc[mp, "addiction_score_0to100"].values - np.round(mdl_p["norm"], 1))))
    mdl_n = L.efa_fit(Xn)
    d7 = pd.read_csv(L.NEW_D7_SCORES).set_index("mouse")
    chk_d7 = float(np.max(np.abs(d7.loc[mn, "addiction_score_0to100"].values - np.round(mdl_n["norm"], 1))))
    X = np.vstack([Xp, Xn])
    mice = np.r_[mp, mn]
    grp = np.r_[gp, gn]
    coh = np.r_[["prev"] * len(mp), ["new"] * len(mn)]
    Lref = mdl_p["fa"].components_.T                                   # previous frozen loadings (features x 2)
    keep_ref = mdl_p["keep"]

    def loadings(mdl):
        return mdl["fa"].components_.T

    def aligned_scores(mdl, S):
        Lm = loadings(mdl)
        perm, signs, r = L.align_to(Lm, Lref)
        S2 = S[:, list(perm)] * signs
        w = mdl["w"][list(perm)]
        return S2, w[0] * S2[:, 0] + w[1] * S2[:, 1], r

    assert np.array_equal(mdl_p["keep"], L.efa_fit(X)["keep"]) and np.array_equal(mdl_p["keep"], mdl_n["keep"]),         "column keep masks differ between fits"
    # pooled fit on 22
    mdl = L.efa_fit(X)
    Sx, comp, r_full = aligned_scores(mdl, mdl["scores"])
    norm = (comp - comp.min()) / (comp.max() - comp.min()) * 100
    # 22-fold LOMO
    ho = np.full(len(mice), np.nan)
    ho_f = np.full((len(mice), 2), np.nan)
    rs = []
    Lfull_al = loadings(mdl)[:, list(L.align_to(loadings(mdl), Lref)[0])] * L.align_to(loadings(mdl), Lref)[1]
    for i in range(len(mice)):
        tr = np.arange(len(mice)) != i
        mf = L.efa_fit(X[tr])
        s, _, _ = L.efa_apply(mf, X[i:i + 1])
        perm, signs, r = L.align_to(loadings(mf), Lfull_al)
        s2 = s[:, list(perm)] * signs
        w = mf["w"][list(perm)]
        ho[i] = w[0] * s2[0, 0] + w[1] * s2[0, 1]
        ho_f[i] = s2[0]
        rs.append(min(r))
    # cohort-scaled variant (median + RobustScaler within cohort, pooled FA), full + LOMO
    mcz = L.efa_fit_cz(X, coh)
    perm, signs, r_cz = L.align_to(mcz["fa"].components_.T, Lref)
    Scz = mcz["scores"][:, list(perm)] * signs
    wcz = mcz["w"][list(perm)]
    comp_cz = wcz[0] * Scz[:, 0] + wcz[1] * Scz[:, 1]
    Lcz_al = mcz["fa"].components_.T[:, list(perm)] * signs
    ho_cz = np.full(len(mice), np.nan)
    for i in range(len(mice)):
        tr = np.arange(len(mice)) != i
        if np.sum(coh[tr] == coh[i]) < 3:
            continue
        mf = L.efa_fit_cz(X[tr], coh[tr])
        s, _ = L.efa_apply_cz(mf, X[i:i + 1], coh[i:i + 1])
        pperm, ssigns, _ = L.align_to(mf["fa"].components_.T, Lcz_al)
        s2 = s[:, list(pperm)] * ssigns
        w = mf["w"][list(pperm)]
        ho_cz[i] = w[0] * s2[0, 0] + w[1] * s2[0, 1]
    T = pd.DataFrame(dict(mouse_key=mice, cohort=coh, group=grp, pooled_F1=Sx[:, 0], pooled_F2=Sx[:, 1], pooled_composite=comp,
                          pooled_score_0to100=norm, lomo_heldout_composite=ho, lomo_heldout_F1=ho_f[:, 0], lomo_heldout_F2=ho_f[:, 1],
                          cohortscaled_composite=comp_cz, cohortscaled_lomo_heldout=ho_cz,
                          own_cohort_score_0to100=np.r_[mdl_p["norm"], mdl_n["norm"]]))
    T.to_csv(OUTD / "EFA_pooled_scores.csv", index=False)
    tests = []
    for col in ("pooled_composite", "lomo_heldout_composite", "cohortscaled_composite", "cohortscaled_lomo_heldout",
                "pooled_F1", "pooled_F2", "own_cohort_score_0to100"):
        tests.append(dict(score=col, **mouse_tests_prob(T, col)))
    TS = pd.DataFrame(tests)
    TS.to_csv(OUTD / "EFA_pooled_tests.csv", index=False)
    # loadings: previous, new, pooled (aligned to previous), cohort-scaled
    cn = [c for c, k in zip(cols, keep_ref) if k]
    Ln = loadings(mdl_n)
    pn_, sn_, rn_ = L.align_to(Ln, Lref)
    LD = pd.DataFrame(dict(feature=cn, prev_F1=Lref[:, 0], prev_F2=Lref[:, 1],
                           new_F1=(Ln[:, list(pn_)] * sn_)[:, 0], new_F2=(Ln[:, list(pn_)] * sn_)[:, 1],
                           pooled_F1=Lfull_al[:, 0], pooled_F2=Lfull_al[:, 1], cohortscaled_F1=Lcz_al[:, 0],
                           cohortscaled_F2=Lcz_al[:, 1]))
    LD.to_csv(OUTD / "EFA_loadings_prev_new_pooled.csv", index=False)
    # split-half stability (original statistic: mean over the 2 factors of |Spearman r| between the halves' loadings)
    from sklearn.decomposition import FactorAnalysis
    from sklearn.preprocessing import RobustScaler
    from scipy.stats import spearmanr

    def scaled(Xr):
        Xk = Xr[:, keep_ref].copy()
        for j in range(Xk.shape[1]):
            mm = np.isnan(Xk[:, j])
            if mm.any():
                med = np.nanmedian(Xk[:, j])
                Xk[mm, j] = med if np.isfinite(med) else 0.0
        return RobustScaler().fit_transform(Xk)

    def lf(Xs_):
        f = FactorAnalysis(n_components=2, rotation='quartimax', random_state=42)
        f.fit(Xs_)
        return f.components_.T

    def split_corr(A, B):
        La, Lb = lf(A), lf(B)
        return float(np.mean([abs(spearmanr(La[:, k], Lb[:, k])[0]) for k in range(2)]))

    Xs22 = scaled(X)
    st_orig, st_sd, _ = L.evaluate_stability(lf, Xs22, n_splits=200)
    rng = np.random.default_rng(11)
    strat = []
    cells = {key: np.flatnonzero((coh == key[0]) & (grp == key[1])) for key in itertools.product(C.COHORTS, ["Active", "Passive"])}
    for _ in range(200):
        a, b = [], []
        for key, idx in cells.items():
            idx = rng.permutation(idx)
            h = len(idx) // 2
            if len(idx) % 2 and rng.random() < 0.5:
                h += 1
            a += list(idx[:h])
            b += list(idx[h:])
        strat.append(split_corr(Xs22[a], Xs22[b]))
    cross = split_corr(scaled(Xp), scaled(Xn))
    null = []
    for _ in range(100):
        Xn_ = np.column_stack([rng.permutation(Xs22[:, j]) for j in range(Xs22.shape[1])])
        idx = rng.permutation(len(Xn_))
        null.append(split_corr(Xn_[idx[:11]], Xn_[idx[11:]]))
    stab = dict(random_11_11_orig_200=st_orig, random_11_11_sd=st_sd, stratified_halves_200_mean=float(np.mean(strat)),
                stratified_halves_sd=float(np.std(strat)), between_cohorts_prev14_vs_new8=cross,
                structure_free_null_mean=float(np.mean(null)), structure_free_null_q95=float(np.quantile(null, 0.95)),
                p_random_vs_null=float((1 + np.sum(np.array(null) >= st_orig)) / (1 + len(null))),
                F_reference="agent F FX10: previous 7 + 7 = 0.79, new 4 + 4 = 0.52 (null 0.20, q95 0.27)")
    res = dict(check_prev_fit_vs_BT_scores_max_absdiff=chk_bt, check_new_fit_vs_D7_scores_max_absdiff=chk_d7,
               pooled_alignment_r_to_prev=r_full, lomo_min_alignment_r_median=float(np.median(rs)),
               lomo_min_alignment_r_min=float(np.min(rs)), cohortscaled_alignment_r_to_prev=r_cz,
               new_fit_alignment_r_to_prev=rn_, stability=stab, pooled_weights=mdl["w"].tolist(), n_columns=int(keep_ref.sum()))
    (OUTD / "EFA_pooled_results.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print(TS.round(4).to_string())
    print(json.dumps(res, indent=1, default=float))
    print(f"  EFA done [{time.time() - t0:.0f} s]")
    return T, TS, res


# ------------------------------------------------------------------------------------------------ reverse held-out
def part_reverse(prev, new, jobs, n_mc=10000):
    from joblib import Parallel, delayed
    t0 = time.time()
    res = {}
    # ---- N12r: EFA fitted on the 8 new mice -> the 14 previous mice
    Xp, mp, gp, cols = L.efa_deltas(prev)
    Xn, mn, gn, _ = L.efa_deltas(new)
    mdl_n = L.efa_fit(Xn)
    s, comp, norm = L.efa_apply(mdl_n, Xp)
    mdl_p = L.efa_fit(Xp)
    tab = pd.DataFrame(dict(mouse_key=mp, group=gp, heldout_F1=s[:, 0], heldout_F2=s[:, 1], heldout_composite=comp,
                            heldout_score_new_scale=norm, own_fit_score_0to100=mdl_p["norm"]))
    tab.to_csv(OUTD / "REV_N12r_prev_scored_by_new_EFA.csv", index=False)
    a, b = tab[tab.group == "Active"], tab[tab.group == "Passive"]
    res["N12r"] = dict(test=L.mwu_greater(a.heldout_score_new_scale, b.heldout_score_new_scale),
                       test_two_sided_p=C.mwu_exact(a.heldout_score_new_scale, b.heldout_score_new_scale)["p"],
                       heldout_active_median=float(a.heldout_score_new_scale.median()),
                       heldout_passive_median=float(b.heldout_score_new_scale.median()),
                       factor_tests={f: L.mwu_greater(a[f], b[f]) for f in ("heldout_F1", "heldout_F2")},
                       new_fit_own_scores_active_median=float(np.median(mdl_n["norm"][gn == "Active"])),
                       new_fit_own_scores_passive_median=float(np.median(mdl_n["norm"][gn == "Passive"])),
                       loading_alignment_new_to_prev=L.align_to(mdl_n["fa"].components_.T, mdl_p["fa"].components_.T)[2],
                       n_cols=int(mdl_n["keep"].sum()))
    print("N12r", json.dumps(res["N12r"], default=float))
    # ---- N13r: decoders fitted on all new mouse-days -> previous mouse-days
    Xn_, mkn, gn_, pern, _, fnn = L.build_features(new)
    Xp_ = L.build_like(prev, fnn, prev.Group.values.astype(str))
    chk = L.build_like(new, fnn, gn_)
    assert np.array_equal(np.isnan(chk), np.isnan(Xn_)) and np.allclose(np.nan_to_num(chk), np.nan_to_num(Xn_))
    prev_mk = prev.mouse_key.values.astype(str)
    prev_g = prev.Group.values.astype(str)
    prev_per = prev.Period.values.astype(str)
    mice = np.unique(prev_mk)
    gmouse = {m: prev_g[prev_mk == m][0] for m in mice}
    mats = {"raw": (Xn_, Xp_), "cohortz": (L.cohort_z(Xn_, fnn, np.array(["new"] * len(Xn_))),
                                          L.cohort_z(Xp_, fnn, np.array(["prev"] * len(Xp_))))}
    jl = []
    for prep in PREPS:
        for v in L.VARIANTS:
            for task in TASKS:
                cols = L.variant_cols(fnn, v, task)
                le = LabelEncoder().fit(L.CLASSES[task])
                y = le.transform(L.labels_for(task, new.Period.values.astype(str), gn_))
                jl.append((prep, v, task, cols, le, y))
    fits = Parallel(n_jobs=jobs, backend="loky")(
        delayed(L.fit_predict_job)(mats[prep][0][:, cols], y, mats[prep][1][:, cols]) for prep, v, task, cols, le, y in jl)
    rng = np.random.default_rng(20261202)
    mc = [{m: dict(zip(L.PERIOD_ORDER, rng.permutation(L.PERIOD_ORDER))) for m in mice} for _ in range(n_mc)]
    consistent = [dict(zip(L.PERIOD_ORDER, p)) for p in itertools.permutations(L.PERIOD_ORDER)]
    combos = list(itertools.combinations(mice, 6))
    rows, pm_rows = [], []
    for (prep, v, task, cols, le, y), (pred_i, proba) in zip(jl, fits):
        pred = le.inverse_transform(pred_i)
        yt = L.labels_for(task, prev_per, prev_g)
        r = L.evaluate_classification(yt, pred, prev_mk)
        rec = dict(prep=prep, variant=v, task=task, n_features=len(cols), per_mouse_acc=r["per_mouse_acc"], accuracy=r["accuracy"])
        for p in L.PERIOD_ORDER:
            s_ = prev_per == p
            rec[f"acc_{p}"] = float(np.mean(pred[s_] == yt[s_]))
        if task == "group":
            stats_ = np.array([L.per_mouse_acc(np.array(["Active" if m in set(act) else "Passive" for m in prev_mk]), pred, prev_mk)
                               for act in combos])
            rec["perm_p_exact_3003"] = float(np.mean(stats_ >= r["per_mouse_acc"] - 1e-12))
            pa = proba[:, list(le.classes_).index("Active")]
            nond = prev_per != "During"
            mpv = {m: float(np.mean(pa[prev_mk == m])) for m in mice}
            mpv_nd = {m: float(np.mean(pa[(prev_mk == m) & nond])) for m in mice}
            t = L.mwu_greater([mpv[m] for m in mice if gmouse[m] == "Active"], [mpv[m] for m in mice if gmouse[m] == "Passive"])
            t2 = L.mwu_greater([mpv_nd[m] for m in mice if gmouse[m] == "Active"], [mpv_nd[m] for m in mice if gmouse[m] == "Passive"])
            rec.update(meanPActive_AUC=t["AUC"], meanPActive_p_one_sided=t["p_one_sided"],
                       meanPActive_noDuring_AUC=t2["AUC"], meanPActive_noDuring_p_one_sided=t2["p_one_sided"],
                       acc_without_During=float(np.mean(pred[nond] == yt[nond])),
                       per_mouse_acc_without_During=L.per_mouse_acc(yt[nond], pred[nond], prev_mk[nond]))
            for m in mice:
                s_ = prev_mk == m
                pm_rows.append(dict(prep=prep, variant=v, mouse_key=m, group=gmouse[m], mean_P_Active=mpv[m],
                                    mean_P_Active_without_During=mpv_nd[m], acc=float(np.mean(pred[s_] == yt[s_]))))
        else:
            obs = r["per_mouse_acc"]
            cons = np.array([L.per_mouse_acc(L.labels_for(task, np.array([pp[x] for x in prev_per]), prev_g), pred, prev_mk)
                             for pp in consistent])
            mcs = np.array([L.per_mouse_acc(L.labels_for(task, L.block_perm_labels(prev_per.copy(), prev_mk, pp), prev_g), pred, prev_mk)
                            for pp in mc])
            rec.update(perm_p_consistent_120=float(np.mean(cons >= obs - 1e-12)),
                       perm_p_mc_per_mouse=float((1 + np.sum(mcs >= obs - 1e-12)) / (1 + len(mcs))), perm_null_mc_mean=float(mcs.mean()),
                       guess_most_common=float(pd.Series(yt).value_counts(normalize=True).iloc[0]))
        rows.append(rec)
        print(f"  N13r {prep:7s} {v:12s} {task:9s} per-mouse acc {rec['per_mouse_acc']:.3f}", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUTD / "REV_N13r_new_decoders_on_prev.csv", index=False)
    pd.DataFrame(pm_rows).to_csv(OUTD / "REV_N13r_group_per_mouse.csv", index=False)
    # ---- FX03r: k-means (S10 design A) fitted on the 8 new mice -> the 14 previous mice
    new_tab = pd.read_csv(L.NEW_STEP10)
    prev_tab = pd.read_csv(L.PREV_STEP10)
    gnew = new.groupby("mouse_key").Group.first().astype(str).to_dict()
    gprev = prev.groupby("mouse_key").Group.first().astype(str).to_dict()
    Xn10, mn10, labs = L.s10_matrix(new_tab, mice=sorted(gnew))
    Xp10, mp10, _ = L.s10_matrix(prev_tab, mice=sorted(gprev))
    gn10 = np.array([gnew[m] for m in mn10])
    gp10 = np.array([gprev[m] for m in mp10])
    Zn, prep10 = L.s10_prep_fit(Xn10)
    parts = set()
    for seed in range(50):
        km_ = L.kmeans_fit(Zn, seed)
        parts.add(frozenset(frozenset(np.flatnonzero(km_.labels_ == c)) for c in np.unique(km_.labels_)))
    km = L.kmeans_fit(Zn, 0)
    lab = km.labels_
    maj = {c: pd.Series(gn10[lab == c]).value_counts().idxmax() for c in (0, 1)}
    pr_cols = [i for i, l in enumerate(np.array(labs)[prep10["keep"]]) if l.startswith("pr_breakpoint_d") and
               int(l.split("_d")[-1]) in (11, 12, 13, 17, 18)]
    hm = int(np.argmax([km.cluster_centers_[c, pr_cols].mean() for c in (0, 1)]))
    Zp = L.s10_prep_apply(Xp10, prep10)
    dist = np.linalg.norm(Zp[:, None, :] - km.cluster_centers_[None, :, :], axis=2)
    assign = dist.argmin(axis=1)
    from scipy.stats import hypergeom
    n_act_hm = int(np.sum((assign == hm) & (gp10 == "Active")))
    n_hm = int(np.sum(assign == hm))
    p_hyper = float(hypergeom.sf(n_act_hm - 1, len(gp10), int(np.sum(gp10 == "Active")), n_hm)) if n_hm else np.nan
    ft = pd.DataFrame(dict(mouse_key=mp10, group=gp10, new_kmeans_cluster=assign, cluster_majority_group=[maj[c] for c in assign],
                           in_high_motivation_cluster=(assign == hm), dist0=dist[:, 0], dist1=dist[:, 1],
                           n_missing_cells=np.isnan(Xp10).sum(axis=1)))
    ft.to_csv(OUTD / "REV_FX03r_prev_assigned_to_new_kmeans.csv", index=False)
    res["FX03r"] = dict(new_fit_cluster_groups={int(c): pd.Series(gn10[lab == c]).value_counts().to_dict() for c in (0, 1)},
                        new_fit_partitions_50_seeds=len(parts), high_motivation_cluster=hm, hm_majority=maj[hm],
                        prev_active_in_hm=n_act_hm, prev_passive_in_hm=int(np.sum((assign == hm) & (gp10 == "Passive"))),
                        prev_correct_by_majority=int(np.sum(np.array([maj[c] for c in assign]) == gp10)), n_prev=len(gp10),
                        p_hypergeom_one_sided=p_hyper, n_columns=int(prep10["keep"].sum()))
    print("FX03r", json.dumps(res["FX03r"], default=str))
    (OUTD / "REV_results.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print(f"  reverse done [{time.time() - t0:.0f} s]")
    return R, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", nargs="+", default=["pooled", "perm", "efa", "reverse"])
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--n-perm", type=int, default=200)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    C.background()
    prev, new, pool, (np_, nn_) = L.load_both()
    print(f"previous {len(prev)} rows / {prev.mouse_key.nunique()} mice, new {len(new)} / {new.mouse_key.nunique()}; "
          f"P09 rows masked {np_} + {nn_}")
    t0 = time.time()
    if "pooled" in a.parts:
        part_pooled(pool, a.jobs)
    if "perm" in a.parts:
        part_perm(pool, a.jobs, a.n_perm)
    if "efa" in a.parts:
        part_efa(prev, new, pool)
    if "reverse" in a.parts:
        part_reverse(prev, new, a.jobs)
    print(f"all done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
