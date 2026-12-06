# PORT 2026-12-02 (agent M): NEW driver. Functions COPIED unchanged from agent G's drug-filter port
#   tools\posthoc\port_py\G\dfx_core.py (Basis, hist_feats, fit_ridge, fit_std, shape) and G\story_model.py (rho_at, auc,
#   the session / lick-table rules), which are themselves copies of the PP originals drug_filter.py / drug_filter_stats.py /
#   story_model.py (G and PP unchanged; J's prevcohort_paths.py / make_events_780.py show the same rules on the previous
#   cohort). New here: two cohorts in one lick table, the cohort term, the 780-s cut for both cohorts.
r"""m06_df_lib.py (data + model functions of m06_drugfilter.py; imported by the joblib workers) - C02 drug filter (the November-deck pause GLM) on the combined cohorts with a cohort term.

At every lick: logit P(a pause >= 30 s starts now) = b (+ cohort) + sum_k h_R(t - t_k) + sum_l h_L(t - t_l); 8 raised-cosine
bumps on log(1 + lag), centres 2-600 s, window 900 s, ridge lambda 10 on z-scored features (intercept free), 40 Newton
steps. Drug-free days 4-5 + 14-16, morphine days 11-13 + 17-18; Passive group days 6-10 out (replay); PR sessions with
>= 20 licks and >= 2 rewards; session 1. Drug filter = morphine-day reward filter - drug-free reward filter (same group).
Events: frame-sampled Lick_TTL / Injector_TTL onsets on CamTime_rel_s (previous: the package's run009_events.pkl = the
published input; new: agent E's final B0 cache events_work_run_032.pkl), both CUT TO THE FIRST 780 s (between-cohort
window; J's make_events_780.py rule: onsets <= 780 s, duration = min(duration, 780)).
Fits: (a) each cohort alone (previous must equal agent J's window780 result), (b) pooled + cohort intercept,
(c) pooled without a cohort term. Bands: 400 bootstrap draws, mice resampled WITH replacement within cohort x group,
the same drawn mice for both day types (G's paired bootstrap, stratified by cohort). Held-out: leave one mouse out within
each group (10 Active, 12 Passive), per-mouse AUC on the mouse's own licks.
Output: COMBINED\C02_drugfilter\ (csv, npz, png, README)
Built at import: the lick table of both cohorts (about 10-30 s).
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import pickle
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ["PYTHONPATH"] = str(HERE) + os.pathsep + os.environ.get("PYTHONPATH", "")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import m_common as C  # noqa: E402

OUTD = C.OUT / "C02_drugfilter"
OUTD.mkdir(parents=True, exist_ok=True)
EV = {"prev": Path(r"<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\_unzipped_opioid_posthoc_portable_20261112"
                   r"\opioid_posthoc_portable\python\autoresearch\drug_filter_model\data_extract\run009_events.pkl"),
      "new": C.POSTHOC / "final" / "PYB" / "data" / "events_work_run_032.pkl"}
J780 = C.POSTHOC / "PREV_new_methods" / "D_common" / "window780" / "D_base"
CUT = 780.0
PAUSE = 30.0
LAM = 10.0
FREE_DAYS, MOR_DAYS = (4, 5, 14, 15, 16), (11, 12, 13, 17, 18)
PHASE_DAYS = set(range(4, 19))
TAU_RHO, RHO0 = 60.0, 1 / 120


# ------------------------------------------------------------------------------------------------ copied (G dfx_core / story_model)
class Basis:
    def __init__(self, nb=8, c_lo=2.0, c_hi=600.0, window=900.0):
        self.nb, self.c_lo, self.c_hi, self.window = nb, c_lo, c_hi, window
        self.XC = np.linspace(np.log(1 + c_lo), np.log(1 + c_hi), nb)
        self.SP = self.XC[1] - self.XC[0]

    def __call__(self, lag):
        x = np.log(1 + np.maximum(lag, 0))[..., None]
        return 0.5 * (1 + np.cos(np.clip((x - self.XC) * np.pi / (2 * self.SP), -np.pi, np.pi)))


TAU = np.logspace(0, np.log10(900), 200)


def hist_feats(t_now, events, basis, exclude_self=False):
    lag = t_now[:, None] - events[None, :]
    ok = (lag > 0) if exclude_self else (lag >= 0)
    ok &= lag <= basis.window
    return (basis(np.where(ok, lag, 0)) * ok[..., None]).sum(1)


def fit_ridge(A, y, lam, iters=40):
    A1 = np.column_stack([np.ones(len(y)), A])
    w = np.zeros(A1.shape[1])
    R = lam * np.eye(A1.shape[1])
    R[0, 0] = 0
    for _ in range(iters):
        p = 1 / (1 + np.exp(-np.clip(A1 @ w, -30, 30)))
        H = -(A1 * (p * (1 - p))[:, None]).T @ A1 - R - 1e-6 * np.eye(len(w))
        w -= np.linalg.solve(H, A1.T @ (y - p) - R @ w)
    return w


def fit_std(A, y, lam):
    mu, sd = A.mean(0), A.std(0) + 1e-9
    return fit_ridge((A - mu) / sd, y, lam), mu, sd


def rho_at(times, R):
    out = np.zeros(len(times))
    for r in R:
        k = times >= r
        out[k] += np.exp(-(times[k] - r) / TAU_RHO)
    return out / TAU_RHO


def auc(p, y):
    order = np.argsort(p)
    ranks = np.empty(len(p))
    ranks[order] = np.arange(1, len(p) + 1)
    n1 = y.sum()
    n0 = len(y) - n1
    return float((ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def shape(curve, lo=None, hi=None):
    t = TAU
    m1 = (t >= 1) & (t <= 8)
    m2 = (t >= 5) & (t <= 23)
    out = {"peak_1_8s": float(np.nanmax(curve[m1])), "peak_1_8s_at_s": float(t[m1][np.nanargmax(curve[m1])]),
           "min_5_23s": float(np.nanmin(curve[m2])), "min_5_23s_at_s": float(t[m2][np.nanargmin(curve[m2])])}
    if lo is not None and hi is not None:
        def runs(mask):
            r, start = [], None
            for i, v in enumerate(mask):
                if v and start is None:
                    start = i
                if (not v or i == len(mask) - 1) and start is not None:
                    end = i if v else i - 1
                    r.append(f"{t[start]:.1f}-{t[end]:.1f} s")
                    start = None
            return "; ".join(r) if r else "none"
        out["band_above_0"] = runs(lo > 0)
        out["band_below_0"] = runs(hi < 0)
    return out


# ------------------------------------------------------------------------------------------------ lick table, both cohorts
MAN = C.manifest()
GROUP = dict(zip(MAN.mouse_key, MAN.group))
COH = dict(zip(MAN.mouse_key, MAN.cohort))
BASIS = Basis()
rows, FRs, FLs, cut_counts = [], [], [], {"prev": [0, 0], "new": [0, 0]}
for coh, path in EV.items():
    E = pickle.load(open(path, "rb"))
    for (m, day, s), v in sorted(E.items()):
        m, day, s = str(m), int(day), int(s)
        if day not in PHASE_DAYS or m not in GROUP or COH[m] != coh or s != 1:
            continue
        L0, R0 = np.sort(np.asarray(v["lick_on"], float)), np.sort(np.asarray(v["reward_on"], float))
        Lc, Rc = L0[L0 <= CUT], R0[R0 <= CUT]
        cut_counts[coh][0] += len(L0) - len(Lc)
        cut_counts[coh][1] += len(R0) - len(Rc)
        T = min(float(v["duration_s"]), CUT)
        beh = v["paradigm"] == "Progressive Ratio" and not (GROUP[m] == "Passive" and 6 <= day <= 10)
        if not (beh and len(Lc) >= 20 and len(Rc) >= 2):
            continue
        gap = np.r_[np.diff(Lc), T - Lc[-1]]
        rho = rho_at(Lc, Rc)
        for i in range(len(Lc)):
            rows.append((coh, m, day, GROUP[m], Lc[i], rho[i], float(gap[i] >= PAUSE)))
        FRs.append(hist_feats(Lc, Rc, BASIS))
        FLs.append(hist_feats(Lc, Lc, BASIS, exclude_self=True))
COHA = np.array([r[0] for r in rows])
MOUSE = np.array([r[1] for r in rows])
DAY = np.array([r[2] for r in rows])
GRP = np.array([r[3] for r in rows])
Y = np.array([r[6] for r in rows])
_lr = np.log(np.array([r[5] for r in rows]) + RHO0)
FR, FL = np.vstack(FRs), np.vstack(FLs)
CI = (COHA == "new").astype(float)                      # cohort indicator (1 = new)
Zc = {}
for c in C.COHORTS:                                      # reward-rate z as in each cohort's own analysis (its own MU / SD)
    s = COHA == c
    Zc[c] = (_lr - _lr[s].mean()) / _lr[s].std()
ZOWN = np.where(COHA == "new", Zc["new"], Zc["prev"])
ZPOOL = (_lr - _lr.mean()) / _lr.std()
SEL = {(g, dn): (GRP == g) & np.isin(DAY, FREE_DAYS if dn == "free" else MOR_DAYS)
       for g in ("Active", "Passive") for dn in ("free", "mor")}
PHI = BASIS(TAU)
NB = BASIS.nb


def kernels_from(rows_idx, design):
    """fit on the given rows; returns dict of reward / lick filters (log-odds per event) for each cohort."""
    y = Y[rows_idx]
    if design == "separate":                      # one cohort only: [FR, FL]
        A = np.column_stack([FR[rows_idx], FL[rows_idx]])
        w, mu, sd = fit_std(A, y, LAM)
        wr = w[1:] / sd
        return dict(kr=PHI @ wr[:NB], kl=PHI @ wr[NB:2 * NB])
    if design == "pooled_nocohort":
        A = np.column_stack([FR[rows_idx], FL[rows_idx]])
        w, mu, sd = fit_std(A, y, LAM)
        wr = w[1:] / sd
        return dict(kr=PHI @ wr[:NB], kl=PHI @ wr[NB:2 * NB])
    if design == "pooled_cohort":                 # [FR, FL, cohort]
        A = np.column_stack([FR[rows_idx], FL[rows_idx], CI[rows_idx]])
        w, mu, sd = fit_std(A, y, LAM)
        wr = w[1:] / sd
        return dict(kr=PHI @ wr[:NB], kl=PHI @ wr[NB:2 * NB], cohort_coef=float(wr[2 * NB]))
    raise ValueError(design)


def drug_filters(mice_by_group=None):
    """drug filter per group for: prev alone, new alone, pooled + cohort, pooled without cohort.
    mice_by_group: {group: array of mouse keys (with repeats)} or None = all mice."""
    out = {}
    for g in ("Active", "Passive"):
        for dn in ("free", "mor"):
            sel = SEL[(g, dn)]
            if mice_by_group is None:
                idx_all = np.flatnonzero(sel)
            else:
                idx_all = np.concatenate([np.flatnonzero(sel & (MOUSE == m)) for m in mice_by_group[g]])
            for c in C.COHORTS:
                idx = idx_all[COHA[idx_all] == c]
                out[(g, dn, c)] = kernels_from(idx, "separate")["kr"]
            out[(g, dn, "pooled")] = kernels_from(idx_all, "pooled_cohort")["kr"]
            out[(g, dn, "pooled_nocohort")] = kernels_from(idx_all, "pooled_nocohort")["kr"]
    df = {}
    for g in ("Active", "Passive"):
        for k in ("prev", "new", "pooled", "pooled_nocohort"):
            df[(g, k)] = out[(g, "mor", k)] - out[(g, "free", k)]
        df[(g, "new_minus_prev")] = df[(g, "new")] - df[(g, "prev")]
    return df


def boot_one(seed):
    rng = np.random.default_rng(seed)
    pick = {}
    for g in ("Active", "Passive"):
        ms = []
        for c in C.COHORTS:
            pool = np.unique(MOUSE[(GRP == g) & (COHA == c) & (SEL[(g, "free")] | SEL[(g, "mor")])])
            ms += list(rng.choice(pool, len(pool)))
        pick[g] = np.array(ms)
    return drug_filters(pick)


# ------------------------------------------------------------------------------------------------ held-out (LOMO in group)
def predict_rows(tr, te, feats):
    A_tr, A_te = feats(tr), feats(te)
    w, mu, sd = fit_std(A_tr, Y[tr], LAM if A_tr.shape[1] > 2 else 0.0)
    A = (A_te - mu) / sd
    return 1 / (1 + np.exp(-np.clip(np.column_stack([np.ones(len(A)), A]) @ w, -30, 30)))


MODELS = {
    "reward rate + cohort": lambda s: np.column_stack([ZOWN[s], CI[s]]),
    "reward filter + cohort": lambda s: np.column_stack([FR[s], CI[s]]),
    "reward + lick filters + cohort": lambda s: np.column_stack([FR[s], FL[s], CI[s]]),
    "reward + lick filters, cohort-specific (x cohort)": lambda s: np.column_stack([FR[s], FL[s], CI[s], CI[s][:, None] * FR[s],
                                                                                   CI[s][:, None] * FL[s]]),
}


def lomo_table():
    rows_ = []
    for (g, dn), sel in SEL.items():
        mice = np.unique(MOUSE[sel])
        for m in mice:
            te = np.flatnonzero(sel & (MOUSE == m))
            tr = np.flatnonzero(sel & (MOUSE != m))
            if not (0 < Y[te].sum() < len(te)):
                continue
            c = COHA[te][0]
            for nm, fn in MODELS.items():
                p = predict_rows(tr, te, fn)
                rows_.append(dict(group=g, days=dn, mouse=m, cohort=c, model=nm, auc=auc(p, Y[te]), n_licks=len(te),
                                  n_pauses=int(Y[te].sum())))
            # own cohort only (the cohort's own analysis: train on the other mice of the same cohort, no cohort term)
            tr_own = np.flatnonzero(sel & (MOUSE != m) & (COHA == c))
            for nm, fn in (("reward rate, own cohort only", lambda s: ZOWN[s][:, None]),
                           ("reward + lick filters, own cohort only", lambda s: np.column_stack([FR[s], FL[s]]))):
                p = predict_rows(tr_own, te, fn)
                rows_.append(dict(group=g, days=dn, mouse=m, cohort=c, model=nm, auc=auc(p, Y[te]), n_licks=len(te),
                                  n_pauses=int(Y[te].sum())))
    return pd.DataFrame(rows_)


def paired_tests(A):
    comps = [("grip loss: reward rate, drug-free vs morphine days", ("free", "reward rate + cohort"), ("mor", "reward rate + cohort")),
             ("morphine days: reward + lick filters vs reward rate", ("mor", "reward + lick filters + cohort"), ("mor", "reward rate + cohort")),
             ("morphine days: reward filter vs reward rate", ("mor", "reward filter + cohort"), ("mor", "reward rate + cohort")),
             ("morphine days: + lick filter vs reward filter", ("mor", "reward + lick filters + cohort"), ("mor", "reward filter + cohort")),
             ("morphine days: cohort-specific vs shared filters (+ cohort)", ("mor", "reward + lick filters, cohort-specific (x cohort)"),
              ("mor", "reward + lick filters + cohort")),
             ("morphine days: shared pooled filters vs own-cohort-only filters", ("mor", "reward + lick filters + cohort"),
              ("mor", "reward + lick filters, own cohort only")),
             ("drug-free days: shared pooled filters vs own-cohort-only filters", ("free", "reward + lick filters + cohort"),
              ("free", "reward + lick filters, own cohort only"))]
    piv = A.pivot_table(index=["group", "cohort", "mouse"], columns=["days", "model"], values="auc")
    out = []
    for g in ("Active", "Passive"):
        sub = piv.loc[g]
        for lab, a, b in comps:
            if a not in sub.columns or b not in sub.columns:
                continue
            d = (sub[a] - sub[b]).dropna()
            for scope in ("prev", "new", "pooled"):
                dd = d if scope == "pooled" else d[d.index.get_level_values(0) == scope]
                sr = C.signrank_exact(dd.values)
                out.append(dict(group=g, comparison=lab, scope=scope, n_mice=len(dd), mean_a=float(sub.loc[dd.index, a].mean()),
                                mean_b=float(sub.loc[dd.index, b].mean()), n_a_gt_b=int((dd > 0).sum()), p_signrank_exact=sr["p"],
                                p_floor=sr["p_min"]))
    return pd.DataFrame(out)
