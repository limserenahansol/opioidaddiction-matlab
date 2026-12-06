# PORT_SOURCE: python\autoresearch\drug_filter_model\craving_tests.py sha256=e2332d15c15aef0867a557bedf20d974fe1744c2f2131888e476ad23f76923bf (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - output: PYB\data_extract\craving_tests.json (was data_extract\ next to the code)
#   - kept: pause >= 30 s, satiety taus 30-900 s, leave-one-mouse-out AUCs, 1000 mouse resamples (seed 0)
"""Craving model tests on the real run_009 data (pause = no lick >= 30 s, the objective criterion 27 s rounded).

Craving idea: each reward relieves craving; craving builds back while the mouse does not drink. As a variable:
    satiety_tau(t) = sum over rewards before t of exp(-(t - t_k) / tau);   craving = - satiety
1. Pause length vs intake just before the pause: do pauses after more intake last longer (morphine days only)?
2. Two-sided model: stop decisions (per lick) and come-back decisions (per second of pause) with reward rate alone vs
   reward rate + satiety, scored on new mice (leave-one-mouse-out AUC), drug-free vs morphine days.
Output: data_extract/craving_tests.json
"""
import json
from pathlib import Path

import numpy as np

import story_model as sm
import newcohort_paths as npth  # PORT 2026-12-01: new-cohort output folder

HERE = Path(__file__).parent
P_TH = 30.0
TAUS = [30, 60, 120, 300, 600, 900]
BEH_KEYS = list(dict.fromkeys(sm.KEY))
OUT = {"pause_threshold_s": P_TH}


def sat_at(times, R, tau):
    out = np.zeros(len(times))
    for r in R:
        k = times >= r
        out[k] += np.exp(-(times[k] - r) / tau)
    return out


def loo_auc_groups(Y, feats, groups, sel):
    p_all = np.full(len(Y), np.nan)
    for m in np.unique(groups[sel]):
        te, tr = sel & (groups == m), sel & (groups != m)
        A_tr = np.column_stack([f[tr] for f in feats])
        A_te = np.column_stack([f[te] for f in feats])
        mu, sd = A_tr.mean(0), A_tr.std(0) + 1e-12
        p_all[te] = sm.predict(sm.fit_logit((A_tr - mu) / sd, Y[tr]), (A_te - mu) / sd)
    return float(sm.auc(p_all[sel], Y[sel]))


# ---------------------------------------------------------------- per-lick table at the 30 s threshold
GAP_L = np.concatenate([np.r_[np.diff(sm.SESS[k]["L"]), sm.SESS[k]["T"] - sm.SESS[k]["L"][-1]] for k in BEH_KEYS])
Y30 = (GAP_L >= P_TH).astype(float)
SAT_L = {tau: np.concatenate([sat_at(sm.SESS[k]["L"], sm.SESS[k]["R"], tau) for k in BEH_KEYS]) for tau in TAUS}
OUT["n_pauses"] = int(Y30.sum())
OUT["rank_auc_reward_rate"] = {"free": sm.auc(-sm.Z[sm.FREE], Y30[sm.FREE]), "morphine": sm.auc(-sm.Z[sm.MORD], Y30[sm.MORD])}

# ---------------------------------------------------------------- 1. pause length vs intake before the pause
pz = []
for k in BEH_KEYS:
    S = sm.SESS[k]
    L, R, T = S["L"], S["R"], S["T"]
    g = np.r_[np.diff(L), T - L[-1]]
    for i in np.flatnonzero(g >= P_TH):
        t0 = L[i]
        pz.append(dict(mouse=S["mouse"], day=S["day"], M=S["M"], dur=float(g[i]), cens=int(i == len(L) - 1),
                       in3=int(np.sum((R > t0 - 180) & (R <= t0))), in5=int(np.sum((R > t0 - 300) & (R <= t0))),
                       total=int(np.sum(R <= t0)), t0=float(t0)))
OUT["pauses"] = pz


def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a)), np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])


rng = np.random.default_rng(0)
res1 = {}
for mflag, lab in ((0, "drug-free"), (1, "morphine")):
    rows = [p for p in pz if p["M"] == mflag and not p["cens"]]
    d = np.array([p["dur"] for p in rows])
    r_ = {}
    for key in ("in3", "in5", "total"):
        x = np.array([p[key] for p in rows], float)
        rho = spearman(x, d)
        mice = np.array([p["mouse"] for p in rows])
        um = np.unique(mice)
        boots = []
        for _ in range(1000):
            pick = rng.choice(um, len(um))
            idx = np.concatenate([np.flatnonzero(mice == m) for m in pick])
            boots.append(spearman(x[idx], d[idx]))
        r_[key] = {"spearman": rho, "ci95": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]}
    res1[lab] = {"n_uncensored": len(rows), **r_}
OUT["length_vs_intake"] = res1

# ---------------------------------------------------------------- 2. two-sided model
# stop side: per lick
stop = {}
for dn, sel in (("free", sm.FREE), ("morphine", sm.MORD)):
    base = loo_auc_groups(Y30, [sm.Z], sm.MOUSE, sel)
    by_tau = {tau: loo_auc_groups(Y30, [sm.Z, SAT_L[tau]], sm.MOUSE, sel) for tau in TAUS}
    stop[dn] = {"reward_rate": base, "plus_satiety": by_tau}
OUT["stop"] = stop
# come-back side: per second of pause, from 30 s after the last lick until the next lick (or session end)
rr = []
for k in BEH_KEYS:
    S = sm.SESS[k]
    L, R, T = S["L"], S["R"], S["T"]
    g = np.r_[np.diff(L), T - L[-1]]
    for i in np.flatnonzero(g >= P_TH):
        t0, t1 = L[i], L[i] + g[i]
        ts = np.arange(t0 + P_TH, t1, 1.0)
        if len(ts) == 0:
            continue
        ev = np.zeros(len(ts))
        if i < len(L) - 1:
            ev[-1] = 1.0                       # comes back within the last second
        z = sm.zf(sm.rho_at(ts, R))
        row = dict(mouse=S["mouse"], M=S["M"], lt=np.log(ts - t0), z=z, ev=ev,
                   **{f"s{tau}": sat_at(ts, R, tau) for tau in TAUS})
        rr.append(row)
RM = np.concatenate([[r["mouse"]] * len(r["ev"]) for r in rr])
RMF = np.concatenate([[r["M"]] * len(r["ev"]) for r in rr])
RLT = np.concatenate([r["lt"] for r in rr])
RZ = np.concatenate([r["z"] for r in rr])
REV = np.concatenate([r["ev"] for r in rr])
RS = {tau: np.concatenate([r[f"s{tau}"] for r in rr]) for tau in TAUS}
back = {}
for dn, mflag in (("free", 0), ("morphine", 1)):
    sel = RMF == mflag
    base = loo_auc_groups(REV, [RLT, RZ], RM, sel)
    by_tau = {tau: loo_auc_groups(REV, [RLT, RZ, RS[tau]], RM, sel) for tau in TAUS}
    # sign of the satiety weight at the best tau (full data)
    bt = max(by_tau, key=by_tau.get)
    A = np.column_stack([RLT[sel], RZ[sel], RS[bt][sel]])
    mu, sd = A.mean(0), A.std(0)
    w = sm.fit_logit((A - mu) / sd, REV[sel])
    back[dn] = {"n_seconds": int(sel.sum()), "n_comebacks": int(REV[sel].sum()), "time_only":
                loo_auc_groups(REV, [RLT], RM, sel), "reward_rate": base, "plus_satiety": by_tau, "best_tau": bt,
                "weights_at_best_tau(time, reward rate, satiety)": w[1:].tolist()}
OUT["come_back"] = back
for dn, sel in (("free", sm.FREE), ("morphine", sm.MORD)):
    bt = max(stop[dn]["plus_satiety"], key=stop[dn]["plus_satiety"].get)
    A = np.column_stack([sm.Z[sel], SAT_L[bt][sel]])
    mu, sd = A.mean(0), A.std(0)
    w = sm.fit_logit((A - mu) / sd, Y30[sel])
    stop[dn]["best_tau"] = bt
    stop[dn]["weights_at_best_tau(reward rate, satiety)"] = w[1:].tolist()
(npth.DX / "craving_tests.json").write_text(  # PORT 2026-12-01: was HERE / "data_extract"
    json.dumps(OUT, indent=1, default=float), encoding="utf-8")
print(json.dumps({k: v for k, v in OUT.items() if k != "pauses"}, indent=1, default=float))
