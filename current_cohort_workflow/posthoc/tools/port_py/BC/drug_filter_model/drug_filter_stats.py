# PORT_SOURCE: python\autoresearch\drug_filter_model\drug_filter_stats.py sha256=5c1742c06e9c08ba03d9097734653ad33ae9fceefe38206820da02e00014d2db (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - output: PYB\data_extract\drug_filter_stats.json (was data_extract\ next to the code); importing this module rewrites it, as in the original (B4 imports it)
#   - kept: fixed lambda 10, per-mouse leave-one-mouse-out AUC, Wilcoxon signed-rank two-sided paired by mouse (with 4 mice per group the smallest possible two-sided p is 0.125)
"""Statistics for the drug-filter slides (PI rule: n per group and the test on every data panel). Real run_009 data.

Same features and fits as drug_filter.py (8 log-raised-cosine bumps, 1 s - 15 min, ridge lambda 10, pause >= 30 s,
morphine days = 11-13 and 17-18, drug-free days = Pre + abstinence), but the leave-one-mouse-out score is kept PER MOUSE
(AUC on the held-out mouse's own licks), so models can be compared with a paired test across mice:
  - gap:   reward-rate AUC, drug-free vs morphine days, same mouse (Wilcoxon signed-rank, two-sided)
  - gain:  morphine days, reward + lick filters vs reward rate alone, same mouse (Wilcoxon signed-rank, two-sided)
lambda is fixed at 10 (drug_filter.py took the best of 1/10/100 on the held-out data, which is slightly optimistic).
Output: data_extract/drug_filter_stats.json
"""
import json
import os
from pathlib import Path

os.environ.setdefault("PAUSE_S", "30")
import numpy as np
from scipy.stats import wilcoxon

import story_model as sm
import newcohort_paths as npth  # PORT 2026-12-01: new-cohort output folder

HERE = Path(__file__).parent
KEYS = list(dict.fromkeys(sm.KEY))
NB, LAM = 8, 10.0
XC = np.linspace(np.log(1 + 2), np.log(1 + 600), NB)
SPACING = XC[1] - XC[0]


def basis(lag):
    x = np.log(1 + np.maximum(lag, 0))[..., None]
    return 0.5 * (1 + np.cos(np.clip((x - XC) * np.pi / (2 * SPACING), -np.pi, np.pi)))


def hist_feats(t_now, events, exclude_self=False):
    lag = t_now[:, None] - events[None, :]
    ok = (lag > 0) if exclude_self else (lag >= 0)
    ok &= lag <= 900
    return (basis(np.where(ok, lag, 0)) * ok[..., None]).sum(1)


FR = np.vstack([hist_feats(sm.SESS[k]["L"], sm.SESS[k]["R"]) for k in KEYS])
FL = np.vstack([hist_feats(sm.SESS[k]["L"], sm.SESS[k]["L"], exclude_self=True) for k in KEYS])
GAP = np.concatenate([np.r_[np.diff(sm.SESS[k]["L"]), sm.SESS[k]["T"] - sm.SESS[k]["L"][-1]] for k in KEYS])
Y = (GAP >= sm.LONG).astype(float)
MATCH = np.isin(sm.DAY, [11, 12, 13, 17, 18])
SEL = {(g, dn): (sm.GRP == g) & (sm.FREE if dn == "free" else (sm.MORD & MATCH))
       for g in ("Active", "Passive") for dn in ("free", "mor")}
MODELS = {"reward rate": (lambda s: sm.Z[s][:, None], 0.0), "reward filter": (lambda s: FR[s], LAM),
          "reward + lick filters": (lambda s: np.column_stack([FR[s], FL[s]]), LAM)}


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


def loo(fn, lam, sel):
    p = np.full(len(Y), np.nan)
    per = {}
    for m in np.unique(sm.MOUSE[sel]):
        te, tr = sel & (sm.MOUSE == m), sel & (sm.MOUSE != m)
        A_tr = fn(tr)
        mu, sd = A_tr.mean(0), A_tr.std(0) + 1e-9
        w = fit_ridge((A_tr - mu) / sd, Y[tr], lam)
        A = (fn(te) - mu) / sd
        p[te] = 1 / (1 + np.exp(-np.clip(np.column_stack([np.ones(len(A)), A]) @ w, -30, 30)))
        if 0 < Y[te].sum() < te.sum():
            per[str(m)] = float(sm.auc(p[te], Y[te]))
    return float(sm.auc(p[sel], Y[sel])), per


out = {"lambda": LAM, "pause_s": sm.LONG, "pooled": {}, "per_mouse": {}, "counts": {}, "tests": {}}
for (g, dn), sel in SEL.items():
    key = f"{g}|{dn}"
    out["counts"][key] = {"mice": int(len(np.unique(sm.MOUSE[sel]))), "licks": int(sel.sum()), "pauses": int(Y[sel].sum()),
                          "sessions": int(len({(sm.MOUSE[i], sm.DAY[i]) for i in np.flatnonzero(sel)}))}
    out["pooled"][key], out["per_mouse"][key] = {}, {}
    for nm, (fn, lam) in MODELS.items():
        out["pooled"][key][nm], out["per_mouse"][key][nm] = loo(fn, lam, sel)


def paired(a, b):
    ms = sorted(set(a) & set(b))
    x, y = np.array([a[m] for m in ms]), np.array([b[m] for m in ms])
    r = wilcoxon(x, y, alternative="two-sided")
    return {"n_mice": len(ms), "mean_a": float(x.mean()), "mean_b": float(y.mean()), "n_a_greater": int((x > y).sum()),
            "W": float(r.statistic), "p_two_sided": float(r.pvalue), "test": "Wilcoxon signed-rank, two-sided, paired by mouse"}


for g in ("Active", "Passive"):
    pm = out["per_mouse"]
    out["tests"][f"{g} gap: reward rate, drug-free vs morphine"] = paired(pm[f"{g}|free"]["reward rate"],
                                                                         pm[f"{g}|mor"]["reward rate"])
    out["tests"][f"{g} gain: morphine days, filters vs reward rate"] = paired(pm[f"{g}|mor"]["reward + lick filters"],
                                                                             pm[f"{g}|mor"]["reward rate"])
    out["tests"][f"{g} gain: morphine days, reward filter vs reward rate"] = paired(pm[f"{g}|mor"]["reward filter"],
                                                                                   pm[f"{g}|mor"]["reward rate"])
(npth.DX / "drug_filter_stats.json").write_text(json.dumps(out, indent=1))  # PORT 2026-12-01: was HERE / "data_extract"
print(json.dumps({"pooled": out["pooled"], "counts": out["counts"], "tests": out["tests"]}, indent=1))
