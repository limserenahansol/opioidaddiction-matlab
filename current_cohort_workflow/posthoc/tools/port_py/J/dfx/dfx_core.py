# PORT_SOURCE (agent J): tools\posthoc\port_py\G\dfx_core.py sha256=5f41514f96357d7e8fa2b57794e896f826fc283f1790510270063bc56c1da052 (agent G; unchanged); copied 2026-12-02 by agent J. Only change: pair_bootstrap_difference draws yoke families (the Passive entry of a family may be a list of 2 mice).
# PORT_SOURCE: python\autoresearch\drug_filter_model\drug_filter.py sha256=e129c796c4ef401135e11aaf09e9190bc23951ea89b1df7ebcb1777ac4207dce + drug_filter_stats.py sha256=5c1742c06e9c08ba03d9097734653ad33ae9fceefe38206820da02e00014d2db (PP originals unchanged); functions copied 2026-12-02 by agent G from the agent-E ports tools\posthoc\port_py\BC\drug_filter_model\drug_filter.py sha256=22c9d60dcd2da74e79683ef2ed90cfd575ac506c80351623cf30e1594c58a279 and drug_filter_stats.py sha256=e4c82e489272a1b8f677ce5f968b4de203ee80e7b5b62fdbeeb339a452d0effb (BC unchanged)
# PORT 2026-12-02 (agent G): the copied functions (basis, hist_feats, fit_ridge, fit_std, loo per mouse, kernels) take the
#   settings the originals fix as module constants as ARGUMENTS (bump number / centres, history window, lambda, pause cut,
#   day sets), so D01-D05 can vary them; with the defaults they are the originals (checked against agent E's final JSONs
#   by dfx_run.py 'verify').
r"""dfx_core.py - the drug-filter pause GLM (PP block B) with its settings as arguments. Agent G, 2026-12-02.

At every lick: logit P(a pause >= PAUSE s starts now) = b + sum_k h_R(t - t_k) + sum_l h_L(t - t_l), filters = sums of NB
raised-cosine bumps on log(1 + lag) (centres c_lo..c_hi s), lags <= window s, ridge logistic (lambda) on z-scored features,
40 Newton steps, intercept unpenalised. Drug filter = morphine-day reward filter - drug-free reward filter (same group).
"""
from __future__ import annotations

import numpy as np

import story_model as sm

KEYS = list(dict.fromkeys(sm.KEY))
TAU = np.logspace(0, np.log10(900), 200)


class Basis:
    def __init__(self, nb=8, c_lo=2.0, c_hi=600.0, window=900.0):
        self.nb, self.c_lo, self.c_hi, self.window = nb, c_lo, c_hi, window
        self.XC = np.linspace(np.log(1 + c_lo), np.log(1 + c_hi), nb)
        self.SP = self.XC[1] - self.XC[0]

    def __call__(self, lag):
        x = np.log(1 + np.maximum(lag, 0))[..., None]
        return 0.5 * (1 + np.cos(np.clip((x - self.XC) * np.pi / (2 * self.SP), -np.pi, np.pi)))

    def label(self):
        return f"{self.nb} bumps, centres {self.c_lo:g}-{self.c_hi:g} s, window {self.window:g} s"


def hist_feats(t_now, events, basis, exclude_self=False):
    """sum over past events of basis(t_now - t_event) (copied from drug_filter.py; window = basis.window)."""
    lag = t_now[:, None] - events[None, :]
    ok = (lag > 0) if exclude_self else (lag >= 0)
    ok &= lag <= basis.window
    return (basis(np.where(ok, lag, 0)) * ok[..., None]).sum(1)


def features(basis):
    FR = np.vstack([hist_feats(sm.SESS[k]["L"], sm.SESS[k]["R"], basis) for k in KEYS])
    FL = np.vstack([hist_feats(sm.SESS[k]["L"], sm.SESS[k]["L"], basis, exclude_self=True) for k in KEYS])
    return FR, FL


def n_rewards_last(window_s=60.0):
    """rewards in the last window_s seconds at each lick (lag 0..window_s, as the reward features: lag >= 0)."""
    out = []
    for k in KEYS:
        L, R = sm.SESS[k]["L"], sm.SESS[k]["R"]
        lag = L[:, None] - R[None, :]
        out.append(((lag >= 0) & (lag <= window_s)).sum(1).astype(float))
    return np.concatenate(out)


GAP = np.concatenate([np.r_[np.diff(sm.SESS[k]["L"]), sm.SESS[k]["T"] - sm.SESS[k]["L"][-1]] for k in KEYS])
assert len(GAP) == len(sm.Z)


def labels(pause_s=30.0):
    return (GAP >= pause_s).astype(float)


def selections(free_days=(4, 5, 14, 15, 16), mor_days=(11, 12, 13, 17, 18)):
    """{(group, 'free' | 'mor'): bool mask over licks}; default = the original's water vs morphine day types."""
    return {(g, dn): (sm.GRP == g) & np.isin(sm.DAY, list(free_days if dn == "free" else mor_days))
            for g in ("Active", "Passive") for dn in ("free", "mor")}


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


def loo(fn, Y, sel, lam):
    """leave-one-mouse-out (drug_filter_stats.loo): pooled AUC and per-mouse AUC on the held-out mouse's own licks."""
    p = np.full(len(Y), np.nan)
    per = {}
    for m in np.unique(sm.MOUSE[sel]):
        te, tr = sel & (sm.MOUSE == m), sel & (sm.MOUSE != m)
        w, mu, sd = fit_std(fn(tr), Y[tr], lam)
        A = (fn(te) - mu) / sd
        p[te] = 1 / (1 + np.exp(-np.clip(np.column_stack([np.ones(len(A)), A]) @ w, -30, 30)))
        if 0 < Y[te].sum() < te.sum():
            per[str(m)] = float(sm.auc(p[te], Y[te]))
    return float(sm.auc(p[sel], Y[sel])), per


def kernels(FR, FL, Y, rows, basis, lam=10.0):
    """reward and lick filters (log-odds per event) on TAU from a fit on the given rows (drug_filter.kernels)."""
    A = np.column_stack([FR[rows], FL[rows]])
    w, mu, sd = fit_std(A, Y[rows], lam)
    wr = w[1:] / sd
    PHI = basis(TAU)
    nb = basis.nb
    kr, kl = PHI @ wr[:nb], PHI @ wr[nb:2 * nb]
    kr[TAU > basis.window] = np.nan
    kl[TAU > basis.window] = np.nan
    return kr, kl


def rows_of(sel, mice):
    return np.concatenate([np.flatnonzero(sel & (sm.MOUSE == m)) for m in mice])


def paired_bootstrap(FR, FL, Y, SEL, basis, group, n=400, seed=7, lam=10.0):
    """D03: resample the group's mice with replacement ONCE per draw and fit BOTH day types on the same drawn mice.
    Returns (n, 2, len(TAU)) reward filters [free, mor]."""
    rng = np.random.default_rng(seed)
    ms = np.unique(sm.MOUSE[SEL[(group, "free")] | SEL[(group, "mor")]])
    out = np.full((n, 2, len(TAU)), np.nan)
    for b in range(n):
        pick = rng.choice(ms, len(ms))
        for j, dn in enumerate(("free", "mor")):
            out[b, j] = kernels(FR, FL, Y, rows_of(SEL[(group, dn)], pick), basis, lam)[0]
    return out


def pair_bootstrap_difference(FR, FL, Y, SEL, basis, pairs, n=400, seed=11, lam=10.0):
    """D03b: resample the yoke PAIRS / families (PORT J: 6 families, 2 of them 1 Active : 2 Passive); each draw fits Active and Passive drug filters on the drawn families' mice ->
    (n, len(TAU)) Active drug filter - Passive drug filter."""
    rng = np.random.default_rng(seed)
    pids = sorted(pairs)
    out = np.full((n, len(TAU)), np.nan)
    for b in range(n):
        pick = rng.choice(pids, len(pids))
        dfs = {}
        for g in ("Active", "Passive"):
            mice = [x for p in pick for x in np.atleast_1d(pairs[p][g])]   # PORT J: a family may hold 2 Passive mice
            kf = kernels(FR, FL, Y, rows_of(SEL[(g, "free")], mice), basis, lam)[0]
            km = kernels(FR, FL, Y, rows_of(SEL[(g, "mor")], mice), basis, lam)[0]
            dfs[g] = km - kf
        out[b] = dfs["Active"] - dfs["Passive"]
    return out


def shape(curve, lo=None, hi=None):
    """summary of a drug filter: Passive-type early peak (1-8 s), Active-type lobe (5-23 s), lags where a band excludes 0."""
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
