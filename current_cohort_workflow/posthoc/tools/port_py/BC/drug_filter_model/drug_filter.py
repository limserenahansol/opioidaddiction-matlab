# PORT_SOURCE: python\autoresearch\drug_filter_model\drug_filter.py sha256=e129c796c4ef401135e11aaf09e9190bc23951ea89b1df7ebcb1777ac4207dce (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - outputs: PYB\data_extract\drug_filter.json, PYB\figs\drug_filter_*.png (were data_extract\, figs\ next to the code)
#   - example Active session: was 0910_black day 18 (first Active mouse in sorted order) -> first Active mouse of the manifest in sorted order (9669_black), day 18; the Passive example keeps its own rule (most rewards, days 17-18)
#   - kept: 8 log raised-cosine bumps 1 s - 15 min, ridge lambda 1/10/100 for the printed AUCs, lambda 10 for the filters, pause >= 30 s, day types, 150 mouse resamples (seed 3), all figures
"""Find the drug factor from the data, as a filter (system identification, Uchida style). Real run_009 data.

At every lick:  logit P(a pause >= 30 s starts now) = b + sum_k h_R(t - t_k) + sum_l h_L(t - t_l)
  h_R : reward-history filter: how a reward received tau seconds ago changes the chance of stopping now
        (on morphine days each reward is also a dose of morphine)
  h_L : lick-history filter: how the mouse's own licks tau seconds ago change it (the licking pattern)
Filters are sums of 8 raised-cosine bumps on a log time axis (1 s to 15 min, Pillow et al. 2008), fitted by
ridge logistic regression, separately for each group (Active, Passive) and day type (drug-free; morphine = Post+Re).
The drug filter = morphine-day filter minus drug-free filter (same group). Bands: resampling mice (16-84%).
Scored on new mice (leave-one-mouse-out AUC) against reward rate alone.
Output: data_extract/drug_filter.json, figs/drug_filter_kernels.png, figs/drug_filter_timeseries.png
"""
import json
import os
from pathlib import Path

os.environ.setdefault("PAUSE_S", "30")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import story_model as sm
import newcohort_paths as npth  # PORT 2026-12-01: new-cohort output folders + manifest groups

HERE = Path(__file__).parent
P_TH = sm.LONG
KEYS = list(dict.fromkeys(sm.KEY))
NB = 8
XC = np.linspace(np.log(1 + 2), np.log(1 + 600), NB)
SPACING = XC[1] - XC[0]
GEN, OPI, PURP, MAG, MUTED, INK, FREEC, MORC = ("#3A5BA0", "#00796B", "#9C6FB5", "#B5246B", "#6E6E6E", "#222222",
                                                "#4C9F8F", "#C27C3A")
plt.rcParams.update({"font.family": "Calibri", "font.size": 12.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "axes.titlelocation": "left"})


def basis(lag):
    x = np.log(1 + np.maximum(lag, 0))[..., None]
    return 0.5 * (1 + np.cos(np.clip((x - XC) * np.pi / (2 * SPACING), -np.pi, np.pi)))


def hist_feats(t_now, events, exclude_self=False):
    """sum over past events of basis(t_now - t_event); events at the same time as t_now are excluded if asked."""
    lag = t_now[:, None] - events[None, :]
    ok = (lag > 0) if exclude_self else (lag >= 0)
    ok &= lag <= 900
    B = basis(np.where(ok, lag, 0)) * ok[..., None]
    return B.sum(1)


FR, FL = [], []
for k in KEYS:
    S = sm.SESS[k]
    FR.append(hist_feats(S["L"], S["R"]))
    FL.append(hist_feats(S["L"], S["L"], exclude_self=True))
FR, FL = np.vstack(FR), np.vstack(FL)
GAP = np.concatenate([np.r_[np.diff(sm.SESS[k]["L"]), sm.SESS[k]["T"] - sm.SESS[k]["L"][-1]] for k in KEYS])
Y = (GAP >= P_TH).astype(float)
assert len(Y) == len(FR) == len(sm.Z)
MATCH = np.isin(sm.DAY, [11, 12, 13, 17, 18])
SEL = {(g, dn): (sm.GRP == g) & (sm.FREE if dn == "free" else (sm.MORD & MATCH))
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
    w = fit_ridge((A - mu) / sd, y, lam)
    return w, mu, sd


def loo(feat_fn, sel, lam):
    p = np.full(len(Y), np.nan)
    for m in np.unique(sm.MOUSE[sel]):
        te, tr = sel & (sm.MOUSE == m), sel & (sm.MOUSE != m)
        w, mu, sd = fit_std(feat_fn(tr), Y[tr], lam)
        A = (feat_fn(te) - mu) / sd
        p[te] = 1 / (1 + np.exp(-np.clip(np.column_stack([np.ones(len(A)), A]) @ w, -30, 30)))
    return float(sm.auc(p[sel], Y[sel]))


models = {"reward rate": lambda s: sm.Z[s][:, None], "reward filter": lambda s: FR[s],
          "reward + lick filters": lambda s: np.column_stack([FR[s], FL[s]])}
LAMS = [1.0, 10.0, 100.0]
res = {}
for (g, dn), sel in SEL.items():
    r = {}
    for nm, fn in models.items():
        r[nm] = max(loo(fn, sel, lam) for lam in (LAMS if nm != "reward rate" else [0.0]))
    res[f"{g}|{dn}"] = r
print(json.dumps(res, indent=1))
LAM = 10.0
tau = np.logspace(0, np.log10(900), 200)
PHI = basis(tau)


def kernels(sel, rng=None):
    idx = sel
    if rng is not None:
        ms = np.unique(sm.MOUSE[sel])
        pick = rng.choice(ms, len(ms))
        rows = np.concatenate([np.flatnonzero(sel & (sm.MOUSE == m)) for m in pick])
    else:
        rows = np.flatnonzero(idx)
    A = np.column_stack([FR[rows], FL[rows]])
    w, mu, sd = fit_std(A, Y[rows], LAM)
    wr = w[1:] / sd
    return PHI @ wr[:NB], PHI @ wr[NB:]


K, KB = {}, {}
rng = np.random.default_rng(3)
for key, sel in SEL.items():
    K[key] = kernels(sel)
    KB[key] = np.array([np.vstack(kernels(sel, rng)) for _ in range(150)])    # (150, 2, 200)
# ---------------------------------------------------------------- does the formula reproduce the real behavior?
FITS = {key: fit_std(np.column_stack([FR[sel], FL[sel]]), Y[sel], LAM) for key, sel in SEL.items()}


def p_hat(fit, sel):
    w, mu, sd = fit
    A = (np.column_stack([FR[sel], FL[sel]]) - mu) / sd
    return 1 / (1 + np.exp(-np.clip(np.column_stack([np.ones(len(A)), A]) @ w, -30, 30)))


RHO_PM = np.concatenate([sm.SESS[k]["rho_l"] for k in KEYS]) * 60
BINS = [0, 0.5, 1, 2, 3, 5, 100]
check = {}
for g in ("Active", "Passive"):
    sel = SEL[(g, "mor")]
    pr_free, pr_mor = p_hat(FITS[(g, "free")], sel), p_hat(FITS[(g, "mor")], sel)
    rr = RHO_PM[sel]
    row = {"real": [], "drug_free_formula": [], "with_drug_filter": [], "real_drug_free": []}
    selF = SEL[(g, "free")]
    for a, b in zip(BINS[:-1], BINS[1:]):
        k_ = (rr >= a) & (rr < b)
        row["real"].append(float(100 * Y[sel][k_].mean()))
        row["drug_free_formula"].append(float(100 * pr_free[k_].mean()))
        row["with_drug_filter"].append(float(100 * pr_mor[k_].mean()))
        kf = (RHO_PM[selF] >= a) & (RHO_PM[selF] < b)
        row["real_drug_free"].append(float(100 * Y[selF][kf].mean()))
    check[g] = row
print(json.dumps(check, indent=1))
# time series of the drug factor and simulated neurons in example sessions
ZC = float(np.mean(np.concatenate([sm.series(k)["z"] for k in KEYS])))
cands = [(len(S["R"]), k) for k, S in sm.SESS.items() if S["behavior"] and S["group"] == "Passive" and S["day"] in (17, 18)]
# PORT 2026-12-01: example Active session. Was ("0910_black", 18): 0910_black = the first Active mouse in sorted key
# order of the previous cohort. Same rule here: the first Active mouse of cohort_manifest.csv in sorted order, day 18.
EX_ACTIVE = sorted(m for m, g in npth.GROUP_OF.items() if g == "Active")[0]
EXK = {"Active": (EX_ACTIVE, 18), "Passive": max(cands)[1]}
ts_out = {}
rng_n = np.random.default_rng(9)
for g, key in EXK.items():
    S = sm.SESS[key]
    t = np.arange(0, S["T"], 1.0)
    hr = np.interp(np.log(1 + np.arange(0, 901)), np.log(1 + tau), K[(g, "mor")][0] - K[(g, "free")][0])
    x = np.zeros(len(t))
    for rr_ in S["R"]:
        lag = (t - rr_).astype(int)
        ok = (lag >= 0) & (lag <= 900)
        x[ok] += hr[lag[ok]]
    df = -x                                                    # > 0 pushes to keep seeking
    zc = sm.series(key)["z"] - ZC
    gp = np.r_[np.diff(S["L"]), S["T"] - S["L"][-1]]
    ts_out[g] = {"key": [key[0], int(key[1])], "t": t.tolist(), "drug_factor": df.tolist(), "zc": zc.tolist(),
                 "rewards": S["R"].tolist(), "pauses": [[float(a), float(min(a + gg, S["T"]))] for a, gg in zip(S["L"], gp) if gg >= P_TH]}
OUT = {"loo_auc": res, "tau_s": tau.tolist(), "check": check, "timeseries": ts_out,
       "bands": {f"{g}|{dn}": {"reward_lo": np.percentile(KB[(g, dn)][:, 0], 16, 0).tolist(),
                               "reward_hi": np.percentile(KB[(g, dn)][:, 0], 84, 0).tolist()} for g, dn in K},
       "drug_filter": {g: {"mid": (K[(g, "mor")][0] - K[(g, "free")][0]).tolist(),
                           "lo": np.percentile(KB[(g, "mor")][:, 0] - KB[(g, "free")][:, 0], 16, 0).tolist(),
                           "hi": np.percentile(KB[(g, "mor")][:, 0] - KB[(g, "free")][:, 0], 84, 0).tolist()}
                       for g in ("Active", "Passive")},
       "kernels": {f"{g}|{dn}": {"reward": K[(g, dn)][0].tolist(), "lick": K[(g, dn)][1].tolist()} for g, dn in K},
       # the fitted models themselves: logit = w0 + sum_i w_i (F_i - mu_i) / sd_i, F = [8 reward features, 8 lick features]
       "fits": {f"{g}|{dn}": {"w": FITS[(g, dn)][0].tolist(), "mu": FITS[(g, dn)][1].tolist(),
                              "sd": FITS[(g, dn)][2].tolist(), "n_licks": int(SEL[(g, dn)].sum()),
                              "n_pauses": int(Y[SEL[(g, dn)]].sum()),
                              "n_mice": int(len(np.unique(sm.MOUSE[SEL[(g, dn)]])))} for g, dn in SEL},
       "basis": {"XC": XC.tolist(), "spacing": float(SPACING), "ridge_lambda": LAM, "pause_s": P_TH}}
(npth.DX / "drug_filter.json").write_text(json.dumps(OUT, indent=1), encoding="utf-8")  # PORT 2026-12-01: was HERE / "data_extract"

# ---------------------------------------------------------------- figure 1: the filters
fig, axes = plt.subplots(2, 3, figsize=(15, 7.2), dpi=200, gridspec_kw={"hspace": 0.5, "wspace": 0.28})
for r, g in enumerate(("Active", "Passive")):
    gc = OPI if g == "Active" else PURP
    for c, (which, title) in enumerate(((0, "reward filter"), (1, "lick filter"), (None, "drug filter"))):
        ax = axes[r, c]
        ax.axhline(0, color="#CCCCCC", lw=1)
        if which is not None:
            for dn, col in (("free", FREEC), ("mor", MORC)):
                kb = KB[(g, dn)][:, which]
                ax.fill_between(tau, np.percentile(kb, 16, 0), np.percentile(kb, 84, 0), color=col, alpha=0.2, lw=0)
                ax.plot(tau, K[(g, dn)][which], color=col, lw=2.4, label="drug-free days" if dn == "free" else "morphine days")
        else:
            for which2, ls, lab in ((0, "-", "from rewards (doses)"), (1, "--", "from licks")):
                kd = KB[(g, "mor")][:, which2] - KB[(g, "free")][:, which2]
                ax.fill_between(tau, np.percentile(kd, 16, 0), np.percentile(kd, 84, 0), color=MAG, alpha=0.15, lw=0)
                ax.plot(tau, K[(g, "mor")][which2] - K[(g, "free")][which2], ls, color=MAG, lw=2.4, label=lab)
        ax.set_xscale("log")
        ax.set_xticks([1, 10, 60, 300, 900])
        ax.set_xticklabels(["1", "10", "60", "300", "900"])
        ax.set_xlabel("time since the event (s)")
        ax.set_title(f"{g}: {title}", color=gc, fontsize=13, fontweight="bold")
        ax.legend(frameon=False, fontsize=10, loc="lower right" if which != 1 else "upper right")
    axes[r, 0].set_ylabel("effect on the chance to stop\n(log-odds per event; < 0 = keeps going)")
fig.savefig(npth.FIGS_B / "drug_filter_kernels.png", bbox_inches="tight", facecolor="white")  # PORT 2026-12-01: was HERE / "figs"
plt.close(fig)


# ---------------------------------------------------------------- figure 2: the drug factor in real sessions
def drug_factor(key, g):
    S = sm.SESS[key]
    t = np.arange(0, S["T"], 1.0)
    hr = np.interp(np.log(1 + np.arange(0, 901)), np.log(1 + tau), K[(g, "mor")][0] - K[(g, "free")][0])
    x = np.zeros(len(t))
    for rr in S["R"]:
        lag = (t - rr).astype(int)
        ok = (lag >= 0) & (lag <= 900)
        x[ok] += hr[lag[ok]]
    return t, x


cands = [(len(S["R"]), k) for k, S in sm.SESS.items() if S["behavior"] and S["group"] == "Passive" and S["day"] in (17, 18)]
EXP = {"Active": (EX_ACTIVE, 18), "Passive": max(cands)[1]}  # PORT 2026-12-01: was ("0910_black", 18), see EX_ACTIVE
fig, axes = plt.subplots(2, 1, figsize=(13, 5.4), dpi=200, sharex=True, gridspec_kw={"hspace": 0.5})
for ax, g in zip(axes, ("Active", "Passive")):
    key = EXP[g]
    S = sm.SESS[key]
    t, x = drug_factor(key, g)
    L = S["L"]
    gp = np.r_[np.diff(L), S["T"] - L[-1]]
    for a, gg in zip(L, gp):
        if gg >= P_TH:
            ax.axvspan(a / 60, min(a + gg, S["T"]) / 60, color="#EDEDED", lw=0, zorder=0)
    ax.axhline(0, color="#CCCCCC", lw=1)
    ax.plot(t / 60, -x, color=MAG, lw=2.2, label="drug factor (> 0 = pushes to keep seeking)")
    lo, hi = np.nanmin(-x), np.nanmax(-x)
    ax.vlines(S["R"] / 60, hi + 0.1 * (hi - lo + 1e-9), hi + 0.25 * (hi - lo + 1e-9), color=MORC, lw=1)
    ax.set_title(f"{g} mouse {key[0]}, Re-exposure day {int(key[1])}", color=OPI if g == "Active" else PURP,
                 fontsize=13, fontweight="bold")
    ax.legend(frameon=False, fontsize=10.5, loc="lower right")
    ax.set_ylabel("drug factor")
axes[1].set_xlabel("minutes in session (gray = pauses; ticks = rewards, i.e. doses)")
fig.savefig(npth.FIGS_B / "drug_filter_timeseries.png", bbox_inches="tight", facecolor="white")  # PORT 2026-12-01: was HERE / "figs"
print("saved")
