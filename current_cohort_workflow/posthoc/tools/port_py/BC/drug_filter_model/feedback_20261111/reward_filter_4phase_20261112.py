# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\reward_filter_4phase_20261112.py sha256=b2844dac60126e878af3026140bea3cb8649c74f729d4df43e896f43918e1f5c (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - tau from PYB\data_extract\drug_filter.json; output PYC\reward_filter_4phase_20261112.json
#   - kept: phases Pre 4-5 / Post 11-13 / Withdrawal 14-16 / Re-exposure 17-18, 400 mouse resamples (seed 20261112)
"""reward_filter_4phase_20261112.py (2026-11-12) - the push after each drink in ALL FOUR phases, per group (user: "show this
across 4 phases, Pre, Post, withdrawal, re-exposure, per group").
The drug filter is morphine-day minus water-day, so it does not exist on water days. Here each phase gets its own fit and we
show the reward filter itself: how one drink t seconds ago changes the chance that a lick starts a pause (>= 30 s), relative to
that fit's own baseline. Same model as slides 70-73 (8 reward + 8 lick-history log raised-cosine bumps, 1 s-15 min, ridge
lambda 10, standardised features); phases: Pre days 4-5 (water), Post 11-13 (morphine), withdrawal 14-16 (water), re-exposure
17-18 (morphine); Passive yoked days excluded (as in story_model.py). Band = 95 % bootstrap over mice, 400 resamples, the SAME
resampled mice in all four phase fits of a group. Summary = mean reward filter over the first 30 s after a drink (log-odds;
shown as odds). Also the neighbouring-day drug filters Post - Pre and re-exposure - withdrawal (the 'clean control' named on
slide 73), each with its bootstrap CI. Descriptive. Does NOT import drug_filter_stats.py. Writes NEW files in this folder only.
"""
import json
import os
import sys
from pathlib import Path

os.environ["PAUSE_S"] = "30"
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
sys.stdout.reconfigure(encoding="utf-8")
import story_model as sm  # noqa: E402
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01: new-cohort folders (newcohort_paths.py)

assert sm.LONG == 30.0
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
FEAT = np.column_stack([FR, FL])
tau = np.array(json.loads((npth.DX / "drug_filter.json").read_text())["tau_s"])  # PORT 2026-12-01: was ROOT / "data_extract"
PHI = basis(tau)
PH = {"Pre": (sm.FREE, [4, 5]), "Post": (sm.MORD, [11, 12, 13]), "Withdrawal": (sm.FREE, [14, 15, 16]),
      "Re-exposure": (sm.MORD, [17, 18])}
SEL = {(g, ph): (sm.GRP == g) & m & np.isin(sm.DAY, days) for g in ("Active", "Passive") for ph, (m, days) in PH.items()}
W30 = (tau >= 1) & (tau <= 30)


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


def kern(rows):
    A = FEAT[rows]
    mu, sd = A.mean(0), A.std(0) + 1e-9
    w = fit_ridge((A - mu) / sd, Y[rows], LAM)
    return PHI @ (w[1:] / sd)[:NB]


def rows_of(sel, pick):
    return np.concatenate([np.flatnonzero(sel & (sm.MOUSE == m)) for m in pick])


def counts(sel):
    return {"mice": int(len(np.unique(sm.MOUSE[sel]))), "licks": int(sel.sum()), "pauses": int(Y[sel].sum()),
            "sessions": int(len({(sm.MOUSE[i], sm.DAY[i]) for i in np.flatnonzero(sel)}))}


OUT = {"definition": __doc__, "tau_s": tau.tolist(), "counts": {f"{g}|{ph}": counts(SEL[(g, ph)]) for (g, ph) in SEL}, "groups": {}}
print(json.dumps(OUT["counts"], indent=1), flush=True)
rng = np.random.default_rng(20261112)
for g in ("Active", "Passive"):
    mice = np.unique(sm.MOUSE[np.any([SEL[(g, ph)] for ph in PH], axis=0)])
    mid = {ph: kern(np.flatnonzero(SEL[(g, ph)])) for ph in PH}
    B = {ph: [] for ph in PH}
    skipped = 0
    for _ in range(400):
        pick = rng.choice(mice, len(mice))
        rr = {ph: rows_of(SEL[(g, ph)], pick) for ph in PH}
        if any(len(r) == 0 or Y[r].sum() == 0 for r in rr.values()):
            skipped += 1
            continue
        for ph in PH:
            B[ph].append(kern(rr[ph]))
    res = {"n_resamples_used": len(B["Pre"]), "n_resamples_skipped": skipped, "phases": {}, "neighbour_drug_filter": {}}
    for ph in PH:
        b = np.array(B[ph])
        s30 = b[:, W30].mean(1)
        res["phases"][ph] = {"mid": mid[ph].tolist(), "lo": np.percentile(b, 2.5, 0).tolist(), "hi": np.percentile(b, 97.5, 0).tolist(),
                             "mean_1_30s": round(float(mid[ph][W30].mean()), 3),
                             "mean_1_30s_ci95": [round(float(np.percentile(s30, 2.5)), 3), round(float(np.percentile(s30, 97.5)), 3)],
                             "boot_p_vs_0": round(float(min(1.0, 2 * min((s30 >= 0).mean(), (s30 <= 0).mean()))), 4),
                             "min": [round(float(mid[ph].min()), 3), round(float(tau[int(np.argmin(mid[ph]))]), 2)],
                             "max": [round(float(mid[ph].max()), 3), round(float(tau[int(np.argmax(mid[ph]))]), 2)]}
    for a, b0 in (("Post", "Pre"), ("Re-exposure", "Withdrawal")):
        d = np.array(B[a]) - np.array(B[b0])
        dm = mid[a] - mid[b0]
        lo, hi = np.percentile(d, 2.5, 0), np.percentile(d, 97.5, 0)
        s30 = d[:, W30].mean(1)
        clear = [(round(float(t), 2), "above 0" if l > 0 else "below 0") for t, l, h in zip(tau, lo, hi) if l > 0 or h < 0]
        res["neighbour_drug_filter"][f"{a} - {b0}"] = {"mid": dm.tolist(), "lo": lo.tolist(), "hi": hi.tolist(),
                                                       "mean_1_30s": round(float(dm[W30].mean()), 3),
                                                       "mean_1_30s_ci95": [round(float(np.percentile(s30, 2.5)), 3),
                                                                           round(float(np.percentile(s30, 97.5)), 3)],
                                                       "boot_p_vs_0": round(float(min(1.0, 2 * min((s30 >= 0).mean(), (s30 <= 0).mean()))), 4),
                                                       "band_clears_zero_at_s": [c for c in clear if c[0] <= 120]}
    OUT["groups"][g] = res
    print(g, {ph: (res["phases"][ph]["mean_1_30s"], res["phases"][ph]["mean_1_30s_ci95"]) for ph in PH}, flush=True)
    for k, v in res["neighbour_drug_filter"].items():
        cl = v["band_clears_zero_at_s"]
        print("   ", k, "mean 1-30 s", v["mean_1_30s"], v["mean_1_30s_ci95"], "boot p", v["boot_p_vs_0"], "| band clears 0 at", (cl[0], cl[-1]) if cl else "nowhere",
              flush=True)
(npth.OUT_C / "reward_filter_4phase_20261112.json").write_text(  # PORT 2026-12-01: was HERE
    json.dumps(OUT, indent=1), encoding="utf-8")
print("saved")
