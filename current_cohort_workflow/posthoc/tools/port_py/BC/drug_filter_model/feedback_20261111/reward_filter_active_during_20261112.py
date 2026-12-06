# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\reward_filter_active_during_20261112.py sha256=4202c06159d567f13ac2451ab960ea98fbcb9895d12c4cd5d7f0db4d86e3411e (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - tau from PYB\data_extract\drug_filter.json; output PYC\reward_filter_active_during_20261112.json
#   - kept: Active group only (manifest), days 6-10 / 6-7 / 8-10, 400 mouse resamples (seed 612)
"""reward_filter_active_during_20261112.py (2026-11-12) - extra for the 4-phase slide: Active mice also EARNED morphine on the
yoked days 6-10 (Passive mice did not lick for it then), which every drug-filter fit leaves out. Same model and bootstrap as
reward_filter_4phase_20261112.py, for Active mice only: reward filter on During days 6-10, and per 2-day block (6-7, 8-10 as
the deck's days allow). Writes NEW files in this folder only.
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
W30 = (tau >= 1) & (tau <= 30)
A = sm.GRP == "Active"
SEL = {"During 6-10": A & sm.MORD & np.isin(sm.DAY, [6, 7, 8, 9, 10]), "During 6-7": A & sm.MORD & np.isin(sm.DAY, [6, 7]),
       "During 8-10": A & sm.MORD & np.isin(sm.DAY, [8, 9, 10])}


def fit_ridge(Am, y, lam, iters=40):
    A1 = np.column_stack([np.ones(len(y)), Am])
    w = np.zeros(A1.shape[1])
    R = lam * np.eye(A1.shape[1])
    R[0, 0] = 0
    for _ in range(iters):
        p = 1 / (1 + np.exp(-np.clip(A1 @ w, -30, 30)))
        H = -(A1 * (p * (1 - p))[:, None]).T @ A1 - R - 1e-6 * np.eye(len(w))
        w -= np.linalg.solve(H, A1.T @ (y - p) - R @ w)
    return w


def kern(rows):
    Am = FEAT[rows]
    mu, sd = Am.mean(0), Am.std(0) + 1e-9
    w = fit_ridge((Am - mu) / sd, Y[rows], LAM)
    return PHI @ (w[1:] / sd)[:NB]


rng = np.random.default_rng(612)
out = {"definition": __doc__}
for nm, sel in SEL.items():
    mice = np.unique(sm.MOUSE[sel])
    mid = kern(np.flatnonzero(sel))
    B = []
    for _ in range(400):
        pick = rng.choice(mice, len(mice))
        rows = np.concatenate([np.flatnonzero(sel & (sm.MOUSE == m)) for m in pick])
        if Y[rows].sum() > 0:
            B.append(kern(rows))
    B = np.array(B)
    s30 = B[:, W30].mean(1)
    out[nm] = {"mice": int(len(mice)), "licks": int(sel.sum()), "pauses": int(Y[sel].sum()),
               "sessions": int(len({(sm.MOUSE[i], sm.DAY[i]) for i in np.flatnonzero(sel)})),
               "mid": mid.tolist(), "lo": np.percentile(B, 2.5, 0).tolist(), "hi": np.percentile(B, 97.5, 0).tolist(),
               "mean_1_30s": round(float(mid[W30].mean()), 3),
               "mean_1_30s_ci95": [round(float(np.percentile(s30, 2.5)), 3), round(float(np.percentile(s30, 97.5)), 3)]}
    print(nm, {k: out[nm][k] for k in ("mice", "licks", "pauses", "sessions", "mean_1_30s", "mean_1_30s_ci95")}, flush=True)
(npth.OUT_C / "reward_filter_active_during_20261112.json").write_text(  # PORT 2026-12-01: was HERE
    json.dumps(out, indent=1), encoding="utf-8")
print("saved")
