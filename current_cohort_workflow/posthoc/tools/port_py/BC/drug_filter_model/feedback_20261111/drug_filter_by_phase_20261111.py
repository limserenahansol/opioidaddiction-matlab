# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\drug_filter_by_phase_20261111.py sha256=6df931ecbfc8375af622d3438b459392babe75ff5b52234e67b5707ce9c1e055 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - tau from PYB\data_extract\drug_filter.json; output PYC\drug_filter_by_phase_20261111.json
#   - kept: everything else, incl. the PRE-SPECIFIED lobe windows of the previous cohort's pooled result (Active 5.3-23 s, Passive 1-8 s), seeds 11 / 20261111, 400 pair-preserving mouse resamples; 'step 0' now just shows this cohort's pooled filter (it cannot reproduce slide 73)
"""drug_filter_by_phase_20261111.py (2026-11-11) - lab-feedback answer for slide 71: does the fast drug filter change
across days? The deck's drug filter (slides 70-73) pools the morphine days (Post 11-13 + re-exposure 17-18). Here the
morphine-day fit is split: Post only and re-exposure only, each minus the SAME water-day fit (Pre 4-5 + withdrawal 14-16),
everything else unchanged (pause >= 30 s, 8 reward + 8 lick-history log raised-cosine bumps 1 s-15 min, ridge lambda 10,
standardised features). Band = 95 % bootstrap over mice, 400 resamples, the SAME resampled mice for the water, Post and
re-exposure fits (pair-preserving, as make_pi_2slides.py). Step 0 re-runs the pooled filter with the deck seed (11) and
checks it reproduces slide 73 (Passive peak +0.96 at 2.6 s, Active minimum -0.39 at 9.2 s, windows 1-8 s / 5.3-23 s).
Lobe size = mean drug filter over the windows fixed by the pooled result (Active 5.3-23 s, Passive 1-8 s), so nothing is
re-chosen after seeing the split. Change = re-exposure minus Post, 95 % bootstrap CI (same resampled mice). Descriptive.
Does NOT import drug_filter_stats.py (that module rewrites data_extract/drug_filter_stats.json on import).
Writes NEW files in feedback_20261111/ only.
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
import story_model as sm  # noqa: E402  (reads data_extract/run009_events.pkl only)
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01: new-cohort folders (story_model reads the B0 cache)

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
MATCH = np.isin(sm.DAY, [11, 12, 13, 17, 18])
POSTD, RED = np.isin(sm.DAY, [11, 12, 13]), np.isin(sm.DAY, [17, 18])
SEL = {}
for g in ("Active", "Passive"):
    G = sm.GRP == g
    SEL[(g, "free")] = G & sm.FREE
    SEL[(g, "mor")] = G & sm.MORD & MATCH
    SEL[(g, "post")] = G & sm.MORD & POSTD
    SEL[(g, "re")] = G & sm.MORD & RED
tau = np.array(json.loads((npth.DX / "drug_filter.json").read_text())["tau_s"])  # PORT 2026-12-01: was ROOT / "data_extract"
PHI = basis(tau)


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


def windows(lo, hi):
    """lag ranges (s) where the 95 % band excludes zero: list of (start, end, sign)"""
    out, cur = [], None
    for i, t in enumerate(tau):
        s = 1 if lo[i] > 0 else (-1 if hi[i] < 0 else 0)
        if s != 0 and (cur is None or cur[2] != s):
            if cur is not None:
                out.append(cur)
            cur = [float(t), float(t), s]
        elif s != 0:
            cur[1] = float(t)
        elif cur is not None:
            out.append(cur)
            cur = None
    if cur is not None:
        out.append(cur)
    return [(round(a, 2), round(b, 2), "above 0 (more stopping)" if s > 0 else "below 0 (keeps going)") for a, b, s in out]


def counts(sel):
    return {"mice": int(len(np.unique(sm.MOUSE[sel]))), "licks": int(sel.sum()), "pauses": int(Y[sel].sum()),
            "sessions": int(len({(sm.MOUSE[i], sm.DAY[i]) for i in np.flatnonzero(sel)}))}


OUT = {"definition": __doc__, "counts": {f"{g}|{k}": counts(SEL[(g, k)]) for (g, k) in SEL}}
print(json.dumps(OUT["counts"], indent=1), flush=True)
# ---------------------------------------------------------------- step 0: reproduce the deck pooled filter (seed 11)
rng = np.random.default_rng(11)
POOL = {}
for g in ("Active", "Passive"):
    sf, smr = SEL[(g, "free")], SEL[(g, "mor")]
    mice = np.unique(sm.MOUSE[sf | smr])
    mid = kern(np.flatnonzero(smr)) - kern(np.flatnonzero(sf))
    B = []
    for _ in range(400):
        pick = rng.choice(mice, len(mice))
        B.append(kern(rows_of(smr, pick)) - kern(rows_of(sf, pick)))
    B = np.array(B)
    lo, hi = np.percentile(B, 2.5, 0), np.percentile(B, 97.5, 0)
    POOL[g] = dict(mid=mid, lo=lo, hi=hi)
    i_max, i_min = int(np.argmax(mid)), int(np.argmin(mid))
    OUT.setdefault("pooled_check", {})[g] = {"peak": [round(float(mid[i_max]), 3), round(float(tau[i_max]), 2)],
                                              "minimum": [round(float(mid[i_min]), 3), round(float(tau[i_min]), 2)],
                                              "band_clears_zero": windows(lo, hi)}
print("pooled check:", json.dumps(OUT["pooled_check"], indent=1), flush=True)
# pre-specified lobe windows from the pooled result (slide 73): Active 5.3-23 s below zero, Passive 1-8 s above zero
WIN = {"Active": (5.3, 23.0), "Passive": (1.0, 8.0)}
OUT["lobe_windows_s"] = WIN


def lobe(curve, g):
    a, b = WIN[g]
    k = (tau >= a) & (tau <= b)
    return float(curve[k].mean())


# ---------------------------------------------------------------- step 1: split Post vs re-exposure (new seed)
rng = np.random.default_rng(20261111)
SPLIT = {}
for g in ("Active", "Passive"):
    sf, sp, sr = SEL[(g, "free")], SEL[(g, "post")], SEL[(g, "re")]
    mice = np.unique(sm.MOUSE[sf | sp | sr])
    kf = kern(np.flatnonzero(sf))
    mid_p, mid_r = kern(np.flatnonzero(sp)) - kf, kern(np.flatnonzero(sr)) - kf
    BP, BR, DL = [], [], []
    n_fail = 0
    for _ in range(400):
        pick = rng.choice(mice, len(mice))
        rf, rp, rr = rows_of(sf, pick), rows_of(sp, pick), rows_of(sr, pick)
        if min(len(rf), len(rp), len(rr)) == 0 or min(Y[rf].sum(), Y[rp].sum(), Y[rr].sum()) == 0:
            n_fail += 1
            continue
        kb = kern(rf)
        bp, br = kern(rp) - kb, kern(rr) - kb
        BP.append(bp)
        BR.append(br)
        DL.append(lobe(br, g) - lobe(bp, g))
    BP, BR, DL = np.array(BP), np.array(BR), np.array(DL)
    res = {}
    for nm, mid, B in (("post", mid_p, BP), ("re", mid_r, BR)):
        lo, hi = np.percentile(B, 2.5, 0), np.percentile(B, 97.5, 0)
        i_max, i_min = int(np.argmax(mid)), int(np.argmin(mid))
        lb = np.array([lobe(b, g) for b in B])
        res[nm] = {"mid": mid.tolist(), "lo": lo.tolist(), "hi": hi.tolist(), "band_clears_zero": windows(lo, hi),
                   "peak": [round(float(mid[i_max]), 3), round(float(tau[i_max]), 2)],
                   "minimum": [round(float(mid[i_min]), 3), round(float(tau[i_min]), 2)],
                   "lobe": round(lobe(mid, g), 3),
                   "lobe_ci95": [round(float(np.percentile(lb, 2.5)), 3), round(float(np.percentile(lb, 97.5)), 3)]}
    d_point = lobe(mid_r, g) - lobe(mid_p, g)
    res["change_re_minus_post"] = {"point": round(d_point, 3),
                                   "ci95": [round(float(np.percentile(DL, 2.5)), 3), round(float(np.percentile(DL, 97.5)), 3)],
                                   "share_of_resamples_below_0": round(float((DL < 0).mean()), 3),
                                   "n_resamples_used": int(len(DL)), "n_resamples_skipped": n_fail}
    res["n_mice"] = {"water": counts(sf)["mice"], "post": counts(sp)["mice"], "re": counts(sr)["mice"]}
    SPLIT[g] = res
    print(g, "post lobe", res["post"]["lobe"], res["post"]["lobe_ci95"], "| re lobe", res["re"]["lobe"],
          res["re"]["lobe_ci95"], "| change", res["change_re_minus_post"], flush=True)
    print("   post band clears zero:", res["post"]["band_clears_zero"], "peak", res["post"]["peak"], "min", res["post"]["minimum"])
    print("   re   band clears zero:", res["re"]["band_clears_zero"], "peak", res["re"]["peak"], "min", res["re"]["minimum"],
          flush=True)
OUT["split"] = SPLIT
OUT["pooled"] = {g: {k: v.tolist() for k, v in POOL[g].items()} for g in POOL}
OUT["tau_s"] = tau.tolist()
(npth.OUT_C / "drug_filter_by_phase_20261111.json").write_text(json.dumps(OUT, indent=1), encoding="utf-8")  # PORT 2026-12-01: was HERE
print("saved", npth.OUT_C / "drug_filter_by_phase_20261111.json")
