# PORT_SOURCE (agent J): tools\posthoc\port_py\G\story_model.py sha256=6ba5a21fced348aad1fe7b7f754acef3136475b71d45b0ab155b61e9d24e2799 (agent G; unchanged); copied 2026-12-02 by agent J. Only change: the import of prevcohort_paths (previous-cohort run009_events.pkl, groups); every other line = G's copy = agent E's port of the PP original.
# PORT_SOURCE: python\autoresearch\drug_filter_model\story_model.py sha256=8ac496aba310077a6a1ce42d79982bebfae4a7426cb3b5b4d613650a9580f9c6 (PP original unchanged); copied 2026-12-02 by agent G from the agent-E port tools\posthoc\port_py\BC\drug_filter_model\story_model.py sha256=f201b83c544505ec6d4bb575237d8e46e11b2f1ba3be55737adeef8e1a044c21 (BC unchanged)
# PORT 2026-12-02 (agent G): code identical to the BC port below; it imports G's newcohort_paths.py (same folder), which reads the final B0 events cache and writes nothing into PYB / PYC
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - events: npth.EVENTS (B0 cache of the new cohort's work run) instead of data_extract/run009_events.pkl
#   - PARAMS (only read by infer_X, written only by `python story_model.py`): PYB\data_extract instead of data_extract (the previous cohort's story_model_params*.json are never read)
#   - GROUP: cohort_manifest.csv group; the original isPassive-on-days-6-10 rule is kept as an assert (must agree)
#   - kept: days 4-18, Passive days 6-10 out, Progressive Ratio + >= 20 licks + >= 2 rewards, session_idx 1, PAUSE_S, tau 60 s, rho0, z-scoring, AUC, logistic fits, simulator
"""One model for the whole story (the finalized simulator). Every figure of the one-story deck imports this module.

Behavior, per lick, on the REAL run_009 licks and rewards (days 4-18; Passive days 6-10 excluded, line locked):
    seeking drive   S(t) = k_M * z(t) + M * k_X * X(t)
    P(a >= 60 s pause starts after this lick) = sigmoid(b_M - S(t)); at most one pause per lick bout
  z(t)   reward rate: standardized log(rho(t) + rho0); rho = exp-weighted rewards (tau 60 s), rho0 = 0.5 per min
  M      1 if morphine is in today's reward, 0 on drug-free days (Pre, Withdrawal)
  X(t)   drug factor: Ornstein-Uhlenbeck (tau 3 min, SD 1), morphine days only, independent of time and intake
  b_M    set in every simulated dataset so the pause rate matches the real one (7.5 and 9.0 per 1000 licks)
  k_0    weight of reward rate on drug-free days, tuned to the real AUC there (0.75)
  k_1    weight of reward rate on morphine days, tuned to the real AUC there (0.60): the grip loosens (both A and B)
  A: a drug factor takes over part of the control: k_X set so the TOTAL drive predicts morphine-day pauses as well as
     reward rate predicts drug-free pauses (the mouse is as decisive, it listens to a different signal)
  B: nothing takes over (k_X = 0): morphine-day pauses are simply more random
  Note: an extra factor that is independent of reward rate cannot by itself lower reward rate's AUC much (tested:
  0.73 -> 0.70 even when it dominates), so the loosening itself (k_1 < k_0) is part of both hypotheses.
Across days:  V <- V + alpha * (M - V) after each day (alpha 0.35); drug surprise delta = M - V.
Cells (activity in arbitrary units, before noise):
    general seeking   g(t) = z(t)                                    every day, Active and Passive
    opioid-specific   o(t) = M * (z(t) + X(t)) + (M - V) * u(t)       Active mice (hypothesis): on morphine days
                      reward rate + drug factor (fast part X, slow part M - V); silent on reward rate on drug-free days
    drug state        s(t) = D(t)                                     when drug is taken, both groups
  u(t) = 1 - exp(-t / 10 min): the surprise builds as oral morphine would act (or fails to); D(t): drug from today's
  intake (each reward adds 1 - exp(-(t - t_k) / 10 min)), scaled so a typical session ends near 1.
Run `python story_model.py` to re-tune and save data_extract/story_model_params.json.
"""
import json
import os
import pickle
from pathlib import Path

import numpy as np

import prevcohort_paths as npth  # PORT J 2026-12-02: PREVIOUS-cohort events / groups (prevcohort_paths.py)

HERE = Path(__file__).parent
LONG = float(os.environ.get("PAUSE_S", "60"))      # pause = no lick for >= LONG s (set PAUSE_S=30 for the objective cut)
PARAMS = npth.DX / (  # PORT 2026-12-01: was HERE / "data_extract" (never read the previous cohort's tuned params)
    "story_model_params.json" if LONG == 60 else f"story_model_params_{int(LONG)}s.json")
E = pickle.load(open(npth.EVENTS, "rb"))  # PORT 2026-12-01: was data_extract/run009_events.pkl -> the B0 cache of the new cohort
TAU, RHO0 = 60.0, 1 / 120
TAU_X, TAU_D, ALPHA, W_OZ = 180.0, 600.0, 0.35, 1.0
RATE = {0: 0.0075, 1: 0.0090}
PHASE = {4: "Pre", 5: "Pre", 6: "During", 7: "During", 8: "During", 9: "During", 10: "During", 11: "Post",
         12: "Post", 13: "Post", 14: "WD", 15: "WD", 16: "WD", 17: "Re-exp", 18: "Re-exp"}
DAYS = np.arange(4, 19)


def m_of(day):
    return 0 if (day <= 5 or 14 <= day <= 16) else 1


V_DAY, _v = {}, 0.0
for _d in range(1, 19):
    V_DAY[_d] = _v
    _v += ALPHA * (m_of(_d) - _v)
DELTA = {d: m_of(d) - V_DAY[d] for d in range(1, 19)}

GROUP = {}
for (m, day, s), v in E.items():
    if 6 <= day <= 10:
        GROUP[m] = "Passive" if v["isPassive"] == 1 else "Active"
# PORT 2026-12-01: the group comes from cohort_manifest.csv (column 'group'), not from "isPassive on days 6-10"
# (PORT_RULES_PY 2). The isPassive rule above is kept only as a check: it must give the same groups, else stop.
_GROUP_ISPASSIVE = GROUP
GROUP = {m: g for m, g in npth.GROUP_OF.items() if any(k[0] == m for k in E)}
assert GROUP == _GROUP_ISPASSIVE, f"manifest groups {GROUP} differ from the isPassive rule {_GROUP_ISPASSIVE}"


def rho_at(times, R):
    out = np.zeros(len(times))
    for r in R:
        k = times >= r
        out[k] += np.exp(-(times[k] - r) / TAU)
    return out / TAU


def drug_at(times, R, mflag):
    out = np.zeros(len(times))
    if mflag:
        for r in R:
            k = times > r
            out[k] += 1 - np.exp(-(times[k] - r) / TAU_D)
    return out


# ---------------------------------------------------------------- sessions and the lick-level table
SESS = {}          # (mouse, day) -> dict; behavior=True if used for the pause model
for (m, day, s), v in E.items():
    if day not in PHASE or m not in GROUP or s != 1:
        continue
    L, R, T = np.sort(v["lick_on"]), np.sort(v["reward_on"]), float(v["duration_s"])
    beh = v["paradigm"] == "Progressive Ratio" and not (GROUP[m] == "Passive" and 6 <= day <= 10)
    beh = beh and len(L) >= 20 and len(R) >= 2
    SESS[(m, day)] = dict(mouse=m, day=day, group=GROUP[m], M=m_of(day), L=L, R=R, T=T, behavior=beh)

rows = []
for key, S in SESS.items():
    if not S["behavior"]:
        continue
    L = S["L"]
    gap = np.r_[np.diff(L), S["T"] - L[-1]]
    S["y"] = (gap >= LONG).astype(float)
    S["rho_l"] = rho_at(L, S["R"])
    for i in range(len(L)):
        rows.append((key, S["mouse"], S["day"], S["group"], S["M"], L[i], S["rho_l"][i], S["y"][i]))
KEY = [r[0] for r in rows]
MOUSE = np.array([r[1] for r in rows])
DAY = np.array([r[2] for r in rows])
GRP = np.array([r[3] for r in rows])
MORPH = np.array([r[4] for r in rows], float)
TIME = np.array([r[5] for r in rows])
Y_REAL = np.array([r[7] for r in rows])
_lr = np.log(np.array([r[6] for r in rows]) + RHO0)
MU, SD = float(_lr.mean()), float(_lr.std())
Z = (_lr - MU) / SD
FREE, MORD, ACT = MORPH == 0, MORPH == 1, GRP == "Active"
if LONG != 60:                                       # real pause rates at this cut (the 60 s values are kept as before)
    RATE = {0: float(Y_REAL[FREE].mean()), 1: float(Y_REAL[MORD].mean())}
U_L = 1 - np.exp(-TIME / TAU_D)
DELTA_L = np.array([DELTA[d] for d in DAY])
_dl = np.zeros(len(rows))
_start = 0
for key, S in SESS.items():
    if S["behavior"]:
        n = len(S["L"])
        _dl[_start:_start + n] = drug_at(S["L"], S["R"], S["M"])
        _start += n
_end = [drug_at(np.array([S["T"]]), S["R"], 1)[0] for S in SESS.values() if S["M"] == 1]
D_REF = float(np.median(_end))
D_L = _dl / D_REF
SES_INDEX = {}
for i, k in enumerate(KEY):
    SES_INDEX.setdefault(k, []).append(i)


def zf(rho):
    return (np.log(rho + RHO0) - MU) / SD


def series(key):
    """Per-second traces of one session: t, z, D (scaled), u, M, delta."""
    S = SESS[key]
    t = np.arange(0, S["T"], 1.0)
    return dict(t=t, z=zf(rho_at(t, S["R"])), D=drug_at(t, S["R"], S["M"]) / D_REF, u=1 - np.exp(-t / TAU_D),
                M=S["M"], delta=DELTA[S["day"]], S=S)


# ---------------------------------------------------------------- statistics
def auc(p, y):
    order = np.argsort(p)
    ranks = np.empty(len(p))
    ranks[order] = np.arange(1, len(p) + 1)
    n1 = y.sum()
    n0 = len(y) - n1
    return float((ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def fit_logit(A, y, iters=40):
    A = np.column_stack([np.ones(len(y)), A])
    w = np.zeros(A.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-np.clip(A @ w, -30, 30)))
        H = -(A * (p * (1 - p))[:, None]).T @ A - 1e-6 * np.eye(A.shape[1])
        w -= np.linalg.solve(H, A.T @ (y - p))
    return w


def predict(w, A):
    A = np.column_stack([np.ones(len(A)), A])
    return 1 / (1 + np.exp(-np.clip(A @ w, -30, 30)))


def loo_auc(Y, feats, sel):
    p_all = np.full(len(Y), np.nan)
    for m in np.unique(MOUSE[sel]):
        te, tr = sel & (MOUSE == m), sel & (MOUSE != m)
        A_tr = np.column_stack([f[tr] for f in feats])
        A_te = np.column_stack([f[te] for f in feats])
        mu, sd = A_tr.mean(0), A_tr.std(0) + 1e-12
        p_all[te] = predict(fit_logit((A_tr - mu) / sd, Y[tr]), (A_te - mu) / sd)
    return float(auc(p_all[sel], Y[sel]))


# ---------------------------------------------------------------- the behavior simulator
_gap_prev = np.r_[np.inf, np.diff(TIME)]
_new_ses = np.r_[True, [KEY[i] != KEY[i - 1] for i in range(1, len(KEY))]]
BOUT = np.cumsum((_gap_prev >= 5.0) | _new_ses)          # a new lick bout starts after a real gap >= 5 s


def hidden_state(rng):
    """X at every lick: one OU path per session, zero on drug-free days."""
    X = np.zeros(len(rows))
    for key, idx in SES_INDEX.items():
        if SESS[key]["M"] == 0:
            continue
        x, prev = rng.normal(), TIME[idx[0]]
        for j in idx:
            a = np.exp(-(TIME[j] - prev) / TAU_X)
            x = a * x + np.sqrt(1 - a * a) * rng.normal()
            X[j], prev = x, TIME[j]
    return X


def drive(k0, k1, kx, X):
    return np.where(MORD, k1, k0) * Z + kx * MORPH * X


def one_per_bout(y):
    last = -1
    for j in np.flatnonzero(y):
        if BOUT[j] == last:
            y[j] = 0.0
        else:
            last = BOUT[j]
    return y


def simulate(k0, k1, kx, seed):
    """One simulated dataset: pause labels Y, drug factor X, intercepts b (matched to the real pause rates)."""
    rng = np.random.default_rng(seed)
    X = hidden_state(rng) if kx > 0 else np.zeros(len(rows))
    core = drive(k0, k1, kx, X)
    u = rng.random(len(core))
    b = {0: -4.5, 1: -4.5}
    for _ in range(25):
        lg = np.where(MORD, b[1], b[0]) - core
        Y = one_per_bout((u < 1 / (1 + np.exp(-lg))).astype(float))
        for f, target in RATE.items():
            b[f] += 0.8 * np.log(target / max(Y[MORPH == f].mean(), 1e-5))
    return Y, X, b


def sim_stats(k0, k1, kx, seeds):
    out = []
    for s in seeds:
        Y, X, b = simulate(k0, k1, kx, s)
        S = drive(k0, k1, kx, X)
        out.append((auc(-Z[FREE], Y[FREE]), auc(-Z[MORD], Y[MORD]), auc(-S[MORD], Y[MORD]), b[0], b[1]))
    return np.array(out).mean(0)


def tune():
    seeds = range(100, 106)
    best = lambda grid, f, target: min(grid, key=lambda k: abs(f(k) - target))
    k0 = best(np.arange(0.6, 2.01, 0.05), lambda k: sim_stats(k, k, 0, seeds)[0], 0.75)
    k1 = best(np.arange(0.0, 1.01, 0.02), lambda k: sim_stats(k0, k, 0, seeds)[1], 0.60)
    free_auc = sim_stats(k0, k1, 0, seeds)[0]
    kx = best(np.arange(0.0, 4.01, 0.1), lambda k: sim_stats(k0, k1, k, seeds)[2], free_auc)
    stA, stB = sim_stats(k0, k1, kx, seeds), sim_stats(k0, k1, 0, seeds)
    p = {"k_0": float(k0), "k_1": float(k1), "k_X": float(kx), "b_A": [float(stA[3]), float(stA[4])],
         "auc_tuning": {"free": float(stA[0]), "A_morphine_reward_rate": float(stA[1]),
                        "A_morphine_total_drive": float(stA[2]), "B_morphine_reward_rate": float(stB[1])},
         "real_auc": {"free": auc(-Z[FREE], Y_REAL[FREE]), "morphine": auc(-Z[MORD], Y_REAL[MORD]),
                      "Active_free": auc(-Z[FREE & ACT], Y_REAL[FREE & ACT]),
                      "Active_morphine": auc(-Z[MORD & ACT], Y_REAL[MORD & ACT])},
         "D_REF": D_REF, "MU": MU, "SD": SD}
    PARAMS.write_text(json.dumps(p, indent=1))
    return p


P = json.loads(PARAMS.read_text()) if PARAMS.exists() else None


# ---------------------------------------------------------------- inferring X(t) from real behavior
def infer_X(key, n_grid=61):
    """Posterior mean of X(t) per second given the real pauses of one morphine session (scenario A)."""
    S = SESS[key]
    t = np.arange(0, S["T"], 1.0)
    xg = np.linspace(-3.5, 3.5, n_grid)
    a = np.exp(-1 / TAU_X)
    A = np.exp(-(xg[None, :] - a * xg[:, None]) ** 2 / (2 * (1 - a * a)))
    A /= A.sum(1, keepdims=True)
    em = np.ones((len(t), n_grid))
    zl = zf(S["rho_l"])
    for li, zi, yi in zip(S["L"], zl, S["y"]):
        p = 1 / (1 + np.exp(-(P["b_A"][1] - P["k_1"] * zi - P["k_X"] * xg)))
        em[min(int(li), len(t) - 1)] *= p if yi else 1 - p
    prior = np.exp(-xg ** 2 / 2)
    fw = np.zeros_like(em)
    f = prior / prior.sum() * em[0]
    fw[0] = f / f.sum()
    for i in range(1, len(t)):
        f = (fw[i - 1] @ A) * em[i]
        fw[i] = f / f.sum()
    bw = np.ones_like(em)
    for i in range(len(t) - 2, -1, -1):
        b = A @ (em[i + 1] * bw[i + 1])
        bw[i] = b / b.sum()
    post = fw * bw
    post /= post.sum(1, keepdims=True)
    return t, post @ xg


if __name__ == "__main__":
    print(json.dumps(tune(), indent=1))
