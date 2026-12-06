# PORT 2026-12-02 (agent M): NEW helper (not a copy). Shared paths, constants and exact statistics for the
# combined-cohort (previous Dec-2025 14 mice + new Nov-2026 8 mice = 22 mice) analyses of the post-hoc plan step 8.
r"""m_common.py - agent M (2026-12-02): pooled analysis of the previous (Dec-2025) and the new (Nov-2026) cohort.

Read only (never written): the per-cohort saved outputs of agents G (FXD), J (PREV_new_methods), K (BEHAV_items),
F (PYD), L (MRPE), the frozen event build (I13_preregistered\data), cohort_manifest.csv, the previous-cohort archive.
Writes only: analysis\posthoc\20261201\COMBINED\<ID>\ and tools\posthoc\port_lib\runs\M.csv.

Rules (user / plan): mouse = unit; cohort as a factor; pair = yoke family (never outside the yoke maps); P09 (Passive
group days 6-10 = intraoral replay: no lick / PR values) in both cohorts; whole-eye mice (9669_black, 9670_black)
out of every pupil analysis; between-cohort comparisons on the first 780 s of camera time (CamTime_rel_s = real
seconds in both cohorts; PupilTimestamp_s is NOT used), labelled, whole-session values beside.
"""
from __future__ import annotations

import csv
import itertools
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

os.environ.setdefault("OMP_NUM_THREADS", "1")

PROJECT = Path(r"<PROJECT_ROOT>")
POSTHOC = PROJECT / "analysis" / "posthoc" / "20261201"
OUT = POSTHOC / "COMBINED"
CODE = Path(__file__).resolve().parent
RUNS = PROJECT / "tools" / "posthoc" / "port_lib" / "runs" / "M.csv"
SCRATCH = Path(r"<USER_HOME>\AppData\Local\Temp\claude\594b7fa095477553\2672420a-6e25-4aab-95c3-d06c951675fb"
               r"\scratchpad\M")

# inputs (read only)
NEW_MDL = POSTHOC / "FXD" / "data" / "mouse_day_long.csv"                 # agent G (new cohort, 910-s window)
PREV_MDL = POSTHOC / "PREV_new_methods" / "data" / "mouse_day_long_prev.csv"  # agent J (previous, 780-s window)
PREV_MAN = POSTHOC / "PREV_new_methods" / "data" / "prev_manifest.csv"
NEW_MAN = PROJECT / "cohort_manifest.csv"
K_MICRO = POSTHOC / "BEHAV_items" / "_cache" / "session_micro.csv"           # agent K (both cohorts, 780-s windows)
K_SESS = POSTHOC / "BEHAV_items" / "_cache" / "sessions_k.csv"
K_FRAMES = {"new": POSTHOC / "BEHAV_items" / "_cache" / "frames_new.pkl",
            "prev": POSTHOC / "BEHAV_items" / "_cache" / "frames_prev.pkl"}
FROZEN = POSTHOC / "I13_preregistered" / "data"
NEW_STRAUB = POSTHOC / "N_nov" / "N16_straub_values.csv"

for _p in (OUT, SCRATCH):
    assert "onedrive" not in str(_p).lower() and "step02_base" not in str(_p).lower(), _p

WIN = 780.0                       # between-cohort window (every previous session >= 795 s)
COHORTS = ["prev", "new"]
COHORT_LAB = {"prev": "previous (Dec-2025, 0910/0911/6099/6100, 6 A + 8 P)",
              "new": "new (Nov-2026, 9669m/9670f, 4 A + 4 P)"}
PHASES = ["Pre", "During", "Post", "Withdrawal", "Re-exposure"]
PHASE_USER = {"Pre": "Baseline (Pre, d3-5)", "During": "Yoked (During, d6-10)", "Post": "Equal Access (Post, d11-13)",
              "Withdrawal": "Withdrawal (d14-16)", "Re-exposure": "Re-exposure (d17-18)"}
PHASE_DAYS = {"Pre": [3, 4, 5], "During": [6, 7, 8, 9, 10], "Post": [11, 12, 13], "Withdrawal": [14, 15, 16],
              "Re-exposure": [17, 18]}
PHASE_OF_DAY = {d: p for p, ds in PHASE_DAYS.items() for d in ds}
WHOLE_EYE = ("9669_black", "9670_black")
COL = {"Active": "#C0392B", "Passive": "#2E6DB4"}
CMARK = {"prev": "o", "new": "s"}


def reward_of(day: int) -> str:
    d = int(day)
    return "natural" if (d <= 5 or 14 <= d <= 16) else "morphine"


# ------------------------------------------------------------------------------------------------ manifests
def manifest() -> pd.DataFrame:
    """22 mice: cohort, mouse_key, cage, sex, group, pair (cohort-prefixed yoke family / pair), last_day."""
    p = pd.read_csv(PREV_MAN)
    p = pd.DataFrame(dict(cohort="prev", mouse_key=p.mouse_key, cage=p.cage.astype(str), sex=p.sex, group=p.group,
                          pair="prev_fam" + p.pair_id.astype(str), family_active=p.family, last_day=p.last_day))
    n = pd.read_csv(NEW_MAN)
    n["mouse_key"] = n.mouse_key.str.strip()
    act = {r.pair_id: r.mouse_key for r in n.itertuples() if r.group == "Active"}
    n = pd.DataFrame(dict(cohort="new", mouse_key=n.mouse_key, cage=n.cage_folder, sex=n.sex, group=n.group,
                          pair="new_" + n.pair_id, family_active=n.pair_id.map(act), last_day=18))
    M = pd.concat([p, n], ignore_index=True)
    assert len(M) == 22 and M.mouse_key.is_unique, M
    assert (M.groupby("cohort").group.apply(lambda s: (s == "Active").sum()).to_dict() == {"new": 4, "prev": 6})
    assert M.pair.nunique() == 10
    return M


# ------------------------------------------------------------------------------------------------ exact tests
def _clean(x):
    return np.asarray([v for v in np.asarray(x, float) if np.isfinite(v)], float)


def mwu_exact(a, b, alternative="two-sided"):
    """Exact Mann-Whitney by enumerating every relabelling (midranks, ties handled). U = U of a; AUC = U/(na nb)."""
    a, b = _clean(a), _clean(b)
    na, nb = len(a), len(b)
    if na == 0 or nb == 0:
        return dict(n_a=na, n_b=nb, U=np.nan, AUC=np.nan, p=np.nan, p_min=np.nan)
    x = np.r_[a, b]
    r = stats.rankdata(x)
    N = na + nb
    combs = np.array(list(itertools.combinations(range(N), na)))
    RA = r[combs].sum(1)
    ra0 = r[:na].sum()
    U0 = ra0 - na * (na + 1) / 2
    E = na * (N + 1) / 2
    if alternative == "greater":
        p = float(np.mean(RA >= ra0 - 1e-9))
    elif alternative == "less":
        p = float(np.mean(RA <= ra0 + 1e-9))
    else:
        p = float(np.mean(np.abs(RA - E) >= abs(ra0 - E) - 1e-9))
    return dict(n_a=na, n_b=nb, U=float(U0), AUC=float(U0 / (na * nb)), p=p,
                p_min=(2.0 if alternative == "two-sided" else 1.0) / math.comb(N, na))


def van_elteren(strata, alternative="two-sided"):
    """Stratified exact Wilcoxon-Mann-Whitney (van Elteren weights 1/(N_s + 1)); group labels permuted WITHIN each
    stratum (cohort), every relabelling enumerated (the null of the sum = convolution of the per-stratum nulls).
    strata: list of (a_values, b_values). Returns p, the stratified AUC (sum w_s AUC_s / sum w_s, w_s = na nb/(N+1)),
    and the per-stratum AUCs."""
    tot = np.array([0.0])
    t_obs, E, W = 0.0, 0.0, 0.0
    aucs, ns = [], []
    for a, b in strata:
        a, b = _clean(a), _clean(b)
        na, nb = len(a), len(b)
        if na == 0 or nb == 0:
            aucs.append(np.nan)
            ns.append((na, nb))
            continue
        N = na + nb
        r = stats.rankdata(np.r_[a, b])
        combs = np.array(list(itertools.combinations(range(N), na)))
        ts = r[combs].sum(1) / (N + 1)
        tot = np.add.outer(tot, ts).ravel()
        t_obs += r[:na].sum() / (N + 1)
        E += na / 2.0
        W += na * nb / (N + 1)
        aucs.append((r[:na].sum() - na * (na + 1) / 2) / (na * nb))
        ns.append((na, nb))
    if W == 0:
        return dict(p=np.nan, AUC_strat=np.nan, AUC_by_stratum=aucs, n=ns, p_min=np.nan, n_relabellings=0)
    if alternative == "greater":
        p = float(np.mean(tot >= t_obs - 1e-9))
        pmin = float(np.mean(tot >= tot.max() - 1e-9))
    else:
        p = float(np.mean(np.abs(tot - E) >= abs(t_obs - E) - 1e-9))
        pmin = float(np.mean(np.abs(tot - E) >= np.abs(tot - E).max() - 1e-9))
    return dict(p=p, AUC_strat=float(0.5 + (t_obs - E) / W), AUC_by_stratum=aucs, n=ns, p_min=pmin,
                n_relabellings=int(len(tot)))


def signrank_exact(d):
    """Two-sided exact Wilcoxon signed-rank (zeros dropped), every sign pattern enumerated."""
    d = _clean(d)
    nz = d[d != 0]
    n = len(nz)
    if n == 0:
        return dict(n=len(d), n_pos=0, p=np.nan, p_min=np.nan)
    r = stats.rankdata(np.abs(nz))
    w0 = r[nz > 0].sum()
    c = r.sum() / 2
    S = np.array(list(itertools.product([0, 1], repeat=n)), bool)
    ws = (S * r).sum(1)
    p = float(np.mean(np.abs(ws - c) >= abs(w0 - c) - 1e-9))
    return dict(n=len(d), n_pos=int((nz > 0).sum()), p=p, p_min=2.0 / 2 ** n)


def sign_test(n_pos, n):
    if n == 0:
        return np.nan
    return float(min(1.0, stats.binomtest(int(n_pos), int(n), 0.5).pvalue))


# ------------------------------------------------------------------------------------------------ effect sizes / meta
def hedges_g(a, b):
    """Hedges g = J * (mean_a - mean_b) / pooled SD; variance (Borenstein 2009): J^2 [(na+nb)/(na nb) + d^2/(2(na+nb))]."""
    a, b = _clean(a), _clean(b)
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return dict(g=np.nan, var=np.nan, se=np.nan, lo=np.nan, hi=np.nan, md=np.nan, md_var=np.nan, n_a=na, n_b=nb)
    sa, sb = a.var(ddof=1), b.var(ddof=1)
    sp = math.sqrt(((na - 1) * sa + (nb - 1) * sb) / (na + nb - 2))
    md = a.mean() - b.mean()
    d = md / sp if sp > 0 else np.nan
    J = 1 - 3 / (4 * (na + nb) - 9)
    g = J * d
    v = J ** 2 * ((na + nb) / (na * nb) + d ** 2 / (2 * (na + nb)))
    se = math.sqrt(v)
    return dict(g=g, var=v, se=se, lo=g - 1.96 * se, hi=g + 1.96 * se, md=md, md_var=sa / na + sb / nb,
                n_a=na, n_b=nb, sd_pooled=sp)


def meta_re(y, v):
    """DerSimonian-Laird random effects + Hartung-Knapp-Sidik-Jonkman CI, Cochran Q, I^2, tau^2 (k = number of studies)."""
    y, v = np.asarray(y, float), np.asarray(v, float)
    ok = np.isfinite(y) & np.isfinite(v) & (v > 0)
    y, v = y[ok], v[ok]
    k = len(y)
    out = dict(k=k)
    if k == 0:
        return out
    w = 1 / v
    fe = float(np.sum(w * y) / np.sum(w))
    out.update(FE=fe, FE_se=float(math.sqrt(1 / np.sum(w))))
    if k < 2:
        out.update(RE=fe, RE_se=out["FE_se"], RE_lo=fe - 1.96 * out["FE_se"], RE_hi=fe + 1.96 * out["FE_se"],
                   RE_p=float(2 * stats.norm.sf(abs(fe / out["FE_se"]))), Q=np.nan, Q_p=np.nan, I2=np.nan, tau2=np.nan)
        return out
    Q = float(np.sum(w * (y - fe) ** 2))
    df = k - 1
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C)
    ws = 1 / (v + tau2)
    re = float(np.sum(ws * y) / np.sum(ws))
    se = float(math.sqrt(1 / np.sum(ws)))
    q_hk = float(np.sum(ws * (y - re) ** 2) / df)
    se_hk = math.sqrt(max(q_hk, 1e-300) / np.sum(ws))
    tcrit = stats.t.ppf(0.975, df)
    out.update(Q=Q, Q_df=df, Q_p=float(stats.chi2.sf(Q, df)), I2=float(max(0.0, (Q - df) / Q) * 100) if Q > 0 else 0.0,
               tau2=tau2, RE=re, RE_se=se, RE_lo=re - 1.96 * se, RE_hi=re + 1.96 * se,
               RE_p=float(2 * stats.norm.sf(abs(re / se))),
               HKSJ_lo=re - tcrit * se_hk, HKSJ_hi=re + tcrit * se_hk,
               HKSJ_p=float(2 * stats.t.sf(abs(re / se_hk), df)) if se_hk > 0 else np.nan)
    return out


# ------------------------------------------------------------------------------------------------ io
def fp(p):
    if p is None or not np.isfinite(p):
        return "NA"
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"


def fnum(x, nd=2):
    return "NA" if x is None or not np.isfinite(x) else f"{x:.{nd}f}"


def write_readme(folder: Path, title: str, lines: list[str]):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "README.md").write_text("# " + title + "\n\n" + "\n".join(lines) + "\n", encoding="utf-8")


def runs_line(order, rid, function, depends_on, minutes, status, outputs, extra_path=""):
    """one line per analysis -> tools\\posthoc\\port_lib\\runs\\M.csv (header of PORT_RULES How 5); re-runs replace."""
    hdr = ["order", "id", "function", "subfolder", "extra_path", "depends_on", "minutes", "status", "outputs"]
    rows = []
    if RUNS.exists():
        with open(RUNS, encoding="utf-8", newline="") as fh:
            rows = [r for r in csv.reader(fh)][1:]
    rows = [r for r in rows if len(r) > 1 and r[1] != rid]
    rows.append([str(order), rid, function, r"tools\posthoc\port_py\M", extra_path, depends_on, f"{minutes:.2f}",
                 status, outputs])
    rows.sort(key=lambda r: float(r[0]))
    RUNS.parent.mkdir(parents=True, exist_ok=True)
    with open(RUNS, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        w.writerows(rows)


def background():
    try:
        import ctypes
        k = ctypes.windll.kernel32
        k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)        # below normal
    except Exception:  # noqa: BLE001
        pass
