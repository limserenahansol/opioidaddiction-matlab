r"""stats_A.py - the sealed one-cohort statistics (COMBINED\PI_ONE_COHORT_20261209\ANALYSIS_RULES.md, sha256 70aaf637...),
functions COPIED UNCHANGED from COMBINED\PI_ONE_COHORT_20261209\behaviour\behaviour_one_cohort.py (lines 70-170:
signflip_exact, t_stats, _clean, signrank_exact, van_elteren, het_exact) + the family table and the between / within
wrappers of the same file (family_d, rv, between, within logic). figs_A.py uses these for the few one-cohort tests that
did not exist yet (A10, A13, A14 within day 17); reproduce() re-computes existing tests.csv rows before any use.
"""
from __future__ import annotations

import hashlib
import itertools
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PH = Path(r"<PROJECT_ROOT>\analysis\posthoc\20261201")
RULES = PH / "COMBINED" / "PI_ONE_COHORT_20261209" / "ANALYSIS_RULES.md"
RULES_SHA = "70aaf637ac05ddd2aac32880cd554a45d3211db5ea3ac57687516bd8588464e9"
CMD = PH / "COMBINED" / "P07" / "combined_mouse_day.csv"
assert hashlib.sha256(RULES.read_bytes()).hexdigest() == RULES_SHA, "ANALYSIS_RULES.md changed"


def signflip_exact(d):
    """rule 4.1: exact two-sided sign-flip, statistic mean(d), all 2^n sign patterns (observed included)."""
    d = np.asarray(d, float)
    n = len(d)
    S = np.array(list(itertools.product([-1.0, 1.0], repeat=n)))
    m = (S * d).mean(1)
    # tolerance 1e-7 (fix 12-09, independent check): inputs are rounded to 1e-9, so rational ties (e.g. 1/3 + 1/3 +
    # 1/3 vs 1) differ by up to ~1e-8 after rounding; 1e-12 broke them (6 n.s. p values off by 1-2 arrangements)
    return float(np.mean(np.abs(m) >= abs(d.mean()) - 1e-7)), 2.0 / 2 ** n


def t_stats(x):
    """one-sample / paired t of x vs 0 with the t-based 95 % CI of the mean (rule 4.1 / 4.2)."""
    x = np.asarray(x, float)
    n = len(x)
    mean = float(x.mean())
    sd = float(x.std(ddof=1)) if n > 1 else np.nan
    if n < 2 or not np.isfinite(sd) or sd == 0:
        return dict(mean=mean, lo=np.nan, hi=np.nan, t=np.nan, df=n - 1, p_t=np.nan, sd=sd)
    se = sd / math.sqrt(n)
    tc = stats.t.ppf(0.975, n - 1)
    r = stats.ttest_1samp(x, 0.0)
    return dict(mean=mean, lo=mean - tc * se, hi=mean + tc * se, t=float(r.statistic), df=n - 1, p_t=float(r.pvalue),
                sd=sd)


def _clean(x):  # copy of m_common._clean (unchanged)
    return np.asarray([v for v in np.asarray(x, float) if np.isfinite(v)], float)


def signrank_exact(d):
    """copy of m_common.signrank_exact (unchanged): two-sided exact Wilcoxon signed-rank (zeros dropped), every sign
    pattern enumerated."""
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


def van_elteren(strata, alternative="two-sided"):
    """copy of m_common.van_elteren (unchanged): stratified exact Wilcoxon-Mann-Whitney (van Elteren weights
    1/(N_s + 1)); group labels permuted WITHIN each stratum (cohort), every relabelling enumerated."""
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


def het_exact(x, cohort):
    """rule 4.3b / c: stat = mean(new) - mean(prev); the cohort labels re-arranged in all C(n, n_new) ways."""
    x = np.asarray(x, float)
    isnew = np.asarray([c == "new" for c in cohort])
    n, k = len(x), int(isnew.sum())
    if k == 0 or k == n:
        return dict(p_het=np.nan, het_diff=np.nan, n_arr=0, eff_prev=np.nan, eff_new=np.nan)
    obs = x[isnew].mean() - x[~isnew].mean()
    tot = x.sum()
    sims = []
    for comb in itertools.combinations(range(n), k):
        s = x[list(comb)].sum()
        sims.append(s / k - (tot - s) / (n - k))
    sims = np.asarray(sims)
    # tolerance 1e-7 (fix 12-09): see signflip_exact
    return dict(p_het=float(np.mean(np.abs(sims) >= abs(obs) - 1e-7)), het_diff=float(obs), n_arr=len(sims),
                eff_prev=float(x[~isnew].mean()), eff_new=float(x[isnew].mean()))


# ------------------------------------------------------------------------------------------------ families
def load_families():
    D = pd.read_csv(CMD)
    fam = D[["cohort", "pair", "group", "mouse_key"]].drop_duplicates().reset_index(drop=True)
    assert len(fam) == 22 and fam.pair.nunique() == 10 and (fam.group == "Active").sum() == 10
    order = sorted(fam.pair.unique(), key=lambda s: (0 if s.startswith("prev") else 1, s))
    fam["fam_order"] = fam.pair.map({p: i for i, p in enumerate(order)})
    fam = fam.sort_values(["fam_order", "group", "mouse_key"]).reset_index(drop=True)
    return D, fam, order


D, FAM, FAM_ORDER = load_families()
MICE = FAM.mouse_key.tolist()
GROUP = FAM.set_index("mouse_key").group
COHORT = FAM.set_index("mouse_key").cohort
PAIR = FAM.set_index("mouse_key").pair


def rv(v):
    return v.round(9) if isinstance(v, pd.Series) else np.round(np.asarray(v, float), 9)


def family_d(v):
    rows = []
    for f in FAM_ORDER:
        g = FAM[FAM.pair == f]
        a = g[g.group == "Active"].mouse_key.iloc[0]
        ps = g[g.group == "Passive"].mouse_key.tolist()
        va = v.get(a, np.nan)
        vp = [v.get(p, np.nan) for p in ps]
        vp = [x for x in vp if np.isfinite(x)]
        if np.isfinite(va) and len(vp) >= 1:
            rows.append(dict(family=f, cohort=g.cohort.iloc[0], active=a, passive=";".join(ps), A=va,
                             P=float(np.mean(vp)), n_P_used=len(vp), d=float(np.round(va - np.mean(vp), 9))))
    return pd.DataFrame(rows)


def between(test_id, v, **extra):
    """rule 4.1 headline + 4.3 sensitivity on mouse values v (pd.Series by mouse_key), as behaviour_one_cohort.between"""
    v = rv(pd.Series(v, dtype=float).reindex(MICE))
    fd = family_d(v)
    d = fd.d.values
    n = len(d)
    p_sf, floor = signflip_exact(d)
    ts = t_stats(d)
    het = het_exact(d, fd.cohort.values)
    strat = van_elteren([([v[k] for k in MICE if GROUP[k] == "Active" and COHORT[k] == c],
                          [v[k] for k in MICE if GROUP[k] == "Passive" and COHORT[k] == c]) for c in ("prev", "new")])
    row = dict(test_id=test_id, kind="family_paired", n_families=n, n_fam_prev=int((fd.cohort == "prev").sum()),
               n_fam_new=int((fd.cohort == "new").sum()), effect=ts["mean"], ci_lo=ts["lo"], ci_hi=ts["hi"],
               effect_median=float(np.median(d)), p_signflip=p_sf, p_signflip_floor=floor, t=ts["t"], df=ts["df"],
               p_t=ts["p_t"], p_strat=strat["p"], p_strat_floor=strat["p_min"], p_het=het["p_het"],
               effect_prev=het["eff_prev"], effect_new=het["eff_new"], n_pos=int((d > 0).sum()),
               n_neg=int((d < 0).sum()), n_zero=int((d == 0).sum()),
               n_pos_prev=int(((d > 0) & (fd.cohort.values == "prev")).sum()),
               n_pos_new=int(((d > 0) & (fd.cohort.values == "new")).sum()))
    for g, s in (("Active", "A"), ("Passive", "P")):
        m = [k for k in MICE if GROUP[k] == g and np.isfinite(v[k])]
        row[f"n_{s}"] = len(m)
        row[f"median_{s}"] = float(np.median(v[m])) if m else np.nan
        for c in ("prev", "new"):
            mc = [k for k in m if COHORT[k] == c]
            row[f"median_{s}_{c}"] = float(np.median(v[mc])) if mc else np.nan
    row.update(extra)
    return row, fd


def within(test_id, delta, group, **extra):
    """rule 4.2 + 4.3c on mouse changes delta (pd.Series by mouse_key) of one group, as behaviour_one_cohort.within"""
    delta = rv(pd.Series(delta, dtype=float).reindex(MICE))
    m = [k for k in MICE if GROUP[k] == group and np.isfinite(delta[k])]
    x = np.asarray([delta[k] for k in m], float)
    coh = np.asarray([COHORT[k] for k in m])
    sr = signrank_exact(x)
    ts = t_stats(x)
    het = het_exact(x, coh)
    row = dict(test_id=test_id, kind=f"within_{group}", n=len(m), n_prev=int((coh == "prev").sum()),
               n_new=int((coh == "new").sum()), effect=ts["mean"], ci_lo=ts["lo"], ci_hi=ts["hi"],
               effect_median=float(np.median(x)), p_wilcoxon=sr["p"], p_wilcoxon_floor=sr["p_min"], t=ts["t"],
               df=ts["df"], p_t=ts["p_t"], p_het=het["p_het"], effect_prev=het["eff_prev"],
               effect_new=het["eff_new"], n_pos=int((x > 0).sum()), n_neg=int((x < 0).sum()),
               n_zero=int((x == 0).sum()), n_pos_prev=int(((x > 0) & (coh == "prev")).sum()),
               n_neg_prev=int(((x < 0) & (coh == "prev")).sum()), n_pos_new=int(((x > 0) & (coh == "new")).sum()),
               n_neg_new=int(((x < 0) & (coh == "new")).sum()),
               median_prev=float(np.median(x[coh == "prev"])) if (coh == "prev").any() else np.nan,
               median_new=float(np.median(x[coh == "new"])) if (coh == "new").any() else np.nan)
    row.update(extra)
    return row


def reproduce():
    """before use: the copies must re-create existing tests.csv rows of the behaviour part (headline + sensitivity)."""
    B = PH / "COMBINED" / "PI_ONE_COHORT_20261209" / "behaviour"
    T = pd.read_csv(B / "tests.csv").set_index("test_id")
    MV = pd.read_csv(B / "mouse_values.csv")
    for tid in ("S2_PR780_EqualAccess_AvsP", "S2_PR780_Withdrawal_AvsP", "S8_bouts780_13to14_AvsP",
                "S2_PRwhole_Baseline_AvsP"):
        v = MV[MV.test_id == tid].set_index("mouse_key").value
        r, _ = between(tid, v)
        for f in ("effect", "ci_lo", "ci_hi", "p_signflip", "t", "p_t", "p_strat", "p_het", "n_pos", "n_families"):
            assert abs(r[f] - T.loc[tid, f]) < 1e-9, (tid, f, r[f], T.loc[tid, f])
    for tid, g in (("S2_PR780_Withdrawal_vsBL_Active", "Active"), ("S8_bouts780_16to17_Passive", "Passive")):
        v = MV[MV.test_id == tid].set_index("mouse_key").value
        r = within(tid, v, g)
        for f in ("effect", "p_wilcoxon", "p_t", "p_het", "n_pos", "n_neg"):
            assert abs(r[f] - T.loc[tid, f]) < 1e-9, (tid, f, r[f], T.loc[tid, f])
    return True
