r"""compute_A.py - the one-cohort tests that Part A needs and that did not exist yet (EXPLORATORY), with the sealed rules
(COMBINED\PI_ONE_COHORT_20261209\ANALYSIS_RULES.md; functions in stats_A.py are copied unchanged and reproduce
behaviour\tests.csv before use).

  A10  day 13 -> 14 (I13-10, user 11-30): per mouse e2 = log2((day-14 licks in the first 2 min + 0.5) /
       (day-13 licks in the first 2 min + 0.5)), r2 = the same for the rest of the window (2 min to 780 s);
       D2 = e2 - r2. Licks = LD-PY (def_py, contacts never), early = [-1 s, 120 s) as I13-10, window 0-780 s for
       BOTH cohorts (the sealed between-cohort window). Reproduction first: the same code with I13-10's windows
       (new 0-910 s, previous 0-780 s) must give i13_10_values.csv k = 2 exactly. Also day 13 -> 15 (I13-10).
  A13  REENG P2 (share of 30-s pauses that end within 2 min, Kaplan-Meier, per mouse x phase; pr2_per_mouse.csv):
       change Withdrawal -> Re-exposure (dP2) family-paired + within-group; levels per phase family-paired.
  A14  lick rhythm (ILI peak, ms; LD-PY, I13-05 rule; microstructure mouse_day_values.csv): within day 17 change =
       last 5 min (480-780 s) - first 5 min (0-300 s); control = the mouse's mean of the same within-session change
       on its Baseline days 3-5; day 13 / 18 for the notes.
  A8   (fix round 12-09) within-group p(lick) change day 13 -> 14 re-run on behaviour_stopglm mouse_day_values.csv,
       asserted equal to its tests.csv row, for the per-cohort counts the A8 message prints (new 4 of 4 fell).
  DIR  per-cohort family directions (k of n families A > P, per cohort) of every family test the Part A titles use,
       read from the family tables of the source analyses.
  A5   (deck v3, 12-10) day-11 drops earned in the 5-10 and 10-13 min blocks, family-paired (the figure marks every
       block it shows; 0-5 min = the registered behaviour test, reproduced first).
  A3   (deck v3, 12-11, audit H01) within-group PR change from the mouse's own Baseline with the second Baseline window
       (days 4-5) for Equal Access, Withdrawal and Re-exposure, both groups: PR = combined_mouse_day.csv PR_RL_780, mean
       over the phase's days minus the mean over Baseline days 4-5. Reproduction first: the same code with days 3-5 must
       give behaviour tests.csv S2_PR780_<phase>_vsBL_<group> (effect, signed-rank p, t p, heterogeneity p, counts).
Writes tables_A\tests_A.csv, tables_A\values_A.csv (mouse values), tables_A\family_A.csv, tables_A\cum_licks_A10.csv,
tables_A\cohort_directions.csv.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stats_A as S  # noqa: E402

OUT = HERE.parent / "tables_A"
OUT.mkdir(exist_ok=True)
PH = S.PH
I13D = PH / "I13_preregistered" / "data"
I13V = PH / "I13_followup" / "I13-10" / "tables" / "i13_10_values.csv"
REENG = PH / "NEXT_LEVEL_20261207" / "REENG" / "pr2_per_mouse.csv"
MIC = PH / "COMBINED" / "ONE_COHORT_EXTRA_20261209" / "microstructure"
BEH = PH / "COMBINED" / "PI_ONE_COHORT_20261209" / "behaviour"
BSG = PH / "COMBINED" / "TRANSITION_TRAJECTORIES_20261209" / "behaviour_stopglm"
EARLY_S, WIN_S, PSEUDO = 120.0, 780.0, 0.5

ROWS, VALS, FAMS = [], [], []


def key_of(mouse):
    return mouse.replace("9669m_", "9669_").replace("9670f_", "9670_")


def add_between(tid, v, **kw):
    r, fd = S.between(tid, v, **kw)
    ROWS.append(r)
    for x in fd.itertuples():
        FAMS.append(dict(test_id=tid, family=x.family, cohort=x.cohort, active=x.active, passive=x.passive, A=x.A,
                         P=x.P, d=x.d))
    for k, val in pd.Series(v, dtype=float).items():
        if np.isfinite(val):
            VALS.append(dict(test_id=tid, mouse_key=k, cohort=S.COHORT[k], group=S.GROUP[k], family=S.PAIR[k],
                             value=float(val)))
    return r


def add_within(tid, v, group, **kw):
    r = S.within(tid, v, group, **kw)
    ROWS.append(r)
    for k, val in pd.Series(v, dtype=float).items():
        if np.isfinite(val) and S.GROUP[k] == group:
            VALS.append(dict(test_id=tid, mouse_key=k, cohort=S.COHORT[k], group=group, family=S.PAIR[k],
                             value=float(val)))
    return r


# ------------------------------------------------------------------------------------------------ A10
def a10():
    ses = pd.read_csv(I13D / "sessions.csv", dtype={"cage": str})
    lk = pd.read_csv(I13D / "licks.csv", usecols=["session_id", "t_s", "def_py", "is_contact"])
    lk = lk[lk.def_py.astype(str).str.lower().eq("true") & ~lk.is_contact.astype(str).str.lower().eq("true")]
    sp = ses[ses.task == "PR"]
    assert not sp.is_yoked_replay.astype(str).eq("True").any()
    LT = {sid: np.sort(g.t_s.to_numpy(float)) for sid, g in lk[lk.session_id.isin(sp.session_id)].groupby("session_id")}
    SESS = {(r.mouse, int(r.day)): r for r in sp.itertuples()}

    def counts(mouse, day, E, early=EARLY_S):
        r = SESS.get((mouse, day))
        if r is None:
            return None
        t = LT.get(r.session_id, np.array([]))
        return int(np.sum((t >= -1.0) & (t < early))), int(np.sum((t >= early) & (t < E)))

    # reproduction of I13-10 (k = 2): new 0-910 s ('main'), previous 0-780 s ('cap780')
    V = pd.read_csv(I13V)
    ref = V[(V.k == 2) & (V.pair.isin(["13->14", "13->15"])) &
            (((V.cohort == "current") & (V.evar == "main")) | ((V.cohort == "previous") & (V.evar == "cap780")))]
    for r in ref.itertuples():
        E = 910.0 if r.cohort == "current" else 780.0
        b, s_ = counts(r.mouse, r.day_B, E), counts(r.mouse, r.day_S, E)
        assert (b[0], b[1], s_[0], s_[1]) == (r.B_early, r.B_rest, r.S_early, r.S_rest), (r.mouse, r.pair)
    assert len(ref) == 2 * 21, len(ref)

    cum = []
    for day_S in (14, 15):
        e, rr = {}, {}
        for m in ses.mouse.unique():
            b, s_ = counts(m, 13, WIN_S), counts(m, day_S, WIN_S)
            if b is None or s_ is None:
                continue
            k = key_of(m)
            e[k] = np.log2((s_[0] + PSEUDO) / (b[0] + PSEUDO))
            rr[k] = np.log2((s_[1] + PSEUDO) / (b[1] + PSEUDO))
            VALS.append(dict(test_id=f"A10_counts_13to{day_S}", mouse_key=k, cohort=S.COHORT[k], group=S.GROUP[k],
                             family=S.PAIR[k], value=np.nan, B_early=b[0], B_rest=b[1], S_early=s_[0], S_rest=s_[1]))
        e, rr = pd.Series(e), pd.Series(rr)
        Dd = e - rr
        tag = f"13to{day_S}"
        for g in ("Active", "Passive"):
            add_within(f"A10_e2_{tag}_{g}", e, g, measure="log2 ratio first 2 min", day_S=day_S)
            add_within(f"A10_r2_{tag}_{g}", rr, g, measure="log2 ratio rest (2-13 min)", day_S=day_S)
            add_within(f"A10_D2_{tag}_{g}", Dd, g, measure="e2 - r2", day_S=day_S)
        add_between(f"A10_e2_{tag}_AvsP", e, measure="log2 ratio first 2 min", day_S=day_S)
        add_between(f"A10_r2_{tag}_AvsP", rr, measure="log2 ratio rest (2-13 min)", day_S=day_S)
        add_between(f"A10_D2_{tag}_AvsP", Dd, measure="e2 - r2", day_S=day_S)
    # cumulative licks (10-s bins, 0-780 s) days 13 and 14, every mouse with both days
    grid = np.arange(0, WIN_S + 1e-9, 10.0)
    for m in ses.mouse.unique():
        for day in (13, 14):
            r = SESS.get((m, day))
            if r is None or SESS.get((m, 14)) is None:
                continue
            t = LT.get(r.session_id, np.array([]))
            t = np.where(t < 0, 0.0, t)
            t = t[(t >= 0) & (t < WIN_S)]
            c = np.searchsorted(np.sort(t), grid, side="right")
            k = key_of(m)
            for gx, cx in zip(grid, c):
                cum.append(dict(mouse_key=k, cohort=S.COHORT[k], group=S.GROUP[k], family=S.PAIR[k], day=day,
                                t_s=gx, cum_licks=int(cx)))
    pd.DataFrame(cum).to_csv(OUT / "cum_licks_A10.csv", index=False)


# ------------------------------------------------------------------------------------------------ A13
def a13():
    P = pd.read_csv(REENG).set_index("mouse_key")
    assert len(P) == 21 and "6099_white" not in P.index
    d = (P.RE - P.WD).round(12)
    assert np.allclose(d.values, P.dP2.values, atol=2e-6), "dP2 differs from RE - WD"
    for k in P.index:
        assert P.loc[k, "group"] == S.GROUP[k] and P.loc[k, "cohort"] == S.COHORT[k], k
    add_between("A13_dP2_AvsP", d, measure="change in P2 (Re-exposure - Withdrawal)")
    add_within("A13_dP2_Active", d, "Active", measure="change in P2")
    add_within("A13_dP2_Passive", d, "Passive", measure="change in P2")
    for ph in ("BL", "EA", "WD", "RE"):
        add_between(f"A13_P2_{ph}_AvsP", P[ph], measure=f"P2 level {ph}")


# ------------------------------------------------------------------------------------------------ A14
def a14():
    M = pd.read_csv(MIC / "mouse_day_values.csv")
    M["wchg"] = M.py_late5_ili_peak_ms - M.py_early5_ili_peak_ms
    bl = M[M.day.isin([3, 4, 5])].groupby("mouse_key").wchg.mean()
    for day in (13, 17, 18):
        x = M[M.day == day].set_index("mouse_key").wchg
        for g in ("Active", "Passive"):
            add_within(f"A14_wchg_d{day}_{g}", x, g, measure=f"ILI peak last 5 min - first 5 min, day {day}")
            add_within(f"A14_wchg_d{day}_vsBL_{g}", x - bl.reindex(x.index), g,
                       measure=f"within-session ILI change day {day} - own Baseline within-session change")
    for g in ("Active", "Passive"):
        add_within(f"A14_wchg_BL_{g}", bl, g, measure="ILI peak last 5 - first 5 min, Baseline mean d3-5")


# ------------------------------------------------------------------------------------------------ A8
def a8():
    """A8 message (fix round 12-09): per-cohort counts of the within-group p(lick) change day 13 -> 14. The behaviour_stopglm
    row has no per-cohort counts, so the same within test is re-run here on its own mouse_day_values.csv and must
    reproduce the stored row (effect, signed-rank p, heterogeneity p, n up / down) before its cohort counts are used."""
    M = pd.read_csv(BSG / "mouse_day_values.csv")
    P = M.pivot_table(index="mouse_key", columns="day", values="p_lick", aggfunc="first")
    T = pd.read_csv(BSG / "tests.csv").set_index("test_id")
    d = (P[14] - P[13]).dropna()
    for g in ("Active", "Passive"):
        r = add_within(f"A8_plick_13to14_{g}", d, g, measure="p(lick) change day 13 -> 14 (= behaviour_stopglm T3 day 14)")
        ref = T.loc[f"p_lick|T3|14|within_{g}"]
        for f_, fr in (("effect", "effect"), ("p_wilcoxon", "p_head"), ("p_het", "p_het"), ("n_pos", "n_pos"),
                       ("n_neg", "n_neg"), ("n", "n"), ("effect_prev", "effect_prev"), ("effect_new", "effect_new"),
                       ("p_t", "p_t")):
            assert abs(float(r[f_]) - float(ref[fr])) < 1e-8, (g, f_, r[f_], ref[fr])


# ------------------------------------------------------------------------------------------------ A5 (deck v3)
D07 = {"new": PH / "FXD" / "D07" / "d07_day11_within_session.csv",
       "prev": PH / "PREV_new_methods" / "D07" / "d07_day11_within_session.csv"}


def a5():
    """A5 (deck v3, rule 10: a mark on every block the figure shows): day-11 drops earned per block, 5-10 min and 10-13
    min, family-paired (the 0-5 min block = behaviour tests.csv S4_drops0to5min_d11_AvsP, reproduced here first).
    Blocks: D07 within-session tables (FXD / PREV_new_methods) 0-5 and 5-10 min; 10-13 min = drops in the first 780 s
    (COMBINED\\P07 combined_mouse_day.csv rewards_780, day 11) minus the two 5-min blocks (= D07 10-13 min on every
    previous-cohort mouse, asserted; new cohort 0 <= it <= its D07 10-15 min)."""
    C = pd.read_csv(S.CMD)
    r780 = C[C.day == 11].set_index("mouse_key").rewards_780.astype(float)
    b = {0: {}, 1: {}, 2: {}}
    for coh, path in D07.items():
        t = pd.read_csv(path).set_index("mouse_key")
        for k in t.index:
            if k not in r780.index:
                continue
            x0, x1 = float(t.loc[k, "0-5 min"]), float(t.loc[k, "5-10 min"])
            last = float(r780[k]) - x0 - x1
            if coh == "prev":
                assert last == float(t.loc[k, "10-13 min"]), k
            else:
                assert 0 <= last <= float(t.loc[k, "10-15 min"]), k
            b[0][k], b[1][k], b[2][k] = x0, x1, last
    assert all(len(x) == 22 for x in b.values())
    MV = pd.read_csv(BEH / "mouse_values.csv")
    v05 = MV[MV.test_id == "S4_drops0to5min_d11_AvsP"].set_index("mouse_key").value
    assert len(v05) == 22 and all(abs(b[0][k] - v05[k]) < 1e-9 for k in v05.index)
    r, _ = S.between("chk", pd.Series(b[0]))
    T = pd.read_csv(BEH / "tests.csv").set_index("test_id").loc["S4_drops0to5min_d11_AvsP"]
    assert abs(r["p_signflip"] - T.p_signflip) < 1e-12 and abs(r["effect"] - T.effect) < 1e-9
    add_between("A5_drops5to10_d11_AvsP", pd.Series(b[1]), measure="drops earned day 11, 5-10 min")
    add_between("A5_drops10to13_d11_AvsP", pd.Series(b[2]), measure="drops earned day 11, 10-13 min (rewards_780 - 0-10)")


# ------------------------------------------------------------------------------------------------ A3 (deck v3, H01)
PH_DAYS3 = {"EqualAccess": [11, 12, 13], "Withdrawal": [14, 15, 16], "Re-exposure": [17, 18]}


def a3_bl45():
    """audit H01: the within-group PR change against BOTH Baseline windows. Days 3-5 = the registered behaviour rows
    (reproduced here first, every field the slide prints); days 4-5 = new rows A3_PR780_<phase>_vsBL45_<group>."""
    C = pd.read_csv(S.CMD)
    pr = lambda days: C[C.day.isin(days)].groupby("mouse_key").PR_RL_780.mean()  # noqa: E731
    T = pd.read_csv(BEH / "tests.csv").set_index("test_id")
    bl35, bl45 = pr([3, 4, 5]), pr([4, 5])
    for ph, days in PH_DAYS3.items():
        x = pr(days)
        for g in ("Active", "Passive"):
            r = S.within("chk", x - bl35.reindex(x.index), g)
            ref = T.loc[f"S2_PR780_{ph}_vsBL_{g}"]
            for f_ in ("effect", "p_wilcoxon", "p_t", "p_het", "n_pos", "n_neg", "effect_prev", "effect_new"):
                assert abs(float(r[f_]) - float(ref[f_])) < 1e-9, (ph, g, f_, r[f_], ref[f_])
            add_within(f"A3_PR780_{ph}_vsBL45_{g}", x - bl45.reindex(x.index), g,
                       measure=f"PR (first 780 s) {ph} - Baseline days 4-5")


# ------------------------------------------------------------------------------------------------ A8pre (deck v3, H02)
def holm(ps):
    """Holm step-down adjusted p values (the plan's correction over S1-S4)"""
    ps = np.asarray(ps, float)
    o = np.argsort(ps)
    m, run, out = len(ps), 0.0, np.empty(len(ps))
    for r, i in enumerate(o):
        run = max(run, min(1.0, (m - r) * ps[i]))
        out[i] = run
    return out


def a8pre():
    """audit H02: the pre-registered P1 / S1-S4 (behaviour tests.csv S5_* / S6_*, quoted from m18_planned_tests.json)
    reproduced from the p(lick) values of behaviour_stopglm mouse_day_values.csv (asserted, every p and Holm p), and the
    audit's S2 caveat: an exact permutation of the 4 v 4 group difference (all C(8, 4) relabellings, two-sided) and the
    Holm values with it. Rows A8pre_*."""
    from scipy import stats
    M = pd.read_csv(BSG / "mouse_day_values.csv")
    P = M.pivot_table(index="mouse_key", columns="day", values="p_lick", aggfunc="first")
    T = pd.read_csv(BEH / "tests.csv").set_index("test_id")
    A = [k for k in S.MICE if S.GROUP[k] == "Active"]
    lag = P[14] - (P[15] + P[16]) / 2
    chg = P[14] - P[13]
    coh = lambda ks, c: [k for k in ks if S.COHORT[k] == c]  # noqa: E731
    p1 = {c: stats.ttest_1samp(lag[coh(A, c)].astype(float), 0.0).pvalue for c in ("prev", "new")}
    y = lag[A].to_numpy(float)
    X = np.c_[np.ones(len(y)), [1.0 if S.COHORT[k] == "prev" else -1.0 for k in A]]
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    se = np.sqrt((r @ r / (len(y) - 2)) * np.linalg.inv(X.T @ X)[0, 0])
    s1 = 2 * stats.t.sf(abs(b[0] / se), len(y) - 2)
    PS = [k for k in S.MICE if S.GROUP[k] == "Passive"]
    s2 = {c: stats.ttest_ind(chg[coh(A, c)].dropna(), chg[coh(PS, c)].dropna(), equal_var=False).pvalue
          for c in ("prev", "new")}
    nA = coh(A, "new")
    s3 = stats.ttest_1samp((P[17] - P[16])[nA].astype(float), 0.0).pvalue
    s4 = stats.ttest_1samp(((P[17] - P[16]).abs() - chg.abs())[nA].astype(float), 0.0).pvalue
    hol = holm([s1, s2["new"], s3, s4])
    for got, tid, f in ((p1["new"], "S5_P1_new", "p_prereg"), (p1["prev"], "S5_P1_prev_ref", "p_prereg"),
                        (s1, "S5_S1_pooled", "p_prereg"), (s2["new"], "S6_S2_new", "p_prereg"),
                        (s2["prev"], "S6_S2_prev_ref", "p_prereg"), (s3, "S5_S3_new", "p_prereg"),
                        (s4, "S5_S4_new", "p_prereg"), (hol[0], "S5_S1_pooled", "p_holm"), (hol[1], "S6_S2_new", "p_holm"),
                        (hol[2], "S5_S3_new", "p_holm"), (hol[3], "S5_S4_new", "p_holm")):
        assert abs(float(got) - float(T.loc[tid, f])) < 1e-9, (tid, f, got, T.loc[tid, f])
    assert abs(b[0] - T.loc["S5_S1_pooled", "effect"]) < 1e-9
    a_, p_ = chg[nA].to_numpy(float), chg[coh(PS, "new")].to_numpy(float)
    x = np.r_[a_, p_]
    obs = abs(a_.mean() - p_.mean())
    sims = [abs(x[list(c)].mean() - np.delete(x, list(c)).mean()) for c in itertools.combinations(range(len(x)), len(a_))]
    p_perm = float(np.mean(np.asarray(sims) >= obs - 1e-9))
    hp = holm([s1, p_perm, s3, s4])
    ROWS.append(dict(test_id="A8pre_S2_new_perm", kind="exact_permutation", n_A=len(a_), n_P=len(p_), effect=float(a_.mean() - p_.mean()),
                     p_perm=p_perm, p_perm_floor=2.0 / len(sims), n_relabellings=len(sims), p_holm_perm_S2=float(hp[1]),
                     p_holm_perm_S1=float(hp[0]), p_welch=float(s2["new"]),
                     measure="S2 = p(lick) day 14 - day 13, new cohort, Active vs Passive group; exact permutation"))


# ------------------------------------------------------------------------------------------------ A9t1 (deck v3, H03)
T1V = PH / "I13_preregistered" / "test1" / "tables" / "pair_values_per_mouse.csv"


def t1_values():
    """the figure values of the pre-registered I13 test 1 slide: per mouse log2 change of the licks in the first / last
    5 min, variant main, the pre-registered 780-s sensitivity window (evar cap780) for both cohorts, k = 5, LD-PY"""
    V = pd.read_csv(T1V)
    V = V[(V.variant == "main") & (V.evar == "cap780") & (V.k.astype(str) == "5") & (V.measure == "lick_LD-PY")
          & V.valid.astype(str).eq("True")]
    out = {}
    for pr in ("16->17", "17->18"):
        for col, nm in (("dEarly_log2", "first"), ("dLate_log2", "last")):
            x = V[V.pair == pr].assign(k=lambda d: d.mouse.map(key_of)).set_index("k")[col].astype(float)
            assert x.index.is_unique and set(x.index) <= set(S.MICE), (pr, col)
            out[(pr, nm)] = x
    return out


def a9t1():
    """audit H03: the yoke-pair and within-group tests of the I13 test 1 slide (both cohorts together = exploratory, NOT
    pre-registered; the cohort panels show the pre-registered exact Mann-Whitney, quoted from its table)"""
    for (pr, nm), x in t1_values().items():
        tag = f"A9t1_{pr.replace('->', 'to')}_{nm}"
        add_between(f"{tag}_AvsP", x, measure=f"log2 change of licks, {nm} 5 min, {pr}")
        for g in ("Active", "Passive"):
            add_within(f"{tag}_{g}", x, g, measure=f"log2 change of licks, {nm} 5 min, {pr}")


# ------------------------------------------------------------------------------------------------ DIR
def directions():
    out = []
    for src, path in (("beh", BEH / "family_values.csv"), ("bsg", BSG / "family_values.csv"),
                      ("mic", MIC / "family_values.csv"), ("A", OUT / "family_A.csv"),
                      ("lp", PH / "COMBINED" / "LICK_PUPIL_PATTERNS_20261210" / "tables" / "family_values.csv"),
                      # v3.1 (12-12): the interval-between-drops package (A4iri)
                      ("di", PH / "COMBINED" / "DROP_INTERVAL_20261212" / "tables" / "family_values.csv")):
        F = pd.read_csv(path)
        for tid, g in F.groupby("test_id"):
            r = dict(src=src, test_id=tid)
            for c in ("prev", "new"):
                x = g[g.cohort == c].d.round(9)
                r[f"n_fam_{c}"] = len(x)
                r[f"n_pos_{c}"] = int((x > 0).sum())
                r[f"n_neg_{c}"] = int((x < 0).sum())
                r[f"mean_d_{c}"] = float(x.mean()) if len(x) else np.nan
            out.append(r)
    pd.DataFrame(out).to_csv(OUT / "cohort_directions.csv", index=False)


def main():
    assert S.reproduce()
    a8()
    a10()
    a13()
    a14()
    a5()
    a3_bl45()
    a8pre()
    a9t1()
    pd.DataFrame(ROWS).to_csv(OUT / "tests_A.csv", index=False)
    pd.DataFrame(VALS).to_csv(OUT / "values_A.csv", index=False)
    pd.DataFrame(FAMS).to_csv(OUT / "family_A.csv", index=False)
    directions()
    print(f"tests_A.csv: {len(ROWS)} rows")


if __name__ == "__main__":
    main()
