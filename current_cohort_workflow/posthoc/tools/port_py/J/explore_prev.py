# PORT_SOURCE: tools\exploratory\explore_days1to18.py sha256=15660965110e2280d4c3050e7e376b9a12651c420eddf9bae6721e721e639f61 (agent H, 2026-12-02; unchanged); copied 2026-12-02 by agent J (J\_make_explore_prev.py)
# PORT NOTES (agent J, 2026-12-02; PREVIOUS cohort, Dec 2025, 14 mice = 6 Active + 8 Passive group; diff in
#   J\explore_prev.PORT_DIFF.txt; every change marked 'PORT J'):
#   - inputs: J\j_prep.py tables in analysis\posthoc\20261201\PREV_new_methods\data (master_prev.csv = one row per
#     session with the master_day_level columns over the first 780 s; licks_py_prev.csv = LD-PY Python-logged licks with
#     the valid flag; licks_fs_prev.csv = LD-FS frame-sampled onsets; rewards_py_prev.csv) + the frame cache (pupil)
#   - window 780 s (first 13 min; sessions hand-stopped at 795-1026 s) where the new cohort uses 910 s; E1 'whole' = the
#     whole session; camera 30.56 Hz (measured) instead of 30.26; no whole-eye mice; the 14-mouse manifest
#   - E2 (4 cages, sex = 2 cages each), E4 (no per-frame hot-plate hand scores on this PC: class % and onsets only),
#     E7 (frame-table trace and frame-sampled events) and main() rewritten; README texts rewritten for this cohort;
#     the computations of E1, E3, E5, E6 are the new-cohort code unchanged
#!/usr/bin/env python3
r"""
explore_days1to18.py - EXPLORATORY E1-E7 on the saved day 1-18 outputs (9669m / 9670f), per phase and group.

Made 2026-12-02 (agent H, fork for E1-E7) as a COPY of explore_days1to5.py (2026-11-19; that file is unchanged), after
the user's decision of 2026-11-19 ("all you analysis new methods sounds interesting! try this for future analysis!")
and the post-hoc start (2026-12-01). Checklist rows E1-E7 in analysis/posthoc_plan/posthoc_checklist.csv; ideas in
analysis/posthoc_plan/NEW_IDEAS_20261119.md. The methods are the 11-19 ones, extended to days 1-18:

  E1 (idea I03)  PR as a function of licks (+1 schedule: n rewards <-> n(n+1)/2 counted licks); sessions still
                 licking at the end (censored); quit time = last lick before a final pause >= 30 s. All PR-task sessions.
  E2 (I02)       clock time of the session start vs PR and pupil; within mouse AND within phase (start time is
                 confounded with the day); cage = sex = time block (9670f always first) is descriptive only.
  E3 (L04)       lick clusters (ILI < 0.5 s; Dwyer 2012) and bouts (gap >= 1 s): number ('seeking') and size ('liking');
                 morphine vs natural-reward own-PR days per mouse; log-change decomposition between phases.
  E4 (L05)       hot-plate first-response latency from the hand scores of days 5 / 10 / 13 / 16 / 18, split into
                 REFLEXIVE (first flinch) and AFFECTIVE (first licking / hindlimb licking / rearing), next to tail
                 immersion (TI) of the same day.
  E5 (I04)       day-to-day reliability per phase: ICC(3,1) (consistency) and ICC(2,1) (agreement), 95 % CI.
  E6 (L06)       engaged / disengaged states: the 30-s pause rule vs Poisson HMMs (2 states on 1-s bins as before,
                 2 states on 10-s bins, 3 states on 10-s bins).
  E7 (I06/I08)   pupil GLM: reward kernel with and without lick regressors, per phase and group.

Binding rules:
  * sessions are chosen by their TASK (FR3 / FR5 / PR / PASSIVE in master_day_level.csv), never by group;
  * P09: a PASSIVE-task session (the Passive group's yoked replay, days 6-10, intraoral spout) gives NO lick-derived
    value anywhere: its lick-line signals are contacts (licks_long.csv holds 912 of them) and are dropped; its
    delivered drops and its pupil stay;
  * days 1-5 and 11-18 every mouse self-administers: 'Passive group (own PR)';
  * window: the first 910 s for every non-PR measure (day 13 = the first 15:10 of its 20 min; day 1's untimed runs are
    cut at 910 s); PR on day 13 = the whole 1210-s session (E1), with the first-15:10 values beside it;
  * PR = RequirementLast = rewards + 1 (session_metrics full_session pr_final_req);
  * the 2 whole-eye mice (9669m black, 9670f black: eye damage) have no pupil: out of every pupil mean and test;
  * mouse = unit; exact Mann-Whitney between groups (4 vs 4 floor p 0.029; 3 vs 3 floor 0.10), exact sign-flip
    signed-rank within a group (n 4 floor 0.125); uncorrected; EXPLORATORY.

Reads ONLY saved outputs (never re-runs a daily step): analysis/master_day_level.csv, session_metrics.csv,
licks_long.csv, rewards_long.csv, days/day<N>/pr_checks_day<N>.csv, cohort_manifest.csv,
assays/day<N>/<cage>/<mouse>/ManualScoringResults_*HOT*.mat, assays/tail_immersion_all.csv, the pupil traces the
tables use (concat_choice.active_pupil_root + pupil_check_examples.session: the frames-out rules of the pupil-check
pictures) and analysis/pupil_check/pupil_check_verdicts.csv. Writes only analysis/exploratory/<YYYYMMDD>/.
Runs at Windows idle priority with background I/O and one thread.
usage: python explore_days1to18.py [--out-date YYYYMMDD] [--only E1,E3,...]
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import ctypes  # noqa: E402
import datetime as dt  # noqa: E402
import itertools  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TOOLS = Path(r"<PROJECT_ROOT>\tools")      # PORT J: explicit (this copy lives in tools\posthoc\port_py\J)
P = TOOLS.parent
A = P / "analysis"
sys.path.insert(0, str(Path(__file__).resolve().parent))      # PORT J: J\prev_paths.py, J\j_prep.py
import prev_paths as PJ  # noqa: E402  PORT J

WIN_S = 780.0              # PORT J: previous cohort, first 13 min (new cohort 910 s)
DAY13_FULL_S = 1210.0
CLUSTER_ILI_S = 0.5
BOUT_GAP_S = 1.0
CRIT_PAUSE_S = 30.0
LAST_S = 60.0
CAM_HZ = 30.56             # PORT J: previous camera, median over 243 sessions 30.564 Hz (j_prep)
TAG = "EXPLORATORY - previous cohort (Dec 2025), days 1-18, n = 14 mice"      # PORT J
LICK_DEF = "LD-PY"                                                           # PORT J
LICK_DEF_TEXT = {"LD-PY": "Python log 의 lick (LD-PY; frozen event build 의 이 코호트 기본 정의; 6일 / 13일 Saleae 와 같음)",
                 "LD-FS": "frame table 의 Lick_TTL 0→1 onset (LD-FS = frame-sampled, 이전 코호트 발표 정의; 민감도 분석)"}
TAX = np.arange(-int(round(2 * CAM_HZ)), int(round(6 * CAM_HZ)))     # frames around a reward (-2 .. +6 s)
GCOL = {"Active": "#c0392b", "Passive": "#2c6fbb"}                    # project colours (binding)
GMRK = {"Active": "o", "Passive": "s"}
GLAB = {"Active": "Active group", "Passive": "Passive group (own PR)"}
WHOLE_EYE = set()          # PORT J: no whole-eye mice in the previous cohort
PHASES = ["Baseline", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]
PHASE_DAYS = {"Baseline": (1, 2, 3, 4, 5), "Yoked": (6, 7, 8, 9, 10), "Equal Access": (11, 12, 13),
              "Withdrawal": (14, 15, 16), "Re-exposure": (17, 18)}
PR_PHASE_DAYS = {"Baseline": (3, 4, 5), "Yoked": (6, 7, 8, 9, 10), "Equal Access": (11, 12, 13),
                 "Withdrawal": (14, 15, 16), "Re-exposure": (17, 18)}
PHASE_SHORT = {"Baseline": "BL", "Yoked": "Yoked", "Equal Access": "EA", "Withdrawal": "WD", "Re-exposure": "RE"}
PARTS = ["Baseline FR", "Baseline PR", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]
LICK_COLS_MASTER = ["licks", "licks_per_min", "licks_valid", "licks_lockout", "bout_count", "bouts_per_min",
                    "mean_licks_per_bout", "within_bout_ili_ms", "lick_rate_in_bout_hz", "time_to_reward_median_s",
                    "ili_under_80ms_pct", "licks_per_reward", "rewards", "rewards_per_min", "pr_breakpoint",
                    "pr_last_completed_req", "pr_final_req"]


def phase_of(day: int) -> str:
    for k, v in PHASE_DAYS.items():
        if int(day) in v:
            return k
    return "?"


def part_of(day: int) -> str:
    d = int(day)
    if d <= 2:
        return "Baseline FR"
    if d <= 5:
        return "Baseline PR"
    return phase_of(d)


def reward_of(day: int) -> str:
    d = int(day)
    return "natural" if (d <= 5 or 14 <= d <= 16) else "morphine"


def background():
    try:
        k = ctypes.windll.kernel32
        h = k.GetCurrentProcess()
        k.SetPriorityClass(h, 0x40)            # IDLE_PRIORITY_CLASS
        k.SetPriorityClass(h, 0x00100000)      # PROCESS_MODE_BACKGROUND_BEGIN: very low I/O priority
    except Exception:  # noqa: BLE001
        pass


def manifest() -> pd.DataFrame:
    """PORT J: the 14 previous-cohort mice (prev_paths.manifest): group, sex, cage, pair_id = Eli PairID 1-6 (yoke family;
    families 1 and 4 have 2 Passive mice), family = the family's Active mouse, last_day (6099_white 13)."""
    m = PJ.manifest().rename(columns={"mouse_key": "mouse_id"})
    return m.set_index("mouse_id")


def lab(mid: str) -> str:
    c, m = mid.split("_", 1)
    return f"{c} {m}"


def spearman(x, y):
    from scipy.stats import spearmanr
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 4:
        return np.nan, np.nan, int(ok.sum())
    r, p = spearmanr(x[ok], y[ok])
    return float(r), float(p), int(ok.sum())


def fnum(v, nd=2):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "NA"
    return f"{v:.{nd}f}"


def fp(p):
    if p is None or not np.isfinite(p):
        return "NA"
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"


def save(fig, path: Path):
    fig.text(0.995, 0.005, TAG, ha="right", va="bottom", fontsize=7, color="0.45")
    fig.savefig(path, dpi=130)
    plt.close(fig)


def readme(d: Path, title: str, lines: list):
    (d / "README.md").write_text(f"# {title}\n\n**{TAG}.** tools/posthoc/port_py/J/explore_prev.py (explore_days1to18.py 의 사본, 이전 코호트 입력) 가 만듦 "
                                 f"({dt.datetime.now():%Y-%m-%d %H:%M}). 탐색 분석 (EXPLORATORY): 주 분석이 아님, "
                                 f"보정 안 한 p, 쥐 = 단위.\n\n" + "\n".join(lines) + "\n", encoding="utf-8")


def runs(t: np.ndarray, gap: float) -> np.ndarray:
    """sizes of the runs of event times split where the interval is >= gap"""
    if len(t) == 0:
        return np.array([], int)
    br = np.flatnonzero(np.diff(t) >= gap)
    return np.diff(np.r_[0, br + 1, len(t)])


def tri_n(v: float) -> int:
    """largest n with n(n+1)/2 <= v: the rewards the +1 schedule gives for v counted licks"""
    return int(math.floor((math.sqrt(8 * v + 1) - 1) / 2)) if v >= 0 else -1


# ------------------------------------------------------------------------------------------------ exact tests
_FLIPS, _COMBOS = {}, {}


def _flips(n):
    if n not in _FLIPS:
        _FLIPS[n] = np.array(list(itertools.product([1.0, -1.0], repeat=n)))
    return _FLIPS[n]


def _combos(n, k):
    if (n, k) not in _COMBOS:
        _COMBOS[(n, k)] = np.array(list(itertools.combinations(range(n), k)), dtype=int)
    return _COMBOS[(n, k)]


def signrank_exact(d):
    """two-sided exact sign-flip test of the Wilcoxon signed-rank statistic (midranks; zeros add 0)."""
    from scipy.stats import rankdata
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n == 0:
        return np.nan, 0
    if np.all(d == 0):
        return 1.0, n
    sr = np.sign(d) * rankdata(np.abs(d))
    T = _flips(n) @ sr
    return float(np.mean(np.abs(T) >= abs(sr.sum()) - 1e-9)), n


def mw_exact(x, y):
    """two-sided exact Mann-Whitney over all label assignments (midranks). AUC = P(x > y) + 0.5 P(tie)."""
    from scipy.stats import rankdata
    x, y = np.asarray(x, float), np.asarray(y, float)
    x, y = x[np.isfinite(x)], y[np.isfinite(y)]
    nx, ny = len(x), len(y)
    if nx == 0 or ny == 0:
        return np.nan, np.nan, nx, ny
    r = rankdata(np.concatenate([x, y]))
    R = r[_combos(nx + ny, nx)].sum(axis=1)
    mu = nx * (nx + ny + 1) / 2.0
    robs = r[:nx].sum()
    p = float(np.mean(np.abs(R - mu) >= abs(robs - mu) - 1e-9))
    auc = float((robs - nx * (nx + 1) / 2.0) / (nx * ny))
    return p, auc, nx, ny


def by_phase_group(df: pd.DataFrame, col: str, phase_col: str = "phase", phases=PHASES, extra_cols=(),
                   label: str | None = None) -> list:
    """per mouse: mean of `col` over its sessions in the phase; per group: median and n; Active vs Passive group exact
    Mann-Whitney. extra_cols: also give their group medians (e.g. rewards earned beside a comparison)."""
    rows = []
    for ph in phases:
        sub = df[(df[phase_col] == ph) & df[col].notna()]
        if not len(sub):
            continue
        pm = sub.groupby(["mouse", "group"])[[col] + [c for c in extra_cols if c in sub and c != col]].mean().reset_index()
        a = pm[pm.group == "Active"]
        b = pm[pm.group == "Passive"]
        p, auc, na, nb = mw_exact(a[col], b[col])
        r = dict(measure=label or col, phase=ph, n_A=na, median_A=float(a[col].median()) if na else np.nan,
                 n_P=nb, median_P=float(b[col].median()) if nb else np.nan, AUC_A_gt_P=auc, p_MW_exact=p,
                 values_A="; ".join(f"{lab(m)} {v:.4g}" for m, v in zip(a.mouse, a[col])),
                 values_P="; ".join(f"{lab(m)} {v:.4g}" for m, v in zip(b.mouse, b[col])))
        for c in extra_cols:
            if c in pm:
                r[f"{c}_median_A"] = float(a[c].median()) if na else np.nan
                r[f"{c}_median_P"] = float(b[c].median()) if nb else np.nan
        rows.append(r)
    return rows


def group_label(group: str, task: str) -> str:
    if task == "PASSIVE":
        return "Passive group (yoked replay, no licks)"
    return GLAB.get(group, group)


# ------------------------------------------------------------------------------------------------ E1
def e1(M, L, R, SMF, man, out: Path, res: dict):
    d = out / "E1_pr_licks"
    d.mkdir(parents=True, exist_ok=True)
    rl_full = SMF.set_index("session").pr_final_req
    rows = []
    for s in M[M.task == "PR"].itertuples():
        E = float(s.session_end_s)                  # PORT J: whole session (hand-stopped, 795-1026 s)
        lk = L[(L.session == s.session) & (L.mouse == s.mouse)]
        rwall = np.sort(R[(R.session == s.session) & (R.mouse == s.mouse)].t_s.to_numpy(float))

        def win(end):
            w = lk[(lk.t_s >= 0) & (lk.t_s <= end)]
            t = np.sort(w.t_s.to_numpy(float))
            v = int((w.counted == 1).sum())
            rw = rwall[(rwall >= 0) & (rwall <= end)]
            n = len(rw)
            iri = np.diff(rw)
            last = float(t[-1]) if len(t) else np.nan
            quit_ = bool(len(t)) and (end - last >= CRIT_PAUSE_S)
            return dict(rewards=n, licks=len(t), counted_licks=v, rewards_from_counted=tri_n(v),
                        rewards_from_all_licks=tri_n(len(t)), progress_after_last_reward=v - n * (n + 1) // 2,
                        last_lick_s=last, final_gap_s=(end - rw[-1]) if n else np.nan,
                        recent_iri_median_s=float(np.median(iri[-5:])) if len(iri) else np.nan,
                        licks_last60s=int(np.sum(t >= end - LAST_S)), quit=quit_,
                        quit_min=(last / 60) if quit_ else np.nan, censored=not quit_)

        full, first = win(E), win(WIN_S)
        rl = float(rl_full.get(s.session, np.nan))
        r = dict(day=int(s.day), phase=phase_of(s.day), reward_type=reward_of(s.day), mouse=s.mouse,
                 group=man.loc[s.mouse, "group"], group_label=group_label(man.loc[s.mouse, "group"], s.task),
                 sex=man.loc[s.mouse, "sex"], session=s.session, window_end_s=E, PR_RL=rl,
                 PR_RL_formula=full["rewards"] + 1, master_rewards_first780=s.rewards,
                 master_licks_valid_first780=s.licks_valid)
        r.update(full)
        r.update({f"{k}_first780": v for k, v in first.items()})
        rows.append(r)
    E1 = pd.DataFrame(rows)
    E1["rule_holds"] = E1.rewards_from_counted == E1.rewards
    E1["RL_equals_rewards_plus_1"] = E1.PR_RL == E1.PR_RL_formula
    E1["matches_master_first780"] = ((E1.rewards_first780 == E1.master_rewards_first780)
                                     & (E1.counted_licks_first780 == E1.master_licks_valid_first780))
    E1.to_csv(d / "E1_pr_licks.csv", index=False)
    # per phase x group (mouse = unit); rewards beside every comparison
    E1["censored_f"] = E1.censored.astype(float)
    E1["censored_first780_f"] = E1.censored_first780.astype(float)
    S = []
    for c, lb in (("PR_RL", "PR (RequirementLast; whole session)"), ("rewards", "rewards earned (whole session)"),
                  ("censored_f", "share of sessions still licking at the end"),
                  ("quit_min", "quit time (min), sessions that quit"), ("final_gap_s", "final gap after the last reward (s)"),
                  ("licks_last60s", "licks in the last 60 s")):
        S += by_phase_group(E1, c, extra_cols=("rewards",), label=lb)
    SS = pd.DataFrame(S)
    SS.to_csv(d / "E1_summary_phase_group.csv", index=False)
    r_all = spearman(E1.licks, E1.rewards)
    r_cnt = spearman(E1.counted_licks, E1.rewards)
    cens = E1.groupby(["phase", "group"]).agg(n=("censored", "size"), censored=("censored", "sum"),
                                               quit_min_median=("quit_min", "median"),
                                               final_gap_median_s=("final_gap_s", "median")).reset_index()
    cens.to_csv(d / "E1_censoring_phase_group.csv", index=False)
    res["E1"] = dict(
        n_sessions=len(E1), rule_holds=int(E1.rule_holds.sum()),
        rule_fails=E1[~E1.rule_holds][["day", "mouse", "rewards", "counted_licks", "rewards_from_counted"]].to_dict("records"),
        from_all_licks_within1=int((abs(E1.rewards_from_all_licks - E1.rewards) <= 1).sum()),
        RL_equals_rewards_plus_1=int(E1.RL_equals_rewards_plus_1.sum()),
        RL_mismatch=E1[~E1.RL_equals_rewards_plus_1][["day", "mouse", "rewards", "PR_RL", "final_gap_s"]].to_dict("records"),
        matches_master_first780=int(E1.matches_master_first780.sum()),
        master_mismatch=E1[~E1.matches_master_first780][
            ["day", "mouse", "rewards_first780", "master_rewards_first780", "counted_licks_first780",
             "master_licks_valid_first780"]].to_dict("records"),
        rho_licks_rewards=r_all[0], rho_counted_rewards=r_cnt[0],
        censored=int(E1.censored.sum()), censored_first780=int(E1.censored_first780.sum()),
        censored_by_phase_group={f"{r.phase} | {r.group}": f"{int(r.censored)}/{int(r.n)}" for r in cens.itertuples()},
        quit_min_median_by_phase_group={f"{r.phase} | {r.group}": (None if pd.isna(r.quit_min_median) else
                                                                     round(float(r.quit_min_median), 2))
                                        for r in cens.itertuples()},
        censored_changes_whole_vs_first780=int((E1.censored != E1.censored_first780).sum()),   # PORT J
        days1to5_check=dict(n=int((E1.day <= 5).sum()), rule_holds=int(E1[E1.day <= 5].rule_holds.sum()),
                            censored=int(E1[E1.day <= 5].censored.sum()),
                            censored_by_day={int(k): int(v) for k, v in
                                             E1[E1.day <= 5].groupby("day").censored.sum().items()}))
    # figure
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    xs = np.arange(0, E1.counted_licks.max() + 30)
    ax[0].plot(xs, [tri_n(x) for x in xs], color="0.55", lw=1, label="rule: n rewards = n(n+1)/2 counted licks")
    for g in ("Active", "Passive"):
        z = E1[E1.group == g]
        ax[0].scatter(z.counted_licks, z.rewards, s=22, marker=GMRK[g], facecolor=GCOL[g], edgecolor="none",
                      alpha=0.75, label=GLAB[g])
    ax[0].set_xlabel("counted licks (whole session, 795-1026 s)")
    ax[0].set_ylabel("rewards earned (PR = rewards + 1)")
    ax[0].set_title(f"E1a  PR follows the counted licks (rule holds {int(E1.rule_holds.sum())}/{len(E1)})", fontsize=10)
    ax[0].legend(fontsize=8, loc="lower right")
    days = np.arange(3, 19)
    for g in ("Active", "Passive"):
        z = E1[E1.group == g].groupby("day").censored.mean().reindex(days)
        ax[1].plot(days, 100 * z, "-", marker=GMRK[g], color=GCOL[g], ms=6, lw=2, label=GLAB[g])
    ax[1].axvspan(5.5, 10.5, color="0.92", zorder=0)
    ax[1].text(8, 103, "Yoked 6-10: Active only\n(Passive group = replay, no own PR)", ha="center", fontsize=7.5,
               va="bottom")
    ax[1].set_ylim(-5, 120)
    ax[1].set_xticks(days)
    ax[1].set_xlabel("day")
    ax[1].set_ylabel("% of sessions still licking at the end")
    ax[1].set_title("E1b  censored PR (no final pause >= 30 s)", fontsize=10)
    ax[1].legend(fontsize=8, loc="lower left")
    for g, off in (("Active", -0.12), ("Passive", 0.12)):
        z = E1[E1.group == g]
        q = z[z.quit]
        c = z[~z.quit]
        ax[2].scatter(q.day + off, q.quit_min, s=26, marker=GMRK[g], color=GCOL[g], alpha=0.8,
                      label=f"{GLAB[g]}: quit")
        ax[2].scatter(c.day + off, c.window_end_s / 60, s=30, marker="^", facecolor="none", edgecolor=GCOL[g],
                      label=f"{GLAB[g]}: still licking")
    ax[2].axhline(WIN_S / 60, color="0.6", ls=":", lw=1)
    ax[2].set_xticks(days)
    ax[2].set_xlabel("day")
    ax[2].set_ylabel("quit time (min); open triangle = still licking at the end")
    ax[2].set_title(f"E1c  quit = last lick before a final pause >= {CRIT_PAUSE_S:.0f} s (whole session)", fontsize=10)
    ax[2].legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    save(fig, d / "E1_pr_vs_licks.png")
    # PORT J: README text for the previous cohort
    cg = res["E1"]["censored_by_phase_group"]
    qg = res["E1"]["quit_min_median_by_phase_group"]
    # PORT J: the Nov-deck note N03 ('Active quit before the end in ~3 % of morphine-day sessions, Passive ~58 %')
    mo = E1[E1.reward_type == "morphine"]
    n03 = {g: dict(quit=int(z.quit.sum()), n=len(z), pct=round(100 * float(z.quit.mean()), 1))
           for g, z in mo.groupby("group")}
    n03_780 = {g: dict(quit=int(z.quit_first780.sum()), n=len(z), pct=round(100 * float(z.quit_first780.mean()), 1))
               for g, z in mo.groupby("group")}
    res["E1"]["N03_quit_share_morphine_days_whole"] = n03
    res["E1"]["N03_quit_share_morphine_days_first780"] = n03_780
    res["E1"]["session_end_s_range"] = [float(E1.window_end_s.min()), float(E1.window_end_s.max())]
    lines = [
        "## 무엇",
        "- PR 은 요구가 1, 2, 3 ... 으로 늘어서 보상 n 개 = counted lick n(n+1)/2 개로 정해집니다 (아이디어 I03). 이전 코호트도 "
        "같은 PR (1부터 +1, lock-out 0.2 s).",
        "- 세션 끝까지 핥고 있던 세션 (마지막 30 s 이상 쉼이 없음) 은 PR 이 잘린 값 (censored) 입니다.",
        "- 그만둔 시각 `quit_min` = 마지막 30 s 이상 쉼 앞의 마지막 lick.",
        "## 자료 (이전 코호트)",
        "- frozen event build (`I13_preregistered\\data`, cohort previous) 의 Python log lick (LD-PY; `counted` = log 의 valid 표시), "
        "보상 명령 (reward_cmd), trial 시작. PR = 그 세션의 RequirementLast (= 이전 표와 179/179 같음).",
        "- PR task 세션만 (3-18일). 6-10일 Passive 그룹은 PASSIVE task (yoked replay, lick 선 잠김) 라서 넣지 않음 (P09).",
        "## 규칙",
        f"- 'whole' = 세션 전체 (손으로 멈춤: {res['E1']['session_end_s_range'][0]:.0f}-{res['E1']['session_end_s_range'][1]:.0f} s); "
        "`*_first780` 열 = 처음 780 s (새 코호트의 910 s 대신; 모든 세션이 795 s 이상).",
        "- PR = RequirementLast = 보상 + 1.",
        "- Passive 그룹은 1-5일, 11-18일에 자기 PR (own PR) 입니다.",
        "## 주요 숫자",
        f"- 규칙이 맞는 세션: {res['E1']['rule_holds']}/{res['E1']['n_sessions']} (안 맞는 세션: " + ("; ".join(
            f"{r['day']}일 {lab(r['mouse'])} 보상 {r['rewards']}, counted {r['counted_licks']} → {r['rewards_from_counted']}"
            for r in res["E1"]["rule_fails"]) or "없음") + "). lick 과 보상의 Spearman "
        f"{fnum(res['E1']['rho_licks_rewards'], 3)} (counted lick {fnum(res['E1']['rho_counted_rewards'], 3)}).",
        f"- PR = 보상 + 1 인 세션: {res['E1']['RL_equals_rewards_plus_1']}/{res['E1']['n_sessions']}" + (
            " (아닌 세션: " + "; ".join(f"{r['day']}일 {lab(r['mouse'])} 보상 {r['rewards']}, RL {r['PR_RL']:.0f}"
                                     for r in res["E1"]["RL_mismatch"]) + ")" if res["E1"]["RL_mismatch"] else "") + ".",
        f"- 끝까지 핥던 (censored) 세션: 전체 {res['E1']['censored']}/{len(E1)} (처음 780 s 로 자르면 "
        f"{res['E1']['censored_first780']}).",
        "- phase x group 별 censored (세션 수): " + "; ".join(f"{k} {v}" for k, v in cg.items()) + ".",
        "- 그만둔 세션의 그만둔 시각 중앙값 (분): " + "; ".join(
            f"{k} {v if v is not None else '없음 (모두 끝까지 핥음)'}" for k, v in qg.items()) + ".",
        "- Nov deck N03 ('모르핀 날 세션 중 끝 전에 그만둔 비율: Active 약 3 %, Passive 약 58 %', 정의 CHECK) 와 비교, 같은 "
        "규칙 (30 s 쉼): 세션 전체 " + "; ".join(f"{g} {v['quit']}/{v['n']} = {v['pct']} %" for g, v in n03.items()) +
        "; 처음 780 s " + "; ".join(f"{g} {v['quit']}/{v['n']} = {v['pct']} %" for g, v in n03_780.items()) + ".",
        "- log 표 (master_prev, 처음 780 s) 와 다른 세션 (보상, counted lick): " + (
            "; ".join(f"{r['day']}일 {lab(r['mouse'])} 보상 {r['rewards_first780']} vs {r['master_rewards_first780']}, counted "
                      f"{r['counted_licks_first780']} vs {r['master_licks_valid_first780']}"
                      for r in res["E1"]["master_mismatch"]) or "없음") +
        " (창 경계: 여기는 t <= 780 s, master_prev 는 t < 780 s).",
        "- 표: `E1_pr_licks.csv`, `E1_summary_phase_group.csv` (쥐별 phase 평균 → 그룹 중앙값, 정확 Mann-Whitney; 보상 수를 "
        "옆에 둠), `E1_censoring_phase_group.csv`.",
        "## 주의",
        "- censored 세션의 PR 은 하한값입니다. 세션을 손으로 멈췄으므로 '끝까지 핥음' 은 멈춘 시각에도 달려 있습니다.",
        "- 6 대 8 정확 Mann-Whitney 의 가장 작은 p = 0.0007 (6 대 7 = 0.0012).",
        "- 11일부터는 쥐마다 스스로 얻은 양이 다릅니다: 보상 수를 함께 보세요."]
    readme(d, "E1 - PR 은 lick 수의 함수, 끝까지 핥던 세션, 그만둔 시각, 이전 코호트 (idea I03)", lines)
    return E1


# ------------------------------------------------------------------------------------------------ E2
# PORT J: E2 rewritten for the previous cohort (start times from the frozen build; 4 cages)
def e2(M, SMF, man, out: Path, res: dict):
    """PORT J (previous cohort): the start time is the log's first event (frozen build `start_time`, local clock),
    not pr_checks_dayN.csv. 4 cages (0910 M, 0911 F, 6099 M, 6100 F): sex = 2 cages each, so cage / sex / time block
    are descriptive only. Within mouse x phase deviations exactly as in the new-cohort code."""
    d = out / "E2_time_of_day"
    d.mkdir(parents=True, exist_ok=True)
    X = M[["day", "mouse", "session", "task", "rewards", "pupil_median_px", "pupil_out_pct_780", "cage", "sex",
           "start_time", "in_previous_analysis"]].copy()
    X["cage"] = X.cage.astype(str).str.zfill(4)
    X["start_h"] = [(lambda x: x.hour + x.minute / 60 + x.second / 3600)(dt.datetime.fromisoformat(s))
                    for s in X.start_time]
    X["group"] = [man.loc[m, "group"] for m in X.mouse]
    X["phase"] = [phase_of(v) for v in X.day]
    X["PR_RL"] = X.session.map(SMF.set_index("session").pr_final_req)
    X.loc[X.task != "PR", ["PR_RL"]] = np.nan
    X["rewards_own"] = np.where(X.task == "PR", X.rewards, np.nan)          # P09: replay drops are not earned
    # within mouse AND within phase deviations
    pr = X.task == "PR"
    for c in ("start_h", "rewards_own", "PR_RL"):
        X[c + "_dev_pr"] = np.where(pr, X[c] - X[pr].groupby(["mouse", "phase"])[c].transform("mean").reindex(X.index),
                                    np.nan)
    pup = (~X.mouse.isin(WHOLE_EYE)) & X.pupil_median_px.notna()
    mean_p = X[pup].groupby(["mouse", "phase"]).pupil_median_px.transform("mean").reindex(X.index)
    mean_t = X[pup].groupby(["mouse", "phase"]).start_h.transform("mean").reindex(X.index)
    X["pupil_dev_pct"] = np.where(pup, 100 * (X.pupil_median_px / mean_p - 1), np.nan)
    X["start_h_dev_pupil"] = np.where(pup, X.start_h - mean_t, np.nan)
    X.to_csv(d / "E2_time_of_day.csv", index=False)
    rr = spearman(X.start_h_dev_pr, X.rewards_own_dev_pr)
    rl = spearman(X.start_h_dev_pr, X.PR_RL_dev_pr)
    rp = spearman(X.start_h_dev_pupil, X.pupil_dev_pct)
    per_phase = []
    for ph in PHASES:
        z = X[X.phase == ph]
        a = spearman(z.start_h_dev_pr, z.rewards_own_dev_pr)
        b = spearman(z.start_h_dev_pupil, z.pupil_dev_pct)
        per_phase.append(dict(phase=ph, rho_time_rewards=a[0], p_rewards=a[1], n_rewards=a[2],
                              rho_time_pupil=b[0], p_pupil=b[1], n_pupil=b[2],
                              within_mouse_start_range_min=float(60 * z[z.task == "PR"].groupby("mouse").start_h.agg(
                                  lambda s: s.max() - s.min()).median()) if (z.task == "PR").any() else np.nan))
    PPh = pd.DataFrame(per_phase)
    PPh.to_csv(d / "E2_within_mouse_phase_rho.csv", index=False)
    # the 4 cages: mean start per day and their order (first -> last)
    cage_day = X.groupby(["day", "cage"]).start_h.mean().unstack()
    cages = list(cage_day.columns)
    sex_day = X.groupby(["day", "sex"]).start_h.mean().unstack()
    cage_day["order_first_to_last"] = [" < ".join(r[cages].dropna().sort_values().index) for _, r in cage_day.iterrows()]
    cage_day["diff_M_minus_F_h"] = sex_day["M"] - sex_day["F"]
    cage_day["day_span_h"] = X.groupby("day").start_h.agg(lambda s: s.max() - s.min())
    cage_day.to_csv(d / "E2_cage_start_by_day.csv")
    order_counts = cage_day.order_first_to_last.value_counts()
    first_cage = cage_day[cages].idxmin(axis=1).value_counts()
    # sex (= 2 cages each = time block) by phase: PR, descriptive (7 F vs 7 M; from day 14 7 vs 6)
    cp = []
    for ph in PHASES:
        z = X[(X.phase == ph) & (X.task == "PR")]
        pm = z.groupby(["mouse", "sex"])[["PR_RL", "rewards_own", "start_h"]].mean().reset_index()
        f_, m_ = pm[pm.sex == "F"], pm[pm.sex == "M"]
        p, auc, nf, nm = mw_exact(f_.PR_RL, m_.PR_RL)
        cp.append(dict(phase=ph, n_F=nf, n_M=nm, start_h_F=float(f_.start_h.mean()) if nf else np.nan,
                       start_h_M=float(m_.start_h.mean()) if nm else np.nan,
                       PR_median_F=float(f_.PR_RL.median()) if nf else np.nan,
                       PR_median_M=float(m_.PR_RL.median()) if nm else np.nan,
                       AUC_F_gt_M=auc, p_MW_exact=p,
                       PR_by_cage="; ".join(f"{c} {v:.1f}" for c, v in
                                            z.groupby(["mouse", "cage"]).PR_RL.mean().groupby("cage").median().items())))
    CP = pd.DataFrame(cp)
    CP.to_csv(d / "E2_cage_sex_timeblock_by_phase.csv", index=False)
    # within each yoke family: every Passive-group mouse vs its Active partner (families 1 and 4: 2 Passive mice)
    pair = []
    for pid, g in man.reset_index().groupby("pair_id"):
        am = g[g.group == "Active"].mouse_id.iloc[0]
        for pm_ in g[g.group == "Passive"].mouse_id:
            for day in range(1, 19):
                ta = X[(X.day == day) & (X.mouse == am)].start_h
                tp = X[(X.day == day) & (X.mouse == pm_)].start_h
                if len(ta) and len(tp):
                    pair.append(dict(pair=pid, day=day, phase=phase_of(day), active=am, passive=pm_,
                                     passive_minus_active_min=60 * (float(tp.iloc[0]) - float(ta.iloc[0]))))
    PA = pd.DataFrame(pair)
    PA.to_csv(d / "E2_pair_start_difference.csv", index=False)
    pair_sum = PA.groupby("phase").passive_minus_active_min.agg(["median", "min", "max", "size"]).reindex(PHASES)
    n_after = PA.groupby("phase").passive_minus_active_min.agg(lambda s: f"{int((s > 0).sum())}/{len(s)}").reindex(PHASES)
    res["E2"] = dict(
        n=len(X), within_mouse_phase_rho_time_rewards=rr[0], p_rewards=rr[1], n_rewards=rr[2],
        within_mouse_phase_rho_time_PR=rl[0], p_PR=rl[1],
        within_mouse_phase_rho_time_pupil=rp[0], p_pupil=rp[1], n_pupil=rp[2],
        per_phase=PPh.round(3).to_dict("records"),
        sex_mean_start_h_by_phase={r.phase: [round(float(r.start_h_F), 2), round(float(r.start_h_M), 2)]
                                   for r in CP.itertuples()},
        sex_PR_by_phase=CP[["phase", "PR_median_F", "PR_median_M", "AUC_F_gt_M", "p_MW_exact", "PR_by_cage"]]
        .round(3).to_dict("records"),
        diff_M_minus_F_h_median=float(cage_day.diff_M_minus_F_h.median()),
        diff_M_minus_F_h_range=[float(cage_day.diff_M_minus_F_h.min()), float(cage_day.diff_M_minus_F_h.max())],
        cage_orders=order_counts.to_dict(), first_cage_counts=first_cage.to_dict(),
        day_span_h_median=float(cage_day.day_span_h.median()),
        pair_passive_minus_active_min=pair_sum.round(1).reset_index().to_dict("records"),
        pair_passive_after_active=n_after.to_dict(),
        days3to5_check=dict(rho_time_rewards_within_mouse=spearman(
            *(lambda z: (z.start_h - z.groupby("mouse").start_h.transform("mean"),
                         z.rewards - z.groupby("mouse").rewards.transform("mean")))(X[X.day.isin([3, 4, 5])]))[0],
            rho_time_pupil_within_mouse=spearman(
                *(lambda z: (z.start_h - z.groupby("mouse").start_h.transform("mean"),
                             100 * (z.pupil_median_px / z.groupby("mouse").pupil_median_px.transform("mean") - 1)))(
                    X[X.day.isin([3, 4, 5]) & ~X.mouse.isin(WHOLE_EYE) & X.pupil_median_px.notna()]))))
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    for m, g in X.groupby("mouse"):
        g = g.sort_values("day")
        gr = man.loc[m, "group"]
        ax[0].plot(g.day, g.start_h, "-" if man.loc[m, "sex"] == "F" else "--", marker=GMRK[gr], color=GCOL[gr], ms=4,
                   lw=1, alpha=0.8)
    ax[0].set_xticks(range(1, 19))
    ax[0].set_xlabel("day")
    ax[0].set_ylabel("session start (clock hour)")
    ax[0].set_title(f"E2a  start times (solid F = 0911, 6100; dashed M = 0910, 6099); M - F median "
                    f"{fnum(res['E2']['diff_M_minus_F_h_median'])} h", fontsize=9)
    for g in ("Active", "Passive"):
        ax[0].plot([], [], marker=GMRK[g], color=GCOL[g], label=GLAB[g])
    ax[0].legend(fontsize=7)
    for g in ("Active", "Passive"):
        z = X[(X.group == g) & (X.task == "PR")]
        ax[1].scatter(60 * z.start_h_dev_pr, z.rewards_own_dev_pr, s=18, marker=GMRK[g], color=GCOL[g], alpha=0.7,
                      label=GLAB[g])
        z = X[(X.group == g) & X.pupil_dev_pct.notna()]
        ax[2].scatter(60 * z.start_h_dev_pupil, z.pupil_dev_pct, s=18, marker=GMRK[g], color=GCOL[g], alpha=0.7,
                      label=GLAB[g] if g == "Active" else "Passive group (own PR or replay)")
    for a in ax[1:]:
        a.axhline(0, color="0.6", lw=0.8)
        a.axvline(0, color="0.6", lw=0.8)
        a.set_xlabel("start time minus the mouse's mean in that phase (min)")
        a.legend(fontsize=7)
    ax[1].set_ylabel("rewards (first 780 s) minus the mouse's phase mean (own PR)")
    ax[1].set_title(f"E2b  within mouse x phase: Spearman {rr[0]:+.2f} (p {fp(rr[1])}, n {rr[2]})", fontsize=10)
    ax[2].set_ylabel("pupil median (first 780 s), % from the mouse's phase mean")
    ax[2].set_title(f"E2c  pupil (all 14 mice): Spearman {rp[0]:+.2f} (p {fp(rp[1])}, n {rp[2]})", fontsize=10)
    fig.tight_layout()
    save(fig, d / "E2_time_of_day.png")
    oc = "; ".join(f"{k} ({v}일)" for k, v in list(order_counts.items())[:4])
    lines = [
        "## 무엇",
        "- 세션 시작 시각 (frozen event build 의 `start_time` = Python log 의 첫 사건, 현지 시각) 과 PR / 보상 / 동공의 관계 "
        "(아이디어 I02). 새 코호트와 같은 방법.",
        "## 규칙",
        "- cage 4개: 0910 (수컷), 0911 (암컷), 6099 (수컷), 6100 (암컷). 성별 = cage 2개씩이라 성별 / cage / 시간대는 나눌 수 "
        "없음 → 설명용.",
        "- 쥐 안의 시작 시각은 날짜 (phase) 와 섞여 있어서, 쥐 x phase 평균에서 뺀 편차끼리 봅니다.",
        "- 보상 / PR 은 자기 PR task 세션만 (P09: 6-10일 replay 의 방울은 스스로 얻은 것이 아님). 보상 = 처음 780 s; PR = "
        "세션 전체 RequirementLast. 동공 = frame table 의 Diameter_px 중앙값, 처음 780 s, replay 세션 포함 (lick 값 아님).",
        "- whole-eye 쥐 없음 (14마리 모두 동공). 0911 cage 2일 (FR, log 만, 이전 분석에 없음) 4세션은 시작 시각에만 들어감.",
        "## 주요 숫자",
        f"- 쥐 x phase 안에서 시작 시각 vs 보상: Spearman {fnum(rr[0])} (p {fp(rr[1])}, n {rr[2]} 세션); vs PR "
        f"{fnum(rl[0])} (p {fp(rl[1])}); vs 동공 {fnum(rp[0])} (p {fp(rp[1])}, n {rp[2]}).",
        "- phase 별 (`E2_within_mouse_phase_rho.csv`): " + "; ".join(
            f"{r['phase']} 보상 {fnum(r['rho_time_rewards'])} (p {fp(r['p_rewards'])}), 동공 {fnum(r['rho_time_pupil'])} "
            f"(p {fp(r['p_pupil'])})" for r in res["E2"]["per_phase"]) + ".",
        f"- 수컷 cage 는 암컷 cage 보다 하루 평균 중앙값 {fnum(res['E2']['diff_M_minus_F_h_median'])} h 늦게 시작 (범위 "
        f"{fnum(res['E2']['diff_M_minus_F_h_range'][0])} ~ {fnum(res['E2']['diff_M_minus_F_h_range'][1])} h); 하루 안의 "
        f"첫 세션 - 마지막 세션 범위 중앙값 {fnum(res['E2']['day_span_h_median'])} h.",
        f"- 날마다 cage 순서 (먼저 → 나중, 많은 순): {oc}. 맨 먼저 시작한 cage: " + "; ".join(
            f"{k} {v}일" for k, v in res["E2"]["first_cage_counts"].items()) + ".",
        "- 성별 (= cage 2개 = 시간대) 별 PR 중앙값 (F / M, 쥐 = 단위): " + "; ".join(
            f"{r['phase']} {fnum(r['PR_median_F'], 1)} / {fnum(r['PR_median_M'], 1)} (p {fp(r['p_MW_exact'])}; cage 별 "
            f"{r['PR_by_cage']})" for r in res["E2"]["sex_PR_by_phase"]) + ".",
        "- 짝 (yoke family) 안에서 Passive 그룹 쥐 - Active 짝 시작 시각 (분, phase 별 중앙값; 늦게 시작한 비율): " + "; ".join(
            f"{r['phase']} {fnum(r['median'], 1)} ({res['E2']['pair_passive_after_active'].get(r['phase'], '')})"
            for r in res["E2"]["pair_passive_minus_active_min"]) + ".",
        "- 표: `E2_time_of_day.csv`, `E2_within_mouse_phase_rho.csv`, `E2_cage_start_by_day.csv`, "
        "`E2_cage_sex_timeblock_by_phase.csv`, `E2_pair_start_difference.csv`.",
        "## 주의",
        "- 쥐 안의 시각 변화는 날마다 몇십 분 수준이라 설계상 약합니다. 공변량으로만 씁니다.",
        "- 새 코호트는 9670f 가 매일 먼저 (cage 2개); 이 코호트는 cage 4개의 순서가 날마다 바뀝니다 (위 순서 표)."]
    readme(d, "E2 - 하루 중 시각, 이전 코호트 (idea I02)", lines)
    return X


# ------------------------------------------------------------------------------------------------ E3
def e3(M, L, man, out: Path, res: dict):
    d = out / "E3_lick_clusters"
    d.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in M[M.task != "PASSIVE"].itertuples():                        # P09: no replay contacts
        lk = L[(L.session == s.session) & (L.mouse == s.mouse)]
        t = np.sort(lk[(lk.t_s >= 0) & (lk.t_s <= WIN_S)].t_s.to_numpy(float))
        cl, bo = runs(t, CLUSTER_ILI_S), runs(t, BOUT_GAP_S)
        rows.append(dict(day=int(s.day), phase=phase_of(s.day), part=part_of(s.day), reward_type=reward_of(s.day),
                         mouse=s.mouse, group=man.loc[s.mouse, "group"], task=s.task, session=s.session,
                         n_licks=len(t), rewards=s.rewards,
                         n_clusters=len(cl), mean_cluster=float(cl.mean()) if len(cl) else np.nan,
                         median_cluster=float(np.median(cl)) if len(cl) else np.nan,
                         n_clusters_ge3=int((cl >= 3).sum()),
                         mean_cluster_ge3=float(cl[cl >= 3].mean()) if (cl >= 3).any() else np.nan,
                         n_bouts_1s=len(bo), mean_bout_1s=float(bo.mean()) if len(bo) else np.nan,
                         master_bout_count=s.bout_count, master_mean_licks_per_bout=s.mean_licks_per_bout))
    E = pd.DataFrame(rows)
    E.to_csv(d / "E3_lick_clusters.csv", index=False)
    pr = E[E.task == "PR"]
    rn = spearman(pr.n_clusters, pr.rewards)
    rs = spearman(pr.mean_cluster, pr.rewards)
    per_phase = []
    for ph in PHASES:
        z = pr[pr.phase == ph]
        a, b = spearman(z.n_clusters, z.rewards), spearman(z.mean_cluster, z.rewards)
        # within mouse (deviation from the mouse's phase mean)
        zz = z.assign(nc=z.n_clusters - z.groupby("mouse").n_clusters.transform("mean"),
                      sz=z.mean_cluster - z.groupby("mouse").mean_cluster.transform("mean"),
                      rw=z.rewards - z.groupby("mouse").rewards.transform("mean"))
        a2, b2 = spearman(zz.nc, zz.rw), spearman(zz.sz, zz.rw)
        per_phase.append(dict(phase=ph, n_sessions=len(z), n_mice=z.mouse.nunique(),
                              rho_rewards_number=a[0], p_number=a[1], rho_rewards_size=b[0], p_size=b[1],
                              rho_within_mouse_number=a2[0], p_within_number=a2[1],
                              rho_within_mouse_size=b2[0], p_within_size=b2[1]))
    PP = pd.DataFrame(per_phase)
    PP.to_csv(d / "E3_rewards_vs_number_size_by_phase.csv", index=False)
    # phase x group (part: Baseline FR / PR split); size = total licks / total clusters of the mouse in the part
    agg = E.groupby(["mouse", "group", "part"]).agg(licks=("n_licks", "sum"), clusters=("n_clusters", "sum"),
                                                     sessions=("session", "size"), rewards=("rewards", "mean"),
                                                     n_clusters_per_session=("n_clusters", "mean")).reset_index()
    agg["size_total"] = agg.licks / agg.clusters
    S = []
    for c, lb in (("n_clusters_per_session", "clusters per session (first 780 s)"),
                  ("size_total", "licks per cluster (total licks / total clusters)"),
                  ("rewards", "rewards per session (earned)")):
        S += by_phase_group(agg.rename(columns={"part": "phase"}), c, phases=PARTS, extra_cols=("rewards",), label=lb)
    SS = pd.DataFrame(S)
    SS.to_csv(d / "E3_summary_part_group.csv", index=False)
    # morphine vs natural-reward own-PR days, per mouse
    mv = []
    for m, g in pr.groupby("mouse"):
        gr = man.loc[m, "group"]
        mor = g[g.reward_type == "morphine"]
        for ref_name, ref in (("all natural-reward PR days (3-5 + 14-16)", g[g.reward_type == "natural"]),
                              ("Baseline PR days 3-5", g[g.day.isin([3, 4, 5])]),
                              ("Withdrawal days 14-16", g[g.day.isin([14, 15, 16])])):
            if not len(mor) or not len(ref):
                continue
            Lm, Nm = mor.n_licks.sum() / len(mor), mor.n_clusters.sum() / len(mor)
            Lr, Nr = ref.n_licks.sum() / len(ref), ref.n_clusters.sum() / len(ref)
            dl, dn = math.log(Lm / Lr), math.log(Nm / Nr)
            mv.append(dict(mouse=m, group=gr, reference=ref_name, morphine_days=",".join(str(x) for x in mor.day),
                           dlog_licks=dl, dlog_clusters=dn, dlog_cluster_size=dl - dn,
                           share_from_number=dn / dl if abs(dl) > 1e-9 else np.nan))
    MV = pd.DataFrame(mv)
    MV.to_csv(d / "E3_morphine_vs_natural_per_mouse.csv", index=False)
    mvs = []
    for (ref, gr), z in MV.groupby(["reference", "group"]):
        pn, n = signrank_exact(z.dlog_clusters)
        ps, _ = signrank_exact(z.dlog_cluster_size)
        mvs.append(dict(reference=ref, group=gr, n=n, median_dlog_licks=z.dlog_licks.median(),
                        median_dlog_clusters=z.dlog_clusters.median(), p_clusters=pn,
                        median_dlog_size=z.dlog_cluster_size.median(), p_size=ps,
                        n_clusters_up=int((z.dlog_clusters > 0).sum()), n_size_up=int((z.dlog_cluster_size > 0).sum())))
    for ref, z in MV.groupby("reference"):
        pn, n = signrank_exact(z.dlog_clusters)
        ps, _ = signrank_exact(z.dlog_cluster_size)
        mvs.append(dict(reference=ref, group="all mice", n=n, median_dlog_licks=z.dlog_licks.median(),
                        median_dlog_clusters=z.dlog_clusters.median(), p_clusters=pn,
                        median_dlog_size=z.dlog_cluster_size.median(), p_size=ps,
                        n_clusters_up=int((z.dlog_clusters > 0).sum()), n_size_up=int((z.dlog_cluster_size > 0).sum())))
    MVS = pd.DataFrame(mvs)
    MVS.to_csv(d / "E3_morphine_vs_natural_summary.csv", index=False)
    # log-change decomposition between phases (exact: dlog licks = dlog clusters + dlog size)
    steps = [("Baseline PR", "Equal Access"), ("Equal Access", "Withdrawal"), ("Withdrawal", "Re-exposure"),
             ("Baseline PR", "Withdrawal"), ("Baseline PR", "Re-exposure"), ("Baseline PR", "Yoked")]
    dec = []
    ag = agg.set_index(["mouse", "part"])
    for a_, b_ in steps:
        for m in sorted(E.mouse.unique()):
            if (m, a_) not in ag.index or (m, b_) not in ag.index:
                continue
            x, y = ag.loc[(m, a_)], ag.loc[(m, b_)]
            la, lb_ = x.licks / x.sessions, y.licks / y.sessions
            na_, nb_ = x.clusters / x.sessions, y.clusters / y.sessions
            dl, dn = math.log(lb_ / la), math.log(nb_ / na_)
            dec.append(dict(step=f"{a_} -> {b_}", mouse=m, group=man.loc[m, "group"], dlog_licks=dl, dlog_clusters=dn,
                            dlog_size=dl - dn))
    DEC = pd.DataFrame(dec)
    DEC.to_csv(d / "E3_phase_decomposition_per_mouse.csv", index=False)
    decs = DEC.groupby(["step", "group"])[["dlog_licks", "dlog_clusters", "dlog_size"]].median().reset_index()
    decs.to_csv(d / "E3_phase_decomposition_summary.csv", index=False)
    res["E3"] = dict(
        n_sessions=len(E), n_pr_sessions=len(pr), rho_clusters_rewards_all_pr=rn[0], p_clusters=rn[1],
        rho_cluster_size_rewards_all_pr=rs[0], p_size=rs[1], per_phase=PP.round(3).to_dict("records"),
        morphine_vs_natural=MVS.round(3).to_dict("records"),
        decomposition=decs.round(3).to_dict("records"),
        median_cluster_size_by_day={int(k): round(float(v), 2) for k, v in E.groupby("day").mean_cluster.median().items()},
        median_n_clusters_by_day={int(k): int(v) for k, v in E.groupby("day").n_clusters.median().items()},
        days1to5_check=dict(
            rho_clusters_rewards_d3_5=spearman(pr[pr.day <= 5].n_clusters, pr[pr.day <= 5].rewards)[0],
            rho_size_rewards_d3_5=spearman(pr[pr.day <= 5].mean_cluster, pr[pr.day <= 5].rewards)[0]))
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    for m, g in E.groupby("mouse"):
        g = g.set_index("day").reindex(range(1, 19))           # NaN on the replay days breaks the line (no licks)
        gc = man.loc[m, "group"]
        ax[0].plot(g.index, g.n_clusters, "-", marker=GMRK[gc], color=GCOL[gc], alpha=0.7, ms=3.5, lw=1)
        ax[1].plot(g.index, g.mean_cluster, "-", marker=GMRK[gc], color=GCOL[gc], alpha=0.7, ms=3.5, lw=1)
    for a in ax[:2]:
        a.axvspan(5.5, 10.5, color="0.93", zorder=0)
        a.set_xticks(range(1, 19))
        a.set_xlabel("day (Passive group days 6-10 = replay: no licks)")
    for gname in ("Active", "Passive"):
        ax[0].plot([], [], marker=GMRK[gname], color=GCOL[gname], label=GLAB[gname])
    ax[0].legend(fontsize=8)
    ax[0].set_title("E3a  number of lick clusters (ILI < 0.5 s) = 'seeking'", fontsize=10)
    ax[1].set_title("E3b  licks per cluster = 'liking' (Dwyer 2012)", fontsize=10)
    ax[0].set_ylabel("clusters in the first 780 s")
    ax[1].set_ylabel("mean licks per cluster")
    z = MV[MV.reference == "all natural-reward PR days (3-5 + 14-16)"]
    for g in ("Active", "Passive"):
        zz = z[z.group == g]
        ax[2].scatter(zz.dlog_clusters, zz.dlog_cluster_size, s=50, marker=GMRK[g], color=GCOL[g], label=GLAB[g])
        for i, r in enumerate(zz.sort_values("dlog_cluster_size").itertuples()):
            ax[2].annotate(lab(r.mouse), (r.dlog_clusters, r.dlog_cluster_size), fontsize=7,
                           xytext=(4, 4) if i % 2 else (4, -10), textcoords="offset points")
    ax[2].axhline(0, color="0.6", lw=0.8)
    ax[2].axvline(0, color="0.6", lw=0.8)
    ax[2].set_xlabel("log change in clusters per session (morphine / natural-reward own-PR days)")
    ax[2].set_ylabel("log change in licks per cluster")
    ax[2].set_title("E3c  what morphine changes: number (x) or size (y)", fontsize=10)
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    save(fig, d / "E3_lick_clusters.png")
    # PORT J: README text for the previous cohort
    mvt = MVS[MVS.reference == "all natural-reward PR days (3-5 + 14-16)"]
    lines = [
        "## 무엇",
        "- lick cluster (ILI < 0.5 s; Dwyer 2012) 의 '개수' (시작 = 찾기 / 동기) 와 '크기' (cluster 당 lick = 좋아함) 를 "
        "날마다 나눕니다 (아이디어 L04). 1 s bout 도 같이. 새 코호트와 같은 방법.",
        "## 자료와 규칙 (이전 코호트)",
        f"- lick = {LICK_DEF_TEXT[LICK_DEF]}, 처음 780 s (새 코호트 910 s 대신).",
        "- 자기 lick 이 있는 세션만 (FR1, FR3, PR task). 6-10일 Passive 그룹은 replay (PASSIVE task): lick 선이 잠겨 lick 이 "
        "아님 → 뺌 (P09). Passive 그룹의 1-5일, 11-18일은 자기 PR 이고 lick 이 진짜입니다.",
        "- 0911 cage 2일 (FR3) 4세션은 log 에만 있고 이전 분석에 없던 세션 (frozen build 가 'not in previous analysis' 로 표시): "
        "Baseline FR 에 들어감.",
        "- 모르핀 날 = 6-13, 17-18일 (Passive 그룹은 자기 PR 인 11-13, 17-18일만); natural reward 날 = 3-5, 14-16일.",
        "## 주요 숫자",
        f"- 모든 PR 세션 (n {len(pr)}): 보상 vs cluster 개수 rho {fnum(rn[0])} (p {fp(rn[1])}), vs 크기 rho "
        f"{fnum(rs[0])} (p {fp(rs[1])}).",
        "- phase 별 (세션, 쥐 안 편차): " + "; ".join(
            f"{r['phase']}: 개수 {fnum(r['rho_rewards_number'])} / 크기 {fnum(r['rho_rewards_size'])} (쥐 안 "
            f"{fnum(r['rho_within_mouse_number'])} / {fnum(r['rho_within_mouse_size'])})" for r in res["E3"]["per_phase"]) + ".",
        "- 모르핀 vs natural reward (자기 PR 날, 쥐별 log 변화 중앙값): " + "; ".join(
            f"{r.group}: lick {fnum(r.median_dlog_licks)}, 개수 {fnum(r.median_dlog_clusters)} (p {fp(r.p_clusters)}, "
            f"{r.n_clusters_up}/{r.n} 증가), 크기 {fnum(r.median_dlog_size)} (p {fp(r.p_size)}, {r.n_size_up}/{r.n} 증가)"
            for r in mvt.itertuples()) + ".",
        "- phase 사이 분해 (쥐별 세션당 lick 의 log 변화 = 개수 + 크기, 그룹 중앙값): " + "; ".join(
            f"{r.step} {r.group}: {fnum(r.dlog_licks)} = 개수 {fnum(r.dlog_clusters)} + 크기 {fnum(r.dlog_size)}"
            for r in decs.itertuples()) + " (중앙값끼리는 정확히 더해지지 않음; 쥐별 값은 "
        "`E3_phase_decomposition_per_mouse.csv`).",
        "- 모르핀 vs Baseline PR 3-5일만: " + "; ".join(
            f"{r.group}: 개수 {fnum(r.median_dlog_clusters)} ({r.n_clusters_up}/{r.n} 증가, p {fp(r.p_clusters)}), 크기 "
            f"{fnum(r.median_dlog_size)} ({r.n_size_up}/{r.n} 증가, p {fp(r.p_size)})"
            for r in MVS[MVS.reference == "Baseline PR days 3-5"].itertuples()) + ".",
        "- 표: `E3_lick_clusters.csv` (세션), `E3_summary_part_group.csv` (Baseline FR / PR 나눔), "
        "`E3_rewards_vs_number_size_by_phase.csv`, `E3_morphine_vs_natural_per_mouse.csv`, `..._summary.csv`.",
        "## 주의",
        "- 세션을 모은 rho 는 쥐 사이 차이와 날짜 효과가 섞입니다 (쥐 안 편차 열을 같이 봄).",
        "- natural reward 날에는 모르핀 뒤의 Withdrawal 14-16일이 들어 있어서, 기준선 3-5일만 쓴 비교도 같이 둡니다.",
        "- 11일부터 섭취량이 쥐마다 다릅니다 (보상 수를 옆에 둠). 그룹 안 signed-rank: Active n 6 → 가장 작은 p 0.031, "
        "Passive n 8 → 0.008 (7 → 0.016)."]
    readme(d, "E3 - lick cluster: 개수 vs 크기, 이전 코호트 (idea L04)", lines)
    return E


# ------------------------------------------------------------------------------------------------ E4
# PORT J: E4 rewritten for the previous cohort (per-frame hand scores not on this PC: no latencies)
def e4(man, out: Path, res: dict, M=None):
    """PORT J (previous cohort): the per-frame hot-plate HAND scores (ManualScoringResults_<mouse>hot.mat, 68 videos,
    days 5 / 10 / 13 / 16 / 18) are on the other PC (<DRIVE_H>:\\addiction_dec29\\dayN\\hot\\output); on this PC there are only
    their per-class frame counts and bout (onset) counts (auto_scoring_work\\inventory_hp_tst.csv, made from those
    .mat files) and the Step 02 HOT_Pct_* columns. The two local ManualScoringResults_*hot.mat files are AUTO-scorer
    outputs (fields 'probabilities', 'model'), not hand scores. So the core of E4 - first-response LATENCIES - cannot
    be computed. Done instead with the same split: REFLEXIVE = flinching, AFFECTIVE = licking + hindlimb licking +
    rearing (user 11-19), as % of the scored frames and as onset counts (bouts), next to tail immersion (TI) of the
    same day. Class order (scorer behaviorNames, checked in the 2 local files): 0 Non-moving, 1 Licking, 2 Rearing,
    3 Flinching, 4 Hindlimb Licking, 5 Jump. % and onsets = the WHOLE scored video (900-1318 frames at 30 fps, not cut
    to 30 s: the inventory has no per-frame data)."""
    d = out / "E4_hp_latency"
    d.mkdir(parents=True, exist_ok=True)
    inv = pd.read_csv(PJ.HP_INV)
    h = inv[inv.assay == "hot"].copy()
    fix = h.mouse.eq("_") & h.video.str.contains("0911whithe", case=False)
    h.loc[fix, "mouse"] = "0911_white"                         # file name typo '0911whithe' (day 10)
    names = {0: "Non-moving", 1: "Licking", 2: "Rearing", 3: "Flinching", 4: "Hindlimb_Licking", 5: "Jump"}
    rows = []
    for r in h.itertuples():
        n = float(r.score_len)
        row = dict(day=int(r.day), phase=phase_of(r.day), mouse_id=r.mouse, group=man.loc[r.mouse, "group"],
                   video=r.video, fps=float(r.fps), score_len=int(r.score_len), seconds=round(n / float(r.fps), 2),
                   latency_reflexive_flinch_s=np.nan, latency_affective_s=np.nan,
                   latency_note="not available: per-frame hand scores not on this PC")
        for k, nm in names.items():
            row[f"pct_{nm}"] = round(100 * float(getattr(r, f"n_{k}")) / n, 2)
            row[f"onsets_{nm}"] = int(getattr(r, f"bouts_{k}"))
        row["pct_affective"] = round(row["pct_Licking"] + row["pct_Rearing"] + row["pct_Hindlimb_Licking"], 2)
        row["pct_reflexive_flinch"] = row["pct_Flinching"]
        row["n_flinch_onsets"] = row["onsets_Flinching"]
        row["n_affective_onsets_sum"] = row["onsets_Licking"] + row["onsets_Rearing"] + row["onsets_Hindlimb_Licking"]
        rows.append(row)
    H = pd.DataFrame(rows)
    dup = int(H.duplicated(["day", "mouse_id"]).sum())
    # TI and the Step 02 HOT % of the same day (check the inventory against Step 02)
    FS = pd.read_csv(PJ.DATA / "frame_session_summary.csv").rename(columns={"mouse": "mouse_id"})
    H = H.merge(FS[["mouse_id", "day", "TI_table", "HOT_Pct_Non_moving", "HOT_Pct_Licking", "HOT_Pct_Flinching",
                    "HOT_Pct_Rearing", "HOT_Pct_HindlimbLicking", "HOT_TotalFrames"]]
                .rename(columns={"TI_table": "tail_immersion_s"}), on=["mouse_id", "day"], how="left")
    agree = {}
    for a_, b_ in (("pct_Non-moving", "HOT_Pct_Non_moving"), ("pct_Licking", "HOT_Pct_Licking"),
                   ("pct_Flinching", "HOT_Pct_Flinching"), ("pct_Rearing", "HOT_Pct_Rearing"),
                   ("pct_Hindlimb_Licking", "HOT_Pct_HindlimbLicking")):
        ok = H[a_].notna() & H[b_].notna()
        agree[a_] = dict(n=int(ok.sum()), max_abs_diff_pct=float((H.loc[ok, a_] - H.loc[ok, b_]).abs().max()))
    base = H[H.day == 5].set_index("mouse_id")
    for c in ("pct_reflexive_flinch", "pct_affective", "n_flinch_onsets", "n_affective_onsets_sum", "tail_immersion_s"):
        H[f"{c}_minus_day5"] = H[c] - H.mouse_id.map(base[c])
    H.to_csv(d / "E4_hp_partial_days5-10-13-16-18.csv", index=False)
    per_day = []
    for day, z in H.groupby("day"):
        row = dict(day=int(day), phase=phase_of(day), n=len(z))
        for c in ("pct_reflexive_flinch", "pct_affective", "n_flinch_onsets", "n_affective_onsets_sum"):
            rr = spearman(z[c], z.tail_immersion_s)
            row[f"rho_{c}_vs_TI"], row[f"p_{c}_vs_TI"] = rr[0], rr[1]
        rra = spearman(z.pct_reflexive_flinch, z.pct_affective)
        row["rho_flinch_vs_affective_pct"], row["p_flinch_vs_affective_pct"] = rra[0], rra[1]
        row["no_flinch"] = int((z.n_flinch_onsets == 0).sum())
        row["no_affective"] = int((z.n_affective_onsets_sum == 0).sum())
        for c in ("pct_reflexive_flinch", "pct_affective", "n_flinch_onsets", "n_affective_onsets_sum", "tail_immersion_s"):
            a, b = z[z.group == "Active"][c], z[z.group == "Passive"][c]
            p, auc, na, nb = mw_exact(a, b)
            row[f"{c}_median_A"], row[f"{c}_median_P"], row[f"{c}_p_MW"] = a.median(), b.median(), p
            row[f"{c}_nA"], row[f"{c}_nP"] = na, nb
            if day != 5:
                for g, zz in (("A", z[z.group == "Active"]), ("P", z[z.group == "Passive"])):
                    pd_, n_ = signrank_exact(zz[f"{c}_minus_day5"])
                    row[f"{c}_minus_day5_median_{g}"] = zz[f"{c}_minus_day5"].median()
                    row[f"{c}_minus_day5_p_signrank_{g}"] = pd_
        per_day.append(row)
    PD = pd.DataFrame(per_day)
    PD.to_csv(d / "E4_per_day_summary.csv", index=False)
    res["E4"] = dict(n=len(H), duplicates=dup, files_per_day={int(k): int(v) for k, v in H.groupby("day").size().items()},
                     latency="NOT AVAILABLE (per-frame hand scores not on this PC)",
                     inventory_vs_step02=agree,
                     score_len_range=[int(H.score_len.min()), int(H.score_len.max())],
                     long_videos=H[H.score_len > 960][["day", "mouse_id", "score_len"]].to_dict("records"),
                     per_day=PD[["day", "n", "rho_pct_reflexive_flinch_vs_TI", "p_pct_reflexive_flinch_vs_TI",
                                 "rho_pct_affective_vs_TI", "p_pct_affective_vs_TI", "rho_n_flinch_onsets_vs_TI",
                                 "rho_flinch_vs_affective_pct", "no_flinch", "no_affective",
                                 "pct_reflexive_flinch_median_A", "pct_reflexive_flinch_median_P",
                                 "pct_affective_median_A", "pct_affective_median_P", "pct_affective_p_MW",
                                 "tail_immersion_s_median_A", "tail_immersion_s_median_P", "tail_immersion_s_p_MW"]]
                     .round(3).to_dict("records"))
    fig, axs = plt.subplots(2, 5, figsize=(19, 7.6))
    for j, (day, z) in enumerate(H.groupby("day")):
        for ax, col, ttl in ((axs[0, j], "pct_reflexive_flinch", "REFLEXIVE: % frames flinching"),
                             (axs[1, j], "pct_affective", "AFFECTIVE: % licking / hindlimb lick / rear")):
            for r in z.itertuples():
                ax.scatter(r.tail_immersion_s, getattr(r, col), color=GCOL[r.group], marker=GMRK[r.group], s=40)
            rho = spearman(z[col], z.tail_immersion_s)
            ax.set_title(f"day {day} {ttl}\nrho vs TI {fnum(rho[0])} (p {fp(rho[1])}, n {rho[2]})", fontsize=8.5)
            ax.set_xlabel("tail immersion (s)", fontsize=8)
            if j == 0:
                ax.set_ylabel("% of the scored video (hand score)", fontsize=8)
    for g in ("Active", "Passive"):
        axs[0, 0].scatter([], [], color=GCOL[g], marker=GMRK[g], label=GLAB[g])
    axs[0, 0].legend(fontsize=7, loc="upper left")
    fig.suptitle("E4 (previous cohort, PARTIAL): no latencies (per-frame hand scores not on this PC) - % of frames per "
                 "class from the hand-score inventory vs tail immersion", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, d / "E4_hp_partial_vs_ti_by_day.png")
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.4))
    for ax, col, ttl in ((axs[0], "pct_reflexive_flinch", "% flinching (reflexive)"),
                         (axs[1], "pct_affective", "% affective"), (axs[2], "tail_immersion_s", "tail immersion (s)")):
        for m, g in H.groupby("mouse_id"):
            g = g.sort_values("day")
            gr = man.loc[m, "group"]
            ax.plot(g.day, g[col], "-", marker=GMRK[gr], color=GCOL[gr], alpha=0.75, lw=1, ms=5)
        ax.set_xticks([5, 10, 13, 16, 18])
        ax.set_xlabel("day (5 Baseline, 10 Yoked, 13 EA, 16 WD, 18 RE)")
        ax.set_title(f"E4 partial  {ttl}", fontsize=10)
    for g in ("Active", "Passive"):
        axs[0].plot([], [], marker=GMRK[g], color=GCOL[g], label=GLAB[g])
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    save(fig, d / "E4_partial_over_days.png")
    ag = "; ".join(f"{k} 최대 차 {v['max_abs_diff_pct']:.2f} %p (n {v['n']})" for k, v in agree.items())
    lines = [
        "## 무엇 (부분 실행)",
        "- 새 코호트 E4 = hot plate 첫 반응 **지연** 을 REFLEXIVE (첫 flinch) 와 AFFECTIVE (첫 licking / hindlimb licking / "
        "rearing) 로 나누고 같은 날 TI 와 비교 (아이디어 L05).",
        "- **이 PC 에는 이전 코호트의 프레임별 손 점수 (.mat, 68개) 가 없어서 지연은 계산할 수 없습니다** (다른 PC 의 "
        "`<DRIVE_H>:\\addiction_dec29\\dayN\\hot\\output\\ManualScoringResults_<mouse>hot.mat`). 여기 있는 두 .mat 은 자동 점수 결과입니다.",
        "- 대신 같은 나눔으로: 손 점수 inventory (`auto_scoring_work\\inventory_hp_tst.csv`, 그 .mat 들에서 만든 class 별 프레임 수와 "
        "bout (onset) 수) 의 flinch % / affective % / onset 수를 같은 날 TI 와 비교.",
        "## 자료와 규칙",
        "- 5 / 10 / 13 / 16 / 18일, " + ", ".join(f"{k}일 {v}개" for k, v in res["E4"]["files_per_day"].items()) +
        " (6099 white 는 13일까지). 10일 '0911whithehot' 은 0911 white (파일 이름 오타).",
        f"- % 와 onset 은 손 점수 전체 (영상 {res['E4']['score_len_range'][0]}-{res['E4']['score_len_range'][1]} 프레임, "
        "30 fps): 새 코호트처럼 처음 30 s 로 자를 수 없음 (프레임별 자료 없음). 30 s 보다 긴 영상: " + "; ".join(
            f"{r['day']}일 {lab(r['mouse_id'])} {r['score_len']} 프레임" for r in res["E4"]["long_videos"]) + ".",
        f"- inventory 와 Step 02 HOT_Pct_* 의 일치: {ag}.",
        "- affective onset 수 = licking + rearing + hindlimb licking bout 수의 합 (서로 붙은 bout 는 하나로 세지 않음 → 위쪽 값).",
        "## 주요 숫자 (날마다 Spearman, 쥐 = 단위)",
    ] + [f"- {r['day']}일 (n {r['n']}): flinch % vs TI {fnum(r['rho_pct_reflexive_flinch_vs_TI'])} "
         f"(p {fp(r['p_pct_reflexive_flinch_vs_TI'])}), affective % vs TI {fnum(r['rho_pct_affective_vs_TI'])} "
         f"(p {fp(r['p_pct_affective_vs_TI'])}), flinch % vs affective % {fnum(r['rho_flinch_vs_affective_pct'])}; "
         f"flinch 없음 {r['no_flinch']}, affective 없음 {r['no_affective']}; 중앙값 A / P: flinch "
         f"{fnum(r['pct_reflexive_flinch_median_A'])} / {fnum(r['pct_reflexive_flinch_median_P'])} %, affective "
         f"{fnum(r['pct_affective_median_A'])} / {fnum(r['pct_affective_median_P'])} % (p {fp(r['pct_affective_p_MW'])}), "
         f"TI {fnum(r['tail_immersion_s_median_A'])} / {fnum(r['tail_immersion_s_median_P'])} s "
         f"(p {fp(r['tail_immersion_s_p_MW'])})" for r in res["E4"]["per_day"]] + [
        "- 5일 대비 변화와 그룹 비교: `E4_per_day_summary.csv` (6 대 8 정확 Mann-Whitney 가장 작은 p 0.0007; 6 대 7 0.0012; "
        "그룹 안 signed-rank n 6 → 0.031, n 7 → 0.016).",
        "## 주의",
        "- 지연이 없으므로 새 코호트 E4 의 핵심 (지연 vs TI 의 부호) 과는 직접 비교할 수 없습니다. 비교표에는 같은 % 측정만 둡니다.",
        "- 손 점수는 한 사람이 1x 로 매김 (이전 파이프라인 그대로)."]
    readme(d, "E4 - hot plate: reflexive vs affective, TI 와 비교, 이전 코호트 (부분: 지연 없음) (idea L05)", lines)
    return H


# ------------------------------------------------------------------------------------------------ E6
def hmm_poisson(c, K=2, n_iter=300, tol=1e-6, stay=0.95):
    """K-state Poisson HMM (Baum-Welch, scaled). States sorted by rate (0 = lowest). For K = 2 the start values are
    the 11-19 hmm2_poisson ones (lam = [max(0.1 mean, 1e-3), max(mean of the non-zero bins, 0.5)], stay 0.95)."""
    from scipy.special import gammaln
    c = np.asarray(c, float)
    T = len(c)
    pos = c[c > 0]
    lo, hi = max(0.1 * c.mean(), 1e-3), max(pos.mean() if len(pos) else 1.0, 0.5)
    lam = np.array([lo, hi]) if K == 2 else np.exp(np.linspace(np.log(lo), np.log(hi), K))
    Atr = np.full((K, K), (1 - stay) / (K - 1))
    np.fill_diagonal(Atr, stay)
    pi = np.full(K, 1.0 / K)
    lg = gammaln(c + 1)
    ll_old, it, ll = -np.inf, 0, -np.inf
    g = np.full((T, K), 1.0 / K)
    for it in range(n_iter):
        logB = c[:, None] * np.log(lam[None, :]) - lam[None, :] - lg[:, None]
        sh = logB.max(1)
        B = np.exp(logB - sh[:, None])
        al = np.zeros((T, K))
        s = np.zeros(T)
        a = pi * B[0]
        s[0] = a.sum()
        al[0] = a / s[0]
        for t in range(1, T):
            a = (al[t - 1] @ Atr) * B[t]
            s[t] = a.sum()
            al[t] = a / s[t]
        ll = float(np.log(s).sum() + sh.sum())
        be = np.ones((T, K))
        for t in range(T - 2, -1, -1):
            be[t] = (Atr @ (B[t + 1] * be[t + 1])) / s[t + 1]
        g = al * be
        g /= g.sum(1, keepdims=True)
        xi = (al[:-1, :, None] * Atr[None] * (B[1:] * be[1:])[:, None, :]) / s[1:, None, None]
        Atr = xi.sum(0)
        Atr /= Atr.sum(1, keepdims=True)
        pi = g[0]
        lam = np.maximum((g * c[:, None]).sum(0) / g.sum(0), 1e-4)
        if ll - ll_old < tol:
            break
        ll_old = ll
    o = np.argsort(lam)
    npar = K + K * (K - 1) + (K - 1)
    return dict(lam=lam[o], A=Atr[np.ix_(o, o)], gamma=g[:, o], ll=ll, iters=it + 1,
                bic=float(-2 * ll + npar * np.log(T)))


def kappa(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    po = float(np.mean(a == b))
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return po, (po - pe) / (1 - pe) if pe < 1 else np.nan


def e6(M, L, man, out: Path, res: dict):
    d = out / "E6_engagement_hmm"
    d.mkdir(parents=True, exist_ok=True)
    models = (("1s_2st", 1, 2), ("10s_2st", 10, 2), ("10s_3st", 10, 3))
    rows, keep = [], {}
    nsec = int(WIN_S)
    for s in M[M.task == "PR"].itertuples():
        lk = L[(L.session == s.session) & (L.mouse == s.mouse)]
        t = lk[(lk.t_s >= 0) & (lk.t_s < WIN_S)].t_s.to_numpy(float)
        ts = np.sort(t)
        gaps = np.diff(np.r_[0.0, ts, WIN_S])
        # per-second mask of 'not inside a pause of >= 30 s' (the fixed rule of plan N04)
        edges = np.r_[0.0, ts, WIN_S]
        paused = np.zeros(nsec, bool)
        sec = np.arange(nsec) + 0.5
        for j in np.flatnonzero(gaps >= CRIT_PAUSE_S):
            paused |= (sec > edges[j]) & (sec < edges[j + 1])
        row = dict(day=int(s.day), phase=phase_of(s.day), reward_type=reward_of(s.day), mouse=s.mouse,
                   group=man.loc[s.mouse, "group"], session=s.session, rewards=s.rewards, licks=len(t),
                   pause30_frac=float(gaps[gaps >= CRIT_PAUSE_S].sum() / WIN_S),
                   not_paused30_min=float((~paused).sum() / 60))
        for name, bw, K in models:
            nb = int(WIN_S // bw)
            cnt = np.bincount(np.floor(t / bw).astype(int), minlength=nb)[:nb]
            h = hmm_poisson(cnt, K=K)
            st = h["gamma"].argmax(1)
            eng = st >= 1                                      # engaged = any state above the lowest-rate one
            eng_b = runs(np.flatnonzero(eng).astype(float), 1.5)
            eng_sec = np.repeat(eng, bw)[:nsec]
            if len(eng_sec) < nsec:
                eng_sec = np.r_[eng_sec, np.zeros(nsec - len(eng_sec), bool)]
            agree, kap = kappa(eng_sec, ~paused)
            row.update({f"{name}_engaged_frac": float(eng.mean()), f"{name}_engaged_min": float(eng.sum() * bw / 60),
                        f"{name}_n_engaged_bouts": len(eng_b),
                        f"{name}_mean_engaged_bout_s": float(eng_b.mean() * bw) if len(eng_b) else 0.0,
                        f"{name}_rate_low_per_s": float(h["lam"][0] / bw), f"{name}_rate_top_per_s": float(h["lam"][-1] / bw),
                        f"{name}_dwell_low_s": float(bw / max(1 - h["A"][0, 0], 1e-9)),
                        f"{name}_dwell_top_s": float(bw / max(1 - h["A"][-1, -1], 1e-9)),
                        f"{name}_agree_with_pause30": agree, f"{name}_kappa_with_pause30": kap,
                        f"{name}_ll": h["ll"], f"{name}_bic": h["bic"], f"{name}_iters": h["iters"]})
            if K == 3:
                row.update({f"{name}_top_frac": float((st == 2).mean()), f"{name}_rate_mid_per_s": float(h["lam"][1] / bw),
                            f"{name}_dwell_mid_s": float(bw / max(1 - h["A"][1, 1], 1e-9))})
            keep[(int(s.day), s.mouse, name)] = (cnt, h["gamma"])
        rows.append(row)
    E = pd.DataFrame(rows)
    E["dBIC_3st_minus_2st_10s"] = E["10s_3st_bic"] - E["10s_2st_bic"]
    E.to_csv(d / "E6_engagement_hmm.csv", index=False)
    cmp_rows = []
    for ph in ["all PR days"] + PHASES:
        z = E if ph == "all PR days" else E[E.phase == ph]
        r = dict(phase=ph, n=len(z), rho_not_paused30_rewards=spearman(1 - z.pause30_frac, z.rewards)[0])
        for name, _, _ in models:
            r[f"rho_{name}_engaged_min_rewards"] = spearman(z[f"{name}_engaged_min"], z.rewards)[0]
            r[f"median_{name}_kappa"] = float(z[f"{name}_kappa_with_pause30"].median())
        r["median_dBIC_3st_minus_2st_10s"] = float(z.dBIC_3st_minus_2st_10s.median())
        r["n_3st_better_bic"] = int((z.dBIC_3st_minus_2st_10s < 0).sum())
        cmp_rows.append(r)
    CMP = pd.DataFrame(cmp_rows)
    CMP.to_csv(d / "E6_rules_vs_rewards_by_phase.csv", index=False)
    S = []
    for c in ("pause30_frac", "1s_2st_engaged_frac", "1s_2st_dwell_top_s", "10s_2st_engaged_frac", "10s_2st_dwell_top_s",
              "10s_2st_dwell_low_s", "10s_3st_engaged_frac", "10s_3st_top_frac", "10s_3st_dwell_top_s"):
        S += by_phase_group(E, c, extra_cols=("rewards",))
    SS = pd.DataFrame(S)
    SS.to_csv(d / "E6_summary_phase_group.csv", index=False)
    res["E6"] = dict(n=len(E), comparison=CMP.round(3).to_dict("records"),
                     median_dwell_s={name: [float(E[f"{name}_dwell_top_s"].median()), float(E[f"{name}_dwell_low_s"].median())]
                                     for name, _, _ in models},
                     median_engaged_frac={name: float(E[f"{name}_engaged_frac"].median()) for name, _, _ in models},
                     days3to5_check=dict(
                         rho_engaged_min_rewards_1s=spearman(E[E.day <= 5]["1s_2st_engaged_min"], E[E.day <= 5].rewards)[0],
                         rho_not_paused30_rewards=spearman(1 - E[E.day <= 5].pause30_frac, E[E.day <= 5].rewards)[0],
                         median_dwell_engaged_1s=float(E[E.day <= 5]["1s_2st_dwell_top_s"].median())),
                     phase_group=SS[SS.measure.isin(["pause30_frac", "10s_2st_engaged_frac", "10s_3st_engaged_frac"])][
                         ["measure", "phase", "median_A", "median_P", "p_MW_exact", "rewards_median_A",
                          "rewards_median_P"]].round(3).to_dict("records"))
    ex = E.sort_values("rewards").iloc[len(E) // 2]
    fig = plt.figure(figsize=(15, 9.5))
    ax0 = fig.add_axes([0.06, 0.78, 0.9, 0.17])
    axp = fig.add_axes([0.06, 0.56, 0.9, 0.17], sharex=ax0)     # own panel: no second y-scale on one plot
    cnt1, g1 = keep[(int(ex.day), ex.mouse, "1s_2st")]
    cnt10, g10 = keep[(int(ex.day), ex.mouse, "10s_2st")]
    _, g3 = keep[(int(ex.day), ex.mouse, "10s_3st")]
    ax0.bar(np.arange(len(cnt1)) / 60, cnt1, width=1 / 60, color="0.45")
    ax0.set_ylabel("licks per s")
    plt.setp(ax0.get_xticklabels(), visible=False)
    axp.plot(np.arange(len(g1)) / 60, g1[:, 1], color="#d35400", lw=0.8, label="P(engaged), 1-s 2 states")
    axp.step(np.arange(len(g10)) * 10 / 60, g10[:, 1], where="post", color="#16a085", lw=1.6,
             label="P(engaged), 10-s 2 states")
    axp.step(np.arange(len(g3)) * 10 / 60, g3[:, 1:].sum(1), where="post", color="#8e44ad", lw=1.2, ls="--",
             label="P(mid or top), 10-s 3 states")
    axp.set_ylim(-0.05, 1.05)
    axp.set_ylabel("state probability")
    axp.set_xlabel("min")
    axp.legend(fontsize=7, loc="upper right", ncol=3)
    ax0.set_title(f"E6a  example: {lab(ex.mouse)} day {int(ex.day)} ({ex.phase})", fontsize=10)
    ax1 = fig.add_axes([0.06, 0.07, 0.4, 0.38])
    ax2 = fig.add_axes([0.56, 0.07, 0.4, 0.38])
    xph = np.arange(len(PHASES))
    for j, (key, lb, colr) in enumerate((("rho_not_paused30_rewards", "30-s pause rule (time not paused)", "0.2"),
                                         ("rho_1s_2st_engaged_min_rewards", "HMM 1-s 2 states", "#d35400"),
                                         ("rho_10s_2st_engaged_min_rewards", "HMM 10-s 2 states", "#16a085"),
                                         ("rho_10s_3st_engaged_min_rewards", "HMM 10-s 3 states", "#8e44ad"))):
        v = CMP.set_index("phase").reindex(PHASES)[key]
        ax1.plot(xph + (j - 1.5) * 0.08, v, "o-", color=colr, label=lb, lw=1.5, ms=6)
    ax1.set_xticks(xph)
    ax1.set_xticklabels([PHASE_SHORT[p] for p in PHASES])
    ax1.axhline(0, color="0.6", lw=0.6)
    ax1.set_ylabel("Spearman with rewards (sessions)")
    ax1.set_title("E6b  which engagement measure follows the rewards", fontsize=10)
    ax1.legend(fontsize=7)
    for g in ("Active", "Passive"):
        z = E[E.group == g].groupby("day")["10s_2st_engaged_frac"].median().reindex(range(3, 19))   # gap = replay
        ax2.plot(z.index, 100 * z.values, "-", marker=GMRK[g], color=GCOL[g], label=GLAB[g], lw=2, ms=6)
    ax2.axvspan(5.5, 10.5, color="0.93", zorder=0)
    ax2.set_xticks(range(3, 19))
    ax2.set_xlabel("day (Yoked 6-10: Active only)")
    ax2.set_ylabel("% of the session engaged (10-s 2 states), median")
    ax2.set_title("E6c  engaged time by day and group", fontsize=10)
    ax2.legend(fontsize=8)
    save(fig, d / "E6_engagement_hmm.png")
    lines = [
        "## 무엇",
        "- 고정 30 s 쉼 기준 (계획 N04) 과 Poisson hidden Markov model (HMM) 의 참여 / 비참여 상태를 비교 (아이디어 L06).",
        "- 11-19 의 1 s, 2 상태 모델은 lick 묶음 (몇 초) 만 잡았으므로, 10 s bin 2 상태와 10 s bin 3 상태를 더함.",
        "## 자료와 규칙",
        "- PR task 세션 (3-18일), 처음 780 s (이전 코호트: 손으로 13-17분에 멈춤). lick = Python log lick (LD-PY). 6-10일 Passive 그룹 replay 는 lick 선이 잠겨 lick 이 없어서 뺌 (P09).",  # PORT J
        "- 참여 = 가장 낮은 rate 상태가 아닌 상태 (3 상태에서는 중간 + 위). dwell = bin / (1 - 머무를 확률).",
        "- 30 s 기준과의 일치: 초마다 '30 s 이상 쉼 안이 아님' 과 HMM 참여의 일치율과 Cohen kappa.",
        "- BIC: 3 상태 - 2 상태 (10 s bin); 음수면 3 상태가 나음.",
        "## 주요 숫자 (보상과의 Spearman, 세션)",
    ] + [f"- {r['phase']} (n {r['n']}): 30 s 기준 {fnum(r['rho_not_paused30_rewards'])}, 1 s 2 상태 "
         f"{fnum(r['rho_1s_2st_engaged_min_rewards'])}, 10 s 2 상태 {fnum(r['rho_10s_2st_engaged_min_rewards'])}, "
         f"10 s 3 상태 {fnum(r['rho_10s_3st_engaged_min_rewards'])}; kappa 중앙값 (10 s 2 상태) "
         f"{fnum(r['median_10s_2st_kappa'])}; dBIC 중앙값 {fnum(r['median_dBIC_3st_minus_2st_10s'], 1)} "
         f"({r['n_3st_better_bic']}/{r['n']} 세션 3 상태가 나음)" for r in res["E6"]["comparison"]] + [
        "- dwell 중앙값 (s, 참여 / 비참여): " + "; ".join(f"{k} {fnum(v[0], 1)} / {fnum(v[1], 1)}"
                                                    for k, v in res["E6"]["median_dwell_s"].items()) + ".",
        "- phase x group (쥐별 평균 → 그룹 중앙값, 정확 Mann-Whitney, 보상 수 옆에): `E6_summary_phase_group.csv`.",
        "## 주의",
        "- HMM 은 세션마다 따로 맞춥니다 (상태의 뜻이 세션마다 조금 다름). 10 s bin 은 78 개뿐입니다 (780 s).",  # PORT J
        "- 참고: Ashwood et al. 2022 (GLM-HMM)."]
    readme(d, "E6 - 참여 / 비참여 상태: 30 s 쉼 기준 vs HMM, 이전 코호트 (idea L06)", lines)  # PORT J
    return E


# ------------------------------------------------------------------------------------------------ E5
def icc(Y):
    from scipy.stats import f as Fd
    n, k = Y.shape
    gm = Y.mean()
    ssr = k * ((Y.mean(1) - gm) ** 2).sum()
    ssc = n * ((Y.mean(0) - gm) ** 2).sum()
    sse = ((Y - gm) ** 2).sum() - ssr - ssc
    msr, msc, mse = ssr / (n - 1), ssc / (k - 1), sse / ((n - 1) * (k - 1))
    i31 = (msr - mse) / (msr + (k - 1) * mse)
    i21 = (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n)
    Fv = msr / mse if mse > 0 else np.inf
    d1, d2 = n - 1, (n - 1) * (k - 1)
    FL, FU = Fv / Fd.ppf(0.975, d1, d2), Fv * Fd.ppf(0.975, d2, d1)
    return float(i31), float((FL - 1) / (FL + k - 1)), float((FU - 1) / (FU + k - 1)), float(i21)


def _old_e5_pairs(now: dict):
    """(measure, ICC now, ICC of the 11-19 run) for the measures both runs have (Baseline days 3-5, version 'all')"""
    f = A / "exploratory" / "20261119" / "results.json"
    if not f.exists():
        return []
    old = json.loads(f.read_text(encoding="utf-8")).get("results", {}).get("E5", {})
    name = {"1s_2st_engaged_min": "engaged_min", "1s_2st_rate_top_per_s": "rate_engaged_hz"}
    out = []
    for m, v in now.items():
        o = old.get(f"{name.get(m, m)} [all]", {}).get("icc31")
        if o is not None and v is not None:
            out.append((m, float(v), float(o)))
    return out


def e5(M, E3, E6, out: Path, res: dict):
    d = out / "E5_reliability"
    d.mkdir(parents=True, exist_ok=True)
    X = M[["day", "mouse", "task", "rewards", "licks", "licks_per_min", "mean_licks_per_bout", "lick_rate_in_bout_hz",
           "within_bout_ili_ms", "time_to_reward_median_s", "pupil_median_px", "pupil_reward_response_pct",
           "pupil_grade"]].copy()
    lick_meas = ["rewards", "licks", "licks_per_min", "mean_licks_per_bout", "lick_rate_in_bout_hz", "within_bout_ili_ms",
                 "time_to_reward_median_s"]
    X.loc[X.task == "PASSIVE", lick_meas] = np.nan                       # P09 (and replay drops are not earned)
    X = X.merge(E3[["day", "mouse", "n_clusters", "mean_cluster"]], on=["day", "mouse"], how="left")
    if E6 is not None:
        X = X.merge(E6[["day", "mouse", "1s_2st_engaged_min", "1s_2st_rate_top_per_s", "10s_2st_engaged_min"]],
                    on=["day", "mouse"], how="left")
    man = manifest()
    X["group"] = [man.loc[m, "group"] for m in X.mouse]
    # PORT J: no pupil-check verdicts for the previous cohort -> 'noisy' = >= 10 % out frames (the new cohort's held /
    # jump / odd-size rules, pupil_check_examples) in the first 780 s (j_prep.py)
    noisy = {(int(r.day), r.mouse) for r in M[M.pupil_out_pct_780 >= 10].itertuples()}
    meas = lick_meas[:3] + ["n_clusters", "mean_cluster"] + lick_meas[3:] + \
        ["1s_2st_engaged_min", "1s_2st_rate_top_per_s", "10s_2st_engaged_min", "pupil_median_px",
         "pupil_reward_response_pct"]
    rows = []
    for ph, days in PR_PHASE_DAYS.items():
        for c in meas:
            if c not in X:
                continue
            versions = (("all", None), ("group-centred", "gc"))
            if c.startswith("pupil"):
                versions += (("pupil: ok sessions only", "ok"),)
            for vname, vkey in versions:
                Z = X[X.day.isin(days)]
                Z = Z[~Z.mouse.isin(WHOLE_EYE)] if c.startswith("pupil") else Z
                if vkey == "ok":
                    Z = Z[[(int(a), b) not in noisy for a, b in zip(Z.day, Z.mouse)]]
                if vkey == "gc":      # remove the day x group mean: reliability inside the groups, not the group split
                    Z = Z.assign(**{c: Z[c] - Z.groupby(["day", "group"])[c].transform("mean")})
                W = Z.pivot_table(index="mouse", columns="day", values=c).reindex(columns=list(days)).dropna()
                row = dict(phase=ph, days="-".join(str(x) for x in days), measure=c, version=vname, n_mice=len(W),
                           k_days=len(days), mice=";".join(lab(m) for m in W.index))
                if len(W) >= 3 and W.shape[1] >= 2 and np.nanstd(W.to_numpy(float)) > 0:
                    i31, lo, hi, i21 = icc(W.to_numpy(float))
                    rho = [spearman(W[a], W[b])[0] for a, b in zip(days[:-1], days[1:])] if len(W) >= 4 else []
                    row.update(icc31=i31, icc31_lo=lo, icc31_hi=hi, icc21=i21,
                               icc31_mean_of_3_days=(3 * i31 / (1 + 2 * i31)) if i31 > -0.5 else np.nan,
                               icc31_mean_of_k_days=(len(days) * i31 / (1 + (len(days) - 1) * i31))
                               if i31 > -1 / (len(days) - 1) else np.nan,
                               rho_consecutive_days_mean=float(np.nanmean(rho)) if len(rho) else np.nan)
                rows.append(row)
    I = pd.DataFrame(rows)
    I.to_csv(d / "E5_reliability_by_phase.csv", index=False)
    piv = I[I.version == "all"].pivot_table(index="measure", columns="phase", values="icc31").reindex(columns=PHASES)
    piv.to_csv(d / "E5_icc31_measure_by_phase.csv")
    pivg = I[I.version == "group-centred"].pivot_table(index="measure", columns="phase", values="icc31").reindex(
        columns=PHASES)
    pivg.to_csv(d / "E5_icc31_group_centred_measure_by_phase.csv")
    res["E5"] = dict(icc31_by_phase={m: {p: (None if pd.isna(v) else round(float(v), 2)) for p, v in r.items()}
                                     for m, r in piv.iterrows()},
                     icc31_group_centred_by_phase={m: {p: (None if pd.isna(v) else round(float(v), 2))
                                                       for p, v in r.items()} for m, r in pivg.iterrows()},
                     n_mice_by_phase={f"{r.measure} | {r.phase}": int(r.n_mice) for r in I[I.version == "all"].itertuples()},
                     baseline_check={r.measure: (None if pd.isna(r.icc31) else round(float(r.icc31), 2))
                                     for r in I[(I.phase == "Baseline") & (I.version == "all")].itertuples()})
    J = I[I.version == "all"].dropna(subset=["icc31"])
    fig, axs = plt.subplots(1, len(PHASES), figsize=(20, 0.36 * len(meas) + 2.4), sharey=True)
    for ax, ph in zip(axs, PHASES):
        z = J[J.phase == ph].set_index("measure").reindex(meas)
        y = np.arange(len(meas))
        ok = z.icc31.notna().to_numpy()
        ax.errorbar(z.icc31[ok], y[ok], xerr=[(z.icc31 - z.icc31_lo)[ok], (z.icc31_hi - z.icc31)[ok]], fmt="o",
                    color="k", ecolor="0.6", capsize=2, ms=4)
        ax.axvline(0, color="0.6", lw=0.8)
        ax.axvline(0.5, color="#f39c12", lw=0.8, ls=":")
        ax.axvline(0.75, color="#27ae60", lw=0.8, ls=":")
        ax.set_xlim(-1, 1)
        ax.set_title(f"{ph} (days {PR_PHASE_DAYS[ph][0]}-{PR_PHASE_DAYS[ph][-1]})", fontsize=9)
        ax.set_xlabel("ICC(3,1), 95 % CI", fontsize=8)
        for yy, (nm, nn) in enumerate(zip(meas, z.n_mice.fillna(0).astype(int))):
            ax.text(0.01, yy - 0.28, f"n {nn}", fontsize=6.5, ha="left", va="center", color="0.4",
                    transform=ax.get_yaxis_transform())
    axs[0].set_yticks(np.arange(len(meas)))
    axs[0].set_yticklabels(meas, fontsize=8)
    axs[0].invert_yaxis()
    fig.suptitle("E5  day-to-day reliability per phase (dotted: 0.5 moderate, 0.75 good); Yoked lick measures = Active "
                 "only (n 4)", fontsize=10)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    save(fig, d / "E5_reliability_by_phase.png")
    top = []
    for m in ("rewards", "licks", "n_clusters", "mean_cluster", "lick_rate_in_bout_hz", "within_bout_ili_ms",
              "pupil_median_px", "pupil_reward_response_pct"):
        if m in piv.index:
            top.append(f"- `{m}`: " + ", ".join(f"{PHASE_SHORT[p]} {fnum(piv.loc[m, p])}" for p in PHASES)
                       + " | group-centred: " + ", ".join(f"{PHASE_SHORT[p]} {fnum(pivg.loc[m, p])}" for p in PHASES))
    # PORT J: README text for the previous cohort
    lines = [
        "## 무엇",
        "- phase 마다 날짜 사이 재현성: ICC(3,1) (일관성, 하루 값) 과 ICC(2,1) (절대 일치), 95 % CI (Shrout & Fleiss) "
        "(아이디어 I04). 새 코호트와 같은 방법.",
        "## 자료와 규칙 (이전 코호트)",
        "- `master_prev.csv` (j_prep.py: Python log lick LD-PY, 처음 780 s; bout = quick_analysis 정의 ILI < 0.25 s / gap >= "
        "0.5 s; 동공 = frame table Diameter_px 중앙값, 처음 780 s; 보상 동공 반응 = 0.5-2.5 s 대 -1-0 s) + E3 (cluster) + "
        "E6 (HMM 참여 시간).",
        "- Baseline = PR 3-5일, Yoked = 6-10일 (lick 측정은 Active 6마리만: Passive 그룹은 replay, P09; 동공은 14마리 모두), "
        "Equal Access 11-13, Withdrawal 14-16 (7 Passive), Re-exposure 17-18 (2일).",
        "- 그 phase 의 모든 날이 있는 쥐만 씀. 동공 'ok sessions only' = 새 코호트 규칙으로 out 프레임 10 % 미만인 세션 "
        f"(이 코호트에는 pupil-check verdict 가 없음; 빠지는 세션 {len(noisy)}).",
        "## 주요 숫자 (ICC(3,1))",
    ] + top + [
        "- 하루 값 대신 k 일 평균을 쓰면 Spearman-Brown 으로 k ICC / (1 + (k - 1) ICC): 열 `icc31_mean_of_3_days`, "
        "`icc31_mean_of_k_days`.",
        "- 표: `E5_reliability_by_phase.csv` (모든 값과 CI, 연속한 날의 Spearman 평균), `E5_icc31_measure_by_phase.csv`, "
        "`E5_icc31_group_centred_measure_by_phase.csv`.",
        "## 주의",
        "- 13-14마리라도 ICC 의 CI 는 넓습니다. 값 하나로 판단하지 마세요.",
        "- 11일부터는 Active 와 Passive 그룹의 차이가 커서, 'all' ICC 의 큰 값에는 그룹 차이가 들어 있습니다. 그래서 날 x 그룹 "
        "평균을 뺀 'group-centred' ICC 를 같이 둡니다.",
        "- phase 마다 쥐의 상태가 바뀌므로 (모르핀, 금단) phase 안 재현성만 봅니다."]
    readme(d, "E5 - phase 별 날짜 사이 재현성 (ICC), 이전 코호트 (idea I04)", lines)
    return I


# ------------------------------------------------------------------------------------------------ E7
def lagged(e: np.ndarray, j0: int, j1: int, wb: int) -> np.ndarray:
    """columns j0..j1-1: events whose lag (t - u) lies in [j*wb, (j+1)*wb) frames (negative j = before the event)"""
    n = len(e)
    Cs = np.r_[0.0, np.cumsum(e)]
    t = np.arange(n)
    cols = []
    for j in range(j0, j1):
        a = np.clip(t - (j + 1) * wb + 1, 0, n)
        b = np.clip(t - j * wb + 1, 0, n)
        cols.append(Cs[b] - Cs[a])
    return np.stack(cols, 1)


# PORT J: E7 rewritten for the previous cohort (frame-table trace, frame-sampled events; same GLM)
def e7(M, man, out: Path, res: dict):
    """PORT J (previous cohort): the pupil trace = the frame table's Diameter_px (Step 02 run_009; the previous
    pipeline's U-Net pupil), first 780 s; out frames = the new cohort's pupil-check rules (held / jump / odd size;
    pupil_check_examples) applied to Diameter_px / CenterX_px / CenterY_px (j_prep.out_frames); events = the
    frame-sampled Lick_TTL and Injector_TTL onsets of the same table, so licks and rewards sit on their own camera
    frames (no clock alignment needed; LD-FS undercounts licks 0-15 %, irrelevant at 0.26-s bins). The GLM, its lags,
    bins, drift terms, ridge and every summary are the new-cohort code unchanged. No pupil-check verdicts exist for
    this cohort: 'ok sessions only' = sessions with < 10 % out frames by the rule (the new cohort's 'noisy' cut)."""
    import pickle
    import warnings
    import j_prep as JP
    warnings.filterwarnings("ignore", message="Mean of empty slice")       # all-NaN baseline windows: skipped below
    d = out / "E7_pupil_glm"
    d.mkdir(parents=True, exist_ok=True)
    with open(PJ.FRAME_CACHE, "rb") as f:
        cache = pickle.load(f)["sessions"]
    wb = 8                                            # 8 frames = 0.262 s at 30.56 Hz
    rj = (-8, 23)                                     # reward lags -2.1 .. +6.0 s
    lj = (-4, 12)                                     # lick lags -1.0 .. +3.1 s
    lag_r = (np.arange(*rj) + 0.5) * wb / CAM_HZ
    lag_l = (np.arange(*lj) + 0.5) * wb / CAM_HZ
    win = (lag_r >= 0.5) & (lag_r <= 2.5)
    pre = (lag_r >= -2.0) & (lag_r < 0)
    rows, ker = [], {}
    for s in M.itertuples():
        base = dict(day=int(s.day), phase=phase_of(s.day), reward_type=reward_of(s.day), mouse=s.mouse,
                    group=man.loc[s.mouse, "group"], task=s.task, group_label=group_label(man.loc[s.mouse, "group"], s.task))
        key = (s.mouse, int(s.day), 1)
        if key not in cache:
            rows.append(dict(base, status="not in the frame table (0911 cage day 2: log only, not in the previous analysis)"))
            continue
        v = cache[key]
        t = np.asarray(v["t"], float)
        n = int((t <= WIN_S).sum())                    # frames are contiguous from Frame 1 (checked): row = frame
        held, jump, odd = JP.out_frames(v["d"], v["cx"], v["cy"])
        dd, bad = np.asarray(v["d"], float)[:n], (held | jump | odd)[:n]
        rew_f = JP.onsets_by_frame(v["frame"], v["inj"])
        lick_f = JP.onsets_by_frame(v["frame"], v["lick"])
        own = s.task != "PASSIVE"
        base.update(n_rewards_window=int((rew_f < n).sum()), n_licks_window=int((lick_f < n).sum()) if own else 0,
                    reward_frames_reliable=True, lick_frames_reliable=True)
        if not np.isfinite(dd[~bad]).any():
            rows.append(dict(base, status="no usable pupil frames"))
            continue
        med = float(np.nanmedian(dd[~bad]))
        y = 100 * (dd / med - 1)
        ok = np.isfinite(y) & ~bad
        fr_ = rew_f[rew_f < n]
        er = np.zeros(n)
        np.add.at(er, fr_, 1)
        Xr = lagged(er, *rj, wb)
        if own:
            fl = lick_f[lick_f < n]
            el = np.zeros(n)
            np.add.at(el, fl, 1)
            Xl = lagged(el, *lj, wb)
        K = int(2 * n / (60 * CAM_HZ))
        tt = np.arange(n)
        Xd = np.stack([np.ones(n)] + [np.cos(np.pi * k * (tt + 0.5) / n) for k in range(1, K + 1)], 1)

        def fit(Xev):
            X = np.hstack([Xev, Xd])[ok]
            yy = y[ok]
            pe = Xev.shape[1]
            lam = (1e-2 * float(np.mean(np.sum(Xev[ok] ** 2, 0))) + 1e-9) if pe else 0.0
            Xa = np.vstack([X, np.hstack([np.sqrt(lam) * np.eye(pe), np.zeros((pe, Xd.shape[1]))])])
            ya = np.r_[yy, np.zeros(pe)]
            b = np.linalg.lstsq(Xa, ya, rcond=None)[0]
            r2 = 1 - np.sum((yy - X @ b) ** 2) / np.sum((yy - yy.mean()) ** 2)
            return b[:pe], float(r2)

        bA, r2A = fit(Xr)
        b0, r20 = fit(np.zeros((n, 0)))
        if own:
            bB, r2B = fit(np.hstack([Xr, Xl]))
            bBr, bBl = bB[: Xr.shape[1]], bB[Xr.shape[1]:]
        else:
            r2B, bBr, bBl = np.nan, np.full(Xr.shape[1], np.nan), np.full(len(lag_l), np.nan)
        H = []
        for f0 in fr_:
            idx = f0 + TAX
            if idx[0] < 0 or idx[-1] >= n:
                continue
            seg = np.where(ok[idx], y[idx], np.nan)
            bs = np.nanmean(seg[(TAX >= -CAM_HZ) & (TAX < 0)])
            if np.isfinite(bs):
                H.append(seg - bs)
        naive = np.nanmean(np.array(H), 0) if H else np.full(len(TAX), np.nan)
        out_pct = round(100 * (1 - ok.mean()), 2)
        verdict = "noisy (rule)" if out_pct >= 10 else "ok (rule)"
        adj = bBr if own else bA          # lick-adjusted reward kernel; a replay session has no licks to adjust for
        rows.append(dict(base, kind="pupil", verdict=verdict, grade="-", status="ok", frames=n,
                         frames_used=int(ok.sum()), frames_out_pct=out_pct, rewards=len(fr_),
                         licks=int(el.sum()) if own else np.nan,
                         model="reward + lick" if own else "reward only (replay: lick line locked, P09)",
                         r2_drift=r20, r2_reward=r2A, r2_reward_lick=r2B,
                         reward_peak_no_lick_model=float(bA[win].mean()),
                         reward_peak_with_lick_model=float(bBr[win].mean()) if own else np.nan,
                         reward_peak_lick_adjusted=float(adj[win].mean()),
                         reward_pre_no_lick_model=float(bA[pre].mean()),
                         reward_pre_with_lick_model=float(bBr[pre].mean()) if own else np.nan,
                         reward_pre_lick_adjusted=float(adj[pre].mean()),
                         lick_kernel_peak=float(bBl[(lag_l >= 0.3) & (lag_l <= 1.5)].mean()) if own else np.nan,
                         naive_peak=float(np.nanmean(naive[(TAX / CAM_HZ >= 0.5) & (TAX / CAM_HZ <= 2.5)]))))
        ker[(int(s.day), s.mouse)] = dict(A=bA, Br=bBr, Bl=bBl, adj=adj, naive=naive, verdict=verdict, own=own)
    E = pd.DataFrame(rows)
    E.to_csv(d / "E7_pupil_glm.csv", index=False)
    np.savez(d / "E7_kernels.npz", lag_reward_s=lag_r, lag_lick_s=lag_l, naive_t_s=TAX / CAM_HZ,
             **{f"d{k[0]}_{k[1]}_{nm}": v[nm] for k, v in ker.items() for nm in ("A", "Br", "Bl", "adj", "naive")})
    Eok = E[E.status == "ok"].copy()
    Eok["verdict_ok"] = Eok.verdict == "ok (rule)"
    pm_rows = []
    for vname, sel in (("all usable sessions", Eok), ("ok sessions only", Eok[Eok.verdict_ok])):
        for (m, ph), z in sel.groupby(["mouse", "phase"]):
            r = dict(version=vname, mouse=m, phase=ph, group=man.loc[m, "group"], n_sessions=len(z),
                     tasks="/".join(sorted(z.task.unique())))
            for c in ("reward_peak_no_lick_model", "reward_peak_with_lick_model", "reward_peak_lick_adjusted",
                      "reward_pre_no_lick_model", "reward_pre_lick_adjusted", "naive_peak", "lick_kernel_peak",
                      "r2_reward", "r2_reward_lick"):
                r[c] = float(z[c].mean()) if z[c].notna().any() else np.nan
            r["fraction_left"] = (r["reward_peak_with_lick_model"] / r["reward_peak_no_lick_model"]
                                  if np.isfinite(r["reward_peak_with_lick_model"]) and
                                  abs(r["reward_peak_no_lick_model"]) > 1e-9 else np.nan)
            pm_rows.append(r)
    PM = pd.DataFrame(pm_rows)
    PM.to_csv(d / "E7_per_mouse_phase.csv", index=False)
    sm = []
    for vname, z0 in PM.groupby("version"):
        for c in ("reward_peak_no_lick_model", "reward_peak_with_lick_model", "reward_peak_lick_adjusted",
                  "fraction_left", "reward_pre_lick_adjusted", "naive_peak", "lick_kernel_peak"):
            for r in by_phase_group(z0.assign(group=z0.group), c):
                r["version"] = vname
                sm.append(r)
    SM = pd.DataFrame(sm)
    SM.to_csv(d / "E7_phase_group_summary.csv", index=False)
    fl = []
    for (vname, ph, g), z in PM[PM.reward_peak_with_lick_model.notna()].groupby(["version", "phase", "group"]):
        fl.append(dict(version=vname, phase=ph, group=g, n_mice=len(z),
                       median_of_mouse_ratios=float(z.fraction_left.median()),
                       ratio_of_group_medians=float(z.reward_peak_with_lick_model.median() /
                                                    z.reward_peak_no_lick_model.median())
                       if abs(z.reward_peak_no_lick_model.median()) > 1e-9 else np.nan,
                       pooled_ratio_sum_with_over_sum_no=float(z.reward_peak_with_lick_model.sum() /
                                                               z.reward_peak_no_lick_model.sum())
                       if abs(z.reward_peak_no_lick_model.sum()) > 1e-9 else np.nan,
                       median_no_lick=float(z.reward_peak_no_lick_model.median()),
                       median_with_lick=float(z.reward_peak_with_lick_model.median())))
    FL = pd.DataFrame(fl)
    FL.to_csv(d / "E7_fraction_left_three_summaries.csv", index=False)
    e35 = Eok[Eok.day.isin([3, 4, 5]) & (Eok.task == "PR")].groupby("mouse")[
        ["reward_peak_no_lick_model", "reward_peak_with_lick_model"]].mean()
    d35 = dict(n_mice=int(len(e35)),
               median_of_mouse_ratios=float((e35.reward_peak_with_lick_model / e35.reward_peak_no_lick_model).median()),
               ratio_of_medians=float(e35.reward_peak_with_lick_model.median() / e35.reward_peak_no_lick_model.median()),
               pooled_ratio=float(e35.reward_peak_with_lick_model.sum() / e35.reward_peak_no_lick_model.sum()),
               median_no_lick=float(e35.reward_peak_no_lick_model.median()),
               median_with_lick=float(e35.reward_peak_with_lick_model.median()))
    main = SM[SM.version == "all usable sessions"]
    res["E7"] = dict(
        sessions_ok=int(len(Eok)), sessions_ok_by_phase_group=Eok.groupby(["phase", "group"]).size().rename("n")
        .reset_index().to_dict("records"),
        not_used=E[E.status != "ok"].groupby("status").size().to_dict(),
        noisy_rule_sessions=Eok[~Eok.verdict_ok][["day", "mouse", "frames_out_pct"]].to_dict("records"),
        summary=main[["measure", "phase", "n_A", "median_A", "n_P", "median_P", "p_MW_exact"]].round(3).to_dict("records"),
        fraction_left_three_summaries=FL[FL.version == "all usable sessions"].round(3).to_dict("records"),
        days3to5_now=d35)
    fig, axs = plt.subplots(2, len(PHASES), figsize=(21, 8.2), sharey="row")
    for j, ph in enumerate(PHASES):
        ax = axs[0, j]
        for g in ("Active", "Passive"):
            km = {}
            for (day, m), v in ker.items():
                if phase_of(day) == ph and man.loc[m, "group"] == g:
                    km.setdefault(m, []).append((v["adj"], v["A"]))
            if not km:
                continue
            Zadj = np.array([np.nanmean(np.array([a for a, _ in x]), 0) for x in km.values()])
            Zraw = np.array([np.nanmean(np.array([b for _, b in x]), 0) for x in km.values()])
            mu, se = np.nanmean(Zadj, 0), np.nanstd(Zadj, 0) / np.sqrt(len(Zadj))
            lbl = (f"{GLAB[g]}, lick-adjusted" if not (ph == "Yoked" and g == "Passive")
                   else "Passive group, replay (no licks)")
            ax.plot(lag_r, mu, color=GCOL[g], lw=2, label=f"{lbl} (n {len(Zadj)})")
            ax.fill_between(lag_r, mu - se, mu + se, color=GCOL[g], alpha=0.18, lw=0)
            if not (ph == "Yoked" and g == "Passive"):
                ax.plot(lag_r, np.nanmean(Zraw, 0), color=GCOL[g], lw=1, ls="--", label=f"{GLAB[g]}, reward-only model")
        ax.axvline(0, color="k", lw=0.7)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.axvspan(0.5, 2.5, color="0.94", zorder=0)
        ax.set_title(f"E7  {ph}", fontsize=10)
        ax.set_xlabel("lag from reward (s)")
        if j == 0:
            ax.set_ylabel("pupil (% of median) per reward")
        ax.legend(fontsize=6.5, loc="upper left")
        ax = axs[1, j]
        z = PM[(PM.version == "all usable sessions") & (PM.phase == ph)]
        for i, r in enumerate(z.sort_values(["group", "mouse"]).itertuples()):
            ax.plot([i, i], [r.reward_peak_no_lick_model, r.reward_peak_lick_adjusted], color="0.6", lw=1)
            ax.scatter(i, r.reward_peak_no_lick_model, color="0.55", s=26, marker=GMRK[r.group])
            ax.scatter(i, r.reward_peak_lick_adjusted, color=GCOL[r.group], s=40, marker=GMRK[r.group])
        ax.set_xticks(range(len(z)))
        ax.set_xticklabels([lab(m) for m in z.sort_values(["group", "mouse"]).mouse], rotation=60, fontsize=6.5)
        ax.axhline(0, color="0.6", lw=0.6)
        if j == 0:
            ax.set_ylabel("reward kernel 0.5-2.5 s (%)\ngrey = reward-only, colour = lick-adjusted")
    fig.tight_layout()
    save(fig, d / "E7_pupil_glm_by_phase.png")
    pick = main[main.measure.isin(["reward_peak_no_lick_model", "reward_peak_lick_adjusted", "fraction_left"])]
    lines = [
        "## 무엇",
        "- 보상 뒤 동공 확장 중 lick 으로 설명되는 부분을 GLM 으로 나눔 (아이디어 I06 / I08). 새 코호트와 같은 모델: 보상 "
        "regressor (lag -2.1 ~ +6.0 s) 와 lick regressor (-1.0 ~ +3.1 s), 8 프레임 bin (FIR), 느린 drift (cosine), 작은 ridge.",
        "## 자료와 규칙 (이전 코호트)",
        "- 동공: frame table (`ALL_mice_longitudinal.csv`, Step 02 run_009) 의 Diameter_px, 처음 780 s. 카메라 30.56 Hz (측정).",
        "- 빼는 프레임: 새 코호트 pupil-check 규칙 (같은 값이 이어짐 = held, 위치 / 크기 jump, 중앙값의 0.5 배 미만 / 1.5 배 초과) "
        "을 이 trace 에 그대로 적용. 거의 모두 held 프레임입니다.",
        "- event: 같은 표의 Lick_TTL / Injector_TTL 0→1 onset (frame-sampled, LD-FS) → 동공과 같은 프레임 시계.",
        "- whole-eye 쥐 없음: 14마리 모두. pupil-check verdict 가 없어서 'ok sessions only' = 규칙상 out < 10 % 세션 "
        f"(noisy: {len(res['E7']['noisy_rule_sessions'])} 세션).",
        "- 6-10일 Passive 그룹 replay (PASSIVE task): lick 선이 잠겨 lick 없음 (P09) → 보상 (받은 방울) 만 넣은 모델.",
        "- 쥐별 phase 평균 → 그룹 중앙값; 6 대 8 정확 Mann-Whitney (가장 작은 p 0.0007; 6 대 7 0.0012).",
        "## 주요 숫자 (그룹 중앙값, A / P, %)",
    ] + [f"- {r['phase']}: {r['measure']} {fnum(r['median_A'])} / {fnum(r['median_P'])} (n {r['n_A']} / {r['n_P']}, "
         f"p {fp(r['p_MW_exact'])})" for r in pick.to_dict("records")] + [
        "- lick 을 넣은 뒤 남는 부분 (쥐별 비율의 중앙값 / 그룹 중앙값의 비 / 합의 비):",
    ] + [f"  - {r['phase']} {r['group']}: {fnum(r['median_of_mouse_ratios'])} / {fnum(r['ratio_of_group_medians'])} / "
         f"{fnum(r['pooled_ratio_sum_with_over_sum_no'])}" for r in FL[FL.version == "all usable sessions"].to_dict("records")] + [
        f"- 3-5일 (자기 PR, {d35['n_mice']} 마리): 남는 부분 = 쥐별 비율 중앙값 {fnum(d35['median_of_mouse_ratios'])}, 그룹 "
        f"중앙값의 비 {fnum(d35['ratio_of_medians'])}, 합의 비 {fnum(d35['pooled_ratio'])} (reward-only 중앙값 "
        f"{fnum(d35['median_no_lick'])} %, lick 포함 {fnum(d35['median_with_lick'])} %).",
        "## 주의",
        "- lick 과 보상은 서로 붙어 있어서 (보상은 lick 에서 나옴) 나눈 값은 근사치입니다.",
        "- 새 코호트는 Saleae lick 을 sync 로 프레임에 놓았고, 여기는 frame-sampled lick 입니다 (같은 프레임에 두 lick 이면 "
        "하나로 셈). 동공 장비와 추적기도 다릅니다 (보상 동공 반응 크기는 새 코호트가 약 3 배, POSTHOC_LOG F 의 메모)."]
    readme(d, "E7 - 동공 GLM: lick 회귀 변수를 넣은 보상 kernel, 이전 코호트 (idea I06 / I08)", lines)
    return E


# ------------------------------------------------------------------------------------------------ main
# PORT J: main() reads the previous-cohort tables of j_prep.py
def main(argv=None) -> int:
    """PORT J: inputs = the previous-cohort tables of j_prep.py (PREV_new_methods\\data); outputs = PREV_new_methods\\E*."""
    global LICK_DEF
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(PJ.OUT))
    ap.add_argument("--only", default="")
    a = ap.parse_args(argv)
    background()
    t0 = time.time()
    only = {x.strip().upper() for x in a.only.split(",") if x.strip()}
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    man = manifest()
    M = pd.read_csv(PJ.DATA / "master_prev.csv")
    M["session"] = M.session.astype(str)
    SMF = M[["session", "pr_final_req"]].copy()
    L = pd.read_csv(PJ.DATA / "licks_py_prev.csv")                         # LD-PY, P09 applied (no PASSIVE rows)
    Lfs = pd.read_csv(PJ.DATA / "licks_fs_prev.csv")                       # LD-FS (frame-sampled), P09 applied
    R = pd.read_csv(PJ.DATA / "rewards_py_prev.csv")
    R = R.rename(columns={"kind": "kind_log"})
    R["kind"] = "reward"
    assert not (L.task == "PASSIVE").any() and not (Lfs.task == "PASSIVE").any()
    res, errs, mins = {"inputs": dict(sessions=len(M), sessions_in_previous_analysis=int((M.in_previous_analysis == "yes").sum()),
                                       licks_rows_used_LDPY=len(L), licks_rows_LDFS=len(Lfs), rewards_rows=len(R),
                                       window_s=WIN_S, camera_hz=CAM_HZ)}, {}, {}
    E1 = E3 = E6 = None

    def run(key, fn, *args, **kw):
        if only and key not in only:
            return None
        t1 = time.time()
        try:
            print(f"--- {key}", flush=True)
            return fn(*args, **kw)
        except Exception:  # noqa: BLE001
            errs[key] = traceback.format_exc()
            print(errs[key], flush=True)
            return None
        finally:
            mins[key] = round((time.time() - t1) / 60, 2)

    E1 = run("E1", e1, M, L, R, SMF, man, out, res)
    run("E2", e2, M, SMF, man, out, res)
    LICK_DEF = "LD-PY"
    E3 = run("E3", e3, M, L, man, out, res)
    if not only or "E3" in only:                 # sensitivity: the same E3 on the frame-sampled licks (published primary)
        LICK_DEF = "LD-FS"
        res_fs = {}
        if only:
            only.add("E3_LDFS")                   # the sensitivity follows E3 in a partial run
        run("E3_LDFS", e3, M, Lfs, man, out / "E3_lick_clusters" / "LD-FS_sensitivity", res_fs)
        res["E3_LDFS"] = res_fs.get("E3")
        LICK_DEF = "LD-PY"
    run("E4", e4, man, out, res)
    E6 = run("E6", e6, M, L, man, out, res)
    if "E5" in only or not only:
        if E3 is None:
            p3 = out / "E3_lick_clusters" / "E3_lick_clusters.csv"
            E3 = pd.read_csv(p3) if p3.exists() else None
        if E6 is None:
            p6 = out / "E6_engagement_hmm" / "E6_engagement_hmm.csv"
            E6 = pd.read_csv(p6) if p6.exists() else None
        if E3 is not None:
            run("E5", e5, M, E3, E6, out, res)
        else:
            errs["E5"] = "E3 output missing: run E3 first"
    run("E7", e7, M, man, out, res)
    rj = out / "results_E1-E7.json"
    if only and rj.exists():                       # a partial run keeps the other tests' results
        old = json.loads(rj.read_text(encoding="utf-8"))
        res = {**old.get("results", {}), **res}
        errs = {**{k: v for k, v in old.get("errors", {}).items() if k not in only}, **errs}
        mins = {**old.get("minutes", {}), **mins}
    rj.write_text(json.dumps(dict(made=dt.datetime.now().isoformat(timespec="seconds"), tag=TAG, results=res,
                                  errors=errs, minutes=mins, total_minutes=round((time.time() - t0) / 60, 2)),
                             indent=2, default=str), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "inputs"}, indent=1, default=str)[:6000])
    print("minutes:", mins)
    print("errors:", list(errs) or "none")
    return 1 if errs else 0


if __name__ == "__main__":
    sys.exit(main())
