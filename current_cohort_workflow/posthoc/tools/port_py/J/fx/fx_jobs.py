# PORT_SOURCE: analysis\posthoc\20261201\FXD\code\fx_jobs.py sha256=156c937b409f99688b2b0620cecc4e9295754a1e4552cbaf7493349b6ee7b16d (agent G; unchanged); copied 2026-12-02 by agent J
# PORT NOTES (agent J, previous cohort): input PREV_new_methods\data\mouse_day_long_prev.csv (J\j_prep.py; column
#   'phase' = its 'phase_fx' Pre / During / Post / Withdrawal / Re-exposure); jobs = FX01 (the six outcomes, primary) +
#   the FX01 sensitivity rows that matter for this cohort (window 780 s vs whole session, the published definitions,
#   pupil without the >= 10 %-out sessions) + N01 reproduction (Nov deck: PR as rewards = max Trial, Pre = days 4-5,
#   phase mean); the new-cohort-only jobs (FX06 day sets, FX12, FX13 lock-out session) are not run here.
r"""fx_jobs.py (agent J copy) - builds every mixed-model job (one MATLAB batch run) and every mouse-level test for
FX01 on the previous cohort. Outputs (PREV_new_methods\data): lmm_jobs.csv, lmm_data.csv (input of fx_lmm_batch.m),
mouse_phase_all.csv, mouse_tests_all.csv. Job id = '<ID>|<outcome>|<variant>'.
"""
from __future__ import annotations

import pandas as pd

import fxd_common as C
import fx_tests as T

df = pd.read_csv(C.DATA / "mouse_day_long_prev.csv")
df["phase"] = df["phase_fx"]                                                   # PORT J
df = df[df.in_previous_analysis == "yes"].copy()                               # PORT J: the 243 analysed sessions
man = C.load_manifest()
jobs, data, mph, tests = [], [], [], []


def add(job_id, outcome_label, col, days, phases, variant_note, exclude=(), pre_days=None, drop=(), aggs=("mean",)):
    d = T.select(df, col, days, exclude, pre_days, drop)
    jobs.append({"job_id": job_id, "outcome": outcome_label, "column": col, "days": " ".join(map(str, days)),
                 "excluded_days": " ".join(map(str, exclude)), "pre_days": " ".join(map(str, pre_days)) if pre_days else "3 4 5",
                 "dropped_sessions": "; ".join(f"{m} d{x}" for m, x in drop), "phases_in_model": " ".join(phases),
                 "note": variant_note})
    data.append(T.lmm_rows(job_id, d, phases))
    for agg in aggs:
        mp = T.phase_table(d, agg)
        t = T.mouse_tests(mp, man)
        t.insert(0, "aggregate", agg)
        t.insert(0, "job_id", job_id)
        tests.append(t)
        long = mp.reset_index().melt(id_vars="mouse_key", var_name="phase", value_name="value")
        long.insert(0, "aggregate", agg)
        long.insert(0, "job_id", job_id)
        mph.append(long)


# ------------------------------------------------------------ FX01: the six outcomes, primary definitions
for o, (col, days, phases, unit, note) in T.OUTCOMES.items():
    add(f"FX01|{o}|primary", unit, col, days, phases, note, aggs=("mean", "median"))
# ------------------------------------------------------------ PORT J: window and published-definition sensitivities
add("FX01|PR_RL_780|window", "RequirementLast first 780 s", "PR_RL_780", list(range(3, 19)), T.OUTCOMES["PR_RL"][2],
    "RequirementLast reached in the first 780 s (= rewards in 780 s + 1)")
add("FX01|lpm_frame_whole|published", "licks / min (frame-sampled, whole session)", "lpm_frame_whole",
    list(range(3, 19)), T.OUTCOMES["lpm_frame"][2], "published definition: Lick_TTL onsets / camera minutes, whole session")
add("FX01|lpm_py_780|LDPY", "licks / min (Python-logged licks, first 780 s)", "lpm_py_780", list(range(3, 19)),
    T.OUTCOMES["lpm_frame"][2], "LD-PY (the frozen build's lick definition for this cohort), first 780 s")
add("FX01|pupil_frame_whole|published", "pupil (px), whole session", "pupil_frame_whole", list(range(3, 19)), C.PHASES,
    "prev table pupil_mean_px (whole session)")
_noisy = [(r.mouse_key, int(r.day)) for r in df[df.pupil_out_pct_780 >= 10].itertuples()]
add("FX01|pupil_frame|without_noisy", "pupil (px)", "pupil_frame", list(range(3, 19)), C.PHASES,
    f"pupil without the {len(_noisy)} sessions with >= 10 % out frames (new-cohort pupil-check rules)", drop=tuple(_noisy))
# ------------------------------------------------------------ PORT J: N01 reproduction (Nov deck slides 29-30)
add("N01|PR_rewards|pre45", "rewards (= max Trial, Step 10 PR)", "PR_rewards", list(range(3, 19)), T.OUTCOMES["PR_RL"][2],
    "Nov deck N01: PR as rewards (max Trial), whole session, phase MEAN, Pre = days 4-5", pre_days=[4, 5],
    aggs=("mean", "median"))
add("N01|PR_RL|pre45", "RequirementLast", "PR_RL", list(range(3, 19)), T.OUTCOMES["PR_RL"][2],
    "RequirementLast, phase mean, Pre = days 4-5", pre_days=[4, 5])

J = pd.DataFrame(jobs)
D = pd.concat(data, ignore_index=True)
J.to_csv(C.DATA / "lmm_jobs.csv", index=False)
D.to_csv(C.DATA / "lmm_data.csv", index=False)
pd.concat(mph, ignore_index=True).to_csv(C.DATA / "mouse_phase_all.csv", index=False)
pd.concat(tests, ignore_index=True).to_csv(C.DATA / "mouse_tests_all.csv", index=False)
print(len(J), "jobs;", len(D), "data rows")
