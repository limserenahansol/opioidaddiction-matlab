# PORT 2026-12-02 (agent M): NEW script (not a copy).
r"""m02_new2_jobs.py - NEW2 / NC2-01 input: mixed-model jobs (for m02_lmm_batch.m, MATLAB fitlme) and the mouse-level
tables of the combined cohorts (22 mice) from COMBINED\P07\combined_mouse_day.csv.

Jobs (job_id = NEW2|<column>|<window>): outcome, days, phases in the model, models to fit:
  A  y ~ phase*group + cohort + (1|mouse) + (1|pair)        (the asked model; pair = yoke family, cohort-prefixed)
  B  A + (1|mouse:phase)                                      (only where a mouse has > 1 day per phase)
  S  A + sex                                                  (sex = cage = time block inside each cohort: sensitivity)
  H  y ~ phase*group*cohort + (1|mouse) + (1|pair)          (cohort-specific group x phase; heterogeneity)
  C  y ~ phase*group + cohort + (1|mouse)                    (no pair term: reference / fallback)
Mouse-level (m03 tests): one value per mouse x phase = mean of its days in the phase (FX01 rule).
Writes COMBINED\NEW2\data\: lmm_jobs.csv, lmm_data.csv, mouse_phase.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import m_common as C  # noqa: E402

D = C.OUT / "NEW2" / "data"
D.mkdir(parents=True, exist_ok=True)
T = pd.read_csv(C.OUT / "P07" / "combined_mouse_day.csv")
PRPH = ["Pre", "Post", "Withdrawal", "Re-exposure"]
ALL = C.PHASES
D318 = list(range(3, 19))
JOBS = [
    # column, window tag, label, days, phases, models, note
    ("PR_RL_780", "780s", "PR (rewards in the first 780 s + 1)", D318, PRPH, "A;B;S;H;C",
     "between-cohort PR (first 780 s); P09: Passive days 6-10 NaN -> During not in the group model"),
    ("PR_RL", "whole", "PR = RequirementLast, whole session", D318, PRPH, "A;B;S;H;C",
     "user's PR definition (new day 13 = 20 min, previous hand-stopped 795-1026 s)"),
    ("lpm_780", "780s", "licks / min (frame-sampled, first 780 s)", D318, PRPH, "A;B;S;H;C",
     "LD-FS = the previous cohort's published lick definition"),
    ("lpm_exact_780", "780s_exact", "licks / min (exact: new Saleae, previous Python log), first 780 s", D318, PRPH, "A;H",
     "lick-definition sensitivity"),
    ("lpm_frame_ownwin", "ownwin", "licks / min (frame-sampled), each cohort's own window", D318, PRPH, "A;H",
     "new first 910 s (day 13 first 15:10), previous whole session"),
    ("bout_starts_780", "780s", "bout starts / min (inter-lick gap >= 1 s), first 780 s", D318, PRPH, "A;B;S;H;C",
     "agent K's 'how often they come back' (seeking) measure"),
    ("pupil_pct_pre", "780s", "pupil, % of own Pre mean (first 780 s)", D318, ALL, "A;B;S;H;C",
     "whole-eye mice out (new 3 A + 3 P); camera px differ between rigs -> % of the mouse's Pre"),
    ("pupil_pct_pre", "780s_without_noisy", "pupil, % of own Pre, noisy sessions left out", D318, ALL, "A;H",
     "new: routine grade noisy / check; previous: >= 10 % out frames (agent J rule)"),
    ("pupil_px_780", "780s_px", "pupil (px), first 780 s", D318, ALL, "A;H", "px; the cohort term absorbs the camera scale"),
    ("TI_s", "assay", "tail immersion latency (s)", list(range(5, 19)), ALL, "A;B;S;H;C", "days 5-18 (Pre = day 5)"),
    ("TST_pct", "assay", "TST % non-moving", [5, 10, 13, 16, 18], ALL, "A;S;H;C",
     "one day per phase; new = automatic model (day 16 Claude score), previous = hand score"),
    ("HOT_pct", "assay", "hot plate % non-moving", [5, 10, 13, 16, 18], ALL, "A;S;H;C", "one day per phase; both hand-scored"),
    ("STRAUB_pct", "onerule", "Straub % (ONE rule: Straub time / ALL time)", [9, 10, 16], ["During", "Withdrawal"], "A;S;H;C",
     "user rule 2026-12-03 (day-16 rule for every day); previous d10 / d16 hand score, new d9 / d16 automatic v9.1 "
     "(9669m black d9 hand score outside the vertical frames); one day per mouse x phase; new d18 (Re-exposure) has no "
     "previous counterpart -> not in the model (mouse-level only, NC2-01)"),
]

jobs, data, mph = [], [], []
for col, win, lab, days, phases, models, note in JOBS:
    jid = f"NEW2|{col}|{win}"
    z = T[T.day.isin(days) & T.phase.isin(phases)].copy()
    if win == "780s_without_noisy":
        z = z[~z.pupil_grade.isin(["noisy", "check", "noisy (rule)"])]
    z["y"] = z[col].astype(float)
    z = z[np.isfinite(z.y)]
    jobs.append(dict(job_id=jid, column=col, window=win, label=lab, days=" ".join(map(str, days)), phases=" ".join(phases),
                     models=models, note=note, n_rows=len(z), n_mice=z.mouse_key.nunique(),
                     n_mice_prev=z[z.cohort == "prev"].mouse_key.nunique(), n_mice_new=z[z.cohort == "new"].mouse_key.nunique()))
    data.append(pd.DataFrame(dict(job_id=jid, mouse=z.mouse_key, pair=z.pair, group=z.group, cohort=z.cohort, sex=z.sex,
                                  phase=z.phase, day=z.day, y=z.y)))
    m = z.groupby(["cohort", "mouse_key", "group", "sex", "pair", "family_active", "phase"]).y.agg(["mean", "count"]).reset_index()
    m.insert(0, "job_id", jid)
    mph.append(m.rename(columns={"mean": "value", "count": "n_days"}))
J = pd.DataFrame(jobs)
J.to_csv(D / "lmm_jobs.csv", index=False)
pd.concat(data, ignore_index=True).to_csv(D / "lmm_data.csv", index=False)
pd.concat(mph, ignore_index=True).to_csv(D / "mouse_phase.csv", index=False)
print(J[["job_id", "n_rows", "n_mice", "n_mice_prev", "n_mice_new", "models"]].to_string())
