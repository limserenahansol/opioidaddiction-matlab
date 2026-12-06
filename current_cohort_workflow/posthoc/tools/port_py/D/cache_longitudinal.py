# PORT 2026-12-01: NEW file (not in PP; made 2026-12-02). Builds the one-time cache of the longitudinal CSV columns that the ported
# pupil scripts need (newcohort_paths_d.load_long), and prints a short check of the sessions in it.
r"""usage: python -X utf8 cache_longitudinal.py   (env as for the ported scripts: POSTHOC_RUNDIR / POSTHOC_LONG_CSV,
POSTHOC_PYD_OUT, POSTHOC_COHORT)"""
import time

import numpy as np

import newcohort_paths_d as npth

t0 = time.time()
print(npth.describe())
df = npth.load_long()
print(f"rows {len(df):,}; mice {sorted(df['mouse_key'].unique())}")
g = df.groupby(["mouse_key", "day_index", "session_idx"], sort=False)
s = g.agg(n=("PupilTimestamp_s", "size"), t0=("PupilTimestamp_s", "min"), t1=("PupilTimestamp_s", "max"),
          cam0=("CamTime_rel_s", "min"), cam1=("CamTime_rel_s", "max"),
          pup_ok=("Diameter_px", lambda x: float(np.isfinite(x).mean())),
          inj=("Injector_TTL", lambda x: int(((x.fillna(0).values > 0.5).astype(int) == 1).sum())),
          passive=("isPassive", "max")).reset_index()
print(f"sessions {len(s)}; (mouse, day) with >1 session: {int((s.groupby(['mouse_key', 'day_index']).size() > 1).sum())}")
print(s.describe().round(2).to_string())
print("day 13 rows / CamTime span:")
print(s[s.day_index == 13][["mouse_key", "n", "t0", "t1", "cam0", "cam1", "pup_ok"]].round(1).to_string(index=False))
print("whole-eye mice present in the CSV:", [m for m in npth.WHOLE_EYE if m in set(df["mouse_key"])])
print(f"done in {time.time() - t0:.1f} s")
