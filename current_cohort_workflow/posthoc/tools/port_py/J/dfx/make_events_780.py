# PORT 2026-12-02 (agent J): NEW helper. The previous cohort's run009_events.pkl cut to the first 780 s (camera clock),
# for the drug-filter window sensitivity (sessions were hand-stopped at 795-1026 s; the new cohort's are 910 s).
r"""make_events_780.py - reads the portable package's run009_events.pkl (read only) and writes a copy with lick_on and
reward_on <= 780 s and duration_s = min(duration_s, 780) to the session scratchpad (J_cache\run009_events_780s.pkl).
Run dfx_run.py base with env J_EVENTS=<that file> and J_OUT_ROOT=PREV_new_methods\D_common\window780."""
import pickle
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prev_paths as PJ  # noqa: E402

CUT = 780.0
src = PJ.PP_EVENTS
E = pickle.load(open(src, "rb"))
out = {}
n_l = n_r = 0
for k, v in E.items():
    w = dict(v)
    lo, ro = np.asarray(v["lick_on"], float), np.asarray(v["reward_on"], float)
    w["lick_on"], w["reward_on"] = lo[lo <= CUT], ro[ro <= CUT]
    w["duration_s"] = min(float(v["duration_s"]), CUT)
    n_l += len(lo) - len(w["lick_on"])
    n_r += len(ro) - len(w["reward_on"])
    out[k] = w
dst = PJ.SCRATCH / "run009_events_780s.pkl"
dst.parent.mkdir(parents=True, exist_ok=True)
pickle.dump(out, open(dst, "wb"))
print(f"{len(out)} sessions; dropped {n_l} lick onsets and {n_r} reward onsets after {CUT:.0f} s -> {dst}")
