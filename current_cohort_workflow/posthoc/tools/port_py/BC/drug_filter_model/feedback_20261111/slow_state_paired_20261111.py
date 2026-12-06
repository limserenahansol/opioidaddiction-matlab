# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\slow_state_paired_20261111.py sha256=9c573e13c9e7fa5ff4e99ed1e9438c882c13ecec646fd2abd0d25294d7a17987 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - reads / adds to PYC\slow_state_proxies_20261111.json (run after C3)
#   - kept: Wilcoxon signed-rank two-sided paired by mouse (4 mice: smallest p 0.125)
"""slow_state_paired_20261111.py (portable add-on, 2026-11-12) - adds the 'paired_water_vs_morphine' block to
slow_state_proxies_20261111.json, which make_feedback_figs_20261111.py (fig_slow_proxies) reads.

On the original machine this block was in the JSON but no saved script wrote it (slow_state_proxies_20261111.py writes
only 'definition', 'pooled', 'per_mouse'). This script recomputes it with the SAME licks, pause rule (>= 30 s), day sets
and predictors as slow_state_proxies_20261111.py: per mouse, AUC of each predictor on water days and on morphine days,
then a Wilcoxon signed-rank test (two-sided, paired by mouse) over the mice that have both.
Run AFTER slow_state_proxies_20261111.py. Only adds the one key; the rest of the JSON is left as it is.
"""
import json
import os
import sys
from pathlib import Path

os.environ["PAUSE_S"] = "30"
import numpy as np
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
sys.stdout.reconfigure(encoding="utf-8")
import story_model as sm  # noqa: E402
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01: new-cohort folders (newcohort_paths.py)

assert sm.LONG == 30.0
KEYS = list(dict.fromkeys(sm.KEY))
GAP = np.concatenate([np.r_[np.diff(sm.SESS[k]["L"]), sm.SESS[k]["T"] - sm.SESS[k]["L"][-1]] for k in KEYS])
Y = (GAP >= sm.LONG).astype(float)
TIME = np.concatenate([sm.SESS[k]["L"] for k in KEYS])
NREW = np.concatenate([np.searchsorted(sm.SESS[k]["R"], sm.SESS[k]["L"], side="right") for k in KEYS])
MATCH = np.isin(sm.DAY, [11, 12, 13, 17, 18])
PRED = {"time in session (later)": TIME, "rewards so far (more)": NREW.astype(float), "reward rate (lower)": -sm.Z}

paired = {}
for g in ("Active", "Passive"):
    for nm, x in PRED.items():
        pm = {}
        for dn, sel0 in (("water", sm.FREE), ("morphine", sm.MORD & MATCH)):
            sel = (sm.GRP == g) & sel0
            for m in np.unique(sm.MOUSE[sel]):
                s = sel & (sm.MOUSE == m)
                if 3 <= Y[s].sum() < s.sum():          # same inclusion rule as slow_state_proxies_20261111.py
                    pm.setdefault(str(m), {})[dn] = float(sm.auc(x[s], Y[s]))
        both = sorted(m for m in pm if len(pm[m]) == 2)
        w = np.array([pm[m]["water"] for m in both])
        mo = np.array([pm[m]["morphine"] for m in both])
        t = wilcoxon(w, mo, alternative="two-sided")
        paired[f"{g} | {nm}"] = {"n": len(both), "median_water": round(float(np.median(w)), 3),
                                 "median_morphine": round(float(np.median(mo)), 3),
                                 "n_lower_on_morphine": int((mo < w).sum()), "W": float(t.statistic),
                                 "p": round(float(t.pvalue), 4),
                                 "test": "Wilcoxon signed-rank, two-sided, paired by mouse", "per_mouse": pm}

p = npth.OUT_C / "slow_state_proxies_20261111.json"  # PORT 2026-12-01: was HERE
out = json.loads(p.read_text(encoding="utf-8"))
out["paired_water_vs_morphine"] = paired
p.write_text(json.dumps(out, indent=1), encoding="utf-8")
for k, v in paired.items():
    print(f"{k:40s} n={v['n']} water {v['median_water']} morphine {v['median_morphine']} p={v['p']}")
print("added paired_water_vs_morphine to", p)
