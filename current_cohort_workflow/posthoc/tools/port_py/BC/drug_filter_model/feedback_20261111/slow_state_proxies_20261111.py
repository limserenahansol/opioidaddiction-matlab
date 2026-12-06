# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\slow_state_proxies_20261111.py sha256=c6f10618cf1f24117e6dbbf9cc965067155ce0b19b85cc9c347bafcb73099047 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - output PYC\slow_state_proxies_20261111.json
#   - kept: predictors, day types, AUC, inclusion rule (>= 3 pauses), Wilcoxon only when >= 5 mice (so with 4 mice per group the script reports no p, by its own rule)
"""slow_state_proxies_20261111.py (2026-11-11) - lab-feedback answer for slide 71 ("morphine changes the state slowly").
If a slow drug state (building over the session with intake) made mice stop, then on morphine days the time in the session
and the rewards drunk so far should predict which licks start a pause. The earlier check (dig_morphine_link.py,
data_extract/morphine_link_results.json) used a 60-s pause, pooled the groups and counted Active During days as morphine.
This re-runs it on the SAME licks and pause definition as the drug-filter model (pause >= 30 s; morphine days = Post 11-13
+ re-exposure 17-18; water days = Pre 4-5 + withdrawal 14-16; Passive yoked days excluded), per group.
AUC = chance that a lick that starts a pause has a higher predictor value than one that does not (0.5 = no information;
< 0.5 = the opposite direction). Pooled over the group's licks, plus per mouse (median and range; mice as n, Wilcoxon
signed-rank of per-mouse AUC - 0.5, two-sided). Reward rate (the deck's predictor) is shown for comparison.
Writes NEW files in feedback_20261111/ only.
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
assert len(Y) == len(TIME) == len(NREW) == len(sm.Z)
MATCH = np.isin(sm.DAY, [11, 12, 13, 17, 18])
PRED = {"time in session (later)": TIME, "rewards so far (more)": NREW.astype(float), "reward rate (lower)": -sm.Z}
out = {"definition": __doc__, "pooled": {}, "per_mouse": {}}
for g in ("Active", "Passive"):
    for dn, sel0 in (("water days", sm.FREE), ("morphine days", sm.MORD & MATCH)):
        sel = (sm.GRP == g) & sel0
        key = f"{g} | {dn}"
        out["pooled"][key] = {"n_mice": int(len(np.unique(sm.MOUSE[sel]))), "licks": int(sel.sum()), "pauses": int(Y[sel].sum())}
        out["per_mouse"][key] = {}
        for nm, x in PRED.items():
            out["pooled"][key][nm] = round(sm.auc(x[sel], Y[sel]), 3)
            per = []
            for m in np.unique(sm.MOUSE[sel]):
                s = sel & (sm.MOUSE == m)
                if 3 <= Y[s].sum() < s.sum():
                    per.append(sm.auc(x[s], Y[s]))
            per = np.array(per)
            w = wilcoxon(per - 0.5, alternative="two-sided") if len(per) >= 5 else None
            out["per_mouse"][key][nm] = {"n": int(len(per)), "median": round(float(np.median(per)), 3),
                                         "range": [round(float(per.min()), 3), round(float(per.max()), 3)],
                                         "n_above_0.5": int((per > 0.5).sum()),
                                         "wilcoxon_vs_0.5_p": (round(float(w.pvalue), 4) if w is not None else None)}
print(json.dumps(out["pooled"], indent=1))
print(json.dumps(out["per_mouse"], indent=1))
(npth.OUT_C / "slow_state_proxies_20261111.json").write_text(  # PORT 2026-12-01: was HERE
    json.dumps(out, indent=1), encoding="utf-8")
print("saved")
