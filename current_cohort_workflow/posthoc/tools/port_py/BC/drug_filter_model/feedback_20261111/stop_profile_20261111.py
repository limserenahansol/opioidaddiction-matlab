# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\stop_profile_20261111.py sha256=c5b075c771e844e3807146b37db6f30b637af1f316f1d65f7fe427befb1a8218 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - output PYC\stop_profile_20261111.json
#   - kept: thirds of the session time / of the session's rewards, >= 30 licks per bin, Wilcoxon paired by mouse
"""stop_profile_20261111.py (2026-11-11) - the 'slow drug state' check in plain units, for the easy v2 slides.
Same licks and pause definition as the drug-filter model (pause >= 30 s; morphine days 11-13 + 17-18; water days 4-5 + 14-16;
Passive yoked days excluded). For each mouse and day type: stops per 100 licks
  (a) by part of the session: first / middle / last third of the session time (sessions are ~15 min), and
  (b) by drinks so far: licks after the first / middle / last third of that session's rewards (rank within the session).
If a drug state that builds up over the session made mice stop, the last third should rise MORE on morphine days than on
water days. 'Late rise' = last third minus first third, per mouse; water vs morphine compared with a Wilcoxon signed-rank
test (two-sided, paired by mouse). Writes NEW files in feedback_20261111/ only.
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
DUR = np.concatenate([np.full(len(sm.SESS[k]["L"]), sm.SESS[k]["T"]) for k in KEYS])
NR = np.concatenate([np.searchsorted(sm.SESS[k]["R"], sm.SESS[k]["L"], side="right") for k in KEYS]).astype(float)
NTOT = np.concatenate([np.full(len(sm.SESS[k]["L"]), len(sm.SESS[k]["R"])) for k in KEYS]).astype(float)
assert len(Y) == len(TIME) == len(sm.Z)
MATCH = np.isin(sm.DAY, [11, 12, 13, 17, 18])
durs = sorted({round(sm.SESS[k]["T"]) for k in KEYS})
print("session durations (s):", durs[:5], "...", durs[-5:], "| n sessions", len(KEYS))
TBIN = np.minimum((TIME / DUR * 3).astype(int), 2)                  # thirds of the session time
RBIN = np.minimum((NR / np.maximum(NTOT, 1) * 3).astype(int), 2)    # thirds of the session's drinks so far
out = {"definition": __doc__, "durations_s": durs, "profiles": {}, "late_rise": {}}
for proxy, B in (("time", TBIN), ("drinks", RBIN)):
    for g in ("Active", "Passive"):
        per = {}
        for dn, sel0 in (("water", sm.FREE), ("morphine", sm.MORD & MATCH)):
            sel = (sm.GRP == g) & sel0
            rows = {}
            for m in np.unique(sm.MOUSE[sel]):
                s = sel & (sm.MOUSE == m)
                rows[str(m)] = [float(100 * Y[s & (B == b)].mean()) if (s & (B == b)).sum() >= 30 else None for b in range(3)]
            per[dn] = rows
            vals = np.array([v for v in rows.values() if None not in v])
            out["profiles"][f"{proxy}|{g}|{dn}"] = {"n_mice": int(len(vals)), "mean": vals.mean(0).round(3).tolist(),
                                                     "sem": (vals.std(0, ddof=1) / np.sqrt(len(vals))).round(3).tolist(),
                                                     "per_mouse": rows}
        ms = sorted(m for m in per["water"] if m in per["morphine"] and None not in per["water"][m] and None not in per["morphine"][m])
        rw = np.array([per["water"][m][2] - per["water"][m][0] for m in ms])
        rm = np.array([per["morphine"][m][2] - per["morphine"][m][0] for m in ms])
        w = wilcoxon(rw, rm, alternative="two-sided")
        out["late_rise"][f"{proxy}|{g}"] = {"n": len(ms), "median_water": round(float(np.median(rw)), 2),
                                            "median_morphine": round(float(np.median(rm)), 2),
                                            "n_smaller_on_morphine": int((rm < rw).sum()), "W": float(w.statistic),
                                            "p": round(float(w.pvalue), 4), "test": "Wilcoxon signed-rank, two-sided, paired by mouse"}
        print(proxy, g, "water", out["profiles"][f"{proxy}|{g}|water"]["mean"], "morphine",
              out["profiles"][f"{proxy}|{g}|morphine"]["mean"], "| late rise", out["late_rise"][f"{proxy}|{g}"])
(npth.OUT_C / "stop_profile_20261111.json").write_text(  # PORT 2026-12-01: was HERE
    json.dumps(out, indent=1), encoding="utf-8")
print("saved")
