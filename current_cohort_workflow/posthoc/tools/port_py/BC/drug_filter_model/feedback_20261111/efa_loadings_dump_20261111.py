# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\efa_loadings_dump_20261111.py sha256=7211e1a8e24667b07652a7071d503234cbe8ac2d39ed6da4647e283e0b946ee3 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - AR = tools\posthoc\port_py\BC (the ported pipeline_efa.py / prepare_efa.py: features_day_level.csv of the new cohort's work run, written by the MATLAB port S07a); output PYC\efa_loadings_20261111.json
#   - kept: pipeline_efa unchanged (6 PR measures x 3 changes from Pre, RobustScaler, 2-factor quartimax, split-half n // 2 = 4 + 4 random, as the original's 7 + 7), exact Mann-Whitney (4 vs 4: smallest p 0.029)
"""efa_loadings_dump_20261111.py (2026-11-11) - read-only re-run of the slide-33 score pipeline
(<USER_HOME>/behavior_task/autoresearch/pipeline_efa.py, unchanged) to dump its 18 x 2 loadings, per-mouse factor
scores and the composite, plus exact Mann-Whitney tests per factor. Writes feedback_20261111/efa_loadings_20261111.json only.
Run from any folder: python -X utf8 efa_loadings_dump_20261111.py
"""
import contextlib
import io
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # PORT 2026-12-01: drug_filter_model (newcohort_paths.py)
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01
OUTDIR = npth.OUT_C  # PORT 2026-12-01: was this script's folder -> PYC
AR = Path(__file__).resolve().parents[2]  # PORTABLE: was <USER_HOME>\behavior_task\autoresearch; PORT 2026-12-01: = port_py\BC (ported pipeline_efa.py, prepare_efa.py)
os.chdir(AR)
sys.path.insert(0, str(AR))
sys.stdout.reconfigure(encoding="utf-8")
import pipeline_efa  # noqa: E402

buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    r = pipeline_efa.run()
L, S, g, cols, mice = r["loadings"], r["scores"], np.asarray(r["groups"]), r["col_names"], list(r["mice"])
A = g == "Active"
out = {"pipeline": str(AR / "pipeline_efa.py"), "var_explained": float(r["var_explained"]), "stability": float(r["stability"]),
       "quality": float(r["quality_score"]), "loadings": {c: [float(l[0]), float(l[1])] for c, l in zip(cols, L)}, "tests": {},
       "mice": []}
var_k = S.var(0)
wts = var_k / var_k.sum()
comp = wts[0] * S[:, 0] + wts[1] * S[:, 1]
compn = (comp - comp.min()) / (comp.max() - comp.min()) * 100
for k, nm in enumerate(("F1", "F2")):
    u, p = mannwhitneyu(S[A, k], S[~A, k], alternative="two-sided", method="exact")
    out["tests"][nm] = {"U": float(u), "p": float(p), "median_Active": float(np.median(S[A, k])), "median_Passive": float(np.median(S[~A, k]))}
u, p = mannwhitneyu(compn[A], compn[~A], alternative="two-sided", method="exact")
out["tests"]["composite"] = {"U": float(u), "p": float(p), "weights": [float(wts[0]), float(wts[1])]}
for i, m in enumerate(mice):
    out["mice"].append({"mouse": str(m), "group": str(g[i]), "F1": float(S[i, 0]), "F2": float(S[i, 1]), "score_0_100": float(compn[i])})
for blk in ("Post", "Re-exposure", "Withdrawal"):
    ks = [c for c in cols if blk.replace("-", "") in c.replace("-", "") or blk in c]
    out.setdefault("block_summary", {})[blk] = {
        "columns": ks, "F1_range": [min(out["loadings"][c][0] for c in ks), max(out["loadings"][c][0] for c in ks)] if ks else None,
        "F2_range": [min(out["loadings"][c][1] for c in ks), max(out["loadings"][c][1] for c in ks)] if ks else None}
(OUTDIR / "efa_loadings_20261111.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
for c in cols:
    print(f"{c:48s} F1 {out['loadings'][c][0]:+.2f}  F2 {out['loadings'][c][1]:+.2f}")
print(json.dumps(out["tests"], indent=1))
print(json.dumps(out["block_summary"], indent=1))
