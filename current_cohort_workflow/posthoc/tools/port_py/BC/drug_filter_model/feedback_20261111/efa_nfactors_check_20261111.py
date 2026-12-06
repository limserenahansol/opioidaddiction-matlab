# PORT_SOURCE: python\autoresearch\drug_filter_model\feedback_20261111\efa_nfactors_check_20261111.py sha256=96715a2a7578a650f7e920f6ee2ea855da877580ed75f575387486555ff5f72e (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - AR = tools\posthoc\port_py\BC (ported prepare_efa.py); output PYC\efa_nfactors_check_20261111.json
#   - kept: 1 / 2 / 3 factors, evaluate_stability n_splits 200 (random halves n // 2 = 4 + 4)
"""efa_nfactors_check_20261111.py (2026-11-11) - like-for-like check of 'why two factors': the slide-33 score inputs
(pipeline_efa.py: 6 PR measures x 3 changes from Pre, RobustScaler, FactorAnalysis quartimax), refitted with 1, 2 and 3
factors, split-half stability from the pipeline's own evaluate_stability (n_splits = 200), variance explained as in the
pipeline. Read-only re-use of the pipeline code (nothing in behavior_task/autoresearch is written).
Writes feedback_20261111/efa_nfactors_check_20261111.json only.
"""
import contextlib
import io
import json
import os
import sys
from pathlib import Path

import numpy as np
from sklearn.decomposition import FactorAnalysis
from sklearn.preprocessing import RobustScaler

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # PORT 2026-12-01: drug_filter_model (newcohort_paths.py)
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01
OUTDIR = npth.OUT_C  # PORT 2026-12-01: was this script's folder -> PYC
AR = Path(__file__).resolve().parents[2]  # PORTABLE: was <USER_HOME>\behavior_task\autoresearch; PORT 2026-12-01: = port_py\BC (ported pipeline_efa.py, prepare_efa.py)
os.chdir(AR)
sys.path.insert(0, str(AR))
sys.stdout.reconfigure(encoding="utf-8")
from prepare_efa import evaluate_stability, load_mouse_level_data  # noqa: E402

features = ["RequirementLast", "lick_freq_per_min", "bout_n", "rew_n", "rew_freq_per_min", "Requirement_speed_per_min"]
delta_pairs = [("Post", "Pre"), ("Re-exposure", "Pre"), ("Withdrawal", "Pre")]
with contextlib.redirect_stdout(io.StringIO()):
    X_raw, mice, groups, cols = load_mouse_level_data(features=features, delta_pairs=delta_pairs)
keep = np.mean(np.isnan(X_raw), axis=0) < 0.5
X = X_raw[:, keep].copy()
for j in range(X.shape[1]):
    m = np.isnan(X[:, j])
    if m.any():
        X[m, j] = np.nanmedian(X[:, j])
Xs = RobustScaler().fit_transform(X)
out = {}
for k in (1, 2, 3):
    def lf(Xsub, k=k):
        f = FactorAnalysis(n_components=k, rotation="quartimax" if k > 1 else None, random_state=42)
        f.fit(Xsub)
        return f.components_.T
    fa = FactorAnalysis(n_components=k, rotation="quartimax" if k > 1 else None, random_state=42).fit(Xs)
    var = float(np.sum(fa.components_ ** 2) / np.sum(np.var(Xs, axis=0)))
    with contextlib.redirect_stdout(io.StringIO()):
        stab, sd, _ = evaluate_stability(lf, Xs, n_splits=200)
    out[str(k)] = {"stability": round(float(stab), 3), "stability_sd": round(float(sd), 3), "var_explained": round(var, 3)}
    print(k, "factors:", out[str(k)])
(OUTDIR / "efa_nfactors_check_20261111.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
