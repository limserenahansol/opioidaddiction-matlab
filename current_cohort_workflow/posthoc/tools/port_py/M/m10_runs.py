# PORT 2026-12-02 (agent M): NEW helper - writes the run lines of the multivariate / drug-filter steps to runs\M.csv.
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import m_common as C  # noqa: E402

PY313 = r"tools\.venv_pkg313\Scripts\python.exe -X utf8"
PYM = r"tools\.venv_mrpe\Scripts\python.exe -X utf8"
C.runs_line(6.1, "C02_MV_efa", "m05_mv.py --parts efa", "features_day_level.csv of both cohorts (P09 both)", 0.12,
            "ok (prev fit = BT scores exactly, new fit = D7 exactly; pooled 22 + LOMO + cohort-scaled + split-half)",
            r"COMBINED\C02_multivariate\EFA_pooled_scores.csv, EFA_pooled_tests.csv, EFA_loadings_prev_new_pooled.csv, EFA_pooled_results.json",
            extra_path=f"{PY313} m05_mv.py --parts efa")
C.runs_line(6.2, "C02_MV_pooled_reverse", "m05_mv.py --parts pooled reverse", "C02_MV_efa", 1.7,
            "ok (24 pooled LOMO decoders; new -> previous held-out EFA / decoders / k-means)",
            r"COMBINED\C02_multivariate\pooled_LOMO_decoders.csv, pooled_LOMO_group_per_mouse.csv, REV_*.csv, REV_results.json",
            extra_path=f"{PY313} m05_mv.py --parts pooled reverse --jobs 20")
C.runs_line(6.3, "C02_MV_perm", "m05_mv.py --parts perm", "C02_MV_pooled_reverse", float(sys.argv[1]) if len(sys.argv) > 1 else 0.0,
            "ok (group: 200 within-cohort relabellings x 4 variants x raw / cohort-z, full 22-fold refits; period / substance: 100 block relabellings)",
            r"COMBINED\C02_multivariate\pooled_LOMO_permutation.csv, pooled_LOMO_permutation_nulls.json",
            extra_path=f"{PY313} m05_mv.py --parts perm --jobs 18 --n-perm 200")
C.runs_line(6.35, "C02_MV_cohort_check", "m05c_cohort_check.py", "C02_MV_pooled_reverse", 0.5,
            "ok (cohort decodable from the features: raw 0.86 / 0.85, cohort-z 0.78 / 0.88; all / no_shortcuts)",
            r"COMBINED\C02_multivariate\pooled_LOMO_cohort_decodability.csv", extra_path=f"{PY313} m05c_cohort_check.py")
C.runs_line(6.4, "C02_MV_report", "m07_mv_report.py", "C02_MV_perm; agent F PYD\\heldout + permutation_fx (read only)", 0.05, "ok",
            r"COMBINED\C02_multivariate\C02_side_by_side_decoders.csv, C02_decoders.png, C02_EFA.png, README.md",
            extra_path=f"{PYM} m07_mv_report.py")
C.runs_line(7.1, "C02_drugfilter", "m06_drugfilter.py (+ m06_df_lib.py)", "events: PP run009_events.pkl; final\\PYB\\data\\events_work_run_032.pkl", 2.4,
            "ok (both cohorts cut to 780 s; previous = J window780 exactly (1e-16); 400 stratified bootstrap draws; LOMO in group)",
            r"COMBINED\C02_drugfilter\DF_*.csv, DF_bootstrap.npz, DF_drug_filters.png",
            extra_path=f"{PY313} m06_drugfilter.py --n-boot 400 --jobs 12")
C.runs_line(7.2, "C02_drugfilter_report", "m06b_df_report.py", "C02_drugfilter", 0.01, "ok", r"COMBINED\C02_drugfilter\README.md",
            extra_path=f"{PYM} m06b_df_report.py")
print("runs ok")
