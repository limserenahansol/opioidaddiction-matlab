# PORT 2026-12-02 (agent J): NEW helper. One line per analysis to tools\posthoc\port_lib\runs\J.csv (PORT_RULES How 5).
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "fx"))
import fxd_common as C  # noqa: E402

PY = r"tools\.venv\Scripts\python.exe -X utf8"
PY13 = r"tools\.venv_pkg313\Scripts\python.exe -X utf8"
J = r"tools\posthoc\port_py\J"
O = r"analysis\posthoc\20261201\PREV_new_methods"
L = [
    (300, "J_prep", "j_prep.py", J, f"{PY} j_prep.py (cwd = J; --rebuild re-reads the frame table)",
     "PrevCohort archive ALL_mice_longitudinal.csv (one pass) + session_summary; I13_preregistered\\data (cohort previous); "
     "analysis\\prev_cohort tables", 0.25, "ok (all source checks agree: rewards 243/243, RL 179/179, LD-FS 203/203, pupil 243/243)",
     f"{O}\\data (master_prev, licks_py_prev, licks_fs_prev, rewards_*_prev, frame_session_summary, mouse_day_long_prev, "
     "source_checks); frame cache in the session scratchpad"),
    (301, "J_E_build", "_make_explore_prev.py", J, f"{PY} _make_explore_prev.py", "tools\\exploratory\\explore_days1to18.py (agent H, read only)",
     0.01, "ok (copy, then change; diff in J\\explore_prev.PORT_DIFF.txt)", f"{J}\\explore_prev.py"),
    (310, "E1-E7_prev", "explore_prev.py", J, f"{PY} explore_prev.py [--only E1,...]", "J_prep; J_E_build", 0.8,
     "ok (EXPLORATORY; E4 partial: no per-frame hot-plate hand scores on this PC)",
     f"{O}\\E1_pr_licks .. E7_pupil_glm (csv, png, README each), E3_lick_clusters\\LD-FS_sensitivity, results_E1-E7.json"),
    (320, "FX01_prev_jobs", "fx_jobs.py", J + "\\fx", f"{PY13} fx_jobs.py", "J_prep", 0.12, "ok (13 jobs)",
     f"{O}\\data\\lmm_jobs.csv, lmm_data.csv, mouse_phase_all.csv, mouse_tests_all.csv"),
    (321, "FX01_prev_lmm", "fx_lmm_batch.m", J + "\\fx",
     f"matlab -batch \"addpath('<J>\\fx'); fx_lmm_batch('<O>\\data\\lmm_jobs.csv','<O>\\data\\lmm_data.csv','<O>\\data\\lmm')\"",
     "FX01_prev_jobs", 0.75, "ok (MATLAB R2026b fitlme REML, Satterthwaite; byte copy of G's function)", f"{O}\\data\\lmm\\*.csv"),
    (322, "FX01_prev", "fx_assemble.py", J + "\\fx", f"{PY13} fx_assemble.py", "FX01_prev_lmm", 0.1, "ok",
     f"{O}\\FX01 (csv, png, README)"),
    (330, "D07_prev", "d07_day11.py", J + "\\fx", f"{PY13} d07_day11.py", "J_prep", 0.1, "ok", f"{O}\\D07 (csv, png, README)"),
    (340, "D_verify_prev", "dfx_run.py verify", J + "\\dfx", f"{PY13} dfx_run.py verify",
     "PP run009_events.pkl + the PUBLISHED drug_filter.json / drug_filter_stats.json", 0.05,
     "ok (max |J - published| = 3.3e-16 over 92 numbers; counts = Nov deck N08)", f"{O}\\D_common\\verify_against_E.csv, counts_base.csv"),
    (341, "D01-D05_prev", "dfx_run.py D01 D02 D03 D04 D05", J + "\\dfx", f"{PY13} dfx_run.py D01 D02 D03 D04 D05",
     "D_verify_prev", 0.0, "see log", f"{O}\\D01 .. D05, D_common\\dfx_run_D01-D05.log"),
    (342, "D_window780_prev", "make_events_780.py; dfx_run.py base", J + "\\dfx",
     f"{PY13} make_events_780.py; set J_EVENTS=<scratch>\\J_cache\\run009_events_780s.pkl J_OUT_ROOT={O}\\D_common\\window780; "
     f"{PY13} dfx_run.py base", "D_verify_prev", 1.5, "ok (window sensitivity)", f"{O}\\D_common\\window780\\D_base"),
    (350, "SIDE_BY_SIDE", "side_by_side.py", J, f"{PY13} side_by_side.py",
     "E1-E7_prev; FX01_prev; D01-D05_prev; D07_prev; new cohort analysis\\exploratory\\20261202 + FXD", 0.1, "ok",
     f"{O}\\SIDE_BY_SIDE (side_by_side_new_vs_prev.csv, side_by_side_direction_summary.csv, png, README)"),
]
if __name__ == "__main__":
    mins = {a.split("=")[0]: float(a.split("=")[1]) for a in sys.argv[1:] if "=" in a}
    for order, rid, fn, sub, extra, dep, m, status, outs in L:
        if rid in mins:
            m = mins[rid]
        C.write_runs_line(order, rid, fn, sub, dep, m, status, outs, extra_path=extra)
    print("wrote", len(L), "lines to tools\\posthoc\\port_lib\\runs\\J.csv")
