r"""run_final.py - FINAL run of every post-hoc port on the day-18 Step 02 run (2026-12-02, Claude).

Work run: analysis\posthoc\20261201\final\work_run_032 (a COPY of step02_base\...\run_032: days 1-18, 144 sessions,
8 mice). Every MATLAB port runs through run_port.py (logs analysis\posthoc\20261201\final\logs\<ID>.log), the Python
blocks B / A / C through tools\posthoc\port_py\BC\run_py_step.py (POSTHOC_PY_OUTROOT = ...\final, logs ...\final\logs).
The ports and their order / dependencies are the agents' runs\*.csv (tested on work_run_031 with the P09 mask).
Up to 4 MATLAB jobs at a time. S04 stops at the original's do_rhythm_block bug (as for the previous cohort) after its
per-trial / per-session tables are written: that exit 1 is expected when per_trial_features.csv exists.
usage: python run_final.py [--only ID ...] [--skip-python]
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

P = Path(__file__).resolve().parents[3]
LIB = P / "tools" / "posthoc" / "port_lib"
FINAL = P / "analysis" / "posthoc" / "20261201" / "final"
RUN = FINAL / "work_run_032"
PY = P / "tools" / ".venv" / "Scripts" / "python.exe"
PY313 = P / "tools" / ".venv_pkg313" / "Scripts" / "python.exe"
S08_HELPERS = P / "tools" / "opioidaddiction-matlab" / "step08_pr_trajectory_downstream"
S08_PORT = P / "tools" / "posthoc" / "port" / "step08_pr_trajectory_downstream"

JOBS = {   # id: (function, subfolder, extra_path, depends_on)
    "S07_dec2": ("analyze_passive_active_dashboard_dec2", "step07_advanced", [], []),
    "S01b": ("make_tst_hot_tail_simple_new", "step01_manual_assays", [], []),
    "S05_stat": ("make_longitudinal_plotsall_statistic_NEWCOHORT_2026", "step05_qc_and_longitudinal", [], []),
    "S05_csvdec": ("make_stats_only_from_csv_dec", "step05_qc_and_longitudinal", [], []),
    "S05_QCfinal": ("make_longitudinal_QC_and_requested_analyses_NEWCOHORT_FINAL", "step07_advanced", [], []),
    "S03_motiv": ("run_motivation_analysis_new", "step03_motivation", [], []),
    "S03_extras": ("motivation_extras_independent_new", "step03_motivation", [], []),
    "S06_dashnew": ("analyze_passive_active_dashboardnew_dec", "step06_visualization", [], []),
    "S06_raster": ("analyze_PR_pupil_pairs_rasternew", "step06_visualization", [], []),
    "S04_lickmega": ("run_lick_mega_pipeline_new", "step04_lick", [], []),
    "S07d_straub": ("compute_straub_tail_only_v1", "step07_advanced", [], []),
    "S07e_pupil": ("analyze_pupil_event_locked_REVISED", "step07_advanced", [], []),
    "S07a_modules": ("analyze_modules_5_to_11_new", "step07_advanced", [], ["S07_dec2"]),
    "S07_advanced": ("analyze_advanced_pipeline", "step07_advanced", [], ["S07_dec2"]),
    "S07b_EFA": ("compute_addiction_index_EFA_mousefit_projectDays_v3", "step07_advanced", [], ["S07_dec2"]),
    "S07c_EFAscore": ("analyze_addiction_score_efa_mousefit", "step07_advanced", [], ["S07_dec2"]),
    "S07d_nonmov": ("compute_straub_nonmoving_only_v1", "step07_advanced", [], ["S07d_straub"]),
    "S08": ("run_pr_licking_full_analysis", "step08_pr_trajectory_downstream", [str(S08_HELPERS)], ["S04_lickmega"]),
    "S10": ("run_step10_pr_lick_trajectory_phenotype", "step10_pr_licking_trajectory_phenotype", [str(S08_PORT)], ["S08"]),
}
PY_STEPS = ["B0", "B1", "B2", "B3", "B4", "A1", "C1", "C2", "C3", "C3b", "C4", "C5", "C6", "C7", "C8", "C9", "C10", "C11"]


def run_job(jid):
    fn, sub, extra, _ = JOBS[jid]
    if jid == "S08":                                  # the guard check before Step 08 (P19: no other cohort's cache)
        g = subprocess.run([str(PY313), "-X", "utf8", str(P / "tools" / "posthoc" / "posthoc_guard.py"), "step08-cache",
                            "--outdir", str(FINAL / "S08"), "--site", str(RUN)], capture_output=True, text=True)
        print(g.stdout.strip()[-600:], flush=True)
        if g.returncode == 2:
            return jid, 99, 0.0
    cmd = [str(PY), str(LIB / "run_port.py"), jid, fn, sub, "--run", str(RUN), "--date", "20261201/final"]
    if extra:
        cmd += ["--extra-path", *extra]
    t0 = time.time()
    rc = subprocess.run(cmd).returncode
    if jid == "S04_lickmega" and rc == 1 and (RUN / "figs" / "lick_MEGA" / "per_trial_features.csv").exists():
        rc = 0                                        # expected stop at the original's bug, after the tables
    return jid, rc, (time.time() - t0) / 60


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--skip-python", action="store_true")
    a = ap.parse_args(argv)
    assert RUN.is_dir() and (RUN / "ALL_mice_longitudinal.csv").exists(), RUN
    todo = list(a.only) if a.only else list(JOBS)
    done, status = set(), {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {}
        while len(done) < len(todo):
            for j in todo:
                if j in futs or j in done:
                    continue
                deps = [d for d in JOBS[j][3] if d in todo]
                if all(d in done and status.get(d) == 0 for d in deps):
                    futs[j] = ex.submit(run_job, j)
                elif any(d in done and status.get(d) != 0 for d in deps):
                    done.add(j); status[j] = -1
                    print(f"SKIP {j}: a dependency failed", flush=True)
            for j, f in list(futs.items()):
                if j not in done and f.done():
                    jid, rc, mins = f.result()
                    done.add(jid); status[jid] = rc
                    print(f"{jid}: exit {rc} ({mins:.1f} min)", flush=True)
            time.sleep(5)
    if not a.skip_python and not a.only:
        env = dict(os.environ, POSTHOC_RUNDIR=str(RUN), POSTHOC_PY_OUTROOT=str(FINAL))
        rc = subprocess.run([str(PY313), "-X", "utf8", str(P / "tools" / "posthoc" / "port_py" / "BC" / "run_py_step.py"),
                             *PY_STEPS, "--keep-going"], env=env).returncode
        status["PY_B_A_C"] = rc
    print("SUMMARY", status, flush=True)
    return 0 if all(v == 0 for v in status.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
