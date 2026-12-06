# PORT 2026-12-01: NEW file (not in PP). Runs ported steps the way PP run_python_posthoc.py runs its steps.
r"""run_py_step.py - run ported PP Python steps (block B drug-filter model, block C lab-feedback analyses) for the new
cohort, one log per step. 2026-12-01, Claude.

usage:  tools\.venv_pkg313\Scripts\python.exe -X utf8 run_py_step.py STEP [STEP ...] [--keep-going]
  STEP  B0 B1 B2 B3 B4 A1 C1 C2 C3 C3b C4 C5 C6 C7 C8 C9 C10 C11   (B5 = PI slides pptx: not ported)
        A1 = make_pr_tables.py (PP block A), ported only because C1 reads its pr_breakpoint_phase_means.csv
As PP run_python_posthoc.py: `python -X utf8 SCRIPT` in the script's own folder with PAUSE_S=30, PYTHONIOENCODING=utf-8,
MPLBACKEND=Agg. POSTHOC_RUNDIR (input work run) and POSTHOC_PY_OUTROOT (output root) pass through to newcohort_paths.py.
Log: <output root>\logs\PY<STEP>_<script stem>.log. Refuses while the behaviour task may run (claude_jobs_guard -Mode quiet).
"""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent                     # ...\tools\posthoc\port_py\BC
DF = HERE / "drug_filter_model"
FB = DF / "feedback_20261111"
PROJECT = HERE.parents[3]
STEPS = {  # id: (folder, script) - same ids and order as PP run_python_posthoc.py
    "B0": (DF, "extract_events.py"), "B1": (DF, "drug_filter.py"), "B2": (DF, "drug_filter_stats.py"),
    "B3": (DF, "craving_tests.py"), "B4": (DF, "make_model_talk_figs.py"), "A1": (HERE / "pr_tables", "make_pr_tables.py"),
    "C1": (FB, "breakpoint_2d_20261111.py"), "C2": (FB, "drug_filter_by_phase_20261111.py"),
    "C3": (FB, "slow_state_proxies_20261111.py"), "C3b": (FB, "slow_state_paired_20261111.py"),
    "C4": (FB, "stop_profile_20261111.py"), "C5": (FB, "reward_filter_4phase_20261112.py"),
    "C6": (FB, "reward_filter_active_during_20261112.py"), "C7": (FB, "efa_loadings_dump_20261111.py"),
    "C8": (FB, "efa_nfactors_check_20261111.py"), "C9": (FB, "make_feedback_figs_20261111.py"),
    "C10": (FB, "make_feedback_figs_v2_20261111.py"), "C11": (FB, "make_feedback_figs_v3_20261112.py"),
}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("steps", nargs="+")
    ap.add_argument("--keep-going", action="store_true")
    a = ap.parse_args(argv)
    q = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                        str(PROJECT / "tools" / "claude_jobs_guard.ps1"), "-Mode", "quiet"], capture_output=True, text=True)
    if q.returncode != 0:
        print("STOP: the behaviour task may be running (claude_jobs_guard -Mode quiet):", q.stdout.strip()[-300:])
        return 3
    out_root = Path(os.environ.get("POSTHOC_PY_OUTROOT") or PROJECT / "analysis" / "posthoc" / "20261201")
    logs = out_root / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PAUSE_S="30", PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    rc_all = 0
    for sid in a.steps:
        folder, script = STEPS[sid]
        log = logs / f"PY{sid}_{Path(script).stem}.log"
        t0 = time.time()
        with open(log, "w", encoding="utf-8") as lf:
            lf.write(f"# PY{sid}: {folder / script}\n# input run: {os.environ.get('POSTHOC_RUNDIR') or 'default (newcohort_paths.py)'}"
                     f"; output root: {out_root}\n")
            lf.flush()
            rc = subprocess.run([sys.executable, "-X", "utf8", script], cwd=folder, env=env, stdout=lf,
                                stderr=subprocess.STDOUT).returncode
        dt = time.time() - t0
        print(f"PY{sid} {script}: {'ok' if rc == 0 else 'FAILED (exit %d)' % rc}  {dt / 60:5.2f} min  log {log}", flush=True)
        rc_all = rc_all or rc
        if rc and not a.keep_going:
            break
    return rc_all


if __name__ == "__main__":
    sys.exit(main())
