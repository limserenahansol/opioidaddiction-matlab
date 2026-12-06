# PORT 2026-12-01: NEW file (not in PP; made 2026-12-02 by agent F). Runs the ported PP block-D steps the way PP
# run_python_posthoc.py runs its steps.
r"""run_py_d.py - run the ported PP block-D Python steps (python\autoresearch: decoders, EFA addiction score,
cross-generalisation, pupil, surrogate-day triage) + the new held-out / permutation analyses, one log per step.

usage:  tools\.venv_pkg313\Scripts\python.exe -X utf8 tools\posthoc\port_py\D\run_py_d.py STEP [STEP ...] [--keep-going]
        STEP = an id below, or 'all' (= every port step D0-D13, then F1-F3)
  D0  cache_longitudinal.py              one-time column cache of ALL_mice_longitudinal.csv (pupil steps)
  D1  extract_pupil_feature.py           pupil reward peak per session               (PP D1)
  D2  run_all_classifiers.py             decoders period / substance / group, LOMO   (PP D2)
  D3  run_all_classifiers_with_pupil.py  the same + pupil_reward_peak                (PP D3)
  D4  visualize_decoder.py               decoder figures                             (PP D4)
  D4b visualize_group_by_period.py       group decoder by period
  D4c compare_results.py                 experiment log table (LLM loop log; none for this cohort)
  D4d pipeline.py                        'Experiment #8' period pipeline (prints METRIC lines)
  D5  pipeline_efa.py                    EFA addiction index                         (PP D5)
  D6  visualize_efa.py                   EFA figures                                 (PP D6)
  D6b visualize_efa_pharm.py             EFA + pharmacology figures
  D7  generate_addiction_score.py        addiction score per mouse                   (PP D7)
  D7b generate_addiction_trajectory.py   daily addiction score
  D8  run_cross_generalization.py        cross-condition generalisation A-E          (PP D8)
  D9  compare_with_pupil.py              with vs without pupil                       (PP D9)
  D10 generate_pupil_trajectory.py       pupil_mean across days
  D11 generate_pupil_timecourse.py       within-session pupil (10-s bins)
  D12 generate_pupil_event_locked.py     reward- and lick-bout-locked pupil (P09: no Passive days 6-10 lick traces)
  D13 behavior_surrogate_day_triage.py   surrogate-day triage (defaults: 80 shuffles, RF)
  F1  decoder_permutation_fx.py          NEW: permutation tests of the LOMO decoders + shortcut ablation (N13, D06)
  F2  efa_split_half_fx10.py             NEW: FX10 split-half stability for 8 mice (all 35 / group-balanced 4+4)
  F3  heldout_N12_N13_FX03.py            NEW: held-out tests (previous-cohort models on the new mice)
Env (passed through; see newcohort_paths_d.py): POSTHOC_FEATURES_CSV or POSTHOC_RUNDIR (input), POSTHOC_LONG_CSV,
POSTHOC_PYD_OUT (output root, default analysis\posthoc\20261201\PYD), POSTHOC_COHORT (new | prev), POSTHOC_PUPIL_TIME.
As PP: `python -X utf8 SCRIPT` in this folder with PAUSE_S=30, PYTHONIOENCODING=utf-8, MPLBACKEND=Agg.
Log: analysis\posthoc\20261201\logs\PYD[prev_]<STEP>_<script stem>.log. Refuses while the behaviour task may run.
"""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent                     # ...\tools\posthoc\port_py\D
PROJECT = HERE.parents[3]
LOGS = PROJECT / "analysis" / "posthoc" / "20261201" / "logs"
STEPS = [  # id, script, extra args
    ("D0", "cache_longitudinal.py", []), ("D1", "extract_pupil_feature.py", []),
    ("D2", "run_all_classifiers.py", []), ("D3", "run_all_classifiers_with_pupil.py", []),
    ("D4", "visualize_decoder.py", []), ("D4b", "visualize_group_by_period.py", []),
    ("D4c", "compare_results.py", []), ("D4d", "pipeline.py", []),
    ("D5", "pipeline_efa.py", []), ("D6", "visualize_efa.py", []), ("D6b", "visualize_efa_pharm.py", []),
    ("D7", "generate_addiction_score.py", []), ("D7b", "generate_addiction_trajectory.py", []),
    ("D8", "run_cross_generalization.py", []), ("D9", "compare_with_pupil.py", []),
    ("D10", "generate_pupil_trajectory.py", []), ("D11", "generate_pupil_timecourse.py", []),
    ("D12", "generate_pupil_event_locked.py", []), ("D13", "behavior_surrogate_day_triage.py", []),
    ("F1", "decoder_permutation_fx.py", []), ("F2", "efa_split_half_fx10.py", []),
    ("F3", "heldout_N12_N13_FX03.py", []),
]
BY_ID = {s[0].upper(): s for s in STEPS}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("steps", nargs="+")
    ap.add_argument("--keep-going", action="store_true")
    ap.add_argument("--args", default="", help="extra arguments for a single step (quoted)")
    a = ap.parse_args(argv)
    q = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                        str(PROJECT / "tools" / "claude_jobs_guard.ps1"), "-Mode", "quiet"], capture_output=True, text=True)
    if q.returncode != 0:
        print("STOP: the behaviour task may be running (claude_jobs_guard -Mode quiet):", q.stdout.strip()[-300:])
        return 3
    ids = [s[0] for s in STEPS] if [x.lower() for x in a.steps] == ["all"] else [x.upper() for x in a.steps]
    bad = [i for i in ids if i not in BY_ID]
    if bad:
        print(f"unknown step(s) {bad}; see --help")
        return 1
    LOGS.mkdir(parents=True, exist_ok=True)
    tag = "prev_" if (os.environ.get("POSTHOC_COHORT") or "new").lower() == "prev" else ""
    env = dict(os.environ, PAUSE_S="30", PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    rc_all = 0
    for sid in ids:
        _, script, extra = BY_ID[sid]
        extra = extra + (a.args.split() if a.args and len(ids) == 1 else [])
        log = LOGS / f"PYD{tag}{sid}_{Path(script).stem}.log"
        t0 = time.time()
        with open(log, "w", encoding="utf-8") as lf:
            lf.write(f"# PYD {sid}: {HERE / script} {' '.join(extra)}\n# env: " + "; ".join(
                f"{k}={os.environ[k]}" for k in sorted(os.environ) if k.startswith("POSTHOC_")) + "\n")
            lf.flush()
            rc = subprocess.run([sys.executable, "-X", "utf8", script] + extra, cwd=HERE, env=env, stdout=lf,
                                stderr=subprocess.STDOUT).returncode
        dt = time.time() - t0
        print(f"PYD{tag}{sid} {script}: {'ok' if rc == 0 else 'FAILED (exit %d)' % rc}  {dt / 60:5.2f} min  log {log}",
              flush=True)
        rc_all = rc_all or rc
        if rc and not a.keep_going:
            break
    return rc_all


if __name__ == "__main__":
    sys.exit(main())
