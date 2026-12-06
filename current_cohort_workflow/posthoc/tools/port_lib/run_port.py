r"""run_port.py - run one post-hoc PORT copy in MATLAB batch mode (2026-12-01, Claude).

usage: python run_port.py ID FUNCTION_NAME PORT_SUBFOLDER [--run WORK_RUN_DIR] [--extra-path DIR ...]
  ID              short id for the log name (e.g. S07_dec2)
  FUNCTION_NAME   the port's function (file name without .m)
  PORT_SUBFOLDER  folder under tools\posthoc\port (e.g. step07_advanced)
  --run           post-hoc work copy of the Step 02 run (default: the newest work_run_* under
                  analysis\posthoc\<today>; never step02_base itself)
Sets POSTHOC_RUNDIR, adds tools\posthoc\port_lib + the port folder (+ extra paths) to the MATLAB path, cds into the
port folder and calls the function. Log: analysis\posthoc\<date>\logs\<ID>.log (stdout + stderr). Exit code = MATLAB's.
Refuses while the behaviour task runs (tools\claude_jobs_guard.ps1 -Mode quiet).
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import time
from datetime import date
from pathlib import Path

P = Path(__file__).resolve().parents[3]
PORT = P / "tools" / "posthoc" / "port"
LIB = P / "tools" / "posthoc" / "port_lib"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("id")
    ap.add_argument("function")
    ap.add_argument("subfolder")
    ap.add_argument("--run")
    ap.add_argument("--extra-path", nargs="*", default=[])
    ap.add_argument("--date", default=date.today().strftime("%Y%m%d"))
    a = ap.parse_args(argv)
    q = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                        str(P / "tools" / "claude_jobs_guard.ps1"), "-Mode", "quiet"], capture_output=True, text=True)
    if q.returncode != 0:
        print("STOP: the behaviour task may be running (claude_jobs_guard -Mode quiet):", q.stdout.strip()[-300:])
        return 3
    base = P / "analysis" / "posthoc" / a.date
    run = (Path(a.run) if a.run else max(base.glob("work_run_*"), key=lambda p: p.name)).resolve()
    assert run.is_dir() and "step02_base" not in str(run), run
    pdir = PORT / a.subfolder
    assert (pdir / f"{a.function}.m").exists(), pdir / f"{a.function}.m"
    first = (pdir / f"{a.function}.m").read_text(encoding="utf-8", errors="replace").split("\n", 1)[0]
    assert first.startswith("% PORT_SOURCE:"), "not a guard port copy"
    logd = base / "logs"
    logd.mkdir(parents=True, exist_ok=True)
    log = logd / f"{a.id}.log"
    paths = [str(LIB), str(pdir)] + [str(Path(x)) for x in a.extra_path]
    cmd = ("setenv('POSTHOC_RUNDIR','%s'); %s cd('%s'); %s;" %
           (str(run), " ".join(f"addpath('{x}');" for x in paths), str(pdir), a.function))
    exe = shutil.which("matlab") or str(next(Path(r"<DRIVE_C>:\Program Files\MATLAB").glob("R*/bin/matlab.exe")))
    t0 = time.time()
    with open(log, "w", encoding="utf-8") as fh:
        fh.write(f"# {a.id}: {a.function} ({a.subfolder}) on {run}\n# {cmd}\n")
        fh.flush()
        rc = subprocess.run([exe, "-batch", cmd], stdout=fh, stderr=subprocess.STDOUT).returncode
    print(f"{a.id}: exit {rc}, {time.time() - t0:.0f} s, log {log}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
