#!/usr/bin/env python
r"""Post-hoc guard for the new cohort (9669m / 9670f). Made 2026-11-18 because the user asked to "correct" the places
where the old pipeline can silently go wrong (POSTHOC_ANALYSIS_PLAN.md P17 / P19):

  1. analyze_advanced_pipeline.m: the repo / GitHub copy (4,849 lines) is OLDER than the archive A / PP / BT copy
     (5,167 lines: ANCOVA, Fisher z, Pre x Group). Also, the portable runner's S04 calls the OLD lick MEGA.
     -> `pins` checks every copy by sha256 (script_pins.csv), and `pins --check FILE` refuses the old copies.
        `port-copy` makes a new-cohort port copy only from the pinned copy and stamps where it came from.
  2. PP make_pr_tables.py silently uses the previous cohort's reference_step10_pr_licking_mouse_by_day.csv when the
     Step 10 table is missing. It also writes into PP\data\derived, where the previous cohort's results are.
     -> `pr-tables` needs the new cohort's Step 10 table by path and never falls back. It writes to a new-cohort
        folder and checks that every output holds exactly the cohort_manifest.csv mice.
  3. Step 08: SKIP_ENRICH_IF_CACHED = true silently reuses output_full\per_trial_enriched_step08.csv, which can
     belong to the other cohort or to an older run. Its OVERRIDE_RUN (<DRIVE_K>:\...\run_009) does not exist on this PC,
     so pr_step08_locate_data falls back to the newest run_* by date.
     -> `step08-cache` lists every cached Step 08 output with the mice in it and STOPs on foreign or unknown ones.
        Its `--outdir` must be a new empty folder per run. `run` (also used by the other commands) needs the run
        by name.

Paths: everything is found from this file's own place (the project root is two folders up), so the project can move
(user, 2026-11-18: "please use local drive not one drive"). A, PP and BT lie outside the project. Their places come
from external_roots.csv, each a path relative to the project root or a %VARIABLE%; no absolute path is typed in.

The guard only READS the original pipeline code and data (repo R, archive A, portable PP, BT) and never edits, moves
or deletes anything there. It writes only three things:
  - its log, analysis\posthoc_plan\guard_log.csv;
  - the new-cohort output folder it is given;
  - port copies made with `port-copy`.

Run with  P\tools\.venv_pkg313\Scripts\python.exe -X utf8 P\tools\posthoc\posthoc_guard.py [--note TEXT] COMMAND ...
  pins                                   verify every pinned copy (script_pins.csv) and every port copy in .\port
  pins --check FILE [FILE ...]           is FILE a right copy (a pinned original, or a port stamped from one)?
  port-copy SCRIPT DEST                  copy the pinned 'use' copy of SCRIPT to DEST, adding 1 PORT_SOURCE line
  run --run run_0NN                      the run is named and holds exactly the cohort_manifest.csv mice
  pr-tables --run run_0NN --step10 FILE [--out DIR] [--dry]
                                         make_pr_tables.py on new-cohort inputs only, into a new-cohort folder
  step08-cache [--run run_0NN] [--outdir DIR] [--site DIR ...]
                                         cached Step 08 outputs and their mice; checks before a Step 08 run
Exit code: 0 = OK, 2 = STOP (read the STOP lines), 1 = wrong usage.
"""
import argparse
import csv
import datetime as dt
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent                 # <project root>\tools\posthoc
P = HERE.parents[1]                                     # the project root, found from this file (no path typed in)
EXTERNAL = HERE / "external_roots.csv"                  # where the previous-cohort code folders A, PP and BT are


def resolve_roots():
    """Original code folders (read only). R is inside the project. A, PP and BT are outside it. Their places come
    from external_roots.csv: each candidate is a path relative to the project root, or uses a %VARIABLE%. For each
    folder the first candidate that exists is used."""
    roots, tried = {"R": P / "tools" / "opioidaddiction-matlab"}, {}
    with EXTERNAL.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key, raw = row["key"].strip(), row["candidate"].strip()
            cand = os.path.expandvars(raw)
            tried.setdefault(key, [])
            if "%" in cand:                                  # the variable is not set on this PC
                tried[key].append(f"{raw} (variable not set)")
                continue
            p = Path(cand) if Path(cand).is_absolute() else (P / cand).resolve()
            tried[key].append(str(p))
            if key not in roots and p.is_dir():
                roots[key] = p
    return roots, tried


ROOTS, ROOTS_TRIED = resolve_roots()


def under(key, *parts):
    """A path inside an original code folder, or None when that folder was not found."""
    base = ROOTS.get(key)
    return base.joinpath(*parts) if base is not None else None


PINS = HERE / "script_pins.csv"
PORT = HERE / "port"
RUNS = P / "step02_base" / "longitudinal_outputs"
MANIFEST = P / "cohort_manifest.csv"
OUT_ROOT = P / "analysis" / "posthoc"
LOG = P / "analysis" / "posthoc_plan" / "guard_log.csv"
JOBS_GUARD = P / "tools" / "claude_jobs_guard.ps1"
MAKE_PR = under("PP", "python", "pr_tables", "make_pr_tables.py")
PP_DERIVED = under("PP", "data", "derived")
PR_REF_NAME = "reference_step10_pr_licking_mouse_by_day.csv"
PR_REF = under("PP", "data", "derived", PR_REF_NAME)
STEP08_ORIG = under("R", "step08_pr_trajectory_downstream", "run_pr_licking_full_analysis.m")
PREV_CAGES = {"0910", "0911", "6099", "6100"}
# (label, folder, kind). kind "run": a new-cohort Step 08 could run here and would pick up what it finds.
# kind "archive": previous-cohort outputs belong there; never run the new cohort's Step 08 from those folders.
STEP08_SITES = [
    ("R repo", under("R", "step08_pr_trajectory_downstream"), "run"),
    ("PP portable", under("PP", "matlab", "opioidaddiction-matlab", "step08_pr_trajectory_downstream"), "run"),
    ("port", PORT / "step08_pr_trajectory_downstream", "run"),
    ("posthoc outputs", OUT_ROOT, "run"),
    ("A archive", under("A", "step08_pr_trajectory_downstream"), "archive"),
    ("BT archive", under("BT", "opioidaddiction-matlab", "step08_pr_trajectory_downstream"), "archive"),
]
RUN_RE = re.compile(r"^run_\d{3}$")
STAMP_RE = re.compile(r"PORT_SOURCE:\s*(\S+)\s+sha256=([0-9a-f]{64})")
MAX_SCAN_BYTES = 200_000_000
OK, USAGE, STOP = 0, 1, 2


class Report:
    """Prints OK / INFO / WARN / STOP lines and appends one line per command to the guard log."""

    def __init__(self, command, note):
        self.command, self.note, self.lines, self.stops = command, note, [], 0

    def _say(self, tag, msg):
        line = f"{tag:4s}  {msg}"
        self.lines.append(line)
        print(line, flush=True)

    def ok(self, msg):
        self._say("OK", msg)

    def info(self, msg):
        self._say("INFO", msg)

    def warn(self, msg):
        self._say("WARN", msg)

    def stop(self, msg):
        self.stops += 1
        self._say("STOP", msg)

    def finish(self, argv):
        result = "STOP" if self.stops else "OK"
        print(f"RESULT: {result}" + (f" ({self.stops} problem(s) - read the STOP lines)" if self.stops else ""))
        LOG.parent.mkdir(parents=True, exist_ok=True)
        new = not LOG.exists()
        with LOG.open("a", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            if new:
                w.writerow(["time", "command", "args", "note", "result", "first_stop_lines"])
            stops = [line[6:] for line in self.lines if line.startswith("STOP")][:3]
            w.writerow([dt.datetime.now().isoformat(timespec="seconds"), self.command, " ".join(argv), self.note,
                        result, " | ".join(stops)])
        return STOP if self.stops else OK


# ---------------------------------------------------------------------------------------------------------- helpers
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def inside(path, folder):
    try:
        Path(path).resolve().relative_to(Path(folder).resolve())
        return True
    except ValueError:
        return False


def in_originals(path):
    return any(inside(path, root) for root in ROOTS.values() if root is not None)


def onedrive_tag(path):
    """' (inside OneDrive)' when the path lies in the OneDrive folder named by the %OneDrive*% variables."""
    for var in ("OneDriveCommercial", "OneDrive"):
        od = os.environ.get(var)
        if od and inside(path, od):
            return " (inside OneDrive)"
    return ""


def root_missing_text(key):
    return f"original code folder {key} not found (tried: {'; '.join(ROOTS_TRIED.get(key, []))}) - set it in {EXTERNAL.name}"


def cohort():
    """(set of mouse keys, {mouse_key: group or ''}) from cohort_manifest.csv: the new cohort's mice."""
    m = pd.read_csv(MANIFEST, dtype=str).fillna("")
    keys = [k.strip() for k in m["mouse_key"]]
    return set(keys), dict(zip(keys, (g.strip() for g in m["group"])))


def mouse_ids(path):
    """Set of mouse_key values in a CSV, or None when the cohort cannot be told (no mouse_key column, too large)."""
    path = Path(path)
    if path.stat().st_size > MAX_SCAN_BYTES:
        return None
    if "mouse_key" not in pd.read_csv(path, nrows=0).columns:
        return None
    return set(pd.read_csv(path, usecols=["mouse_key"], dtype=str)["mouse_key"].dropna().str.strip())


def foreign_text(ids, keys):
    extra = sorted(ids - keys)
    who = "previous cohort" if all(k.split("_")[0] in PREV_CAGES for k in extra) else "not in cohort_manifest.csv"
    more = " ..." if len(extra) > 6 else ""
    return f"{len(extra)} mouse id(s) outside the new cohort ({who}): {', '.join(extra[:6])}{more}"


def same_mice(ids, keys, what, rep):
    """STOP unless the ids are exactly the new cohort's mice; True when they are."""
    if ids is None:
        rep.stop(f"{what}: cannot tell its mice (no mouse_key column, or the file is too large to read here)")
        return False
    if ids - keys:
        rep.stop(f"{what}: {foreign_text(ids, keys)}")
    if keys - ids:
        rep.stop(f"{what}: new-cohort mice missing: {', '.join(sorted(keys - ids))}")
    if ids == keys:
        rep.ok(f"{what}: {len(ids)} mice = cohort_manifest.csv")
        return True
    return False


def experiment_quiet(rep):
    """True when claude_jobs_guard.ps1 says no experiment task runs (the user: stop during experiments)."""
    if not JOBS_GUARD.exists():
        rep.stop(f"cannot tell whether an experiment runs ({JOBS_GUARD.name} not found): heavy steps wait")
        return False
    r = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(JOBS_GUARD),
                        "-Mode", "quiet"], capture_output=True, text=True)
    last = " ".join((r.stdout or r.stderr or "").strip().splitlines()[-1:])
    if r.returncode != 0:
        rep.stop(f"experiment guard is not quiet ({last}): heavy steps wait until the session is over")
        return False
    rep.ok(f"experiment guard: {last}")
    return True


# ------------------------------------------------------------------------------------------------- 1. script pins
def read_pins():
    with PINS.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r["path"] = under(r["root"], *Path(r["relpath"]).parts)       # None when that folder was not found
    return rows


def check_copy(f, pins, rep):
    f = Path(f)
    if not f.exists():
        rep.stop(f"not found: {f}")
        return
    h = sha256(f)
    hit = [r for r in pins if r["sha256"] == h]
    if hit:
        r = hit[0]
        if r["status"] == "blocked":
            rep.stop(f"{f}: BLOCKED copy of {r['script']} - {r['note']}")
        else:
            rep.ok(f"{f}: the pinned {r['script']} ({h[:12]})")
        return
    head = f.read_text(encoding="utf-8", errors="replace").splitlines()[:5]
    m = next((STAMP_RE.search(line) for line in head if STAMP_RE.search(line)), None)
    if m is None:
        rep.stop(f"{f}: neither a pinned copy nor a stamped port copy (make ports with: port-copy SCRIPT DEST)")
        return
    src = [r for r in pins if r["sha256"] == m.group(2)]
    if not src:
        rep.stop(f"{f}: port stamped from an unknown copy of {m.group(1)} ({m.group(2)[:12]})")
    elif src[0]["status"] == "blocked":
        rep.stop(f"{f}: port made from the BLOCKED copy of {m.group(1)} - make it again with port-copy")
    else:
        rep.ok(f"{f}: port copy made from the pinned {m.group(1)} ({m.group(2)[:12]}); later edits are the port's own")


def cmd_pins(a, rep):
    pins = read_pins()
    if a.check:
        for f in a.check:
            check_copy(f, pins, rep)
        return
    for key in ("R", "A", "PP", "BT"):
        if ROOTS.get(key) is None:
            rep.stop(root_missing_text(key))
        else:
            rep.info(f"folder {key} = {ROOTS[key]}{onedrive_tag(ROOTS[key])}")
    for r in pins:
        p = r["path"]
        if p is None:                                    # its folder is missing: already reported above
            continue
        if not p.exists():
            rep.stop(f"{r['script']} [{r['status']} {r['root']}] missing: {p}")
            continue
        data = p.read_bytes()
        h, n = hashlib.sha256(data).hexdigest(), data.count(b"\n")
        if h != r["sha256"]:
            rep.stop(f"{r['script']} [{r['status']} {r['root']}] changed since it was pinned ({h[:12]}, {n} lines): {p}")
        else:
            rep.ok(f"{r['script']:30s} {r['status']:7s} {r['root']:2s} {n:5d} lines  {h[:12]}")
    ports = sorted(PORT.rglob("*.m")) if PORT.exists() else []
    if not ports:
        rep.info(f"no port copies yet in {PORT} (make them with: port-copy SCRIPT DEST)")
    for f in ports:
        check_copy(f, pins, rep)


def cmd_port_copy(a, rep):
    use = [r for r in read_pins() if r["script"] == a.script and r["status"] == "use"]
    if not use:
        rep.stop(f"no 'use' pin for {a.script} in {PINS.name}")
        return
    r = use[0]
    src, dest = r["path"], Path(a.dest)
    if src is None:
        rep.stop(root_missing_text(r["root"]))
        return
    if dest.is_dir() or a.dest.endswith(("/", "\\")) or dest.suffix.lower() != ".m":
        dest = dest / r["script"]                       # DEST names a folder (existing or new)
    data = src.read_bytes()
    if hashlib.sha256(data).hexdigest() != r["sha256"]:
        rep.stop(f"the pinned copy changed since it was pinned: {src}")
    elif in_originals(dest):
        rep.stop(f"will not write inside the original code folders: {dest}")
    elif dest.exists():
        rep.stop(f"{dest} exists - nothing is overwritten; choose another name")
    if rep.stops:
        return
    nl = b"\r\n" if b"\r\n" in data[:4096] else b"\n"
    stamp = (f"% PORT_SOURCE: {r['script']} sha256={r['sha256']} from {r['root']}:{r['relpath']} (copied "
             f"{dt.date.today()} by tools\\posthoc\\posthoc_guard.py; the original is unchanged)").encode("utf-8") + nl
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(stamp + data)
    rep.ok(f"port copy written: {dest} (pinned {r['script']} from {r['root']}, {r['lines']} lines + 1 stamp line)")


# ------------------------------------------------------------------------------------------------ run by name (P19)
def check_run(run, keys, rep):
    if not run:
        rep.stop("no run given: pass --run run_0NN by name (never 'the newest run by date')")
        return None
    if not RUN_RE.match(run):
        rep.stop(f"'{run}' is not a run name like run_009 (no 'latest' / 'newest')")
        return None
    d = RUNS / run
    if not d.is_dir():
        rep.stop(f"run folder not found: {d}")
        return None
    src = next((d / n for n in ("coverage_per_mouse.csv", "session_inventory.csv") if (d / n).exists()), None)
    if src is None:
        rep.stop(f"{run}: no coverage_per_mouse.csv / session_inventory.csv, so its mice cannot be told")
        return None
    if not same_mice(mouse_ids(src), keys, f"{run} ({src.name})", rep):
        return None
    inv = d / "session_inventory.csv"
    if inv.exists():
        days = pd.read_csv(inv, usecols=["day_index"])["day_index"]
        rep.info(f"{run}: days {int(days.min())}-{int(days.max())}, {len(days)} sessions")
    newest = max((p for p in RUNS.glob("run_*") if p.is_dir()), key=lambda p: p.stat().st_mtime)
    if newest.name != run:
        rep.warn(f"the newest run by date is {newest.name}: a script that takes 'the latest run' would use it, not {run}")
    else:
        rep.info(f"{run} is also the newest run by date today; pass it by name anyway (OVERRIDE_RUN / SRC)")
    return d


def cmd_run(a, rep):
    keys, _ = cohort()
    check_run(a.run, keys, rep)


# ------------------------------------------------------------------------------------------- 2. make_pr_tables.py
def cmd_pr_tables(a, rep):
    keys, groups = cohort()
    if MAKE_PR is None or not MAKE_PR.exists():
        rep.stop(f"make_pr_tables.py not found: {MAKE_PR or root_missing_text('PP')}")
        return
    d = check_run(a.run, keys, rep)
    if d is None:
        return
    src = d / "ALL_mice_longitudinal.csv"
    if not src.exists():
        rep.stop(f"longitudinal CSV not found: {src}")
        return
    if not a.step10:
        rep.stop(f"no --step10 table: make_pr_tables.py would silently use the previous cohort's {PR_REF_NAME}. "
                 "Run the new-cohort Step 10 port first and pass its pr_licking_mouse_by_day.csv")
        return
    s10 = Path(a.step10)
    if not s10.exists():
        rep.stop(f"Step 10 table not found: {s10} (no fallback is used)")
        return
    if in_originals(s10):
        rep.stop(f"{s10} lies in the original code / package folders (previous-cohort outputs)")
    if PR_REF is not None and PR_REF.exists() and sha256(s10) == sha256(PR_REF):
        rep.stop(f"{s10} is the previous cohort's {PR_REF_NAME}")
    same_mice(mouse_ids(s10), keys, f"Step 10 table {s10.name}", rep)
    out = Path(a.out) if a.out else OUT_ROOT / dt.date.today().strftime("%Y%m%d") / f"pr_tables_{a.run}"
    if in_originals(out):
        rep.stop(f"output folder lies in the original code / package folders: {out}")
    elif out.exists() and any(out.iterdir()):
        rep.stop(f"output folder is not empty: {out} (nothing is overwritten; pass a new --out)")
    if rep.stops:
        return
    if a.dry:
        rep.ok(f"pre-checks passed (dry run, nothing written); would write to {out}")
        return
    if not experiment_quiet(rep):
        return
    def pp_derived_state():
        return {f.name: sha256(f) for f in PP_DERIVED.glob("*.csv")} if PP_DERIVED and PP_DERIVED.is_dir() else {}

    before = pp_derived_state()
    argv, sys.argv = sys.argv, [str(MAKE_PR)]            # the module reads sys.argv[1] when it is imported
    try:
        spec = importlib.util.spec_from_file_location("make_pr_tables_pp", MAKE_PR)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        sys.argv = argv
    # Every path is explicit. Its "STEP10_RUN if STEP10_RUN.exists() else STEP10_REF" now names the same file
    # either way, and its compare() finds no reference_*.csv in the new output folder.
    mod.SRC, mod.STEP10_RUN, mod.STEP10_REF, mod.OUT = src, s10, s10, out
    out.mkdir(parents=True, exist_ok=True)
    try:
        mod.main()
    except SystemExit as e:
        rep.stop(f"make_pr_tables.py stopped: {e}")
        return
    for f in sorted(out.glob("*.csv")):
        same_mice(mouse_ids(f), keys, f"output {f.name}", rep)
    named = {k: g for k, g in groups.items() if g}
    pm = out / "pr_breakpoint_phase_means.csv"
    if not named:
        rep.warn("cohort_manifest.csv has no groups yet: the group column comes only from isPassive")
    elif pm.exists():
        t = pd.read_csv(pm, dtype=str)
        for k, g in zip(t["mouse_key"], t["group"]):
            if k in named and named[k] != g:
                rep.stop(f"group mismatch for {k}: make_pr_tables (isPassive) says {g}, cohort_manifest.csv says {named[k]}")
    after = pp_derived_state()
    if after != before:
        rep.stop(f"{PP_DERIVED} changed during the run - check it")
    else:
        rep.ok(f"{PP_DERIVED} untouched")
    stamp = {"time": dt.datetime.now().isoformat(timespec="seconds"), "run": a.run, "src": str(src),
             "step10": str(s10), "step10_sha256": sha256(s10), "make_pr_tables": str(MAKE_PR),
             "make_pr_tables_sha256": sha256(MAKE_PR), "result": "STOP" if rep.stops else "OK"}
    (out / "guard_stamp.json").write_text(json.dumps(stamp, indent=2), encoding="utf-8")


# ---------------------------------------------------------------------------------------------- 3. Step 08 cache
def scan_site(folder):
    """CSV files a Step 08 run in this folder would reuse or mix with, and the number of figures in output_full."""
    files, n_fig = set(folder.rglob("per_trial_enriched_step08*.csv")), 0
    full = folder / "output_full"
    if full.is_dir():
        files.update(full.glob("*.csv"))
        n_fig = sum(1 for _ in full.glob("*.png"))
    return sorted(files), n_fig


def cmd_step08(a, rep):
    keys, _ = cohort()
    if STEP08_ORIG is not None and STEP08_ORIG.exists():
        txt = STEP08_ORIG.read_text(encoding="utf-8", errors="replace")
        for var in ("OVERRIDE_RUN", "SKIP_ENRICH_IF_CACHED"):
            m = re.search(rf"^\s*{var}\s*=\s*([^;]+);", txt, re.M)
            if m:
                rep.info(f"original Step 08 sets {var} = {m.group(1).strip()}")
        rep.info("so the Step 08 port must set OVERRIDE_RUN to the named new-cohort run and write to a new folder per run")
    sites = STEP08_SITES + [(f"extra site {i + 1}", Path(s), "run") for i, s in enumerate(a.site or [])]
    for label, folder, kind in sites:
        if folder is None:
            rep.info(f"{label}: its original code folder was not found (set it in {EXTERNAL.name})")
            continue
        if not folder.exists():
            rep.info(f"{label}: no folder yet ({folder})")
            continue
        files, n_fig = scan_site(folder)
        if not files and not n_fig:
            rep.ok(f"{label}: no cached Step 08 output ({folder})")
            continue
        for f in files:
            ids = mouse_ids(f)
            rel = f.relative_to(folder)
            if ids is not None and ids <= keys:
                if kind == "run" and folder != OUT_ROOT:
                    rep.warn(f"{label}: {rel}: new-cohort cache ({len(ids)} mice) of an unknown run - Step 08 here "
                             "would reuse it for a later run; use a new --outdir per run")
                else:
                    rep.ok(f"{label}: {rel}: new cohort ({len(ids)} mice)")
                continue
            why = foreign_text(ids, keys) if ids is not None else "cohort cannot be told (no mouse_key column)"
            if kind == "run":
                rep.stop(f"{label}: {rel}: {why} - a new-cohort Step 08 run here would reuse or mix it "
                         f"(file kept, not deleted): {f}")
            else:
                rep.info(f"{label}: {rel}: {why} - expected in this archive; never run the new cohort's Step 08 here")
        if n_fig:
            if kind == "run":
                rep.stop(f"{label}: output_full holds {n_fig} figure(s) of unknown cohort that a run here would mix "
                         f"with its own (kept): {folder / 'output_full'}")
            else:
                rep.info(f"{label}: output_full holds {n_fig} previous-cohort figure(s) (archive)")
    if a.outdir:
        od = Path(a.outdir)
        suggest = OUT_ROOT / dt.date.today().strftime("%Y%m%d") / f"step08_{a.run or 'run_0NN'}"
        if in_originals(od):
            rep.stop(f"--outdir lies in the original code folders: {od}; use a new-cohort folder such as {suggest}")
        elif od.exists() and any(od.iterdir()):
            rep.stop(f"--outdir is not empty: {od} - Step 08 would reuse per_trial_enriched_step08.csv or mix old "
                     f"files (nothing is deleted; use a new folder such as {suggest})")
        else:
            rep.ok(f"--outdir is new / empty: {od}")
    if a.run:
        d = check_run(a.run, keys, rep)
        if d is not None:
            ptf = d / "figs" / "lick_MEGA" / "per_trial_features.csv"
            if ptf.exists():
                same_mice(mouse_ids(ptf), keys, f"{a.run} per_trial_features.csv", rep)
            else:
                rep.stop(f"{a.run}: figs\\lick_MEGA\\per_trial_features.csv not found - run the S04 lick MEGA (_new) "
                         "port on this run first")


# --------------------------------------------------------------------------------------------------------- main
class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.print_usage(sys.stderr)
        print(f"usage error: {message}", file=sys.stderr)
        sys.exit(USAGE)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    ap = Parser(description="Post-hoc guard: see the docstring at the top of this file.")
    ap.add_argument("--note", default="", help="free text written to the log, e.g. 'test'")
    sub = ap.add_subparsers(dest="command", required=True, parser_class=Parser)
    s = sub.add_parser("pins")
    s.add_argument("--check", nargs="+", metavar="FILE")
    s = sub.add_parser("port-copy")
    s.add_argument("script")
    s.add_argument("dest")
    s = sub.add_parser("run")
    s.add_argument("--run")
    s = sub.add_parser("pr-tables")
    s.add_argument("--run")
    s.add_argument("--step10")
    s.add_argument("--out")
    s.add_argument("--dry", action="store_true")
    s = sub.add_parser("step08-cache")
    s.add_argument("--run")
    s.add_argument("--outdir")
    s.add_argument("--site", action="append", help="also scan this folder as a place where Step 08 could run")
    a = ap.parse_args(argv)
    rep = Report(a.command, a.note)
    print(f"posthoc_guard {a.command}   {dt.datetime.now():%Y-%m-%d %H:%M:%S}")
    {"pins": cmd_pins, "port-copy": cmd_port_copy, "run": cmd_run, "pr-tables": cmd_pr_tables,
     "step08-cache": cmd_step08}[a.command](a, rep)
    return rep.finish(argv)


if __name__ == "__main__":
    sys.exit(main())
