#!/usr/bin/env python3
"""
assays_day.py - the TST and hot-plate (HOT) videos of one experiment day into the cohort's files and Step 02 (added
2026-11-18, day 5). The user: "TST should be 3min so just use first 3min", "all HOT should be 30s long", "TST to step2
you can do whatever but for us to use this consistently with previous cohort and the other days".

For day N (TST + HOT on days 5, 10, 13, 16, 18; the tail-immersion latencies go in with tail_immersion_entry.py):
 1. ARRANGE: videos in --src (default: assay_video_dirs of tools/local_paths.json, else <home>/Videos/Logitech/
    LogiCapture; 2 folder levels) whose
    name has 'tst' or 'hot', a mouse of the cohort ('<cage><sex><colour>', e.g. 9670fgreen1) and 'day<N>' are COPIED
    (the originals stay) to <project>/tst_video/day<N>/<cage>/<mouse>/ and <project>/hp_video/day<N>/<cage>/<mouse>/.
    A file written in the last 2 min (maybe still recording) waits for the next run.
 2. TST: every TST video of the day is scored by tst_mouse_lock.py (the package's scorer, not changed; first 180 s;
    per-frame mouse check; camera-view fix only when the untouched run lost the mouse) into
    <project>/analysis/tst/day<N>/<video>/. The chosen result goes to Step 02 as
      assays/day<N>/<cage>/<mouse>/ManualScoringResults_<video>_AUTO.mat
    = the file name the ORIGINAL Step 02 reads ('ManualScoringResults*tst*.mat'), so the TST_* columns are made exactly
    as for the previous cohort; '_AUTO' marks the automatic score and shows in Step 02's TST_File column. A hand score
    of that mouse-day (ManualScoringResults*tst*.mat without '_AUTO' in that folder) wins: the _AUTO file is then not
    written. Example sheets for checking: analysis/tst/day<N>/examples/ (tst_examples.py).
 3. HOT: the FIRST 30 s of every HOT video (30 s x its frame rate, e.g. 900 frames at 30 fps; no audio) as a scoring
    copy in <project>/hp_video/day<N>_first30s/ for the lab's manual scorer, played at real time (user 2026-11-18:
    "2x is too fast do just 1x") with its copy that only takes the speed as an argument:
      cd('<project>/tools/opioidaddiction-matlab/current_cohort_workflow/matlab')
      manual_scoring_video_multibehavior_speed('<project>/hp_video/day<N>_first30s', 1)
    (the original step01_manual_assays/manual_scoring_video_multibehavior_batch2.m plays at 2x; same keys and files)
    Its ManualScoringResults_*.mat (written to that folder's output/) are copied to assays/day<N>/<cage>/<mouse>/
    (the name keeps 'HOT', which Step 02 reads as 'ManualScoringResults*hot*.mat').
    2026-11-29 (user: "use only first 30s"): a hand score made on a WHOLE recording (longer than 30 s + 0.5 s, e.g.
    9670f green1 / green2 day 16, 30.9 / 31.0 s) is filed as its first 30 s (the same frames as the first-30-s copy)
    under <name>_first30s.mat; the original stays in output/.
 3b. TST BY HAND (added 2026-11-29; user: day-16 TST "they moved a lot" - the automatic scorer called clear struggling
    'non-moving' in the day-16 camera view): with --tst-hand the FIRST 180 s of every TST video of the day goes as a
    scoring copy to <project>/tst_video/day<N>_first180s/ for the same manual scorer at real time:
      manual_scoring_video_multibehavior_speed('<project>/tst_video/day<N>_first180s', 1)
    (no key = Non-moving, code 0 - the table counts code 0 as non-moving, as for the previous cohort's hand TST).
    Its output/ManualScoringResults_*.mat are copied (on every run, with or without --tst-hand) to
    assays/day<N>/<cage>/<mouse>/ (the name keeps 'TST'); a hand TST score wins over the _AUTO one in the table, and
    Step 02 reads the newest ManualScoringResults*tst*.mat of the folder (= the hand score, made later).
 4. TABLE: analysis/days/day<N>/assays_day<N>.csv, one row per mouse of the cohort: TST % non-moving (first 3 min), run
    used, % frames that were not the mouse, HOT scored or not with % per behaviour, tail-immersion latency
    (assays/tail_immersion_all.csv).
The daily routine's step02 base update (prepare_step02_base.py --assays) then copies the assay files next to the task
logs, and the original Step 02 fills TST_*, HOT_* and Immersion_Latency_s. A file already in step02_base is not
replaced there: a changed result is printed with '!!'.
Dry run unless --apply. Runs at Windows idle priority; tst_mouse_lock.py runs one video at a time with the Python of
tools/.venv_pkg313 (scikit-learn).
usage: python assays_day.py --day 5 [--src <folder> ...] [--apply] [--no-tst] [--no-examples]
"""
from __future__ import annotations

import argparse
import csv
import ctypes
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

T = Path(__file__).resolve().parent
P = T.parent
PKG_PY = T / ".venv_pkg313" / "Scripts" / "python.exe"
VIDEO_EXT = {".mp4", ".avi", ".mov", ".mkv", ".wmv", ".m4v"}
MOUSE = re.compile(r"(?P<cage>\d{4})(?P<sex>[mf])?[\s_-]*(?P<color>black|white|green\d|orange|red|blue|yellow|pink)",
                   re.I)
def default_src() -> list:
    """assay_video_dirs of tools/local_paths.json (this PC's folders, not in the repository), else Logitech Capture's
    default folder"""
    try:
        got = json.loads((T / "local_paths.json").read_text(encoding="utf-8")).get("assay_video_dirs", [])
    except (OSError, ValueError):
        got = []
    return [Path(p) for p in got] or [Path.home() / "Videos" / "Logitech" / "LogiCapture"]
HOT_S = 30.0
TST_HAND_S = 180.0      # 2026-11-29: hand-scoring copies of the TST videos (first 180 s, as the automatic score)


def idle():
    try:
        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
    except Exception:  # noqa: BLE001
        pass


def known_mice(project: Path) -> dict:
    out = {}
    for p in (project / "python").glob("day*/*/*"):
        if p.is_dir():
            out.setdefault(p.parent.name.lower(), set()).add(p.name.lower())
    return out


def parse(name: str, mice: dict):
    """(assay, cage folder, mouse folder, day) from a video name; None parts when not understood"""
    low = name.lower()
    assay = "tst" if "tst" in low else ("hot" if "hot" in low else None)
    d = re.search(r"day(\d+)(?!\d)", low)
    m = MOUSE.search(name)
    if m is None:
        return assay, None, None, int(d.group(1)) if d else None
    cage4, color = m.group("cage"), m.group("color").lower()
    cages = [c for c in mice if c[:4] == cage4]
    cage = cages[0] if len(cages) == 1 else None
    if cage is not None and color not in mice[cage]:
        color = None
    return assay, cage, color, int(d.group(1)) if d else None


def ffmpeg():
    c = sorted((T / ".venv" / "Lib" / "site-packages" / "imageio_ffmpeg" / "binaries").glob("ffmpeg*.exe"))
    return c[-1] if c else None


def video_fps(path: Path) -> float:
    import cv2
    cap = cv2.VideoCapture(str(path))
    f = cap.get(cv2.CAP_PROP_FPS) or 30.0
    cap.release()
    return round(f, 3)


def same_file(a: Path, b: Path) -> bool:
    return b.exists() and a.stat().st_size == b.stat().st_size


ASSAY_NAME_FIXES = P / "tst_video" / "name_fixes.csv"   # added 2026-11-28 (as straub_video/name_fixes.csv)


def assay_name_fixes() -> dict:
    """{original file name (lower case): (assay, cage folder, mouse folder, day)} for the approved rows of
    tst_video/name_fixes.csv (columns file, assay, cage, mouse, day, approved, note): a TST / HOT recording that belongs
    to another day or mouse than its name says. Added 2026-11-28 (user: "I also did TST ... please use this straub and
    TST for day16 data" - TST filmed on day 15 is the day-16 TST). The original keeps its name; its copy is renamed."""
    if not ASSAY_NAME_FIXES.exists():
        return {}
    out = {}
    with open(ASSAY_NAME_FIXES, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            if (r.get("approved") or "").strip() and (r.get("file") or "").strip():
                out[r["file"].strip().lower()] = (r["assay"].strip().lower(), r["cage"].strip(), r["mouse"].strip(),
                                                  int(r["day"]))
    return out


def arrange(day: int, srcs, mice, apply: bool, log: list):
    n = 0
    fixes = assay_name_fixes()
    for src in srcs:
        if not src.is_dir():
            continue
        cands = [p for p in src.glob("*") if p.is_file()] + [p for p in src.glob("*/*") if p.is_file()]
        for v in sorted(cands):
            if v.suffix.lower() not in VIDEO_EXT:
                continue
            fx = fixes.get(v.name.lower())
            assay, cage, mouse, d = fx if fx is not None else parse(v.stem, mice)
            if assay is None or d != day:
                continue
            if cage is None or mouse is None:
                log.append(f"  !! {v.name}: mouse not understood (known: {sorted(mice)}) - not copied")
                continue
            if time.time() - v.stat().st_mtime < 120:
                log.append(f"  {v.name}: written less than 2 min ago (still recording?) - next run")
                continue
            if fx is not None:
                log.append(f"  {v.name}: name fixed by tst_video/name_fixes.csv -> {assay.upper()} {cage} {mouse} day {d}")
            dst = P / ("tst_video" if assay == "tst" else "hp_video") / f"day{day}" / cage / mouse / (
                f"{cage}{mouse}_{assay.upper()}_day{d}{v.suffix.lower()}" if fx is not None else v.name)
            if same_file(v, dst):
                continue
            if dst.exists():
                # 2026-11-29 (fix check): a NEW recording with the name of a copy that is already there (e.g. a day-16
                # TST named like the day-15 recording the user filed as day 16) is copied next to it as _2, _3 ...,
                # so the duplicate check sees both and the QC turns RED - it is never dropped silently
                k, alt = 2, dst.with_name(f"{dst.stem}_2{dst.suffix}")
                while alt.exists() and not same_file(v, alt):
                    k += 1
                    alt = dst.with_name(f"{dst.stem}_{k}{dst.suffix}")
                if same_file(v, alt):
                    continue
                log.append(f"  !! {v.name}: a different file named {dst.name} is already in {dst.parent} - copied as "
                           f"{alt.name}; which one to use is asked (qc_open_issues.csv)")
                dst = alt
            log.append(f"  {'copy' if apply else 'would copy'} {v.name} -> {dst.relative_to(P).as_posix()}")
            if apply:
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(v, dst)
            n += 1
    return n


OPEN_ISSUES = P / "analysis" / "days" / "qc_open_issues.csv"


def flag_open_issue(day: int, cage: str, mouse: str, title: str, issue: str, evidence: str, apply: bool, log: list):
    """2026-11-29: an open question to the user = a RED row of the QC (analysis/days/qc_open_issues.csv, never green);
    added once per day + title while it is not 'resolved'"""
    rows = []
    if OPEN_ISSUES.exists():
        with open(OPEN_ISSUES, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
    if any(r.get("title") == title and str(r.get("day")) == str(day) and
           str(r.get("status", "")).strip().lower() != "resolved" for r in rows):
        return
    log.append(f"  !! {title} -> qc_open_issues.csv (RED until you answer)")
    if apply:
        new = not OPEN_ISSUES.exists()
        OPEN_ISSUES.parent.mkdir(parents=True, exist_ok=True)
        with open(OPEN_ISSUES, "a", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            if new:
                w.writerow(["day", "cage", "mouse", "title", "issue", "status", "found", "evidence"])
            w.writerow([day, cage, mouse, title, issue, "open", time.strftime("%Y-%m-%d %H:%M"), evidence])


def duplicate_check(day: int, apply: bool, log: list):
    """2026-11-29 (independent check): two TST (or HOT) videos of one mouse on one day - e.g. the day-15 recording the
    user filed as day 16 AND a new day-16 recording - must not be resolved silently (knowledge base: 'if filmed again,
    ask which to use'). Both are scored; the QC shows a RED row until the user answers."""
    for kind in ("tst", "hot"):
        by = {}
        for v in day_videos(kind, day):
            by.setdefault((v.parent.parent.name, v.parent.name), []).append(v)
        for (cage, mouse), vs in sorted(by.items()):
            if len(vs) > 1:
                flag_open_issue(day, cage, mouse, f"{cage} {mouse} day {day}: {len(vs)} {kind.upper()} videos - which one?",
                                f"{len(vs)} {kind.upper()} videos for one mouse-day; " + ("both are scored automatically; "
                                if kind == "tst" else "") + "the daily table keeps the first by name and Step 02 reads "
                                "the newest file - please say which one to use", "; ".join(x.name for x in vs), apply, log)


def day_videos(kind: str, day: int):
    root = P / ("tst_video" if kind == "tst" else "hp_video") / f"day{day}"
    return sorted(p for p in root.glob("*/*/*") if p.is_file() and p.suffix.lower() in VIDEO_EXT)


def copy_if_changed(src: Path, dst: Path, apply: bool, log: list, what: str):
    if dst.exists() and dst.read_bytes() == src.read_bytes():
        return False
    base = P / "step02_base" / dst.relative_to(P / "assays")
    if dst.exists() and base.exists():
        log.append(f"  !! {what}: {dst.name} changed, but step02_base still has the old copy ({base.parent}) - "
                   f"tell Claude")
    log.append(f"  {'write' if apply else 'would write'} {dst.relative_to(P).as_posix()} ({what})")
    if apply:
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
    return True


def tst_step(day: int, apply: bool, log: list, examples: bool):
    vids = day_videos("tst", day)
    out_root = P / "analysis" / "tst" / f"day{day}"
    for v in vids:
        cage, mouse, stem = v.parent.parent.name, v.parent.name, v.stem
        out = out_root / stem
        js = out / f"{stem}_lock.json"
        done = False
        if js.exists():
            try:
                done = Path(json.loads(js.read_text(encoding="utf-8"))["video"]).resolve() == v.resolve()
            except (ValueError, KeyError, OSError):
                done = False
        if not done:
            if not apply:
                log.append(f"  would score {v.name} (first 180 s) -> {out.relative_to(P).as_posix()}")
                continue
            r = subprocess.run([str(PKG_PY), "-B", str(T / "tst_mouse_lock.py"), "--video", str(v), "--out", str(out)],
                               capture_output=True, text=True)
            for line in (r.stdout or "").splitlines():
                if line.startswith("  ") or "view fix" in line or "FAILED" in line:
                    log.append("  " + line.strip())
            if r.returncode or not js.exists():
                log.append(f"  !! {v.name}: tst_mouse_lock.py failed ({(r.stderr or '').strip()[-300:]})")
                continue
        mat = out / f"AutoScoringResults_{stem}.mat"
        if not mat.exists():
            log.append(f"  !! {v.name}: no AutoScoringResults (QC error?) - see {js}")
            continue
        adir = P / "assays" / f"day{day}" / cage / mouse
        hand = [f for f in adir.glob("ManualScoringResults*tst*.mat") if "_auto" not in f.name.lower()] \
            if adir.exists() else []
        if hand:
            kind_ = "Claude's per-second TST score" if "_claude" in hand[0].name.lower() else "hand TST score"
            log.append(f"  {cage} {mouse}: {kind_} {hand[0].name} is used; the automatic one is not written")
            continue
        copy_if_changed(mat, adir / f"ManualScoringResults_{stem}_AUTO.mat", apply, log, "TST automatic, first 180 s")
    if examples and apply and vids:
        subprocess.run([str(PKG_PY), "-B", str(T / "tst_examples.py"), "--lock-root", str(out_root), "--out",
                        str(out_root / "examples")], capture_output=True, text=True)
        log.append(f"  example sheets: {(out_root / 'examples').relative_to(P).as_posix()}")


def trim_hot(src: Path, dst: Path, apply: bool, log: list) -> bool:
    """2026-11-29 (user: 'use only first 30s'): file a HOT hand score that is longer than HOT_S + 0.5 s as its first
    HOT_S seconds under <name>_first30s.mat (score / timeAxis / jump cut, numFrames set, the original frame count and
    a note added). Returns False when the score is not longer (the caller copies it as it is)."""
    import numpy as np
    import scipy.io as sio
    try:
        S = sio.loadmat(src, mat_dtype=True)     # MATLAB classes (double / logical), not the compact storage types
        sc = np.asarray(S["score"]); fr = float(np.asarray(S.get("frameRate", 30.0)).ravel()[0])
    except Exception as e:                                   # noqa: BLE001 - report and copy as it is
        log.append(f"  !! {src.name}: could not read ({e}) - filed as it is")
        return False
    n_all, n = sc.size, int(round(HOT_S * fr))
    if n_all <= n + int(round(0.5 * fr)):
        return False
    out = dst.with_name(dst.stem + ("" if dst.stem.endswith("_first30s") else "_first30s") + ".mat")
    cut = sc.reshape(-1)[:n]
    if out.exists():
        try:
            old = np.asarray(sio.loadmat(out)["score"]).reshape(-1)
            if old.size == n and np.array_equal(old, cut):
                return True
        except Exception:                                    # noqa: BLE001 - rewrite it
            pass
    M = {k: v for k, v in S.items() if not k.startswith("__")}
    M["score"] = cut.reshape(-1, 1)
    if "timeAxis" in M:
        M["timeAxis"] = np.asarray(M["timeAxis"]).reshape(1, -1)[:, :n]
    if "jump" in M:
        M["jump"] = np.asarray(M["jump"]).reshape(-1, 1)[:n].astype(bool)
    M["numFrames"] = np.array([[float(n)]])
    M["trimmedFromFrames"] = np.array([[float(n_all)]])
    M["trimNote"] = (f"first {HOT_S:g} s ({n} of {n_all} frames) of {src.name}; the user scored the whole recording "
                     "(user 2026-11-29: use only first 30s)")
    log.append(f"  {'write' if apply else 'would write'} {out.relative_to(P).as_posix()} (HOT hand score: first {HOT_S:g} s "
               f"= {n} of {n_all} frames; the whole recording was scored - user 2026-11-29: use only first 30s)")
    if apply:
        out.parent.mkdir(parents=True, exist_ok=True)
        sio.savemat(out, M, do_compression=False)
    return True


def hot_step(day: int, apply: bool, log: list):
    vids = day_videos("hot", day)
    sdir = P / "hp_video" / f"day{day}_first30s"
    ff = ffmpeg()
    mice0 = known_mice(P)                         # 2026-11-29: mice already scored by hand (e.g. on the whole recording)
    od_ = sdir / "output"
    scored = {parse(m.stem, mice0)[1:3] for m in od_.glob("ManualScoringResults_*.mat")} if od_.exists() else set()
    for v in vids:
        dst = sdir / f"{v.stem}_first30s.mp4"
        if dst.exists():
            continue
        if parse(v.stem, mice0)[1:3] in scored:
            log.append(f"  {v.name}: already scored by hand (output/) - no first-30-s copy made (avoids a 2nd score)")
            continue
        if ff is None:
            log.append("  !! ffmpeg (tools/.venv imageio-ffmpeg) not found - no HOT scoring copies")
            break
        fps = video_fps(v)
        nfr = int(round(HOT_S * fps))
        log.append(f"  {'make' if apply else 'would make'} {dst.relative_to(P).as_posix()} (first {HOT_S:g} s = "
                   f"{nfr} frames at {fps:g} fps)")
        if apply:
            sdir.mkdir(parents=True, exist_ok=True)
            subprocess.run([str(ff), "-hide_banner", "-loglevel", "error", "-y", "-i", str(v), "-frames:v", str(nfr),
                            "-vf", f"setpts=N/{fps:g}/TB", "-r", f"{fps:g}", "-an", "-c:v", "libx264", "-crf", "16",
                            "-preset", "veryfast", "-pix_fmt", "yuv420p", str(dst)],
                           creationflags=0x40 if sys.platform == "win32" else 0)
    mice = known_mice(P)
    for m in sorted((sdir / "output").glob("ManualScoringResults_*.mat")) if (sdir / "output").exists() else []:
        assay, cage, mouse, d = parse(m.stem, mice)
        if cage is None or mouse is None or d != day:
            log.append(f"  !! {m.name}: mouse/day not understood - not copied")
            continue
        dst = P / "assays" / f"day{day}" / cage / mouse / m.name
        if trim_hot(m, dst, apply, log):              # 2026-11-29: longer than 30 s -> first 30 s (user)
            continue
        copy_if_changed(m, dst, apply, log, "HOT hand score, first 30 s")
    if vids:
        n_done = len(list((sdir / "output").glob("ManualScoringResults_*.mat"))) if (sdir / "output").exists() else 0
        mdir = T / "opioidaddiction-matlab" / "current_cohort_workflow" / "matlab"
        log.append(f"  HOT: {len(vids)} video(s), {n_done} scored by hand. To score at real time: in MATLAB "
                   f"cd('{mdir.as_posix()}'); manual_scoring_video_multibehavior_speed('{sdir.as_posix()}', 1)")


def tst_mix(day: int) -> dict:
    """2026-11-30 (4th check): {(cage, mouse): 'claude' | 'hand' | 'automatic'} = the TST score the daily table uses for
    each mouse of day N (the rule of table(): the first non-auto ManualScoringResults*tst*.mat, else the _AUTO)"""
    out = {}
    for cage, ms in sorted(known_mice(P).items()):        # 5th check: the cohort's mice only, as table()
        for mouse in sorted(ms):
            adir = P / "assays" / f"day{day}" / cage / mouse
            tst = sorted(adir.glob("ManualScoringResults*tst*.mat")) if adir.exists() else []
            hand = [f for f in tst if "_auto" not in f.name.lower()]
            used = (hand or tst or [None])[0]
            if used is not None:
                out[(cage, mouse)] = ("claude" if "_claude" in used.name.lower() else
                                      "hand" if used in hand else "automatic")
    return out


def tst_mix_text(day: int, n_mice: int) -> str:
    """2026-11-30: 'automatic' / "Claude's per-second score" / 'hand score' for day N, with the counts on a mixed day"""
    m = list(tst_mix(day).values())
    kc, kh, ka = m.count("claude"), m.count("hand"), m.count("automatic")
    nn = n_mice - kc - kh - ka                         # 5th check: mice without any TST score are not 'automatic'
    if not kc and not kh:
        return "automatic" + (f" ({nn} of {n_mice} mice without a TST score yet)" if nn and ka else "")
    if kc == n_mice:
        return "Claude's per-second score"
    if kh == n_mice:
        return "hand score"
    parts = ([f"Claude's per-second score for {kc}"] if kc else []) + ([f"a hand score for {kh}"] if kh else []) + \
        ([f"automatic for {ka}"] if ka else [])
    return ", ".join(parts) + f" of {n_mice} mice" + (f" ({nn} without a TST score yet)" if nn else "")


def tst_hand_step(day: int, apply: bool, log: list, make_copies: bool):
    """2026-11-29: first-180-s TST copies for the manual scorer (only with --tst-hand) + filing of its hand scores"""
    vids = day_videos("tst", day)
    sdir = P / "tst_video" / f"day{day}_first180s"
    ff = ffmpeg()
    for v in vids if make_copies else []:
        dst = sdir / f"{v.stem}_first180s.mp4"
        if dst.exists():
            continue
        if ff is None:
            log.append("  !! ffmpeg (tools/.venv imageio-ffmpeg) not found - no TST hand-scoring copies")
            break
        fps = video_fps(v)
        nfr = int(round(TST_HAND_S * fps))
        log.append(f"  {'make' if apply else 'would make'} {dst.relative_to(P).as_posix()} (first {TST_HAND_S:g} s = "
                   f"{nfr} frames at {fps:g} fps)")
        if apply:
            sdir.mkdir(parents=True, exist_ok=True)
            subprocess.run([str(ff), "-hide_banner", "-loglevel", "error", "-y", "-i", str(v), "-frames:v", str(nfr),
                            "-vf", f"setpts=N/{fps:g}/TB", "-r", f"{fps:g}", "-an", "-c:v", "libx264", "-crf", "16",
                            "-preset", "veryfast", "-pix_fmt", "yuv420p", str(dst)],
                           creationflags=0x40 if sys.platform == "win32" else 0)
    mice = known_mice(P)
    outs = sorted((sdir / "output").glob("ManualScoringResults_*.mat")) if (sdir / "output").exists() else []
    for m in outs:
        assay, cage, mouse, d = parse(m.stem, mice)
        if cage is None or mouse is None or d != day or "tst" not in m.name.lower():
            log.append(f"  !! {m.name}: TST mouse/day not understood - not copied")
            continue
        copy_if_changed(m, P / "assays" / f"day{day}" / cage / mouse / m.name, apply, log, "TST hand score, first 180 s")
    if sdir.exists():
        n_v = len(list(sdir.glob("*_first180s.mp4")))
        mdir = T / "opioidaddiction-matlab" / "current_cohort_workflow" / "matlab"
        mix_ = tst_mix(day)                              # 2026-11-30 (4th check): count MICE (the table's choice)
        kc = sum(1 for v in mix_.values() if v == "claude")
        nm_ = sum(len(v) for v in known_mice(P).values())
        if kc:
            log.append(f"  TST: Claude's per-second score filed for {kc} of {nm_} mice (tools/tst_claude_score.py; the "
                       f"table and Step 02 use it)" + (f" - the {n_v} first-180-s copies are not needed for hand "
                                                       "scoring" if kc >= nm_ else ""))
        if kc < nm_:
            log.append(f"  TST by hand" + (" (the other mice)" if kc else "") + f": {n_v} copy(ies), {len(outs)} scored. "
                       f"To score at real time (no key = Non-moving): in MATLAB cd('{mdir.as_posix()}'); "
                       f"manual_scoring_video_multibehavior_speed('{sdir.as_posix()}', 1)")


def table(day: int):
    import numpy as np
    import scipy.io as sio
    mice = known_mice(P)
    tail = {}
    tf = P / "assays" / "tail_immersion_all.csv"
    if tf.exists():
        with open(tf, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if int(r["day"]) == day:
                    tail[(r["cage"], r["mouse"])] = r["latency_s"]
    rows = []
    for cage in sorted(mice):
        for mouse in sorted(mice[cage]):
            r = dict(day=day, cage=cage, mouse=mouse)
            adir = P / "assays" / f"day{day}" / cage / mouse
            tst = sorted(adir.glob("ManualScoringResults*tst*.mat")) if adir.exists() else []
            hand = [f for f in tst if "_auto" not in f.name.lower()]
            used = (hand or tst or [None])[0]
            r["tst_file"] = used.name if used else ""
            if len(hand or tst) > 1:              # 2026-11-29: never pick one silently (qc_open_issues.csv row)
                r["tst_note"] = f"{len(hand or tst)} TST scores for this mouse-day - which to use is asked"
                flag_open_issue(day, cage, mouse, f"{cage} {mouse} day {day}: {len(hand or tst)} TST scores - which one?",
                                f"{len(hand or tst)} {'hand' if hand else 'automatic'} TST scores for one mouse-day; the "
                                "daily table keeps the first by name and Step 02 reads the newest file - please say "
                                "which one to use", "; ".join(f.name for f in (hand or tst)), True, [])
            r["tst_source"] = "" if used is None else (                       # 2026-11-29: Claude's per-second score
                "claude" if "_claude" in used.name.lower() else "hand" if used in hand else "automatic, first 180 s")
            if used is not None:
                S = sio.loadmat(used, squeeze_me=True)
                sc = np.asarray(S["score"]).ravel()
                n = int(np.asarray(S.get("numFrames", len(sc))).ravel()[0])
                r["tst_pct_nonmoving"] = round(100 * float(np.mean(sc[:n] == 0)), 3)   # 2026-11-29: 3 decimals (no double rounding)
                stem = used.stem.replace("ManualScoringResults_", "").replace("_AUTO", "")
                js = P / "analysis" / "tst" / f"day{day}" / stem / f"{stem}_lock.json"
                if js.exists() and used not in hand:
                    info = json.loads(js.read_text(encoding="utf-8"))
                    r["tst_run"] = info.get("chosen")
                    r["tst_not_mouse_pct"] = info.get("mouse_qc", {}).get("not_mouse_pct")
            hot = sorted(adir.glob("ManualScoringResults*hot*.mat")) if adir.exists() else []   # 2026-11-29: sorted
            r["hot_file"] = hot[0].name if hot else ""
            if len(hot) > 1:                          # 2026-11-29 (day-16 check): never pick one silently
                r["hot_note"] = f"{len(hot)} HOT scores for this mouse-day - which to use is asked"
                flag_open_issue(day, cage, mouse, f"{cage} {mouse} day {day}: {len(hot)} HOT scores - which one?",
                                f"{len(hot)} HOT hand scores for one mouse-day; the daily table keeps the first by name "
                                "and Step 02 reads the newest file - please say which one to use",
                                "; ".join(f.name for f in hot), True, [])
            if hot:
                S = sio.loadmat(hot[0], squeeze_me=True)
                sc = np.asarray(S["score"]).ravel()
                names = [str(x) for x in np.atleast_1d(S["behaviorNames"])]
                for i, nm in enumerate(names):
                    r[f"hot_pct_{nm.replace(' ', '_')}"] = round(100 * float(np.mean(sc == i)), 3)   # 2026-11-29: 3 decimals
                r["hot_seconds"] = round(len(sc) / float(S.get("frameRate", 30.0)), 2)
            r["tail_immersion_s"] = tail.get((cage, mouse), "")
            rows.append(r)
    out = P / "analysis" / "days" / f"day{day}" / f"assays_day{day}.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    cols = []
    for r in rows:
        cols += [c for c in r if c not in cols]
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    return out, rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day", type=int, required=True)
    ap.add_argument("--src", nargs="*", default=None)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--no-tst", action="store_true")
    ap.add_argument("--no-examples", action="store_true")
    ap.add_argument("--tst-hand", action="store_true", help="make first-180-s TST copies for hand scoring (2026-11-29)")
    a = ap.parse_args(argv)
    idle()
    mice = known_mice(P)
    srcs = [Path(s) for s in a.src] if a.src else default_src()
    log = []
    nm_ = sum(len(v) for v in mice.values())             # 2026-11-30 (4th check): per mouse, a mixed day says so
    print(f"=== ASSAYS day {a.day} (TST first 180 s {tst_mix_text(a.day, nm_)}, HOT first 30 s by hand) ===")
    arrange(a.day, srcs, mice, a.apply, log)
    duplicate_check(a.day, a.apply, log)
    if not a.no_tst:
        tst_step(a.day, a.apply, log, not a.no_examples)
    hot_step(a.day, a.apply, log)
    tst_hand_step(a.day, a.apply, log, a.tst_hand)
    for line in log:
        print(line)
    if a.apply:
        out, rows = table(a.day)
        n_tst = sum(1 for r in rows if r.get("tst_file"))
        n_hot = sum(1 for r in rows if r.get("hot_file"))
        print(f"  table: {out.relative_to(P).as_posix()} ({n_tst} TST, {n_hot} HOT scored)")
    else:
        print("  dry run - nothing written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
