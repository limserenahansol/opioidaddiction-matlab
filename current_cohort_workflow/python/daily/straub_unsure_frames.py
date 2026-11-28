"""straub_unsure_frames.py - candidate frames of one Straub day where the automatic v9.1 call may be wrong, as large
pictures with +-0.7 s of context, for Claude to look at first and then to ask the user (O = Straub, X = no Straub,
triangle = not counted: vertical body / cannot see). Added 2026-11-28 (user: "please do Straub tail detection and ask
me for confirmation for the frame you are not sure"); the day-9 practice (analysis/straub_auto/ask/) in one tool.

Reads analysis/straub_auto/day<N>/<clip>_frames.csv (straub_auto_v9 per-frame output) and the scoring copies
straub_video/day<N>_first5min/<clip>.mp4. Writes analysis/straub_auto/ask/day<N>_candidates/ (one sheet per mouse +
candidates.csv). Nothing is changed in the scores.

A frame is a candidate when the call is close: the measured tail angle is within 6 deg of the 25-deg line, or the
per-frame call and the final (0.5-s majority) call differ, or the tail was not measured and the final call was filled
in. Only runs of at least 0.5 s count (they move the %), and per clip the 3 longest runs are shown (middle frame).
usage: python straub_unsure_frames.py --day 16
"""
import argparse
import csv
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

P = Path(__file__).resolve().parent.parent
FPS = 30.0


def runs(mask: np.ndarray, min_len: int):
    out, i = [], 0
    while i < len(mask):
        if mask[i]:
            j = i
            while j < len(mask) and mask[j]:
                j += 1
            if j - i >= min_len:
                out.append((i, j))
            i = j
        else:
            i += 1
    return out


def frame_at(cap, k):
    cap.set(cv2.CAP_PROP_POS_FRAMES, max(0, int(k)))
    ok, fr = cap.read()
    return fr if ok else None


def crop_mouse(fr):
    g = cv2.cvtColor(fr, cv2.COLOR_BGR2GRAY)
    m = g < np.percentile(g, 8)                          # the mouse is the darkest blob on the white floor
    ys, xs = np.nonzero(m)
    if len(xs) < 50:
        return fr
    cx, cy = int(np.median(xs)), int(np.median(ys))
    h, w = g.shape
    half = 260
    x0, y0 = max(0, cx - half), max(0, cy - half)
    x1, y1 = min(w, cx + half), min(h, cy + half)
    return fr[y0:y1, x0:x1]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day", type=int, required=True)
    ap.add_argument("--per-clip", type=int, default=3)
    a = ap.parse_args(argv)
    adir = P / "analysis" / "straub_auto" / f"day{a.day}"
    vdir = P / "straub_video" / f"day{a.day}_first5min"
    out = P / "analysis" / "straub_auto" / "ask" / f"day{a.day}_candidates"
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for fcsv in sorted(adir.glob("*_frames.csv")):
        clip = fcsv.name[:-len("_frames.csv")]
        vid = vdir / f"{clip}.mp4"
        if not vid.exists():
            print("  no video for", clip)
            continue
        F = pd.read_csv(fcsv)
        ang = pd.to_numeric(F.angle_deg, errors="coerce")
        meas = F.measured.astype(str).str.lower().eq("true")
        excl = F.excluded.astype(str).str.lower().eq("true")
        fin = pd.to_numeric(F.straub, errors="coerce")
        per = F.straub_frame.astype(str).str.lower().eq("true").astype(float)
        close = meas & (ang - 25).abs().le(6)
        flip = meas & ~excl & fin.notna() & (per != fin)
        filled = ~meas & ~excl & fin.notna()
        cand = (close | flip | filled).to_numpy()
        rr = sorted(runs(cand, int(0.5 * FPS)), key=lambda r: r[1] - r[0], reverse=True)[:a.per_clip]
        cap = cv2.VideoCapture(str(vid))
        tiles = []
        for (i0, i1) in sorted(rr):
            k = (i0 + i1) // 2
            why = ("angle near 25 deg" if close.iloc[k] else "") or ("per-frame vs 0.5-s call differ" if flip.iloc[k]
                                                                    else "tail not measured, call filled")
            call = {1.0: "S", 0.0: "N"}.get(fin.iloc[k], "?")
            n = len(rows) + 1
            rows.append(dict(k=n, clip=clip, frame=int(F.frame.iloc[k]), t_s=round(float(F.t_s.iloc[k]), 2),
                             run_s=round((i1 - i0) / FPS, 1), v91_call=call,
                             angle_deg=None if pd.isna(ang.iloc[k]) else round(float(ang.iloc[k]), 1), why=why))
            ims = []
            for dk in (-21, 0, 21):                       # -0.7 s, 0, +0.7 s
                fr = frame_at(cap, int(F.frame.iloc[k]) - 1 + dk)
                if fr is None:
                    continue
                c = cv2.resize(crop_mouse(fr), (420, 420))
                cv2.putText(c, f"{F.t_s.iloc[k] + dk / FPS:.1f} s", (8, 26), 0, 0.8, (0, 0, 255), 2)
                ims.append(c)
            if ims:
                row = np.hstack(ims)
                bar = np.full((44, row.shape[1], 3), 255, np.uint8)
                cv2.putText(bar, f"#{n}  {clip}  {F.t_s.iloc[k]:.1f} s  auto v9.1 = {call}"
                                 f"{'' if pd.isna(ang.iloc[k]) else f'  ({ang.iloc[k]:.0f} deg)'}  - {why}",
                            (8, 30), 0, 0.7, (0, 0, 0), 2)
                tiles.append(np.vstack([bar, row]))
        cap.release()
        if tiles:
            cv2.imwrite(str(out / f"{clip}_candidates.jpg"), np.vstack(tiles), [cv2.IMWRITE_JPEG_QUALITY, 88])
    with open(out / "candidates.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["k", "clip", "frame", "t_s", "run_s", "v91_call", "angle_deg", "why"])
        w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} candidate frames -> {out}")


if __name__ == "__main__":
    main()
