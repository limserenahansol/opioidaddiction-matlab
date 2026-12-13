#!/usr/bin/env python3
r"""make_talk_v2.py - the easy talk deck v2 (PI_TALK_EASY_<EN|KR>_v2.pptx in deck\pi_talk_v1\): v1 + 4 slides after
slide 14 with the plain figures on the reward pupil with licking taken out (user 2026-12-13: "make this 3 figures in PI
speaking ppt ! to present to the public easily", "need to explain lick GLM for the public as well").

make_talk_v1.py and talk_content.py are imported READ ONLY: every builder, the notes, every check and the layout are v1's.
This file only points them at the v2 words (talk_content_v2.py), names the outputs v2 and adds what v1 does not know:
  - figures of kind 'extra' = deck\pi_final_v4\extra_20261213_B4_explain\<png> (made by pi_final_v4\code\fig_b4_explain.py,
    whose numbers_used.csv records every printed number and its source); checked: the file exists and every number
    printed on it is in numbers_used.csv;
  - 23 slides instead of 19 (the v1 count check);
  - the deck subject line; the v2 change log (make_talk_v2_changes.csv).
Run:    <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 code\make_talk_v2.py
Render: "<DRIVE_X>:\Program Files\LibreOffice\program\python.exe" ..\pi_final_v3\code\render_nospace_uno.py <pptx> <outdir>
        --png --profile <a fresh absolute folder>
"""
from __future__ import annotations

import datetime
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from pptx import Presentation
from pptx.util import Emu

sys.dont_write_bytecode = True
CODE = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE))
import make_talk_v1 as T1  # noqa: E402  (read only)
import talk_content_v2 as C2  # noqa: E402

P, V = T1.P, T1.V
T1.C = C2
T1.VERSION = "v2"
T1.TPOS = {sid: i + 1 for i, sid in enumerate(C2.ORDER)}
EXTRA = C2.EXTRA
_fig_path_v1, _fig_kind_v1 = T1.fig_path, T1.fig_kind


def fig_path(it):
    return EXTRA / it["fig"][1] if it["fig"][0] == "extra" else _fig_path_v1(it)


def fig_kind(it):
    return "fig" if it["fig"][0] == "extra" else _fig_kind_v1(it)


def content_checks():
    """make_talk_v1.content_checks for 23 slides, plus the 'extra' figures"""
    check = T1.check
    check(0, "talk order = 23 slides, ids unique", len(C2.ORDER) == 23 and len(set(C2.ORDER)) == 23, len(C2.ORDER))
    for sid in C2.ORDER:
        it = C2.S[sid]
        for s in it["src"]:
            check(sid, f"source slide {s} is in PI deck v4.3", s in P.POS, s)
        if it["kind"] == "fig":
            p = fig_path(it)
            check(sid, "figure file exists", p.exists(), p)
            src0 = it["src"][0]
            if it["fig"][0] in ("pi", "user"):
                check(sid, f"figure = the figure of its PI source slide {src0} ({P.POS[src0]})",
                      V.S[src0]["fig"] == it["fig"][1], (V.S[src0]["fig"], it["fig"][1]))
            elif it["fig"][0] == "talk":
                a = np.asarray(Image.open(p).convert("RGB"))
                b = np.asarray(Image.open(T1.V4 / "figs" / V.S[src0]["fig"]).convert("RGB"))
                check(sid, f"cropped figure = top {a.shape[0]} rows of the PI figure of {src0}, pixel for pixel",
                      a.shape[1] == b.shape[1] and np.array_equal(a, b[:a.shape[0]]), (a.shape, b.shape))
                ft = P.FT_V4[src0]["text"]
                check(sid, "reason for the crop: the PI figure's legend block names PI slide numbers",
                      any("slides 25, 30, 59, 65" in t for t in ft), [t for t in ft if "slides" in t][:1])
            else:                                         # 'extra': a plain figure of fig_b4_explain.py
                rows = C2.NUMS[C2.NUMS.figure == it["fig"][1]]
                check(sid, "extra figure: its numbers are recorded in numbers_used.csv (with their sources)",
                      len(rows) > 0 and rows.source.notna().all(), len(rows))
                w, h = Image.open(p).size
                nw, nh = round(P.NATIVE_W * 200), round(5.3 * 200)
                check(sid, "extra figure: the PI figure size (12.3 x 5.3 in at 200 dpi)", (w, h) == (nw, nh), (w, h))
        if it["kind"] == "overview":
            for r in it["rows"]:
                check(sid, "overview row points at talk slides that exist", all(i in T1.TPOS for i in r[4]), r[4])
    check(0, "the 4 new slides follow slide 14", C2.ORDER[C2.ORDER.index("T14") + 1:C2.ORDER.index("T14") + 5] ==
          list(C2.NEW), C2.ORDER)


def build(lang):
    """make_talk_v1.build with the v2 subject line and author"""
    prs = Presentation()
    prs.slide_width, prs.slide_height = Emu(P.SLIDE_W_EMU), Emu(P.SLIDE_H_EMU)
    P.strip_footer_placeholders(prs)
    blank = prs.slide_layouts[6]
    fns = {"title": T1.build_title, "overview": T1.build_overview, "summary": T1.build_summary, "fig": T1.build_fig}
    for sid in C2.ORDER:
        it = C2.S[sid]
        sl = prs.slides.add_slide(blank)
        it.setdefault("slide_text", {})[lang] = fns[it["kind"]](sl, it, lang)
        nts = T1.notes(it, lang)
        T1.M3.set_notes(sl, nts, lang)
        it.setdefault("notes", {})[lang] = nts
    cp = prs.core_properties
    cp.title = f"PI talk deck, easy, {T1.VERSION}" if lang == "EN" else f"발표용 쉬운 덱 {T1.VERSION}"
    cp.subject = (f"Easy talk deck ({lang}) from PI deck v4.3: {len(C2.ORDER)} slides, the speech in the notes; slides "
                  f"15-18 = plain figures on the reward pupil with licking taken out")
    cp.author = cp.last_modified_by = "make_talk_v2.py"
    cp.keywords, cp.comments = "", ""
    cp.created = cp.modified = datetime.datetime.now().replace(microsecond=0)
    cp.revision = 1
    out = T1.TALK / f"PI_TALK_EASY_{lang}_{T1.VERSION}.pptx"
    prs.save(str(out))
    return out


T1.fig_path, T1.fig_kind, T1.content_checks, T1.build = fig_path, fig_kind, content_checks, build

if __name__ == "__main__":
    assert all(not (T1.TALK / f"PI_TALK_EASY_{lg}_v1.pptx").samefile(T1.TALK / f"PI_TALK_EASY_{lg}_v2.pptx")
               for lg in ("EN", "KR") if (T1.TALK / f"PI_TALK_EASY_{lg}_v2.pptx").exists())
    pd.DataFrame(C2.V2_LOG).to_csv(T1.TALK / "make_talk_v2_changes.csv", index=False, encoding="utf-8-sig")
    sys.exit(T1.main())
