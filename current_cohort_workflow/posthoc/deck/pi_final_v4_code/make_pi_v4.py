#!/usr/bin/env python3
r"""make_pi_v4.py - PI deck v4 (user 2026-12-12: 'rearrange and rewrite PI deck again', like the user's U19 deck):
PI_FINAL_EN_v4.pptx + PI_FINAL_KR_v4.pptx in deck\pi_final_v4\. python-pptx only (never PowerPoint COM).

Slides (ORDER in code\v4_content.py, 70):
  1  reading table: one row per part (number badge, part name, its main conclusion, its slide range);
  2  design, 3 how to read the figures;
  then 7 parts + the appendix, each opened by ONE summary slide (what this part is + what we found, each finding with
  its slide numbers; U19 style), then its finding slides: title in plain words + red message (the interpretation) +
  one grey line saying what the stars compare + the figure (amber arrows are drawn in the rule figures; the user's own
  figures, copied unchanged, get red arrows drawn on the slide). No header / footer / slide number on any slide.
Notes of a finding slide: [Plain words] / [What the stars compare] / [Why] / [Source] / [Terms] (v4 words), then
[Statistics and details] = the verified v3.4 notes of that figure (deck\pi_final_v3\spec_A.json / spec_B.json) with
their slide numbers renumbered to this deck; the reward-locked pupil notes put the plain trace before the lick models
(user decision 2026-12-12 'Plain pupil first'). New slides: the design (+ the v3 cover notes), the plain drop-locked
pupil (its numbers read from PUPIL_EVENT_LOCKED window_tests.csv here).
Checks (make_pi_v4_checks.csv; the script exits 1 on any FAIL): the post-hoc guard; coverage (every slide in one part,
every finding slide named in its part's summary); figures exist (rule figures 2460 x 1060 px) and are used once
(picture bytes = file bytes); every number in a title / message / star line is in that slide's verified v3 text, its
figure text or its listed numbers; slide words (no 'same / similar / equal / did not / water / drank', KR '같 / 비슷 / 먹',
no '0 위 / A − P', no bare 'Passive', KR particles attached, no statistics in title / message, no p value in the star
line, days-11-18 'Passive group (own PR)', no 'yoked partner'); notes (no deck history, every EN number in the KR notes
as often); every slide reference renumbered (v3.4 -> v4) and every 'previous / next slide' pointing at its neighbour;
layout (title <= 2 lines, message <= 2 lines, star line <= 2 lines, rule figures placed so their smallest font stays
>= 10 pt, everything inside the slide, text above the figure); no header / footer / date / slide-number placeholder.
Run:    <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 code\make_pi_v4.py
Render: "<DRIVE_X>:\Program Files\LibreOffice\program\python.exe" ..\pi_final_v3\code\render_nospace_uno.py <pptx> <outdir>
        --png --profile <a fresh absolute folder>
"""
from __future__ import annotations

import datetime
import hashlib
import itertools
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE, PP_PLACEHOLDER
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Emu, Inches, Pt

sys.dont_write_bytecode = True
CODE = Path(__file__).resolve().parent
V4 = CODE.parent
V3 = V4.parent / "pi_final_v3"
sys.path.insert(0, str(V3))
sys.path.insert(0, str(CODE))
import make_pi_final_v3 as M3  # noqa: E402  (read only: v3.4 specs + notes, text fitting, word checks)
import v4_content as V  # noqa: E402
import fmt_A  # noqa: E402  (pi_final_v3\code is on the path through M3: the ONE rounding rule)

VERSION = "v4.3"   # v4.3 (12-12 night): the fresh-eyes check fixes of v4_content.py's 'v4.3 fixes' block
PY = r"<PROJECT_ROOT>\tools\.venv\Scripts\python.exe"
GUARD = r"<PROJECT_ROOT>\tools\posthoc\posthoc_guard.py"
PEL = V4.parents[1] / "COMBINED" / "PUPIL_EVENT_LOCKED_20261210" / "tables"

ORDER = list(V.ORDER)
POS = {sid: i + 1 for i, sid in enumerate(ORDER)}
SEC = {d["key"]: d for d in V.SECTIONS}
V34 = list(M3.ORDER)                                   # the v3.4 order (49 slides) the spec notes are numbered in
S3 = {s["id"]: s for s in M3.all_slides()}
FIGTEXT = dict(M3.FIGTEXT)
_FTB = json.loads((V4 / "build_B" / "tables_B" / "figure_text_B.json").read_text(encoding="utf-8"))
FT_B5O = _FTB["figs_B/B5o_drop_traces_equal_access.png"]
# the text of the figures redrawn for v4 (A8pre redrawn in figs_A dev mode, which writes no text record: its two label
# boxes were changed to 'day 14 higher than days 15-16 ...', checked on the picture)
FT_V4 = {"B5o": FT_B5O, "B6": _FTB["figs_B/B6_drug_filter.png"], "A8pre": None}
# v4.1 (user 12-12 'can we also compare across days? ... active baseline vs equal access' + 'not just 하루씩 그림 6장에
# 빨강 · 파랑 별 넣기 but also all others as well having 빨강 · 파랑 별 if necessary'): the figures redrawn with the
# red / blue within-group marks (figs_A dev + figs_B with PI_V4_WITHIN=1; COMBINED\WITHIN_MARKS_20261212\RULES.md and
# DAILY_TRAJECTORY_20261212\RULES_v3.md, sealed before these results); their drawn text is the record of the redraw
V41A = V4 / "build_v41_A"
V41B = V4 / "build_v41_B" / "tables_B"
DTT = V4.parents[1] / "COMBINED" / "DAILY_TRAJECTORY_20261212" / "tables"
REDRAWN41 = {"A2": "A2_how_to_read.png", "A3": "A3_pr_by_phase.png", "A4": "A4_drops.png",
             "A3lpm": "A3lpm_licks_per_min_by_phase.png", "A12bp": "A12bp_bout_starts_by_phase.png",
             "A12ibi": "A12ibi_inter_bout_interval.png", "A4iri": "A4iri_interval_between_drops.png",
             "A13": "A13_returns_after_pause.png", "A11": "A11_first_vs_last5.png", "A12": "A12_bout_starts_switch.png",
             "A8": "A8_T3_day13_to_14-16.png", "A9": "A9_T4_day16_to_17-18.png", "A15pr": "A15pr_day_by_day.png",
             "A15pl": "A15pl_day_by_day.png", "A15lpm": "A15lpm_day_by_day.png", "A15bs": "A15bs_day_by_day.png",
             "A15ibi": "A15ibi_day_by_day.png", "A15iri": "A15iri_day_by_day.png", "B1": "B1_tail_immersion.png",
             "B1h": "B1h_hot.png"}
_FTA41 = json.loads((V41A / "figure_text_v41_A.json").read_text(encoding="utf-8"))
_FTB41 = json.loads((V41B / "figure_text_B.json").read_text(encoding="utf-8"))
for _sid, _f in REDRAWN41.items():
    FT_V4[_sid] = _FTB41[f"figs_B/{_f}"] if _sid.startswith("B") else {"text": _FTA41[_f]}
W41 = pd.concat([pd.read_csv(V41A / "within_v41_A.csv"), pd.read_csv(V41B / "within_v41_B.csv")], ignore_index=True)
W41P = pd.concat([pd.read_csv(V41A / "within_v41_A_panels.csv"), pd.read_csv(V41B / "within_v41_B_panels.csv")],
                 ignore_index=True)
DTW = pd.read_csv(DTT / "within_tests.csv")
DTWP = pd.read_csv(DTT / "within_panel_tests.csv")
DT_MEAS = {"A15pr": "pr", "A15pl": "p_lick", "A15lpm": "lpm", "A15bs": "bout_starts", "A15ibi": "ibi_s",
           "A15iri": "iri_d11"}
TBSG = pd.read_csv(V4.parents[1] / "COMBINED" / "TRANSITION_TRAJECTORIES_20261209" / "behaviour_stopglm" /
                   "tests.csv").set_index("test_id")
REG41 = {"A8": [(14, "Passive"), (14, "Active"), (15, "Active"), (16, "Active"), (15, "Passive"), (16, "Passive")],
         "A9": [(17, "Active"), (17, "Passive"), (18, "Active"), (18, "Passive")]}

# ----------------------------------------------------------------------------------------------- geometry / style
SLIDE_W_EMU, SLIDE_H_EMU = M3.SLIDE_W_EMU, M3.SLIDE_H_EMU
SLIDE_W, SLIDE_H = M3.SLIDE_W, M3.SLIDE_H
LX = 0.45
TW = SLIDE_W - 2 * LX
INS_LR = M3.INS_LR
TOP, BOT = 0.15, 7.38
Y_T, FIG_BOTTOM, FIG_MAX_W = 0.22, 7.32, SLIDE_W - 2 * 0.15
MIN_PLACED_PT = 10.0
SCALE_MIN = MIN_PLACED_PT / M3.MIN_FIG_FONT            # rule figures: smallest font (10.5 pt) stays >= 10 pt
NATIVE_W = 12.3                                        # rule figures: 2460 px at 200 dpi
INK, RED, GREY = RGBColor(0x22, 0x22, 0x22), RGBColor(0xC0, 0x1F, 0x1F), RGBColor(0x59, 0x59, 0x59)
BLUE, ROWFILL, WHITE = RGBColor(0x1D, 0x4E, 0xD8), RGBColor(0xF3, 0xF4, 0xF6), RGBColor(0xFF, 0xFF, 0xFF)
ARROW_RGB = RGBColor(0xC0, 0x39, 0x2B)                 # as the red arrow of the user's U19 deck
SEC_COL = {"D0": "374151", "S1": "0F766E", "S2": "4338CA", "S3": "9A3412", "S4": "7E22CE", "S5": "4D7C0F",
           "S6": "0E7490", "S7": "1F2937", "SX": "6B7280"}
TEAL = RGBColor.from_string("0F766E")
SIZES = {"EN": dict(title=(28, 27, 26, 25, 24, 23, 22, 21, 20), msg=(21, 20, 19, 18, 17, 16, 15),
                    cap=(13.5, 13, 12.5, 12, 11.5, 11, 10.5)),
         "KR": dict(title=(26, 25, 24, 23, 22, 21, 20, 19), msg=(20, 19, 18, 17, 16, 15, 14),
                    cap=(13, 12.5, 12, 11.5, 11, 10.5))}
# red arrows on the user's own figures (fractions of the image width / height: tail -> head), each placed by eye on
# the part the slide's message is about (checked on the rendered slides)
ARROWS = {
    "U_WHY": [((0.088, 0.680), (0.120, 0.545))],      # v4.3: the falling reward rate just BEFORE the first long pause
                                                      # (v4.2 pointed into the decay that the pause itself causes)
    "U_CUT": [((0.792, 0.530), (0.792, 0.314))],      # the gap: natural-reward days above morphine days at every cut
    "U_RR": [((0.470, 0.220), (0.411, 0.300))],       # Withdrawal (natural reward): the highest reward-rate AUC
    "U_DRUG": [((0.215, 0.400), (0.187, 0.520))],     # reward-rate AUC on morphine days (0.60)
    "U_TS": [((0.195, 0.095), (0.148, 0.128)),        # Active: drug factor up (pushes to keep seeking)
             ((0.160, 0.828), (0.115, 0.860))],       # Passive-group mouse: drug factor down (pushes to stop)
    "U_4P": [((0.8715, 0.427), (0.8975, 0.297))],     # panel D, Passive group, Equal Access vs Baseline (1.74x)
    "U_4N": [((0.932, 0.650), (0.9095, 0.520))],      # panel D, Passive group, Equal Access vs Baseline (new cohort)
}
NEIGHBOUR_REFS = {"A8": ("next", "A8pre"), "A9": ("next", "A9t1"), "A10d15": ("previous", "A10"),
                  "B11a": ("previous", "B11")}
MSG_MAX = 150
CHECKS: list = []
LAYOUT: list = []
REMAP_LOG: list = []


def check(slide, what, cond, detail=""):
    CHECKS.append(dict(slide=slide, check=what, ok=bool(cond), detail=str(detail)[:400]))
    return bool(cond)


def fill(t):
    """{SLIDE_ID} -> this deck's slide number"""
    def rep(m):
        assert m.group(1) in POS, m.group(0)
        return str(POS[m.group(1)])
    return re.sub(r"\{(\w+)\}", rep, t)


# ----------------------------------------------------------------------------------------------- slide list
def slide_list():
    out, cur = [], None
    for sid in ORDER:
        if sid == "TOC":
            out.append(dict(id=sid, kind="toc", sec="D0"))
        elif sid in SEC:
            cur = sid
            out.append(dict(id=sid, kind="section", sec=sid))
        else:
            it = dict(V.S[sid], id=sid, sec=cur or "D0")
            it["path"] = V4 / ("figs_user" if it["kind"] == "user" else "figs") / it["fig"]
            out.append(it)
    return out


def section_members():
    mem, cur = {}, None
    for sid in ORDER:
        if sid in SEC:
            cur = sid
            mem[cur] = []
        elif cur and sid != "TOC":
            mem[cur].append(sid)
    return mem


def runs_text(nums):
    """5, 6, 8, 9, 10, 11 -> '5, 6, 8-11' (runs of 3 or more as a range)"""
    nums = sorted(nums)
    out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        out += [f"{nums[i]}-{nums[j]}"] if j - i >= 2 else [str(n) for n in nums[i:j + 1]]
        i = j + 1
    return ", ".join(out)


def ref_text(ids, lang):
    nums = sorted(POS[i] for i in ids)
    t = runs_text(nums)
    if lang == "KR":
        return f"→ {t}번"
    return f"→ slide {t}" if len(nums) == 1 else f"→ slides {t}"


# ----------------------------------------------------------------------------------------------- text fitting
# terms of the glossary (deck\PI_TERMS_20261210) never split over two lines, and a number never split from its unit
TERMS2 = ("reward rate", "natural reward", "natural-reward days", "yoke pair", "yoke pairs", "Equal Access",
          "drug filter", "drug factor", "addiction score", "inter-bout interval", "bout starts / min", "분당 bout 시작",
          "group decoder", "그룹 decoder", "substance decoder", "pause GLM", "lick GLM", "own PR", "REENG P2", "ILI peak",
          "ILI 봉우리", "meta-RPE recovery", "instant switch", "held out", "Straub tail", "interval between drops",
          "drop 사이 간격", "post-drop pause", "p(lick)", "licks/min", "Passive group", "Passive 그룹")


def extra_bad(a, b):
    if re.search(r"\d$", a) and re.match(r"(?:s|ms|min|%|×)(?=$|[\s,.;:)])", b):
        return "number split from its unit"
    j, cut = a + " " + b, len(a)
    for t in TERMS2:
        for m in re.finditer(re.escape(t), j):
            if m.start() < cut < m.end():
                return f"term split: {t}"
    return ""


def bad2(a, b):
    return M3.bad_break(a, b) or extra_bad(a, b)


def _greedy(words, size, bold, n, fw):
    lines, cur = [], []
    for w in words:
        if cur and M3.width_in(" ".join(cur + [w]), size, bold) > fw:
            lines.append(" ".join(cur))
            cur = [w]
        else:
            cur.append(w)
    if cur:
        lines.append(" ".join(cur))
    if any(M3.width_in(g, size, bold) > fw for g in lines):
        return None
    for i in range(len(lines) - 1):                    # one pass: move a word down across a bad break
        why = bad2(lines[i], lines[i + 1])
        if why and why != "one-word last line":
            a = lines[i].split(" ")
            if len(a) > 1 and M3.width_in(a[-1] + " " + lines[i + 1], size, bold) <= fw:
                lines[i], lines[i + 1] = " ".join(a[:-1]), a[-1] + " " + lines[i + 1]
    return lines if len(lines) <= n else None


def wrap(text, size, bold, n, fw):
    text = " ".join(g.strip() for g in text.split("\n"))
    words = text.split(" ")
    if n == 1:
        return [text] if M3.width_in(text, size, bold) <= fw else None
    if n > 3 or len(words) > 45:
        return _greedy(words, size, bold, n, fw)
    best = None
    for cuts in itertools.combinations(range(1, len(words)), n - 1):
        idx = (0, *cuts, len(words))
        lines = [" ".join(words[a:b]) for a, b in zip(idx, idx[1:])]
        w = [M3.width_in(g, size, bold) for g in lines]
        if max(w) > fw or min(w) < 0.35 * max(w) or any(bad2(a, b) for a, b in zip(lines, lines[1:])):
            continue
        cost = max(w) + (0.6 if w[-1] > w[0] * 1.15 else 0.0) - sum(M3.break_bonus(g) for g in lines[:-1]) \
            + sum(0.8 for a, b in zip(lines, lines[1:]) if re.search(r"[A-Za-z]$", a) and M3._hangul(b[0]))
        if best is None or cost < best[0]:
            best = (cost, lines)
    return best[1] if best else None


def fit_lines(text, size, bold, max_lines, fw):
    for n in range(1, max_lines + 1):
        r = wrap(text, size, bold, n, fw)
        if r:
            return r
    return None


def fit(text, sizes, bold, max_lines, box_w, max_h=None, para=False):
    """largest size whose lines fit in max_lines (and max_h): (size, lines); para = fill each line (a paragraph)"""
    fw = box_w - 2 * INS_LR - 0.15
    for s in sizes:
        ln = (_greedy(" ".join(g.strip() for g in text.split("\n")).split(" "), s, bold, max_lines, fw) if para else
              fit_lines(text, s, bold, max_lines, fw))
        if ln and (max_h is None or M3.text_h(ln, s) <= max_h):
            return s, ln
    raise AssertionError(("no fit", text[:80], box_w, max_lines))


def common_fit(texts, sizes, bold, max_lines, box_w, max_h=None):
    """ONE size for a column of a table (every row fits at it): (size, [lines per row])"""
    fw = box_w - 2 * INS_LR - 0.15
    for s in sizes:
        res = [fit_lines(t, s, bold, max_lines, fw) for t in texts]
        if all(r and (max_h is None or M3.text_h(r, s) <= max_h) for r in res):
            return s, res
    raise AssertionError(("no common fit", texts[0][:60], box_w, max_lines))


def add_text(sl, x, y, w, h, lines, size, bold, rgb, lang, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP):
    return M3.add_text(sl, x, y, w, h, lines, size, bold, rgb, lang, align, anchor)


def no_shadow(shp):
    """no theme style on a drawn shape: LibreOffice draws the theme's shadow (effectRef) even under an empty effectLst;
    fill, line and text colour are all set on the shape itself"""
    shp.shadow.inherit = False
    st = shp._element.find(qn("p:style"))
    if st is not None:
        shp._element.remove(st)


def rect(sl, x, y, w, h, rgb, shape=MSO_SHAPE.RECTANGLE):
    shp = sl.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    shp.fill.solid()
    shp.fill.fore_color.rgb = rgb
    shp.line.fill.background()
    no_shadow(shp)
    return shp


def badge(sl, x, y, w, h, text, rgb, lang, size):
    shp = rect(sl, x, y, w, h, rgb, MSO_SHAPE.ROUNDED_RECTANGLE)
    tf = shp.text_frame
    tf.margin_left = tf.margin_right = Inches(0.03)
    tf.margin_top = tf.margin_bottom = Inches(0.0)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.word_wrap = False
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    r = p.add_run()
    r.text = text
    M3.style_run(r, size, True, WHITE, lang)
    return shp


def hline(sl, x0, x1, y, rgb, pt=1.25):
    c = sl.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x0), Inches(y), Inches(x1), Inches(y))
    c.line.color.rgb = rgb
    c.line.width = Pt(pt)
    st = c._element.find(qn("p:style"))
    if st is not None:
        c._element.remove(st)
    return c


def arrow(sl, x0, y0, x1, y1):
    c = sl.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x0), Inches(y0), Inches(x1), Inches(y1))
    c.line.color.rgb = ARROW_RGB
    c.line.width = Pt(3.5)
    ln = c.line._get_or_add_ln()
    ln.append(ln.makeelement(qn("a:tailEnd"), {"type": "triangle", "w": "med", "len": "med"}))
    st = c._element.find(qn("p:style"))
    if st is not None:
        c._element.remove(st)
    return c


# ----------------------------------------------------------------------------------------------- notes
EN_REF = re.compile(r"(?<!summary )(?<!v2 )\b(slides?) (\d+(?:(?:, | and )\d+)*)")
KR_LIST = re.compile(r"(?<![\d.,])((?:\d+ · )+\d+)번 슬라이드")
KR_WELCH = re.compile(r"(?<![\d.,])(\d+)번 \(Welch t\) 과 ((?:\d+ · )*\d+)번")
KR_ONE = re.compile(r"(?<![\d.,\x00])(\d+)번 슬라이드")
EXC_NUM = re.compile(r"(?<![\d.])(39|45|47|48|49)(?= = )")


def m34(n, sid, lang):
    old = V34[int(n) - 1]
    assert old in POS, (sid, lang, n, old)
    REMAP_LOG.append(dict(slide=sid, lang=lang, v34=int(n), v34_id=old, v4=POS[old]))
    return str(POS[old])


def remap(text, sid, lang):
    """the v3.4 slide numbers of one notes paragraph -> this deck's numbers"""
    prot = lambda s: "\x00" + s + "\x00"                # noqa: E731  (a renumbered number is not renumbered again)
    if sid == "A2" and (text.startswith("[Exceptions]") or text.startswith("[예외]")):
        text = EXC_NUM.sub(lambda m: prot(m34(m.group(1), sid, lang)), text)
    if lang == "EN":
        text = EN_REF.sub(lambda m: m.group(1) + " " + re.sub(r"\x00?\d+\x00?", lambda x: x.group(0) if "\x00" in
                          x.group(0) else m34(x.group(0), sid, lang), m.group(2)), text)
    else:
        text = KR_LIST.sub(lambda m: " · ".join(prot(m34(x, sid, lang)) for x in m.group(1).split(" · ")) +
                           "번 슬라이드", text)
        text = KR_WELCH.sub(lambda m: prot(m34(m.group(1), sid, lang)) + "번 (Welch t) 과 " +
                            " · ".join(prot(m34(x, sid, lang)) for x in m.group(2).split(" · ")) + "번", text)
        text = KR_ONE.sub(lambda m: m34(m.group(1), sid, lang) + "번 슬라이드", text)
    return text.replace("\x00", "")


def count_refs(text, sid, lang):
    """how many slide numbers one paragraph names (the same patterns as remap)"""
    n = 0
    if sid == "A2" and (text.startswith("[Exceptions]") or text.startswith("[예외]")):
        n += len(EXC_NUM.findall(text))
    if lang == "EN":
        n += sum(len(re.findall(r"\d+", m.group(2))) for m in EN_REF.finditer(text))
    else:
        t = text
        for m in KR_LIST.finditer(t):
            n += len(m.group(1).split(" · "))
        t = KR_LIST.sub("", t)
        for m in KR_WELCH.finditer(t):
            n += 1 + len(m.group(2).split(" · "))
        t = KR_WELCH.sub("", t)
        n += len(KR_ONE.findall(t))
    return n


def plain_first(sid, paras, lang):
    """reward-locked pupil notes: the plain (raw) trace before the lick models (user decision 2026-12-12)"""
    en = lang == "EN"
    if sid in ("B5", "B5o"):
        lick, new = ("[Lick GLM first]", "[Lick GLM]") if en else ("[lick GLM 먼저]", "[lick GLM]")
        raw = "[Raw trace" if en else "[raw trace"
        after = ("[Lick-bout-locked" if en else "[lick-bout") if sid == "B5o" else raw
        i = [k for k, p in enumerate(paras) if p.startswith(lick)]
        assert len(i) == 1 and sum(p.startswith(raw) for p in paras) == 1, (sid, lang)
        p = paras.pop(i[0]).replace(lick, new, 1)
        j = [k for k, q in enumerate(paras) if q.startswith(after)]
        assert len(j) == 1, (sid, lang, after)
        paras.insert(j[0] + 1, p)
    if sid == "B4":
        subs = ([("[Lick model first] (the user's choice for this slide)",
                  "[Lick model] (this appendix slide; the main pupil slides show the plain comparison first, user "
                  "decision 2026-12-12 'Plain pupil first')"),
                 ("[Lick model first] below", "[Lick model] below"),
                 ("the drop-locked pupil trace of the next two slides",
                  f"the drop-locked pupil trace of slides {POS['B5']}-{POS['B5o']}")] if en else
                [("[lick 모델 먼저] (이 슬라이드에 대한 사용자 선택)",
                  "[lick 모델] (이 부록 슬라이드; 본문 동공 슬라이드는 보정 없는 비교가 먼저, 사용자 2026-12-12 결정 "
                  "'Plain pupil first')"),
                 ("아래 [lick 모델 먼저]", "아래 [lick 모델]"),
                 ("다음 두 슬라이드의 drop 에 맞춘 동공 trace",
                  f"{POS['B5']}-{POS['B5o']}번 슬라이드의 drop 에 맞춘 동공 trace")])
        txt = "\n".join(paras)
        for o, n in subs:
            assert txt.count(o) == 1, (sid, lang, o)
            txt = txt.replace(o, n)
        paras[:] = txt.split("\n")
    return paras


# words of the v3.4 day-by-day notes (never built into a checked deck) that the deck's word rule bans ('same' / '같은'):
# the meaning kept, the word changed (every replacement counted in the checks)
V34_WORDS = [("(a cohort panel: the same tests inside the cohort, BH inside it)",
              "(a cohort panel: these tests run inside the cohort, BH inside it)"),
             ("(코호트 칸: 그 코호트 안에서 같은 검정, 그 안에서 BH)", "(코호트 칸: 이 검정을 그 코호트 안에서, 그 안에서 BH)"),
             ("licks/min phase 슬라이드와 같은 정의", "licks/min phase 슬라이드의 정의 그대로"),
             ("licks/min 과 같은 정의", "licks/min 의 정의 그대로"),
             ("(each next drop needs 2-11 licks, the same work for every mouse)",
              "(each next drop needs 2-11 licks, set by the PR rule for every mouse)"),
             # v4.3 (fresh-eyes check 12-12): a pointer to another deck read as this deck's slide 5; TST now has its slide;
             # the grip-loss line did not say which way the difference is taken
             ("(the user's pre-registered m18 rule; = PI summary slide 5)",
              "(the user's pre-registered m18 rule; = the day-by-day p(lick) slide of part 1)"),
             ("(사용자의 사전 등록 m18 규칙; = PI summary 5번)", "(사용자의 사전 등록 m18 규칙; = 1부의 하루씩 본 p(lick) 슬라이드)"),
             ("[Not claimed: the rest of HOT and TST]",
              "[Not claimed: the rest of HOT; TST has its own slide in part 3 (a weak result, both cohorts together only)]"),
             ("[주장 안 함: HOT 나머지와 TST]", "[주장 안 함: HOT 나머지; TST는 3부의 자기 슬라이드 (두 코호트를 합쳐야만 보이는 약한 결과)]"),
             ("[Registered, assays_models] Active", "[Registered, assays_models; grip loss = natural-reward − morphine-day "
              "AUC] Active"),
             ("[등록, assays_models] Active", "[등록, assays_models; grip loss = natural reward 날 − 모르핀 날 AUC] Active")]
V34_WORD_LOG: list = []


def v3_notes(sid, lang):
    key = "notes_en" if lang == "EN" else "notes_kr"
    src = {"DESIGN": "A1"}.get(sid, sid)
    if src not in S3:
        return []
    paras = []
    for p in S3[src][key]:
        for o, n in V34_WORDS:
            if o in p:
                V34_WORD_LOG.append(dict(slide=sid, lang=lang, old=o, new=n, count=p.count(o)))
                p = p.replace(o, n)
        k = count_refs(p, sid, lang)
        n0 = len(REMAP_LOG)
        q = remap(p, sid, lang)
        check(sid, f"{lang} notes: every slide number renumbered (v3.4 -> v4)", len(REMAP_LOG) - n0 == k,
              (k, len(REMAP_LOG) - n0, p[:80]))
        paras.append(q)
    return plain_first(sid, paras, lang)


def p_raw_notes(lang):
    T = pd.read_csv(PEL / "window_tests.csv")
    T = T[(T.lock == "drop") & (T.window == "W05")].set_index("phase")
    Mk = pd.read_csv(V4 / "tables_v4_pupil_raw_marks.csv")
    en = lang == "EN"
    rows = []
    for ph in ["Baseline", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]:
        r = T.loc[ph]
        ci = (f"95 % CI {fmt_A.f_f2(r.ci_lo)} to {fmt_A.f_f2(r.ci_hi)}" if en else
              f"95 % CI {fmt_A.f_f2(r.ci_lo)} ~ {fmt_A.f_f2(r.ci_hi)}")
        if en:
            s = (f"{ph}: d {fmt_A.f_e(r.effect)} % points ({ci}), {int(r.k_pos)} of {int(r.n_families)} yoke pairs A > P, "
                 f"sign-flip p {fmt_A.f_p(r.signflip_p)}" + (" (registered, quoted)" if ph == "Yoked" else
                                                             f", BH q {fmt_A.f_p(r.bh_q)}") +
                 f" (previous mean d {fmt_A.f_e(r.mean_d_prev)}, {int(r.k_pos_prev)} of {int(r.n_prev)} A > P; new "
                 f"{fmt_A.f_e(r.mean_d_new)}, {int(r.k_pos_new)} of {int(r.n_new)} A > P)")
        else:
            s = (f"{ph}: d {fmt_A.f_e(r.effect)} % 점 ({ci}), yoke pair {int(r.n_families)}개 중 {int(r.k_pos)}개 A > P, "
                 f"sign-flip p {fmt_A.f_p(r.signflip_p)}" + (" (등록, 인용)" if ph == "Yoked" else
                                                             f", BH q {fmt_A.f_p(r.bh_q)}") +
                 f" (이전 평균 d {fmt_A.f_e(r.mean_d_prev)}, {int(r.n_prev)}개 중 {int(r.k_pos_prev)}개 A > P; 새 "
                 f"{fmt_A.f_e(r.mean_d_new)}, {int(r.n_new)}개 중 {int(r.k_pos_new)}개 A > P)")
        rows.append(s)
    marks = []
    for ph in ["Baseline", "Yoked", "Equal Access", "Withdrawal", "Re-exposure"]:
        v = [Mk[(Mk.panel == pn) & (Mk.phase == ph)].shown.iloc[0] for pn in ("prev", "new", "both")]
        marks.append(f"{ph} " + " / ".join(fmt_A.f_p(x) for x in v))
    new_min = fmt_A.f_p(Mk[Mk.panel == "new"].p.min())
    if en:
        return ["[One cohort, yoke pairs, drop 0-5 s, % points] " + "; ".join(rows) + ". Exploratory (PUPIL_EVENT_LOCKED "
                "RULES sealed before the results); the Yoked test is the registered one, quoted as registered.",
                "[Figure marks] Active vs Passive group: yoke-pair exact sign-flip of the drawn values (Yoked p as "
                "registered; the other phases BH q over the package's 8 drop-window tests: 0-5 s and 5-10 s x 4 phases), "
                "previous / new / both cohorts: " + "; ".join(marks) + f". New cohort alone (2 yoke pairs): smallest p "
                f"{new_min} (cannot reach 0.05).",
                "[★11 intake] " + V.ST11_EN + f" (slide {POS['A4']})",
                "[Source] COMBINED/PUPIL_EVENT_LOCKED_20261210/tables/mouse_phase_windows.csv (lock = drop, W05), "
                "window_tests.csv; figure = deck/pi_final_v4/code/v4_figs.py (the figure rule, fig_grammar); marks = "
                "tables_v4_pupil_raw_marks.csv (the both-cohort marks asserted = the package's tests)."]
    return ["[한 코호트, yoke pair, drop 0-5 s, % 점] " + "; ".join(rows) + ". 탐색 분석 (PUPIL_EVENT_LOCKED RULES, 결과 전 "
            "봉인); Yoked 검정은 등록된 검정, 등록된 그대로 인용.",
            "[그림 표시] Active vs Passive 그룹: 그린 값의 yoke pair 정확 sign-flip (Yoked = 등록된 p; 나머지 phase = 패키지의 "
            "drop 창 검정 8개 (0-5 s, 5-10 s x 4 phase)에 BH 한 q), 이전 / 새 / 두 코호트: " + "; ".join(marks) +
            f". 새 코호트만 (yoke pair 2개): 가장 작은 p {new_min} (0.05에 닿을 수 없음).",
            "[★11 섭취] " + V.ST11_KR + f" ({POS['A4']}번 슬라이드)",
            "[출처] COMBINED/PUPIL_EVENT_LOCKED_20261210/tables/mouse_phase_windows.csv (lock = drop, W05), "
            "window_tests.csv; 그림 = deck/pi_final_v4/code/v4_figs.py (그림 규칙, fig_grammar); 표시 = "
            "tables_v4_pupil_raw_marks.csv (두 코호트 표시 = 패키지 검정과 일치, 확인함)."]


def a2_extra(lang):
    users = [POS[s] for s in ORDER if s in V.S and V.S[s]["kind"] == "user"]
    if lang == "EN":
        return (f"[User figures] slides {runs_text(users)} are the user's own pause figures (previous cohort, Nov-2026 "
                f"analysis, copied unchanged; slide {POS['U_4N']} = the user's figure code rerun on the new cohort), not "
                f"drawn by this rule; the red arrow on them is drawn on the slide (where to look). Slide {POS['DESIGN']} = "
                "the design figure.")
    return (f"[사용자 그림] {runs_text(users)}번 슬라이드는 사용자의 pause 그림 (이전 코호트, 2026-11 분석, 그대로 복사; "
            f"{POS['U_4N']}번 = 사용자 그림 코드를 새 코호트에 다시 돌린 것)이라 이 규칙 그림이 아님; 그 위의 빨간 화살표는 "
            f"슬라이드에 그린 것 (볼 곳). {POS['DESIGN']}번 슬라이드 = 설계 그림.")


def star_words(cap, lang):
    if lang == "EN":
        return re.sub(r"(^|· )(Black|Red / blue|Red|Blue)( = )", r"\1\2 stars\3", cap)
    return re.sub(r"(^|· )(빨강 / 파랑)( = )", r"\1\2 별\3", cap)



# ----------------------------------------------------------------------------------------------- v4.2 notes
TLT = V4.parents[1] / "COMBINED" / "TST_LAG_20261212" / "tables"
_FTA8 = V4 / "build_A8pre" / "figure_text_v41_A.json"
if _FTA8.exists():                      # v4.2: A8pre redrawn with the Passive lag (its drawn text = the record)
    FT_V4["A8pre"] = {"text": json.loads(_FTA8.read_text(encoding="utf-8"))["A8pre_preregistered.png"]}


def nonexpert_note(sid, lang):
    """[For non-experts]: what was measured, how to read the figure, the stars, the meaning, the caution (v4_content)"""
    if sid not in V.NONEXP:
        return None
    k = 0 if lang == "KR" else 1
    meas, ft, stars, caut, mkr, men = V.NONEXP[sid]
    parts = []
    if meas:
        parts.append(("무엇을 쟀나: " if lang == "KR" else "What was measured: ") +
                     " ".join(V.MEAS_PLAIN[m][k] for m in meas))
    if ft:
        parts.append(V.FIG_PLAIN[ft][k])
    if stars:                                          # v4.3: a slide may name its own star text (V.STAR_VAR)
        parts.append(V.STAR_VAR[stars][k] if isinstance(stars, str) else V.STAR_PLAIN[k])
    parts.append(fill(mkr if lang == "KR" else men))
    if caut:
        parts.append(V.CAUTION_11[k])
    return f"{V.WORDS[lang.lower()]['nonexp']} " + " ".join(parts)


def tst_notes(lang):
    """B1t: every number of the TST slide (COMBINED/TST_LAG_20261212, sealed, exploratory)"""
    F = fmt_A
    T = pd.read_csv(TLT / "tests.csv").set_index("test_id")
    PN = pd.read_csv(TLT / "panel_tests.csv")
    out = []
    bl, wl = [], []
    for d in (5, 10, 13, 16, 18):
        r = T.loc[f"TST_fam_d{d}"]
        pp = PN[(PN.test_id == f"TST_fam_d{d}")].set_index("panel")
        if lang == "EN":
            bl.append(f"day {d}: d {F.f_e(r.effect)} % points (95 % CI {F.f_e(r.ci_lo)} to {F.f_e(r.ci_hi)}), Active "
                      f"higher in {int(r.n_pos)} of {int(r.n_families)} yoke pairs, sign-flip p {F.f_p(r.p_signflip)}; "
                      f"stratified p {F.f_p(r.p_strat)}; heterogeneity p {F.f_p(r.p_het)} (previous {F.f_e(r.effect_prev)}, "
                      f"new {F.f_e(r.effect_new)}); cohort panels p previous / new {F.f_p(pp.loc['prev', 'p'])} / "
                      f"{F.f_p(pp.loc['new', 'p'])}")
        else:
            bl.append(f"{d}일: d {F.f_e(r.effect)} % 점 (95 % CI {F.f_e(r.ci_lo)} ~ {F.f_e(r.ci_hi)}), yoke pair "
                      f"{int(r.n_families)}개 중 {int(r.n_pos)}개 A > P, sign-flip p {F.f_p(r.p_signflip)}; 층화 p "
                      f"{F.f_p(r.p_strat)}; 이질성 p {F.f_p(r.p_het)} (이전 {F.f_e(r.effect_prev)}, 새 {F.f_e(r.effect_new)}); "
                      f"코호트 칸 p 이전 / 새 {F.f_p(pp.loc['prev', 'p'])} / {F.f_p(pp.loc['new', 'p'])}")
    for d in (10, 13, 16, 18):
        for g in ("Active", "Passive"):
            r = T.loc[f"TST_within_d{d}_{g}"]
            pp = PN[(PN.test_id == f"TST_within_d{d}_{g}")].set_index("panel")
            gg = "Active" if g == "Active" else ("Passive group" if lang == "EN" else "Passive 그룹")
            if lang == "EN":
                wl.append(f"{gg}, day {d} − day 5: {F.f_e(r.effect)} (95 % CI {F.f_e(r.ci_lo)} to {F.f_e(r.ci_hi)}), "
                          f"{int(r.n_pos)} of {int(r.n)} up, {int(r.n_neg)} down; Wilcoxon p {F.f_p(r.p_wilcoxon)}, BH q "
                          f"{F.f_p(r.q_bh)}; cohort panels q previous / new {F.f_p(pp.loc['prev', 'q'])} / "
                          f"{F.f_p(pp.loc['new', 'q'])}")
            else:
                wl.append(f"{gg}, {d}일 − 5일: {F.f_e(r.effect)} (95 % CI {F.f_e(r.ci_lo)} ~ {F.f_e(r.ci_hi)}), "
                          f"{int(r.n)}마리 중 {int(r.n_pos)} 증가 / {int(r.n_neg)} 감소; Wilcoxon p {F.f_p(r.p_wilcoxon)}, "
                          f"BH q {F.f_p(r.q_bh)}; 코호트 칸 q 이전 / 새 {F.f_p(pp.loc['prev', 'q'])} / "
                          f"{F.f_p(pp.loc['new', 'q'])}")
    if lang == "EN":
        out.append("[Active vs Passive group, yoke pairs, TST % non-moving, per test day; no correction across days] "
                   + "; ".join(bl) + ".")
        out.append("[Within-group change vs own day 5 (red / blue), exact Wilcoxon signed-rank, BH over the 8] "
                   + "; ".join(wl) + ".")
        out.append("[Reading] Only with both cohorts together: day 16 the Passive group higher, day 18 Active higher; "
                   "neither cohort alone reaches p < 0.05 (new cohort, 4 yoke pairs: smallest p 0.125), and the cohorts "
                   "were scored differently (new automatic model, previous hand scores), so the combined result is weak. "
                   "With BH over the 5 test days neither day would stay below 0.05.")
    else:
        out.append("[Active vs Passive 그룹, yoke pair, TST % non-moving, 검사 날마다; 날 사이 보정 없음] " + "; ".join(bl) + ".")
        out.append("[그룹 안 변화, 자기 5일 대비 (빨강 / 파랑), 정확 Wilcoxon signed-rank, 이 8개에 BH] " + "; ".join(wl) + ".")
        out.append("[읽기] 두 코호트를 합쳐야만: 16일 Passive 그룹 높음, 18일 Active 높음; 코호트 하나로는 p < 0.05 에 닿지 "
                   "않음 (새 코호트 yoke pair 4개: 가장 작은 p 0.125), 두 코호트의 채점 방법이 다름 (새 = 자동 모델, 이전 = 손 "
                   "채점) → 합친 결과는 약함. 검사 날 5개에 BH 를 하면 어느 날도 0.05 아래에 남지 않음.")
    return out


def lag_notes(lang):
    """A8pre: the Passive-group lag (not registered; COMBINED/TST_LAG_20261212, sealed, exploratory)"""
    F = fmt_A
    T = pd.read_csv(TLT / "tests.csv").set_index("test_id")
    PN = pd.read_csv(TLT / "panel_tests.csv")
    l1, l2 = T.loc["LAG_L1_Passive_vs0"], T.loc["LAG_L2_AvsP"]
    p1 = PN[PN.test_id == "LAG_L1_Passive_vs0"].set_index("panel")
    p2 = PN[PN.test_id == "LAG_L2_AvsP"].set_index("panel")
    if lang == "EN":
        return [f"[Passive-group lag, not registered (blue / black at the lag)] lag = day-14 p(lick) − mean of days 15-16, "
                f"the registered formula. Passive group: mean {F.f_e(l1.effect)} (95 % CI {F.f_e(l1.ci_lo)} to "
                f"{F.f_e(l1.ci_hi)}), {int(l1.n_pos)} of {int(l1.n)} mice above, {int(l1.n_neg)} below; Wilcoxon p "
                f"{F.f_p(l1.p_wilcoxon)} (one-sample t p {F.f_p(l1.p_t1)}); cohort panels p previous / new "
                f"{F.f_p(p1.loc['prev', 'p'])} / {F.f_p(p1.loc['new', 'p'])} -> no detectable lag. Active vs Passive group: "
                f"d {F.f_e(l2.effect)} (95 % CI {F.f_e(l2.ci_lo)} to {F.f_e(l2.ci_hi)}), Active larger in {int(l2.n_pos)} of "
                f"{int(l2.n_families)} yoke pairs, sign-flip p {F.f_p(l2.p_signflip)}; stratified p {F.f_p(l2.p_strat)}; "
                f"heterogeneity p {F.f_p(l2.p_het)} (previous {F.f_e(l2.effect_prev)}, new {F.f_e(l2.effect_new)}); cohort "
                f"panels p previous / new {F.f_p(p2.loc['prev', 'p'])} / {F.f_p(p2.loc['new', 'p'])}. Exploratory, no "
                f"correction; the registered P1 / S1-S4 above are unchanged."]
    return [f"[Passive 그룹 lag, 등록 밖 (lag 칸의 파랑 / 검정)] lag = 14일 p(lick) − 15-16일 평균, 등록된 식 그대로. Passive "
            f"그룹: 평균 {F.f_e(l1.effect)} (95 % CI {F.f_e(l1.ci_lo)} ~ {F.f_e(l1.ci_hi)}), {int(l1.n)}마리 중 {int(l1.n_pos)} "
            f"위, {int(l1.n_neg)} 아래; Wilcoxon p {F.f_p(l1.p_wilcoxon)} (one-sample t p {F.f_p(l1.p_t1)}); 코호트 칸 p 이전 "
            f"/ 새 {F.f_p(p1.loc['prev', 'p'])} / {F.f_p(p1.loc['new', 'p'])} -> lag 안 보임. Active vs Passive 그룹: d "
            f"{F.f_e(l2.effect)} (95 % CI {F.f_e(l2.ci_lo)} ~ {F.f_e(l2.ci_hi)}), yoke pair {int(l2.n_families)}개 중 "
            f"{int(l2.n_pos)}개 Active 가 큼, sign-flip p {F.f_p(l2.p_signflip)}; 층화 p {F.f_p(l2.p_strat)}; 이질성 p "
            f"{F.f_p(l2.p_het)} (이전 {F.f_e(l2.effect_prev)}, 새 {F.f_e(l2.effect_new)}); 코호트 칸 p 이전 / 새 "
            f"{F.f_p(p2.loc['prev', 'p'])} / {F.f_p(p2.loc['new', 'p'])}. 탐색, 보정 없음; 위의 등록된 P1 / S1-S4 는 그대로."]


# ----------------------------------------------------------------------------------------------- v4.1 within notes
def _kr_col(c):
    c = re.sub(r"^day (\d+)$", r"\1일", str(c))
    c = re.sub(r" d(\d+(?:-\d+)?)$", r" \1일", c)
    return re.sub(r"^(\d+→\d+)$", r"\1일", c)


def _wline(lang, grp, col, ref, r, qp, qn):
    F = fmt_A
    g = ("Active" if grp == "Active" else ("Passive group" if lang == "EN" else "Passive 그룹"))
    eff, lo, hi = F.f_e(r["effect"]), F.f_e(r["ci_lo"]), F.f_e(r["ci_hi"])
    n, up, dn = int(r["n"]), int(r["n_pos"]), int(r["n_neg"])
    pw, q, ph = F.f_p(r["p_wilcoxon"]), F.f_p(r["q_bh"]), F.f_p(r["p_het"])
    ep, en_ = F.f_e(r["effect_prev"]), F.f_e(r["effect_new"])
    if lang == "EN":
        what = f"{g}, {col}" + ("" if ref == "0" else f" − {ref}")
        return (f"{what}: {eff} (95 % CI {lo} to {hi}), {up} of {n} up, {dn} down; Wilcoxon p {pw}, BH q {q}; "
                f"previous {ep}, new {en_} (heterogeneity p {ph}); cohort panels q previous / new {qp} / {qn}")
    what = f"{g}, {_kr_col(col)}" + ("" if ref == "0" else f" − {_kr_col(ref)}")
    return (f"{what}: {eff} (95 % CI {lo} ~ {hi}), {n}마리 중 {up} 증가 / {dn} 감소; Wilcoxon p {pw}, BH q {q}; "
            f"이전 {ep}, 새 {en_} (이질성 p {ph}); 코호트 칸 q 이전 / 새 {qp} / {qn}")


def within_notes(sid, lang):
    """v4.1: the red / blue marks' numbers (every test drawn on the slide, from the tables the figure code wrote)"""
    F = fmt_A
    out = []
    if sid in DT_MEAS:
        T = DTW[DTW.measure == DT_MEAS[sid]]
        PN = DTWP[DTWP.measure == DT_MEAS[sid]]
        m = len(T)
        out.append(f"[Within-group change (red / blue)] each phase mean vs the group's own Baseline mean, per mouse; exact "
                   f"Wilcoxon signed-rank, BH over the {m} tests in each panel (DAILY_TRAJECTORY RULES_v3, sealed "
                   f"2026-12-12 before these results; exploratory)." if lang == "EN" else
                   f"[그룹 안 변화 (빨강 / 파랑)] 쥐마다 그 phase 평균 − 자기 Baseline 평균; 정확 Wilcoxon signed-rank, 칸마다 "
                   f"이 {m} 검정에 BH (DAILY_TRAJECTORY RULES_v3, 2026-12-12 결과 전에 봉인; 탐색).")
        for r in T.to_dict("records"):
            pp = PN[PN.test_id == r["test_id"]].set_index("panel")
            out.append(_wline(lang, r["group"], r["phase"], "Baseline", r, F.f_p(pp.loc["prev", "q_bh_panel"]),
                              F.f_p(pp.loc["new", "q_bh_panel"])))
    elif sid in set(W41.slide):
        T = W41[W41.slide == sid]
        PN = W41P[W41P.slide == sid]
        m = len(T)
        ref = T.ref.iloc[0]
        if lang == "EN":
            head = ("each group's drawn change against 0" if ref == "0" else f"each column vs the group's own {ref}")
            out.append(f"[Within-group change (red / blue)] {head}, per mouse; exact Wilcoxon signed-rank, BH over the {m} "
                       f"tests in each panel (WITHIN_MARKS RULES, sealed 2026-12-12 before these results; exploratory).")
        else:
            head = ("그 그룹의 변화 자체 (0 대비)" if ref == "0" else f"각 칸 − 그 그룹의 자기 {_kr_col(ref)}")
            out.append(f"[그룹 안 변화 (빨강 / 파랑)] 쥐마다 {head}; 정확 Wilcoxon signed-rank, 칸마다 이 {m} 검정에 BH "
                       f"(WITHIN_MARKS 규칙, 2026-12-12 결과 전에 봉인; 탐색).")
        for r in T.to_dict("records"):
            pp = PN[(PN.column == r["column"]) & (PN.group == r["group"])].set_index("panel")
            out.append(_wline(lang, r["group"], r["column_name"], ref, r, F.f_p(pp.loc["prev", "q_bh"]),
                              F.f_p(pp.loc["new", "q_bh"])))
        if sid == "A4":      # PR = drops + 1 (PR_RL_780): the changes of the drop count are the PR changes
            a3 = W41[W41.slide == "A3"].reset_index(drop=True)
            assert (abs(a3.effect - T.reset_index(drop=True).effect) < 1e-9).all() and \
                (abs(a3.p_wilcoxon - T.reset_index(drop=True).p_wilcoxon) < 1e-12).all()
            out.append(f"(PR = drops + 1, so these 7 changes match the PR changes of slide {POS['A3']} number for "
                       f"number.)" if lang == "EN" else
                       f"(PR = drop + 1 이라 이 7 변화는 {POS['A3']}번 슬라이드의 PR 변화와 숫자가 일치.)")
    elif sid in REG41:
        T_ = "T3" if sid == "A8" else "T4"
        d0 = 13 if sid == "A8" else 16
        way_en = "" if sid == "A8" else f": the way of slide {POS['A8']}"
        way_kr = "" if sid == "A8" else f": {POS['A8']}번 슬라이드의 방식"
        out.append(f"[Within-group change (red / blue)] the registered within-group tests of the transition package "
                   f"(change from day {d0}, exact Wilcoxon signed-rank, no correction{way_en})." if lang == "EN" else
                   f"[그룹 안 변화 (빨강 / 파랑)] transition 패키지의 등록된 그룹 안 검정 ({d0}일 대비 변화, 정확 Wilcoxon "
                   f"signed-rank, 보정 없음{way_kr}).")
        for d, g in REG41[sid]:
            r = TBSG.loc[f"p_lick|{T_}|{d}|within_{g}"]
            gg = ("Active" if g == "Active" else ("Passive group" if lang == "EN" else "Passive 그룹"))
            if lang == "EN":
                out.append(f"{gg}, day {d} − day {d0}: {F.f_e(r.effect)} (95 % CI {F.f_e(r.ci_lo)} to {F.f_e(r.ci_hi)}), "
                           f"{int(r.n_pos)} of {int(r.n)} up, {int(r.n_neg)} down; Wilcoxon p {F.f_p(r.p_head)}")
            else:
                out.append(f"{gg}, {d}일 − {d0}일: {F.f_e(r.effect)} (95 % CI {F.f_e(r.ci_lo)} ~ {F.f_e(r.ci_hi)}), "
                           f"{int(r.n)}마리 중 {int(r.n_pos)} 증가 / {int(r.n_neg)} 감소; Wilcoxon p {F.f_p(r.p_head)}")
    return out


def finding_notes(it, lang):
    k = lang.lower()
    W = V.WORDS[k]
    sid = it["id"]
    paras = [f"{W['plain']} {fill(it['title_' + k])}. {fill(it['msg_' + k])}"]
    ne = nonexpert_note(sid, lang)
    if ne:
        paras.append(ne)
    paras.append(f"{W['stars']} {star_words(fill(it['cap_' + k]), lang)}")
    if it.get(f"why_{k}"):
        paras.append(f"{W['why']} {fill(it['why_' + k])}")
    if sid in V.PAUSE_SLIDES:
        paras.append(fill(V.PAUSE_CUTS[0 if lang == "KR" else 1]))
    if it.get(f"src_{k}"):
        paras.append(fill(it[f"src_{k}"]))
    if sid in V.TERMS_USER:
        paras.append(f"{W['terms']} {V.TERMS_USER[sid][0 if lang == 'KR' else 1]}")
    if sid == "A2":
        paras.append(a2_extra(lang))
    det = (within_notes(sid, lang) + (tst_notes(lang) if sid == "B1t" else []) +
           (lag_notes(lang) if sid == "A8pre" else []) + (p_raw_notes(lang) if sid == "P_RAW" else []) +
           v3_notes(sid, lang))
    if det:
        paras.append(W["details"])
        paras += det
    return paras


def section_notes(key, lang):
    d, k = SEC[key], lang.lower()
    W = V.WORDS[k]
    out = [f"{W['notes_part']} {d['intro_' + k]}", W["notes_found"]]
    for i, (kr, en, ids) in enumerate(d["rows"], 1):
        out.append(f"{i}. {kr if lang == 'KR' else en} ({ref_text(ids, lang)})")
    return out


def toc_rows(lang):
    k = lang.lower()
    mem = section_members()
    rows = [dict(key="D0", badge="설계" if lang == "KR" else "Design", name=V.TOC[f"design_name_{k}"],
                 concl=V.TOC[f"design_toc_{k}"], a=POS["DESIGN"], b=POS["A2"])]
    for d in V.SECTIONS:
        nm = re.sub(r"^(부록|Appendix): ", "", d[f"name_{k}"])
        nm = nm[:1].upper() + nm[1:] if lang == "EN" else nm
        b = d["no"] if d["no"].isdigit() else (d["no"] if lang == "KR" else d.get("no_en", d["no"]))
        rows.append(dict(key=d["key"], badge=b, name=nm, concl=d[f"toc_{k}"], a=POS[d["key"]],
                         b=POS[mem[d["key"]][-1]]))
    return rows


def toc_notes(lang):
    k = lang.lower()
    W = V.WORDS[k]
    out = [V.TOC[f"sub_{k}"]]
    for r in toc_rows(lang):
        rng = W["toc_range"].format(a=r["a"], b=r["b"])
        out.append(f"{r['badge']} · {r['name']}: {r['concl']} ({rng})")
    return out


# ----------------------------------------------------------------------------------------------- slide builders
def build_toc(sl, lang):
    k = lang.lower()
    ts, tl = fit(V.TOC[f"title_{k}"], (30, 29, 28, 27, 26, 25, 24, 23, 22), True, 2, TW)
    th = M3.text_h(tl, ts)
    add_text(sl, LX, 0.32, TW, th, tl, ts, True, TEAL, lang)
    y = 0.32 + th + 0.03
    ss, sline = fit(V.TOC[f"sub_{k}"], (15, 14.5, 14, 13.5, 13, 12.5, 12), False, 2, TW)
    sh = M3.text_h(sline, ss)
    add_text(sl, LX, y, TW, sh, sline, ss, False, GREY, lang)
    y += sh + 0.08
    hline(sl, LX, LX + TW, y, TEAL)
    y += 0.08
    rows = toc_rows(lang)
    rh = (7.30 - y) / len(rows)
    ns, nls = common_fit([r["name"] for r in rows], (14.5, 14, 13.5, 13, 12.5, 12, 11.5, 11), True, 2, 3.1, rh - 0.04)
    cs, cls = common_fit([r["concl"] for r in rows], (14, 13.5, 13, 12.5, 12, 11.5, 11), False, 2, 6.55, rh - 0.04)
    rts = ["→ " + V.WORDS[k]["toc_range"].format(a=r["a"], b=r["b"]) for r in rows]
    rs, rls = common_fit(rts, (14, 13.5, 13, 12.5, 12), True, 1, 1.52)
    for i, r in enumerate(rows):
        ry = y + i * rh
        col = RGBColor.from_string(SEC_COL[r["key"]])
        if i % 2 == 0:
            rect(sl, LX, ry, TW, rh, ROWFILL)
        bh = min(0.44, rh - 0.16)
        badge(sl, LX + 0.08, ry + (rh - bh) / 2, 1.0, bh, r["badge"], col, lang, 13 if len(r["badge"]) <= 2 else 11.5)
        add_text(sl, LX + 1.18, ry, 3.1, rh, nls[i], ns, True, col, lang, anchor=MSO_ANCHOR.MIDDLE)
        add_text(sl, LX + 4.33, ry, 6.55, rh, cls[i], cs, False, INK, lang, anchor=MSO_ANCHOR.MIDDLE)
        add_text(sl, LX + TW - 1.52, ry, 1.52, rh, rls[i], rs, True, BLUE, lang, PP_ALIGN.RIGHT, MSO_ANCHOR.MIDDLE)
        LAYOUT.append(dict(lang=lang, slide="TOC", part=r["key"], name_pt=ns, concl_pt=cs, concl_lines=len(cls[i])))
    return [V.TOC[f"title_{k}"]]


def build_section(sl, key, lang):
    d, k = SEC[key], lang.lower()
    W = V.WORDS[k]
    col = RGBColor.from_string(SEC_COL[key])
    name = d[f"name_{k}"]
    title = f"{d['no']} · {name}" if d["no"].isdigit() else name
    ts, tl = fit(title, (30, 29, 28, 27, 26, 25, 24, 23, 22), True, 2, TW)
    th = M3.text_h(tl, ts)
    add_text(sl, LX, 0.32, TW, th, tl, ts, True, col, lang)
    y = 0.32 + th + 0.14
    badge(sl, LX, y + 0.03, 1.25, 0.40, W["this_part"], col, lang, 12)
    isz, il = fit(d[f"intro_{k}"], (16, 15.5, 15, 14.5, 14, 13.5, 13, 12.5, 12), False, 4, TW - 1.4, para=True)
    ih = M3.text_h(il, isz)
    add_text(sl, LX + 1.4, y, TW - 1.4, ih, il, isz, False, INK, lang)
    y += max(0.46, ih) + 0.16
    fs, fl = fit(W["found"], (17,), True, 1, 6.0)
    add_text(sl, LX, y, 6.0, M3.text_h(fl, fs), fl, fs, True, col, lang)
    y += M3.text_h(fl, fs) + 0.03
    hline(sl, LX, LX + TW, y, col)
    y += 0.08
    rows = d["rows"]
    rh = min(0.95, (7.30 - y) / len(rows))
    rs, rls = common_fit([kr if lang == "KR" else en for kr, en, _ in rows],
                         (17, 16.5, 16, 15.5, 15, 14.5, 14, 13.5, 13, 12.5, 12), False, 2, 9.95, rh - 0.04)
    gs, gls = common_fit([ref_text(ids, lang) for _, _, ids in rows], (15, 14.5, 14, 13.5, 13, 12.5, 12, 11.5, 11), True,
                         2, TW - 10.6, rh - 0.04)
    for i, (kr, en, ids) in enumerate(rows):
        ry = y + i * rh
        if i % 2 == 0:
            rect(sl, LX, ry, TW, rh, ROWFILL)
        add_text(sl, LX + 0.05, ry, 0.5, rh, [str(i + 1)], 15, True, col, lang, PP_ALIGN.CENTER, MSO_ANCHOR.MIDDLE)
        add_text(sl, LX + 0.6, ry, 9.95, rh, rls[i], rs, False, INK, lang, anchor=MSO_ANCHOR.MIDDLE)
        add_text(sl, LX + 10.6, ry, TW - 10.6, rh, gls[i], gs, True, BLUE, lang, PP_ALIGN.RIGHT, MSO_ANCHOR.MIDDLE)
        LAYOUT.append(dict(lang=lang, slide=key, row=i + 1, row_pt=rs, row_lines=len(rls[i]), ref_pt=gs))
    LAYOUT.append(dict(lang=lang, slide=key, title_pt=ts, intro_pt=isz, intro_lines=len(il)))
    return [title]


def layout_finding(it, lang):
    k = lang.lower()
    title, msg = fill(it[f"title_{k}"]), fill(it[f"msg_{k}"])
    cap = star_words(fill(it[f"cap_{k}"]), lang)
    fw_txt = TW - 2 * INS_LR - 0.15
    iw, ih = Image.open(it["path"]).size
    aspect = iw / ih
    rule = it["kind"] in ("fig", "new")
    cap_fit = None
    for n in (1, 2):
        for cs in SIZES[lang]["cap"]:
            cl = fit_lines(cap, cs, False, n, fw_txt)
            if cl:
                cap_fit = (cs, cl)
                break
        if cap_fit:
            break
    assert cap_fit, (it["id"], lang, "star line")
    cs, cl = cap_fit
    swhy = fill(it.get(f"swhy_{k}", ""))
    wfit = (0, [])
    if swhy:
        for n in (1, 2):
            for ws_ in [x for x in SIZES[lang]["cap"] if x <= cs]:     # never larger than the star line
                wl_ = fit_lines(swhy, ws_, False, n, fw_txt)
                if wl_:
                    wfit = (ws_, wl_)
                    break
            if wfit[1]:
                break
        assert wfit[1], (it["id"], lang, "why line")
    ws, wl = wfit
    for ts, ms in sorted(itertools.product(SIZES[lang]["title"], SIZES[lang]["msg"]), key=lambda p: (-p[0] - p[1], -p[0])):
        if ts <= ms:
            continue
        tl, ml = fit_lines(title, ts, False, 2, fw_txt), fit_lines(msg, ms, True, 2, fw_txt)
        if not tl or not ml:
            continue
        th, mh, ch = M3.text_h(tl, ts), M3.text_h(ml, ms), M3.text_h(cl, cs)
        wh = M3.text_h(wl, ws) if wl else 0.0
        y_m = Y_T + th + 0.02
        y_c = y_m + mh + 0.02
        y_w = y_c + ch + 0.01
        y_f = y_c + ch + (0.01 + wh if wl else 0.0) + 0.05
        avail = FIG_BOTTOM - y_f
        fw = min(FIG_MAX_W, avail * aspect)
        fh = fw / aspect
        if (rule and fw / NATIVE_W >= SCALE_MIN) or (not rule and (fh >= min(avail, 4.0) or fw >= FIG_MAX_W - 1e-9)):
            return dict(title=title, msg=msg, cap=cap, ts=ts, ms=ms, cs=cs, tl=tl, ml=ml, cl=cl, th=th, mh=mh, ch=ch,
                        y_m=y_m, y_c=y_c, y_f=y_f, fw=fw, fh=fh, swhy=swhy, ws=ws, wl=wl, wh=wh, y_w=y_w)
    raise AssertionError(f"{it['id']} {lang}: no title / message size fits with the figure")


def build_finding(sl, it, lang):
    Lo = layout_finding(it, lang)
    add_text(sl, LX, Y_T, TW, Lo["th"], Lo["tl"], Lo["ts"], False, INK, lang)
    add_text(sl, LX, Lo["y_m"], TW, Lo["mh"], Lo["ml"], Lo["ms"], True, RED, lang)
    add_text(sl, LX, Lo["y_c"], TW, Lo["ch"], Lo["cl"], Lo["cs"], False, GREY, lang)
    if Lo["wl"]:
        add_text(sl, LX, Lo["y_w"], TW, Lo["wh"], Lo["wl"], Lo["ws"], False, GREY, lang)
    x_f = (SLIDE_W - Lo["fw"]) / 2
    sl.shapes.add_picture(str(it["path"]), Inches(x_f), Inches(Lo["y_f"]), Inches(Lo["fw"]), Inches(Lo["fh"]))
    for (tx, ty), (hx, hy) in ARROWS.get(it["id"], []):
        arrow(sl, x_f + tx * Lo["fw"], Lo["y_f"] + ty * Lo["fh"], x_f + hx * Lo["fw"], Lo["y_f"] + hy * Lo["fh"])
    LAYOUT.append(dict(lang=lang, slide=it["id"], title_pt=Lo["ts"], title_lines=len(Lo["tl"]), msg_pt=Lo["ms"],
                       msg_lines=len(Lo["ml"]), cap_pt=Lo["cs"], cap_lines=len(Lo["cl"]), fig_w_in=round(Lo["fw"], 3),
                       fig_scale=round(Lo["fw"] / NATIVE_W, 3) if it["kind"] != "user" else None))
    it.setdefault("lines", {})[lang] = Lo
    return [Lo["title"], Lo["msg"], Lo["cap"]] + ([Lo["swhy"]] if Lo["wl"] else [])


def strip_footer_placeholders(prs):
    M3.strip_footer_placeholders(prs)


def build(lang, slides):
    prs = Presentation()
    prs.slide_width, prs.slide_height = Emu(SLIDE_W_EMU), Emu(SLIDE_H_EMU)
    strip_footer_placeholders(prs)
    blank = prs.slide_layouts[6]
    for it in slides:
        sl = prs.slides.add_slide(blank)
        if it["kind"] == "toc":
            build_toc(sl, lang)
            notes = toc_notes(lang)
        elif it["kind"] == "section":
            build_section(sl, it["id"], lang)
            notes = section_notes(it["id"], lang)
        else:
            build_finding(sl, it, lang)
            notes = finding_notes(it, lang)
        M3.set_notes(sl, notes, lang)
        it.setdefault("notes", {})[lang] = notes
    cp = prs.core_properties
    cp.title = f"PI final deck {VERSION}" if lang == "EN" else f"최종 PI 덱 {VERSION}"
    cp.subject = (f"PI final deck {VERSION} ({lang}): reading table, design, 7 parts + appendix, each part opened by its "
                  "summary slide")
    cp.author = cp.last_modified_by = "make_pi_v4.py"
    cp.keywords, cp.comments = "", ""
    cp.created = cp.modified = datetime.datetime.now().replace(microsecond=0)
    cp.revision = 1
    out = V4 / f"PI_FINAL_{lang}_{VERSION}.pptx"
    prs.save(str(out))
    return out


# ----------------------------------------------------------------------------------------------- checks
NUM = M3.NUM
DAYS = {str(i) for i in range(0, 19)}
BAD_EN = (r"\bsame\b", r"\bsimilar", r"\bdid not\b", r"(?<!')\bwater\b(?!')", r"\bdrank\b", r"\bequal\b")
BAD_KR = ("같음", "같은", "같았", "비슷", "먹", "물 ")
HUMAN = ("0 위", "0 아래", "A − P", "A - P", "above 0", "below 0", "above zero", "below zero")


def toks(text):
    return [t.lstrip("+-") for t in NUM.findall(re.sub(r"\{\w+\}", "", text))]


def allowed_numbers(it):
    sid = it["id"]
    out = set(it.get("nums", ()))
    if it.get("kind") == "fig":
        s3 = S3[sid]
        for f in ("title_en", "title_kr", "msg_en", "msg_kr", "raw_en", "raw_kr"):
            out |= set(toks(s3[f]))
        ft = FT_B5O if sid == "B5o" else FIGTEXT[s3["figure"]]
        out |= set(toks(" ".join(ft["text"])))
        if FT_V4.get(sid):
            out |= set(toks(" ".join(FT_V4[sid]["text"])))
    if sid == "DESIGN":
        s3 = S3["A1"]
        for f in ("title_en", "title_kr", "msg_en", "msg_kr", "raw_en", "raw_kr"):
            out |= set(toks(s3[f]))
    return out


def num_ok(t, allowed):
    if t in allowed:
        return True
    try:
        v = float(t)
    except ValueError:
        return False
    return any(abs(v - float(a)) < 1e-12 for a in allowed if re.fullmatch(r"\d+(?:\.\d+)?", a))


def word_checks(sid, lang, slide_txt, notes_txt, title_msg, cap=None):
    # a word printed on the user's own figure is quoted in the notes ('water', 'Passive'): quoted words are left out
    alltxt = re.sub(r"'[^'\n]{1,40}'", "", slide_txt + " " + notes_txt)
    if lang == "EN":
        for bad in BAD_EN:
            fl = 0 if bad == r"\bequal\b" else re.I
            check(sid, f"EN no forbidden word {bad}", not re.search(bad, alltxt, fl), re.findall(bad, alltxt, fl))
    else:
        for bad in BAD_KR:
            check(sid, f"KR no forbidden word '{bad}'", bad not in alltxt,
                  re.findall(r".{0,20}" + re.escape(bad) + r".{0,20}", alltxt)[:3])
    for h in HUMAN:
        check(sid, f"{lang} slide text in human words (no '{h}')", h not in slide_txt)
    ns_bad = (re.findall(r"(?<!detectable )\b[Nn]o (?:group )?difference", slide_txt) if lang == "EN" else
              re.findall(r"차이\S{0,2} ?없|변화\S{0,2} ?없", slide_txt))
    check(sid, f"{lang} n.s. in the glossary's fixed words ('no detectable difference' / '차이 안 보임')", not ns_bad,
          ns_bad)
    check(sid, f"{lang} no bare 'Passive' (slide text and notes)", not M3.BARE.search(alltxt), M3.BARE.findall(alltxt)[:5])
    if lang == "KR":
        check(sid, "KR particle attached to the word before it (slide text)", not M3.KR_SPACED.search(slide_txt),
              M3.KR_SPACED.findall(slide_txt))
    check(sid, f"{lang} no statistics in title / message", not M3.STATS_ON_SLIDE.search(title_msg),
          M3.STATS_ON_SLIDE.findall(title_msg))
    if cap is not None and sid != "A2":
        pv = re.compile(r"\bp ?[<=>≤]|\bp \d|p가 \d|\bq \d")
        check(sid, f"{lang} no p value in the star line", not pv.search(cap), pv.findall(cap))
    check(sid, f"{lang} notes without deck edit history", not M3.HISTORY.search(notes_txt), M3.HISTORY.findall(notes_txt))


def content_checks(slides):
    mem = section_members()
    ids = [it["id"] for it in slides]
    check(0, f"order: {len(ORDER)} slides", ids == ORDER and len(ORDER) == 71, len(ORDER))
    check(0, "every content slide is in ORDER and every ORDER slide has content",
          set(V.S) == {i for i in ORDER if i != "TOC" and i not in SEC}, set(V.S) ^ {i for i in ORDER if i != "TOC" and
                                                                                      i not in SEC})
    for key, d in SEC.items():
        named = [x for _, _, r in d["rows"] for x in r]
        check(key, "summary rows name only slides of this part", set(named) <= set(mem[key]), set(named) - set(mem[key]))
        check(key, "every finding slide of this part is named in its summary", set(mem[key]) <= set(named) or
              key == "SX", set(mem[key]) - set(named))
    for sid, (side, other) in NEIGHBOUR_REFS.items():
        k = ORDER.index(sid)
        want = ORDER[k - 1] if side == "previous" else ORDER[k + 1]
        check(sid, f"the {side} slide is {other}", want == other, want)
    users = []
    for it in slides:
        if it["kind"] in ("toc", "section"):
            continue
        sid = it["id"]
        check(sid, "figure file exists", it["path"].exists(), it["path"])
        if it["kind"] in ("fig", "new"):
            check(sid, "rule figure 2460 x 1060 px", Image.open(it["path"]).size == (2460, 1060),
                  Image.open(it["path"]).size)
        else:
            users.append(it["path"].name)
        if it["kind"] == "fig":
            s3 = S3[sid]
            fig3 = V3 / s3["figure"]
            same = hashlib.sha1(fig3.read_bytes()).hexdigest() == hashlib.sha1(it["path"].read_bytes()).hexdigest()
            redrawn = {"A2": "v4 slide numbers", "B5o": "plain pupil label", "A8pre": "label in plain words",
                       "B6": "labels in plain words"}
            redrawn.update({k_: "v4.1 red / blue within-group marks" for k_ in REDRAWN41})
            check(sid, "figure = the verified v3 figure, or redrawn for v4 with only its label words changed",
                  same != (sid in redrawn), (fig3.name, redrawn.get(sid, "")))
            ft = FT_V4.get(sid, FIGTEXT[s3["figure"]])
            ftxt = " ".join(ft["text"]) if ft else ""
            for h in ("above 0", "below 0", "0 위", "0 아래", "A − P", "A - P"):
                check(sid, f"figure text in human words (no '{h}')", h not in ftxt or sid == "A8pre")
        allowed = allowed_numbers(it)
        for lang in ("EN", "KR"):
            k = lang.lower()
            for f in ("title", "msg", "cap", "swhy"):
                bad = [t for t in toks(it.get(f"{f}_{k}", "")) if not num_ok(t, allowed)]
                check(sid, f"{lang} {f}: every number from the verified text / figure / listed numbers", not bad, bad)
            msg = fill(it[f"msg_{k}"])
            check(sid, f"{lang} message <= {MSG_MAX} characters", len(msg) <= MSG_MAX, len(msg))
            if sid in M3.DAYS11_18 or sid in getattr(V, "OWNPR_V43", ()):      # v4.3: + the days-11-18 user slides
                txt = it[f"title_{k}"] + " " + it[f"msg_{k}"]
                if re.search(r"Passive[ -]group|Passive 그룹", txt):
                    check(sid, f"{lang} days-11-18 title + message say 'Passive group (own PR)'", "(own PR)" in txt,
                          txt[:120])
                check(sid, f"{lang} days-11-18 slide text does not call the partner 'yoked'",
                      not M3.YOKED_PARTNER.search(txt))
        en_nums = Counter(toks(" ".join(it.get(f"{f}_en", "") for f in ("title", "msg", "cap", "swhy"))))
        kr_nums = Counter(toks(" ".join(it.get(f"{f}_kr", "") for f in ("title", "msg", "cap", "swhy"))))
        check(sid, "EN and KR slide text carry the same numbers", set(en_nums) == set(kr_nums),
              (set(en_nums) - set(kr_nums), set(kr_nums) - set(en_nums)))
    check(0, "every user figure used once", len(users) == len(set(users)), Counter(users).most_common(2))
    for key, d in SEC.items():
        allowed = set(DAYS)
        for sid in mem[key]:
            allowed |= allowed_numbers(dict(V.S[sid], id=sid))
        for lang in ("EN", "KR"):
            k = lang.lower()
            txt = " ".join([d[f"intro_{k}"], d[f"toc_{k}"]] + [r[0] if lang == "KR" else r[1] for r in d["rows"]])
            bad = [t for t in toks(txt) if not num_ok(t, allowed)]
            check(key, f"{lang} part texts: every number from its slides (or a day)", not bad, bad)
    for lang in ("EN", "KR"):
        k = lang.lower()
        txt = " ".join(V.TOC[x] for x in V.TOC if x.endswith("_" + k))
        bad = [t for t in toks(txt) if not num_ok(t, DAYS | {"22", "10", "14", "8"})]
        check("TOC", f"{lang} reading-table words: numbers", not bad, bad)


def text_checks(slides):
    for it in slides:
        sid = it["id"]
        for lang in ("EN", "KR"):
            k = lang.lower()
            notes = "\n".join(it["notes"][lang])
            if it["kind"] == "toc":
                rows = toc_rows(lang)
                slide_txt = " ".join([V.TOC[f"title_{k}"], V.TOC[f"sub_{k}"]] + [r["name"] + " " + r["concl"] for r in rows])
                word_checks(sid, lang, slide_txt, notes, V.TOC[f"title_{k}"])
            elif it["kind"] == "section":
                d = SEC[sid]
                slide_txt = " ".join([d[f"name_{k}"], d[f"intro_{k}"]] + [r[0] if lang == "KR" else r[1] for r in d["rows"]])
                word_checks(sid, lang, slide_txt, notes, d[f"name_{k}"])
            else:
                Lo = it["lines"][lang]
                slide_txt = " ".join([Lo["title"], Lo["msg"], Lo["cap"], Lo["swhy"]])
                word_checks(sid, lang, slide_txt, notes, Lo["title"] + " " + Lo["msg"], Lo["cap"])
            has = bool(M3.NEIGHBOUR_RE.search(slide_txt + " " + notes))
            check(sid, f"{lang} a 'previous / next slide' reference only where listed (and then to the neighbour)",
                  has == (sid in NEIGHBOUR_REFS), M3.NEIGHBOUR_RE.findall(slide_txt + " " + notes))
            for m in re.finditer(r"\bslides? ((?:\d+(?:-\d+)?(?:, | and )?)+)|((?:\d+(?:-\d+)?(?: · |, )?)+)번 슬라이드", notes):
                nums = [int(x) for x in re.findall(r"\d+", m.group(1) or m.group(2))]
                check(sid, f"{lang} notes: slide numbers inside this deck", all(1 <= x <= len(ORDER) for x in nums), nums)
        en, kr = "\n".join(it["notes"]["EN"]), "\n".join(it["notes"]["KR"])
        strip = lambda t: re.sub(r"sha256 [0-9a-f.]+|[0-9a-f]{12,}\.*", "", t)   # noqa: E731
        ce, ck = Counter(toks(strip(en))), Counter(toks(strip(kr)))
        short = {t: (n, ck.get(t, 0)) for t, n in ce.items() if ck.get(t, 0) < n}
        check(sid, "every number of the EN notes appears as often in the KR notes", not short, short)


def verify(path, lang, slides):
    prs = Presentation(str(path))
    check(0, f"{lang} slide count {len(ORDER)}", len(prs.slides) == len(ORDER), len(prs.slides))
    check(0, f"{lang} slide size 13.333 x 7.5 in", (prs.slide_width, prs.slide_height) == (SLIDE_W_EMU, SLIDE_H_EMU))
    kill = {PP_PLACEHOLDER.DATE, PP_PLACEHOLDER.FOOTER, PP_PLACEHOLDER.SLIDE_NUMBER, PP_PLACEHOLDER.HEADER}
    for m in prs.slide_masters:
        for holder in [m, *m.slide_layouts]:
            check(0, f"{lang} no header / footer / date / slide-number placeholder on master / layouts",
                  not [p for p in holder.placeholders if p.placeholder_format.type in kill])
    used = []
    for sl, it in zip(prs.slides, slides):
        sid = it["id"]
        check(sid, f"{lang} no placeholder", len(sl.placeholders) == 0)
        for shp in sl.shapes:
            t, b = shp.top / 914400, (shp.top + shp.height) / 914400
            l_, r = shp.left / 914400, (shp.left + shp.width) / 914400
            check(sid, f"{lang} shape inside the slide", t >= TOP - 1e-6 and b <= BOT + 1e-6 and l_ >= -1e-6 and
                  r <= SLIDE_W + 1e-6, (shp.shape_type, round(t, 2), round(b, 2), round(l_, 2), round(r, 2)))
            if shp.has_text_frame:
                check(sid, f"{lang} no text box holding only a number (row labels / part badges excepted)",
                      not re.fullmatch(r"\s*\d+\s*", shp.text_frame.text) or it["kind"] in ("section", "toc"),
                      shp.text_frame.text)
        nt = sl.notes_slide.notes_text_frame.text
        check(sid, f"{lang} notes = built notes", nt == "\n".join(it["notes"][lang]))
        if it["kind"] in ("toc", "section"):
            continue
        pics = [s for s in sl.shapes if s.shape_type == 13]
        check(sid, f"{lang} one picture", len(pics) == 1, len(pics))
        pic = pics[0]
        check(sid, f"{lang} picture = its file", hashlib.sha1(pic.image.blob).hexdigest() ==
              hashlib.sha1(it["path"].read_bytes()).hexdigest(), it["path"].name)
        used.append(it["path"].name)
        texts = [s for s in sl.shapes if s.shape_type == 17]
        Lo = it["lines"][lang]
        nbox = 4 if Lo["wl"] else 3
        check(sid, f"{lang} title, message, star line (+ why line) = {nbox} text boxes above the figure",
              len(texts) == nbox and all(s.top + s.height <= pic.top + 9144 for s in texts), len(texts))
        norm = lambda t: re.sub(r"\s+", " ", t.replace("\v", " ").replace("\n", " ")).strip()   # noqa: E731
        check(sid, f"{lang} title / message / star line (+ why line) text = content",
              [norm(s.text_frame.text) for s in texts] == [norm(Lo["title"]), norm(Lo["msg"]), norm(Lo["cap"])] +
              ([norm(Lo["swhy"])] if Lo["wl"] else []))
        check(sid, f"{lang} title <= 2 lines, message <= 2, star line <= 2, why line <= 2",
              len(Lo["tl"]) <= 2 and len(Lo["ml"]) <= 2 and len(Lo["cl"]) <= 2 and len(Lo["wl"]) <= 2)
        for nm in ("tl", "ml", "cl", "wl"):
            bb = [extra_bad(a, b) for a, b in zip(Lo[nm], Lo[nm][1:])]
            check(sid, f"{lang} {nm}: no line break inside a term or between a number and its unit", not any(bb), bb)
        if it["kind"] in ("fig", "new"):
            sc = pic.width / 914400 / NATIVE_W
            check(sid, f"{lang} rule figure placed so its smallest font stays >= {MIN_PLACED_PT:g} pt",
                  M3.MIN_FIG_FONT * sc >= MIN_PLACED_PT - 1e-6, f"{M3.MIN_FIG_FONT:g} x {sc:.3f}")
        if it["id"] in ARROWS:
            conns = [s for s in sl.shapes if s.shape_type == 9]
            check(sid, f"{lang} red arrows on the user's figure inside the picture", len(conns) == len(ARROWS[sid]) and
                  all(pic.left - 9144 <= min(c.begin_x, c.end_x) and max(c.begin_x, c.end_x) <= pic.left + pic.width +
                      9144 and pic.top - 9144 <= min(c.begin_y, c.end_y) and max(c.begin_y, c.end_y) <= pic.top +
                      pic.height + 9144 for c in conns), len(conns))
    check(0, f"{lang} every figure used once", len(used) == len(set(used)), Counter(used).most_common(2))
    check(0, f"{lang} the 48 verified v3 figures all used", len({u for u in used} & {Path(s["figure"]).name for s in
                                                                                     S3.values() if s["figure"]}) == 48)


def main():
    t0 = datetime.datetime.now()
    g = subprocess.run([PY, "-I", GUARD, "pins"], capture_output=True, text=True)
    check(0, "post-hoc guard pins: RESULT OK", "RESULT: OK" in g.stdout, g.stdout.strip().splitlines()[-1:] or "")
    slides = slide_list()
    content_checks(slides)
    outs = []
    for lang in ("EN", "KR"):
        outs.append(build(lang, slides))
    text_checks(slides)
    for lang, out in zip(("EN", "KR"), outs):
        verify(out, lang, slides)
    pd.DataFrame(CHECKS).to_csv(V4 / f"make_pi_{VERSION}_checks.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(LAYOUT).to_csv(V4 / f"make_pi_{VERSION}_layout.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(REMAP_LOG).drop_duplicates().to_csv(V4 / f"make_pi_{VERSION}_slide_refs.csv", index=False,
                                                     encoding="utf-8-sig")
    if getattr(V, "V43_LOG", None):                    # v4.3: every text change of the fresh-eyes check, with its reason
        pd.DataFrame(V.V43_LOG).to_csv(V4 / f"make_pi_{VERSION}_changes.csv", index=False, encoding="utf-8-sig")
        pd.DataFrame(V34_WORD_LOG).drop_duplicates().to_csv(V4 / f"make_pi_{VERSION}_v3note_words.csv", index=False,
                                                            encoding="utf-8-sig")
    fails = [c for c in CHECKS if not c["ok"]]
    print(f"make_pi_{VERSION}: {len(CHECKS)} checks, {len(fails)} FAIL; {len(REMAP_LOG)} slide numbers renumbered; "
          f"{(datetime.datetime.now() - t0).seconds} s")
    for o in outs:
        print(o)
    for c in fails[:80]:
        print("FAIL", c["slide"], "|", c["check"], "|", c["detail"])
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
