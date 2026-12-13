#!/usr/bin/env python3
r"""make_talk_v1.py - the easy talk deck with the speech in the notes (user 2026-12-12: 'check and make also easy and
speech version PPT to present to people'): PI_TALK_EASY_EN_v1.pptx + PI_TALK_EASY_KR_v1.pptx in deck\pi_talk_v1\.
python-pptx only (never PowerPoint COM). All words are in code\talk_content.py.

Built from PI deck v4.3 (deck\pi_final_v4), which is only read: its figures, its text-fitting and word-check helpers
(make_pi_v4.py, imported read only) and its slide numbers ({SID} -> the PI slide number, for '[Full numbers]').
19 slides: title (with the 18-day band), the question with the answers first (each row -> its talk slides), design,
how to read, 14 finding slides (plain title + red message + one grey star line + the PI figure; the user's pause
figure keeps its red arrow), summary with the cautions. No header / footer / slide number on any slide.
Notes of every slide = [Script · about N min] (spoken sentences; N from the script length: KR 300 characters / min, EN
130 words / min) -> [Point at] -> [What the stars compare] -> [If asked] -> [Full numbers]; slide 1 also says how to use
the deck and the total time.
Checks (make_talk_v1_checks.csv; exit 1 on any FAIL): post-hoc guard; every figure = the figure of its PI source slide
(the cropped how-to-read figure = the top 640 rows of the PI one, pixel for pixel); every number on a slide or in its
notes is in the text or notes of its PI source slides (same language) or is a day / slide number; EN and KR carry the
same numbers per slide; the PI words rules (make_pi_v4.word_checks: forbidden words, no '0 위 / A − P', n.s. words, no
bare 'Passive', KR particles attached, no statistics in title / message, no p in the star line, no edit history);
days-11-18 titles / messages with the Passive group say '(own PR)'; layout (inside the slide, one picture per finding
slide = its file, title / message / star line <= 2 lines above the figure, rule figures' smallest font >= 10 pt, the
red arrow inside the user's figure); no placeholders.
Run:    <PROJECT_ROOT>\tools\.venv\Scripts\python.exe -I -X utf8 code\make_talk_v1.py
Render: "<DRIVE_X>:\Program Files\LibreOffice\program\python.exe" ..\pi_final_v3\code\render_nospace_uno.py <pptx> <outdir>
        --png --profile <a fresh absolute folder>
"""
from __future__ import annotations

import datetime
import hashlib
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE, PP_PLACEHOLDER
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Emu, Inches

sys.dont_write_bytecode = True
CODE = Path(__file__).resolve().parent
TALK = CODE.parent
DECK = TALK.parent
V4 = DECK / "pi_final_v4"
sys.path.insert(0, str(V4 / "code"))
sys.path.insert(0, str(CODE))
import make_pi_v4 as P  # noqa: E402  (read only: geometry, text fitting, word checks, PI slide numbers)
import talk_content as C  # noqa: E402

M3, V = P.M3, P.V
VERSION = "v1"
# the red arrow on the user's pause figure points at the falling reward rate just BEFORE the first long pause (the
# fresh-eyes check of 12-12: the PI v4.2 arrow pointed into the decay inside the pause, which the pause itself causes);
# fractions of the image (2147 x 741 px), read off the blue curve: last sawtooth peaks at x 0.120-0.135
P.ARROWS["U_WHY"] = [((0.088, 0.680), (0.120, 0.545))]
TPOS = {sid: i + 1 for i, sid in enumerate(C.ORDER)}
CHECKS: list = []
NR_TXT, MOR_TXT = RGBColor.from_string("1E40AF"), RGBColor.from_string("9D174D")
DAYS = {str(i) for i in range(0, 19)}
TIME_TAG = re.compile(r"^\[(?:말하기 대본 · 약 [\d.]+분|Script · about [\d.]+ min)\]$")


def check(slide, what, cond, detail=""):
    CHECKS.append(dict(slide=slide, check=what, ok=bool(cond), detail=str(detail)[:400]))
    return bool(cond)


def L(it, key, lang):
    """a (kr, en) pair or a *_kr / *_en field"""
    v = it.get(key)
    if isinstance(v, (tuple, list)) and len(v) == 2 and all(isinstance(x, str) for x in v):
        return v[0] if lang == "KR" else v[1]
    return it[f"{key}_{lang.lower()}"]


def fig_path(it):
    where, name = it["fig"]
    return {"pi": V4 / "figs", "talk": TALK / "figs_talk", "user": V4 / "figs_user"}[where] / name


def fig_kind(it):
    where = it["fig"][0]
    if where == "user":
        return "user"
    return "fig" if where == "talk" else V.S[it["src"][0]]["kind"]


def talk_ref(ids, lang):
    t = P.runs_text(sorted(TPOS[i] for i in ids))
    if lang == "KR":
        return f"→ {t}번"
    return f"→ slide {t}" if len(ids) == 1 else f"→ slides {t}"


def minutes(paras, lang):
    if lang == "KR":
        m = sum(len(re.sub(r"\s", "", p)) for p in paras) / 300.0
    else:
        m = sum(len(p.split()) for p in paras) / 130.0
    return max(0.5, round(m * 2) / 2)


def fmt(m):
    return f"{m:g}"


# ----------------------------------------------------------------------------------------------- slide builders
def min_common(texts, widths, sizes, bold, max_lines):
    for s in sizes:
        res = []
        for t, w in zip(texts, widths):
            ln = P.fit_lines(t, s, bold, max_lines, w - 2 * M3.INS_LR - 0.12)
            if not ln:
                break
            res.append(ln)
        else:
            return s, res
    raise AssertionError(("no common fit", texts))


def build_title(sl, it, lang):
    out = []
    title = L(it, "title", lang)
    ts, tl = P.fit(title, (44, 42, 40, 38, 36, 34, 32), True, 2, P.TW)
    y = 1.25
    th = M3.text_h(tl, ts)
    P.add_text(sl, P.LX, y, P.TW, th, tl, ts, True, P.TEAL, lang)
    y += th + 0.12
    P.hline(sl, P.LX, P.LX + 3.2, y, P.TEAL, pt=2.5)
    y += 0.25
    sub = L(it, "sub", lang)
    ss, sline = P.fit(sub, (24, 23, 22, 21, 20, 19, 18), False, 2, P.TW)
    sh = M3.text_h(sline, ss)
    P.add_text(sl, P.LX, y, P.TW, sh, sline, ss, False, P.INK, lang)
    y += sh + 0.14
    meta = L(it, "meta", lang)
    ms, ml = P.fit(meta, (18, 17, 16, 15, 14), False, 1, P.TW)
    P.add_text(sl, P.LX, y, P.TW, M3.text_h(ml, ms), ml, ms, False, P.GREY, lang)
    out += [title, sub, meta]
    # the 18-day band: one block per phase, width = its days
    blocks = it["blocks"]
    gap, y0, h = 0.07, 5.0, 1.55
    avail = P.TW - gap * (len(blocks) - 1)
    total = sum(b[5] for b in blocks)
    widths = [avail * b[5] / total for b in blocks]
    names = [b[0] for b in blocks]
    days = [b[1] if lang == "KR" else b[2] for b in blocks]
    rews = [b[3] if lang == "KR" else b[4] for b in blocks]
    ns, nls = min_common(names, widths, (17, 16, 15, 14, 13, 12), True, 2)
    ds, dls = min_common(days, widths, (15, 14, 13, 12), False, 1)
    rs, rls = min_common(rews, widths, (15, 14, 13, 12), True, 2)
    x = P.LX
    for i, b in enumerate(blocks):
        w = widths[i]
        P.rect(sl, x, y0, w, h, RGBColor.from_string(C.TIMELINE_COL[b[6]]), MSO_SHAPE.ROUNDED_RECTANGLE)
        hs = [M3.text_h(nls[i], ns), M3.text_h(dls[i], ds), M3.text_h(rls[i], rs)]
        yy = y0 + (h - sum(hs) - 0.06) / 2
        P.add_text(sl, x, yy, w, hs[0], nls[i], ns, True, P.INK, lang, PP_ALIGN.CENTER)
        P.add_text(sl, x, yy + hs[0], w, hs[1], dls[i], ds, False, P.INK, lang, PP_ALIGN.CENTER)
        P.add_text(sl, x, yy + hs[0] + hs[1] + 0.06, w, hs[2], rls[i], rs, True,
                   MOR_TXT if b[6] == "mor" else NR_TXT, lang, PP_ALIGN.CENTER)
        out += [names[i], days[i], rews[i]]
        x += w + gap
    return out


def build_overview(sl, it, lang):
    title, sub = L(it, "title", lang), L(it, "sub", lang)
    ts, tl = P.fit(title, (32, 31, 30, 29, 28, 27, 26, 25, 24), True, 2, P.TW)
    th = M3.text_h(tl, ts)
    P.add_text(sl, P.LX, 0.32, P.TW, th, tl, ts, True, P.TEAL, lang)
    y = 0.32 + th + 0.06
    ss, sline = P.fit(sub, (18, 17.5, 17, 16.5, 16, 15.5, 15, 14.5, 14), False, 2, P.TW)
    sh = M3.text_h(sline, ss)
    P.add_text(sl, P.LX, y, P.TW, sh, sline, ss, False, P.INK, lang)
    y += sh + 0.10
    P.hline(sl, P.LX, P.LX + P.TW, y, P.TEAL)
    y += 0.10
    rows = it["rows"]
    rh = min(0.92, (7.30 - y) / len(rows))
    topics = [r[0] if lang == "KR" else r[1] for r in rows]
    answers = [r[2] if lang == "KR" else r[3] for r in rows]
    refs = [talk_ref(r[4], lang) for r in rows]
    tsz, tls = P.common_fit(topics, (20, 19, 18, 17, 16, 15, 14), True, 2, 2.3, rh - 0.04)
    asz, als = P.common_fit(answers, (19, 18.5, 18, 17.5, 17, 16.5, 16, 15.5, 15, 14.5, 14), False, 2, 7.2, rh - 0.04)
    rsz, rls = P.common_fit(refs, (17, 16, 15, 14, 13.5, 13), True, 1, 1.9)
    for i, r in enumerate(rows):
        ry = y + i * rh
        col = RGBColor.from_string(P.SEC_COL[r[5]])
        if i % 2 == 0:
            P.rect(sl, P.LX, ry, P.TW, rh, P.ROWFILL)
        bh = min(0.46, rh - 0.16)
        P.badge(sl, P.LX + 0.08, ry + (rh - bh) / 2, 0.55, bh, str(i + 1), col, lang, 15)
        P.add_text(sl, P.LX + 0.75, ry, 2.3, rh, tls[i], tsz, True, col, lang, anchor=MSO_ANCHOR.MIDDLE)
        P.add_text(sl, P.LX + 3.1, ry, 7.2, rh, als[i], asz, False, P.INK, lang, anchor=MSO_ANCHOR.MIDDLE)
        P.add_text(sl, P.LX + P.TW - 1.9, ry, 1.9, rh, rls[i], rsz, True, P.BLUE, lang, PP_ALIGN.RIGHT,
                   MSO_ANCHOR.MIDDLE)
    return [title, sub] + topics + answers + refs


def circle(sl, x, y, d, text, rgb, lang, size):
    shp = P.rect(sl, x, y, d, d, rgb, MSO_SHAPE.OVAL)
    tf = shp.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.0)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.word_wrap = False
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    r = p.add_run()
    r.text = text
    M3.style_run(r, size, True, P.WHITE, lang)
    return shp


def build_summary(sl, it, lang):
    title = L(it, "title", lang)
    ts, tl = P.fit(title, (36, 34, 32), True, 1, P.TW)
    th = M3.text_h(tl, ts)
    P.add_text(sl, P.LX, 0.30, P.TW, th, tl, ts, True, P.TEAL, lang)
    y = 0.30 + th + 0.08
    P.hline(sl, P.LX, P.LX + P.TW, y, P.TEAL)
    top = y + 0.18
    # the bottom block first (next line, then the cautions box above it), so the three messages take the rest
    nx = L(it, "next_line", lang)
    nsz, nl = P.fit(nx, (20, 19, 18, 17, 16), True, 1, P.TW)
    nh = M3.text_h(nl, nsz)
    y_next = 7.25 - nh
    ct = L(it, "caveat_title", lang)
    cav = ["· " + (kr if lang == "KR" else en) for kr, en in it["caveats"]]
    csz, cls = P.common_fit(cav, (17, 16.5, 16, 15.5, 15, 14.5, 14, 13.5, 13), False, 2, P.TW - 0.5)
    cth = M3.text_h([ct], 17)
    ch = sum(M3.text_h(c, csz) for c in cls)
    box_h = 0.12 + cth + 0.04 + ch + 0.12
    y_box = y_next - 0.16 - box_h
    pts = [kr if lang == "KR" else en for kr, en in it["points"]]
    tw = P.TW - 0.95
    rh = min(1.0, (y_box - 0.16 - top - 0.06 * (len(pts) - 1)) / len(pts))
    psz, pls = P.common_fit(pts, (24, 23, 22, 21, 20, 19, 18, 17), True, 2, tw, rh - 0.04)
    y = top
    for i in range(len(pts)):
        circle(sl, P.LX + 0.05, y + (rh - 0.62) / 2, 0.62, str(i + 1), P.TEAL, lang, 20)
        P.add_text(sl, P.LX + 0.9, y, tw, rh, pls[i], psz, True, P.INK, lang, anchor=MSO_ANCHOR.MIDDLE)
        y += rh + 0.06
    P.rect(sl, P.LX, y_box, P.TW, box_h, P.ROWFILL, MSO_SHAPE.ROUNDED_RECTANGLE)
    P.add_text(sl, P.LX + 0.25, y_box + 0.12, P.TW - 0.5, cth, [ct], 17, True, P.GREY, lang)
    yy = y_box + 0.12 + cth + 0.04
    for c in cls:
        hh = M3.text_h(c, csz)
        P.add_text(sl, P.LX + 0.25, yy, P.TW - 0.5, hh, c, csz, False, P.INK, lang)
        yy += hh
    P.add_text(sl, P.LX, y_next, P.TW, nh, nl, nsz, True, P.TEAL, lang)
    it.setdefault("sizes", {})[lang] = dict(points=psz, row_h=round(rh, 2), cautions=csz)
    return [title] + pts + [ct] + cav + [nx]


def build_fig(sl, it, lang):
    k = lang.lower()
    fi = dict(id=it["src"][0], kind=fig_kind(it), path=fig_path(it), title_kr=it["title_kr"], title_en=it["title_en"],
              msg_kr=it["msg_kr"], msg_en=it["msg_en"], cap_kr=it["cap_kr"], cap_en=it["cap_en"], swhy_kr="",
              swhy_en="")
    out = P.build_finding(sl, fi, lang)
    it.setdefault("lines", {})[lang] = fi["lines"][lang]
    it["path"], it["pkind"] = fi["path"], fi["kind"]
    if it.get("key"):                                   # how-to-read: a short key under the cropped figure
        Lo = fi["lines"][lang]
        y = Lo["y_f"] + Lo["fh"] + 0.16
        keys = ["· " + (kr if lang == "KR" else en) for kr, en in it["key"]]
        fw = P.TW - 2 * M3.INS_LR - 0.15
        for size in (16, 15.5, 15, 14.5, 14, 13.5, 13, 12.5, 12):
            fl = [P.fit_lines(t, size, False, 2, fw) for t in keys]
            if all(fl) and sum(M3.text_h(f, size) for f in fl) + 0.05 * (len(fl) - 1) <= 7.30 - y:
                break
        else:
            raise AssertionError((it["id"], lang, "key does not fit"))
        for f in fl:
            hh = M3.text_h(f, size)
            P.add_text(sl, P.LX, y, P.TW, hh, f, size, False, P.INK, lang)
            y += hh + 0.05
        it.setdefault("key_pt", {})[lang] = size
        out += keys
    return out


# ----------------------------------------------------------------------------------------------- notes
TOTAL: dict = {}


def notes(it, lang):
    k = lang.lower()
    W = C.WORDS[k]
    paras = []
    if it["id"] == C.ORDER[0]:
        paras.append(f"{W['cover']} " + C.COVER[k].format(n=len(C.ORDER), m=fmt(TOTAL[lang])))
    paras.append(W["script"].format(m=fmt(minutes(it[f"say_{k}"], lang))))
    paras += [P.fill(s) for s in it[f"say_{k}"]]
    paras.append(f"{W['point']} {P.fill(it['point_' + k])}")
    if it["kind"] == "fig":
        paras.append(f"{W['stars']} {P.fill(it['cap_' + k])}")
    if it[f"qa_{k}"]:
        paras.append(W["qa"])
        paras += [f"{W['q']}: {P.fill(q)} → {W['a']}: {P.fill(a)}" for q, a in it[f"qa_{k}"]]
    if it["kind"] == "fig":
        n = P.POS[it["src"][0]]
        paras.append(f"{W['more']} " + W["more_text"].format(refs=W["ref_one"].format(n=n)))
    else:
        paras.append(f"{W['more']} " + ("PI 덱 1번 슬라이드 = 부마다 결론과 그 슬라이드 번호를 모은 읽는 표." if lang == "KR"
                                         else "PI deck slide 1 = the reading table: each part's conclusion and its "
                                              "slides."))
    return paras


# ----------------------------------------------------------------------------------------------- build
def build(lang):
    prs = Presentation()
    prs.slide_width, prs.slide_height = Emu(P.SLIDE_W_EMU), Emu(P.SLIDE_H_EMU)
    P.strip_footer_placeholders(prs)
    blank = prs.slide_layouts[6]
    for sid in C.ORDER:
        it = C.S[sid]
        sl = prs.slides.add_slide(blank)
        fn = {"title": build_title, "overview": build_overview, "summary": build_summary, "fig": build_fig}[it["kind"]]
        it.setdefault("slide_text", {})[lang] = fn(sl, it, lang)
        nts = notes(it, lang)
        M3.set_notes(sl, nts, lang)
        it.setdefault("notes", {})[lang] = nts
    cp = prs.core_properties
    cp.title = f"PI talk deck, easy, {VERSION}" if lang == "EN" else f"발표용 쉬운 덱 {VERSION}"
    cp.subject = f"Easy talk deck ({lang}) from PI deck v4.3: 19 slides, the speech in the notes"
    cp.author = cp.last_modified_by = "make_talk_v1.py"
    cp.keywords, cp.comments = "", ""
    cp.created = cp.modified = datetime.datetime.now().replace(microsecond=0)
    cp.revision = 1
    out = TALK / f"PI_TALK_EASY_{lang}_{VERSION}.pptx"
    prs.save(str(out))
    return out


# ----------------------------------------------------------------------------------------------- checks
def pi_numbers():
    """numbers in the text and notes of every PI v4.3 slide, per language"""
    out = {}
    for lang in ("EN", "KR"):
        prs = Presentation(str(V4 / f"PI_FINAL_{lang}_v4.3.pptx"))
        assert len(prs.slides) == len(P.ORDER)
        for i, sl in enumerate(prs.slides, 1):
            txt = " ".join(s.text_frame.text for s in sl.shapes if s.has_text_frame)
            txt += " " + sl.notes_slide.notes_text_frame.text
            out[(lang, i)] = set(P.toks(txt))
    return out


def stripped(it, lang):
    """slide text + notes without the time tag and the cover paragraph (deck meta, not results)"""
    nts = [p for p in it["notes"][lang] if not TIME_TAG.match(p) and not p.startswith(C.WORDS[lang.lower()]["cover"])]
    return " ".join(it["slide_text"][lang]) + " " + " ".join(nts)


def raw_refs(it, lang):
    k = lang.lower()
    raw = " ".join(it[f"say_{k}"] + [it[f"point_{k}"]] + [q + " " + a for q, a in it[f"qa_{k}"]])
    return {str(P.POS[m]) for m in re.findall(r"\{(\w+)\}", raw)}


def content_checks():
    check(0, "talk order = 19 slides, ids unique", len(C.ORDER) == 19 and len(set(C.ORDER)) == 19, len(C.ORDER))
    for sid in C.ORDER:
        it = C.S[sid]
        for s in it["src"]:
            check(sid, f"source slide {s} is in PI deck v4.3", s in P.POS, s)
        if it["kind"] == "fig":
            p = fig_path(it)
            check(sid, "figure file exists", p.exists(), p)
            src0 = it["src"][0]
            if it["fig"][0] in ("pi", "user"):
                check(sid, f"figure = the figure of its PI source slide {src0} ({P.POS[src0]})",
                      V.S[src0]["fig"] == it["fig"][1], (V.S[src0]["fig"], it["fig"][1]))
            else:
                a = np.asarray(Image.open(p).convert("RGB"))
                b = np.asarray(Image.open(V4 / "figs" / V.S[src0]["fig"]).convert("RGB"))
                check(sid, f"cropped figure = top {a.shape[0]} rows of the PI figure of {src0}, pixel for pixel",
                      a.shape[1] == b.shape[1] and np.array_equal(a, b[:a.shape[0]]), (a.shape, b.shape))
                ft = P.FT_V4[src0]["text"]
                check(sid, "reason for the crop: the PI figure's legend block names PI slide numbers",
                      any("slides 25, 30, 59, 65" in t for t in ft), [t for t in ft if "slides" in t][:1])
        if it["kind"] == "overview":
            for r in it["rows"]:
                check(sid, "overview row points at talk slides that exist", all(i in TPOS for i in r[4]), r[4])


def text_checks(pin):
    for sid in C.ORDER:
        it = C.S[sid]
        for lang in ("EN", "KR"):
            k = lang.lower()
            slide_txt = " ".join(it["slide_text"][lang])
            notes_txt = "\n".join(it["notes"][lang])
            if it["kind"] == "fig":
                title_msg = P.fill(it[f"title_{k}"]) + " " + P.fill(it[f"msg_{k}"])
                cap = P.fill(it[f"cap_{k}"])
            else:
                title_msg, cap = L(it, "title", lang), None
            P.word_checks(sid, lang, slide_txt, notes_txt, title_msg, cap)
            if it.get("own_pr"):
                for nm in ("title", "msg"):
                    t = it[f"{nm}_{k}"]
                    if "Passive" in t:
                        check(sid, f"{lang} days 11-18 {nm}: 'Passive group (own PR)'", "(own PR)" in t, t[:120])
            # every number in its PI source slides (same language), a day, a talk slide, or a PI slide named
            allowed = set(DAYS) | {str(i) for i in TPOS.values()} | raw_refs(it, lang) | set(it.get("nums", ()))
            if it["kind"] == "fig":
                allowed.add(str(P.POS[it["src"][0]]))          # the '[Full numbers]' PI slide
            for s in it["src"]:
                allowed |= pin[(lang, P.POS[s])]
            toks = P.toks(stripped(it, lang))
            bad = sorted({t for t in toks if not P.num_ok(t, allowed)})
            check(sid, f"{lang} every number comes from its PI source slides {list(it['src'])}", not bad, bad)
            sc = it[f"say_{k}"]
            n = sum(len(re.sub(r"\s", "", p)) for p in sc) if lang == "KR" else sum(len(p.split()) for p in sc)
            lo, hi = (120, 900) if lang == "KR" else (40, 330)
            check(sid, f"{lang} script length in range ({lo}-{hi} {'chars' if lang == 'KR' else 'words'})",
                  lo <= n <= hi, n)
        te, tk = set(P.toks(stripped(it, "EN"))), set(P.toks(stripped(it, "KR")))
        check(sid, "EN and KR carry the same numbers (slide text + notes)", te == tk,
              f"EN only {sorted(te - tk)} | KR only {sorted(tk - te)}")


def verify(path, lang):
    prs = Presentation(str(path))
    check(0, f"{lang} slide count {len(C.ORDER)}", len(prs.slides) == len(C.ORDER), len(prs.slides))
    check(0, f"{lang} slide size 13.333 x 7.5 in", (prs.slide_width, prs.slide_height) == (P.SLIDE_W_EMU,
                                                                                         P.SLIDE_H_EMU))
    kill = {PP_PLACEHOLDER.DATE, PP_PLACEHOLDER.FOOTER, PP_PLACEHOLDER.SLIDE_NUMBER, PP_PLACEHOLDER.HEADER}
    for m in prs.slide_masters:
        for holder in [m, *m.slide_layouts]:
            check(0, f"{lang} no header / footer / date / slide-number placeholder on master / layouts",
                  not [p for p in holder.placeholders if p.placeholder_format.type in kill])
    for sl, sid in zip(prs.slides, C.ORDER):
        it = C.S[sid]
        check(sid, f"{lang} no placeholder", len(sl.placeholders) == 0)
        for shp in sl.shapes:
            t, b = shp.top / 914400, (shp.top + shp.height) / 914400
            l_, r = shp.left / 914400, (shp.left + shp.width) / 914400
            check(sid, f"{lang} shape inside the slide", t >= P.TOP - 1e-6 and b <= P.BOT + 1e-6 and l_ >= -1e-6 and
                  r <= P.SLIDE_W + 1e-6, (shp.shape_type, round(t, 2), round(b, 2), round(l_, 2), round(r, 2)))
            if shp.has_text_frame:
                check(sid, f"{lang} no text box holding only a number (row badges excepted)",
                      not re.fullmatch(r"\s*\d+\s*", shp.text_frame.text) or it["kind"] in ("overview", "summary"),
                      shp.text_frame.text)
        nt = sl.notes_slide.notes_text_frame.text
        check(sid, f"{lang} notes = built notes", nt == "\n".join(it["notes"][lang]))
        check(sid, f"{lang} notes start with the script", TIME_TAG.match(it["notes"][lang][1 if sid == C.ORDER[0]
                                                                                           else 0]) is not None)
        if it["kind"] != "fig":
            continue
        pics = [s for s in sl.shapes if s.shape_type == 13]
        check(sid, f"{lang} one picture", len(pics) == 1, len(pics))
        pic = pics[0]
        check(sid, f"{lang} picture = its file", hashlib.sha1(pic.image.blob).hexdigest() ==
              hashlib.sha1(it["path"].read_bytes()).hexdigest(), it["path"].name)
        Lo = it["lines"][lang]
        above = [s for s in sl.shapes if s.shape_type == 17 and s.top + s.height <= pic.top + 9144]
        check(sid, f"{lang} title, message, star line = 3 text boxes above the figure", len(above) == 3, len(above))
        check(sid, f"{lang} title <= 2 lines, message <= 2, star line <= 2",
              len(Lo["tl"]) <= 2 and len(Lo["ml"]) <= 2 and len(Lo["cl"]) <= 2)
        for nm in ("tl", "ml", "cl"):
            bb = [P.extra_bad(a, b) for a, b in zip(Lo[nm], Lo[nm][1:])]
            check(sid, f"{lang} {nm}: no line break inside a term or between a number and its unit", not any(bb), bb)
        if it["pkind"] in ("fig", "new"):
            sc = pic.width / 914400 / P.NATIVE_W
            check(sid, f"{lang} rule figure placed so its smallest font stays >= {P.MIN_PLACED_PT:g} pt",
                  M3.MIN_FIG_FONT * sc >= P.MIN_PLACED_PT - 1e-6, f"{M3.MIN_FIG_FONT:g} x {sc:.3f}")
        src0 = it["src"][0]
        if src0 in P.ARROWS:
            conns = [s for s in sl.shapes if s.shape_type == 9]
            check(sid, f"{lang} red arrows on the user's figure inside the picture", len(conns) == len(P.ARROWS[src0])
                  and all(pic.left - 9144 <= min(c.begin_x, c.end_x) and max(c.begin_x, c.end_x) <= pic.left +
                          pic.width + 9144 and pic.top - 9144 <= min(c.begin_y, c.end_y) and max(c.begin_y, c.end_y)
                          <= pic.top + pic.height + 9144 for c in conns), len(conns))


def main():
    t0 = datetime.datetime.now()
    g = subprocess.run([P.PY, "-I", P.GUARD, "pins"], capture_output=True, text=True)
    check(0, "post-hoc guard pins: RESULT OK", "RESULT: OK" in g.stdout, g.stdout.strip().splitlines()[-1:] or "")
    content_checks()
    for lang in ("EN", "KR"):
        TOTAL[lang] = sum(minutes(C.S[s][f"say_{lang.lower()}"], lang) for s in C.ORDER)
    outs = [build(lang) for lang in ("EN", "KR")]
    text_checks(pi_numbers())
    for lang, out in zip(("EN", "KR"), outs):
        verify(out, lang)
    allc = CHECKS + [dict(c, src="make_pi_v4.word_checks") for c in P.CHECKS]
    pd.DataFrame(allc).to_csv(TALK / f"make_talk_{VERSION}_checks.csv", index=False, encoding="utf-8-sig")
    rows = []
    for sid in C.ORDER:
        it = C.S[sid]
        rows.append(dict(slide=TPOS[sid], id=sid, kind=it["kind"], pi_source=",".join(f"{s}={P.POS[s]}" for s in
                                                                                      it["src"]),
                         min_kr=minutes(it["say_kr"], "KR"), min_en=minutes(it["say_en"], "EN"),
                         title_kr=it["title_kr"], title_en=it["title_en"]))
    pd.DataFrame(rows).to_csv(TALK / f"make_talk_{VERSION}_slides.csv", index=False, encoding="utf-8-sig")
    fails = [c for c in allc if not c["ok"]]
    print(f"make_talk_{VERSION}: {len(allc)} checks, {len(fails)} FAIL; talk time KR {fmt(TOTAL['KR'])} min, EN "
          f"{fmt(TOTAL['EN'])} min; {(datetime.datetime.now() - t0).seconds} s")
    for o in outs:
        print(o)
    for c in fails[:80]:
        print("FAIL", c["slide"], "|", c["check"], "|", c["detail"])
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
