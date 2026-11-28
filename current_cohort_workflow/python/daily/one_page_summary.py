"""one_page_summary.py - one slide: aim, the 18-day paradigm schedule, the previous cohort's findings and this
cohort's findings so far (user 2026-11-28: "please make 1 page slides what was my previous cohort finding and what is my
behavior paradigm schedule and aim and finding"). python-pptx only (lab rule docs/07: no PowerPoint COM).

Every number comes from PROJECT_KNOWLEDGE_IMPORTANT.md (previous cohort: section 9) or is recomputed here from this
cohort's tables (analysis/days/pr_table_days1-N.csv, assays/tail_immersion_all.csv, cohort_manifest.csv).
usage: python one_page_summary.py [--out FILE.pptx]
"""
import argparse
import glob
import re
from datetime import date
from pathlib import Path

import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt

P = Path(__file__).resolve().parent.parent
NAVY, TEXT, MUTED = "1F2A44", "26303F", "5B6573"
RED, BLUE = "C0392B", "2C6FBB"                       # Active / Passive (lab colours, cohort_plots.py)
MORPH, NAT, TRAIN = "FBE3CC", "E3ECF4", "EEF0F3"       # morphine days / natural reward days / FR training
PHASES = [(1, 5, "Baseline", "natural reward"), (6, 10, "Yoked", "morphine"), (11, 13, "Equal Access", "morphine"),
          (14, 16, "Withdrawal", "natural reward"), (17, 18, "Re-exposure", "morphine")]


def rgb(h):
    return RGBColor.from_string(h)


def text(slide, x, y, w, h, runs, size=10.5, color=TEXT, bold=False, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP,
         name=None, fill=None, spacing=1.0):
    """runs: a str, or a list of paragraphs; each paragraph a str or a list of (text, {bold, color, size})"""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        tb.name = name
    if fill:
        tb.fill.solid(); tb.fill.fore_color.rgb = rgb(fill)
    tf = tb.text_frame; tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.05); tf.margin_top = tf.margin_bottom = Inches(0.02)
    tf.vertical_anchor = anchor
    paras = runs if isinstance(runs, list) else [runs]
    for i, para in enumerate(paras):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align; p.line_spacing = spacing
        for t, o in ([(para, {})] if isinstance(para, str) else para):
            r = p.add_run(); r.text = t
            r.font.size = Pt(o.get("size", size)); r.font.bold = o.get("bold", bold)
            r.font.color.rgb = rgb(o.get("color", color)); r.font.name = "Calibri"
    return tb


def rect(slide, x, y, w, h, fill, line=None, name=None, shape=MSO_SHAPE.RECTANGLE):
    s = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    s.fill.solid(); s.fill.fore_color.rgb = rgb(fill)
    if line:
        s.line.color.rgb = rgb(line); s.line.width = Pt(0.75)
    else:
        s.line.fill.background()
    s.shadow.inherit = False
    if name:
        s.name = name
    return s


def header(slide, x, y, w, label, color=NAVY):
    text(slide, x, y, w, 0.3, [[(label, {"bold": True, "color": color, "size": 13})]], name=f"Header {label}")
    ln = slide.shapes.add_connector(1, Inches(x + 0.05), Inches(y + 0.31), Inches(x + w), Inches(y + 0.31))
    ln.line.color.rgb = rgb(color); ln.line.width = Pt(1.0)


def this_cohort():
    """PR (RequirementLast, own-PR sessions, mouse mean per phase) and TI (mouse mean per phase) per group"""
    pr_f = sorted(glob.glob(str(P / "analysis" / "days" / "pr_table_days1-*.csv")),
                  key=lambda f: int(re.search(r"days1-(\d+)", f).group(1)))[-1]
    T = pd.read_csv(pr_f)
    last_day = int(T.day.max())
    M = pd.read_csv(P / "cohort_manifest.csv")
    grp = {(r.cage_folder, r.mouse): r.group for r in M.itertuples()}
    T["group"] = [grp.get((c, m), "") for c, m in zip(T.cage, T.mouse)]
    TI = pd.read_csv(P / "assays" / "tail_immersion_all.csv")
    TI["group"] = [grp.get((c, m), "") for c, m in zip(TI.cage, TI.mouse)]
    rows = []
    for a, b, name, rew in [(3, 5, "Baseline", "natural reward")] + PHASES[1:]:     # Baseline PR = days 3-5
        b2 = min(b, last_day)
        if a > last_day:
            break
        own = T[(T.task == "PR") & T.day.between(a, b2)].groupby(["group", "cage", "mouse"]).pr.mean().reset_index()
        ti = TI[TI.day.between(max(a, 5), b2)].groupby(["group", "cage", "mouse"]).latency_s.mean().reset_index()
        cell = {}
        for g in ("Active", "Passive"):
            x = own[own.group == g].pr
            y = ti[ti.group == g].latency_s
            cell[g] = (x.median() if len(x) else None, x.min() if len(x) else None, x.max() if len(x) else None,
                       y.median() if len(y) else None)
        days = f"{a}-{b2}" if b2 > a else f"{a}"
        rows.append((name, days, rew, cell))
    return rows, last_day, Path(pr_f).name


def build(out: Path):
    rows, last_day, pr_name = this_cohort()
    prs = Presentation(); prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    s = prs.slides.add_slide(prs.slide_layouts[6])

    # ---------------- title
    text(s, 0.4, 0.18, 12.5, 0.5, [[("Same drug, different choice: ", {"bold": True, "color": NAVY, "size": 24}),
                                    ("which neurons drive opioid seeking?",
                                     {"bold": False, "color": NAVY, "size": 20})]], name="Title")
    text(s, 0.4, 0.68, 12.5, 0.3, f"One-page summary · previous cohort (14 mice, Dec 2025 - Jan 2026) and this TRAP + "
         f"Xenium cohort (8 mice, days 1-{last_day} so far) · {date.today():%Y-%m-%d}", size=11.5, color=MUTED,
         name="Subtitle")

    # ---------------- aim (top left)
    header(s, 0.4, 1.05, 4.15, "Aim")
    text(s, 0.4, 1.42, 4.15, 2.0, [
        [("Question: ", {"bold": True}), ("does choosing (earning) morphine build a different motivational phenotype "
                                          "and circuit than getting the same morphine without choice?", {})],
        [("Design: ", {"bold": True}), ("Active", {"bold": True, "color": RED}),
         (" mice lick to earn morphine (progressive ratio, PR). On days 6-10 only, each ", {}),
         ("Passive", {"bold": True, "color": BLUE}),
         (" mouse gets a replay of its partner's drops (same delivery times from session start, same valve, ~18 min "
          "later); on every other day both groups earn by their own PR. Choice vs no choice - not drug vs no drug.", {})],
        [("Hypotheses: ", {"bold": True}), ("(1) morphine reinforcement needs voluntary action; (2) withdrawal-driven "
                                            "craving raises re-exposure motivation only in Active mice.", {})],
        [("Then: ", {"bold": True}), ("whole-brain TRAP (which regions) + Xenium (which genes) -> candidate cells -> "
                                      "imaging and silencing.", {})],
    ], size=10, spacing=1.0, name="Aim text")

    # ---------------- schedule (top right)
    X0, Y0, W = 4.75, 1.05, 8.2
    header(s, X0, Y0, W, "Paradigm: 18 days, one session a day (15:10 auto-stop; day 13 = 20 min)")
    lab_w = 1.05
    dw = (W - lab_w) / 18
    gy = Y0 + 0.42
    # phase bands
    for a, b, name, rew in PHASES:
        x = X0 + lab_w + (a - 1) * dw
        col = MORPH if rew == "morphine" else NAT
        rect(s, x, gy, (b - a + 1) * dw - 0.03, 0.42, col, name=f"Phase {name}")
        fs = 10 if b - a >= 3 else (9 if b - a == 2 else 8.5)          # narrow phases: smaller names, days below
        text(s, x, gy + 0.01, (b - a + 1) * dw - 0.03, 0.22, [[(name, {"bold": True, "size": fs})]],
             align=PP_ALIGN.CENTER, name=f"Phase label {name}")
        text(s, x, gy + 0.21, (b - a + 1) * dw - 0.03, 0.2, [[(rew, {"size": 8.5 if b - a >= 2 else 7.5, "color": MUTED})]],
             align=PP_ALIGN.CENTER, name=f"Reward {name}")
    # day numbers
    for d in range(1, 19):
        text(s, X0 + lab_w + (d - 1) * dw, gy + 0.45, dw - 0.03, 0.2, [[(str(d), {"size": 8.5, "color": MUTED})]],
             align=PP_ALIGN.CENTER, name=f"Day {d}")
    # group rows
    def seg(row_y, a, b, label, fill, color, nm):
        x = X0 + lab_w + (a - 1) * dw
        rect(s, x, row_y, (b - a + 1) * dw - 0.03, 0.34, fill, name=nm)
        text(s, x, row_y + 0.02, (b - a + 1) * dw - 0.03, 0.3, [[(label, {"size": 9, "color": color, "bold": True})]],
             align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE, name=nm + " text")
    ya, yp = gy + 0.7, gy + 1.08
    text(s, X0, ya + 0.02, lab_w, 0.3, [[("Active", {"bold": True, "color": RED, "size": 11})]], name="Row Active")
    text(s, X0, yp + 0.02, lab_w, 0.3, [[("Passive", {"bold": True, "color": BLUE, "size": 11})]], name="Row Passive")
    seg(ya, 1, 2, "FR", TRAIN, RED, "A FR"); seg(ya, 3, 18, "earns its reward by PR on every day (licks are real)",
                                                   "F7DCD8", RED, "A PR")
    seg(yp, 1, 2, "FR", TRAIN, BLUE, "P FR"); seg(yp, 3, 5, "own PR", "D6E4F3", BLUE, "P PR1")
    seg(yp, 6, 10, "YOKED: partner's drops replayed, intraoral spout", "BFD3EC", BLUE, "P yoked")
    seg(yp, 11, 18, "own PR again (licks are real)", "D6E4F3", BLUE, "P PR2")
    # assays row
    ys = yp + 0.42
    text(s, X0, ys, lab_w, 0.25, [[("Assays", {"bold": True, "size": 10})]], name="Row assays")
    for d in range(1, 19):
        lab = ("TI·TST·HOT" if d in (5, 10, 13, 16, 18) else "TI") if d >= 5 else ""
        if d == 9:
            lab = "TI·Straub"
        if lab:
            text(s, X0 + lab_w + (d - 1) * dw - 0.04, ys, dw + 0.05, 0.25,
                 [[(part, {"size": 7, "color": MUTED})] for part in lab.split("·")],
                 align=PP_ALIGN.CENTER, spacing=0.85, name=f"Assay {d}")
    text(s, X0, ys + 0.47, W, 0.36, [
        [("Session 910 s (day 13 = 20 min: PR over the whole session, all else over the first 15:10) · morphine via the "
          "valve, 3-4 µL per drop (~16-22 mg/kg/day) · TI = tail immersion, TST = tail "
          "suspension, HOT = hot plate · Straub: this cohort day 9 (previous cohort days 10, 16)",
          {"size": 8.5, "color": MUTED})]], name="Schedule notes")

    # ---------------- previous cohort (bottom left)
    BX, BY, BW = 0.4, 3.78, 6.15
    header(s, BX, BY, BW, "Previous cohort: 14 mice (6 Active, 8 Passive; 7 Passive from day 14)")
    tb = s.shapes.add_table(5, 4, Inches(BX + 0.05), Inches(BY + 0.42), Inches(3.05), Inches(1.15)).table
    tb.columns[0].width = Inches(1.05); tb.columns[1].width = Inches(0.62); tb.columns[2].width = Inches(0.68)
    tb.columns[3].width = Inches(0.70)
    prev = [("PR breakpoint", "Active", "Passive", "p"), ("Baseline (Pre 4-5)", "24.5", "25.3", "0.85"),
            ("Equal Access", "29.5", "19.0", "0.0007"), ("Withdrawal", "23.5", "29.7", "0.008"),
            ("Re-exposure", "31.5", "14.0", "0.001")]
    for i, rr in enumerate(prev):
        for j, v in enumerate(rr):
            c = tb.cell(i, j); c.text = v
            p = c.text_frame.paragraphs[0]; p.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER
            f = p.runs[0].font; f.size = Pt(9.5); f.name = "Calibri"; f.bold = (i == 0)
            f.color.rgb = rgb("FFFFFF" if i == 0 else (RED if j == 1 else BLUE if j == 2 else TEXT))
            c.fill.solid(); c.fill.fore_color.rgb = rgb(NAVY if i == 0 else ("F6F7F9" if i % 2 else "FFFFFF"))
            c.margin_left = c.margin_right = Inches(0.04); c.margin_top = c.margin_bottom = Inches(0.01)
    text(s, BX + 0.05, BY + 1.6, 3.05, 0.38, [[("rewards (max Trial; this cohort's table = rewards + 1): group median of "
                                                "the mouse phase means; exact Mann-Whitney, mice as n, uncorrected",
                                                {"size": 8, "color": MUTED})]],
         name="Prev table note")
    text(s, BX + 3.2, BY + 0.4, BW - 3.2, 3.0, [
        [("Choice changes what a mouse works for: ", {"bold": True}),
         ("Active mice work harder for morphine (Equal Access, Re-exposure); the Passive group works harder for the "
          "natural reward in Withdrawal (days 14-16; it flipped on days 15-16).", {})],
        [("Addiction score (EFA, built on these 14 mice): ", {"bold": True}),
         ("Active 91 vs Passive 33, no overlap (p 0.0007).", {})],
    ], size=9.5, spacing=1.0, name="Prev right text")
    text(s, BX + 0.05, BY + 1.98, BW - 0.05, 1.32, [
        [("Lick level (pause model): ", {"bold": True}),
         ("vs a natural reward, a morphine reward makes Active mice less likely to stop 5-23 s later (odds x0.68 at 9 s) "
          "and Passive mice more likely to stop 1-8 s later (x2.6 at 2.6 s); in held-out mice the filters beat reward "
          "rate: Active 6/6 (p 0.031), Passive 7/8 (p 0.055, a trend).", {})],
        [("Pharmacology: ", {"bold": True}), ("no detectable difference while yoked (TI, HOT, TST, Straub; brain morphine "
                                              "in a separate PK cohort of 5 pairs: 113 vs 141 ng/g, p 0.34). From day 11, "
                                              "when intake is no longer matched: TI higher in Active on day 11 (4.27 vs "
                                              "2.27 s, p 0.0013) and days 17-18; HOT higher in Passive on day 16, in "
                                              "Active on day 18.", {})],
        [("Brain (TRAP cohort, 20 mice, one phase each): ", {"bold": True}),
         ("ORBm and BMAp (PL weaker) are candidates for opioid seeking - Active peaks at Equal Access, falls to the "
          "Passive level in Withdrawal, rises at Re-exposure (p 0.065 / 0.050; none of 177 regions survives FDR); "
          "COAa runs the other way (a lead). Candidates, not proof.", {})],
    ], size=9, spacing=1.0, name="Prev bottom text")

    # ---------------- this cohort (bottom right)
    CX, CW = 6.75, 6.2
    header(s, CX, BY, CW, f"This cohort so far: days 1-{last_day} (8 mice: 4 Active, 4 Passive)", color=NAVY)
    n_r = len(rows) + 1
    t2 = s.shapes.add_table(n_r, 5, Inches(CX + 0.05), Inches(BY + 0.42), Inches(CW - 0.1), Inches(0.27 * n_r)).table
    for j, wd in enumerate((1.75, 1.2, 1.2, 0.95, 0.95)):
        t2.columns[j].width = Inches(wd)
    hdr = ("Phase (days)", "PR Active", "PR Passive grp", "TI Active", "TI Passive grp")
    for j, v in enumerate(hdr):
        c = t2.cell(0, j); c.text = v
    for i, (name, days, rew, cell) in enumerate(rows, start=1):
        a, p_ = cell["Active"], cell["Passive"]
        fmt = lambda t: "-" if t[0] is None else (f"{t[0]:.1f}" if t[1] == t[2] else f"{t[0]:.1f} [{t[1]:.1f}-{t[2]:.1f}]")
        pv = "yoked, no own PR" if name == "Yoked" else fmt(p_)
        vals = (f"{name} ({days})", fmt(a), pv, "-" if a[3] is None else f"{a[3]:.2f} s",
                "-" if p_[3] is None else f"{p_[3]:.2f} s")
        for j, v in enumerate(vals):
            t2.cell(i, j).text = v
    for i in range(n_r):
        for j in range(5):
            c = t2.cell(i, j); p = c.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER
            f = p.runs[0].font; f.size = Pt(9.5); f.name = "Calibri"; f.bold = (i == 0)
            f.color.rgb = rgb("FFFFFF" if i == 0 else (RED if j in (1, 3) else BLUE if j in (2, 4) else TEXT))
            c.fill.solid(); c.fill.fore_color.rgb = rgb(NAVY if i == 0 else ("F6F7F9" if i % 2 else "FFFFFF"))
            c.margin_left = c.margin_right = Inches(0.04); c.margin_top = c.margin_bottom = Inches(0.01)
    ty = BY + 0.42 + 0.27 * n_r + 0.06
    text(s, CX + 0.05, ty, CW - 0.1, 0.3, [[("PR = RequirementLast (rewards + 1), mouse mean per phase, group median "
                                            "[range]; TI = group median of the mouse means (Baseline = day 5)",
                                            {"size": 8, "color": MUTED})]], name="This table note")
    text(s, CX + 0.05, ty + 0.28, CW - 0.1, 1.3, [
        [("So far: ", {"bold": True}),
         ("Equal Access as in the previous cohort - Active > Passive group, no overlap. Withdrawal day 1 is already "
          "reversed (Passive group 40.5 vs Active 18.0), earlier than in the previous cohort, which reversed only on "
          "days 15-16 (day 14 alone: 31.5 vs 29.0 rewards, p 0.45).", {})],
        [("Exposure: ", {"bold": True}), ("matched while yoked (each Passive mouse got its partner's drops; TI 4.09 vs "
                                          "4.09 s); from day 11 the Active group earned about twice the drops (104-114 "
                                          "vs 49-54 on days 11-13, whole sessions).", {})],
        [("Caution: ", {"bold": True}), ("4 vs 4 mice (smallest exact p 0.029); Withdrawal days 15-16 and Re-exposure "
                                         "17-18 still to come; the full analysis and the pooling question after day 18.",
                                         {})],
    ], size=9, spacing=1.0, name="This cohort text")

    text(s, 0.4, 7.12, 12.5, 0.3, "Sources: C:\\Data\\Nov_2026_XeniumBatch\\PROJECT_KNOWLEDGE_IMPORTANT.md §9 + §15; Nov "
         "deck s14, s21-22, s29-30, s33, s73, s88; Apr deck s81; run_009 (TST_HOT_TAIL, session_inventory) · this "
         f"cohort: {pr_name}, "
         "assays\\tail_immersion_all.csv, cohort_manifest.csv · tools\\one_page_summary.py", size=8, color=MUTED,
         name="Footer")
    s.notes_slide.notes_text_frame.text = (
        "EN: Aim, paradigm, previous findings, and this cohort so far on one page. The yoke is only on days 6-10; on "
        "every other day all mice earn their own reward, so their licks and PR are real. Two parts of the previous "
        "result are seen so far: Active > Passive group in Equal Access (no overlap), and a flip in Withdrawal - "
        "already on day 1, earlier than in the previous cohort (which flipped on days 15-16). Re-exposure (days "
        "17-18) is still to come. 4 vs 4, exploratory.\n"
        "KR: 목적, 일정, 이전 코호트 결과, 이번 코호트 결과(지금까지)를 한 장에 모았습니다. 요크는 6-10일차뿐이고, "
        "나머지 날은 모든 쥐가 스스로 핥아 보상을 받으므로 핥기와 PR이 실제 값입니다. 이전 결과 중 두 가지가 "
        "지금까지 보입니다: Equal Access에서 Active > Passive 그룹 (겹침 없음), Withdrawal 역전 - 이번에는 첫날(14일)"
        "부터로 이전 코호트(15-16일)보다 이릅니다. Re-exposure(17-18일)는 아직입니다. 4 대 4, 탐색적.")
    out.parent.mkdir(parents=True, exist_ok=True)
    prs.save(out)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=P / "analysis" / "ppt" / f"one_page_summary_{date.today():%Y%m%d}.pptx")
    a = ap.parse_args()
    print(build(a.out))
