# PORT_SOURCE: python\autoresearch\drug_filter_model\lab_meeting_2026OCT\figs_v3.py sha256=190880e1f47bbe5c4fff414c75d9450ade67dfa32eecb8407608205d7dfa8502 (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - OUT (made at import): PYB\figs_v3 instead of figs_v3\ next to the code; B4 uses only setup() and the colours
"""Schematic figures for the v3 lab-meeting deck (readable for non-experts). Every figure is drawn at its display size on
the slide (12.3 x 4.9 in unless noted), so a 14 pt label in the figure is 14 pt on screen; nothing is below 14 pt.
Numbers come from the slides they replace (no new data). make(lang) -> {name: path}
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

HERE = Path(__file__).parent
import sys  # noqa: E402  PORT 2026-12-01
sys.path.insert(0, str(HERE.parent))  # PORT 2026-12-01: drug_filter_model (newcohort_paths.py)
import newcohort_paths as npth  # noqa: E402  PORT 2026-12-01
OUT = npth.FIGS_V3  # PORT 2026-12-01: was HERE / "figs_v3" next to the code -> PYB\figs_v3
OUT.mkdir(exist_ok=True)
ACT, PAS, MOR, WAT, INK, MUT = "#D62728", "#1F77B4", "#B3266B", "#5B9BD5", "#222222", "#6E6E6E"
TEAL, BLUE, GOLD, GREEN = "#00796B", "#2A6F97", "#C27C3A", "#2E7D32"
W, H = 12.3, 4.9


def setup(lang):
    plt.rcParams.update({"font.family": "Malgun Gothic" if lang == "kr" else "Calibri", "font.size": 16,
                         "axes.unicode_minus": False, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": MUT, "xtick.color": MUT, "ytick.color": MUT, "xtick.labelsize": 15,
                         "ytick.labelsize": 15, "axes.titlesize": 17, "axes.titleweight": "bold",
                         "axes.titlelocation": "left"})


def L(lang, en, kr):
    return kr if lang == "kr" else en


def box(ax, x, y, w, h, text, fc, ec=None, color=INK, size=16, bold=False, ls="-", lw=1.5, italic=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=0.12", fc=fc, ec=ec or fc, lw=lw,
                                ls=ls))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, color=color,
            fontweight="bold" if bold else "normal", style="italic" if italic else "normal")


def save(fig, name, lang):
    p = OUT / f"{name}_{lang}.png"
    fig.savefig(p, dpi=200, facecolor="white")
    plt.close(fig)
    return p


def paradigm(lang):
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(-2.6, 18.6)
    ax.set_ylim(0, 10)
    ax.axis("off")
    for d in range(1, 19):
        ax.text(d, 9.45, str(d), ha="center", fontsize=15, color=MUT)
    ax.text(-0.2, 9.45, L(lang, "day", "날"), ha="right", fontsize=15, color=MUT)
    rows = [(7.9, L(lang, "Phase", "단계")), (6.1, L(lang, "Reward", "보상")), (3.9, "Active"), (2.0, "Passive")]
    for y, lab in rows:
        ax.text(-0.2, y + 0.65, lab, ha="right", va="center", fontsize=17, fontweight="bold",
                color=ACT if lab == "Active" else PAS if lab == "Passive" else INK)
    phases = [(1, 2, L(lang, "training", "훈련"), "#F2F2F2"), (3, 5, L(lang, "baseline", "baseline"), "#E6E6E6"),
              (6, 10, L(lang, "one earns, one is yoked", "한쪽만 직접 얻음"), "#F6D9E5"),
              (11, 13, L(lang, "both earn", "둘 다 얻음"), "#E6E6E6"), (14, 16, L(lang, "abstinence", "금단"), "#DCEAF4"),
              (17, 18, L(lang, "re-exposure", "재노출"), "#F6D9E5")]
    for a, b, lab, c in phases:
        box(ax, a - 0.45, 7.9, b - a + 0.9, 1.3, lab, c, size=16, bold=True)
    for a, b, lab, c, tc in [(3, 5, L(lang, "water", "물"), "#C5DDEF", INK), (6, 13, "morphine", "#E8B4C8", MOR),
                             (14, 16, L(lang, "water", "물"), "#C5DDEF", INK), (17, 18, "morphine", "#E8B4C8", MOR)]:
        box(ax, a - 0.45, 6.1, b - a + 0.9, 1.3, lab, c, color=tc, size=17, bold=True)
    for y, col, mid in [(3.9, ACT, L(lang, "earns each dose", "매번 직접 얻음")),
                        (2.0, PAS, L(lang, "same doses, not earned", "같은 양, 그냥 받음"))]:
        box(ax, 0.55, y, 4.9, 1.3, L(lang, "same", "같음"), "white", ec=col, color=MUT, size=16, italic=True)
        box(ax, 5.55, y, 4.9, 1.3, mid, "white", ec=col, color=col, size=17, bold=True)
        box(ax, 10.55, y, 7.9, 1.3, L(lang, "same: both earn their own", "같음: 둘 다 직접 얻음"), "white", ec=col, color=MUT,
            size=16, italic=True)
    ax.add_patch(Rectangle((5.45, 1.75), 5.1, 3.75, fill=False, ec=MOR, lw=2.5, ls="--"))
    ax.text(8.0, 5.62, L(lang, "the only difference", "유일한 차이"), ha="center", fontsize=17, color=MOR, fontweight="bold")
    ax.text(0.55, 0.75, L(lang, "Effort: from day 3 every reward costs more licks (progressive ratio).",
                          "노력: 3일부터 보상마다 필요한 lick이 늘어남 (progressive ratio)."), fontsize=16, color=MUT)
    return save(fig, "paradigm", lang)


def trap_prediction(lang):
    fig, ax = plt.subplots(figsize=(5.4, 4.3))
    fig.subplots_adjust(left=0.2, right=0.97, top=0.9, bottom=0.17)
    labs = ["During", "Post", "Withdr.", "Re-exp."]
    ax.bar(range(4), [1.0, 0.25, 0.2, 0.25], color=["#9A9A9A", "#D9D9D9", "#D9D9D9", "#D9D9D9"], width=0.65)
    ax.set_xticks(range(4))
    ax.set_xticklabels(labs, fontsize=15)
    ax.set_yticks([])
    ax.set_ylabel(L(lang, "Active − Passive gap", "Active - Passive 차이"), fontsize=16)
    ax.text(0, 1.04, L(lang, "only Active licks", "Active만 lick"), ha="center", fontsize=15, color=MUT)
    ax.set_ylim(0, 1.25)
    ax.set_title(L(lang, "Schematic", "모식도"), fontsize=15, color=MUT, fontweight="normal")
    return save(fig, "trap_prediction", lang)


def three_patterns(lang):
    fig, axes = plt.subplots(1, 3, figsize=(W, H), sharey=True)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.78, bottom=0.14, wspace=0.12)
    x = range(4)
    pats = [(L(lang, "Finding A: ORBm, BMAp", "Finding A: ORBm, BMAp"), L(lang, "opioid seeking", "opioid seeking"),
             [0.6, 1.0, 0.7, 0.9], [0.3, 0.3, 0.3, 0.3], TEAL),
            (L(lang, "Not chosen: behaviour-matched", "고르지 않음: 행동과 맞는 영역"),
             L(lang, "both kinds of wanting", "두 종류의 원함 모두"), [0.5, 0.9, 0.4, 0.9], [0.4, 0.4, 0.9, 0.4], MUT),
            (L(lang, "Finding B: COAa", "Finding B: COAa"), L(lang, "general seeking", "general seeking"),
             [0.5, 0.4, 0.4, 0.5], [0.5, 0.85, 0.85, 0.5], GOLD)]
    for ax, (t, sub, a, p, c) in zip(axes, pats):
        ax.plot(x, a, "o-", color=ACT, lw=3, ms=9, label="Active")
        ax.plot(x, p, "o-", color=PAS, lw=3, ms=9, label="Passive")
        ax.set_xticks(list(x))
        ax.set_xticklabels(["During", "Post", "Withdr.", "Re-exp."], fontsize=15)
        ax.set_yticks([])
        ax.set_ylim(0.1, 1.15)
        ax.set_title(t, color=c, fontsize=17, pad=30)
        ax.text(0, 1.06, sub, transform=ax.transAxes, fontsize=16, color=c)
    axes[0].set_ylabel(L(lang, "TRAP (schematic)", "TRAP (모식도)"), fontsize=16)
    h_, l_ = axes[0].get_legend_handles_labels()
    fig.legend(h_, l_, frameon=False, fontsize=15, loc="upper right", ncol=2)
    return save(fig, "three_patterns", lang)


def funnel(lang):
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 12.3)
    ax.set_ylim(0, 4.9)
    ax.axis("off")
    steps = [(L(lang, "138 forebrain regions", "forebrain 138개 영역"), "#DCE6F0"),
             (L(lang, "4 clusters by Active − Passive profile", "Active - Passive 프로필로 4개 cluster"), "#C7D7E8"),
             (L(lang, "2 clusters with the motivation pattern", "동기 패턴을 가진 2개 cluster"), "#A9C3DD"),
             (L(lang, "7 regions: Active > Passive in every phase", "7개 영역: 모든 단계에서 Active > Passive"), "#7FA6CC"),
             (L(lang, "2 regions kept: ORBm, BMAp", "남은 2개 영역: ORBm, BMAp"), TEAL)]
    for k, (t, c) in enumerate(steps):
        w = 11.6 - k * 1.55
        x0 = (12.3 - w) / 2
        y0 = 4.05 - k * 0.92
        ax.add_patch(FancyBboxPatch((x0, y0), w, 0.74, boxstyle="round,pad=0,rounding_size=0.12", fc=c, ec="none"))
        ax.text(6.15, y0 + 0.37, t, ha="center", va="center", fontsize=18, fontweight="bold",
                color="white" if k == 4 else INK)
    return save(fig, "funnel", lang)


def silence_prediction(lang):
    fig, axes = plt.subplots(1, 2, figsize=(W, H), sharey=True)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.83, bottom=0.14, wspace=0.12)
    sets = [(L(lang, "Silence ORBm / BMAp", "ORBm / BMAp 억제"), [0.4, 1.0]), (L(lang, "Silence COAa", "COAa 억제"), [0.5, 0.5])]
    for ax, (t, after) in zip(axes, sets):
        for i, (lab, a) in enumerate(zip([L(lang, "opioid seeking", "opioid seeking"), L(lang, "water seeking", "물 seeking")],
                                         after)):
            ax.bar(i - 0.18, 1.0, 0.34, color="#BDBDBD", label=L(lang, "before", "억제 전") if i == 0 else None)
            ax.bar(i + 0.18, a, 0.34, color="white", ec=TEAL, hatch="//", lw=2, label=L(lang, "silenced", "억제") if i == 0 else None)
            ax.text(i + 0.18, a + 0.04, "↓" if a < 1 else "=", ha="center", fontsize=24, color=MOR if a < 1 else MUT,
                    fontweight="bold")
        ax.set_xticks([0, 1])
        ax.set_xticklabels([L(lang, "opioid seeking", "opioid seeking"), L(lang, "water seeking", "물 seeking")], fontsize=16)
        ax.set_yticks([])
        ax.set_ylim(0, 1.35)
        ax.set_title(t, fontsize=18, pad=12)
    axes[0].set_ylabel(L(lang, "seeking (schematic)", "seeking (모식도)"), fontsize=16)
    h_, l_ = axes[0].get_legend_handles_labels()
    fig.legend(h_, l_, frameon=False, fontsize=15, loc="upper right", ncol=2)
    return save(fig, "silence_prediction", lang)


def summary(lang):
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 12.3)
    ax.set_ylim(0, 4.9)
    ax.axis("off")
    box(ax, 0.3, 2.75, 5.2, 1.6, L(lang, "A · ORBm, BMAp\nActive > Passive → opioid seeking",
                                   "A · ORBm, BMAp\nActive > Passive → opioid seeking"), "#E3F1EF", ec=TEAL, size=18, bold=True,
        color=TEAL)
    box(ax, 0.3, 0.55, 5.2, 1.6, L(lang, "B · COAa\nPassive > Active → general seeking",
                                   "B · COAa\nPassive > Active → general seeking"), "#FBF0E3", ec=GOLD, size=18, bold=True,
        color=GOLD)
    box(ax, 7.0, 2.75, 5.0, 1.6, L(lang, "Xenium\nwho are the TRAPed cells?", "Xenium\nTRAP된 세포는 누구인가?"), "#E7EEF6", ec=BLUE,
        size=18, bold=True, color=BLUE)
    box(ax, 7.0, 0.55, 5.0, 1.6, L(lang, "Chemogenetics\ndo they cause the seeking?", "Chemogenetics\nseeking을 일으키는가?"),
        "#F6E3EC", ec=MOR, size=18, bold=True, color=MOR)
    for y0 in (3.55, 1.35):
        for y1 in (3.55, 1.35):
            ax.add_patch(FancyArrowPatch((5.55, y0), (6.95, y1), arrowstyle="-|>", mutation_scale=22, color=MUT, lw=2))
    return save(fig, "summary", lang)


def panel(lang):
    fig = plt.figure(figsize=(W, H))
    axn = fig.add_axes([0, 0, 0.36, 1])
    axn.set_xlim(0, 4.4)
    axn.set_ylim(0, 4.9)
    axn.axis("off")
    for k, (big, lab, c) in enumerate([("299", L(lang, "genes on one shared panel", "유전자, 공통 panel 하나"), BLUE),
                                       ("20 / 20", L(lang, "target cell types found", "목표 세포 유형을 모두 찾음"), TEAL),
                                       ("~0.90", L(lang, "mean recall at Xenium depth (atlas: 0.92)", "Xenium 깊이 평균 recall (atlas: 0.92)"), GOLD)]):
        y = 4.15 - k * 1.5
        axn.text(0.2, y, big, fontsize=32, fontweight="bold", color=c, va="center")
        axn.text(0.2, y - 0.52, lab, fontsize=16, color=INK, va="center")
    ax = fig.add_axes([0.53, 0.08, 0.42, 0.84])
    cats = [(L(lang, "Cell identity", "세포 identity"), 135), (L(lang, "Morphine-dependence state", "morphine 의존 상태"), 46),
            (L(lang, "Druggable receptors", "약물 표적 수용체"), 44), (L(lang, "Plasticity", "가소성"), 30),
            (L(lang, "Activity (immediate-early)", "활동 (immediate-early)"), 19),
            (L(lang, "Transcription factors", "전사인자"), 13), (L(lang, "Circadian", "일주기"), 10),
            (L(lang, "Reporters (tdTomato, STOP)", "reporter (tdTomato, STOP)"), 2)]
    y = range(len(cats))[::-1]
    ax.barh(list(y), [c[1] for c in cats], color=[BLUE, MOR, "#3C8DBC", "#7D8F7B", ACT, BLUE, "#3C8DBC", "#7D8F7B"], height=0.62)
    ax.set_yticks(list(y))
    ax.set_yticklabels([c[0] for c in cats], fontsize=15)
    ax.tick_params(axis="y", length=0)
    for yy, (_, v) in zip(y, cats):
        ax.text(v + 2, yy, str(v), va="center", fontsize=15, color=INK)
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    ax.set_title(L(lang, "What the 299 genes are for", "299개 유전자의 용도"), fontsize=17, pad=8)
    return save(fig, "panel", lang)


ORBM = [("L2/3 IT CTX Glut", 8.9, .93), ("L4/5 IT CTX Glut", 14.2, .88), ("L5 IT CTX Glut", 4.4, .69),
        ("L5 ET CTX Glut", 3.7, .96), ("L5 NP CTX Glut", 4.0, .99), ("L6 CT CTX Glut", 21.5, .93), ("L6b CTX Glut", 1.6, .93),
        ("L6 IT CTX Glut", 11.3, .71), ("Pvalb Gaba", 2.9, .96), ("Sst Gaba", 5.6, .94), ("Vip Gaba", 3.7, .95),
        ("Lamp5 Gaba", 2.9, .96)]
BMAP = [("MEA Slc17a7 Glut", 4.0, .99), ("MEA-COA-BMA Ccdc42 Glut", 9.7, .94), ("MEA Otp Foxp2 Glut", 1.5, .99),
        ("MEA-BST Otp Zic2 Glut", 1.3, .93), ("SI-MA-LPO-LHA Skor1 Glut", 2.2, .98), ("MEA-BST Sox6 Gaba", 8.7, .91),
        ("MEA-BST Lhx6 Sp9 Gaba", 6.5, .93), ("CEA-BST Ebf1 Pdyn Gaba", 7.0, .95)]


def populations(lang):
    fig = plt.figure(figsize=(W, H))
    for k, (rows, title, x0, w) in enumerate([(ORBM, L(lang, "ORBm · 12 types", "ORBm · 12개 유형"), 0.17, 0.27),
                                              (BMAP, L(lang, "BMAp · 8 types", "BMAp · 8개 유형"), 0.71, 0.24)]):
        ax = fig.add_axes([x0, 0.2, w, 0.7])
        y = list(range(len(rows)))[::-1]
        cols = [TEAL if "Glut" in r[0] else GOLD for r in rows]
        ax.barh(y, [r[2] for r in rows], color=cols, height=0.66)
        ax.set_yticks(y)
        ax.set_yticklabels([r[0] for r in rows], fontsize=14)
        ax.tick_params(axis="y", length=0)
        ax.set_xlim(0.5, 1.0)
        ax.set_xticks([0.5, 0.75, 1.0])
        ax.set_xticklabels(["0.5", "0.75", "1.0"], fontsize=14)
        ax.set_xlabel(L(lang, "recall", "recall"), fontsize=15)
        ax.set_title(title, fontsize=17, pad=8)
    fig.text(0.01, 0.015, L(lang, "Bar = how well the panel finds each type in the atlas.   green = excitatory, orange = inhibitory",
                           "막대 = atlas에서 panel이 각 유형을 찾는 정도.   초록 = 흥분성, 주황 = 억제성"), fontsize=14, color=MUT)
    return save(fig, "populations", lang)


def qc(lang):
    fig, axes = plt.subplots(1, 3, figsize=(W, H))
    fig.subplots_adjust(left=0.06, right=0.99, top=0.84, bottom=0.2, wspace=0.3)
    secs = ["R1", "R2", "R3"]
    data = [(L(lang, "Q20 decoded (%)", "Q20 decoding (%)"), [96.5, 95.9, 96.4], [87.8, 89.0, 86.1], (70, 100)),
            (L(lang, "Assigned to cells (%)", "세포에 할당 (%)"), [89.0, 89.4, 85.8], [83.8, 84.9, 84.2], (70, 100)),
            (L(lang, "Empty cells (%)", "빈 세포 (%)"), [0.04, 0.12, 0.15], [2.8, 2.5, 3.6], (0, 5))]
    for ax, (t, o, b, lim) in zip(axes, data):
        ax.bar([0, 1, 2], o, 0.7, color=TEAL)
        ax.bar([4, 5, 6], b, 0.7, color=GOLD)
        ax.set_xticks([0, 1, 2, 4, 5, 6])
        ax.set_xticklabels(secs + secs, fontsize=14)
        ax.text(1, -0.2, "ORBm", transform=ax.get_xaxis_transform(), ha="center", fontsize=15, color=TEAL, fontweight="bold")
        ax.text(5, -0.2, "BMAp", transform=ax.get_xaxis_transform(), ha="center", fontsize=15, color=GOLD, fontweight="bold")
        ax.set_ylim(*lim)
        ax.set_title(t, fontsize=17)
    return save(fig, "qc", lang)


def classes(lang):
    fig, axes = plt.subplots(1, 3, figsize=(W, H))
    fig.subplots_adjust(left=0.05, right=0.99, top=0.82, bottom=0.12, wspace=0.3)
    data = [(L(lang, "Agrees with onboard\nclusters (NMI)", "onboard cluster와\n일치 (NMI)"), 0.74, 0.67, 1.0, "{:.2f}"),
            (L(lang, "Allen label transfer\n(median score)", "Allen label transfer\n(점수 중앙값)"), 0.94, 0.60, 1.0, "{:.2f}"),
            (L(lang, "Unassigned cells\n(%)", "미할당 세포\n(%)"), 24.6, 25.3, 40, "{:.1f}%")]
    for ax, (t, o, b, top, fmt) in zip(axes, data):
        ax.bar([0, 1], [o, b], 0.6, color=[TEAL, GOLD])
        for i, v in enumerate((o, b)):
            ax.text(i, v + top * 0.02, fmt.format(v), ha="center", fontsize=18, fontweight="bold")
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["ORBm", "BMAp"], fontsize=16)
        ax.set_yticks([])
        ax.set_ylim(0, top * 1.15)
        ax.set_title(t, fontsize=17)
    return save(fig, "classes", lang)


def status(lang):
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 12.3)
    ax.set_ylim(0, 4.9)
    ax.axis("off")
    rows = [(L(lang, "Cell identity", "세포 identity"), L(lang, "ready", "준비됨"), GREEN,
             L(lang, "runs now on the pilot", "pilot에서 지금 실행 가능")),
            (L(lang, "tdTom specificity", "tdTom 특이성"), L(lang, "blocked", "불가"), ACT,
             L(lang, "needs the tdTomato probe and a control", "tdTomato probe와 대조군 필요")),
            (L(lang, "Active vs Passive", "Active vs Passive"), L(lang, "waiting", "대기"), GOLD,
             L(lang, "needs ≥ 3 Active and ≥ 3 Passive mice", "Active, Passive 각 3마리 이상 필요")),
            (L(lang, "New cell type", "새 세포 유형"), L(lang, "waiting", "대기"), GOLD,
             L(lang, "only if it replicates across mice", "쥐 간에 재현될 때만"))]
    for k, (q, st, c, need) in enumerate(rows):
        y = 4.0 - k * 1.1
        ax.text(0.3, y, q, fontsize=19, fontweight="bold", va="center", color=INK)
        ax.add_patch(FancyBboxPatch((4.0, y - 0.32), 1.9, 0.64, boxstyle="round,pad=0,rounding_size=0.3", fc=c, ec="none"))
        ax.text(4.95, y, st, fontsize=17, fontweight="bold", color="white", ha="center", va="center")
        ax.text(6.3, y, need, fontsize=18, va="center", color=INK)
    return save(fig, "status", lang)


def make(lang):
    setup(lang)
    return {f.__name__: f(lang) for f in (paradigm, trap_prediction, three_patterns, funnel, silence_prediction, summary,
                                          panel, populations, qc, classes, status)}


if __name__ == "__main__":
    for lg in ("en", "kr"):
        print(make(lg))
