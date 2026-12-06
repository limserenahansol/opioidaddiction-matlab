# PORT_SOURCE: python\autoresearch\drug_filter_model\make_model_talk_figs.py sha256=6338346a15bb3753f7bf6171b382d8b94ec32480e8540a9ca607a80b3e992dce (copied 2026-12-01; the original is unchanged)
# PORT NOTES (2026-12-01, Claude; new cohort 9669m / 9670f; every change in the code is marked 'PORT 2026-12-01'):
#   - paths: PYB\data_extract (inputs), PYB\figs_v3 (figures, model_numbers.json); importing drug_filter_stats rewrites PYB\data_extract\drug_filter_stats.json as in the original
#   - running example: was 0910_black day 5 -> the first Active mouse of the manifest in sorted order (9669_black), day 5
#   - n of mice typed in 3 labels (6 Active / 8 Passive) -> the counts of this cohort's fits
#   - step5: the 2 arrows with the previous cohort's lobe windows (Passive 1-11 s up, Active ~5-28 s down) -> one grey note marked 'previous cohort', no arrows (this cohort's curves differ)
#   - kept: every computation (held-out check bins, come-back hazard, 500 mouse resamples seed 0), every figure, all other text (labels keep the old wording: 'water' = natural reward, 'Post' = Equal Access)
"""Model-section figures for the October 2026 lab meeting (PI rules: every graph has a title, labelled axes with units,
a legend, n per group and the test; Active red / Passive blue; all text >= 14 pt at display size 12.3 x 4.9 in).
Every number comes from the real run_009 data (drug_filter.json for the lambda-10 filters and bands, drug_filter_stats
for the per-mouse leave-one-mouse-out AUCs and Wilcoxon tests); the held-out check and the example-session
predictions are computed here with the same features and fits.
Run: python make_model_talk_figs.py -> lab_meeting_2026OCT/figs_v3/model_<name>_<en|kr>.png + model_numbers.json
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("PAUSE_S", "30")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch

import drug_filter_stats as ds
import story_model as sm
import newcohort_paths as npth  # PORT 2026-12-01: new-cohort folders + manifest groups

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE / "lab_meeting_2026OCT"))
import figs_v3 as fv  # noqa: E402

OUT = npth.FIGS_V3  # PORT 2026-12-01: was HERE / "lab_meeting_2026OCT" / "figs_v3"
DF = json.loads((npth.DX / "drug_filter.json").read_text())  # PORT 2026-12-01: was HERE / "data_extract"
ST = json.loads((npth.DX / "drug_filter_stats.json").read_text())  # PORT 2026-12-01: was HERE / "data_extract"
TAU = np.array(DF["tau_s"])
ACT, PAS, INK, MUT = fv.ACT, fv.PAS, fv.INK, fv.MUT
WATC, MORC, REWC, PAUSEC = "#4A90C8", "#B3266B", "#C27C3A", "#E6E6E6"
GC = {"Active": ACT, "Passive": PAS}
YL = {"en": "push toward stopping (log-odds)\n< 0 = keeps licking", "kr": "멈추게 하는 힘 (log-odds)\n0 아래 = lick 계속"}
YS = {"en": "push toward stopping (log-odds)", "kr": "멈추게 하는 힘 (log-odds)"}
YLIM = (-2.0, 0.8)
W, H = 12.3, 4.9
# PORT 2026-12-01: was ("0910_black", 5) = the first Active mouse in sorted order; same rule for the new cohort
EX = (sorted(m for m, g in npth.GROUP_OF.items() if g == "Active")[0], 5)                       # running example: Active mouse, Pre day 5 (water)
NUM = {}


def L(lang, en, kr):
    return kr if lang == "kr" else en


def tag(ax, text, color=MUT, x=0.99, y=0.99, ha="right"):
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va="top", fontsize=14, color=color, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=color, lw=1.2))


def logx(ax, ticks=(1, 10, 100, 900)):
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks])
    ax.minorticks_off()


def save(fig, name, lang):
    p = OUT / f"model_{name}_{lang}.png"
    fig.savefig(p, dpi=200, facecolor="white")
    plt.close(fig)
    return p


def pstr(p):
    return f"p = {p:.3f}" if p >= 0.001 else "p < 0.001"


# ---------------------------------------------------------------- shared computations
KEYS, MOUSE, Y, SEL = ds.KEYS, sm.MOUSE, ds.Y, ds.SEL
ROWKEY = np.array([f"{k[0]}|{k[1]}" for k in sm.KEY])
RHO_PM = np.concatenate([sm.SESS[k]["rho_l"] for k in KEYS]) * 60
FEAT = np.column_stack([ds.FR, ds.FL])


def fit(sel):
    A = FEAT[sel]
    mu, sd = A.mean(0), A.std(0) + 1e-9
    return ds.fit_ridge((A - mu) / sd, Y[sel], ds.LAM), mu, sd


def pred(f, rows):
    w, mu, sd = f
    A = (FEAT[rows] - mu) / sd
    return 1 / (1 + np.exp(-np.clip(np.column_stack([np.ones(len(A)), A]) @ w, -30, 30)))


BINS = [0, 0.5, 1, 2, 3, 5, 100]
XB = [0.25, 0.75, 1.5, 2.5, 4, 6.5]
check = {}
for g in ("Active", "Passive"):
    selM, selF = SEL[(g, "mor")], SEL[(g, "free")]
    pf, pm = np.full(len(Y), np.nan), np.full(len(Y), np.nan)
    for m in np.unique(MOUSE[selM]):                                   # held out: fitted without this mouse
        te = selM & (MOUSE == m)
        pf[te] = pred(fit(selF & (MOUSE != m)), te)
        pm[te] = pred(fit(selM & (MOUSE != m)), te)
    rr = RHO_PM[selM]
    row = {"real": [], "water_rule": [], "morphine_formula": [], "n_pauses": [], "n_licks": []}
    for a, b in zip(BINS[:-1], BINS[1:]):
        k = (rr >= a) & (rr < b)
        row["real"].append(100 * Y[selM][k].mean())
        row["water_rule"].append(100 * pf[selM][k].mean())
        row["morphine_formula"].append(100 * pm[selM][k].mean())
        row["n_pauses"].append(int(Y[selM][k].sum()))
        row["n_licks"].append(int(k.sum()))
    row["mae_water_rule"] = float(np.mean(np.abs(np.array(row["real"]) - row["water_rule"])))
    row["mae_morphine_formula"] = float(np.mean(np.abs(np.array(row["real"]) - row["morphine_formula"])))
    check[g] = row
NUM["heldout_check"] = check

ex_rows = np.flatnonzero(ROWKEY == f"{EX[0]}|{EX[1]}")
FIT_AF = fit(SEL[("Active", "free")])
S_EX = sm.SESS[EX]
p_ex = pred(FIT_AF, ex_rows)
gap_ex = np.r_[np.diff(S_EX["L"]), S_EX["T"] - S_EX["L"][-1]]
NUM["example"] = {"session": list(map(str, EX)), "licks": int(len(S_EX["L"])), "rewards": int(len(S_EX["R"])),
                  "pauses": int((gap_ex >= sm.LONG).sum()), "pred_mean_pct": float(100 * p_ex.mean())}
CNT = ST["counts"]
TOT_L = sum(CNT[k]["licks"] for k in CNT)
TOT_P = sum(CNT[k]["pauses"] for k in CNT)
NUM["fits_total"] = {"licks": TOT_L, "pauses": TOT_P}


# ---------------------------------------------------------------- figures
def gap(lang):
    fig = plt.figure(figsize=(W, H))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], wspace=0.42, left=0.07, right=0.985, bottom=0.17, top=0.86)
    ax = fig.add_subplot(gs[0])
    t = np.arange(0, S_EX["T"], 1.0)
    rho = sm.rho_at(t, S_EX["R"]) * 60
    for a, gg in zip(S_EX["L"], gap_ex):
        if gg >= sm.LONG:
            ax.axvspan(a / 60, min(a + gg, S_EX["T"]) / 60, color=PAUSEC, lw=0)
    ax.plot(t / 60, rho, color=INK, lw=2.4)
    ax.vlines(np.array(S_EX["R"]) / 60, 4.45, 4.95, color=REWC, lw=1.6)
    ax.set_ylim(0, 5.0)
    ax.set_xlim(0, S_EX["T"] / 60)
    ax.set_xlabel(L(lang, "time in session (min)", "세션 시간 (분)"))
    ax.set_ylabel(L(lang, "reward rate (rewards / min)", "보상률 (보상 / 분)"))
    ax.set_title(L(lang, "What is reward rate? (one session)", "보상률이란? (세션 하나)"))
    h = [plt.Line2D([], [], color=REWC, lw=2), plt.Line2D([], [], color=INK, lw=2.4),
         plt.Rectangle((0, 0), 1, 1, color=PAUSEC)]
    ax.legend(h, [L(lang, "reward", "보상"), L(lang, "reward rate (last ~1 min)", "보상률 (최근 ~1분)"),
                  L(lang, "pause ≥ 30 s", "pause ≥ 30초")], frameon=True, framealpha=0.92, edgecolor="white", fontsize=14,
              loc="upper right", bbox_to_anchor=(1.0, 0.87))
    tag(ax, L(lang, "REAL DATA", "실제 데이터"), y=0.5)
    for i, g in enumerate(("Active", "Passive")):
        ax = fig.add_subplot(gs[i + 1])
        pf, pmr = ST["per_mouse"][f"{g}|free"]["reward rate"], ST["per_mouse"][f"{g}|mor"]["reward rate"]
        ms = sorted(set(pf) & set(pmr))
        for m in ms:
            ax.plot([0, 1], [pf[m], pmr[m]], color=GC[g], alpha=0.45, lw=1.6, marker="o", ms=7)
        ax.plot([0, 1], [ST["pooled"][f"{g}|free"]["reward rate"], ST["pooled"][f"{g}|mor"]["reward rate"]],
                color=GC[g], lw=4, marker="s", ms=11, label=L(lang, "all licks pooled", "전체 lick"))
        ax.axhline(0.5, color=MUT, ls="--", lw=1.4)
        ax.text(-0.3, 0.505, L(lang, "chance", "우연"), color=MUT, fontsize=14, va="bottom", ha="left")
        te = ST["tests"][f"{g} gap: reward rate, drug-free vs morphine"]
        ax.set_xticks([0, 1])
        ax.set_xticklabels([L(lang, "water\ndays", "물\n날"), L(lang, "morphine\ndays", "morphine\n날")])
        ax.set_xlim(-0.35, 1.35)
        ax.set_ylim(0.3, 0.92)
        ax.set_title(L(lang, f"{g} mice (n = {te['n_mice']})", f"{g} 쥐 (n = {te['n_mice']})"), color=GC[g])
        ax.text(0.5, 0.97, f"{te['n_a_greater']}/{te['n_mice']} " + L(lang, "mice lower; ", "마리 하락; ") + pstr(te["p_two_sided"]),
                transform=ax.transAxes, ha="center", va="top", fontsize=14, color=INK)
        if i == 0:
            ax.set_ylabel(L(lang, "how well reward rate predicts\na pause (AUC, new mice)",
                            "보상률의 pause 예측력\n(AUC, 처음 보는 쥐)"))
            ax.legend(frameon=False, fontsize=14, loc="lower left")
    fig.text(0.985, 0.015, L(lang, "AUC: leave-one-mouse-out; thin lines = one mouse; test: Wilcoxon signed-rank, two-sided",
                            "AUC: 한 마리씩 빼고 맞춘 뒤 그 쥐로 평가; 가는 선 = 쥐 한 마리; 검정: Wilcoxon signed-rank, 양측"),
             ha="right", fontsize=14, color=MUT)
    return save(fig, "gap", lang)


def step1(lang):
    fig = plt.figure(figsize=(W, H))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 2.1], hspace=0.62, left=0.075, right=0.985, bottom=0.15, top=0.9)
    ax = fig.add_subplot(gs[0])
    Ls, Rs = np.array(S_EX["L"]), np.array(S_EX["R"])
    for a, gg in zip(Ls, gap_ex):
        if gg >= sm.LONG:
            ax.axvspan(a / 60, min(a + gg, S_EX["T"]) / 60, color=PAUSEC, lw=0)
    ax.vlines(Ls / 60, 0, 0.45, color=MUT, lw=0.6)
    ax.vlines(Rs / 60, 0.6, 1.0, color=REWC, lw=1.6)
    z0, z1 = 3.0, 6.0
    ax.add_patch(plt.Rectangle((z0, -0.08), z1 - z0, 1.16, fill=False, ec=INK, lw=1.8))
    ax.set_xlim(0, S_EX["T"] / 60)
    ax.set_ylim(-0.1, 1.1)
    ax.set_yticks([0.22, 0.8])
    ax.set_yticklabels([L(lang, "licks", "lick"), L(lang, "rewards", "보상")])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(L(lang, "time in session (min)", "세션 시간 (분)"))
    ax.set_title(L(lang, f"One real session (Active mouse {EX[0]}, day {EX[1]}, water): grey = pause ≥ 30 s",
                   f"실제 세션 하나 (Active 쥐 {EX[0]}, {EX[1]}일, 물): 회색 = 30초 이상 pause"))
    ax = fig.add_subplot(gs[1])
    k = (Ls / 60 >= z0) & (Ls / 60 <= z1)
    yv = (gap_ex >= sm.LONG).astype(int)
    for a, gg in zip(Ls[k], gap_ex[k]):
        if gg >= sm.LONG:
            ax.axvspan(a / 60, min(a + gg, S_EX["T"]) / 60, color=PAUSEC, lw=0)
    ax.scatter(Ls[k][yv[k] == 0] / 60, np.zeros((yv[k] == 0).sum()), s=55, color=MUT, zorder=3,
               label=L(lang, "0 = keeps licking (next lick within 30 s)", "0 = lick 계속 (30초 안에 다음 lick)"))
    ax.scatter(Ls[k][yv[k] == 1] / 60, np.ones((yv[k] == 1).sum()), s=150, color=INK, marker="D", zorder=4,
               label=L(lang, "1 = a pause starts (no lick for ≥ 30 s)", "1 = pause 시작 (30초 이상 lick 없음)"))
    rk = (Rs / 60 >= z0) & (Rs / 60 <= z1)
    ax.vlines(Rs[rk] / 60, -0.42, -0.22, color=REWC, lw=2.2)
    ax.text(z0 + 0.02, -0.32, L(lang, "rewards", "보상"), color=REWC, fontsize=14, va="center")
    ax.set_xlim(z0, z1)
    ax.set_ylim(-0.5, 1.45)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["0", "1"])
    ax.set_ylabel(L(lang, "outcome\nof each lick", "lick마다\n결과"))
    ax.set_xlabel(L(lang, "time in session (min), zoom of the black box", "세션 시간 (분), 검은 상자 확대"))
    ax.set_title(L(lang, "At every lick we ask one yes / no question: does a pause start now?",
                   "lick마다 질문 하나 (예 / 아니오): 지금 pause가 시작되나?"))
    ax.legend(frameon=False, fontsize=14, loc="upper left", bbox_to_anchor=(0.0, 1.02), ncol=2)
    tag(ax, L(lang, "REAL DATA", "실제 데이터"), y=0.8)
    return save(fig, "step1", lang)


def step2(lang):
    kr_w = np.array(DF["kernels"]["Active|free"]["reward"])
    kl_w = np.array(DF["kernels"]["Active|free"]["lick"])
    hR = lambda lag: np.where(lag >= 0, np.interp(np.log1p(np.maximum(lag, 0)), np.log1p(TAU), kr_w), 0.0)
    hL = lambda lag: np.where(lag > 0, np.interp(np.log1p(np.maximum(lag, 0)), np.log1p(TAU), kl_w), 0.0)
    fig, axes = plt.subplots(1, 3, figsize=(W, H), gridspec_kw={"wspace": 0.42, "width_ratios": [1, 1.12, 1.12]})
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.17, top=0.83)
    LICKC, w0 = "#555555", 100
    ttw = np.linspace(0, 120, 800)

    def frame(ax, xlabel, title):
        ax.axhline(0, color="#BBBBBB", lw=1.2)
        ax.set_ylim(*YLIM)
        ax.set_xlim(-3, 122)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(YL[lang] if ax is axes[0] else YS[lang])
        ax.set_title(title)

    ax = axes[0]
    ax.plot(ttw, hR(ttw), color=REWC, lw=3.2)
    ax.vlines(0, 0.42, 0.7, color=REWC, lw=3)
    ax.text(3, 0.56, L(lang, "one reward", "보상 하나"), color=REWC, fontsize=14, va="center")
    ax.annotate(L(lang, "keeps licking", "lick 계속"), xy=(3, -0.75), xytext=(22, -0.95), fontsize=14, color=INK,
                arrowprops=dict(arrowstyle="->", color=INK))
    ax.annotate(L(lang, "a little more\nlikely to stop", "멈출 가능성\n조금 커짐"), xy=(40, 0.09), xytext=(50, -0.45),
                fontsize=14, color=INK, arrowprops=dict(arrowstyle="->", color=INK))
    frame(ax, L(lang, "time since the reward (s)", "보상 후 시간 (초)"),
          L(lang, "① One reward: a push\nthat changes with time", "① 보상 하나: 시간에 따라\n변하는 힘"))
    for ax, ev, h, col, thin, n1, nsum, xl, ti in (
            (axes[1], np.array(S_EX["R"]), hR, REWC, 1.4, L(lang, "one reward's push", "보상 하나의 힘"),
             L(lang, "sum = push from rewards", "합 = 보상의 힘"),
             L(lang, f"time (s), real rewards of {EX[0]}", f"시간 (초), {EX[0]}의 실제 보상"),
             L(lang, "② Several rewards:\nthe pushes add up", "② 보상 여러 개:\n힘이 더해진다")),
            (axes[2], np.array(S_EX["L"]), hL, LICKC, 0.8, L(lang, "one lick's push (tiny)", "lick 하나의 힘 (아주 작음)"),
             L(lang, "sum = push from licks", "합 = lick의 힘"),
             L(lang, f"time (s), real licks of {EX[0]}", f"시간 (초), {EX[0]}의 실제 lick"),
             L(lang, "③ Licks work the same way:\ntiny pushes add up in a burst", "③ lick도 같은 방식:\n작은 힘이 몰리면 커진다"))):
        evw = ev[(ev >= w0) & (ev <= w0 + 115)] - w0
        tot = np.zeros(len(ttw))
        for i, e in enumerate(evw):
            tr = h(ttw - e)
            ax.plot(ttw, tr, color=col, lw=thin, alpha=0.6, label=n1 if i == 0 else None)
            tot += tr
        ax.plot(ttw, tot, color=INK, lw=3.2, label=nsum)
        ax.vlines(evw, 0.42, 0.7, color=col, lw=2.2 if col == REWC else 0.9)
        frame(ax, xl, ti)
        ax.legend(frameon=False, fontsize=14, loc="lower center", bbox_to_anchor=(0.62, 0.0))
    na = CNT["Active|free"]["mice"]  # PORT 2026-12-01: n of mice was typed as 6 (previous cohort)
    fig.text(0.985, 0.015, L(lang, f"SCHEMATIC with shapes from the real fit (Active mice, water days, {na} mice)",
                            f"모식도: 모양은 실제 fit에서 (Active 쥐, 물 날, {na}마리)"), ha="right", fontsize=14, color=MUT,
             fontweight="bold")
    return save(fig, "step2", lang)


def step3(lang):
    fig, axes = plt.subplots(1, 3, figsize=(W, H), gridspec_kw={"wspace": 0.4, "width_ratios": [1, 0.85, 1.35]})
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.17, top=0.83)
    ax = axes[0]
    B = ds.basis(TAU)
    w = np.linalg.lstsq(B, np.array(DF["kernels"]["Active|free"]["reward"]), rcond=None)[0]
    cols = plt.cm.viridis(np.linspace(0.1, 0.9, B.shape[1]))
    for j in range(B.shape[1]):
        ax.plot(TAU, w[j] * B[:, j], color=cols[j], lw=1.6, alpha=0.9)
    ax.plot(TAU, B @ w, color=REWC, lw=3.6, label=L(lang, "sum = filter", "합 = filter"))
    ax.axhline(0, color="#BBBBBB", lw=1.2)
    logx(ax)
    ax.set_xlabel(L(lang, "time since a reward (s)", "보상 후 시간 (초)"))
    ax.set_ylabel(YS[lang])
    ax.set_title(L(lang, "① A filter = 8 smooth\nbumps × 8 weights", "① filter = 매끈한 bump 8개\n× weight 8개"))
    ax.legend(frameon=False, fontsize=14, loc="lower right")
    ax = axes[1]
    x = np.linspace(-6, 0, 300)
    ax.plot(x, 100 / (1 + np.exp(-x)), color=INK, lw=3.2)
    ax.set_xlabel(L(lang, "total push toward stopping (log-odds)", "멈추게 하는 전체 힘 (log-odds)"))
    ax.set_ylabel(L(lang, "chance a pause\nstarts now (%)", "지금 pause가\n시작될 확률 (%)"))
    ax.set_title(L(lang, "② Push → chance\n(logistic curve)", "② 힘 → 확률\n(logistic 곡선)"))
    ax.text(-5.8, 44, L(lang, "total = baseline\n+ reward pushes\n+ lick pushes", "전체 = 기본값\n+ 보상의 힘\n+ lick의 힘"),
            fontsize=14, color=INK, va="top")
    ax = axes[2]
    Ls = np.array(S_EX["L"])
    yv = gap_ex >= sm.LONG
    ax.plot(Ls / 60, 100 * p_ex, color=ACT, lw=2.2, marker="o", ms=3.5, label=L(lang, "predicted chance", "예측 확률"))
    ax.scatter(Ls[yv] / 60, 100 * p_ex[yv] + 3.5, marker="v", s=150, color=INK, zorder=4,
               label=L(lang, "real pause starts", "실제 pause 시작"))
    ax.set_xlim(0, S_EX["T"] / 60)
    ax.set_ylim(0, max(30, 100 * p_ex.max() + 8))
    ax.set_xlabel(L(lang, f"time in session (min), {EX[0]} day {EX[1]}", f"세션 시간 (분), {EX[0]} {EX[1]}일"))
    ax.set_ylabel(L(lang, "chance a pause\nstarts (%)", "pause 시작\n확률 (%)"))
    ax.set_title(L(lang, "③ Logistic regression picks the weights\nthat best match every real 0 / 1",
                   "③ logistic regression이 실제 0 / 1에\n가장 잘 맞는 weight를 고른다"))
    ax.legend(frameon=False, fontsize=14, loc="upper right")
    tag(ax, L(lang, "MODEL FIT, REAL DATA", "모델 fit, 실제 데이터"), x=0.01, ha="left")
    fig.text(0.985, 0.015, L(lang, f"Fit: ridge logistic regression (λ = 10), 8 reward + 8 lick weights + 1 baseline, on all {CNT['Active|free']['licks']:,} licks of the {CNT['Active|free']['mice']} Active mice on water days",  # PORT 2026-12-01: n was typed as 6
                            f"Fit: ridge logistic regression (λ = 10), 보상 8 + lick 8 weight + 기본값 1, Active {CNT['Active|free']['mice']}마리 물 날 lick {CNT['Active|free']['licks']:,}개 전부"),
             ha="right", fontsize=14, color=MUT)
    return save(fig, "step3", lang)


def step4(lang):
    fig, axes = plt.subplots(1, 2, figsize=(W, H), sharey=True, gridspec_kw={"wspace": 0.12})
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.17, top=0.86)
    for ax, g in zip(axes, ("Active", "Passive")):
        ax.axhline(0, color="#BBBBBB", lw=1.2)
        for dn, col, lab in (("free", WATC, L(lang, "water days", "물 날")), ("mor", MORC, L(lang, "morphine days", "morphine 날"))):
            key = f"{g}|{dn}"
            b = DF["bands"][key]
            ax.fill_between(TAU, b["reward_lo"], b["reward_hi"], color=col, alpha=0.2, lw=0)
            c = CNT[key]
            ax.plot(TAU, DF["kernels"][key]["reward"], color=col, lw=3.2,
                    label=f"{lab}: {c['licks']:,} " + L(lang, "licks", "lick") + f", {c['pauses']} pauses")
        logx(ax)
        ax.set_ylim(-1.15, 0.6)
        n = CNT[f"{g}|free"]["mice"]
        ax.set_title(L(lang, f"{g} mice (n = {n})", f"{g} 쥐 (n = {n})"), color=GC[g])
        ax.set_xlabel(L(lang, "time since a reward (s)", "보상 후 시간 (초)"))
        ax.legend(frameon=False, fontsize=14, loc="lower right")
    axes[0].set_ylabel(L(lang, "reward's push toward stopping\n(log-odds); < 0 = keeps licking",
                            "보상이 멈추게 하는 힘\n(log-odds); 0 아래 = lick 계속"))
    tag(axes[0], L(lang, "REAL DATA", "실제 데이터"), x=0.01, ha="left")
    fig.text(0.985, 0.015, L(lang, "4 separate fits; shaded band = middle 68% when mice are resampled (150 times)",
                            "따로 맞춘 4개 fit; 띠 = 쥐를 다시 뽑았을 때 가운데 68% (150번)"), ha="right", fontsize=14, color=MUT)
    return save(fig, "step4", lang)


def step5(lang):
    fig = plt.figure(figsize=(W, H))
    gs = fig.add_gridspec(1, 4, width_ratios=[0.62, 0.62, 0.62, 2.0], wspace=0.5, left=0.04, right=0.985,
                          bottom=0.17, top=0.83)
    tw, tm = np.array(DF["kernels"]["Active|free"]["reward"]), np.array(DF["kernels"]["Active|mor"]["reward"])
    for j, (y, col, ti) in enumerate(((tm, MORC, L(lang, "morphine days", "morphine 날")),
                                      (tw, WATC, L(lang, "water days", "물 날")),
                                      (tm - tw, ACT, L(lang, "drug filter", "drug filter")))):
        ax = fig.add_subplot(gs[j])
        ax.axhline(0, color="#BBBBBB", lw=1)
        ax.plot(TAU, y, color=col, lw=3)
        logx(ax, (1, 30, 900))
        ax.set_ylim(-1.0, 0.5)
        ax.set_yticks([])
        ax.set_title(ti, color=col, fontsize=15)
        ax.set_xlabel(L(lang, "s", "초"))
        if j < 2:
            ax.text(1.32, 0.5, "−" if j == 0 else "=", transform=ax.transAxes, fontsize=30, ha="center", va="center",
                    color=INK)
    fig.text(0.04, 0.9, L(lang, "Example (Active mice):", "예시 (Active 쥐):"), fontsize=15, fontweight="bold", color=INK)
    ax = fig.add_subplot(gs[3])
    ax.axhline(0, color="#BBBBBB", lw=1.2)
    for g in ("Active", "Passive"):
        d = DF["drug_filter"][g]
        ax.fill_between(TAU, d["lo"], d["hi"], color=GC[g], alpha=0.2, lw=0)
        ax.plot(TAU, d["mid"], color=GC[g], lw=3.4, label=L(lang, f"{g} (n = {CNT[g + '|mor']['mice']} mice)",
                                                             f"{g} (n = {CNT[g + '|mor']['mice']}마리)"))
    logx(ax)
    ax.set_ylim(-0.75, 1.25)
    # PORT 2026-12-01: these 2 arrows described the PREVIOUS cohort's curves (Passive up 1-11 s, peak at 2.6 s; Active
    # down ~5-28 s, minimum at 9.2 s; 68 % band) and do not fit this cohort's curves. Kept as one grey note, no arrows.
    ax.text(0.99, 0.02, L(lang, "previous cohort (n = 6 / 8):\nPassive up 1–11 s, Active down ~5–28 s",
                          "이전 cohort (n = 6 / 8):\nPassive 1–11초 위, Active ~5–28초 아래"),
            transform=ax.transAxes, ha="right", va="bottom", fontsize=14, color=MUT)
    ax.set_xlabel(L(lang, "time since a reward (s)", "보상 후 시간 (초)"))
    ax.set_ylabel(L(lang, "extra push toward stopping\n(morphine − water, log-odds)", "멈추게 하는 추가 힘\n(morphine − 물, log-odds)"))
    ax.set_title(L(lang, "The drug filter of each group", "그룹별 drug filter"))
    ax.legend(frameon=False, fontsize=14, loc="upper right", bbox_to_anchor=(1.0, 0.74))
    tag(ax, L(lang, "REAL DATA", "실제 데이터"), x=0.01, ha="left")
    fig.text(0.985, 0.015, L(lang, "Band = middle 68% when mice are resampled (descriptive, not a test). Both curves are above 0 in the first 2 s.",
                            "띠 = 쥐를 다시 뽑았을 때 가운데 68% (기술 통계, 검정 아님). 처음 2초는 두 곡선 모두 0 위."),
             ha="right", fontsize=14, color=MUT)
    return save(fig, "step5", lang)


def step6(lang):
    fig = plt.figure(figsize=(W, H))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1, 1], wspace=0.36, left=0.075, right=0.985, bottom=0.17, top=0.83)
    ax = fig.add_subplot(gs[0])
    for i, g in enumerate(("Active", "Passive")):
        a, b = ST["per_mouse"][f"{g}|mor"]["reward rate"], ST["per_mouse"][f"{g}|mor"]["reward + lick filters"]
        ms = sorted(set(a) & set(b))
        x0 = 3 * i
        for m in ms:
            ax.plot([x0, x0 + 1], [a[m], b[m]], color=GC[g], alpha=0.5, lw=1.6, marker="o", ms=7)
        te = ST["tests"][f"{g} gain: morphine days, filters vs reward rate"]
        ax.text(x0 + 0.5, 0.875, f"{te['n_a_greater']}/{te['n_mice']}\n{pstr(te['p_two_sided'])}", ha="center",
                fontsize=14, color=GC[g], va="top")
    ax.axhline(0.5, color=MUT, ls="--", lw=1.4)
    ax.set_xticks([0, 1, 3, 4])
    ax.set_xticklabels([L(lang, "reward\nrate", "보상률"), L(lang, "filters", "filter"),
                        L(lang, "reward\nrate", "보상률"), L(lang, "filters", "filter")])
    ax.set_xlim(-0.5, 4.5)
    ax.set_ylim(0.3, 0.9)
    ax.set_ylabel(L(lang, "pause prediction, morphine\ndays (AUC, new mice)", "morphine 날 pause 예측\n(AUC, 처음 보는 쥐)"))
    _t = f"Active (n = {CNT['Active|mor']['mice']}) · Passive (n = {CNT['Passive|mor']['mice']})"  # PORT 2026-12-01: was typed n = 6 / 8
    ax.set_title(L(lang, _t, _t))
    for i, g in enumerate(("Active", "Passive")):
        ax = fig.add_subplot(gs[i + 1])
        c = check[g]
        ax.plot(XB, c["real"], "o", color=INK, ms=10, label=L(lang, "real mice", "실제 쥐"), zorder=4)
        ax.plot(XB, c["water_rule"], "--", color=WATC, lw=2.8, label=L(lang, "water-day formula", "물 날 공식"))
        ax.plot(XB, c["morphine_formula"], "-", color=MORC, lw=3.2, label=L(lang, "morphine-day formula", "morphine 날 공식"))
        ax.set_xlabel(L(lang, "reward rate (rewards / min)", "보상률 (보상 / 분)"))
        if i == 0:
            ax.set_ylabel(L(lang, "chance a pause starts\nafter a lick (%)", "lick 후 pause\n시작 확률 (%)"))
        ax.set_ylim(0, 7.5)
        ax.set_title(L(lang, f"{g} · morphine days", f"{g} · morphine 날"), color=GC[g])
        if i == 0:
            ax.legend(frameon=False, fontsize=14, loc="upper right")
        ax.text(0.97, 0.62 if i == 0 else 0.95, L(lang, "error: ", "오차: ") + f"{c['mae_water_rule']:.1f} → {c['mae_morphine_formula']:.1f}"
                + L(lang, " % pts", " %p"), transform=ax.transAxes, ha="right", va="top", fontsize=14, color=INK)
    fig.text(0.985, 0.015, L(lang, "Each mouse predicted by formulas fitted without it. Left: Wilcoxon signed-rank, two-sided. 'filters' = reward + lick filters.",
                            "각 쥐는 그 쥐를 빼고 맞춘 공식으로 예측. 왼쪽: Wilcoxon signed-rank, 양측. 'filter' = 보상 + lick filter."),
             ha="right", fontsize=14, color=MUT)
    return save(fig, "step6", lang)


E3 = np.r_[30, 60, 120, 240, 600]
rng = np.random.default_rng(0)
CB = {}
for g in ("Active", "Passive"):
    for mflag, dn in ((0, "free"), (1, "mor")):
        pz = []
        for S in sm.SESS.values():
            if not S["behavior"] or S["group"] != g or S["M"] != mflag or (mflag == 1 and S["day"] not in (11, 12, 13, 17, 18)):
                continue
            gp = np.r_[np.diff(S["L"]), S["T"] - S["L"][-1]]
            for i in np.flatnonzero(gp >= sm.LONG):
                pz.append((S["mouse"], gp[i], int(i == len(S["L"]) - 1)))
        mice = np.array([p[0] for p in pz])
        dd, cc = np.array([p[1] for p in pz]), np.array([p[2] for p in pz])

        def hz(idx):
            d_, c_ = dd[idx], cc[idx]
            return [np.sum((d_ >= lo) & (d_ < hi) & (c_ == 0)) / max(np.sum(np.clip(np.minimum(d_, hi) - lo, 0, None)), 1) * 60
                    for lo, hi in zip(E3[:-1], E3[1:])]

        um = np.unique(mice)
        boots = np.array([hz(np.concatenate([np.flatnonzero(mice == m) for m in rng.choice(um, len(um))])) for _ in range(500)])
        CB[f"{g}|{dn}"] = {"rate": hz(np.arange(len(dd))), "lo": np.percentile(boots, 16, 0).tolist(),
                           "hi": np.percentile(boots, 84, 0).tolist(),
                           "n_comebacks": [int(np.sum((dd >= lo) & (dd < hi) & (cc == 0))) for lo, hi in zip(E3[:-1], E3[1:])],
                           "n_pauses": int(len(dd)), "n_mice": int(len(um))}
NUM["come_back"] = CB


def craving(lang):
    fig, axes = plt.subplots(1, 2, figsize=(W, H), sharey=True, gridspec_kw={"wspace": 0.12})
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.2, top=0.86)
    xc = np.sqrt(E3[:-1] * E3[1:])
    for ax, g in zip(axes, ("Active", "Passive")):
        for dn, col, lab in (("free", WATC, L(lang, "water days", "물 날")), ("mor", MORC, L(lang, "morphine days", "morphine 날"))):
            c = CB[f"{g}|{dn}"]
            ax.fill_between(xc, c["lo"], c["hi"], color=col, alpha=0.18, lw=0)
            ax.plot(xc, c["rate"], "o-", color=col, lw=2.8, ms=8, label=f"{lab} ({c['n_pauses']} pauses)")
            other = CB[f"{g}|{'free' if dn == 'mor' else 'mor'}"]["rate"]
            for x, y, n, yo in zip(xc, c["rate"], c["n_comebacks"], other):
                ax.text(x, y + (0.12 if y >= yo else -0.22), f"n={n}", ha="center", fontsize=14, color=col)
        ax.set_xscale("log")
        ax.set_xticks(xc)
        ax.set_xticklabels(["30–60", "60–120", "120–240", "240–600"])
        ax.minorticks_off()
        ax.set_xlabel(L(lang, "time already paused (s)", "이미 쉰 시간 (초)"))
        n = CB[f"{g}|free"]["n_mice"]
        ax.set_title(L(lang, f"{g} mice (n = {n})", f"{g} 쥐 (n = {n})"), color=GC[g])
        ax.legend(frameon=False, fontsize=14, loc="upper left")
    axes[0].set_ylim(0, 3.0)
    axes[0].set_ylabel(L(lang, "chance of coming back\n(per min)", "다시 돌아올 확률\n(분당)"))
    tag(axes[1], L(lang, "REAL DATA", "실제 데이터"))
    fig.text(0.985, 0.015, L(lang, "n = come-backs in each bin; band = middle 68% when mice are resampled (500 times). No significance test.",
                            "n = 구간별 돌아온 횟수; 띠 = 쥐를 다시 뽑았을 때 가운데 68% (500번). 유의성 검정 없음."),
             ha="right", fontsize=14, color=MUT)
    return save(fig, "craving", lang)


if __name__ == "__main__":
    for lg in ("en", "kr"):
        fv.setup(lg)
        plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "xtick.labelsize": 14, "ytick.labelsize": 14,
                             "axes.labelsize": 15, "legend.fontsize": 14})
        print([p.name for p in (gap(lg), step1(lg), step2(lg), step3(lg), step4(lg), step5(lg), step6(lg), craving(lg))])
    (OUT / "model_numbers.json").write_text(json.dumps(NUM, indent=1))
    print(json.dumps({"check": {g: {k: v for k, v in c.items() if k.startswith("mae")} for g, c in check.items()},
                      "example": NUM["example"], "fits_total": NUM["fits_total"],
                      "come_back": {k: (np.round(v["rate"], 2).tolist(), v["n_comebacks"]) for k, v in CB.items()}}, indent=1))
