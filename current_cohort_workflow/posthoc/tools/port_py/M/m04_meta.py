# PORT 2026-12-02 (agent M): NEW script (not a copy).
r"""m04_meta.py - NC2-01 / NC10-08: per-cohort effect sizes (Active - Passive) and a random-effects meta-analysis of
the two cohorts with heterogeneity (Cochran Q, I^2, tau^2), for every phase x measure. Exploratory.

Effect per cohort = Hedges g of the mouse x phase means (Active - Passive; 95 % CI from the large-sample variance),
AUC = P(Active mouse > Passive mouse) with the exact Mann-Whitney p; for measures in the same unit in both cohorts also the
raw mean difference (MD). Meta: DerSimonian-Laird random effects (z CI) + Hartung-Knapp-Sidik-Jonkman CI (t, 1 df: with
k = 2 cohorts it is very wide) and the fixed-effect estimate. With k = 2, tau^2 and I^2 are very uncertain (no CI given).
Also: the A - P difference of the change from Pre (removes baseline differences), and Straub (definitions differ:
previous hand score d10 / d16, new automatic v9.1 d9 / d16 / d18 -> only g, labelled).
Input: COMBINED\NEW2\NEW2_mouse_phase_means.csv (+ COMBINED\P07\combined_mouse_day.csv for Straub).
Output: COMBINED\NC2-01_NC10-08\ (meta_group_difference.csv, meta_change_from_pre.csv, meta_straub.csv,
NC2-01_forest.png, README.md)
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import m_common as C  # noqa: E402

T0 = time.time()
OUTD = C.OUT / "NC2-01_NC10-08"
OUTD.mkdir(parents=True, exist_ok=True)
MP = pd.read_csv(C.OUT / "NEW2" / "NEW2_mouse_phase_means.csv")
MP["value"] = MP.value.round(9)
JOBS = pd.read_csv(C.OUT / "NEW2" / "data" / "lmm_jobs.csv")
LAB = dict(zip(JOBS.job_id, JOBS.label))
USE = ["NEW2|PR_RL_780|780s", "NEW2|PR_RL|whole", "NEW2|lpm_780|780s", "NEW2|bout_starts_780|780s",
       "NEW2|pupil_pct_pre|780s", "NEW2|pupil_px_780|780s_px", "NEW2|TI_s|assay", "NEW2|TST_pct|assay", "NEW2|HOT_pct|assay"]
SAME_UNIT = {j: (not j.startswith("NEW2|pupil_px")) for j in USE}


def carrier(gp, gn, pp, pn, m):
    """which cohort carries the effect (per-cohort exact p < 0.05 and direction) + what the random-effects pool says."""
    if not np.isfinite(m.get("RE", np.nan)):
        return ""
    same = np.sign(gp) == np.sign(gn)
    sp, sn = pp < 0.05, pn < 0.05
    if sp and sn and same:
        t = "both cohorts (each alone p < 0.05)"
    elif sp or sn:
        who = "previous" if sp else "new"
        t = f"{who} only (other cohort {'same direction' if same else 'OPPOSITE direction'}, n.s.)"
    else:
        t = "neither cohort alone" + ("" if same else " (directions differ)")
    re_sig = m["RE_p"] < 0.05
    het = np.isfinite(m.get("Q_p", np.nan)) and m["Q_p"] < 0.05
    t += f"; RE p {C.fp(m['RE_p'])}"
    if het:
        t += f"; sizes differ (Q p {C.fp(m['Q_p'])}, I2 {m['I2']:.0f} %)"
    if (sp and sn and same) and not re_sig:
        t += " -> RE CI wide because of the size difference, not the direction"
    return t


def effect_rows(src, phase_col="phase", value_col="value", tag=""):
    rows = []
    for jid in USE:
        zj = src[src.job_id == jid]
        for ph in C.PHASES:
            z = zj[zj[phase_col] == ph]
            if z.empty:
                continue
            if jid.startswith("NEW2|pupil_pct_pre") and ph == "Pre" and not tag:
                continue                               # 0 by construction
            rec = dict(job_id=jid, measure=LAB[jid], phase=ph, effect=tag or "Active - Passive (phase mean)")
            ys, vs, ms, mvs = [], [], [], []
            for coh in C.COHORTS:
                a = z[(z.cohort == coh) & (z.group == "Active")][value_col].to_numpy(float)
                b = z[(z.cohort == coh) & (z.group == "Passive")][value_col].to_numpy(float)
                h = C.hedges_g(a, b)
                u = C.mwu_exact(a, b)
                rec.update({f"{coh}_n_A": h["n_a"], f"{coh}_n_P": h["n_b"], f"{coh}_g": h["g"], f"{coh}_g_lo": h["lo"],
                            f"{coh}_g_hi": h["hi"], f"{coh}_g_var": h["var"], f"{coh}_MD": h["md"], f"{coh}_MD_var": h["md_var"],
                            f"{coh}_AUC": u["AUC"], f"{coh}_p_MWU": u["p"]})
                ys.append(h["g"]); vs.append(h["var"]); ms.append(h["md"]); mvs.append(h["md_var"])
            m = C.meta_re(ys, vs)
            rec.update({f"meta_g_{k}": v for k, v in m.items()})
            if SAME_UNIT[jid]:
                mm = C.meta_re(ms, mvs)
                rec.update({f"meta_MD_{k}": v for k, v in mm.items() if k in ("FE", "RE", "RE_lo", "RE_hi", "RE_p", "Q", "Q_p",
                                                                               "I2", "tau2", "HKSJ_lo", "HKSJ_hi", "HKSJ_p")})
            rec["carried_by"] = carrier(rec["prev_g"], rec["new_g"], rec["prev_p_MWU"], rec["new_p_MWU"], m)
            rows.append(rec)
    return pd.DataFrame(rows)


GD = effect_rows(MP)
# change from Pre: value(phase) - value(Pre) per mouse
W = MP.pivot_table(index=["job_id", "cohort", "mouse_key", "group"], columns="phase", values="value").reset_index()
chg = []
for ph in C.PHASES[1:]:
    if ph not in W:
        continue
    z = W[["job_id", "cohort", "mouse_key", "group"]].copy()
    z["phase"] = ph
    z["value"] = W[ph] - W["Pre"]
    chg.append(z.dropna(subset=["value"]))
CH = effect_rows(pd.concat(chg, ignore_index=True), tag="Active - Passive of the change from Pre")
CH = CH[~CH.job_id.str.startswith("NEW2|pupil_pct_pre")]          # % of Pre is already a change from Pre
GD.to_csv(OUTD / "meta_group_difference.csv", index=False)
CH.to_csv(OUTD / "meta_change_from_pre.csv", index=False)

# ------------------------------------------------------------------------------------------------ Straub: ONE rule (user 2026-12-03)
# every Straub value = Straub time / ALL time of the 5 min (P07 STRAUB_pct; previous hand score d10 / d16, new automatic v9.1
# d9 / d16 / d18, 9669m black d9 = hand score outside the vertical frames). Scorers and angle criteria still differ.
T = pd.read_csv(C.OUT / "P07" / "combined_mouse_day.csv")
SO = pd.read_csv(C.OUT / "P07" / "straub_one_rule_new_cohort.csv")
st = T[T.STRAUB_pct.notna()][["cohort", "mouse_key", "group", "day", "phase", "STRAUB_pct"]].copy()
ALT = {"one rule (primary)": None,
       "9669m black d9 = hand % of all frames": float(SO[(SO.mouse_key == "9669_black") & (SO.day == 9)].hand_pct_all_frames.iloc[0]),
       "9669m black d9 = automatic v9.1 all time": float(SO[(SO.mouse_key == "9669_black") & (SO.day == 9)].pct_all_time.iloc[0])}
srows = []
for alt, val in ALT.items():
    z0 = st.copy()
    if val is not None:
        z0.loc[(z0.mouse_key == "9669_black") & (z0.day == 9), "STRAUB_pct"] = val
    for ph, days in (("During", {"prev": 10, "new": 9}), ("Withdrawal", {"prev": 16, "new": 16}), ("Re-exposure", {"prev": None, "new": 18})):
        if val is not None and ph != "During":
            continue
        rec = dict(measure="Straub % (ONE rule: Straub time / ALL time)", variant=alt, phase=ph)
        ys, vs, strata = [], [], []
        for coh in C.COHORTS:
            d = days[coh]
            z = z0[(z0.cohort == coh) & (z0.day == d)] if d else z0.iloc[0:0]
            a_ = z[z.group == "Active"].STRAUB_pct.to_numpy(float)
            b_ = z[z.group == "Passive"].STRAUB_pct.to_numpy(float)
            h = C.hedges_g(a_, b_)
            u = C.mwu_exact(a_, b_)
            rec.update({f"{coh}_day": d if d else np.nan, f"{coh}_n_A": h["n_a"], f"{coh}_n_P": h["n_b"],
                        f"{coh}_median_A": np.median(a_) if len(a_) else np.nan, f"{coh}_median_P": np.median(b_) if len(b_) else np.nan,
                        f"{coh}_g": h["g"], f"{coh}_g_lo": h["lo"], f"{coh}_g_hi": h["hi"], f"{coh}_MD": h["md"],
                        f"{coh}_AUC": u["AUC"], f"{coh}_p_MWU": u["p"]})
            ys.append(h["g"]); vs.append(h["var"])
            if len(a_) and len(b_):
                strata.append((a_, b_))
        m = C.meta_re(ys, vs)
        rec.update({f"meta_g_{k}": v for k, v in m.items()})
        ve = C.van_elteren(strata) if len(strata) == 2 else dict(p=np.nan, AUC_strat=np.nan)
        rec.update(pooled_AUC_strat=ve["AUC_strat"], pooled_p_strat_exact=ve["p"])
        srows.append(rec)
ST = pd.DataFrame(srows)
# within group: Withdrawal (d16) - During (prev d10 / new d9), per cohort and pooled
w = st[st.day.isin([9, 10, 16])].pivot_table(index=["cohort", "mouse_key", "group"], columns="phase", values="STRAUB_pct").reset_index()
w["chg"] = w["Withdrawal"] - w["During"]
crow = []
for g in ("Active", "Passive"):
    rec = dict(group=g, contrast="Withdrawal (d16) - During (prev d10 / new d9)")
    for coh in C.COHORTS + ["pooled"]:
        v = (w[w.group == g] if coh == "pooled" else w[(w.group == g) & (w.cohort == coh)]).chg.dropna().to_numpy(float)
        sr = C.signrank_exact(v)
        rec.update({f"{coh}_n": len(v), f"{coh}_median_chg": np.median(v) if len(v) else np.nan, f"{coh}_n_down": int((v < 0).sum()),
                    f"{coh}_p_signrank": sr["p"]})
    crow.append(rec)
STC = pd.DataFrame(crow)
ST.to_csv(OUTD / "meta_straub.csv", index=False)
STC.to_csv(OUTD / "straub_within_group_change.csv", index=False)

# ------------------------------------------------------------------------------------------------ figure
MAIN = ["NEW2|PR_RL_780|780s", "NEW2|lpm_780|780s", "NEW2|bout_starts_780|780s", "NEW2|pupil_pct_pre|780s",
        "NEW2|TI_s|assay", "NEW2|TST_pct|assay", "NEW2|HOT_pct|assay", "NEW2|PR_RL|whole"]
fig, axes = plt.subplots(2, 4, figsize=(22, 9.5), dpi=130)
for ax, jid in zip(axes.ravel(), MAIN):
    z = GD[GD.job_id == jid].reset_index(drop=True)
    y = np.arange(len(z))[::-1] * 3.0
    for coh, off, colr in (("prev", 0.8, "#555555"), ("new", 0.0, "#B9770E")):
        ax.errorbar(z[f"{coh}_g"], y + off, xerr=[z[f"{coh}_g"] - z[f"{coh}_g_lo"], z[f"{coh}_g_hi"] - z[f"{coh}_g"]],
                    fmt=C.CMARK[coh], color=colr, ms=5, capsize=2, lw=1.1, label=f"{coh} cohort g (95 % CI)")
    ax.errorbar(z.meta_g_RE, y - 0.8, xerr=[z.meta_g_RE - z.meta_g_RE_lo, z.meta_g_RE_hi - z.meta_g_RE], fmt="D", color="k",
                ms=6, capsize=2, lw=1.6, label="random effects (DL, z CI)")
    ax.axvline(0, color="#BBBBBB", lw=1)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{p}\nI2 {i:.0f} %, Q p {C.fp(q)}" for p, i, q in zip(z.phase, z.meta_g_I2, z.meta_g_Q_p)], fontsize=7.5)
    ax.set_title(LAB[jid], fontsize=9.5)
    ax.set_xlabel("Hedges g, Active - Passive", fontsize=8)
axes[0, 0].legend(fontsize=7, frameon=False, loc="lower right")
fig.suptitle("NC2-01 / NC10-08: per-cohort effect (Hedges g of mouse phase means) and random-effects meta-analysis of the 2 cohorts "
             "(k = 2: tau2 / I2 very uncertain; HKSJ CIs in the csv)", fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(OUTD / "NC2-01_forest.png", facecolor="white")
plt.close(fig)

# ------------------------------------------------------------------------------------------------ README
L = ["agent M, 2026-12-02. **탐색 분석.** 코드 `tools\\posthoc\\port_py\\M\\m04_meta.py`. 입력 `COMBINED\\NEW2\\NEW2_mouse_phase_means.csv` "
     "(쥐 x phase 평균; 창과 규칙은 `COMBINED\\DECISIONS_20261202.md`).",
     "",
     "## 방법",
     "- 코호트별 효과 = Hedges g (Active − Passive, 쥐 phase 평균) + 95 % CI (대표본 분산식), AUC + 정확 MWU p; 같은 단위 측정은 평균 차 (MD) 도.",
     "- 메타분석 = DerSimonian-Laird random effects (z CI) + HKSJ CI (t, 자유도 1 → 매우 넓음) + fixed effect; Cochran Q (df 1), I², tau².",
     "- **k = 2 코호트**: tau² 와 I² 의 불확실성이 매우 큼 (CI 를 주지 않음). Q 의 검정력도 낮음 → 'I² = 0' 은 '같다' 가 아님.",
     "- 새 코호트 4 v 4 에서 완전 분리 + 작은 SD 이면 g 가 매우 큼 (분산도 큼). 같은 방향이면서 크기만 다를 때 I² 가 큼.",
     "",
     "## Active − Passive (phase 평균), Hedges g", "",
     "| 측정 | phase | 이전 g [95 % CI] (p) | 새 g [95 % CI] (p) | RE g [95 % CI], p | HKSJ CI | Q p | I² | tau² | MD RE (단위) | 기대는 곳 |",
     "|---|---|---|---|---|---|---|---|---|---|---|"]
for r in GD.itertuples():
    md = f"{C.fnum(getattr(r, 'meta_MD_RE', np.nan))} [{C.fnum(getattr(r, 'meta_MD_RE_lo', np.nan))}, {C.fnum(getattr(r, 'meta_MD_RE_hi', np.nan))}]" \
        if SAME_UNIT[r.job_id] else "-"
    L.append(f"| {r.measure} | {r.phase} | {C.fnum(r.prev_g)} [{C.fnum(r.prev_g_lo)}, {C.fnum(r.prev_g_hi)}] ({C.fp(r.prev_p_MWU)}) | "
             f"{C.fnum(r.new_g)} [{C.fnum(r.new_g_lo)}, {C.fnum(r.new_g_hi)}] ({C.fp(r.new_p_MWU)}) | "
             f"{C.fnum(r.meta_g_RE)} [{C.fnum(r.meta_g_RE_lo)}, {C.fnum(r.meta_g_RE_hi)}], {C.fp(r.meta_g_RE_p)} | "
             f"[{C.fnum(r.meta_g_HKSJ_lo)}, {C.fnum(r.meta_g_HKSJ_hi)}] | {C.fp(r.meta_g_Q_p)} | {C.fnum(r.meta_g_I2, 0)} % | "
             f"{C.fnum(r.meta_g_tau2)} | {md} | {r.carried_by} |")
L += ["", "## Straub — 사용자 ONE rule (2026-12-03): Straub 시간 / 5분 전체 (꼬리 바닥, rearing / grooming, 안 보임 = no Straub)", "",
      "- 값: 이전 = 손 채점의 'a' (Straub) frame / 전체 frame (= 100 − STRAUB_Pct_Non_moving; 이전 채점은 key 2개만 씀, 나머지 4개 key 는 27 파일 모두 0) → "
      "이미 이 규칙. 새 = 자동 v9.1 의 Straub frame / 전체 frame (9 / 16 / 18일; 16 · 18일 = routine 의 auto_straub_pct_all_time, 9일은 같은 방법으로 "
      "다시 셈); 9669m black 9일 = 사용자가 고른 손 채점에서 v9.1 의 vertical frame 을 뺀 'a' frame / 전체 = 77.8 % (민감도: 손 % 전체 frame 95.6, "
      "자동 21.6). 전에 쓴 9 / 18일 값 (세는 frame 의 %) 은 `P07` 의 STRAUB_pct_routine_dayrule 열과 `meta_straub_before_20261203_onerule.csv`.",
      "- 그래도 다른 점: 채점자 (이전 손, 새 자동) 와 각도 기준 (이전 > 30°, 새 > 25° body line).", "",
      "| 변형 | phase | 이전 (일) 중앙값 A / P, g (p) | 새 (일) 중앙값 A / P, g (p) | 합친 층화 AUC, 정확 p | RE g [95 % CI] | I² |",
      "|---|---|---|---|---|---|---|"]
for r in ST.itertuples():
    pdl = f"d{int(r.prev_day)}" if np.isfinite(r.prev_day) else "없음"
    re_txt = (f"{C.fnum(r.meta_g_RE)} [{C.fnum(r.meta_g_RE_lo)}, {C.fnum(r.meta_g_RE_hi)}]" if r.meta_g_k >= 2
              else "k = 1 (새 코호트만)")
    L.append(f"| {r.variant} | {r.phase} | {pdl}: {C.fnum(r.prev_median_A, 1)} / {C.fnum(r.prev_median_P, 1)}, {C.fnum(r.prev_g)} "
             f"({C.fp(r.prev_p_MWU)}) | d{int(r.new_day)}: {C.fnum(r.new_median_A, 1)} / {C.fnum(r.new_median_P, 1)}, {C.fnum(r.new_g)} "
             f"({C.fp(r.new_p_MWU)}) | {C.fnum(r.pooled_AUC_strat)}, {C.fp(r.pooled_p_strat_exact)} | {re_txt} | "
             f"{C.fnum(r.meta_g_I2, 0) + ' %' if r.meta_g_k >= 2 else '-'} |")
L += ["", "- 그룹 안 변화 Withdrawal (16일) − During (이전 10일 / 새 9일), exact signed-rank:"]
for r in STC.itertuples():
    L.append(f"  - {r.group}: 이전 {C.fnum(r.prev_median_chg, 1)} ({r.prev_n_down}/{r.prev_n} 감소, p {C.fp(r.prev_p_signrank)}); 새 "
             f"{C.fnum(r.new_median_chg, 1)} ({r.new_n_down}/{r.new_n}, p {C.fp(r.new_p_signrank)}); 합침 {C.fnum(r.pooled_median_chg, 1)} "
             f"({r.pooled_n_down}/{r.pooled_n}, p {C.fp(r.pooled_p_signrank)})")
L += ["", "## 파일",
      "- `meta_group_difference.csv` (측정 x phase: 코호트별 g, CI, 분산, MD, AUC, p; g 와 MD 의 FE / RE / HKSJ / Q / I² / tau²; carried_by)",
      "- `meta_change_from_pre.csv` (Pre 대비 변화의 A − P; 같은 열)", "- `meta_straub.csv` (ONE rule; 9669m black 9일 민감도 2개), `straub_within_group_change.csv`, `meta_straub_before_20261203_onerule.csv` (전 규칙)", "- `NC2-01_forest.png`",
      "", f"실행 {time.time() - T0:.0f} s."]
C.write_readme(OUTD, "NC2-01 / NC10-08 — 코호트별 효과 크기 + random-effects 메타분석 (I²)", L)
C.runs_line(5, "NC2-01_NC10-08_meta", "m04_meta.py", "NEW2_assemble", (time.time() - T0) / 60, "ok",
            r"COMBINED\NC2-01_NC10-08\ (meta_group_difference, meta_change_from_pre, meta_straub, forest png, README)",
            extra_path=r"tools\.venv_mrpe\Scripts\python.exe -X utf8 m04_meta.py")
print(GD[["measure", "phase", "prev_g", "new_g", "meta_g_RE", "meta_g_RE_p", "meta_g_Q_p", "meta_g_I2", "carried_by"]].round(3).to_string())
print(f"done {time.time() - T0:.1f} s")
