r"""n16_straub_all_time.py - N16 Straub tail with ONE rule for every day (user 2026-12-03: "전체 시간 기준(16일식)"):
Straub % = Straub frames / ALL frames of the first 5 min; tail on the floor, rearing / grooming (vertical body) and unseen
= no Straub (the day-16 rule of 11-29, now for days 9, 16 and 18 alike).

Automatic value (every mouse-day): v9.1 per-frame 'state' (analysis\straub_auto\dayN\*_frames.csv; 1 = Straub,
0 = no Straub, -1 = vertical body, -2 = tail on / near the floor, NaN = not measured) -> 100 * sum(state == 1) / frames.
This is the routine's own day-16 formula (straub_day.py, auto_straub_pct_all_time); days 16 and 18 must reproduce the
stored values exactly (asserted). NOTE: straub_day9.csv has a column auto_straub_pct_all_frames (27.3 for 9669m black):
that is the summary json's straub_pct_all_frames, a DIFFERENT quantity (unmeasured frames take the neighbouring calls)
and not the day-16 rule; it is not used here.

Hand-scored mouse-day (only 9669m black day 9; user 11-23: its automatic misses hooked tails, hand score = final):
the main value (77.8 %; CONFIRMED by the user 2026-12-03: "네, 77.8 %로") is the hand 'a' frames outside the automatic's
vertical-body frames / ALL frames (user 11-23: the 20 %
vertical frames are non counting; under the all-time rule non counting = no Straub). Shown beside it: the automatic
value, the hand score over all frames (the routine's fallback on an all-time day), and the hand score with the
automatic's floor call applied as well. The tests are run on the main value and on each alternative.

Tests: within group exact signed rank between days; between groups exact two-sided Mann-Whitney per day (mouse = unit;
4 vs 4 floor 0.029, 4-pair floor 0.125). EXPLORATORY (not pre-registered).
Output (this folder): N16_alltime_values.csv, N16_alltime_tests.csv, N16_alltime.png
"""
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
from scipy import stats

P = Path(r"<PROJECT_ROOT>")
sys.path.insert(0, str(P / "tools"))
import straub_day as SD  # noqa: E402  (read-only use of its name parser and key code)

OUT = Path(__file__).resolve().parent
MAN = pd.read_csv(P / "cohort_manifest.csv", dtype=str)
GRP = {(r.cage_folder, r.mouse): r.group for r in MAN.itertuples()}
mice = SD.AD.known_mice(P)
DAYS = (9, 16, 18)


def mw_exact(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    x = np.r_[a, b]
    r = stats.rankdata(x)
    obs = r[:len(a)].sum()
    sums = np.array([r[list(c)].sum() for c in combinations(range(len(x)), len(a))])
    mu = sums.mean()
    return float(np.mean(np.abs(sums - mu) >= abs(obs - mu) - 1e-9)), float((obs - len(a) * (len(a) + 1) / 2) / (len(a) * len(b)))


rows, checks = [], []
for day in DAYS:
    stored = pd.read_csv(P / "analysis" / "days" / f"day{day}" / f"straub_day{day}.csv", dtype={"cage": str})
    for js in sorted((P / "analysis" / "straub_auto" / f"day{day}").glob("*_summary.json")):
        _, ac, am, ad = SD.parse(js.stem, mice)
        if not (ac and am and ad == day):
            continue
        fr = js.with_name(js.name.replace("_summary.json", "_frames.csv"))
        st = pd.read_csv(fr, usecols=["state"]).state.to_numpy(dtype=float)
        auto = round(100 * float(np.sum(st == 1)) / len(st), 1)
        s = stored[(stored.cage == ac) & (stored["mouse"] == am)]
        prev = float(s.auto_straub_pct_all_time.iloc[0]) if len(s) and "auto_straub_pct_all_time" in s else np.nan
        if prev == prev:
            checks.append(abs(prev - auto))
        r = dict(day=day, cage=ac, mouse=am, group=GRP[(ac, am)], auto_all_time=auto, frames=len(st), source=fr.name,
                 routine_final_pct=float(s.straub_final_pct.iloc[0]) if len(s) else np.nan,
                 routine_final_source=str(s.straub_final_source.iloc[0]) if len(s) else "")
        hm = sorted((P / "assays" / f"day{day}" / ac / am).glob("ManualScoringResults*straub*.mat"))
        if hm:
            S = sio.loadmat(hm[-1], squeeze_me=True)
            sc = np.asarray(S["score"]).ravel()
            sc = sc[:int(np.asarray(S.get("numFrames", len(sc))).ravel()[0])]
            k = min(len(sc), len(st))
            h, sk = sc[:k] == SD.KEY_STRAUB, st[:k]
            r.update(hand_file=hm[-1].name,
                     hand_not_vertical_all_time=round(100 * float(np.mean(h & (sk != -1))), 1),
                     hand_all_frames=round(100 * float(np.mean(h)), 1),
                     hand_not_vertical_not_auto_floor_all_time=round(100 * float(np.mean(h & (sk != -1) & (sk != -2))), 1),
                     hand_straub_in_auto_floor_frames=int(np.sum(h & (sk == -2))), auto_floor_frames=int(np.sum(sk == -2)))
            r["main_pct"], r["main_source"] = r["hand_not_vertical_all_time"], \
                "hand score, rearing / grooming frames = no Straub, / all frames"
        else:
            r["main_pct"], r["main_source"] = auto, "automatic v9.1, / all frames"
        rows.append(r)
V = pd.DataFrame(rows).sort_values(["day", "group", "cage", "mouse"])
assert V.groupby("day").size().eq(8).all(), V.groupby("day").size()
assert checks and max(checks) < 1e-9, f"does not reproduce the stored all-time values: max diff {max(checks)}"
V.to_csv(OUT / "N16_alltime_values.csv", index=False)

VARIANTS = {"main": "main_pct", "automatic only": "auto_all_time"}
for c in ("hand_all_frames", "hand_not_vertical_not_auto_floor_all_time"):
    VARIANTS[c] = c
T = []
for vname, col in VARIANTS.items():
    vv = V.copy()
    if col not in ("main_pct", "auto_all_time"):        # hand alternatives: only the hand-scored mouse-day changes
        vv["val"] = vv[col].where(vv[col].notna(), vv["main_pct"])
    else:
        vv["val"] = vv[col]
    W = vv.pivot(index=["cage", "mouse", "group"], columns="day", values="val").reset_index()
    for g in ("Active", "Passive"):
        x = W[W.group == g]
        for d1, d2 in [(9, 16), (16, 18), (9, 18)]:
            dd = x[d2] - x[d1]
            p = stats.wilcoxon(x[d1], x[d2], method="exact").pvalue if (dd != 0).any() else np.nan
            T.append(dict(variant=vname, test="within group", group=g, a=d1, b=d2, n=len(x), median_a=x[d1].median(),
                          median_b=x[d2].median(), n_up=int((dd > 0).sum()), p_exact=p))
    for d in DAYS:
        a, b = W[W.group == "Active"][d], W[W.group == "Passive"][d]
        p, auc = mw_exact(a, b)
        T.append(dict(variant=vname, test="between groups", group="Active vs Passive", a=d, b=d, n=8,
                      median_a=a.median(), median_b=b.median(), auc_A_gt_P=auc, p_exact=p))
    if vname == "main":
        WM = W
T = pd.DataFrame(T)
T.to_csv(OUT / "N16_alltime_tests.csv", index=False)
pd.set_option("display.width", 220)
print(f"days 16 + 18 reproduce the stored all-time values: {len(checks)} mouse-days, max diff {max(checks):.3f}")
print(V[["day", "cage", "mouse", "group", "auto_all_time", "main_pct", "routine_final_pct"]].to_string())
h = V[V.hand_file.notna()] if "hand_file" in V else V.iloc[:0]
print(h[[c for c in V.columns if c.startswith("hand") or c in ("day", "cage", "mouse", "auto_floor_frames")]].to_string())
print(T.round(3).to_string())

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
C = {"Active": "#C0392B", "Passive": "#2E6DB4"}
fig, ax = plt.subplots(figsize=(8, 5))
for r in WM.itertuples(index=False):
    y = [r[3], r[4], r[5]]
    ax.plot([0, 1, 2], y, marker="o", color=C[r.group], alpha=0.75, lw=1.4)
for g in ("Active", "Passive"):
    m = WM[WM.group == g][list(DAYS)].median()
    ax.plot([0, 1, 2], m.values, color=C[g], lw=5, alpha=0.35, label=f"{g} 중앙값 (median)")
for r in h.itertuples(index=False):                    # alternatives of the hand-scored mouse-day
    xi = DAYS.index(r.day)
    for val, mk in ((r.auto_all_time, "x"), (r.hand_all_frames, "^"), (r.hand_not_vertical_not_auto_floor_all_time, "s")):
        kw = dict(color=C[r.group]) if mk == "x" else dict(facecolors="none", edgecolors=C[r.group])
        ax.scatter([xi + 0.06], [val], marker=mk, s=36, zorder=5, **kw)
    ax.annotate(f"{r.cage} {r.mouse} 9일: 손 점수 {r.main_pct:.1f} %\n(자동 {r.auto_all_time:.1f} x / 손 전체 {r.hand_all_frames:.1f} ^"
                f" / 손+자동 바닥 {r.hand_not_vertical_not_auto_floor_all_time:.1f} □)", (xi + 0.08, r.hand_all_frames),
                xytext=(xi + 0.3, 97), fontsize=8, color="#444", va="top",
                arrowprops=dict(arrowstyle="-", color="#999", lw=0.8))
ax.set_xticks([0, 1, 2], ["9일 (Yoked)", "16일 (Withdrawal)", "18일 (Re-exposure)"])
ax.set_ylabel("Straub % (전체 시간 기준, 첫 5분)")
ax.set_title("Straub tail - 모든 날 같은 기준 (16일식: 전체 시간)", loc="left", fontsize=11)
ax.set_ylim(-3, 103)
ax.legend(frameon=False, fontsize=9, loc="upper right")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(OUT / "N16_alltime.png", dpi=130)
print(OUT / "N16_alltime.png")
