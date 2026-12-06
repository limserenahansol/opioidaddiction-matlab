# PORT_SOURCE (agent J): tools\posthoc\port_py\G\dfx_run.py sha256=66d526d9bfe01578993a18fe270586d193da1643d6a10c466e9f1f58d5d65ba8 (agent G; unchanged); copied 2026-12-02 by agent J. Changes (marked PORT J): previous-cohort paths (prevcohort_paths), 'verify' against the PUBLISHED previous-cohort JSONs, figure titles, a 'base' step.
# PORT 2026-12-02 (agent G): NEW driver (not in PP) for the November-deck drug-filter follow-ups D01-D05 on the new cohort.
r"""dfx_run.py - D01-D05 with the agent-E port of the drug-filter pause GLM (dfx_core.py = its functions with arguments).
Agent G, 2026-12-02. Python: tools\.venv_pkg313\Scripts\python.exe -X utf8 dfx_run.py [verify D01 D02 D03 D04 D05 | all]

verify  default settings (8 bumps 2-600 s, window 900 s, lambda 10, pause 30 s, free = days 4 5 14 15 16, morphine =
        11-13 17-18) must reproduce agent E's final PYB\data_extract\drug_filter_stats.json (per-mouse LOMO AUC) and
        drug_filter.json (kernels, drug filter) -> FXD\D_common\verify_against_E.csv
D01     drug filter from Withdrawal (14-16, natural reward) vs Re-exposure (17-18, morphine) only
D02     pause cut 20 s and 60 s (30 s = original)
D03     95 % band by a paired-mouse bootstrap (400 draws; the same drawn mice for both day types), saved; + a pair
        bootstrap of Active - Passive (the 4 yoked pairs resampled); old band = 68 %, 150 independent draws
D04     bump number 4 / 6 / 8 / 12 and centres 1-300 s / 4-900 s; history window 2 min (same bumps cut at 120 s, and
        8 bumps re-spaced over 1-100 s)
D05     lambda 1 vs 10 (and 100, and E's best-of-3 = optimistic), a reward-interaction term (rewards in the last 60 s:
        main term, and its product with the reward-filter bumps), a lick-filter-only model
Every test: mice = unit, exact two-sided Wilcoxon signed-rank paired by mouse; 4 mice -> smallest p 0.125.
Outputs: analysis\posthoc\20261201\FXD\D01 ... D05, D_common (csv, npz, png).
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time

os.environ.setdefault("PAUSE_S", "30")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import prevcohort_paths as npth  # PORT J: previous cohort
import story_model as sm
import dfx_core as D

OUT = npth.OUT_ROOT
E_DIR = npth.PUBLISHED  # PORT J: the PUBLISHED drug_filter_stats.json / drug_filter.json (portable package, read only)
PAIRS = npth.manifest_pairs()
COL = {"Active": "#C0392B", "Passive": "#2E6DB4"}
N_BOOT = 400


def signrank_exact(d):
    d = np.asarray([x for x in d if np.isfinite(x)], float)
    nz = d[d != 0]
    n = len(nz)
    if n == 0:
        return np.nan, 0, 0
    r = pd.Series(np.abs(nz)).rank().to_numpy()
    w0, c = r[nz > 0].sum(), r.sum() / 2
    ws = np.array([r[np.asarray(s, bool)].sum() for s in itertools.product([0, 1], repeat=n)])
    return float(np.mean(np.abs(ws - c) >= abs(w0 - c) - 1e-9)), n, int((nz > 0).sum())


def model_fns(FR, FL, N1=None):
    m = {"reward rate": (lambda s: sm.Z[s][:, None], 0.0), "reward filter": (lambda s: FR[s], None),
         "reward + lick filters": (lambda s: np.column_stack([FR[s], FL[s]]), None),
         "lick filter only": (lambda s: FL[s], None)}
    if N1 is not None:
        m["reward + lick + N1(60 s)"] = (lambda s: np.column_stack([FR[s], FL[s], N1[s]]), None)
        m["reward + lick + N1 + N1 x reward bumps"] = (lambda s: np.column_stack([FR[s], FL[s], N1[s], N1[s][:, None] * FR[s]]), None)
    return m


def auc_table(variant, FR, FL, Y, SEL, lam, N1=None, models=None):
    rows = []
    fns = model_fns(FR, FL, N1)
    for (g, dn), sel in SEL.items():
        for nm, (fn, l0) in fns.items():
            if models and nm not in models:
                continue
            pooled, per = D.loo(fn, Y, sel, lam if l0 is None else l0)
            for m, a in per.items():
                rows.append({"variant": variant, "group": g, "days": dn, "model": nm, "mouse": m, "auc": a, "pooled_auc": pooled})
    return pd.DataFrame(rows)


def tests_from(auc, variant):
    out = []
    piv = auc.pivot_table(index=["group", "mouse"], columns=["days", "model"], values="auc")
    comps = [("gap: reward rate, free vs morphine days", ("free", "reward rate"), ("mor", "reward rate")),
             ("gain (morphine days): reward + lick filters vs reward rate", ("mor", "reward + lick filters"), ("mor", "reward rate")),
             ("gain (morphine days): reward filter vs reward rate", ("mor", "reward filter"), ("mor", "reward rate")),
             ("gain (morphine days): + lick filter vs reward filter", ("mor", "reward + lick filters"), ("mor", "reward filter")),
             ("morphine days: lick filter only vs reward + lick filters", ("mor", "lick filter only"), ("mor", "reward + lick filters")),
             ("morphine days: + N1 vs reward + lick filters", ("mor", "reward + lick + N1(60 s)"), ("mor", "reward + lick filters")),
             ("morphine days: + N1 + N1 x reward vs reward + lick filters", ("mor", "reward + lick + N1 + N1 x reward bumps"),
              ("mor", "reward + lick filters"))]
    for g in ("Active", "Passive"):
        if g not in piv.index.get_level_values(0):
            continue
        sub = piv.loc[g]
        for lab, a, b in comps:
            if a not in sub.columns or b not in sub.columns:
                continue
            x = (sub[a] - sub[b]).dropna()
            p, n, npos = signrank_exact(x.values)
            out.append({"variant": variant, "group": g, "comparison": lab, "n_mice": n, "mean_a": float(sub[a].mean()),
                        "mean_b": float(sub[b].mean()), "n_a_gt_b": npos, "p_signrank_exact": p})
    return pd.DataFrame(out)


def counts(Y, SEL, variant):
    return pd.DataFrame([{"variant": variant, "group": g, "days": dn, "mice": int(len(np.unique(sm.MOUSE[s]))),
                          "licks": int(s.sum()), "pauses": int(Y[s].sum()),
                          "sessions": int(len({(sm.MOUSE[i], sm.DAY[i]) for i in np.flatnonzero(s)}))}
                         for (g, dn), s in SEL.items()])


def curves(variant, FR, FL, Y, SEL, basis, lam, n_boot, outdir, save_boot=True):
    """full-data filters + paired-mouse bootstrap bands; returns (curve table, shape rows)."""
    rows, shp = {"tau_s": D.TAU}, []
    boots = {}
    for g in ("Active", "Passive"):
        kf, lf = D.kernels(FR, FL, Y, np.flatnonzero(SEL[(g, "free")]), basis, lam)
        km, lm = D.kernels(FR, FL, Y, np.flatnonzero(SEL[(g, "mor")]), basis, lam)
        rows[f"{g}_reward_free"], rows[f"{g}_reward_mor"] = kf, km
        rows[f"{g}_lick_free"], rows[f"{g}_lick_mor"] = lf, lm
        mid = km - kf
        rows[f"{g}_drug_filter"] = mid
        if n_boot:
            B = D.paired_bootstrap(FR, FL, Y, SEL, basis, g, n=n_boot, lam=lam)
            boots[g] = B
            dfb = B[:, 1] - B[:, 0]
            lo, hi = np.nanpercentile(dfb, 2.5, 0), np.nanpercentile(dfb, 97.5, 0)
            rows[f"{g}_drug_lo95"], rows[f"{g}_drug_hi95"] = lo, hi
            rows[f"{g}_drug_lo68"], rows[f"{g}_drug_hi68"] = np.nanpercentile(dfb, 16, 0), np.nanpercentile(dfb, 84, 0)
            s = D.shape(mid, lo, hi)
        else:
            s = D.shape(mid)
        s.update({"variant": variant, "group": g})
        shp.append(s)
    T = pd.DataFrame(rows)
    T.to_csv(outdir / f"{variant}_filters.csv", index=False)
    if n_boot and save_boot:
        np.savez_compressed(outdir / f"{variant}_paired_bootstrap.npz", tau=D.TAU,
                            **{f"{g}_free_mor": B for g, B in boots.items()})
    return T, pd.DataFrame(shp)


def plot_drug(Ts, labels, title, path):
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.4), dpi=150, sharey=True)
    styles = ["-", "--", ":", "-.", (0, (5, 1)), (0, (1, 1))]
    for ax, g in zip(axes, ("Active", "Passive")):
        ax.axhline(0, color="#BBBBBB", lw=1)
        for i, (T, lab) in enumerate(zip(Ts, labels)):
            if f"{g}_drug_lo95" in T and i == 0:
                ax.fill_between(T.tau_s, T[f"{g}_drug_lo95"], T[f"{g}_drug_hi95"], color=COL[g], alpha=0.15, lw=0,
                                label=f"95 % paired-mouse band ({labels[0]})")
            ax.plot(T.tau_s, T[f"{g}_drug_filter"], ls=styles[i % len(styles)], color=COL[g] if i == 0 else "k",
                    lw=2.2 if i == 0 else 1.4, label=lab)
        ax.set_xscale("log")
        ax.set_xticks([1, 10, 60, 300, 900])
        ax.set_xticklabels(["1", "10", "60", "300", "900"])
        ax.set_xlabel("time since a reward (s)")
        ax.set_title(f"{g}: drug filter (morphine-day minus drug-free reward filter)", fontsize=10, color=COL[g])
        ax.legend(frameon=False, fontsize=7.5)
    axes[0].set_ylabel("log-odds of stopping per reward")
    fig.suptitle("PREVIOUS cohort (Dec 2025): " + title, fontsize=10)  # PORT J
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(path, facecolor="white")
    plt.close(fig)


BASE = D.Basis()
FR0, FL0 = D.features(BASE)
Y30 = D.labels(30.0)
SEL0 = D.selections()


def step_verify():
    od = OUT / "D_common"
    od.mkdir(parents=True, exist_ok=True)
    es = json.loads((E_DIR / "drug_filter_stats.json").read_text(encoding="utf-8"))
    ek = json.loads((E_DIR / "drug_filter.json").read_text(encoding="utf-8"))
    auc = auc_table("base", FR0, FL0, Y30, SEL0, 10.0, models=["reward rate", "reward filter", "reward + lick filters"])
    rows = []
    for _, r in auc.iterrows():
        e = es["per_mouse"][f"{r.group}|{r.days}"][r.model].get(r.mouse)
        rows.append({"what": f"LOMO AUC {r.group}|{r.days}|{r.model}|{r.mouse}", "G": r.auc, "E": e,
                     "abs_diff": abs(r.auc - e) if e is not None else np.nan})
    for key in ek["kernels"]:
        g, dn = key.split("|")
        kr, kl = D.kernels(FR0, FL0, Y30, np.flatnonzero(SEL0[(g, dn)]), BASE, 10.0)
        for nm, mine in (("reward", kr), ("lick", kl)):
            e = np.asarray(ek["kernels"][key][nm])
            rows.append({"what": f"kernel {key} {nm} (200 lags)", "G": float(np.nanmax(np.abs(mine))), "E": float(np.max(np.abs(e))),
                         "abs_diff": float(np.nanmax(np.abs(mine - e)))})
    V = pd.DataFrame(rows)
    V.to_csv(od / "verify_against_E.csv", index=False)
    c = counts(Y30, SEL0, "base")
    c.to_csv(od / "counts_base.csv", index=False)
    print("verify: max |G - E| =", V.abs_diff.max(), "over", len(V), "numbers")
    return V


def step_D01():
    od = OUT / "D01"
    sel = D.selections(free_days=(14, 15, 16), mor_days=(17, 18))
    T0, S0 = curves("base_all_daytypes", FR0, FL0, Y30, SEL0, BASE, 10.0, N_BOOT, od)
    T1, S1 = curves("withdrawal_vs_reexposure", FR0, FL0, Y30, sel, BASE, 10.0, N_BOOT, od)
    auc = pd.concat([auc_table("base_all_daytypes", FR0, FL0, Y30, SEL0, 10.0, models=["reward rate", "reward filter", "reward + lick filters"]),
                     auc_table("withdrawal_vs_reexposure", FR0, FL0, Y30, sel, 10.0, models=["reward rate", "reward filter", "reward + lick filters"])])
    auc.to_csv(od / "D01_lomo_auc_per_mouse.csv", index=False)
    tst = pd.concat([tests_from(auc[auc.variant == v], v) for v in auc.variant.unique()])
    tst.to_csv(od / "D01_tests.csv", index=False)
    pd.concat([S0, S1]).to_csv(od / "D01_drug_filter_shape.csv", index=False)
    pd.concat([counts(Y30, SEL0, "base_all_daytypes"), counts(Y30, sel, "withdrawal_vs_reexposure")]).to_csv(od / "D01_counts.csv", index=False)
    plot_drug([T1, T0], ["Withdrawal 14-16 vs Re-exposure 17-18", "all day types (4-5, 14-16 vs 11-13, 17-18)"],
              "D01 drug filter from Withdrawal vs Re-exposure only (phase / drug confound control)", od / "D01_drug_filter.png")


def step_D02():
    od = OUT / "D02"
    Ts, labs, S, A, Cn = [], [], [], [], []
    for cut in (30.0, 20.0, 60.0):
        Y = D.labels(cut)
        v = f"pause_{int(cut)}s"
        T, s = curves(v, FR0, FL0, Y, SEL0, BASE, 10.0, N_BOOT, od)
        Ts.append(T)
        labs.append(f"pause >= {int(cut)} s")
        S.append(s)
        A.append(auc_table(v, FR0, FL0, Y, SEL0, 10.0, models=["reward rate", "reward filter", "reward + lick filters"]))
        Cn.append(counts(Y, SEL0, v))
    A = pd.concat(A)
    A.to_csv(od / "D02_lomo_auc_per_mouse.csv", index=False)
    pd.concat([tests_from(A[A.variant == v], v) for v in A.variant.unique()]).to_csv(od / "D02_tests.csv", index=False)
    pd.concat(S).to_csv(od / "D02_drug_filter_shape.csv", index=False)
    pd.concat(Cn).to_csv(od / "D02_counts.csv", index=False)
    plot_drug(Ts, labs, "D02 drug filter at pause cuts 30 s (band), 20 s and 60 s", od / "D02_drug_filter.png")


def step_D03():
    od = OUT / "D03"
    T, s = curves("base_paired_mouse_bootstrap", FR0, FL0, Y30, SEL0, BASE, 10.0, N_BOOT, od)
    s.to_csv(od / "D03_drug_filter_shape.csv", index=False)
    ek = json.loads((E_DIR / "drug_filter.json").read_text(encoding="utf-8"))
    for g in ("Active", "Passive"):
        T[f"{g}_E_mid"] = ek["drug_filter"][g]["mid"]
        T[f"{g}_E_lo68_independent150"] = ek["drug_filter"][g]["lo"]
        T[f"{g}_E_hi68_independent150"] = ek["drug_filter"][g]["hi"]
    Bd = D.pair_bootstrap_difference(FR0, FL0, Y30, SEL0, BASE, PAIRS, n=N_BOOT)
    np.savez_compressed(od / "D03_pair_bootstrap_active_minus_passive.npz", tau=D.TAU, active_minus_passive=Bd)
    T["A_minus_P_drug_filter"] = T["Active_drug_filter"] - T["Passive_drug_filter"]
    T["A_minus_P_lo95_pairs"] = np.nanpercentile(Bd, 2.5, 0)
    T["A_minus_P_hi95_pairs"] = np.nanpercentile(Bd, 97.5, 0)
    T.to_csv(od / "D03_bands_saved.csv", index=False)
    sd = D.shape(T.A_minus_P_drug_filter.to_numpy(), T.A_minus_P_lo95_pairs.to_numpy(), T.A_minus_P_hi95_pairs.to_numpy())
    pd.DataFrame([dict(sd, variant="Active - Passive drug filter, pair bootstrap")]).to_csv(od / "D03_A_minus_P_shape.csv", index=False)
    fig, axes = plt.subplots(1, 3, figsize=(18, 4.6), dpi=150)
    for ax, g in zip(axes[:2], ("Active", "Passive")):
        ax.axhline(0, color="#BBBBBB", lw=1)
        ax.fill_between(T.tau_s, T[f"{g}_drug_lo95"], T[f"{g}_drug_hi95"], color=COL[g], alpha=0.18, lw=0, label="95 % paired-mouse (400)")
        ax.fill_between(T.tau_s, T[f"{g}_E_lo68_independent150"], T[f"{g}_E_hi68_independent150"], color="k", alpha=0.10, lw=0,
                        label="68 % independent draws (150, published drug_filter.json)")  # PORT J: label
        ax.plot(T.tau_s, T[f"{g}_drug_filter"], color=COL[g], lw=2.2, label="drug filter")
        ax.set_xscale("log")
        ax.set_title(f"{g}", color=COL[g])
        ax.legend(frameon=False, fontsize=7.5)
        ax.set_xlabel("time since a reward (s)")
    axes[0].set_ylabel("log-odds of stopping per reward")
    ax = axes[2]
    ax.axhline(0, color="#BBBBBB", lw=1)
    ax.fill_between(T.tau_s, T.A_minus_P_lo95_pairs, T.A_minus_P_hi95_pairs, color="#777777", alpha=0.25, lw=0, label="95 % pair bootstrap (400)")
    ax.plot(T.tau_s, T.A_minus_P_drug_filter, color="k", lw=2, label="Active - Passive")
    ax.set_xscale("log")
    ax.set_title("Active minus Passive drug filter (6 yoke families resampled)")  # PORT J
    ax.legend(frameon=False, fontsize=7.5)
    ax.set_xlabel("time since a reward (s)")
    fig.suptitle("PREVIOUS cohort (Dec 2025): D03 drug-filter bands: paired-mouse bootstrap (same drawn mice for both day types), pointwise, uncorrected", fontsize=10)  # PORT J
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(od / "D03_bands.png", facecolor="white")
    plt.close(fig)


def step_D04():
    od = OUT / "D04"
    variants = [("nb8_2-600_w900 (original)", D.Basis()), ("nb4_2-600_w900", D.Basis(nb=4)), ("nb6_2-600_w900", D.Basis(nb=6)),
                ("nb12_2-600_w900", D.Basis(nb=12)), ("nb8_1-300_w900", D.Basis(c_lo=1, c_hi=300)),
                ("nb8_4-900_w900", D.Basis(c_lo=4, c_hi=900)), ("nb8_2-600_w120 (2-min window, same bumps)", D.Basis(window=120)),
                ("nb8_1-100_w120 (2-min window, re-spaced)", D.Basis(c_lo=1, c_hi=100, window=120))]
    Ts, labs, S, A = [], [], [], []
    for name, b in variants:
        FR, FL = (FR0, FL0) if name.startswith("nb8_2-600_w900") else D.features(b)
        v = name.split(" ")[0]
        T, s = curves(v, FR, FL, Y30, SEL0, b, 10.0, N_BOOT, od, save_boot=False)
        s["basis"] = b.label()
        Ts.append(T)
        labs.append(name)
        S.append(s)
        A.append(auc_table(v, FR, FL, Y30, SEL0, 10.0, models=["reward rate", "reward filter", "reward + lick filters"]))
        print("D04", name, "done", flush=True)
    A = pd.concat(A)
    A.to_csv(od / "D04_lomo_auc_per_mouse.csv", index=False)
    pd.concat([tests_from(A[A.variant == v], v) for v in A.variant.unique()]).to_csv(od / "D04_tests.csv", index=False)
    pd.concat(S).to_csv(od / "D04_drug_filter_shape.csv", index=False)
    plot_drug(Ts[:6], labs[:6], "D04 bump number / spacing (band = original 8 bumps 2-600 s)", od / "D04_drug_filter_bumps.png")
    plot_drug([Ts[0], Ts[6], Ts[7]], [labs[0], labs[6], labs[7]], "D04 history window 15 min (band) vs 2 min", od / "D04_drug_filter_window.png")


def step_D05():
    od = OUT / "D05"
    N1 = D.n_rewards_last(60.0)
    A = []
    for lam in (1.0, 10.0, 100.0):
        a = auc_table(f"lambda_{lam:g}", FR0, FL0, Y30, SEL0, lam, N1=N1 if lam == 10.0 else None)
        A.append(a)
    A = pd.concat(A)
    # E's drug_filter.py 'loo_auc' = the best of lambda 1 / 10 / 100 per model, chosen on the held-out data (pooled)
    best = A[A.model != "reward rate"].groupby(["group", "days", "model", "variant"]).pooled_auc.first().reset_index()
    bestsel = best.loc[best.groupby(["group", "days", "model"]).pooled_auc.idxmax()]
    A.to_csv(od / "D05_lomo_auc_per_mouse.csv", index=False)
    pooled = A.groupby(["variant", "group", "days", "model"]).pooled_auc.first().unstack("variant").reset_index()
    pooled = pooled.merge(bestsel.rename(columns={"variant": "best_lambda_pooled", "pooled_auc": "best_of_3"})
                          [["group", "days", "model", "best_lambda_pooled", "best_of_3"]], on=["group", "days", "model"], how="left")
    pooled.to_csv(od / "D05_pooled_auc_by_lambda.csv", index=False)
    tst = pd.concat([tests_from(A[A.variant == v], v) for v in A.variant.unique()])
    # lambda 1 vs 10, same model, same mouse
    lam_rows = []
    piv = A.pivot_table(index=["group", "days", "model", "mouse"], columns="variant", values="auc").reset_index()
    for (g, dn, m), sub in piv.groupby(["group", "days", "model"]):
        if m == "reward rate" or "lambda_1" not in sub or "lambda_10" not in sub:
            continue
        p, n, npos = signrank_exact((sub["lambda_1"] - sub["lambda_10"]).values)
        lam_rows.append({"variant": "lambda 1 vs 10", "group": g, "comparison": f"{dn} days, {m}: lambda 1 vs 10",
                         "n_mice": n, "mean_a": sub["lambda_1"].mean(), "mean_b": sub["lambda_10"].mean(), "n_a_gt_b": npos,
                         "p_signrank_exact": p, "max_abs_diff": float((sub["lambda_1"] - sub["lambda_10"]).abs().max())})
    tst = pd.concat([tst, pd.DataFrame(lam_rows)])
    tst.to_csv(od / "D05_tests.csv", index=False)
    T1, s1 = curves("lambda_1", FR0, FL0, Y30, SEL0, BASE, 1.0, N_BOOT, od, save_boot=False)
    T10, s10 = curves("lambda_10", FR0, FL0, Y30, SEL0, BASE, 10.0, 0, od, save_boot=False)
    pd.concat([s10, s1]).to_csv(od / "D05_drug_filter_shape_lambda.csv", index=False)
    plot_drug([T1, T10], ["lambda 1", "lambda 10 (original)"], "D05 drug filter at ridge lambda 1 (band) vs 10", od / "D05_drug_filter_lambda.png")
    # interaction model: the fitted N1 x reward-bump weights (full data, morphine and free days)
    rows = []
    for (g, dn), sel in SEL0.items():
        Aint = np.column_stack([FR0[sel], FL0[sel], N1[sel], N1[sel][:, None] * FR0[sel]])
        w, mu, sd = D.fit_std(Aint, Y30[sel], 10.0)
        rows.append({"group": g, "days": dn, "w_N1_std": float(w[1 + 16]),
                     "w_N1xFR_std": json.dumps([round(float(x), 4) for x in w[1 + 17:]]),
                     "mean_N1": float(N1[sel].mean()), "frac_licks_N1_ge_2": float((N1[sel] >= 2).mean())})
    pd.DataFrame(rows).to_csv(od / "D05_interaction_weights.csv", index=False)


def step_base():
    """PORT J: base model only (verify settings) -> OUT / D_base: per-mouse LOMO AUC, tests, counts, drug-filter shape
    with 95 % paired-mouse bands. Used for the 780-s window sensitivity (J_EVENTS = events cut at 780 s)."""
    od = OUT / "D_base"
    od.mkdir(parents=True, exist_ok=True)
    auc = auc_table("base", FR0, FL0, Y30, SEL0, 10.0, models=["reward rate", "reward filter", "reward + lick filters",
                                                               "lick filter only"])
    auc.to_csv(od / "base_lomo_auc_per_mouse.csv", index=False)
    tests_from(auc, "base").to_csv(od / "base_tests.csv", index=False)
    counts(Y30, SEL0, "base").to_csv(od / "base_counts.csv", index=False)
    T, s = curves("base", FR0, FL0, Y30, SEL0, BASE, 10.0, N_BOOT, od, save_boot=False)
    s.to_csv(od / "base_drug_filter_shape.csv", index=False)


if __name__ == "__main__":
    steps = sys.argv[1:] or ["all"]
    if steps == ["all"]:
        steps = ["verify", "D01", "D02", "D03", "D04", "D05"]
    for st in steps:
        t0 = time.time()
        {"verify": step_verify, "D01": step_D01, "D02": step_D02, "D03": step_D03, "D04": step_D04, "D05": step_D05,
         "base": step_base}[st]()  # PORT J: + base
        print(f"{st} done in {(time.time() - t0) / 60:.2f} min", flush=True)
