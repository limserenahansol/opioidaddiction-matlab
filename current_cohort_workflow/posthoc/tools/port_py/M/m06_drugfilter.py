# PORT 2026-12-02 (agent M): NEW driver for C02 drug filter; the data and model functions are in m06_df_lib.py
# (copied from agent G's port tools\posthoc\port_py\G\dfx_core.py / story_model.py; G unchanged).
r"""m06_drugfilter.py - C02 drug filter on the combined cohorts with a cohort term (see m06_df_lib.py for the model).
usage: python -X utf8 m06_drugfilter.py [--n-boot 400] [--jobs 16]
Output: COMBINED\C02_drugfilter"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ["PYTHONPATH"] = str(HERE) + os.pathsep + os.environ.get("PYTHONPATH", "")
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import m_common as C  # noqa: E402
from m06_df_lib import (OUTD, SEL, COHA, MOUSE, DAY, Y, TAU, J780, cut_counts, drug_filters, boot_one, shape,  # noqa: E402
                        kernels_from, lomo_table, paired_tests)


def boot_chunk(seeds):
    return [boot_one(s) for s in seeds]


def main():
    from joblib import Parallel, delayed
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=400)
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args()
    C.background()
    t0 = time.time()
    cnt = []
    for (g, dn), sel in SEL.items():
        for c in C.COHORTS + ["pooled"]:
            s = sel if c == "pooled" else sel & (COHA == c)
            cnt.append(dict(group=g, days=dn, cohort=c, mice=int(len(np.unique(MOUSE[s]))), licks=int(s.sum()), pauses=int(Y[s].sum()),
                            sessions=int(len({(MOUSE[i], DAY[i]) for i in np.flatnonzero(s)}))))
    CN = pd.DataFrame(cnt)
    CN.to_csv(OUTD / "DF_counts.csv", index=False)
    print(CN.to_string())
    print("cut at 780 s (lick, reward onsets dropped):", cut_counts)
    full = drug_filters()
    seeds = list(range(1000, 1000 + a.n_boot))
    chunks = [seeds[k::a.jobs] for k in range(a.jobs)]
    boots = [b for ch in Parallel(n_jobs=a.jobs, backend="loky")(delayed(boot_chunk)(c) for c in chunks) for b in ch]
    curves = {"tau_s": TAU}
    shp = []
    for g in ("Active", "Passive"):
        for k in ("prev", "new", "pooled", "pooled_nocohort", "new_minus_prev"):
            B = np.array([b[(g, k)] for b in boots])
            lo, hi = np.nanpercentile(B, 2.5, 0), np.nanpercentile(B, 97.5, 0)
            curves[f"{g}_{k}"] = full[(g, k)]
            curves[f"{g}_{k}_lo95"], curves[f"{g}_{k}_hi95"] = lo, hi
            s = shape(full[(g, k)], lo, hi)
            s.update(group=g, fit=k)
            shp.append(s)
    CV = pd.DataFrame(curves)
    CV.to_csv(OUTD / "DF_drug_filters_with_bands.csv", index=False)
    SH = pd.DataFrame(shp)
    SH.to_csv(OUTD / "DF_drug_filter_shape.csv", index=False)
    np.savez_compressed(OUTD / "DF_bootstrap.npz", tau=TAU,
                        **{f"{g}_{k}": np.array([b[(g, k)] for b in boots]) for g in ("Active", "Passive")
                           for k in ("prev", "new", "pooled", "new_minus_prev")})
    # check: previous cohort alone on 780 s must equal agent J's window780 base filters
    chk = {}
    jf = J780 / "base_filters.csv"
    if jf.exists():
        Jt = pd.read_csv(jf)
        for g in ("Active", "Passive"):
            chk[f"{g}: prev 780-s drug filter, max |M - J|"] = float(np.nanmax(np.abs(Jt[f"{g}_drug_filter"].values - full[(g, "prev")])))
    print("check vs J:", chk)
    # cohort coefficient (pooled + cohort, full data)
    coefs = []
    for (g, dn), sel in SEL.items():
        k = kernels_from(np.flatnonzero(sel), "pooled_cohort")
        coefs.append(dict(group=g, days=dn, cohort_new_coef_logodds=k["cohort_coef"]))
    pd.DataFrame(coefs).to_csv(OUTD / "DF_cohort_intercepts.csv", index=False)
    A = lomo_table()
    A.to_csv(OUTD / "DF_lomo_auc_per_mouse.csv", index=False)
    TT = paired_tests(A)
    TT.to_csv(OUTD / "DF_heldout_tests.csv", index=False)
    print(TT.round(4).to_string())
    # figure
    fig, axes = plt.subplots(1, 3, figsize=(19, 5), dpi=140)
    sty = {"prev": ("#555555", "-", "previous alone (780 s)"), "new": ("#B9770E", "-", "new alone (780 s)"),
           "pooled": ("k", "--", "pooled + cohort term")}
    for ax, g in zip(axes[:2], ("Active", "Passive")):
        ax.axhline(0, color="#BBBBBB", lw=1)
        ax.fill_between(TAU, CV[f"{g}_pooled_lo95"], CV[f"{g}_pooled_hi95"], color=C.COL[g], alpha=0.18, lw=0,
                        label="95 % band, pooled (mice resampled within cohort)")
        for k, (colr, ls, lab) in sty.items():
            ax.plot(TAU, CV[f"{g}_{k}"], color=colr, ls=ls, lw=2 if k == "pooled" else 1.6, label=lab)
        ax.set_xscale("log")
        ax.set_xticks([1, 10, 60, 300, 900])
        ax.set_xticklabels(["1", "10", "60", "300", "900"])
        ax.set_xlabel("time since a reward (s)")
        ax.set_title(f"{g}: drug filter (morphine-day minus drug-free reward filter)", color=C.COL[g], fontsize=10)
        ax.legend(frameon=False, fontsize=7.5)
    axes[0].set_ylabel("log-odds of stopping per reward")
    ax = axes[2]
    ax.axhline(0, color="#BBBBBB", lw=1)
    for g in ("Active", "Passive"):
        ax.fill_between(TAU, CV[f"{g}_new_minus_prev_lo95"], CV[f"{g}_new_minus_prev_hi95"], color=C.COL[g], alpha=0.15, lw=0)
        ax.plot(TAU, CV[f"{g}_new_minus_prev"], color=C.COL[g], lw=1.8, label=f"{g}: new - previous")
    ax.set_xscale("log")
    ax.set_xticks([1, 10, 60, 300, 900])
    ax.set_xticklabels(["1", "10", "60", "300", "900"])
    ax.set_title("cohort difference of the drug filter (95 % bootstrap band)", fontsize=10)
    ax.set_xlabel("time since a reward (s)")
    ax.legend(frameon=False, fontsize=8)
    fig.suptitle("C02 drug filter, both cohorts cut to the first 780 s (frame-sampled onsets; pause >= 30 s; 8 bumps 2-600 s; lambda 10)",
                 fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUTD / "DF_drug_filters.png", facecolor="white")
    plt.close(fig)
    res = dict(check_vs_J_window780=chk, cut_counts=cut_counts, n_boot=a.n_boot, minutes=(time.time() - t0) / 60)
    (OUTD / "DF_results.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print(SH.round(3).to_string())
    print(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
