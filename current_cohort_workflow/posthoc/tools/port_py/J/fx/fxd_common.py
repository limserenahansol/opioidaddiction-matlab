# PORT_SOURCE: analysis\posthoc\20261201\FXD\code\fxd_common.py sha256=ca1c7c378a0f87cc5f1664d7694451c59888a077045281fd35e6faff580d0cb9 (agent G; unchanged); copied 2026-12-02 by agent J
# PORT NOTES (agent J, previous cohort Dec 2025, 14 mice; every change marked 'PORT J'):
#   - paths: J outputs (analysis\posthoc\20261201\PREV_new_methods\FX01 + data); the previous-cohort table
#     PREV_new_methods\data\mouse_day_long_prev.csv (J\j_prep.py)
#   - manifest: 14 mice (6 Active + 8 Passive); pair_id = Eli PairID 1-6 = yoke FAMILY (families 1 and 4: 1 Active +
#     2 Passive); 6099_white has no days 14-18 (5 families there)
#   - pair_diffs: Active minus the MEDIAN of its family's Passive mice (= the previous pipeline's
#     make_stats_only_from_csv_dec 'Active vs the median of its passives'; median of 2 = mean); never pairs outside
#     the yoke map
#   - exact tests unchanged (6 vs 8 Mann-Whitney: smallest p 2/3003 = 0.00067; 6 vs 7: 2/1716 = 0.0012; 6 families
#     signed-rank: 2/64 = 0.031; 5 families: 0.0625)
r"""fxd_common.py (agent J copy) - shared helpers of agent G's FX01 code, for the previous cohort. 2026-12-02.

Exact tests (mouse = unit):
  mwu_exact(a, b)        two-sided exact Mann-Whitney by enumerating every group relabelling (handles ties)
  signrank_exact(d)      two-sided exact Wilcoxon signed-rank by enumerating every sign pattern (zeros dropped)
"""
from __future__ import annotations

import itertools
import math
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(r"<PROJECT_ROOT>")                       # PORT J: explicit
assert (PROJECT / "cohort_manifest.csv").exists(), PROJECT
POSTHOC = PROJECT / "analysis" / "posthoc" / "20261201"
FXD = POSTHOC / "PREV_new_methods"                                     # PORT J: output root of agent J
DATA = FXD / "data"
FINAL = POSTHOC / "final"

PHASES = ["Pre", "During", "Post", "Withdrawal", "Re-exposure"]
PHASE_DAYS = {"Pre": [3, 4, 5], "During": [6, 7, 8, 9, 10], "Post": [11, 12, 13], "Withdrawal": [14, 15, 16],
              "Re-exposure": [17, 18]}
PHASE_OF_DAY = {d: p for p, ds in PHASE_DAYS.items() for d in ds}
PHASE_NAME_USER = {"Pre": "Baseline (Pre)", "During": "Yoked (During)", "Post": "Equal Access (Post)",
                   "Withdrawal": "Withdrawal", "Re-exposure": "Re-exposure"}
COL = {"Active": "#C0392B", "Passive": "#2E6DB4"}
WHOLE_EYE = ()                                                         # PORT J: none in the previous cohort

DAY_SETS = None   # filled by load_day_sets()


def load_manifest() -> pd.DataFrame:
    """PORT J: the 14 previous-cohort mice (J\\prev_paths.manifest)."""
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import prev_paths as PJ
    m = PJ.manifest()
    assert len(m) == 14 and (m["group"] == "Active").sum() == 6, m
    return m[["mouse_key", "cage", "colour", "sex", "group", "pair_id", "family", "last_day"]]


def load_day_sets() -> dict:
    """{set name: sorted list of EXCLUDED days} from tools\\day_sets.csv (8 sets, user 2026-11-16)."""
    d = pd.read_csv(PROJECT / "tools" / "day_sets.csv")
    out = {}
    for _, r in d.iterrows():
        ex = str(r["exclude_days"]) if pd.notna(r["exclude_days"]) else ""
        out[r["set"]] = sorted(int(x) for x in ex.split(";") if x.strip())
    return out


def mwu_exact(a, b):
    """Two-sided exact Mann-Whitney (permutation of group labels, ties handled). Returns dict."""
    a = np.asarray([x for x in a if np.isfinite(x)], float)
    b = np.asarray([x for x in b if np.isfinite(x)], float)
    n1, n2 = len(a), len(b)
    if n1 == 0 or n2 == 0:
        return {"n_a": n1, "n_b": n2, "U_a": np.nan, "p": np.nan, "p_min": np.nan}
    allv = np.r_[a, b]

    def u_of(x, y):
        return float(((x[:, None] > y[None, :]).sum() + 0.5 * (x[:, None] == y[None, :]).sum()))

    u0 = u_of(a, b)
    c = n1 * n2 / 2.0
    idx = np.arange(n1 + n2)
    us = []
    for comb in itertools.combinations(idx, n1):
        m = np.zeros(n1 + n2, bool)
        m[list(comb)] = True
        us.append(u_of(allv[m], allv[~m]))
    us = np.asarray(us)
    p = float(np.mean(np.abs(us - c) >= abs(u0 - c) - 1e-9))
    pmin = 2.0 / math.comb(n1 + n2, n1)
    return {"n_a": n1, "n_b": n2, "U_a": u0, "p": p, "p_min": pmin}


def signrank_exact(d):
    """Two-sided exact Wilcoxon signed-rank on differences d (NaN and zeros dropped). Returns dict."""
    d = np.asarray([x for x in d if np.isfinite(x)], float)
    nz = d[d != 0]
    n = len(nz)
    if n == 0:
        return {"n": len(d), "n_nonzero": 0, "n_pos": 0, "W_pos": np.nan, "p": np.nan, "p_min": np.nan}
    r = pd.Series(np.abs(nz)).rank(method="average").to_numpy()
    w0 = float(r[nz > 0].sum())
    c = r.sum() / 2.0
    ws = []
    for signs in itertools.product([0, 1], repeat=n):
        ws.append(float(r[np.asarray(signs, bool)].sum()))
    ws = np.asarray(ws)
    p = float(np.mean(np.abs(ws - c) >= abs(w0 - c) - 1e-9))
    return {"n": len(d), "n_nonzero": n, "n_pos": int((nz > 0).sum()), "W_pos": w0, "p": p, "p_min": 2.0 / 2 ** n}


def pair_diffs(df_mouse, value, man):
    """PORT J: Active minus the median of its family's Passive mice, per yoke family (pair_id); a family whose Active
    mouse or all of whose Passive mice have no value gives NaN. df_mouse indexed by mouse_key."""
    out = []
    for pid, g in man.groupby("pair_id"):
        a = g[g.group == "Active"].mouse_key.tolist()
        p = [m for m in g[g.group == "Passive"].mouse_key if m in df_mouse.index and np.isfinite(df_mouse.loc[m, value])]
        if len(a) == 1 and a[0] in df_mouse.index and np.isfinite(df_mouse.loc[a[0], value]) and p:
            out.append((pid, df_mouse.loc[a[0], value] - float(np.median([df_mouse.loc[m, value] for m in p]))))
        else:
            out.append((pid, np.nan))
    return out


def fmt_p(p):
    if p is None or not np.isfinite(p):
        return "NA"
    return f"{p:.3g}"


def write_runs_line(order, rid, function, subfolder, depends_on, minutes, status, outputs, extra_path=""):
    """One line per analysis to tools\\posthoc\\port_lib\\runs\\J.csv (header as in PORT_RULES How 5). PORT J: J.csv"""
    import csv
    f = PROJECT / "tools" / "posthoc" / "port_lib" / "runs" / "J.csv"
    new = not f.exists()
    rows = []
    if not new:
        with open(f, encoding="utf-8", newline="") as fh:
            rows = list(csv.reader(fh))
    hdr = ["order", "id", "function", "subfolder", "extra_path", "depends_on", "minutes", "status", "outputs"]
    if new or not rows:
        rows = [hdr]
    rows = [r for r in rows if not (len(r) > 1 and r[1] == rid)] if len(rows) > 1 else rows
    rows.append([str(order), rid, function, subfolder, extra_path, depends_on, f"{minutes:.2f}", status, outputs])
    body = sorted(rows[1:], key=lambda r: float(r[0]) if r[0].replace(".", "", 1).isdigit() else 1e9)
    with open(f, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        w.writerows(body)
