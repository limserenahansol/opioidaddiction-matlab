# PORT 2026-12-01: NEW file of the Python port (not in PP; made 2026-12-02). Imported by every ported block-D script.
r"""newcohort_paths_d.py - where the ported PP block-D scripts (python\autoresearch: decoders, EFA addiction score,
cross-generalisation, pupil, surrogate-day triage) read and write for the NEW cohort (9669m / 9670f).
Made 2026-12-02 (Claude, agent F); the PP originals are unchanged.

Input   features_day_level.csv (made by the MATLAB S07a port analyze_modules_5_to_11_new):
          env POSTHOC_FEATURES_CSV, else <env POSTHOC_RUNDIR>\figs\modules_5_to_11\stats\features_day_level.csv,
          else analysis\posthoc\20261201\final\work_run_032\figs\... (the FINAL post-hoc work copy, days 1-18)
        ALL_mice_longitudinal.csv (pupil scripts only): env POSTHOC_LONG_CSV, else <run folder of the features
          file>\ALL_mice_longitudinal.csv. Read ONCE with usecols and cached in <out root>\data\ (pickle; the
          scripts then walk the cache in the same chunks as the original read_csv(chunksize=...)).
Output  env POSTHOC_PYD_OUT, else analysis\posthoc\20261201\PYD, with
          output\   what the original writes to python\autoresearch\output\ (figures\, figures_efa\, with_pupil\ ...)
          data\     the longitudinal cache
        never inside analysis\posthoc\20261201\final\ (other sessions write there) or an original code folder.
Cohort  env POSTHOC_COHORT = 'new' (default) | 'prev'
          new : groups = cohort_manifest.csv column 'group' (stop if features_day_level.csv disagrees); P09 mask;
                the 2 whole-eye mice (9669_black, 9670_black: Diameter_px = eye opening) out of every pupil analysis
          prev: the PREVIOUS cohort's frozen files exactly as the original ran them (groups from the file, no P09
                mask, no exclusion). Only used to check that the port reproduces the original outputs (BT copy);
                needs an explicit POSTHOC_PYD_OUT.
Pupil   time base (found 2026-12-02): PupilTimestamp_s = video frame / the video file's nominal fps, NOT real time.
        Previous cohort 1/40 s per frame (40-fps files), new cohort 1/60 s per frame (60-fps files); both cameras ran
        30.26 fps (CamTime_rel_s from the camera TTL: real / PupilTimestamp_s = 1.3218 previous, 1.9828 new, every
        session). The original windows (-2..+5 s around events, peak 0.5-3 s, 10-s bins, first 600 s, 30-s
        baseline) are in PupilTimestamp_s units, so the same code covers 1.5x more frames in the new cohort.
        env POSTHOC_PUPIL_TIME (new cohort only):
          'prev_frames' (default) PupilTimestamp_s x 60/40 = the previous cohort's convention: every window covers
                        the same frames (= the same real time) as in the previous cohort's analysis
          'cam'         CamTime_rel_s (real seconds)       'raw'  PupilTimestamp_s unchanged
        The previous cohort (POSTHOC_COHORT=prev) always uses 'raw' (= the original).
"""
import csv
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent                    # ...\tools\posthoc\port_py\D
PROJECT = HERE.parents[3]                                 # <PROJECT_ROOT>
POSTHOC = PROJECT / "analysis" / "posthoc" / "20261201"
FINAL_DIR = POSTHOC / "final"
MANIFEST = PROJECT / "cohort_manifest.csv"
WHOLE_EYE_NEW = ("9669_black", "9670_black")             # PORT_RULES 2d: eye damage -> never in pupil analyses
NEW_MICE = ("9669_black", "9669_green1", "9669_green2", "9669_white",
            "9670_black", "9670_green1", "9670_green2", "9670_white")

COHORT = (os.environ.get("POSTHOC_COHORT") or "new").strip().lower()
assert COHORT in ("new", "prev"), f"POSTHOC_COHORT must be 'new' or 'prev', not {COHORT!r}"

_default_feat = FINAL_DIR / "work_run_032" / "figs" / "modules_5_to_11" / "stats" / "features_day_level.csv"
if os.environ.get("POSTHOC_FEATURES_CSV"):
    FEATURES_CSV = Path(os.environ["POSTHOC_FEATURES_CSV"])
elif os.environ.get("POSTHOC_RUNDIR"):
    FEATURES_CSV = Path(os.environ["POSTHOC_RUNDIR"]) / "figs" / "modules_5_to_11" / "stats" / "features_day_level.csv"
else:
    FEATURES_CSV = _default_feat
RUN_DIR = FEATURES_CSV.parents[3]                         # <run>\figs\modules_5_to_11\stats\features_day_level.csv
LONG_CSV = Path(os.environ.get("POSTHOC_LONG_CSV") or RUN_DIR / "ALL_mice_longitudinal.csv")

if COHORT == "prev" and not os.environ.get("POSTHOC_PYD_OUT"):
    raise SystemExit("POSTHOC_COHORT=prev needs an explicit POSTHOC_PYD_OUT (never the new cohort's PYD output)")
OUT_ROOT = Path(os.environ.get("POSTHOC_PYD_OUT") or POSTHOC / "PYD")
OUTPUT = OUT_ROOT / "output"                              # = python\autoresearch\output in the original
DATA = OUT_ROOT / "data"

_ORIGINALS = [Path(r"<DRIVE_C>:\Data\prev_cohort_reference"), PROJECT / "tools" / "opioidaddiction-matlab",
              Path(r"<DRIVE_C>:\Data\PrevCohort_Dec2025_0910_0911_6099_6100")]


def _inside(p, folder):
    try:
        Path(p).resolve().relative_to(Path(folder).resolve())
        return True
    except ValueError:
        return False


for _bad in [FINAL_DIR, PROJECT / "step02_base", PROJECT / "analysis" / "days"] + _ORIGINALS:
    assert not _inside(OUT_ROOT, _bad), f"will not write inside {_bad}: {OUT_ROOT}"
assert "onedrive" not in str(OUT_ROOT).lower(), f"never write to OneDrive: {OUT_ROOT}"
assert "step02_base" not in str(FEATURES_CSV).lower() and "step02_base" not in str(LONG_CSV).lower(), \
    "never read step02_base directly (use the post-hoc work copy)"
for _d in (OUTPUT, DATA):
    _d.mkdir(parents=True, exist_ok=True)


def manifest_groups():
    """{mouse_key: 'Active' | 'Passive'} from cohort_manifest.csv (8 mice, 4 Active)."""
    with open(MANIFEST, encoding="utf-8", newline="") as f:
        g = {r["mouse_key"].strip(): r["group"].strip() for r in csv.DictReader(f)}
    assert sorted(g) == sorted(NEW_MICE), g
    assert sum(v == "Active" for v in g.values()) == 4 and sum(v == "Passive" for v in g.values()) == 4, g
    return g


GROUP_OF = manifest_groups() if COHORT == "new" else None
WHOLE_EYE = WHOLE_EYE_NEW if COHORT == "new" else ()


def check_groups(df, what="features_day_level.csv"):
    """new cohort: the file's mice and Group column must be the manifest's (else stop)."""
    if COHORT != "new":
        return
    g = df.groupby(df["mouse_key"].astype(str))["Group"].first().astype(str).to_dict()
    assert g == GROUP_OF, f"{what}: groups {g} differ from cohort_manifest.csv {GROUP_OF}"


# P09 (binding user rule 2026-12-01): Passive group, days 6-10 = intraoral replay -> every lick-derived value NaN.
# Rewards / deliveries stay. PR (RequirementLast) and its day-to-day / per-minute versions = NaN (as before).
# Requirement_cum (running total of the mouse's OWN PR days, carried unchanged over days 6-10; no replay data)
# stays, as in the previous cohort's file (N13 tests it explicitly).
P09_PREFIXES = ("lick_", "bout_")
P09_PR_COLS = ("RequirementLast", "Requirement_speed_per_day", "Requirement_speed_per_min")


def p09_mask_features(df, groups=None):
    """Return a copy with the P09 cells NaN. groups: per-row 'Active'/'Passive' (default: df['Group'])."""
    df = df.copy()
    g = (df["Group"] if groups is None else groups).astype(str)
    rows = (g == "Passive").values & df["day_index"].astype(int).between(6, 10).values
    cols = [c for c in df.columns if c.startswith(P09_PREFIXES) or c in P09_PR_COLS]
    df.loc[rows, cols] = np.nan
    return df, int(rows.sum()), cols


# ------------------------------------------------------------------ longitudinal cache (pupil scripts)
LONG_COLS = ["mouse_key", "day_index", "session_idx", "isPassive", "PupilTimestamp_s", "Diameter_px",
             "Lick_TTL", "Injector_TTL", "CamTime_rel_s"]


def long_cache_path():
    st = LONG_CSV.stat()
    return DATA / f"long_{RUN_DIR.name}_{st.st_size}_{int(st.st_mtime)}.pkl"


def load_long():
    """The needed columns of ALL_mice_longitudinal.csv, in file order (read once, then from the cache)."""
    import pandas as pd
    p = long_cache_path()
    if p.exists():
        return pd.read_pickle(p)
    print(f"  [cache] reading {LONG_CSV} once (usecols {LONG_COLS}) ...", flush=True)
    df = pd.read_csv(LONG_CSV, usecols=LONG_COLS, low_memory=False)
    df["mouse_key"] = df["mouse_key"].astype(str)
    df.to_pickle(p)
    print(f"  [cache] {len(df):,} rows -> {p}", flush=True)
    return df


PUPIL_TIME = (os.environ.get("POSTHOC_PUPIL_TIME") or "prev_frames").strip().lower() if COHORT == "new" else "raw"
assert PUPIL_TIME in ("prev_frames", "cam", "raw"), f"POSTHOC_PUPIL_TIME: {PUPIL_TIME!r}"
NEW_TO_PREV_FRAMES = 60.0 / 40.0          # new PupilTimestamp_s (1/60 s per frame) -> previous convention (1/40 s)


def iter_long_chunks(cols, chunksize):
    """Same row blocks as pd.read_csv(LONG_CSV, usecols=cols, chunksize=chunksize) in the original.
    'PupilTimestamp_s' in a chunk is the configured pupil time base (PUPIL_TIME; see the module notes)."""
    df = load_long()
    for i in range(0, len(df), chunksize):
        ch = df.iloc[i:i + chunksize]
        out = ch[cols].copy()
        if "PupilTimestamp_s" in cols and PUPIL_TIME == "prev_frames":
            out["PupilTimestamp_s"] = ch["PupilTimestamp_s"].values * NEW_TO_PREV_FRAMES
        elif "PupilTimestamp_s" in cols and PUPIL_TIME == "cam":
            out["PupilTimestamp_s"] = ch["CamTime_rel_s"].values
        yield out


def describe():
    return (f"cohort={COHORT}; features={FEATURES_CSV}; long={LONG_CSV}; out={OUT_ROOT}; "
            f"whole-eye excluded={list(WHOLE_EYE)}; pupil time base={PUPIL_TIME}")
