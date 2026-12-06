# PORT 2026-12-01: NEW file of the Python port (not in PP). Imported by every ported block-B / block-C script.
r"""newcohort_paths.py - where the ported drug-filter model (PP block B) and lab-feedback analyses (PP block C) read and
write for the NEW cohort (9669m / 9670f). Made 2026-12-01 (Claude); the PP originals are unchanged.

Input   env POSTHOC_RUNDIR, else analysis\posthoc\20261201\work_run_031 = the post-hoc WORK copy of the routine's
        Step 02 run (ALL_mice_longitudinal.csv: frame-sampled Lick_TTL / Injector_TTL, CamTime_rel_s ...).
        Never step02_base itself.
Output  env POSTHOC_PY_OUTROOT, else analysis\posthoc\20261201, with
          PYB\data\events_<run folder>.pkl   B0 cache (lick / reward onset times per session; was data_extract\run009_events.pkl)
          PYB\data_extract\                  the JSONs the original writes to drug_filter_model\data_extract\
          PYB\figs\  PYB\figs_v3\            the figures the original writes to figs\ and lab_meeting_2026OCT\figs_v3\
          PYC\  PYC\figs\                    what the original writes to feedback_20261111\ and feedback_20261111\figs\
Groups  cohort_manifest.csv column 'group' (Active = 9669_black, 9669_green2, 9670_green2, 9670_white; Passive = the
        other 4), not isPassive: in this cohort isPassive = 1 marks only the Passive group's replay sessions, days 6-10.
"""
import csv
import os
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[5]          # <PROJECT_ROOT> (..\tools\posthoc\port_py\BC\drug_filter_model)
RUN_DIR = Path(os.environ.get("POSTHOC_RUNDIR") or PROJECT / "analysis" / "posthoc" / "20261201" / "work_run_031")
CSV = RUN_DIR / "ALL_mice_longitudinal.csv"
OUT_ROOT = Path(os.environ.get("POSTHOC_PY_OUTROOT") or PROJECT / "analysis" / "posthoc" / "20261201")
OUT_B = OUT_ROOT / "PYB"
DATA_B = OUT_B / "data"
DX = OUT_B / "data_extract"
FIGS_B = OUT_B / "figs"
FIGS_V3 = OUT_B / "figs_v3"
OUT_C = OUT_ROOT / "PYC"
FIGS_C = OUT_C / "figs"
EVENTS = DATA_B / f"events_{RUN_DIR.name}.pkl"
MANIFEST = PROJECT / "cohort_manifest.csv"
assert "step02_base" not in str(RUN_DIR).lower(), f"never read step02_base directly: {RUN_DIR}"
for _d in (DATA_B, DX, FIGS_B, FIGS_V3, OUT_C, FIGS_C):
    _d.mkdir(parents=True, exist_ok=True)


def manifest_groups():
    """{mouse_key: 'Active' | 'Passive'} from cohort_manifest.csv (8 mice)."""
    with open(MANIFEST, encoding="utf-8", newline="") as f:
        g = {r["mouse_key"].strip(): r["group"].strip() for r in csv.DictReader(f)}
    assert len(g) == 8 and sorted(set(g.values())) == ["Active", "Passive"], g
    assert sum(v == "Active" for v in g.values()) == 4, g
    return g


GROUP_OF = manifest_groups()
