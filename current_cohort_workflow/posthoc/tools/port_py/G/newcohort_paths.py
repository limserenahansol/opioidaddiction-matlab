# PORT_SOURCE: tools\posthoc\port_py\BC\drug_filter_model\newcohort_paths.py (agent E's new file, not in PP) sha256=c4c2ee75655b0c41a39cc0219740f8e9c69b034dc5db9ee66207c17c6d013920 (copied 2026-12-02 by agent G; BC unchanged)
# PORT 2026-12-02 (agent G): inputs = the FINAL B0 events cache of agent E (read only); outputs = analysis\posthoc\20261201\FXD only
r"""newcohort_paths.py (agent G copy) - where G's drug-filter extensions (D01-D05) read and write.

Input   env G_EVENTS, else analysis\posthoc\20261201\final\PYB\data\events_work_run_032.pkl = agent E's B0 cache of the
        FINAL work run (final\work_run_032 = copy of the routine's Step 02 run_032, days 1-18): lick / reward onsets per
        session; P09 applied there (Passive days 6-10 have no lick onsets). Read only.
Output  analysis\posthoc\20261201\FXD (D01..D05, D_common). DX = FXD\D_common is only where story_model.py would look for
        its tuned simulator parameters (never written by G; the pause GLM does not use them).
Groups  cohort_manifest.csv column 'group' (Active = 9669_black, 9669_green2, 9670_green2, 9670_white).
"""
import csv
import os
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[4]          # <PROJECT_ROOT> (..\tools\posthoc\port_py\G)
POSTHOC = PROJECT / "analysis" / "posthoc" / "20261201"
EVENTS = Path(os.environ.get("G_EVENTS") or POSTHOC / "final" / "PYB" / "data" / "events_work_run_032.pkl")
OUT_ROOT = POSTHOC / "FXD"
DX = OUT_ROOT / "D_common"
MANIFEST = PROJECT / "cohort_manifest.csv"
assert EVENTS.exists(), EVENTS
assert "step02_base" not in str(EVENTS).lower()


def manifest_groups():
    """{mouse_key: 'Active' | 'Passive'} from cohort_manifest.csv (8 mice)."""
    with open(MANIFEST, encoding="utf-8", newline="") as f:
        g = {r["mouse_key"].strip(): r["group"].strip() for r in csv.DictReader(f)}
    assert len(g) == 8 and sorted(set(g.values())) == ["Active", "Passive"], g
    assert sum(v == "Active" for v in g.values()) == 4, g
    return g


def manifest_pairs():
    """{pair_id: {'Active': mouse_key, 'Passive': mouse_key}} from cohort_manifest.csv."""
    out = {}
    with open(MANIFEST, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            out.setdefault(r["pair_id"].strip(), {})[r["group"].strip()] = r["mouse_key"].strip()
    assert len(out) == 4 and all(len(v) == 2 for v in out.values()), out
    return out


GROUP_OF = manifest_groups()
