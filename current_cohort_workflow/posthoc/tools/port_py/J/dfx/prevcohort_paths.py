# PORT 2026-12-02 (agent J): NEW helper, the previous-cohort counterpart of agent G's newcohort_paths.py
# (tools\posthoc\port_py\G\newcohort_paths.py sha256=50e582d60e5cca3253aac78fb6ea033659cf920dbd3557ed09b07cb54be2fc73,
# unchanged); same names (EVENTS, OUT_ROOT, DX, POSTHOC, GROUP_OF, manifest_pairs) so G's code runs unchanged.
r"""prevcohort_paths.py - where agent J's drug-filter runs (D01-D05) on the PREVIOUS cohort read and write.

Input   env J_EVENTS, else the portable package copy of run009_events.pkl (the previous pipeline's frame-sampled lick /
        reward onsets of run_009, the exact input of the published drug_filter.json / drug_filter_stats.json). Read only.
Output  env J_OUT_ROOT, else analysis\posthoc\20261201\PREV_new_methods (D01..D05, D_common). DX = PREV_new_methods\
        D_common only where story_model.py would look for tuned simulator parameters (never written; the pause GLM
        does not use them).
Groups  prev_cohort_mouse_day_table.csv 'group' (Active = 0910_black, 0911_red, 0911_white, 6099_black, 6099_orange,
        6100_black); story_model asserts they equal the original isPassive-on-days-6-10 rule.
Pairs   yoke families (prev_cohort_pairs.csv = Eli PairID 1-6): {pair_id: {'Active': mouse, 'Passive': [1 or 2 mice]}}.
"""
import os
import sys
from pathlib import Path

PROJECT = Path(r"<PROJECT_ROOT>")
POSTHOC = PROJECT / "analysis" / "posthoc" / "20261201"
PP_DF = Path(r"<DRIVE_C>:\Data\prev_cohort_reference\drive_zip\_unzipped_opioid_posthoc_portable_20261112"
             r"\opioid_posthoc_portable\python\autoresearch\drug_filter_model\data_extract")
EVENTS = Path(os.environ.get("J_EVENTS") or PP_DF / "run009_events.pkl")
PUBLISHED = PP_DF                                     # drug_filter.json / drug_filter_stats.json (published, read only)
OUT_ROOT = Path(os.environ.get("J_OUT_ROOT") or POSTHOC / "PREV_new_methods")
DX = POSTHOC / "PREV_new_methods" / "D_common"
assert EVENTS.exists(), EVENTS
for _p in (OUT_ROOT, DX):
    assert "OneDrive" not in str(_p) and "drive_zip" not in str(_p) and "step02_base" not in str(_p), _p

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prev_paths as PJ  # noqa: E402

_MAN = PJ.manifest()


def manifest_groups():
    """{mouse_key: 'Active' | 'Passive'} for the 14 previous-cohort mice."""
    g = dict(zip(_MAN.mouse_key, _MAN.group))
    assert len(g) == 14 and sum(v == "Active" for v in g.values()) == 6, g
    return g


def manifest_pairs():
    """{pair_id: {'Active': mouse_key, 'Passive': [mouse_key, ...]}} = the 6 yoke families."""
    out = {}
    for r in _MAN.itertuples():
        d = out.setdefault(str(r.pair_id), {"Active": None, "Passive": []})
        if r.group == "Active":
            d["Active"] = r.mouse_key
        else:
            d["Passive"].append(r.mouse_key)
    assert len(out) == 6 and all(v["Active"] and 1 <= len(v["Passive"]) <= 2 for v in out.values()), out
    return out


GROUP_OF = manifest_groups()
