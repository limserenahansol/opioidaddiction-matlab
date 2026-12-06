# PORT 2026-12-02 (agent G): NEW helper (not in PP). Stamps G's copy of the agent-E port story_model.py; run once.
r"""_stamp_copy.py - replaces line 1 of G\story_model.py (a byte copy of BC\drug_filter_model\story_model.py) by a stamp
that names both sources and their sha256, and adds one PORT line. The code body stays identical to the BC port."""
import hashlib
from pathlib import Path

G = Path(__file__).resolve().parent
BC = G.parent / "BC" / "drug_filter_model"
src = BC / "story_model.py"
dst = G / "story_model.py"
sha_bc = hashlib.sha256(src.read_bytes()).hexdigest()
lines = src.read_text(encoding="utf-8").split("\n")
assert lines[0].startswith("# PORT_SOURCE: python\\autoresearch\\drug_filter_model\\story_model.py sha256=8ac496ab"), lines[0]
stamp = ("# PORT_SOURCE: python\\autoresearch\\drug_filter_model\\story_model.py "
         "sha256=8ac496aba310077a6a1ce42d79982bebfae4a7426cb3b5b4d613650a9580f9c6 (PP original unchanged); copied 2026-12-02 by "
         "agent G from the agent-E port tools\\posthoc\\port_py\\BC\\drug_filter_model\\story_model.py sha256=" + sha_bc +
         " (BC unchanged)")
note = ("# PORT 2026-12-02 (agent G): code identical to the BC port below; it imports G's newcohort_paths.py (same folder), "
        "which reads the final B0 events cache and writes nothing into PYB / PYC")
dst.write_text("\n".join([stamp, note] + lines[1:]), encoding="utf-8")
print("stamped", dst, "BC sha256", sha_bc)
