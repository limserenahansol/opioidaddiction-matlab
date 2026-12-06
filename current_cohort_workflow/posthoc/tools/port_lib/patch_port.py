"""patch_port.py - apply exact text replacements to a post-hoc PORT copy (never to an original) - 2026-12-01, Claude.

usage (from Python): patch(port_file, [(old, new), ...], notes=[...])
  * the file must be a port copy: line 1 = '% PORT_SOURCE: ...' stamp written by posthoc_guard.py port-copy
  * every 'old' must occur exactly once (else nothing is written)
  * a block comment listing the notes is inserted right after the stamp (once)
  * line endings of the file are kept
"""
from __future__ import annotations

from pathlib import Path

PORT = Path(__file__).resolve().parents[1] / "port"


def patch(port_file, pairs, notes=()):
    f = Path(port_file)
    assert PORT in f.resolve().parents, f"not inside {PORT}: {f}"
    raw = f.read_bytes()
    crlf = b"\r\n" in raw[:4096]
    s = raw.decode("utf-8", errors="strict").replace("\r\n", "\n")
    first, rest = s.split("\n", 1)
    assert first.startswith("% PORT_SOURCE:"), "line 1 is not the PORT_SOURCE stamp"
    for old, new in pairs:
        n = rest.count(old)
        assert n == 1, f"{f.name}: expected 1 match, found {n}: {old[:90]!r}"
        rest = rest.replace(old, new)
    if notes and "% PORT NOTES (2026-12-01" not in rest:
        block = ["% PORT NOTES (2026-12-01, Claude; the original is unchanged - every change is marked 'PORT 2026-12-01'):"]
        block += [f"%   - {n}" for n in notes]
        rest = "\n".join(block) + "\n" + rest
    out = first + "\n" + rest
    f.write_bytes((out.replace("\n", "\r\n") if crlf else out).encode("utf-8"))
    print(f"patched {f.name}: {len(pairs)} replacement(s)")
