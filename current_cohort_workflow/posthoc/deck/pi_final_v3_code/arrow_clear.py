r"""arrow_clear.py - fix round 4 (2026-12-10): keep every annotation arrow of the PI deck figures clear of the data markers.

The re-checks found arrowheads that touched or covered data diamonds (slides 3, 4, 12; the same kind on 5, 8, 10, 11).
clear_arrow() measures, after the figure is drawn, the gap between the drawn arrow (shaft + head, its outline = the path
widened by half its line width) and the outline of every data marker of the same axes (diamond / square / circle, size
and edge width included), in points (1/72 in at figure size; the figures are placed at about 1.0 on the slides).
If the gap is below CLEAR_PT the arrow is shortened at its tip (shrinkB, so it keeps its direction and target) step by
step up to max_shrink_pt; then the gap must be >= CLEAR_PT (assert). Every checked arrow is logged (slide, arrow text,
gap, shrinkB) so the figure scripts can write the log next to their tables.
Used by figs_A.py (Part A) and figs_B.py (Part B). Pure geometry on the drawn figure: no data, no numbers.
"""
from __future__ import annotations

import math

import numpy as np

CLEAR_PT = 2.0          # minimum gap (points) between an arrow and any data marker
LOG: list = []


def _seg_point(p, a, b):
    ab = b - a
    den = float(np.dot(ab, ab))
    t = 0.0 if den < 1e-12 else min(1.0, max(0.0, float(np.dot(p - a, ab)) / den))
    return float(np.linalg.norm(p - (a + t * ab)))


def _cross(a, b, c, d):
    def ccw(x, y, z):
        return (z[1] - x[1]) * (y[0] - x[0]) - (y[1] - x[1]) * (z[0] - x[0])
    return ccw(a, b, c) * ccw(a, b, d) < 0 and ccw(c, d, a) * ccw(c, d, b) < 0


def _seg_seg(a, b, c, d):
    if _cross(a, b, c, d):
        return 0.0
    return min(_seg_point(a, c, d), _seg_point(b, c, d), _seg_point(c, a, b), _seg_point(d, a, b))


def _inside(p, poly):
    x, y = p
    inside = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / ((y2 - y1) or 1e-12) + x1:
            inside = not inside
    return inside


def _dist(P, closedP, Q):
    """distance between an arrow part P (closed polygon = head, open polyline = shaft) and a marker polygon Q"""
    if closedP and any(_inside(q, P) for q in Q):
        return 0.0
    if any(_inside(p, Q) for p in P):
        return 0.0
    segs = range(len(P)) if closedP else range(len(P) - 1)
    return min(_seg_seg(P[i], P[(i + 1) % len(P)], Q[j], Q[(j + 1) % len(Q)]) for i in segs for j in range(len(Q)))


def marker_outlines(ax):
    """outer outline (display px) of every drawn data marker of the axes: 'D' diamond, 's' square, 'o' circle"""
    dpi = ax.figure.dpi
    out = []
    for ln in ax.lines:
        mk = ln.get_marker()
        if mk not in ("D", "s", "o") or not ln.get_visible():
            continue
        xy = np.asarray(ln.get_xydata(), float)
        if xy.size == 0:
            continue
        w = ln.get_markersize() * dpi / 72.0
        e = ln.get_markeredgewidth() * dpi / 72.0 / 2.0
        for cx, cy in ln.get_transform().transform(xy):
            if not (np.isfinite(cx) and np.isfinite(cy)):
                continue
            if mk == "D":
                h = 0.7071 * w + e / math.sin(math.radians(45))
                q = [(cx, cy + h), (cx + h, cy), (cx, cy - h), (cx - h, cy)]
            elif mk == "s":
                h = 0.5 * w + e
                q = [(cx - h, cy - h), (cx + h, cy - h), (cx + h, cy + h), (cx - h, cy + h)]
            else:
                r = 0.5 * w + e
                q = [(cx + r * math.cos(t), cy + r * math.sin(t)) for t in np.linspace(0, 2 * math.pi, 24, endpoint=False)]
            out.append(np.asarray(q, float))
    return out


def gap_pt(ax, ann):
    """gap (points) between the drawn arrow of annotation ann and the nearest data marker of ax (1e9 = no marker)"""
    paths, _ = ann.arrow_patch._get_path_in_displaycoord()
    if not isinstance(paths, (list, tuple)):
        paths = [paths]
    dpi = ax.figure.dpi
    half_lw = ann.arrow_patch.get_linewidth() * dpi / 72.0 / 2.0
    parts = []
    for p in paths:
        for poly in p.to_polygons(closed_only=False):
            poly = np.asarray(poly, float)
            if len(poly) >= 2:
                parts.append((poly, len(poly) > 2 and np.allclose(poly[0], poly[-1])))
    best = 1e9
    for q in marker_outlines(ax):
        for poly, closed in parts:
            best = min(best, _dist(list(poly), closed, list(q)) - half_lw)
    return best * 72.0 / dpi if best < 1e8 else 1e9


def clear_arrow(ax, ann, slide, min_pt=CLEAR_PT, max_shrink_pt=0.0, step_pt=1.0):
    """assert the arrow of ann keeps >= min_pt from every data marker of ax; with max_shrink_pt > 0 the arrow may first
    be shortened at its tip (shrinkB, same direction and target) until it does. Returns the gap (points)."""
    fig = ax.figure
    fig.canvas.draw()
    g = gap_pt(ax, ann)
    while g < min_pt and ann.arrow_patch.shrinkB + step_pt <= max_shrink_pt + 1e-9:
        ann.arrow_patch.shrinkB += step_pt
        fig.canvas.draw()
        g = gap_pt(ax, ann)
    LOG.append(dict(slide=slide, arrow=" ".join(ann.get_text().split())[:60] or "(second arrow of the label)",
                    gap_pt=round(g, 2) if g < 1e8 else None, shrinkB_pt=round(float(ann.arrow_patch.shrinkB), 1),
                    min_pt=min_pt))
    assert g >= min_pt, f"{slide}: arrow '{ann.get_text()[:40]}' {g:.2f} pt from a data marker (< {min_pt} pt)"
    return g


def box_gap_pt(ax, ann):
    """round 5 (12-10): gap (points) between the drawn label box of annotation ann (its outer rectangle incl. the box pad
    and half its edge line) and the nearest data marker of ax (1e9 = no marker)"""
    fig = ax.figure
    fig.canvas.draw()
    bp = ann.get_bbox_patch()
    bb = bp.get_window_extent()
    half_lw = bp.get_linewidth() * fig.dpi / 72.0 / 2.0
    rect = [np.array(p, float) for p in ((bb.x0, bb.y0), (bb.x1, bb.y0), (bb.x1, bb.y1), (bb.x0, bb.y1))]
    best = 1e9
    for q in marker_outlines(ax):
        best = min(best, _dist(rect, True, list(q)) - half_lw)
    return best * 72.0 / fig.dpi if best < 1e8 else 1e9
