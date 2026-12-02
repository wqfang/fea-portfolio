"""Revolve an axisymmetric (r, y) quad mesh into a 3D wedge of angle THETA for CalculiX.

Why: CalculiX (2.21 and 2.23) mishandles dynamics with axisymmetric CAX elements (initial
velocities are ignored, reported velocities are zero, and a body under a uniform
body force moves about 1.9x too far; see README). Solid elements behave correctly.

The wedge spans angle theta about the y axis, one element thick in the hoop
direction. All off-axis nodes get a cylindrical *TRANSFORM and their hoop
displacement is fixed, which makes the 3D model exactly axisymmetric. Nodes on
the axis are shared by both wedge faces (collapsed elements) and are held in x
and z.

Node numbering: 2D node n -> n on the theta = 0 face, n + OFF on the theta face,
n + 2 OFF on the mid-plane (quadratic elements only); axis nodes keep id n.
Element faces: 2D edge k (corner k to k+1) becomes hex face S(k+2).
"""
from __future__ import annotations

import math

HEX = {1: "C3D8", 2: "C3D20"}


def revolve(xy: dict[int, tuple[float, float]], elems: list[list[int]], order: int,
            theta_deg: float) -> tuple[dict[int, tuple[float, float, float]], list[list[int]], int]:
    th = math.radians(theta_deg)
    off = 10 ** len(str(max(xy)))           # readable offsets: 1000, 10000, ...
    on_axis = {n for n, (r, _) in xy.items() if abs(r) < 1e-12}

    def pid(n: int, plane: int) -> int:     # plane 0: theta = 0, 1: theta, 2: theta / 2
        return n if (plane == 0 or n in on_axis) else n + plane * off

    nodes: dict[int, tuple[float, float, float]] = {}
    for n, (r, y) in xy.items():
        nodes[n] = (r, y, 0.0)
        if n not in on_axis:
            nodes[n + off] = (r * math.cos(th), y, r * math.sin(th))
    hexes = []
    for c in elems:
        corners = c[:4]
        h = [pid(n, 0) for n in corners] + [pid(n, 1) for n in corners]
        if order == 2:
            mids = c[4:8]
            h += [pid(n, 0) for n in mids] + [pid(n, 1) for n in mids] + [pid(n, 2) for n in corners]
            for n in corners:
                if n not in on_axis:
                    r, y = xy[n]
                    nodes[n + 2 * off] = (r * math.cos(th / 2), y, r * math.sin(th / 2))
        hexes.append(h)
    return nodes, hexes, off


def wedge_blocks(nodes: dict, on_axis_ids: list[int], tol: float = 1e-12) -> list[str]:
    """Deck lines: cylindrical transform on off-axis nodes, hoop and axis constraints."""
    axis = set(on_axis_ids)
    off_axis = [n for n in nodes if n not in axis]
    lines = ["*NSET, NSET=NOFFAXIS"] + _chunks(off_axis)
    lines += ["*NSET, NSET=NONAXIS"] + _chunks(sorted(axis))
    # local 1 = radial, 2 = hoop, 3 = axial (axis through (0,0,0) and (0,1,0))
    lines += ["*TRANSFORM, NSET=NOFFAXIS, TYPE=C", "0., 0., 0., 0., 1., 0."]
    return lines


def _chunks(ids, k: int = 10) -> list[str]:
    ids = list(ids)
    return [", ".join(map(str, ids[i:i + k])) for i in range(0, len(ids), k)]
