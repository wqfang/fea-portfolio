"""Illustration of the four single-element loading cases used to verify the UMATs.

    uv run tests/sketch_loading_cases.py      ->  figures/loading_cases.png

Each case is a homogeneous deformation of a unit cube, drawn exactly (cabinet projection):
the undeformed cube dashed, the deformed one shaded, with the prescribed displacements and
the supports. Values are those of Step 2.1 (the lateral stretches are the exact free
stretches for C10 = 0.5 MPa, D1 = 0.02 /MPa).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Polygon  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FILL, EDGE = "#c9d9ee", "#2f5f98"
LOAD = "#c0392b"

X = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
              [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float)
FACES = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [0, 4, 7, 3], [1, 2, 6, 5]]  # outward CCW


def proj(P: np.ndarray) -> np.ndarray:
    """Cabinet projection: x right, y up, z (towards the viewer) drawn down-left at half scale."""
    P = np.atleast_2d(P)
    c = 0.5 * np.cos(np.radians(35))
    s = 0.5 * np.sin(np.radians(35))
    return np.c_[P[:, 0] - c * P[:, 2], P[:, 1] - s * P[:, 2]]


def _area(q: np.ndarray) -> float:
    x, y = q[:, 0], q[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def cube(ax, F: np.ndarray, fill=FILL, edge=EDGE, alpha=1.0, dashed=False, z=2) -> None:
    x = proj(X @ F.T)
    for f in FACES:
        q = x[f]
        front = _area(q) > 0
        if dashed:
            ax.add_patch(Polygon(q, closed=True, fill=False, ec="0.55", lw=0.9, ls=(0, (3, 2)), zorder=z))
        elif front:
            ax.add_patch(Polygon(q, closed=True, fc=fill, ec=edge, lw=1.3, alpha=alpha, zorder=z + 1))
        else:
            ax.add_patch(Polygon(q, closed=True, fill=False, ec=edge, lw=0.6, ls=(0, (2, 2)), alpha=0.6, zorder=z))


def arrow(ax, p0, p1, color=LOAD, lw=1.8, ms=13, z=6, **kw) -> None:
    a, b = proj(np.array(p0))[0], proj(np.array(p1))[0]
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=ms, color=color, lw=lw, zorder=z, **kw))


def roller(ax, p, normal: str) -> None:
    """Small symmetry-support mark (triangle on a line) at point p, facing along -normal."""
    q = proj(np.array(p))[0]
    h = 0.07
    if normal == "x":
        tri = [q, q + [-h, 0.55 * h], q + [-h, -0.55 * h]]
        ax.plot([q[0] - 1.35 * h] * 2, [q[1] - 0.7 * h, q[1] + 0.7 * h], color="k", lw=0.9, zorder=7)
    else:
        tri = [q, q + [0.55 * h, -h], q + [-0.55 * h, -h]]
        ax.plot([q[0] - 0.7 * h, q[0] + 0.7 * h], [q[1] - 1.35 * h] * 2, color="k", lw=0.9, zorder=7)
    ax.add_patch(Polygon(tri, closed=True, fc="white", ec="k", lw=0.9, zorder=7))


def axes_triad(ax, o=(-0.45, 1.55)) -> None:
    o = np.array(o)
    for v, lab in (((0.3, 0, 0), "$X_1$"), ((0, 0.3, 0), "$X_2$"), ((0, 0, 0.45), "$X_3$")):
        d = proj(np.array(v))[0]
        ax.add_patch(FancyArrowPatch(o, o + d, arrowstyle="-|>", mutation_scale=8, color="0.3", lw=0.9))
        ax.text(*(o + 1.25 * d + [0.0, 0.01]), lab, fontsize=8, color="0.3", ha="center", va="center")


def rot(deg: float) -> np.ndarray:
    t = np.radians(deg)
    return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])


def main() -> None:
    fig, axs = plt.subplots(1, 4, figsize=(17, 5.0))
    lu, lb = 0.711136, 0.450377                          # exact free stretches (Step 2.1)
    # 1. uniaxial tension
    a = axs[0]
    F = np.diag([2.0, lu, lu])
    cube(a, np.eye(3), dashed=True)
    cube(a, F)
    for y, z in ((0.2, 0.2), (0.2, 0.55), (0.5, 0.2), (0.5, 0.55)):
        arrow(a, (2.0, y * lu / 0.7, z * lu / 0.7), (2.42, y * lu / 0.7, z * lu / 0.7), lw=1.3, ms=10)
    for y in (0.15, 0.55):
        roller(a, (0, y * lu, 1.0), "x")
    roller(a, (1.2, 0, 1.0), "y")
    a.text(2.35, 0.95, "$u_1 = 1$\non the face\n$X_1 = 1$", color=LOAD, fontsize=9, va="bottom")
    a.set_title("1. Uniaxial tension, $\\lambda = 2$", fontsize=11)
    a.text(0.0, -0.62, "$\\mathbf{F} = \\mathrm{diag}(2,\\ \\lambda_t,\\ \\lambda_t)$, lateral faces free\n"
           "exact: $\\lambda_t = 0.7111$, $\\sigma_{11} = 3.429$ MPa", fontsize=9, va="top")
    # 2. equibiaxial tension
    a = axs[1]
    F = np.diag([1.5, 1.5, lb])
    cube(a, np.eye(3), dashed=True)
    cube(a, F)
    for y in (0.4, 1.0):
        arrow(a, (1.5, y, 0.5 * lb), (1.88, y, 0.5 * lb), lw=1.3, ms=10)
    for x in (0.4, 1.0):
        arrow(a, (x, 1.5, 0.5 * lb), (x, 1.88, 0.5 * lb), lw=1.3, ms=10)
    for y in (0.3, 1.1):
        roller(a, (0, y, 1.0), "x")
    for x in (0.3, 1.1):
        roller(a, (x, 0, 1.0), "y")
    a.text(1.62, 1.75, "$u_1 = u_2 = 0.5$", color=LOAD, fontsize=9)
    a.set_title("2. Equibiaxial tension, $\\lambda = 1.5$", fontsize=11)
    a.text(0.0, -0.62, "$\\mathbf{F} = \\mathrm{diag}(1.5,\\ 1.5,\\ \\lambda_t)$, thickness free\n"
           "exact: $\\lambda_t = 0.4504$, $\\sigma_{11} = 2.002$ MPa", fontsize=9, va="top")
    # 3. simple shear
    a = axs[2]
    F = np.array([[1, 1.0, 0], [0, 1, 0], [0, 0, 1]])
    cube(a, np.eye(3), dashed=True)
    cube(a, F)
    arrow(a, (0.25, 1.0, 0.5), (1.15, 1.0, 0.5))
    a.text(0.25, 1.32, "$u_1 = \\gamma X_2$ at every node", color=LOAD, fontsize=9)
    q0, q1 = proj(np.array([0, 0, 1.0]))[0], proj(np.array([1.0, 0, 0]))[0]
    a.plot([q0[0] - 0.1, q1[0] + 0.15], [q0[1] - 0.03] * 2, color="k", lw=1.0)
    a.fill_between([q0[0] - 0.1, q1[0] + 0.15], q0[1] - 0.09, q0[1] - 0.03, color="none", hatch="////", ec="0.4", lw=0)
    a.text(1.62, 0.45, "$\\gamma = 1$", fontsize=10)
    a.set_title("3. Simple shear, $\\gamma = 1$", fontsize=11)
    a.text(0.0, -0.62, "$\\mathbf{F} = \\mathbf{I} + \\gamma\\,\\mathbf{e}_1 \\otimes \\mathbf{e}_2$, every node prescribed\n"
           "exact: $\\sigma_{12} = 1.000$, $\\sigma_{11} = 0.667$ MPa", fontsize=9, va="top")
    # 4. stretch, then rigid rotation by 90 degrees about X3
    a = axs[3]
    U = np.diag([1.5, 1, 1])
    cube(a, np.eye(3), dashed=True)
    cube(a, U, fill="#e8eef6", edge="#8aa5c8", alpha=0.85, z=1)
    cube(a, rot(90) @ U)
    arrow(a, (1.5, 0.5, 0.5), (1.55, 1.35, 0.5), color="0.35", lw=1.2, ms=10,
          connectionstyle="arc3,rad=0.35", ls="--")
    a.text(1.05, 1.62, "rotated $90^\\circ$\nabout $X_3$", fontsize=9, color="0.3")
    a.text(1.62, 0.15, "1: stretch\n$1.5$ along $X_1$", fontsize=9, color="#5c7fae")
    a.text(-1.32, 0.55, "2: final", fontsize=9, color=EDGE)
    a.set_title("4. Stretch $1.5$, then rotation $90^\\circ$", fontsize=11)
    a.text(-1.0, -0.62, "$\\mathbf{F} = \\mathbf{R}\\,\\mathrm{diag}(1.5,\\ 1,\\ 1)$, every node prescribed\n"
           "exact: stretch stress turns into $\\sigma_{22} = 50.42$ MPa", fontsize=9, va="top")
    for a in axs:
        a.set_aspect("equal")
        a.axis("off")
    for a in axs[:3]:
        a.set_xlim(-0.9, 2.75)
        a.set_ylim(-1.05, 2.15)
        axes_triad(a)
    axs[3].set_xlim(-1.75, 2.0)
    axs[3].set_ylim(-1.05, 2.15)
    axes_triad(axs[3], o=(-1.65, 1.55))
    fig.suptitle("Single-element loading cases (unit cube, homogeneous deformation): undeformed dashed, "
                 "deformed shaded; $C_{10} = 0.5$ MPa, $D_1 = 0.02$ /MPa", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out = ROOT / "figures" / "loading_cases.png"
    fig.savefig(out, dpi=140, bbox_inches="tight", pad_inches=0.15)
    print(out)


if __name__ == "__main__":
    main()
