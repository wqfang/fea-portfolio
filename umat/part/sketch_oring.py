"""Illustrations of the O-ring model (Step 2.3).

    uv run part/sketch_oring.py

Writes to figures/
    oring_problem.png    the seal, the squeezed cross-section and the quarter model
                         (mesh, boundary conditions, contact surfaces)
    oring_deformed.png   the deformed cord at 25% squeeze from the CalculiX results:
                         Mises stress, and hydrostatic pressure with CPE8R and CPE4
                         (volumetric locking)
Needs the CalculiX results of part/oring.py (the .frd files in runs/oring/).
"""
from __future__ import annotations

import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, Polygon, Rectangle  # noqa: E402

import oring as orr  # noqa: E402
from frd2vtu import read_frd  # noqa: E402

OUT = orr.ROOT / "figures"
RUB, RUB_EDGE = "#c9d9ee", "#2f5f98"
STEEL, STEEL_EDGE = "#d4d4d4", "#6b6b6b"
INK, MUTED, HOT = "#222222", "#6b6b6b", "#c0392b"


def _outline(case: dict, disp: dict | None = None) -> np.ndarray:
    """Deformed arc of the quarter model mirrored to the whole cross-section (closed)."""
    pts = []
    for n in case["arc"]:                              # from the top (x = 0) round to y = 0
        x, y = case["xy"][n]
        if disp:
            x, y = x + disp[n][0], y + disp[n][1]
        pts.append((x, y))
    q = np.array(pts)
    q = np.vstack([q, q[::-1][1:] * [1, -1]])              # right half: top -> bottom
    return np.vstack([q, q[::-1][1:-1] * [-1, 1]])         # left half


def _polys(case: dict, xy: dict, order: int) -> list[np.ndarray]:
    seq = [0, 4, 1, 5, 2, 6, 3, 7] if order == 2 else [0, 1, 2, 3]
    return [np.array([xy[e[k]] for k in seq]) for e in case["rubber"]]


def _state(job: str, t: float):
    nodes, _, res = read_frd(orr.RUN / f"{job}.frd")
    pick = lambda name: min(((tt, d) for nm, _, d, tt in res if nm == name), key=lambda b: abs(b[0] - t))[1]
    return pick("DISP"), pick("STRESS"), pick("CONTACT")


def _mises(s) -> float:
    sx, sy, sz, txy = s[0], s[1], s[2], s[3]
    return math.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3 * txy ** 2)


def _note(ax, xy, xytext, text, color=INK, ha="left", fs=8):
    ax.annotate(text, xy, xytext=xytext, fontsize=fs, color=color, ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color=color, shrinkA=0, shrinkB=2))


def _dim(ax, p0, p1, text, off=(0, 0), **kw):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="<->", mutation_scale=8, lw=0.8, color=INK))
    ax.annotate(text, ((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2), xytext=off, textcoords="offset points",
                ha="center", va="center", fontsize=8, color=INK, **kw)


# ----------------------------------------------------------------------------- problem

def problem() -> None:
    fig, ax = plt.subplots(1, 3, figsize=(15, 5.2), gridspec_kw=dict(width_ratios=[1.05, 1.1, 1.0]))

    # (a) the seal: a ring between two flanges, cut to show the cord
    a = ax[0]
    a.add_patch(Ellipse((0, 0.2), 9.6, 3.6, fc=STEEL, ec=STEEL_EDGE, lw=0.8, alpha=0.6))
    a.add_patch(Ellipse((0, 0), 7.4, 2.6, fc=RUB, ec=RUB_EDGE, lw=1.2))
    a.add_patch(Ellipse((0, 0), 6.2, 2.0, fc="white", ec=RUB_EDGE, lw=1.2))
    a.add_patch(Ellipse((0, 0), 6.2, 2.0, fc=STEEL, ec="none", alpha=0.35))
    a.add_patch(Circle((0, -1.15), 0.42, fc=RUB, ec=HOT, lw=1.4, zorder=5))
    a.plot([0, 0], [-1.15 - 0.42, -1.15 + 0.42], color=HOT, lw=0.6, ls=":", zorder=6)
    _note(a, (0.38, -1.35), (1.8, -2.4), "cut: the cord cross-section,\nd = 2 mm", color=HOT)
    _note(a, (-3.4, 0.4), (-4.6, 2.3), "O-ring between two flat plates\n(face seal, no groove walls)")
    _note(a, (2.9, 0.75), (3.2, 2.3), "ring diameter >> d:\nplane strain")
    a.set_title("(a) The seal", fontsize=10, loc="left")
    a.set_xlim(-5.6, 5.6)
    a.set_ylim(-3.0, 3.0)
    a.set_aspect("equal")
    a.axis("off")

    # (b) the cross-section squeezed 25%, deformed shape from the FE result
    a = ax[1]
    case = orr.build_mesh(16, 2)
    disp, _, _ = _state("umat_CPE8R_n16", orr.T_RAMP)
    und = _outline(case)
    dfm = _outline(case, disp)
    a.add_patch(Polygon(dfm, closed=True, fc=RUB, ec=RUB_EDGE, lw=1.4))
    a.plot(*np.vstack([und, und[:1]]).T, ls=(0, (3, 2)), color=RUB_EDGE, lw=0.9)
    top = orr.R - orr.DELTA
    a.add_patch(Rectangle((-1.8, top), 3.6, 0.35, fc=STEEL, ec=STEEL_EDGE, lw=0.8, hatch="////"))
    a.add_patch(Rectangle((-1.8, -top - 0.35), 3.6, 0.35, fc=STEEL, ec=STEEL_EDGE, lw=0.8, hatch="////"))
    for x in (-1.2, 0.0, 1.2):
        a.annotate("", (x, top + 0.38), (x, top + 0.8), arrowprops=dict(arrowstyle="-|>", lw=1.2, color=INK))
    a.text(0, top + 0.92, "plates squeeze the cord by 25% (0.5 mm)", ha="center", fontsize=8.5)
    a.plot([0, 0], [-1.6, 1.6], ls="-.", lw=0.8, color=MUTED)
    a.plot([-1.75, 1.75], [0, 0], ls="-.", lw=0.8, color=MUTED)
    q = dfm[:2 * len(case["arc"]) - 1]
    quarter = np.vstack([[0, 0], q[q[:, 1] >= -1e-9]])
    a.add_patch(Polygon(quarter, closed=True, fc="none", ec=RUB_EDGE, lw=0, hatch="\\\\\\\\", alpha=0.6))
    _dim(a, (-1.55, -1), (-1.55, 1), "d = 2 mm", off=(-14, 0), rotation=90)
    _dim(a, (1.55, -top), (1.55, top), "1.5 mm", off=(14, 0), rotation=90)
    _note(a, (0.55, 0.45), (1.0, -1.25), "quarter model\n(symmetry about\nboth axes)", color=RUB_EDGE)
    _note(a, (-0.6, top), (-1.5, -1.45), "frictionless contact;\nthe cord bulges sideways", ha="left")
    a.text(-1.75, 1.85, "undeformed: dashed", fontsize=7.5, color=MUTED)
    a.set_title("(b) Cross-section at 25% squeeze (deformed shape from the model)", fontsize=10, loc="left")
    a.set_xlim(-2.1, 2.1)
    a.set_ylim(-1.7, 2.0)
    a.set_aspect("equal")
    a.axis("off")

    # (c) quarter model: mesh, boundary conditions, contact
    a = ax[2]
    case = orr.build_mesh(8, 2)
    xy = case["xy"]
    a.add_collection(PolyCollection(_polys(case, xy, 2), fc=RUB, ec=RUB_EDGE, lw=0.5))
    plate = [np.array([xy[k] for k in e]) for e in case["plate"]]
    a.add_collection(PolyCollection(plate, fc=STEEL, ec=STEEL_EDGE, lw=0.6))
    arc = np.array([xy[n] for n in case["arc"]])
    a.plot(arc[:, 0], arc[:, 1], color=HOT, lw=2.2)
    a.plot([0, orr.PLATE_W], [orr.R, orr.R], color=HOT, lw=2.2, ls=(0, (2, 1.5)))
    for yv in np.linspace(0.05, 0.95, 7):
        a.plot(-0.05, yv, marker=">", ms=5, color=MUTED)
    for xv in np.linspace(0.05, 0.95, 7):
        a.plot(xv, -0.05, marker="^", ms=5, color=MUTED)
    for xv in np.linspace(0, orr.PLATE_W, 5):
        a.annotate("", (xv, orr.R + orr.PLATE_T + 0.02), (xv, orr.R + orr.PLATE_T + 0.22),
                   arrowprops=dict(arrowstyle="-|>", lw=1.0, color=INK))
    a.text(0.75, orr.R + orr.PLATE_T + 0.3, "plate top: u_y = -0.25 mm over 1 s, u_x = 0", ha="center",
           fontsize=8, va="bottom")
    a.text(-0.12, 0.5, "symmetry: u_x = 0", rotation=90, ha="right", va="center", fontsize=8, color=MUTED)
    a.text(0.5, -0.13, "symmetry: u_y = 0", ha="center", va="top", fontsize=8, color=MUTED)
    _note(a, (0.92, 0.38), (1.15, 0.55), "contact: cord arc (slave)\nand plate face (master),\n"
          "penalty 1e4 MPa/mm", color=HOT)
    _note(a, (0.25, 0.25), (1.15, 0.12), "O-grid: square core +\n2 blocks, 3 n^2 elements\n(level 8 shown: 192)")
    _note(a, (1.45, 1.1), (1.62, 0.95), "steel plate,\n6 elements")
    a.set_title("(c) Quarter model: mesh, boundary conditions, contact", fontsize=10, loc="left")
    a.set_xlim(-0.35, 2.15)
    a.set_ylim(-0.3, 1.85)
    a.set_aspect("equal")
    a.axis("off")
    fig.tight_layout()
    fig.savefig(OUT / "oring_problem.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------- deformed

def _field(case, disp, stress, order, fun):
    dxy = {n: (x + disp[n][0], y + disp[n][1]) for n, (x, y) in case["xy"].items() if n in disp}
    polys = _polys(case, dxy, order)
    vals = np.array([np.mean([fun(stress[n]) for n in e[:4]]) for e in case["rubber"]])
    return polys, vals, dxy


def _mirror(polys, vals):
    out_p, out_v = [], []
    for sx, sy in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
        out_p += [p * [sx, sy] for p in polys]
        out_v += list(vals)
    return out_p, np.array(out_v)


def deformed() -> None:
    fig, ax = plt.subplots(1, 3, figsize=(15, 5.0), gridspec_kw=dict(width_ratios=[1.35, 1, 1]))
    top = orr.R - orr.DELTA

    # (a) whole cross-section, Mises, CPE8R level 16
    a = ax[0]
    case = orr.build_mesh(16, 2)
    disp, stress, _ = _state("umat_CPE8R_n16", orr.T_RAMP)
    polys, vals, _ = _field(case, disp, stress, 2, _mises)
    P, V = _mirror(polys, vals)
    pc = PolyCollection(P, array=V, cmap="viridis", ec="face", lw=0.2)
    a.add_collection(pc)
    und = _outline(case)
    a.plot(*np.vstack([und, und[:1]]).T, ls=(0, (3, 2)), color=MUTED, lw=0.8)
    for y0 in (top, -top - 0.2):
        a.add_patch(Rectangle((-1.7, y0), 3.4, 0.2, fc=STEEL, ec=STEEL_EDGE, lw=0.6, hatch="////"))
    cb = fig.colorbar(pc, ax=a, fraction=0.04, pad=0.03, shrink=0.7)
    cb.set_label("Mises stress (MPa)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    a.set_title("(a) 25% squeeze: Mises stress, CPE8R level 16", fontsize=10, loc="left")
    a.text(-1.7, -1.05, "whole section, mirrored from the quarter model; undeformed dashed\n"
           "force 0.509 N/mm of cord, peak contact pressure 0.52 MPa", fontsize=7.5, color=MUTED, va="top")
    a.set_xlim(-1.75, 1.75)
    a.set_ylim(-1.4, 1.1)
    a.set_aspect("equal")
    a.axis("off")

    # (b), (c) hydrostatic pressure on the quarter, CPE8R vs CPE4 at level 8
    pres = lambda s: -(s[0] + s[1] + s[2]) / 3
    fields = []
    for job, et in (("umat_CPE8R_n8", "CPE8R"), ("umat_CPE4_n8", "CPE4")):
        order = orr.ORDER[et]
        case = orr.build_mesh(8, order)
        disp, stress, _ = _state(job, orr.T_RAMP)
        polys, vals, dxy = _field(case, disp, stress, order, pres)
        fields.append((et, case, polys, vals, dxy, order))
    vmax = max(np.abs(f[3]).max() for f in fields)
    for a, (et, case, polys, vals, dxy, order) in zip(ax[1:], fields):
        pc = PolyCollection(polys, array=vals, cmap="RdBu_r", ec="0.25", lw=0.25)
        pc.set_clim(-vmax, vmax)
        a.add_collection(pc)
        a.add_patch(Rectangle((0, top), 1.5, 0.12, fc=STEEL, ec=STEEL_EDGE, lw=0.6, hatch="////"))
        f = orr.ccx_force_history(orr.RUN / f"{case_name(et)}.inp")[-1][1]
        a.set_title(f"({'b' if et == 'CPE8R' else 'c'}) Pressure -tr(sigma)/3, {et}, level 8", fontsize=10,
                    loc="left")
        a.text(0.0, -0.12, f"force {f:.3f} N/mm" + ("  (converged 0.509)" if et == "CPE8R" else
                                                    "  (+20%: volumetric locking)"),
               fontsize=8, color=INK if et == "CPE8R" else HOT, va="top")
        a.set_xlim(-0.05, 1.45)
        a.set_ylim(-0.25, 0.95)
        a.set_aspect("equal")
        a.axis("off")
    cb = fig.colorbar(pc, ax=ax[1:], fraction=0.03, pad=0.02, shrink=0.7)
    cb.set_label("pressure (MPa), element average; same scale", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    fig.savefig(OUT / "oring_deformed.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def case_name(et: str) -> str:
    return f"umat_{et}_n8"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    problem()
    deformed()
    print(f"Wrote {OUT}/oring_problem.png, oring_deformed.png")


if __name__ == "__main__":
    main()
