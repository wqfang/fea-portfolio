"""Model figure for the README: the hook mesh, the pin's path, and the filleted head.

Usage (from snapfit/):  uv run sketch_snapfit.py   ->  figures/model.png
"""
from __future__ import annotations

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

import snapfit as sf

HERE = Path(__file__).resolve().parent


def draw_mesh(ax, m: dict, lw: float) -> None:
    xyz = m["xyz"]
    for conn, col in ((m["beam"], "0.45"), (m["head"], "0.2")):
        for c in conn:
            q = [xyz[n] for n in c[:4]] + [xyz[c[0]]]
            ax.plot([p[0] for p in q], [p[1] for p in q], color=col, lw=lw)


def main() -> None:
    d, ms = sf.Design(), sf.Mesh()
    m = sf.build(d, ms)
    fig, ax = plt.subplots(2, 1, figsize=(11, 6.2), gridspec_kw={"height_ratios": [1, 1.5]})
    # whole hook
    a = ax[0]
    draw_mesh(a, m, 0.25)
    a.plot([0, 0], [-0.4, d.h0 + 0.4], color="k", lw=2.5)
    for y in (-0.3, 0.2, 0.7, 1.2, 1.7):
        a.plot([-0.35, 0], [y - 0.25, y], color="k", lw=0.8)
    xp0, yp = m["xp0"], m["yp"]
    for x, ls in ((xp0, "-"), (m["x_end"], "--")):
        a.add_patch(Circle((x, yp), d.r, fill=False, color="C3", lw=1.2, ls=ls))
    a.add_patch(FancyArrowPatch((xp0 - 0.2, yp + 1.0), (m["x_end"] + 0.2, yp + 1.0),
                                arrowstyle="-|>", mutation_scale=12, color="C3"))
    a.text(0.5 * (xp0 + m["x_end"]), yp + 1.15, "1: insert", color="C3", ha="center", fontsize=9)
    a.add_patch(FancyArrowPatch((m["x_end"] + 0.2, yp + 1.75), (xp0 - 0.2, yp + 1.75),
                                arrowstyle="-|>", mutation_scale=12, color="C1"))
    a.text(0.5 * (xp0 + m["x_end"]), yp + 1.9, "2: retract", color="C1", ha="center", fontsize=9)
    a.annotate("", (0, -0.7), (d.L, -0.7), arrowprops=dict(arrowstyle="<->", lw=0.8))
    a.text(0.5 * d.L, -1.05, f"L = {d.L:g} mm", ha="center", fontsize=9)
    a.text(-0.6, 0.5 * d.h0, f"h = {d.h0:g}", ha="right", va="center", fontsize=9)
    a.text(1.0, d.h0 + 0.15, f"clamped root;  beam C3D8I, {ms.ny} elements through h;  width b = {d.b:g} mm", fontsize=8.5, color="0.3")
    a.set_aspect("equal")
    a.set_xlim(-1.5, d.L + d.c + 2.0)
    a.set_ylim(-1.3, yp + 2.3)
    a.axis("off")
    a.set_title("snap-fit hook (polycarbonate) and the mating edge (steel pin, r = 0.5 mm)", fontsize=10)
    # head zoom
    a = ax[1]
    draw_mesh(a, m, 0.4)
    a.add_patch(Circle((xp0, yp), d.r, fill=False, color="C3", lw=1.2))
    a.text(xp0, yp, "pin\n(slave)", ha="center", va="center", fontsize=8, color="C3")
    G = sf.head_grid(d, ms)
    for i0, j0, txt, dx, dy in ((len(G) - 1, -1, f"fillet rc = {d.rc:g}", 0.35, 0.3),
                                (0, -1, f"fillet rc = {d.rc:g}", -0.9, 0.3)):
        x, y = G[i0, j0]
        a.annotate(txt, (x, y), (x + dx, y + dy), fontsize=8.5, arrowprops=dict(arrowstyle="-", lw=0.6))
    ta, tr_ = math.tan(math.radians(d.alpha)), math.tan(math.radians(d.alpha_r))
    ramp_mid = (d.L + d.c - 0.5 * d.Y / ta, d.h1 + 0.5 * d.Y)
    ret_mid = (d.L + 0.5 * d.Y / tr_, d.h1 + 0.5 * d.Y)
    a.annotate(f"lead ramp, alpha = {d.alpha:g} deg", ramp_mid, (ramp_mid[0] + 0.1, d.h1 + 1.45), fontsize=8.5,
               ha="center", arrowprops=dict(arrowstyle="-", lw=0.6))
    a.annotate(f"retention face, alpha_r = {d.alpha_r:g} deg", ret_mid, (d.L - 0.9, d.h1 + 1.45), fontsize=8.5,
               ha="center", arrowprops=dict(arrowstyle="-", lw=0.6))
    a.text(d.L + d.Y / tr_ + 0.5 * d.f, d.h1 + d.Y + 0.08, f"crest f = {d.f:g}", fontsize=8.5,
           ha="center", va="bottom")
    a.annotate("", (d.L - 0.25, d.h1), (d.L - 0.25, d.h1 + d.Y), arrowprops=dict(arrowstyle="<->", lw=0.8))
    a.plot([d.L - 0.35, d.L + d.Y / tr_], [d.h1 + d.Y] * 2, color="0.5", lw=0.5, ls=":")
    a.text(d.L - 0.32, d.h1 + 0.5 * d.Y, f"undercut\nY = {d.Y:g}", fontsize=8.5, va="center", ha="right")
    a.set_title("head: C3D8, graded towards the fillets (0.02 to 0.1 mm), the master surface;  "
                "pin: steel ring driven through its inner nodes, the slave", fontsize=9, color="0.3")
    a.set_aspect("equal")
    a.set_xlim(d.L - 2.0, xp0 + 1.0)
    a.set_ylim(d.h1 - 0.5, d.h1 + 1.7)
    a.axis("off")
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "model.png", dpi=140)
    print(HERE / "figures" / "model.png")


if __name__ == "__main__":
    main()
