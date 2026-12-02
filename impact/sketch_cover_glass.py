"""Illustrations for step 3.2/3.3: the problem, the model and the mechanism.

    uv run sketch_cover_glass.py

Writes to figures/
    cover_glass_problem.png    section and plan of the drop set-up, detail of the glass
                               edge pivoting on the adhesive band
    cover_glass_model.png      the quarter model: mesh, boundary conditions, sections
    cover_glass_mechanism.png  why a drop stresses the glass more than a static push:
                               back-face deflection and stress at the 50 cm drop peak
                               against the static state with the same centre deflection
The mechanism figure needs the CalculiX results of cover_glass.py (static run and the
50 cm drop) in runs/cover_glass/.
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle  # noqa: E402

import cover_glass as cg  # noqa: E402
from frd2vtu import read_frd  # noqa: E402

OUT = cg.HERE / "figures"
GLASS, GLASS_EDGE = "#cfe3f3", "#2f6ea8"
ADH, ADH_EDGE = "#f2c27b", "#b7791f"
FRAME = "#bdbdbd"
BALL, BALL_EDGE = "#a7adb4", "#4a5058"
INK, MUTED = "#222222", "#6b6b6b"
HOT = "#c0392b"


def _dim(ax, p0, p1, text, off=(0, 0), fs=8, **kw):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="<->", mutation_scale=8, lw=0.8, color=INK))
    ax.annotate(text, ((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2), xytext=off, textcoords="offset points",
                ha="center", va="center", fontsize=fs, color=INK, **kw)


def _note(ax, xy, xytext, text, fs=8, color=INK, ha="left"):
    ax.annotate(text, xy, xytext=xytext, textcoords="data", fontsize=fs, color=color, ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color=color, shrinkA=0, shrinkB=2))


# ----------------------------------------------------------------------------- problem

def problem() -> None:
    fig = plt.figure(figsize=(12, 9.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], width_ratios=[0.85, 1.15], hspace=0.12, wspace=0.08)

    # (a) section through the short side, vertical layers exaggerated
    ax = fig.add_subplot(gs[0, :])
    tg, ta, tf = 2.4, 1.2, 3.0                      # drawn thicknesses (true 0.6, 0.15 mm)
    ax.add_patch(Rectangle((-35, 0), 70, tg, fc=GLASS, ec=GLASS_EDGE, lw=1.2))
    for x0 in (-35, 33):
        ax.add_patch(Rectangle((x0, -ta), 2, ta, fc=ADH, ec=ADH_EDGE, lw=1.0))
        ax.add_patch(Rectangle((x0 - (3 if x0 < 0 else 0), -ta - tf), 5, tf, fc=FRAME, ec=MUTED, lw=0.8,
                               hatch="////"))
    zc = tg + 10 + 9
    ax.add_patch(Circle((0, zc), 10, fc=BALL, ec=BALL_EDGE, lw=1.2))
    ax.add_patch(Circle((-3.5, zc + 3.5), 2.2, fc="white", ec="none", alpha=0.5))
    ax.annotate("", (0, tg + 0.3), (0, zc - 10 - 0.3),
                arrowprops=dict(arrowstyle="-|>", lw=1.4, color=INK, linestyle=(0, (3, 2))))
    ax.text(1.2, tg + 4.6, "v0 = sqrt(2 g h)\n1.40 to 3.13 m/s", fontsize=8, color=INK, va="center")
    ax.text(13, zc + 2, "steel ball, 20 mm, 32.9 g\ndropped from h = 10 to 50 cm\n(gap not to scale)",
            fontsize=8.5, color=INK, va="center")
    _dim(ax, (-35, -ta - tf - 7.5), (35, -ta - tf - 7.5), "70 mm (150 mm long)", off=(0, -8))
    _note(ax, (-20, tg / 2), (-30, tg + 6.5), "cover glass, 0.6 mm\naluminosilicate, E = 71.5 GPa")
    _note(ax, (35, -ta / 2), (41, 1.5), "adhesive band, 2 mm x 0.15 mm,\nall four edges;\n"
          "Neo-Hookean, E = 10 MPa")
    _note(ax, (36, -ta - tf / 2), (41, -ta - tf / 2 - 2.5), "frame (fixed)")
    ax.plot(0, -0.05, marker="v", ms=9, color=HOT, zorder=5)
    _note(ax, (-0.6, -0.4), (-6, -6.5), "back face under the ball: peak tensile\nstress, where the glass breaks",
          color=HOT, ha="right")
    ax.text(-42, zc + 12.5, "(a) Section across the glass (layers drawn thicker than true scale)",
            fontsize=10, color=INK, weight="bold")
    ax.set_xlim(-42, 64)
    ax.set_ylim(-ta - tf - 12, zc + 14)
    ax.set_aspect("equal")
    ax.axis("off")

    # (b) plan view, to scale
    ax = fig.add_subplot(gs[1, 0])
    ax.add_patch(Rectangle((-35, -75), 70, 150, fc=ADH, ec=ADH_EDGE, lw=1.0))
    ax.add_patch(Rectangle((-33, -73), 66, 146, fc=GLASS, ec="none"))
    ax.add_patch(Rectangle((-35, -75), 70, 150, fc="none", ec=GLASS_EDGE, lw=1.2))
    ax.add_patch(Rectangle((0, 0), 35, 75, fc="none", ec=GLASS_EDGE, lw=0, hatch="\\\\\\\\", alpha=0.45))
    ax.plot([0, 0], [-80, 80], ls="-.", lw=0.9, color=MUTED)
    ax.plot([-40, 40], [0, 0], ls="-.", lw=0.9, color=MUTED)
    ax.plot(0, 0, marker="*", ms=13, color=HOT, mec="white", zorder=5)
    ax.text(1.5, 79, "symmetry x = 0", fontsize=7.5, color=MUTED)
    ax.text(41, 1.5, "symmetry y = 0", fontsize=7.5, color=MUTED)
    ax.text(17.5, 37.5, "quarter\nmodel", fontsize=9, color=GLASS_EDGE, ha="center", va="center",
            bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.5))
    _note(ax, (34, -50), (42, -50), "adhesive band\n2 mm wide,\nall four edges")
    _note(ax, (0.8, -0.8), (8, -20), "impact point\n(centre)", color=HOT)
    _dim(ax, (-35, -82), (35, -82), "70 mm", off=(0, -8))
    _dim(ax, (-47, -75), (-47, 75), "150 mm", off=(-10, 0), rotation=90)
    ax.annotate("", (12, -66), (0, -66), arrowprops=dict(arrowstyle="-|>", lw=1.0, color=INK))
    ax.annotate("", (0, -54), (0, -66), arrowprops=dict(arrowstyle="-|>", lw=1.0, color=INK))
    ax.text(13, -66, "x", fontsize=9, va="center")
    ax.text(0, -52, "y", fontsize=9, ha="center")
    ax.text(-58, 92, "(b) Plan view (to scale)", fontsize=10, color=INK, weight="bold")
    ax.set_xlim(-60, 62)
    ax.set_ylim(-92, 96)
    ax.set_aspect("equal")
    ax.axis("off")

    # (c) edge detail: the glass pivots on the band (deformation exaggerated)
    ax = fig.add_subplot(gs[1, 1])
    x = np.linspace(-5, 2, 200)
    rot = 0.06                                     # mm per mm about the band centre (true scale)
    w = rot * (x - 1) + np.where(x < 0, -0.006 * x**2, 0.0)
    for xs, zs, ls, a in ((x, 0 * x, (0, (3, 2)), 0.0), (x, w, "-", 1.0)):
        ax.fill_between(xs, zs, zs + 0.6, color=GLASS, alpha=a, lw=0)
        ax.plot(xs, zs, ls=ls, color=GLASS_EDGE, lw=1.0)
        ax.plot(xs, zs + 0.6, ls=ls, color=GLASS_EDGE, lw=1.0)
        ax.plot([xs[-1]] * 2, [zs[-1], zs[-1] + 0.6], ls=ls, color=GLASS_EDGE, lw=1.0)
    wi, wo = rot * (0 - 1), rot * (2 - 1)
    ax.add_patch(Polygon([(0, -0.15), (2, -0.15), (2, wo), (0, wi)], closed=True, fc=ADH, ec=ADH_EDGE, lw=1.0))
    ax.add_patch(Rectangle((0, -0.15), 2, 0.15, fc="none", ec=ADH_EDGE, lw=0.8, ls=(0, (3, 2))))
    ax.add_patch(Rectangle((-0.5, -0.45), 3.5, 0.3, fc=FRAME, ec=MUTED, lw=0.8, hatch="////"))
    ax.annotate("", (-4.6, w[np.searchsorted(x, -4.6)] + 0.6), (-4.6, 0.6),
                arrowprops=dict(arrowstyle="-|>", lw=1.2, color=INK))
    ax.text(-4.4, 0.75, "glass bends down towards the impact (to the left)", fontsize=8, color=INK)
    ax.annotate("", (0.02, wi + 0.005), (0.02, 0.0), arrowprops=dict(arrowstyle="-|>", lw=1.2, color=HOT))
    ax.annotate("", (1.98, wo - 0.005), (1.98, 0.0), arrowprops=dict(arrowstyle="-|>", lw=1.2, color=GLASS_EDGE))
    _note(ax, (0.1, -0.12), (-0.6, -0.62), "inner edge squeezed:\n41% of the layer at a 50 cm drop",
          color=HOT, ha="right")
    _note(ax, (1.9, wo - 0.02), (2.35, 0.32), "outer edge\nlifts: tension", color=GLASS_EDGE)
    _note(ax, (1.0, -0.06), (2.35, -0.05), "adhesive\n0.15 mm")
    ax.text(2.35, -0.33, "frame", fontsize=8, color=INK, va="center")
    ax.text(-5.2, 1.1, "(c) Edge detail: the glass pivots on the band\n"
            "(deformation exaggerated; undeformed dashed)", fontsize=10, color=INK, weight="bold", va="top")
    ax.text(-5.2, -0.9, "A linear elastic adhesive (St Venant-Kirchhoff under large deflection) collapses\n"
            "under this squeeze; a Neo-Hookean adhesive with the same modulus does not.",
            fontsize=8, color=MUTED, va="top")
    ax.set_xlim(-5.2, 4.0)
    ax.set_ylim(-1.15, 1.15)
    ax.axis("off")

    fig.savefig(OUT / "cover_glass_problem.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------- model

def model() -> None:
    m = cg.build(1, "C3D8I")
    xyz = m["xyz"]
    gl = np.array([[xyz[n] for n in c[:8]] for c in m["glass"]])
    top = gl[np.isclose(gl[:, 4, 2], cg.H)]           # top layer, corners 4..7 on the top face
    fig = plt.figure(figsize=(12, 8.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.25], hspace=0.28, wspace=0.12)

    # (a) plan of the quarter mesh
    ax = fig.add_subplot(gs[:, 0])
    for e in top:
        q = e[4:8, :2]
        inband = q[:, 0].max() > cg.A - cg.W_ADH + 1e-6 or q[:, 1].max() > cg.B - cg.W_ADH + 1e-6
        ax.add_patch(Polygon(q, closed=True, fc=ADH if inband else GLASS, ec=GLASS_EDGE, lw=0.3))
    for k in np.linspace(0, 75, 16):
        ax.plot([-1.2, -0.2], [k - 0.8, k + 0.2], color=MUTED, lw=0.6)
    for k in np.linspace(0, 35, 8):
        ax.plot([k - 0.8, k + 0.2], [-1.2, -0.2], color=MUTED, lw=0.6)
    ax.text(-2.5, 37.5, "symmetry: u_x = 0", rotation=90, fontsize=8, color=MUTED, ha="right", va="center")
    ax.text(17.5, -2.6, "symmetry: u_y = 0", fontsize=8, color=MUTED, ha="center", va="top")
    _note(ax, (34, 60), (39, 66), "adhesive band\n(2 mm), bottom\nfixed to the frame")
    ax.text(3, 46, "refined core:\n0.1 mm elements up to 0.5 mm,\nthen growing x 1.25 to 3 mm",
            fontsize=8, color=HOT, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
    ax.add_patch(Rectangle((0, 0), 2.6, 2.6, fc="none", ec=HOT, lw=1.0))
    ax.set_title("(a) Quarter model, level 1 mesh: 28 x 42 in plane,\n4 C3D8I layers through the glass, "
                 "6,442 nodes", fontsize=9.5, loc="left")
    ax.set_xlim(-6, 76)
    ax.set_ylim(-6, 78)
    ax.set_aspect("equal")
    ax.axis("off")
    ins = ax.inset_axes([0.56, 0.2, 0.42, 0.36])
    ax.plot([2.6, 43.5], [2.6, 15], color=HOT, lw=0.6)
    ins.set_title("core, 0 to 2.6 mm", fontsize=8, color=HOT)
    for e in top:
        q = e[4:8, :2]
        if q[:, 0].min() < 2.6 and q[:, 1].min() < 2.6:
            ins.add_patch(Polygon(q, closed=True, fc=GLASS, ec=GLASS_EDGE, lw=0.4))
    ins.add_patch(Rectangle((0, 0), cg.PATCH, cg.PATCH, fc="none", ec=BALL_EDGE, lw=1.2, ls="--"))
    ins.text(0.08, cg.PATCH + 0.08, "ball patch", fontsize=7, color=BALL_EDGE)
    ins.set_xlim(0, 2.6)
    ins.set_ylim(0, 2.6)
    ins.set_aspect("equal")
    ins.set_xticks([])
    ins.set_yticks([])
    for s in ins.spines.values():
        s.set_edgecolor(HOT)

    # (b), (c) section y = 0 at the centre and at the band
    nodes = {n: p for n, p in xyz.items() if abs(p[1]) < 1e-9}
    xs = sorted({round(p[0], 9) for n, p in nodes.items() if n < 10 ** len(str(m["n_nodes"]))})
    zs = sorted({round(p[2], 9) for n, p in nodes.items() if n < 10 ** len(str(m["n_nodes"]))})
    for row, (x0, x1, title) in enumerate(((0.0, 2.2, "(b) Section y = 0 at the impact point"),
                                           (30.0, 35.0, "(c) Section y = 0 at the adhesive band"))):
        ax = fig.add_subplot(gs[row, 1])
        for i in range(len(xs) - 1):
            if xs[i + 1] < x0 - 1e-9 or xs[i] > x1 + 1e-9:
                continue
            for k in range(len(zs) - 1):
                is_adh = zs[k + 1] <= 1e-9
                if is_adh and xs[i] < cg.A - cg.W_ADH - 1e-9:
                    continue
                ax.add_patch(Rectangle((xs[i], zs[k]), xs[i + 1] - xs[i], zs[k + 1] - zs[k],
                                       fc=ADH if is_adh else GLASS, ec=ADH_EDGE if is_adh else GLASS_EDGE, lw=0.6))
        if row == 0:
            bx = \
                np.linspace(0, cg.PATCH, max(8, int(np.ceil(cg.PATCH / cg.LEVELS[1]["h0"]))) + 1)
            zb = cg.H + cg.R_BALL - np.sqrt(cg.R_BALL**2 - bx**2)
            for a, b, za, zb2 in zip(bx[:-1], bx[1:], zb[:-1], zb[1:]):
                ax.add_patch(Polygon([(a, za), (b, zb2), (b, zb2 + cg.PATCH_T), (a, za + cg.PATCH_T)],
                                     closed=True, fc=BALL, ec=BALL_EDGE, lw=0.5))
            t = np.linspace(0, 2.2, 100)
            ax.plot(t, cg.H + cg.R_BALL - np.sqrt(cg.R_BALL**2 - t**2), ls=":", color=BALL_EDGE, lw=0.8)
            ax.text(1.65, cg.H + 0.5, "ball patch: 'heavy' elastic block\n(drops) or rigid body (static)",
                    fontsize=7.5, color=BALL_EDGE, va="bottom")
            ax.text(1.75, 0.3, "glass: 4 layers\nof 0.15 mm", fontsize=7.5, color=GLASS_EDGE, va="center",
                    bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
            ax.plot(0.0, 0.0, marker="v", ms=8, color=HOT)
            ax.text(0.08, -0.08, "back face: peak tension", fontsize=7.5, color=HOT, va="top")
            ax.set_ylim(-0.3, 2.0)
        else:
            for xn in [x for x in xs if x >= cg.A - cg.W_ADH - 1e-9]:
                ax.plot(xn, -cg.T_ADH - 0.03, marker="^", ms=6, color=MUTED)
            ax.text(30.0, -0.36, "frame: adhesive bottom nodes fixed (triangles)", fontsize=7.5, color=MUTED)
            ax.text(31.6, 0.3, "glass", fontsize=8, color=GLASS_EDGE)
            _note(ax, (33.5, -0.075), (31.2, -0.15), "adhesive, 1 layer,\n2 elements across", ha="left")
            ax.set_ylim(-0.42, 0.85)
        ax.set_xlim(x0 - 0.1, x1 + 0.1)
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=9.5, loc="left")
        ax.set_xlabel("x (mm)", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.set_yticks([])
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
    fig.savefig(OUT / "cover_glass_model.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------- mechanism

def _sigma1(v: list[float]) -> float:
    s = np.array([[v[0], v[3], v[5]], [v[3], v[1], v[4]], [v[5], v[4], v[2]]])
    return float(np.linalg.eigvalsh(s)[-1])


def _frames(job: str):
    nodes, _, res = read_frd(cg.RUN / f"{job}.frd")
    disp = {t: d for name, _, d, t in res if name == "DISP"}
    stress = {t: d for name, _, d, t in res if name == "STRESS"}
    return nodes, disp, stress


def _lines(nodes, d):
    """Back-face values along y = 0 (x varies) and x = 0 (y varies), sorted."""
    ax_x = sorted((nodes[n][0], n) for n in d if abs(nodes[n][1]) < 1e-9)
    ax_y = sorted((nodes[n][1], n) for n in d if abs(nodes[n][0]) < 1e-9)
    return ax_x, ax_y


def mechanism() -> None:
    nd, dd, sd = _frames("drop50cm_C3D8I_n1_auto10us")
    t_pk = max(sd, key=lambda t: _sigma1(sd[t][min(sd[t], key=lambda n: nd[n][0] ** 2 + nd[n][1] ** 2)]))
    lx, ly = _lines(nd, dd[t_pk])
    centre = lx[0][1]
    w_pk = dd[t_pk][centre][2]
    ns, ds, ss = _frames("static_C3D8I_n1")
    ts = sorted(ds)
    wc = np.array([ds[t][centre][2] for t in ts])
    k = int(np.searchsorted(-wc, -w_pk))              # wc decreases (downwards)
    t0, t1 = ts[k - 1], ts[k]
    f = (w_pk - wc[k - 1]) / (wc[k] - wc[k - 1])

    def static_val(fun, n):
        return (1 - f) * fun(t0, n) + f * fun(t1, n)

    fig, ax = plt.subplots(2, 2, figsize=(12, 7.6))
    for col, line, name in ((0, lx, "x, across the glass (y = 0)"), (1, ly, "y, along the glass (x = 0)")):
        pos = np.array([p for p, _ in line])
        ids = [n for _, n in line]
        wd = np.array([dd[t_pk][n][2] for n in ids])
        ws = np.array([static_val(lambda t, n: ds[t][n][2], n) for n in ids])
        sdyn = np.array([_sigma1(sd[t_pk][n]) for n in ids])
        sst = np.array([static_val(lambda t, n: _sigma1(ss[t][n]), n) for n in ids])
        a = ax[0, col]
        a.plot(pos, wd, color="C3", lw=2, label="50 cm drop, at peak stress")
        a.plot(pos, ws, color="0.35", lw=2, ls="--", label="static push, same centre deflection")
        a.set_ylabel("back-face deflection w (mm)")
        a.set_title(f"Deflection along {name}", fontsize=9.5, loc="left")
        a = ax[1, col]
        a.plot(pos, sdyn, color="C3", lw=2, label="50 cm drop, at peak stress")
        a.plot(pos, sst, color="0.35", lw=2, ls="--", label="static push, same centre deflection")
        a.axhline(0, color="0.6", lw=0.6)
        a.set_ylabel("back-face max principal stress (MPa)")
        a.set_xlabel(f"{'x' if col == 0 else 'y'} from the impact point (mm)")
        a.set_title(f"Stress along {name}", fontsize=9.5, loc="left")
        a.set_xlim(0, 15 if col == 0 else 25)
        ax[0, col].set_xlim(0, pos.max())
        ax[0, col].set_xlabel(f"{'x' if col == 0 else 'y'} from the impact point (mm)")
        a.set_title(f"Stress along {name}, near the impact point", fontsize=9.5, loc="left")
        for a in ax[:, col]:
            a.grid(alpha=0.3)
            a.tick_params(labelsize=8)
        if col == 0:
            ax[0, 0].legend(fontsize=8, loc="lower right")
            ax[0, 0].annotate("drop: same centre deflection,\nmore local shape",
                              (8, wd[np.searchsorted(pos, 8)]), xytext=(14, w_pk * 0.75), fontsize=8,
                              arrowprops=dict(arrowstyle="-", lw=0.7))
            i0 = 0
            ax[1, 0].annotate(f"{sdyn[i0]:.0f} MPa", (0, sdyn[i0]), xytext=(1.5, sdyn[i0]), fontsize=8, color="C3",
                              va="center")
            ax[1, 0].annotate(f"{sst[i0]:.0f} MPa", (0, sst[i0]), xytext=(1.5, sst[i0] - 40), fontsize=8,
                              color="0.35", va="center")
    fig.suptitle(f"Plate inertia: at the 50 cm drop peak (t = {t_pk * 1e3:.2f} ms, centre deflection "
                 f"{-w_pk:.2f} mm) the glass is more curved under the ball than in a static push to the same "
                 "deflection", fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(OUT / "cover_glass_mechanism.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    problem()
    model()
    mechanism()
    print(f"Wrote {OUT}/cover_glass_problem.png, cover_glass_model.png, cover_glass_mechanism.png")


if __name__ == "__main__":
    main()
