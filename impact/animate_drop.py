"""Animate a cover-glass drop from the CalculiX results of cover_glass.py.

The drop runs write nodal results for the glass back face only (cover_glass.deck,
*NODE FILE / *EL FILE on NBACK), which is the surface that matters: its maximum
principal stress is where the glass breaks. The quarter model is mirrored to the
whole glass.

    uv run animate_drop.py                                   # 50 cm drop -> figures/drop50cm.gif
    uv run animate_drop.py --job drop30cm_C3D8I_n1_auto10us --mp4

Left: the back face, deflection exaggerated, coloured by maximum principal stress
(tension), with an arrow whose length is the contact force. Right: contact force and
back-face centre stress against time, with the current time marked.
"""
from __future__ import annotations

import argparse
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import animation, cm, colors  # noqa: E402
from matplotlib.colors import LightSource  # noqa: E402

import cover_glass as cg  # noqa: E402
from frd2vtu import read_frd  # noqa: E402

OUT = cg.HERE / "figures"


def _sigma1(S: np.ndarray) -> np.ndarray:
    T = np.zeros(S.shape[:-1] + (3, 3))
    T[..., 0, 0], T[..., 1, 1], T[..., 2, 2] = S[..., 0], S[..., 1], S[..., 2]
    T[..., 0, 1] = T[..., 1, 0] = S[..., 3]
    T[..., 1, 2] = T[..., 2, 1] = S[..., 4]
    T[..., 0, 2] = T[..., 2, 0] = S[..., 5]
    return np.linalg.eigvalsh(T)[..., -1]


def load(job: str):
    """Back-face grid (mirrored to the whole glass) and per-frame w and sigma_1."""
    nodes, _, res = read_frd(cg.RUN / f"{job}.frd")
    disp = [(t, d) for name, _, d, t in res if name == "DISP"]
    stress = {t: d for name, _, d, t in res if name == "STRESS"}
    ids = sorted(disp[0][1], key=lambda n: (nodes[n][1], nodes[n][0]))
    xs = np.unique(np.round([nodes[n][0] for n in ids], 9))
    ys = np.unique(np.round([nodes[n][1] for n in ids], 9))
    grid = np.zeros((len(ys), len(xs)), dtype=int)
    for n in ids:
        grid[np.searchsorted(ys, round(nodes[n][1], 9)), np.searchsorted(xs, round(nodes[n][0], 9))] = n
    ts, W, S = [], [], []
    for t, d in disp:
        if t not in stress:
            continue
        ts.append(t)
        W.append(np.vectorize(lambda n: d[n][2])(grid))
        S.append(_sigma1(np.array([[stress[t][n][:6] for n in row] for row in grid])))
    # mirror: x -> -x (columns), y -> -y (rows); the centre line is shared
    X = np.concatenate([-xs[:0:-1], xs])
    Y = np.concatenate([-ys[:0:-1], ys])

    def full(a):
        a = np.concatenate([a[:, :0:-1], a], axis=1)
        return np.concatenate([a[:0:-1], a], axis=0)

    return np.array(ts), X, Y, [full(w) for w in W], [full(s) for s in S]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--job", default="drop50cm_C3D8I_n1_auto10us")
    ap.add_argument("--exaggerate", type=float, default=5.0, help="deflection scale factor")
    ap.add_argument("--t-max", type=float, default=2.6e-3, help="last time shown, s")
    ap.add_argument("--every", type=int, default=2, help="use every n-th output frame")
    ap.add_argument("--fps", type=int, default=15)
    ap.add_argument("--mp4", action="store_true", help="also write an .mp4 (needs ffmpeg)")
    args = ap.parse_args()
    hcm = int(float(re.match(r"drop([\d.]+)cm", args.job).group(1)))
    ts, X, Y, W, S = load(args.job)
    keep = [k for k in range(len(ts)) if ts[k] <= args.t_max][::args.every]
    hist = np.genfromtxt(cg.RUN / f"{args.job}_history.csv", delimiter=",", names=True)
    st = np.genfromtxt(cg.RUN / f"{args.job}_stress.csv", delimiter=",", names=True)
    smax = float(max(s.max() for s in S))
    norm = colors.PowerNorm(0.5, 0, np.ceil(smax / 100) * 100)   # square root: shows the spread
    light = LightSource(azdeg=300, altdeg=35)
    cmap = plt.get_cmap("YlOrRd")
    XX, YY = np.meshgrid(X, Y)
    wmin = float(min(w.min() for w in W))
    fmax = float(hist["F"].max())

    fig = plt.figure(figsize=(10.5, 5.0), dpi=90)
    ax3 = fig.add_axes([0.02, -0.08, 0.64, 1.05], projection="3d")
    axf = fig.add_axes([0.64, 0.56, 0.33, 0.33])
    axs = fig.add_axes([0.64, 0.12, 0.33, 0.33])
    cax = fig.add_axes([0.03, 0.12, 0.013, 0.3])
    cb = fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_ticks([t for t in (0, 100, 300, 600, 1000, 1400) if t <= norm.vmax])
    cax.set_title("back-face\nsigma_1 (MPa)", fontsize=7.5)
    cax.tick_params(labelsize=7)
    t_ms = hist["t"] * 1e3
    axf.plot(t_ms, hist["F"], color="0.3", lw=1.0)
    axs.plot(st["t"] * 1e3, st["s_back_centre"], color="0.3", lw=1.0)
    for a, lab in ((axf, "contact force (N)"), (axs, "back-face centre\nsigma_1 (MPa)")):
        a.set_xlim(0, args.t_max * 1e3)
        a.set_ylabel(lab, fontsize=8)
        a.tick_params(labelsize=7)
        a.grid(alpha=0.3)
    axs.set_xlabel("time (ms)", fontsize=8)
    axf.set_ylim(0, fmax * 1.1)
    axs.set_ylim(0, smax * 1.1)
    vf = axf.axvline(0, color="#c0392b", lw=1.0)
    vs = axs.axvline(0, color="#c0392b", lw=1.0)
    df, = axf.plot([], [], "o", color="#c0392b", ms=5)
    ds, = axs.plot([], [], "o", color="#c0392b", ms=5)
    title = fig.text(0.02, 0.95, "", fontsize=11)
    fig.text(0.02, 0.905, f"back face of the 70 x 150 x 0.6 mm glass, deflection x {args.exaggerate:g}; "
             "arrow: contact force", fontsize=8, color="0.35")
    state = {"surf": None, "shaft": None, "head": None}
    wires: list = []
    ix = sorted({int(np.argmin(np.abs(X - v))) for v in np.arange(-cg.A, cg.A + 0.1, 7.0)})
    iy = sorted({int(np.argmin(np.abs(Y - v))) for v in np.arange(-cg.B, cg.B + 0.1, 15.0)})
    zlo = wmin * args.exaggerate * 1.05
    ztop = 20.0

    def draw(i):
        k = keep[i]
        t = ts[k]
        for key in state:
            if state[key] is not None:
                state[key].remove()
                state[key] = None
        while wires:
            wires.pop().remove()
        Z = W[k] * args.exaggerate
        rgb = cmap(norm(np.clip(S[k], 0, None)))[..., :3]
        shaded = light.shade_rgb(rgb, Z, fraction=1.5, blend_mode="soft")
        state["surf"] = ax3.plot_surface(XX, YY, Z, facecolors=shaded, rstride=1, cstride=1,
                                         linewidth=0, antialiased=False, shade=False, zorder=1)
        for j in ix:
            wires.extend(ax3.plot(X[j] + 0 * Y, Y, Z[:, j] + 0.05, color="0.3", lw=0.35, alpha=0.7, zorder=2))
        for j in iy:
            wires.extend(ax3.plot(X, Y[j] + 0 * X, Z[j, :] + 0.05, color="0.3", lw=0.35, alpha=0.7, zorder=2))
        F = float(np.interp(t, hist["t"], hist["F"]))
        L = 18.0 * F / fmax
        zc = Z[len(Y) // 2, len(X) // 2]
        if L > 0.3:
            state["shaft"], = ax3.plot([0, 0], [0, 0], [zc + 1 + L, zc + 1], color="#1f3b57", lw=2.5, zorder=5)
            state["head"], = ax3.plot([0], [0], [zc + 1], marker="v", ms=8, color="#1f3b57", zorder=6)
        sc = float(np.interp(t, st["t"], st["s_back_centre"]))
        vf.set_xdata([t * 1e3])
        vs.set_xdata([t * 1e3])
        df.set_data([t * 1e3], [F])
        ds.set_data([t * 1e3], [sc])
        title.set_text(f"Ball drop from {hcm} cm on a cover glass   t = {t * 1e3:4.2f} ms   "
                       f"F = {F:5.0f} N   sigma_1 centre = {sc:5.0f} MPa")
        return []

    ax3.set_xlim(-cg.B / 2, cg.B / 2)                  # same span both ways keeps the plate in proportion
    ax3.set_ylim(-cg.B, cg.B)
    ax3.set_zlim(zlo, ztop)
    ax3.set_box_aspect((cg.B, 2 * cg.B, ztop - zlo), zoom=1.25)
    ax3.view_init(elev=28, azim=-60)
    ax3.set_axis_off()
    ax3.computed_zorder = False
    ax3.plot([-cg.A, cg.A, cg.A, -cg.A, -cg.A], [-cg.B, -cg.B, cg.B, cg.B, -cg.B], [0] * 5,
             color="0.45", lw=0.8, ls="--", zorder=0)
    ax3.text(cg.A + 2, -cg.B, 0, "undeformed", fontsize=7, color="0.45")
    anim = animation.FuncAnimation(fig, draw, frames=len(keep), blit=False)
    OUT.mkdir(exist_ok=True)
    gif = OUT / f"drop{hcm}cm.gif"
    anim.save(gif, writer=animation.PillowWriter(fps=args.fps))
    print(f"Wrote {gif} ({gif.stat().st_size / 1e6:.1f} MB, {len(keep)} frames)")
    if args.mp4:
        mp4 = OUT / f"drop{hcm}cm.mp4"
        anim.save(mp4, writer=animation.FFMpegWriter(fps=args.fps, bitrate=1800))
        print(f"Wrote {mp4} ({mp4.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
