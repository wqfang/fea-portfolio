"""Material-point checks of the cohesive-layer UMAT (src/umat_cohesive.f).

Compiles tests/driver_visco.f90 (the generic history driver) with the UMAT in both frames
and runs separation histories through it:
  1. stress and state variables against the NumPy implementation (ref/cohesive.py):
     mode I, mode II and mixed-mode paths with unloading, reloading, compression and
     shear reversal, plus in-plane stretch and rotation about the layer normal
  2. the CalculiX build against R^T sigma R
  3. DDSDDE against finite differences while the damage grows (pure modes)
  4. the law itself: peak traction = TN, TS; work to full separation = GIC, GIIC and the
     Benzeggagh-Kenane value for mixed mode
  5. viscous regularization against the reference
Writes runs/cohesive/traction_separation.png.

Usage (from umat/):  uv run tests/test_cohesive_point.py
"""
from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ref"))
import cohesive as cr  # noqa: E402

#        T0    KN     KS    TN   TS   GIC  GIIC  ETA    EIP   VISC
PROPS = [0.15, 200.0, 25.0, 2.0, 3.0, 0.3, 0.9, 2.284, 0.02, 0.0]
OUT = HERE.parent / "runs" / "cohesive"


def gfortran() -> str:
    for name in ("gfortran", *(f"gfortran-{v}" for v in range(16, 10, -1))):
        if shutil.which(name):
            return name
    sys.exit("gfortran not found: brew install gcc")


def build(tmp: Path, corot: bool) -> Path:
    (tmp / "ABA_PARAM.INC").write_text("      IMPLICIT REAL*8(A-H,O-Z)\n")
    exe = tmp / ("coh_ccx" if corot else "coh_abaqus")
    cmd = [gfortran(), "-cpp", "-O2", f"-I{tmp}", "-o", str(exe),
           str(HERE / "driver_visco.f90"), str(HERE.parent / "src" / "umat_cohesive.f")]
    if corot:
        cmd.insert(2, "-DCCX_COROT")
    subprocess.run(cmd, check=True)
    return exe


def run(exe: Path, calls, props=PROPS) -> list[tuple[np.ndarray, np.ndarray]]:
    head = f"{len(props)} " + " ".join(f"{p:.17g}" for p in props) + f"\n{cr.NSTATV}\n"
    body = "\n".join(f"{m} {dt:.17g} " + " ".join(f"{v:.17g}" for v in F.ravel()) for m, dt, F in calls)
    out = np.loadtxt(subprocess.run([str(exe)], input=head + body, capture_output=True,
                                    text=True, check=True).stdout.splitlines())
    return [(out[7 * c], out[7 * c + 1:7 * c + 7]) for c in range(len(calls))]


def F_of(delta, T0=PROPS[0], inplane=(1.0, 1.0, 0.0), theta=0.0) -> np.ndarray:
    """Deformation gradient of a uniform layer with jump `delta` = (dn, ds1, ds2), an
    in-plane stretch (l1, l2, shear) and a rotation theta about the layer normal."""
    l1, l2, g = inplane
    F = np.array([[l1, g, delta[1] / T0], [0.0, l2, delta[2] / T0], [0.0, 0.0, 1.0 + delta[0] / T0]])
    c, s = np.cos(theta), np.sin(theta)
    Rz = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    return Rz @ F


def ramp(points, n_per=40):
    """Piecewise-linear separation history through the given points."""
    out = []
    for a, b in zip(points[:-1], points[1:]):
        for k in range(1, n_per + 1):
            out.append(np.asarray(a) + (np.asarray(b) - np.asarray(a)) * k / n_per)
    return out


def polar_R(F):
    U, _, Vt = np.linalg.svd(F)
    return U @ Vt


def voigt_to_tensor(v):
    T = np.zeros((3, 3))
    for k, (a, b) in enumerate(cr.VOIGT):
        T[a, b] = T[b, a] = v[k]
    return T


def tensor_to_voigt(T):
    return np.array([T[a, b] for a, b in cr.VOIGT])


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp())
    exe_g, exe_c = build(tmp, False), build(tmp, True)
    dm1, dm2 = 2 * PROPS[5] / PROPS[3], 2 * PROPS[6] / PROPS[4]        # final separations, pure modes
    paths = {
        "mode I, unload, compress, reload": ramp([(0, 0, 0), (0.5 * dm1, 0, 0), (0, 0, 0), (-0.01, 0, 0),
                                                   (1.2 * dm1, 0, 0)]),
        "mode II, unload, reverse": ramp([(0, 0, 0), (0, 0.5 * dm2, 0), (0, 0, 0), (0, -1.2 * dm2, 0)]),
        "mixed, proportional": ramp([(0, 0, 0), (0.3, 0.3, 0.15)], 120),
        "normal, then shear": ramp([(0, 0, 0), (0.008, 0, 0), (0.008, 0.2, 0.3)]),
        "mixed with in-plane stretch and rotation": ramp([(0, 0, 0), (0.1, 0.05, -0.2)], 80),
    }
    worst = {"stress (Abaqus build)": 0.0, "state variables": 0.0, "stress (CalculiX build) vs R^T s R": 0.0}
    curves = {}
    for name, seps in paths.items():
        inplane, theta = ((1.03, 0.98, 0.02), 0.6) if "rotation" in name else ((1, 1, 0), 0.0)
        Fs = [F_of(d, inplane=inplane, theta=theta * k / len(seps)) for k, d in enumerate(seps, 1)]
        res_g = run(exe_g, [(1, 1e-3, F) for F in Fs])
        res_c = run(exe_c, [(1, 1e-3, F) for F in Fs])
        st = np.zeros(cr.NSTATV)
        tr = [(np.zeros(3), np.zeros(3))]
        for F, (sg, _), (sc, _) in zip(Fs, res_g, res_c):
            s_ref, st = cr.update(F, st, PROPS, 1e-3)
            scale = max(np.abs(s_ref).max(), 1e-3)
            worst["stress (Abaqus build)"] = max(worst["stress (Abaqus build)"], np.abs(sg - s_ref).max() / scale)
            R = polar_R(F)
            s_cor = tensor_to_voigt(R.T @ voigt_to_tensor(s_ref) @ R)
            worst["stress (CalculiX build) vs R^T s R"] = max(worst["stress (CalculiX build) vs R^T s R"],
                                                              np.abs(sc - s_cor).max() / scale)
            tr.append((cr.separation(F, PROPS[0]), s_ref[[2, 4, 5]]))
        curves[name] = tr
        # state variables at the end, from a separate run that prints them is not available:
        # compare the final damage through the stress of an elastic probe instead
    # state variables: probe the damage left after each path with a small normal opening
    for name, seps in paths.items():
        Fs = [F_of(d) for d in seps] + [F_of((1e-4, 0, 0))]
        sg = run(exe_g, [(1, 1e-3, F) for F in Fs])[-1][0]
        st = np.zeros(cr.NSTATV)
        for F in Fs:
            s_ref, st = cr.update(F, st, PROPS, 1e-3)
        worst["state variables"] = max(worst["state variables"], abs(sg[2] - s_ref[2]) / abs(s_ref[2] + 1e-300))
    print("1-2. UMAT against ref/cohesive.py (max relative difference)")
    for k, v in worst.items():
        print(f"   {k:40s} {v:.1e}")

    # 3. tangent by finite differences, pure modes, in the softening part
    print("3. DDSDDE vs central differences, damage growing")
    for name, d_end, col, comp in (("mode I", (0.6 * dm1, 0, 0), 2, (2, 2)), ("mode II", (0, 0.6 * dm2, 0), 4, (0, 2)),
                                   ("mode I, hardening", (0.5 * PROPS[3] / PROPS[1], 0, 0), 2, (2, 2))):
        seps = ramp([(0, 0, 0), d_end], 30)
        Fs = [F_of(d) for d in seps]
        h = 1e-7
        Fp, Fm = Fs[-1].copy(), Fs[-1].copy()
        Fp[comp] += h
        Fm[comp] -= h
        calls = [(1, 1e-3, F) for F in Fs[:-1]] + [(0, 1e-3, Fs[-1]), (0, 1e-3, Fp), (0, 1e-3, Fm)]
        res = run(exe_g, calls)
        C = res[-3][1]
        fd = (res[-2][0] - res[-1][0]) / (2 * h)
        an = C[:, col]
        print(f"   {name:18s} column {col + 1}: max |FD - DDSDDE| / max |DDSDDE| = "
              f"{np.abs(fd - an).max() / np.abs(an).max():.1e}   (d sigma/d eps = {an[col]:.4g})")

    # 4. the law: peak tractions and work to failure
    print("4. Law: peak traction and work of separation (from the UMAT)")
    mixes = {"mode I": (1, 0, 0), "mode II": (0, 1, 0), "mixed (1, 1, 0.5)": (1, 1, 0.5)}
    for name, u in mixes.items():
        u = np.array(u, float) / np.linalg.norm(u)
        r = cr.law(u * 1e-9, 0.0, PROPS)
        dmax = 1.02 * r["dmf"] * 1e-9 / r["dm"]
        seps = ramp([(0, 0, 0), tuple(u * dmax)], 4000)
        res = run(exe_g, [(1, 1e-3, F_of(d)) for d in seps])
        t = np.array([s[[2, 4, 5]] for s, _ in res])
        d = np.array(seps)
        work = float(np.sum(0.5 * (t[1:] + t[:-1]) * np.diff(d, axis=0)))
        gc, w_exp = cr.expected_work(PROPS, u)
        tmax = np.linalg.norm(t, axis=1).max()
        print(f"   {name:18s} B = {r['B']:.3f}  Gc {gc:.5f}  work {work:.5f} N/mm  "
              f"(expected {w_exp:.5f}, {work / w_exp - 1:+.1e})  peak |t| {tmax:.4f} MPa")

    # 5. viscous regularization
    pv = PROPS[:9] + [0.01]
    seps = ramp([(0, 0, 0), (0.8 * dm1, 0, 0)], 60)
    res = run(exe_g, [(1, 1e-3, F_of(d)) for d in seps], pv)
    st = np.zeros(cr.NSTATV)
    err = 0.0
    for d, (sg, _) in zip(seps, res):
        s_ref, st = cr.update(F_of(d), st, pv, 1e-3)
        err = max(err, abs(sg[2] - s_ref[2]) / PROPS[3])
    print(f"5. Viscous regularization (VISC = 0.01 s, dt = 1 ms): max |sigma_33 - ref| / TN = {err:.1e}")
    plot(curves)


def plot(curves) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    d, t = zip(*curves["mode I, unload, compress, reload"])
    ax[0].plot([q[0] for q in d], [q[0] for q in t], "-", color="k")
    ax[0].set_title("Mode I: load, unload, compress, reload", fontsize=9.5)
    ax[0].set_xlabel("normal separation (mm)")
    ax[0].set_ylabel("normal traction (MPa)")
    d, t = zip(*curves["mode II, unload, reverse"])
    ax[1].plot([q[1] for q in d], [q[1] for q in t], "-", color="k")
    ax[1].set_title("Mode II: load, unload, reverse", fontsize=9.5)
    ax[1].set_xlabel("shear separation (mm)")
    ax[1].set_ylabel("shear traction (MPa)")
    d, t = zip(*curves["mixed, proportional"])
    dm = [np.linalg.norm(q) for q in d]
    ax[2].plot(dm, [q[0] for q in t], "-", label="normal")
    ax[2].plot(dm, [np.hypot(q[1], q[2]) for q in t], "--", label="shear")
    ax[2].set_title("Mixed mode, proportional", fontsize=9.5)
    ax[2].set_xlabel("effective separation (mm)")
    ax[2].set_ylabel("traction (MPa)")
    ax[2].legend(fontsize=8)
    for a in ax:
        a.grid(alpha=0.3)
        a.axhline(0, color="0.6", lw=0.6)
    fig.tight_layout()
    fig.savefig(OUT / "traction_separation.png", dpi=140)
    print(f"Plot: {OUT / 'traction_separation.png'}")


if __name__ == "__main__":
    main()
