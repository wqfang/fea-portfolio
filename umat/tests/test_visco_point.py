"""Material-point checks of the viscoelastic UMAT (src/umat_visco.f).

Compiles tests/driver_visco.f90 with the UMAT in both frames (Abaqus global, CalculiX
corotated) and checks, over random deformation histories with large stretch and
rotation and time increments from 1e-6 to 1 s:
  1. stress and DDSDDE against the NumPy implementation of the same update (ref/visco.py)
  2. DDSDDE against a finite-difference Jaumann tangent (state at the start fixed)
  3. the CalculiX build against R^T sigma R and the rotated tangent
  4. accuracy of the time integration against the hereditary integral by quadrature
     (observed order as the increment is halved)
  5. instantaneous and fully relaxed limits against the Neo-Hookean closed form

Usage (from the umat/ folder):  uv run tests/test_visco_point.py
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
import visco as vr  # noqa: E402
from neohooke import cauchy as nh_cauchy  # noqa: E402

C10, D1 = 0.5, 0.02                      # instantaneous: mu0 = 1 MPa, K0 = 100 MPa
PRONY = [(0.3, 0.2), (0.2, 2.0)]         # (g_i, tau_i [s]); long-term g = 0.5
PROPS = [C10, D1] + [v for gt in PRONY for v in gt]
NSTATV = 6 * (len(PRONY) + 1)
EPS = 1e-7


def gfortran() -> str:
    for name in ("gfortran", *(f"gfortran-{v}" for v in range(16, 10, -1))):
        if shutil.which(name):
            return name
    sys.exit("gfortran not found: brew install gcc")


def build(tmp: Path, corot: bool) -> Path:
    (tmp / "ABA_PARAM.INC").write_text("      IMPLICIT REAL*8(A-H,O-Z)\n")
    exe = tmp / ("visco_ccx" if corot else "visco_abaqus")
    cmd = [gfortran(), "-cpp", "-O2", f"-I{tmp}", "-o", str(exe),
           str(HERE / "driver_visco.f90"), str(HERE.parent / "src" / "umat_visco.f")]
    if corot:
        cmd.insert(2, "-DCCX_COROT")
    subprocess.run(cmd, check=True)
    return exe


def run(exe: Path, calls: list[tuple[int, float, np.ndarray]]) -> list[tuple[np.ndarray, np.ndarray]]:
    head = f"{len(PROPS)} " + " ".join(f"{p:.17g}" for p in PROPS) + f"\n{NSTATV}\n"
    body = "\n".join(f"{m} {dt:.17g} " + " ".join(f"{v:.17g}" for v in F.ravel()) for m, dt, F in calls)
    out = np.loadtxt(subprocess.run([str(exe)], input=head + body, capture_output=True,
                                    text=True, check=True).stdout.splitlines())
    return [(out[7 * c], out[7 * c + 1:7 * c + 7]) for c in range(len(calls))]


def voigt(T: np.ndarray) -> np.ndarray:
    return np.array([T[a, b] for (a, b) in vr.VOIGT])


def polar_R(F: np.ndarray) -> np.ndarray:
    U, _, Vt = np.linalg.svd(F)
    return U @ Vt


def rel(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.abs(a - b).max() / max(np.abs(b).max(), 1e-300))


def random_paths(rng, n_paths=8, n_inc=12):
    paths = []
    while len(paths) < n_paths:
        F, Fs, dts = np.eye(3), [], []
        for k in range(n_inc):
            Fn = F + 0.2 * rng.standard_normal((3, 3))
            if not 0.4 < np.linalg.det(Fn) < 2.5:
                continue
            F = Fn
            Fs.append(F)
            dts.append(1e-6 if k == 3 else float(10 ** rng.uniform(-2, 0)))
        paths.append((Fs, dts))
    return paths


def check_paths(exe_abq: Path, exe_ccx: Path) -> dict:
    """Checks 1-3 over random histories."""
    rng = np.random.default_rng(7)
    worst = dict(stress_abq=0.0, tan_abq=0.0, tan_fd=0.0, stress_ccx=0.0, tan_ccx=0.0)
    for Fs, dts in random_paths(rng):
        calls = []
        for F, dt in zip(Fs, dts):          # 6 FD trials, then the accepted increment
            for (k, l) in vr.VOIGT:
                E = np.zeros((3, 3))
                E[k, l] += 0.5
                E[l, k] += 0.5
                calls.append((0, dt, F + EPS * E @ F))
            calls.append((1, dt, F))
        out_a, out_c = run(exe_abq, calls), run(exe_ccx, calls)
        h, S0n = np.zeros((len(PRONY), 3, 3)), np.zeros((3, 3))
        for inc, (F, dt) in enumerate(zip(Fs, dts)):
            base = 7 * inc + 6
            tau, h_new, S0_new, A, T = vr.step(F, dt, h, S0n, C10, D1, PRONY)
            J = np.linalg.det(F)
            sig = tau / J
            s_a, D_a = out_a[base]
            worst["stress_abq"] = max(worst["stress_abq"], rel(s_a, voigt(sig)))
            worst["tan_abq"] = max(worst["tan_abq"], rel(D_a, vr.ddsdde(F, A, T, C10, D1)))
            Dfd = np.zeros((6, 6))
            for col in range(6):
                s_p = out_a[7 * inc + col][0]
                Fp = calls[7 * inc + col][2]
                tau_p = np.linalg.det(Fp) * s_p
                Dfd[:, col] = (tau_p - J * s_a) / (J * EPS)
            worst["tan_fd"] = max(worst["tan_fd"], rel(D_a, Dfd))
            R = polar_R(F)
            s_c, D_c = out_c[base]
            worst["stress_ccx"] = max(worst["stress_ccx"], rel(s_c, voigt(R.T @ sig @ R)))
            Cb = J ** (-2.0 / 3.0) * F.T @ F
            worst["tan_ccx"] = max(worst["tan_ccx"], rel(D_c, vr.ddsdde(F, A, R.T @ T @ R, C10, D1, Bb=Cb)))
            h, S0n = h_new, S0_new
    return worst


def smooth_path(t: float) -> np.ndarray:
    """Stretch, shear and rotation together, ramped over 0 <= t <= 1 s and held after."""
    s = min(t, 1.0)
    th = np.radians(60.0) * s
    R = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    U = np.array([[1 + 0.6 * s, 0.3 * s, 0], [0.3 * s, 1 - 0.2 * s, 0], [0, 0, 1 + 0.1 * s]])
    return R @ U


def check_accuracy(exe_abq: Path) -> list[tuple[int, float, float]]:
    """Check 4: error at t = 1 s (end of ramp) and t = 3 s (after a hold) vs quadrature."""
    exact = {t: vr.history_exact(smooth_path, t, C10, D1, PRONY, breaks=[1.0]) for t in (1.0, 3.0)}
    rows = []
    for n in (10, 20, 40, 80, 160):          # increments per second
        ts = np.arange(1, 3 * n + 1) / n
        out = run(exe_abq, [(1, 1.0 / n, smooth_path(t)) for t in ts])
        e1 = rel(out[n - 1][0], voigt(exact[1.0]))
        e3 = rel(out[3 * n - 1][0], voigt(exact[3.0]))
        rows.append((n, e1, e3))
    return rows


def check_limits(exe_abq: Path) -> dict:
    """Check 5: a near-instant stretch matches Neo-Hookean with C10; after 40 tau_max
    of hold it matches Neo-Hookean with C10 (1 - sum g)."""
    F = np.array([[1.5, 0.2, 0], [0, 0.9, 0], [0, 0, 1.05]])
    calls = [(1, 1e-9, F)] + [(1, 2.0, F)] * 40
    out = run(exe_abq, calls)
    return {"instant": rel(out[0][0], voigt(nh_cauchy(F, C10, D1))),
            "relaxed": rel(out[-1][0], voigt(vr.long_term_cauchy(F, C10, D1, PRONY)))}


def main() -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        exe_a, exe_c = build(tmp, corot=False), build(tmp, corot=True)
        worst = check_paths(exe_a, exe_c)
        acc = check_accuracy(exe_a)
        lim = check_limits(exe_a)

    print(f"C10 = {C10} MPa, D1 = {D1} /MPa, Prony (g, tau) = {PRONY}")
    labels = {
        "stress_abq": "Abaqus build, stress vs NumPy update",
        "tan_abq": "Abaqus build, DDSDDE vs analytic tangent",
        "tan_fd": "Abaqus build, DDSDDE vs finite-difference tangent",
        "stress_ccx": "CalculiX build, stress vs R^T sigma R",
        "tan_ccx": "CalculiX build, DDSDDE vs corotated tangent",
    }
    tol = {"tan_fd": 1e-5}
    ok = True
    print("8 random histories x 12 increments (dt 1e-6 to 1 s):")
    for k, v in worst.items():
        passed = v < tol.get(k, 1e-10)
        ok &= passed
        print(f"  {'PASS' if passed else 'FAIL'}  {labels[k]:52s} max rel. diff {v:.1e}")

    print("Time integration vs hereditary integral (quadrature), stretch+shear+rotation path:")
    print("  inc/s   error t=1 s   order    error t=3 s   order")
    prev = None
    for n, e1, e3 in acc:
        o1 = f"{np.log2(prev[1] / e1):5.2f}" if prev else "     "
        o3 = f"{np.log2(prev[2] / e3):5.2f}" if prev else "     "
        print(f"  {n:5d}   {e1:.2e}     {o1}    {e3:.2e}     {o3}")
        prev = (n, e1, e3)
    order = np.log2(acc[-2][1] / acc[-1][1])
    passed = 1.8 < order < 2.2
    ok &= passed
    print(f"  {'PASS' if passed else 'FAIL'}  second-order convergence (observed {order:.2f})")

    for k, label in (("instant", "near-instant stretch vs Neo-Hookean, C10"),
                     ("relaxed", "after 80 s hold vs Neo-Hookean, C10 (1 - sum g)")):
        passed = lim[k] < 1e-6
        ok &= passed
        print(f"  {'PASS' if passed else 'FAIL'}  {label:52s} max rel. diff {lim[k]:.1e}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
