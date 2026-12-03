"""Step 5.4: large-deflection studies.

a. Bifurcation of a thin bilayer plate. Small-deflection theory gives a spherical shape with
   equal curvatures at any mismatch. With large deflection, bending in one direction stretches
   the mid-plane in the other, and past a critical mismatch the plate snaps towards a
   cylinder: one curvature grows, the other falls. Silicon on copper, 0.05 + 0.05 mm,
   20 x 20.2 mm (1% longer in y: a perfect square has no preferred direction), cooled by up
   to 100 K. CalculiX (NLGEOM) against a Ritz model written independently: von Karman
   laminate energy of the whole plate, polynomial displacement fields, minimized numerically.

b. Is small deflection good enough for the package (step 5.2)? The same model with NLGEOM at
   25 and 260 C.

Usage (from warpage/):
    uv run bifurcation.py
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.optimize import minimize

import bimaterial as B
import package as P

RUN = B.HERE / "runs" / "bifurcation"
LX, LY = 20.0, 20.2
LAYERS = [(B.CU, 0.05), (B.SI, 0.05)]        # copper below, silicon on top
DTS = np.r_[np.linspace(-2, -16, 8), np.linspace(-17, -27, 11), np.linspace(-30, -100, 15)]


# ----------------------------------------------------------------------------- Ritz model

def laminate(dT: float):
    """A, B, D (plane-stress laminate, reference plane z = 0 at the bottom) and the thermal
    force and moment resultants."""
    A = np.zeros((3, 3)); Bm = np.zeros((3, 3)); D = np.zeros((3, 3)); NT = np.zeros(3); MT = np.zeros(3)
    z0 = 0.0
    for m, h in LAYERS:
        z1 = z0 + h
        c = m.E / (1 - m.nu**2)
        Q = np.array([[c, m.nu * c, 0], [m.nu * c, c, 0], [0, 0, m.E / (2 * (1 + m.nu))]])
        e = m.alpha * dT * np.array([1.0, 1.0, 0.0])
        A += Q * h; Bm += Q * (z1**2 - z0**2) / 2; D += Q * (z1**3 - z0**3) / 3
        NT += Q @ e * h; MT += Q @ e * (z1**2 - z0**2) / 2
        z0 = z1
    return A, Bm, D, NT, MT


# displacement fields on the whole plate, symmetric about both axes:
#   w = a x^2/2 + b y^2/2 + c4 x^4 + c5 y^4 + c6 x^2 y^2
#   u = x (p0 + p1 x^2 + p2 y^2 + p3 x^4 + p4 x^2 y^2 + p5 y^4)
#   v = y (q0 + q1 y^2 + q2 x^2 + q3 y^4 + q4 x^2 y^2 + q5 x^4)
NG = 16
_g, _wg = np.polynomial.legendre.leggauss(NG)
GX, GY = np.meshgrid(_g * LX / 2, _g * LY / 2, indexing="ij")
GW = np.outer(_wg, _wg) * (LX / 2) * (LY / 2)


def fields(c):
    a, b, c4, c5, c6 = c[:5]
    p, q = c[5:11], c[11:17]
    x, y = GX, GY
    wx = a * x + 4 * c4 * x**3 + 2 * c6 * x * y**2
    wy = b * y + 4 * c5 * y**3 + 2 * c6 * x**2 * y
    wxx = a + 12 * c4 * x**2 + 2 * c6 * y**2
    wyy = b + 12 * c5 * y**2 + 2 * c6 * x**2
    wxy = 4 * c6 * x * y
    ux = p[0] + 3 * p[1] * x**2 + p[2] * y**2 + 5 * p[3] * x**4 + 3 * p[4] * x**2 * y**2 + p[5] * y**4
    uy = 2 * p[2] * x * y + 2 * p[4] * x**3 * y + 4 * p[5] * x * y**3
    vy = q[0] + 3 * q[1] * y**2 + q[2] * x**2 + 5 * q[3] * y**4 + 3 * q[4] * x**2 * y**2 + q[5] * x**4
    vx = 2 * q[2] * x * y + 2 * q[4] * x * y**3 + 4 * q[5] * x**3 * y
    eps = np.stack([ux + 0.5 * wx**2, vy + 0.5 * wy**2, uy + vx + wx * wy])
    kap = np.stack([-wxx, -wyy, -2 * wxy])
    return eps, kap


def energy(c, lam):
    A, Bm, D, NT, MT = lam
    eps, kap = fields(c)
    e = np.einsum("i...,ij,j...->...", eps, A, eps) / 2 + np.einsum("i...,ij,j...->...", eps, Bm, kap) \
        + np.einsum("i...,ij,j...->...", kap, D, kap) / 2 - np.einsum("i...,i->...", eps, NT) - np.einsum("i...,i->...", kap, MT)
    return float(np.sum(e * GW))


def ritz(dts=DTS) -> list[dict]:
    """Follow the minimum-energy shape as the mismatch grows (each solution starts from the last).
    Curvatures at the centre: kappa_x = -a, kappa_y = -b (w = -kappa x^2 / 2 convention)."""
    scale = np.r_[1e-2, 1e-2, 1e-5, 1e-5, 1e-5, np.full(12, 1e-3)]
    c = np.zeros(17)
    out = []
    for dT in dts:
        lam = laminate(dT)
        f = lambda s: energy(s * scale, lam) * 1e3
        res = minimize(f, c / scale, method="BFGS", options={"gtol": 1e-10, "maxiter": 20000})
        c = res.x * scale
        out.append({"dT": float(dT), "kx": float(-c[0]), "ky": float(-c[1]), "ok": bool(res.success)})
    return out


def linear_kappa(dT: float) -> float:
    return B.multilayer(LAYERS, dT, "plate")["kappa"]


# ----------------------------------------------------------------------------- FE

def fe(dts=DTS, size=0.5, nz=(2, 2)) -> list[dict]:
    job = RUN / "plate_nlgeom.inp"
    xb = np.linspace(0, LX / 2, int(round(LX / 2 / size)) + 1)
    yb = np.linspace(0, LY / 2, int(round(LX / 2 / size)) + 1)
    info = B.solid_deck(job, LAYERS, xb, yb, list(nz), 125.0, 125.0)
    text = job.read_text()
    head, step = text.split("*STEP", 1)
    step = "*STEP" + step
    # one NLGEOM step per temperature, prints at its end
    steps = []
    prev = 0.0
    for dT in dts:
        n = max(2, math.ceil(abs(dT - prev) / 2.0))
        prev = dT
        steps.append("\n".join(["*STEP, NLGEOM, INC=1000", "*STATIC", f"{1 / n:.6g}, 1., 1e-6, {1 / n:.6g}",
                                "*BOUNDARY", "SX0, 1, 1, 0.", "SY0, 2, 2, 0.", "ORG, 3, 3, 0.",
                                "*TEMPERATURE", f"NALL, {125.0 + dT:g}",
                                "*NODE PRINT, NSET=LX, FREQUENCY=100000", "U",
                                "*NODE PRINT, NSET=LY, FREQUENCY=100000", "U", "*END STEP"]))
    job.write_text(head + "\n".join(steps) + "\n")
    dat = B.run_ccx(job, vtu=False)
    blocks = B.node_prints(dat)
    out = []
    xyz = info["xyz"]
    for k, dT in enumerate(dts):
        ux, uy = blocks[2 * k], blocks[2 * k + 1]
        # curvature at the centre from the deformed centre lines: fit z(s) near the centre, s the
        # deformed in-plane coordinate
        sx = np.array([xyz[n][0] + ux[n][0] for n in info["lx"]]); wx = np.array([ux[n][2] for n in info["lx"]])
        sy = np.array([xyz[n][1] + uy[n][1] for n in info["ly"]]); wy = np.array([uy[n][2] for n in info["ly"]])
        out.append({"dT": float(dT), "kx": B.fit_curvature(sx, wx, LX / 10), "ky": B.fit_curvature(sy, wy, LY / 10)})
    return out


# ----------------------------------------------------------------------------- b. the package

def package_nlgeom() -> dict:
    pk = P.Package()
    res = {}
    for nl in (False, True):
        job = RUN / f"package_{'nlgeom' if nl else 'linear'}.inp"
        info = P.write_deck(job, pk, P.Mesh(), temps=(25, 260))
        if nl:
            job.write_text(job.read_text().replace("*STEP\n*STATIC", "*STEP, NLGEOM\n*STATIC"))
        dat = B.run_ccx(job, vtu=False)
        res["nlgeom" if nl else "linear"] = [r["warpage_corner"] for r in P.summarize(info, P.ccx_steps(dat))]
    return res


def main() -> None:
    RUN.mkdir(parents=True, exist_ok=True)
    rz = ritz()
    print("a. bilayer plate Si/Cu 0.05 + 0.05 mm, 20 x 20.2 mm; curvatures at the centre (1/mm)")
    fz = fe()
    for r, f in zip(rz, fz):
        print(f"  dT {r['dT']:7.1f} K: linear {linear_kappa(r['dT']):.5f} | Ritz kx {r['kx']:.5f} ky {r['ky']:.5f} "
              f"| FE kx {f['kx']:.5f} ky {f['ky']:.5f}")
    pkg = package_nlgeom()
    print("b. package corner warpage (um), linear / NLGEOM: " + ", ".join(
        f"{T} C {1e3 * a:.3f} / {1e3 * b:.3f} ({100 * (b / a - 1):+.2f}%)" for T, a, b in zip((25, 260), pkg["linear"], pkg["nlgeom"])))
    res = {"ritz": rz, "fe": fz, "linear": [{"dT": float(d), "k": linear_kappa(d)} for d in DTS], "package": pkg}
    (RUN / "results.json").write_text(json.dumps(res, indent=1))
    plot(res)


def plot(res: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
    h = sum(t for _, t in LAYERS)
    S = lambda k: np.abs(np.array(k)) * LX**2 / h
    dT = [-r["dT"] for r in res["ritz"]]
    a = ax[0]
    a.plot(dT, S([r["k"] for r in res["linear"]]), "k:", lw=1, label="small deflection (both directions)")
    a.plot(dT, S([r["kx"] for r in res["ritz"]]), "-", color="C0", label=r"Ritz, $\kappa_x$")
    a.plot(dT, S([r["ky"] for r in res["ritz"]]), "-", color="C3", label=r"Ritz, $\kappa_y$")
    a.plot([-r["dT"] for r in res["fe"]], S([r["kx"] for r in res["fe"]]), "o", ms=4, mfc="none", color="C0", label=r"CalculiX NLGEOM, $\kappa_x$")
    a.plot([-r["dT"] for r in res["fe"]], S([r["ky"] for r in res["fe"]]), "s", ms=4, mfc="none", color="C3", label=r"CalculiX NLGEOM, $\kappa_y$")
    a.set(xlabel="cooling (K)", ylabel=r"normalized curvature $|\kappa| L^2 / h$")
    a.set_title("a. Si/Cu bilayer plate, 20 x 20.2 x 0.1 mm", fontsize=9.5)
    a.legend(fontsize=7.5)
    a.grid(alpha=0.3)
    a = ax[1]
    lin = S([r["k"] for r in res["linear"]])
    a.plot(lin, S([r["kx"] for r in res["ritz"]]), "-", color="C0", label=r"Ritz, $\kappa_x$")
    a.plot(lin, S([r["ky"] for r in res["ritz"]]), "-", color="C3", label=r"Ritz, $\kappa_y$")
    a.plot(lin, S([r["kx"] for r in res["fe"]]), "o", ms=4, mfc="none", color="C0", label="CalculiX")
    a.plot(lin, S([r["ky"] for r in res["fe"]]), "s", ms=4, mfc="none", color="C3")
    a.plot(lin, lin, "k:", lw=1, label="small deflection")
    a.set(xlabel=r"small-deflection curvature, $|\kappa_0| L^2 / h$", ylabel=r"$|\kappa| L^2 / h$")
    a.set_title("the same against the small-deflection curvature", fontsize=9.5)
    a.legend(fontsize=7.5)
    a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN / "bifurcation.png", dpi=130)
    print(f"Plot: {RUN / 'bifurcation.png'}")


if __name__ == "__main__":
    main()
