"""Step 5.1: thermal-mismatch verification in CalculiX.

    A  free thermal expansion of one block: constant alpha, and a temperature-dependent
       alpha(T) with a reference temperature (ZERO) different from the initial temperature,
       which fixes how the solver defines the thermal strain
    B  silicon on copper, cooled by 100 K, from a narrow strip (beam) to a square plate: the
       curvature (independent of the width) and the silicon surface stress (which is not),
       against the closed-form multilayer solution (checked against Timoshenko 1925)
    C  thin film on a thick substrate: FE, exact multilayer solution and Stoney's formula
    D  free-edge interface stresses (2D plane strain): singular peel and shear stress at the
       free edge, the integrated interface shear against the layer force

Units: mm, N, MPa, K. Small deflection (linear geometry).

Usage (from warpage/):
    uv run bimaterial.py                 # all parts, a few minutes
    uv run bimaterial.py --parts A B     # some parts
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verification"))
from fea_common import _id_lines, box_hex_mesh, parse_frd_nodal_stress, run_ccx  # noqa: E402

RUN = HERE / "runs" / "bimaterial"
_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


# ----------------------------------------------------------------------------- materials

@dataclass(frozen=True)
class Material:
    name: str
    E: float                       # MPa
    nu: float
    alpha: float | tuple = 0.0     # 1/K, or ((T, alpha), ...) secant values about ZERO
    zero: float = 25.0             # reference temperature of the expansion (ZERO)

    def a(self, T: float) -> float:
        if isinstance(self.alpha, tuple):
            Ts, As = zip(*self.alpha)
            return float(np.interp(T, Ts, As))
        return self.alpha


# Nominal room-temperature values, for illustration (not a specific grade)
SI = Material("SI", 130e3, 0.28, 2.6e-6)      # silicon, isotropic approximation
CU = Material("CU", 120e3, 0.34, 17.0e-6)     # copper


# ----------------------------------------------------------------------------- closed form

def eff(m: Material, mode: str, dT: float) -> tuple[float, float]:
    """Effective modulus and free strain of a layer for the bending mode:
    'beam' (uniaxial, plane stress), 'strain' (plane strain), 'plate' (equibiaxial)."""
    e = m.alpha * dT
    if mode == "beam":
        return m.E, e
    if mode == "strain":
        return m.E / (1 - m.nu**2), (1 + m.nu) * e
    if mode == "plate":
        return m.E / (1 - m.nu), e
    raise ValueError(mode)


def multilayer(layers: list[tuple[Material, float]], dT: float, mode: str) -> dict:
    """Exact linear solution for a free layered beam/plate (layers bottom to top: (material,
    thickness)): strain eps(z) = eps0 + kappa z, z up from the bottom, no net force or moment.
    The deflection is w = -kappa x^2 / 2 (kappa > 0: the ends bend down). Returns eps0, kappa
    and the force per unit width in each layer."""
    A = B = D = NT = MT = 0.0
    z0, parts = 0.0, []
    for m, h in layers:
        Eb, e = eff(m, mode, dT)
        z1 = z0 + h
        A += Eb * h
        B += Eb * (z1**2 - z0**2) / 2
        D += Eb * (z1**3 - z0**3) / 3
        NT += Eb * e * h
        MT += Eb * e * (z1**2 - z0**2) / 2
        parts.append((Eb, e, z0, z1))
        z0 = z1
    eps0, kappa = np.linalg.solve([[A, B], [B, D]], [NT, MT])
    N = [Eb * ((eps0 - e) * (z1 - z0) + kappa * (z1**2 - z0**2) / 2) for Eb, e, z0, z1 in parts]
    Eb, e, _, z1 = parts[-1]
    return {"eps0": float(eps0), "kappa": float(kappa), "N": [float(n) for n in N],
            "sigma_top": float(Eb * (eps0 + kappa * z1 - e))}


def timoshenko(bot: tuple[Material, float], top: tuple[Material, float], dT: float) -> float:
    """Timoshenko (1925), bi-metal thermostat, uniaxial (beam) moduli; same sign convention."""
    (m2, h2), (m1, h1) = bot, top
    m, n, h = h1 / h2, m1.E / m2.E, h1 + h2
    k = 6 * (m2.alpha - m1.alpha) * dT * (1 + m) ** 2 / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m**2 + 1 / (m * n))))
    return -k            # Timoshenko's curvature is positive when the top layer expands less


def stoney(sub: tuple[Material, float], film: tuple[Material, float], dT: float) -> float:
    """Stoney's formula with biaxial moduli; film on top of the substrate."""
    (ms, hs), (mf, hf) = sub, film
    Ef = mf.E / (1 - mf.nu)
    Es = ms.E / (1 - ms.nu)
    return 6 * Ef * hf * (mf.alpha - ms.alpha) * dT / (Es * hs**2)


# ----------------------------------------------------------------------------- meshes and decks

def graded(L: float, n: int, ratio: float = 1.0, toward_end: bool = True) -> np.ndarray:
    """n element boundaries 0..L, geometric sizes with last/first = ratio (fine at the end)."""
    if abs(ratio - 1) < 1e-12:
        return np.linspace(0, L, n + 1)
    q = ratio ** (-1 / (n - 1)) if toward_end else ratio ** (1 / (n - 1))
    s = q ** np.arange(n)
    x = np.r_[0, np.cumsum(s)] / s.sum() * L
    return x


def fine(b: np.ndarray) -> np.ndarray:
    """Element boundaries -> quadratic grid (boundaries and mid points)."""
    out = np.empty(2 * len(b) - 1)
    out[0::2], out[1::2] = b, 0.5 * (b[:-1] + b[1:])
    return out


def material_block(m: Material) -> list[str]:
    out = [f"*MATERIAL, NAME={m.name}", "*ELASTIC", f"{m.E:.10g}, {m.nu:.10g}", f"*EXPANSION, ZERO={m.zero:g}"]
    if isinstance(m.alpha, tuple):
        out += [f"{a:.10g}, {T:.10g}" for T, a in m.alpha]
    else:
        out.append(f"{m.alpha:.10g}")
    return out


def _elem_lines(start: int, conn: list[list[int]]) -> list[str]:
    out = []
    for e, c in enumerate(conn, start):
        ids = [e] + c
        out.append(", ".join(map(str, ids[:16])) + ("," if len(ids) > 16 else ""))
        if len(ids) > 16:
            out.append(", ".join(map(str, ids[16:])))
    return out


def solid_deck(job: Path, layers, xb, yb, nz_layer, T0, T1, etype="C3D20R") -> dict:
    """Quarter model of a layered block [0, xb[-1]] x [0, yb[-1]] x [0, sum h]: symmetry on
    x = 0 and y = 0, u_z = 0 at the origin; uniform temperature T0 -> T1."""
    order = 2 if etype.startswith("C3D20") else 1
    zb = [0.0]
    for (m, h), nz in zip(layers, nz_layer):
        zb += list(zb[-1] + np.linspace(0, h, nz + 1)[1:])
    zb = np.array(zb)
    nx, ny, nz = len(xb) - 1, len(yb) - 1, len(zb) - 1
    mesh = box_hex_mesh(1, 1, 1, nx, ny, nz, order)
    gx, gy, gz = (fine(xb), fine(yb), fine(zb)) if order == 2 else (xb, yb, zb)
    xyz = {nid: (gx[i], gy[j], gz[k]) for (i, j, k), nid in mesh.grid_id.items()}
    out = [f"*HEADING\n{job.stem}", "*NODE, NSET=NALL"]
    out += [f"{n}, {x:.12g}, {y:.12g}, {z:.12g}" for n, (x, y, z) in sorted(xyz.items())]
    per = nx * ny
    k0 = 0
    for (m, h), nzl in zip(layers, nz_layer):
        out.append(f"*ELEMENT, TYPE={etype}, ELSET=E{m.name}")
        out += _elem_lines(k0 * per + 1, mesh.elements[k0 * per:(k0 + nzl) * per])
        k0 += nzl
    tol = 1e-9
    sx0 = [n for n, p in xyz.items() if p[0] < tol]
    sy0 = [n for n, p in xyz.items() if p[1] < tol]
    org = [n for n, p in xyz.items() if max(abs(p[0]), abs(p[1]), abs(p[2])) < tol]
    lx = sorted((n for n, p in xyz.items() if p[1] < tol and p[2] < tol), key=lambda n: xyz[n][0])
    ly = sorted((n for n, p in xyz.items() if p[0] < tol and p[2] < tol), key=lambda n: xyz[n][1])
    out += ["*NSET, NSET=SX0", _id_lines(sx0), "*NSET, NSET=SY0", _id_lines(sy0),
            "*NSET, NSET=ORG", _id_lines(org), "*NSET, NSET=LX", _id_lines(lx), "*NSET, NSET=LY", _id_lines(ly)]
    for m, _ in layers:
        out += material_block(m) + [f"*SOLID SECTION, ELSET=E{m.name}, MATERIAL={m.name}"]
    out += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", f"NALL, {T0:g}",
            "*STEP", "*STATIC", "*BOUNDARY", "SX0, 1, 1, 0.", "SY0, 2, 2, 0.", "ORG, 3, 3, 0.",
            "*TEMPERATURE", f"NALL, {T1:g}",
            "*NODE PRINT, NSET=LX", "U", "*NODE PRINT, NSET=LY", "U", "*NODE FILE", "U", "*EL FILE", "S",
            "*END STEP", ""]
    job.parent.mkdir(parents=True, exist_ok=True)
    job.write_text("\n".join(out))
    return {"xyz": xyz, "lx": lx, "ly": ly, "n_nodes": len(xyz), "n_el": len(mesh.elements)}


def plane_deck(job: Path, layers, xb, zb_layers, T0, T1, etype="CPE8") -> dict:
    """2D half model (x-z plane) of a layered strip, symmetry on x = 0, u_z = 0 at the origin.
    zb_layers: element boundaries through each layer, from 0 to its thickness."""
    zb, z0 = [0.0], 0.0
    for (m, h), zl in zip(layers, zb_layers):
        zb += list(z0 + np.asarray(zl)[1:])
        z0 += h
    zb = np.array(zb)
    nz_layer = [len(zl) - 1 for zl in zb_layers]
    gx, gz = fine(np.asarray(xb)), fine(zb)
    nid, xyz = {}, {}
    for k, z in enumerate(gz):
        for i, x in enumerate(gx):
            if i % 2 and k % 2:
                continue
            nid[(i, k)] = len(nid) + 1
            xyz[nid[(i, k)]] = (x, z)
    out = [f"*HEADING\n{job.stem}", "*NODE, NSET=NALL"]
    out += [f"{n}, {x:.12g}, {z:.12g}" for n, (x, z) in sorted(xyz.items())]
    e, k0 = 1, 0
    for (m, h), nzl in zip(layers, nz_layer):
        out.append(f"*ELEMENT, TYPE={etype}, ELSET=E{m.name}")
        for k in range(k0, k0 + nzl):
            for i in range(len(xb) - 1):
                I, K = 2 * i, 2 * k
                c = [(I, K), (I + 2, K), (I + 2, K + 2), (I, K + 2), (I + 1, K), (I + 2, K + 1), (I + 1, K + 2), (I, K + 1)]
                out.append(", ".join(map(str, [e] + [nid[p] for p in c])))
                e += 1
        k0 += nzl
    tol = 1e-12
    sx0 = [n for n, p in xyz.items() if p[0] < tol]
    org = [n for n, p in xyz.items() if p[0] < tol and p[1] < tol]
    zi = sum(h for _, h in layers[:1])
    iface = sorted((n for n, p in xyz.items() if abs(p[1] - zi) < 1e-9), key=lambda n: xyz[n][0])
    bot = sorted((n for n, p in xyz.items() if p[1] < tol), key=lambda n: xyz[n][0])
    out += ["*NSET, NSET=SX0", _id_lines(sx0), "*NSET, NSET=ORG", _id_lines(org),
            "*NSET, NSET=LX", _id_lines(bot)]
    for m, _ in layers:
        out += material_block(m) + [f"*SOLID SECTION, ELSET=E{m.name}, MATERIAL={m.name}", "1."]
    out += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", f"NALL, {T0:g}",
            "*STEP", "*STATIC", "*BOUNDARY", "SX0, 1, 1, 0.", "ORG, 2, 2, 0.",
            "*TEMPERATURE", f"NALL, {T1:g}",
            "*NODE PRINT, NSET=LX", "U", "*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]
    job.parent.mkdir(parents=True, exist_ok=True)
    job.write_text("\n".join(out))
    return {"xyz": xyz, "iface": iface, "lx": bot, "n_nodes": len(xyz)}


def node_prints(dat: Path) -> list[dict[int, np.ndarray]]:
    """Every *NODE PRINT displacement block of the last increment, in deck order."""
    text = dat.read_text()
    blocks = re.split(r"\n\s*displacements \(vx,vy,vz\) for set", text)[1:]
    out = []
    for b in blocks:
        d = {}
        for ln in b.splitlines()[1:]:
            p = ln.split()
            if len(p) == 4 and p[0].isdigit():
                d[int(p[0])] = np.array([float(v) for v in p[1:]])
            elif d and p:
                break
        out.append(d)
    return out


def fit_curvature(s: np.ndarray, w: np.ndarray, smax: float) -> float:
    """kappa from w = w0 - kappa s^2 / 2 over 0 <= s <= smax."""
    k = s <= smax + 1e-12
    c = np.polyfit(s[k] ** 2, w[k], 1)[0]
    return -2 * c


# ----------------------------------------------------------------------------- A. free expansion

def part_A() -> dict:
    """One copper block 1 x 1 x 1 mm (octant, symmetry planes), uniform temperature change."""
    res = {}
    table = ((25.0, 10e-6), (140.0, 10e-6), (160.0, 40e-6), (250.0, 40e-6))   # a glass-transition-like step
    cases = {
        "constant, 25 -> 125": (CU, 25.0, 125.0, CU.alpha * 100.0),
        "alpha(T), ZERO 25, 25 -> 175": (Material("MT", 15e3, 0.3, table, 25.0), 25.0, 175.0, 40e-6 * 150.0),
        "alpha(T), ZERO 25, 175 -> 25": (Material("MT", 15e3, 0.3, table, 25.0), 175.0, 25.0, 0.0 - 40e-6 * 150.0),
        "alpha(T), ZERO 25, 175 -> 100": (Material("MT", 15e3, 0.3, table, 25.0), 175.0, 100.0, 10e-6 * 75.0 - 40e-6 * 150.0),
    }
    print("A. free expansion of a 1 mm cube: u_x at x = 1 / (thermal strain x 1 mm)")
    for name, (m, T0, T1, exact) in cases.items():
        job = RUN / "A" / (re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_") + ".inp")
        info = solid_deck(job, [(m, 1.0)], np.array([0, 1.0]), np.array([0, 1.0]), [1], T0, T1)
        dat = run_ccx(job, vtu=False)
        u = node_prints(dat)[0]
        ux = max(v[0] for n, v in u.items() if abs(info["xyz"][n][0] - 1) < 1e-9) if u else np.nan
        S = parse_frd_nodal_stress(job.with_suffix(".frd"))
        smax = max(np.abs(v).max() for v in S.values())
        integral = None
        if isinstance(m.alpha, tuple):     # what a tangent (instantaneous) alpha table would give
            Ts = np.linspace(min(T0, T1), max(T0, T1), 2001)
            integral = math.copysign(np.trapezoid([m.a(t) for t in Ts], Ts), T1 - T0)
        res[name] = {"fe": ux, "exact_secant": exact, "tangent_reading": integral, "max_stress": smax}
        tang = f"  (tangent reading of the table: {integral:.4e})" if integral is not None else ""
        print(f"  {name:32s} FE {ux:.6e}  secant definition {exact:.6e}  ratio {ux / exact:.6f}  "
              f"max |stress| {smax:.1e} MPa{tang}")
    return res


# ----------------------------------------------------------------------------- B. strip to plate

def part_B(widths=(0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0), L=20.0, h=(0.5, 0.5), dT=-100.0) -> dict:
    layers = [(CU, h[0]), (SI, h[1])]                      # copper below, silicon on top
    beam, plate = multilayer(layers, dT, "beam"), multilayer(layers, dT, "plate")
    kt = timoshenko(layers[0], layers[1], dT)
    print(f"\nB. Si ({h[1]} mm) on Cu ({h[0]} mm), dT = {dT:g} K, L = {L:g} mm")
    print(f"  closed form: beam kappa {beam['kappa']:.6e} /mm (Timoshenko {kt:.6e}), plate {plate['kappa']:.6e} /mm")
    print(f"  silicon top-surface stress: beam {beam['sigma_top']:.3f} MPa, plate {plate['sigma_top']:.3f} MPa")
    rows = []
    for b in widths:
        job = RUN / "B" / f"b{str(b).replace('.', 'p')}.inp"
        hx = 0.25
        xb = np.linspace(0, L / 2, int(round(L / 2 / hx)) + 1)
        ny = max(1, int(round(b / 2 / hx)))
        yb = np.linspace(0, b / 2, ny + 1)
        info = solid_deck(job, layers, xb, yb, [2, 2], 125.0, 125.0 + dT)
        dat = run_ccx(job, vtu=False)
        ux, uy = node_prints(dat)
        sx = np.array([info["xyz"][n][0] for n in info["lx"]])
        wx = np.array([ux[n][2] for n in info["lx"]])
        kx = fit_curvature(sx, wx, L / 4)
        S = parse_frd_nodal_stress(job.with_suffix(".frd"))
        top = next(n for n, p in info["xyz"].items() if p[0] < 1e-9 and p[1] < 1e-9 and abs(p[2] - sum(h)) < 1e-9)
        sxx, syy = S[top][0], S[top][1]
        ky = np.nan
        if b >= 2.0:
            sy = np.array([info["xyz"][n][1] for n in info["ly"]])
            wy = np.array([uy[n][2] for n in info["ly"]])
            ky = fit_curvature(sy, wy, b / 4)
        r = {"b": b, "b_over_h": b / sum(h), "kx": kx, "ky": ky, "kx_beam": kx / beam["kappa"],
             "kx_plate": kx / plate["kappa"], "sxx_top": sxx, "syy_top": syy, "nodes": info["n_nodes"]}
        rows.append(r)
        print(f"  b = {b:5.2f} (b/h {b / sum(h):5.2f}): kappa_x / beam {r['kx_beam']:.5f}, / plate {r['kx_plate']:.5f}"
              + (f", kappa_y / kappa_x {ky / kx:.4f}" if np.isfinite(ky) else "")
              + f";  Si top centre sxx {sxx:8.3f} syy {syy:8.3f} MPa  (sxx / beam {sxx / beam['sigma_top']:.4f}, "
              f"/ plate {sxx / plate['sigma_top']:.4f})  ({info['n_nodes']} nodes)")
    return {"beam": beam, "plate": plate, "timoshenko": kt, "rows": rows}


# ----------------------------------------------------------------------------- C. Stoney

def part_C(films=(0.25, 0.1, 0.05, 0.02, 0.01), hs=0.5, L=10.0, dT=-100.0) -> dict:
    print(f"\nC. Cu film on a Si substrate ({hs} mm), square plate {L:g} mm, dT = {dT:g} K")
    rows = []
    for hf in films:
        layers = [(SI, hs), (CU, hf)]
        exact = multilayer(layers, dT, "plate")["kappa"]
        st = stoney(layers[0], layers[1], dT)
        job = RUN / "C" / f"hf{str(hf).replace('.', 'p')}.inp"
        hx = 0.25
        xb = np.linspace(0, L / 2, int(round(L / 2 / hx)) + 1)
        info = solid_deck(job, layers, xb, xb, [4, 2], 125.0, 125.0 + dT)
        dat = run_ccx(job, vtu=False)
        ux, uy = node_prints(dat)
        sx = np.array([info["xyz"][n][0] for n in info["lx"]])
        kx = fit_curvature(sx, np.array([ux[n][2] for n in info["lx"]]), L / 4)
        rows.append({"hf": hf, "hf_over_hs": hf / hs, "fe": kx, "exact": exact, "stoney": st})
        print(f"  h_f / h_s {hf / hs:6.3f}: FE {kx:.5e}  exact {exact:.5e} (FE/exact {kx / exact:.4f})  "
              f"Stoney {st:.5e} (Stoney/exact {st / exact:.4f})   ({info['n_nodes']} nodes, film element aspect {hx / (hf / 2):.0f})")
    return {"rows": rows}


# ----------------------------------------------------------------------------- D. free edge

def part_D(L=20.0, h=(0.5, 0.5), dT=-100.0, edge_sizes=(0.1, 0.05, 0.025, 0.0125, 0.00625)) -> dict:
    """Plane strain, Cu below Si: interface shear and peel near the free edge x = L/2."""
    layers = [(CU, h[0]), (SI, h[1])]
    cf = multilayer(layers, dT, "strain")
    N_cu = cf["N"][0]
    print(f"\nD. free edge, plane strain, Si on Cu, dT = {dT:g} K: layer force N = {N_cu:.4f} N/mm, "
          f"kappa {cf['kappa']:.6e} /mm")
    rows = []
    for he in edge_sizes:
        # graded towards the corner: along x to the free edge, through each layer to the interface
        nx = int(math.ceil(math.log(0.25 / he) / math.log(1.12))) + 30
        xb = graded(L / 2, nx, ratio=0.25 / he)
        nzl = int(math.ceil(math.log(0.1 / he) / math.log(1.15))) + 4
        zc = graded(h[0], nzl, ratio=0.1 / he)                         # fine at z = h (the interface)
        zs = h[1] - graded(h[1], nzl, ratio=0.1 / he)[::-1]            # fine at z = 0 of the top layer
        job = RUN / "D" / f"he{str(he).replace('.', 'p')}.inp"
        info = plane_deck(job, layers, xb, [zc, zs], 125.0, 125.0 + dT)
        dat = run_ccx(job, vtu=False)
        u = node_prints(dat)[0]
        S = parse_frd_nodal_stress(job.with_suffix(".frd"))
        xi = np.array([info["xyz"][n][0] for n in info["iface"]])
        tau = np.array([S[n][5] for n in info["iface"]])    # szx (frd order: xx yy zz xy yz zx)
        sxz = np.array([S[n][3] for n in info["iface"]])    # 2D in x-y: shear = sxy
        peel = np.array([S[n][1] for n in info["iface"]])   # syy normal to the interface (y up)
        shear = sxz if np.abs(sxz).max() > np.abs(tau).max() else tau
        F = np.trapezoid(shear, xi)
        sx = np.array([info["xyz"][n][0] for n in info["lx"]])
        kx = fit_curvature(sx, np.array([u[n][1] for n in info["lx"]]), L / 4)
        rows.append({"edge_size": he, "tau_edge": float(shear[-1]), "tau_max": float(np.abs(shear).max()),
                     "peel_edge": float(peel[-1]), "shear_integral": float(F), "N": N_cu,
                     "kappa": kx, "kappa_cf": cf["kappa"], "x": xi.tolist(), "tau": shear.tolist(), "peel": peel.tolist()})
        print(f"  edge element {he:7.5f} mm: peel at edge {peel[-1]:9.2f} MPa, |shear| max {np.abs(shear).max():8.2f} MPa, "
              f"integral of shear {F:.4f} N/mm (layer force {N_cu:.4f}, ratio {abs(F / N_cu):.4f}); "
              f"kappa / closed form {kx / cf['kappa']:.5f}  ({info['n_nodes']} nodes)")
    return {"closed_form": cf, "rows": rows}


def plot(res: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 4, figsize=(18, 4.2))
    # B: silicon surface stress against width; curvature
    B = res["B"]
    bh = [r["b_over_h"] for r in B["rows"]]
    a = ax[0]
    a.semilogx(bh, [r["sxx_top"] for r in B["rows"]], "o-", color="C0", label=r"FE $\sigma_{xx}$")
    a.semilogx(bh, [r["syy_top"] for r in B["rows"]], "s-", color="C1", label=r"FE $\sigma_{yy}$")
    a.axhline(B["beam"]["sigma_top"], color="k", ls=":", lw=1, label="beam (uniaxial)")
    a.axhline(B["plate"]["sigma_top"], color="k", ls="--", lw=1, label="plate (equibiaxial)")
    a.set(xlabel="width / thickness", ylabel="Si top-surface stress at the centre (MPa)")
    a.set_title("B. Si on Cu, cooled 100 K: stress depends on width", fontsize=9.5)
    t = a.twinx()
    t.semilogx(bh, [r["kx_plate"] for r in B["rows"]], "^", color="C2", ms=5)
    t.set_ylim(0.99, 1.01)
    t.set_ylabel("curvature FE / closed form (triangles)", color="C2", fontsize=8.5)
    a.legend(fontsize=7.5, loc="lower right")
    a.grid(alpha=0.3, which="both")
    # C: Stoney
    C = res["C"]["rows"]
    a = ax[1]
    r_ = [r["hf_over_hs"] for r in C]
    a.loglog(r_, [r["stoney"] / r["exact"] - 1 for r in C], "o-", color="C3", label="Stoney / exact - 1")
    a.loglog(r_, [abs(r["fe"] / r["exact"] - 1) for r in C], "s-", color="C0", label="|FE / exact - 1|")
    a.set(xlabel="film / substrate thickness", ylabel="relative error of the curvature")
    from matplotlib.ticker import FormatStrFormatter, NullFormatter
    a.xaxis.set_major_formatter(FormatStrFormatter("%g"))
    a.xaxis.set_minor_formatter(NullFormatter())
    a.set_title("C. Cu film on Si: Stoney's formula against the exact solution", fontsize=9.5)
    a.legend(fontsize=7.5)
    a.grid(alpha=0.3, which="both")
    # D: interface stresses near the free edge
    D = res["D"]
    a = ax[2]
    for k, r in enumerate(D["rows"]):
        d = 10.0 - np.array(r["x"])
        sel = d > 1e-6
        c = plt.cm.viridis(k / max(1, len(D["rows"]) - 1))
        a.semilogx(d[sel], np.array(r["tau"])[sel], "-", color=c, lw=1.2, label=f"shear, edge element {r['edge_size']:g} mm")
        a.semilogx(d[sel], np.array(r["peel"])[sel], "--", color=c, lw=1.0)
    a.set(xlabel="distance from the free edge (mm)", ylabel="interface stress (MPa)", xlim=(2e-3, 10))
    a.set_title("D. interface shear (solid) and peel (dashed), plane strain", fontsize=9.5)
    a.legend(fontsize=7)
    a.grid(alpha=0.3, which="both")
    a = ax[3]
    he = [r["edge_size"] for r in D["rows"]]
    a.loglog(he, [abs(r["peel_edge"]) for r in D["rows"]], "o-", label="peel at the edge corner")
    a.loglog(he, [r["tau_max"] for r in D["rows"]], "s-", label="largest interface shear")
    a.loglog(he, [abs(r["shear_integral"] / r["N"]) * 10 for r in D["rows"]], "^-",
             label="integral of shear / layer force (x 10)")
    a.set(xlabel="edge element size (mm)", ylabel="MPa (or ratio x 10)")
    a.set_title("D. refinement at the corner", fontsize=9.5)
    a.invert_xaxis()
    a.legend(fontsize=7.5)
    a.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(RUN / "bimaterial.png", dpi=130)
    print(f"Plot: {RUN / 'bimaterial.png'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parts", nargs="*", default=["A", "B", "C", "D"])
    args = ap.parse_args()
    RUN.mkdir(parents=True, exist_ok=True)
    res = {}
    for p in args.parts:
        res[p] = {"A": part_A, "B": part_B, "C": part_C, "D": part_D}[p]()
    out = RUN / "results.json"
    old = json.loads(out.read_text()) if out.exists() else {}
    old.update(res)
    out.write_text(json.dumps(old, indent=1, default=float))
    if all(k in old for k in ("B", "C", "D")):
        plot(old)


if __name__ == "__main__":
    main()
