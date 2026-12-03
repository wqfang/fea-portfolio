"""Step 5.2: warpage of a molded package against temperature.

A mold-array package (illustrative dimensions and properties, not a specific product):

    substrate   12 x 12 x 0.36 mm, BT laminate, isotropic in-plane equivalent
    die         8 x 8 x 0.30 mm silicon, centred, bonded to the substrate (no die attach layer)
    mold        epoxy mold compound (EMC) over the whole package, 0.70 mm above the substrate
                (0.40 mm over the die); glass transition near 130 C: the modulus falls from
                22 to 1.5 GPa and the expansion coefficient rises from 9 to 35 ppm/K

Stress-free at the molding temperature, 175 C; then any temperature from 25 C (room) to
260 C (reflow peak). Linear elastic with temperature-dependent properties (total form, so
the result at a temperature does not depend on the path), small deflection.

The EMC's expansion is given as datasheet-style tangent values and converted to the secant
values CalculiX expects (step 5.1, part A); --tangent-as-secant shows the error of skipping
the conversion.

Checks: the curvature at the package centre against the closed-form multilayer solution of
its stack (substrate, die, EMC); a two-region estimate of the corner warpage; mesh
refinement; Abaqus decks (C3D8I, under the Learning Edition's 1,000-node cap) with the same
deck run in CalculiX.

Usage (from warpage/):
    uv run package.py                     # reference mesh and the refined mesh
    uv run package.py --collect-abaqus    # add the Abaqus results (after run_all.bat on the VM)
"""
from __future__ import annotations

import argparse
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import bimaterial as B
from fea_common import _id_lines, box_hex_mesh

RUN = B.HERE / "runs" / "package"
T_FREE = 175.0                                   # molding temperature: stress-free
TEMPS = (25, 50, 75, 100, 115, 125, 130, 135, 145, 160, 175, 200, 225, 260)


# ----------------------------------------------------------------------------- materials

@dataclass(frozen=True)
class TMat:
    """Temperature-dependent isotropic material: E(T), nu, tangent alpha(T)."""
    name: str
    E: tuple                     # ((T, E), ...)
    nu: float
    alpha_tan: tuple             # ((T, alpha), ...) instantaneous (tangent) values

    def e(self, T):
        Ts, Es = zip(*self.E)
        return np.interp(T, Ts, Es)

    def a_tan(self, T):
        Ts, As = zip(*self.alpha_tan)
        return np.interp(T, Ts, As)

    def strain(self, T, T0=T_FREE):
        """Thermal strain from the stress-free temperature: integral of the tangent alpha."""
        if abs(T - T0) < 1e-12:
            return 0.0
        Ts = np.linspace(T0, T, 2001)
        return float(np.trapezoid(self.a_tan(Ts), Ts))

    def a_sec(self, T, zero=T_FREE):
        """Secant alpha about the reference temperature (what *EXPANSION, ZERO= expects)."""
        if abs(T - zero) < 1e-9:
            return float(self.a_tan(zero))
        return self.strain(T, zero) / (T - zero)


SI = TMat("SI", ((-40, 130e3), (260, 130e3)), 0.28, ((-40, 2.6e-6), (260, 2.6e-6)))
SUB = TMat("SUB", ((-40, 26e3), (260, 26e3)), 0.20, ((-40, 15e-6), (260, 15e-6)))
EMC = TMat("EMC", ((-40, 22e3), (25, 22e3), (120, 19e3), (140, 1.5e3), (260, 1.0e3)), 0.30,
           ((-40, 9e-6), (125, 9e-6), (135, 35e-6), (260, 35e-6)))
TABLE_T = (-40, -15, 0, 25, 50, 75, 100, 115, 120, 125, 130, 135, 140, 150, 175, 200, 225, 260)
# secant values change with T even where the tangent value is constant, and the solvers hold a
# table's end value beyond it: the table must cover every temperature of the analysis


def material_block(m: TMat, tangent_as_secant: bool = False) -> list[str]:
    out = [f"*MATERIAL, NAME={m.name}", "*ELASTIC"]
    Ts = sorted({t for t, _ in m.E} | set(TABLE_T))
    out += [f"{m.e(t):.8g}, {m.nu:.6g}, {t:g}" for t in Ts]
    out.append(f"*EXPANSION, ZERO={T_FREE:g}")
    a = (lambda t: m.a_tan(t)) if tangent_as_secant else m.a_sec
    out += [f"{a(t):.8g}, {t:g}" for t in TABLE_T]
    return out


# ----------------------------------------------------------------------------- geometry and mesh

@dataclass(frozen=True)
class Package:
    L: float = 12.0              # package edge (mm)
    a: float = 8.0               # die edge
    hs: float = 0.36             # substrate
    hd: float = 0.30             # die
    hm: float = 0.70             # mold height above the substrate

    @property
    def h(self) -> float:
        return self.hs + self.hm


@dataclass(frozen=True)
class Mesh:
    size: float = 0.5            # in-plane element size (mm)
    nz: tuple = (3, 3, 3)        # elements through: substrate, die level, mold over the die
    etype: str = "C3D20R"


UMAT_CCX = B.HERE.parent / "umat" / "bin" / "ccx_2.23_umat_thermoelastic"
PATH_INCR = (160, 145, 135, 130, 125, 115, 100, 75, 50, 25,
             50, 75, 100, 115, 125, 130, 135, 145, 160, 175, 200, 225, 260)


def umat_block(m: TMat, t0: float = T_FREE) -> list[str]:
    """The material as the incremental thermoelastic UMAT (umat/src/umat_thermoelastic.f):
    d(sigma) = C(T) (d(eps) - alpha_tan(T) dT); no *EXPANSION (the UMAT handles it)."""
    Ts = sorted({t for t, _ in m.E} | {t for t, _ in m.alpha_tan})
    vals = [m.nu, t0, len(Ts)] + [v for t in Ts for v in (t, float(m.e(t)), float(m.a_tan(t)))]
    if len(vals) % 8 == 0:      # CalculiX reads a temperature after the constants on their last line:
        vals.append(0.0)        # with full lines it expects one more line; an unused constant avoids it
    lines = [", ".join(f"{v:.8g}" for v in vals[i:i + 8]) + ("," if i + 8 < len(vals) else "") for i in range(0, len(vals), 8)]
    return [f"*MATERIAL, NAME=ABAQUS{m.name}", f"*USER MATERIAL, CONSTANTS={len(vals)}", *lines, "*DEPVAR", "8"]


def write_deck(job: Path, pk: Package, ms: Mesh, temps=TEMPS, tangent_as_secant: bool = False,
               solver: str = "ccx", form: str = "total", dT_max: float = 2.5) -> dict:
    order = 2 if ms.etype.startswith("C3D20") else 1
    na, nb = round(pk.a / 2 / ms.size), round((pk.L - pk.a) / 2 / ms.size)
    xb = np.r_[np.linspace(0, pk.a / 2, na + 1), np.linspace(pk.a / 2, pk.L / 2, nb + 1)[1:]]
    zb = np.r_[np.linspace(0, pk.hs, ms.nz[0] + 1),
               np.linspace(pk.hs, pk.hs + pk.hd, ms.nz[1] + 1)[1:],
               np.linspace(pk.hs + pk.hd, pk.h, ms.nz[2] + 1)[1:]]
    nx, nz = len(xb) - 1, len(zb) - 1
    mesh = box_hex_mesh(1, 1, 1, nx, nx, nz, order)
    gx, gz = (B.fine(xb), B.fine(zb)) if order == 2 else (xb, zb)
    xyz = {nid: (gx[i], gx[j], gz[k]) for (i, j, k), nid in mesh.grid_id.items()}
    sets = {"SUB": [], "SI": [], "EMC": []}
    for e, conn in enumerate(mesh.elements, 1):
        c = np.mean([xyz[n] for n in conn[:8]], axis=0)
        if c[2] < pk.hs:
            sets["SUB"].append(e)
        elif c[2] < pk.hs + pk.hd and c[0] < pk.a / 2 and c[1] < pk.a / 2:
            sets["SI"].append(e)
        else:
            sets["EMC"].append(e)
    tol = 1e-9
    bot = [n for n, p in xyz.items() if p[2] < tol]
    diag = sorted((n for n in bot if abs(xyz[n][0] - xyz[n][1]) < tol), key=lambda n: xyz[n][0])
    edge = sorted((n for n in bot if xyz[n][1] < tol), key=lambda n: xyz[n][0])
    out = [f"*HEADING\n{job.stem}", "*NODE, NSET=NALL"]
    out += [f"{n}, {x:.10g}, {y:.10g}, {z:.10g}" for n, (x, y, z) in sorted(xyz.items())]
    out.append(f"*ELEMENT, TYPE={ms.etype}, ELSET=EALL")
    out += B._elem_lines(1, mesh.elements)
    for name, ids in sets.items():
        out += [f"*ELSET, ELSET=E{name}", _id_lines(ids)]
    # the die element at the centre, top of the die (stress near the die's top centre)
    ctr = min(sets["SI"], key=lambda e: np.linalg.norm(np.mean([xyz[n] for n in mesh.elements[e - 1][:8]], axis=0)
                                                        - [0, 0, pk.hs + pk.hd]))
    out += ["*ELSET, ELSET=ECTR", str(ctr),
            "*NSET, NSET=SX0", _id_lines(n for n, p in xyz.items() if p[0] < tol),
            "*NSET, NSET=SY0", _id_lines(n for n, p in xyz.items() if p[1] < tol),
            "*NSET, NSET=ORG", _id_lines(n for n, p in xyz.items() if max(map(abs, p)) < tol),
            "*NSET, NSET=NDIAG", _id_lines(diag), "*NSET, NSET=NEDGE", _id_lines(edge)]
    for m in (SUB, SI, EMC):
        if form == "incremental" and m is EMC:
            out += umat_block(m) + [f"*SOLID SECTION, ELSET=E{m.name}, MATERIAL=ABAQUS{m.name}"]
        else:
            out += material_block(m, tangent_as_secant) + [f"*SOLID SECTION, ELSET=E{m.name}, MATERIAL={m.name}"]
    out += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", f"NALL, {T_FREE:g}"]
    prev = T_FREE
    for T in temps:
        if form == "incremental":       # small temperature increments, results printed at the step end
            n = max(1, math.ceil(abs(T - prev) / dT_max))
            stat, fq = ["*STATIC, DIRECT", f"{1 / n:.10g}, 1."], ", FREQUENCY=100000"
        else:
            stat, fq = ["*STATIC"], ""
        prev = T
        out += ["*STEP", *stat, "*BOUNDARY", "SX0, 1, 1, 0.", "SY0, 2, 2, 0.", "ORG, 3, 3, 0.",
                "*TEMPERATURE", f"NALL, {T:g}", f"*NODE PRINT, NSET=NDIAG{fq}", "U", f"*NODE PRINT, NSET=NEDGE{fq}", "U",
                f"*EL PRINT, ELSET=ECTR{fq}", "S"]
        if solver == "ccx" and form == "total" and ms.size >= 0.5:
            out += ["*NODE FILE", "U", "*EL FILE", "S"]
        out.append("*END STEP")
    job.parent.mkdir(parents=True, exist_ok=True)
    job.write_text("\n".join(out) + "\n")
    ip = mesh.elements[ctr - 1]
    return {"xyz": xyz, "diag": diag, "edge": edge, "n_nodes": len(xyz), "n_el": len(mesh.elements),
            "ctr": ctr, "temps": list(temps)}


# ----------------------------------------------------------------------------- results

def ccx_steps(dat: Path, n_sets: int = 2) -> list[list[dict]]:
    """Per step: the displacement blocks (NDIAG, NEDGE) and the element stresses of ECTR."""
    text = dat.read_text()
    disp = B.node_prints(dat)
    steps = [disp[i:i + n_sets] for i in range(0, len(disp), n_sets)]
    sblocks = re.split(r"\n\s*stresses \(elem, integ\.pnt\.,sxx,syy,szz,sxy,sxz,syz\) for set", text)[1:]
    S = []
    for b in sblocks:
        rows = []
        for ln in b.splitlines()[1:]:
            p = ln.split()
            if len(p) == 8 and p[0].isdigit():
                rows.append([float(v) for v in p[2:]])
            elif rows and p:
                break
        S.append(np.array(rows))
    return [[*d, s] for d, s in zip(steps, S)]


def summarize(info: dict, steps) -> list[dict]:
    xyz = info["xyz"]
    out = []
    for T, (dg, ed, s) in zip(info["temps"], steps):
        r = np.array([math.hypot(*xyz[n][:2]) for n in info["diag"]])
        wd = np.array([dg[n][2] for n in info["diag"]])
        x = np.array([xyz[n][0] for n in info["edge"]])
        we = np.array([ed[n][2] for n in info["edge"]])
        k_ctr = B.fit_curvature(x, np.array([ed[n][2] for n in info["edge"]]), 1.5)
        out.append({"T": T, "warpage_corner": float(wd[-1]), "warpage_edge_mid": float(we[-1]),
                    "kappa_centre": float(k_ctr), "s_die_top": float(np.mean(s[:, 0])) if len(s) else np.nan,
                    "diag_r": r.tolist(), "diag_w": wd.tolist()})
    return out


# ----------------------------------------------------------------------------- closed form

def stack(T: float, layers, form: str = "total") -> dict:
    """Multilayer plate solution (equibiaxial) at temperature T, layers (material, thickness),
    the thermal strain from the stress-free temperature. form 'total': sigma = E(T) (eps -
    eps_th(T)), as *ELASTIC with temperature-dependent data; 'incremental': d(sigma) = E(T)
    (d(eps) - alpha dT), integrated from the stress-free temperature."""
    if form == "incremental":
        if abs(T - T_FREE) < 1e-12:
            return {"kappa": 0.0}
        Ts = np.linspace(T_FREE, T, 1501)
        rates = [_solve(t, layers, rate=True)[1] for t in Ts]
        return {"kappa": float(np.trapezoid(rates, Ts))}
    return {"kappa": float(_solve(T, layers)[1])}


def _solve(T: float, layers, rate: bool = False):
    A = Bc = D = NT = MT = 0.0
    z0 = 0.0
    for m, h in layers:
        Eb = float(m.e(T)) / (1 - m.nu)
        e = float(m.a_tan(T)) if rate else m.strain(T)
        z1 = z0 + h
        A += Eb * h
        Bc += Eb * (z1**2 - z0**2) / 2
        D += Eb * (z1**3 - z0**3) / 3
        NT += Eb * e * h
        MT += Eb * e * (z1**2 - z0**2) / 2
        z0 = z1
    return np.linalg.solve([[A, Bc], [Bc, D]], [NT, MT])


def two_region(T: float, pk: Package, form: str = "total") -> dict:
    """Corner warpage estimate: spherical bending with the die stack's curvature out to the die
    corner, then the mold-only stack's curvature to the package corner (slope continuous)."""
    k1 = stack(T, [(SUB, pk.hs), (SI, pk.hd), (EMC, pk.hm - pk.hd)], form)["kappa"]
    k2 = stack(T, [(SUB, pk.hs), (EMC, pk.hm)], form)["kappa"]
    r1, r2 = pk.a / 2 * math.sqrt(2), pk.L / 2 * math.sqrt(2)
    w = -(k1 * r1**2 / 2 + k1 * r1 * (r2 - r1) + k2 * (r2 - r1) ** 2 / 2)
    return {"kappa_die": k1, "kappa_mold": k2, "warpage_corner": w}


# ----------------------------------------------------------------------------- Abaqus

def read_abaqus(dat: Path, info: dict) -> list:
    """Per step (NDIAG, NEDGE) displacements and ECTR stresses from an Abaqus .dat."""
    text = dat.read_text(errors="replace")
    parts = re.split(r"S T E P\s+\d+\s+S T A T I C   A N A L Y S I S", text)[1:]
    steps = []
    num = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
    for p in parts:
        node = p[p.find("N O D E   O U T P U T"):] if "N O D E   O U T P U T" in p else ""
        blocks = re.split(r"THE FOLLOWING TABLE IS PRINTED FOR NODES BELONGING TO NODE SET", node)[1:]
        disp = []
        for b in blocks:
            d = {}
            for ln in b.splitlines():
                m = re.match(rf"^\s*(\d+)\s+({num})\s+({num})\s+({num})\s*$", ln)
                if m:
                    d[int(m.group(1))] = np.array([float(v.replace("D", "E")) for v in m.groups()[1:]])
            disp.append(d)
        el = p[p.find("E L E M E N T   O U T P U T"):p.find("N O D E   O U T P U T")]
        rows = []
        for ln in el.splitlines():
            f = ln.split()
            if len(f) == 8 and f[0].isdigit() and f[1].isdigit():
                rows.append([float(v.replace("D", "E")) for v in f[2:]])
        # Abaqus omits nodes whose values are all zero (the fixed origin): fill them in
        disp = [{**{n: np.zeros(3) for n in ids}, **d} for d, ids in zip(disp, (info["diag"], info["edge"]))]
        steps.append([*disp, np.array(rows)])
    return steps


# ----------------------------------------------------------------------------- main

def run(tag: str, pk: Package, ms: Mesh, force: bool = False, **kw) -> list[dict]:
    """Solve one model (results cached in runs/package/<tag>.json; force to recompute)."""
    cache = RUN / f"{tag}.json"
    if cache.exists() and not force:
        return json.loads(cache.read_text())
    job = RUN / f"{tag}.inp"
    info = write_deck(job, pk, ms, **kw)
    dat = B.run_ccx(job, ccx=str(UMAT_CCX) if kw.get("form") == "incremental" else "ccx", vtu=False)
    res = summarize(info, ccx_steps(dat))
    print(f"  {tag}: {info['n_nodes']} nodes, {info['n_el']} {ms.etype}", flush=True)
    cache.write_text(json.dumps(res, default=float))
    return res


def plot(R: dict, pk: Package) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
    T = [r["T"] for r in R["ref"]]
    a = ax[0]
    sty = {"ref": ("C0", "-", "o", "total form, C3D20R 0.5 mm"), "fine": ("C0", ":", None, "total form, C3D20R 0.25 mm"),
           "coarse_ccx": ("C2", "-", "s", "total form, C3D8I 0.67 mm (Abaqus mesh)"),
           "abaqus": ("C3", "--", "x", "total form, Abaqus C3D8I 0.67 mm"),
           "tangent": ("0.6", "-.", None, "total form, CTE table not converted"),
           "incr": ("C1", "-", "D", "incremental (UMAT), C3D20R 0.5 mm")}
    for k, (c, ls, mk, lab) in sty.items():
        if k in R:
            a.plot([r["T"] for r in R[k]], [1e3 * r["warpage_corner"] for r in R[k]], ls=ls, marker=mk, ms=4, color=c, label=lab)
    a.plot(T, [1e3 * r["warpage_corner"] for r in R["two_region"]], "k--", lw=0.8, label="two-region estimate, total")
    a.plot(T, [1e3 * r["warpage_corner"] for r in R["two_region_incr"]], "k-.", lw=0.8, label="two-region estimate, incremental")
    a.axhline(0, color="k", lw=0.5)
    a.axvspan(125, 135, color="0.9", zorder=0)
    a.set(xlabel="temperature (C)", ylabel="corner warpage, corner - centre (um)")
    a.set_title("package warpage (stress-free at 175 C; shaded: glass transition)", fontsize=9.5)
    a.legend(fontsize=6.8, loc="lower right")
    a.grid(alpha=0.3)
    a = ax[1]
    a.plot(T, [1e3 * r["kappa_centre"] for r in R["ref"]], "o", ms=4, color="C0", label="FE, total form")
    a.plot(T, [1e3 * r["kappa_die"] for r in R["two_region"]], "-", color="C0", lw=1, label="multilayer die stack, total")
    a.plot(T, [1e3 * r["kappa_centre"] for r in R["incr"]], "D", ms=4, color="C1", label="FE, incremental")
    a.plot(T, [1e3 * r["kappa_die"] for r in R["two_region_incr"]], "-", color="C1", lw=1, label="multilayer die stack, incremental")
    a.axhline(0, color="k", lw=0.5)
    a.axvspan(125, 135, color="0.9", zorder=0)
    a.set(xlabel="temperature (C)", ylabel="curvature at the centre (1/m)")
    a.set_title("curvature at the package centre", fontsize=9.5)
    a.legend(fontsize=7.5)
    a.grid(alpha=0.3)
    a = ax[2]
    for k, ls in (("ref", "-"), ("incr", "--")):
        for r in R[k]:
            if r["T"] in (25, 260):
                a.plot(r["diag_r"], 1e3 * np.array(r["diag_w"]), ls, color="C3" if r["T"] == 260 else "C0",
                       label=f"{r['T']} C, {'total' if k == 'ref' else 'incremental'}")
    a.axvline(pk.a / 2 * math.sqrt(2), color="0.5", ls=":", lw=0.8)
    a.text(pk.a / 2 * math.sqrt(2), a.get_ylim()[0], " die corner", fontsize=7.5, color="0.4", va="bottom")
    a.set(xlabel="distance from the centre along the diagonal (mm)", ylabel="w of the package bottom (um)")
    a.set_title("profile along the diagonal", fontsize=9.5)
    a.legend(fontsize=7.5)
    a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN / "package.png", dpi=130)
    print(f"Plot: {RUN / 'package.png'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--collect-abaqus", action="store_true")
    ap.add_argument("--force", action="store_true", help="recompute cached runs")
    args = ap.parse_args()
    pk = Package()
    RUN.mkdir(parents=True, exist_ok=True)
    R = {}
    print("Package warpage, stress-free at 175 C")
    R["ref"] = run("ref", pk, Mesh(), args.force)
    R["fine"] = run("fine", pk, Mesh(size=0.25, nz=(6, 6, 6)), args.force)
    R["tangent"] = run("tangent", pk, Mesh(), args.force, tangent_as_secant=True)
    coarse = Mesh(size=2 / 3, nz=(2, 2, 2), etype="C3D8I")
    R["coarse_ccx"] = run("coarse_c3d8i", pk, coarse, args.force)
    path = run("incr", pk, Mesh(), args.force, temps=PATH_INCR, form="incremental")
    by_T = {r["T"]: r for r in path}          # the heating branch (identical to the cooling one)
    R["incr"] = [by_T[T] for T in TEMPS]
    R["incr_path_check"] = max(abs(a["warpage_corner"] - by_T[a["T"]]["warpage_corner"]) for a in path)
    abq = RUN / "abaqus"
    info = write_deck(abq / "pkg_c3d8i.inp", pk, coarse, solver="abaqus")
    (abq / "run_all.bat").write_text("call abaqus job=pkg_c3d8i interactive\r\n")
    if args.collect_abaqus:
        R["abaqus"] = summarize(info, read_abaqus(abq / "pkg_c3d8i.dat", info))
    R["two_region"] = [{"T": T, **two_region(T, pk)} for T in TEMPS]
    R["two_region_incr"] = [{"T": T, **two_region(T, pk, "incremental")} for T in TEMPS]
    print(f"  incremental run: cooling and heating branches differ by at most {1e3 * R['incr_path_check']:.4f} um")
    print("\n   T | corner warpage (um): total ref  fine  C3D8I" + ("  Abaqus" if "abaqus" in R else "")
          + "  not-converted  incremental | centre curvature (1/m): total FE / closed, incremental FE / closed"
          + " | Si top stress (MPa): total, incremental")
    for i, T in enumerate(TEMPS):
        g = lambda k: 1e3 * R[k][i]["warpage_corner"]
        row = f"{T:5.0f} | {g('ref'):32.2f} {g('fine'):6.2f} {g('coarse_ccx'):6.2f}"
        if "abaqus" in R:
            row += f" {g('abaqus'):7.2f}"
        row += f" {g('tangent'):14.2f} {g('incr'):12.2f} | {1e3 * R['ref'][i]['kappa_centre']:44.3f} / " \
               f"{1e3 * R['two_region'][i]['kappa_die']:6.3f}, {1e3 * R['incr'][i]['kappa_centre']:6.3f} / " \
               f"{1e3 * R['two_region_incr'][i]['kappa_die']:6.3f} | {R['ref'][i]['s_die_top']:7.1f}, {R['incr'][i]['s_die_top']:6.1f}"
        print(row)
    (RUN / "results.json").write_text(json.dumps(R, indent=1, default=float))
    plot(R, pk)


if __name__ == "__main__":
    main()
