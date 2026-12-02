"""Project 3, step 3.2: steel ball dropped on a cover glass bonded to a frame.

A 20 mm steel ball (32.9 g) falls on the centre of a 70 x 150 x 0.6 mm aluminosilicate
cover glass. The glass is bonded along its edges, on its back face, by a 2 mm wide,
0.15 mm thick adhesive band to a rigid frame. Quarter model (symmetry about x = 0 and
y = 0), glass and adhesive meshed with solid elements, frictionless penalty contact.

Only a patch of the ball's lower surface is modelled (the plate's bending, not the
contact, governs the response). In the static run the patch is a rigid body driven
through a reference node. In the drop runs it is a "heavy" elastic block (100 x the
stiffness of steel, density set to carry a quarter of the ball's mass), because a
CalculiX rigid body with a point mass diverges in implicit dynamics.

Runs
    static   the ball pushed into the glass quasi-statically (large deflection):
             force F(d) and back-face stress against the ball's travel d. With energy
             conservation, int F dd = m v0^2 / 2, this gives the quasi-static estimate
             of the peak force and stress for any drop height, without plate inertia.
    drop     implicit dynamics from first contact at v0 = sqrt(2 g h) until the ball
             leaves: contact force, ball velocity, glass centre deflection, back-face
             maximum principal stress, energies.

Usage (from impact/)
    uv run cover_glass.py --static                 # F(d) and stress, quasi-static estimate
    uv run cover_glass.py --drop 10                # drop from 10 cm
    uv run cover_glass.py --static --adh-element C3D8 --adh-layers 4 --band-elements 4   # adhesive mesh check
    uv run cover_glass.py --abaqus 10 30 50        # Abaqus/Explicit decks (SC8R, rigid ball)
    uv run cover_glass.py --report-only            # tables and plot from existing runs
"""
from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verification"))
from fea_common import _id_lines, run_ccx  # noqa: E402
from frd2vtu import read_frd  # noqa: E402

# Units: mm, tonne, s, N, MPa
A, B, H = 35.0, 75.0, 0.6                  # quarter glass: half width, half length, thickness
W_ADH, T_ADH = 2.0, 0.15                   # adhesive band width and thickness
E_G, NU_G, RHO_G = 71_500.0, 0.22, 2.42e-9  # aluminosilicate glass
E_ADH, NU_ADH, RHO_ADH = 10.0, 0.45, 1.1e-9  # adhesive (nominal; varied in step 3.3)
R_BALL = 10.0
M_BALL = 7.85e-9 * 4.0 / 3.0 * math.pi * R_BALL**3   # 32.9 g steel ball
G = 9810.0                                 # mm/s^2
K_PEN = 1e7                                # contact penalty (MPa/mm)
PATCH = 1.6                                # half-size of the ball's contact patch (mm)
PATCH_T = 1.0                              # patch thickness (mm)
E_HEAVY = 2.1e7                            # 'heavy' ball patch: 100 x steel, effectively rigid
SLAVE_R = 2.4                              # glass top faces within this x, y are slave faces
RUN = HERE / "runs" / "cover_glass"
COH_EXE = HERE.parent / "umat" / "bin" / "ccx_2.23_umat_cohesive"   # ccx with umat_cohesive.f (step 3.4)
COH_ETA, COH_EIP = 2.284, 0.02       # BK exponent; in-plane modulus of the cohesive layer (MPa)

LEVELS = {  # core element size, growth ratio, max size, glass layers, adhesive layers
    0: dict(h0=0.40, ratio=1.35, hmax=5.0, nz=1, nza=1),   # Abaqus/Explicit, SC8R, < 1,000 nodes
    1: dict(h0=0.10, ratio=1.25, hmax=3.0, nz=4, nza=1),
    2: dict(h0=0.05, ratio=1.18, hmax=2.0, nz=6, nza=2),
}


# ----------------------------------------------------------------------------- mesh

def graded(L: float, h0: float, ratio: float, hmax: float, core: float, band: float,
           nband: int | None = None) -> list[float]:
    """Coordinates 0..L: uniform h0 up to `core`, geometric growth to hmax, refitted so a
    grid line falls at L - band; the adhesive band itself gets elements of at most 1 mm."""
    xs = [0.0]
    while xs[-1] < core - 1e-9:
        xs.append(xs[-1] + h0)
    target, h = L - band, h0
    sizes = []
    while xs[-1] + sum(sizes) < target - 1e-9:
        h = min(h * ratio, hmax)
        sizes.append(h)
    over = xs[-1] + sum(sizes) - target
    if len(sizes) > 1 and sizes[-1] - over < 0.5 * sizes[-2]:
        over -= sizes.pop()                  # drop a sliver, stretch the rest
    scale = (target - xs[-1]) / sum(sizes)
    for s in sizes:
        xs.append(xs[-1] + s * scale)
    xs[-1] = target
    nb = nband or max(2, math.ceil(band / 1.0))
    xs += [target + band * (k + 1) / nb for k in range(nb)]
    return xs


def refine(c: list[float]) -> list[float]:
    out = []
    for a, b in zip(c[:-1], c[1:]):
        out += [a, 0.5 * (a + b)]
    return out + [c[-1]]


HEX8 = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
HEX20 = HEX8 + [(0.5, 0, 0), (1, 0.5, 0), (0.5, 1, 0), (0, 0.5, 0),
                (0.5, 0, 1), (1, 0.5, 1), (0.5, 1, 1), (0, 0.5, 1),
                (0, 0, 0.5), (1, 0, 0.5), (1, 1, 0.5), (0, 1, 0.5)]


def build(level: int, etype: str, nza: int | None = None, nband: int | None = None,
          w_adh: float = W_ADH) -> dict:
    """nza, nband: override the adhesive layers through its thickness and elements across the band;
    w_adh: width of the adhesive band (mm)."""
    p = dict(LEVELS[level])
    if nza:
        p["nza"] = nza
    order = 2 if etype.startswith("C3D20") else 1
    X = graded(A, p["h0"], p["ratio"], p["hmax"], 0.5, w_adh, nband)
    Y = graded(B, p["h0"], p["ratio"], p["hmax"], 0.5, w_adh, nband)
    Z = list(np.linspace(-T_ADH, 0.0, p["nza"] + 1)) + list(np.linspace(0.0, H, p["nz"] + 1))[1:]
    nza = p["nza"]
    f = order                                   # fine-grid index multiplier
    Xf, Yf, Zf = (refine(c) if order == 2 else c for c in (X, Y, Z))
    ids: dict[tuple[int, int, int], int] = {}
    xyz: dict[int, tuple[float, float, float]] = {}

    def nid(i, j, k):
        key = (i, j, k)
        if key not in ids:
            ids[key] = len(ids) + 1
            xyz[ids[key]] = (Xf[i], Yf[j], Zf[k])
        return ids[key]

    pattern = HEX20 if order == 2 else HEX8
    glass, adh = [], []
    xb, yb = X.index(A - w_adh), Y.index(B - w_adh)
    for k in range(len(Z) - 1):
        for j in range(len(Y) - 1):
            for i in range(len(X) - 1):
                is_adh = k < nza
                if is_adh and i < xb and j < yb:
                    continue
                conn = [nid(f * i + int(f * a), f * j + int(f * b), f * k + int(f * c)) for a, b, c in pattern]
                (adh if is_adh else glass).append(conn)
    n_glass_nodes = len(ids)
    kz0, kzt = f * nza, f * (len(Z) - 1)
    m = {
        "xyz": xyz, "glass": glass, "adh": adh, "etype": etype, "level": level,
        "nodes_x0": [n for (i, j, k), n in ids.items() if i == 0],
        "nodes_y0": [n for (i, j, k), n in ids.items() if j == 0],
        "frame": [n for (i, j, k), n in ids.items() if k == 0],
        "back": [n for (i, j, k), n in ids.items() if k == kz0],
        "back_centre": ids[(0, 0, kz0)], "top_centre": ids[(0, 0, kzt)],
        "n_x": len(X) - 1, "n_y": len(Y) - 1,
    }
    # glass top faces near the impact point (contact slave surface): face S2 of top-layer elements
    m["slave"] = [len(adh) + e + 1 for e, c in enumerate(glass)
                  if abs(xyz[c[4]][2] - H) < 1e-12 and xyz[c[0]][0] < SLAVE_R - 1e-9 and xyz[c[0]][1] < SLAVE_R - 1e-9]
    # rigid ball: one layer of C3D8 under the lower sphere surface, x, y in [0, PATCH]
    nb = max(8, math.ceil(PATCH / p["h0"]))
    s = np.linspace(0.0, PATCH, nb + 1)
    off = 10 ** len(str(n_glass_nodes))
    bid = {}
    for j, y in enumerate(s):
        for i, x in enumerate(s):
            zs = H + R_BALL - math.sqrt(R_BALL**2 - x * x - y * y)
            for k, z in enumerate((zs, zs + PATCH_T)):
                bid[(i, j, k)] = off + len(bid) + 1
                xyz[bid[(i, j, k)]] = (float(x), float(y), z)
    m["ball"] = [[bid[(i + a, j + b, c)] for a, b, c in HEX8] for j in range(nb) for i in range(nb)]
    m["ball_nodes"] = sorted(bid.values())
    m["ball_x0"] = [n for (i, j, k), n in bid.items() if i == 0]
    m["ball_y0"] = [n for (i, j, k), n in bid.items() if j == 0]
    m["ball_top_centre"] = bid[(0, 0, 1)]
    m["ref"], m["rot"] = 2 * off + 1, 2 * off + 2
    xyz[m["ref"]] = (0.0, 0.0, H + R_BALL)
    xyz[m["rot"]] = (0.0, 0.0, H + R_BALL)
    m["n_nodes"] = n_glass_nodes
    return m


# ----------------------------------------------------------------------------- deck

def _elements(o: list[str], etype: str, elset: str, conns: list[list[int]], first: int) -> None:
    o.append(f"*ELEMENT, TYPE={etype}, ELSET={elset}")
    for k, c in enumerate(conns):
        ids = [first + k, *c]
        o.append(", ".join(map(str, ids[:16])) + ("," if len(ids) > 16 else ""))
        if len(ids) > 16:
            o.append(", ".join(map(str, ids[16:])))


def adhesive_material(e_adh: float = E_ADH) -> list[str]:
    """Neo-Hookean adhesive with the small-strain modulus e_adh and Poisson's ratio NU_ADH.
    A linear *ELASTIC material with NLGEOM (St Venant-Kirchhoff) softens and collapses in
    strong compression, which the glass edge causes where it pivots on the band (README)."""
    c10 = e_adh / (4 * (1 + NU_ADH))                   # G / 2
    d1 = 2 / (e_adh / (3 * (1 - 2 * NU_ADH)))          # 2 / K
    return ["*MATERIAL, NAME=ADHESIVE", "*HYPERELASTIC, NEO HOOKE", f"{c10:.6g}, {d1:.6g}",
            "*DENSITY", f"{RHO_ADH}"]


def cohesive_material(coh: dict) -> list[str]:
    """The adhesive band as a cohesive layer (umat/src/umat_cohesive.f, step 3.4): PROPS T0,
    KN, KS, TN, TS, GIC, GIIC, ETA, EIP, VISC. Without strengths it does not damage."""
    props = [T_ADH, coh["kn"], coh["ks"], coh.get("tn", 1e4), coh.get("ts", 1e4), coh.get("gic", 1e6),
             coh.get("giic", 1e6), COH_ETA, COH_EIP, coh.get("visc", 0.0)]
    return ["*MATERIAL, NAME=ABAQUSNL_COH", "*USER MATERIAL, CONSTANTS=10",
            ", ".join(f"{v:.10g}" for v in props[:8]), ", ".join(f"{v:.10g}" for v in props[8:]),
            "*DEPVAR", "4", "*DENSITY", f"{RHO_ADH}"]


def deck(m: dict, kind: str, v0: float = 0.0, d_max: float = 0.0, t_end: float = 0.0,
         dt: float = 0.0, e_adh: float = E_ADH, frd_every: int = 5, ball: str = "rigid",
         k_pen: float = K_PEN, direct: bool = False, coh: dict | None = None) -> str:
    """kind: 'static' (ball pushed down by d_max) or 'drop' (initial velocity v0).
    ball: 'rigid' (rigid body + point mass at the centre) or 'heavy' (the patch is an
    elastic block 100 x stiffer than steel whose density gives it the quarter ball's mass)."""
    heavy = ball == "heavy"
    skip = {m["ref"], m["rot"]} if heavy else set()
    o = [f"*HEADING\ncover glass, {kind}, {m['etype']} level {m['level']}, {ball} ball", "*NODE, NSET=NALL"]
    o += [f"{n}, {x:.10g}, {y:.10g}, {z:.10g}" for n, (x, y, z) in sorted(m["xyz"].items()) if n not in skip]
    na, ng = len(m["adh"]), len(m["glass"])
    _elements(o, m.get("etype_adh", m["etype"]), "EADH", m["adh"], 1)
    _elements(o, m["etype"], "EGLASS", m["glass"], na + 1)
    _elements(o, "C3D8", "EBALL", m["ball"], na + ng + 1)
    if not heavy:
        o += ["*ELEMENT, TYPE=MASS, ELSET=EMASS", f"{na + ng + len(m['ball']) + 1}, {m['ref']}"]
    ref = m["ball_top_centre"] if heavy else m["ref"]
    bx, by = (m["ball_x0"], m["ball_y0"]) if heavy else ([], [])
    for name, ids in (("NX0", m["nodes_x0"] + bx), ("NY0", m["nodes_y0"] + by), ("NFRAME", m["frame"]),
                      ("NBACK", m["back"]), ("NBALL", m["ball_nodes"]), ("NREF", [ref]),
                      ("NCB", [m["back_centre"]])):
        o += [f"*NSET, NSET={name}", _id_lines(sorted(ids))]
    o += ["*SURFACE, NAME=SGLASS, TYPE=ELEMENT"] + [f"{e}, S2" for e in m["slave"]]
    o += ["*SURFACE, NAME=SBALL, TYPE=ELEMENT"] + [f"{na + ng + k + 1}, S1" for k in range(len(m["ball"]))]
    o += ["*MATERIAL, NAME=GLASS", "*ELASTIC", f"{E_G}, {NU_G}", "*DENSITY", f"{RHO_G}",
          *(cohesive_material(coh) if coh else adhesive_material(e_adh)),
          "*MATERIAL, NAME=BALL", "*ELASTIC", f"{E_HEAVY if heavy else 210000.0}, 0.3",
          "*DENSITY", f"{M_BALL / 4 / (PATCH * PATCH * PATCH_T) if heavy else 1e-12:.10g}",
          "*SOLID SECTION, ELSET=EGLASS, MATERIAL=GLASS",
          f"*SOLID SECTION, ELSET=EADH, MATERIAL={'ABAQUSNL_COH' if coh else 'ADHESIVE'}",
          "*SOLID SECTION, ELSET=EBALL, MATERIAL=BALL"]
    if not heavy:
        o += ["*MASS, ELSET=EMASS", f"{M_BALL / 4:.10g}",
              f"*RIGID BODY, NSET=NBALL, REF NODE={m['ref']}, ROT NODE={m['rot']}"]
    o += ["*SURFACE INTERACTION, NAME=FRICTIONLESS",
          "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR", f"{k_pen:.6g},",
          "*CONTACT PAIR, INTERACTION=FRICTIONLESS, TYPE=SURFACE TO SURFACE", "SGLASS, SBALL",
          "*BOUNDARY", "NX0, 1, 1, 0.", "NY0, 2, 2, 0.", "NFRAME, 1, 3, 0."]
    if not heavy:
        o += [f"{m['ref']}, 1, 2, 0.", f"{m['rot']}, 1, 3, 0."]
    if kind == "static":
        o += ["*STEP, NLGEOM, INC=1000", "*STATIC", "0.02, 1., 1e-6, 0.02",
              "*BOUNDARY", f"{'NBALL' if heavy else m['ref']}, 3, 3, {-d_max:.6g}"]
    else:
        o += ["*INITIAL CONDITIONS, TYPE=VELOCITY", f"NBALL, 3, {-v0:.10g}"]
        if not heavy:
            o.append(f"{m['ref']}, 3, {-v0:.10g}")
        o.append("*STEP, NLGEOM, INC=100000")
        o += (["*DYNAMIC, DIRECT", f"{dt:.6g}, {t_end:.6g}"] if direct else
              ["*DYNAMIC", f"{dt / 10:.6g}, {t_end:.6g}, 1e-10, {dt:.6g}"])
    o += ["*NODE PRINT, NSET=NREF, FREQUENCY=1", "U, V" if kind == "drop" else "U",
          "*NODE PRINT, NSET=NCB, FREQUENCY=1", "U",
          "*CONTACT PRINT, SLAVE=SGLASS, MASTER=SBALL, FREQUENCY=1", "CF",
          f"*NODE FILE, NSET=NBACK, FREQUENCY={1 if kind == 'static' else frd_every}", "U",
          f"*EL FILE, NSET=NBACK, FREQUENCY={1 if kind == 'static' else frd_every}", "S"]
    if kind == "drop":
        o += ["*EL PRINT, ELSET=EGLASS, TOTALS=ONLY, FREQUENCY=1", "ELSE, ELKE",
              "*EL PRINT, ELSET=EADH, TOTALS=ONLY, FREQUENCY=1", "ELSE, ELKE",
              "*EL PRINT, ELSET=EBALL, TOTALS=ONLY, FREQUENCY=1", "ELSE, ELKE"]
    if coh:   # tractions and damage in the cohesive layer, every increment
        o += ["*EL PRINT, ELSET=EADH, FREQUENCY=1", "S, SDV"]
    o += ["*END STEP", ""]
    return "\n".join(o)


def abaqus_deck(m: dict, v0: float, t_end: float, e_adh: float = E_ADH, n_out: int = 2000,
                n_field: int = 100) -> tuple[str, int]:
    """Abaqus/Explicit: glass as one layer of SC8R continuum shells, adhesive C3D8R, ball a
    discrete rigid R3D4 patch with a point mass; only nodes that elements use are written."""
    ball_r3d4 = [c[:4] for c in m["ball"]]                  # lower sphere surface of the patch
    used = sorted({n for c in m["glass"] + m["adh"] + ball_r3d4 for n in c} | {m["ref"]})
    na, ng = len(m["adh"]), len(m["glass"])
    o = [f"*HEADING\ncover glass drop, Abaqus/Explicit, SC8R glass, v0 = {v0:g} mm/s", "*NODE, NSET=NALL"]
    o += [f"{n}, {m['xyz'][n][0]:.10g}, {m['xyz'][n][1]:.10g}, {m['xyz'][n][2]:.10g}" for n in used]
    _elements(o, "C3D8R", "EADH", m["adh"], 1)
    _elements(o, "SC8R", "EGLASS", m["glass"], na + 1)
    _elements(o, "R3D4", "EBALL", ball_r3d4, na + ng + 1)
    o += ["*ELEMENT, TYPE=MASS, ELSET=EMASS", f"{na + ng + len(ball_r3d4) + 1}, {m['ref']}"]
    keep = set(used)
    for name, ids in (("NX0", m["nodes_x0"]), ("NY0", m["nodes_y0"]), ("NFRAME", m["frame"]),
                      ("NREF", [m["ref"]]), ("NCB", [m["back_centre"]])):
        o += [f"*NSET, NSET={name}", _id_lines(sorted(n for n in ids if n in keep))]
    o += ["*SURFACE, NAME=SGLASS, TYPE=ELEMENT"] + [f"{e}, S2" for e in m["slave"]]
    # R3D4 facets are ordered counterclockwise seen from +z: their normal points into the
    # ball, so the face that meets the glass is SNEG
    o += ["*SURFACE, NAME=SBALL, TYPE=ELEMENT", "EBALL, SNEG"]
    o += ["*MATERIAL, NAME=GLASS", "*ELASTIC", f"{E_G}, {NU_G}", "*DENSITY", f"{RHO_G}",
          *adhesive_material(e_adh),
          "*SHELL SECTION, ELSET=EGLASS, MATERIAL=GLASS", f"{H}, 5",
          "*SOLID SECTION, ELSET=EADH, MATERIAL=ADHESIVE",
          "*MASS, ELSET=EMASS", f"{M_BALL / 4:.10g}",
          f"*RIGID BODY, REF NODE={m['ref']}, ELSET=EBALL",
          "*SURFACE INTERACTION, NAME=FRICTIONLESS",
          "*BOUNDARY", "NX0, 1, 1, 0.", "NY0, 2, 2, 0.", "NFRAME, 1, 3, 0.",
          f"{m['ref']}, 1, 2, 0.", f"{m['ref']}, 4, 6, 0.",
          "*INITIAL CONDITIONS, TYPE=VELOCITY", f"{m['ref']}, 3, {-v0:.10g}",
          "*STEP, NLGEOM=YES", "*DYNAMIC, EXPLICIT", f", {t_end:.6g}",
          # Abaqus/Explicit: *CONTACT PAIR is step-dependent, and history *CONTACT OUTPUT
          # takes NSET, CPSET or SURFACE (not SLAVE/MASTER)
          "*CONTACT PAIR, INTERACTION=FRICTIONLESS, MECHANICAL CONSTRAINT=PENALTY, CPSET=CPBALL",
          "SGLASS, SBALL",
          f"*OUTPUT, HISTORY, TIME INTERVAL={t_end / n_out:.6g}",
          "*NODE OUTPUT, NSET=NREF", "U3, V3",
          "*NODE OUTPUT, NSET=NCB", "U3",
          "*CONTACT OUTPUT, CPSET=CPBALL", "CFN",
          "*ENERGY OUTPUT", "ALLKE, ALLIE, ALLAE, ALLVD, ALLWK, ETOTAL",
          f"*OUTPUT, FIELD, TIME INTERVAL={t_end / n_field:.6g}",
          "*NODE OUTPUT", "U",
          "*ELEMENT OUTPUT, ELSET=EGLASS", "S",
          "*END STEP", ""]
    return "\n".join(o), len(used)


# ----------------------------------------------------------------------------- results

_NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"


def _blocks(dat: str, head: str) -> list[tuple[float, list[list[float]]]]:
    """[(time, rows)] for every print block whose header starts with `head`."""
    out = []
    for mt in re.finditer(r"^ " + re.escape(head) + r".*?time\s+(" + _NUM + r")\s*\n\s*\n((?:\s*" + _NUM + r"(?:\s+" + _NUM + r")*\s*\n)+)", dat, re.M):
        rows = [[float(v) for v in ln.split()] for ln in mt.group(2).strip().splitlines()]
        out.append((float(mt.group(1)), rows))
    return out


def histories(job: Path) -> dict[str, np.ndarray]:
    dat = job.with_suffix(".dat").read_text()
    h = {}
    # contact force: "statistics for slave set ... and time t", "total surface force ...", blank,
    # then fx fy fz mx my mz; x 4 for the whole glass
    cf = re.findall(r"statistics for slave set.*?time\s+(" + _NUM + r")\s*\n\s*total surface force[^\n]*\n\s*\n\s*("
                    + _NUM + r")\s+(" + _NUM + r")\s+(" + _NUM + ")", dat)
    h["t"] = np.array([0.0] + [float(c[0]) for c in cf])
    h["F"] = np.array([0.0] + [4.0 * abs(float(c[3])) for c in cf])
    u = {t: r for t, r in _blocks(dat, "displacements (vx,vy,vz) for set NREF")}
    h["d_ball"] = np.array([0.0] + [-u[t][0][3] for t in h["t"][1:]])
    ucb = {t: r for t, r in _blocks(dat, "displacements (vx,vy,vz) for set NCB")}
    h["w_back"] = np.array([0.0] + [-ucb[t][0][3] for t in h["t"][1:]])
    v = {t: r for t, r in _blocks(dat, "velocities (vx,vy,vz) for set NREF")}
    if v:
        h["v_ball"] = np.array([np.nan] + [-v[t][0][3] for t in h["t"][1:]])
    for name, key in (("EGLASS", "glass"), ("EADH", "adh"), ("EBALL", "ball")):
        for q, lab in (("internal energy", "U"), ("kinetic energy", "K")):
            b = {t: r for t, r in _blocks(dat, f"total {q} for set {name}")}
            if b:
                h[f"{lab}_{key}"] = np.array([0.0] + [4.0 * b[t][0][0] if t in b else np.nan for t in h["t"][1:]])
    return h


def back_stress(job: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per frd frame: time, max principal stress over the back face, and at its centre."""
    nodes, _, res, = read_frd(job.with_suffix(".frd"))
    ts, smax, scen = [0.0], [0.0], [0.0]
    for name, _, d, t in res:
        if name != "STRESS":
            continue
        ids = np.array(list(d))
        S = np.array([d[n][:6] for n in ids])   # xx yy zz xy yz zx
        T = np.zeros((len(ids), 3, 3))
        T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = S[:, 0], S[:, 1], S[:, 2]
        T[:, 0, 1] = T[:, 1, 0] = S[:, 3]
        T[:, 1, 2] = T[:, 2, 1] = S[:, 4]
        T[:, 0, 2] = T[:, 2, 0] = S[:, 5]
        p1 = np.linalg.eigvalsh(T)[:, -1]
        ts.append(t)
        smax.append(float(p1.max()))
        scen.append(float(p1[np.argmin([sum(c * c for c in nodes[n][:2]) for n in ids])]))
    return np.array(ts), np.array(smax), np.array(scen)


def quasi_static(F: np.ndarray, d: np.ndarray, energy: float) -> float:
    """Ball travel at which the static work int F dd reaches `energy` (N mm)."""
    W = np.concatenate([[0.0], np.cumsum(0.5 * (F[1:] + F[:-1]) * np.diff(d))])
    if energy > W[-1]:
        raise ValueError(f"static run too short: work {W[-1]:.2f} < {energy:.2f} N mm")
    return float(np.interp(energy, W, d))


# ----------------------------------------------------------------------------- estimates

D_PLATE = E_G * H**3 / (12 * (1 - NU_G**2))


def plate_impedance_force(v0: float) -> float:
    """Zener: an infinite plate under a point force F moves at F / (8 sqrt(D rho h)); a ball
    meeting it at v0 through a stiff (Hertz) contact therefore first pushes with this force."""
    return 8.0 * math.sqrt(D_PLATE * RHO_G * H) * v0


def drop_energy(hcm: float) -> float:
    return M_BALL * G * hcm * 10.0                    # N mm, = m v0^2 / 2


def static_curves(job: Path) -> dict[str, np.ndarray]:
    """Static run: ball travel d, force F, back-centre deflection, and back-face stresses
    interpolated to the printed increments."""
    h = histories(job)
    ts, smax, scen = back_stress(job)
    h["s_max"] = np.interp(h["t"], ts, smax)
    h["s_cen"] = np.interp(h["t"], ts, scen)
    h["W"] = np.concatenate([[0.0], np.cumsum(0.5 * (h["F"][1:] + h["F"][:-1]) * np.diff(h["d_ball"]))])
    return h


def quasi_static_estimate(st: dict, hcm: float) -> dict[str, float]:
    E = drop_energy(hcm)
    if E > st["W"][-1]:
        return {}
    d = float(np.interp(E, st["W"], st["d_ball"]))
    return {"d": d, "F": float(np.interp(d, st["d_ball"], st["F"])),
            "w": float(np.interp(d, st["d_ball"], st["w_back"])),
            "s_max": float(np.interp(d, st["d_ball"], st["s_max"])),
            "s_cen": float(np.interp(d, st["d_ball"], st["s_cen"]))}


# ----------------------------------------------------------------------------- report

def drop_summary(job: Path, hcm: float) -> tuple[dict, dict, tuple]:
    h = histories(job)
    v0 = math.sqrt(2 * G * hcm * 10)
    ts, smax, scen = back_stress(job)
    k = int(np.argmax(h["F"]))
    on = np.nonzero(h["F"] > 1e-3 * h["F"][k])[0]
    left = on[-1] + 1 < len(h["t"])                          # contact ended inside the run
    E0 = drop_energy(hcm)                                    # whole ball; energies are x 4
    Etot = sum(h[k] for k in ("K_ball", "U_ball", "K_glass", "U_glass", "K_adh", "U_adh"))
    return {"drop_cm": hcm, "v0_m_s": v0 / 1000, "F_max": h["F"][k], "t_F_max_ms": h["t"][k] * 1e3,
            "w_max": float(h["w_back"].max()), "d_ball_max": float(h["d_ball"].max()),
            "s_back_centre_max": float(scen.max()), "t_s_max_ms": float(ts[np.argmax(scen)] * 1e3),
            "s_back_max": float(smax.max()),
            "t_contact_ms": float(h["t"][on[-1] + 1] * 1e3) if left else float("nan"),
            "rebound_v_over_v0": float(-h["v_ball"][-1] / v0) if left else float("nan"),
            "energy_error_max": float(np.nanmax(np.abs(Etot[1:] / E0 - 1))),
            "F_plateau_zener": plate_impedance_force(v0)}, h, (ts, smax, scen)


MAIN = "C3D8I_n1"             # reference model: C3D8I glass and adhesive, level 1 mesh
ADH_STUDY = {"C3D8I_n1": "C3D8I, 1 x 2 (reference)", "C3D8I_n1_adhC3D8": "C3D8, 1 x 2",
             "C3D8I_n1_adhC3D8_a2x2": "C3D8, 2 x 2", "C3D8I_n1_adhC3D8_a4x4": "C3D8, 4 x 4"}


def report() -> None:
    rows = []
    statics = {}
    for tag in ADH_STUDY:
        job = RUN / f"static_{tag}.inp"
        if job.with_suffix(".dat").exists():
            statics[tag] = st = static_curves(job)
            _save(job.with_name(f"static_{tag}_curve.csv"), {k: st[k] for k in ("d_ball", "F", "w_back", "s_cen", "s_max", "W")})
    for tag, st in statics.items():
        print(f"Quasi-static estimate, static_{tag} (static run + energy balance, no plate inertia):")
        for hcm in (10, 20, 30, 40, 50):
            q = quasi_static_estimate(st, hcm)
            v0 = math.sqrt(2 * G * hcm * 10)
            print(f"  {hcm:2d} cm  v0 {v0 / 1000:.2f} m/s  F {q['F']:6.1f} N  travel {q['d']:.3f} mm  "
                  f"back-face centre sigma_1 {q['s_cen']:6.0f} MPa   (plate-impedance force {plate_impedance_force(v0):.1f} N)")
            rows.append({"case": f"quasi_static_{tag}", "drop_cm": hcm, "v0_m_s": v0 / 1000, "F_max": q["F"],
                         "d_ball_max": q["d"], "w_max": q["w"], "s_back_centre_max": q["s_cen"],
                         "s_back_max": q["s_max"], "F_plateau_zener": plate_impedance_force(v0)})
    drops = {}
    for job in sorted(RUN.glob("drop*cm_*.inp"), key=lambda j: (float(re.match(r"drop([\d.]+)cm", j.stem).group(1)), j.stem)):
        if not job.with_suffix(".dat").exists():
            continue
        hcm = float(re.match(r"drop([\d.]+)cm", job.stem).group(1))
        sm, h, sig = drop_summary(job, hcm)
        drops[job.stem] = (sm, h, sig)
        _save(job.with_name(f"{job.stem}_history.csv"), h)
        _save(job.with_name(f"{job.stem}_stress.csv"), dict(zip(("t", "s_back_max", "s_back_centre"), sig)))
        rows.append({"case": job.stem, **sm})
        print(f"{job.stem}: t_end {h['t'][-1] * 1e3:.3f} ms  F_max {sm['F_max']:.1f} N at {sm['t_F_max_ms']:.3f} ms  "
              f"w_max {sm['w_max']:.3f} mm  sigma_1 back centre max {sm['s_back_centre_max']:.0f} MPa at "
              f"{sm['t_s_max_ms']:.3f} ms  (back-face max {sm['s_back_max']:.0f})  contact {sm['t_contact_ms']:.3f} ms  "
              f"rebound {sm['rebound_v_over_v0']:.3f} v0  energy error {sm['energy_error_max']:.2%}")
    if rows:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(RUN / "results.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, restval="")
            w.writeheader()
            w.writerows(rows)
    if MAIN in statics:
        plot(statics, drops)
        plot_checks(statics, drops)
        study(statics[MAIN], drops)
    if (RUN / "abaqus" / "exp_drop30cm_SC8R_history.csv").exists():
        abaqus_compare(drops)
    if MAIN in statics and (RUN / f"static_{COH_CAL}.inp").exists():
        cohesive_calibration(statics[MAIN])
    if list(RUN.glob(f"drop*cm_{COH_CAL}_t*_auto10us.inp")):
        debonding(drops)


def _save(path: Path, cols: dict) -> None:
    keys = list(cols)
    np.savetxt(path, np.column_stack([cols[k] for k in keys]), delimiter=",", header=",".join(keys),
               comments="", fmt="%.8g")


def _height(name: str) -> int:
    return int(float(re.match(r"drop([\d.]+)cm", name).group(1)))


def plot(statics: dict, drops: dict) -> None:
    """Reference model: static curve with the quasi-static points, then the drops at each height
    against their quasi-static and infinite-plate values, and the energy partition at 50 cm."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    st = statics[MAIN]
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    a = ax[0, 0]
    a.plot(st["d_ball"], st["F"], "-", color="k", label="static, ball pushed in")
    lin = st["F"][1] / st["d_ball"][1]
    a.plot(st["d_ball"], lin * st["d_ball"], ":", color="0.5", label=f"initial stiffness {lin:.0f} N/mm")
    main = {n: v for n, v in drops.items() if n.startswith("drop") and f"_{MAIN}_auto" in n}
    heights = sorted({_height(n) for n in main}) or [10, 30, 50]
    col = {h: plt.cm.plasma(0.78 * k / max(1, len(heights) - 1)) for k, h in enumerate(heights)}
    for hcm in heights:
        q = quasi_static_estimate(st, hcm)
        a.plot(q["d"], q["F"], "o", color=col[hcm], label=f"{hcm} cm, quasi-static")
    for name, (sm, h, _) in main.items():
        k = int(np.argmax(h["F"]))
        a.plot(h["d_ball"][k], h["F"][k], "^", color=col.get(_height(name), "C4"), label=f"{_height(name)} cm, drop peak")
    a.set_xlim(0, 4.5)
    a.set_ylim(0, 400)
    a.set_xlabel("ball travel (mm)")
    a.set_ylabel("contact force (N)")
    a.set_title("Static force-travel; quasi-static estimates and drop peaks", fontsize=9)
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    b, cax, e = ax[0, 1], ax[1, 0], ax[1, 1]
    for name, (sm, h, (ts, smax, scen)) in main.items():
        hcm = _height(name)
        c = col.get(hcm, "C4")
        q = quasi_static_estimate(st, hcm)
        b.plot(h["t"] * 1e3, h["F"], lw=1.0, color=c, label=f"{hcm} cm drop")
        b.axhline(q["F"], ls=":", color=c, lw=1.0)
        b.axhline(sm["F_plateau_zener"], ls="--", color=c, lw=0.7)
        cax.plot(ts * 1e3, scen, lw=1.0, color=c, label=f"{hcm} cm drop")
        cax.axhline(q["s_cen"], ls=":", color=c, lw=1.0)
    b.plot([], [], "k:", lw=1.0, label="quasi-static peak")
    b.plot([], [], "k--", lw=0.7, label="infinite plate, 8 sqrt(D rho h) v0")
    cax.plot([], [], "k:", lw=1.0, label="quasi-static peak")
    ref = [n for n in main if _height(n) == 50] or list(main)
    if ref:
        sm, h, _ = main[ref[0]]
        for key, lab in (("K_ball", "ball kinetic"), ("U_glass", "glass strain"), ("K_glass", "glass kinetic"),
                         ("U_adh", "adhesive strain")):
            e.plot(h["t"] * 1e3, h[key], label=lab)
        tot = sum(h[k] for k in ("K_ball", "U_ball", "K_glass", "U_glass", "K_adh", "U_adh"))
        e.plot(h["t"] * 1e3, tot, "k--", lw=0.8, label="total")
        e.set_title(f"Energy, {_height(ref[0])} cm drop (whole ball)", fontsize=9)
    b.set_xlabel("time (ms)")
    b.set_ylabel("contact force (N)")
    b.set_title("Drop: contact force (whole ball)", fontsize=9)
    b.legend(fontsize=7)
    b.grid(alpha=0.3)
    cax.set_xlabel("time (ms)")
    cax.set_ylabel("max principal stress (MPa)")
    cax.set_title("Drop: back-face stress under the impact", fontsize=9)
    cax.legend(fontsize=7)
    cax.grid(alpha=0.3)
    e.set_xlabel("time (ms)")
    e.set_ylabel("energy (N mm)")
    e.legend(fontsize=7)
    e.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN / "cover_glass.png", dpi=140)
    plt.close(fig)
    print(f"Plot: {RUN / 'cover_glass.png'}")


def plot_checks(statics: dict, drops: dict) -> None:
    """Numerical checks: adhesive mesh and element type (static), time step (10 cm drop)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
    a = ax[0]
    for k, (tag, st) in enumerate(statics.items()):
        a.plot(st["d_ball"], st["F"], lw=1.0, color=f"C{k}", ls="-" if k == 0 else "--",
               label=f"adhesive {ADH_STUDY[tag]}")
    a.set_xlim(0, 4.5)
    a.set_title("Static force-travel: adhesive element and mesh (layers x elements across the band)", fontsize=9)
    a.set_xlabel("ball travel (mm)")
    a.set_ylabel("contact force (N)")
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    for a, hcm in zip(ax[1:], (10, 50)):
        for name, (sm, h, _) in drops.items():
            if name in (f"drop{hcm}cm_{MAIN}_auto10us", f"drop{hcm}cm_{MAIN}_dt5us"):
                lab = "fixed 5 us" if "_dt5us" in name else "automatic, max 10 us"
                a.plot(h["t"] * 1e3, h["F"], "-" if "auto" in name else "--", lw=1.0, label=lab)
        a.set_title(f"{hcm} cm drop: contact force, time incrementation", fontsize=9)
        a.set_xlabel("time (ms)")
        a.set_ylabel("contact force (N)")
        a.legend(fontsize=7)
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN / "cover_glass_checks.png", dpi=140)
    plt.close(fig)
    print(f"Plot: {RUN / 'cover_glass_checks.png'}")


# Step 3.3 studies: each variant is a static run (quasi-static curve against drop height) and
# drops; the reference is MAIN (E = 10 MPa, 2 mm band, level 1).
STUDIES = {
    "adhesive modulus": {"C3D8I_n1_E1": "E = 1 MPa", MAIN: "E = 10 MPa (reference)",
                         "C3D8I_n1_E100": "E = 100 MPa"},
    "adhesive band width": {"C3D8I_n1_w1": "1 mm band", MAIN: "2 mm band (reference)",
                            "C3D8I_n1_w4": "4 mm band"},
    "glass mesh": {MAIN: "level 1, C3D8I adhesive (reference)",
                   "C3D8I_n1_adhC3D8": "level 1, C3D8 adhesive",
                   "C3D8I_n2_adhC3D8": "level 2 (0.05 mm, 6 layers), C3D8 adhesive"},
}
HEIGHTS = np.arange(5.0, 60.1, 2.5)


def _drops_of(tag: str, drops: dict) -> dict:
    """Automatic-increment drops of one model variant, keyed by height."""
    return {_height(n): v for n, v in drops.items() if re.fullmatch(rf"drop[\d.]+cm_{tag}_auto10us", n)}


def study(st_ref: dict, drops: dict) -> None:
    """Quasi-static peak stress against drop height for each variant, with the drop peaks;
    table study.csv with the quasi-static and dynamic peaks of every drop."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    statics = {}
    for variants in STUDIES.values():
        for tag in variants:
            job = RUN / f"static_{tag}.inp"
            if tag not in statics and job.with_suffix(".dat").exists():
                statics[tag] = st_ref if tag == MAIN else static_curves(job)
                if tag != MAIN:
                    _save(job.with_name(f"static_{tag}_curve.csv"),
                          {k: statics[tag][k] for k in ("d_ball", "F", "w_back", "s_cen", "s_max", "W")})
    rows = []
    for name, (sm, h, sig) in drops.items():
        tag = re.match(r"drop[\d.]+cm_(.+)_(auto10us|dt5us)$", name).group(1)
        q = quasi_static_estimate(statics[tag], sm["drop_cm"]) if tag in statics else {}
        rows.append({"case": name, "model": tag, "drop_cm": sm["drop_cm"], "t_end_ms": h["t"][-1] * 1e3,
                     "F_max": sm["F_max"], "F_quasi_static": q.get("F", np.nan),
                     "s_back_max": sm["s_back_max"], "s_quasi_static": q.get("s_max", np.nan),
                     "s_ratio": sm["s_back_max"] / q["s_max"] if q else np.nan,
                     "w_max": sm["w_max"], "t_contact_ms": sm["t_contact_ms"],
                     "rebound_v_over_v0": sm["rebound_v_over_v0"], "energy_error_max": sm["energy_error_max"]})
    with open(RUN / "study.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("Drops: peak back-face stress, dynamic / quasi-static")
    for r in rows:
        print(f"  {r['case']:42s} t_end {r['t_end_ms']:.2f} ms  F {r['F_max']:6.1f} N (qs {r['F_quasi_static']:6.1f})  "
              f"sigma_1 {r['s_back_max']:6.0f} MPa (qs {r['s_quasi_static']:6.0f}, ratio {r['s_ratio']:.3f})  "
              f"contact {r['t_contact_ms']:.2f} ms  rebound {r['rebound_v_over_v0']:.3f}  energy {r['energy_error_max']:.2%}")
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    panels = [("drop height", {MAIN: "reference"})] + list(STUDIES.items())
    for a, (title, variants) in zip(ax.flat, panels):
        for k, (tag, lab) in enumerate(variants.items()):
            c = "k" if tag == MAIN else f"C{k}"
            if tag in statics:
                qs = [quasi_static_estimate(statics[tag], hh).get("s_max", np.nan) for hh in HEIGHTS]
                a.plot(HEIGHTS, qs, "-" if tag == MAIN else "--", color=c, lw=1.0, label=f"{lab}, quasi-static")
            dd = _drops_of(tag, drops)
            if dd:
                hs = sorted(dd)
                a.plot(hs, [dd[hh][0]["s_back_max"] for hh in hs], "o", color=c, label=f"{lab}, drop")
        a.set_title(f"Peak back-face stress: {title}", fontsize=9)
        a.set_xlabel("drop height (cm)")
        a.set_ylabel("max principal stress (MPa)")
        a.set_xlim(0, 62)
        a.set_ylim(bottom=0)
        a.legend(fontsize=7)
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN / "cover_glass_study.png", dpi=140)
    plt.close(fig)
    print(f"Plot: {RUN / 'cover_glass_study.png'}")


# Abaqus/Explicit cross-check: SC8R glass on the coarse level 0 mesh (the Learning Edition's
# node cap), rigid ball patch with a point mass. Abaqus writes the stress of the centre
# element at its centroid, (0.2, 0.2) mm on the level 0 mesh, so CalculiX is read there too.
ABQ_POINT = (0.2, 0.2)


def point_stress(job: Path, x: float, y: float) -> tuple[np.ndarray, np.ndarray]:
    """Back-face max principal stress at (x, y) per frd frame, bilinear between the nodes."""
    nodes, _, res = read_frd(job.with_suffix(".frd"))
    ts, vals = [0.0], [0.0]
    for name, _, d, t in res:
        if name != "STRESS":
            continue
        xs = np.unique(np.round([nodes[n][0] for n in d], 9))
        ys = np.unique(np.round([nodes[n][1] for n in d], 9))
        i = min(max(int(np.searchsorted(xs, x, side="right")) - 1, 0), len(xs) - 2)
        j = min(max(int(np.searchsorted(ys, y, side="right")) - 1, 0), len(ys) - 2)
        at = {(round(nodes[n][0], 9), round(nodes[n][1], 9)): n for n in d}
        u, v = (x - xs[i]) / (xs[i + 1] - xs[i]), (y - ys[j]) / (ys[j + 1] - ys[j])
        p1 = {}
        for a, b in ((i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)):
            S = np.array(d[at[(xs[a], ys[b])]][:6])
            T = np.array([[S[0], S[3], S[5]], [S[3], S[1], S[4]], [S[5], S[4], S[2]]])
            p1[(a, b)] = np.linalg.eigvalsh(T)[-1]
        vals.append((1 - u) * (1 - v) * p1[(i, j)] + u * (1 - v) * p1[(i + 1, j)]
                    + (1 - u) * v * p1[(i, j + 1)] + u * v * p1[(i + 1, j + 1)])
        ts.append(t)
    return np.array(ts), np.array(vals)


def abaqus_compare(drops: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows, series = [], {}
    for hcm in (10, 30, 50):
        v0 = math.sqrt(2 * G * hcm * 10)
        a = np.genfromtxt(RUN / "abaqus" / f"exp_drop{hcm}cm_SC8R_history.csv", delimiter=",", names=True)
        st = np.genfromtxt(RUN / "abaqus" / f"exp_drop{hcm}cm_SC8R_stress.csv", delimiter=",", names=True)
        F = 4 * a["contact_force_quarter"]
        k = int(np.argmax(F))
        on = np.nonzero(F > 1e-3 * F[k])[0]
        series[(hcm, "abaqus")] = (a["time"], F, st["time"], st["max_principal_back_centre_element"])
        rows.append({"drop_cm": hcm, "model": "Abaqus/Explicit, SC8R, level 0", "F_max": F[k],
                     "t_F_max_ms": a["time"][k] * 1e3, "w_max": -a["back_centre_U3"].min(),
                     "s_point_max": st["max_principal_back_centre_element"].max(),
                     "t_contact_ms": a["time"][on[-1] + 1] * 1e3 if on[-1] + 1 < len(F) else np.nan,
                     "rebound_v_over_v0": a["ball_V3"][-1] / v0,
                     "artificial_energy_pct": 100 * a["ALLAE"].max() / a["ALLKE"][0],
                     "energy_drift_pct": 100 * np.abs(a["ETOTAL"] - a["ETOTAL"][0]).max() / a["ALLKE"][0]})
        for tag, lab in (("C3D8I_n1", "CalculiX, C3D8I, level 1"), ("C3D8I_n0", "CalculiX, C3D8I, level 0")):
            name = f"drop{hcm}cm_{tag}_auto10us"
            if name not in drops:
                continue
            sm, h, (ts, smax, scen) = drops[name]
            tp, sp = point_stress(RUN / f"{name}.inp", *ABQ_POINT)
            series[(hcm, tag)] = (h["t"], h["F"], tp, sp)
            # s_point_40us_min_of_max: the stress read only at the Abaqus field times (every 40 us),
            # worst phase: how much a 40 us output interval can under-read the peak
            rows.append({"drop_cm": hcm, "model": lab, "F_max": sm["F_max"], "t_F_max_ms": sm["t_F_max_ms"],
                         "w_max": sm["w_max"], "s_point_max": sp.max(), "s_centre_max": sm["s_back_centre_max"],
                         "s_point_40us_min_of_max": min(np.interp(np.arange(off, tp[-1], 4e-5), tp, sp).max()
                                                         for off in np.arange(0, 4e-5, 5e-6)),
                         "t_contact_ms": sm["t_contact_ms"], "rebound_v_over_v0": sm["rebound_v_over_v0"],
                         "energy_drift_pct": 100 * sm["energy_error_max"]})
    with open(RUN / "abaqus_compare.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), restval="")
        w.writeheader()
        w.writerows(rows)
    print(f"CalculiX vs Abaqus/Explicit (stress at x, y = {ABQ_POINT} mm):")
    for r in rows:
        print(f"  {r['drop_cm']:2d} cm  {r['model']:31s} F {r['F_max']:6.1f} N at {r['t_F_max_ms']:.3f} ms  "
              f"w {r['w_max']:.3f}  sigma_1 {r['s_point_max']:6.0f} MPa"
              + (f" (centre node {r['s_centre_max']:.0f}, 40 us sampling >= {r['s_point_40us_min_of_max']:.0f})"
                 if "s_centre_max" in r else "")
              + f"  contact {r['t_contact_ms']:.2f} ms  rebound {r['rebound_v_over_v0']:.3f}"
              + (f"  ALLAE {r['artificial_energy_pct']:.1f}%" if "artificial_energy_pct" in r else "")
              + f"  drift {r['energy_drift_pct']:.2f}%")
    fig, ax = plt.subplots(2, 3, figsize=(15, 7.5), sharex=True)
    sty = {"C3D8I_n1": ("k", "-", "CalculiX, C3D8I, level 1"), "C3D8I_n0": ("0.55", "--", "CalculiX, C3D8I, level 0"),
           "abaqus": ("C3", "-", "Abaqus/Explicit, SC8R, level 0")}
    for col, hcm in enumerate((10, 30, 50)):
        for tag, (c, ls, lab) in sty.items():
            if (hcm, tag) not in series:
                continue
            t, F, tsig, sig = series[(hcm, tag)]
            ax[0, col].plot(t * 1e3, F, ls, color=c, lw=1.0, label=lab)
            mk = "o" if tag == "abaqus" else None
            ax[1, col].plot(tsig * 1e3, sig, ls, color=c, lw=1.0, marker=mk, ms=3, label=lab)
        ax[0, col].set_title(f"{hcm} cm drop: contact force", fontsize=9.5)
        ax[1, col].set_title(f"{hcm} cm: back-face sigma_1 at x = y = 0.2 mm", fontsize=9.5)
        ax[0, col].set_ylabel("contact force (N)")
        ax[1, col].set_ylabel("max principal stress (MPa)")
        ax[1, col].set_xlabel("time (ms)")
        for a_ in ax[:, col]:
            a_.grid(alpha=0.3)
            a_.set_xlim(0, 3.2)
    ax[0, 0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RUN / "cover_glass_abaqus.png", dpi=140)
    plt.close(fig)
    print(f"Plot: {RUN / 'cover_glass_abaqus.png'}")


# Step 3.4, sub-step 3: the cohesive layer's stiffness (Kn, Ks) calibrated so the glass responds
# as with the Neo-Hookean adhesive band; candidates are static runs with --coh KN KS.
COH_KN, COH_KS = 212.0, 20.0
COH_CAL = f"C3D8I_n1_coh{COH_KN:g}x{COH_KS:g}"


def band_output(job: Path, m: dict) -> dict:
    """Cohesive-layer output per increment (rows: elements of EADH; each value the largest over
    the element's integration points): normal traction t_n = S33, shear traction
    t_s = sqrt(S13^2 + S23^2), damage D and the largest initiation index QUADS so far."""
    dat = job.with_suffix(".dat").read_text()
    na = len(m["adh"])
    xy = np.array([np.mean([m["xyz"][n][:2] for n in c], axis=0) for c in m["adh"]])
    out = {"t": [], "tn": [], "ts": [], "D": [], "Q": [], "xy": xy}
    blocks = re.split(r"\n (stresses|internal state variables) \(elem, integ\.pnt\.,[^)]*\) for set EADH and time\s+", dat)
    for kind, body in zip(blocks[1::2], blocks[2::2]):
        lines = body.splitlines()
        t = float(lines[0].split()[0])
        vals = np.full((na, 4), -np.inf)
        for ln in lines[2:]:
            v = ln.split()
            if len(v) < 6 or not v[0].isdigit():
                break
            e = int(v[0]) - 1
            if e >= na:
                continue
            x = [float(q) for q in v[2:]]
            if kind == "stresses":
                vals[e, 0] = max(vals[e, 0], x[2])
                vals[e, 1] = max(vals[e, 1], math.hypot(x[4], x[5]))
            else:
                vals[e, 2] = max(vals[e, 2], x[0])
                vals[e, 3] = max(vals[e, 3], x[2])
        if kind == "stresses":
            out["t"].append(t)
            out["tn"].append(vals[:, 0])
            out["ts"].append(vals[:, 1])
        else:
            out["D"].append(vals[:, 2])
            out["Q"].append(vals[:, 3])
    for k in ("t", "tn", "ts", "D", "Q"):
        out[k] = np.array(out[k])
    return out


def cohesive_calibration(st_ref: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cands = sorted(RUN.glob("static_C3D8I_n1_coh*x*.inp"))
    cands = [j for j in cands if re.fullmatch(r"static_C3D8I_n1_coh[\d.]+x[\d.]+", j.stem)]
    d = np.linspace(0.1, 3.0, 59)
    Fr = np.interp(d, st_ref["d_ball"], st_ref["F"])
    Sr = np.interp(d, st_ref["d_ball"], st_ref["s_cen"])
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    ax[0].plot(st_ref["d_ball"], st_ref["F"], color="0.6", lw=3, label="Neo-Hookean adhesive (steps 3.2-3.3)")
    rows = []
    for j in cands:
        kn, ks = map(float, re.match(r"static_C3D8I_n1_coh([\d.]+)x([\d.]+)", j.stem).groups())
        st = static_curves(j)
        F = np.interp(d, st["d_ball"], st["F"])
        S = np.interp(d, st["d_ball"], st["s_cen"])
        best = j.stem == f"static_{COH_CAL}"
        kw = dict(lw=2.0 if best else 0.9, color="k" if best else None, ls="-" if best else "--")
        lab = f"cohesive, Kn = {kn:g}, Ks = {ks:g}" + (" (chosen)" if best else "")
        if best:
            ax[0].plot(st["d_ball"], st["F"], **kw, label=lab)
        ax[1].plot(d, 100 * (F / Fr - 1), **kw, label=lab)
        ax[2].plot(d, 100 * (S / Sr - 1), **kw, label=lab)
        rows.append({"KN": kn, "KS": ks, **{f"F_err_pct_d{x:g}": 100 * (np.interp(x, d, F) / np.interp(x, d, Fr) - 1)
                                            for x in (0.5, 1.0, 2.0, 2.5)},
                     **{f"s_err_pct_d{x:g}": 100 * (np.interp(x, d, S) / np.interp(x, d, Sr) - 1)
                        for x in (0.5, 1.0, 2.0, 2.5)}})
    ax[0].set_xlim(0, 3)
    ax[0].set_ylim(0, 300)
    ax[0].set_title("Static force-travel", fontsize=9.5)
    ax[0].set_xlabel("ball travel (mm)")
    ax[0].set_ylabel("contact force (N)")
    for a, t in ((ax[1], "Force: cohesive layer vs Neo-Hookean (%)"),
                 (ax[2], "Back-face centre stress: cohesive vs Neo-Hookean (%)")):
        a.axhline(0, color="0.5", lw=0.6)
        a.axvspan(0, 2.47, color="0.93", zorder=0)
        a.set_title(t, fontsize=9.5)
        a.set_xlabel("ball travel (mm); shaded: reached by drops up to 50 cm")
        a.set_ylim(-16, 16)
    for a in ax:
        a.grid(alpha=0.3)
    ax[0].legend(fontsize=7)
    h, lab = ax[1].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=4, fontsize=7.5, frameon=False)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(RUN / "cohesive_calibration.png", dpi=140)
    plt.close(fig)
    with open(RUN / "cohesive_calibration.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"Plot: {RUN / 'cohesive_calibration.png'}")


def _band_s(xy: np.ndarray) -> np.ndarray:
    """Position along the band's centre line, unrolled: 0 at the middle of the long side, 75 mm
    at the corner, 110 mm at the middle of the short side."""
    return np.where(xy[:, 1] < B - W_ADH, xy[:, 1], B + (A - xy[:, 0]))


def debonding(drops: dict) -> None:
    """Step 3.4, sub-step 4: drops with a damaging cohesive layer against the undamaged one."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    m = build(1, "C3D8I")
    m["etype_adh"] = "C3D8"
    s_el = _band_s(np.array([np.mean([m["xyz"][n][:2] for n in c], axis=0) for c in m["adh"]]))
    s_grid = np.unique(np.round(s_el, 3))
    demand, rows, runs = {}, [], {}
    for job in sorted(RUN.glob(f"drop*cm_{COH_CAL}_auto10us.inp")):
        b = band_output(job, m)
        demand[_height(job.stem)] = (b["tn"].max(), np.sqrt(np.clip(b["tn"], 0, None) ** 2 + b["ts"] ** 2).max())
    for job in sorted(RUN.glob(f"drop*cm_{COH_CAL}_t*_auto10us.inp")):
        if not job.with_suffix(".dat").exists():
            continue
        hcm = _height(job.stem)
        tn = float(re.search(r"_t([\d.]+)x", job.stem).group(1))
        b = band_output(job, m)
        sm, h, (ts, smax, scen) = drops[job.stem]
        D_end = b["D"][-1]
        on = np.nonzero((b["D"] > 0).any(axis=1))[0]
        Dmax_s = np.array([D_end[np.isclose(np.round(s_el, 3), v)].max() for v in s_grid])
        long_, short_ = s_grid <= B, s_grid > B
        dmg_l = s_grid[long_ & (Dmax_s > 1e-6)]                 # from the middle of the long side
        dmg_s = s_grid[short_ & (Dmax_s > 1e-6)]                # from the middle of the short side
        sep = s_grid[Dmax_s >= 0.999]
        ref = drops.get(f"drop{hcm}cm_{COH_CAL}_auto10us")
        row = {"drop_cm": hcm, "TN_TS_MPa": tn, "t_end_ms": h["t"][-1] * 1e3,
               "t_initiation_ms": b["t"][on[0]] * 1e3 if on.size else np.nan,
               "D_max": float(D_end.max()),
               "D_max_short_side": float(Dmax_s[short_].max()),
               "damaged_long_side_mm": float(dmg_l.max()) if dmg_l.size else 0.0,
               "damaged_short_side_mm": float(B + A - dmg_s.min()) if dmg_s.size else 0.0,
               "separated_length_mm": float(sep.size and (sep.max() - sep.min())),
               "F_max": sm["F_max"], "F_max_bonded": ref[0]["F_max"] if ref else np.nan,
               "s_back_max": sm["s_back_max"], "s_back_max_bonded": ref[0]["s_back_max"] if ref else np.nan,
               "rebound_v_over_v0": sm["rebound_v_over_v0"], "energy_error_max": sm["energy_error_max"],
               "peak_peel_bonded": demand.get(hcm, (np.nan,))[0]}
        rows.append(row)
        runs[(hcm, tn)] = (s_grid, Dmax_s, h, scen, ts)
        print(f"  {hcm:2d} cm, TN = TS = {tn:g} MPa: D_max {row['D_max']:.3f} (short side "
              f"{row['D_max_short_side']:.3f}), initiation {row['t_initiation_ms']:.3f} ms, damaged over "
              f"{row['damaged_long_side_mm']:.1f} mm of the long side and {row['damaged_short_side_mm']:.1f} mm of "
              f"the short side from their middles, separated {row['separated_length_mm']:.1f} mm; F_max {row['F_max']:.1f} N "
              f"(bonded {row['F_max_bonded']:.1f}), sigma_1 {row['s_back_max']:.0f} MPa (bonded "
              f"{row['s_back_max_bonded']:.0f}), energy {row['energy_error_max']:.2%}")
    if not rows:
        return
    with open(RUN / "debonding.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    a = ax[0, 0]
    hs = sorted(demand)
    a.plot(hs, [demand[h][0] for h in hs], "ko-", label="peak peel traction, bonded layer")
    strengths = sorted({k[1] for k in runs})
    col = {tn: f"C{i}" for i, tn in enumerate(strengths)}
    for tn in strengths:
        a.axhline(tn, color=col[tn], ls="--", lw=1)
        for (hcm, t), (sg, Ds, *_r) in runs.items():
            if t == tn:
                mk = "X" if Ds.max() >= 0.999 else ("o" if Ds.max() > 1e-6 else "s")
                a.plot(hcm, tn, mk, color=col[tn], ms=9, mfc="none" if mk == "s" else col[tn])
    a.plot([], [], "ks", mfc="none", label="no damage")
    a.plot([], [], "ko", label="damaged")
    a.plot([], [], "kX", label="separated (D = 1)")
    a.set_xlabel("drop height (cm)")
    a.set_ylabel("traction / strength (MPa)")
    a.set_title("Peel demand of the drop against bond strength (TS = TN)", fontsize=9.5)
    a.set_xlim(0, 55)
    a.set_ylim(0, 12)
    a.legend(fontsize=7.5)
    a.grid(alpha=0.3)
    a = ax[0, 1]
    ls = {10: ":", 30: "--", 50: "-"}
    for (hcm, tn), (sg, Ds, *_r) in sorted(runs.items()):
        a.plot(sg, Ds, ls[hcm], color=col[tn], lw=1.3, label=f"{hcm} cm, {tn:g} MPa")
    a.axvline(B, color="0.6", lw=0.8)
    a.text(B + 1, 1.02, "corner", fontsize=8, color="0.4")
    a.set_xlabel("position along the band (mm): middle of long side 0, corner 75, middle of short side 110")
    a.set_ylabel("damage D at the end of the drop")
    a.set_title("Damage along the band", fontsize=9.5)
    a.set_ylim(-0.02, 1.08)
    a.legend(fontsize=7, ncol=2)
    a.grid(alpha=0.3)
    for a, key, lab in ((ax[1, 0], "F", "contact force (N)"), (ax[1, 1], "s", "back-face centre sigma_1 (MPa)")):
        hcm = 50
        ref = drops.get(f"drop{hcm}cm_{COH_CAL}_auto10us")
        if ref:
            sm, h, (ts, smax, scen) = ref
            a.plot((h["t"] if key == "F" else ts) * 1e3, h["F"] if key == "F" else scen, color="0.6", lw=3,
                   label="bonded (no damage)")
        for (hh, tn), (sg, Ds, h, scen, ts) in sorted(runs.items()):
            if hh == hcm:
                a.plot((h["t"] if key == "F" else ts) * 1e3, h["F"] if key == "F" else scen, color=col[tn], lw=1.2,
                       label=f"TN = TS = {tn:g} MPa")
        a.set_xlabel("time (ms)")
        a.set_ylabel(lab)
        a.set_title(f"{hcm} cm drop: {lab.split(' (')[0]}", fontsize=9.5)
        a.legend(fontsize=7.5)
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN / "debonding.png", dpi=140)
    plt.close(fig)
    print(f"Plot: {RUN / 'debonding.png'}")


# ----------------------------------------------------------------------------- driver

def write_abaqus(heights: list[float], t_end: float) -> None:
    out = RUN / "abaqus"
    out.mkdir(parents=True, exist_ok=True)
    m = build(0, "SC8R")
    bat = ["@echo off", "rem Cover-glass drop, Abaqus/Explicit, SC8R glass (Learning Edition: < 1,000 nodes)"]
    for hcm in heights:
        v0 = math.sqrt(2 * G * hcm * 10)
        job = f"exp_drop{hcm:g}cm_SC8R"
        text, n = abaqus_deck(m, v0, t_end)
        if n >= 1000:
            raise SystemExit(f"{job}: {n} nodes, over the Learning Edition cap")
        (out / f"{job}.inp").write_text(text)
        bat += [f"call abaqus job={job} interactive", f"call abaqus python extract_cover_glass.py {job}.odb"]
        print(f"  {job}.inp: {n} nodes, v0 = {v0 / 1000:.3f} m/s")
    (out / "run_all.bat").write_text("\r\n".join(bat) + "\r\n")
    (out / "extract_cover_glass.py").write_text((HERE / "abaqus_extract_cover_glass.py").read_text())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--static", action="store_true")
    ap.add_argument("--drop", type=float, nargs="*", default=[], help="drop heights, cm")
    ap.add_argument("--level", type=int, default=1)
    ap.add_argument("--element", default="C3D8I")
    ap.add_argument("--adh-element", default=None,
                    help="adhesive element type if not --element (adhesive mesh check)")
    ap.add_argument("--adh-layers", type=int, default=None, help="adhesive elements through its thickness")
    ap.add_argument("--band-elements", type=int, default=None, help="elements across the 2 mm adhesive band")
    ap.add_argument("--e-adh", type=float, default=E_ADH, help="adhesive small-strain modulus, MPa")
    ap.add_argument("--band-width", type=float, default=W_ADH, help="adhesive band width, mm")
    ap.add_argument("--coh", type=float, nargs=2, metavar=("KN", "KS"), default=None,
                    help="adhesive band as a cohesive layer (step 3.4) with these stiffnesses, N/mm^3")
    ap.add_argument("--coh-strength", type=float, nargs=2, metavar=("TN", "TS"), default=None)
    ap.add_argument("--coh-energy", type=float, nargs=2, metavar=("GIC", "GIIC"), default=None)
    ap.add_argument("--coh-visc", type=float, default=0.0, help="viscous regularization time, s")
    ap.add_argument("--d-max", type=float, default=6.0, help="static ball travel, mm")
    ap.add_argument("--dt", type=float, default=5e-6)
    ap.add_argument("--t-end", type=float, default=6e-3)
    ap.add_argument("--direct", action="store_true", help="fixed increments dt (default: automatic, max dt)")
    ap.add_argument("--ball", default="heavy", choices=["heavy", "rigid"],
                    help="drop runs: heavy elastic patch (default) or rigid body (diverges in ccx)")
    ap.add_argument("--k-pen", type=float, default=K_PEN)
    ap.add_argument("--abaqus", type=float, nargs="*", default=None,
                    help="write Abaqus/Explicit decks for these drop heights, cm (default 10 30 50)")
    ap.add_argument("--report-only", action="store_true")
    args = ap.parse_args()
    RUN.mkdir(parents=True, exist_ok=True)
    if args.report_only:
        report()
        return
    if args.abaqus is not None:
        write_abaqus(args.abaqus or [10.0, 30.0, 50.0], args.t_end)
        return
    m = build(args.level, args.element, args.adh_layers, args.band_elements, args.band_width)
    print(f"mesh {args.element} level {args.level}: {m['n_x']} x {m['n_y']} in plane, "
          f"{len(m['glass'])} glass + {len(m['adh'])} adhesive elements, {m['n_nodes']} nodes")
    tag = f"{args.element}_n{args.level}"
    if args.adh_element and args.adh_element != args.element:
        m["etype_adh"] = args.adh_element
        tag += f"_adh{args.adh_element}"
    if args.adh_layers or args.band_elements:
        tag += f"_a{args.adh_layers or LEVELS[args.level]['nza']}x{args.band_elements or 2}"
    if args.e_adh != E_ADH:
        tag += f"_E{args.e_adh:g}"
    if args.band_width != W_ADH:
        tag += f"_w{args.band_width:g}"
    coh, exe = None, "ccx"
    if args.coh:
        coh = {"kn": args.coh[0], "ks": args.coh[1], "visc": args.coh_visc}
        m["etype_adh"] = "C3D8"            # one layer of plain bricks carries the cohesive law
        tag += f"_coh{args.coh[0]:g}x{args.coh[1]:g}"
        if args.coh_strength:
            coh.update(tn=args.coh_strength[0], ts=args.coh_strength[1])
            tag += f"_t{args.coh_strength[0]:g}x{args.coh_strength[1]:g}"
        if args.coh_energy:
            coh.update(gic=args.coh_energy[0], giic=args.coh_energy[1])
            tag += f"_g{args.coh_energy[0]:g}x{args.coh_energy[1]:g}"
        if args.coh_visc:
            tag += f"_v{args.coh_visc:g}"
        exe = str(COH_EXE)
    if args.static:
        job = RUN / f"static_{tag}.inp"
        if not args.report_only:
            job.write_text(deck(m, "static", d_max=args.d_max, e_adh=args.e_adh, coh=coh))
            run_ccx(job, ccx=exe, vtu=False)
        h = histories(job)
        for k in range(1, len(h["t"]), max(1, len(h["t"]) // 12)):
            print(f"  d = {h['d_ball'][k]:.3f} mm  F = {h['F'][k]:8.3f} N  w_back = {h['w_back'][k]:.3f} mm")
    for hcm in args.drop:
        v0 = math.sqrt(2 * G * hcm * 10)
        job = RUN / f"drop{hcm:g}cm_{tag}_{'dt' if args.direct else 'auto'}{args.dt * 1e6:g}us.inp"
        if not args.report_only:
            job.write_text(deck(m, "drop", v0=v0, dt=args.dt, t_end=args.t_end, ball=args.ball,
                                k_pen=args.k_pen, direct=args.direct, e_adh=args.e_adh, coh=coh))
            run_ccx(job, ccx=exe, vtu=False)
        h = histories(job)
        k = int(np.argmax(h["F"]))
        print(f"  drop {hcm:g} cm (v0 = {v0 / 1000:.3f} m/s): F_max = {h['F'][k]:.2f} N at {h['t'][k] * 1e3:.3f} ms, "
              f"w_back max = {h['w_back'].max():.3f} mm, ball v end = {h.get('v_ball', [np.nan])[-1] / v0:+.4f} v0")


if __name__ == "__main__":
    main()
