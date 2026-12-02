"""Project 3, step 3.1: Hertz impact of a steel ball on a thick glass block (verification).

A 20 mm steel ball (32.9 g) hits a glass block at v0, frictionless, linear elastic,
axisymmetric. Quasi-static Hertz impact theory (Johnson, Contact Mechanics, sec. 11.4)
gives the closed-form reference:

    1/E* = (1 - nu_b^2)/E_b + (1 - nu_g^2)/E_g
    delta_m = (15 m v0^2 / (16 E* R^0.5))^(2/5)      maximum approach
    F_m     = 4/3 E* R^0.5 delta_m^(3/2)            peak contact force
    t_c     = 2.9432 delta_m / v0                   contact duration
    a_m     = (R delta_m)^0.5                       contact radius at peak force

It assumes the ball and block are half-spaces locally and that elastic waves carry
away negligible energy, so the rebound speed should equal v0.

Mesh: the sphere-on-flat O-grid of verification/hertz_contact.py (uniform core round
the contact, graded ring out to the far boundary). The ball is modelled as the lens
of the sphere within R of the contact point; its density is raised so that the lens
carries the whole ball's mass (a mass-equivalent cap). The waves in the cap cross it
in about 3 us, much faster than the ~90 us contact, so the cap moves as a rigid mass
behind a Hertzian contact, as the theory assumes.

Runs
    CalculiX     implicit dynamics (*DYNAMIC, DIRECT) on the 2D mesh revolved into a
                 5 deg wedge (C3D20 / C3D8), kept axisymmetric with a cylindrical
                 transform: CalculiX (2.21 and 2.23) mishandles dynamics with CAX elements
    Abaqus/Std   the same implicit deck (CAX8), .dat output -> --collect-abaqus
    Abaqus/Exp   explicit dynamics (CAX4R), .odb output -> extract_odb.py on the VM

Usage (from impact/)
    uv run hertz_impact.py                      # CalculiX, default mesh and block size
    uv run hertz_impact.py --block 1 2 4        # block radius in units of R (size study)
    uv run hertz_impact.py --v0 0.5 1 2         # impact speeds in m/s (scaling check)
    uv run hertz_impact.py --collect-abaqus     # add Abaqus results when present
    uv run hertz_impact.py --decks-only --elements CAX8 CAX4 --levels 1 2   # Abaqus set only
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
import hertz_contact as hz  # noqa: E402  (mesh generator; module constants set per case below)
from fea_common import _id_lines, run_ccx  # noqa: E402
from frd2vtu import read_frd  # noqa: E402
from plate_hole import Registry  # noqa: E402
import revolve as rv  # noqa: E402

# Units: mm, tonne, s, N, MPa
R = 10.0                                    # ball radius (20 mm ball)
E_B, NU_B, RHO_B = 210_000.0, 0.30, 7.85e-9  # steel ball
E_G, NU_G, RHO_G = 71_500.0, 0.22, 2.42e-9   # aluminosilicate cover glass
ESTAR = 1.0 / ((1 - NU_B**2) / E_B + (1 - NU_G**2) / E_G)
M_BALL = RHO_B * 4.0 / 3.0 * math.pi * R**3
K_PEN = 1e8          # penalty stiffness (MPa/mm), as in the static Hertz benchmark
WEDGE_DEG = 5.0      # CalculiX runs a revolved 3D wedge (CAX dynamics is unreliable in ccx)
STEPS_PER_TC = 200   # time increments per Hertz contact duration
T_END_TC = 1.3       # simulated time / Hertz contact duration
ABAQUS_LE_NODE_CAP = 1000
RUN_DIR = HERE / "runs" / "hertz_impact"


# --------------------------------------------------------------------------- reference

def hertz_impact(v0: float) -> dict[str, float]:
    dm = (15 * M_BALL * v0**2 / (16 * ESTAR * math.sqrt(R))) ** 0.4
    Fm = 4.0 / 3.0 * ESTAR * math.sqrt(R) * dm**1.5
    return {"delta_m": dm, "F_m": Fm, "t_c": 2.9432 * dm / v0, "a_m": math.sqrt(R * dm)}


def hertz_static(F: float) -> tuple[float, float]:
    """Contact radius and peak pressure for force F (used at the peak of the impact)."""
    a = (3 * F * R / (4 * ESTAR)) ** (1 / 3)
    return a, 3 * F / (2 * math.pi * a * a)


# --------------------------------------------------------------------------- mesh

def build_case(etype: str, level: int, a_m: float, block: float) -> dict:
    """Ball cap and glass block; block = far-boundary radius of the block in units of R."""
    m, order = hz.ELEMS_PER_LEVEL * level, hz.ELEMENT_ORDER[etype]
    hz.R = R
    hz.RHO_C = 1.25 * a_m                      # uniform core just covers the contact at peak
    rs, rf = Registry(), Registry()
    hz.RHO_MAX = R                             # ball: lens within R of the contact point
    es, ss, far_s = hz._body(rs, "sphere", m, order)
    hz.RHO_MAX = block * R                     # block: half-space cut off at block * R
    ef, sf, far_f = hz._body(rf, "flat", m, order)
    off = len(rs.xy)
    xy = dict(rs.xy) | {n + off: p for n, p in rf.xy.items()}
    ef = [[n + off for n in c] for c in ef]
    sf = [[n + off for n in e] for e in sf]
    case = {
        "xy": xy, "elems": es + ef, "n_ball_elems": len(es),
        "surf_sphere": hz._faces(es, ss, 1), "surf_flat": hz._faces(ef, sf, len(es) + 1),
        "sphere_surface": {n for e in ss for n in e},
        "ball_nodes": sorted(rs.xy), "far_flat": [n + off for n in far_f],
        "axis": [n for n, (x, _) in xy.items() if abs(x) < 1e-9],
        "h": hz.RHO_C / m, "order": order,
    }
    case["rho_ball"] = M_BALL / revolved_volume(xy, es)   # mass-equivalent cap density
    return case


def revolved_volume(xy: dict, elems: list[list[int]]) -> float:
    """Volume of the axisymmetric body, 2 pi * integral of r dA, integrated with each
    element's own shape functions (3 x 3 Gauss). Using the straight-sided corner
    polygons instead underestimates the volume of curved quadratic elements (by 1.8%
    for the CAX8 ball at level 2), which would make the ball too heavy."""
    g = [-math.sqrt(0.6), 0.0, math.sqrt(0.6)]
    w = [5 / 9, 8 / 9, 5 / 9]
    V = 0.0
    for c in elems:
        P = np.array([xy[n] for n in c])
        for i in range(3):
            for j in range(3):
                N, dxi, deta = _shape(g[i], g[j], len(c))
                J = np.array([dxi @ P, deta @ P])
                V += w[i] * w[j] * 2 * math.pi * (N @ P[:, 0]) * abs(np.linalg.det(J))
    return V


def _shape(xi: float, eta: float, nnode: int):
    """4-node bilinear or 8-node serendipity shape functions and their derivatives."""
    xs, ys = (-1, 1, 1, -1), (-1, -1, 1, 1)
    if nnode == 4:
        N = [(1 + xi * X) * (1 + eta * Y) / 4 for X, Y in zip(xs, ys)]
        dx = [X * (1 + eta * Y) / 4 for X, Y in zip(xs, ys)]
        dy = [Y * (1 + xi * X) / 4 for X, Y in zip(xs, ys)]
    else:
        N = [(1 + xi * X) * (1 + eta * Y) * (xi * X + eta * Y - 1) / 4 for X, Y in zip(xs, ys)]
        dx = [X * (1 + eta * Y) * (2 * xi * X + eta * Y) / 4 for X, Y in zip(xs, ys)]
        dy = [Y * (1 + xi * X) * (xi * X + 2 * eta * Y) / 4 for X, Y in zip(xs, ys)]
        N += [(1 - xi * xi) * (1 - eta) / 2, (1 + xi) * (1 - eta * eta) / 2,
              (1 - xi * xi) * (1 + eta) / 2, (1 - xi) * (1 - eta * eta) / 2]
        dx += [-xi * (1 - eta), (1 - eta * eta) / 2, -xi * (1 + eta), -(1 - eta * eta) / 2]
        dy += [-(1 - xi * xi) / 2, -eta * (1 + xi), (1 - xi * xi) / 2, -(1 - xi) * eta]
    return np.array(N), np.array(dx), np.array(dy)


# --------------------------------------------------------------------------- decks

def write_deck(path: Path, case: dict, etype: str, solver: str, v0: float, ref: dict,
               steps: int = STEPS_PER_TC) -> None:
    """Axisymmetric Abaqus deck. solver: 'abaqus_std' (implicit dynamics, .dat output) or
    'abaqus_exp' (explicit dynamics, .odb output)."""
    xy, nb = case["xy"], case["n_ball_elems"]
    dt = ref["t_c"] / steps
    t_end = T_END_TC * ref["t_c"]
    o = [f"*HEADING\n{path.stem}: Hertz impact, 20 mm steel ball on glass, v0 = {v0:g} mm/s",
         "*NODE, NSET=NALL"]
    o += [f"{n}, {x:.12g}, {y:.12g}" for n, (x, y) in xy.items()]
    o.append(f"*ELEMENT, TYPE={etype}, ELSET=EALL")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(case["elems"], start=1)]
    o += ["*ELSET, ELSET=EBALL, GENERATE", f"1, {nb}, 1",
          "*ELSET, ELSET=EBLOCK, GENERATE", f"{nb + 1}, {len(case['elems'])}, 1"]
    for name, ids in (("NBALL", case["ball_nodes"]), ("NBOT", case["far_flat"]), ("NAXIS", case["axis"])):
        o += [f"*NSET, NSET={name}", _id_lines(ids)]
    o += ["*SURFACE, NAME=SSPHERE, TYPE=ELEMENT"] + [f"{e}, S{f}" for e, f in case["surf_sphere"]]
    o += ["*SURFACE, NAME=SFLAT, TYPE=ELEMENT"] + [f"{e}, S{f}" for e, f in case["surf_flat"]]
    o += ["*MATERIAL, NAME=STEEL", "*ELASTIC", f"{E_B:.10g}, {NU_B:.10g}",
          "*DENSITY", f"{case['rho_ball']:.10g}",
          "*MATERIAL, NAME=GLASS", "*ELASTIC", f"{E_G:.10g}, {NU_G:.10g}",
          "*DENSITY", f"{RHO_G:.10g}",
          "*SOLID SECTION, ELSET=EBALL, MATERIAL=STEEL",
          "*SOLID SECTION, ELSET=EBLOCK, MATERIAL=GLASS",
          "*SURFACE INTERACTION, NAME=FRICTIONLESS"]
    # Abaqus/Explicit: *CONTACT PAIR is step-dependent, so it is written inside the step below
    if solver != "abaqus_exp":
        o += ["*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR", f"{K_PEN:.6g},",
              "*CONTACT PAIR, INTERACTION=FRICTIONLESS, TYPE=SURFACE TO SURFACE", "SSPHERE, SFLAT"]
    o += ["*BOUNDARY", "NAXIS, 1, 1, 0.", "NBOT, 2, 2, 0.",
          "*INITIAL CONDITIONS, TYPE=VELOCITY", f"NBALL, 2, {-v0:.10g}"]
    if solver == "abaqus_std":
        o += ["*STEP, INC=100000", "*DYNAMIC, DIRECT", f"{dt:.6g}, {t_end:.6g}",
              "*CONTACT PRINT, SLAVE=SSPHERE, FREQUENCY=1", "CFN",
              "*CONTACT PRINT, SLAVE=SSPHERE, FREQUENCY=1", "CPRESS"]
    elif solver == "abaqus_exp":
        # Explicit history output takes NSET, CPSET or SURFACE (not SLAVE/MASTER)
        o += ["*STEP", "*DYNAMIC, EXPLICIT", f", {t_end:.6g}",
              "*CONTACT PAIR, INTERACTION=FRICTIONLESS, MECHANICAL CONSTRAINT=PENALTY, CPSET=CPBALL",
              "SSPHERE, SFLAT",
              f"*OUTPUT, HISTORY, TIME INTERVAL={dt:.6g}",
              "*CONTACT OUTPUT, CPSET=CPBALL", "CFN",
              "*ENERGY OUTPUT", "ALLKE, ALLIE, ALLAE, ALLWK, ETOTAL",
              f"*OUTPUT, FIELD, TIME INTERVAL={dt * 5:.6g}",
              "*NODE OUTPUT", "U, V", "*CONTACT OUTPUT", "CSTRESS"]
    else:
        raise ValueError(solver)
    o += ["*END STEP", ""]
    path.write_text("\n".join(o))


def write_ccx_deck(path: Path, case: dict, etype: str, v0: float, ref: dict,
                   steps: int = STEPS_PER_TC) -> None:
    """CalculiX deck: the 2D mesh revolved into a WEDGE_DEG wedge, kept axisymmetric by a
    cylindrical transform with the hoop displacement fixed (see revolve.py)."""
    order = case["order"]
    nodes, hexes, off = rv.revolve(case["xy"], case["elems"], order, WEDGE_DEG)
    nb = case["n_ball_elems"]
    axis = sorted(n for n, (x, _, z) in nodes.items() if abs(x) < 1e-12 and abs(z) < 1e-12)
    copies = lambda ids: sorted(m for n in ids for m in (n, n + off, n + 2 * off) if m in nodes)
    bot = copies(case["far_flat"])
    dt = ref["t_c"] / steps
    o = [f"*HEADING\n{path.stem}: Hertz impact, 20 mm steel ball on glass, v0 = {v0:g} mm/s, "
         f"{WEDGE_DEG:g} deg wedge", "*NODE, NSET=NALL"]
    o += [f"{n}, {x:.12g}, {y:.12g}, {z:.12g}" for n, (x, y, z) in sorted(nodes.items())]
    o.append(f"*ELEMENT, TYPE={rv.HEX[order]}, ELSET=EALL")
    for k, h in enumerate(hexes, start=1):
        ids = [k, *h]
        o.append(", ".join(map(str, ids[:16])) + ("," if len(ids) > 16 else ""))
        if len(ids) > 16:
            o.append(", ".join(map(str, ids[16:])))
    o += ["*ELSET, ELSET=EBALL, GENERATE", f"1, {nb}, 1",
          "*ELSET, ELSET=EBLOCK, GENERATE", f"{nb + 1}, {len(hexes)}, 1"]
    o += rv.wedge_blocks(nodes, axis)
    for name, ids in (("NBALL", copies(case["ball_nodes"])),
                      ("NBOTOFF", [n for n in bot if n not in axis]),
                      ("NBOTAX", [n for n in bot if n in axis])):
        if ids:
            o += [f"*NSET, NSET={name}", _id_lines(ids)]
    # 2D edge k (corner k -> k+1) is hex face S(k+2)
    o += ["*SURFACE, NAME=SSPHERE, TYPE=ELEMENT"] + [f"{e}, S{f + 2}" for e, f in case["surf_sphere"]]
    o += ["*SURFACE, NAME=SFLAT, TYPE=ELEMENT"] + [f"{e}, S{f + 2}" for e, f in case["surf_flat"]]
    o += ["*MATERIAL, NAME=STEEL", "*ELASTIC", f"{E_B:.10g}, {NU_B:.10g}",
          "*DENSITY", f"{case['rho_ball']:.10g}",
          "*MATERIAL, NAME=GLASS", "*ELASTIC", f"{E_G:.10g}, {NU_G:.10g}",
          "*DENSITY", f"{RHO_G:.10g}",
          "*SOLID SECTION, ELSET=EBALL, MATERIAL=STEEL",
          "*SOLID SECTION, ELSET=EBLOCK, MATERIAL=GLASS",
          "*SURFACE INTERACTION, NAME=FRICTIONLESS",
          "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR", f"{K_PEN:.6g},",
          "*CONTACT PAIR, INTERACTION=FRICTIONLESS, TYPE=SURFACE TO SURFACE", "SSPHERE, SFLAT",
          # transformed nodes: local 1 radial, 2 hoop, 3 axial; axis nodes are global
          "*BOUNDARY", "NOFFAXIS, 2, 2, 0.", "NONAXIS, 1, 1, 0.", "NONAXIS, 3, 3, 0.",
          "NBOTOFF, 3, 3, 0."] + (["NBOTAX, 2, 2, 0."] if any(n in axis for n in bot) else [])
    # initial velocities are read in the global system, even on transformed nodes
    o += ["*INITIAL CONDITIONS, TYPE=VELOCITY", f"NBALL, 2, {-v0:.10g}",
          "*STEP, INC=100000", "*DYNAMIC, DIRECT", f"{dt:.6g}, {T_END_TC * ref['t_c']:.6g}",
          "*CONTACT PRINT, SLAVE=SSPHERE, MASTER=SFLAT", "CF",
          "*CONTACT FILE, FREQUENCY=1", "CSTR", "*END STEP", ""]
    path.write_text("\n".join(o))


# --------------------------------------------------------------------------- results

_NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"


def ccx_history(deck: Path) -> tuple[np.ndarray, np.ndarray]:
    """Contact-force history from the ccx .dat (CF block per increment), scaled from the wedge to 360 deg."""
    dat = deck.with_suffix(".dat").read_text()
    t, F = [0.0], [0.0]
    # one block per increment: "statistics for slave set ... and time t", then
    # "total surface force (fx,fy,fz) and moment ..." followed by a line of six numbers
    pat = re.compile(r"statistics for slave set.*?time\s+(" + _NUM + r")\s*\n\s*total surface force[^\n]*\n\s*\n\s*("
                     + _NUM + r")\s+(" + _NUM + ")")
    for m in pat.finditer(dat):
        t.append(float(m.group(1)))
        F.append(abs(float(m.group(3))) * 360.0 / WEDGE_DEG)
    if len(t) < 3:
        raise ValueError(f"no contact-force history in {deck.with_suffix('.dat').name}")
    return np.array(t), np.array(F)


def ccx_peak_pressure(deck: Path, t_peak: float) -> dict[int, float]:
    """CPRESS at the slave nodes in the .frd result block closest to t_peak."""
    blocks = [(tm, d) for name, _, d, tm in read_frd(deck.with_suffix(".frd"))[2] if name == "CONTACT"]
    tm, d = min(blocks, key=lambda b: abs(b[0] - t_peak))
    return {n: v[3] for n, v in d.items()}


def abaqus_std_history(dat_path: Path, case: dict) -> tuple[np.ndarray, np.ndarray, dict[int, float]]:
    """Contact force history (axial CFN2, full 360 deg) and the CPRESS table at peak force.

    Each increment prints a header with "TOTAL TIME COMPLETED", a CFN table (CFNM, CFN1,
    CFN2, CFN3 on one line, or "ALL VALUES IN THIS TABLE ARE ZERO") and a CPRESS table.
    Abaqus writes numbers like "1335." (trailing point) and "3.4979E-03"."""
    num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"
    text = dat_path.read_text(errors="replace")
    t, F, tables = [0.0], [0.0], [""]
    for chunk in re.split(r"INCREMENT\s+\d+\s+SUMMARY", text)[1:]:
        tm = re.search(r"TOTAL TIME COMPLETED\s+(" + num + ")", chunk)
        cfn = re.search(r"CFNM\s+CFN1\s+CFN2\s+CFN3\s*\n\s*NOTE\s*\n\s*\n(.*)\n", chunk)
        if not tm or not cfn:
            continue
        vals = re.findall(num, cfn.group(1))
        t.append(float(tm.group(1).replace("D", "E")))
        F.append(abs(float(vals[2].replace("D", "E"))) if len(vals) == 4 else 0.0)   # zero table
        tables.append(chunk)
    if len(t) < 3:
        raise ValueError(f"could not read CFN history from {dat_path}; send the .dat to update the parser")
    k = int(np.argmax(F))
    p = {}
    tab = tables[k]
    if "CPRESS" in tab:
        for line in tab[tab.rindex("CPRESS"):].splitlines()[1:]:
            mm = re.match(r"^\s*(\d+)\s+(?:[A-Z]{2}\s+)?(" + num + r")\s*$", line)
            if mm:
                p[int(mm.group(1))] = float(mm.group(2).replace("D", "E"))
    return np.array(t), np.array(F), p


def impact_metrics(t: np.ndarray, F: np.ndarray, v0: float, ref: dict) -> dict:
    k = int(np.argmax(F))
    on = np.where(F > 1e-3 * F[k])[0]
    tc = t[on[-1] + 1] - t[on[0] - 1] if on[-1] + 1 < len(t) else float("nan")
    impulse = float(np.trapezoid(F, t))
    v_out = impulse / M_BALL - v0                     # rebound speed from momentum balance
    return {"F_m": F[k], "t_peak": t[k], "t_c": tc,
            "F_err": F[k] / ref["F_m"] - 1, "tc_err": tc / ref["t_c"] - 1,
            "restitution": v_out / v0}


def pressure_metrics(case: dict, F: float, cpress: dict[int, float], F_hist=None) -> dict:
    """Route 2: contact radius and peak pressure at the measured peak force vs static Hertz."""
    if F_hist is not None:
        F = float(np.max(F_hist))
    if not cpress:
        return {}
    hz.ESTAR, hz.R = ESTAR, R
    m = hz.metrics(case, F, cpress)
    return {"p0_err": m["p0_err"], "a_err": m["a_err"], "p_rms_err": m["p_rms_err"], "_profile": m["profile"]}


# --------------------------------------------------------------------------- driver

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--v0", type=float, nargs="+", default=[1.0], help="impact speeds, m/s")
    ap.add_argument("--block", type=float, nargs="+", default=[4.0], help="block radius / R")
    ap.add_argument("--elements", nargs="+", default=["CAX8", "CAX4"])
    ap.add_argument("--levels", type=int, nargs="+", default=[2], help="mesh levels (core = 5 x level elements)")
    ap.add_argument("--steps", type=int, nargs="+", default=[STEPS_PER_TC],
                    help="time increments per Hertz contact duration")
    ap.add_argument("--collect-abaqus", action="store_true")
    ap.add_argument("--decks-only", action="store_true", help="write the decks without running CalculiX")
    args = ap.parse_args()

    ccx_dir, abq_dir = RUN_DIR / "ccx", RUN_DIR / "abaqus"
    ccx_dir.mkdir(parents=True, exist_ok=True)
    abq_dir.mkdir(parents=True, exist_ok=True)
    rows, histories, abq_jobs = [], {}, []
    for v_ms in args.v0:
        v0 = v_ms * 1000.0
        ref = hertz_impact(v0)
        print(f"v0 = {v_ms:g} m/s  Hertz: F_m = {ref['F_m']:.1f} N, t_c = {ref['t_c'] * 1e6:.2f} us, "
              f"a_m = {ref['a_m']:.3f} mm, delta_m = {ref['delta_m'] * 1e3:.2f} um", flush=True)
        for blk in args.block:
            for etype in args.elements:
                for level in args.levels:
                    for steps in args.steps:
                        run_case(rows, histories, abq_jobs, args, v_ms, ref, blk, etype, level, steps)

    bat = ["@echo off", "rem Hertz impact decks under the Learning Edition node cap",
           "rem std_*: Abaqus/Standard implicit dynamics; exp_*: Abaqus/Explicit (then extract_odb.py)"]
    for j in abq_jobs:
        bat.append(f"call abaqus job={j} interactive")
        if j.startswith("exp_"):
            bat.append(f"call abaqus python extract_odb.py {j}.odb")
    if abq_jobs:   # a run with only large meshes must not wipe the Abaqus job list
        (abq_dir / "run_all.bat").write_text("\r\n".join(bat) + "\r\n")
        (abq_dir / "extract_odb.py").write_text((HERE / "abaqus_extract_odb.py").read_text())
    if rows and not args.decks_only:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(RUN_DIR / "results.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, restval="")
            w.writeheader()
            w.writerows(rows)
        make_plot(histories, args)
        if args.collect_abaqus and any(k[0] != "ccx" for k in histories):
            plot_abaqus_compare(histories)
    print(f"Results: {RUN_DIR / 'results.csv'}\nAbaqus decks: {len(abq_jobs)} -> {abq_dir}")


def run_case(rows, histories, abq_jobs, args, v_ms, ref, blk, etype, level, steps) -> None:
    v0 = v_ms * 1000.0
    case = build_case(etype, level, ref["a_m"], blk)
    tag = f"v{v_ms:g}_b{blk:g}_{etype}_n{level}_s{steps}".replace(".", "p")
    base = {"v0_m_s": v_ms, "block_over_R": blk, "element": etype, "level": level,
            "steps_per_tc": steps, "nodes_2d": len(case["xy"]), "a_over_h": ref["a_m"] / case["h"],
            "F_m_hertz": ref["F_m"], "t_c_hertz": ref["t_c"]}
    # Abaqus decks: axisymmetric, the Learning Edition runs models under 1,000 nodes
    if len(case["xy"]) < ABAQUS_LE_NODE_CAP:
        write_deck(abq_dir_path() / f"std_{tag}.inp", case, etype, "abaqus_std", v0, ref, steps)
        abq_jobs.append(f"std_{tag}")
        exp_tag = tag.replace(etype, "CAX4R")
        if etype == "CAX4":   # Abaqus/Explicit has neither CAX8 nor CAX4: use CAX4R
            write_deck(abq_dir_path() / f"exp_{exp_tag}.inp", case, "CAX4R", "abaqus_exp", v0, ref, steps)
            abq_jobs.append(f"exp_{exp_tag}")
        dat = abq_dir_path() / f"std_{tag}.dat"
        if args.collect_abaqus and dat.exists():
            t, F, p = abaqus_std_history(dat, case)
            m = impact_metrics(t, F, v0, ref) | pressure_metrics(case, 0.0, p, F)
            PROFILES[("abaqus_std", tag)] = m.pop("_profile", None)
            rows.append({**base, "solver": "abaqus_std", **m})
            histories[("abaqus_std", tag)] = (t, F)
        hist = abq_dir_path() / f"exp_{exp_tag}_history.csv"
        if args.collect_abaqus and etype == "CAX4" and hist.exists():
            d = np.loadtxt(hist, delimiter=",", skiprows=1, ndmin=2)
            m = impact_metrics(d[:, 0], d[:, 1], v0, ref)
            rows.append({**base, "element": "CAX4R", "solver": "abaqus_exp", **m})
            histories[("abaqus_exp", exp_tag)] = (d[:, 0], d[:, 1])
    # CalculiX: revolved wedge
    deck = RUN_DIR / "ccx" / f"{tag}.inp"
    write_ccx_deck(deck, case, etype, v0, ref, steps)
    if args.decks_only:
        return
    try:
        run_ccx(deck, vtu=False)
        t, F = ccx_history(deck)
    except (RuntimeError, ValueError) as exc:
        print(f"  ccx {etype} n={level} steps={steps} block={blk:g}R  FAILED: {exc}", flush=True)
        return
    m = impact_metrics(t, F, v0, ref)
    m |= pressure_metrics(case, m["F_m"], ccx_peak_pressure(deck, m["t_peak"]))
    PROFILES[("ccx", tag)] = m.pop("_profile", None)
    rows.append({**base, "solver": "ccx", **m})
    histories[("ccx", tag)] = (t, F)
    np.savetxt(deck.with_name(f"{tag}_force.csv"), np.column_stack([t, F]), delimiter=",",
               header="time_s,contact_force_N", comments="")
    print(f"  ccx {etype:5s} n={level} steps={steps:4d} block={blk:g}R  F_m {m['F_err']:+.2%}  "
          f"t_c {m['tc_err']:+.2%}  e={m['restitution']:.4f}  "
          f"at peak: a {m['a_err']:+.2%}, p0 {m['p0_err']:+.2%}", flush=True)


PROFILES: dict = {}      # (solver, tag) -> contact pressure at peak force, [(r / a_Hertz, p / p0_Hertz)]


def plot_abaqus_compare(histories: dict) -> None:
    """Force histories per mesh (Hertz, CalculiX, Abaqus/Standard, Abaqus/Explicit CAX4R on the
    CAX4 mesh) and the contact pressure at peak force on the quadratic mesh."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref_t, ref_F = hertz_history(1000.0)
    meshes = [("v1_b4_CAX8_n1_s200", "CAX8, level 1"), ("v1_b4_CAX4_n1_s200", "CAX4, level 1"),
              ("v1_b4_CAX4_n2_s200", "CAX4, level 2")]
    sty = {"ccx": ("k", "-", "CalculiX"), "abaqus_std": ("C0", "--", "Abaqus/Standard"),
           "abaqus_exp": ("C3", ":", "Abaqus/Explicit, CAX4R")}
    fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))
    for a, (tag, title) in zip(ax[:3], meshes):
        a.plot(ref_t * 1e6, ref_F, color="0.6", lw=3, label="Hertz (quasi-static)")
        for solver, (c, ls, lab) in sty.items():
            key = (solver, tag.replace("CAX4_", "CAX4R_") if solver == "abaqus_exp" else tag)
            if key in histories:
                t, F = histories[key]
                a.plot(t * 1e6, F, ls, color=c, lw=1.4, label=f"{lab}: {F.max():.0f} N")
        a.set_title(f"1 m/s, {title}", fontsize=9.5)
        a.set_xlabel("time (us)")
        a.set_ylabel("contact force (N)")
        a.set_xlim(0, 100)
        a.legend(fontsize=7.5, loc="lower center")
        a.grid(alpha=0.3)
    a = ax[3]
    r = np.linspace(0, 1, 200)
    a.plot(r, np.sqrt(1 - r**2), color="0.6", lw=3, label="Hertz, at the same force")
    for solver in ("ccx", "abaqus_std"):
        prof = PROFILES.get((solver, meshes[0][0]))
        if prof:
            x, y = zip(*prof)
            c, ls, lab = sty[solver]
            a.plot(x, y, ls + "o", color=c, ms=4, lw=1.2, label=lab)
    a.set_xlim(0, 1.4)
    a.set_title("Contact pressure at peak force, CAX8, level 1", fontsize=9.5)
    a.set_xlabel("r / a (Hertz)")
    a.set_ylabel("p / p0 (Hertz)")
    a.legend(fontsize=7.5)
    a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN_DIR / "hertz_impact_abaqus.png", dpi=140)
    plt.close(fig)


def abq_dir_path() -> Path:
    return RUN_DIR / "abaqus"


def make_plot(histories: dict, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    for v_ms in args.v0:
        ref = hertz_impact(v_ms * 1000.0)
        # quasi-static Hertz history: delta(t) from energy conservation, F = 4/3 E* R^0.5 delta^1.5
        s = np.linspace(0, 1, 400)
        tt, FF = hertz_history(v_ms * 1000.0)
        ax.plot(tt * 1e6, FF, "k-", lw=2.2, label="Hertz (quasi-static)" if v_ms == args.v0[0] else None)
    styles = {"ccx": "-", "abaqus_std": "--", "abaqus_exp": ":"}
    for (solver, tag), (t, F) in histories.items():
        ax.plot(t * 1e6, F, styles[solver], lw=1.2, label=f"{solver} {tag}")
    ax.set_xlabel("time (us)")
    ax.set_ylabel("contact force (N)")
    ax.set_title("Hertz impact: 20 mm steel ball on glass")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(RUN_DIR / "hertz_impact_force.png", dpi=140)


def hertz_history(v0: float, n: int = 400) -> tuple[np.ndarray, np.ndarray]:
    """F(t) of quasi-static Hertz impact: integrate dt = d(delta) / delta_dot, energy conserved."""
    ref = hertz_impact(v0)
    dm = ref["delta_m"]
    d = dm * (1 - np.cos(np.linspace(0, np.pi / 2, n)))     # cluster points near delta_m
    vel = v0 * np.sqrt(np.clip(1 - (d / dm) ** 2.5, 0, None))
    with np.errstate(divide="ignore"):
        dt = np.diff(d) / (0.5 * (vel[1:] + vel[:-1]))
    t_half = np.concatenate([[0.0], np.cumsum(dt)])
    t_half *= (ref["t_c"] / 2) / t_half[-1]                    # exact half-duration
    F = 4.0 / 3.0 * ESTAR * math.sqrt(R) * d**1.5
    return np.concatenate([t_half, ref["t_c"] - t_half[::-1]]), np.concatenate([F, F[::-1]])


if __name__ == "__main__":
    main()
