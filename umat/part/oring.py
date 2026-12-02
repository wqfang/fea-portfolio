"""Step 2.3 part model: an O-ring cord squeezed between two flat plates.

Plane strain (the ring diameter is large compared with the cord), quarter model with
symmetry on x = 0 and y = 0. Cord diameter d = 2 mm, compressed 25% (0.5 mm in total)
by a stiff steel plate pressed down 0.25 mm onto the quarter model. Rubber: the
Neo-Hookean constant fitted to Treloar's data in calibration/fit_treloar.py
(C10 = 0.1894 MPa), K/mu = 1000, and for the viscoelastic runs the illustrative Prony
series of Step 2.2. Frictionless surface-to-surface penalty contact.

Mesh: O-grid in the rubber, a square core (0 <= x, y <= R/2) and two blocks out to
the arc, level n has 3 n^2 elements. Plate: 6 x 1 linear elements.

Runs (CalculiX built with the UMATs, see build_ccx_umat.sh):
  mesh        UMAT, CPE8R, levels 2, 4, 8, 16, 32
  builtin     CalculiX *HYPERELASTIC, NEO HOOKE, CPE8R, level 8 (must equal the UMAT)
  elements    CPE4, CPE8, CPE8R at levels 8 and 16 (volumetric locking)
  kmu         K/mu = 100, 1000, 5000, level 16
  penalty     contact stiffness 1e3, 1e4, 1e5 MPa/mm, level 16
  visco       viscoelastic UMAT, level 16: 1 s squeeze, hold to 40 s
  long_term   elastic UMAT with C10 (1 - sum g), level 16: the fully relaxed state
Abaqus Learning Edition decks (built-in model, CPE8RH hybrid elements, <= 1,000 nodes)
are written to runs/oring/abaqus/.

Reference: Lindley's empirical load-compression formula for an O-ring cord,
force per unit length f = E d (1.25 r^1.5 + 50 r^6), r = squeeze / d, E = 3 mu.

Usage (from umat/):
    ./build_ccx_umat.sh                          # bin/ccx_2.23_umat_neohooke
    ./build_ccx_umat.sh --umat src/umat_visco.f  # bin/ccx_2.23_umat_visco
    uv run part/oring.py [--report-only] [--collect-abaqus]
    uv run part/sketch_oring.py                  # illustrations, figures/oring_*.png
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT.parent / "verification"))
from frd2vtu import read_frd  # noqa: E402  (numpy-only .frd reader from the verification suite)

RUN = ROOT / "runs" / "oring"
BIN = ROOT / "bin"
R = 1.0                       # cord radius (mm); d = 2 mm
SQUEEZE = 0.25                # fraction of d
DELTA = SQUEEZE * 2 * R / 2   # plate displacement on the quarter model (mm)
C10 = 0.18939                 # MPa, fit lam <= 2 (calibration/fit_treloar.py)
KMU = 1000
PRONY = [(0.3, 0.2), (0.2, 2.0)]   # illustrative (g, tau [s]), as in Step 2.2
E_PLATE, NU_PLATE = 200000.0, 0.3
PLATE_W, PLATE_T = 1.5 * R, 0.25 * R
K_PEN = 1e4                   # MPa/mm
A_CORE = 0.5 * R
T_RAMP, T_END, DT_RAMP, DT_HOLD = 1.0, 40.0, 0.02, 0.2
ORDER = {"CPE4": 1, "CPE8": 2, "CPE8R": 2, "CPE4H": 1, "CPE8H": 2, "CPE8RH": 2}


def d1_of(c10: float, kmu: float) -> float:
    return 2.0 / (kmu * 2.0 * c10)


def lindley(r: float, c10: float = C10) -> float:
    """Force per unit length of cord (N/mm), Lindley's empirical formula."""
    return 3.0 * 2.0 * c10 * 2.0 * R * (1.25 * r ** 1.5 + 50.0 * r ** 6)


# ----------------------------------------------------------------------------- mesh

class Registry:
    """Node numbering with merging of coincident points (shared block edges)."""

    def __init__(self, start: int = 1):
        self.ids: dict[tuple[float, float], int] = {}
        self.xy: dict[int, tuple[float, float]] = {}
        self.next = start

    def node(self, x: float, y: float) -> int:
        key = (round(x, 9), round(y, 9))
        if key not in self.ids:
            self.ids[key] = self.next
            self.xy[self.next] = (0.0 if abs(x) < 1e-12 else x, 0.0 if abs(y) < 1e-12 else y)
            self.next += 1
        return self.ids[key]


def block(reg: Registry, point, ni: int, nj: int, order: int):
    """Structured quad block over point(s, t), s, t in [0, 1]; counter-clockwise elements.
    Returns elements and the node grid indexed in half-steps for quadratic elements."""
    st = 2 if order == 2 else 1
    grid = {}
    for I in range(st * ni + 1):
        for J in range(st * nj + 1):
            if order == 2 and I % 2 and J % 2:
                continue
            grid[(I, J)] = reg.node(*point(I / (st * ni), J / (st * nj)))
    elems = []
    for i in range(ni):
        for j in range(nj):
            I, J = st * i, st * j
            if order == 1:
                c = [(I, J), (I + 1, J), (I + 1, J + 1), (I, J + 1)]
            else:
                c = [(I, J), (I + 2, J), (I + 2, J + 2), (I, J + 2),
                     (I + 1, J), (I + 2, J + 1), (I + 1, J + 2), (I, J + 1)]
            elems.append([grid[p] for p in c])
    return elems, grid


def build_mesh(level: int, order: int) -> dict:
    n = level
    reg = Registry()
    core, _ = block(reg, lambda s, t: (A_CORE * s, A_CORE * t), n, n, order)

    def top(s, t):        # s: x along the core's top edge / arc 90 -> 45 deg; t: radial
        th = math.radians(90 - 45 * s)
        return ((1 - t) * A_CORE * s + t * R * math.cos(th), (1 - t) * A_CORE + t * R * math.sin(th))

    def right(t, s):      # t: radial (first index, so the elements stay counter-clockwise)
        th = math.radians(45 * s)
        return ((1 - t) * A_CORE + t * R * math.cos(th), (1 - t) * A_CORE * s + t * R * math.sin(th))

    e_top, _ = block(reg, top, n, n, order)
    e_right, _ = block(reg, right, n, n, order)
    rubber = core + e_top + e_right
    # contact faces on the arc: top block outer edge is S3 (nodes 3-4), right block's is S2 (2-3)
    first_top = len(core) + 1
    faces = [(first_top + i * n + (n - 1), 3) for i in range(n)]
    first_right = len(core) + len(e_top) + 1
    faces += [(first_right + (n - 1) * n + j, 2) for j in range(n)]
    n_rubber = len(reg.xy)
    # plate: linear elements above the cord
    preg = Registry(start=n_rubber + 1)
    plate, _ = block(preg, lambda s, t: (PLATE_W * s, R + PLATE_T * t), 6, 1, 1)
    xy = {**reg.xy, **preg.xy}
    return {"xy": xy, "rubber": rubber, "plate": plate, "faces": faces,
            "plate_faces": [(len(rubber) + 1 + i, 1) for i in range(6)],
            "n_rubber_nodes": n_rubber,
            "xsym": [k for k, (x, _) in xy.items() if abs(x) < 1e-9],
            "ysym": [k for k, (_, y) in reg.xy.items() if abs(y) < 1e-9],
            "ptop": [k for k, (_, y) in preg.xy.items() if abs(y - (R + PLATE_T)) < 1e-9],
            "arc": sorted((k for k, (x, y) in reg.xy.items() if abs(math.hypot(x, y) - R) < 1e-9),
                          key=lambda k: -reg.xy[k][1])}


# ----------------------------------------------------------------------------- decks

def _ids(ids) -> str:
    ids = list(ids)
    return "\n".join(", ".join(map(str, ids[i:i + 12])) for i in range(0, len(ids), 12))


def material(kind: str, c10: float, kmu: float) -> tuple[str, str]:
    """Material name and keyword block: the UMATs, or the built-in Neo-Hookean (+ Prony)."""
    d1 = d1_of(c10, kmu)
    if kind == "umat":
        return "ABAQUSNL_NEOHOOKE", f"*MATERIAL, NAME=ABAQUSNL_NEOHOOKE\n*USER MATERIAL, CONSTANTS=2\n{c10:.10g}, {d1:.10g}"
    if kind == "umat_visco":
        props = f"{c10:.10g}, {d1:.10g}, " + ", ".join(f"{g}, {t}" for g, t in PRONY)
        return "ABAQUSNL_VISCO", (f"*MATERIAL, NAME=ABAQUSNL_VISCO\n*USER MATERIAL, CONSTANTS={2 + 2 * len(PRONY)}\n"
                                  f"{props}\n*DEPVAR\n{6 * (len(PRONY) + 1)}")
    hyper = f"*HYPERELASTIC, NEO HOOKE{', MODULI=INSTANTANEOUS' if kind == 'builtin_visco' else ''}\n{c10:.10g}, {d1:.10g}"
    if kind == "builtin_visco":
        hyper += "\n*VISCOELASTIC, TIME=PRONY\n" + "\n".join(f"{g}, 0., {t}" for g, t in PRONY)
    return "RUBBER", f"*MATERIAL, NAME=RUBBER\n{hyper}"


def deck(case: dict, *, etype: str, kind: str, solver: str, c10: float = C10, kmu: float = KMU,
         k_pen: float = K_PEN, title: str = "") -> str:
    xy = case["xy"]
    visco = kind in ("umat_visco", "builtin_visco")
    mname, mat = material(kind, c10, kmu)
    o = [f"*HEADING\nO-ring cord, 25% squeeze, plane strain quarter model: {title}", "*NODE, NSET=NALL"]
    o += [f"{k}, {x:.12g}, {y:.12g}" for k, (x, y) in xy.items()]
    o.append(f"*ELEMENT, TYPE={etype}, ELSET=ERUB")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(case["rubber"], start=1)]
    o.append("*ELEMENT, TYPE=CPE4, ELSET=EPLATE")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(case["plate"], start=len(case["rubber"]) + 1)]
    for name, ids in (("NXSYM", case["xsym"]), ("NYSYM", case["ysym"]), ("NPTOP", case["ptop"])):
        o += [f"*NSET, NSET={name}", _ids(ids)]
    o += ["*SURFACE, NAME=SRUB, TYPE=ELEMENT"] + [f"{e}, S{f}" for e, f in case["faces"]]
    o += ["*SURFACE, NAME=SPLATE, TYPE=ELEMENT"] + [f"{e}, S{f}" for e, f in case["plate_faces"]]
    o += [mat, f"*SOLID SECTION, ELSET=ERUB, MATERIAL={mname}", "1.",
          "*MATERIAL, NAME=STEEL", "*ELASTIC", f"{E_PLATE:g}, {NU_PLATE:g}",
          "*SOLID SECTION, ELSET=EPLATE, MATERIAL=STEEL", "1.",
          "*SURFACE INTERACTION, NAME=FRICTIONLESS",
          "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR", f"{k_pen:.6g},",
          "*CONTACT PAIR, INTERACTION=FRICTIONLESS, TYPE=SURFACE TO SURFACE", "SRUB, SPLATE",
          "*BOUNDARY", "NXSYM, 1, 1, 0.", "NYSYM, 2, 2, 0.", "NPTOP, 1, 1, 0."]
    steps = [(T_RAMP, DT_RAMP, True)] + ([(T_END - T_RAMP, DT_HOLD, False)] if visco else [])
    for dur, dt, load in steps:
        nlg = "NLGEOM" if solver == "ccx" else "NLGEOM=YES"
        o.append(f"*STEP, {nlg}, INC=10000")
        if solver == "ccx":
            o += ["*STATIC", f"{dt:g}, {dur:g}, {dt / 1000:g}, {dt:g}"]
        elif visco:
            o += ["*VISCO", f"{dt:g}, {dur:g}, {dt:g}, {dt:g}"]          # fixed increments
        else:
            o += ["*STATIC", f"{dt:g}, {dur:g}, {dt:g}, {dt:g}"]
        if load:
            o += ["*BOUNDARY", f"NPTOP, 2, 2, {-DELTA:.10g}"]
        if solver == "ccx":
            o += ["*NODE PRINT, NSET=NPTOP, TOTALS=ONLY", "RF", "*NODE FILE", "U", "*EL FILE", "S",
                  "*CONTACT FILE", "CDIS, CSTR"]
        else:
            o += ["*NODE PRINT, NSET=NPTOP, TOTALS=YES, SUMMARY=NO", "RF",
                  "*CONTACT PRINT, SLAVE=SRUB, FREQUENCY=5", "CPRESS, COPEN"]
        o.append("*END STEP")
    return "\n".join(o) + "\n"


# ----------------------------------------------------------------------------- results

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"   # also "1." and Fortran D exponents


def run_ccx(exe: Path, job: Path) -> None:
    env = {**os.environ, "OMP_NUM_THREADS": "1"}  # multithreaded ccx 2.23 gave silent wrong answers
    res = subprocess.run([str(exe), "-i", job.stem], cwd=job.parent, capture_output=True, text=True, env=env)
    (job.parent / f"{job.stem}.ccx.log").write_text(res.stdout + res.stderr)
    if res.returncode != 0 or "*ERROR" in res.stdout or not job.with_suffix(".dat").exists():
        raise RuntimeError(f"ccx failed on {job.name}; see {job.stem}.ccx.log")


def ccx_force_history(job: Path) -> list[tuple[float, float]]:
    """(time, force per unit length of the whole cord, N/mm): 2 x RF_y on the quarter model."""
    dat = job.with_suffix(".dat").read_text()
    pat = r"total force \(fx,fy,fz\) for set NPTOP and time\s+(" + _NUM + r")\s*\n\s*\n\s*(" + _NUM + r")\s+(" + _NUM + ")"
    return [(float(t), -2.0 * float(fy)) for t, _, fy in re.findall(pat, dat)]


def ccx_contact(job: Path, case: dict, t: float) -> list[tuple[float, float]]:
    """(deformed x, contact pressure) of every arc node, at the output nearest time t."""
    res = read_frd(job.with_suffix(".frd"))[2]
    pick = lambda name: min(((tt, d) for nm, _, d, tt in res if nm == name), key=lambda b: abs(b[0] - t))[1]
    cont, disp = pick("CONTACT"), pick("DISP")
    arc = set(case["arc"])
    return sorted((case["xy"][n][0] + disp[n][0], cont.get(n, [0, 0, 0, 0.0])[3]) for n in arc)


def contact_metrics(prof: list[tuple[float, float]]) -> tuple[float, float]:
    """Peak contact pressure and contact half-width (deformed x of the outermost node in contact)."""
    p = [q for q in prof if q[1] > 1e-9]
    if not p:
        return 0.0, 0.0
    return max(v for _, v in p), max(x for x, _ in p)


def abaqus_increments(dat: Path, steps: list[tuple[float, float]]) -> list[tuple[float, str]]:
    """(time, text of the increment) for every printed increment. Abaqus prints times to 3
    significant figures only, so they are rebuilt from the step and increment numbers."""
    text = dat.read_text(errors="replace")
    t0s, t = [], 0.0
    for dur, dt in steps:
        t0s.append((t, dt))
        t += dur
    out, step, prev = [], 0, 0
    pieces = re.split(r"INCREMENT\s+(\d+)\s+SUMMARY", text)
    for k_str, body in zip(pieces[1::2], pieces[2::2]):
        k = int(k_str)
        if k <= prev:
            step += 1
        prev = k
        t0, dt = t0s[step]
        out.append((round(t0 + k * dt, 9), body))
    return out


def abaqus_results(dat: Path, visco: bool) -> tuple[list[tuple[float, float]], dict[float, float]]:
    """Force history (N/mm of cord) and peak CPRESS at each increment with a contact table."""
    steps = [(T_RAMP, DT_RAMP)] + ([(T_END - T_RAMP, DT_HOLD)] if visco else [])
    num = _NUM
    force, pmax = [], {}
    for t, body in abaqus_increments(dat, steps):
        m = re.search(r"^\s*TOTAL\s+(" + num + r")\s+(" + num + ")", body, re.M)
        if m:
            force.append((t, -2.0 * float(m.group(2).replace("D", "E"))))
        if "CPRESS" in body:
            ps = [float(q.group(2).replace("D", "E")) for q in
                  re.finditer(r"^\s*(\d+)\s+(?:[A-Z]{2}\s+)?(" + num + r")\s+(" + num + r")\s*$",
                              body[body.index("CPRESS"):], re.M)]
            if ps:
                pmax[t] = max(ps)
    return force, pmax


# ----------------------------------------------------------------------------- driver

def runs() -> list[dict]:
    out = []
    for lvl in (2, 4, 8, 16, 32):
        out.append(dict(study="mesh", etype="CPE8R", level=lvl, kind="umat"))
    out.append(dict(study="builtin", etype="CPE8R", level=8, kind="builtin"))
    for lvl in (8, 16):
        for et in ("CPE4", "CPE8"):
            out.append(dict(study="elements", etype=et, level=lvl, kind="umat"))
    for kmu in (100, 5000):
        out.append(dict(study="kmu", etype="CPE8R", level=16, kind="umat", kmu=kmu))
    for kp in (1e3, 1e5):
        out.append(dict(study="penalty", etype="CPE8R", level=16, kind="umat", k_pen=kp))
    out.append(dict(study="visco", etype="CPE8R", level=16, kind="umat_visco"))
    out.append(dict(study="long_term", etype="CPE8R", level=16, kind="umat",
                    c10=C10 * (1 - sum(g for g, _ in PRONY))))
    return out


def job_name(r: dict) -> str:
    extra = ""
    if r.get("kmu"):
        extra += f"_kmu{r['kmu']}"
    if r.get("k_pen"):
        extra += f"_kpen{r['k_pen']:.0e}".replace("+0", "")
    if r.get("c10"):
        extra += "_longterm"
    return f"{r['kind']}_{r['etype']}_n{r['level']}{extra}"


def solve_all() -> None:
    exes = {"umat": BIN / "ccx_2.23_umat_neohooke", "builtin": BIN / "ccx_2.23_umat_neohooke",
            "umat_visco": BIN / "ccx_2.23_umat_visco"}
    for r in runs():
        case = build_mesh(r["level"], ORDER[r["etype"]])
        name = job_name(r)
        job = RUN / f"{name}.inp"
        job.write_text(deck(case, etype=r["etype"], kind=r["kind"], solver="ccx", c10=r.get("c10", C10),
                            kmu=r.get("kmu", KMU), k_pen=r.get("k_pen", K_PEN), title=name))
        run_ccx(exes[r["kind"]], job)
        print(f"solved {name}", flush=True)


def write_abaqus_decks() -> list[tuple]:
    """Built-in model with hybrid elements; only meshes under the 1,000-node cap."""
    abq = []
    for lvl, et in ((4, "CPE8RH"), (8, "CPE8RH"), (8, "CPE4H")):
        case = build_mesh(lvl, ORDER[et])
        if len(case["xy"]) > 1000:
            continue
        for kind in ("builtin", "builtin_visco"):
            name = f"{kind}_{et}_n{lvl}"
            (RUN / "abaqus" / f"{name}.inp").write_text(
                deck(case, etype=et, kind=kind, solver="abaqus", title=name))
            abq.append((name, kind, et, lvl, len(case["xy"])))
    (RUN / "abaqus" / "run_all.bat").write_text(
        "\r\n".join(["@echo off"] + [f"call abaqus job={a[0]} interactive" for a in abq]) + "\r\n")
    return abq


def report(collect_abaqus: bool) -> None:
    rows, hist, profiles = [], {}, {}
    for r in runs():
        case = build_mesh(r["level"], ORDER[r["etype"]])
        name = job_name(r)
        job = RUN / f"{name}.inp"
        fh = ccx_force_history(job)
        hist[name] = fh
        f_ramp = min(fh, key=lambda q: abs(q[0] - T_RAMP))[1]
        prof = ccx_contact(job, case, T_RAMP)
        profiles[name] = prof
        pmax, b = contact_metrics(prof)
        row = {"study": r["study"], "job": name, "solver": "ccx", "element": r["etype"], "level": r["level"],
               "elements": len(case["rubber"]), "nodes": len(case["xy"]), "kmu": r.get("kmu", KMU),
               "k_pen": r.get("k_pen", K_PEN), "f_squeezed_N_per_mm": f_ramp,
               "p_max_MPa": pmax, "contact_halfwidth_mm": b}
        if r["kind"] == "umat_visco":
            row["f_end_N_per_mm"] = fh[-1][1]
            prof_end = ccx_contact(job, case, T_END)
            profiles[name + "_end"] = prof_end
            row["p_max_end_MPa"] = contact_metrics(prof_end)[0]
        rows.append(row)
        print(f"{r['study']:9s} {name:32s} {len(case['rubber']):5d} el {len(case['xy']):6d} nodes  "
              f"f = {f_ramp:.5f} N/mm  p_max = {pmax:.4f} MPa  b = {b:.3f} mm"
              + (f"  f(40 s) = {fh[-1][1]:.5f}  p_max(40 s) = {row['p_max_end_MPa']:.4f}"
                 if r['kind'] == 'umat_visco' else ""))

    abq_hist = {}
    if collect_abaqus:
        for kind in ("builtin", "builtin_visco"):
            for et, lvl in (("CPE8RH", 4), ("CPE8RH", 8), ("CPE4H", 8)):
                name = f"{kind}_{et}_n{lvl}"
                dat = RUN / "abaqus" / f"{name}.dat"
                if not dat.exists():
                    print(f"(no Abaqus result {name})")
                    continue
                force, pmax = abaqus_results(dat, kind == "builtin_visco")
                abq_hist[name] = force
                f_ramp = min(force, key=lambda q: abs(q[0] - T_RAMP))[1]
                p_ramp = pmax[min(pmax, key=lambda t: abs(t - T_RAMP))]
                row = {"study": "abaqus", "job": name, "solver": "abaqus", "element": et, "level": lvl,
                       "f_squeezed_N_per_mm": f_ramp, "p_max_MPa": p_ramp}
                if kind == "builtin_visco":
                    row["f_end_N_per_mm"] = force[-1][1]
                    row["p_max_end_MPa"] = pmax[max(pmax)]
                rows.append(row)
                print(f"abaqus    {name:32s} f = {f_ramp:.4f} N/mm  p_max = {p_ramp:.4f} MPa"
                      + (f"  f(40 s) = {force[-1][1]:.4f}  p_max(40 s) = {row['p_max_end_MPa']:.4f}"
                         if kind == "builtin_visco" else ""))

    # force-squeeze curve against Lindley (elastic, level 16)
    fh = hist["umat_CPE8R_n16"]
    print("\nsqueeze   FE f (N/mm)   Lindley   FE / Lindley")
    for t, f in fh[4::5]:
        r = SQUEEZE * t
        print(f"  {r:5.3f}   {f:9.5f}   {lindley(r):8.5f}   {f / lindley(r):6.3f}")
    print(f"Lindley (empirical), 25% squeeze: f = {lindley(SQUEEZE):.4f} N/mm")

    with open(RUN / "results.csv", "w", newline="") as fh_:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        w = csv.DictWriter(fh_, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    plot(hist, profiles, abq_hist, RUN / "oring.png")
    print(f"Results: {RUN / 'results.csv'}\nPlot: {RUN / 'oring.png'}")


def plot(hist: dict, profiles: dict, abq: dict, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    r = np.linspace(0, SQUEEZE, 100)
    for name, lab, sty in (("umat_CPE8R_n16", "CalculiX + UMAT, CPE8R (level 16)", "-"),
                           ("umat_CPE4_n16", "CPE4 (level 16): volumetric locking", "--")):
        t, f = zip(*hist[name])
        ax.plot(SQUEEZE * np.array(t), f, sty, label=lab)
    if "builtin_CPE8RH_n8" in abq:
        t, f = zip(*abq["builtin_CPE8RH_n8"])
        ax.plot(SQUEEZE * np.array(t), f, "x", ms=4, color="C3", label="Abaqus built-in, CPE8RH (level 8)")
    ax.plot(r, [lindley(q) for q in r], ":", color="k", label="Lindley (empirical)")
    ax.set_xlabel("squeeze (fraction of cord diameter)")
    ax.set_ylabel("force per unit length (N/mm)")
    ax.set_title("Squeeze force, elastic", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    ax = axes[1]
    for name, lab in (("umat_CPE8R_n8", "level 8"), ("umat_CPE8R_n16", "level 16"), ("umat_CPE8R_n32", "level 32"),
                      ("umat_visco_CPE8R_n16", "viscoelastic, end of squeeze"),
                      ("umat_visco_CPE8R_n16_end", "viscoelastic, t = 40 s")):
        x, p = zip(*profiles[name])
        ax.plot(x, p, "-o" if "visco" not in name else "-", ms=2.5, label=lab)
    ax.set_xlim(0, 0.8)
    ax.set_xlabel("x along the plate (mm)")
    ax.set_ylabel("contact pressure (MPa)")
    ax.set_title("Contact pressure at 25% squeeze", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    ax = axes[2]
    t, f = zip(*hist["umat_visco_CPE8R_n16"])
    ax.plot(t, f, "-", label="CalculiX + viscoelastic UMAT")
    if "builtin_visco_CPE8RH_n8" in abq:
        ta, fa = zip(*abq["builtin_visco_CPE8RH_n8"])
        ax.plot(ta, fa, "x", ms=3.5, color="C3", label="Abaqus built-in, CPE8RH (level 8)")
    f_inst = min(hist["umat_CPE8R_n16"], key=lambda q: abs(q[0] - T_RAMP))[1]
    f_long = min(hist["umat_CPE8R_n16_longterm"], key=lambda q: abs(q[0] - T_RAMP))[1]
    ax.axhline(f_inst, ls="--", color="0.5", lw=1, label="elastic, instantaneous C10")
    ax.axhline(f_long, ls=":", color="0.3", lw=1, label="elastic, long-term C10 (1 - sum g)")
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(0, T_END)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("force per unit length (N/mm)")
    ax.set_title("Sealing force relaxation (illustrative Prony series)", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--report-only", action="store_true", help="skip the CalculiX runs, read existing results")
    ap.add_argument("--collect-abaqus", action="store_true")
    args = ap.parse_args()
    (RUN / "abaqus").mkdir(parents=True, exist_ok=True)
    if not args.report_only:
        solve_all()
    abq = write_abaqus_decks()
    print("Abaqus decks:", ", ".join(f"{a[0]} ({a[4]} nodes)" for a in abq))
    report(args.collect_abaqus)


if __name__ == "__main__":
    main()
