"""Project 4: parametric snap-fit hook in CalculiX (mesh, deck, solve, parse).

A cantilever hook, clamped at its root, with a hook head at the free end, is assembled by a
rigid pin (the rounded edge of the mating part) that moves along the beam axis, rides up
the lead ramp of the head (bending the beam by the undercut Y), passes the crest, drops
behind the retention face, and is then pulled back off over the retention face.

Geometry (x along the beam from the root, y across its thickness, z across its width b):
    beam     0 <= x <= L + c, thickness h(x): h0 at the root, linear to h1 = taper * h0
             at x = L, then h1 under the head
    head     on top of the beam, x from L to L + c, height Y (the undercut):
             retention face from (L, h1) up at angle alpha_r, crest of length f at y = h1 + Y,
             lead ramp down at angle alpha to the tip (L + c, h1);
             c = Y / tan(alpha_r) + f + Y / tan(alpha)
    pin      rigid cylinder of radius r, its lowest point at y = h1 + g (g a small gap), so
             the beam must deflect by about Y to let it pass
Model: 3D slice of width b, one C3D8I element across the width (the beam bends about z),
linear elastic, NLGEOM, static, surface-to-surface penalty contact with Coulomb friction
between the pin (slave: a steel ring moved through its inner nodes, effectively rigid) and
the head (master). Step 1 inserts (the pin travels in -x past the retention face), step 2 retracts.

Outputs per increment: the force on the pin (x: insertion / retention force, per beam),
its travel, and the strain at the root (largest tensile and compressive axial strain
over the integration points of the first element column).

Usage (from snapfit/):
    uv run snapfit.py                         # baseline design, plot
    uv run snapfit.py --set L=12 alpha=25     # change parameters
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verification"))
from fea_common import run_ccx  # noqa: E402

RUN = HERE / "runs"
_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


@dataclass(frozen=True)
class Design:
    L: float = 15.0          # beam length, root to the retention face (mm)
    h0: float = 1.5          # root thickness (mm)
    taper: float = 1.0       # thickness at the head / at the root
    b: float = 4.0           # width (mm)
    Y: float = 1.0           # undercut, height of the head (mm)
    alpha: float = 30.0      # lead (insertion) angle (deg)
    alpha_r: float = 45.0    # retention angle (deg)
    f: float = 0.5           # crest length (mm)
    mu: float = 0.3          # friction coefficient
    E: float = 2400.0        # Young's modulus (MPa), polycarbonate
    nu: float = 0.38
    r: float = 0.5           # pin radius (mm)
    rc: float = 0.2          # fillet radius of the two crest corners (mm)

    @property
    def h1(self) -> float:
        return self.taper * self.h0

    @property
    def c(self) -> float:
        return (self.Y / math.tan(math.radians(self.alpha_r)) + self.f
                + self.Y / math.tan(math.radians(self.alpha)))

    def tag(self) -> str:
        d = asdict(self)
        base = asdict(Design())
        # no dots: CalculiX job names and Path.with_suffix stop at the first one
        diff = [f"{k}{v:g}".replace(".", "p") for k, v in d.items() if v != base[k]]
        return "base" if not diff else "_".join(diff)


@dataclass(frozen=True)
class Mesh:
    dx: float = 0.25         # target element size along the beam (mm)
    ny: int = 6              # elements through the beam thickness
    h_head: float = 0.1      # largest element edge on the head surface (mm)
    h_corner: float = 0.02   # element edge on the crest fillets (mm), growing away from them
    n_pin: int = 96          # segments around the pin
    nz_pin: int = 8          # pin elements along its length (the slave faces must not be slivers)
    k_pen: float = 1e4       # contact penalty (MPa/mm)
    stick: float = 1e4       # friction stick slope (MPa/mm)
    gap: float = 0.02        # pin clearance over the tip (mm)
    n_inc: int = 200         # increments per step at most (automatic, cut back at contact changes)


# ----------------------------------------------------------------------------- mesh

class Nodes:
    def __init__(self):
        self.ids: dict[tuple, int] = {}
        self.xyz: dict[int, tuple[float, float, float]] = {}

    def __call__(self, x: float, y: float, z: float) -> int:
        key = (round(x, 9), round(y, 9), round(z, 9))
        if key not in self.ids:
            self.ids[key] = len(self.ids) + 1
            self.xyz[self.ids[key]] = (x, y, z)
        return self.ids[key]


def _fillet(P, d1, d2, rho, n=60):
    """Arc rounding the convex corner P (incoming direction d1, outgoing d2) with radius rho:
    points from the tangent point on the incoming edge to the one on the outgoing edge."""
    P, d1, d2 = (np.asarray(v, float) for v in (P, d1, d2))
    theta = math.acos(np.clip(d1 @ d2, -1.0, 1.0))           # turn angle
    b = d2 - d1
    b /= np.linalg.norm(b)                                    # bisector, into the material
    C = P + b * rho / math.cos(0.5 * theta)
    a0, a1 = (P - rho * math.tan(0.5 * theta) * d1) - C, (P + rho * math.tan(0.5 * theta) * d2) - C
    ang0, ang1 = math.atan2(a0[1], a0[0]), math.atan2(a1[1], a1[0])
    ang1 = ang0 + (ang1 - ang0 + math.pi) % (2 * math.pi) - math.pi
    t = np.linspace(ang0, ang1, n)
    return C + rho * np.c_[np.cos(t), np.sin(t)]


def _polyline(*parts) -> np.ndarray:
    pts = [np.asarray(parts[0], float).reshape(-1, 2)]
    for q in parts[1:]:
        q = np.asarray(q, float).reshape(-1, 2)
        pts.append(q[1:] if np.allclose(q[0], pts[-1][-1]) else q)
    return np.vstack(pts)


def _arclen(P: np.ndarray) -> np.ndarray:
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]


def _place(P: np.ndarray, fine: tuple[bool, bool], n: int, ms) -> np.ndarray:
    """n + 1 points along the polyline P, graded from h_corner at a 'fine' end to h_head."""
    s = _arclen(P)
    S = s[-1]
    ss = np.linspace(0.0, S, 4001)
    dist = np.full_like(ss, np.inf)
    if fine[0]:
        dist = np.minimum(dist, ss)
    if fine[1]:
        dist = np.minimum(dist, S - ss)
    h = np.minimum(ms.h_head, ms.h_corner + 0.2 * dist)
    N = np.r_[0.0, np.cumsum(0.5 * (1 / h[1:] + 1 / h[:-1]) * np.diff(ss))]
    sk = np.interp(np.linspace(0.0, N[-1], n + 1), N, ss)
    return np.c_[np.interp(sk, s, P[:, 0]), np.interp(sk, s, P[:, 1])]


def _count(P: np.ndarray, fine: tuple[bool, bool], ms) -> int:
    s = _arclen(P)
    ss = np.linspace(0.0, s[-1], 4001)
    dist = np.full_like(ss, np.inf)
    if fine[0]:
        dist = np.minimum(dist, ss)
    if fine[1]:
        dist = np.minimum(dist, s[-1] - ss)
    h = np.minimum(ms.h_head, ms.h_corner + 0.2 * dist)
    return max(2, math.ceil(np.trapezoid(1 / h, ss)))


def head_grid(d: Design, ms) -> np.ndarray:
    """Nodes (nu + 1, nv + 1, 2) of the head, a transfinite (Coons) map of its four sides:
    bottom on the beam top, left the retention face, right the lead ramp, top the crest; the
    two crest corners rounded with radius rc, each fillet split at its midpoint between the
    side and the top, and the mesh graded towards the fillets."""
    A, B = np.array([d.L, d.h1]), np.array([d.L + d.c, d.h1])
    Pl = np.array([d.L + d.Y / math.tan(math.radians(d.alpha_r)), d.h1 + d.Y])
    Pr = np.array([d.L + d.c - d.Y / math.tan(math.radians(d.alpha)), d.h1 + d.Y])
    unit = lambda v: v / np.linalg.norm(v)
    ex = np.array([1.0, 0.0])
    al, ar = math.radians(d.alpha_r), math.radians(d.alpha)
    if d.rc * (math.tan(0.5 * al) + math.tan(0.5 * ar)) >= d.f:
        raise ValueError("crest too short for the fillets: reduce rc")
    fl = _fillet(Pl, unit(Pl - A), ex, d.rc)          # retention corner, left to right
    fr = _fillet(Pr, ex, unit(B - Pr), d.rc)          # ramp corner, left to right
    ml, mr = len(fl) // 2, len(fr) // 2
    left = _polyline(A, fl[:ml + 1])                  # bottom to top
    top = _polyline(fl[ml:], fr[:mr + 1])             # left to right
    right = _polyline(B, fr[mr:][::-1])               # bottom to top
    nv = max(_count(left, (False, True), ms), _count(right, (False, True), ms))
    nu = _count(top, (True, True), ms)
    Lf, Rt = _place(left, (False, True), nv, ms), _place(right, (False, True), nv, ms)
    Tp = _place(top, (True, True), nu, ms)
    # bottom: halfway between uniform and the top's grading, so the beam columns under the
    # head are not slivers
    uT = _arclen(Tp) / _arclen(Tp)[-1]
    uB = 0.5 * (uT + np.linspace(0.0, 1.0, nu + 1))
    Bt = A + np.outer(uB, B - A)
    vL, vR = _arclen(Lf) / _arclen(Lf)[-1], _arclen(Rt) / _arclen(Rt)[-1]
    G = np.zeros((nu + 1, nv + 1, 2))
    for i in range(nu + 1):
        for j in range(nv + 1):
            u = 0.5 * (uB[i] + uT[i])
            v = (1 - u) * vL[j] + u * vR[j]
            u = (1 - v) * uB[i] + v * uT[i]
            G[i, j] = ((1 - v) * Bt[i] + v * Tp[i] + (1 - u) * Lf[j] + u * Rt[j]
                       - ((1 - u) * (1 - v) * A + u * (1 - v) * B + (1 - u) * v * Tp[0] + u * v * Tp[-1]))
    G[:, 0], G[:, -1], G[0, :], G[-1, :] = Bt, Tp, Lf, Rt
    return G


def build(d: Design, ms: Mesh = Mesh()) -> dict:
    nd = Nodes()
    zs = (0.0, d.b)
    G = head_grid(d, ms)
    nxh, nyh = G.shape[0] - 1, G.shape[1] - 1
    # x grid: beam to L, then the head region L..L+c on the head's bottom nodes
    nxb = max(4, math.ceil(d.L / ms.dx))
    xb = list(np.linspace(0.0, d.L, nxb + 1))
    xh = list(G[:, 0, 0])
    xs = xb + xh[1:]
    th = lambda x: d.h0 + (d.h1 - d.h0) * min(x / d.L, 1.0)

    hexa = lambda q: [nd(*q[k][:2], zs[0]) for k in range(4)] + [nd(*q[k][:2], zs[1]) for k in range(4)]
    beam, head, root, faces = [], [], [], {"retention": [], "crest": [], "ramp": []}
    for i in range(len(xs) - 1):
        for j in range(ms.ny):
            q = [(xs[i], th(xs[i]) * j / ms.ny), (xs[i + 1], th(xs[i + 1]) * j / ms.ny),
                 (xs[i + 1], th(xs[i + 1]) * (j + 1) / ms.ny), (xs[i], th(xs[i]) * (j + 1) / ms.ny)]
            beam.append(hexa(q))
            if i == 0:
                root.append(len(beam))
    # head: the mapped grid, bottom row on the beam top nodes
    pt = lambda i, j: (G[i, j, 0], G[i, j, 1]) if j else (xh[i], d.h1)
    n_beam = len(beam)
    for i in range(nxh):
        for j in range(nyh):
            q = [pt(i, j), pt(i + 1, j), pt(i + 1, j + 1), pt(i, j + 1)]
            head.append(hexa(q))
            e = n_beam + len(head)
            if i == 0:
                faces["retention"].append((e, "S6"))       # face 4-1 (x-min side) of the hex
            if i == nxh - 1:
                faces["ramp"].append((e, "S4"))            # face 2-3 (x-max side)
            if j == nyh - 1:
                faces["crest"].append((e, "S5"))           # face 3-4 (top)
    n_hook = len(nd.ids)
    # pin: a ring of steel elements, wider than the beam (the slave surface)
    xp0 = d.L + d.c + d.r + 0.1
    yp = d.h1 + ms.gap + d.r
    pin, ang = [], np.linspace(0.0, 2 * math.pi, ms.n_pin + 1)
    zp = np.linspace(-0.25 * d.b, 1.25 * d.b, ms.nz_pin + 1)
    for k in range(ms.n_pin):
        a0, a1 = ang[k], ang[k + 1]
        ring = [(xp0 + d.r * math.cos(a0), yp + d.r * math.sin(a0)),          # counter-clockwise:
                (xp0 + d.r * math.cos(a1), yp + d.r * math.sin(a1)),          # outer arc is face S3
                (xp0 + 0.6 * d.r * math.cos(a1), yp + 0.6 * d.r * math.sin(a1)),
                (xp0 + 0.6 * d.r * math.cos(a0), yp + 0.6 * d.r * math.sin(a0))]
        for z0, z1 in zip(zp[:-1], zp[1:]):
            pin.append([nd(*p, z0) for p in ring] + [nd(*p, z1) for p in ring])
    inner = sorted(nd.ids[k] for k in nd.ids if nd.ids[k] > n_hook
                   and abs(math.hypot(k[0] - xp0, k[1] - yp) - 0.6 * d.r) < 1e-6)
    clamp = [n for n, (x, y, z) in nd.xyz.items() if n <= n_hook and abs(x) < 1e-9]
    # the fillet midpoints of the two crest corners (z = 0): retention side, ramp side
    crest = [nd(*G[0, -1], 0.0), nd(*G[-1, -1], 0.0)]
    return {"crest": crest, "xyz": nd.xyz, "beam": beam, "head": head, "pin": pin, "root": root, "faces": faces,
            "n_hook": n_hook,
            "clamp": clamp, "xp0": xp0, "yp": yp, "pin_inner": inner,
            "x_end": d.L - 0.5 * d.r}            # pin centre at the end of insertion


# ----------------------------------------------------------------------------- deck

def _lines(ids, k=10):
    ids = list(ids)
    return "\n".join(", ".join(map(str, ids[i:i + k])) for i in range(0, len(ids), k))


def deck(d: Design, m: dict, ms: Mesh = Mesh()) -> str:
    o = [f"*HEADING\nsnap-fit hook {d.tag()}", "*NODE, NSET=NALL"]
    o += [f"{n}, {x:.10g}, {y:.10g}, {z:.10g}" for n, (x, y, z) in sorted(m["xyz"].items())]
    # beam C3D8I (bending); head C3D8: its thin layers (needed for the contact) are 1/80 as
    # tall as they are wide, and the incompatible modes made the contact diverge there
    hook = m["beam"] + m["head"]
    o.append("*ELEMENT, TYPE=C3D8I, ELSET=EBEAM")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(m["beam"], 1)]
    o.append("*ELEMENT, TYPE=C3D8, ELSET=EHEAD")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(m["head"], len(m["beam"]) + 1)]
    o += ["*ELSET, ELSET=EHOOK", "EBEAM, EHEAD"]
    o.append("*ELEMENT, TYPE=C3D8, ELSET=EPIN")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(m["pin"], len(hook) + 1)]
    o += ["*ELSET, ELSET=EROOT", _lines(m["root"]),
          "*NSET, NSET=NCLAMP", _lines(m["clamp"]),
          "*NSET, NSET=NPININ", _lines(m["pin_inner"]),
          "*NSET, NSET=NPINU", str(m["pin_inner"][0]),
          "*NSET, NSET=NCREST", ", ".join(map(str, m["crest"]))]
    o.append("*SURFACE, NAME=SHEAD, TYPE=ELEMENT")
    o += [f"{e}, {s}" for key in ("retention", "crest", "ramp") for e, s in m["faces"][key]]
    o.append("*SURFACE, NAME=SPIN, TYPE=ELEMENT")
    o += [f"{len(hook) + k + 1}, S3" for k in range(len(m["pin"]))]      # outer face of the ring
    o += ["*MATERIAL, NAME=PC", "*ELASTIC", f"{d.E:g}, {d.nu:g}",
          "*MATERIAL, NAME=STEEL", "*ELASTIC", "210000., 0.3",
          "*SOLID SECTION, ELSET=EHOOK, MATERIAL=PC",
          "*SOLID SECTION, ELSET=EPIN, MATERIAL=STEEL",
          "*SURFACE INTERACTION, NAME=SI",
          "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR", f"{ms.k_pen:g},"]
    if d.mu > 0:
        o += ["*FRICTION", f"{d.mu:g}, {ms.stick:g}"]
    # surface-to-surface, the pin as slave: CalculiX freezes each slave point's projection on
    # the master for an increment, and on the curved pin as master that tilts the contact force
    # by (slide per increment) / r, a spurious friction of ~0.07 here; on the flat head faces
    # the master normal does not change along the slide. The pin is a steel ring driven
    # through its inner nodes, not a *RIGID BODY: with a rigid body, surface-to-surface
    # friction stalled before contact started, and node-to-surface chattered (see README)
    o += ["*CONTACT PAIR, INTERACTION=SI, TYPE=SURFACE TO SURFACE", "SPIN, SHEAD",
          "*BOUNDARY", "NCLAMP, 1, 3, 0.", "NPININ, 2, 3, 0."]
    travel = m["x_end"] - m["xp0"]
    for k, u in enumerate((travel, 0.0)):
        o += ["*STEP, NLGEOM, INC=10000", "*STATIC", f"{1 / ms.n_inc:g}, 1., 1e-6, {1 / ms.n_inc:g}",
              "*BOUNDARY", f"NPININ, 1, 1, {u:.10g}",
              "*NODE PRINT, NSET=NPINU, FREQUENCY=1", "U",
              "*NODE PRINT, NSET=NCREST, FREQUENCY=1", "U",
              "*NODE PRINT, NSET=NPININ, TOTALS=ONLY, FREQUENCY=1", "RF",
              "*EL PRINT, ELSET=EROOT, FREQUENCY=1", "S",
              "*END STEP"]
    return "\n".join(o) + "\n"


# ----------------------------------------------------------------------------- results

IP_ETA = np.array([-1, -1, 1, 1, -1, -1, 1, 1]) / math.sqrt(3.0)   # C3D8(I) integration points, eta (y)


def _f(q: str) -> float:
    """Fortran output: 3-digit exponents lose the E ('1.444728-109')."""
    return float(re.sub(r"(\d)([-+]\d{3})$", r"\1E\2", q))


def root_strain(rows, h0: float, ny: int) -> tuple[float, float]:
    """Axial component at the root faces (y = 0, y = h0): a straight line fitted through the
    thickness to the integration-point values of the first element column (the integration
    points lie inside the elements). rows: elem, ip, xx, ...; layers j = 0..ny-1. Called on
    stresses (then / E: the nominal strain) since the clamped face, fixed in all directions,
    stops the Poisson contraction there and lowers the strain itself by ~23 % (see README)."""
    els = sorted({int(r[0]) for r in rows})
    y = np.array([(els.index(int(r[0])) + 0.5 * (1 + IP_ETA[int(r[1]) - 1])) * h0 / ny for r in rows])
    a, b0 = np.polyfit(y, np.array([r[2] for r in rows]), 1)
    return b0, a * h0 + b0


def history(job: Path, h0: float = Design.h0, ny: int = Mesh.ny, crest=None,
            E: float = Design.E) -> dict:
    """Per increment: pin displacement u (mm, negative while inserting), force on the pin
    (Fx, Fy, N), the largest tensile and compressive nominal axial strain sigma_xx / E at the
    root (root_strain),
    and, given the crest nodes [(id, x, y) retention side, ramp side], the head's clockwise rotation
    theta (rad, tip down: steepens the ramp, flattens the retention face) and the vertical
    displacements of the two crest nodes (v_ret, v_ramp)."""
    dat = job.with_suffix(".dat").read_text()
    keys = ("u", "Fx", "Fy", "e_max", "e_min", "step", "theta", "v_ret", "v_ramp")
    out = {k: [] for k in keys}
    blocks = re.split(r"\n (displacements|total force|stresses) \(", dat)
    step, last_t = 1, -1.0
    cur = {}
    for kind, body in zip(blocks[1::2], blocks[2::2]):
        head = body.splitlines()[0]
        t = float(re.search(r"time\s+(" + _NUM + ")", head).group(1))
        nset = re.search(r"set (\S+)", head).group(1)
        rows = []
        for ln in body.splitlines()[2:]:
            v = ln.split()
            if len(v) < 4 or not v[0].isdigit():
                break
            rows.append([_f(q) for q in v])
        if kind == "displacements" and nset == "NPINU":
            if cur:
                _close(out, cur)
            if t < last_t or (step == 1 and t > 1.0 + 1e-9):     # step time or total time
                step += 1
            last_t = t
            cur = {"step": step, "u": rows[0][1]}
        elif kind == "displacements" and nset == "NCREST" and crest is not None:
            (nl, xl, _), (nr, xr, _) = crest
            by_id = {int(r[0]): r[1:3] for r in rows}
            ul, ur = by_id[nl], by_id[nr]
            cur["theta"] = math.atan2(ul[1] - ur[1], (xr - xl) + ur[0] - ul[0])
            cur["v_ret"], cur["v_ramp"] = ul[1], ur[1]
        elif kind == "total force":
            v = [_f(q) for q in body.splitlines()[2].split()]
            cur["Fx"], cur["Fy"] = v[0], v[1]
        elif kind == "stresses":
            bot, top = (q / E for q in root_strain(rows, h0, ny))
            cur["e_max"], cur["e_min"] = max(top, bot), min(top, bot)
    if cur:
        _close(out, cur)
    return {k: np.array(v) for k, v in out.items()}


def _close(out, cur):
    for k in out:
        out[k].append(cur.get(k, np.nan))


def _median3(x: np.ndarray) -> np.ndarray:
    """3-point running median (ends kept): removes single-increment contact spikes."""
    y = x.copy()
    if len(x) > 2:
        y[1:-1] = np.median(np.stack([x[:-2], x[1:-1], x[2:]]), axis=0)
    return y


def peaks(h: dict) -> dict:
    """Peak forces robust to the contact noise (pitfalls 4 and 5 in the README).

    Insertion: the largest 3-point median of the force; a convex corner can give one-increment
    spikes of up to 80% at the ramp-to-crest transition.
    Pull-off: the largest 3-point median *before release*, the first increment where the force
    falls below half its running maximum for 3 increments in a row. After release the pin goes
    back over the crest and down the ramp, where the force is small but clustered spikes of up
    to twice the true pull-off force occur.
    Returns the values and their indices in the history, and the raw maxima for reference."""
    out = {}
    ins, ret = np.flatnonzero(h["step"] == 1), np.flatnonzero(h["step"] == 2)
    if len(ins):
        f = _median3(np.nan_to_num(-h["Fx"][ins]))
        k = int(np.argmax(f))
        out.update(F_insert=float(f[k]), k_insert=int(ins[k]), F_insert_raw=float(np.nanmax(-h["Fx"][ins])))
    if len(ret):
        g = _median3(np.nan_to_num(h["Fx"][ret]))
        run = np.maximum.accumulate(g)
        low = (g < 0.5 * run) & (run > 0.1 * g.max())
        persist = low & np.r_[low[1:], False] & np.r_[low[2:], False, False]
        end = int(np.argmax(persist)) if persist.any() else len(g)
        k = int(np.argmax(g[:end]))
        out.update(F_retain=float(g[k]), k_retain=int(ret[k]), F_retain_raw=float(np.nanmax(h["Fx"][ret])),
                   release=int(ret[end]) if end < len(g) else -1)
    return out


def summary(d: Design, h: dict, m: dict) -> dict:
    """Peak insertion force, peak retention (pull-off) force (see peaks), largest root strain."""
    p = peaks(h)
    return {"F_insert": p.get("F_insert", np.nan), "F_retain": p.get("F_retain", np.nan),
            "eps_root": float(max(h["e_max"].max(), -h["e_min"].min())),
            "F_insert_raw": p.get("F_insert_raw", np.nan), "F_retain_raw": p.get("F_retain_raw", np.nan),
            "travel": float(m["xp0"] - m["x_end"])}


def solve(d: Design, ms: Mesh = Mesh(), name: str | None = None, folder: Path = RUN,
          read_only: bool = False) -> dict:
    folder.mkdir(parents=True, exist_ok=True)
    m = build(d, ms)
    job = folder / f"{name or d.tag()}.inp"
    if not read_only:
        job.write_text(deck(d, m, ms))
        run_ccx(job, vtu=False)
    h = history(job, d.h0, ms.ny, [(n, *m["xyz"][n][:2]) for n in m["crest"]], d.E)
    return {"design": asdict(d), "history": h, "summary": summary(d, h, m), "mesh": m}


def guide(d: Design) -> dict:
    """Textbook design-guide estimates (Bayer; the suppliers' snap-fit guides): a straight
    cantilever of the root section, the full undercut, sharp corners, the nominal angles.
        P = 3 E I Y / l^3,  eps = 1.5 h0 Y / l^2,  W = P (mu + tan a) / (1 - mu tan a)
    l: to the corner the pin passes (ramp corner for insertion, retention corner for pull-off,
    mid-crest for the strain)."""
    a, ar = math.radians(d.alpha), math.radians(d.alpha_r)
    EI = d.E * d.b * d.h0**3 / 12
    l_ins = d.L + d.c - d.Y / math.tan(a)
    l_ret = d.L + d.Y / math.tan(ar)
    l_mid = l_ret + 0.5 * d.f
    P_ins, P_ret = 3 * EI * d.Y / l_ins**3, 3 * EI * d.Y / l_ret**3
    w = lambda ang: (d.mu + math.tan(ang)) / (1 - d.mu * math.tan(ang))
    return {"F_insert": P_ins * w(a), "F_retain": P_ret * w(ar), "eps_root": 1.5 * d.h0 * d.Y / l_mid**2,
            "P_insert": P_ins, "P_retain": P_ret}


def beam(d: Design, l: float, n: int = 2001) -> tuple[float, float, float]:
    """Tapered cantilever (Euler-Bernoulli + Timoshenko shear, head rigid beyond L) loaded by a
    unit force normal to it at x = l >= L: deflection from bending and from shear at l, and the
    rotation of the head."""
    x = np.linspace(0.0, d.L, n)
    EI = d.E * d.b * (d.h0 + (d.h1 - d.h0) * x / d.L) ** 3 / 12
    GA = 5 / 6 * d.E / (2 * (1 + d.nu)) * d.b * (d.h0 + (d.h1 - d.h0) * x / d.L)
    return (float(np.trapezoid((l - x) ** 2 / EI, x)), float(np.trapezoid(1 / GA, x)),
            float(np.trapezoid((l - x) / EI, x)))


def beam_guide(d: Design) -> dict:
    """The design guide with the actual beam: the tapered beam's stiffness, the head rotation
    theta it gives (which steepens the ramp to alpha + theta and flattens the retention face to
    alpha_r - theta), and the root strain from the root moment. Closed form, no FE; the full
    undercut Y is still assumed at sharp corners."""
    a, ar = math.radians(d.alpha), math.radians(d.alpha_r)
    l_ins, l_ret = d.L + d.c - d.Y / math.tan(a), d.L + d.Y / math.tan(ar)
    l_mid = l_ret + 0.5 * d.f
    w = lambda ang: (d.mu + math.tan(ang)) / (1 - d.mu * math.tan(ang))
    out = {}
    for key, l, sgn, ang in (("insert", l_ins, 1, a), ("retain", l_ret, -1, ar)):
        vb, vs, rot = beam(d, l)
        P = d.Y / (vb + vs)
        th = P * rot
        out[f"P_{key}"], out[f"theta_{key}"] = P, th
        out[f"F_{key}"] = P * w(ang + sgn * th)
    vb, vs, _ = beam(d, l_mid)
    P = d.Y / (vb + vs)
    out["eps_root"] = P * l_mid * 6 / (d.E * d.b * d.h0**2)
    return out


# ----------------------------------------------------------------------------- driver

def parse_set(items: list[str]) -> dict:
    out = {}
    for it in items:
        k, v = it.split("=")
        out[k] = float(v)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", nargs="*", default=[], help="design parameters, e.g. L=12 alpha=25")
    ap.add_argument("--read-only", action="store_true", help="re-read an existing run")
    args = ap.parse_args()
    d = replace(Design(), **parse_set(args.set))
    res = solve(d, read_only=args.read_only)
    s = res["summary"]
    print(json.dumps({"design": res["design"], **s}, indent=1))
    plot(res, RUN / f"{d.tag()}.png")


def plot(res: dict, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    h, m = res["history"], res["mesh"]
    trav = m["xp0"] - (m["xp0"] + h["u"])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for st, lab in ((1, "insertion"), (2, "retraction")):
        k = h["step"] == st
        ax[0].plot(trav[k], -h["Fx"][k], label=lab)
        ax[1].plot(trav[k], 100 * h["e_max"][k], label=f"{lab}, tension")
        ax[1].plot(trav[k], -100 * h["e_min"][k], "--", label=f"{lab}, compression")
    ax[0].set_xlabel("pin travel (mm)")
    ax[0].set_ylabel("force against the pin, -F_x (N)")
    ax[0].axhline(0, color="0.5", lw=0.6)
    ax[1].set_xlabel("pin travel (mm)")
    ax[1].set_ylabel("root axial strain magnitude (%)")
    for a in ax:
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)


if __name__ == "__main__":
    main()
