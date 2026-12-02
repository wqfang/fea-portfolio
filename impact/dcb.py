"""Project 3, step 3.4: double cantilever beam (DCB, mode I) with the cohesive-layer UMAT.

Two aluminium arms (E = 70 GPa, nu = 0.33), h = 2 mm thick and L = 100 mm long, bonded
by a T0 = 0.15 mm adhesive layer except over a precrack a0 = 30 mm, are pulled apart
at the cracked end through a pin at mid-height of each arm. The layer is the cohesive UMAT of Project 2, step 2.4
(umat/src/umat_cohesive.f) with its test constants: Kn = 200 N/mm^3, TN = 2 MPa,
GIC = 0.3 N/mm.

Model: plane strain (u_y = 0, a 1 mm slice), half of the specimen above the symmetry
plane through the middle of the layer: one arm (C3D8I, 4 layers) on a half-thickness
cohesive layer (C3D8 + UMAT, PROPS T0 = the full thickness, so the half layer reports
the full separation) whose lower face is held at u_z = 0. The mid-height nodes of the arm
end (x = 0) are pulled up by Delta / 2; Delta is the opening of the specimen. NLGEOM.

References (per unit width b, E' = E / (1 - nu^2), EI = E' b h^3 / 12):
  beam on an elastic foundation (Kanninen 1973; Hetenyi): the bonded arm rests on the
  layer, a Winkler foundation of modulus k = 2 Kn b (the half layer opens Delta / 2 for a
  separation Delta), lambda = (k / 4 EI)^(1/4):
      Delta / P = 2 / (3 EI) [(a + 1/lambda)^3 + 1 / (2 lambda^3)]
  LEFM with this compliance: G = P^2 / (2b) dC/da = P^2 (a + 1/lambda)^2 / (b EI) = GIC
  simple beam theory (rigid foundation, lambda -> inf): Delta / P = 2 a^3 / (3 EI)
  energy: a damaging layer unloads to the origin, so the energy dissipated at any point
  of the test is int P dDelta - P Delta / 2, to be compared with GIC b (crack advance)

Usage (from impact/):
    (cd ../umat && ./build_ccx_umat.sh --umat src/umat_cohesive.f)
    uv run dcb.py                    # mesh study (1, 0.5, 0.25 mm) and strength study (TN = 2, 5, 10 MPa)
    uv run dcb.py --report-only

The strength study keeps GIC and shrinks the cohesive (process) zone: the larger TN, the
closer the response to LEFM, which assumes a zone small against the crack length.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUN = HERE / "runs" / "dcb"
EXE = HERE.parent / "umat" / "bin" / "ccx_2.23_umat_cohesive"

E, NU = 70_000.0, 0.33
H, L, A0, B = 2.0, 100.0, 30.0, 1.0
NZ_ARM = 4
#        T0    KN     KS    TN   TS   GIC  GIIC  ETA    EIP   VISC
COH = [0.15, 200.0, 25.0, 2.0, 3.0, 0.3, 0.9, 2.284, 0.02, 0.0]
T0, KN, GIC = COH[0], COH[1], COH[5]
HALF_OPEN = 4.0               # Delta / 2 at the end of the test (mm)
EP = E / (1 - NU**2)
EI = EP * B * H**3 / 12
LAM = (2 * KN * B / (4 * EI)) ** 0.25
_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


# ----------------------------------------------------------------------------- references

def compliance(a: float, lam: float = LAM) -> float:
    """Delta / P of the specimen, beam on an elastic foundation."""
    return 2 / (3 * EI) * ((a + 1 / lam) ** 3 + 1 / (2 * lam**3))


def lefm_curve(a: np.ndarray, lam: float = LAM) -> tuple[np.ndarray, np.ndarray]:
    """(Delta, P) during crack growth: G = GIC at crack length a."""
    P = np.sqrt(GIC * B * EI) / (a + 1 / lam)
    return compliance_vec(a, lam) * P, P


def compliance_vec(a, lam):
    return 2 / (3 * EI) * ((a + 1 / lam) ** 3 + 1 / (2 * lam**3))


def simple_beam(a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    P = np.sqrt(GIC * B * EI) / a
    return 2 * a**3 / (3 * EI) * P, P


# ----------------------------------------------------------------------------- model

def mesh(dx: float) -> dict:
    xs = list(np.arange(0.0, A0, 1.0)) + list(np.arange(A0, L + 1e-9, dx))
    xs = sorted(set(round(x, 9) for x in xs + [L]))
    zl = [0.0, T0 / 2]                                            # half cohesive layer
    za = [T0 / 2 + H * k / NZ_ARM for k in range(NZ_ARM + 1)]     # arm
    ids, xyz = {}, {}

    def nid(i, k, j):                     # k: 0 = layer bottom, 1.. = arm levels
        key = (i, k, j)
        if key not in ids:
            ids[key] = len(ids) + 1
            z = zl[0] if k == 0 else za[k - 1]
            xyz[ids[key]] = (xs[i], B * j, z)
        return ids[key]

    hexa = lambda i, k: [nid(i, k, 0), nid(i + 1, k, 0), nid(i + 1, k, 1), nid(i, k, 1),
                         nid(i, k + 1, 0), nid(i + 1, k + 1, 0), nid(i + 1, k + 1, 1), nid(i, k + 1, 1)]
    i0 = xs.index(A0)
    coh = [hexa(i, 0) for i in range(i0, len(xs) - 1)]
    arm = [hexa(i, k) for k in range(1, NZ_ARM + 1) for i in range(len(xs) - 1)]
    return {"xs": xs, "xyz": xyz, "coh": coh, "arm": arm, "i0": i0,
            "bottom": [n for (i, k, j), n in ids.items() if k == 0],
            # the opening is applied at mid-height of the arm end, like a loading pin: prescribing
            # it on the whole end face stops the face from rotating freely (with NLGEOM its
            # projected height must shorten by h (1 - cos theta)) and stiffens the arm by 15%
            # at the largest opening here
            "end": [n for (i, k, j), n in ids.items() if i == 0 and k == 1 + NZ_ARM // 2],
            "fix_x": [ids[(len(xs) - 1, 0, 0)], ids[(len(xs) - 1, 0, 1)]],
            "coh_x": [0.5 * (xs[i] + xs[i + 1]) for i in range(i0, len(xs) - 1)]}


def _lines(ids, k=10):
    ids = list(ids)
    return "\n".join(", ".join(map(str, ids[i:i + k])) for i in range(0, len(ids), k))


def deck(m: dict, dt_max: float, print_every: int, tn: float = COH[3], visc: float = COH[9]) -> str:
    o = ["*HEADING\nDCB, mode I, cohesive-layer UMAT, half model", "*NODE, NSET=NALL"]
    o += [f"{n}, {x:.10g}, {y:.10g}, {z:.10g}" for n, (x, y, z) in sorted(m["xyz"].items())]
    o.append("*ELEMENT, TYPE=C3D8, ELSET=ECOH")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(m["coh"], 1)]
    o.append("*ELEMENT, TYPE=C3D8I, ELSET=EARM")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(m["arm"], len(m["coh"]) + 1)]
    for name, ids in (("NBOT", m["bottom"]), ("NEND", m["end"]), ("NFIX", m["fix_x"])):
        o += [f"*NSET, NSET={name}", _lines(sorted(ids))]
    o += ["*MATERIAL, NAME=ALU", "*ELASTIC", f"{E:g}, {NU:g}",
          "*MATERIAL, NAME=ABAQUSNL_COH", "*USER MATERIAL, CONSTANTS=10",
          ", ".join(f"{v:.10g}" for v in COH[:3] + [tn] + COH[4:8]),
          ", ".join(f"{v:.10g}" for v in [COH[8], visc]),
          "*DEPVAR", "4",
          "*SOLID SECTION, ELSET=EARM, MATERIAL=ALU",
          "*SOLID SECTION, ELSET=ECOH, MATERIAL=ABAQUSNL_COH",
          "*BOUNDARY", "NALL, 2, 2, 0.", "NBOT, 3, 3, 0.", "NFIX, 1, 1, 0.",
          "*STEP, NLGEOM, INC=100000", "*STATIC", f"{dt_max:g}, 1., 1e-8, {dt_max:g}",
          "*BOUNDARY", f"NEND, 3, 3, {HALF_OPEN:g}",
          "*NODE PRINT, NSET=NEND, TOTALS=ONLY", "RF",
          f"*EL PRINT, ELSET=ECOH, FREQUENCY={print_every}", "SDV",
          "*END STEP"]
    return "\n".join(o) + "\n"


def run_ccx(job: Path) -> None:
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    res = subprocess.run([str(EXE), "-i", job.stem], cwd=job.parent, capture_output=True, text=True, env=env)
    (job.parent / f"{job.stem}.ccx.log").write_text(res.stdout + res.stderr)
    if res.returncode != 0 or not job.with_suffix(".dat").exists():
        raise RuntimeError(f"ccx failed on {job.name}; see {job.stem}.ccx.log")


# ----------------------------------------------------------------------------- results

def force_history(job: Path) -> tuple[np.ndarray, np.ndarray]:
    """(Delta, P): opening of the specimen and the load per unit width."""
    dat = job.with_suffix(".dat").read_text()
    pat = (r"total force \(fx,fy,fz\) for set NEND and time\s+(" + _NUM + r")\s*\n\s*\n\s*" + _NUM
           + r"\s+" + _NUM + r"\s+(" + _NUM + ")")
    t, fz = zip(*[(float(a), float(b)) for a, b in re.findall(pat, dat)])
    return np.r_[0.0, 2 * HALF_OPEN * np.array(t)], np.r_[0.0, np.array(fz) / B]


def damage_profiles(job: Path, m: dict) -> list[tuple[float, np.ndarray]]:
    """(time, damage per cohesive element, mean of its integration points)."""
    dat = job.with_suffix(".dat").read_text()
    out = []
    for blk in re.split(r"\n\s*internal state variables", dat)[1:]:
        t = float(re.search(r"time\s+(" + _NUM + ")", blk).group(1))
        d = {}
        for line in blk.splitlines()[2:]:
            v = line.split()
            if len(v) < 6 or not v[0].isdigit():
                if d:
                    break
                continue
            d.setdefault(int(v[0]), []).append(float(v[2]))
        out.append((t, np.array([np.mean(d[e]) for e in range(1, len(m["coh"]) + 1)])))
    return out


def crack_tip(D: np.ndarray, m: dict) -> tuple[float, float]:
    """Crack length (end of the fully failed part) and start of the process zone."""
    x = np.array(m["coh_x"])
    failed = x[D >= 0.999]
    damaged = x[D > 0.0]
    a = max(A0, failed.max() + 0.5 * (x[1] - x[0])) if failed.size else A0
    return a, (damaged.max() if damaged.size else A0)


def summary(job: Path, m: dict) -> dict:
    delta, P = force_history(job)
    work = np.concatenate([[0.0], np.cumsum(0.5 * (P[1:] + P[:-1]) * np.diff(delta))])
    dissipated = work - 0.5 * P * delta
    prof = damage_profiles(job, m)
    t_end, D_end = prof[-1]
    a_end, pz_end = crack_tip(D_end, m)
    k = int(np.argmax(P))
    return {"delta": delta, "P": P, "dissipated": dissipated, "profiles": prof,
            "P_max": P[k], "delta_at_P_max": delta[k], "a_end": a_end, "process_zone_end": pz_end - a_end,
            "dissipated_end": dissipated[-1], "t_end": t_end}


# ----------------------------------------------------------------------------- driver

# (element size, TN, viscous regularization time as a fraction of the test): the strong,
# brittle TN = 10 MPa layer does not converge at initiation without a little viscosity
CASES = [(1.0, 2.0, 0.0), (0.5, 2.0, 0.0), (0.25, 2.0, 0.0), (0.25, 5.0, 0.0), (0.25, 10.0, 1e-4)]


def _done(job: Path, text: str) -> bool:
    sta = job.with_suffix(".sta")
    return (job.exists() and job.read_text() == text and sta.exists()
            and abs(float(sta.read_text().split()[-3]) - 1.0) < 1e-9)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dt", type=float, default=0.0025, help="maximum increment (fraction of the test)")
    ap.add_argument("--report-only", action="store_true")
    args = ap.parse_args()
    RUN.mkdir(parents=True, exist_ok=True)
    rows, res = [], {}
    a_lefm = np.linspace(A0, L - 5, 400)
    d_l, P_l = lefm_curve(a_lefm)
    for dx, tn, visc in CASES:
        m = mesh(dx)
        job = RUN / f"dcb_dx{dx:g}_tn{tn:g}.inp"
        # CalculiX applies one print frequency to every .dat request of a step, so the damage
        # is printed every increment too (thinning it would thin the force history)
        text = deck(m, args.dt, 1, tn, visc)
        if not args.report_only and not _done(job, text):
            job.write_text(text)
            run_ccx(job)
        s = summary(job, m)
        res[(dx, tn)] = (m, s)
        on_branch = s["delta"] > d_l[0]
        P_ref = np.interp(s["delta"][on_branch], d_l, P_l)
        late = s["delta"][on_branch] > 0.5 * s["delta"][-1]
        err = float(np.abs(s["P"][on_branch][late] / P_ref[late] - 1).max())
        g_a = s["dissipated_end"] / (GIC * B)
        rows.append({"dx_mm": dx, "TN_MPa": tn, "visc": visc, "nodes": len(m["xyz"]), "P_max_N_per_mm": s["P_max"],
                     "delta_at_P_max_mm": s["delta_at_P_max"], "crack_length_end_mm": s["a_end"],
                     "process_zone_mm": s["process_zone_end"], "dissipated_end_N": s["dissipated_end"],
                     "advance_from_energy_mm": g_a, "advance_from_damage_mm": s["a_end"] - A0,
                     "max_dev_from_lefm_second_half": err})
        print(f"dx {dx:g} mm, TN {tn:g} MPa, visc {visc:g}: {len(m['xyz'])} nodes  P_max {s['P_max']:.4f} N/mm at Delta "
              f"{s['delta_at_P_max']:.3f} mm  crack {A0:g} -> {s['a_end']:.2f} mm (process zone "
              f"{s['process_zone_end']:.1f} mm)  dissipated / (GIC b) = {g_a:.2f} mm  "
              f"|P / P_LEFM - 1| <= {err:.2%} (second half)", flush=True)
    a_pk = np.sqrt(GIC * B * EI)
    print(f"LEFM (beam on elastic foundation, 1/lambda = {1 / LAM:.2f} mm): P at a0 = {a_pk / (A0 + 1 / LAM):.4f} N/mm, "
          f"Delta = {compliance(A0) * a_pk / (A0 + 1 / LAM):.3f} mm; simple beam theory: {a_pk / A0:.4f} N/mm")
    with open(RUN / "results.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    plot(res)


def plot(res: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    dmax = 2 * HALF_OPEN
    a_r = np.linspace(A0, L - 5, 400)
    for a, study, title in ((ax[0, 0], "mesh", "Load against opening: element size (TN = 2 MPa)"),
                            (ax[0, 1], "strength", "Load against opening: strength TN (GIC = 0.3 N/mm)")):
        d_el = np.linspace(0, dmax, 50)
        a.plot(d_el, d_el / compliance(A0), ":", color="0.5", lw=1, label="elastic, a = a0 (foundation)")
        a.plot(*lefm_curve(a_r), color="0.6", lw=3, label="LEFM, beam on elastic foundation")
        a.plot(*simple_beam(a_r), "--", color="0.6", lw=1.2, label="LEFM, simple beam theory")
        sel = [(k, v) for k, v in res.items() if (k[1] == 2.0 if study == "mesh" else k[0] == 0.25)]
        for c, ((dx, tn), (m, s)) in enumerate(sel):
            lab = f"{dx:g} mm elements" if study == "mesh" else f"TN = {tn:g} MPa"
            a.plot(s["delta"], s["P"], "-", color=f"C{c}", lw=1.2, label=f"CalculiX + UMAT, {lab}")
        a.set_xlim(0, dmax)
        a.set_ylim(0, 5.0)
        a.set_xlabel("opening Delta (mm)")
        a.set_ylabel("load P per unit width (N/mm)")
        a.set_title(title, fontsize=9.5)
        a.legend(fontsize=7)
        a.grid(alpha=0.3)
    a = ax[1, 0]
    for c, ((dx, tn), (m, s)) in enumerate([(k, v) for k, v in res.items() if k[0] == 0.25]):
        a.plot(s["delta"], s["dissipated"] / (GIC * B), "-", color=f"C{c}", lw=1.2,
               label=f"energy, TN = {tn:g} MPa")
        tips = [(t * dmax, crack_tip(D, m)[0] - A0) for t, D in s["profiles"][::20]]
        a.plot(*zip(*tips), "o", color=f"C{c}", ms=3, label=f"fully failed length, TN = {tn:g} MPa")
    a.set_xlabel("opening Delta (mm)")
    a.set_ylabel("crack advance (mm)")
    a.set_title("Crack advance: energy (int P dDelta - P Delta / 2) / (GIC b) and damage", fontsize=9.5)
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    a = ax[1, 1]
    m, s = res[(0.25, 2.0)]
    for t, D in s["profiles"][40::50]:
        a.plot(m["coh_x"], D, lw=1, label=f"Delta = {t * dmax:.2f} mm")
    a.set_xlim(A0 - 2, L)
    a.set_xlabel("x along the bond (mm)")
    a.set_ylabel("damage D")
    a.set_title("Damage along the bond (TN = 2 MPa, 0.25 mm elements)", fontsize=9.5)
    a.legend(fontsize=7, ncol=2)
    a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN / "dcb.png", dpi=140)
    print(f"Plot: {RUN / 'dcb.png'}")


if __name__ == "__main__":
    main()
