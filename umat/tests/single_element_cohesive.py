"""Single-element tests of the cohesive-layer UMAT (src/umat_cohesive.f) in CalculiX, with
Abaqus decks of the built-in cohesive element for comparison.

One layer of unit area and thickness T0 = 0.15 mm: the bottom face fixed, every node of the
top face prescribed, so the separation is uniform and known. Three histories:
  mode_I    normal opening to half the final separation, back to zero, then to 1.2 x it
  mode_II   shear to half the final separation, back to zero, then 1.2 x it the other way
  mixed     proportional opening (normal : shear = 1 : 1) to beyond full separation
CalculiX runs a C3D8 element with the UMAT (material ABAQUSNL_COH); Abaqus runs a COH3D8
element with *ELASTIC, TYPE=TRACTION, *DAMAGE INITIATION, CRITERION=QUADS and *DAMAGE
EVOLUTION, TYPE=ENERGY, MIXED MODE BEHAVIOR=BK, the same constants (decks in
runs/cohesive/abaqus/). Both are compared with ref/cohesive.py along the same path.

Usage (from umat/):
    ./build_ccx_umat.sh --umat src/umat_cohesive.f
    uv run tests/single_element_cohesive.py [--collect-abaqus]
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "ref"))
import cohesive as cr  # noqa: E402

#        T0    KN     KS    TN   TS   GIC  GIIC  ETA    EIP   VISC
PROPS = [0.15, 200.0, 25.0, 2.0, 3.0, 0.3, 0.9, 2.284, 0.02, 0.0]
T0 = PROPS[0]
RUN = ROOT / "runs" / "cohesive"
EXE = ROOT / "bin" / "ccx_2.23_umat_cohesive"
N_INC = 40                    # increments per load segment
DF1, DF2 = 2 * PROPS[5] / PROPS[3], 2 * PROPS[6] / PROPS[4]   # final separations, pure modes
CASES = {   # top-face displacement (u1, u3) at the end of each step
    "mode_I": [(0.0, 0.5 * DF1), (0.0, 0.0), (0.0, 1.2 * DF1)],
    "mode_II": [(0.5 * DF2, 0.0), (0.0, 0.0), (-1.2 * DF2, 0.0)],
    "mixed": [(0.35, 0.35)],
}
NODES = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, T0), (1, 0, T0), (1, 1, T0), (0, 1, T0)]
_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


def deck(case: str, solver: str) -> str:
    o = [f"*HEADING\ncohesive layer, single element, {case}, {solver}", "*NODE, NSET=NALL"]
    o += [f"{k}, {x:g}, {y:g}, {z:.6g}" for k, (x, y, z) in enumerate(NODES, 1)]
    o += ["*NSET, NSET=NBOT\n1, 2, 3, 4", "*NSET, NSET=NTOP\n5, 6, 7, 8"]
    if solver == "ccx":
        p = PROPS
        o += ["*ELEMENT, TYPE=C3D8, ELSET=ECOH", "1, 1, 2, 3, 4, 5, 6, 7, 8",
              "*MATERIAL, NAME=ABAQUSNL_COH", "*USER MATERIAL, CONSTANTS=10",
              ", ".join(f"{v:.10g}" for v in p[:8]), ", ".join(f"{v:.10g}" for v in p[8:]),
              "*DEPVAR", "4", "*SOLID SECTION, ELSET=ECOH, MATERIAL=ABAQUSNL_COH"]
    else:
        T0_, KN, KS, TN, TS, GIC, GIIC, ETA = PROPS[:8]
        o += ["*ELEMENT, TYPE=COH3D8, ELSET=ECOH", "1, 1, 2, 3, 4, 5, 6, 7, 8",
              "*MATERIAL, NAME=COH", "*ELASTIC, TYPE=TRACTION", f"{KN:g}, {KS:g}, {KS:g}",
              "*DAMAGE INITIATION, CRITERION=QUADS", f"{TN:g}, {TS:g}, {TS:g}",
              f"*DAMAGE EVOLUTION, TYPE=ENERGY, SOFTENING=LINEAR, MIXED MODE BEHAVIOR=BK, POWER={ETA:g}",
              f"{GIC:g}, {GIIC:g}, {GIIC:g}",
              # constitutive thickness 1: the stiffnesses are per unit separation (N/mm^3)
              "*COHESIVE SECTION, ELSET=ECOH, MATERIAL=COH, RESPONSE=TRACTION SEPARATION, THICKNESS=SPECIFIED",
              "1."]
    o += ["*BOUNDARY", "NBOT, 1, 3, 0."]
    for u1, u3 in CASES[case]:
        if solver == "ccx":
            o += ["*STEP, NLGEOM, INC=1000", "*STATIC, DIRECT", f"{1 / N_INC:g}, 1."]
        else:
            o += ["*STEP, NLGEOM=YES, INC=1000", "*STATIC, DIRECT", f"{1 / N_INC:g}, 1."]
        o += ["*BOUNDARY", f"NTOP, 1, 1, {u1:.10g}", "NTOP, 2, 2, 0.", f"NTOP, 3, 3, {u3:.10g}"]
        if solver == "ccx":
            o += ["*NODE PRINT, NSET=NTOP, TOTALS=ONLY", "RF", "*EL PRINT, ELSET=ECOH", "SDV"]
        else:
            o += ["*NODE PRINT, NSET=NTOP, TOTALS=YES, SUMMARY=NO", "RF", "*EL PRINT, ELSET=ECOH", "SDEG"]
        o.append("*END STEP")
    return "\n".join(o) + "\n"


def path(case: str) -> list[tuple[float, float]]:
    """(u1, u3) of the top face at every increment."""
    pts, prev = [], (0.0, 0.0)
    for end in CASES[case]:
        for k in range(1, N_INC + 1):
            pts.append(tuple(prev[i] + (end[i] - prev[i]) * k / N_INC for i in range(2)))
        prev = end
    return pts


def reference(case: str) -> np.ndarray:
    """Tractions (t_s1, t_n) along the path from ref/cohesive.py."""
    st, out = np.zeros(cr.NSTATV), []
    for u1, u3 in path(case):
        F = np.eye(3)
        F[0, 2], F[2, 2] = u1 / T0, 1.0 + u3 / T0
        s, st = cr.update(F, st, PROPS, 1.0 / N_INC)
        out.append((s[4], s[2]))
    return np.array(out)


def ccx_tractions(job: Path) -> np.ndarray:
    """(t_s1, t_n) per increment: total reaction on the top face of unit area."""
    dat = job.with_suffix(".dat").read_text()
    pat = (r"total force \(fx,fy,fz\) for set NTOP and time\s+" + _NUM + r"\s*\n\s*\n\s*(" + _NUM + r")\s+("
           + _NUM + r")\s+(" + _NUM + ")")
    return np.array([(float(a), float(c)) for a, b, c in re.findall(pat, dat)])


def abaqus_tractions(dat: Path) -> np.ndarray:
    text = dat.read_text(errors="replace")
    out = []
    for body in re.split(r"INCREMENT\s+\d+\s+SUMMARY", text)[1:]:
        m = re.search(r"^\s*TOTAL\s+(" + _NUM + r")\s+(" + _NUM + r")\s+(" + _NUM + ")", body, re.M)
        if m:
            out.append((float(m.group(1).replace("D", "E")), float(m.group(3).replace("D", "E"))))
    return np.array(out)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--collect-abaqus", action="store_true")
    args = ap.parse_args()
    (RUN / "abaqus").mkdir(parents=True, exist_ok=True)
    bat = ["@echo off"]
    results = {}
    for case in CASES:
        (RUN / "abaqus" / f"{case}_builtin.inp").write_text(deck(case, "abaqus"))
        bat.append(f"call abaqus job={case}_builtin interactive")
        job = RUN / f"{case}_umat.inp"
        job.write_text(deck(case, "ccx"))
        env = {**os.environ, "OMP_NUM_THREADS": "1"}
        res = subprocess.run([str(EXE), "-i", job.stem], cwd=RUN, capture_output=True, text=True, env=env)
        (RUN / f"{case}_umat.ccx.log").write_text(res.stdout + res.stderr)
        t_ccx = ccx_tractions(job)
        t_ref = reference(case)
        scale = np.abs(t_ref).max()
        n = min(len(t_ccx), len(t_ref))
        err = np.abs(t_ccx[:n] - t_ref[:n]).max() / scale
        line = f"{case:8s} CalculiX + UMAT: {n}/{len(t_ref)} increments, max |t - ref| / max |t| = {err:.1e}"
        dat = RUN / "abaqus" / f"{case}_builtin.dat"
        t_abq = None
        if args.collect_abaqus and dat.exists():
            t_abq = abaqus_tractions(dat)
            m = min(len(t_abq), len(t_ref))
            line += f";  Abaqus COH3D8: {m} increments, {np.abs(t_abq[:m] - t_ref[:m]).max() / scale:.1e}"
        print(line)
        results[case] = (t_ref, t_ccx, t_abq)
    (RUN / "abaqus" / "run_all.bat").write_text("\r\n".join(bat) + "\r\n")
    plot(results)


def plot(results) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for a, (case, (t_ref, t_ccx, t_abq)) in zip(ax, results.items()):
        u = np.array(path(case))
        x = u[:, 1] if case == "mode_I" else (u[:, 0] if case == "mode_II" else np.hypot(u[:, 0], u[:, 1]))
        col = 1 if case != "mode_II" else 0
        a.plot(np.r_[0, x], np.r_[0, t_ref[:, col]], color="0.6", lw=3, label="ref/cohesive.py")
        a.plot(np.r_[0, x[:len(t_ccx)]], np.r_[0, t_ccx[:, col]], "k-", lw=1.2, label="CalculiX + UMAT (C3D8)")
        if t_abq is not None and len(t_abq):
            a.plot(x[:len(t_abq)], t_abq[:, col], "o", color="C3", ms=3, label="Abaqus COH3D8, built-in")
        if case == "mixed":
            a.plot(np.r_[0, x[:len(t_ccx)]], np.r_[0, t_ccx[:, 0]], "k--", lw=1.0, label="shear, CalculiX")
        a.set_title(case.replace("_", " "), fontsize=10)
        a.set_xlabel("separation (mm)" if case != "mixed" else "effective separation (mm)")
        a.set_ylabel("traction (MPa)")
        a.grid(alpha=0.3)
        a.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(RUN / "single_element.png", dpi=140)
    print(f"Plot: {RUN / 'single_element.png'}")


if __name__ == "__main__":
    main()
