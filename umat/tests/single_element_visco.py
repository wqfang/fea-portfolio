"""Single-element relaxation tests of the viscoelastic UMAT (src/umat_visco.f) in CalculiX.

One C3D8 unit cube, NLGEOM, fixed time increments (0.01 s while loading, 0.05 s in the
hold), Prony series (g, tau) = (0.3, 0.2 s), (0.2, 2 s) on Neo-Hookean C10 = 0.5 MPa,
D1 = 0.02 /MPa. Three cases:
  shear     simple shear ramped to gamma = 1 over 1 s, held to 40 s (every node prescribed)
  rotation  stretch 1.5 along x over 1 s, rotated 90 deg about z over the next 1 s
            while the material relaxes, held to 40 s (every node prescribed)
  uniaxial  stretch 1.5 along x over 1 s with the lateral faces free, held to 40 s:
            the lateral contraction keeps changing as the deviatoric stress relaxes

References, all independent of CalculiX:
  continuum   all-node cases: the hereditary integral by adaptive quadrature for the
              prescribed piecewise-linear F(t); uniaxial: the same model integrated
              with 0.001-0.005 s steps, lateral stretch from zero lateral stress
  algorithm   the UMAT's own update in NumPy at the same increments as CalculiX
              (isolates the solver from the time-discretization error)
  long term   Neo-Hookean closed form with C10 (1 - sum g) at the final F

Abaqus Learning Edition decks with the built-in *HYPERELASTIC, NEO HOOKE +
*VISCOELASTIC, TIME=PRONY are written to runs/visco/abaqus/ (C3D8H, *VISCO steps).

Usage (from umat/):
    ./build_ccx_umat.sh --umat src/umat_visco.f
    uv run tests/single_element_visco.py --ccx bin/ccx_2.23_umat_visco [--collect-abaqus]
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "ref"))
import visco as vr  # noqa: E402

RUN = ROOT / "runs" / "visco"
C10, D1 = 0.5, 0.02
PRONY = [(0.3, 0.2), (0.2, 2.0)]
NSTATV = 6 * (len(PRONY) + 1)
T_END = 40.0
DT_LOAD, DT_HOLD, FREQ = 0.01, 0.05, 5
XYZ = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float)
VOIGT_NAMES = ("11", "22", "33", "12", "13", "23")


def rot_z(deg: float) -> np.ndarray:
    t = np.radians(deg)
    return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])


U15 = np.diag([1.5, 1.0, 1.0])
# all-node cases: list of (duration, dt, F at the end of the step)
ALL_NODE = {
    "shear": [(1.0, DT_LOAD, np.array([[1, 1.0, 0], [0, 1, 0], [0, 0, 1]])),
              (T_END - 1.0, DT_HOLD, None)],
    "rotation": [(1.0, DT_LOAD, U15), (1.0, DT_LOAD, rot_z(90) @ U15),
                 (T_END - 2.0, DT_HOLD, None)],
}
UNIAXIAL_BC = ["1, 1, 3, 0.", "4, 1, 1, 0.", "5, 1, 1, 0.", "8, 1, 1, 0.",
               "2, 2, 3, 0.", "6, 2, 2, 0.", "3, 3, 3, 0.", "4, 3, 3, 0.",
               "2, 1, 1, 0.5", "3, 1, 1, 0.5", "6, 1, 1, 0.5", "7, 1, 1, 0.5"]
CASES = ["shear", "rotation", "uniaxial"]
# quantity reported per case, from a Voigt stress vector
HEADLINE = {"shear": ("s12", lambda v: v[3]),
            "rotation": ("s22-s11", lambda v: v[1] - v[0]),   # deviatoric: pressure does not relax
            "uniaxial": ("s11", lambda v: v[0])}


def dev_scale(vs) -> float:
    """Largest deviatoric stress component over a history (errors are relative to it)."""
    return max(np.abs(v - np.r_[np.full(3, v[:3].mean()), 0, 0, 0]).max() for v in vs)


def steps(case: str) -> list[tuple[float, float, list[str] | None]]:
    """(duration, dt, boundary lines or None for 'keep') per step."""
    if case == "uniaxial":
        return [(1.0, DT_LOAD, UNIAXIAL_BC), (T_END - 1.0, DT_HOLD, None)]
    out = []
    for dur, dt, F in ALL_NODE[case]:
        if F is None:
            out.append((dur, dt, None))
        else:
            u = XYZ @ (F - np.eye(3)).T
            out.append((dur, dt, [f"{n + 1}, {d + 1}, {d + 1}, {u[n, d]:.12g}"
                                  for n in range(8) for d in range(3)]))
    return out


def F_path(case: str):
    """Prescribed F(t) for the all-node cases (piecewise linear in time)."""
    knots_t, knots_F, t = [0.0], [np.eye(3)], 0.0
    for dur, _, F in ALL_NODE[case]:
        t += dur
        knots_t.append(t)
        knots_F.append(knots_F[-1] if F is None else F)

    def f(s: float) -> np.ndarray:
        k = min(np.searchsorted(knots_t, s, side="right") - 1, len(knots_t) - 2)
        a = (s - knots_t[k]) / (knots_t[k + 1] - knots_t[k])
        return (1 - a) * knots_F[k] + a * knots_F[k + 1]
    return f, knots_t[1:-1]


def deck(case: str, solver: str) -> str:
    if solver == "ccx":
        mat = ("*MATERIAL, NAME=ABAQUSNL_VISCO\n*USER MATERIAL, CONSTANTS="
               f"{2 + 2 * len(PRONY)}\n{C10}, {D1}, " + ", ".join(f"{g}, {t}" for g, t in PRONY)
               + f"\n*DEPVAR\n{NSTATV}")
        name, etype = "ABAQUSNL_VISCO", "C3D8"
    else:
        mat = ("*MATERIAL, NAME=VISCO\n*HYPERELASTIC, NEO HOOKE, MODULI=INSTANTANEOUS\n"
               f"{C10}, {D1}\n*VISCOELASTIC, TIME=PRONY\n"
               + "\n".join(f"{g}, 0., {t}" for g, t in PRONY))
        name, etype = "VISCO", "C3D8H"
    nodes = "\n".join(f"{i + 1}, {x:g}, {y:g}, {z:g}" for i, (x, y, z) in enumerate(XYZ))
    out = [f"*HEADING\nSingle element {case}, viscoelastic Neo-Hookean ({solver})",
           f"*NODE, NSET=NALL\n{nodes}", f"*ELEMENT, TYPE={etype}, ELSET=EALL\n1, 1, 2, 3, 4, 5, 6, 7, 8",
           mat, f"*SOLID SECTION, ELSET=EALL, MATERIAL={name}"]
    for dur, dt, bc in steps(case):
        if solver == "ccx":
            out += ["*STEP, NLGEOM, INC=5000", "*STATIC, DIRECT", f"{dt:g}, {dur:g}"]
        else:   # fixed increments: *VISCO without CETOL
            out += ["*STEP, NLGEOM=YES, INC=5000", "*VISCO", f"{dt:g}, {dur:g}, {dt:g}, {dt:g}"]
        if bc:
            out += ["*BOUNDARY"] + bc
        out += [f"*NODE PRINT, NSET=NALL, FREQUENCY={FREQ}", "U",
                f"*EL PRINT, ELSET=EALL, FREQUENCY={FREQ}", "S", "*END STEP"]
    return "\n".join(out) + "\n"


_NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"


def _rows(lines: list[str], n: int) -> list[list[float]]:
    out = []
    for line in lines:
        vals = re.findall(_NUM, line)
        if len(vals) == n and re.match(r"^\s*\d+\s", line):
            out.append([float(v.replace("D", "E")) for v in vals])
        elif out and line.strip():
            break
    return out


def read_ccx_dat(path: Path) -> list[tuple[float, dict, np.ndarray]]:
    """(time, nodal u, integration-point stresses) for every output in a ccx .dat file."""
    lines = path.read_text().splitlines()
    u_blocks, s_blocks = {}, {}
    for i, line in enumerate(lines):
        m = re.search(r"(displacements|stresses) .* and time\s+(" + _NUM + ")", line)
        if m:
            t = round(float(m.group(2)), 9)
            if m.group(1) == "displacements":
                u_blocks[t] = {int(r[0]): np.array(r[1:]) for r in _rows(lines[i + 1:], 4)}
            else:
                s_blocks[t] = np.array([r[2:] for r in _rows(lines[i + 1:], 8)])
    return [(t, u_blocks[t], s_blocks[t]) for t in sorted(s_blocks) if t in u_blocks]


def read_abaqus_dat(path: Path, case: str) -> list[tuple[float, dict, np.ndarray]]:
    """Same, from an Abaqus .dat file. Abaqus prints the total time to 3 significant
    figures only (39.75 s appears as 39.7), so the time is rebuilt from the increment
    number and the step definitions (fixed increments)."""
    text = path.read_text(errors="replace")
    starts, t = [], 0.0
    for dur, dt, _ in steps(case):
        starts.append((t, dt))
        t += dur
    pieces = re.split(r"INCREMENT\s+(\d+)\s+SUMMARY", text)
    out, step, prev = [], 0, 0
    for k_str, body in zip(pieces[1::2], pieces[2::2]):
        k = int(k_str)
        if k <= prev:
            step += 1
        prev = k
        if "E L E M E N T   O U T P U T" not in body:
            continue
        lines = body.splitlines()
        i_e = next(i for i, l in enumerate(lines) if "E L E M E N T   O U T P U T" in l)
        i_n = next(i for i, l in enumerate(lines) if "N O D E   O U T P U T" in l)
        s = np.array(_collect(lines[i_e:i_n], 8))
        u = {int(r[0]): np.array(r[1:]) for r in _collect(lines[i_n:], 4)}
        t0, dt = starts[step]
        out.append((round(t0 + k * dt, 9), u, s[:, 2:]))
    return out


def _collect(lines: list[str], n: int) -> list[list[float]]:
    return [[float(v.replace("D", "E")) for v in re.findall(_NUM, l)]
            for l in lines if re.match(r"^\s*\d+\s", l) and len(re.findall(_NUM, l)) == n]


def F_from_u(u: dict) -> np.ndarray:
    x = XYZ + np.array([u.get(n + 1, np.zeros(3)) for n in range(8)])
    A = np.hstack([XYZ, np.ones((8, 1))])
    coef, *_ = np.linalg.lstsq(A, x, rcond=None)
    return coef[:3].T


def voigt(T: np.ndarray) -> np.ndarray:
    return np.array([T[0, 0], T[1, 1], T[2, 2], T[0, 1], T[0, 2], T[1, 2]])


def increments(case: str) -> list[tuple[float, float]]:
    """(end time, dt) of every increment."""
    out, t = [], 0.0
    for dur, dt, _ in steps(case):
        n = round(dur / dt)
        out += [(round(t + (k + 1) * dt, 9), dt) for k in range(n)]
        t += dur
    return out


def uniaxial_march(incs: list[tuple[float, float]]) -> dict[float, tuple[np.ndarray, float]]:
    """The model under uniaxial stretch lam(t) with free lateral faces, lateral stretch
    from sigma_22 = 0 at every increment."""
    h, S0n, l2 = np.zeros((len(PRONY), 3, 3)), np.zeros((3, 3)), 1.0
    out = {}
    for t, dt in incs:
        lam = 1.0 + 0.5 * min(t, 1.0)
        f = lambda x: vr.step(np.diag([lam, x, x]), dt, h, S0n, C10, D1, PRONY)[0][1, 1]
        l2 = brentq(f, 0.5, 1.2, xtol=1e-15)
        F = np.diag([lam, l2, l2])
        tau, h, S0n, _, _ = vr.step(F, dt, h, S0n, C10, D1, PRONY)
        out[t] = (tau / np.linalg.det(F), l2)
    return out


def references(case: str, times: list[float]) -> dict:
    """Continuum and same-increment algorithm references at the output times."""
    incs = increments(case)
    if case == "uniaxial":
        fine = []
        for t0, t1, dt in ((0.0, 1.0, 0.001), (1.0, T_END, 0.005)):
            n = round((t1 - t0) / dt)
            fine += [(round(t0 + (k + 1) * dt, 9), dt) for k in range(n)]
        cont = uniaxial_march(fine)
        alg = uniaxial_march(incs)
        return {"continuum": {t: cont[t][0] for t in times}, "algorithm": {t: alg[t][0] for t in times},
                "lateral": {t: cont[t][1] for t in times}}
    f, breaks = F_path(case)
    Fs = [f(t) for t, _ in incs]
    alg = dict(zip([t for t, _ in incs], vr.march(Fs, [dt for _, dt in incs], C10, D1, PRONY)))
    cont = {t: vr.history_exact(f, t, C10, D1, PRONY, breaks=breaks) for t in times}
    return {"continuum": cont, "algorithm": {t: alg[t] for t in times}}


def run_ccx(exe: str, job: Path) -> None:
    env = {**os.environ, "OMP_NUM_THREADS": "1"}  # multithreaded ccx 2.23 gave silent wrong answers
    res = subprocess.run([exe, "-i", job.stem], cwd=job.parent, capture_output=True, text=True, env=env)
    (job.parent / f"{job.stem}.ccx.log").write_text(res.stdout + res.stderr)
    if res.returncode != 0 or "*ERROR" in res.stdout:
        raise RuntimeError(f"ccx failed on {job.name}; see {job.stem}.ccx.log")


def print_half_unit(v: np.ndarray) -> float:
    """Print resolution of a stress state: half a unit in the 4th significant figure of
    its largest component (Abaqus *EL PRINT). Components near zero are printed in
    E format but carry only solver noise at this level, so the largest component
    sets the resolution."""
    mag = np.floor(np.log10(max(np.abs(v).max(), 1e-12)))
    return 0.5 * 10.0 ** (mag - 3)


def compare(case: str, label: str, results, refs: dict) -> dict:
    times = [t for t, _, _ in results]
    sig = {t: s.mean(axis=0) for t, _, s in results}
    ref = {t: voigt(refs["continuum"][t]) for t in times}
    scale = dev_scale(ref.values())
    name, q = HEADLINE[case]
    t_peak = 2.0 if case == "rotation" else 1.0
    row = {"case": case, "solver": label, "outputs": len(times),
           "max_err_vs_continuum": max(np.abs(sig[t] - ref[t]).max() for t in times) / scale,
           "quantity": name,
           "s_end_of_load": q(sig[min(times, key=lambda t: abs(t - t_peak))]),
           "s_end_of_load_ref": q(ref[min(times, key=lambda t: abs(t - t_peak))]),
           "s_final": q(sig[times[-1]]), "s_final_ref": q(ref[times[-1]]),
           "s12_final": sig[times[-1]][3]}
    F_end = F_from_u(results[-1][1])
    row["s_long_term"] = q(voigt(vr.long_term_cauchy(F_end, C10, D1, PRONY)))
    if label == "abaqus_builtin":   # worst difference in units of Abaqus's own print rounding
        row["max_err_print_units"] = max(np.abs(sig[t] - ref[t]).max() / print_half_unit(sig[t])
                                         for t in times)
    if "algorithm" in refs and label == "ccx_umat":
        alg = {t: voigt(refs["algorithm"][t]) for t in times}
        row["max_err_vs_algorithm"] = max(np.abs(sig[t] - alg[t]).max() for t in times) / scale
    if case == "uniaxial":
        lat = {t: F_from_u(u)[1, 1] for t, u, _ in results}
        row["lateral_final"] = lat[times[-1]]
        row["lateral_final_ref"] = refs["lateral"][times[-1]]
        row["max_err_lateral"] = max(abs(lat[t] - refs["lateral"][t]) for t in times)
    return row


def plot(histories: dict, refs: dict, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    titles = {"shear": "Simple shear, gamma = 1: sigma_12",
              "rotation": "Stretch 1.5, rotated 90 deg: sigma_22 - sigma_11",
              "uniaxial": "Uniaxial stretch 1.5, lateral free: sigma_11"}
    for ax, case in zip(axes, CASES):
        _, q = HEADLINE[case]
        ts = sorted(refs[case]["continuum"])
        ax.plot(ts, [q(voigt(refs[case]["continuum"][t])) for t in ts], "-", color="0.3",
                lw=1.2, label="continuum reference")
        for label, mk, col in (("ccx_umat", "o", "C0"), ("abaqus_builtin", "x", "C3")):
            if (case, label) in histories:
                res = histories[(case, label)]
                ax.plot([t for t, _, _ in res], [q(s.mean(axis=0)) for _, _, s in res], mk,
                        ms=3.5, mfc="none", color=col,
                        label="CalculiX + UMAT" if label == "ccx_umat" else "Abaqus built-in")
        F_end = F_from_u(histories[(case, "ccx_umat")][-1][1])
        ax.axhline(q(voigt(vr.long_term_cauchy(F_end, C10, D1, PRONY))), ls=":", color="0.5",
                   lw=1, label="long-term closed form")
        ax.set_xscale("symlog", linthresh=1.0)
        ax.set_xlim(0, T_END)
        ax.set_xlabel("time (s)")
        ax.set_ylabel("Cauchy stress (MPa)")
        ax.set_title(titles[case], fontsize=10)
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ccx", default="bin/ccx_2.23_umat_visco", help="CalculiX built with umat_visco.f")
    ap.add_argument("--collect-abaqus", action="store_true",
                    help="also compare Abaqus results in runs/visco/abaqus/*.dat")
    args = ap.parse_args()
    exe = str(Path(shutil.which(args.ccx) or args.ccx).resolve())
    (RUN / "abaqus").mkdir(parents=True, exist_ok=True)

    rows, histories, refs = [], {}, {}
    for case in CASES:
        job = RUN / f"{case}_umat.inp"
        job.write_text(deck(case, "ccx"))
        (RUN / "abaqus" / f"{case}_builtin.inp").write_text(deck(case, "abaqus"))
        run_ccx(exe, job)
        res = read_ccx_dat(job.with_suffix(".dat"))
        histories[(case, "ccx_umat")] = res
        refs[case] = references(case, [t for t, _, _ in res])
        rows.append(compare(case, "ccx_umat", res, refs[case]))
        if args.collect_abaqus:
            dat = RUN / "abaqus" / f"{case}_builtin.dat"
            if dat.exists():
                ares = read_abaqus_dat(dat, case)
                missing = [t for t, _, _ in ares if t not in refs[case]["continuum"]]
                if missing:   # Abaqus output times not in the ccx set: add references
                    extra = references(case, missing)
                    for key in extra:
                        refs[case][key].update(extra[key])
                histories[(case, "abaqus_builtin")] = ares
                rows.append(compare(case, "abaqus_builtin", ares, refs[case]))
            else:
                print(f"(no Abaqus result for {case})")

    for r in rows:
        extra = (f"  vs algorithm {r['max_err_vs_algorithm']:.1e}" if "max_err_vs_algorithm" in r else
                 f"  ({r['max_err_print_units']:.2f} x print rounding)")
        lat = (f"  lateral {r['lateral_final']:.6f} (ref {r['lateral_final_ref']:.6f})"
               if "lateral_final" in r else "")
        print(f"{r['case']:9s} {r['solver']:15s} {r['outputs']:3d} outputs  max err vs continuum "
              f"{r['max_err_vs_continuum']:.1e}{extra}  {r['quantity']}: load {r['s_end_of_load']:.5f} "
              f"(ref {r['s_end_of_load_ref']:.5f})  t=40 {r['s_final']:.5f} (ref {r['s_final_ref']:.5f}, "
              f"long-term {r['s_long_term']:.5f}){lat}")

    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(RUN / "results.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    plot(histories, refs, RUN / "relaxation.png")
    bat = ["@echo off"] + [f"call abaqus job={c}_builtin interactive" for c in CASES]
    (RUN / "abaqus" / "run_all.bat").write_text("\r\n".join(bat) + "\r\n")
    print(f"\nResults: {RUN / 'results.csv'}\nPlot: {RUN / 'relaxation.png'}\n"
          f"Abaqus decks (built-in model): {RUN / 'abaqus'}")


if __name__ == "__main__":
    main()
