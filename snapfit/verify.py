"""Step 4.1: verification of the snap-fit model against beam theory and the design-guide formulas.

A. Bending without contact: the hook (no pin) loaded by a vertical force P on the section at
   x = L, against Euler-Bernoulli bending of the (tapered) cantilever plus Timoshenko shear:
       v(L) = P int_0^L (L - x)^2 / (E I(x)) dx + P int_0^L dx / (k G A(x)),  k = 5/6
       eps(x) = 6 P (L - x) / (E b h(x)^2)                 (outer fibre)
   linear and NLGEOM, three beams: the baseline, a taper of 0.6, a short beam (L = 8).
B. Contact mechanics along the stroke: on a flat face the force on the pin obeys the wedge
   relation  resistance / normal-to-motion force = tan(phi + atan mu), phi the slope the pin
   climbs (negative: descends). The face slopes come from the FE head rotation theta:
   ramp alpha + theta, crest theta, retention face alpha_r - theta. Frictionless and mu = 0.3.
C. Peak forces and root strain: the textbook design-guide estimates (Bayer, the plastics
   suppliers' snap-fit guides)
       P = 3 E I Y / l^3,  eps = 1.5 h Y / l^2,  W = P (mu + tan a) / (1 - mu tan a)
   with l to the corner the pin passes, Y the undercut, a the face angle; then the same
   relations with the FE kinematics at the peak (deflection, rotation) and the beam theory of
   part A with the head rigid; then the FE.

Usage (from snapfit/):
    uv run verify.py              # runs ~10 min (the two contact runs in parallel)
    uv run verify.py --read-only  # re-read the runs
"""
from __future__ import annotations

import argparse
import json
import math
import re
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

import snapfit as sf

OUT = sf.RUN / "verify"
BEND = {"L15": sf.Design(), "L15_taper0p6": sf.Design(taper=0.6), "L8": sf.Design(L=8.0)}
CONTACT = {"mu0": sf.Design(mu=0.0), "mu0p3": sf.Design()}


# ----------------------------------------------------------------------------- A. bending

def beam_theory(d: sf.Design, P: float, l: float | None = None, n: int = 4001):
    """Deflection at x = l of the cantilever loaded by P at l (l >= L: the head rigid beyond L);
    returns (v_bending, v_shear)."""
    l = d.L if l is None else l
    x = np.linspace(0.0, d.L, n)
    h = d.h0 + (d.h1 - d.h0) * x / d.L
    E, G = d.E, d.E / (2 * (1 + d.nu))
    vb = P * np.trapezoid((l - x) ** 2 / (E * d.b * h**3 / 12), x)
    vs = P * np.trapezoid(1.0 / (5 / 6 * G * d.b * h), x)
    return vb, vs


def bend_deck(d: sf.Design, m: dict, P: float, nlgeom: bool) -> tuple[str, list[int]]:
    nh = m["n_hook"]
    sec = sorted(n for n, (x, y, z) in m["xyz"].items()
                 if n <= nh and abs(x - d.L) < 1e-9 and y <= d.h1 + 1e-9)
    o = ["*HEADING\nsnap-fit hook, bending check", "*NODE"]
    o += [f"{n}, {x:.10g}, {y:.10g}, {z:.10g}" for n, (x, y, z) in sorted(m["xyz"].items()) if n <= nh]
    o.append("*ELEMENT, TYPE=C3D8I, ELSET=EBEAM")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(m["beam"], 1)]
    o.append("*ELEMENT, TYPE=C3D8, ELSET=EHEAD")
    o += [", ".join(map(str, [k, *c])) for k, c in enumerate(m["head"], len(m["beam"]) + 1)]
    o += ["*ELSET, ELSET=EHOOK", "EBEAM, EHEAD", "*ELSET, ELSET=EROOT", sf._lines(m["root"]),
          "*NSET, NSET=NCLAMP", sf._lines(m["clamp"]), "*NSET, NSET=NSEC", sf._lines(sec),
          "*MATERIAL, NAME=PC", "*ELASTIC", f"{d.E:g}, {d.nu:g}",
          "*SOLID SECTION, ELSET=EHOOK, MATERIAL=PC",
          "*BOUNDARY", "NCLAMP, 1, 3, 0.",
          "*STEP" + (", NLGEOM" if nlgeom else ""), "*STATIC", "0.1, 1." if nlgeom else "",
          "*CLOAD"]
    o = [q for q in o if q != ""]
    o += [f"{n}, 2, {-P / len(sec):.10g}" for n in sec]      # downwards, as the pin pushes
    o += ["*NODE PRINT, NSET=NSEC", "U", "*EL PRINT, ELSET=EROOT", "E", "*EL PRINT, ELSET=EROOT", "S",
          "*END STEP"]
    return "\n".join(o) + "\n", sec


def _last_block(dat: str, title: str) -> list[list[float]]:
    body = re.split(r"\n " + re.escape(title), dat)[-1]
    rows = []
    for ln in body.splitlines()[2:]:
        v = ln.split()
        if len(v) < 4 or not v[0].isdigit():
            break
        rows.append([sf._f(q) for q in v])
    return rows


def bending(read_only: bool) -> list[dict]:
    ms = sf.Mesh()
    out = []
    for name, d in BEND.items():
        m = sf.build(d, ms)
        I0 = d.b * d.h0**3 / 12
        P = 3 * d.E * I0 * 1.0 / d.L**3                # ~1 mm tip deflection
        vb, vs = beam_theory(d, P)
        dx = d.L / max(4, math.ceil(d.L / ms.dx))
        xi = 0.5 * dx * (1 + np.array([-1, 1]) / math.sqrt(3))   # the two integration-point columns
        hx = d.h0 + (d.h1 - d.h0) * xi / d.L
        eps_th = float(np.mean(6 * P * (d.L - xi) / (d.E * d.b * hx**2)))
        row = {"case": name, "P": P, "v_beam": vb + vs, "v_shear_share": vs / (vb + vs), "eps_beam": eps_th}
        for nl in (False, True):
            job = OUT / f"bend_{name}{'_nlgeom' if nl else ''}.inp"
            text, sec = bend_deck(d, m, P, nl)
            key = "nl" if nl else "lin"
            if not read_only:
                job.write_text(text)
                try:
                    sf.run_ccx(job, vtu=False)
                except RuntimeError:         # NLGEOM, short beam: the point loads crush the head
                    if not nl:
                        raise
                    job.with_suffix(".dat").write_text("")
            dat = job.with_suffix(".dat").read_text()
            if not dat:
                row[f"v_{key}"], row[f"eps_{key}"] = float("nan"), float("nan")
                continue
            v = -np.mean([r[2] for r in _last_block(dat, "displacements (vx,vy,vz)")])
            bot, top = sf.root_strain(_last_block(dat, "stresses (elem, integ.pnt."), d.h0, ms.ny)
            eb, et = sf.root_strain(_last_block(dat, "strains (elem, integ.pnt."), d.h0, ms.ny)
            row[f"eps_raw_{key}"] = float(max(abs(eb), abs(et)))
            bot, top = bot / d.E, top / d.E
            row[f"v_{key}"], row[f"eps_{key}"] = float(v), float(max(abs(top), abs(bot)))
        out.append(row)
    return out


# ----------------------------------------------------------------------------- B, C. contact

def contact_runs(read_only: bool) -> dict:
    def one(item):
        name, d = item
        return name, sf.solve(d, name=name, folder=OUT, read_only=read_only)
    with ThreadPoolExecutor(len(CONTACT)) as ex:
        return dict(ex.map(one, CONTACT.items()))


def phases(d: sf.Design, res: dict) -> dict:
    """Per increment: which face the pin is on, the slope it climbs (phi) and the FE ratio of
    the force against the motion to the normal-to-motion force."""
    h, m = res["history"], res["mesh"]
    (xl, _), (xr, _) = (m["xyz"][n][:2] for n in m["crest"])
    xc = m["xp0"] + h["u"]                                    # pin centre
    th = h["theta"]
    a, ar = math.radians(d.alpha), math.radians(d.alpha_r)
    ins = h["step"] == 1
    # the deformed crest corner x (fillet midpoints): undeformed + displacement is not printed for
    # x, so use the rotation about the root: x moves by ~ -v sin(theta), negligible (< 0.02 mm)
    face = np.full(len(xc), "", dtype=object)
    phi = np.full(len(xc), np.nan)
    gap = 0.05
    on_ramp = xc - d.r * np.sin(a + th) > xr + gap
    on_crest = (xc > xl + gap) & (xc < xr - gap)
    on_ret = xc + d.r * np.sin(ar - th) < xl - gap
    face[on_ramp], face[on_crest], face[on_ret] = "ramp", "crest", "retention"
    s = np.where(ins, 1.0, -1.0)            # insertion: the pin moves to -x, climbing the ramp
    phi[on_ramp] = (s * (a + th))[on_ramp]
    phi[on_crest] = (s * th)[on_crest]
    phi[on_ret] = (-s * (ar - th))[on_ret]
    # contact force on the pin = -RF; against the motion: +x on insertion, -x on retraction
    fx, fy = -h["Fx"], -h["Fy"]
    ratio = np.where(ins, fx, -fx) / fy
    loaded = np.abs(fy) > 0.05
    return {"face": face, "phi": phi, "ratio": ratio, "loaded": loaded, "xc": xc}


def wedge(phi, mu):
    return np.tan(phi + math.atan(mu))


def peaks(d: sf.Design, res: dict) -> dict:
    """Textbook design-guide estimates, the same with the FE kinematics, and the FE."""
    h, m = res["history"], res["mesh"]
    (xl, _), (xr, _) = (m["xyz"][n][:2] for n in m["crest"])
    a, ar = math.radians(d.alpha), math.radians(d.alpha_r)
    EI = d.E * d.b * d.h0**3 / 12
    # textbook: corners without fillets, the full undercut, the nominal angles
    l_ins = d.L + d.c - d.Y / math.tan(a)
    l_ret = d.L + d.Y / math.tan(ar)
    l_mid = d.L + d.Y / math.tan(ar) + 0.5 * d.f
    P_ins, P_ret = 3 * EI * d.Y / l_ins**3, 3 * EI * d.Y / l_ret**3
    guide = {"F_insert": P_ins * wedge(a, d.mu), "F_retain": P_ret * wedge(ar, d.mu),
             "eps_root": 1.5 * d.h0 * d.Y / l_mid**2, "P_insert": P_ins, "P_retain": P_ret}
    # FE peaks
    ins, ret = h["step"] == 1, h["step"] == 2
    k_ins = np.flatnonzero(ins)[np.argmin(h["Fx"][ins])]
    k_ret = np.flatnonzero(ret)[np.argmax(h["Fx"][ret])]
    e = np.maximum(h["e_max"], -h["e_min"])
    k_eps = int(np.argmax(e))
    fe = {"F_insert": -h["Fx"][k_ins], "F_retain": h["Fx"][k_ret], "eps_root": e[k_eps],
          "P_insert": -h["Fy"][k_ins], "P_retain": -h["Fy"][k_ret]}

    # with the FE kinematics: the deflection of the corner at the peak, the beam of part A with
    # the head rigid, the face angle corrected by the head rotation
    def kin(k, v, l, ang):
        vb, vs = beam_theory(d, 1.0, l)
        P = abs(v) / (vb + vs)
        return P, P * wedge(ang, d.mu)
    P_i, W_i = kin(k_ins, h["v_ramp"][k_ins], xr, a + h["theta"][k_ins])
    P_r, W_r = kin(k_ret, h["v_ret"][k_ret], xl, ar - h["theta"][k_ret])
    # root strain from the FE forces at that increment: moment of both force components
    # about the root's mid-plane, contact taken at the crest
    fx, fy = -h["Fx"][k_eps], -h["Fy"][k_eps]
    xc = m["xp0"] + h["u"][k_eps]
    M = abs(fy) * xc + abs(fx) * (d.h1 + d.Y - 0.5 * d.h0)
    kinem = {"F_insert": W_i, "F_retain": W_r, "eps_root": 6 * M / (d.E * d.b * d.h0**2),
             "P_insert": P_i, "P_retain": P_r,
             "theta_insert_deg": math.degrees(h["theta"][k_ins]),
             "theta_retain_deg": math.degrees(h["theta"][k_ret]),
             "v_insert": float(h["v_ramp"][k_ins]), "v_retain": float(h["v_ret"][k_ret])}
    return {"guide": guide, "kinematics": kinem, "fe": fe}


# ----------------------------------------------------------------------------- report

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--read-only", action="store_true")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    bend = bending(args.read_only)
    print("A. bending, force P on the section at x = L")
    print(f"{'case':14s} {'P (N)':>7s} {'v beam':>8s} {'v FE':>8s} {'err':>6s} {'v NLGEOM':>9s}"
          f" {'eps beam %':>10s} {'eps FE %':>9s} {'err':>6s} {'raw strain':>10s}  shear share")
    for r in bend:
        print(f"{r['case']:14s} {r['P']:7.3f} {r['v_beam']:8.4f} {r['v_lin']:8.4f} "
              f"{100 * (r['v_lin'] / r['v_beam'] - 1):+5.1f}% {r['v_nl']:9.4f} {100 * r['eps_beam']:10.4f} "
              f"{100 * r['eps_lin']:9.4f} {100 * (r['eps_lin'] / r['eps_beam'] - 1):+5.1f}% "
              f"{100 * (r['eps_raw_lin'] / r['eps_beam'] - 1):+9.1f}%  {100 * r['v_shear_share']:.1f}%")

    runs = contact_runs(args.read_only)
    report = {"bending": bend, "contact": {}}
    print("\nB. wedge relation on the flat faces, |FE / formula - 1| (median, 90th percentile)")
    ph_all = {}
    for name, res in runs.items():
        d = CONTACT[name]
        ph = phases(d, res)
        ph_all[name] = ph
        rows = {}
        for face in ("ramp", "crest", "retention"):
            for st, lab in ((1, "in"), (2, "out")):
                k = (ph["face"] == face) & ph["loaded"] & (res["history"]["step"] == st)
                if k.sum() < 3:
                    continue
                pred = wedge(ph["phi"][k], d.mu)
                fe = ph["ratio"][k]
                err = np.abs(fe - pred)                  # absolute: on the crest pred ~ mu
                rows[f"{face} {lab}"] = {"n": int(k.sum()), "median_abs": float(np.median(err)),
                                         "p90_abs": float(np.percentile(err, 90)),
                                         "pred_median": float(np.median(pred)),
                                         "fe_median": float(np.median(fe))}
        print(f"  {name}:")
        for key, r in rows.items():
            print(f"    {key:14s} n={r['n']:3d}  formula {r['pred_median']:+.3f}  FE {r['fe_median']:+.3f}"
                  f"  |diff| median {r['median_abs']:.3f}  p90 {r['p90_abs']:.3f}")
        pk = peaks(d, res)
        report["contact"][name] = {"wedge": rows, "peaks": pk, "summary": res["summary"]}

    print("\nC. peaks: design guide / with FE kinematics / FE")
    for name, rep in report["contact"].items():
        g, k, f = rep["peaks"]["guide"], rep["peaks"]["kinematics"], rep["peaks"]["fe"]
        print(f"  {name}:")
        for q, unit, sc in (("P_insert", "N", 1), ("F_insert", "N", 1), ("P_retain", "N", 1),
                            ("F_retain", "N", 1), ("eps_root", "%", 100)):
            print(f"    {q:9s} {sc * g[q]:7.3f} {sc * k[q]:7.3f} {sc * f[q]:7.3f} {unit}"
                  f"   FE / guide {f[q] / g[q]:.2f}, FE / kinematics {f[q] / k[q]:.2f}")
        print(f"    head rotation at the peaks: insert {k['theta_insert_deg']:.1f} deg, "
              f"retain {k['theta_retain_deg']:.1f} deg; corner deflection {k['v_insert']:.3f} / {k['v_retain']:.3f} mm")
    (OUT / "verify.json").write_text(json.dumps(report, indent=1, default=float))
    plot(runs, ph_all, report)


def plot(runs: dict, ph_all: dict, report: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    for name, res in runs.items():
        d, ph, h, m = CONTACT[name], ph_all[name], res["history"], res["mesh"]
        trav = -h["u"]
        for st, ls, lab in ((1, "-", "insertion"), (2, "--", "retraction")):
            k = h["step"] == st
            ax[0].plot(trav[k], -h["Fx"][k], ls, color="C0" if name == "mu0" else "C3", lw=1.2,
                       label=f"FE, mu = {d.mu:g}, {lab}")
            kk = k & ph["loaded"] & (ph["face"] != "")
            if name == "mu0p3":
                ax[1].plot(trav[kk], ph["ratio"][kk], ".", ms=3, color="C3" if st == 1 else "C1",
                           label=f"FE, {lab}")
                order = np.argsort(trav[kk])
                for face in ("ramp", "crest", "retention"):
                    f = kk & (ph["face"] == face)
                    o = np.argsort(trav[f])
                    ax[1].plot(trav[f][o], wedge(ph["phi"][f], d.mu)[o], "k-", lw=0.8)
        g = report["contact"][name]["peaks"]["guide"]
        col = "C0" if name == "mu0" else "C3"
        ax[0].axhline(g["F_insert"], color=col, ls=":", lw=0.8)
        ax[0].axhline(-g["F_retain"], color=col, ls=":", lw=0.8)
    ax[1].plot([], [], "k-", lw=0.8, label="wedge relation, FE head rotation")
    ax[0].set_xlabel("pin travel (mm)")
    ax[0].set_ylabel("force against the pin, -F_x (N)")
    ax[0].set_title("force; dotted: design-guide peaks", fontsize=10)
    ax[1].set_xlabel("pin travel (mm)")
    ax[1].set_ylabel("resistance / normal force")
    ax[1].set_title("mu = 0.3: FE against tan(phi + atan mu)", fontsize=10)
    # bending bars
    bend = report["bending"]
    xs = np.arange(len(bend))
    ax[2].bar(xs - 0.2, [100 * (r["v_lin"] / r["v_beam"] - 1) for r in bend], 0.4, label="deflection at x = L")
    ax[2].bar(xs + 0.2, [100 * (r["eps_lin"] / r["eps_beam"] - 1) for r in bend], 0.4, label="root strain")
    ax[2].set_xticks(xs, [r["case"] for r in bend])
    ax[2].axhline(0, color="0.4", lw=0.6)
    ax[2].set_ylabel("FE / beam theory - 1 (%)")
    ax[2].set_title("bending, no contact", fontsize=10)
    for a in ax:
        a.grid(alpha=0.3)
        a.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(OUT / "verify.png", dpi=130)
    print(f"\nPlot: {OUT / 'verify.png'}")


if __name__ == "__main__":
    main()
