"""Step 5.3: the molded package of step 5.2 soldered to a board.

    board    40 x 40 x 1.6 mm FR-4 (isotropic in-plane equivalent)
    joints   full 14 x 14 array at 0.8 mm pitch under the 12 x 12 mm package, 0.3 mm stand-off;
             each joint a 0.4 x 0.4 mm column of SAC305 solder (the area of a 0.45 mm neck)
    package  as in step 5.2 (substrate, 8 x 8 mm die, mold compound)

The joints freeze at the solder's solidus, 217 C: from there the assembly is stress-free
(the package's own warpage at 217 C, from molding, does not load the joints; in linear
elasticity it adds to the package shape only). Then 125, 25 and -40 C: the cycle used in
board-level reliability tests is -40 to 125 C. Linear elastic, small deflection: real solder
creeps at these temperatures, so the joint strains are the elastic (upper-bound) range that a
creep-fatigue model would start from.

References: the distance-to-neutral-point (DNP) estimate of the joint shear (Engelmaier),
gamma = DNP * (alpha_board - alpha_package) * dT / h, with the package's effective expansion
taken from the free package; and the free package's warpage.

Usage (from warpage/):
    uv run assembly.py
"""
from __future__ import annotations

import json
import math

import numpy as np

import bimaterial as B
import package as P
from fea_common import _id_lines, box_hex_mesh

RUN = B.HERE / "runs" / "assembly"
T_SOLDER = 217.0
TEMPS = (125, 25, -40)
FR4 = P.TMat("FR4", ((-40, 22e3), (260, 22e3)), 0.15, ((-40, 16e-6), (260, 16e-6)))
SAC = P.TMat("SAC", ((-40, 45e3), (260, 45e3)), 0.35, ((-40, 21e-6), (260, 21e-6)))
PITCH, BALL, H_SOLDER, H_BOARD, L_BOARD = 0.8, 0.4, 0.3, 1.6, 40.0


def grid(pk: P.Package) -> np.ndarray:
    """In-plane element boundaries of the quarter model: the joint footprints, the die edge,
    the package edge, then graded out to the board edge."""
    xs = {0.0, pk.a / 2, pk.L / 2}
    for k in range(int(pk.L / 2 / PITCH)):
        c = PITCH / 2 + k * PITCH
        xs |= {c - BALL / 2, c + BALL / 2}
    xs |= {pk.L / 2 - 0.3}
    out = sorted(x for x in xs if x <= pk.L / 2 + 1e-9)
    out += [6.5, 7.25, 8.25, 9.75, 12.0, 15.0, L_BOARD / 2]
    return np.array(out)


def ball_cells(xb: np.ndarray, pk: P.Package) -> list[int]:
    cells = []
    for i in range(len(xb) - 1):
        c = 0.5 * (xb[i] + xb[i + 1])
        k = (c - PITCH / 2) / PITCH
        if c < pk.L / 2 and abs(k - round(k)) < 1e-6 and abs(xb[i + 1] - xb[i] - BALL) < 1e-9:
            cells.append(i)
    return cells


def write_deck(job, pk: P.Package, nz=(4, 3, 2, 2, 2), etype="C3D20R", temps=TEMPS, t0=T_SOLDER,
               form: str = "total", sac: P.TMat = SAC, dT_max: float = 10.0) -> dict:
    xb = grid(pk)
    z1, z2 = H_BOARD, H_BOARD + H_SOLDER
    zb = np.r_[np.linspace(0, z1, nz[0] + 1), np.linspace(z1, z2, nz[1] + 1)[1:],
               np.linspace(z2, z2 + pk.hs, nz[2] + 1)[1:], np.linspace(z2 + pk.hs, z2 + pk.hs + pk.hd, nz[3] + 1)[1:],
               np.linspace(z2 + pk.hs + pk.hd, z2 + pk.h, nz[4] + 1)[1:]]
    n, nzt = len(xb) - 1, len(zb) - 1
    order = 2 if etype.startswith("C3D20") else 1
    mesh = box_hex_mesh(1, 1, 1, n, n, nzt, order)
    gx, gz = (B.fine(xb), B.fine(zb)) if order == 2 else (xb, zb)
    xyz = {nid: (gx[i], gx[j], gz[k]) for (i, j, k), nid in mesh.grid_id.items()}
    balls = set(ball_cells(xb, pk))
    sets = {"FR4": [], "SAC": [], "SUB": [], "SI": [], "EMC": []}
    keep = []
    e_ball = {}
    per = n * n
    for e0, conn in enumerate(mesh.elements):
        k, rem = divmod(e0, per)
        j, i = divmod(rem, n)
        zc = 0.5 * (zb[k] + zb[k + 1])
        xc, yc = 0.5 * (xb[i] + xb[i + 1]), 0.5 * (xb[j] + xb[j + 1])
        if zc < z1:
            mat = "FR4"
        elif zc < z2:
            if i in balls and j in balls:
                mat = "SAC"
                e_ball.setdefault((i, j), []).append(len(keep) + 1)
            else:
                continue
        elif xc < pk.L / 2 and yc < pk.L / 2:
            if zc < z2 + pk.hs:
                mat = "SUB"
            elif zc < z2 + pk.hs + pk.hd and xc < pk.a / 2 and yc < pk.a / 2:
                mat = "SI"
            else:
                mat = "EMC"
        else:
            continue
        keep.append(conn)
        sets[mat].append(len(keep))
    used = sorted({nid for c in keep for nid in c})
    tol = 1e-9
    # joint top (package side) and bottom (board side) faces: all their nodes
    jt, jb, jinfo = [], [], []
    for (i, j) in sorted(e_ball):
        top = [nid for nid in used if abs(xyz[nid][2] - z2) < tol and xb[i] - tol <= xyz[nid][0] <= xb[i + 1] + tol
               and xb[j] - tol <= xyz[nid][1] <= xb[j + 1] + tol]
        bot = [nid for nid in used if abs(xyz[nid][2] - z1) < tol and xb[i] - tol <= xyz[nid][0] <= xb[i + 1] + tol
               and xb[j] - tol <= xyz[nid][1] <= xb[j + 1] + tol]
        jt += top
        jb += bot
        jinfo.append({"cx": 0.5 * (xb[i] + xb[i + 1]), "cy": 0.5 * (xb[j] + xb[j + 1]), "top": top, "bot": bot,
                      "elems": e_ball[(i, j)]})
    pbot = sorted((nid for nid in used if abs(xyz[nid][2] - z2) < tol and abs(xyz[nid][0] - xyz[nid][1]) < tol),
                  key=lambda nid: xyz[nid][0])
    bbot = sorted((nid for nid in used if xyz[nid][2] < tol and abs(xyz[nid][0] - xyz[nid][1]) < tol),
                  key=lambda nid: xyz[nid][0])
    out = [f"*HEADING\n{job.stem}", "*NODE, NSET=NALL"]
    out += [f"{nid}, {xyz[nid][0]:.10g}, {xyz[nid][1]:.10g}, {xyz[nid][2]:.10g}" for nid in used]
    out.append(f"*ELEMENT, TYPE={etype}, ELSET=EALL")
    out += B._elem_lines(1, keep)
    for name, ids in sets.items():
        out += [f"*ELSET, ELSET=E{name}", _id_lines(ids)]
    out += ["*NSET, NSET=SX0", _id_lines(nid for nid in used if xyz[nid][0] < tol),
            "*NSET, NSET=SY0", _id_lines(nid for nid in used if xyz[nid][1] < tol),
            "*NSET, NSET=ORG", _id_lines(nid for nid in used if max(map(abs, xyz[nid])) < tol),
            "*NSET, NSET=NJ", _id_lines(sorted(set(jt + jb))),
            "*NSET, NSET=NPKG", _id_lines(pbot), "*NSET, NSET=NBRD", _id_lines(bbot)]
    for m in (FR4, sac, P.SUB, P.SI, P.EMC):
        if form == "incremental" and m is P.EMC:
            out += P.umat_block(m, t0) + [f"*SOLID SECTION, ELSET=E{m.name}, MATERIAL=ABAQUS{m.name}"]
        else:
            out += P.material_block(m) + [f"*SOLID SECTION, ELSET=E{m.name}, MATERIAL={m.name}"]
    out += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", f"NALL, {t0:g}"]
    prev = t0
    for T in temps:
        if form == "incremental":
            n = max(1, math.ceil(abs(T - prev) / dT_max))
            stat, fq = ["*STATIC, DIRECT", f"{1 / n:.10g}, 1."], ", FREQUENCY=100000"
        else:
            stat, fq = ["*STATIC"], ""
        prev = T
        out += ["*STEP", *stat, "*BOUNDARY", "SX0, 1, 1, 0.", "SY0, 2, 2, 0.", "ORG, 3, 3, 0.",
                "*TEMPERATURE", f"NALL, {T:g}", f"*NODE PRINT, NSET=NJ{fq}", "U", f"*NODE PRINT, NSET=NPKG{fq}", "U",
                f"*NODE PRINT, NSET=NBRD{fq}", "U", "*END STEP"]
    job.parent.mkdir(parents=True, exist_ok=True)
    job.write_text("\n".join(out) + "\n")
    return {"xyz": xyz, "joints": jinfo, "pbot": pbot, "bbot": bbot, "n_nodes": len(used), "n_el": len(keep),
            "temps": list(temps)}


def joint_strains(info: dict, steps: list) -> list[dict]:
    """Per temperature: each joint's shear (in-plane relative displacement of its two faces over
    the stand-off) and axial strain, both from the face-averaged displacements."""
    out = []
    for T, (uj, up, ub) in zip(info["temps"], steps):
        rows = []
        for J in info["joints"]:
            ut = np.mean([uj[n] for n in J["top"]], axis=0)
            ubt = np.mean([uj[n] for n in J["bot"]], axis=0)
            d = ut - ubt
            rows.append({"cx": J["cx"], "cy": J["cy"], "dnp": math.hypot(J["cx"], J["cy"]),
                         "gx": d[0] / H_SOLDER, "gy": d[1] / H_SOLDER, "ez": d[2] / H_SOLDER})
        xyz = info["xyz"]
        out.append({"T": T, "joints": rows,
                    "pkg_corner": float(up[info["pbot"][-1]][2] - up[info["pbot"][0]][2]),
                    "board_corner": float(ub[info["bbot"][-1]][2] - ub[info["bbot"][0]][2]),
                    "pkg_r": [math.hypot(*xyz[n][:2]) for n in info["pbot"]],
                    "pkg_w": [float(up[n][2]) for n in info["pbot"]],
                    "brd_r": [math.hypot(*xyz[n][:2]) for n in info["bbot"]],
                    "brd_w": [float(ub[n][2]) for n in info["bbot"]]})
    return out


def free_package_alpha(pk: P.Package, form: str = "total", tag: str = "") -> dict:
    """Effective in-plane expansion of the free package's bottom face between -40 and 125 C,
    at each joint position: u_r(r) / (r dT), from the step 5.2 model."""
    job = RUN / f"free_package_{tag or form}.inp"
    temps = (125, -40) if form == "total" else (125, 25, -40)
    info = P.write_deck(job, pk, P.Mesh(), temps=temps, form=form)
    dat = B.run_ccx(job, ccx=str(P.UMAT_CCX) if form == "incremental" else "ccx", vtu=False)
    st = P.ccx_steps(dat)
    st = [st[0], st[-1]]
    xyz = info["xyz"]
    r = np.array([math.hypot(*xyz[n][:2]) for n in info["diag"]])
    ur = [np.array([(s[0][n][0] + s[0][n][1]) / math.sqrt(2) for n in info["diag"]]) for s in st]
    w = [np.array([s[0][n][2] for n in info["diag"]]) for s in st]
    dT = -40 - 125
    k = r > 0.5
    return {"r": r[k].tolist(), "alpha_eff": ((ur[1] - ur[0])[k] / (r[k] * dT)).tolist(),
            "corner_warpage_range": float(w[1][-1] - w[0][-1])}


VARIANTS = {   # tag: (form, mesh through the thickness, solder)
    "total": ("total", (4, 3, 2, 2, 2), SAC),
    "total_fine_z": ("total", (6, 6, 3, 3, 3), SAC),
    "incr": ("incremental", (4, 3, 2, 2, 2), SAC),
    "incr_soft": ("incremental", (4, 3, 2, 2, 2), P.TMat("SAC", ((-40, 4.5e3), (260, 4.5e3)), SAC.nu, SAC.alpha_tan)),
}


def run_variant(tag: str, pk: P.Package, force: bool = False) -> dict:
    """Solve one variant (cached in runs/assembly/<tag>.json) and return the cycle ranges."""
    cache = RUN / f"{tag}.json"
    if cache.exists() and not force:
        return json.loads(cache.read_text())
    form, nz, sac = VARIANTS[tag]
    temps = TEMPS if form == "total" else (125, 25, -40)
    info = write_deck(RUN / f"{tag}.inp", pk, nz, temps=temps, form=form, sac=sac)
    dat = B.run_ccx(RUN / f"{tag}.inp", ccx=str(P.UMAT_CCX) if form == "incremental" else "ccx", vtu=False)
    disp = B.node_prints(dat)
    states = joint_strains(info, [disp[i:i + 3] for i in range(0, len(disp), 3)])
    fp = free_package_alpha(pk, form, tag)
    a_brd = FR4.alpha_tan[0][1]
    hot, cold = states[0], states[-1]
    rng = []
    for jh, jc in zip(hot["joints"], cold["joints"]):
        a_pkg = np.interp(jh["dnp"], fp["r"], fp["alpha_eff"])
        rng.append({"dnp": jh["dnp"], "cx": jh["cx"], "cy": jh["cy"], "gamma": math.hypot(jc["gx"] - jh["gx"], jc["gy"] - jh["gy"]),
                    "ez": jc["ez"] - jh["ez"], "dnp_est": jh["dnp"] * abs(a_brd - a_pkg) * 165.0 / H_SOLDER})
    out = {"states": states, "range": rng, "free_package": fp, "n_nodes": info["n_nodes"]}
    cache.write_text(json.dumps(out, default=float))
    return out


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", nargs="*", default=list(VARIANTS))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    pk = P.Package()
    RUN.mkdir(parents=True, exist_ok=True)
    res = {}
    for tag in args.variants:
        res[tag] = run_variant(tag, pk, args.force)
        r = res[tag]
        c = max(r["range"], key=lambda q: q["gamma"])
        fp = r["free_package"]
        print(f"{tag:13s} ({r['n_nodes']} nodes): package bottom CTE {1e6 * np.mean(fp['alpha_eff']):.2f} ppm/K; "
              f"-40/125 C: corner joint shear range {100 * c['gamma']:.3f}% (DNP {c['dnp']:.2f} mm), "
              f"DNP estimate {100 * c['dnp_est']:.3f}% (FE / estimate {c['gamma'] / c['dnp_est']:.2f}), "
              f"axial {100 * c['ez']:+.3f}%", flush=True)
        for st in r["states"]:
            print(f"    {st['T']:5.0f} C: package corner {1e3 * st['pkg_corner']:7.2f} um, board corner {1e3 * st['board_corner']:7.2f} um")
    if all(k in res for k in VARIANTS):
        (RUN / "results.json").write_text(json.dumps(res, indent=1, default=float))
        plot(res, pk)


def plot(res: dict, pk: P.Package) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    rng = res["incr"]["range"]
    a = ax[0]
    g = np.array([r["gamma"] for r in rng])
    sc = a.scatter([r["cx"] for r in rng], [r["cy"] for r in rng], c=100 * g, s=140, marker="s", cmap="viridis")
    fig.colorbar(sc, ax=a, label="shear strain range, -40 / 125 C (%)")
    a.add_patch(plt.Rectangle((0, 0), pk.a / 2, pk.a / 2, fill=False, ls="--", color="k", lw=0.8))
    a.text(0.1, pk.a / 2 + 0.1, "die", fontsize=8)
    a.set(xlim=(0, pk.L / 2), ylim=(0, pk.L / 2), xlabel="x (mm)", ylabel="y (mm)", aspect="equal")
    a.set_title("joint shear strain range (quarter of the array)", fontsize=9.5)
    a = ax[1]
    sty = {"total": ("o", "C0", "elastic EMC, total form"), "total_fine_z": ("x", "C0", "same, refined through the thickness"),
           "incr": ("s", "C1", "incremental EMC (UMAT)"), "incr_soft": ("^", "C3", "incremental EMC, solder E / 10")}
    for tag, (mk, c, lab) in sty.items():
        d = np.array([r["dnp"] for r in res[tag]["range"]])
        a.plot(d, 100 * np.array([r["gamma"] for r in res[tag]["range"]]), mk, ms=4, color=c, mfc="none" if mk == "s" else c, label=lab)
    d = np.array([r["dnp"] for r in rng])
    o = np.argsort(d)
    a.plot(d[o], 100 * np.array([r["dnp_est"] for r in rng])[o], "k-", lw=1, label="DNP estimate (rigid package and board)")
    a.set(xlabel="distance to the package centre (mm)", ylabel="shear strain range (%)")
    a.set_title("joint shear against DNP", fontsize=9.5)
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    a = ax[2]
    for st, c in zip(res["incr"]["states"], ("C3", "C0", "C2")):
        a.plot(st["brd_r"], 1e3 * np.array(st["brd_w"]), "-", color=c, label=f"board, {st['T']:g} C")
        a.plot(st["pkg_r"], 1e3 * np.array(st["pkg_w"]), "--", color=c, label=f"package bottom, {st['T']:g} C")
    a.axvline(pk.L / 2 * math.sqrt(2), color="0.5", ls=":", lw=0.8)
    a.set(xlabel="distance from the centre along the diagonal (mm)", ylabel="w (um), relative to the board centre")
    a.set_title("assembly warpage, incremental EMC (stress-free at 217 C)", fontsize=9.5)
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RUN / "assembly.png", dpi=130)
    print(f"Plot: {RUN / 'assembly.png'}")


if __name__ == "__main__":
    main()
