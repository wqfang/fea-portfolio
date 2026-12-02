"""Summary figure for step 3.1 (Hertz impact): force history, mesh convergence and
domain-size effect, from the results_*.csv tables written by the study runs.

Usage (from impact/):  uv run plot_hertz_impact.py
Expects runs/hertz_impact/results_{mesh,block,speed}.csv and the CalculiX force
histories (*_force.csv, or the .dat files) for the finest meshes.
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

import hertz_impact as h

RUN = h.RUN_DIR


def load(name: str) -> list[dict]:
    p = RUN / f"results_{name}.csv"
    if not p.exists():
        return []
    rows = list(csv.DictReader(open(p)))
    for r in rows:
        for k, v in r.items():
            try:
                r[k] = float(v)
            except (TypeError, ValueError):
                pass
    return rows


def history(tag: str):
    f = RUN / "ccx" / f"{tag}_force.csv"
    if f.exists():
        d = np.loadtxt(f, delimiter=",", skiprows=1)
        return d[:, 0], d[:, 1]
    return h.ccx_history(RUN / "ccx" / f"{tag}.inp")


def main() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    mesh, block, speed = load("mesh"), load("block"), load("speed")
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))

    # (a) force history, v0 = 1 m/s
    ref = h.hertz_impact(1000.0)
    tt, FF = h.hertz_history(1000.0)
    ax[0].plot(tt * 1e6, FF, "k-", lw=2.4, label="Hertz, quasi-static")
    for tag, lab, st in (("v1_b4_CAX8_n3_s200", "CalculiX, quadratic, level 3", "C0-"),
                         ("v1_b4_CAX4_n3_s200", "CalculiX, linear, level 3", "C1--")):
        try:
            t, F = history(tag)
            ax[0].plot(t * 1e6, F, st, lw=1.3, label=lab)
        except (FileNotFoundError, ValueError):
            pass
    for r in (r for r in mesh if r.get("solver") in ("abaqus_std", "abaqus_exp")):
        pass  # Abaqus histories are added by hertz_impact.py --collect-abaqus
    ax[0].set_xlabel("time (us)")
    ax[0].set_ylabel("contact force (N)")
    ax[0].set_title(f"20 mm steel ball on glass at 1 m/s\nHertz: F_m = {ref['F_m']:.0f} N, t_c = {ref['t_c'] * 1e6:.1f} us")
    ax[0].legend(fontsize=8, frameon=False)

    # (b) mesh convergence of peak force and of a, p0 at the peak
    for et, c in (("CAX8", "C0"), ("CAX4", "C1")):
        rs = sorted((r for r in mesh if r["element"] == et and r["solver"] == "ccx"), key=lambda r: r["a_over_h"])
        if not rs:
            continue
        x = [r["a_over_h"] for r in rs]
        ax[1].plot(x, [100 * r["F_err"] for r in rs], "o-", color=c, label=f"{et}: peak force")
        pr = [r for r in rs if isinstance(r.get("p0_err"), float) and np.isfinite(r["p0_err"])]
        ax[1].plot([r["a_over_h"] for r in pr], [100 * r["p0_err"] for r in pr], "s:", color=c,
                   label=f"{et}: peak pressure at F_m")
        ax[1].plot([r["a_over_h"] for r in pr], [100 * r["a_err"] for r in pr], "^:", color=c, mfc="none",
                   label=f"{et}: contact radius at F_m")
    ax[1].axhline(0, color="0.5", lw=0.8)
    ax[1].set_ylim(-8, 10)
    ax[1].set_xlabel("elements across the contact radius, a_m / h")
    ax[1].set_ylabel("error vs Hertz (%)")
    ax[1].set_title("Mesh convergence (block radius 4R)")
    ax[1].legend(fontsize=7, frameon=False)

    # (c) residual peak-force offset vs size of the modelled domain
    for rows, lab, mk in ((block, "block radius 2R, 4R, 8R (1 m/s)", "o-"),
                          (speed + [r for r in mesh if r["element"] == "CAX8" and r["level"] == 2], "impact speed 2, 1, 0.5 m/s (block 4R;\nball cap / contact radius also changes)", "s--")):
        rs = sorted((r for r in rows if r["solver"] == "ccx" and r["element"] == "CAX8" and r["level"] == 2),
                    key=lambda r: r["block_over_R"] * h.R / h.hertz_impact(r["v0_m_s"] * 1000)["a_m"])
        if not rs:
            continue
        if "block" in lab:
            rs += [r for r in mesh if r["element"] == "CAX8" and r["level"] == 2 and r["solver"] == "ccx"]
        rs = sorted(rs, key=lambda r: r["block_over_R"] * h.R / h.hertz_impact(r["v0_m_s"] * 1000)["a_m"])
        x = [r["block_over_R"] * h.R / h.hertz_impact(r["v0_m_s"] * 1000)["a_m"] for r in rs]
        ax[2].semilogx(x, [100 * r["F_err"] for r in rs], mk, label=lab)
    ax[2].set_xlabel("block radius / contact radius")
    ax[2].set_ylabel("peak force error vs Hertz (%)")
    ax[2].set_ylim(0, 2.5)
    ax[2].set_title("Finite domain stiffens the contact\n(quadratic elements, level 2)")
    ax[2].legend(fontsize=8, frameon=False)
    fig.tight_layout()
    out = RUN / "hertz_impact_summary.png"
    fig.savefig(out, dpi=130)
    print(f"Plot: {out}")


if __name__ == "__main__":
    main()
