"""Calibrate the Neo-Hookean constant C10 to Treloar's (1944) rubber data.

Data: data/treloar_1944_20C.csv, uniaxial tension (UT), equibiaxial tension (ET) and
pure shear (PS), stretch and nominal stress (MPa), 13 points per mode.

Model: incompressible Neo-Hookean, nominal stress in the stretch direction
    UT  P = 2 C10 (lam - lam^-2)
    ET  P = 2 C10 (lam - lam^-5)
    PS  P = 2 C10 (lam - lam^-3)
C10 is fitted by least squares (scipy) to all three modes at once, over two ranges:
    lam <= 2     the strains of a squeezed seal (the fit used for the part model)
    full range   lam up to 7.25, for contrast
Then a check of the compressible form used by the UMAT: the same C10 with
K/mu = 100, 1000 and 5000 (D1 = 2/K), lateral stretch solved from zero lateral
stress, against the incompressible curves.

Usage (from umat/):  uv run calibration/fit_treloar.py
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "ref"))
from neohooke import cauchy  # noqa: E402

DATA = ROOT / "data" / "treloar_1944_20C.csv"
OUT = ROOT / "runs" / "calibration"
EXP = {"UT": 2, "ET": 5, "PS": 3}
NAMES = {"UT": "uniaxial tension", "ET": "equibiaxial tension", "PS": "pure shear"}
LAM_APP = 2.0


def load() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    rows = [r for r in csv.reader(l for l in DATA.open() if not l.startswith("#"))][1:]
    out = {}
    for m in EXP:
        lam = np.array([float(r[1]) for r in rows if r[0] == m])
        P = np.array([float(r[2]) for r in rows if r[0] == m])
        out[m] = (lam, P)
    return out


def nh_nominal(mode: str, lam: np.ndarray, C10: float) -> np.ndarray:
    return 2.0 * C10 * (lam - lam ** (-EXP[mode]))


def fit(data: dict, lam_max: float) -> float:
    def resid(p):
        return np.concatenate([nh_nominal(m, lam[lam <= lam_max], p[0]) - P[lam <= lam_max]
                               for m, (lam, P) in data.items()])
    return float(least_squares(resid, x0=[0.2]).x[0])


def errors(data: dict, C10: float, lam_max: float) -> dict[str, tuple[float, float, int]]:
    """Per mode: RMS error (MPa), max relative error, number of points, within lam <= lam_max."""
    out = {}
    for m, (lam, P) in data.items():
        k = lam <= lam_max
        e = nh_nominal(m, lam[k], C10) - P[k]
        out[m] = (float(np.sqrt(np.mean(e ** 2))), float(np.max(np.abs(e) / P[k])), int(k.sum()))
    return out


def compressible_nominal(mode: str, lam: float, C10: float, D1: float) -> float:
    """Nominal stress of the compressible Neo-Hookean (the UMAT's model), free directions
    solved from zero stress."""
    if mode == "UT":
        l2 = brentq(lambda x: cauchy(np.diag([lam, x, x]), C10, D1)[1, 1], 0.05, 1.5, xtol=1e-14)
        F = np.diag([lam, l2, l2])
    elif mode == "ET":
        l3 = brentq(lambda x: cauchy(np.diag([lam, lam, x]), C10, D1)[2, 2], 0.01, 1.5, xtol=1e-14)
        F = np.diag([lam, lam, l3])
    else:
        l3 = brentq(lambda x: cauchy(np.diag([lam, 1.0, x]), C10, D1)[2, 2], 0.05, 1.5, xtol=1e-14)
        F = np.diag([lam, 1.0, l3])
    return cauchy(F, C10, D1)[0, 0] * np.linalg.det(F) / lam   # P11 = J sigma11 / lam


def plot(data: dict, fits: dict[str, float], path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    lam = np.linspace(1.0, 7.5, 300)
    for ax, (m, (lx, P)) in zip(axes, data.items()):
        ax.plot(lx, P, "o", mfc="none", color="k", label="Treloar (1944)")
        for (label, C10), col in zip(fits.items(), ("C0", "C3")):
            ax.plot(lam[lam <= lx.max() * 1.03], nh_nominal(m, lam[lam <= lx.max() * 1.03], C10),
                    color=col, label=f"Neo-Hookean, {label}: C10 = {C10:.4f} MPa")
        ax.axvspan(1.0, LAM_APP, color="0.9", zorder=0, label=f"fit range lam <= {LAM_APP:g}")
        ax.set_title(f"{NAMES[m]} ({m})", fontsize=10)
        ax.set_xlabel("stretch")
        ax.set_ylabel("nominal stress (MPa)")
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    data = load()
    fits = {f"fit lam <= {LAM_APP:g}": fit(data, LAM_APP), "fit full range": fit(data, np.inf)}
    rows = []
    for label, C10 in fits.items():
        print(f"{label}: C10 = {C10:.5f} MPa (initial shear modulus mu = 2 C10 = {2 * C10:.4f} MPa)")
        for rng, lm in ((f"lam <= {LAM_APP:g}", LAM_APP), ("full range", np.inf)):
            for m, (rms, mx, n) in errors(data, C10, lm).items():
                print(f"   {rng:11s} {m}: {n:2d} points  RMS error {rms:.4f} MPa  max relative error {mx:6.1%}")
                rows.append({"fit": label, "C10_MPa": C10, "range": rng, "mode": m, "points": n,
                             "rms_error_MPa": rms, "max_rel_error": mx})

    C10 = fits[f"fit lam <= {LAM_APP:g}"]
    print(f"\nCompressible Neo-Hookean (UMAT form) vs incompressible, C10 = {C10:.5f}, lam <= {LAM_APP:g}:")
    for ratio in (100, 1000, 5000):
        D1 = 2.0 / (ratio * 2 * C10)
        worst = 0.0
        for m, (lam, _) in data.items():
            for l in lam[lam <= LAM_APP]:
                inc = nh_nominal(m, np.array([l]), C10)[0]
                worst = max(worst, abs(compressible_nominal(m, l, C10, D1) - inc) / inc)
        nu = (3 * ratio - 2) / (6 * ratio + 2)
        print(f"   K/mu = {ratio:5d} (nu = {nu:.5f}, D1 = {D1:.3e} /MPa): max relative difference {worst:.2%}")
        rows.append({"fit": "compressible check", "C10_MPa": C10, "range": f"lam <= {LAM_APP:g}",
                     "mode": f"K/mu={ratio}", "D1_per_MPa": D1, "max_rel_error": worst})

    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / "fit_results.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    plot(data, fits, OUT / "treloar_fit.png")
    print(f"\nResults: {OUT / 'fit_results.csv'}\nPlot: {OUT / 'treloar_fit.png'}")


if __name__ == "__main__":
    main()
