"""Which finite-strain viscoelasticity formulation does Abaqus use?

Compares the Abaqus built-in *VISCOELASTIC results (runs/visco/abaqus/*.dat, from
tests/single_element_visco.py) with four forms of the same model, each evaluated by
adaptive quadrature of the hereditary integral for the prescribed F(t):

  Simo (textbook)   tau0_D - F [int k J^(-2/3) S0 ds] F^T          (PK2 relaxation)
  + isochoric       tau0_D - Fbar [int k S0 ds] Fbar^T             (pushed with Fbar)
  + deviatoric      tau0_D - dev(F [int k J^(-2/3) S0 ds] F^T)
  Abaqus form       tau0_D - dev(Fbar [int k S0 ds] Fbar^T)        (used by umat_visco.f)

All four have the same instantaneous and fully relaxed limits; they differ while the
stress or the volume changes. Runs on the two cases with every node prescribed
(simple shear, J = 1; stretch then rotation, J between 0.75 and 1.5), first 6 s.

Usage (from umat/):  uv run tests/abaqus_formulation_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "ref"))
import single_element_visco as se  # noqa: E402
import visco as vr  # noqa: E402

VARIANTS = [("Simo (textbook): F h F^T", False, False),
            ("pushed forward with Fbar", False, True),
            ("deviatoric part only", True, False),
            ("Abaqus form: dev(Fbar h Fbar^T)", True, True)]


def main() -> None:
    print(f"{'formulation':34s} {'shear':>22s} {'stretch + rotation':>22s}")
    print(f"{'':34s} {'max |diff| (MPa)  x rnd':>22s} {'max |diff| (MPa)  x rnd':>22s}")
    data = {}
    for case in ("shear", "rotation"):
        Ff, br = se.F_path(case)
        res = se.read_abaqus_dat(se.RUN / "abaqus" / f"{case}_builtin.dat", case)
        data[case] = (Ff, br, [(t, s.mean(axis=0)) for t, _, s in res if t <= 6.0])
    for name, dev_proj, iso in VARIANTS:
        cols = []
        for case in ("shear", "rotation"):
            Ff, br, res = data[case]
            d = [np.abs(sa - se.voigt(vr.history_exact(Ff, t, se.C10, se.D1, se.PRONY, br, dev_proj, iso)))
                 for t, sa in res]
            units = max(di.max() / se.print_half_unit(sa) for di, (_, sa) in zip(d, res))
            cols.append(f"{max(di.max() for di in d):12.1e} {units:8.1f}")
        print(f"{name:34s} {cols[0]:>22s} {cols[1]:>22s}")
    print("\n'x rnd': worst difference in units of Abaqus's print resolution (half a unit in the 4th"
          "\nsignificant figure of the largest stress component); <= 1 means it is all rounding.")


if __name__ == "__main__":
    main()
