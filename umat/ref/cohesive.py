"""Reference implementation of the cohesive-layer law of src/umat_cohesive.f.

The Abaqus bilinear traction-separation law (cohesive elements with *DAMAGE INITIATION,
CRITERION=QUADS and *DAMAGE EVOLUTION, TYPE=ENERGY, MIXED MODE BEHAVIOR=BK, linear
softening), applied to a thin solid layer whose thickness direction is the 3-axis.

Separation: the displacement jump across a layer of thickness T0 deformed uniformly,
    delta = T0 (F e3 - e3):  delta_n = T0 (F33 - 1), delta_s1 = T0 F13, delta_s2 = T0 F23
Law (K = diag(Kn, Ks, Ks)):
    t = (1 - D) K delta, except no damage on a compressive normal separation
    delta_m = sqrt(<delta_n>^2 + delta_s1^2 + delta_s2^2)
    QUADS = (Kn <delta_n> / TN)^2 + (Ks delta_s / TS)^2      (= 1 at initiation)
    delta_m0 = delta_m / sqrt(QUADS)                        (along the current direction)
    B = Ks delta_s^2 / (Kn <delta_n>^2 + Ks delta_s^2)      (mode mix, energy ratio)
    Gc = GIC + (GIIC - GIC) B^ETA                           (Benzeggagh-Kenane)
    delta_mf = 2 Gc / Teff0,  Teff0 = |K delta| at initiation (effective traction)
    D = delta_mf (delta_m - delta_m0) / (delta_m (delta_mf - delta_m0)), never decreasing
Stress (global): sigma_33 = t_n, sigma_13 = t_s1, sigma_23 = t_s2; in plane a small modulus
EIP on the linear in-plane strains, so the layer carries almost no in-plane load.
With KN != KS the work done along a proportional mixed-mode path is not Gc but
Gc (KN cn^2 + KS cs^2) / sqrt(KN^2 cn^2 + KS^2 cs^2), (cn, cs) the unit direction of the
separation, because delta_mf is set from the effective traction |K delta|, not from the
work-conjugate one; in pure modes it is Gc exactly. See expected_work().
Viscous regularization (VISC > 0): Dv = (VISC Dv_old + dt D) / (VISC + dt) is used for
the stress, as Abaqus *DAMAGE STABILIZATION.

PROPS = T0, KN, KS, TN, TS, GIC, GIIC, ETA, EIP, VISC
STATEV = D, Dv, max QUADS, B
Voigt order 11, 22, 33, 12, 13, 23.
"""
from __future__ import annotations

import numpy as np

VOIGT = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
NSTATV = 4


def separation(F: np.ndarray, T0: float) -> np.ndarray:
    """(delta_n, delta_s1, delta_s2) = T0 (F33 - 1, F13, F23)."""
    return T0 * np.array([F[2, 2] - 1.0, F[0, 2], F[1, 2]])


def law(delta: np.ndarray, D_old: float, props) -> dict:
    """Damage and traction for a separation delta (inviscid), with the history damage D_old."""
    T0, KN, KS, TN, TS, GIC, GIIC, ETA, EIP, VISC = props
    dn = max(delta[0], 0.0)
    ds2 = delta[1] ** 2 + delta[2] ** 2
    dm = np.sqrt(dn**2 + ds2)
    out = {"dm": dm, "quads": 0.0, "B": 0.0, "dm0": np.inf, "dmf": np.inf, "D_trial": 0.0}
    if dm > 0.0:
        q = (KN * dn / TN) ** 2 + KS**2 * ds2 / TS**2
        B = KS * ds2 / (KN * dn**2 + KS * ds2)
        dm0 = dm / np.sqrt(q)
        teff0 = dm0 / dm * np.sqrt((KN * dn) ** 2 + KS**2 * ds2)
        gc = GIC + (GIIC - GIC) * B**ETA
        dmf = 2.0 * gc / teff0
        if dm >= dmf:
            Dt = 1.0
        elif dm > dm0:
            Dt = dmf * (dm - dm0) / (dm * (dmf - dm0))
        else:
            Dt = 0.0
        out.update(quads=q, B=B, dm0=dm0, dmf=dmf, D_trial=Dt)
    out["D"] = max(D_old, out["D_trial"])
    return out


def traction(delta: np.ndarray, Dv: float, props) -> np.ndarray:
    KN, KS = props[1], props[2]
    tn = (1.0 - Dv) * KN * delta[0] if delta[0] > 0.0 else KN * delta[0]
    return np.array([tn, (1.0 - Dv) * KS * delta[1], (1.0 - Dv) * KS * delta[2]])


def update(F: np.ndarray, statev: np.ndarray, props, dtime: float) -> tuple[np.ndarray, np.ndarray]:
    """Global Cauchy stress (Voigt) and the new state variables."""
    T0, EIP, VISC = props[0], props[8], props[9]
    delta = separation(F, T0)
    r = law(delta, statev[0], props)
    D = r["D"]
    Dv = statev[1] + dtime / (VISC + dtime) * (D - statev[1]) if VISC > 0.0 and dtime > 0.0 else D
    t = traction(delta, Dv, props)
    s = np.zeros((3, 3))
    s[0, 0] = EIP * (F[0, 0] - 1.0)
    s[1, 1] = EIP * (F[1, 1] - 1.0)
    s[0, 1] = s[1, 0] = 0.5 * EIP * (F[0, 1] + F[1, 0])
    s[2, 2] = t[0]
    s[0, 2] = s[2, 0] = t[1]
    s[1, 2] = s[2, 1] = t[2]
    new = np.array([D, Dv, max(statev[2], r["quads"]), r["B"]])
    return np.array([s[a, b] for a, b in VOIGT]), new


def dissipated_energy(props, direction: np.ndarray, n: int = 20000) -> float:
    """Work of the traction on a monotonic separation along `direction` to full failure."""
    u = direction / np.linalg.norm(direction)
    # the final separation along u, from the law itself
    r = law(u * 1e-12, 0.0, props)
    dmax = 1.05 * r["dmf"] * 1e-12 / r["dm"] if r["dm"] > 0 else 1.0
    s = np.linspace(0.0, dmax, n)
    D, w, t_prev = 0.0, 0.0, np.zeros(3)
    for k in range(1, n):
        delta = u * s[k]
        D = law(delta, D, props)["D"]
        t = traction(delta, D, props)
        w += 0.5 * (t + t_prev) @ (u * (s[k] - s[k - 1]))
        t_prev = t
    return w


def expected_work(props, direction: np.ndarray) -> tuple[float, float]:
    """(Gc from BK, work to full separation) along a proportional path in `direction`."""
    T0, KN, KS, TN, TS, GIC, GIIC, ETA = props[:8]
    u = direction / np.linalg.norm(direction)
    cn, cs = max(u[0], 0.0), np.hypot(u[1], u[2])
    n = np.hypot(cn, cs)
    cn, cs = cn / n, cs / n
    B = KS * cs**2 / (KN * cn**2 + KS * cs**2)
    gc = GIC + (GIIC - GIC) * B**ETA
    return gc, gc * (KN * cn**2 + KS * cs**2) / np.hypot(KN * cn, KS * cs)
