"""Reference implementation of finite-strain Neo-Hookean viscoelasticity (Prony series).

Continuum model (Simo 1987; the Abaqus finite-strain viscoelasticity formulation with
deviatoric relaxation only):
    tau(t) = tau_vol(J) + F S0 F^T - F (sum_i h_i) F^T
    h_i(t) = int_0^t (g_i / tau_i) exp(-(t - s) / tau_i) S0(s) ds
    S0     = 2 C10 [J^(-2/3) I - I1bar / 3 C^(-1)]   (instantaneous isochoric PK2 stress)
with tau_vol = (2/D1) J (J - 1) I. C10 is the instantaneous constant; the long-term
response is Neo-Hookean with C10 (1 - sum g_i) and the same D1.

Three independent ways to evaluate it:
  - step():        the incremental update used by the UMAT (S0 linear over an increment)
  - history_exact(): the hereditary integral by adaptive quadrature, for a prescribed F(t)
  - long_term():   the closed-form relaxed state

Voigt order 11, 22, 33, 12, 13, 23 (engineering shear strains in DDSDDE).
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import quad_vec

I3 = np.eye(3)
VOIGT = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def s0_iso(F: np.ndarray, C10: float) -> np.ndarray:
    C = F.T @ F
    J = np.linalg.det(F)
    I1b = J ** (-2.0 / 3.0) * np.trace(C)
    return 2.0 * C10 * (J ** (-2.0 / 3.0) * I3 - I1b / 3.0 * np.linalg.inv(C))


def tau_vol(F: np.ndarray, D1: float) -> np.ndarray:
    J = np.linalg.det(F)
    return 2.0 / D1 * J * (J - 1.0) * I3


def coefficients(dt: float, prony: list[tuple[float, float]]):
    """Per-term e^-x, A_i = g(1 - r), B_i = g(r - e^-x), r = (1 - e^-x)/x."""
    out = []
    for g, t in prony:
        x = dt / t
        e = np.exp(-x)
        r = 1.0 - x / 2 + x * x / 6 - x**3 / 24 if x < 1e-4 else (1.0 - e) / x
        out.append((e, g * (1.0 - r), g * (r - e)))
    return out


def step(F: np.ndarray, dt: float, h: np.ndarray, S0n: np.ndarray, C10: float, D1: float,
         prony: list[tuple[float, float]]):
    """One increment of the UMAT algorithm (Abaqus frame).

    h: (N, 3, 3) internal stresses at the start of the increment; S0n: S0 at the start.
    Returns Kirchhoff tau, new h, new S0, and the pieces for the tangent (A, T = F H F^T).
    """
    S0 = s0_iso(F, C10)
    coef = coefficients(dt, prony)
    H = sum(e * hi + b * S0n for (e, a, b), hi in zip(coef, h))
    h_new = np.array([e * hi + b * S0n + a * S0 for (e, a, b), hi in zip(coef, h)])
    A = sum(a for _, a, _ in coef)
    T = F @ H @ F.T
    tau = tau_vol(F, D1) + (1.0 - A) * F @ S0 @ F.T - T
    return tau, h_new, S0, A, T


def ddsdde(F: np.ndarray, A: float, T: np.ndarray, C10: float, D1: float,
           Bb: np.ndarray | None = None) -> np.ndarray:
    """(1/J) x Jaumann tangent of tau for one increment. Bb and T may be given in the
    corotated frame (Cbar, R^T T R) for the CalculiX build."""
    J = np.linalg.det(F)
    if Bb is None:
        Bb = J ** (-2.0 / 3.0) * F @ F.T
    I1b = np.trace(Bb)
    d = I3
    D = np.zeros((6, 6))
    for m, (i, j) in enumerate(VOIGT):
        for n, (k, l) in enumerate(VOIGT):
            iso = (0.5 * (d[i, k] * Bb[j, l] + Bb[i, k] * d[j, l] + d[i, l] * Bb[j, k] + Bb[i, l] * d[j, k])
                   - 2.0 / 3.0 * (Bb[i, j] * d[k, l] + d[i, j] * Bb[k, l])
                   + 2.0 / 9.0 * I1b * d[i, j] * d[k, l])
            geo = 0.5 * (d[i, k] * T[j, l] + T[i, k] * d[j, l] + d[i, l] * T[j, k] + T[i, l] * d[j, k])
            D[m, n] = ((1.0 - A) * 2.0 * C10 * iso + 2.0 / D1 * J * (2.0 * J - 1.0) * d[i, j] * d[k, l]
                       - geo) / J
    return D


def march(Fs: list[np.ndarray], dts: list[float], C10: float, D1: float,
          prony: list[tuple[float, float]]) -> list[np.ndarray]:
    """Cauchy stress after each increment of a deformation history, starting undeformed."""
    h = np.zeros((len(prony), 3, 3))
    S0n = np.zeros((3, 3))
    out = []
    for F, dt in zip(Fs, dts):
        tau, h, S0n, _, _ = step(F, dt, h, S0n, C10, D1, prony)
        out.append(tau / np.linalg.det(F))
    return out


def history_exact(Ffun, t: float, C10: float, D1: float, prony: list[tuple[float, float]],
                  breaks: list[float] = ()) -> np.ndarray:
    """Cauchy stress at time t for a prescribed history F(s), from the hereditary
    integral by adaptive quadrature (independent of the incremental algorithm)."""
    F = Ffun(t)
    H = np.zeros((3, 3))
    pts = [b for b in breaks if 0.0 < b < t]
    for g, tr in prony:
        val, _ = quad_vec(lambda s: (g / tr) * np.exp(-(t - s) / tr) * s0_iso(Ffun(s), C10),
                          0.0, t, points=pts or None, epsabs=1e-13, epsrel=1e-12, limit=400)
        H += val
    tau = tau_vol(F, D1) + F @ (s0_iso(F, C10) - H) @ F.T
    return tau / np.linalg.det(F)


def long_term_cauchy(F: np.ndarray, C10: float, D1: float, prony: list[tuple[float, float]]) -> np.ndarray:
    """Fully relaxed state: Neo-Hookean with C10 (1 - sum g_i)."""
    ginf = 1.0 - sum(g for g, _ in prony)
    J = np.linalg.det(F)
    Bb = J ** (-2.0 / 3.0) * F @ F.T
    tau = 2.0 * C10 * ginf * (Bb - np.trace(Bb) / 3.0 * I3) + tau_vol(F, D1)
    return tau / J
