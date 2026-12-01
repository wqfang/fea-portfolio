"""Reference implementation of finite-strain Neo-Hookean viscoelasticity (Prony series).

Continuum model: the Abaqus finite-strain viscoelasticity formulation, relaxation in
shear only:
    tau(t) = tau_vol(J) + tau0_D - dev[Fbar (sum_i h_i) Fbar^T]
    h_i(t) = int_0^t (g_i / tau_i) exp(-(t - s) / tau_i) S0(s) ds
    S0     = Fbar^-1 tau0_D Fbar^-T = 2 C10 [I - I1bar / 3 Cbar^(-1)]
with Fbar = J^(-1/3) F, tau0_D = 2 C10 dev(Bbar) and tau_vol = (2/D1) J (J - 1) I.
history_exact() can also evaluate the textbook Simo (1987) form, F h F^T with
h built from the PK2 stress J^(-2/3) S0 and no dev[] (dev=False, isochoric=False),
and the two mixed variants; tests/abaqus_formulation_check.py uses them. C10 is the instantaneous constant; the long-term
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
    """Instantaneous deviatoric Kirchhoff stress pulled back with Fbar = J^(-1/3) F."""
    J = np.linalg.det(F)
    Cb = J ** (-2.0 / 3.0) * F.T @ F
    return 2.0 * C10 * (I3 - np.trace(Cb) / 3.0 * np.linalg.inv(Cb))


def dev(T: np.ndarray) -> np.ndarray:
    return T - np.trace(T) / 3.0 * I3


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
    Returns Kirchhoff tau, new h, new S0, and the pieces for the tangent
    (A, T = Fbar H Fbar^T).
    """
    S0 = s0_iso(F, C10)
    coef = coefficients(dt, prony)
    H = sum(e * hi + b * S0n for (e, a, b), hi in zip(coef, h))
    h_new = np.array([e * hi + b * S0n + a * S0 for (e, a, b), hi in zip(coef, h)])
    A = sum(a for _, a, _ in coef)
    Fb = np.linalg.det(F) ** (-1.0 / 3.0) * F
    T = Fb @ H @ Fb.T
    tau = tau_vol(F, D1) + (1.0 - A) * Fb @ S0 @ Fb.T - dev(T)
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
            geo = (0.5 * (d[i, k] * T[j, l] + T[i, k] * d[j, l] + d[i, l] * T[j, k] + T[i, l] * d[j, k])
                   - 2.0 / 3.0 * (T[i, j] * d[k, l] + d[i, j] * T[k, l])
                   + 2.0 / 9.0 * np.trace(T) * d[i, j] * d[k, l])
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
                  breaks: list[float] = (), dev_proj: bool = True, isochoric: bool = True) -> np.ndarray:
    """Cauchy stress at time t for a prescribed history F(s), from the hereditary
    integral by adaptive quadrature (independent of the incremental algorithm).

    dev_proj, isochoric: True, True is the Abaqus form used by the UMAT; False, False is
    the textbook Simo form tau0_D - F [int k(t-s) J(s)^(-2/3) S0(s) ds] F^T.
    """
    F = Ffun(t)
    J = np.linalg.det(F)
    H = np.zeros((3, 3))
    pts = [b for b in breaks if 0.0 < b < t]
    w = (lambda s: 1.0) if isochoric else (lambda s: np.linalg.det(Ffun(s)) ** (-2.0 / 3.0))
    for g, tr in prony:
        val, _ = quad_vec(lambda s: (g / tr) * np.exp(-(t - s) / tr) * w(s) * s0_iso(Ffun(s), C10),
                          0.0, t, points=pts or None, epsabs=1e-13, epsrel=1e-12, limit=400)
        H += val
    G = J ** (-1.0 / 3.0) * F if isochoric else F
    T = G @ H @ G.T
    Fb = J ** (-1.0 / 3.0) * F
    tau = tau_vol(F, D1) + Fb @ s0_iso(F, C10) @ Fb.T - (dev(T) if dev_proj else T)
    return tau / J


def long_term_cauchy(F: np.ndarray, C10: float, D1: float, prony: list[tuple[float, float]]) -> np.ndarray:
    """Fully relaxed state: Neo-Hookean with C10 (1 - sum g_i)."""
    ginf = 1.0 - sum(g for g, _ in prony)
    J = np.linalg.det(F)
    Bb = J ** (-2.0 / 3.0) * F @ F.T
    tau = 2.0 * C10 * ginf * (Bb - np.trace(Bb) / 3.0 * I3) + tau_vol(F, D1)
    return tau / J
