"""Step 4.4: design with the surrogate. Feasible region, sensitivities, FE confirmation.

Requirements (illustrative, for a polycarbonate hook latching a housing):
    insertion force   <= 5 N     at the highest friction, mu = 0.4
    pull-off force    >= 2 N     at the lowest friction,  mu = 0.2
    root strain       <= 1.2 %   at either friction
Friction is not a design choice: it varies with the surfaces, lubrication and wear, so a
design must meet the requirements anywhere in 0.2 <= mu <= 0.4 (the forces grow with mu,
so the extremes are the worst cases).

Surrogate: gp+beam of step 4.3, refitted on all 125 DOE designs. A requirement counts as met
when it holds at 95% one-sided confidence: mean + 1.645 k sd, with the GP's sd scaled by k
so that 95% of the cross-validation errors fall within 1.96 k sd (step 4.3 found the raw
intervals slightly too narrow).

    sensitivities   Sobol indices (first order and total) of each log output over the DOE box
    feasible region share of the box that meets the requirements; design charts (2D slices)
    picks           'compact': the shortest beam that meets the requirements
                    'robust':  the largest worst-case margin
                    'textbook': the largest worst-case margin according to the textbook
                                design guide alone (what designing by the guide would pick)
    confirmation    FE runs of the picks at mu = 0.2 and 0.4 (through the DOE runner and cache)

Usage (from snapfit/):
    uv run design.py              # about 25 minutes: 6 FE runs, then the textbook pick at 2x and 4x
                                  # finer increments (4 runs, the 4x ones about 15 minutes)
    uv run design.py --no-fe      # surrogate part only
"""
from __future__ import annotations

import argparse
import json
import math
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace

import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc
from sklearn.model_selection import KFold

import doe
import snapfit as sf
import surrogate as S

OUT = sf.RUN / "design"
NAMES = list(doe.SPACE)
DESIGN_VARS = NAMES[:-1]                   # all but mu
LO = np.array([v[0] for v in doe.SPACE.values()])
HI = np.array([v[1] for v in doe.SPACE.values()])
REQ = {"F_insert": ("max", 5.0), "F_retain": ("min", 2.0), "eps_root": ("max", 0.012)}
MU = (0.2, 0.4)
Z = 1.645                                  # one-sided 95%
ROUND = {"L": 0.5, "h0": 0.05, "taper": 0.05, "Y": 0.05, "alpha": 1.0, "alpha_r": 1.0}
KIND = "gp+beam"


# ----------------------------------------------------------------------------- surrogate

def _all() -> tuple[np.ndarray, dict, dict]:
    d = S.data()
    X = np.vstack([d["train"]["X"], d["test"]["X"]])
    Y = {q: np.concatenate([d["train"]["Y"][q], d["test"]["Y"][q]]) for q in doe.OUTPUTS}
    B = {k: {q: np.concatenate([d["train"]["base"][k][q], d["test"]["base"][k][q]]) for q in doe.OUTPUTS}
         for k in ("guide", "beam")}
    return X, Y, B


def calibrate(X, Y, B) -> dict:
    """Scale factor k of the GP sd: 95% of the 10-fold CV errors within 1.96 k sd."""
    k = {}
    for q in doe.OUTPUTS:
        z = np.empty(len(X))
        for a, b in KFold(10, shuffle=True, random_state=0).split(X):
            s = S.Surrogate(KIND).fit(X[a], Y[q][a], {t: B[t][q][a] for t in B})
            mu, sd = s.predict(X[b], {t: B[t][q][b] for t in B})
            z[b] = (Y[q][b] - mu) / sd
        k[q] = max(1.0, float(np.percentile(np.abs(z), 95) / 1.96))
    return k


class Model:
    """gp+beam for each output, fitted on all 125 designs; predictions in physical units."""

    def __init__(self):
        X, Y, B = _all()
        self.s = {q: S.Surrogate(KIND).fit(X, Y[q], {t: B[t][q] for t in B}) for q in doe.OUTPUTS}
        self.k = calibrate(X, Y, B)

    def predict(self, V: np.ndarray) -> dict:
        """V: (n, 7) designs in physical units (mu last). Returns {q: (log mean, calibrated sd)}."""
        V = np.atleast_2d(V)
        U = (V - LO) / (HI - LO)
        bg = [sf.beam_guide(replace(sf.Design(), **dict(zip(NAMES, v)))) for v in V]
        out = {}
        for q in doe.OUTPUTS:
            base = {"beam": np.log([g[q] for g in bg]), "guide": np.zeros(len(V))}
            mu, sd = self.s[q].predict(U, base)
            out[q] = (mu, self.k[q] * sd)
        return out


def with_mu(D: np.ndarray, mu: float) -> np.ndarray:
    """Append friction to (n, 6) design-variable rows."""
    D = np.atleast_2d(D)
    return np.hstack([D, np.full((len(D), 1), mu)])


def margins(model: Model, D: np.ndarray, z: float = Z) -> np.ndarray:
    """(n, 3) log margins of the requirements, worst case over mu, at confidence z (z = 0: mean).
    Positive = met."""
    preds = [model.predict(with_mu(D, mu)) for mu in MU]
    m = []
    for q, (sense, lim) in REQ.items():
        if sense == "max":
            m.append(np.min([math.log(lim) - (p[q][0] + z * p[q][1]) for p in preds], axis=0))
        else:
            m.append(np.min([(p[q][0] - z * p[q][1]) - math.log(lim) for p in preds], axis=0))
    return np.array(m).T


def guide_margins(D: np.ndarray) -> np.ndarray:
    """The same margins by the textbook design guide alone (no FE, no uncertainty)."""
    out = []
    for row in np.atleast_2d(D):
        g = {mu: sf.guide(replace(sf.Design(), **dict(zip(NAMES, [*row, mu])))) for mu in MU}
        m = []
        for q, (sense, lim) in REQ.items():
            v = [math.log(g[mu][q]) for mu in MU]
            m.append(math.log(lim) - max(v) if sense == "max" else min(v) - math.log(lim))
        out.append(m)
    return np.array(out)


# ----------------------------------------------------------------------------- sensitivities

def sobol(model: Model, n: int = 2048, seed: int = 0) -> dict:
    """First-order (Saltelli 2010) and total (Jansen) Sobol indices of the log outputs (mean
    prediction) over the whole DOE box, friction included."""
    d = len(NAMES)
    AB = qmc.Sobol(2 * d, seed=seed).random(n)
    A, B = LO + AB[:, :d] * (HI - LO), LO + AB[:, d:] * (HI - LO)
    blocks = [A, B] + [np.where(np.arange(d) == i, B, A) for i in range(d)]
    pred = model.predict(np.vstack(blocks))
    res = {}
    for q in doe.OUTPUTS:
        f = pred[q][0].reshape(d + 2, n)
        fA, fB, fAB = f[0], f[1], f[2:]
        var = np.var(np.concatenate([fA, fB]))
        S1 = np.mean(fB * (fAB - fA), axis=1) / var
        ST = 0.5 * np.mean((fA - fAB) ** 2, axis=1) / var
        res[q] = {"S1": dict(zip(NAMES, S1.round(4).tolist())), "ST": dict(zip(NAMES, ST.round(4).tolist()))}
    return res


# ----------------------------------------------------------------------------- picks

def _x(u):                                  # optimizer works in [0, 1]^6
    return LO[:6] + np.asarray(u) * (HI[:6] - LO[:6])


def _u(x):
    return (np.asarray(x) - LO[:6]) / (HI[:6] - LO[:6])


def pick_compact(model: Model, start: np.ndarray, marg=None) -> np.ndarray:
    """Shortest L with every margin >= 0."""
    marg = marg or (lambda D: margins(model, D)[0])
    res = minimize(lambda u: u[0], _u(start), method="SLSQP", bounds=[(0, 1)] * 6,
                   constraints=[{"type": "ineq", "fun": lambda u: marg(_x(u))}],
                   options={"ftol": 1e-6, "maxiter": 200})
    return _x(res.x)


def pick_robust(model: Model, start: np.ndarray, marg=None) -> np.ndarray:
    """Largest worst-case margin: maximize t subject to every margin >= t."""
    marg = marg or (lambda D: margins(model, D)[0])
    t0 = float(marg(start).min())
    res = minimize(lambda v: -v[6], np.r_[_u(start), t0], method="SLSQP",
                   bounds=[(0, 1)] * 6 + [(None, None)],
                   constraints=[{"type": "ineq", "fun": lambda v: marg(_x(v[:6])) - v[6]}],
                   options={"ftol": 1e-7, "maxiter": 300})
    return _x(res.x[:6])


def rounded(x: np.ndarray) -> np.ndarray:
    """To manufacturable steps, kept inside the DOE box."""
    r = np.array([round(v / ROUND[k]) * ROUND[k] for k, v in zip(DESIGN_VARS, x)])
    return np.clip(r, LO[:6], HI[:6])


# ----------------------------------------------------------------------------- FE

def confirm(picks: dict, workers: int = 6, n_inc: int | None = None) -> dict:
    """FE runs of each pick at both friction extremes, through the DOE runner and its cache
    (n_inc: increments per step, default that of the DOE)."""
    ms = replace(sf.Mesh(), n_inc=n_inc) if n_inc else sf.Mesh()
    jobs = [(name, mu, replace(sf.Design(), **dict(zip(NAMES, [*x, mu])))) for name, x in picks.items() for mu in MU]
    with ThreadPoolExecutor(workers) as ex:
        recs = list(ex.map(lambda j: doe.run_case(j[2], ms, "confirm"), jobs))
    out = {}
    for (name, mu, _), r in zip(jobs, recs):
        s = r.get("summary", {})
        hist = doe.CASES / r["id"] / "history.npz"
        if hist.exists():
            s = {**s, **sf.peaks(dict(np.load(hist)))}
        out.setdefault(name, {})[mu] = {"id": r["id"], "status": r["status"], **{q: s.get(q, np.nan) for q in doe.OUTPUTS}}
        print(f"  FE {name:8s} mu {mu}: {r['status']:8s} F_ins {s.get('F_insert', np.nan):6.3f}  "
              f"F_ret {s.get('F_retain', np.nan):6.3f}  eps {100 * s.get('eps_root', np.nan):5.3f}%", flush=True)
    return out


# ----------------------------------------------------------------------------- plots

def plot_sobol(sob: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.8), sharey=True)
    x = np.arange(len(NAMES))
    tex = [r"$L$", r"$h_0$", r"$h_1/h_0$", r"$Y$", r"$\alpha$", r"$\alpha_r$", r"$\mu$"]
    for a, q in zip(ax, doe.OUTPUTS):
        a.bar(x - 0.18, [sob[q]["S1"][k] for k in NAMES], 0.36, color="C0", label="first order")
        a.bar(x + 0.18, [sob[q]["ST"][k] for k in NAMES], 0.36, color="C1", label="total")
        a.set_xticks(x, tex)
        a.set_title(f"log {S.LABEL[q]}", fontsize=10)
        a.grid(alpha=0.3, axis="y")
    ax[0].set_ylabel("Sobol index")
    ax[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "sobol.png", dpi=130)


def plot_charts(model: Model, picks: dict, n: int = 45) -> None:
    """Design charts: 2D slices through the robust design, requirement boundaries at 95%
    confidence (solid) and at the mean (dotted), feasible region shaded."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    base = picks["robust"]
    pairs = (("L", "h0"), ("Y", "alpha_r"), ("taper", "alpha"))
    unit = {"L": "mm", "h0": "mm", "taper": "", "Y": "mm", "alpha": "deg", "alpha_r": "deg"}
    tex = {"L": r"$L$", "h0": r"$h_0$", "taper": r"$h_1/h_0$", "Y": r"$Y$", "alpha": r"$\alpha$", "alpha_r": r"$\alpha_r$"}
    req_lab = {"F_insert": "insertion 5 N", "F_retain": "pull-off 2 N", "eps_root": "strain 1.2%"}
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for a, (px, py) in zip(ax, pairs):
        i, j = DESIGN_VARS.index(px), DESIGN_VARS.index(py)
        gx, gy = np.linspace(LO[i], HI[i], n), np.linspace(LO[j], HI[j], n)
        GX, GY = np.meshgrid(gx, gy)
        D = np.tile(base, (n * n, 1))
        D[:, i], D[:, j] = GX.ravel(), GY.ravel()
        m95, m0 = margins(model, D).reshape(n, n, 3), margins(model, D, z=0.0).reshape(n, n, 3)
        a.contourf(GX, GY, (m95.min(axis=2) >= 0).astype(float), levels=[0.5, 1.5], colors=["#cfe8cf"])
        for c, (q, col) in enumerate(zip(doe.OUTPUTS, ("C0", "C3", "C1"))):
            cs = a.contour(GX, GY, m95[:, :, c], levels=[0], colors=col, linewidths=1.6)
            a.contour(GX, GY, m0[:, :, c], levels=[0], colors=col, linewidths=0.8, linestyles=":")
            a.plot([], [], color=col, label=req_lab[q])
        p = picks["robust"]                   # the other picks do not lie in these slices
        a.plot(p[i], p[j], "*", ms=13, color="k", label="robust design", clip_on=False, zorder=8)
        a.set_xlabel(f"{tex[px]} ({unit[px]})" if unit[px] else tex[px])
        a.set_ylabel(f"{tex[py]} ({unit[py]})" if unit[py] else tex[py])
        a.set_title(f"slice through the robust design: {tex[px]}, {tex[py]} varied", fontsize=9)
        a.grid(alpha=0.25)
    ax[0].legend(fontsize=7.5, loc="lower right")
    fig.suptitle("Design charts: green = meets all three requirements at 95% confidence for any "
                 r"$\mu$ in [0.2, 0.4]; solid lines 95% confidence, dotted the mean prediction", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "design_charts.png", dpi=130)


def plot_confirm(pred: dict, fe: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.0))
    names = list(pred)
    for a, q in zip(ax, doe.OUTPUTS):
        sc = 100 if q == "eps_root" else 1
        sense, lim = REQ[q]
        for k, name in enumerate(names):
            for dm, mu, col in ((-0.12, 0.2, "C0"), (0.12, 0.4, "C3")):
                m, sd = pred[name][mu][q]
                lo_, hi_ = sc * math.exp(m - 1.96 * sd), sc * math.exp(m + 1.96 * sd)
                a.errorbar(k + dm, sc * math.exp(m), yerr=[[sc * math.exp(m) - lo_], [hi_ - sc * math.exp(m)]],
                           fmt="o", mfc="none", color=col, capsize=3, ms=6,
                           label=f"surrogate, $\\mu$ = {mu}" if k == 0 else None)
                a.plot(k + dm, sc * fe[name][mu][q], "x", color=col, ms=9, mew=2,
                       label=f"FE, $\\mu$ = {mu}" if k == 0 else None)
        a.axhline(sc * lim, color="k", lw=1, ls="--", label="requirement")
        a.set_xticks(range(len(names)), names)
        a.set_title(S.LABEL[q] + (" (%)" if q == "eps_root" else " (N)"), fontsize=10)
        a.grid(alpha=0.3, axis="y")
    ax[0].legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(OUT / "confirmation.png", dpi=130)


# ----------------------------------------------------------------------------- main

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-fe", action="store_true")
    ap.add_argument("--refine", nargs="*", default=["textbook"],
                    help="picks to rerun with 2x and 4x finer increments (pull-off convergence)")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    model = Model()
    print("GP sd calibration factors:", {q: round(v, 2) for q, v in model.k.items()})

    sob = sobol(model)
    print("\nSobol indices of the log outputs (first order / total):")
    for q in doe.OUTPUTS:
        print(f"  {q:9s} " + "  ".join(f"{k} {sob[q]['S1'][k]:.3f}/{sob[q]['ST'][k]:.3f}" for k in NAMES))

    # feasible region over the six design variables
    C = LO[:6] + qmc.Sobol(6, seed=1).random(4096) * (HI[:6] - LO[:6])
    m95, m0, mg = margins(model, C), margins(model, C, z=0.0), guide_margins(C)
    feas, feas0, feasg = (m95.min(axis=1) >= 0), (m0.min(axis=1) >= 0), (mg.min(axis=1) >= 0)
    share = {"surrogate_95": float(feas.mean()), "surrogate_mean": float(feas0.mean()), "guide": float(feasg.mean()),
             "guide_feasible_but_not_surrogate_mean": float((feasg & ~feas0).mean()),
             "surrogate_mean_feasible_but_not_guide": float((feas0 & ~feasg).mean())}
    print("\nShare of the box meeting all requirements:", {k: f"{100 * v:.1f}%" for k, v in share.items()})
    active = {q: float(np.mean(np.argmin(m95, axis=1) == c)) for c, q in enumerate(doe.OUTPUTS)}
    print("Binding requirement over the box:", {q: f"{100 * v:.0f}%" for q, v in active.items()})

    # picks
    start_c = C[feas][np.argmin(C[feas][:, 0])]
    start_r = C[np.argmax(m95.min(axis=1))]
    start_g = C[np.argmax(mg.min(axis=1))]
    raw = {"compact": pick_compact(model, start_c), "robust": pick_robust(model, start_r),
           "textbook": pick_robust(model, start_g, marg=lambda D: guide_margins(D)[0])}
    picks = {k: rounded(v) for k, v in raw.items()}
    pred = {name: {mu: {q: (float(a[0]), float(b[0])) for q, (a, b) in model.predict(with_mu(x, mu)).items()}
                   for mu in MU} for name, x in picks.items()}
    print("\nPicks (rounded to manufacturable steps):")
    for name, x in picks.items():
        mm = margins(model, x)[0]
        print(f"  {name:8s} " + " ".join(f"{k} {v:g}" for k, v in zip(DESIGN_VARS, x))
              + f"   margins at 95%: " + " ".join(f"{100 * (math.exp(v) - 1):+.1f}%" for v in mm)
              + f"   guide margins: " + " ".join(f"{100 * (math.exp(v) - 1):+.1f}%" for v in guide_margins(x)[0]))
        for mu in MU:
            p = pred[name][mu]
            print(f"      mu {mu}: F_ins {math.exp(p['F_insert'][0]):.3f}  F_ret {math.exp(p['F_retain'][0]):.3f}  "
                  f"eps {100 * math.exp(p['eps_root'][0]):.3f}%   (95% sd: "
                  + " ".join(f"{100 * p[q][1]:.1f}%" for q in doe.OUTPUTS) + ")")

    plot_sobol(sob)
    plot_charts(model, picks)
    report = {"requirements": {q: {"sense": s, "limit": v} for q, (s, v) in REQ.items()}, "mu": MU,
              "sd_factor": model.k, "sobol": sob, "feasible_share": share, "binding": active,
              "picks": {k: dict(zip(DESIGN_VARS, v.tolist())) for k, v in picks.items()}, "predicted": pred}
    if not args.no_fe:
        print("\nFE confirmation (6 runs in parallel, about 6 minutes):")
        fe = confirm(picks)
        report["fe"] = fe
        print("\nFE against the surrogate (error of the surrogate mean; z = error / calibrated sd):")
        for name in picks:
            for mu in MU:
                row = []
                for q in doe.OUTPUTS:
                    m, sd = pred[name][mu][q]
                    e = m - math.log(fe[name][mu][q])
                    row.append(f"{q} {100 * (math.exp(e) - 1):+5.1f}% (z {e / sd:+.1f})")
                print(f"  {name:8s} mu {mu}: " + "  ".join(row))
        plot_confirm(pred, fe)
        if args.refine:
            print("\nIncrement study (peak forces against increments per step):")
            ref = {sf.Mesh().n_inc: {n: fe[n] for n in args.refine}}
            for k in (2, 4):
                n_inc = k * sf.Mesh().n_inc
                ref[n_inc] = confirm({n: picks[n] for n in args.refine}, workers=4, n_inc=n_inc)
            report["increments"] = {str(k): v for k, v in ref.items()}
    (OUT / "design.json").write_text(json.dumps(report, indent=1, default=float))
    print(f"\nOutputs in {OUT}")


if __name__ == "__main__":
    main()
