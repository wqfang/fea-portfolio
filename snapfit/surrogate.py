"""Step 4.3: surrogates of the snap-fit FE model, trained on the DOE of step 4.2.

Each output (peak insertion force, peak pull-off force, root strain) is modelled in log
space: the outputs span two orders of magnitude and the error that matters is relative.
Inputs are the seven design variables scaled to [0, 1] over the DOE box.

    guide       the textbook design-guide formula, no fitting (baseline)
    beam        the design guide with the actual beam (snapfit.beam_guide): tapered-beam
                stiffness and the head rotation it gives; closed form, no fitting
    rsm         quadratic response surface (36 terms, ridge-regularized by cross-validation)
    gp          Gaussian process: anisotropic Matern 5/2 kernel plus a white-noise term
    gp+guide    physics-informed: Gaussian process of log(FE / guide)
    rsm+beam    physics-informed: quadratic response surface of log(FE / beam)
    gp+beam     physics-informed: Gaussian process of log(FE / beam)

Checks: the 25 held-out test designs, 10-fold cross-validation on the 100 training
designs, learning curves (test error against the number of training designs), and the
calibration of the Gaussian-process uncertainty.

Usage (from snapfit/):
    uv run surrogate.py            # about 3 minutes; runs/surrogate/
"""
from __future__ import annotations

import json
import warnings
from dataclasses import replace

import numpy as np
from sklearn.exceptions import ConvergenceWarning
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import PolynomialFeatures, StandardScaler

import doe
import snapfit as sf

OUT = sf.RUN / "surrogate"
MODELS = ("guide", "beam", "rsm", "gp", "gp+guide", "rsm+beam", "gp+beam")
LABEL = {"F_insert": "insertion force", "F_retain": "pull-off force", "eps_root": "root strain"}
warnings.filterwarnings("ignore", category=ConvergenceWarning)


# ----------------------------------------------------------------------------- data

def data() -> dict:
    """Design matrix scaled to [0, 1], log FE outputs, log guide and beam estimates, by set."""
    rows = [r for r in doe.load() if r["status"].startswith("ok")]
    lo = np.array([v[0] for v in doe.SPACE.values()])
    hi = np.array([v[1] for v in doe.SPACE.values()])
    out = {}
    for st in ("train", "test"):
        sel = [r for r in rows if r["set"] == st]
        X = (np.array([[float(r[k]) for k in doe.SPACE] for r in sel]) - lo) / (hi - lo)
        Y = {q: np.log([float(r[q]) for r in sel]) for q in doe.OUTPUTS}
        G = {q: np.log([float(r[f"guide_{q}"]) for r in sel]) for q in doe.OUTPUTS}
        bg = [sf.beam_guide(replace(sf.Design(), **{k: float(r[k]) for k in doe.SPACE})) for r in sel]
        B = {q: np.log([b[q] for b in bg]) for q in doe.OUTPUTS}
        out[st] = {"X": X, "Y": Y, "base": {"guide": G, "beam": B}, "id": [r["id"] for r in sel]}
    return out


# ----------------------------------------------------------------------------- models

def _gp() -> GaussianProcessRegressor:
    d = len(doe.SPACE)
    kernel = (ConstantKernel(1.0, (1e-3, 1e3)) * Matern(np.ones(d), (1e-2, 1e2), nu=2.5)
              + WhiteKernel(1e-4, (1e-8, 1e-1)))
    return GaussianProcessRegressor(kernel, normalize_y=True, n_restarts_optimizer=4, random_state=0)


def _rsm():
    return make_pipeline(PolynomialFeatures(2), StandardScaler(), RidgeCV(np.logspace(-6, 2, 25)))


def base_of(kind: str) -> str | None:
    """The physics estimate a model works on: 'guide', 'beam' or None (purely data-driven)."""
    return kind if kind in ("guide", "beam") else (kind.split("+")[1] if "+" in kind else None)


class Surrogate:
    """One model of one output in log space: physics estimate (if any) + fitted correction.
    fit/predict take the split's dict of log physics estimates of this output, {"guide": .., "beam": ..}."""

    def __init__(self, kind: str):
        self.kind, self.base = kind, base_of(kind)
        reg = kind.split("+")[0]
        self.m = _rsm() if reg == "rsm" else _gp() if reg == "gp" else None

    def _b(self, base: dict, n: int):
        return base[self.base] if self.base else np.zeros(n)

    def fit(self, X, y, base: dict):
        if self.m is not None:
            self.m.fit(X, y - self._b(base, len(y)))
        return self

    def predict(self, X, base: dict):
        """Mean and standard deviation of the log output (std nan where not available)."""
        b = self._b(base, len(X))
        if self.m is None:
            return b.copy(), np.full(len(X), np.nan)
        if self.kind.startswith("gp"):
            mu, sd = self.m.predict(X, return_std=True)
        else:
            mu, sd = self.m.predict(X), np.full(len(X), np.nan)
        return mu + b, sd

    def noise(self) -> float:
        """GP only: the fitted white-noise standard deviation, in log units (~ relative)."""
        if not self.kind.startswith("gp"):
            return np.nan
        k = self.m.kernel_
        return float(np.sqrt(k.k2.noise_level) * self.m._y_train_std)

    def lengths(self) -> np.ndarray:
        """GP only: the fitted length scales (in units of the DOE range)."""
        return np.asarray(self.m.kernel_.k1.k2.length_scale)


def fit(q: str, kind: str, d: dict | None = None) -> Surrogate:
    """Train one model of output q on all training designs (for use in step 4.4)."""
    d = d or data()
    t = d["train"]
    return Surrogate(kind).fit(t["X"], t["Y"][q], _base(t, q))


def _base(split: dict, q: str, idx=slice(None)) -> dict:
    return {k: v[q][idx] for k, v in split["base"].items()}


# ----------------------------------------------------------------------------- metrics

def metrics(y, mu, sd=None) -> dict:
    """Relative errors of the prediction exp(mu) against the FE value exp(y)."""
    rel = np.exp(mu - y) - 1
    r2 = 1 - np.sum((mu - y) ** 2) / np.sum((y - y.mean()) ** 2)
    m = {"rms_pct": 100 * float(np.sqrt(np.mean(rel ** 2))), "median_pct": 100 * float(np.median(np.abs(rel))),
         "max_pct": 100 * float(np.max(np.abs(rel))),
         "r2_log": float(r2)}
    if sd is not None and np.isfinite(sd).all():
        z = (y - mu) / sd
        m["within_2sd"] = float(np.mean(np.abs(z) < 1.96))
    return m


def evaluate(d: dict) -> dict:
    tr, te = d["train"], d["test"]
    res = {"test": {}, "cv": {}, "fitted": {}}
    for q in doe.OUTPUTS:
        res["test"][q], res["cv"][q], res["fitted"][q] = {}, {}, {}
        for kind in MODELS:
            s = Surrogate(kind).fit(tr["X"], tr["Y"][q], _base(tr, q))
            mu, sd = s.predict(te["X"], _base(te, q))
            res["test"][q][kind] = metrics(te["Y"][q], mu, sd) | {"pred": mu.tolist(), "sd": sd.tolist()}
            if kind.startswith("gp"):
                res["fitted"][q][kind] = {"noise_pct": 100 * s.noise(),
                                          "length_scales": dict(zip(doe.SPACE, s.lengths().round(3).tolist()))}
            # 10-fold cross-validation on the training set
            mu_cv, sd_cv = np.empty(len(tr["X"])), np.empty(len(tr["X"]))
            for a, b in KFold(10, shuffle=True, random_state=0).split(tr["X"]):
                s = Surrogate(kind).fit(tr["X"][a], tr["Y"][q][a], _base(tr, q, a))
                mu_cv[b], sd_cv[b] = s.predict(tr["X"][b], _base(tr, q, b))
            res["cv"][q][kind] = metrics(tr["Y"][q], mu_cv, sd_cv)
    return res


def learning_curves(d: dict, sizes=(10, 15, 20, 30, 40, 60, 80, 100), reps: int = 10) -> dict:
    """Test-set RMS error against the number of training designs (random subsets)."""
    tr, te = d["train"], d["test"]
    rng = np.random.default_rng(0)
    out = {q: {k: [] for k in MODELS} for q in doe.OUTPUTS}
    for n in sizes:
        subsets = [np.arange(len(tr["X"]))] if n >= len(tr["X"]) else \
            [rng.choice(len(tr["X"]), n, replace=False) for _ in range(reps)]
        for q in doe.OUTPUTS:
            for kind in MODELS:
                errs = []
                for idx in subsets:
                    s = Surrogate(kind).fit(tr["X"][idx], tr["Y"][q][idx], _base(tr, q, idx))
                    errs.append(metrics(te["Y"][q], s.predict(te["X"], _base(te, q))[0])["rms_pct"])
                out[q][kind].append([n, float(np.median(errs)), float(np.percentile(errs, 25)),
                                     float(np.percentile(errs, 75))])
        print(f"  learning curve: n = {n} done", flush=True)
    return out


# ----------------------------------------------------------------------------- report

def report(res: dict, lc: dict) -> None:
    for part, title in (("test", "25 test designs"), ("cv", "10-fold cross-validation, 100 training designs")):
        print(f"\n{title}: RMS / median / max relative error (%), R^2 of log, GP: share within 1.96 sd")
        for q in doe.OUTPUTS:
            print(f"  {q}")
            for kind in MODELS:
                m = res[part][q][kind]
                cov = f"  within 2 sd {100 * m['within_2sd']:4.0f}%" if "within_2sd" in m else ""
                print(f"    {kind:10s} {m['rms_pct']:7.2f} {m['median_pct']:6.2f} {m['max_pct']:7.1f}   R2 {m['r2_log']:.4f}{cov}")
    print("\nGP fit: noise sd (%) and length scales (fraction of the DOE range; large = irrelevant)")
    for q in doe.OUTPUTS:
        for kind, f in res["fitted"][q].items():
            ls = " ".join(f"{k} {v:.2g}" for k, v in f["length_scales"].items())
            print(f"  {q:9s} {kind:9s} noise {f['noise_pct']:5.2f}%   {ls}")


def plot(d: dict, res: dict, lc: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FormatStrFormatter, NullFormatter
    te = d["test"]
    sc = {"F_insert": (1, "N"), "F_retain": (1, "N"), "eps_root": (100, "%")}
    col = {"guide": "0.55", "beam": "0.2", "rsm": "C0", "gp": "C2", "gp+guide": "C1", "rsm+beam": "C4", "gp+beam": "C3"}
    # parity on the test set: guide, beam, gp, gp+beam
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))
    for a, q in zip(ax, doe.OUTPUTS):
        k, unit = sc[q]
        fe = k * np.exp(te["Y"][q])
        for kind, mk in (("guide", "s"), ("beam", "^"), ("gp", "o"), ("gp+beam", "D")):
            r = res["test"][q][kind]
            mu, sd = np.array(r["pred"]), np.array(r["sd"])
            pr = k * np.exp(mu)
            lab = f"{kind}: RMS {r['rms_pct']:.1f}%"
            if np.isfinite(sd).all():
                a.errorbar(fe, pr, yerr=[pr - k * np.exp(mu - 1.96 * sd), k * np.exp(mu + 1.96 * sd) - pr],
                           fmt=mk, ms=4, color=col[kind], ecolor=col[kind], elinewidth=0.6, alpha=0.85, label=lab)
            else:
                a.plot(fe, pr, mk, ms=4, color=col[kind], mfc="none", label=lab)
        lim = (0.7 * fe.min(), 1.4 * max(fe.max(), k * np.exp(np.array(res["test"][q]["guide"]["pred"])).max()))
        a.plot(lim, lim, "k-", lw=0.7)
        a.set(xscale="log", yscale="log", xlim=lim, ylim=lim, xlabel=f"FE ({unit})", ylabel=f"prediction ({unit})")
        for axis in (a.xaxis, a.yaxis):
            axis.set_major_formatter(FormatStrFormatter("%g"))
            axis.set_minor_formatter(NullFormatter())
        a.set_title(f"{LABEL[q]}, 25 test designs (bars: GP 95%)", fontsize=10)
        a.grid(alpha=0.3, which="both")
        a.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "parity.png", dpi=130)
    # learning curves
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    for a, q in zip(ax, doe.OUTPUTS):
        for kind in MODELS:
            arr = np.array(lc[q][kind])
            a.plot(arr[:, 0], arr[:, 1], "o-", ms=3.5, color=col[kind], label=kind)
            a.fill_between(arr[:, 0], arr[:, 2], arr[:, 3], color=col[kind], alpha=0.12, lw=0)
        a.set(xscale="log", yscale="log", xlabel="training designs", ylabel="test RMS error (%)")
        a.set_xticks([10, 20, 40, 100])
        for axis in (a.xaxis, a.yaxis):
            axis.set_major_formatter(FormatStrFormatter("%g"))
        a.set_title(LABEL[q], fontsize=10)
        a.grid(alpha=0.3, which="both")
        a.legend(fontsize=8)
    fig.suptitle("Learning curves: median of 10 random training subsets (band: quartiles)", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "learning_curves.png", dpi=130)
    print(f"\nPlots: {OUT / 'parity.png'}, {OUT / 'learning_curves.png'}")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d = data()
    print(f"train {len(d['train']['X'])}, test {len(d['test']['X'])} designs")
    res = evaluate(d)
    lc = learning_curves(d)
    report(res, lc)
    (OUT / "metrics.json").write_text(json.dumps({"test": {q: {k: {kk: vv for kk, vv in v.items() if kk not in ("pred", "sd")}
                                                                for k, v in m.items()} for q, m in res["test"].items()},
                                                   "cv": res["cv"], "gp": res["fitted"], "learning_curves": lc}, indent=1))
    plot(d, res, lc)


if __name__ == "__main__":
    main()
