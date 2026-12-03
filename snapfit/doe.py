"""Step 4.2: automated design of experiments (DOE) for the snap-fit hook.

Space-filling samples (Latin hypercube, centred-discrepancy optimised) over seven design
variables, run in parallel through snapfit.solve, with a result cache keyed on the design
and mesh (a rerun only solves what is missing) and a failure log.

    SPACE: L, h0, taper, Y, alpha, alpha_r, mu (the rest at the baseline: forces scale with
    E and b, so they are left out)

Every case gets a folder runs/doe/cases/<id>/ (deck, solver output, result.json with the
summary, status and wall time, history.npz with the force, strain and rotation along the
stroke); runs/doe/results.csv collects one row per case, with the textbook design-guide
estimates alongside (features for the physics-informed surrogate of step 4.3).

Usage (from snapfit/):
    uv run doe.py run --set train --n 100 --seed 1 --workers 6
    uv run doe.py run --set test  --n 25  --seed 2 --workers 6
    uv run doe.py table           # rebuild results.csv from the cache
    uv run doe.py plot            # overview figures
    uv run doe.py repeat --k 2    # rerun k cached cases from scratch: are they identical?
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
import threading
import time
import traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from scipy.stats import qmc

import snapfit as sf

DOE = sf.RUN / "doe"
CASES = DOE / "cases"
SPACE = {                       # name: (low, high)
    "L": (10.0, 20.0),          # mm
    "h0": (1.0, 2.0),           # mm
    "taper": (0.5, 1.0),
    "Y": (0.5, 1.5),            # mm
    "alpha": (20.0, 45.0),      # deg
    "alpha_r": (30.0, 60.0),    # deg; mu tan(alpha_r) < 1 over the whole box: no self-locking
    "mu": (0.1, 0.5),
}
OUTPUTS = ("F_insert", "F_retain", "eps_root")
_lock = threading.Lock()


# ----------------------------------------------------------------------------- sampling

def sample(n: int, seed: int) -> list[sf.Design]:
    """n designs, Latin hypercube over SPACE, values rounded to 4 significant figures."""
    lhs = qmc.LatinHypercube(d=len(SPACE), optimization="random-cd", seed=seed)
    lo, hi = (np.array([v[i] for v in SPACE.values()]) for i in (0, 1))
    X = qmc.scale(lhs.random(n), lo, hi)
    return [replace(sf.Design(), **{k: float(f"{x:.4g}") for k, x in zip(SPACE, row)}) for row in X]


def case_id(d: sf.Design, ms: sf.Mesh) -> str:
    key = json.dumps({"design": asdict(d), "mesh": asdict(ms)}, sort_keys=True)
    return hashlib.sha1(key.encode()).hexdigest()[:10]


# ----------------------------------------------------------------------------- running

def run_case(d: sf.Design, ms: sf.Mesh, tag: str, force: bool = False) -> dict:
    """Solve one design unless cached; one retry with 2x finer increments if it fails."""
    cid = case_id(d, ms)
    folder = CASES / cid
    res_file = folder / "result.json"
    if res_file.exists() and not force:
        return json.loads(res_file.read_text())
    if force and folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True, exist_ok=True)
    rec = {"id": cid, "set": tag, "design": asdict(d), "mesh": asdict(ms), "guide": sf.guide(d)}
    t0 = time.time()
    attempts = []
    try:
        sf.head_grid(d, ms)                           # can the geometry be built at all?
    except ValueError as exc:
        rec.update(status="invalid", error=str(exc), wall_s=0.0)
        res_file.write_text(json.dumps(rec, indent=1, default=float))
        return rec
    for k, m in enumerate((ms, replace(ms, n_inc=2 * ms.n_inc))):
        try:
            r = sf.solve(d, m, name="case", folder=folder)
            h = r["history"]
            if not ((h["step"] == 2).any() and (h["step"] == 1).sum() > 10):
                raise RuntimeError("stroke incomplete")
            ok = _complete(folder / "case.sta")
            if not ok:
                raise RuntimeError("retraction did not reach the end")
            np.savez_compressed(folder / "history.npz", **h)
            rec.update(status="ok" if k == 0 else "ok_retry", summary=r["summary"],
                       theta_max_deg=float(np.degrees(np.nanmax(h["theta"]))))
            break
        except Exception as exc:
            attempts.append(f"n_inc={m.n_inc}: {exc}")
            rec.update(status="failed", error=" | ".join(attempts),
                       trace=traceback.format_exc(limit=2), reached=_reached(folder / "case.sta"))
    rec["wall_s"] = time.time() - t0
    res_file.write_text(json.dumps(rec, indent=1, default=float))
    return rec


def _sta_rows(sta: Path) -> list[list[str]]:
    if not sta.exists():
        return []
    return [ln.split() for ln in sta.read_text().splitlines()[2:] if len(ln.split()) == 7]


def _complete(sta: Path) -> bool:
    rows = _sta_rows(sta)
    return bool(rows) and rows[-1][0] == "2" and abs(float(rows[-1][4]) - 2.0) < 1e-6


def _reached(sta: Path) -> float:
    """Total time reached (0 to 2: insertion, then retraction)."""
    rows = _sta_rows(sta)
    return float(rows[-1][4]) if rows else 0.0


def run(designs: list[sf.Design], tag: str, workers: int, ms: sf.Mesh = sf.Mesh()) -> list[dict]:
    DOE.mkdir(parents=True, exist_ok=True)
    todo = [d for d in designs if not (CASES / case_id(d, ms) / "result.json").exists()]
    print(f"{tag}: {len(designs)} designs, {len(designs) - len(todo)} cached, {len(todo)} to run "
          f"on {workers} workers", flush=True)
    out, t0 = [], time.time()
    with ThreadPoolExecutor(workers) as ex:
        futs = {ex.submit(run_case, d, ms, tag): d for d in designs}
        for k, f in enumerate(as_completed(futs), 1):
            rec = f.result()
            out.append(rec)
            s = rec.get("summary", {})
            with _lock:
                print(f"[{k:3d}/{len(designs)}] {rec['id']} {rec['status']:8s} "
                      f"{rec['wall_s']:6.0f} s  F_ins {s.get('F_insert', float('nan')):6.2f}  "
                      f"F_ret {s.get('F_retain', float('nan')):6.2f}  eps {100 * s.get('eps_root', float('nan')):5.2f}%"
                      f"  elapsed {(time.time() - t0) / 60:5.1f} min", flush=True)
    table()
    return out


# ----------------------------------------------------------------------------- results

def records() -> list[dict]:
    return [json.loads(p.read_text()) for p in sorted(CASES.glob("*/result.json"))]


def table() -> Path:
    """One row per cached case: set, status, design variables, FE outputs, guide estimates."""
    rows = []
    for r in records():
        row = {"id": r["id"], "set": r["set"], "status": r["status"], "wall_s": round(r["wall_s"], 1)}
        row.update({k: r["design"][k] for k in SPACE})
        s = dict(r.get("summary", {}))
        hist = CASES / r["id"] / "history.npz"
        if hist.exists():                             # peaks from the history: the current definition
            s.update(sf.peaks(dict(np.load(hist))))
        row.update({k: s.get(k, "") for k in OUTPUTS})
        row.update({f"guide_{k}": r["guide"][k] for k in OUTPUTS})
        row["theta_max_deg"] = r.get("theta_max_deg", "")
        row.update({k: s.get(k, "") for k in ("F_insert_raw", "F_retain_raw")})
        rows.append(row)
    path = DOE / "results.csv"
    if rows:
        with path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    return path


def load(path: Path | None = None) -> list[dict]:
    with (path or DOE / "results.csv").open() as fh:
        return list(csv.DictReader(fh))


def repeat(k: int) -> None:
    """Rerun k cached cases from scratch into a scratch folder and compare the summaries."""
    recs = [r for r in records() if r["status"].startswith("ok")][:k]
    for r in recs:
        d, ms = sf.Design(**r["design"]), sf.Mesh(**r["mesh"])
        folder = DOE / "repeat" / r["id"]
        res = sf.solve(d, ms, name="case", folder=folder)
        a, b = r["summary"], res["summary"]
        print(r["id"], {q: f"{a[q]:.6g} vs {b[q]:.6g}" for q in OUTPUTS})


def plot() -> None:
    import matplotlib
    import matplotlib.ticker
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = load()
    ok = [r for r in rows if r["status"].startswith("ok")]
    names = list(SPACE)
    # 1. the sample: pairwise projections, train and test, failures marked
    n = len(names)
    fig, ax = plt.subplots(n, n, figsize=(13, 13))
    for i, yi in enumerate(names):
        for j, xj in enumerate(names):
            a = ax[i, j]
            if i == j:
                a.hist([float(r[xj]) for r in rows], bins=10, color="0.7")
            else:
                for st, c, mk in (("train", "C0", "o"), ("test", "C1", "s")):
                    sel = [r for r in rows if r["set"] == st and r["status"].startswith("ok")]
                    a.plot([float(r[xj]) for r in sel], [float(r[yi]) for r in sel], mk, ms=2.5, color=c)
                bad = [r for r in rows if not r["status"].startswith("ok")]
                a.plot([float(r[xj]) for r in bad], [float(r[yi]) for r in bad], "x", ms=5, color="C3")
            a.tick_params(labelsize=6)
            if i == n - 1:
                a.set_xlabel(xj, fontsize=8)
            if j == 0:
                a.set_ylabel(yi, fontsize=8)
    fig.suptitle("DOE sample: train (blue), test (orange), failed (red x)", fontsize=10)
    fig.tight_layout()
    fig.savefig(DOE / "sample.png", dpi=110)
    # 2. FE against the textbook design guide
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.3))
    for a, q, unit, sc in zip(ax, OUTPUTS, ("N", "N", "%"), (1, 1, 100)):
        for st, c in (("train", "C0"), ("test", "C1")):
            sel = [r for r in ok if r["set"] == st]
            a.loglog([sc * float(r[f"guide_{q}"]) for r in sel], [sc * float(r[q]) for r in sel], "o",
                     ms=3.5, color=c, label=st)
        v = [sc * float(r[q]) for r in ok] + [sc * float(r[f"guide_{q}"]) for r in ok]
        lim = (0.8 * min(v), 1.25 * max(v))
        a.plot(lim, lim, "k-", lw=0.7)
        a.set_xlim(lim)
        a.set_ylim(lim)
        a.set_xlabel(f"design guide ({unit})")
        a.set_ylabel(f"FE ({unit})")
        a.set_title(q, fontsize=10)
        for axis in (a.xaxis, a.yaxis):
            axis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
            axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        a.grid(alpha=0.3, which="both")
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(DOE / "fe_vs_guide.png", dpi=130)
    print(f"Plots: {DOE / 'sample.png'}, {DOE / 'fe_vs_guide.png'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--set", default="train")
    r.add_argument("--n", type=int, default=100)
    r.add_argument("--seed", type=int, default=1)
    r.add_argument("--workers", type=int, default=6)
    r.add_argument("--first", type=int, default=None, help="only the first k designs of the sample")
    sub.add_parser("table")
    sub.add_parser("plot")
    p = sub.add_parser("repeat")
    p.add_argument("--k", type=int, default=2)
    args = ap.parse_args()
    if args.cmd == "run":
        designs = sample(args.n, args.seed)[:args.first]
        run(designs, args.set, args.workers)
    elif args.cmd == "table":
        print(table())
    elif args.cmd == "plot":
        plot()
    else:
        repeat(args.k)


if __name__ == "__main__":
    main()
