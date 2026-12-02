"""Step 3.3 mesh check: plate stiffness of the cover-glass model for one mesh parameter
changed at a time (glass layers, in-plane grading, adhesive layers and element type).

Each variant is a 0.2 mm static push of the rigid ball patch (linear range); the result is
the stiffness F / d. Writes runs/cover_glass/meshcheck/ and prints a table.

    uv run mesh_check.py            # ~25 min on 4 processes
"""
from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor

import cover_glass as cg
from fea_common import run_ccx

V = {  # name: core size h0, growth ratio, max size, glass layers, adhesive layers, adhesive element
    "level 1 (reference)":            (0.10, 1.25, 3.0, 4, 1, "C3D8I"),
    "6 glass layers":                 (0.10, 1.25, 3.0, 6, 1, "C3D8I"),
    "core 0.05 mm":                   (0.05, 1.25, 3.0, 4, 1, "C3D8I"),
    "growth 1.18, max 2 mm":          (0.10, 1.18, 2.0, 4, 1, "C3D8I"),
    "level 2 in plane":               (0.05, 1.18, 2.0, 4, 1, "C3D8I"),
    "adhesive C3D8I, 2 layers":       (0.10, 1.25, 3.0, 4, 2, "C3D8I"),
    "adhesive C3D8I, 4 layers":       (0.10, 1.25, 3.0, 4, 4, "C3D8I"),
    "adhesive C3D8, 2 layers":        (0.10, 1.25, 3.0, 4, 2, "C3D8"),
    "adhesive C3D8, 4 layers":        (0.10, 1.25, 3.0, 4, 4, "C3D8"),
    "level 2, C3D8I adhesive":        (0.05, 1.18, 2.0, 6, 2, "C3D8I"),
    "level 2, C3D8 adhesive":         (0.05, 1.18, 2.0, 6, 2, "C3D8"),
}
OUT = cg.RUN / "meshcheck"


def one(k: int) -> tuple[str, int, float]:
    name = list(V)[k]
    h0, r, hm, nz, nza, ea = V[name]
    cg.LEVELS[100 + k] = dict(h0=h0, ratio=r, hmax=hm, nz=nz, nza=nza)
    m = cg.build(100 + k, "C3D8I")
    m["etype_adh"] = ea
    job = OUT / f"check{k:02d}.inp"
    job.write_text(cg.deck(m, "static", d_max=0.2))
    run_ccx(job, vtu=False)
    h = cg.histories(job)
    return name, m["n_nodes"], float(h["F"][-1] / h["d_ball"][-1])


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
        for name, nn, k in ex.map(one, range(len(V))):
            print(f"{name:28s} nodes {nn:6d}  stiffness {k:6.2f} N/mm", flush=True)
