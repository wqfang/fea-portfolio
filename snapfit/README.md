# Project 4: snap-fit design, DOE and surrogate

A cantilever snap-fit hook, the most common latch in moulded device housings,
solved in **CalculiX** with a fully parametric model. The product question is
which hook geometries give the wanted insertion and pull-off forces without
over-straining the root. This project answers it with an automated design of
experiments (DOE) over the geometry and a machine-learning surrogate trained on
it, after the model is verified against beam theory and the snap-fit
design-guide formulas.

Units: mm, N, MPa.

![Model: hook mesh, pin path and the filleted head](figures/model.png)

## Plan

| Step | Content | Reference | Status |
|---|---|---|---|
| 4.1 | Parametric model; verification | Beam theory; wedge (friction) relation; design-guide formulas | Done |
| 4.2 | Automated DOE: space-filling sample of the design parameters, parallel runner, result cache | Repeat runs, failure log | Next |
| 4.3 | Surrogates: Gaussian process, response surface, physics-informed residual over the design-guide formula | Cross-validation, learning curves | Planned |
| 4.4 | Design use: feasible region, sensitivities, FE confirmation of surrogate-picked designs | FE runs at the picked designs | Planned |

## The model (`snapfit.py`)

| Parameter | Baseline | Meaning |
|---|---|---|
| `L` | 15 mm | beam length, root to the retention face |
| `h0`, `taper` | 1.5 mm, 1.0 | root thickness; thickness at the head / at the root |
| `b` | 4 mm | width |
| `Y` | 1 mm | undercut (head height) |
| `alpha`, `alpha_r` | 30, 45 deg | lead (insertion) and retention angles |
| `f` | 0.5 mm | crest length |
| `rc` | 0.2 mm | fillet radius of the two crest corners |
| `mu` | 0.3 | friction coefficient |
| `E`, `nu` | 2400 MPa, 0.38 | polycarbonate |
| `r` | 0.5 mm | radius of the mating edge (the pin) |

- **Geometry and mesh** are generated from these parameters. The beam is
  C3D8I, 6 elements through the thickness and one across the width (it bends
  about z only). The head is C3D8, a transfinite map of its outline, graded
  from 0.02 mm at the fillets to 0.1 mm.
- **Load:** a steel pin (the mating part's edge) moves along the beam, rides
  up the ramp, crosses the crest, drops behind the retention face (step 1),
  then is pulled back off (step 2). Static, NLGEOM, about 5 minutes per design.
- **Contact:** surface-to-surface penalty with Coulomb friction, the pin as
  slave, the head as master (why: see the pitfalls below).
- **Outputs** per design: peak insertion force, peak pull-off (retention)
  force, largest root strain (axial stress / E at the root), and the force,
  strain and head rotation along the whole stroke.

## Step 4.1: verification (`verify.py`)

![Verification](runs/verify/verify.png)

### A. Bending without contact

The hook with no pin, loaded by a vertical force on the section at x = L,
against Euler-Bernoulli bending of the (tapered) cantilever plus Timoshenko
shear.

| Beam | Deflection, FE / theory | Root strain (stress / E), FE / theory | Raw root strain, FE / theory |
|---|---|---|---|
| L = 15, straight | -1.2% | 0.0% | -22.8% |
| L = 15, taper 0.6 | -0.9% | 0.0% | -22.6% |
| L = 8, straight | -2.2% | 0.0% | -23.0% |

The raw strain reads 23% low next to the clamp: the clamped face is fixed in
all directions, so the root section cannot contract sideways (Poisson), and
the same stress gives less axial strain. One element further out the raw
strain matches beam theory. The model therefore reports the **nominal strain,
axial stress / E**, which is also what the design guides limit.

### B. Contact mechanics along the stroke

On a flat face, the ratio of the force resisting the pin's motion to the force
normal to it must follow the wedge relation tan(phi + atan mu), phi the slope
the pin climbs. The slopes come from the FE head rotation theta (4.5 deg at
the peaks): ramp alpha + theta, crest theta, retention face alpha_r - theta.

| Face, direction | mu = 0: formula / FE | mu = 0.3: formula / FE |
|---|---|---|
| Ramp, insertion | 0.631 / 0.630 | 1.147 / 1.145 |
| Crest, insertion | 0.090 / 0.090 | 0.399 / 0.399 |
| Retention face, insertion | -0.928 / -0.924 | -0.492 / -0.489 |
| Ramp, retraction | -0.632 / -0.624 | -0.280 / -0.295 |
| Crest, retraction | -0.090 / 0.013 | 0.204 / 0.192 |
| Retention face, retraction | 0.927 / 0.931 | 1.697 / 1.619 (scatter up to 0.3) |

(Medians over the increments on each face.) Insertion follows the relation to
0.004 on every face, with and without friction. Retraction is noisier: the
crest is off by about 0.1, and the pull-off over the retention face with
friction scatters by up to 0.3 (see the pitfalls).

### C. Peak forces and root strain against the design guide

The design-guide formulas (Bayer; the plastics suppliers' snap-fit guides):

    P = 3 E I Y / l^3,   eps = 1.5 h Y / l^2,   W = P (mu + tan a) / (1 - mu tan a)

with l the lever arm to the corner the pin passes, Y the undercut and a the
face angle. "With FE kinematics" uses the same relations with the deflection
and rotation the FE gives at the peak, and the beam of part A with the head
rigid.

| Quantity (mu = 0.3) | Design guide | With FE kinematics | FE |
|---|---|---|---|
| Insertion force | 1.91 N | 2.06 N | 2.25 N |
| Pull-off force | 3.67 N | 2.45 N | 2.12 N |
| Root strain | 0.852% | 0.906% | 0.853% |

| Quantity (mu = 0) | Design guide | With FE kinematics | FE |
|---|---|---|---|
| Insertion force | 1.04 N | 1.13 N | 1.18 N |
| Pull-off force | 1.98 N | 1.38 N | 1.28 N |
| Root strain | 0.852% | 0.849% | 0.838% |

- **Root strain:** the guide's 1.5 h Y / l^2 is within 2% of the FE.
- **Insertion force:** the FE is 5 to 9% above the guide with FE kinematics;
  that is the contact error at the ramp corner (pitfall 4). The plain guide is
  14 to 17% low because it ignores the head rotation, which steepens the ramp
  from 30 to about 34.5 deg.
- **Pull-off force:** the plain guide over-predicts by 55 to 75%. It assumes
  the full undercut on a sharp 45 deg face; in the FE the pin radius and the
  fillet let the corner deflect only 0.80 to 0.82 mm, and the head rotation
  flattens the face to about 40.5 deg. With those, the guide is within 7 to 14%
  of the FE.

**Accuracy carried into the DOE:** root strain to about 2%, insertion force to
about 10%, pull-off force to about 15%.

### CalculiX contact pitfalls found on the way

1. **Surface-to-surface friction with a `*RIGID BODY` pin stalled before
   contact started.** The pin is a steel ring driven through its inner nodes
   instead (effectively rigid).
2. **Node-to-surface contact chattered** on the hook (pin sinking between
   slave nodes, false penetrations at convex corners) and stalled at first
   contact even on the fine filleted mesh. On a flat block it was exact.
3. **With the pin as master, the contact force is tilted.** CalculiX fixes
   each slave point's projection on the master for a whole increment; on a
   curved master the normal at that point lags by (slide per increment) /
   radius. On a flat test block this is a friction of 0.02 with zero friction
   defined, falling 4x with 4x smaller increments; on the hook it was about
   0.07 and made insertion and retraction disagree by 25% without friction.
   Making the pin the slave (flat faces as master) removes it. The pin then
   needs several elements along its length: with one, its 0.03 x 6 mm faces
   found no contact at all.
4. **Sharp corners:** at a convex master corner the contact keeps acting on
   the face it was on. Fillets (rc = 0.2 mm, which moulded parts have anyway)
   make the response continuous, but about 0.15 mm of lag remains, independent
   of the increment size and the fillet mesh: frictionless, the insertion peak
   is about 10% high.
5. **Pull-off with friction** still shows a sawtooth over the retention face.

### Running it

From `snapfit/` (needs CalculiX 2.23 as `ccx` on the path, and `uv`):

    uv run snapfit.py                        # baseline design, force and strain plot
    uv run snapfit.py --set L=12 alpha=25    # any design
    uv run verify.py                         # step 4.1, about 10 minutes
    uv run sketch_snapfit.py                 # figures/model.png
