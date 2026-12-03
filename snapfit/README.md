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
| 4.2 | Automated DOE: space-filling sample of the design parameters, parallel runner, result cache | Repeat runs, failure log | Done |
| 4.3 | Surrogates: Gaussian process, response surface, physics-informed residual over the design-guide formula | Cross-validation, learning curves | Next |
| 4.4 | Design use: feasible region, sensitivities, FE confirmation of surrogate-picked designs | FE runs at the picked designs | Planned |

## The model (`snapfit.py`)

| Parameter | Code | Baseline | Meaning |
|---|---|---|---|
| $L$ | `L` | 15 mm | beam length, root to the retention face |
| $h_0$, $h_1/h_0$ | `h0`, `taper` | 1.5 mm, 1.0 | root thickness; thickness at the head / at the root |
| $b$ | `b` | 4 mm | width |
| $Y$ | `Y` | 1 mm | undercut (head height) |
| $\alpha$, $\alpha_r$ | `alpha`, `alpha_r` | 30, 45 deg | lead (insertion) and retention angles |
| $f$ | `f` | 0.5 mm | crest length |
| $r_c$ | `rc` | 0.2 mm | fillet radius of the two crest corners |
| $\mu$ | `mu` | 0.3 | friction coefficient |
| $E$, $\nu$ | `E`, `nu` | 2400 MPa, 0.38 | polycarbonate |
| $r$ | `r` | 0.5 mm | radius of the mating edge (the pin) |

- **Geometry and mesh** are generated from these parameters. The beam is
  C3D8I, 6 elements through the thickness and one across the width (it bends
  about $z$ only). The head is C3D8, a transfinite map of its outline, graded
  from 0.02 mm at the fillets to 0.1 mm.
- **Load:** a steel pin (the mating part's edge) moves along the beam, rides
  up the ramp, crosses the crest, drops behind the retention face (step 1),
  then is pulled back off (step 2). Static, NLGEOM, about 5 minutes per design.
- **Contact:** surface-to-surface penalty with Coulomb friction, the pin as
  slave, the head as master (why: see the pitfalls below).
- **Outputs** per design: peak insertion force, peak pull-off (retention)
  force, largest root strain (axial stress $\sigma_{xx}/E$ at the root), and the force,
  strain and head rotation along the whole stroke.

## Step 4.1: verification (`verify.py`)

![Verification](runs/verify/verify.png)

### A. Bending without contact

The hook with no pin, loaded by a vertical force on the section at $x = L$,
against Euler-Bernoulli bending of the (tapered) cantilever plus Timoshenko
shear.

| Beam | Deflection, FE / theory | Root strain ($\sigma_{xx}/E$), FE / theory | Raw root strain, FE / theory |
|---|---|---|---|
| $L = 15$, straight | -1.2% | 0.0% | -22.8% |
| $L = 15$, $h_1/h_0 = 0.6$ | -0.9% | 0.0% | -22.6% |
| $L = 8$, straight | -2.2% | 0.0% | -23.0% |

The raw strain reads 23% low next to the clamp: the clamped face is fixed in
all directions, so the root section cannot contract sideways (Poisson), and
the same stress gives less axial strain. One element further out the raw
strain matches beam theory. The model therefore reports the **nominal strain,
axial stress $\sigma_{xx}/E$**, which is also what the design guides limit.

### B. Contact mechanics along the stroke

On a flat face, the ratio of the force resisting the pin's motion to the force
normal to it must follow the wedge relation $\tan(\varphi + \arctan\mu)$, $\varphi$ the slope
the pin climbs. The slopes come from the FE head rotation $\theta$ (4.5 deg at
the peaks): ramp $\alpha + \theta$, crest $\theta$, retention face $\alpha_r - \theta$.

| Face, direction | $\mu = 0$: formula / FE | $\mu = 0.3$: formula / FE |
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

```math
P = \frac{3EIY}{l^3}, \qquad \varepsilon = \frac{1.5\,hY}{l^2}, \qquad W = P\,\frac{\mu + \tan a}{1 - \mu\tan a}
```

with $P$ the force normal to the beam, $W$ the force along the stroke, $l$ the lever arm to the corner the pin passes, $Y$ the undercut and $a$ the
face angle. "With FE kinematics" uses the same relations with the deflection
and rotation the FE gives at the peak, and the beam of part A with the head
rigid.

| Quantity ($\mu = 0.3$) | Design guide | With FE kinematics | FE |
|---|---|---|---|
| Insertion force | 1.91 N | 2.03 N | 2.23 N |
| Pull-off force | 3.67 N | 2.41 N | 2.09 N |
| Root strain | 0.852% | 0.906% | 0.853% |

| Quantity ($\mu = 0$) | Design guide | With FE kinematics | FE |
|---|---|---|---|
| Insertion force | 1.04 N | 1.12 N | 1.17 N |
| Pull-off force | 1.98 N | 1.36 N | 1.26 N |
| Root strain | 0.852% | 0.849% | 0.838% |

(FE peaks as defined in step 4.2: robust to one-increment contact spikes.)

- **Root strain:** the guide's $\varepsilon = 1.5hY/l^2$ is within 2% of the FE.
- **Insertion force:** the FE is 5 to 10% above the guide with FE kinematics;
  that is the contact error at the ramp corner (pitfall 4). The plain guide is
  12 to 17% low because it ignores the head rotation, which steepens the ramp
  from 30 to about 34.5 deg.
- **Pull-off force:** the plain guide over-predicts by 55 to 75%. It assumes
  the full undercut on a sharp 45 deg face; in the FE the pin radius and the
  fillet let the corner deflect only 0.79 to 0.81 mm, and the head rotation
  flattens the face to about 40.5 deg. With those, the guide is within 7 to 15%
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
   the face it was on. Fillets ($r_c = 0.2$ mm, which moulded parts have anyway)
   make the response continuous, but about 0.15 mm of lag remains, independent
   of the increment size and the fillet mesh: frictionless, the insertion peak
   is about 10% high. In some designs the pin also catches on the corner for
   a single increment, a force spike of up to 80% (step 4.2).
5. **Pull-off with friction** still shows a sawtooth over the retention face,
   and after release, as the pin goes back over the crest and down the ramp,
   clusters of spikes (step 4.2).

## Step 4.2: design of experiments (`doe.py`)

**Design space.** Seven variables, each uniform over a range; the rest stay at
the baseline. $E$ and $b$ are left out: the forces scale linearly with both and
the strain does not depend on them.

| Variable | Code | Range |
|---|---|---|
| $L$ | `L` | 10 to 20 mm |
| $h_0$ | `h0` | 1 to 2 mm |
| $h_1/h_0$ | `taper` | 0.5 to 1 |
| $Y$ | `Y` | 0.5 to 1.5 mm |
| $\alpha$ | `alpha` | 20 to 45 deg |
| $\alpha_r$ | `alpha_r` | 30 to 60 deg |
| $\mu$ | `mu` | 0.1 to 0.5 |

$\mu\tan\alpha_r$ stays below 0.87, so no design in the box self-locks.

**Sample.** Latin hypercube, optimised for centred discrepancy
(`scipy.stats.qmc`): 100 training designs (seed 1) and a separate test set
of 25 (seed 2) for step 4.3. Values are rounded to 4 significant figures.

![DOE sample](runs/doe/sample.png)

**Runner.** For each design: a geometry check (the two fillets must fit on the
crest), the deck, the solve, a completeness check (the retraction must reach
its end), and on failure one retry with twice the increments. Results are
cached under a hash of the design and mesh, so a rerun solves only what is
missing. Six single-thread CalculiX jobs run in parallel on 8 cores.

**Result.** All 125 designs solved on the first attempt: no retries, no
failures, no invalid geometry. Each took 256 to 577 s (median 345 s); the
whole DOE took 2 hours (12 hours of solver time). One row per design is in
`runs/doe/results.csv`; the solver output (540 MB) stays local.

**Repeatability.** Two cached designs rerun from scratch (`doe.py repeat`) give
the same peak forces and root strain to all 6 printed digits: the solver is
deterministic on one thread, so the cache can be trusted.

| Output | DOE range | FE / design guide: 10th pct / median / 90th pct | Strongest correlation of $\log(\text{FE}/\text{guide})$ |
|---|---|---|---|
| Insertion force | 0.16 to 17.7 N | 0.67 / 0.90 / 1.12 | $h_1/h_0$ +0.80, $Y$ +0.47 |
| Pull-off force | 0.17 to 12.8 N | 0.29 / 0.43 / 0.57 | $\alpha_r$ -0.68, $h_1/h_0$ +0.53, $\mu$ -0.30 |
| Root strain | 0.17 to 1.92% | 0.64 / 0.80 / 0.96 | $h_1/h_0$ +0.98 |

![FE against the design guide over the DOE](runs/doe/fe_vs_guide.png)

- **Root strain:** the guide is exact for a straight beam (step 4.1) and
  over-predicts a tapered one, by up to 1.7 times at $h_1/h_0 = 0.5$: almost all of
  its error is the taper. For the same deflection a beam that thins towards the
  head needs less force, so the root bends less. The suppliers' guides give
  separate formulas for tapered beams; the plain one is kept here as the
  baseline so that the residual shows the effect.
- **Insertion force:** median 0.90, scattered by two effects that partly
  cancel: the taper softens the beam (less force), and the head rotation,
  larger for a larger undercut, steepens the ramp (more force).
- **Pull-off force:** the plain guide over-predicts every design, by 1.5 to
  6 times. The error is largest for steep retention faces with high friction:
  there $1 - \mu\tan\alpha_r$ is small (down to 0.13 in the box), so the guide
  is very sensitive to the face angle, which the head rotation ($\theta$ from 2.5 to 11 deg
  over the DOE) flattens. The pin radius and the fillet reduce the effective
  undercut on top (step 4.1).

The residuals vary smoothly over the design space, which is what the
physics-informed surrogate of step 4.3 learns.

### Finding: the raw peaks are contact spikes in some designs

Plotting all 125 force histories showed that the largest value along the
stroke is not always the physical peak:

- **Insertion:** in some designs the pin catches on the ramp-to-crest corner
  for one increment (pitfall 4); the spike is up to 80% above its neighbours.
  The raw maximum is more than 10% off in 9 designs and more than 1% off in 54.
- **Pull-off:** the physical peak is the smooth maximum on the retention face
  just before the pin snaps past the corner. After release the force is
  noisy (pitfall 5); there the noise is mostly negative, but the raw maximum
  is still more than 10% off in 2 designs.

The outputs therefore use robust peaks (`snapfit.peaks`). Insertion: the
largest 3-point running median. Pull-off: the same, but only before release,
which is the first increment where the force stays below half its running
maximum for three increments. Both definitions were checked on the plot of
every history. The raw maxima stay in `results.csv` for reference. Applied to
the step 4.1 runs, the new definitions change the peaks by at most 1.6%.

## Running it

From `snapfit/` (needs CalculiX 2.23 as `ccx` on the path, and `uv`):

    uv run snapfit.py                        # baseline design, force and strain plot
    uv run snapfit.py --set L=12 alpha=25    # any design
    uv run verify.py                         # step 4.1, about 10 minutes
    uv run sketch_snapfit.py                 # figures/model.png
    uv run doe.py run --set train --n 100 --seed 1 --workers 6   # step 4.2, about 1.5 hours
    uv run doe.py run --set test --n 25 --seed 2 --workers 6     # about 25 minutes
    uv run doe.py table                      # rebuild runs/doe/results.csv from the cache
    uv run doe.py plot                       # runs/doe/sample.png, fe_vs_guide.png
    uv run doe.py repeat --k 2               # rerun 2 cases from scratch and compare
