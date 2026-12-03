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
| 4.3 | Surrogates: Gaussian process, response surface, physics-informed residual over the design-guide formula | Cross-validation, learning curves | Done |
| 4.4 | Design use: feasible region, sensitivities, FE confirmation of surrogate-picked designs | FE runs at the picked designs | Done |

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

## Step 4.3: surrogates (`surrogate.py`)

Each output is modelled as $\log y$: the outputs span two orders of magnitude,
and the error that matters is relative. The inputs are the seven design
variables scaled to $[0, 1]$ over the DOE box. Seven models per output:

| Model | What it is | Fitted |
|---|---|---|
| `guide` | the textbook design-guide formula (step 4.1) | no |
| `beam` | the design guide with the actual beam (`snapfit.beam_guide`): tapered-beam stiffness, and the head rotation $\theta$ it gives, which steepens the ramp to $\alpha + \theta$ and flattens the retention face to $\alpha_r - \theta$; closed form | no |
| `rsm` | quadratic response surface, 36 terms, ridge regularization chosen by cross-validation | yes |
| `gp` | Gaussian process: anisotropic Matérn 5/2 kernel plus a white-noise term | yes |
| `gp+guide` | physics-informed: GP of $\log(\text{FE}/\text{guide})$ | yes |
| `rsm+beam` | physics-informed: response surface of $\log(\text{FE}/\text{beam})$ | yes |
| `gp+beam` | physics-informed: GP of $\log(\text{FE}/\text{beam})$ | yes |

**The closed-form beam alone already closes most of the gap.** Over the DOE the
scatter of $\log(\text{FE}/\text{estimate})$ falls from 15% to 3% for the root
strain, from 21% to 8% for the insertion force and from 28% to 20% for the
pull-off force. The pull-off force stays 29% below the beam estimate on average:
the pin radius and the fillet reduce the effective undercut (step 4.1), which
the beam formula does not model.

### Accuracy on the 25 test designs

Relative error of the prediction, RMS / median / max (%):

| Model | Insertion force | Pull-off force | Root strain |
|---|---|---|---|
| `guide` | 29.5 / 15.4 / 62 | 182 / 133 / 443 | 34.4 / 25.9 / 69 |
| `beam` | 13.1 / 8.7 / 30 | 68 / 42 / 213 | 2.7 / 1.0 / 8.2 |
| `rsm` | 4.6 / 2.8 / 11 | 5.5 / 2.4 / 15 | 2.0 / 1.6 / 4.7 |
| `gp` | 3.3 / 1.9 / 8.1 | 2.9 / 2.0 / 7.1 | **1.4** / 0.9 / 3.3 |
| `gp+guide` | 3.0 / 1.7 / 9.4 | 3.1 / 1.5 / 11 | 1.6 / 1.0 / 4.6 |
| `rsm+beam` | 2.7 / 1.3 / 6.6 | 4.7 / 2.3 / 13 | 1.5 / 0.7 / 4.6 |
| `gp+beam` | **2.6** / 1.8 / 7.7 | **2.4** / 1.5 / 7.8 | 1.6 / 0.6 / 5.3 |

![Surrogates against the FE on the 25 test designs](runs/surrogate/parity.png)

10-fold cross-validation on the 100 training designs gives the same ranking
(`gp+beam`: RMS 5.0, 2.5 and 3.3%, median 0.9, 1.4 and 0.6%). Its RMS and maximum
are larger than on the test set because of one design, beda819f1d, at the stiff
corner of the box ($L = 10.4$, $h_0 = 1.75$, $h_1/h_0 = 0.89$, $Y = 1.42$,
$\mu = 0.45$): every fitted model over-predicts it by about 40% in insertion force
and 26% in root strain when it is held out. The FE is right there; the force
ratio follows the wedge relation on every face, as in all 125 designs. With
high friction on a steep ramp the force along the stroke reaches 12 N and acts
2.1 mm above the beam's neutral axis, a moment of about 25 N mm against the 91 N mm
of bending: the root strain levels off while the deflection grows. No other
training design is near that corner, so predicting it is an extrapolation.

### Learning curves

![Test error against the number of training designs](runs/surrogate/learning_curves.png)

Test RMS error (%) against the number of training designs (median of 10 random
subsets; 100 is the single full set):

| Training designs | 10 | 15 | 20 | 30 | 40 | 60 | 100 |
|---|---|---|---|---|---|---|---|
| Insertion force, `gp` | 69 | 14 | 11.2 | 7.8 | 5.9 | 4.0 | 3.3 |
| Insertion force, `gp+beam` | 6.7 | 3.2 | 2.3 | 1.8 | 3.2 | 1.4 | 2.6 |
| Pull-off force, `gp` | 81 | 17 | 11.2 | 7.2 | 5.3 | 3.8 | 2.9 |
| Pull-off force, `gp+beam` | 12.7 | 8.0 | 7.1 | 4.9 | 3.3 | 3.2 | 2.4 |
| Root strain, `gp` | 9.8 | 6.0 | 4.6 | 3.9 | 2.7 | 1.8 | 1.4 |
| Root strain, `gp+beam` | 2.2 | 2.0 | 1.7 | 1.2 | 2.2 | 1.7 | 1.6 |

- **Physics saves FE runs.** With 15 designs `gp+beam` predicts the insertion
  force to 3.2%; the plain GP is still at 3.3% with all 100. With 40 designs it
  predicts the pull-off force to 3.3%, which the plain GP needs 80 for. For the
  root strain the beam formula alone (2.7%, no FE runs at all) beats the plain
  GP up to 30 designs and ties it at 40.
- **A good physics model matters, a poor one helps less.** The residual over the
  textbook guide (`gp+guide`) learns more slowly for the pull-off force than the
  plain GP, because the guide is off by up to 6 times: its error is as hard to
  learn as the force itself.
- **The errors level off at 1.5 to 3%**, the scatter the FE itself carries: the
  GPs fit a noise of 1.4 to 1.8% (contact noise along the stroke, step 4.2).
  More designs would not make the surrogate more accurate than the FE it
  learns from, and the FE model itself is accurate to about 2% in root strain,
  10% in insertion force and 15% in pull-off force (step 4.1).

### What the GP learned

The fitted length scales (in units of the DOE range; above about 10 the input
does not matter) agree with the mechanics:

- the lead angle $\alpha$ does not affect the pull-off force or the root strain;
- the retention angle $\alpha_r$ does not affect the insertion force;
- friction does not affect the root strain in the plain GP, but it does in the
  residual over the beam (length 0.65): the moment of the friction force about
  the root, which the beam formula leaves out, as in design beda819f1d.

**Uncertainty.** The GP's 95% intervals hold 84 to 88% of the test errors and 88
to 89% in cross-validation (`gp+beam`), slightly too narrow: on the root strain
and the insertion force the fitted noise of the residual GP goes to zero. Used
for design decisions (step 4.4), the intervals should be taken as a lower bound
on the uncertainty.

**Choice for step 4.4: `gp+beam`**, the best or close to the best for every
output, the least data-hungry, and with an uncertainty estimate.

## Step 4.4: designing with the surrogate (`design.py`)

**Requirements.** Illustrative, for a polycarbonate hook latching a housing; no
product's specification is used.

| Requirement | Limit | Checked at |
|---|---|---|
| Insertion force | at most 5 N | the highest friction, $\mu = 0.4$ |
| Pull-off force | at least 2 N | the lowest friction, $\mu = 0.2$ |
| Root strain | at most 1.2% | both |

Friction is not a design choice: it varies with the surfaces, lubrication and
wear. A design must therefore meet the requirements anywhere in
$0.2 \le \mu \le 0.4$, and since both forces grow with $\mu$, the two extremes
are the worst cases. The design variables are the other six, within the DOE
box.

**Surrogate.** `gp+beam` (step 4.3), refitted on all 125 designs. A requirement
counts as met when it holds at 95% one-sided confidence, mean $+\,1.645\,k\,s$,
with $s$ the GP's standard deviation. The factor $k$ widens the GP's intervals
until 95% of the cross-validation errors fall inside them, since step 4.3 found
them too narrow: $k$ = 1.73 (insertion), 1.30 (pull-off) and 1.91 (strain).
This covers the surrogate's error against the FE, not the FE model's own error
(step 4.1).

### Sensitivities

![Sobol indices](runs/design/sobol.png)

Sobol indices of the log outputs over the whole box (friction included),
computed on the surrogate with 18,432 evaluations:

| Output | $L$ | $h_0$ | $h_1/h_0$ | $Y$ | $\alpha$ | $\alpha_r$ | $\mu$ |
|---|---|---|---|---|---|---|---|
| Insertion force | 0.33 | **0.37** | 0.03 | 0.12 | 0.06 | 0.01 | 0.07 |
| Pull-off force | 0.30 | **0.41** | 0.03 | 0.10 | 0.00 | 0.09 | 0.05 |
| Root strain | **0.48** | 0.14 | 0.09 | 0.28 | 0.00 | 0.01 | 0.00 |

- **Thickness and length set the forces; length and undercut set the strain.**
  The angles and friction together account for 14% of the variance of each
  force, and for almost none of the strain.
- **The first-order and total indices are equal** to within 0.01, and the
  first-order indices sum to 0.99: in logs the outputs are almost free of
  interactions. They behave as products of powers of the variables, as beam
  theory says ($P \propto E b h^3 Y / l^3$, $\varepsilon \propto hY/l^2$). That
  is why a physics model in log form makes such a good base for the surrogate.

### Feasible region

Of 4,096 designs spread over the six-variable box:

| Judged by | Meets all three requirements |
|---|---|
| Surrogate, 95% confidence | 9.0% |
| Surrogate, mean | 10.9% |
| Textbook design guide | 36.1% |

**The textbook guide accepts designs that fail.** 82% of the designs it accepts
fail by the surrogate's mean prediction, 98% of them on the pull-off force,
which the guide over-predicts by 1.5 to 6 times (step 4.2). It also rejects
some good ones: it over-predicts the root strain of tapered beams. Over the
box, pull-off is the binding requirement for 74% of the designs, insertion for
21% and strain for 5%.

![Design charts](runs/design/design_charts.png)

The design charts are slices through the robust design (below), two variables
varied at a time, with the boundary of each requirement at 95% confidence
(solid) and at the mean prediction (dotted). They show the trade-offs a
designer moves along: a longer beam needs a thicker root to keep its pull-off
force; a smaller undercut needs a steeper retention face; a thinner head
(smaller $h_1/h_0$) allows a steeper lead angle before insertion exceeds 5 N.

### Three picked designs, checked with new FE runs

| Design | $L$ | $h_0$ | $h_1/h_0$ | $Y$ | $\alpha$ | $\alpha_r$ | How it was picked |
|---|---|---|---|---|---|---|---|
| compact | 10 | 1.4 | 0.55 | 1.1 | 22 | 46 | shortest beam meeting all three at 95% confidence |
| robust | 15 | 2.0 | 0.50 | 0.95 | 21 | 60 | largest worst-case margin (+67 to +70% on every requirement) |
| textbook | 17.5 | 2.0 | 0.85 | 0.5 | 29 | 60 | largest worst-case margin by the textbook guide alone (+152 to +160%) |

Optimized by SLSQP from the best of the 4,096 designs, then rounded to
manufacturable steps (0.5 mm in $L$, 0.05 in $h_0$, $h_1/h_0$ and $Y$, 1 deg).
Each was then solved in CalculiX at both friction extremes: FE against
surrogate (mean), 6 runs of 5 to 6 minutes.

| Design | $\mu$ | Insertion force (N) | Pull-off force (N) | Root strain (%) |
|---|---|---|---|---|
| compact | 0.2 | 2.389 / 2.407 | 2.679 / 2.693 | 1.114 / 1.109 |
| | 0.4 | 3.550 / 3.465 | 3.746 / 3.720 | 1.140 / 1.112 |
| robust | 0.2 | 1.896 / 1.894 | 3.645 / 3.546 | 0.673 / 0.675 |
| | 0.4 | 2.790 / 2.757 | 5.772 / 5.726 | 0.684 / 0.690 |
| textbook | 0.2 | 1.107 / 1.097 | **1.072** / 1.134 | 0.392 / 0.393 |
| | 0.4 | 1.649 / 1.679 | 1.517 / 1.924 | 0.395 / 0.397 |

![FE confirmation of the picked designs](runs/design/confirmation.png)

- **The surrogate's designs meet every requirement in the FE.** For compact
  and robust, the surrogate is within 2.7% of the FE in all 12 values, inside
  one calibrated standard deviation. The compact design is limited by its root
  strain: 1.140% in the FE against 1.2%.
- **The textbook design fails.** The guide gave it a 152% margin on the
  pull-off force; the FE gives 1.07 N at $\mu = 0.2$, 46% below the required 2 N,
  and the surrogate predicted that (1.13 N). Designing by the textbook
  formulas alone would ship a latch that falls open.
- **The one large difference is a resolution limit of the FE.** The textbook
  pull-off force at $\mu = 0.4$ differs by 27%. Its retention face is short and
  steep ($Y = 0.5$, $\alpha_r = 60$ deg), so the pin is loaded on it for only 6
  increments, and the friction ratio there falls 25% short of the wedge
  relation. With finer increments the friction converges and the peak rises:

| Increments per step | Loaded increments on the face | FE / wedge relation, $\mu = 0.4$ | Pull-off force, $\mu = 0.2$ | Pull-off force, $\mu = 0.4$ |
|---|---|---|---|---|
| 200 (as the DOE) | 6 | 0.75 | 1.072 N | 1.517 N |
| 400 | 12 | 0.83 | 1.141 N | 1.617 N |
| 800 | 24 | 0.86 | 1.121 N | 1.700 N |
| surrogate | | | 1.134 N | 1.924 N |

  At $\mu = 0.2$ the force settles within 3% onto the surrogate's value. At
  $\mu = 0.4$ it is still rising by 800 increments, and the surrogate remains
  13% above it (3 standard deviations): the design sits at a corner of the box,
  where the surrogate extrapolates. Across the DOE the same effect is small:
  the friction ratio on the retention face is a median 2.5% low, 6.5% at the
  10th percentile and 21% in the worst design. The textbook design, with 6
  loaded increments, is beyond the DOE's range (8 to 74). The error makes the
  pull-off force read low, which is on the safe side of a minimum-force
  requirement.

**Notes.**
- The robust design sits on three bounds of the box ($h_0 = 2$,
  $h_1/h_0 = 0.5$, $\alpha_r = 60$): its margin is limited by the box, and a
  larger DOE could give a more robust latch.
- The compact design is at $L = 10$, the shortest beam the DOE covers.
- The guide's verdicts err both ways: it rejects the compact design on root
  strain (it predicts 1.8% against the 1.2% limit; the FE gives 1.14%), and it
  accepts the textbook design, which fails.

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
    uv run surrogate.py                      # step 4.3, about 2 minutes: runs/surrogate/
    uv run design.py                         # step 4.4, about 25 minutes (FE runs cached): runs/design/
