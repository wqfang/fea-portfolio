# User material subroutines (UMATs) verified in CalculiX and Abaqus

Project 2: user material subroutines written to the **Abaqus/Standard UMAT
interface**, compiled into **CalculiX**, and verified at three levels: a
material-point driver, single-element tests against closed-form solutions, and
cross-checks against the built-in models of CalculiX and Abaqus. Step 2.3 calibrates
the material to test data and uses it in a part: an O-ring seal.

| Step | Material | Status |
|---|---|---|
| 2.1 | Compressible Neo-Hookean hyperelasticity | Done: CalculiX and Abaqus |
| 2.2 | Finite-strain viscoelasticity (Prony series) on top of 2.1 | Done: CalculiX and Abaqus |
| 2.3 | Fit to Treloar's rubber data; O-ring seal part model | Done: CalculiX and Abaqus |
| 2.4 | Cohesive layer with damage, for adhesive debonding in Project 3 (step 3.4) | In progress: material point and single element verified in CalculiX; Abaqus decks ready |

Units: mm, N, MPa, s.

**Why CalculiX hosts the UMAT.** The Abaqus Learning Edition does not run user
subroutines. CalculiX calls a UMAT with the Abaqus argument list when it is compiled
into the solver, so the same Fortran source runs here and would run unchanged in a
licensed Abaqus. The Learning Edition supplies the independent reference: the same
decks with the built-in `*HYPERELASTIC, NEO HOOKE` (and `*VISCOELASTIC`) model.

## Step 2.1: compressible Neo-Hookean (`src/umat_neohooke.f`)

The Abaqus form of the strain energy, with `PROPS = C10, D1` (small-strain shear
modulus 2 C10, bulk modulus 2/D1), so the built-in model with the same constants is
a direct reference:

    U = C10 (I1bar - 3) + (J - 1)^2 / D1,    Bbar = J^(-2/3) F F^T,  I1bar = tr(Bbar)

- **STRESS**: Cauchy stress, sigma = (2 C10 / J)(Bbar - I1bar/3 I) + (2/D1)(J - 1) I
- **DDSDDE**: 1/J times the Jaumann tangent of the Kirchhoff stress, the tangent
  Abaqus/Standard expects from a finite-strain UMAT:

      J C_ijkl = 2 C10 [ 1/2 (d_ik B_jl + B_ik d_jl + d_il B_jk + B_il d_jk)
                         - 2/3 (B_ij d_kl + d_ij B_kl) + 2/9 I1bar d_ij d_kl ]
                 + (2/D1) J (2J - 1) d_ij d_kl          (B = Bbar, d = Kronecker delta)

Test constants: C10 = 0.5 MPa, D1 = 0.02 /MPa (shear modulus 1 MPa, bulk modulus
100 MPa, Poisson's ratio 0.495), typical of a filled rubber.

### Finding: CalculiX expects the corotated stress

CalculiX passes the full deformation gradient F, but its `ABAQUSNL` wrapper
(`umat_abaqusnl.f`) expects the **corotated** Cauchy stress R^T sigma R back, not
the global-frame stress Abaqus expects. For an isotropic material that is the same
formula with Cbar = J^(-2/3) F^T F in place of Bbar, so the UMAT has one switch:
global frame by default (Abaqus), corotated with `-DCCX_COROT` (set by the build
script). Built without it, the UMAT passes uniaxial tension and fails as soon as
the material rotates:

| Case (CalculiX) | Global-frame UMAT | Corotated UMAT | Exact |
|---|---|---|---|
| Uniaxial, lambda = 2: sigma_11 (MPa) | 3.429 | 3.429 | 3.429 |
| Simple shear, gamma = 1: sigma_12 (MPa) | **0.200** | 1.000 | 1.000 |
| Simple shear, gamma = 1: sigma_11 (MPa) | **1.267** | 0.667 | 0.667 |
| Stretch 1.5, rotated 90 deg: sigma_11 (MPa) | **50.424** | 49.788 | 49.788 |

In the rotated case the wrong build returns sigma_22 in the sigma_11 slot. **A UMAT
that passes uniaxial tension can still be wrong**, which is why every test set
below includes simple shear and a rigid rotation.

### Verification

**1. Material point (`tests/test_material_point.py`).** `tests/driver.f90` calls
the UMAT as Abaqus does for one integration point, in both frames, for 25 random
deformation gradients (large stretch and rotation, J from 0.3 to 3), against an
independent NumPy implementation (`ref/neohooke.py`):

| Check | Max relative difference |
|---|---|
| Abaqus build: stress vs closed form | 3.0e-15 |
| Abaqus build: DDSDDE vs analytic tangent | 9.2e-16 |
| Abaqus build: DDSDDE vs finite-difference Jaumann tangent | 7.2e-07 |
| CalculiX build: stress vs R^T sigma R | 3.2e-15 |
| CalculiX build: DDSDDE vs corotated tangent | 9.2e-16 |

The finite-difference tangent perturbs F with a pure symmetric rate,
F_hat = F + (eps/2)(e_k e_l^T + e_l e_k^T) F, for which the Jaumann rate is the
ordinary change of the Kirchhoff stress (Sun, Chaikof and Levenston, 2008); 7e-7 is
its truncation error.

**2. Single element in CalculiX (`tests/single_element.py`).** One C3D8 unit cube,
NLGEOM, 20 increments, run with the UMAT and with CalculiX's built-in model, both
compared with the closed-form Cauchy stress at the final F (from the nodal
displacements). The free lateral stretch is also solved independently from the
zero-stress condition.

| Case | Final state | UMAT vs closed form | Free stretch: FE / exact |
|---|---|---|---|
| Uniaxial tension | lambda = 2, sigma_11 = 3.4287 MPa | 6.6e-07 | 0.711136 / 0.711136 |
| Equibiaxial tension | lambda = 1.5, sigma_11 = 2.0024 MPa | 1.6e-06 | 0.450377 / 0.450378 |
| Simple shear | gamma = 1, sigma_12 = 1.0000 MPa | 3.3e-08 | |
| Stretch then 90 deg rotation | sigma_22 = 50.424 MPa | 8.2e-08 | |

The differences are CalculiX's 7-digit print precision; the UMAT and the built-in
model agree to every printed digit with the same Newton iterations (40 to 41 over
20 increments). Control: the same deck in stock CalculiX, whose `umat.f` is an empty
template, gives sigma_12 = 0.012 MPa and stops, so the rebuilt solver really calls
this UMAT.

**3. Abaqus built-in model.** The same four cases with Abaqus's
`*HYPERELASTIC, NEO HOOKE` (Learning Edition 2026, `runs/single_element/abaqus/`):

| Case | Abaqus vs closed form | Abaqus vs CalculiX UMAT (MPa) | Free stretch: Abaqus / exact |
|---|---|---|---|
| Uniaxial tension, lambda = 2 | 7.3e-05 (sigma_11 = 3.429) | 2.8e-04 | 0.7111362 / 0.7111361 |
| Equibiaxial tension, lambda = 1.5 | 2.0e-04 (sigma_11 = 2.002) | 4.1e-04 | 0.4503775 / 0.4503775 |
| Simple shear, gamma = 1 | 3.3e-05 (sigma_12 = 1.000, sigma_11 = 0.6667) | 3.3e-05 | |
| Stretch then 90 deg rotation | 7.9e-05 (sigma_22 = 50.42) | 4.0e-03 | |

- **The UMAT matches Abaqus's own model in every case**, including the shear normal
  stresses and the rotation that the wrong frame gets wrong.
- **The differences are Abaqus's print precision**: `*EL PRINT` writes 4
  significant figures (0.004 MPa is 50.424 rounded to 50.42); the 8-digit nodal
  displacements give free stretches exact to about 1e-7.
- **Abaqus runs C3D8H**: with K/mu = 100 the Poisson's ratio is 0.4950, just above
  the 0.495 Abaqus accepts on a non-hybrid element. The deformations are homogeneous, so the
  hybrid pressure equals the displacement pressure and the stress is unchanged.
- The shear and rotation runs log about two warnings per increment in the `.msg`
  file (not kept); every node is prescribed and the results match the closed form.

## Step 2.2: finite-strain viscoelasticity (`src/umat_visco.f`)

Prony-series relaxation of the deviatoric stress on top of the Neo-Hookean model,
the volumetric stress staying elastic: Abaqus's `*HYPERELASTIC` with
`*VISCOELASTIC, TIME=PRONY` (shear only, k_i = 0), which again serves as the
reference.

**Model.** With Fbar = J^(-1/3) F, tau0_D = 2 C10 dev(Bbar) the instantaneous
deviatoric Kirchhoff stress and S0 = Fbar^-1 tau0_D Fbar^-T = 2 C10 (I - I1bar/3 Cbar^-1)
its pull-back to the reference configuration:

    tau(t) = tau_vol(J) + tau0_D - dev[ Fbar (sum_i h_i) Fbar^T ]
    h_i(t) = int_0^t (g_i / tau_i) exp(-(t - s) / tau_i) S0(s) ds

C10 is the instantaneous constant; the fully relaxed material is Neo-Hookean with
C10 (1 - sum g_i). The h_i live in the reference configuration, so the relaxing
stress turns with the body. This is the Abaqus form, not the textbook one (see the
finding below).

**Update.** S0 linear over an increment makes the convolution exact
(x = dt/tau_i, r = (1 - e^-x)/x), second order in the time step:

    h_i(n+1) = e^-x h_i(n) + g_i (r - e^-x) S0(n) + g_i (1 - r) S0(n+1)

so tau = tau_vol + (1 - A) tau0_D - dev(T), with A = sum g_i (1 - r) and
T = Fbar H Fbar^T, H fixed during the increment.

**Tangent.** T is the push-forward of a fixed tensor by Fbar, so dev(T) has the
deviatoric Neo-Hookean tangent with T in place of 2 C10 Bbar:

    K(T) = 1/2 (d_ik T_jl + T_ik d_jl + d_il T_jk + T_il d_jk)
           - 2/3 (T_ij d_kl + d_ij T_kl) + 2/9 tr(T) d_ij d_kl
    DDSDDE = [(1 - A) C_iso + C_vol - K(T)] / J

with C_iso and C_vol the deviatoric and volumetric parts of the Step 2.1 tangent.
The CalculiX build uses U (from a Jacobi eigen-decomposition of C) instead of F.

**Inputs.** `PROPS = C10, D1, g_1, tau_1, g_2, tau_2, ...` (up to 10 terms);
`STATEV` holds h_i (6 per term) and S0 at the start of the increment (6), so
`*DEPVAR` = 6 (N + 1). Test constants: C10 = 0.5 MPa, D1 = 0.02 /MPa,
(g, tau) = (0.3, 0.2 s) and (0.2, 2 s): half the shear stiffness relaxes, on two
time scales.

### Verification

**1. Material point (`tests/test_visco_point.py`).** `tests/driver_visco.f90`
carries the state variables between increments as Abaqus does. Both builds, 8
random histories of 12 increments (large stretch and rotation, dt from 1e-6 to 1 s,
so dt/tau from 5e-6 to 5):

| Check | Max relative difference |
|---|---|
| Abaqus build: stress vs NumPy implementation of the update (`ref/visco.py`) | 7.2e-15 |
| Abaqus build: DDSDDE vs analytic tangent | 2.4e-15 |
| Abaqus build: DDSDDE vs finite-difference Jaumann tangent | 7.4e-07 |
| CalculiX build: stress vs R^T sigma R | 7.4e-15 |
| CalculiX build: DDSDDE vs corotated tangent | 3.1e-15 |
| Near-instant stretch vs Neo-Hookean with C10 | 9.4e-12 |
| After an 80 s hold vs Neo-Hookean with C10 (1 - sum g) | 6.8e-16 |

Against the hereditary integral by adaptive quadrature (independent of the update),
for a 1 s ramp of stretch, shear and 60-degree rotation followed by a hold, the
error falls by exactly 4 per halving of the increment: second order, as designed.

| Increments per second | Error at t = 1 s (end of ramp) | Error at t = 3 s (hold) |
|---|---|---|
| 10 | 6.8e-06 | 5.7e-07 |
| 20 | 1.7e-06 | 1.4e-07 |
| 40 | 4.3e-07 | 3.5e-08 |
| 80 | 1.1e-07 | 8.9e-09 |
| 160 | 2.7e-08 | 2.2e-09 |

**2. Single element, CalculiX and Abaqus (`tests/single_element_visco.py`).** One
unit cube, NLGEOM, fixed increments (0.01 s loading, 0.05 s hold) to 40 s, 20 times
the longest relaxation time. CalculiX runs the UMAT on C3D8; Abaqus its built-in
`MODULI=INSTANTANEOUS` + `*VISCOELASTIC, TIME=PRONY` on C3D8H in `*VISCO` steps.

- **Simple shear** to gamma = 1 over 1 s, then held (every node prescribed).
- **Stretch then rotation**: stretch 1.5 over 1 s, rotated 90 degrees over the next
  1 s while relaxing, then held (every node prescribed); reported as the deviatoric
  sigma_22 - sigma_11, since the 50 MPa pressure from J = 1.5 does not relax.
- **Uniaxial stretch** 1.5 over 1 s with the lateral faces free, then held: the
  lateral stretch is a result.

References, independent of both solvers: the hereditary integral by quadrature for
the prescribed F(t); for uniaxial, the model integrated in NumPy with 0.001-0.005 s
steps and zero lateral stress; the long-term closed form at the final F. Errors are
relative to the largest deviatoric stress in the history.

![Single-element relaxation: CalculiX + UMAT and Abaqus built-in vs references](runs/visco/relaxation.png)

| Case | Quantity | End of loading: CalculiX / Abaqus / reference | t = 40 s: CalculiX / Abaqus / long-term closed form |
|---|---|---|---|
| Simple shear | sigma_12 | 0.72798 / 0.7280 / 0.72798 | 0.50000 / 0.5000 / 0.50000 |
| Stretch then rotation | sigma_22 - sigma_11 | 0.37725 / 0.38 / 0.37724 | 0.31797 / 0.32 / 0.31798 |
| Uniaxial, lateral free | sigma_11 | 1.10022 / 1.100 / 1.10022 | 0.78734 / 0.7873 / 0.78734 |

| Case | CalculiX vs continuum | CalculiX vs same-increment update | Abaqus vs continuum | Abaqus, in units of its print rounding |
|---|---|---|---|---|
| Simple shear | 6.2e-06 | 6.9e-08 | 6.8e-05 | 0.99 |
| Stretch then rotation | 6.7e-05 | 1.6e-05 | 1.6e-02 | 1.00 |
| Uniaxial, lateral free | 3.9e-06 | 3.9e-07 | 3.5e-04 | 1.00 |

- **CalculiX runs the UMAT exactly as designed**: against the same update in NumPy
  at the same increments it agrees to the solver tolerance and print precision
  (1.6e-5 in the rotation case is about 1e-5 MPa, the 7th figure of stresses near
  50 MPa). The remaining difference from the continuum model, about 1e-5, is the
  0.05 s time step, as the convergence study predicts.
- **Abaqus agrees with the continuum model at every output to within its own print
  rounding** (176-192 outputs per case): the last column divides the worst
  difference by half a unit in the 4th significant figure, so 1.00 is pure
  rounding.
- **Every case relaxes to the long-term closed form**; in uniaxial the free lateral
  stretch follows (0.817567 at 40 s in both solvers and the reference).
- **The relaxing stress turns with the body**: after the rotation the stretch
  stress is in sigma_22 and sigma_12 is 4e-15 MPa. The dip and overshoot during
  the rotation are real (the cube is distorted on the way, J = 0.75 halfway) and
  appear in both solvers and the reference.
- **The tangent works**: 2 Newton iterations in every one of 2,720 CalculiX
  increments.

### Finding: the formulation Abaqus uses

The first version of this UMAT used the textbook finite-strain viscoelasticity of
Simo (1987), as in Holzapfel's *Nonlinear Solid Mechanics*: relaxation of the
second Piola-Kirchhoff stress, pushed forward with F,

    tau = tau_vol + tau0_D - F [ sum_i int k_i(t - s) J(s)^(-2/3) S0(s) ds ] F^T

It passed every check against its own continuum model and matched Abaqus at the
instantaneous and relaxed limits, but in between it was off by up to 0.03 MPa:
in simple shear all three normal stresses were shifted by the same +0.032 MPa (4%
of the peak), a pure pressure that vanished as the material relaxed. Abaqus's
relaxation term had zero trace; F h F^T has not.
`tests/abaqus_formulation_check.py` compares the Abaqus histories with four forms,
each by quadrature (worst difference over the first 6 s, MPa and in units of print
rounding):

| Formulation | Simple shear (J = 1) | Stretch then rotation (J from 0.75 to 1.5) |
|---|---|---|
| Simo, textbook: F h F^T | 3.2e-02 (643x) | 3.4e-02 (61x) |
| Pushed forward with Fbar instead of F | 3.2e-02 (643x) | 1.0e-02 (11x) |
| Deviatoric part only, dev(F h F^T) | 4.9e-05 (1.0x) | 3.3e-02 (52x) |
| **Abaqus form: dev(Fbar h Fbar^T)** | **4.9e-05 (1.0x)** | **5.0e-03 (1.0x)** |

Simple shear detects the deviatoric projection; the rotation case, whose volume
changes, detects the push-forward with Fbar (with F the history is weighted by
J(t)^(2/3) J(s)^(-2/3)). Only both together fit Abaqus to rounding, consistent with
the Abaqus Theory Manual, which relaxes the deviatoric Kirchhoff stress with the
isochoric relative deformation gradient. **A viscoelastic UMAT that reproduces the
instantaneous and relaxed responses can still disagree in between**, which is why
the tests compare whole histories.

## Step 2.3: calibration and part model

### 1. Fit to Treloar's rubber data (`calibration/fit_treloar.py`)

**Data.** Treloar (1944), vulcanised natural rubber at 20 C, the classic
hyperelastic data set: uniaxial tension (UT), equibiaxial tension (ET) and pure
shear (PS), 13 points each. `data/treloar_1944_20C.csv` is transcribed from
`CANNsRUBBERdata.xlsx` in
[LivingMatterLab/CANN](https://github.com/LivingMatterLab/CANN) (source in its
header). Original: L. R. G. Treloar, *Trans. Faraday Soc.* 40 (1944) 59-70,
[doi:10.1039/TF9444000059](https://doi.org/10.1039/TF9444000059).

**Model.** Incompressible Neo-Hookean, nominal stress P = 2 C10 (lam - lam^-2) in UT,
2 C10 (lam - lam^-5) in ET, 2 C10 (lam - lam^-3) in PS; C10 by least squares over
all three modes, for the stretches of a squeezed seal (lam <= 2, 16 points) and,
for contrast, the full range (39 points).

![Neo-Hookean fits to Treloar's data](runs/calibration/treloar_fit.png)

| Fit | C10 (MPa) | Shear modulus 2 C10 (MPa) | RMS error, lam <= 2: UT / ET / PS (MPa) | RMS error, full range: UT / ET / PS (MPa) |
|---|---|---|---|---|
| **lam <= 2 (used for the part model)** | **0.1894** | **0.379** | 0.054 / 0.031 / 0.022 | 0.61 / 0.30 / 0.12 |
| Full range | 0.2141 | 0.428 | 0.105 / 0.029 / 0.067 | 0.53 / 0.20 / 0.26 |

- **One constant cannot fit all three modes**: within lam <= 2 it is within 8% in
  ET but 18% stiff in UT at lam = 1.9; the mode-dependent softening needs a second
  invariant term (Mooney-Rivlin).
- **Neo-Hookean misses the upturn** beyond lam of about 5 (UT) and 3.5 (ET), where
  the chains approach their extensibility limit. Fitting the full range only trades
  errors, so the fit is restricted to the application's strains; the upturn needs
  Yeoh, Arruda-Boyce or Ogden.
- **The fitted shear modulus, 0.38 MPa**, is in the range usually reported for this
  rubber (about 0.4 MPa).

**Compressibility.** The UMAT is compressible (D1 = 2/K). With the fitted C10 its
nominal stresses at the 16 fit points differ from the incompressible curves by at
most:

| K/mu | Poisson's ratio | D1 (1/MPa) | Max difference |
|---|---|---|---|
| 100 (Steps 2.1-2.2) | 0.4950 | 5.28e-02 | 1.65% |
| 1000 | 0.4995 | 5.28e-03 | 0.17% |
| 5000 | 0.4999 | 1.06e-03 | 0.04% |

K/mu = 1000 represents the fit to 0.2%. Real rubber is nearer several thousand, but
closer to incompressible, fully integrated elements lock (CalculiX has no hybrid
elements), so the part model checks the choice.

### 2. O-ring cord squeezed between plates (`part/oring.py`)

![O-ring: the seal, the squeezed cross-section and the quarter model](figures/oring_problem.png)

**Model.** A 2 mm O-ring cord squeezed 25% between two flat plates, the standard
static face seal. Plane strain (ring diameter much larger than the cord), quarter
cross-section with symmetry on both axes, pressed 0.25 mm over 1 s by a steel plate
(E = 200 GPa, 6 linear elements). Frictionless surface-to-surface penalty contact,
1e4 MPa/mm. Rubber: the fit above (C10 = 0.1894 MPa), K/mu = 1000. O-grid mesh, a
square core and two blocks out to the arc, 3 n^2 elements at level n. The
relaxation runs hold the squeeze to 40 s with the **illustrative** Prony series of
Step 2.2: no relaxation data for a seal compound were used, so only the method,
not the time scale, carries over to a real seal (which relaxes over hours to years).

![O-ring at 25% squeeze: Mises stress; pressure with CPE8R and CPE4](figures/oring_deformed.png)

![O-ring: squeeze force, contact pressure, relaxation](runs/oring/oring.png)

At 25% squeeze, force per unit length of cord (whole cross-section), peak contact
pressure and contact half-width (deformed position of the outermost contact node):

| Study | Run | Elements | Force (N/mm) | Peak pressure (MPa) | Half-width (mm) |
|---|---|---|---|---|---|
| Mesh | CPE8R, level 2 | 12 | 0.5176 | 2.958 | 0.824 |
| | CPE8R, level 4 | 48 | 0.5091 | 0.522 | 0.630 |
| | CPE8R, level 8 | 192 | 0.5091 | 0.521 | 0.631 |
| | **CPE8R, level 16 (reference)** | **768** | **0.5091** | **0.520** | **0.631** |
| | CPE8R, level 32 | 3,072 | 0.5092 | 0.519 | 0.631 |
| UMAT vs built-in | CalculiX `*HYPERELASTIC, NEO HOOKE`, CPE8R, level 8 | 192 | 0.5091 | 0.521 | 0.631 |
| Element | CPE4, level 8 | 192 | 0.6133 | 0.702 | 0.472 |
| | CPE4, level 16 | 768 | 0.5478 | 0.577 | 0.552 |
| | CPE8, level 8 | 192 | 0.5094 | 0.531 | 0.631 |
| | CPE8, level 16 | 768 | 0.5092 | 0.519 | 0.631 |
| K/mu | 100 | 768 | 0.5029 | 0.517 | 0.628 |
| | 5000 | 768 | 0.5097 | 0.520 | 0.631 |
| Penalty (MPa/mm) | 1e3 | 768 | 0.5079 | 0.519 | 0.631 |
| | 1e5 | 768 | 0.5093 | 0.521 | 0.631 |

- **The force converges fast, the contact pressure needs a finer mesh**: the force
  is within 0.02% from level 4; the peak pressure moves 0.4% between levels 8 and
  32, and at level 2 it is six times too high.
- **The UMAT and CalculiX's built-in model agree** to every printed digit at part
  level too, with contact and large rotation of the contact faces.
- **Linear full-integration elements lock**: CPE4 is 20% too stiff at level 8 and
  8% at level 16, with a 35% high peak pressure and a 25% short contact. Nearly
  incompressible rubber in plane strain leaves the element too few ways to deform
  at constant volume; its pressure field swings between +-2.3 MPa in a pattern
  the quadratic element does not show (deformed-cord figure, right). CPE8 needs
  one more level than CPE8R for the peak pressure; with no hybrid elements in
  CalculiX, CPE8R is the element to use.
- **K/mu = 1000 is converged to 0.1%** (100: 1.2% less force; 5000: 0.1% more, at
  88 instead of 50 increments and 2.5 times the run time).
- **The penalty is stiff enough**: 1e3 MPa/mm loses 0.24% of the force to
  overclosure, 1e5 changes it by 0.02%.

**Against Lindley's empirical formula.** For an unconstrained O-ring cord, Lindley
(1967, *J. Inst. Rubber Industry*) gives f = E d (1.25 r^1.5 + 50 r^6) per unit
length, r the squeeze ratio, E = 3 mu = 1.136 MPa (quoted from sealing references;
the original paper was not checked).

| Squeeze | FE (N/mm) | Lindley (N/mm) | FE / Lindley |
|---|---|---|---|
| 5% | 0.0484 | 0.0318 | 1.52 |
| 10% | 0.1210 | 0.0900 | 1.35 |
| 15% | 0.2172 | 0.1663 | 1.31 |
| 20% | 0.3429 | 0.2614 | 1.31 |
| 25% | 0.5091 | 0.3828 | 1.33 |

Over the working range of a static seal (10-25%) the FE force has Lindley's shape
and is a nearly constant 1.31-1.35 times higher, close to 4/3 = 1/(1 - nu^2), the
plane-strain factor for an incompressible material; that the empirical E absorbs
this factor is a hypothesis, not checked against the paper. Below 10% the shapes
differ: a cord flattened in plane strain stiffens almost linearly at first (2D
Hertz contact), while r^1.5 is a fit to tests on real rings.

**Relaxation of the sealing force (CPE8R, level 16):**

| Quantity | End of squeeze (t = 1 s) | t = 40 s | Elastic bounds: instantaneous C10; long-term C10 (1 - sum g) |
|---|---|---|---|
| Force (N/mm) | 0.3796 | 0.2548 | 0.5091; 0.2546 |
| Peak contact pressure (MPa) | 0.368 | 0.260 | 0.520; 0.260 |

The force is already 25% below the instantaneous elastic value at the end of the
1 s squeeze (the 0.2 s term relaxes during loading) and decays to the long-term
elastic solution, 0.2548 against 0.2546 N/mm (0.07%, within CalculiX's default
residual tolerance). **This is the number a seal designer needs**: the sealing
force left after relaxation, here half the initial value. With a compound's
measured relaxation spectrum the same model gives it directly.

### 3. Abaqus cross-check (built-in model)

`part/oring.py` also writes Abaqus decks with the built-in Neo-Hookean (and
`*VISCOELASTIC` for relaxation) to `runs/oring/abaqus/`, on meshes under the
Learning Edition's 1,000-node cap, with hybrid elements (required at
K/mu = 1000). Every run completes with the CalculiX increments (50 in the squeeze,
195 in the hold). At 25% squeeze:

| Model | Abaqus | Abaqus f (N/mm) | Abaqus p_max (MPa) | CalculiX f (N/mm), CPE8R | Difference in f |
|---|---|---|---|---|---|
| Elastic | CPE8RH, level 4 (183 nodes) | 0.5070 | 0.5239 | 0.50915 (level 32) | -0.42% |
| Elastic | CPE8RH, level 8 (639 nodes) | 0.5086 | 0.5207 | 0.50915 (level 32) | -0.11% |
| Elastic | CPE4H, level 8 (231 nodes) | 0.5046 | 0.5181 | 0.50915 (level 32) | -0.89% |
| Viscoelastic, t = 1 s | CPE8RH, level 8 | 0.3790 | 0.3679 | 0.37960 (level 16) | -0.16% |
| Viscoelastic, t = 40 s | CPE8RH, level 8 | 0.2546 | 0.2605 | 0.25478 (level 16) | -0.07% |

- **Abaqus's built-in model and the CalculiX UMAT give the same seal**: force within
  0.1% on the finest mesh Abaqus allows, peak pressure within 0.1% (0.5207 against
  0.5213 MPa at level 8). Over the relaxation history the level-8 force stays
  within 0.15% after the squeeze and 0.42% during it (largest at t = 0.2 s, where
  contact is just forming).
- **The remaining difference is the Abaqus mesh**: it converges from below (0.5070,
  0.5086), and Richardson extrapolation (h^2) of the two gives 0.5091, the CalculiX
  converged value; level 16 (2,415 nodes) is over the node cap.
- **The hybrid linear element does not lock**: CPE4H is 0.9% below the converged
  force where CalculiX's CPE4 is 20% above it.
- **Relaxation matches**: both reach the long-term force, 0.2546 N/mm, by 40 s.

## Step 2.4: cohesive layer with damage (`src/umat_cohesive.f`)

For adhesive debonding in Project 3 (step 3.4). CalculiX has no cohesive elements, so
this UMAT puts Abaqus's cohesive law on a thin layer of ordinary solid elements; Abaqus's
built-in COH3D8 element with the same constants is the reference.

**Law.** The Abaqus bilinear traction-separation law: initiation by the quadratic
stress criterion (QUADS), linear softening, Benzeggagh-Kenane (BK) mixed-mode
fracture energy, damage that never heals, and no damage on a compressive normal
separation:

    t = (1 - D) K delta,  K = diag(Kn, Ks, Ks)
    delta_m = sqrt(<delta_n>^2 + delta_s^2)
    (Kn <delta_n> / TN)^2 + (Ks delta_s / TS)^2 = 1 at initiation (delta_m0)
    Gc = GIC + (GIIC - GIC) B^eta,  B = Ks delta_s^2 / (Kn <delta_n>^2 + Ks delta_s^2)
    delta_mf = 2 Gc / Teff0,  D = delta_mf (delta_m - delta_m0) / (delta_m (delta_mf - delta_m0))

**Kinematics.** The separation is the displacement jump across a layer of thickness
T0 deformed uniformly, delta = T0 (F e3 - e3): delta_n = T0 (F33 - 1), delta_s = T0
(F13, F23). The traction is the stress on the layer face (sigma_33, sigma_13,
sigma_23); a small in-plane modulus keeps the element stable while carrying almost no
in-plane load, like a cohesive element. The jump is used rather than the stretch U,
because at failure the separation is several times the layer thickness and the
polar decomposition would see large spurious rotations. CalculiX gets R^T sigma R
(`-DCCX_COROT`). Optional viscous regularization as Abaqus `*DAMAGE STABILIZATION`.

`PROPS = T0, KN, KS, TN, TS, GIC, GIIC, ETA, EIP, VISC`; `*DEPVAR` = 4 (D, regularized
D, largest initiation index, mode mix). Test constants: T0 = 0.15 mm, Kn = 200, Ks = 25
N/mm^3, TN = 2, TS = 3 MPa, GIC = 0.3, GIIC = 0.9 N/mm, eta = 2.284.

**Finding: with Kn != Ks the law does not dissipate Gc in mixed mode.** The final
separation is set from the effective traction |K delta| at initiation, but the work
is done by the work-conjugate traction, so along a proportional path the work to full
separation is Gc (Kn cn^2 + Ks cs^2) / sqrt(Kn^2 cn^2 + Ks^2 cs^2), (cn, cs) the
direction of the separation: 24% less than Gc for the mixed path below. In pure modes
it is Gc exactly. The UMAT follows the Abaqus definition; the Abaqus single-element
run will show whether Abaqus behaves the same.

### Verification

**1. Material point (`tests/test_cohesive_point.py`)**, both builds, against an
independent NumPy implementation (`ref/cohesive.py`), on mode I, mode II and
mixed-mode histories with unloading, reloading, compression, shear reversal, in-plane
stretch and rotation about the layer normal:

| Check | Result |
|---|---|
| Stress, Abaqus build, vs ref/cohesive.py | 1.1e-14 |
| Stress, CalculiX build, vs R^T sigma R | 1.2e-14 |
| Damage left after each history | identical |
| DDSDDE vs central differences while the damage grows, mode I / mode II | 3.0e-09 / 1.3e-08 |
| Peak traction, mode I / mode II | 1.9999 / 2.9993 MPa (TN = 2, TS = 3) |
| Work to full separation, mode I / mode II | 0.30000 / 0.90000 N/mm (GIC, GIIC) |
| Work to full separation, mixed (B = 0.135) | 0.23376 N/mm, as predicted (Gc = 0.30621) |
| Viscous regularization vs reference | identical |

![Traction-separation histories of the cohesive UMAT](runs/cohesive/traction_separation.png)

**2. Single element in CalculiX (`tests/single_element_cohesive.py`).** One layer of
unit area and thickness 0.15 mm, bottom face fixed, top face prescribed (C3D8 with the
UMAT, NLGEOM, 40 increments per segment):

| History | CalculiX + UMAT vs ref/cohesive.py |
|---|---|
| Mode I: open to half the final separation, close, open to 1.2 times it | 2.4e-07 |
| Mode II: shear to half, back, 1.2 times the other way | 1.8e-15 |
| Mixed, proportional (normal : shear = 1 : 1), to full separation | 2.6e-07 |

![Single element: CalculiX + cohesive UMAT against the reference](runs/cohesive/single_element.png)

The differences are CalculiX's print precision. With every node prescribed the model
has no unknowns (CalculiX warns so) and the run evaluates the material along the
path, as the rotation tests of Step 2.1 do. The same three histories are written as
Abaqus decks with one COH3D8 element and the built-in law (`runs/cohesive/abaqus/`);
`--collect-abaqus` adds them to the table and the plot.

## Build and run

```bash
brew install gcc arpack pkg-config          # gfortran, ARPACK
./build_ccx_umat.sh                          # ~2 min: ccx 2.23 + SPOOLES, bin/ccx_2.23_umat_neohooke
uv run tests/test_material_point.py          # seconds
uv run tests/single_element.py --ccx bin/ccx_2.23_umat_neohooke

./build_ccx_umat.sh --umat src/umat_visco.f  # bin/ccx_2.23_umat_visco
uv run tests/test_visco_point.py             # seconds
uv run tests/single_element_visco.py         # ~20 s
uv run tests/abaqus_formulation_check.py     # needs the Abaqus .dat files

uv run calibration/fit_treloar.py            # Step 2.3 fit, seconds
uv run part/oring.py                         # Step 2.3 O-ring, ~15 min (--report-only re-reads)
uv run part/sketch_oring.py                  # O-ring illustrations

./build_ccx_umat.sh --umat src/umat_cohesive.f   # bin/ccx_2.23_umat_cohesive
uv run tests/test_cohesive_point.py          # seconds
uv run tests/single_element_cohesive.py      # seconds
```

`build_ccx_umat.sh` mirrors the Homebrew formula (same sources, patches and flags),
replaces ccx's empty `umat.f` with the chosen UMAT and adds `-DCCX_COROT`; the
binary is named after the UMAT source. In a deck, a material name starting with
`ABAQUSNL` selects the UMAT (finite strain), with `*USER MATERIAL, CONSTANTS=...`
and `*DEPVAR` for state variables. The tests run ccx on one thread (see
`verification/README.md` on multithreaded ccx 2.23). Tested with CalculiX 2.23 on
macOS (Apple silicon, gfortran from gcc 16) and 2.21 on Linux (gfortran 13), with
identical results to every printed digit.

**Abaqus runs.** Each script writes its Learning Edition decks and a `run_all.bat`
to `runs/<test>/abaqus/`. Copy the folder to the Windows VM, run `run_all.bat` in an
Abaqus Command window, copy the `.dat` files back and rerun the script with
`--collect-abaqus` (the O-ring: `part/oring.py --report-only --collect-abaqus`). The
readers handle two quirks of Abaqus's printout: `*NODE PRINT` leaves out nodes
whose values are all zero (treated as fixed), and total times are printed to 3
significant figures (rebuilt from the step and increment numbers).

## Notes on the CalculiX interface

From the ccx 2.23 manual (section 8.5.2) and `umat_abaqusnl.f`:

- `ABAQUS` + name calls the routine with small-strain kinematics, `ABAQUSNL` + name
  with finite strain (corotated logarithmic strain in, corotated Cauchy stress
  out); the prefix is removed before the name reaches the routine.
- Not supplied: `SSE, SPD, SCD, RPL, DDSDDT, DRPLDE, DRPLDT, PREDEF, DPRED, DROT,
  PNEWDT, CELENT, LAYER, KSPT`. Both UMATs use only `DFGRD1`, `DTIME` and `STATEV`.
- `STATEV` is reset to its start-of-increment value before every call and `DTIME`
  is the increment's time, so a history-dependent UMAT can update its state in
  place, as in Abaqus.
- CalculiX symmetrizes DDSDDE (21 constants instead of 36) and maps it to its own
  tangent with U^-1: exact for the stress, approximate for the tangent; convergence
  was still two Newton iterations per increment.
