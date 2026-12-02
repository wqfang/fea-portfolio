# User material subroutines (UMATs) verified in CalculiX and Abaqus

Project 2 of the portfolio: user material subroutines (UMATs) written to the
**Abaqus/Standard interface**, compiled into **CalculiX** (ccx, open source), and
verified at three levels: a material-point driver, single-element tests against
closed-form solutions, and cross-checks against the built-in models in CalculiX
and Abaqus.

| Step | Material | Status |
|---|---|---|
| 2.1 | Compressible Neo-Hookean hyperelasticity | Done: CalculiX and Abaqus |
| 2.2 | Finite-strain viscoelasticity (Prony series) on top of 2.1 | Done: CalculiX and Abaqus |
| 2.3 | Part-level model (e.g. button dome or O-ring) and parameter fit to test data | Done: CalculiX and Abaqus |

Units: mm, N, MPa.

## Why CalculiX hosts the UMAT

The Abaqus Learning Edition refuses user subroutines ("User subroutines are not
supported in the Learning Edition"). CalculiX can call a UMAT with the Abaqus
argument list when it is compiled into the solver, so the same Fortran source
runs in CalculiX here and would run unchanged in a licensed Abaqus. The Learning
Edition still provides the independent reference: the same decks with the
built-in `*HYPERELASTIC, NEO HOOKE` model.

## Step 2.1: compressible Neo-Hookean

`src/umat_neohooke.f` implements the Abaqus form of the strain energy

    U = C10 (I1bar - 3) + (J - 1)^2 / D1,    Bbar = J^(-2/3) F F^T,  I1bar = tr(Bbar)

with `PROPS(1) = C10`, `PROPS(2) = D1` (small-strain shear modulus 2 C10, bulk
modulus 2/D1), so it is directly comparable with the built-in model using the
same constants. It returns

- **STRESS**: the Cauchy stress, sigma = (2 C10 / J)(Bbar - I1bar/3 I) + (2/D1)(J - 1) I
- **DDSDDE**: (1/J) times the Jaumann tangent of the Kirchhoff stress, the
  tangent Abaqus/Standard expects from a finite-strain UMAT:

      J C_ijkl = 2 C10 [ 1/2 (d_ik B_jl + B_ik d_jl + d_il B_jk + B_il d_jk)
                         - 2/3 (B_ij d_kl + d_ij B_kl) + 2/9 I1bar d_ij d_kl ]
                 + (2/D1) J (2J - 1) d_ij d_kl          (B = Bbar, d = Kronecker delta)

Test constants: C10 = 0.5 MPa, D1 = 0.02 /MPa (shear modulus 1 MPa, bulk
modulus 100 MPa, small-strain Poisson's ratio 0.495), typical of a filled rubber.

### The frame convention (the main finding)

CalculiX passes the full deformation gradient F to the UMAT, but its `ABAQUSNL`
wrapper (`umat_abaqusnl.f`) expects the **corotated** Cauchy stress
R^T sigma R back, not the global-frame stress Abaqus expects for elements without
a local orientation. It then converts that to its own second Piola-Kirchhoff
stress with the right stretch tensor U. For an isotropic material the corotated
stress is the same formula with Cbar = J^(-2/3) F^T F in place of Bbar, so the
UMAT has one preprocessor switch:

- default (Abaqus): Bbar, global frame
- `-DCCX_COROT` (CalculiX, set by the build script): Cbar, corotated frame

Built without the switch, the UMAT is still exact in uniaxial tension (no
rotation) but wrong as soon as the material rotates:

| Case (CalculiX) | Global-frame UMAT | Corotated UMAT | Exact |
|---|---|---|---|
| Uniaxial, lambda = 2: sigma_11 (MPa) | 3.429 | 3.429 | 3.429 |
| Simple shear, gamma = 1: sigma_12 (MPa) | **0.200** | 1.000 | 1.000 |
| Simple shear, gamma = 1: sigma_11 (MPa) | **1.267** | 0.667 | 0.667 |
| Stretch 1.5, rotated 90 deg: sigma_11 (MPa) | **50.424** | 49.788 | 49.788 |

In the rotated case the wrong build returns sigma_22 in the sigma_11 slot: the
stress does not turn with the body. **A UMAT that passes uniaxial tension can
still be wrong**, which is why the test set includes simple shear and a rigid
rotation.

## Step 2.1 verification

### 1. Material-point driver (`tests/test_material_point.py`)

`tests/driver.f90` calls the UMAT the way Abaqus does for one integration point.
The test compiles it in both frames, feeds both 25 random deformation gradients
(large stretch and rotation, J from 0.3 to 3), and compares with an independent
NumPy implementation (`ref/neohooke.py`):

| Check | Max relative difference |
|---|---|
| Abaqus build: stress vs closed form | 3.0e-15 |
| Abaqus build: DDSDDE vs analytic tangent | 9.2e-16 |
| Abaqus build: DDSDDE vs finite-difference Jaumann tangent | 7.2e-07 |
| CalculiX build: stress vs R^T sigma R | 3.2e-15 |
| CalculiX build: DDSDDE vs corotated tangent | 9.2e-16 |

The finite-difference tangent perturbs F with a pure symmetric rate,
F_hat = F + (eps/2)(e_k e_l^T + e_l e_k^T) F, so the Jaumann rate equals the
ordinary change of the Kirchhoff stress (Sun, Chaikof and Levenston, 2008). Its
7e-7 difference is the finite-difference truncation error.

### 2. Single-element tests in CalculiX (`tests/single_element.py`)

One C3D8 unit cube, geometrically nonlinear, 20 increments. Each case runs with
the UMAT and with CalculiX's built-in `*HYPERELASTIC, NEO HOOKE`; both are
compared with the closed-form Cauchy stress at the final F, computed from the
nodal displacements. For uniaxial and biaxial tension the free lateral stretch
is also solved independently from the zero-stress condition.

| Case | Final state | UMAT vs closed form | Free stretch: FE / exact |
|---|---|---|---|
| Uniaxial tension | lambda = 2, sigma_11 = 3.4287 MPa | 6.6e-07 | 0.711136 / 0.711136 |
| Equibiaxial tension | lambda = 1.5, sigma_11 = 2.0024 MPa | 1.6e-06 | 0.450377 / 0.450378 |
| Simple shear | gamma = 1, sigma_12 = 1.0000 MPa | 3.3e-08 | |
| Stretch then 90 deg rotation | sigma_22 = 50.424 MPa | 8.2e-08 | |

The differences are at the 7 significant digits CalculiX prints. The UMAT and the
built-in model agree to every printed digit, with the same number of Newton
iterations (40 to 41 over 20 increments).

**Control.** The same UMAT deck run in stock CalculiX, whose `umat.f` is an empty
template, gives sigma_12 = 0.012 MPa after the first increment and stops, so the
rebuilt solver really is calling this UMAT.

### 3. Abaqus cross-check (built-in model)

`tests/single_element.py` also writes the four cases with Abaqus's built-in
`*HYPERELASTIC, NEO HOOKE` model (same C10 and D1) to
`runs/single_element/abaqus/`, with `run_all.bat`. Abaqus/Standard Learning
Edition 2026; each case runs to completion in 20 increments.

| Case | Abaqus built-in vs closed form | Abaqus vs CalculiX UMAT (MPa) | Free stretch: Abaqus / exact |
|---|---|---|---|
| Uniaxial tension, lambda = 2 | 7.3e-05 (sigma_11 = 3.429) | 2.8e-04 | 0.7111362 / 0.7111361 |
| Equibiaxial tension, lambda = 1.5 | 2.0e-04 (sigma_11 = 2.002) | 4.1e-04 | 0.4503775 / 0.4503775 |
| Simple shear, gamma = 1 | 3.3e-05 (sigma_12 = 1.000, sigma_11 = 0.6667) | 3.3e-05 | |
| Stretch then 90 deg rotation | 7.9e-05 (sigma_22 = 50.42) | 4.0e-03 | |

- **The UMAT matches Abaqus's own Neo-Hookean model in every case**, including
  the simple-shear normal stresses and the rigid rotation that the frame
  convention gets wrong.
- **The differences are Abaqus's print precision.** `*EL PRINT` writes stresses
  to 4 significant figures (3.429 against 3.42873 MPa), which sets the 1e-4
  level in the table; the largest absolute difference, 0.004 MPa, is the
  rounding of 50.424 to 50.42. The nodal displacements are printed to 8
  digits, and the free lateral stretches they give agree with the exact values
  to about 1e-7.
- **Abaqus uses C3D8H (hybrid) here; CalculiX uses C3D8.** With K/mu = 100 the
  small-strain Poisson's ratio is 0.4950, just above the 0.495 that Abaqus
  accepts on a non-hybrid element, so its copy of the decks uses the hybrid
  element. Every case is a homogeneous deformation of a compressible material,
  so the hybrid pressure variable takes the same value as the displacement
  pressure and the stress is unchanged. CalculiX has no C3D8H.
- **Warnings.** The shear and rotation runs report 40 and 42 warnings in the
  Abaqus `.msg` file, about two per increment; the `.msg` files were not kept,
  so their content is not recorded here. In both cases every node has a
  prescribed displacement, and the results match the closed form.

To rerun:

1. Copy `runs/single_element/abaqus/` to the Windows VM.
2. Run `run_all.bat` in an Abaqus Command window.
3. Copy the `.dat` files back and run
   `uv run tests/single_element.py --ccx bin/ccx_2.23_umat_neohooke --collect-abaqus`.
   Abaqus's `*NODE PRINT` leaves out nodes whose values are all zero, and the
   script treats them as fixed.

## Step 2.2: finite-strain viscoelasticity

`src/umat_visco.f` adds Prony-series relaxation to the Neo-Hookean model: the
deviatoric (shape-changing) stress relaxes, the volumetric stress stays elastic.
It reproduces Abaqus's `*HYPERELASTIC` with `*VISCOELASTIC, TIME=PRONY`
(relaxation in shear only, k_i = 0), so the built-in model is again the
independent Abaqus reference.

**Model.** With Fbar = J^(-1/3) F, tau0_D = 2 C10 dev(Bbar) the instantaneous
deviatoric Kirchhoff stress, and S0 = Fbar^-1 tau0_D Fbar^-T = 2 C10 (I - I1bar/3 Cbar^-1)
that stress pulled back to the reference configuration:

    tau(t) = tau_vol(J) + tau0_D - dev[ Fbar (sum_i h_i) Fbar^T ]
    h_i(t) = int_0^t (g_i / tau_i) exp(-(t - s) / tau_i) S0(s) ds

C10 is the instantaneous constant; the fully relaxed material is Neo-Hookean
with C10 (1 - sum g_i). The internal stresses h_i live in the reference
configuration, so a rigid rotation turns the relaxing stress with the body.
This is the Abaqus form; how it differs from the textbook form, and how that
was found, is in [The formulation Abaqus uses](#the-formulation-abaqus-uses-the-main-finding).

**Update.** Over an increment S0 is taken as linear in time, for which the
convolution integral is exact (x = dt/tau_i, r = (1 - e^-x)/x):

    h_i(n+1) = e^-x h_i(n) + g_i (r - e^-x) S0(n) + g_i (1 - r) S0(n+1)

so tau = tau_vol + (1 - A) tau0_D - dev(T), with A = sum g_i (1 - r),
T = Fbar H Fbar^T and H fixed during the increment. The scheme is second order
in the time step.

**Tangent.** T is the push-forward of a fixed tensor by Fbar, so the Jaumann
tangent of dev(T) has the same form as the deviatoric Neo-Hookean tangent with
T in place of 2 C10 Bbar:

    K(T) = 1/2 (d_ik T_jl + T_ik d_jl + d_il T_jk + T_il d_jk)
           - 2/3 (T_ij d_kl + d_ij T_kl) + 2/9 tr(T) d_ij d_kl
    DDSDDE = [(1 - A) C_iso + C_vol - K(T)] / J

where C_iso and C_vol are the Step 2.1 tangent split into its deviatoric and
volumetric parts. The CalculiX build uses U instead of F (corotated frame,
`-DCCX_COROT`), with U = sqrt(C) from a Jacobi eigen-decomposition.

**Inputs.** `PROPS = C10, D1, g_1, tau_1, g_2, tau_2, ...` (up to 10 terms);
`STATEV` holds h_i (6 per term) and S0 at the start of the increment (6), so
`*DEPVAR` = 6 (N + 1). Test constants: C10 = 0.5 MPa, D1 = 0.02 /MPa as in Step
2.1, with (g, tau) = (0.3, 0.2 s) and (0.2, 2 s): half the shear stiffness
relaxes, on two time scales.

### 1. Material-point driver (`tests/test_visco_point.py`)

`tests/driver_visco.f90` carries the state variables from increment to
increment, as Abaqus does, and can also make trial calls from a fixed state for
the finite-difference tangent. The test runs both builds over 8 random
histories of 12 increments each (large stretch and rotation, time increments
from 1e-6 to 1 s, so dt/tau runs from 5e-6 to 5):

| Check | Max relative difference |
|---|---|
| Abaqus build: stress vs NumPy implementation of the update (`ref/visco.py`) | 7.2e-15 |
| Abaqus build: DDSDDE vs analytic tangent | 2.4e-15 |
| Abaqus build: DDSDDE vs finite-difference Jaumann tangent | 7.4e-07 |
| CalculiX build: stress vs R^T sigma R | 7.4e-15 |
| CalculiX build: DDSDDE vs corotated tangent | 3.1e-15 |
| Near-instant stretch vs Neo-Hookean with C10 | 9.4e-12 |
| After an 80 s hold vs Neo-Hookean with C10 (1 - sum g) | 6.8e-16 |

**Time integration against the continuum model.** For a 1 s ramp of combined
stretch, shear and 60-degree rotation followed by a hold, the stress is
compared with the hereditary integral evaluated by adaptive quadrature, which
does not use the incremental update at all:

| Increments per second | Error at t = 1 s (end of ramp) | Error at t = 3 s (hold) |
|---|---|---|
| 10 | 6.8e-06 | 5.7e-07 |
| 20 | 1.7e-06 | 1.4e-07 |
| 40 | 4.3e-07 | 3.5e-08 |
| 80 | 1.1e-07 | 8.9e-09 |
| 160 | 2.7e-08 | 2.2e-09 |

The error falls by exactly 4 per halving: second order, as designed.

### 2. Single-element relaxation tests in CalculiX and Abaqus (`tests/single_element_visco.py`)

One unit cube, NLGEOM, fixed increments of 0.01 s while loading and 0.05 s in
the hold, to 40 s (20 times the longest relaxation time). CalculiX runs the
UMAT on C3D8; Abaqus runs its built-in `*HYPERELASTIC, NEO HOOKE,
MODULI=INSTANTANEOUS` + `*VISCOELASTIC, TIME=PRONY` with the same constants on
C3D8H (as in Step 2.1), in `*VISCO` steps with the same fixed increments.
Three cases:

- **Simple shear**, ramped to gamma = 1 over 1 s, then held (every node prescribed).
- **Stretch then rotation**: stretch 1.5 along x over 1 s, then rotated 90 degrees
  about z over the next 1 s while relaxing, then held (every node prescribed).
  The stretch direction ends along y, so the reported quantity is the
  deviatoric sigma_22 - sigma_11; the 50 MPa pressure from J = 1.5 does not
  relax.
- **Uniaxial stretch** 1.5 over 1 s with the lateral faces free, then held. As the
  shear stress relaxes the lateral faces keep moving, so the lateral stretch is
  a result, not an input.

References, none of which use either solver: the hereditary integral by
quadrature for the prescribed F(t) (shear, rotation); for uniaxial, the model
integrated in NumPy with 0.001-0.005 s steps and the lateral stretch solved from
zero lateral stress at every step; and the long-term Neo-Hookean closed form at
the final F. Errors are relative to the largest deviatoric stress in the history.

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

- **CalculiX runs the UMAT exactly as designed.** Against the same update in
  NumPy at the same increments, the stresses agree to the solver's convergence
  tolerance and print precision. The rotation case's 1.6e-5 is about 1e-5 MPa,
  the 7th significant figure of stress components near 50 MPa.
- **The remaining CalculiX difference from the continuum model is the time
  step**: about 1e-5 with 0.05 s increments against a 0.2 s relaxation time,
  the size the second-order study above predicts.
- **Abaqus's built-in model agrees with the continuum model at every output of
  every case to within its own print rounding** (176-192 outputs per case). Abaqus
  prints stresses to 4 significant figures; the last column is the worst
  difference over the whole history divided by half a unit in the 4th figure
  of the largest stress component at that time, so 1.00 means the difference is
  entirely rounding. The 1.6e-2 in the rotation case is 0.005 MPa on components
  near 30-50 MPa.
- **Every case relaxes to the long-term closed form**, and in the uniaxial case
  the free lateral stretch follows: 0.817567 at 40 s in both solvers, the same
  as the reference to 6 digits.
- **The relaxing stress turns with the body.** After the 90-degree rotation the
  stretch-direction stress is in sigma_22 and sigma_12 is zero (4e-15 MPa). The
  dip and overshoot during the rotation are real: the rotation is prescribed
  as a linear interpolation of nodal displacements, so the cube is distorted
  on the way (J drops to 0.75 halfway), and both solvers and the quadrature
  reference show the same transient.
- **The tangent works in CalculiX:** 2 Newton iterations in every increment of
  all three cases (2,720 increments).
- **Abaqus warnings.** As in Step 2.1, the two cases with every node prescribed
  report about one warning per increment in the `.msg` file (980 and 1,111); the
  `.msg` files were not kept. The uniaxial case has none.

To rerun the Abaqus part: copy `runs/visco/abaqus/` to the Windows VM, run
`run_all.bat`, copy the `.dat` files back, and run
`uv run tests/single_element_visco.py --collect-abaqus`. Abaqus prints the total
time to 3 significant figures only (39.75 s appears as 39.7), so the script
rebuilds each output time from the step and increment number.

### The formulation Abaqus uses (the main finding)

The first version of this UMAT used the textbook finite-strain viscoelasticity
of Simo (1987), as presented in Holzapfel's *Nonlinear Solid Mechanics*: the
relaxation acts on the second Piola-Kirchhoff stress and is pushed forward with
F,

    tau = tau_vol + tau0_D - F [ sum_i int k_i(t - s) J(s)^(-2/3) S0(s) ds ] F^T

It passed every check above against its own continuum model, and against
Abaqus it matched the instantaneous response and the fully relaxed state. But
during loading and early relaxation the Abaqus results were off by up to
0.03 MPa, far more than rounding: in simple shear sigma_12 agreed exactly while
all three normal stresses were shifted by the same amount (+0.032 MPa at the end
of the ramp, 4% of the peak), a pure pressure that vanished as the material
relaxed. Abaqus's stress had zero trace; the UMAT's did not, because F h F^T is
not deviatoric.

`tests/abaqus_formulation_check.py` compares the Abaqus histories with four
forms of the model, each evaluated by quadrature (worst difference over the
first 6 s, in MPa and in units of Abaqus's print rounding):

```bash
uv run tests/abaqus_formulation_check.py
```

| Formulation | Simple shear (J = 1) | Stretch then rotation (J from 0.75 to 1.5) |
|---|---|---|
| Simo, textbook: F h F^T | 3.2e-02 (643x) | 3.4e-02 (61x) |
| Pushed forward with Fbar instead of F | 3.2e-02 (643x) | 1.0e-02 (11x) |
| Deviatoric part only, dev(F h F^T) | 4.9e-05 (1.0x) | 3.3e-02 (52x) |
| **Abaqus form: dev(Fbar h Fbar^T)** | **4.9e-05 (1.0x)** | **5.0e-03 (1.0x)** |

- **The deviatoric projection** is what simple shear detects: without it the
  relaxation term adds a pressure.
- **The push-forward with Fbar** is what the rotation case detects, because its
  volume changes: with F, the stored history is weighted by J(t)^(2/3) J(s)^(-2/3),
  the ratio of current to past volume. In simple shear J = 1 and the two agree.
- **Only the combination fits Abaqus to rounding in both cases.** That is
  consistent with the Abaqus Theory Manual, which writes the relaxation in terms
  of the deviatoric Kirchhoff stress and the isochoric part of the relative
  deformation gradient; the comparison here establishes it from Abaqus's own
  output.

The UMAT now implements that form. All four forms have the same instantaneous
and long-term limits, so a check of only those cannot tell them apart; the
normal stresses in simple shear and a history with changing volume can. **A viscoelastic UMAT that reproduces the
relaxed and instantaneous responses can still disagree with the solver's own
model in between**, which is why the tests compare whole histories.

## Step 2.3: calibration and part-level model

### 1. Fit to Treloar's rubber data (`calibration/fit_treloar.py`)

**Data.** Treloar (1944), vulcanised natural rubber (8% sulphur) at 20 C, the
classic data set for hyperelastic fitting, also used by the Abaqus rubber-fitting
benchmark: uniaxial tension (UT), equibiaxial tension (ET) and pure shear (PS),
13 points each, as stretch and nominal stress. `data/treloar_1944_20C.csv` holds
the values transcribed from the `CANNsRUBBERdata.xlsx` workbook of the
[LivingMatterLab/CANN](https://github.com/LivingMatterLab/CANN) repository
(converted there from kg/cm^2 at 0.0980665 MPa per kg/cm^2), with the source in
its header. Original: L. R. G. Treloar, *Trans. Faraday Soc.* 40 (1944) 59-70,
[doi:10.1039/TF9444000059](https://doi.org/10.1039/TF9444000059).

**Model.** Incompressible Neo-Hookean, one constant: the nominal stress is
P = 2 C10 (lam - lam^-2) in UT, 2 C10 (lam - lam^-5) in ET and
2 C10 (lam - lam^-3) in PS. C10 is fitted by least squares (scipy) to all three
modes at once, over the stretches a squeezed seal sees (lam <= 2, 16 points)
and, for contrast, over the full range (39 points).

```bash
uv run calibration/fit_treloar.py   # seconds; writes runs/calibration/
```

![Neo-Hookean fits to Treloar's data](runs/calibration/treloar_fit.png)

| Fit | C10 (MPa) | Shear modulus 2 C10 (MPa) | RMS error, lam <= 2: UT / ET / PS (MPa) | RMS error, full range: UT / ET / PS (MPa) |
|---|---|---|---|---|
| **lam <= 2 (used for the part model)** | **0.1894** | **0.379** | 0.054 / 0.031 / 0.022 | 0.61 / 0.30 / 0.12 |
| Full range | 0.2141 | 0.428 | 0.105 / 0.029 / 0.067 | 0.53 / 0.20 / 0.26 |

- **One constant cannot fit all three modes.** Within lam <= 2, Neo-Hookean
  is about right in equibiaxial tension (within 8%) but 18% stiff in uniaxial
  tension at lam = 1.9: rubber softens at moderate stretch in a way that
  depends on the deformation mode, which needs a second invariant term
  (Mooney-Rivlin) to capture.
- **Neo-Hookean misses the upturn.** Beyond lam of about 5 in UT and 3.5 in ET,
  the chains approach their extensibility limit and the measured stress rises
  steeply; Neo-Hookean stays nearly linear. Fitting the full range only trades
  errors between the regions (UT RMS 0.53 instead of 0.61 MPa, while the
  small-stretch error doubles), so the fit is restricted to the strains of the
  application. Capturing the upturn needs a model such as Yeoh, Arruda-Boyce or
  Ogden.
- **The fitted shear modulus, 0.38 MPa,** is in the range usually reported for
  this rubber (about 0.4 MPa).

**Compressibility.** The UMAT is compressible (D1 = 2/K), while the fit is
incompressible. With the fitted C10, the UMAT's nominal stresses at the 16 fit
points differ from the incompressible curves by at most:

| K/mu | Poisson's ratio | D1 (1/MPa) | Max difference |
|---|---|---|---|
| 100 (Steps 2.1-2.2) | 0.4950 | 5.28e-02 | 1.65% |
| 1000 | 0.4995 | 5.28e-03 | 0.17% |
| 5000 | 0.4999 | 1.06e-03 | 0.04% |

So K/mu = 1000 represents the incompressible fit to 0.2%. Real rubber is closer
to K/mu of several thousand, but the closer to incompressible, the more
fully integrated displacement elements lock volumetrically (CalculiX has no
hybrid elements), so the part model checks the choice.

### 2. O-ring cord squeezed between plates (`part/oring.py`)

**Model.** A 2 mm O-ring cord squeezed 25% between two flat plates, the
standard static seal. Plane strain (the ring diameter is large compared with
the cord), a quarter of the cross-section with symmetry on both axes, pressed
down 0.25 mm over 1 s by a steel plate (E = 200 GPa, 6 linear elements).
Frictionless surface-to-surface penalty contact, K = 1e4 MPa/mm. Rubber: the
Neo-Hookean fit above (C10 = 0.1894 MPa) with K/mu = 1000. The mesh is an
O-grid: a square core and two blocks out to the arc, 3 n^2 elements at level n.
For the relaxation runs the squeeze is held to 40 s with the **illustrative**
Prony series of Step 2.2, (g, tau) = (0.3, 0.2 s), (0.2, 2 s): no public
relaxation data were used, so the time scale is not that of a real seal
compound (whose relaxation runs over hours to years), only the method is.

```bash
./build_ccx_umat.sh                           # bin/ccx_2.23_umat_neohooke
./build_ccx_umat.sh --umat src/umat_visco.f   # bin/ccx_2.23_umat_visco
uv run part/oring.py                          # ~15 min; --report-only re-reads existing results
```

![O-ring: squeeze force, contact pressure, relaxation](runs/oring/oring.png)

Force per unit length of cord (whole cross-section, both halves), peak contact
pressure and contact half-width (deformed position of the outermost node in
contact), all at 25% squeeze:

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

- **The force converges fast; the contact pressure needs a finer mesh.** The
  force is within 0.02% from level 4 (48 elements). The peak pressure moves by
  0.4% between levels 8 and 32; at level 2 (two elements across the contact)
  it is six times too high.
- **The UMAT and CalculiX's built-in Neo-Hookean give the same answer** to every
  printed digit at the part level too, with contact and large rotation of the
  contact faces.
- **Linear full-integration elements lock.** CPE4 is 20% too stiff at level 8
  and still 8% at level 16, with a 35% high peak pressure and a 25% short
  contact: in plane strain, nearly incompressible rubber leaves a
  full-integration linear element too few ways to deform at constant volume.
  The quadratic elements are free of it here; CPE8 (full integration) needs
  one more level than CPE8R for the peak pressure. In a code with hybrid
  elements (Abaqus CPE4H, CPE8H) this is the standard fix; CalculiX has none,
  so CPE8R is the element to use.
- **K/mu = 1000 is converged to 0.1%:** 100 gives 1.2% less force, 5000 0.1%
  more, at a cost: at 5000 CalculiX cut its increments down to 0.005 s and needed
  88 increments instead of 50 and 2.5 times the run time.
- **The penalty is stiff enough:** 1e3 MPa/mm loses 0.24% of the force to
  overclosure, 1e5 changes it by 0.02%.

**Against Lindley's empirical formula.** For a laterally unrestrained O-ring,
Lindley (1967, *J. Inst. Rubber Industry*) fitted f = E d (1.25 r^1.5 + 50 r^6)
per unit length of cord, with r the squeeze ratio and E Young's modulus
(3 mu = 1.136 MPa here). The formula is quoted in sealing references; the
original paper was not checked.

| Squeeze | FE (N/mm) | Lindley (N/mm) | FE / Lindley |
|---|---|---|---|
| 5% | 0.0484 | 0.0318 | 1.52 |
| 10% | 0.1210 | 0.0900 | 1.35 |
| 15% | 0.2172 | 0.1663 | 1.31 |
| 20% | 0.3429 | 0.2614 | 1.31 |
| 25% | 0.5091 | 0.3828 | 1.33 |

Over the working range of a static seal (10-25% squeeze) the FE force has the
same shape as Lindley's and is a nearly constant 1.31-1.35 times higher. That
ratio is close to 4/3 = 1/(1 - nu^2), the plane-strain modulus factor for an
incompressible material, which suggests the E in the empirical formula acts
as an effective modulus that absorbs it; this is a hypothesis, not checked
against the original paper. Below 10% the shapes differ: in plane strain a
cord flattened by a plate stiffens almost linearly at first (the
two-dimensional Hertz problem), while Lindley's r^1.5 is a fit to tests on real
rings.

**Relaxation of the sealing force (CPE8R, level 16):**

| Quantity | End of squeeze (t = 1 s) | t = 40 s | Elastic bounds |
|---|---|---|---|
| Force (N/mm) | 0.3796 | 0.2548 | instantaneous C10: 0.5091; long-term C10 (1 - sum g): 0.2546 |
| Peak contact pressure (MPa) | 0.368 | 0.260 | 0.520; 0.260 |

- **The force is already 25% below the instantaneous elastic value at the end
  of the 1 s squeeze**, because the 0.2 s term relaxes while the seal is being
  compressed, and it then decays to the long-term elastic solution, as it
  must: 0.2548 against 0.2546 N/mm (0.07%, most likely CalculiX's default
  force-residual tolerance). The peak contact pressure follows, from 0.368 to
  0.260 MPa, half the instantaneous elastic value.
- **This is the quantity a seal designer needs**: the sealing force left after
  relaxation, here half the initial value with this Prony series. With a
  compound's measured relaxation spectrum the same model gives the long-term
  sealing force directly.

### 3. Abaqus cross-check (built-in model)

`part/oring.py` writes Abaqus decks with the built-in Neo-Hookean (and
`*VISCOELASTIC` for the relaxation runs) to `runs/oring/abaqus/`, on meshes under
the 1,000-node cap: CPE8RH at levels 4 and 8 and CPE4H at level 8 (hybrid
elements, which Abaqus requires for K/mu = 1000), elastic and viscoelastic,
with `run_all.bat`. Abaqus/Standard Learning Edition 2026; every run completes
with the fixed increments of the CalculiX runs (50 in the squeeze, 195 in the
hold). `uv run part/oring.py --report-only --collect-abaqus` reads the `.dat`
files and adds Abaqus to the table and the plot.

At 25% squeeze, end of the 1 s squeeze (viscoelastic) or the elastic step:

| Model | Abaqus | Abaqus f (N/mm) | Abaqus p_max (MPa) | CalculiX f (N/mm), converged CPE8R level 32 | Difference in f |
|---|---|---|---|---|---|
| Elastic | CPE8RH, level 4 (183 nodes) | 0.5070 | 0.5239 | 0.50915 | -0.42% |
| Elastic | CPE8RH, level 8 (639 nodes) | 0.5086 | 0.5207 | 0.50915 | -0.11% |
| Elastic | CPE4H, level 8 (231 nodes) | 0.5046 | 0.5181 | 0.50915 | -0.89% |
| Viscoelastic, t = 1 s | CPE8RH, level 8 | 0.3790 | 0.3679 | 0.37960 (level 16) | -0.16% |
| Viscoelastic, t = 40 s | CPE8RH, level 8 | 0.2546 | 0.2605 | 0.25478 (level 16) | -0.07% |

- **Abaqus's built-in model and the CalculiX UMAT give the same seal.** The
  difference in force is 0.1% on the finest mesh Abaqus allows, and the peak
  contact pressure agrees to 0.1% (0.5207 against 0.5213 MPa for CalculiX at
  level 8). Over the whole relaxation history the level-8 Abaqus force stays
  within 0.15% of CalculiX after the squeeze and within 0.42% during it; the
  largest relative difference is at t = 0.2 s, where the force is only 0.04
  N/mm and contact is just forming. The plot overlays the Abaqus histories.
- **The remaining difference is the Abaqus mesh, not the material.** Abaqus
  converges from below (0.5070 at level 4, 0.5086 at level 8). If the error
  falls as h^2, Richardson extrapolation of these two gives 0.5091, the
  CalculiX converged value; the 4-digit print limits how far this can be
  pushed, and Abaqus cannot run level 16 (2,415 nodes) under the node cap.
  The CalculiX CPE8R force changes by less than 0.02% from level 4 to level
  32, so the hybrid element is the one still converging at these meshes.
- **The hybrid linear element does not lock.** Abaqus CPE4H at level 8 is 0.9%
  below the converged force, while CalculiX's CPE4 on the same mesh is 20%
  above it. This is the locking found in section 2, removed by the pressure
  field; CalculiX has no hybrid elements, so there the remedy is the
  quadratic element.
- **Relaxation matches as well.** Both codes reach the long-term elastic
  force, 0.2546 N/mm, by 40 s (Abaqus 0.2546, CalculiX 0.25478 at level 16),
  which together with the single-element results of step 2.2 checks the
  viscoelastic UMAT at part level with contact.

## Build and run

```bash
brew install gcc arpack pkg-config          # gfortran, ARPACK eigen-solver library
./build_ccx_umat.sh                          # ~2 min: downloads ccx 2.23 + SPOOLES, builds bin/ccx_2.23_umat_neohooke
uv run tests/test_material_point.py          # seconds
uv run tests/single_element.py --ccx bin/ccx_2.23_umat_neohooke

./build_ccx_umat.sh --umat src/umat_visco.f  # builds bin/ccx_2.23_umat_visco
uv run tests/test_visco_point.py             # seconds
uv run tests/single_element_visco.py         # ~20 s
uv run tests/abaqus_formulation_check.py     # needs the Abaqus .dat files
uv run calibration/fit_treloar.py            # Step 2.3 fit to Treloar's data
uv run part/oring.py                         # Step 2.3 O-ring, ~15 min
```

`build_ccx_umat.sh` mirrors the Homebrew formula (same sources, patches and
compiler flags), replaces ccx's empty `umat.f` with the chosen UMAT
(`--umat src/....f`), and adds `-DCCX_COROT`. In a deck, select the UMAT with a
material name starting with `ABAQUSNL` (finite strain) and
`*USER MATERIAL, CONSTANTS=...`, plus `*DEPVAR` for a UMAT with state
variables. The output binary is named after the UMAT source. The tests run ccx on one thread (see
`verification/README.md` on multithreaded ccx 2.23).

Tested with CalculiX 2.23 on macOS (Apple silicon, Homebrew gfortran from gcc 16)
and CalculiX 2.21 on Linux (gfortran 13); both give the results above to every
printed digit.

## Notes on the CalculiX interface

From the ccx 2.23 manual (section 8.5.2) and `umat_abaqusnl.f`:

- `ABAQUS` + name calls the routine with small-strain kinematics; `ABAQUSNL` +
  name with finite strain (corotated logarithmic strain in, corotated Cauchy
  stress out). The prefix is removed before the name reaches the routine.
- Not supplied: `SSE, SPD, SCD, RPL, DDSDDT, DRPLDE, DRPLDT, PREDEF, DPRED, DROT,
  PNEWDT, CELENT, LAYER, KSPT`. Both UMATs compute stress from `DFGRD1`,
  `DTIME` and `STATEV` alone, so they need none of them.
- `STATEV` is reset to its value at the start of the increment before every
  call (`xstate = xstateini`), and `DTIME` is the increment's time, so a
  history-dependent UMAT can update its state in place, as in Abaqus.
- CalculiX symmetrizes DDSDDE (21 constants instead of 36) and maps it to its
  own tangent with U^-1, which is exact for the stress but only approximate for
  the tangent; convergence was still two Newton iterations per increment here.
