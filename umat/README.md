# User material subroutines (UMATs) verified in CalculiX and Abaqus

Project 2 of the portfolio: user material subroutines (UMATs) written to the
**Abaqus/Standard interface**, compiled into **CalculiX** (ccx, open source), and
verified at three levels: a material-point driver, single-element tests against
closed-form solutions, and cross-checks against the built-in models in CalculiX
and Abaqus.

| Step | Material | Status |
|---|---|---|
| 2.1 | Compressible Neo-Hookean hyperelasticity | Done: CalculiX and Abaqus |
| 2.2 | Finite-strain viscoelasticity (Prony series) on top of 2.1 | CalculiX verified; Abaqus cross-check pending |
| 2.3 | Part-level model (e.g. button dome or O-ring) and parameter fit to test data | Planned |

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
It is the Simo (1987) model, the same continuum model as Abaqus's
`*HYPERELASTIC` with `*VISCOELASTIC, TIME=PRONY` (relaxation in shear only,
k_i = 0), so the built-in model can serve as the Abaqus reference again.

**Model.** With S0 = 2 C10 [J^(-2/3) I - I1bar/3 C^-1], the instantaneous
isochoric second Piola-Kirchhoff stress (F S0 F^T is the deviatoric part of the
instantaneous Kirchhoff stress):

    tau(t) = tau_vol(J) + F S0 F^T - F (sum_i h_i) F^T
    h_i(t) = int_0^t (g_i / tau_i) exp(-(t - s) / tau_i) S0(s) ds

C10 is the instantaneous constant; the fully relaxed material is Neo-Hookean
with C10 (1 - sum g_i). The internal stresses h_i live in the reference
configuration, so a rigid rotation turns the relaxing stress with the body.

**Update.** Over an increment S0 is taken as linear in time, for which the
convolution integral is exact (x = dt/tau_i, r = (1 - e^-x)/x):

    h_i(n+1) = e^-x h_i(n) + g_i (r - e^-x) S0(n) + g_i (1 - r) S0(n+1)

so the stress is tau = tau_vol + (1 - A) F S0 F^T - F H F^T, with A = sum g_i (1 - r)
and H fixed during the increment. The scheme is second order in the time step.

**Tangent.** F H F^T is a push-forward of a fixed tensor, so its Jaumann
tangent is only the geometric term 1/2 (d_ik T_jl + T_ik d_jl + d_il T_jk + T_il d_jk)
with T = F H F^T, and

    DDSDDE = [(1 - A) C_iso + C_vol - geometric term] / J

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
| Abaqus build: DDSDDE vs analytic tangent | 2.6e-15 |
| Abaqus build: DDSDDE vs finite-difference Jaumann tangent | 7.3e-07 |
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
| 10 | 1.4e-05 | 1.4e-06 |
| 20 | 3.5e-06 | 3.5e-07 |
| 40 | 8.7e-07 | 8.7e-08 |
| 80 | 2.2e-07 | 2.2e-08 |
| 160 | 5.5e-08 | 5.4e-09 |

The error falls by exactly 4 per halving: second order, as designed.

### 2. Single-element relaxation tests in CalculiX (`tests/single_element_visco.py`)

One C3D8 unit cube, NLGEOM, fixed increments of 0.01 s while loading and 0.05 s
in the hold, to 40 s (20 times the longest relaxation time). Three cases:

- **Simple shear**, ramped to gamma = 1 over 1 s, then held (every node prescribed).
- **Stretch then rotation**: stretch 1.5 along x over 1 s, then rotated 90 degrees
  about z over the next 1 s while relaxing, then held (every node prescribed).
  The stretch direction ends along y, so the reported quantity is the
  deviatoric sigma_22 - sigma_11; the 50 MPa pressure from J = 1.5 does not
  relax.
- **Uniaxial stretch** 1.5 over 1 s with the lateral faces free, then held. As the
  shear stress relaxes the lateral faces keep moving, so the lateral stretch is
  a result, not an input.

References, none of which use CalculiX: the hereditary integral by quadrature
for the prescribed F(t) (shear, rotation); for uniaxial, the model integrated in
NumPy with 0.001-0.005 s steps and the lateral stretch solved from zero lateral
stress at every step; and the long-term Neo-Hookean closed form at the final F.
Errors are relative to the largest deviatoric stress in the history.

![Single-element relaxation: CalculiX + UMAT vs references](runs/visco/relaxation.png)

| Case | Quantity | End of loading: FE / reference | t = 40 s: FE / long-term closed form | Max error vs continuum | Max error vs same-increment update |
|---|---|---|---|---|---|
| Simple shear | sigma_12 | 0.72798 / 0.72798 | 0.50000 / 0.50000 | 1.2e-05 | 6.8e-08 |
| Stretch then rotation | sigma_22 - sigma_11 | 0.31349 / 0.31349 | 0.31797 / 0.31798 | 4.4e-05 | 1.5e-05 |
| Uniaxial, lateral free | sigma_11 | 1.09956 / 1.09955 | 0.78734 / 0.78734 | 3.9e-06 | 6.6e-07 |

- **CalculiX runs the UMAT exactly as designed.** Against the same update in
  NumPy at the same increments, the stresses agree to the solver's convergence
  tolerance and print precision. The rotation case's 1.5e-5 is about 1e-5 MPa,
  the 7th significant figure of stress components near 50 MPa.
- **The remaining difference from the continuum model is the time step**: 1e-5
  of the peak with 0.05 s increments against a 0.2 s relaxation time, the size
  the second-order study above predicts.
- **Every case relaxes to the long-term closed form**, and in the uniaxial case
  the free lateral stretch follows: 0.817567 at 40 s, the same as the
  reference to 6 digits (5e-8 at most over the history).
- **The relaxing stress turns with the body.** After the 90-degree rotation the
  stretch-direction stress is in sigma_22 and sigma_12 is zero (4e-15 MPa). The
  dip and overshoot during the rotation are real: the rotation is prescribed
  as a linear interpolation of nodal displacements, so the cube is distorted
  on the way (J drops to 0.75 halfway), and the quadrature reference shows the
  same transient.
- **The tangent works in CalculiX:** 2 Newton iterations per increment in every
  increment of all three cases (2,640 increments).

### 3. Abaqus cross-check (built-in model)

`tests/single_element_visco.py` also writes the three cases with Abaqus's
built-in `*HYPERELASTIC, NEO HOOKE, MODULI=INSTANTANEOUS` and
`*VISCOELASTIC, TIME=PRONY` (same constants, k_i = 0) to
`runs/visco/abaqus/`, with `run_all.bat`. They use C3D8H elements (as in Step
2.1) and `*VISCO` steps with fixed increments equal to the CalculiX ones.
Pending: run them on the VM, copy the `.dat` files back, and run
`uv run tests/single_element_visco.py --collect-abaqus`.

## Build and run

```bash
brew install gcc arpack pkg-config          # gfortran, ARPACK eigen-solver library
./build_ccx_umat.sh                          # ~2 min: downloads ccx 2.23 + SPOOLES, builds bin/ccx_2.23_umat_neohooke
uv run tests/test_material_point.py          # seconds
uv run tests/single_element.py --ccx bin/ccx_2.23_umat_neohooke

./build_ccx_umat.sh --umat src/umat_visco.f  # builds bin/ccx_2.23_umat_visco
uv run tests/test_visco_point.py             # seconds
uv run tests/single_element_visco.py         # ~20 s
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
