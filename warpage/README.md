# Project 5: warpage from thermal-expansion mismatch

Electronic assemblies are stacks of materials that expand at different rates:
silicon ($\alpha \approx 2.6$ ppm/K), copper (17 ppm/K), board laminate and
mold compound (10 to 60 ppm/K). Cooling from the molding or soldering temperature
bends the stack: the package and the board warp, and the solder joints and
interfaces between them are strained. This project builds a warpage model in
**CalculiX**, verified first against closed-form solutions.

Units: mm, N, MPa, K.

## Plan

| Step | Content | Reference | Status |
|---|---|---|---|
| 5.1 | Verification: free thermal expansion, bimaterial strip and plate, thin film, free-edge stresses | Closed-form multilayer solution, Timoshenko (1925), Stoney (1909), equilibrium | Done |
| 5.2 | Molded package: silicon die on a substrate in mold compound, stress-free at the molding temperature; warpage from 25 to 260 °C through the compound's glass transition; total-form and incremental thermoelasticity (a UMAT) | Multilayer solution, total and incremental; mesh; Abaqus deck | Done |
| 5.3 | The package soldered to a board: joint strains over −40/125 °C, board warpage | Distance-to-neutral-point estimate; free package | Done |
| 5.4 | Large deflection: bifurcation of a thin bilayer plate; is small deflection good enough for the package? | Ritz model written independently | Done |

## Step 5.1: verification (`bimaterial.py`)

**Closed form.** For a free stack of layers bonded together, with strain linear
through the thickness, $\varepsilon(z) = \varepsilon_0 + \kappa z$, zero net force
and zero net moment give two linear equations for $\varepsilon_0$ and $\kappa$:

```math
\sum_i \bar E_i \int_{z_i}^{z_{i+1}} \left(\varepsilon_0 + \kappa z - \varepsilon_i^{th}\right) \begin{Bmatrix} 1 \\ z \end{Bmatrix} dz = \begin{Bmatrix} 0 \\ 0 \end{Bmatrix}
```

with the layer modulus and free thermal strain for each kind of bending:

| Mode | $\bar E_i$ | $\varepsilon_i^{th}$ |
|---|---|---|
| Beam (narrow strip, uniaxial) | $E_i$ | $\alpha_i \Delta T$ |
| Plane strain | $E_i/(1 - \nu_i^2)$ | $(1 + \nu_i)\,\alpha_i\Delta T$ |
| Plate (equibiaxial) | $E_i/(1 - \nu_i)$ | $\alpha_i \Delta T$ |

For two layers in the beam mode this is Timoshenko's bi-metal formula (both give
$\kappa$ = 2.159135e-3 /mm in case B). Materials, nominal room-temperature values:
silicon $E = 130$ GPa, $\nu = 0.28$, $\alpha = 2.6$ ppm/K; copper $E = 120$ GPa,
$\nu = 0.34$, $\alpha = 17$ ppm/K.

**FE models.** Quarter models of the layered block (symmetry on $x = 0$ and
$y = 0$, $u_z = 0$ at the centre), C3D20R, 2 to 4 elements through each layer;
uniform temperature change, small deflection. The curvature is fitted to the
deflection of the centre line over the middle half of the span, away from the
free edges.

![Step 5.1 verification](runs/bimaterial/bimaterial.png)

### A. Free thermal expansion

A 1 mm copper cube, and a block with a temperature-dependent $\alpha(T)$ that
steps from 10 to 40 ppm/K between 140 and 160 °C (like a mold compound at its
glass transition), reference temperature $T_\mathrm{ref} = 25$ °C:

| Case | FE strain | Expected | FE stress |
|---|---|---|---|
| Copper, 25 → 125 °C | 1.700000e-3 | 1.700000e-3 | < 1e-11 MPa |
| $\alpha(T)$, 25 → 175 °C | 6.000000e-3 | 6.000000e-3 | < 1e-11 MPa |
| $\alpha(T)$, 175 → 25 °C | -6.000000e-3 | -6.000000e-3 | < 1e-11 MPa |
| $\alpha(T)$, 175 → 100 °C | -5.250000e-3 | -5.250000e-3 | < 1e-11 MPa |

**CalculiX uses the secant definition**, as Abaqus does: the tabulated
$\alpha(T)$ is the mean expansion from the reference temperature $T_\mathrm{ref}$
(`ZERO=` on `*EXPANSION`), and a start at $T_0 \ne T_\mathrm{ref}$ is corrected for:

```math
\varepsilon^{th} = \alpha(T)\,(T - T_\mathrm{ref}) - \alpha(T_0)\,(T_0 - T_\mathrm{ref})
```

**Pitfall for step 5.2.** Datasheets give a mold compound's expansion as two
*instantaneous* (tangent) values, CTE1 below the glass transition and CTE2 above
it. Entered as they are, the same table gives 6.0e-3 from 25 to 175 °C where the
tangent reading, $\int \alpha\,dT$, gives 2.25e-3: 2.7 times the strain. Tangent
values must be converted to secant ones first,
$\alpha_\mathrm{sec}(T) = \frac{1}{T - T_\mathrm{ref}} \int_{T_\mathrm{ref}}^{T} \alpha_\mathrm{tan}\,dT$.

### B. Silicon on copper, strip to plate

0.5 mm silicon on 0.5 mm copper, 20 mm long, cooled by 100 K, width from a
quarter of the thickness to a square plate:

| Width / thickness | 0.25 | 0.5 | 1 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|---|---|
| Curvature, FE / plate formula | 0.9997 | 0.9998 | 0.9998 | 0.9999 | 1.0000 | 1.0000 | 1.0000 |
| Si top-surface $\sigma_{xx}$ (MPa) | 44.2 | 50.6 | 63.5 | 65.1 | 64.9 | 64.9 | 64.9 |
| Si top-surface $\sigma_{yy}$ (MPa) | -4.3 | 7.8 | 58.1 | 64.8 | 64.9 | 64.9 | 64.9 |

Closed form: $\sigma_{xx}$ = 47.7 MPa (beam), 64.9 MPa (plate).

- **The curvature does not depend on the width.** In the closed form the
  moduli enter only as the ratio of the two layers', so going from $E$ to
  $E/(1 - \nu)$ changes the curvature only through the difference in Poisson's
  ratio: the beam and plate formulas differ by 0.04%. The FE matches both at
  every width.
- **The stress does.** A narrow strip is free to contract sideways; once the
  width exceeds about the thickness, the layers are held equibiaxially and are
  stiffer by $1/(1 - \nu)$. The silicon surface stress rises by 36% at the same
  curvature, and the FE reaches the plate value within 0.3% from a width of
  twice the thickness. Measuring warpage says little about the die stress
  unless the geometry is known.

### C. Thin film on a substrate: Stoney's formula

A copper film on 0.5 mm silicon, square plate 10 mm, cooled by 100 K, against
the exact solution (plate mode) and Stoney's formula,
$\kappa = 6 \bar E_f h_f \Delta\alpha\Delta T / (\bar E_s h_s^2)$:

| $h_f / h_s$ | 0.5 | 0.2 | 0.1 | 0.04 | 0.02 |
|---|---|---|---|---|---|
| FE / exact | 0.9996 | 0.9993 | 0.9992 | 0.9995 | 0.9997 |
| Stoney / exact | 3.39 | 1.73 | 1.33 | 1.13 | 1.06 |

- **The FE matches the exact solution within 0.08%**, also with film elements 50
  times longer than they are thick.
- **Stoney's formula needs a much thinner film than usually assumed** when the
  film is as stiff as the substrate (here $\bar E_f = 182$ and $\bar E_s = 181$
  GPa): it is 6% high at a film 2% of the substrate thickness, the error
  growing about 3 times as fast as the thickness ratio.

### D. Free-edge stresses at the interface

The interface carries the mismatch from one layer to the other as shear, all of
it within about half a millimetre of the free edge. Plane strain (CPE8), the
strip of case B, the mesh graded towards the corner where the interface meets
the free edge:

| Edge element (mm) | Peel at the corner (MPa) | Largest interface shear (MPa) | $\int \tau\,dx$ / layer force |
|---|---|---|---|
| 0.1 | 3.4 | 57.4 | 0.981 |
| 0.05 | 2.9 | 76.7 | 1.007 |
| 0.025 | 3.6 | 84.3 | 1.007 |
| 0.0125 | 4.7 | 88.2 | 1.005 |
| 0.00625 | 5.9 | 90.6 | 1.003 |

- **Equilibrium holds:** the interface shear integrates to the axial force in
  each layer, 16.82 N/mm (0.3% on the finest mesh), and the curvature matches the
  plane-strain closed form to 5 digits.
- **The corner values do not converge.** The corner where two materials meet a
  free edge is a stress singularity: the peel stress there grows by about 1.26
  times per halving of the element, and the largest shear by ever smaller steps
  (7.6, 3.9, 2.4 MPa). Silicon and copper have similar elastic constants, so the
  singularity is weak, but no mesh gives "the" peak stress there. Stresses for
  design should be read at a fixed distance from the edge, or as an integral
  (the force the interface carries), not as the corner peak.

## Step 5.2: warpage of a molded package (`package.py`)

![Package warpage against temperature](runs/package/package.png)

**Package.** A mold-array package, quarter model with symmetry. The dimensions and
properties are typical values, not those of a specific product.

| Part | Size (mm) | $E$ | $\nu$ | Expansion (tangent) |
|---|---|---|---|---|
| Substrate (BT laminate, in-plane equivalent) | 12 × 12 × 0.36 | 26 GPa | 0.20 | 15 ppm/K |
| Die (silicon), centred | 8 × 8 × 0.30 | 130 GPa | 0.28 | 2.6 ppm/K |
| Mold compound (EMC), over the whole package | 0.70 above the substrate | 22 GPa below 120 °C, 1.5 GPa from 140 °C | 0.30 | 9 ppm/K below 125 °C, 35 ppm/K above 135 °C |

The package is stress-free at the molding temperature, 175 °C, and is then
taken anywhere from 25 °C (room) to 260 °C (reflow peak). C3D20R, 0.5 mm in
plane, 3 elements through each of the substrate, the die level and the mold
over the die (6,331 nodes). Warpage is reported as the corner of the package's
bottom face minus its centre: positive means corners up.

### Total form or incremental: the answer at room temperature depends on it

CalculiX's `*ELASTIC` with temperature-dependent data is a **total** law:

```math
\boldsymbol\sigma = \mathbb C(T) : \left(\boldsymbol\varepsilon - \boldsymbol\varepsilon^{th}(T)\right)
```

A single element held fixed and heated from 25 to 200 °C, with $E$ falling from
1000 to 100 MPa, gives $\sigma = -E(200)\,\alpha\,(200 - 25) = -0.175$ MPa: the
whole thermal strain loaded at the current modulus. For a mold compound cooled
from 175 °C, that means the large shrinkage above the glass transition, which
happens while the compound is soft, is loaded at its room-temperature stiffness.

The **incremental** law loads each part of the thermal strain at the modulus it
happens at:

```math
d\boldsymbol\sigma = \mathbb C(T) : \left(d\boldsymbol\varepsilon - \alpha(T)\,dT\,\mathbf I\right)
```

This is closer to a real mold compound, which is viscoelastic and relaxes
quickly above its glass transition. CalculiX has no such option, so it was
added as a UMAT with the Project 2 tooling
([`umat/src/umat_thermoelastic.f`](../umat/src/umat_thermoelastic.f)):

- **Exact within an increment** for a strain linear in temperature:
  $\Delta\boldsymbol\sigma = \bar{\mathbb C}\,\Delta\boldsymbol\varepsilon - \int \mathbb C\,\alpha\,dT\,\mathbf I$,
  with $\bar{\mathbb C}$ the mean stiffness over the increment.
- **Temperature at the start of the increment kept in a state variable.**
  CalculiX passes the temperature at the *end* of the increment with
  `DTEMP` = 0, where Abaqus passes the start and the increment. The UMAT works
  with either.
- **Verified on one element:** held fixed and heated 25 → 200 °C it gives
  −1.075000 MPa ($= -\int E\,\alpha\,dT$) and returns to zero on cooling; free,
  it expands by exactly $\int \alpha\,dT$ = 4.000e-3 and returns to zero.

| T (°C) | Corner warpage, total (µm) | Corner warpage, incremental (µm) | Si top stress at the centre, total / incremental (MPa) |
|---|---|---|---|
| 25 | **+16.3** | **−35.0** | −143.5 / −60.1 |
| 100 | +31.7 | −16.0 | −100.0 / −23.3 |
| 125 | +31.8 | −9.1 | −75.7 / −11.8 |
| 135 | +11.2 | −9.6 | −33.8 / −4.5 |
| 145 | −8.1 | −8.5 | −2.1 / −1.6 |
| 175 | 0 | 0 | 0 / 0 |
| 260 | +32.1 | +28.5 | −3.9 / −0.2 |

- **Above the glass transition the two laws agree** (within 11% in warpage):
  the compound is soft, and the warpage is set by the die on the substrate.
  It grows to +32 µm (corners up) at the 260 °C reflow peak.
- **Below it they disagree in sign.** The total law gives a package that warps
  corners up at room temperature, with a warpage that peaks at 115 °C and
  reverses near 140 °C; the incremental law gives corners down (−35 µm), with no
  reversal below the molding temperature. It also gives 2.4 times less stress in
  the die. A warpage simulation with temperature-dependent elastic data must
  say which law it uses; the measured warpage of a real compound (viscoelastic,
  with cure shrinkage, not modelled here) will lie between the two and has to
  decide.
- **The FE follows the closed form in both laws.** The curvature at the package
  centre is compared with the multilayer solution of the die stack (substrate,
  die, mold), in the total form and integrated incrementally:

| T (°C) | 25 | 100 | 125 | 145 | 200 | 260 |
|---|---|---|---|---|---|---|
| Total: FE / closed form (1/m) | −0.466 / −0.529 | −0.838 / −0.860 | −0.763 / −0.755 | 0.512 / 0.504 | −0.458 / −0.449 | −1.677 / −1.636 |
| Incremental: FE / closed form (1/m) | 1.366 / 1.319 | 0.852 / 0.835 | 0.662 / 0.654 | 0.522 / 0.513 | −0.451 / −0.442 | −1.592 / −1.558 |

  The differences, 2 to 4% (12% where the total-form curvature is a small
  difference of large terms, at 25 °C), are the finite size of the die: its
  half-width is only 3.8 times the package thickness. A two-region estimate of
  the corner warpage (the die stack's curvature out to the die corner, the
  mold-only stack's beyond; figure, dashed) follows the FE within 3 µm below
  125 °C in the total law and within 6 to 7 µm in the incremental one. Above
  the glass transition it is about 40% high: the 2 mm band of mold around the
  die is too narrow to take its own stack's curvature.

### Checks

- **Mesh:** 0.25 mm in plane and 6 elements per layer (45,925 nodes) changes
  the warpage by at most 0.25 µm (0.8%).
- **Element:** C3D8I on a 0.67 mm mesh (700 nodes, the mesh of the Abaqus
  deck) is within 4% of C3D20R.
- **Incremental integration:** cooling to 25 °C and heating back give the same
  warpage at every temperature to 4 digits, as they must; 10 K increments
  instead of 2.5 K change it by at most 0.28 µm.
- **Abaqus:** `runs/package/abaqus/pkg_c3d8i.inp` is the total-form model under
  the Learning Edition's 1,000-node cap, for the cross-check
  (`uv run package.py --collect-abaqus` reads the `.dat` back). The Learning
  Edition does not run user subroutines, so the incremental model is CalculiX
  only.

### Pitfall: tangent expansion data

Entered without the conversion of step 5.1, the datasheet's tangent values make
the total-form room-temperature warpage −36.4 µm instead of +16.3 µm: wrong in
sign, and by coincidence close to the incremental answer (−35.0 µm). Both
neglect the compound's shrinkage above the glass transition: the unconverted
table by mistake, the incremental law because the compound is soft then. Through
the transition they differ (+3.7 against −8.6 µm at 130 °C).

## Step 5.3: the package on a board (`assembly.py`)

**Model.** The package of step 5.2 soldered to a board, quarter model with
symmetry, C3D20R (21,493 nodes):

| Part | Size | $E$ | $\nu$ | Expansion |
|---|---|---|---|---|
| Board, FR-4 (in-plane equivalent, isotropic) | 40 × 40 × 1.6 mm | 22 GPa | 0.15 | 16 ppm/K |
| Joints, SAC305 solder | 14 × 14 array, 0.8 mm pitch; 0.4 × 0.4 mm columns (the area of a 0.45 mm neck), 0.3 mm stand-off | 45 GPa | 0.35 | 21 ppm/K |
| Package | as step 5.2 | | | |

The joints freeze at the solder's solidus, 217 °C. From there the assembly is
stress-free: the package's own warpage at 217 °C does not load the joints, and
in linear elasticity it only adds to the package's shape. The assembly then goes
to 125, 25 and −40 °C; −40/125 °C is the cycle of board-level reliability tests.
The joint shear is the in-plane displacement of the joint's top face relative to
its bottom face (face averages) over the stand-off; the axial strain likewise.

**Reference: the distance-to-neutral-point (DNP) estimate** (Engelmaier), with
the package and board taken as rigid, so the joints take all of the mismatch:

```math
\Delta\gamma = \frac{L_D\,\left(\alpha_{board} - \alpha_{package}\right)\Delta T}{h}
```

$L_D$ the joint's distance from the package centre, $h$ the stand-off. The
package's effective expansion is that of the free package's bottom face from the
step 5.2 model: 9.9 ppm/K on average in the total form, 10.6 in the incremental
one (8.7 to 12.3 over the joint positions: the die holds the centre back).

![Joint strains and assembly warpage](runs/assembly/assembly.png)

Corner joint ($L_D$ = 7.35 mm), the −40/125 °C range:

| Model | Shear range | DNP estimate | FE / estimate | Axial strain range |
|---|---|---|---|---|
| Mold compound in the total form | 0.56% | 1.73% | 0.32 | 0.52% |
| Same, refined through the thickness (31,937 nodes) | 0.57% | 1.73% | 0.33 | 0.53% |
| Mold compound incremental (UMAT) | 0.65% | 1.60% | 0.41 | 0.54% |
| Incremental, solder modulus ÷ 10 | 1.08% | 1.60% | 0.67 | 0.93% |

- **The corner joints carry the largest shear**, rising with the distance from
  the centre as the DNP estimate says, but at a third to two fifths of it.
- **The package and the board are not rigid.** Elastic solder columns covering
  25% of the array area are stiff enough that the board and the package deform
  locally and the assembly bends, which takes much of the mismatch. With the
  solder modulus divided by 10, a stand-in for the creep relaxation of real
  solder during a dwell, the joints take two thirds of the estimate. The elastic
  model and the rigid-body estimate bracket the joint strain; a creep model of
  the solder would be needed to place it.
- **The corner joints are also pulled and pushed**: the axial strain range is
  close to the shear range, because the package and the board bend
  differently.
- **The mold compound's law matters less here than in step 5.2.** Between −40
  and 125 °C the compound is below its glass transition and nearly elastic: the
  two laws differ by 16% in the joint shear range. They differ more in the
  assembly's warpage (board corner, 20 mm from the centre, −29 to −91 µm from
  125 to −40 °C incremental, against −7 to −60 µm in the total form).
- **Mesh:** refining through the thickness (6 elements through the board and
  the joints instead of 4 and 3) changes the shear range by 2%.

**Limits.** Elastic solder, so no creep or plasticity: the strain ranges are a
starting point for a fatigue model, not a life. The joints are square columns,
so the stress concentration where a real ball meets its pad is not resolved;
the face-averaged strain is the robust measure. The board is a homogeneous,
isotropic laminate, without copper layers or its larger expansion through the
thickness.

## Step 5.4: large deflection (`bifurcation.py`)

### a. Bifurcation of a thin bilayer plate

Small-deflection theory gives a stack of layers a spherical shape, the same
curvature in every direction, however large the mismatch. With large deflection,
bending in one direction stretches the mid-plane in the other; past a critical
mismatch the plate snaps towards a cylinder.

**Model.** Silicon on copper, 0.05 + 0.05 mm, 20 × 20.2 mm, cooled by up to
100 K. The plate is 1% longer in $y$: a perfect square has no preferred
direction, and the small imperfection picks one, as a real plate's would.

- **CalculiX:** NLGEOM, quarter model, C3D20R 0.5 mm, 2 elements per layer, one
  step per temperature.
- **Ritz model**, written independently of the FE: the von Kármán energy of the
  laminate (membrane, coupling and bending stiffness $\mathbf A$, $\mathbf B$,
  $\mathbf D$ and the thermal resultants) integrated over the whole plate with
  polynomial fields, $w$ to fourth order and $u$, $v$ to fifth, minimized
  numerically and followed in temperature from one solution to the next:

```math
U = \int_A \left[\tfrac12\,\boldsymbol\varepsilon^T\mathbf A\boldsymbol\varepsilon + \boldsymbol\varepsilon^T\mathbf B\boldsymbol\kappa + \tfrac12\,\boldsymbol\kappa^T\mathbf D\boldsymbol\kappa - \boldsymbol\varepsilon^T\mathbf N^{th} - \boldsymbol\kappa^T\mathbf M^{th}\right] dA, \qquad \varepsilon_x = u_{,x} + \tfrac12 w_{,x}^2,\ \ldots
```

![Bifurcation of a thin bilayer plate](runs/bifurcation/bifurcation.png)

| Cooling (K) | 10 | 20 | 22 | 25 | 50 | 100 |
|---|---|---|---|---|---|---|
| Small deflection, both directions (1/mm) | 0.00216 | 0.00432 | 0.00475 | 0.00540 | 0.01080 | 0.02160 |
| FE: $\kappa_x$ / $\kappa_y$ | 0.00153 / 0.00154 | 0.00199 / 0.00209 | 0.00137 / 0.00293 | 0.00063 / 0.00433 | −0.00035 / 0.01165 | −0.00052 / 0.02538 |
| Ritz: $\kappa_x$ / $\kappa_y$ | 0.00160 / 0.00161 | 0.00221 / 0.00228 | 0.00161 / 0.00310 | 0.00081 / 0.00455 | −0.00085 / 0.01187 | −0.00142 / 0.02562 |

- **The two models agree on the bifurcation**, at 20 to 21 K of cooling, where
  the small-deflection curvature is $\kappa_0 L^2/h \approx 18$. Before it the
  plate stays nearly spherical but much flatter than small-deflection theory
  says: half the curvature at 20 K, held back by the mid-plane stretching. After
  it the plate bends along its longer side; the other curvature falls to about
  zero.
- **The major curvature then exceeds the small-deflection value** (17% at
  100 K): bent into a cylinder, the plate no longer resists the mismatch in the
  other direction. FE and Ritz agree within 1% at 100 K and 5 to 6% just after
  the bifurcation; before it the Ritz curvatures are up to 11% higher (a Ritz
  model with few terms is too stiff). The minor curvature after the bifurcation is
  small in both but differs (−0.0005 against −0.0014 /mm): it is set by bending
  near the edges, which fourth-order polynomials cannot follow.
- **What it means for warpage:** a thin, large stack (a thinned die, a film on a
  wafer, a thin substrate) does not warp spherically, and a small-deflection
  model over-predicts its warpage before the bifurcation and gets its shape
  wrong after it.

### b. Is small deflection good enough here?

The package of step 5.2 with NLGEOM: corner warpage +1.8% at 25 °C and −0.6% at
260 °C against small deflection. Its normalized curvature, $\kappa L^2/h$ about
0.2 for the package (12 mm, 1.06 mm thick) and for the board of step 5.3
(40 mm, 1.6 mm), is two orders of magnitude below the bifurcation at about 18:
small deflection is adequate for both.

### Running it

From `warpage/` (needs CalculiX 2.23 as `ccx` on the path, and `uv`):

    uv run bimaterial.py              # step 5.1, all four parts, about 40 seconds
    uv run bimaterial.py --parts B    # one part
    uv run package.py                 # step 5.2, about 25 minutes (results cached per run; --force)
    uv run assembly.py                # step 5.3, about an hour (cached per variant; --force)
    uv run bifurcation.py             # step 5.4, about 30 minutes

The incremental runs need CalculiX built with the UMAT
(`../umat/build_ccx_umat.sh --umat src/umat_thermoelastic.f`, which writes
`umat/bin/ccx_2.23_umat_thermoelastic`).
