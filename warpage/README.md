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
| 5.2 | Molded package: silicon die on a substrate in mold compound, cooled from the molding temperature; warpage against temperature with the compound's glass transition | Multilayer estimate; Abaqus cross-check | Next |
| 5.3 | Package soldered to a board: board warpage and solder-joint strain | Solid against shell models | Planned |
| 5.4 | Studies: large-deflection bifurcation of thin plates, mesh, temperature-dependent properties | | Planned |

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

### Running it

From `warpage/` (needs CalculiX 2.23 as `ccx` on the path, and `uv`):

    uv run bimaterial.py              # all four parts, about 40 seconds
    uv run bimaterial.py --parts B    # one part
