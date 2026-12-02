# Project 3: ball drop on cover glass

Impact of a steel ball on a phone-size cover glass, solved in **CalculiX** (implicit
dynamics) and **Abaqus** (Standard implicit and Explicit), built up from a case
with a closed-form answer to the product question: how does the peak tensile
stress in the glass depend on drop height, glass support and adhesive stiffness?

Units: mm, tonne, s, N, MPa.

## Plan

| Step | Model | Reference | Status |
|---|---|---|---|
| 3.1 | Ball on a thick glass block, axisymmetric | Hertz impact theory (closed form) | CalculiX done; Abaqus decks ready |
| 3.2 | Ball on a 0.6 mm cover glass on an adhesive frame, quarter model | Infinite-plate impedance; quasi-static energy estimate; CalculiX vs Abaqus/Explicit | CalculiX done; Abaqus decks ready |
| 3.3 | Studies: drop height, adhesive modulus, support; mesh, time step, energy balance | Convergence; energy checks | Next |
| 3.4 | Optional: adhesive debonding with cohesive elements | | Optional |

## Step 3.1: Hertz impact on a glass block (`hertz_impact.py`)

A 20 mm steel ball (E = 210 GPa, nu = 0.30) hits an aluminosilicate glass block
(E = 71.5 GPa, nu = 0.22, density 2.42 g/cm^3) at v0, frictionless and linear
elastic. Quasi-static Hertz impact theory (Johnson, *Contact Mechanics*, sec. 11.4):

    1/E* = (1 - nu_b^2)/E_b + (1 - nu_g^2)/E_g            E* = 56.7 GPa
    delta_m = (15 m v0^2 / (16 E* R^0.5))^(2/5)            maximum approach
    F_m = 4/3 E* R^0.5 delta_m^(3/2)                       peak force
    t_c = 2.9432 delta_m / v0                              contact duration

At 1 m/s: F_m = 1317 N, t_c = 91.8 us, contact radius at peak a_m = 0.559 mm.

**Model.** The sphere-on-flat O-grid mesh of the static Hertz benchmark
(`verification/hertz_contact.py`), with penalty contact (1e8 MPa/mm). The ball
is the lens of the sphere within R of the contact point, with its density raised
so the lens carries the whole ball's mass (elastic waves cross the lens in about
3 us, much faster than the 92 us contact, so it moves as a rigid mass behind a
Hertzian contact, as the theory assumes). The block is the half-space cut off at
radius 4R and held axially on that boundary. 200 time increments per contact
duration.

![Hertz impact summary](runs/hertz_impact/hertz_impact_summary.png)

### Results (CalculiX, 1 m/s)

| Mesh | a_m / h | Peak force | Contact time | Rebound speed / v0 | a at peak | p0 at peak |
|---|---|---|---|---|---|---|
| Quadratic, level 1 | 4 | +1.85% | -3.0% | 1.0000 | -15.9% | +63% |
| Quadratic, level 2 | 8 | +1.50% | -1.5% | 1.0000 | -4.1% | +5.9% |
| Quadratic, level 3 | 12 | +1.45% | -1.0% | 1.0000 | -1.3% | +2.0% |
| Linear, level 1 | 4 | +8.9% | -7.5% | 0.9973 | | |
| Linear, level 2 | 8 | +3.3% | -2.5% | 0.9974 | +2.4% | +7.8% |
| Linear, level 3 | 12 | +2.2% | -2.0% | 0.9974 | +2.5% | +3.3% |

"a at peak" and "p0 at peak" compare the contact radius and peak pressure with
static Hertz *at the measured peak force*, the size-independent check from the
static benchmark. The contact time is resolved to one increment (0.5% of t_c).
The study was run with CalculiX 2.21; re-running quadratic level 2 with 2.23
gives the identical force history (all 261 points equal).

**Checks on the numerics (quadratic, level 2):**
- **Time step:** 100, 200 and 400 increments per contact give peak forces of
  +1.49%, +1.50% and +1.52%: converged.
- **Momentum and energy:** the rebound speed from the contact impulse equals v0
  to 4 digits (0.9998 at 2 m/s): almost none of the impact energy is left behind
  as vibration of the block, as Hertz theory assumes. (The block's far boundary
  is fixed, so waves reflect rather than radiate away; at about 5.4 mm/us they
  cross the 40 mm block several times during the 92 us contact.)

### Findings

- **The model reproduces Hertz impact within 1.5% in peak force and 1% in
  contact time**, and the contact radius and peak pressure at the peak converge
  to static Hertz with the mesh (-1.3% and +2.0% at 12 elements across the
  contact radius).
- **The residual +1.5% in peak force is the finite domain, not the mesh.** It
  stops changing with mesh refinement (1.85, 1.50, 1.45%) and with time step,
  but falls as the block grows: +1.99%, +1.50% and +1.00% for block radius 2R,
  4R and 8R. As in the static benchmark, cutting the half-space off at a fixed
  boundary removes compliance, so the contact is slightly stiffer: higher peak
  force, shorter contact. It also grows with impact speed (+1.18, +1.50, +2.00%
  at 0.5, 1, 2 m/s), because a bigger contact sees both cut-off boundaries as
  relatively closer.
- **Mass bookkeeping matters.** Computing the ball's volume from straight-sided
  element outlines underestimates the curved quadratic mesh by 1.8%, which made
  the ball too heavy: the rebound came out at 1.035 v0, a non-physical energy
  gain. Integrating the volume with the element shape functions fixed it. The
  impulse-based rebound speed is a cheap, sharp check of a dynamic model's mass.

### CalculiX pitfall: axisymmetric elements in dynamics

In CalculiX 2.21 and 2.23, dynamics with axisymmetric (CAX) elements is unreliable:
initial velocities are ignored, the reported velocities are zero, and a free body
under a uniform body force moves about 1.9 times too far. The same test with a 3D
element is exact (`repro/cax_body_force.inp` vs `repro/c3d8_body_force.inp`:
0.095 mm vs the exact 0.050 mm after 0.1 ms). CalculiX expands CAX elements into a
thin 3D wedge internally, and the dynamic quantities apparently do not follow
that expansion. Re-run with ccx 2.23: the same 0.0953 mm, zero velocities, and
0.290 mm instead of 0.150 mm after the free-flight second step; still present.

**Workaround used here (`revolve.py`).** The 2D mesh is revolved into a 5 degree
3D wedge (C3D20 or C3D8, collapsed at the axis), all off-axis nodes get a
cylindrical `*TRANSFORM`, and their hoop displacement is fixed, which makes the
3D model exactly axisymmetric. Initial velocities are read in the global system
even on transformed nodes; displacements are printed in the local system. Forces
are scaled by 360/5. The Abaqus decks stay axisymmetric (CAX8, CAX4, CAX4R).

### Running it

```bash
uv run hertz_impact.py                                   # default: quadratic + linear, level 2
uv run hertz_impact.py --elements CAX8 CAX4 --levels 1 2 3   # mesh study (~25 min)
uv run hertz_impact.py --elements CAX8 --block 2 8           # domain size
uv run hertz_impact.py --elements CAX8 --steps 100 400       # time step
uv run hertz_impact.py --elements CAX8 --v0 0.5 2            # impact speed
uv run plot_hertz_impact.py                              # summary figure from results_*.csv
```

Each run writes `runs/hertz_impact/results.csv`; copy it to `results_<study>.csv`
for the summary plot. CalculiX runs on one thread (see `verification/README.md`).

### Abaqus cross-check

`uv run hertz_impact.py --decks-only --elements CAX8 CAX4 --levels 1 2` writes the
five cases under the Learning Edition's 1,000-node cap to
`runs/hertz_impact/abaqus/`:

- `std_*`: Abaqus/Standard implicit dynamics, the same mesh, contact and time step
  as CalculiX (CAX8 level 1, CAX4 levels 1 and 2); contact force (CFN) and
  pressure (CPRESS) printed to the `.dat` file.
- `exp_*`: Abaqus/Explicit with CAX4R (Explicit has no CAX8 or CAX4) and its
  default penalty contact; histories go to the `.odb`, so `run_all.bat` also runs
  `abaqus python extract_odb.py` to write `*_history.csv` with the contact force
  and energies (ALLKE, ALLIE, ALLAE, ALLWK, ETOTAL).

Copy the folder to the VM, run `run_all.bat`, copy back the `.dat` and
`*_history.csv` files, then run `uv run hertz_impact.py --elements CAX8 CAX4
--levels 1 2 --collect-abaqus`. These readers are untested against real Abaqus
output; if one fails, the error names the file to send.

## Step 3.2: ball drop on a cover glass (`cover_glass.py`)

The 20 mm steel ball (32.9 g) falls on the centre of a 70 x 150 x 0.6 mm
aluminosilicate cover glass from 10 to 50 cm (v0 = sqrt(2 g h) = 1.40 to 3.13 m/s).
The glass is bonded along all four edges, on its back face, by a 2 mm wide,
0.15 mm thick adhesive band to a fixed frame. The adhesive is Neo-Hookean
with a small-strain modulus of 10 MPa and nu = 0.45 (C10 = 1.72 MPa,
D1 = 0.06 /MPa). The output that matters for the product is the **maximum
principal stress on the back face under the impact**, where thin cover glass
breaks in a ball drop.

**Model.** Quarter model (symmetry about x = 0 and y = 0), large deflection,
frictionless penalty contact (1e7 MPa/mm). CalculiX mesh (level 1): C3D8I
(incompatible modes, for bending) with 4 elements through the glass thickness,
28 x 42 in plane, graded from 0.1 mm at the impact point to 3 mm at the edges,
and the adhesive one element thick and two across the band; 6,442 nodes.
Only a 1.6 x 1.6 mm (quarter) patch of the ball's lower surface is modelled:
the contact stays well inside it (Hertz contact radius about 0.2 mm at 100 N),
and the plate's bending, not the local contact, governs the response.

- **Static run:** the patch is a rigid body pushed 4.5 mm into the glass.
- **Drop runs:** the patch is a "heavy" elastic block, 100 times stiffer than
  steel, whose density gives it a quarter of the ball's mass. A CalculiX rigid
  body with a point mass diverges in implicit dynamics (see the pitfalls below).
  Automatic increments up to 10 us; the 10 cm drop was repeated with fixed 5 us
  increments.

### Two estimates to check against

- **Infinite plate.** Until bending waves reflected from the supports return to
  the impact point, the plate cannot "see" its edges and acts as a dashpot. A
  point force moving at v on an infinite plate needs F = 8 sqrt(D rho h) v
  (Zener, 1941), with D = E h^3 / 12(1 - nu^2) = 1,352 N mm: 15.7 N at 10 cm,
  35.1 N at 50 cm. This is the early force, not the peak.
- **Quasi-static.** The static run gives the force F(d) and back-face stress
  against the ball's travel d. Setting the work, int F dd, equal to the drop
  energy m g h gives the peak force and stress if the plate deformed in its
  static shape at every instant, i.e. without plate inertia.

The static stiffness starts at **30 N/mm**, between the simply supported
(17 N/mm) and clamped (38 N/mm) values for a 70 x 150 mm plate under a centre
point load (Timoshenko and Woinowsky-Krieger, tables for b/a = 2): the 2 mm
adhesive band is a soft clamp. Then the plate stiffens steadily as the glass
starts to stretch as a membrane as well as bend: 40 N at 1 mm, 119 N at 2 mm,
250 N at 3 mm (5 times the thickness), 530 N at 4.4 mm.

| Drop | v0 | Quasi-static force | Ball travel | Back-face sigma_1 | Infinite-plate force |
|---|---|---|---|---|---|
| 10 cm | 1.40 m/s | 58.7 N | 1.30 mm | 446 MPa | 15.7 N |
| 20 cm | 1.98 m/s | 93.1 N | 1.73 mm | 662 MPa | 22.2 N |
| 30 cm | 2.43 m/s | 122.6 N | 2.03 mm | 833 MPa | 27.2 N |
| 40 cm | 2.80 m/s | 149.2 N | 2.27 mm | 978 MPa | 31.4 N |
| 50 cm | 3.13 m/s | 174.0 N | 2.47 mm | 1,107 MPa | 35.1 N |

The back-face stress is the largest at the centre, directly under the ball, in
every case.

**Adhesive model check.** The static run was repeated with fully integrated
C3D8 adhesive, one element thick and two across the band (1 x 2), 2 x 2 and
4 x 4 (`--adh-element C3D8 --adh-layers 4 --band-elements 4`). The quasi-static
peak forces agree within 1.3% at every height, and the reference model (C3D8I,
1 x 2) is within 0.5% of the finest mesh up to 2.5 mm of travel. Beyond 3 mm the
C3D8I adhesive is softer (9% at 4.4 mm), which does not affect these drops.

![Numerical checks](runs/cover_glass/cover_glass_checks.png)

### Drop results (CalculiX)

![Cover glass drop](runs/cover_glass/cover_glass.png)

| Drop | Peak force | vs quasi-static | Peak back-face sigma_1 | vs quasi-static | Max deflection | Contact time | Rebound | Energy error |
|---|---|---|---|---|---|---|---|---|
| 10 cm | 72.4 N at 1.25 ms | +23% | 524 MPa | +17% | 1.28 mm | 2.93 ms | 0.971 v0 | 0.5% |
| 10 cm, fixed 5 us | 70.5 N at 1.22 ms | +20% | 516 MPa | +16% | 1.28 mm | 2.95 ms | 0.969 v0 | 0.3% |
| 30 cm | 146.6 N at 1.12 ms | +20% | 971 MPa | +17% | 2.00 mm | 2.66 ms | 0.971 v0 | 0.5% |
| 50 cm | 213.7 N at 1.11 ms | +23% | 1,324 MPa | +20% | 2.43 mm | 2.28 ms | 0.963 v0 | 0.4% |

Forces are for the whole ball (four times the quarter model). Max deflection is
the back face at the centre. The energy error is the largest deviation of the
total (ball, glass and adhesive, kinetic plus strain) from the drop energy.

**Findings**

- **At first the plate behaves as if it were infinite.** For the first
  0.3 ms at 10 cm the force sits at 15 to 18 N, around Zener's 15.7 N, and at
  50 cm it starts at 35 N against 35.1 N. Then bending waves reflected from the
  bonded edges arrive and the force rises in steps.
- **The peak comes when the plate has gathered the ball's energy, at about the
  same time for every height** (1.1 to 1.25 ms): the ball's kinetic energy is
  near zero, most of the energy is strain energy in the glass and adhesive, and
  the timing is set by the plate's dynamics more than by the drop height.
- **The quasi-static estimate is about 20% low.** The dynamic peaks exceed it by
  20 to 23% in force and 16 to 20% in back-face stress, although the maximum
  deflection is the same or slightly smaller (2.43 mm against 2.47 mm at 50 cm).
  In the force-travel plot the drop peaks sit above the static curve. With
  plate inertia the deflected shape is more local than the static one, so for a
  given deflection the glass under the ball is more curved and more stressed.
- **The contact lasts 2.3 to 2.9 ms**, 30 times longer than for the same ball
  on a thick glass block (step 3.1), and gets shorter at greater heights as the
  plate stiffens.
- **The adhesive is part of the structure.** At 50 cm it stores up to 45 of the
  161 N mm of drop energy (28%).
- **The ball rebounds at 0.96 to 0.97 v0**, so 93% of the energy goes back to
  the ball and about 7% is left as vibration of the glass.
- **Numerics:** the energy balance holds within 0.5%, and fixed 5 us increments
  change the peak force by 2.6% and the peak stress by 1.5% against automatic
  increments (up to 10 us).

### CalculiX pitfalls in this model

- **A rigid body with a point mass diverges in implicit dynamics.** The same
  `*RIGID BODY` patch and `MASS` element that work in the static run fail at the
  first contact in a drop: with fixed increments the solution diverges, with
  automatic increments the step falls to 1e-8 s, for contact stiffness 1e6 or
  1e7. Replacing the rigid body with a very stiff, dense elastic block (the
  "heavy" ball) works with fixed and automatic increments.
- **Print requests in dynamics need `FREQUENCY=1`.** Without it, `*NODE PRINT`,
  `*EL PRINT` and `*CONTACT PRINT` write only the end of the step, and the force
  history is lost.
- **A linear elastic adhesive collapses in compression.** With large
  deflection, `*ELASTIC` is a St Venant-Kirchhoff material, whose compressive
  stress peaks and then falls as the layer is squeezed. The glass pivots on the
  band and its inner edge crushes the 0.15 mm adhesive. With `*ELASTIC`
  adhesive:
  - the static force-travel curve had sudden drops, at 1.3 to 3.1 mm of travel
    depending on the adhesive mesh, as adhesive elements collapsed and the
    glass edge moved further than the layer is thick;
  - back-face nodes over the band showed isolated stresses up to 16,700 MPa;
  - the 50 cm drop stalled at 1.07 ms with increments of 1e-8 s;
  - the quasi-static estimates were 21% low at 50 cm (137 N instead of 174 N).

  A Neo-Hookean adhesive with the same small-strain constants removes all of
  this. The compression is large: at 2.5 mm of ball travel (a 50 cm drop) the
  inner edge of the band is squeezed by 0.061 mm, 41% of the layer thickness.

### Open items

- **Glass mesh convergence** (level 2: 6 elements through the glass, 0.05 mm at
  the impact point) and the effect of the ball model (static run with the
  rigid patch, drops with the heavy elastic patch) are part of step 3.3.
- **The adhesive is elastic, with nominal constants.** Real structural
  adhesives are viscoelastic and much stiffer at impact rates; step 3.3 varies
  the modulus from 1 to 100 MPa.
- **Nothing supports the glass inside the band.** In a phone the display stack
  is under the glass; here the glass is free to deflect 2.5 mm.

### Abaqus/Explicit cross-check

`uv run cover_glass.py --abaqus 10 30 50 --t-end 4e-3` writes three decks to
`runs/cover_glass/abaqus/`, each under the Learning Edition's 1,000-node cap
(961 nodes): one layer of SC8R continuum shells for the glass (coarse level 0
mesh, 0.4 mm at the centre), C3D8R Neo-Hookean adhesive, the ball patch as an R3D4 rigid
body with the quarter mass at its reference node, and penalty contact. Copy the
folder to the VM and run `run_all.bat`; it runs each job and
`abaqus python extract_cover_glass.py`, which writes `<job>_history.csv`
(contact force, ball displacement and velocity, back-centre deflection,
energies) and `<job>_stress.csv` (back-face maximum principal stress per frame).
Copy those back for the comparison. The extraction script is untested against
real Abaqus output; if it fails, the error names the file to send.

### Running it

```bash
uv run cover_glass.py --static --d-max 4.5                        # F(d), quasi-static estimate
uv run cover_glass.py --static --d-max 4.5 --adh-element C3D8 --adh-layers 4 --band-elements 4
uv run cover_glass.py --drop 10 --dt 1e-5 --t-end 3.5e-3          # one drop (about 3 h, one thread)
uv run cover_glass.py --drop 10 --dt 5e-6 --t-end 3.5e-3 --direct # fixed increments
uv run cover_glass.py --report-only                               # tables, CSVs and plot
```
