# Project 3: ball drop on cover glass

Impact of a steel ball on a phone-size cover glass, solved in **CalculiX** (implicit
dynamics) and **Abaqus** (Standard implicit and Explicit), built up from a case
with a closed-form answer to the product question: how does the peak tensile
stress in the glass depend on drop height, glass support and adhesive stiffness?

Units: mm, tonne, s, N, MPa.

## Plan

| Step | Model | Reference | Status |
|---|---|---|---|
| 3.1 | Ball on a thick glass block, axisymmetric | Hertz impact theory (closed form) | Done: CalculiX, Abaqus/Standard and Explicit |
| 3.2 | Ball on a 0.6 mm cover glass on an adhesive frame, quarter model | Infinite-plate impedance; quasi-static energy estimate; CalculiX vs Abaqus/Explicit | Done: CalculiX and Abaqus/Explicit |
| 3.3 | Studies: drop height, adhesive modulus, support; mesh, time step, energy balance | Convergence; energy checks | CalculiX done |
| 3.4 | Adhesive debonding: the adhesive band as a cohesive layer | DCB against LEFM; calibration to the Neo-Hookean adhesive; energy balance | Done (CalculiX) |

## Step 3.1: Hertz impact on a glass block (`hertz_impact.py`)

A 20 mm steel ball ($E = 210$ GPa, $\nu = 0.30$) hits an aluminosilicate glass block
($E = 71.5$ GPa, $\nu = 0.22$, density 2.42 g/cm³) at $v_0$, frictionless and linear
elastic. Quasi-static Hertz impact theory (Johnson, *Contact Mechanics*, sec. 11.4):

```math
\begin{aligned}
\frac{1}{E^\ast} &= \frac{1 - \nu_b^2}{E_b} + \frac{1 - \nu_g^2}{E_g}, \qquad E^\ast = 56.7\ \text{GPa} \\
\delta_m &= \left(\frac{15\,m\,v_0^2}{16\,E^\ast R^{1/2}}\right)^{2/5} && \text{maximum approach} \\
F_m &= \tfrac43\,E^\ast R^{1/2}\,\delta_m^{3/2} && \text{peak force} \\
t_c &= 2.9432\,\frac{\delta_m}{v_0} && \text{contact duration}
\end{aligned}
```

with $m$ and $R$ the ball's mass and radius, $b$ the ball and $g$ the glass.

At 1 m/s: $F_m = 1317$ N, $t_c = 91.8$ us, contact radius at peak $a_m = 0.559$ mm.

**Model.** The sphere-on-flat O-grid mesh of the static Hertz benchmark
(`verification/hertz_contact.py`), with penalty contact (1e8 MPa/mm). The ball
is the lens of the sphere within $R$ of the contact point, with its density raised
so the lens carries the whole ball's mass (elastic waves cross the lens in about
3 us, much faster than the 92 us contact, so it moves as a rigid mass behind a
Hertzian contact, as the theory assumes). The block is the half-space cut off at
radius $4R$ and held axially on that boundary. 200 time increments per contact
duration.

![Hertz impact summary](runs/hertz_impact/hertz_impact_summary.png)

### Results (CalculiX, 1 m/s)

| Mesh | $a_m/h$ | Peak force | Contact time | Rebound speed / $v_0$ | $a$ at peak | $p_0$ at peak |
|---|---|---|---|---|---|---|
| Quadratic, level 1 | 4 | +1.85% | -3.0% | 1.0000 | -15.9% | +63% |
| Quadratic, level 2 | 8 | +1.50% | -1.5% | 1.0000 | -4.1% | +5.9% |
| Quadratic, level 3 | 12 | +1.45% | -1.0% | 1.0000 | -1.3% | +2.0% |
| Linear, level 1 | 4 | +8.9% | -7.5% | 0.9973 | | |
| Linear, level 2 | 8 | +3.3% | -2.5% | 0.9974 | +2.4% | +7.8% |
| Linear, level 3 | 12 | +2.2% | -2.0% | 0.9974 | +2.5% | +3.3% |

"$`a`$ at peak" and "$`p_0`$ at peak" compare the contact radius and peak pressure with
static Hertz *at the measured peak force*, the size-independent check from the
static benchmark. The contact time is resolved to one increment (0.5% of $t_c$).
The study was run with CalculiX 2.21; re-running quadratic level 2 with 2.23
gives the identical force history (all 261 points equal).

**Checks on the numerics (quadratic, level 2):**
- **Time step:** 100, 200 and 400 increments per contact give peak forces of
  +1.49%, +1.50% and +1.52%: converged.
- **Momentum and energy:** the rebound speed from the contact impulse equals $v_0$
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
  but falls as the block grows: +1.99%, +1.50% and +1.00% for block radius $2R$,
  $4R$ and $8R$. As in the static benchmark, cutting the half-space off at a fixed
  boundary removes compliance, so the contact is slightly stiffer: higher peak
  force, shorter contact. It also grows with impact speed (+1.18, +1.50, +2.00%
  at 0.5, 1, 2 m/s), because a bigger contact sees both cut-off boundaries as
  relatively closer.
- **Mass bookkeeping matters.** Computing the ball's volume from straight-sided
  element outlines underestimates the curved quadratic mesh by 1.8%, which made
  the ball too heavy: the rebound came out at 1.035 $v_0$, a non-physical energy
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

- `std_*`: Abaqus/Standard implicit dynamics with the same mesh, contact stiffness
  (1e8 MPa/mm) and time step as CalculiX, on true axisymmetric CAX8 and CAX4
  elements; contact force and pressure printed to the `.dat` file.
- `exp_*`: Abaqus/Explicit with CAX4R (Explicit has no CAX8 or CAX4) and its
  default penalty contact; `run_all.bat` also runs `abaqus python extract_odb.py`
  for the force and energy histories. As in step 3.2, `*CONTACT PAIR` goes inside
  the Explicit step and the history `*CONTACT OUTPUT` takes a `CPSET`.

![Hertz impact: CalculiX, Abaqus/Standard and Abaqus/Explicit](runs/hertz_impact/hertz_impact_abaqus.png)

At 1 m/s, against Hertz ($F_m = 1317$ N, $t_c = 91.8$ us); contact radius and peak
pressure at the measured peak force, against static Hertz at that force:

| Mesh | Code | Peak force | Contact time | Rebound / $v_0$ | Contact radius | Peak pressure |
|---|---|---|---|---|---|---|
| CAX8, level 1 (512 nodes) | CalculiX | +1.85% | -3.0% | 1.0000 | -15.9% | +63% |
| | Abaqus/Standard | +1.50% | -1.0% | 0.9999 | +5.6% | -0.6% |
| CAX4, level 1 (182 nodes) | CalculiX | +8.91% | -7.5% | 0.9973 | | |
| | Abaqus/Standard | +7.34% | -5.5% | 0.9997 | | |
| | Abaqus/Explicit, CAX4R | +1.11% | +1.0% | 0.9980 | | |
| CAX4, level 2 (662 nodes) | CalculiX | +3.29% | -2.5% | 0.9974 | +2.4% | +7.8% |
| | Abaqus/Standard | +2.94% | -2.5% | 0.9998 | +2.6% | +0.6% |
| | Abaqus/Explicit, CAX4R | +0.22% | +1.0% | 0.9997 | | |

The converged CalculiX result is +1.45% in peak force (quadratic, level 3); the
contact time is resolved to 0.5%. On the coarse CAX4 mesh too few nodes are in
contact to fit the pressure.

- **Abaqus/Standard reproduces the CalculiX impact.** With the same mesh, time step
  and contact stiffness, its peak force is 0.3 to 1.4% lower and its contact time
  0 to 2% longer. On the quadratic level 1 mesh Abaqus gives 1,337.0 N, the value
  CalculiX reaches only one level finer. Part of the difference is the element:
  CalculiX runs a 5-degree wedge of 3D elements (see the pitfall above), Abaqus
  true axisymmetric ones; the linear CalculiX wedge also loses 0.27% of the
  rebound speed, where Abaqus loses at most 0.03%.
- **The contact pressure is where the codes differ.** On the quadratic level 1 mesh
  (4 elements across the contact radius) Abaqus is within 1% of the Hertz peak
  pressure and follows the Hertz ellipse; CalculiX gives zero at the first two
  nodes and $2.4 p_0$ at the third (figure, right), the same corner/midside
  oscillation of quadratic surface-to-surface contact as in the static Hertz
  benchmark (`verification/README.md`). The force, the integral of the pressure,
  is not affected, and on the finer mesh the CalculiX profile settles (+5.9%).
- **Abaqus/Explicit is closer to Hertz, but because it is softer, not more
  accurate.** Its peak force is +1.1% and +0.2%, and its contact 1% *longer*,
  where every implicit run is shorter. Its decks differ in two ways that both
  soften the contact: reduced-integration CAX4R elements, and Explicit's default
  penalty stiffness instead of 1e8 MPa/mm. That offsets the +1.5% stiffening of
  the finite block that the implicit runs show. Its energy checks are clean:
  artificial (hourglass) energy 0.47% and 0.11% of the impact energy, total
  energy drift 0.001%, rebound 0.998 and 0.9997 $v_0$.

To rerun: copy the folder to the VM, run `run_all.bat`, copy back the `.dat` and
`*_history.csv` files, then run `uv run hertz_impact.py --elements CAX8 CAX4
--levels 1 2 --collect-abaqus` (about 4 min), which writes `results.csv` (kept as
`results_abaqus.csv`) and `hertz_impact_abaqus.png`.

## Step 3.2: ball drop on a cover glass (`cover_glass.py`)

The 20 mm steel ball (32.9 g) falls on the centre of a 70 x 150 x 0.6 mm
aluminosilicate cover glass from 10 to 50 cm ($v_0 = \sqrt{2gh}$ = 1.40 to 3.13 m/s).
The glass is bonded along all four edges, on its back face, by a 2 mm wide,
0.15 mm thick adhesive band to a fixed frame. The adhesive is Neo-Hookean
with a small-strain modulus of 10 MPa and $\nu = 0.45$ ($C_{10} = 1.72$ MPa,
$D_1 = 0.06$ /MPa). The output that matters for the product is the **maximum
principal stress on the back face under the impact**, where thin cover glass
breaks in a ball drop.

![Problem: section, plan and edge detail](figures/cover_glass_problem.png)

**Model.** Quarter model (symmetry about $x = 0$ and $y = 0$), large deflection,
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

![Quarter model: mesh, boundary conditions and sections](figures/cover_glass_model.png)

### Two estimates to check against

- **Infinite plate.** Until bending waves reflected from the supports return to
  the impact point, the plate cannot "see" its edges and acts as a dashpot. A
  point force moving at $v$ on an infinite plate needs $F = 8 v \sqrt{D \rho h}$
  (Zener, 1941), with $D = \frac{E h^3}{12(1 - \nu^2)}$ = 1,352 N mm: 15.7 N at 10 cm,
  35.1 N at 50 cm. This is the early force, not the peak.
- **Quasi-static.** The static run gives the force $F(d)$ and back-face stress
  against the ball's travel $d$. Setting the work, $\int F \mathrm{d}d$, equal to the drop
  energy $mgh$ gives the peak force and stress if the plate deformed in its
  static shape at every instant, i.e. without plate inertia.

The static stiffness starts at **30 N/mm**, between the simply supported
(17 N/mm) and clamped (38 N/mm) values for a 70 x 150 mm plate under a centre
point load (Timoshenko and Woinowsky-Krieger, tables for $b/a = 2$): the 2 mm
adhesive band is a soft clamp. Then the plate stiffens steadily as the glass
starts to stretch as a membrane as well as bend: 40 N at 1 mm, 119 N at 2 mm,
250 N at 3 mm (5 times the thickness), 530 N at 4.4 mm.

| Drop | $v_0$ | Quasi-static force | Ball travel | Back-face $\sigma_1$ | Infinite-plate force |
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

![50 cm drop: back face coloured by maximum principal stress](figures/drop50cm.gif)

The 50 cm drop, back face seen from above with the deflection drawn 5 times
larger, coloured by the maximum principal stress on the back face (square-root
scale), with the contact force as the arrow (`uv run animate_drop.py`; also as
[MP4](figures/drop50cm.mp4)).

![Cover glass drop](runs/cover_glass/cover_glass.png)

| Drop | Peak force | vs quasi-static | Peak back-face $\sigma_1$ | vs quasi-static | Max deflection | Contact time | Rebound | Energy error |
|---|---|---|---|---|---|---|---|---|
| 10 cm | 72.4 N at 1.25 ms | +23% | 524 MPa | +17% | 1.28 mm | 2.93 ms | 0.971 $v_0$ | 0.5% |
| 10 cm, fixed 5 us | 70.5 N at 1.22 ms | +20% | 516 MPa | +16% | 1.28 mm | 2.95 ms | 0.969 $v_0$ | 0.3% |
| 30 cm | 146.6 N at 1.12 ms | +20% | 971 MPa | +17% | 2.00 mm | 2.66 ms | 0.971 $v_0$ | 0.5% |
| 50 cm | 213.7 N at 1.11 ms | +23% | 1,324 MPa | +20% | 2.43 mm | 2.28 ms | 0.963 $v_0$ | 0.4% |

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
  given deflection the glass under the ball is more curved and more stressed:
  at the 50 cm peak, 1,324 MPa against 1,068 MPa in a static push to the same
  centre deflection, the difference concentrated within 5 mm of the impact
  point (figure below).
- **The contact lasts 2.3 to 2.9 ms**, 30 times longer than for the same ball
  on a thick glass block (step 3.1), and gets shorter at greater heights as the
  plate stiffens.
- **The adhesive is part of the structure.** At 50 cm it stores up to 45 of the
  161 N mm of drop energy (28%).
- **The ball rebounds at 0.96 to 0.97 $v_0$**, so 93% of the energy goes back to
  the ball and about 7% is left as vibration of the glass.
- **Numerics:** the energy balance holds within 0.5%, and fixed 5 us increments
  change the peak force by 2.6% and the peak stress by 1.5% against automatic
  increments (up to 10 us).

![Why the drop stresses the glass more than a static push](figures/cover_glass_mechanism.png)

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

- **Mesh convergence** is checked in step 3.3. Still open: the effect of the
  ball model (static run with the rigid patch, drops with the heavy elastic
  patch).
- **The adhesive is elastic, with nominal constants.** Real structural
  adhesives are viscoelastic and much stiffer at impact rates; step 3.3 varies
  the modulus from 1 to 100 MPa.
- **Nothing supports the glass inside the band.** In a phone the display stack
  is under the glass; here the glass is free to deflect 2.5 mm.

### Abaqus/Explicit cross-check

**Model.** `uv run cover_glass.py --abaqus 10 30 50 --t-end 4e-3` writes three
decks to `runs/cover_glass/abaqus/`, each under the Learning Edition's 1,000-node
cap (961 nodes): one layer of SC8R continuum shells for the glass on the coarse
level 0 mesh (0.4 mm at the centre), C3D8R Neo-Hookean adhesive, the ball patch as
an R3D4 rigid body with the quarter mass at its reference node, and penalty
contact. `run_all.bat` runs each job and `abaqus python extract_cover_glass.py`,
which writes `<job>_history.csv` (contact force, ball and back-centre motion,
energies every 2 us) and `<job>_stress.csv` (back-face maximum principal stress
every 40 us). Two Explicit input rules had to be met: `*CONTACT PAIR` goes inside
the step, and a history `*CONTACT OUTPUT` takes a `CPSET`, not `SLAVE`/`MASTER`.

![CalculiX vs Abaqus/Explicit: contact force and back-face stress](runs/cover_glass/cover_glass_abaqus.png)

Whole-ball force; stress at $x = y = 0.2$ mm on the back face, the centroid of
Abaqus's centre element, where Abaqus reports it (see below). CalculiX level 0
is the Abaqus mesh with one C3D8I layer through the glass.

| Drop | Model | Peak force (N) | Max deflection (mm) | Peak $\sigma_1$ at (0.2, 0.2) mm (MPa) | Contact time (ms) | Rebound | Energy |
|---|---|---|---|---|---|---|---|
| 10 cm | CalculiX, level 1 | 72.4 | 1.280 | 484 | 2.93 | 0.971 $v_0$ | drift 0.49% |
| | CalculiX, level 0 | 70.4 | 1.274 | 434 | 2.90 | 0.979 $v_0$ | drift 0.41% |
| | **Abaqus/Explicit, level 0** | **69.3** | **1.279** | **470** | **2.95** | **0.969 $v_0$** | artificial 2.6%, drift 0.15% |
| 30 cm | CalculiX, level 1 | 146.6 | 1.998 | 896 | 2.66 | 0.971 $v_0$ | drift 0.46% |
| | CalculiX, level 0 | 152.8 | 1.991 | 811 | 2.54 | 0.971 $v_0$ | drift 0.45% |
| | **Abaqus/Explicit, level 0** | **146.4** | **1.996** | **859** | **2.66** | **0.968 $v_0$** | artificial 2.8%, drift 0.12% |
| 50 cm | CalculiX, level 1 | 213.7 | 2.427 | 1,225 | 2.28 | 0.963 $v_0$ | drift 0.41% |
| | CalculiX, level 0 | 211.2 | 2.419 | 1,060 | 2.49 | 0.973 $v_0$ | drift 0.49% |
| | **Abaqus/Explicit, level 0** | **207.7** | **2.423** | **1,145** | **2.51** | **0.961 $v_0$** | artificial 3.0%, drift 0.13% |

Energies are in percent of the impact energy; "artificial" is Abaqus's ALLAE, the
hourglass control energy of the reduced-integration elements.

- **The two codes give the same impact.** The force histories overlay through the
  whole contact; Abaqus's peak force is within 0.1 to 4.3% of CalculiX level 1,
  the centre deflection within 0.2%, and the rebound speed within 0.003 $v_0$.
- **Compare stress at the same point.** Abaqus writes the stress of the centre
  element at its one integration point, its centroid, 0.2 mm from the impact
  point in x and y. The stress under the ball falls steeply (mechanism figure in
  the drop results), so CalculiX's centre-node value (524, 971, 1,324 MPa) is
  not comparable: it made Abaqus look 10 to 14% low. At the same point CalculiX
  level 1 gives 484, 896 and 1,225 MPa, and Abaqus is **2.9, 4.1 and 6.5%
  lower**. Part of that is the 40 us field output: read only every 40 us, the
  CalculiX peak could come out as low as 461, 865 and 1,185 MPa. The rest is
  Abaqus's coarse mesh.
- **On the same coarse mesh, the continuum shell does better.** CalculiX with one
  C3D8I layer on the Abaqus mesh reads 434, 811 and 1,060 MPa, 10 to 13% below
  its level 1 result; Abaqus's SC8R on that mesh is 6 to 8% higher than that and
  closer to the fine mesh. The node cap costs Abaqus 3 to 7% in peak stress, and
  would cost a solid element about twice as much.
- **Explicit's own checks pass**: artificial (hourglass) energy 2.6 to 3.0% of the
  impact energy, total energy drift at most 0.15%.
- **The one larger difference is a late re-contact.** At 50 cm the Abaqus contact
  lasts 2.51 ms against 2.28 ms: after the main impact the ball touches the
  vibrating glass once more at about 2.5 ms with a few newtons. CalculiX on the
  same mesh does the same (2.49 ms); on the fine mesh it does not, so it depends
  on the mesh, not on the solver.

To rerun: copy `runs/cover_glass/abaqus/` to the VM, run `run_all.bat`, copy the
`*_history.csv` and `*_stress.csv` files back, run the CalculiX level 0 drops
(`uv run cover_glass.py --drop 10 30 50 --level 0 --dt 1e-5 --t-end 3.5e-3`, about
15 min each) and `uv run cover_glass.py --report-only`, which writes
`abaqus_compare.csv` and the plot.

### Viewing the results

- **ParaView (CalculiX):** `uv run ../verification/frd2vtu.py runs/cover_glass/<job>.frd`
  writes `.vtu` files and a `.pvd` time series; open the `.pvd` and step through
  the increments (Warp By Vector on DISP, colour by STRESS). The drop runs write
  results for the back face only (`*NODE FILE` / `*EL FILE` on NBACK) to keep the
  files small; for a full 3D animation, rerun a drop with those requests on all
  nodes.
- **HyperView (Abaqus):** HyperView, the post-processor that comes with
  HyperMesh, opens the Abaqus/Explicit `.odb` files as model and results, and
  can record the animation as a video or GIF. For the CalculiX `.frd` results
  use ParaView; HyperMesh can import the CalculiX `.inp` decks as Abaqus input,
  which gives the mesh but not the results.
- **README animations:** GitHub plays a GIF from the repository inline; an MP4
  in the repository only shows as a link.

### Running it

```bash
uv run cover_glass.py --static --d-max 4.5                        # F(d), quasi-static estimate
uv run cover_glass.py --static --d-max 4.5 --adh-element C3D8 --adh-layers 4 --band-elements 4
uv run cover_glass.py --drop 10 --dt 1e-5 --t-end 3.5e-3          # one drop (about 3 h, one thread)
uv run cover_glass.py --drop 10 --dt 5e-6 --t-end 3.5e-3 --direct # fixed increments
uv run cover_glass.py --report-only                               # tables, CSVs and plot
uv run sketch_cover_glass.py                                      # problem, model, mechanism figures
uv run animate_drop.py --mp4                                      # 50 cm drop animation (~5 min)
```

## Step 3.3: studies

Each variant of the step 3.2 model has a static run (the quasi-static estimate at
every height) and a 30 cm drop; the reference model (adhesive $E = 10$ MPa, 2 mm
band, level 1 mesh) is also dropped from 10 to 50 cm.

![Peak back-face stress against drop height for each study](runs/cover_glass/cover_glass_study.png)

| Model | Drop | Peak force (N) | Peak back-face $\sigma_1$ (MPa) | Quasi-static $\sigma_1$ (MPa) | Drop / quasi-static | Contact time (ms) | Rebound |
|---|---|---|---|---|---|---|---|
| Reference | 10 cm | 72.4 | 524 | 446 | 1.17 | 2.93 | 0.971 $v_0$ |
| | 20 cm | 110.2 | 756 | 662 | 1.14 | 2.71 | 0.971 $v_0$ |
| | 30 cm | 146.6 | 971 | 833 | 1.17 | 2.66 | 0.971 $v_0$ |
| | 40 cm | 181.6 | 1,159 | 978 | 1.19 | 2.62 | 0.964 $v_0$ |
| | 50 cm | 213.7 | 1,324 | 1,107 | 1.20 | 2.28 | 0.963 $v_0$ |
| Adhesive $E = 1$ MPa | 30 cm | 132.3 | 897 | 729 | 1.23 | 3.10 | 0.959 $v_0$ |
| Adhesive $E = 100$ MPa | 30 cm | 190.8 | 1,180 | 1,007 | 1.17 | 2.00 | 0.984 $v_0$ |
| Band 1 mm wide | 30 cm | 142.2 | 946 | 747 | 1.27 | 2.99 | 0.964 $v_0$ |
| Band 4 mm wide | 30 cm | 173.7 | 1,109 | 951 | 1.17 | 2.16 | 0.974 $v_0$ |
| Level 2 mesh, C3D8 adhesive | 30 cm | 151.1 | 1,023 | 859 | 1.19 | (run to 1.6 ms) | |

The energy balance holds within 0.5% in every drop. `study.csv` has all values.

**Findings**

- **The peak stress grows as about $h^{0.58}$**: from 524 to 1,324 MPa between 10 and
  50 cm, 2.5 times for 5 times the energy. A linear spring would give $\sqrt h$
  (peak force proportional to $v_0$); the force grows faster ($h^{0.67}$) as the plate
  stiffens, the stress less fast because the stretched glass carries part of the
  load as membrane tension.
- **A stiffer support raises the stress.** At 30 cm, raising the adhesive modulus
  100 times (1 to 100 MPa) raises the peak stress by 32% (897 to 1,180 MPa), and
  widening the band from 1 to 4 mm by 17% (946 to 1,109 MPa). The stiffer the
  edge, the shorter the contact (3.10 to 2.00 ms) and the higher the force: the
  ball is stopped over a shorter distance. A soft adhesive is a shock mount, but
  a weak one: the glass's own bending stiffness dominates.
- **The dynamic factor is 1.14 to 1.27 in every case**, highest for the softest
  supports (1.27 for the 1 mm band, 1.23 for the 1 MPa adhesive). For this
  design, the quasi-static estimate plus 20% predicts every drop within 6%: a
  static run and an energy balance give the peak stress for any height in
  minutes, against hours for a drop.

**Numerical checks**

- **Time step:** fixed 5 us increments against automatic ones (up to 10 us)
  change the peak force by 2.6% and 2.7% and the peak stress by 1.5% and 2.0% at
  10 and 50 cm; contact time and rebound by less than 1.3%.
- **Glass mesh:** plate stiffness from a 0.2 mm static push, one mesh parameter
  changed at a time (`uv run mesh_check.py`):

| Mesh | Nodes | Stiffness (N/mm) |
|---|---|---|
| Level 1 (reference): 0.1 mm core, growth 1.25 to 3 mm, 4 glass layers, 1 adhesive layer, C3D8I | 6,442 | 30.06 |
| 6 glass layers | 8,936 | 30.06 |
| Core 0.05 mm | 9,690 | 30.07 |
| Growth 1.18, maximum 2 mm | 10,347 | 29.99 |
| Level 2 in plane (0.05 mm core, growth 1.18, maximum 2 mm) | 14,946 | 30.00 |
| Adhesive C3D8I, 2 layers | 6,649 | **25.60** |
| Adhesive C3D8I, 4 layers | 7,063 | **24.86** |
| Adhesive C3D8, 2 layers | 6,649 | 30.66 |
| Adhesive C3D8, 4 layers | 7,063 | 30.55 |
| Level 2 (6 glass layers, 2 adhesive layers), C3D8I adhesive | 21,117 | **25.56** |
| Level 2, C3D8 adhesive | 21,117 | 30.59 |

  Refining the glass changes the stiffness by less than 0.3%, but the peak
  stress under the ball converges more slowly. Against level 1 with a converged
  adhesive (C3D8, 4 x 4), the level 2 static run raises the quasi-static peak
  stress by 3.0 to 3.4% (461, 859, 1,148 against 446, 834, 1,112 MPa at 10, 30
  and 50 cm) and the force by 0.6 to 0.7%: **the level 1 stresses are about 3%
  low.** The level 2 drop from 30 cm (run to 1.6 ms, past the peak) gives
  151.1 N and 1,023 MPa against 146.6 N and 971 MPa at level 1 (+3.1% and
  +5.4%), with the same force history (within 3 N, except up to 9 N higher
  between 0.9 and 1.0 ms), and a dynamic factor of 1.19 against 1.17. **The
  level 1 drop stresses are about 5% low; the dynamic factor is
  mesh-independent within 2%.**

**CalculiX pitfall: C3D8I in a thin adhesive layer.** Refining the adhesive
through its thickness with C3D8I elements makes the plate *softer*, by 16% with 2
layers and 19% with 4, instead of converging; fully integrated C3D8 converges
(30.66, 30.55 N/mm with 2 and 4 layers, 30.59 at level 2). The adhesive layers
are thin (0.075 mm or less, against 1 to 3 mm in plane) and nearly
incompressible; why C3D8I fails there was not pinned down. The single C3D8I
layer of the reference model is 1.6% softer than the converged value and its
quasi-static estimates are within 0.5% of the converged C3D8 4 x 4 adhesive
(step 3.2), so the level 1 results stand; the level 2 runs use C3D8 adhesive.
This was found because level 2 at first gave a 27% lower static force at 2 mm of
travel.

```bash
uv run cover_glass.py --static --d-max 4.5 --e-adh 1          # and --e-adh 100, --band-width 1, 4
uv run cover_glass.py --drop 30 --dt 1e-5 --t-end 3.5e-3 --e-adh 1
uv run cover_glass.py --static --d-max 3 --level 2 --adh-element C3D8
uv run cover_glass.py --drop 30 --dt 1e-5 --t-end 1.6e-3 --level 2 --adh-element C3D8
uv run mesh_check.py                                          # stiffness table above
uv run cover_glass.py --report-only                           # results.csv, study.csv, plots
```

## Step 3.4: adhesive debonding

**Question.** At what drop height does the glass start to peel off the frame, and how
does that depend on the adhesive's strength? In the step 3.2 drops the glass pivots on
the band: the inner edge of the adhesive is squeezed, the outer edge pulled open (41%
of the layer thickness at 50 cm). A bonded joint fails where it is pulled open.

**Approach.** The adhesive band becomes a cohesive layer with a bilinear
traction-separation law and damage (quadratic stress initiation, Benzeggagh-Kenane
mixed-mode energy, no damage in compression):

- **CalculiX** has no cohesive elements, so the law is a UMAT on the band's existing
  solid elements, built with the Project 2 tooling: `umat/src/umat_cohesive.f`,
  verified at the material point and in a single element (Project 2, step 2.4).
- **CalculiX only.** The law reproduces Abaqus's cohesive-element law, and decks of a
  single Abaqus COH3D8 element are ready (Project 2, step 2.4), but step 3.4 is not
  cross-checked in Abaqus; the references are closed-form solutions and energy
  balances.
- The strengths and fracture energies are **illustrative** values for a structural tape
  or adhesive and are varied; no test data for a specific product are used.

| Sub-step | Content | Status |
|---|---|---|
| 1 | Cohesive UMAT: material point and single element against an independent implementation | Done |
| 2 | Double cantilever beam (mode I): force-opening curve and crack growth against beam theory and LEFM | Done |
| 3 | Elastic stiffness of the cohesive layer calibrated to the Neo-Hookean adhesive of steps 3.2-3.3 (static force-travel) | Done: $K_n = 212$, $K_s = 20$ N/mm³ |
| 4 | Drop with debonding: damage along the band, drop height at damage initiation and at first separation, for a range of strengths | Done |

### Double cantilever beam (`dcb.py`)

Two aluminium arms ($E = 70$ GPa, $\nu = 0.33$), 2 mm thick and 100 mm long, bonded by
the cohesive layer (0.15 mm, the step 2.4 test constants: $K_n = 200$ N/mm³,
$G_{IC} = 0.3$ N/mm) except over a 30 mm precrack, pulled apart through a pin at mid-height of
each arm. Plane strain, half model about the middle of the layer: one arm (C3D8I, 4
layers) on a half-thickness cohesive layer whose lower face is held at $u_z = 0$.

**References**, per unit width ($EI = E' h^3/12$, $`E' = E/(1 - \nu^2)`$):

- **Beam on an elastic foundation** (Kanninen, 1973): the bonded part of the arm rests
  on the layer, a spring foundation of modulus $k = 2K_n$ per unit length,
  $\lambda = (k/4EI)^{1/4}$, $1/\lambda = 4.78$ mm. The opening of the specimen is
  $\Delta = P C(a)$, $C = \frac{2}{3EI}\left[(a + 1/\lambda)^3 + \frac{1}{2\lambda^3}\right]$.
- **Linear elastic fracture mechanics (LEFM)** with that compliance: the crack grows
  when $G = P^2 (a + 1/\lambda)^2/EI$ reaches $G_{IC}$, which gives the load-opening curve
  during growth. Simple beam theory (a rigid foundation) is shown for contrast: at
  $a_0$ it is 56% stiffer and predicts a 16% higher peak load.
- **Energy balance.** A damaging layer unloads to the origin, so the energy dissipated
  at any point of the test is exactly $\int P \mathrm{d}\Delta - P\Delta/2$. It must equal $G_{IC}$
  times the crack advance, plus what the partly damaged zone ahead of the crack has
  already absorbed.

![DCB: load against opening, crack advance, damage along the bond](runs/dcb/dcb.png)

| Elements along the bond | $T_N$ (MPa) | Peak load (N/mm) | vs LEFM peak (3.604) | Damaged zone at the end | Crack advance: failed length / energy (mm) | Load vs LEFM during growth |
|---|---|---|---|---|---|---|
| 1 mm | 2 | 3.070 | -14.8% | 9.5 mm | 30.0 / 33.5 | within 0.54% |
| 0.5 mm | 2 | 3.068 | -14.9% | 9.8 mm | 30.0 / 33.5 | within 0.44% |
| 0.25 mm | 2 | 3.068 | -14.9% | 9.9 mm | 29.8 / 33.5 | within 0.42% |
| 0.25 mm | 5 | 3.389 | -6.0% | 3.9 mm | 33.8 / 35.5 | within 0.30% |
| 0.25 mm | 10 | 3.579 | -0.7% | 0.4 mm | 35.8 / 36.1 | within 0.74% |

"During growth" is the second half of the test, openings from 4 to 8 mm.

- **Once the crack grows, the cohesive layer reproduces LEFM within 0.3 to 0.7%**, at
  every strength and mesh. The initial stiffness is within 0.7% of the beam on the
  elastic foundation.
- **The peak load depends on the strength, as cohesive-zone theory says it should.**
  At the same $G_{IC}$, a weak bond (2 MPa) develops a 10 mm damaged zone, comparable with
  the 35 mm crack, and peaks 15% below LEFM; at 10 MPa the zone is 0.4 mm and the peak
  is within 0.7% of LEFM. LEFM needs a zone small against the crack; a weak, tough
  adhesive, such as a tape, does not satisfy that, which is why the drop model uses
  the cohesive law rather than a fracture-mechanics criterion.
- **The energy balance closes.** The dissipated energy, divided by $G_{IC}$, equals the
  fully failed length plus a share of the damaged zone: 36.1 against 35.8 mm at
  10 MPa, 33.5 against 29.8 mm at 2 MPa, where the zone is 10 mm long.
- **Mesh:** 1 mm elements (10 in the damaged zone) already give the peak within 0.08%.
- **The strong layer needs viscous regularization.** At 10 MPa the static solution
  stops converging at crack initiation. A viscosity of 1e-4 of the test duration (4%
  of one increment) lets it converge, and its energy balance still closes.

**Two pitfalls found on the way:**

- **Load through a pin, not the whole end face.** Prescribing the opening on every node
  of the arm's end face made the arm 15% too stiff at the largest opening. With large
  deflection the rotating face must shorten in projected height by $h(1 - \cos\theta)$,
  and the prescribed displacement forbids it. A cantilever checked against the exact
  elastica shows it: under an end force CalculiX is within 0.25% (C3D20R and C3D8I),
  with the end face displaced 12 to 18% too stiff (C3D20R, C3D20, C3D8I) at a
  deflection of 6% of the length, where the elastica stiffens by 0.4%.
- **CalculiX uses one print frequency for every `.dat` request of a step.** A
  `FREQUENCY=20` on the damage print also thinned the force print to every 20th
  increment; the runs print every increment.

```bash
(cd ../umat && ./build_ccx_umat.sh --umat src/umat_cohesive.f)   # bin/ccx_2.23_umat_cohesive
uv run dcb.py                    # 5 runs, about 9 min
uv run dcb.py --report-only
```

### Calibrating the cohesive layer to the adhesive

For the drop, the adhesive band becomes the cohesive layer (`cover_glass.py --coh KN
KS`: one layer of C3D8 elements with the cohesive UMAT, built as
`umat/bin/ccx_2.23_umat_cohesive`). Its stiffnesses are chosen so that, before any
damage, the glass responds as with the Neo-Hookean adhesive of steps 3.2-3.3: then
debonding is the only change. The cohesive layer's springs are uncoupled, while the
Neo-Hookean band is a thin, nearly incompressible solid held by the glass and the
frame, so neither value follows from $E = 10$ MPa directly. Static ball pushes with
candidate pairs, against the Neo-Hookean push:

![Cohesive layer calibrated to the Neo-Hookean adhesive](runs/cover_glass/cohesive_calibration.png)

| $K_n$ (N/mm³) | $K_s$ (N/mm³) | Force at 1 / 2.5 mm travel | Back-face stress at 1 / 2.5 mm |
|---|---|---|---|
| 100 | 23 | -14.6% / -12.4% | -12.6% / -10.0% |
| 200 | 23 | -1.0% / +0.3% | -1.0% / +0.3% |
| 300 | 23 | +7.4% / +8.5% | +6.1% / +6.9% |
| 400 | 23 | +13.3% / +14.4% | +11.0% / +11.5% |
| 200 | 10 | -1.9% / -5.9% | -1.7% / -4.3% |
| 200 | 50 | +0.5% / +10.9% | +0.1% / +8.1% |
| 212 | 23 | +0.2% / +1.4% | +0.0% / +1.3% |
| **212** | **20** | **-0.0% / +0.1%** | **-0.1% / +0.3%** |

- **$K_n$ sets the stiffness at small travel, $K_s$ the stiffening at large travel**, where
  the glass also stretches as a membrane and pulls the band inward.
- **The chosen pair, $K_n = 212$ and $K_s = 20$ N/mm³, matches within 0.4%** in force and
  back-face stress up to 2.5 mm of travel (the 50 cm drop reaches 2.47 mm); the
  quasi-static estimates at 10, 30 and 50 cm agree within 0.3%.
- **The values are physical.** $K_s$ is close to $G/t$ = 23 N/mm³, the shear modulus of
  the adhesive over its thickness. $K_n t$ = 32 MPa is the apparent modulus of a thin,
  bonded strip of nearly incompressible rubber (2 mm wide, 0.15 mm thick): it cannot
  thin without squeezing material out sideways, so it is about three times stiffer
  than its $E$ of 10 MPa, and far less than the fully confined $K + 4G/3$ = 38 MPa.
- **The drop matches too.** The 30 cm drop with the calibrated layer (no damage), run
  to 1.6 ms, gives a peak force of 146.7 N against 146.6 N and a peak back-face stress
  of 971.1 against 971.2 MPa with the Neo-Hookean band; the adhesive's stored energy
  follows within 2%, and the energy balance closes to 0.34%. CalculiX
  reports the UMAT's strain energy (`ELSE`), so the energy check carries over.

```bash
(cd ../umat && ./build_ccx_umat.sh --umat src/umat_cohesive.f)
uv run cover_glass.py --static --d-max 3 --coh 212 20           # and the other pairs
uv run cover_glass.py --drop 30 --dt 1e-5 --t-end 1.6e-3 --coh 212 20
uv run cover_glass.py --report-only                             # cohesive_calibration.png / .csv
```

### Drops with debonding

**Demand first.** The 10, 30 and 50 cm drops with the calibrated layer and no damage
print the tractions in every element of the band at every increment (`*EL PRINT`
of S and SDV on the band). Until damage starts, a drop with damage is the same
drop, so the largest traction is the strength below which the bond starts to
fail:

| Drop | Peak peel (normal) traction | At | Peak shear traction | Strength to avoid damage, $T_S = T_N$ |
|---|---|---|---|---|
| 10 cm | 4.94 MPa | 1.38 ms | 0.24 MPa | 4.95 MPa |
| 30 cm | 8.13 MPa | 1.36 ms | 0.72 MPa | 8.16 MPa |
| 50 cm | 10.01 MPa | 1.27 ms | 1.14 MPa | 10.07 MPa |

- **The bond is peeled, not sheared.** The glass pivots on the band: the outer half
  is pulled open, the inner half squeezed (no damage in compression), and the shear
  stays below 12% of the peel.
- **The peel peaks at the middle of the long side**, on the outer half of the band,
  and falls to half about 30 to 40 mm along it; the short sides see less than half
  (1.7 to 4.9 MPa), the corners almost nothing.
- **The peel peaks at the largest deflection**, about 0.15 ms after the contact
  force, and at 50 cm it is 11% above the static push to the same travel.

**Then eight drops with damage**, strengths around those thresholds ($T_N = T_S$, the
illustrative assumption), fracture energies $G_{IC} = 0.5$ and $G_{IIC} = 1.0$ N/mm (a tough,
tape-like bond), the calibrated stiffness, to 3.5 ms:

![Drops with debonding: demand against strength, damage along the band, force and stress](runs/cover_glass/debonding.png)

| Drop | $T_N = T_S$ | Damage starts | Largest damage | Damaged from the middle of the long / short side | Peak force (bonded) | Peak back-face stress (bonded) |
|---|---|---|---|---|---|---|
| 10 cm | 2.5 MPa | 0.55 ms | 0.67 | 39 / 0 mm | 71.3 N (72.7) | 515 MPa (524) |
| 10 cm | 5 MPa | none | 0 | | 72.7 N (72.7) | 524 MPa (524) |
| 30 cm | 2.5 MPa | 0.29 ms | 0.88 | 57 / 16 mm | 130.0 N (146.7) | 874 MPa (971) |
| 30 cm | 5 MPa | 0.59 ms | 0.67 | 36 / 0 mm | 136.9 N (146.7) | 917 MPa (971) |
| 30 cm | 8 MPa | 1.33 ms | 0.09 | 8 / 0 mm | 146.7 N (146.7) | 971 MPa (971) |
| 50 cm | 2.5 MPa | 0.25 ms | 0.93 | 63 / 22 mm | 179.3 N (213.5) | 1,151 MPa (1,324) |
| 50 cm | 5 MPa | 0.53 ms | 0.85 | 45 / 0 mm | 194.1 N (213.5) | 1,226 MPa (1,324) |
| 50 cm | 8 MPa | 0.85 ms | 0.74 | 27 / 0 mm | 201.0 N (213.5) | 1,259 MPa (1,324) |

The energy balance closes within 0.5% in every run (CalculiX's `ELSE` of the UMAT
includes the energy the damage dissipates).

- **The demand map predicts initiation.** At 10 cm the 5 MPa bond, just above the
  4.95 MPa demand, stays intact; at 30 cm the 8 MPa bond, just below the 8.16 MPa
  demand, is touched ($D = 0.09$) late, at the peak deflection. Weaker bonds start
  early, at 0.25 to 0.6 ms, while the force is still rising.
- **No bond separates fully in one drop**, even the 2.5 MPa one at 50 cm, which ends
  93% damaged over 63 mm of each long side and 68% at the middle of the short side.
  With $G_{IC} = 0.5$ N/mm the band can absorb the energy without opening a crack; a
  second drop would start from that damage.
- **Debonding protects the glass.** A damaged band is a softer support, so the glass
  deflects more and is less curved under the ball: at 50 cm the peak back-face stress
  falls from 1,324 MPa (bonded) to 1,259, 1,226 and 1,151 MPa for 8, 5 and 2.5 MPa
  bonds, by up to 13%. The design trade-off is between the bond, which a weak
  adhesive gives up, and the glass, which a strong adhesive loads harder.

**Limits.** The strengths, the $T_S = T_N$ assumption and the fracture energies are
illustrative, not data for a product; adhesives are also rate-dependent, and much
stronger at impact rates than in a slow test. Nothing supports the glass inside the
band: a display stack would limit its rotation at the edge, so the peel here is an
upper bound. The band is one element thick and two wide, the damage has not been
checked for mesh convergence across the band width, and only single drops are
simulated.

```bash
uv run cover_glass.py --drop 10 --dt 1e-5 --t-end 3.2e-3 --coh 212 20              # demand (no damage), also 30, 50
uv run cover_glass.py --drop 30 --dt 1e-5 --t-end 3.5e-3 --coh 212 20 \
    --coh-strength 5 5 --coh-energy 0.5 1.0                                       # with damage
uv run cover_glass.py --report-only                                               # debonding.csv, debonding.png
```
