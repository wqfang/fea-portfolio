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
| 3.2 | Ball on a 0.6 mm cover glass on an adhesive frame, quarter model | Quasi-static plate + Hertz estimate; CalculiX vs Abaqus/Explicit | Next |
| 3.3 | Studies: drop height, adhesive modulus, support; mesh, time step, energy balance | Convergence; energy checks | Planned |
| 3.4 | Optional: adhesive debonding with cohesive elements | | Optional |

**Step 3.2 model (planned).** Aluminosilicate glass 70 x 150 x 0.6 mm (quarter
model 35 x 75 mm), bonded along its edge by a 2 mm wide, 0.15 mm thick adhesive
band (E about 10 MPa, varied 1 to 100 MPa) to a rigid frame. 20 mm steel ball
(32.9 g) dropped on the centre from 10 to 50 cm (1.4 to 3.1 m/s). Outputs: contact
force, peak maximum principal stress on the back face under the impact (where
thin cover glass fails in ball drop), ball rebound, and the energy balance
(kinetic, strain, artificial hourglass, contact). Abaqus/Explicit uses an analytical
rigid sphere with a point mass and shell or reduced-integration solid glass to stay
under the Learning Edition's 1,000-node cap; CalculiX uses solid glass at a finer
mesh. A quasi-static estimate (plate stiffness from a static run plus Hertz contact
compliance, with energy conservation) shows how much plate inertia matters.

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
