# fea-portfolio

Hands-on finite element analysis (FEA) projects, run in **CalculiX** (ccx, open
source) on a MacBook and cross-checked in **Abaqus/Standard** (Learning Edition,
on a Windows VM) from the same Abaqus-format input deck.

Three principles shape the work:

- **Methods, not just models.** Every project ends in a reusable script or tool
  that reruns from one command: mesh, deck, solve, parse, plot.
- **Two solvers, one input deck.** Each model runs in both CalculiX and Abaqus,
  and every difference between them is traced to its cause and logged.
- **Product-relevant physics.** Contact, impact on glass, hyperelastic and
  viscoelastic polymers, adhesives and thermal mismatch.

## Projects

| # | Project | Physics | Solvers | Status |
|---|---|---|---|---|
| 1 | [Verification and convergence suite](verification/README.md) | Linear static, contact | ccx + Abaqus | **Done**: 5 benchmarks |
| 2 | [User material (UMAT) for a device polymer](umat/README.md) | Finite-strain hyperelastic + viscoelastic | ccx (UMAT host) + Abaqus (built-in reference) | **Done**: UMATs verified, calibrated to Treloar's data, O-ring seal model matches Abaqus |
| 3 | [Ball drop on cover glass](impact/README.md) | Impact, contact, explicit dynamics | Abaqus/Explicit + ccx | **Done**: Hertz impact verified; cover-glass drop, studies and Abaqus cross-checks; adhesive debonding with a cohesive UMAT |
| 4 | [Snap-fit hook: automated DOE + machine-learning surrogate](snapfit/README.md) | Bending, frictional contact | ccx + Python | Done: verified model, 125-design DOE, GP surrogate over a closed-form beam estimate (2 to 3% error), designs picked with it confirmed by FE; the textbook guide accepts designs that fail |
| 5 | [Warpage from thermal-expansion mismatch](warpage/README.md) | Thermo-mechanical, thermal-expansion mismatch | ccx (+ a thermoelastic UMAT) | **Done**: bimaterial verification; molded-package warpage through the glass transition, where the standard elastic input and an incremental law disagree in sign; joint strains on a board; thin-plate bifurcation against a Ritz model |

## Project 1: verification and convergence suite

How do you know a model is right before anyone uses it? Five benchmarks with
known answers, each solved over a mesh-refinement sweep with up to five element
types, in both solvers. Every gap, against the reference or between the
solvers, is traced to its cause: element formulation, mesh, boundary
conditions, or the limits of the reference itself.

![NAFEMS LE1 convergence, CalculiX and Abaqus](verification/runs/nafems_le1/le1_convergence.png)

| Benchmark | Reference | Key result |
|---|---|---|
| 0. Single-element tension | Closed form | Exact in both solvers |
| 1. End-loaded cantilever | Timoshenko beam theory | Converged 3D tip deflection 1.5976 mm, 0.34% below beam theory, entirely from the clamped root |
| 2. Plate with a hole | Kirsch (exact); Peterson's handbook fit | Kirsch peak stress to 0.013%; converged $K_{t,\mathrm{net}} = 2.522$, 0.55% above Peterson's fit |
| 3. Hertz sphere-on-flat contact | Hertz theory | Contact radius within 0.14%; peak pressure +0.7%, from Hertz's small-contact assumption |
| 4. NAFEMS LE1 elliptic membrane | NAFEMS target 92.7 MPa | Converged 92.658 MPa, the target rounded to three figures |

Full models, results tables and derivations:
[`verification/README.md`](verification/README.md).

### Selected findings

- **The same element name can hide different formulations.** Abaqus and
  CalculiX disagree by up to 87% on a coarse `C3D8` cantilever. An independent
  8-node hexahedron solver written in NumPy reproduces both programs to every
  printed digit and shows the cause: Abaqus uses selectively reduced
  integration (the B-bar method), CalculiX plain full integration.
- **A clamped root, not the mesh, limits convergence.** Quadratic elements
  converge at order 1.6 instead of 4 on the cantilever. Removing the stress
  singularity at the clamped edge restores order 3.8 and brings the 3D model
  within 0.003% of Timoshenko beam theory.
- **Shear locking depends on element shape, not layer count.** Adding layers
  through the depth stalls at 72% of the answer; shortening the elements
  removes the locking.
- **Coarse reduced-integration results can be pure artefact.** With one `C3D8R`
  element through the depth, scaling the hourglass stiffness by 10 changes the
  deflection by exactly 10. Enhanced hourglass control brings it within 0.03%.
- **Reference values carry their own error.** Peterson's curve fit is 0.55%
  from a mesh that reproduces the exact Kirsch solution to 0.013%; Hertz theory
  is 0.7% high on peak pressure at $a/R = 0.05$, an error that scales with $a/R$;
  the NAFEMS LE1 target is a rounding of 92.658 MPa.
- **CalculiX solves 2D elements in 3D, and it shows.** At the specified 100 mm
  section, CalculiX's LE1 answer is 0.38% high; Abaqus, solving true plane
  stress, matches CalculiX's thin-section result to 0.01%. The same expansion
  makes thin `CPS4R` elements unusable and zeroes the contact pressure on the
  axis of axisymmetric models.
- **Straight-edged elements put a corner on a curved boundary.** Linear `CPS4`
  overshoots the LE1 stress by up to 2% and converges from above. Quadratic
  elements with their edges forced straight overshoot too (+2.8% at 96
  elements, +1.0% at 384), which isolates the polygonal geometry as the main
  cause of the Abaqus overshoot.
- **Solver pitfall:** multithreaded CalculiX 2.23 returned wrong answers with no
  error message, so every run is single-threaded.

### Solver differences

What changes between the CalculiX and Abaqus decks, and what behaves
differently with the same deck.

| Topic | CalculiX 2.23 | Abaqus/Standard Learning Edition 2026 | Effect seen |
|---|---|---|---|
| `C3D8` | Plain full integration | Selectively reduced integration (B-bar) | Up to 87% apart on a coarse bending mesh |
| `C3D8R` hourglass control | Own default; ignores `*SECTION CONTROLS` (warns) | Stiffness method by default; `*SECTION CONTROLS` honoured | 2.8x vs 92x too flexible with one element through the depth |
| Plane-stress `CPS*` elements | Expanded to 3D bricks of the section thickness | True 2D | Thickness changes the stress (+0.38% on LE1); thin `CPS4R` far too stiff |
| Axisymmetric `CAX*` elements | Expanded to a 2-degree wedge; forces reported for the wedge (x180) | True 2D; forces for the full 360 degrees | Zero contact pressure on the axis in CalculiX |
| Incompatible-mode `CPS4I`, `CAX4I` | Not available | Available | Best first-order element for notch stress (Abaqus only) |
| Contact | Node-to-surface did not converge; surface-to-surface used | Surface-to-surface | Same force; quadratic contact pressure 70% off in CalculiX at 4 elements across the contact, 2% in Abaqus |
| Results output | `*NODE FILE`, `*CONTACT FILE` to `.frd` | `*EL PRINT, POSITION=AVERAGED AT NODES`, `*CONTACT PRINT` to `.dat` (4 significant figures) | Separate parsers; Abaqus resolution 0.03% |
| Reaction totals | `*NODE PRINT, TOTALS=ONLY` | `TOTALS=YES` (ONLY is rejected) | Keyword differs |
| User subroutines (UMAT) | Compiled into the solver | Refused by the Learning Edition | UMATs run in CalculiX; Abaqus built-in models are the reference |
| Size limit | None (laptop memory) | 1,000 nodes | Fine meshes in CalculiX only |

## Project 2: user material (UMAT) for a device polymer

User material subroutines written to the Abaqus/Standard interface in Fortran,
compiled into CalculiX, and verified at three levels: a material-point driver,
single-element tests against closed-form solutions, and cross-checks against
the built-in models in CalculiX and Abaqus. The Abaqus Learning Edition refuses
user subroutines, so CalculiX hosts the UMAT and the same decks with Abaqus's
built-in model are the independent reference.

| Step | Material | Status |
|---|---|---|
| 2.1 | Compressible Neo-Hookean hyperelasticity | Done: UMAT verified in CalculiX, matches Abaqus's built-in model |
| 2.2 | Finite-strain viscoelasticity (Prony series) on top of 2.1 | Done: matches Abaqus's built-in `*VISCOELASTIC` to print precision |
| 2.3 | Fit to Treloar's rubber data; O-ring seal part model | Done: O-ring seal force within 0.1% of Abaqus's built-in model |
| 2.4 | Cohesive layer with damage (for Project 3, step 3.4) | Done in CalculiX: material point, single element, DCB against LEFM |

![O-ring seal model](umat/figures/oring_problem.png)

Details: [`umat/README.md`](umat/README.md).

## Project 3: ball drop on cover glass

A steel ball dropped on a phone-size cover glass, built up from a case with a
closed-form answer to the product question: how does the peak tensile stress
in the glass depend on drop height, glass support and adhesive stiffness?
CalculiX runs implicit dynamics; Abaqus runs Standard (implicit) and Explicit.

| Step | Model | Status |
|---|---|---|
| 3.1 | 20 mm steel ball on a thick glass block, axisymmetric, against Hertz impact theory | Done: CalculiX peak force +1.5%, contact time -1%, rebound speed = impact speed; Abaqus/Standard within 1.4% of CalculiX, Explicit within 1.1% of Hertz |
| 3.2 | Ball on a 0.6 mm cover glass bonded to a frame by an adhesive band | Done: 10 to 50 cm drops, 524 to 1,324 MPa peak back-face stress, 17 to 20% above the quasi-static estimate; Abaqus/Explicit agrees (force within 4.3%, stress at the same point within 3 to 7%) |
| 3.3 | Studies: drop height, adhesive modulus, support; mesh, time step, energy balance | CalculiX done: a 100x stiffer adhesive raises the peak stress 32%, a 4x wider band 17%; the drop is 14 to 27% above the quasi-static estimate in every case |
| 3.4 | Adhesive debonding: the adhesive band as a cohesive layer (CalculiX cohesive UMAT) | Done: UMAT verified against LEFM (DCB, within 0.7%), calibrated to the adhesive; damage starts where the drop's peel demand exceeds the strength, and debonding lowers the glass stress by up to 13% |

- **Solver pitfall:** CalculiX (2.21 and 2.23) gets dynamics with
  axisymmetric elements wrong: initial velocities are ignored and a free body
  under gravity moves 1.9 times too far. The CalculiX runs therefore use a 5
  degree 3D wedge held axisymmetric by a cylindrical transform.
- **Modelling pitfall:** a linear elastic adhesive under large deflection
  (St Venant-Kirchhoff) collapses where the glass edge crushes it, which made
  the plate 21% too soft at 50 cm and stalled the drop. A Neo-Hookean adhesive
  with the same small-strain constants fixes it.
- **Element pitfall:** CalculiX's incompatible-mode C3D8I gets softer, not
  stiffer, as a thin adhesive layer is refined (19% at 4 layers); fully
  integrated C3D8 converges.

![50 cm ball drop on the cover glass](impact/figures/drop50cm.gif)

Details: [`impact/README.md`](impact/README.md).

## Quick start

Requirements: [uv](https://docs.astral.sh/uv/) and CalculiX (`ccx`). Abaqus is
needed only for the cross-checks; its results are already committed.

```bash
brew install costerwi/homebrew-calculix/calculix-ccx   # macOS
cd verification
uv run cantilever.py        # about 1 minute
uv run plate_hole.py        # about 10 seconds
uv run hertz_contact.py     # about 3 minutes
uv run nafems_le1.py        # about 2 minutes
```

Each script writes its input decks, a `results.csv` and a convergence plot to
`verification/runs/<benchmark>/`, plus the Abaqus decks that fit under the
1,000-node cap. Results are also converted to VTK files for viewing in
ParaView.

## Project 4: snap-fit hook, DOE and surrogate

A parametric cantilever snap-fit hook in CalculiX: a steel pin rides up the
lead ramp, drops behind the retention face and is pulled back off. The product
question: which hook geometries give the wanted insertion and pull-off forces
without over-straining the root? Answered with an automated DOE over the
geometry and a machine-learning surrogate trained on it.

| Step | Content | Status |
|---|---|---|
| 4.1 | Parametric model, verified against beam theory and the design-guide formulas | Done: bending within 2.2%, root strain within 2% of the guide, insertion force within 10%; the textbook pull-off formula over-predicts by 55 to 75% |
| 4.2 | Automated DOE: space-filling sample, parallel runner, result cache | Done: 125 designs (100 training, 25 test), all solved on the first attempt in 2 hours on 6 parallel jobs; the textbook guide misses the pull-off force by 1.5 to 6 times and the tapered-beam strain by up to 1.7 times |
| 4.3 | Surrogates: Gaussian process, response surface, physics-informed residual | Done: a GP over a closed-form beam estimate predicts the 25 test designs to 2.6% (insertion), 2.4% (pull-off) and 1.6% (root strain) RMS; with 15 FE runs it predicts the insertion force to 3.2%, which a plain GP does not reach with all 100 |
| 4.4 | Feasible region, sensitivities, FE confirmation of surrogate-picked designs | Done: designs picked by the surrogate meet the requirements in the FE (surrogate within 2.7%); the design picked by the textbook guide fails its pull-off requirement by 46%. The guide accepts 36% of the design space, of which 82% fails |

- **Solver pitfall:** CalculiX's surface-to-surface contact fixes each slave
  point's projection for an increment, so on a curved master (the pin) the
  contact force tilts: a spurious friction of about 0.07 with none defined.
  The pin is made the slave, with the hook's flat faces as master.
- **Post-processing pitfall:** the raw maximum of the force history can be a
  single-increment contact spike (up to 80% high, more than 10% in 9 of the 125
  DOE designs). Peaks are taken from a 3-point running median, and the pull-off
  peak only before release.
- **Measurement pitfall:** next to a fully clamped root the axial strain reads
  23% low (the clamp stops the Poisson contraction); the model reports axial
  stress $\sigma_{xx}/E$, which matches beam theory exactly.

![Snap-fit model](snapfit/figures/model.png)

Details: [`snapfit/README.md`](snapfit/README.md).

## Project 5: warpage from thermal-expansion mismatch

Silicon, copper, board laminate and mold compound expand at different rates, so
cooling an electronic assembly from its molding or soldering temperature bends
it. A warpage model in CalculiX, verified against closed-form solutions before
it is used on a package and a board.

| Step | Content | Status |
|---|---|---|
| 5.1 | Verification: free expansion, bimaterial strip and plate, thin film, free-edge stresses | Done: curvature within 0.1% of the closed-form multilayer solution; the silicon stress rises 36% from strip to plate at the same curvature; Stoney's formula is 6% high even for a film 2% of the substrate thickness |
| 5.2 | Molded package: warpage against temperature through the mold compound's glass transition | Done: above the transition the warpage reaches +32 µm at reflow; below it, temperature-dependent elastic data (total form) and an incremental law (a UMAT) give +16 and −35 µm at room temperature: opposite signs, and the FE follows the closed form of each |
| 5.3 | Package on a board: solder-joint strain and board warpage over −40/125 °C | Done: corner-joint shear range 0.56 to 0.65%, a third to two fifths of the rigid-body (DNP) estimate; two thirds with the solder 10 times softer |
| 5.4 | Large deflection: bifurcation of a thin bilayer plate | Done: CalculiX and an independent Ritz model agree on the bifurcation from spherical to cylindrical (at $\kappa_0 L^2/h \approx 18$) and the curvature after it (1%) |

- **Input pitfall:** CalculiX (like Abaqus) reads a temperature-dependent
  expansion coefficient as the secant value from the reference temperature.
  Datasheet values for mold compounds (CTE1, CTE2) are tangent values; entered
  directly they give here 2.7 times the thermal strain.
- **Singularity:** where the interface between two materials meets a free edge,
  the stresses do not converge with the mesh; the force the interface carries
  does (within 0.3%).
- **Modelling pitfall:** temperature-dependent `*ELASTIC` data is a total law,
  $\sigma = \mathbb C(T)(\varepsilon - \varepsilon^{th})$: it loads a mold
  compound's shrinkage above its glass transition at the room-temperature
  modulus. An incremental law (written as a UMAT, verified on single elements)
  reverses the sign of the package's room-temperature warpage and halves the
  die stress.

Details: [`warpage/README.md`](warpage/README.md).

## Repository layout

```
verification/                   Project 1
  README.md                      full write-up of every benchmark
  cantilever.py                  benchmark 1
  plate_hole.py                  benchmark 2
  hertz_contact.py               benchmark 3
  nafems_le1.py                  benchmark 4
  *_geometry.py                  problem schematics and mesh figures
  *_check.py, *_sensitivity.py   investigations
  fea_common.py                  deck writing, solver runs, result parsing
  frd2vtu.py                     CalculiX results to VTK
  tension*.inp                   benchmark 0
  runs/                          committed results, plots and Abaqus decks
umat/                            Project 2
  README.md                      write-up and verification results
  src/                           UMAT Fortran source
  build_ccx_umat.sh              builds CalculiX with the UMAT compiled in
  ref/                           Python reference implementation of the material
  tests/                         material-point driver and single-element tests
  calibration/, data/            fit to Treloar's rubber data
  part/                          O-ring seal model and its illustrations
  figures/                       O-ring illustrations
impact/                          Project 3
  README.md                      plan and write-up
  hertz_impact.py                step 3.1, Hertz impact verification
  cover_glass.py                 step 3.2, ball drop on the cover glass (CalculiX, Abaqus/Explicit decks)
  abaqus_extract_cover_glass.py  .odb to CSV for the Abaqus/Explicit drops
  mesh_check.py                  step 3.3, plate stiffness for each mesh parameter
  dcb.py                         step 3.4, double cantilever beam with the cohesive UMAT
  sketch_cover_glass.py          problem, model and mechanism illustrations
  animate_drop.py                drop animation (GIF, MP4) from the CalculiX results
  revolve.py                     axisymmetric mesh to 3D wedge for CalculiX dynamics
  figures/                       illustrations and the drop animation
  repro/                         minimal decks for the CalculiX axisymmetric-dynamics bug
  runs/                          results, plots and Abaqus decks
snapfit/                         Project 4
  README.md                      plan and write-up
  snapfit.py                     parametric hook model: mesh, deck, run, results
  verify.py                      step 4.1, verification against beam theory and the design guide
  doe.py                         step 4.2, design of experiments: sample, parallel runner, cache
  surrogate.py                   step 4.3, surrogates: GP, response surface, physics-informed residuals
  design.py                      step 4.4, feasible region, Sobol sensitivities, picked designs checked by FE
  sketch_snapfit.py              model figure
  figures/                       illustrations
  runs/                          decks, results and plots
warpage/                         Project 5
  README.md                      plan and write-up
  bimaterial.py                  step 5.1, thermal-mismatch verification against closed forms
  package.py                     step 5.2, molded-package warpage, total and incremental thermoelasticity
  assembly.py                    step 5.3, the package on a board: joint strains, board warpage
  bifurcation.py                 step 5.4, thin-plate bifurcation (FE and a Ritz model), large deflection
  runs/                          decks, results and plots
```

## Tools

CalculiX 2.23 on macOS; Abaqus/Standard Learning Edition 2026 on a Windows VM;
Python (NumPy, Matplotlib) for meshing, deck generation, parsing and plots;
ParaView for viewing results.

The Abaqus Learning Edition is for learning; these are personal,
non-commercial projects.

## License

[GPL-3.0](LICENSE) (GNU General Public License, version 3).
