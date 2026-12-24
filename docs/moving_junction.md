# Moving asymmetric diffuse junction: registered CPU test

This test asks whether the pairwise diffuse energy dynamically realizes the
independent sharp-junction force balance. It does not test cells, volume control,
contact reconstruction, polarity, division or biological differentiation.
The developmental solver and the pinned material-reference study are unchanged.
A separate 200-step timing probe and one coarse t=1 exploratory forecast are
used only to estimate cost and check setup; neither counts as acceptance.

## Geometry and material

Use the energy and mobility in [the pairwise material protocol](interface_contact_reference.md)
without changing their parameters or force law. The new Numba implementation
must match the original NumPy energy, force and eight-step trajectory within
1e-10 before launch; use float64, no fast-math, one CPU thread per worker.

Four phase fractions occupy a square [-0.5,0.5]^2. Fractions outside a disk of
radius 0.45 are fixed. Three interfaces meet at one junction; pair tensions
sigma_01=1, sigma_12=1.3, sigma_20=1.6. The fourth phase has tension 1.5 against
each other phase. These are synthetic partial-wetting tensions in model units.
The logistic length is delta=0.03. There is no volume penalty.

Boundary interfaces meet three equally spaced anchors on the disk. Independently
minimize the sum of the three sharp segment lengths weighted by their tensions
(the previous sharp reference, scaled by 0.45). This supplies a position and
Neumann angles, not a target imposed on the evolving field. Start the diffuse
junction 0.12 to the right and 0.08 above this position. Construct three smoothed
sectors joining that displaced point to the anchors; fix the exterior to sectors
centered at the origin. The initial state is not the equilibrium solution.

## Fixed panel, clocks and observations

Eight paths: spacings 0.02/0.01, dt=0.00005/0.000025, extra-phase seed 0/0.001.
The seed is a Gaussian of width 0.09 centered at the initial junction, zero
outside the disk; multiply the other fractions by (1-seed) to conserve their sum.
End at model time 6. Observe every 0.25 and save full fields at 0,1,...,6 plus
late-quarter times 5.25,5.5,5.75. No automatic extension or replacement run.
Use up to four independent CPU workers; save all outputs on data4.

The solver uses fixed steps. Reject nonfinite values, values outside [0,1], or
per-step energy increases above 1e-12 times max(1,|energy|). Do not clip, renormalize
or silently reduce dt. An interrupted/failed path remains failed and must not
produce a complete-panel claim. Require summed-fraction error <=1e-10 and exact
fixed-boundary preservation. Record maximum fourth-phase fraction over all steps.

Find the junction by solving u0=u1=u2 near the maximum of u0*u1*u2. Require
residual <1e-7 and all three fractions >0.1. Find each interface as a unique
pairwise-equality crossing on circles of radius 4 delta and 6 delta around that
junction, keeping only crossings where the two phases dominate. The two radial
readouts are retained separately. Validate the extractor first against supplied
symmetric and asymmetric straight-ray interfaces (angle error <=0.25 degrees).

## Gates, kept separate

1. **Numerical paths:** finite bounded simplex, energy descent and fixed-boundary
   gates above. Eight-step accelerated/reference error <=1e-10 and split-step
   restart error exactly zero. A path that raises an exception fails explicitly.
2. **Refinement:** compare all matched late observations (t=5 through 6).
   Timestep differences: full field <=0.002, junction position <=0.002, all angles
   <=0.5 degrees. Mesh differences: interpolated full field <=0.03, position
   <=0.015, angles <=2 degrees. Interpolate fine to coarse centers without
   extrapolation. No formal convergence order is claimed from two meshes.
3. **Motion and force balance:** for every path, junction displacement from its
   measured initial position >=0.05; final distance to sharp position <=0.03
   and at most 25% of initial distance. Across the whole late window, phase rate
   <=0.001, every angle at both radii within 5 degrees of the sharp prediction,
   and radial angle discrepancy <=2 degrees. These are bounded finite-interface
   tolerances, not experimental calibration. Report failures without moving gates.
4. **Extra phase:** initially absent phase remains <=1e-12; seeded peak never
   exceeds 1.01 times its initial peak and final peak does not exceed initial.
   Compare seeded and unseeded results descriptively; not independent histories.

The sharp position presumes straight interfaces and point anchors. Finite diffuse
boundary layers and the pixelated disk can produce systematic offsets; passing
these gates does not settle the zero-width limit or all boundary effects.

## Decision

A complete pass permits an asymmetric doublet with volume control, then small
packing tests. A failure identifies whether numerics, motion/relaxation,
force-balance readout, or extra-phase stability needs attention first. Do not
promote the model to developmental simulation. Direct contact reconstruction
from evolving fields and extracellular transport remain separate unresolved tasks.
