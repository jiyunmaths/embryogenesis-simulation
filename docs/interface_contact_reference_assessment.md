# Pairwise material and explicit-contact reference: assessment

The bounded CPU screen completed in **21.73 seconds**, with no GPU use or new
developmental histories. The pairwise diffuse material screen passes, the sharp
junction reference passes, and the explicit-contact reference passes after a
preserved audit correction. Production mechanics and transport are unchanged.

## What changed

The new [CPU reference](../embryo/interface_contact_reference.py) accepts one
independent tension for each interface. Its four-phase test matrix cannot be
represented by the previous additive law: the best additive fit still has a
maximum residual of 0.166667 in model tension units. Strict triangle inequalities
are required in this screen; complete wetting and directional polarity are not
qualified. This is a material test with four phase variables, not a four-cell
packing simulation.

The energy is based on the asymmetric XMPF construction; equations, parameter
meanings, source and fixed gates are in the [protocol](interface_contact_reference.md).
The implementation differentiates the spatially varying coefficient as well as
the barrier and gradient terms. An independent energy-difference test checks
that derivative. No developmental code calls this module.

## Results

| Check | Result |
| --- | --- |
| Six planar interface pairs at two spacings | 12/12 pass; maximum tension error 0.09235% |
| Independent directional force check | Relative discrepancy 8.56e-10 |
| Absent-phase reduction and phase relabeling | Pass |
| Eight short relaxation paths | All pass; no backtracks |
| Unseeded extra phases | Remain exactly zero |
| Seeded extra phases | Endpoint peak decreases 3.94–3.98%; no >1% transient growth |
| Four paired timestep comparisons | Maximum endpoint phase difference 1.45e-10 |
| Sharp junctions, two tension sets and two starts | 4/4 pass; maximum force residual 4.15e-11 |
| Explicit polygonal contacts | 32/32 pass after audit correction |
| Known circular area approximation | Maximum error 0.16056% (64 vertices) |
| All 24 supplied positive-gap cases | Exactly zero area and zero numerical exchange |

The short relaxation uses spacings 0.01/0.005, timesteps 0.00005/0.000025,
logistic length 0.03 and final model time 0.2. Its seeded-phase result is a local,
finite-horizon stability check, not a proof for arbitrary tensions or junctions.
The sharp junction minimizes weighted segment lengths independently and matches
the Neumann angles; **the diffuse solver has not yet reproduced this junction**.

The contact algorithm intersects supplied opposed planar convex faces. It can
represent direct membrane contact without interpreting diffuse tails as contact.
This is an independent geometric reference, **not an extraction algorithm for
the existing phase fields**. Rotation, gap, area and unequal-volume exchange
checks do not resolve that missing conversion. Geometry close to floating-point
resolution is explicitly limited; macroscopic gap exclusion does not imply that
arbitrarily small gaps are numerically identifiable. This planar-face reference
also does not represent extracellular diffusion around cells.

## Preserved reporting failure and correction

The original report marks 24 positive-gap cases failed. All have area and
conductance exactly zero. The driver incorrectly applied the exact identity gate
to `max_concentration_error`, which compares numerical concentrations with an
algebraically rearranged analytic solution. That analytic expression introduces
2.7756e-17 roundoff even though the numerical solution equals its initial state.

The [additive review](../archive/study-runs/2026-11-08-interface-contact-reference/review.py)
checks the registered quantity directly: `expm(Delta*t) @ initial - initial`.
It is exactly zero at every specified time in all 24 gap cases, for both
transport interpretations. The independent analytic tolerance remains 1e-12;
no threshold, trajectory or contact estimator was changed. Regression tests also
ensure nonzero conductance cannot pass the zero-flux gate. The original failed
report and status remain intact, alongside the corrected review.

Saved-field review verified all six original source pins and artifact hashes,
recomputed all twelve planar energies, four sharp junctions, eight endpoint
energies/extra-phase peaks/simplex errors, four timestep differences and all
32 contact areas and exchange records. It does not rerun the entire relaxation
history. The focused test suite contains 26 passing tests, including the earlier
calibration tests.

## Decision

Proceed next to a **moving asymmetric diffuse-interface junction** compared
against this independent sharp force-balance reference, with spatial and temporal
refinement and an extra-phase perturbation. This tests whether the candidate
energy actually realizes the reference angles dynamically. If that passes,
check an asymmetric doublet with volume control and then 4–8-cell packing.

In parallel with that progression, define how shared faces will be reconstructed
from evolving fields, with an explicit unresolved-gap category. Do not promote
known supplied geometry into a claim that reconstruction is solved. Membrane
permeability and extracellular ligand transport still need separate physical
interpretations; preserve full ligand dynamics. Developmental integration
remains blocked. No new developmental history, sorting or identity result follows
from this screen.

## Evidence

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/interface-contact-reference-20261108`.

The [review archive](../archive/study-reviews/2026-11-08-interface-contact-reference/)
contains the original protocol/report/status, corrected review, test output and
source manifest. The [registered runner](../archive/study-runs/2026-11-08-interface-contact-reference/run.py)
preserves the original reporting behavior for reproducibility; the separate
review records the correction rather than overwriting it.
