# Spatial cavity compartments during moving development

**History 1314 passes the late cavity gate at the coarse timestep only.** Both corrected runs finished through t=48 and passed the conservation and compartment-identity audits. The refined run remains fragmented into several wet compartments. The requested result is therefore not established at both timesteps.

The preceding moving model redistributed water among surviving contacts when a cavity's supporting contact vanished. This test retains each wet disappearing pocket as an independent fluid compartment with its water, salt, position, inherited orientation and stable identity. Its position follows the tissue affine deformation and its clearance follows the changing envelope and liquid volume. Surviving inherited neighbor relations supply candidate hydraulic paths. Film wetting, geometry, pressure and water charges are recalculated. [Prior moving result](../2026-12-05-moving-constrained-donor-supply/assessment.md) · [Protocol](protocol.md)

The original contact geometry continues to evolve, as do chemistry, fluid pressure and the stronger donor source. The source compensates net film export and concurrent ordinary water losses in active donor pockets and is unlimited in cumulative supply. The existing native slit water constraint remains active. The late gate requires the same enclosed fluid identity to contain at least 80% of all liquid, including film water, through t=43–48.

The new compartment inherits a cap-shaped wall and pressure-force attachment to its former supporting cells. Its inherited pumping area and finite neighbor-segment lengths are proxies. The test checks containment within the embryo envelope. It omits explicit cavity-wall deformation and excluded liquid volume within neighboring cells. The result is a reduced compartment experiment conditional on these assumptions.

The conversion fixture verifies that a removed contact's whole water and salt inventory enters exactly one independent compartment with no redistribution and no amount loss. The source graph remains intact, the identity persists, and a prescribed tissue deformation advects the compartment as expected. [Audit](audit.py)

## Matched outcome

Both simulations start from the zygote, retain moving contact geometry and continue chemistry, pumping and pressure feedback. The developmental steps are 0.5 and 0.25, with hydraulic steps 0.005 and 0.0025. The existing 35-degree cap law, physically estimated nominal curvature, eight adaptive film routes, native water-constrained slit solver and stronger donor-only replenishment are retained.

| Metric | Coarse step 0.5 | Refined step 0.25 |
| --- | ---: | ---: |
| Same enclosed compartment above 80% through t=43–48 | Yes | No |
| Minimum largest bulk share t=43–48, films in denominator | 85.46% | 28.80% |
| Largest share at t=48 | 86.40% | 28.80% |
| Largest bulk cavity at t=48 | 2.005 pL | 0.789 pL |
| Total liquid at t=48 | 2.320 pL | 2.740 pL |
| Wet compartments at t=48 | 4 | 7 |
| Independent compartments retained after contact loss | 1 | 2 |
| Largest final compartment independent of cell contact | Yes | Yes |
| Native slit rejections | 0 | 0 |
| Wet exterior crossings | 0 | 0 |
| Water-limited slit projections | 39 | 1 |
| Gross relay exchange | 3.761 pL | 1.921 pL |
| External donor water supplied | 7.394 pL | 4.921 pL |

[Audited summary](summary.json) · [Trajectories](persistent_cavity_compartments.png)

## What retaining the cavity changes

In the coarse run, the dominant pocket at contact 001001–001100 loses its contact at t=43.5. Its complete 2.004 pL liquid inventory and salt enter the independent compartment cavity-0084. The former representation distributed that same inventory among 20 surviving contacts and dropped the leading share to 9.13%. The new representation retains one identity, with no redistribution of this wet pocket, and maintains at least 85.46% through t=43–48. Its smallest late normalized envelope clearance is 0.29065, above the registered 0.01 margin. This resolves the specific representation-induced loss in the coarse run.

In the refined run, contact losses at t=30.5 and t=33.75 create two independent compartments containing approximately 0.504 and 0.740 pL at conversion. They retain their inventories and subsequently evolve, but neither concentrates most of the liquid. The final leading compartment is cavity-0271, holding 0.789 pL. The maximum leading share over the recorded hydraulic trajectory is only 33.47%, and seven compartments remain wet at t=48. There is no dominant cavity that later breaks apart in this branch. Retaining spatial fluid states does not supply enough redistribution to produce one.

The preceding contact-attached moving runs finished at 43.82% and 47.44%. Relative to those controls, independent retention improves the coarse endpoint but reduces the refined leading share. The snapshots match the previous runs exactly up to each branch's first retained-contact conversion, including all 87 coarse and 121 refined preconversion snapshots. The divergence begins with the changed topology rule. The two timestep branches also inherit different developmental contact geometries and different first conversion events. This pair therefore fails the cross-timestep success criterion; it does not establish a converged positive cavity result or isolate the discrepancy to hydraulic integration alone.

## Numerical and identity checks

The independent conversion fixture verifies exact water and salt transfer into one compartment, unchanged source contact labels, persistent identity, affine advection, and a new distinct identity if the old cell contact reappears. A positive-storage native slit adjacent to the independent compartment is reconstructed at 12 and 20 bisection iterations. Both close their water budgets, with feasible lift factors differing by less than the 12-iteration bracket. Every saved live dominant label is also checked against its physical compartment key and conversion history.

Both native/external water-and-salt balances and film charge/release ledgers close. The maximum recorded liquid inventory errors are below 8.0e-15 model units, source-ledger residuals below 2.0e-14, and compartment-remap residuals below 2.7e-15. The original cell geometries change across 61 and 121 recorded states. Neither branch reports a native slit rejection or wet exterior crossing. These checks qualify the arithmetic and representation in this experiment; the biological and geometric assumptions below remain unqualified. [Audit](audit.py) · [Audit log](audit.log)

## Interpretation and limits

A wet region can now survive deletion of its supporting contact without being artificially divided among other contact addresses. That is a useful representation change. Its success in the coarse branch is conditional, and the refined branch prevents a claim that moving development reliably produces one persistent enclosed cavity.

Containment here means the inherited cap-shaped liquid region remains inside the outer tissue envelope. It does not verify a meshed cavity wall, cell–liquid excluded volume, or a physically resolved merger of multiple lumens. Pressure traction and pumping area remain attached to inherited supporting-cell proxies even after the contact vanishes. Surviving neighbor relations are inherited; the model does not discover new liquid corridors by a free-boundary solve. Unlimited cumulative donor replenishment remains an imposed external supply. The evidence covers one developmental history.

The next numerical discriminator is a common-state restart before the first conversion, with the same retained compartments and contact trajectory replayed at successively finer hydraulic clocks. This would separate the sensitivity of transport to the prescribed contact history from time integration of a single fixed history. A deformable lumen boundary with excluded volume remains a separate model-development requirement.

## Reproduction

Run from this study directory with the repository on `PYTHONPATH` and one BLAS thread per worker. The current runner writes primary results under `qualified/` and launches both timestep branches. `registration.sha256` pins the runner and protocol; the predecessor model is also hash checked at import.

```bash
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py > qualified.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python audit.py --complete > audit.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 python figure.py
```

The initial exploratory pair remains in `persistent/`, with its original runner saved as `exploratory-run.py`. It prompted a stricter rule for reappearing contact identities and transferred flow/supply ledgers. The corrected primary pair is in `qualified/persistent/branches/`; its physical trajectories reproduce the exploratory pair. Only the corrected pair is scored above.
