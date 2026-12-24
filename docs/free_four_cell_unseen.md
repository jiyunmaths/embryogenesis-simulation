# Free four-cell panel on an unseen preparation: registered method

Registered 14 November 2026 by a Claude session at the user's request. The
panel has since completed and passed its revised criteria; see the separate
[result and limitations](free_four_cell_unseen_assessment.md). [Frozen protocol](free_four_cell_unseen_protocol.json), SHA-256
`c6fad2c5b9a89ae4be477e1b9c34e0758bb69e1add2ec455cdac2e9d055e89d3`.

## Question

Does the free four-cell mechanics pass every original gate, with two gates
replaced by their corrected versions, on a preparation that no earlier panel
used?

The [rim force-balance test](rim_force_balance_assessment.md) showed that the
old panel's raw facet rim and full late-speed failures were measurement
artifacts. Rerunning that preparation would reproduce the same deterministic
paths, so this panel changes it.

## What changes

| | Earlier panels | This panel |
|---|---|---|
| Contact tension | 1.2 (q = 0.6) | 1.0 (q = 0.5) |
| Reference Young angle | 106.3° | 120° |
| Initializer q | 0.4 | 0.3 |
| Affine distortion | x × 1.06, y ÷ 1.06 | x ÷ 1.06, y × 1.06 |
| Interface bump | Pair (0, 1) | Pair (2, 3) |
| Central displacement direction | (0.8, −0.6, 0.5) | (−0.5, 0.7, 0.5) |
| Clock | Rounded addition | Qualified exact-clock stream |

The new equilibrium geometry has a different contact angle, interface area
and pressure, so the endpoint is new as well as the path. Static checks taken
before registration, with no time step, meet every required initial
condition on meshes 6, 9 and 12: envelope axis ratio 1.106, Young-angle error
0.50 rad, central junction displacement 0.022 L.

## What stays the same

- **Physics and harness:** the area-gradient physics, the volume
  constraints, the mesh maps, storage, and every case, paired-clock and mesh
  check come from the frozen full-clock harness, loaded from its archive and
  pinned by hash. Thresholds are unchanged.
- **Clock caps:** 0.032/0.016, 0.008/0.004 and 0.005/0.0025 (base/refined) on
  meshes 6, 9 and 12. These came from the q = 0.6 pilot, so the required
  actual-step ratio of at least 1.5 is a genuine risk here.
- **The fitted Young-angle trend gate is kept unchanged.** It failed by 1.1e-4
  last time.

## Replacement and added checks

| Original gate | Replacement |
|---|---|
| Raw facet rim residual ≤ 0.40 / 0.25 / 0.18 | Quadratic rim residual within the same limits at every late snapshot, decreasing with mesh |
| Full late RMS speed ≤ 1e-4 L | Speed with reparameterization removed ≤ 1e-4 L at every late snapshot |

Both originals are still computed and reported. The run adds three checks:

- exact collision predicate at every saved frame, with zero nonlocal
  intersections;
- exact sum of accepted intervals within 1e-10 of 180;
- independent rebuild of energy and volumes at every frame, within 1e-12.

**Qualification requires all of the following:** every path complete, every
kept check passing, every replacement passing, all paired-clock and mesh
checks passing.

**Limit:** the parent's full independent auditor is not rerun. The added
checks are a reduced independent audit.

## Forecast

Written before any time step of this preparation.

| Item | Probability |
|---|---:|
| All six paths complete | 0.85 |
| Actual-step ratio ≥ 1.5 on all meshes | 0.75 |
| Quadratic rim gates pass | 0.75 |
| Remaining-speed gates pass | 0.90 |
| Raw facet gate would still fail | 0.85 |
| Full speed would still fail on mesh 9 or 12 | 0.70 |
| Angle-trend gate passes | 0.50 |
| Exact embedding and clock pass | 0.90 |
| **Panel qualified** | **0.30** |

## Running

```bash
OMP_NUM_THREADS=1 PYTHONPATH=. nice -n 19 python -m benchmarks.free_four_cell_unseen --protocol docs/free_four_cell_unseen_protocol.json --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-unseen-v1 --workers 4
```

Expected time is 10–30 minutes on four single-thread workers. The run makes
one attempt, with no retries and no changes after outcomes.

Sources, pinned in the protocol: `benchmarks/free_four_cell_unseen.py`,
`tests/test_free_four_cell_unseen.py` (7 tests: configuration, preparation
and a 3-subdivision pipeline smoke run), `embryo/rim_force_balance.py` and
`embryo/vertex_intersection.py`.
