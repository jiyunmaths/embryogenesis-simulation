# Unequal volume histories seed the fresh zero-cue split

Matching fractional volume changes between births prevented the split in
histories 1301, 1302 and 1303. All 32 cells at t = 24 and all 64 cells at
t = 31.5 remained intermediate. The original time-varying conductances,
division times and daughter transfer fractions were shared across all
arms. Restoring the native volumes everywhere reproduced every original
classification at all three anchors.
[Protocol](fresh_zero_cue_volume_protocol.md) · [Paired factorial results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-zero-cue-volume-v2/comparison.json)

## What each volume-dependent term contributes

All entries are N-high / G-high / intermediate at t = 24. Each row
restores the named terms to native volume and uses matched volumes in
the other terms. The recorded conductance matrices stay the same.

| Native volume dependence | 1301 | 1302 | 1303 |
|---|---:|---:|---:|
| None | 0/0/32 | 0/0/32 | 0/0/32 |
| Dilution only | 14/18/0 | 16/15/1 | 14/18/0 |
| Ligand production only | 16/15/1 | 16/15/1 | 16/14/2 |
| Ligand uptake only | 15/16/1 | 16/16/0 | 14/18/0 |
| Ligand production and uptake | 15/15/2 | 15/16/1 | 16/14/2 |
| Exchange volume only | 0/0/32 | 0/0/32 | 0/0/32 |
| Dilution, production and uptake | 16/16/0 | 16/14/2 | 15/17/0 |
| All native terms | 16/16/0 | 16/14/2 | 15/17/0 |

Dilution alone reproduced 30, 28 and 31 of the 32 original addresses
at t = 24. It also reproduced the first measured concentration separation
in the native arm. The across-cell N log range first exceeded 10⁻⁵ at
the three-cell stage in every history and on the same assessed step as
the native arm. Production-only and uptake-only first exceeded that
threshold in extracellular ligand a few integration steps later. Either
alone was sufficient to produce both profiles by t = 24. Their lineage
assignments were reversed relative to one another at 30, 31 and 30
addresses. Changing production changes ligand supply and changing uptake
changes its removal, so the same volume variation can push the two
interventions in opposing directions.

Restoring dilution, production and uptake together reproduced all 32
native assignments at t = 24 and all 64 at t = 31.5. The exchange-only
arm varied the volume used to turn a flux into a concentration change.
Uniform ligand provides zero concentration difference across every edge,
so that conversion can amplify or alter a preexisting difference without
creating one in the exact homogeneous solution. The compartment model
retains exchange along all recorded edges in every arm.

## Numerical scope

Both chemistry steps agreed on every classification at all three anchors
in all 16 arms across the three histories. The independent physical
amount replay matched the native concentration trajectories within
8.38 × 10⁻⁹ log units. The matched arm agreed in class with a scalar
homogeneous solution. In the free matched replays, small numerical
differences were amplified late. Maximum across-cell spread was
2.27 × 10⁻⁷ log units at t = 24 and 3.94 × 10⁻⁴ at t = 31.5.
The first attempt exceeded a pointwise comparison threshold between
implementations. The follow-up separated the native check from the
matched check and tested the exact homogeneous invariant. The largest
ligand-budget residual was 5.00 × 10⁻¹⁴. The mixed rate-term arms are
mathematical interventions, with their effective exchange contributions
explicitly included in the budget. [Replay code](../benchmarks/stage_response/fresh_zero_cue_volume.py)
