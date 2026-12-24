# The bounded crossover accuracy check passes

The separately registered [timestep check](progenitor_crossover_accuracy.md)
completes with **456/456 numerical gates and 1,429/1,429 independent checks
passing**. Fourteen tests passed before launch and fourteen additional existing
checks passed afterward. The new pair is 0.000625 and 0.00125, with unchanged
reference-error limits and no new biological condition. All 144 adaptive
reference integrations are reused by their pinned hashes, without rerunning
or duplicating them. Runtime is **132.88 seconds**.

Maximum normalized sampled reference-path errors are **0.0007500014** and
**0.0015089431**, both below **0.002**. Reference-window errors are
3.7078e−5 and 7.3679e−5. The new coarse arm exactly reproduces the old fine arm
for all sampled cell/ligand states, one-unit averages, 10-unit windows and
inherited secretion/loss counters. Saved-array comparisons with BDF/Radau find
no cell-band, opposing-pattern, retention or effect-decision disagreement;
mean RMS effects differ from the references by at most 7.1481e−7.

The source and scientific scope remain unchanged: all 24 reused random
preparations, the same fine chemical donor at parent 100, the same three
transport contexts, kinetics and 100-unit duration. No new zygote histories,
fit, noise, intervention, mechanism, root search or horizon is added.

| Transport context | Retained source opposing patterns, all 24 | Among 17 source patterns |
|---|---:|---:|
| Shared pool |17/24|17/17|
| Ring |3/24|3/17|
| Degree six |0/24|0/17|

These are the same preparation-level outcomes as the prior crossover.
All 147 source N cells remain N; ring continuation moves 44/66 source G cells
to coactive and 11/66 to N, while degree six moves all 66 to coactive. Chemical
differences remain: loss of the opposing-pattern criterion is not a return to
complete uniformity. The qualified follow-up supports transport-context
sensitivity of established profiles, rather than autonomous identity or a
mechanism specific to conductance alone.

The [original crossover](progenitor_transport_crossover_assessment.md) and its
failed coarse path gate remain unchanged and unqualified. Qualification belongs
to this new registered pair; it does not retroactively repair an old result.
The intervention also changes source mixing, so it cannot distinguish topology
from spatial source distribution. Signal units and transport remain uncalibrated.

An independent read-only audit repeat passes. A deliberate false ring-retention
count in a temporary copy is detected. All 21 original manifest entries verify;
assessment documentation is archived separately after completion. Unsaved
all-step extrema remain producer records; this is qualification of the declared
saved-path/readout checks, not a proof of every internal Euler step.

The next authorized test is the separately registered
[effective instruction and withdrawal assay](formed_profile_challenge.md).
It uses the mature shared-pool endpoints from the qualified formation study,
all preparations and dynamic endogenous ligand. It changes no kinetic parameter
and does not proceed automatically to graph growth or division.

Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-crossover-accuracy-v1`.

- Result SHA-256: `a07e291af99f3a9030b671f2225dae5bcbc23a328bab039e51c8d9fb0c5c93f3`.
- Audit SHA-256: `c5d43dc030c4a4a814ddcb92dfd871dab3dd2196af29339684f967187db940c9`.
- Receipts: `verification.json`, `manifest.json`, `reference_effect_diagnostic.json`.
