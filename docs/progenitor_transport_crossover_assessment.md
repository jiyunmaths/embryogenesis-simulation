# Changing transport context alters established regulatory profiles

**Subsequent result:** a [separately registered smaller-step check](progenitor_crossover_accuracy_assessment.md)
qualifies the same profile outcomes. The original study assessed below remains
unqualified, with its failed limit and immutable outputs preserved.

## Completed, with one numerical gate still open

The registered common-state crossover is complete. **It is not fully
qualified:** 164 of 165 numerical checks pass, while the coarse Euler trajectory
exceeds the full-path reference-error limit. All 1,303 independent reconstruction
checks pass. The audit distinguishes successful reconstruction from numerical
qualification (`passed=true`, `numerical_pass=false`, `qualified=false`).
The results below are **provisional**, despite identical reported profile
outcomes across both Euler steps and the BDF/Radau references. No limit was
relaxed and no additional integration or refinement was added after outcomes.

The main indication is asymmetric context dependence: switching to local
communication changes many established G profiles into coexpressing profiles,
while every source N-band cell remains in that band. This affects maintenance,
not merely formation. It does not erase all chemical differences, demonstrate
autonomous identity or identify an embryonic lineage mechanism.

## One common donor, all 24 preparations

The [protocol](progenitor_transport_crossover_protocol.json) and
[method](progenitor_transport_crossover.md) were fixed before this calculation.
Reuse all 24 preparations from the homogeneous-start, Omega 100, shared-pool arm
of the [formation study](progenitor_formation_assessment.md). At parent time 100,
the exact fine-step raw G/N/R/E and ligand seed every recipient context and
both new steps. No preparation is selected by its result. Source 90–100 marker
means define donor bands only; they do not replace the raw initial state.

Continue without noise for 100 model-time units under a shared pool, a ring,
or a degree-six graph. Kinetics, cells and capacities are fixed; full ligand
dynamics continue. Copying uniform ligand into 16 unit-capacity compartments
preserves initial amount, capacity and inherited secretion/loss counters.
The intervention changes source mixing as well as ligand exchange. It is
therefore a transport-context comparison, not a pure conductance intervention.

All 24 are reused random preparations, with **zero new zygote histories**.
Cells, contexts, timesteps and solvers are nested observations. There is no
motion, division, empirical calibration, observation-model fitting or reserved
data use. The calculation took **140.8 seconds**, with four single-thread CPU
workers for the 144 reference integrations. Twenty-three targeted preflight
tests passed.

## Strict opposing profiles and continuous changes

Opposing means at least two cells in each strict N and G band, evaluated on
10-unit marker means. Retention requires this at the source and at elapsed 50
and 100. Seventeen of 24 source preparations meet the criterion. All 24 remain
the primary denominator; retention among those 17 is an explicitly conditional
description. Late formation is a nonopposing source with an opposing endpoint.

| Transport after the common start | Retained, all 24 | Retained among 17 source patterns | Opposing at elapsed 100, all 24 | Late formation |
|---|---:|---:|---:|---:|
| Shared pool |17/24|17/17|20/24|3/24|
| Ring |3/24|3/17|3/24|0/24|
| Degree six |0/24|0/17|0/24|0/24|

Both Euler steps and both adaptive reference solvers give every one of these
same preparation-level and individual-cell band classifications. Three shared
preparations first meet the opposing-pattern criterion after the source
observation; they are late formation,
not retained source patterns. Finite observations do not prove uninterrupted
persistence between readouts or asymptotic stability.

The primary continuous measure compares each local branch with its matched
shared continuation. At elapsed 100, per-preparation RMS differences in
production-bound-normalized G/N are **0.25410 ± 0.01819 SE** for the ring and
**0.23948 ± 0.01575 SE** for degree six. At elapsed 50 they are 0.25456 ± 0.01817
and 0.24035 ± 0.01586. These exceed the registered 0.03 floor and two paired
standard errors at both steps. They are model-coordinate distances, not
fractions of cells or calibrated experimental effect sizes. Numerical
qualification remains incomplete regardless of these effect flags.

![Provisional common-donor transport crossover](images/progenitor-transport-crossover-summary.png)

## What happens to the cells

The following are pooled cell counts nested within 24 preparations, not 384
independent replicates. Source cells comprise 147 N, 66 G, 159 coactive and 12
Other. Other is a band complement, not a fourth identity.

| Source group | Shared-pool endpoint | Ring endpoint | Degree-six endpoint |
|---|---|---|---|
|147 N cells|147 N|147 N|147 N|
|66 G cells|66 G|9 G, 44 coactive, 11 N, 2 Other|66 coactive|

Thus loss of the strict opposing-pattern criterion is mostly substantial
conversion of G profiles, rather than a marginal threshold crossing. The two
ring G→Other cells are an exception: their final mean normalized (g, n) is
(0.79623, 0.11290), close to the G cuts 0.8 and 0.1. Calling those two profiles
erased would be misleading.

The tissue also does **not** become uniform. Among the 20 source preparations
with at least one N and one G cell, the original G group still has higher
mean G and lower mean N than the original N group in all 20, in every context.
At elapsed 100 the mean fixed-group (G difference, N difference) is
(0.86836, −0.93466) under shared mixing, (0.49603, −0.31848) on the ring and
(0.53709, −0.27472) on degree six. These are descriptive group averages over
eligible preparations, not a new acceptance criterion or proof of same-cell
memory. Local communication reduces separation while leaving N/coactive
organization.

![Provisional donor-to-endpoint band transitions](images/progenitor-transport-crossover-transitions.png)

## The numerical failure and its scope

| Diagnostic | Observed maximum | Registered limit | Status |
|---|---:|---:|---|
| Full sampled Euler/reference path, both steps |0.00305432|0.002|**Fail**|
| Fine/coarse full sampled state |0.00154538|0.003|Pass|
| Fine/coarse individual-cell marker windows |0.0000718131|0.003|Pass|
| Euler/reference marker windows |0.000145492|0.002|Pass|
| BDF/Radau normalized raw path |8.5051e−8|1e−6|Pass|
| Relative inherited ligand budget |4.0764e−14|1e−10|Pass|
| Conservative transport-sum residual |1.4746e−17|1e−12|Pass|
| Fine shared replay, fields, averages and counters |0|1e−11|Pass|
| Projection correction |0|0|Pass|

All 144 BDF/Radau integrations succeeded. The fine shared continuation replays
its parent suffix **bitwise exactly**, including fields, one-unit marker
averages and inherited cumulative budgets. Initial fields and ligand amounts
are identical across recipient contexts and timesteps. No gene variable is
clipped at a deterministic upper production bound.

A post-outcome saved-array diagnostic locates the largest discrepancy at
preparation 7, ring, cell 0 G, elapsed 22 (parent time 122). The BDF reference is
0.72700134, fine Euler 0.72367865 and coarse Euler 0.72027573. After normalization
by the G bound 2.202, errors are 0.00150894 and 0.00305432. The fine-only maximum
is below 0.002, but the registration required the maximum over **both** steps.
Preparation 23 on the ring also exceeds that limit at the coarse step. These
are transient path errors; they are not solver failures or final-band changes.

The same diagnostic reconstructs continuous reference-window readouts and
finds zero cell-band, opposing-pattern, retention, late-formation or context-
effect decision disagreements across the two Euler steps and BDF/Radau.
Mean RMS context effects differ by at most 1.429e−6 from the references.
This strengthens the outcome indication but **does not override the failed
preregistered gate**. It does not qualify detailed trajectories or onset times.

The independent reader uses no producer-analysis imports or new integrations.
It checks source extraction, live/snapshot/parent hashes, sample updates,
windows, inherited budgets, reference coverage and reported science. Unsaved
all-step maxima remain producer records. A read-only repeat passes all 1,303
checks. A separate temporary-copy corruption test increments the reported ring
retention count; the reader detects it while original artifacts remain unchanged.
The runner's failed-reference reporting path has an exception limitation;
all references succeeded here, so that path was not exercised.

## Decision

Close this registered comparison with **completed/unqualified** status. Preserve
the original limits, arrays and summaries; do not retroactively qualify it from
the favorable endpoint checks. The next numerical task, if undertaken, should
be a separately registered continuation-accuracy check using the same donors,
kinetics, contexts and duration, addressing the coarse transient error without
expanding the biological matrix. No such follow-up is launched here.

Scientifically, the indication is that local communication can constrain both
forming and maintaining strict G profiles. The alternative reading that local
transport only prevents formation is not supported by this common-state
comparison. This does not show that local transport erases all organization:
N profiles and weaker donor-group separation persist. Neither a stable label
nor these context responses establishes autonomous identity. Genuinely opposing
instruction/withdrawal remains a separate milestone, followed by division;
the experimental observation model is still unresolved.

## Artifacts

Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-transport-crossover-v1`.

- Result SHA-256: `dd2c384c53dc34195feee9be2ce39c4a2f272e2c9c9e5e778f522efc6ee72cd5`.
- Independent audit SHA-256: `495bdfdba87ce843fc622bbad7d2ed9192d1422786155bc3e6f005531ce4364c`.
- Receipts: `verification.json`, `manifest.json`, `assessment_metrics.json`, `reference_readout_diagnostic.json`.
- Sources: `embryo/progenitor_transport_crossover.py` and `benchmarks/stage_response/progenitor_transport_crossover*.py`.
- Tests: `tests/test_progenitor_transport_crossover.py`, parent formation/readout and source-snapshot suites.
- Python 3.12.10, NumPy 2.4.0, SciPy 1.16.3; four CPU workers, one BLAS/OpenMP/MKL thread each.
