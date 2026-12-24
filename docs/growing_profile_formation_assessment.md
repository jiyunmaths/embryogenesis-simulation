# Partial regulatory profiles can form across one prescribed division

## Completed and independently qualified

The division arm retains opposing profiles in **24/24 preparations**, versus
**17/24** without division. Among the **19 preparations without an opposing
pattern before the event**, the corresponding new retained-formation counts
are **19/19 versus 12/19**. Both arms retain all five pre-existing patterns.
Thus the difference concerns new observed formation, not rescue of a lost
pre-existing pattern in this comparison.

All **109 producer numerical gates, 888 independent checks and 109 independently
reconstructed numerical gates** pass after **52 combined preflight tests**.
The complete producer takes **440.24 seconds** on four single-thread CPU
workers, including deterministic validation. No new adaptive reference solves
are performed. A read-only audit repeat gives identical checks, and a false
reported retained-preparation count is detected in a temporary copy. Original
artifacts remain unchanged.

[Registration](growing_profile_formation_protocol.json),
[method and assumptions](growing_profile_formation.md),
[pre-outcome spectral calculation](growing_profile_uniform_spectrum.json).

## What was compared

All **24 original random chemical preparations** start at time zero from the
same homogeneous coexpressing equilibrium, with unchanged full G/N/R/E circuit
and finite endogenous ligand dynamics. These are reused preparations, not new
zygote histories. Cells, sisters, maternal families, arms and timestep copies
are nested observations.

The two arms share the complete trajectory through time 50. Immediately after
the step ending at 50, every mother in the division arm produces two daughters
of capacities 0.45 and 0.55. All concentrations are copied; G/N/R amount proxies
are therefore partitioned in proportion to capacity, rather than equally.
Total capacity stays 16. Ligand amount, accumulated production/loss, and the
original budget origin continue without a reset. There is no prescribed
chemical difference between sisters at the event.

G/N/R fluctuations continue through 100 with intensity proportional to
`1/sqrt(Omega*V)`, with Omega fixed at 100. Smaller daughters consequently
experience stronger concentration fluctuations. Orthogonal maternal/branch
streams preserve the maternal capacity-weighted noise increment at the instant
of equal rates, while permitting independent daughter increments. Fluctuations
then stop, and both arms continue through 200. Steps 0.000625 and 0.00125 share
a temporal Brownian bridge. Both undivided trajectories replay the previous
qualified intact baseline bitwise.

This is a **combined division/capacity-fluctuation intervention**. It does not
isolate a pure cell-number effect or mechanical cytokinesis. The shared pool
has no spatial contact graph, and capacities are uncalibrated model surrogates.

## Formation and maintenance use different eligible denominators

The registered pattern criterion requires at least **2 units of N-band capacity
and 2 units of G-band capacity**, each 12.5% of total capacity 16. It uses ten-unit
mean activities, not instantaneous labels. Copying a mother into two daughters
cannot manufacture this capacity criterion by doubling cell counts.

Retained means that the criterion holds at **all three observations ending at
100, 150 and 200**. It does not assert uninterrupted persistence between saved
windows. The pre-event 40–50 mean defines pre-existing opposition; instantaneous
time-50 classification is descriptive only.

| Readout, identical at both steps | Undivided 16 | Division 16→32 |
|---|---:|---:|
| Opposing before division, 40–50 mean |5/24|5/24|
| Retained at all 100/150/200 observations |17/24|24/24|
| Maintenance among pre-existing cases |5/5|5/5|
| New retained formation among initially non-opposing cases |12/19|19/19|
| Opposing at the final observation alone |20/24|24/24|

The paired primary effect is **+7/24 = +29.17 percentage points**, with paired
standard error **9.48 percentage points**. Seven preparations retain a pattern
only in the divided arm, 17 do so in both, and none only in the undivided arm.
The effect passes the fixed rule of at least 25 percentage points and more
than two paired standard errors at both steps. This is a resolved contrast
within these reused preparations, not a new-cohort estimate or a universal
division benefit.

Only the registered observation times locate formation. Five cases are already
opposing in the pre-event window; all remaining 19 divided cases first meet the
criterion at the time-100 observation. Undivided has 12 first observed at 100,
three at 150, and four never observed. The three later undivided cases explain
why its final opposing count is 20 while its three-observation retention count
is 17. The instantaneous event flag identifies six cases rather than five;
it is not substituted for the registered window criterion.

![Formation, maintenance and continuous contrast](images/growing-profile-formation-effects.png)

## More resolved profiles, with substantial coexpression remaining

The final capacity fractions are:

| Activity band | Undivided | Divided |
|---|---:|---:|
| N-dominant |38.28%|43.40%|
| G-dominant |23.18%|42.53%|
| Coexpressing |38.54%|14.08%|
| Other |0%|0%|

The raw final nested cell counts are 147 N / 89 G / 148 coexpressing out of
384 undivided cells, versus 333 / 328 / 107 out of 768 daughters. These totals
are not replicate counts, and the unequal capacities make raw cell fractions
slightly different from the primary capacity fractions. Coexpression remains
in **20/24 divided preparations**, compared with all 24 undivided preparations.
Opposition in every divided preparation therefore does not mean complete
two-profile resolution throughout the cohort.

Descriptively, 106/384 maternal families have different daughter bands at the
final observation; 41 contain a strict N/G pair. Mixed families can legitimately
contribute to the capacity criterion. These observations show divergence after
copied starting chemistry under independent fluctuations, not autonomous memory
or an independent inheritance mechanism. Raw whole-family opposition is present
in 20/24 divided cases at 100 and 22/24 at 150/200; it is not the primary endpoint.

![Capacity fractions and unweighted cell fractions](images/growing-profile-formation-profiles.png)

## Mechanistic interpretation and limits

The pre-outcome Jacobian calculation constrains the interpretation. At fixed
total capacity, the shared-pool homogeneous equilibrium has the same collective
block before and after division. Division adds copies of stable transverse
cell modes. Its largest real eigenvalue stays approximately **−0.08948**, so
the split does **not** introduce a linear Turing instability at this root.

The result instead supports finite-fluctuation formation and nonlinear state
selection through a prescribed division during ongoing fluctuations. It
extends the earlier mature-partition result, which only tested transmission
after profiles had already formed. The current comparison cannot separate
the effect of stronger concentration fluctuations in smaller compartments
from the extra daughter fluctuation directions and their nonlinear coupling
through the shared ligand. No kinetics, event times, seeds or thresholds were
tuned to obtain the outcome.

It does not establish experimental lineage identity, irreversible commitment,
autonomous daughter memory, spatial organization, biological cytokinesis or
development from a zygote. The earlier failure to recover the original
allocation after a strong global instruction remains a separate result; this
positive formation result does not repair it.

## Numerical evidence

| Diagnostic | Maximum | Registered limit |
|---|---:|---:|
| Per-mother concentration-derived amount mapping error |8.882e−16|1e−12|
| Inherited per-mother G/N integral mapping error |1.421e−14|1e−12|
| Relative ligand-budget residual |5.627e−14|1e−10|
| Fine/coarse capacity or raw band-fraction difference |0|0.03|
| Fine/coarse normalized cohort mean G/N difference |6.588e−5|0.03|
| Fine/coarse retained-fraction difference |0|0.125|
| Noise-free Euler/reference physical-path error |1.179e−4|0.002|
| BDF/Radau normalized path disagreement |9.681e−9|1e−6|
| Deterministic every-daughter copy-lift error |6.051e−16|1e−8|
| Raw projection-hit fraction |0.003935|0.05|
| Normalized raw projection-correction rate |0.0003400|0.005|

Every cell-band, pre-window band, opposing-preparation and retained-preparation
decision agrees across steps. Continuous trajectories are not asserted to be
bitwise identical across timesteps. The deterministic path error decreases
from 0.00011782 to 0.00005890 under refinement.

Projection denominators count actual cell-time: 3,200 for undivided and 5,600
for divided, with the inherited prefix counted once. Separate capacity-class,
noise-only and capacity-weighted statistics are retained. Descriptively, the
worst daughter-class noise-only hit fraction is 0.012405 and normalized raw
correction rate is 0.0011883; these are not additional acceptance gates.
Production bounds normalize activities and corrections; G/N/R are never
upper-clipped to those bounds.

The independent reader reconstructs four Gaussian streams, event mapping,
sampled updates, all classifications and contrasts, budgets and windows,
reference selection, exact baseline replay and all 109 named numerical gates.
Unsaved all-step maxima remain producer records, cross-checked against saved
samples. Four pinned earlier BDF/Radau trajectories validate deterministic
off-root paths; cells and reference solvers are not new evidence units.

## Decision and archived artifacts

Close this bounded formation comparison without adding event times, rounds,
amplitudes or a rescue sweep. It establishes formation through one imposed
division under the stated shared-pool fluctuation law. A subsequent spatial
growth test needs an explicit conservative ligand/contact remapping; fresh
zygotes and full mechanics remain separate qualification steps. Do not count
the present 24 preparations as independent developmental histories.

Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/growing-profile-formation-v1`.

- Result SHA-256: `f37f46679956e03220ba1b0175e98295e24598f1a892982b956fe7cea04c37d4`.
- Audit SHA-256: `dd64031f6e3a6cb927697c279e5554867a1562ac5fb61be02fb400d137fa5dc3`.
- Receipts: `preflight.json`, `sources.json`, `reference_index.json`,
  `verification.json`, `assessment_metrics.json`, `manifest.json`.
- Frozen runner: `benchmarks/stage_response/growing_profile_formation.py`;
  frozen independent reader: `growing_profile_formation_audit.py`.
