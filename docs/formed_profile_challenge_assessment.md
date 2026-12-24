# Effective opposing cues reset the population instead of restoring its allocation

## Completed and numerically qualified

All **240 trajectories** (24 preparations × five arms × BDF/Radau) finish,
including 480 explicitly separated solver segments. All **495 numerical gates**
and **5,339 independent reconstruction checks** pass after **40 preflight tests**.
Runtime is **289.82 seconds** on four CPU workers with one BLAS/OpenMP/MKL
thread each. No additional dose, time, seed or kinetic coefficient was selected
after outcomes. [Protocol](formed_profile_challenge_protocol.json),
[method and definitions](formed_profile_challenge.md).

The result is a substantive negative test of recovery under this protocol,
not failure to apply an effective instruction. Low reception switches every
source G target to N; high reception switches every source N target to G.
The maintained controls sustain those switches. After withdrawal, neither
direction restores its original allocation: by elapsed 150 all cells occupy
the coexpressing band. Sham retains the original heterogeneous profiles.

This is a finite-window, coupled-population response. It does not establish
autonomous memory, irreversible commitment, permanent loss of memory or an
experimental cell-identity mechanism.

## Common source and an effective challenge

Use every one of the 24 shared-pool preparations from the homogeneous-start,
Omega100 arm at parent time 200 of the
[qualified formation study](progenitor_formation_assessment.md). The exact raw
G/N/R/E, ligand and inherited production/loss counters seed every arm and
solver. There are no new zygote histories or selected successful preparations.
Source 190–200 means define analysis tags only: **147 N, 89 G and 148
coexpressing cells**, with no Other cells. Source G exists in 22 preparations;
source N exists in all 24. Cells are nested observations, not 384 replicates.

The five arms are sham, low/high instruction followed by withdrawal, and
matched low/high maintained instruction. For the first 50 model-time units,
low reception uses S = 0.25 F and high reception uses S = F + 0.12. Withdrawal
restores S = F for another 100 units; maintained arms keep the instruction.
All intracellular variables and endogenous ligand secretion/turnover evolve.
The added receptor stimulus is explicitly separate from endogenous ligand
mass; it is not an experimentally calibrated ligand concentration or drug dose.
No cell's G or N activity is assigned by the intervention.

The known endogenous ligand bound makes the low input at most 0.033877,
below the verified G/coactive branch ends. High input is at least 0.12,
above the verified N-branch end 0.103156. Recorded pulse samples span
0.01506–0.03291 and 0.12130–0.18343, respectively. These bounds motivated the
instructions; observed switching provides the efficacy test.

Effective switching requires both the opposite strict band and opposing
changes greater than 0.1 in each normalized marker relative to matched sham,
using continuous 40–50 means. The input is applied uniformly; source tags do
not select cells for different equations.

| Direction | Eligible preparations, out of 24 | Effectively switched targets at 50 | Maintained opposite response through 150 |
|---|---:|---:|---:|
| Low: source G → N |22|89/89|89/89|
| High: source N → G |24|147/147|147/147|

Every eligible preparation switches all its targets. Two preparations have
no source G targets and are retained in the primary 24-preparation cohort;
they are not counted as low-direction switching successes. Both solvers agree
on all cell classifications and response decisions.

## Withdrawal does not restore the original profiles

The registered recovery criterion requires return to the original source band
and normalized G/N RMS distance at most 0.05 from matched sham at **both**
post-withdrawal readouts, elapsed 100 and 150. Opposite-band persistence requires
the opposite band at both readouts. Ineffective instruction is a separate
category and cannot count as memory.

| Arm | Bands at 50: N/G/C/Other | Bands at 100 | Bands at 150 |
|---|---|---|---|
| Sham |147/89/148/0|147/89/148/0|147/89/148/0|
| Low, withdrawn at 50 |384/0/0/0|384/0/0/0|0/0/384/0|
| High, withdrawn at 50 |0/384/0/0|0/0/0/384|0/0/384/0|
| Low, maintained |384/0/0/0|384/0/0/0|384/0/0/0|
| High, maintained |0/384/0/0|0/384/0/0|0/384/0/0|

Counts are pooled nested cells, with all 24 preparations retained. Sham also
preserves every individual source band, not just the aggregate composition.

Of the effectively switched targets, **0/89 low-direction and 0/147
high-direction targets recover**, and **none persist in the opposite band at
both later readouts**. All therefore fall in the registered mixed/unresolved
category. The full profiles identify the outcome more specifically: all cells
are coexpressing at 150. The category is not evidence that their measured
marker states are unknown.

An earlier observation alone would be misleading. After low-cue withdrawal,
every cell is still N at 100 but coexpressing at 150. After high-cue withdrawal,
cells pass through Other before becoming coexpressing. Other is a band
complement, not a new fate.

![Continuous instruction and withdrawal responses](images/formed-profile-challenge-responses.png)

## Continuous profiles distinguish resetting from threshold effects

For former G cells after low-cue withdrawal, the final 10-unit mean normalized
(g,n) is approximately **(0.3785, 0.8426)**, compared with matched-sham
**(0.8697, 0.0589)**. Former N cells after high-cue withdrawal reach approximately
**(0.4317, 0.8116)**, versus sham **(0.00163, 0.9934)**. These are substantial
profile changes, not marginal band crossings. Source-group summaries first
average cells within each preparation, then weight eligible preparations
equally. The archived `assessment_metrics.json` retains all fixed N/G/C/Other
groups, explicit eligibility and per-preparation changes.

At the final raw endpoint, maximum normalized within-preparation spread across
G/N/R/E is **5.89e−15** after the low pulse and **0** after the high pulse.
Thus original source groups no longer carry resolved within-preparation
profile differences at the recorded precision. The global instruction has
homogenized the population; it did not challenge one cell while preserving
its surrounding differentiated population.

The endpoints are **not fully stationary**. Maximum normalized intracellular
rates at 150 are **0.01251** and **0.0006481** per model-time unit after low/high
withdrawal. The known stable coexpressing population makes this response
consistent with returning toward a coexpressing basin, but these observations
do not prove a final attractor, asymptotic outcome or permanent erasure.
No longer integration was added.

![Response categories and preparation-level fractions](images/formed-profile-challenge-outcomes.png)

## Qualification and provenance

| Diagnostic | Maximum | Limit |
|---|---:|---:|
| Normalized BDF/Radau sampled path difference |1.329e−7|1e−6|
| Normalized marker-window difference |2.239e−8|1e−6|
| Relative endogenous ligand-budget residual |3.624e−14|1e−9|
| Shared-ligand spread |4.164e−17|1e−12|
| Source mismatch, pulse/hold prefix mismatch, split discontinuity |0|0|
| Solver disagreements in bands or response decisions |0|0|

Every arm restarts at exactly 50, including sham/maintained controls. Pulse and
hold chemical prefixes, including accepted internal states, match bitwise.
The withdrawal state and all cumulative budgets are continuous; sampled input
at 50 uses the declared right-continuous convention. No projection or clipping
is used by the adaptive integrations.

The independent reader imports no producer-analysis functions. It reconstructs
the rational cell rates, actual receptor signals, full endogenous budgets,
continuous windows, source mapping, all response arrays and preparation counts,
solver comparisons and numerical gates. A read-only repeat passes. A false
effective-count total in a temporary copy is detected without changing the
original artifacts. Numerical qualification is separate from cue efficacy and
from the negative scientific recovery result.

## Decision

Close the pulse battery. Do not escalate the dose, extend the chase or claim
that an ineffective challenge explains the negative result. The model supports
coupled, plastic regulatory profiles that can be driven into a population-wide
reset. This test does not support recovery of their original allocation after
strong global instruction, and it cannot isolate autonomous cellular memory.
It also does not imply that every weaker or cell-local instruction would erase
the profiles, or that real embryonic identities behave this way.

The next authorized step is a bounded formation/feedback control with fixed
baseline coefficients and explicit equation interventions. Compare intact
feedback with baseline-matched constant ligand production and constant
intracellular self-activation production terms. Keep the coexpressing population
visible. Do not use further noise tuning to force complete two-profile
resolution, and do not present a copied-chemistry division as proof of identity.

Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/formed-profile-challenge-v1`.

- Result SHA-256: `7a4b35fb8c037f3467dcef21cc5b6866e1ee986923744287a1ee66e1fc35f9d0`.
- Audit SHA-256: `d857984da7fb3272623699ef27c15d550a05793d7e16f4d3fb9cfc04d1e6eb64`.
- Receipts: `verification.json`, `manifest.json`, `assessment_metrics.json`, `endpoint_diagnostic.json`.
