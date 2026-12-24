# Host noise and reference signal history provide distinct routes to loss of N dominance

Reviewed 13 November 2026. The registered crossover completes in **411.71 seconds
(6.9 minutes)** with two single-thread CPU workers. All **16 numerical gates**
and **630 independent saved-array checks** pass. Reference replay and the two
diagonal host controls are exact. [Fixed method](noise_host_input_cross.md),
[protocol](noise_host_input_cross_protocol.json).

## Completed comparison

Reuse the same 24 prepared populations, original IDs, sites, scales 300/100 and
paired random paths. Natural enclosed and one-sided reference populations evolve
with system noise on/off and full endogenous ligand dynamics. Feed-forward host
probes read the corresponding live reference input at every Euler substep while
independently enabling/disabling host G/N/R noise. Probes cannot alter their
reference tissue or ligand input. No interpolation, new preparation, seed family,
fit, mechanics or division is introduced.

At time 300 both steps, 0.00125 and 0.000625, give the same individual host bands:

| Reference signal history | Host noise | Enclosed hosts outside N band, Ω=300 | One-sided, Ω=300 | Enclosed, Ω=100 | One-sided, Ω=100 |
|---|---|---:|---:|---:|---:|
| Noisy population | On | 17/24 | 0/24 | 23/24 | 0/24 |
| Noisy population | Off | 19/24 | 0/24 | 13/24 | 2/24 |
| Noise-free population | On | 23/24 | 0/24 | 24/24 | 2/24 |
| Noise-free population | Off | 0/24 | 0/24 | 0/24 | 0/24 |

The noisy-input/noisy-host and noise-free-input/noise-free-host diagonals
reproduce the parent references by construction and verify the implementation.
The off-diagonal rows contain the new conditional response information.
Band assignments use the original ten-unit G/N window means, not measured
lineage labels or permanent cell identity.

![Host noise and input-history crossover](images/noise-host-input-cross.png)

## What the crossover establishes

**Ongoing host noise is not universally required once a realized noisy input
history is supplied.** Noise-free enclosed-host probes leave N dominance in
19/24 and 13/24 preparations under those histories. The preceding global
withdrawal experiment could not detect this route because it also removed the
noise that generated the reference histories.

**A noisy signal history is not required for a noisy host to respond.** Under
the noise-free enclosed reference input, hosts with expression noise leave
N dominance in 23/24 and 24/24 cases, versus none with host noise off. These
reference inputs remain time-dependent; noise-free does not mean constant.

**The routes are not simply additive.** At scale 300, adding host noise under
the noisy input changes loss from 19/24 to 17/24, an unresolved paired contrast
of -0.0833 ± 0.1464 SE. At scale 100 it increases loss from 13/24 to 23/24,
a resolved +0.4167 ± 0.1191. Conversely, with host noise on, noisy versus
noise-free reference input reduces loss by 6/24 at scale 300 (-0.2500 ± 0.0903,
meeting the fixed criterion), and 1/24 at scale 100 (unresolved).

The registered enclosed interaction contrasts are -1.0417 ± 0.1409 and
-0.5833 ± 0.1191; both meet the absolute-effect and two-SE criteria. These are
differences of differences with possible range [-2,2], not loss probabilities
or percentages. Their negative signs do not alone identify antagonistic
biochemistry: bounded outcomes, shared histories and endogenous feedback limit
an additive interpretation. All criterion decisions agree across timesteps.

**One-sided context remains relatively resistant.** At scale 300 no one-sided
probe leaves N dominance in any combination. At 100 two probes leave in each
off-diagonal combination, versus none on the diagonals. None of the one-sided
noise/history contrasts meets the fixed substantial-effect criterion.

## Endpoints differ between conditional probes and coupled tissue

The enclosed hosts' N/G/coactive/other counts at the finest step are:

| Signal history | Host noise | Ω=300 | Ω=100 |
|---|---|---|---|
| Noisy | On, natural diagonal | 7 / 1 / 15 / 1 | 1 / 4 / 18 / 1 |
| Noisy | Off | 5 / 17 / 1 / 1 | 11 / 11 / 2 / 0 |
| Noise-free | On | 1 / 23 / 0 / 0 | 0 / 24 / 0 / 0 |
| Noise-free | Off, natural diagonal | 24 / 0 / 0 / 0 | 24 / 0 / 0 / 0 |

The off-diagonal probes often reach G dominance, whereas the natural noisy
coupled references mostly become coactive. This difference is part of the
result. A probe cannot change its own input through secretion or network
feedback; its signal donor follows a different host trajectory. Do not promote
the probe G-dominant fractions into a claim about differentiation rates in
the fully coupled population.

The signal histories also differ substantially in mean and drift, not only
fluctuations. A post-hoc saved-input diagnostic gives enclosed mean input over
times 281–300 of approximately **0.0741 noisy versus 0.1031 noise-free** at scale
300 and **0.0636 versus 0.1031** at 100. Means over 101–120 are much closer,
approximately 0.1009/0.1004 and 0.1017/0.1004. These are model-unit averages over
the same 24 preparations, not newly registered gates or evidence that a lower
late mean caused earlier switching. In particular, the noisy donor history
includes its original host's own transition and resulting secretion changes.

## Limits of the mechanism claim

The supported statement is **conditional dependence on both host fluctuations
and the supplied signal history**, with either route sufficient to produce
loss in many preparations. This does not establish a neighbors-only noise
mechanism or isolate the variance of ligand fluctuations. Noisy histories
contain reference-host feedback; on-probe increments are matched to those
of the original reference host. They are not independent exogenous inputs.
An apparent input-triggered response can therefore include consequences of
the donor's earlier noise-driven transition.

These remain 24 paired reused preparation families, zero new developmental
histories, an uncalibrated noise law and a one-dimensional contact model.
Conditional probes are not additional secretors or fully coupled replacements.
No biological lineage validation, autonomous identity, population homeostasis,
inheritance, experimental prediction or 3D shape result is added.

## Numerical and provenance evidence

- All 42 focused preflight tests passed, including exact substep diagonal
  replay, no probe feedback, common-input noise withdrawal, signed/null
  contrasts and complete two-worker driver/audit fixtures retaining a failure.
- All 16 registered gates pass. Parent natural reference replay and all-step
  diagonal-sham discrepancies are exactly zero. Input mapping is exact.
- Readout fractions agree exactly across steps. Maximum mean normalized host
  G/N difference is **0.002337**, below 0.05. There are no individual band-label
  differences at either assessment time, and all mechanism decisions agree.
- Maximum recorded relative reference-ligand budget residual is **1.19e-12**
  (limit 1e-10); transport-sum residual is **1.83e-17** (limit 1e-12).
- The independent saved-array reader imports no producer/model analysis and
  runs no integration. It reconstructs starts/maps, every reported contrast,
  classification, input/diagonal control, gate and sampled ligand balance.
  Recorded internal extrema are checked, but snapshots cannot reconstruct
  every unsaved substep independently.
- All **24 manifested files** and pinned parent/live/snapshot source hashes
  were rechecked without mismatch. A read-only rerun again passes all 630
  audit checks. There is no failure record or additional scientific integration.

The figure was visually inspected and copied unchanged into this assessment.
Immutable automatic verification predates visual review and retains its false
visual flag; scientific arrays and receipts were not rewritten.

## Next decision

Close the crossover matrix. Before another integration, use the existing
reference/probe paths to align input changes with donor and probe transitions.
Ask whether deterministic-probe changes precede or follow the donor's loss of
N dominance, and distinguish early input differences from late secretion
feedback and changed mean input. This saved-data analysis can clarify which
parts of the apparent signal route initiate a transition and which transmit
its consequences. It is exploratory; no new assay is launched by this review.

## Saved evidence

Subsequent follow-up, 13 November: the authorized
[saved-data timing analysis is complete](noise_transition_timing_assessment.md),
with no new integrations. Conditional probes often depart before donor band
exit, whereas the large drop below starting input follows it. Early marker
ordering and exact onset times remain sensitive to thresholds and timesteps;
this does not identify an independent neighbor-noise cause.

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-host-input-cross-v1`.

- Result SHA-256: `21b9fbcd1f01eabb419fb07a9501541ca2ed4590bdb5cfd1b6b7852673c5a404`.
- Independent audit SHA-256: `9138cf05c9eab5286ddbe48d7d926f985e8a8ed26579655ec0b86323fcf023af`.
- Sources: `benchmarks/stage_response/noise_host_input_cross*.py`.
- Tests: `tests/test_noise_host_input_cross.py` and the preceding suites used
  in the 42-test preflight.
