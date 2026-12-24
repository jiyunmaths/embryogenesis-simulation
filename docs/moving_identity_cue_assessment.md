# Moving and dividing cue challenge: plasticity with incomplete recovery

Reviewed 7 November 2026 against the unchanged
[prospective protocol](moving_identity_cue.md). All **eight GPU paths and 32
independent CPU references completed** and passed their worker-level checks.
The regenerated, unchanged scientific audit confirms **aggregate numerical
acceptance**, including all four timestep comparisons, at 14:52:04 UTC.
Individual-cell qualification remains separately failed in both challenged arms.
The original report-formatting failure is preserved and distinguished from
the completed scientific audit.

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-identity-cue-h1203`.
The study reuses **one developmental history, 1203**. Clocks, branches, solver
variants, maternal families and daughter cells are nested readouts, not
additional histories.

## What was challenged

At t=24, start from matched 32-cell mature checkpoints with full inherited
chemical and mechanical state. Compare continued mechanics with no division
against one complete 32-to-64 division wave. Each has a high-ligand finite
evolving reservoir and a disconnected-reservoir sham, at two timesteps.
Expose during t=24–27, disconnect exactly at 27, and follow recovery to 30.
The extracellular ligand stock continues evolving; it is neither reset nor
replaced by a quasi-steady projection. Material feedback is retained and
polarity-tension contrast is zero in these comparisons.

The primary targets are the 16 maternal families initially classified N-high.
The global cue also exposes the other families. Family means are formed by
summing descendant amounts and volumes, permitting comparison despite slightly
different division times. A category is a joint N/G threshold observation,
not a demonstrated lineage or irreversible molecular identity.

## Threshold switching occurs; recovery is incomplete

Both timesteps show all 16 target families becoming G-high at cue withdrawal,
under verified delivery. At that instant the nondividing tissue has 32 living
cells and the division tissue has 50; all living cells are G-high at all three
threshold pairs. The later 64-cell endpoint must not be confused with the
partly completed division wave at withdrawal.

All 32 entry mothers complete division by approximately t=28.300, before the
registered 28.8 deadline. At t=30, the primary N-high label has returned in all
16 nondividing targets and all 32 target descendants in the division arm.
However, target courses are mixed/intermediate over the full t=29–30 window
and concentrations continue changing. At the strict threshold, only 12/16
nondividing targets are N-high at the endpoint; the division arm has 31/32
at the fine clock and 32/32 at the refined clock. Primary label return must
not be equated with a settled original profile.

The registered continuous response compares family N/G values with the matched
sham: z=(-log(N_cue/N_sham)+log(G_cue/G_sham))/sqrt(2). Positive values point
toward the instructed G-high profile. Every target family has a resolved positive
response at both readouts and both clocks:

| Mode | Cue-end z range | Late mean z range | Families with resolved positive response |
| --- | ---: | ---: | ---: |
| No division | 4.489–4.784 | 0.268–0.454 | 16/16 at each readout |
| Division | 4.478–4.804 | 0.259–0.418 | 16/16 at each readout |

All exceed the registered 0.01 floor and five times their numerical uncertainty.
The remaining positive late response confirms a measurable difference from
sham despite primary-label return; it does not establish a stable new state.

![Whole-tissue concentration contrast during exposure and recovery](figures/moving_identity_cue_20261107.png)

This plot shows refined-clock SD(log N) across living cells, not the number
of cell types. A large log-N spread can persist even when every cell belongs
to the same broad G-high category. Shading marks cue exposure, not a period
of demonstrated molecular-state equalization.

| Refined-clock endpoint | No further division | One division wave |
| --- | ---: | ---: |
| SD(log N), sham | 3.0972 | 3.1640 |
| SD(log N), challenged | 1.5415 | 1.6080 |
| Challenged/sham contrast ratio | 0.498 | 0.508 |
| Sister-excluded Moran's I, sham | 0.0922 | 0.4215 |
| Sister-excluded Moran's I, challenged | 0.0200 | 0.3111 |

The chemical amplitude and organization have not returned to their sham values.
The positive organization statistic after division is descriptive; it does
not demonstrate sorting. The axis ratio decreases from approximately 1.146
to 1.109 in the dividing challenged arm, versus 1.106 in its sham. This assay
does not demonstrate a newly formed tissue axis.

## Numerical scope: aggregate versus individual-cell qualification

The maximum one/two-substep chemical discrepancy is 1.67e-6. Maximum moving
online/reference log discrepancy is 7.61e-7. Reference budget errors stay below
1.13e-12 and maximum per-path volume deviation is approximately 2.42%.
All required checkpoint probes and complete native-window references are retained.
Maximum independent solver amount/reservoir log disagreement is 5.73e-8.
Maximum paired endpoint occupied-field discrepancy is 0.004763, below 0.01;
maximum corresponding birth-time discrepancy is 0.000352, below 0.05.

All four aggregate timestep comparisons pass. The high-cue comparisons fail
the separate, stricter individual-cell categorical criterion: one disagreement
without division and three with division. Continuous homologous-cell errors
remain below their limit; categorical agreement is nevertheless a required
part of individual-cell qualification. Both shams pass that criterion.

Do not discard isolated categorical disagreements, substitute the aggregate
pass for individual-cell acceptance, or describe each daughter's exact
chemical trajectory as qualified. Endpoint counts and family responses have
different evidential scope from individual-cell trajectories.

## Post hoc diagnostic: the cue did not erase chemical history

The following is an explicitly **post hoc descriptive analysis**, not an added
acceptance gate or a causal intervention. It asks whether the broad G-high
label means the cue made initially different molecular states equal.

At withdrawal, refined-clock family values span:

| Measurement | No division | Division |
| --- | ---: | ---: |
| N | 0.00300–1.00615 | 0.00300–1.00577 |
| G | 3.360–7.485 | 3.361–7.486 |
| Ligand F | 7.463–7.492 | 7.467–7.489 |
| Correlation of initial and withdrawal family log N | 0.99947 | 0.99947 |

Former N-high families retain approximately **167–335 times more N** than
the original G-high families despite sharing the G-high category. Nearly
uniform ligand and unanimous category labels do not imply equal intracellular
N/G states. Recovery could reflect substantial retained regulator information,
the returning contact-network environment, or their interaction. This experiment
does not separate those mechanisms.

The diagnostic uses volume/capacity-weighted family values and compensated
amounts. It remains separate from the registered target response and must not
be promoted into proof of memory, commitment or a new attractor.
[The read-only script](../archive/study-reviews/2026-11-07-moving-identity-cue/withdrawal_states.py)
and [saved diagnostic](../archive/study-reviews/2026-11-07-moving-identity-cue/withdrawal_states.json)
retain six input hashes, the exact amount reconstruction and both timestep results.
Regenerating this diagnostic reproduces its saved JSON exactly.

## Interpretation and next decision

The supported result is **conditional plasticity and incomplete recovery during
moving and dividing development in one reused history**. It is stronger than
a frozen-geometry challenge, but does not establish recovery after molecular
state erasure, autonomous identity, irreversible differentiation or stable
inheritance of a differentiated state.

Mechanical calibration remains the immediate priority. The separate
[interface study](interface_calibration_assessment.md) supports a thinner
candidate interface for subsequent contact calibration; it does not change the
backend or width used for this completed cue study. If identity challenges are
extended later, test whether residual intracellular information or the network
environment determines recovery rather than treating threshold crossing as a
complete reset.

## Report-only recovery

The original coordinator reached its final JSON write and failed on NumPy
booleans. No GPU trajectory or independent reference failed. The tested
[serialization adapter](../archive/study-reviews/2026-11-07-moving-identity-cue/review_adapter.py)
loads the pinned scientific review unchanged, checks all completed inputs,
requires an idle coordinator, and converts NumPy JSON representations only.
It cannot relax a scientific gate. The failure file is preserved, and the
adapter records its own provenance in `review-adapter-provenance.json`.
The original failed coordinator status is archived byte-for-byte in
`status-before-report-recovery.json`. `report-recovery.json` records its hash,
the unchanged failure hash, completed-input provenance and recovered audit hash.
Only then was status updated to complete with aggregate numerical acceptance.
No simulations were rerun and no scientific thresholds were changed.

No new simulation is launched by this assessment.
