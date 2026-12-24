# Does the developmental path of the live cavity model converge in timestep?

Claude session, 6 December 2026. **Registered on 6 December 2026 as `blastocyst-live-cavity-timestep-convergence-v1`, at the user's go-ahead ("Yes, register it"), with the wet-pocket count rule kept as drafted. The registration time and file hashes are in `registration.json` in the output folder. Not yet run.** This is item 2 of the user's plan ("make the developmental path converge in timestep, or pick the step at which it has converged, before any more cavity runs"). It uses the consolidated module `embryo/live_cavity.py`, verified today to reproduce the archived 1314 run at dt 0.5 exactly.

## Question

Starting from the zygote and running to t = 48, do the cavity path and the cell identities stop changing as the timestep is halved? If so, at which step? If not, which sub-clock is responsible, and is the path sensitive enough to tiny perturbations that pointwise convergence can't be expected at all?

## What is already known

- **The two archived runs of this bundle disagree.** Same history (1314), same physics:

  | dt | Final leader | Leader share at t = 48 | Wet pockets | Identity (N / G / none) |
  |---|---|---|---|---|
  | 0.5 | `cavity-0084` | 86.4% | 4 | 32 / 32 / 0 |
  | 0.25 | `cavity-0271` | 28.8% | 7 | 32 / 32 / 0 |

- **That comparison is confounded three ways.** Between dt 0.5 and 0.25 the module changes the outer step, the gene-network integrator (Radau 10⁻⁸/10⁻¹⁰ at 0.5; BDF 10⁻⁹/10⁻¹¹ otherwise) and the slit grid (256 intervals at 0.5; 512 otherwise).
- **Every other step scales with dt:** the hydraulic substep is dt/100 and the mechanics step is dt/10. Halving dt halves all of them together.
- **The low-water refinement** (a different pressure arm, on the patched chain) found neither history converged down to dt 0.0625.

## Design

All runs use `LiveCavityParams.archived()` (unlimited donor water, persistent compartments, adaptive film routes), because that is the verified configuration. The result is about the numerics of this bundle, not about a physical cavity.

**Main ladder (8 runs).** Histories 1314 and 1315, at dt 0.5, 0.25, 0.125 and 0.0625, with uniform numerics at every step: BDF 10⁻⁹/10⁻¹¹, 512 slit intervals, hydraulic substep dt/100, mechanics step dt/10.

**Sub-clock arms (4 runs, history 1314).** Each changes one thing:

| Arm | dt | Change from the ladder run at that dt |
|---|---|---|
| C1 | 0.5 | gene-network integrator back to Radau 10⁻⁸/10⁻¹⁰ |
| C2 | 0.5 | slit grid back to 256 intervals |
| H1 | 0.25 | hydraulic substep halved (dt/200) |
| H2 | 0.125 | hydraulic substep doubled (dt/50), so it equals the ladder's dt 0.25 substep |

C1 and C2 separate the three confounds in the archived comparison. H1 and H2 separate the hydraulic substep from the outer step: H1 and the ladder's dt 0.125 share a hydraulic substep but differ in outer step, as do H2 and the ladder's dt 0.25.

**Sensitivity arm (1 run).** P1: history 1314 at dt 0.125, with the zygote cue multiplied by 1 + 10⁻⁸. If a change this small moves the path as much as halving the step does, the path is sensitive to round-off-level differences, and no step can give pointwise convergence.

**Cost.** The archived runs took 285 s (dt 0.5) and 537 s (dt 0.25) on one core, so about 18 and 36 minutes for dt 0.125 and 0.0625. Thirteen runs come to roughly 3.5 core-hours, about an hour of wall time at six low-priority workers on this 12-core machine.

## Changes needed at build

- **Two new module parameters,** `grn_clock` and `slit_intervals`, defaulting to the present dt-dependent choice so the archived behaviour is unchanged. The dt 0.5 reproduction is then re-verified exactly.
- **A leader identity that can be compared between steps.** Compartment names such as `cavity-0084` are run-specific. The runner will identify a pocket by the cell addresses of its host contact, or for a persistent compartment by the contact it came from (`former_map`), and by its centroid.
- **History 1315 has no archived run of this bundle.** It has no reproduction anchor and is labelled as such.

## Gates (before any outcome is read)

1. **Reproduction at dt 0.25.** With the archived numerics, the module at dt 0.25 must equal the archived `0.25-1.json` on every returned key. The module has so far been verified only at dt 0.5. If this fails, the study stops and nothing is scored.
2. **Reproduction at dt 0.5** after the parameter change, exact as today.
3. **Each run qualifies** if it completes with the module's conservation checks, no neck failures and no cell crossings. A run that fails is reported as failed and is not replaced.

## Read-outs

At t = 12, 18, 24, 30, 36, 42 and 48, from the saved snapshots:
- the set of wet contacts and their number;
- the leader (comparable identity as above), its share of liquid water, and its clearance from the surface;
- total liquid water;
- the label of every cell.

Also the times of first opening and first wet pocket, and the division log.

## Rules

**Two runs agree at a checkpoint** when all of these hold:
- the leader is the same pocket;
- its share differs by at most 5 percentage points;
- the number of wet pockets is equal;
- total liquid water differs by at most 5%;
- every cell label is equal.

**Agreement horizon.** For two runs, the latest checkpoint up to which they agree at every checkpoint.

**Verdict for each history, on the main ladder:**
- **Converged at dt 0.125** if 0.125 and 0.0625 agree through t = 48 and 0.25 and 0.125 agree through t = 48.
- **Converged at dt 0.0625, provisionally,** if only the finest pair agrees through t = 48. This would need one further halving to confirm and is not a pass.
- **Not converged** otherwise. The agreement horizon of the finest pair is then the result: it is the time up to which the path can be trusted at dt 0.0625.

**Sensitivity verdict.** The path is called perturbation-sensitive if P1 and the ladder's dt 0.125 run fail to agree at t = 48.

**Attribution** (reported, not scored as pass or fail): which of C1, C2, H1 and H2 changes the leader at t = 48 relative to its comparison run.

## Forecasts

| | Statement | p |
|---|---|---:|
| T1 | 1314 is converged at dt 0.125 | 0.15 |
| T2 | 1315 is converged at dt 0.125 | 0.15 |
| T3 | Cell labels at t = 48 are identical at all four steps, in both histories | 0.85 |
| T4 | Both histories: the finest pair agrees through t = 18 (before necks, films and donor water switch on) | 0.65 |
| T5 | 1314: the finest pair agrees through t = 48 | 0.35 |
| T6 | 1314 at dt 0.5 with uniform numerics still ends with a leader above 80% | 0.50 |
| T7 | H1 has the same leader at t = 48 as the ladder's dt 0.25 run | 0.50 |
| T8 | P1 is perturbation-sensitive | 0.40 |

Reasons, briefly:
- **T1, T2, T5:** the archived pair already disagrees on the leader, and the low-water ladder did not settle by dt 0.0625.
- **T3:** identity has been unchanged across every step-size and pressure-law comparison so far, apart from 2 of 64 labels in one run.
- **T4:** before t = 18 there are no necks, films or donor water, and fewer competing pockets.
- **T6, T7:** I have no basis to say which sub-clock matters, so these are even.
- **T8:** pocket competition has thresholds (route ranking, opening), which can amplify small differences, but I have not seen it tested.

Scoring is by the count of forecasts held and the Brier score.

## What each outcome would mean

- **Converged at dt 0.125:** later cavity studies use dt 0.125 with uniform numerics.
- **Not converged, not perturbation-sensitive:** the splitting error is still large. The agreement horizon and the attribution arms say which sub-clock to refine or make implicit (v4's integrator is the candidate for the hydraulics).
- **Perturbation-sensitive:** single paths are not a meaningful prediction. Cavity questions must then be asked of ensembles over the zygote cue, and "which contact wins" stops being a target; "how many pockets, how dominant" remains one.
- **Identity converged but cavity path not** (T3 holds, T1/T2 fail): the identity objective is unaffected by this problem and can proceed on the module independently.

## Limits

- This tests the archived bundle at the 50 Pa osmotic scale. Calibration will change the stiffness, so convergence must be rechecked after it; the [calibration-inputs note](../reviews/2026-12-06-claude-calibration-inputs.md) recommends a water-only hydraulic state that removes the stiffest variable.
- Two histories and one perturbation are a small sample.
- Division times and the t = 18 activation are fixed in model time, and the film routes are re-chosen every half time unit, at every step size. Those are not refined here.
- No rescue: each arm runs once. A fix needs a new version.

## Build record (6 December 2026, about 09:50 EST)

**Files.**
- Runner: `benchmarks/blastocyst_live_cavity_timestep_convergence.py` (commands `check`, `register`, `run`, `score`).
- Tests: `tests/test_blastocyst_live_cavity_timestep_convergence.py` (13 tests of the arms, the agreement rule, the horizon, the verdicts and the scoring; no model run).
- Module change: `embryo/live_cavity.py` gains `grn_clock` and `slit_intervals`, both defaulting to the archived choice by dt.

**Rules fixed at build** (the draft left them open):
- **Same leader:** the two leading pools share at least one contact, after a persistent compartment is mapped to the contact it came from. Two runs with no wet pocket count as the same.
- **Wet pockets** are compared by number; the snapshots do not list them individually.
- **Sensitivity (T8):** P1 and the ladder's dt 0.125 run fail the agreement rule at t = 48.
- **Attribution** for C1, C2, H1 and H2 reports the leader at t = 48 and the full checkpoint table against the comparison run.
- **Gates** compare every key the module returns (53) except its parameter record.
- Each arm runs once; a failed run is saved as failed and its forecasts go unscored.

**Checks run.**
- **Exact reproduction, dt 0.5,** after the module change: all 53 keys equal the archive.
- **Exact reproduction, dt 0.25:** all 53 keys equal the archive. This is new; the module had been verified only at dt 0.5. Both checks are repeated as gates inside the registered run.
- **Loop check:** one run to t = 19 (past activation) at dt 0.5 with the uniform integrator and grid and a doubled hydraulic substep. It completed and the read-out was built. It prints no outcome and I did not look at one.
- **The loop check caught a bug:** the read-out asked for an `elapsed` key the module does not return. Without the check every arm would have been saved as failed. Fixed before registration.
- **Read-out on the two archived runs** (known results, not new outcomes): they agree at t = 12 only and disagree from t = 18, so the archived pair's agreement horizon is 12.

**A point for the user before registration.** The agreement rule requires equal numbers of wet pockets. Around t = 18 the archived runs have 23 and 31 wet pockets, most of them tiny, so exact equality is a strict test there and T4 may fail on pocket counts alone. I kept the rule as drafted. The runner also reports, unscored, the horizon under the same rule without the wet count. At t = 12 no pocket is wet in either archived run, so that checkpoint tests identity only.

**Not exercised.** No run at dt 0.125 or 0.0625, no run of history 1315, and no full-length run with the uniform numerics. The first of those is the likeliest place for a failure at run time.

**Cost.** dt 0.5 took 250 s and dt 0.25 about 540 s on one core.
