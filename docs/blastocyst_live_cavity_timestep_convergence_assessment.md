# Does the developmental path of the live cavity model converge in timestep? Assessment

Claude session, 6 December 2026. Assessment of `blastocyst-live-cavity-timestep-convergence-v1`. It was registered at 11:52:37 EST and run once from 11:52 to 12:47, with 13 runs on six low-priority workers. [Protocol](blastocyst_live_cavity_timestep_convergence_protocol.md) · [Runner](../benchmarks/blastocyst_live_cavity_timestep_convergence.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-live-cavity-timestep-convergence-v1/` (`summary.json`, `verification.json`, `runs/`, `full/`).

## Result in brief

**The cavity path does not converge, and it is sensitive to changes at the level of integrator tolerance. Under the registered rules the two convergence verdicts are unscored, because one ladder run in each history failed qualification.**

- **Registered outcome.** Both reproduction gates passed. All 13 runs completed, but two ladder runs did not qualify, so both verdicts and six of eight forecasts are unscored. The two scored forecasts split: T6 held, T7 failed.
- **What the 13 runs show (descriptive, not scored).** In history 1314, nine runs of the same embryo with the same physics end with five different leading pockets, holding between 29% and 96% of the water. No two neighbouring steps agree after t = 18.
- **Changing only the gene-network integrator's tolerance changes the cavity.** At dt 0.5, swapping BDF for Radau moves the end state from one pocket at 96% to thirteen pockets with the leader at 42%, with every cell label unchanged.
- **Cell identity is not timestep-invariant in history 1315.** Five of 64 labels differ between dt 0.5 and dt 0.0625, and the differences are present at t = 12, before any pocket is wet. History 1314 is identical in all nine runs.
- **Total water is robust.** It stays within 0.84–0.86 units at t = 18 in every run.

## Qualification

- **Gates:** the module, with archived numerics, reproduced the archived dt 0.5 and dt 0.25 runs on all 53 compared keys.
- **Unqualified runs** (completed, saved, not replaced):
  - `L-1314-0.125`: one neck failure (`neck_boundary_clearance`) at t = 30.78.
  - `L-1315-0.25`: cell crossings from t = 21.
- **Independent re-scoring** (`reviews/2026-12-06-claude-timestep-convergence-verify.py`, written before the run finished) reads the full results rather than the runner's reduced files. It agrees with the runner on every outcome, both verdicts and the Brier score.

## Forecasts

| | Statement | p | Outcome |
|---|---|---:|---|
| T1 | 1314 converged at dt 0.125 | 0.15 | Unscored (dt 0.125 run unqualified) |
| T2 | 1315 converged at dt 0.125 | 0.15 | Unscored (dt 0.25 run unqualified) |
| T3 | Labels identical at all four steps, both histories | 0.85 | Unscored; the qualified runs already contradict it (see identity) |
| T4 | Finest pair agrees through t = 18, both histories | 0.65 | Unscored; 1315's finest pair disagrees at t = 12 |
| T5 | 1314 finest pair agrees through t = 48 | 0.35 | Unscored |
| T6 | 1314 at dt 0.5, uniform numerics, ends with a leader above 80% | 0.50 | **Yes** (95.9%) |
| T7 | H1 has the same leader at t = 48 as the ladder's dt 0.25 run | 0.50 | **No** |
| T8 | P1 is perturbation-sensitive | 0.40 | Unscored (comparison run unqualified) |

Two scored, Brier 0.25. Both were even-odds forecasts, so this says nothing about calibration.

## History 1314: all nine runs

Leader, its share of liquid water and the number of wet pockets, at t = 18 and t = 48.

| Run | What differs | Leader at 18 | Share, wet at 18 | Leader at 48 | Share, wet at 48 |
|---|---|---|---|---|---|
| dt 0.5 | ladder | 011011–100001 | 12%, 31 | 001011–010001 | 96%, 1 |
| C1 | dt 0.5, Radau gene network | 011011–100001 | 12%, 31 | 001001–001011 | 42%, 13 |
| C2 | dt 0.5, 256-interval slits | 011011–100001 | 12%, 31 | 001001–001011 | 90%, 5 |
| dt 0.25 | ladder | 111100–111111 | 31%, 23 | 001001–001011 | 29%, 7 |
| H1 | dt 0.25, hydraulic substep halved | 111100–111111 | 31%, 23 | 111100–111111 | 68%, 13 |
| dt 0.125 | ladder (unqualified) | 111100–111111 | 27%, 23 | 100000–100110 | 88%, 2 |
| H2 | dt 0.125, hydraulic substep doubled | 111100–111111 | 27%, 23 | 111100–111111 | 55%, 7 |
| P1 | dt 0.125, cue × (1 + 10⁻⁸) | 111100–111111 | 27%, 23 | 111100–111111 | 88%, 4 |
| dt 0.0625 | ladder | 111100–111111 | 27%, 22 | 010000–110100 | 78%, 3 |

Reading:
- **Up to t = 18 the path is converging.** For dt 0.25 and below, the leader is the same contact, its share settles (31%, 27%, 27%), and the wet count is 23, 23, 22. dt 0.5 is different and should not be used.
- **After t = 18 nothing agrees.** Necks, films and donor water switch on at t = 18. Every pair of runs that is identical at t = 18 has separated by t = 24.
- **Each sub-clock matters.** C1, C2, H1 and H2 each change the leader or its share by tens of points relative to their comparison run. No single clock is responsible.
- **A leader above 80% appears in four of the nine runs** (dt 0.5, C2, dt 0.125, P1). Under this bundle, single-cavity dominance is closer to a coin flip than to a property of the embryo.

## Sensitivity

T8 is unscored because the dt 0.125 ladder run did not qualify. The descriptive evidence still points one way:
- **P1 against the dt 0.125 run.** They are identical at t = 18 and have separated by t = 24 (shares 38% and 45%), which is before the neck failure at t = 30.78 that disqualified the comparison run. They end on different contacts.
- **C1 against the dt 0.5 run.** The only change is the gene-network integrator and its tolerance (10⁻⁸ against 10⁻⁹). The labels are identical, so the difference reaches the cavity only through small changes in marker levels, which modulate wall tension by identity contrast.

A 10⁻⁸ change in the zygote cue and a tolerance-level change in marker levels each redirect the cavity. That is the behaviour of a path that amplifies small differences after t = 18. I treat the path as perturbation-sensitive in what follows, while noting that the registered test of it was not scored.

## Identity

| History | Runs | Labels at t = 48 |
|---|---|---|
| 1314 | all nine | identical, 32 N-high and 32 G-high |
| 1315, dt 0.5 | ladder | 5 labels differ from dt 0.0625 |
| 1315, dt 0.25 | ladder (unqualified) | 5 differ |
| 1315, dt 0.125 | ladder | 1 differs |
| 1315, dt 0.0625 | ladder | reference; 33 N-high and 31 G-high |

- **The differences are present at t = 12,** with 44 cells and no wet pocket in three of the four runs, so they are not caused by the cavity. They come from the outer step that couples geometry, polarity and the gene network.
- **They shrink with the step** (5, 5, 1, 0 against the finest run), which looks like slow convergence in cells close to a threshold. One further halving would be needed to confirm it.
- **This corrects an earlier statement of mine.** I reported identity as unaffected by the cavity path. That held between pressure laws at a fixed step. It does not hold between steps in 1315.

## What this means

- **dt 0.5 is not usable** for either the cavity path or, in 1315, identity. The archived reference run and everything replayed from it (including the v4 solver qualification) describe one unconverged path.
- **Single cavity paths after t = 18 are not predictions.** "Which contact wins" cannot be a target for this bundle. Questions have to be asked of ensembles over small perturbations: how many pockets, how dominant, where.
- **The pre-activation phase (to t = 18) is usable at dt 0.25 or below in 1314.** Nucleation and first opening happen in that window (first opening at t = 13.5 in every 1314 run), so a nucleation test can be run there. 1315 is not settled even at t = 18.
- **The sensitivity is in the post-activation machinery:** ranked film routes re-chosen every half unit, neck opening, donor replacement, and threshold tests on wetness. Those are the scaffolding switches, and a physical model without them may behave differently. That is untested.
- **Identity needs its own step check** at dt 0.0625 and 0.03125 in 1315 before identity results from this module are trusted.

## Limits

- Two of eight ladder runs failed qualification, so the registered verdicts are unscored and the descriptive reading above is post hoc.
- One perturbation run on one history.
- The runs use the archived scaffolding at the 50 Pa osmotic scale.
- The wet-pocket count rule did not affect any verdict.
