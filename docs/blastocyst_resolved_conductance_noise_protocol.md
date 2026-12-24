# Does one cavity still form at the resolved junction conductance, and what decides where?

**Status: protocol by a Claude session, registered 2 December 2026 at the user's request. Not run at registration; the run needs its own go-ahead.** Study name: `blastocyst-resolved-conductance-noise-v1`. The registration record (hashes of this file, the runner, the network code, the v3 summary and the nine checkpoints) is `registration.json` in the study's output folder.

This is recommendation 2 of the [shape objective deep review](../reviews/2026-12-02-claude-shape-symmetry-breaking-deep-review.md). It also covers two controls requested in the 1 December reviews: a noise ensemble and a sign-reversed tension law.

## Why

The [power-network study](blastocyst_power_network_assessment.md) reports one dominant cavity in 6 of 7 histories. Three of its ingredients have not been tested:

1. **Conductance.** It uses `G_PORT = 320π` and `G_PJ = 450π`. The project's own [residual-channel study](blastocyst_residual_channel_assessment.md) implies about 1.6 × 10⁻⁴ π for a narrow slit and 6.9 × 10⁻⁴ π for a wide one. The ratio to `G_PORT` is 5.0 × 10⁻⁷ and 2.2 × 10⁻⁶.
2. **Seed.** The winner was seeded by a deterministic ±1% contact-area perturbation. No random ensemble has been run, so the distribution of winner positions is unknown.
3. **Steering.** Under the N/G tension law the winner moved to a low-tension contact. A sign-reversed law has not been run, so a response to tension cannot be told apart from a geometric preference.

## Fixed inputs

- The seven archived 64-cell endpoints, histories 1301–1307, reconstructed by the unchanged `benchmarks.blastocyst_power_network.reconstruct_power_embryo`.
- Unchanged laws and constants: `pv_laws`, `J_PUMP = 0.015`, `U_MIN`, `U_CORE`, `VSTAR`, sealed backbone topology.
- The producer file is imported, not edited. Its SHA-256 (`b4a94b21…`) is pinned at registration, together with the seven checkpoint hashes and the power-network v3 summary.
- CPU only, `nice -n 19`, one thread per worker.

The conductance scale `s` multiplies both `G_PORT` and `G_PJ`. In the sealed backbone the junction Laplacian is linear in `G_PJ` and the port terms are linear in `G_PORT`, so the effective pocket-to-pocket conductance obeys K(s) = s·K(1) exactly. The runner builds K(1) once per history and scales it; a unit test checks the identity against a direct rebuild with rescaled constants. At `s = 1` the runner must reproduce the v3 `backbone_sealed_unif_+1` winner and final share (to 1e-6) in all seven histories before any arm runs; that is a gate.

## Arms

**A. Conductance ladder (uniform tension, original +1% area seed).**
- `s` ∈ {1, 10⁻¹, 10⁻², 10⁻³, 10⁻⁴, 2.2 × 10⁻⁶ (wide slit), 5.0 × 10⁻⁷ (narrow slit)}.
- All seven histories.
- Horizons: 36 units (the frozen horizon, primary) and 360 units (secondary).

**B. Noise ensemble (uniform tension, `s = 1`).**
- Replace the area seed with independent Gaussian relative volume noise, total water renormalized to the original.
- Amplitudes σ = 10⁻² (matching the original seed size) and σ = 10⁻⁶.
- 32 seeds per history per amplitude, from `numpy.random.default_rng(20261202 + 1000·history_index + seed)`.
- Horizon 36.

**C. Noise at an intermediate conductance.** Repeat arm B at σ = 10⁻² for the largest `s` in arm A at which fewer than 4 of 7 histories reach dominance by t = 36. If no such `s` exists above the slit values, use `s = 10⁻²`. This is fixed by rule before arm C runs.

**D. Sign-reversed tension (history 1307, branches zero, plus, minus; `s = 1`).**
- The archived law γ_i = 1 + c·tanh(ln(N_i/N*)) with c = +0.25 (original) and c = −0.25 (reversed).
- Equal starting volumes and the +1% area seed, as in v3.

## Numerics and gates

- `BDF` at the v3 coarse (1e-6/1e-8) and fine (1e-8/1e-10) tolerances. The σ = 10⁻⁶ ensemble uses fine and extra-fine (1e-10/1e-12) instead, because a 1e-6 tolerance would be as large as the noise. The finer clock of each pair is primary.
- `LSODA` (1e-9/1e-11) on history 1307 in arms A and D and for the first four seeds of each ensemble.
- Water budget residual < 10⁻⁷. Coarse and fine final shares within 0.5 percentage points and the same winner, except where the top two shares differ by less than 1 point (reported as unresolved, not failed).
- Arm A at `s = 1` reproduces v3 (gate above).
- A failed gate is reported and the affected rows are marked unqualified. No rerun with changed settings.

## Outcomes

For every run:
- largest-pocket share of retained water at the horizon, and dominance time by the v3 rule: ≥ 80% share at three consecutive 0.2-unit samples with total water at least half its initial value (null if never);
- number of pockets above 0.05 `VSTAR`;
- winner contact, its eccentricity (‖x − x₀‖ / R_env), whether it is buried, and its rank by initial volume, by contact area and by network self-conductance.

For the ensembles, per history:
- fraction of seeds reaching dominance;
- number of distinct winners;
- winner-eccentricity distribution against the distribution over all contacts and over buried contacts;
- fraction of winners among the top 3 and top 8 by initial volume.

The history (n = 7) is the unit. Seeds, clocks and horizons are nested.

## Forecasts (frozen at registration)

These are my forecasts, made from the saved v3 outputs and the two-pocket scaling, without running this model at any new setting.

| # | Statement | Probability |
|---|---|---:|
| F1 | At both slit values of `s`, 0 of 7 histories reach 80% dominance by t = 36 | 0.97 |
| F2 | At both slit values, 0 of 7 reach it by t = 360, and the largest share stays below 2% | 0.93 |
| F3 | At `s = 10⁻²`, at most 1 of 7 reaches dominance by t = 36 | 0.75 |
| F4 | At `s = 10⁻¹`, at least 4 of 7 reach dominance by t = 36 | 0.45 |
| F5 | Arm B, σ = 10⁻²: at least 80% of seeds reach dominance in at least 5 of 7 histories | 0.80 |
| F6 | Arm B, σ = 10⁻²: the median history has at least 10 distinct winners among 32 seeds | 0.70 |
| F7 | Arm B: the median winner eccentricity lies within 0.10 of the median over all contacts in at least 5 of 7 histories | 0.65 |
| F8 | Arm B, σ = 10⁻²: the fraction of seeds whose winner is among the top 3 by initial volume, averaged over the seven histories, is below one half | 0.60 |
| F9 | Arm B, σ = 10⁻⁶: distinct-winner counts are lower than at σ = 10⁻² in at least 5 of 7 histories (geometry takes over as noise shrinks) | 0.60 |
| F10 | Arm D, reversed law, equal starting volumes: in all three branches the winner is a contact whose two cells are both above the median N (the mirror of the original result) | 0.85 |
| F11 | Arm D, equal starting volumes: the reversed-law winning contact lies more than 0.5 R_env from the original-law winning contact in all three branches | 0.70 |

Scoring: each forecast is hit or miss, with a Brier score over those scored. A forecast with any unqualified contributing row is void, not scored. "Winner" is the largest pocket at the horizon; winner eccentricity is that contact's own offset from the tissue centre over R_env.

## What each result would mean

- **F1 and F2 hold:** the single-cavity result does not survive the project's own conductance. The cavity model then needs either a justified, much larger conductance (and a measurement to support it) or a different route to one cavity, such as pocket-specific inflow, which the [e2 data](blastocyst_same_pocket_hydraulics_assessment.md) already favour.
- **F1 or F2 fails:** the conductance objection is wrong at the model's own horizon, and I withdraw it.
- **F5–F8 hold:** winner position is noise-selected and off-centre by default. "Off-centre cavity" is then a property of having one winner, not a prediction.
- **F8 fails strongly (winner nearly always the largest):** position is set by initial size, which is the rule the e2 overtaking contradicts.
- **F10 holds:** tension steering is a symmetric response to the tension map, as expected from p ∝ γ. It should be described that way.

## Not in scope

- No change to the pressure or pump laws, no moving geometry, no fitting.
- No new mouse images. The result is about the model only.
- The arms use one reconstruction per history. Reconstruction uncertainty is not sampled.

## Cost estimate

About 7 × 7 × 2 (arm A) + 2 × 224 (arm B) + 224 (arm C) + 6 (arm D) ≈ 780 network solves at two tolerances. The Stage 5 lock ran a comparable load in about 13 minutes on 7 workers. Expected wall time is under an hour on CPU.

## Build record (2 December)

- Runner: [`benchmarks/blastocyst_resolved_conductance_noise.py`](../benchmarks/blastocyst_resolved_conductance_noise.py), with `register`, `run` and `v3-gate` commands. `run` refuses to start without a matching registration and refuses to run twice.
- Tests: [`tests/test_blastocyst_resolved_conductance_noise.py`](../tests/test_blastocyst_resolved_conductance_noise.py), 10 passing, on synthetic fixtures only.
- Build check on archived data: the `v3-gate` command reproduced the already-published v3 row for history 1304 (same winner, same dominance time, final share within 3.6e-10) in 22 s. No new outcome was computed: no arm of this study has been run on any history.
- Changes from the first draft, all made before registration and before any outcome: the dominance rule now matches v3, the σ = 10⁻⁶ ensemble uses tighter clocks, `LSODA` scope is stated, and F8, F10 and F11 are worded exactly as the scorer computes them.
