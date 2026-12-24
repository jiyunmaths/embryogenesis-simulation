# Can contact opening and a pressure limit give one cavity at the resolved conductance?

**Status: protocol by a Claude session, registered 2 December 2026 at the user's request. Built before registration (see the build record at the end). Not run at registration; the run needs its own go-ahead.** Study name: `blastocyst-contact-opening-shell-v1`. The registration record (hashes of this file, the runner, the network code, the previous study's runner and summary, the v3 summary and the seven checkpoints) is `registration.json` in the study's output folder.

This is recommendation 4 of the [shape objective deep review](../reviews/2026-12-02-claude-shape-symmetry-breaking-deep-review.md). It follows the [resolved conductance and noise assessment](blastocyst_resolved_conductance_noise_assessment.md).

## Why

The previous study found two gaps in the 64-cell power network:

1. **No transport at the measured conductance.** With the port conductance the [residual-channel study](blastocyst_residual_channel_assessment.md) measured, pockets stay isolated. The published cavity needs a conductance about a million times larger.
2. **No limit on water.** Pumping does not depend on pressure, so total water grows without bound (262 times the start by T = 360).

Two missing ingredients could close both gaps:

- **Contact opening.** A slit that widens as its pocket fills conducts more. The residual-channel study measured this: doubling slit height raised conductance 4.31 times (exponent 2.11).
- **A pressure limit.** A shell that resists swelling, with a pump that stalls against pressure, bounds total water.

The question is whether these two, with parameters fixed in advance, turn isolated pockets into one cavity. A second question is where that cavity forms.

## Fixed inputs

- The seven archived 64-cell endpoints (histories 1301–1307), reconstructed by the unchanged `benchmarks.blastocyst_power_network.reconstruct_power_embryo`.
- Unchanged: the pocket pressure law in `pv_laws`, `J_PUMP = 0.015`, `U_MIN`, `U_CORE`, `VSTAR`, sealed backbone topology, uniform tension (γ = 2).
- No producer file is edited. The network code, the previous study's runner and summary, and the seven checkpoints are pinned by hash at registration.
- CPU only, `nice -n 19`, one thread per worker.

## New laws

Write u_i = v_i / `VSTAR`. Every pocket starts at u = 1 with the registered +1% area seed, as before.

**Opening law.** Each pocket's port conductance depends on its own volume:

g_i = min( G_slit · u_i^m , `G_PORT` )

- G_slit is the measured slit value at the starting volume: 2.15 × 10⁻⁶ `G_PORT` (wide slit, primary) or 5.0 × 10⁻⁷ `G_PORT` (narrow slit).
- The cap is the published `G_PORT`, read as a fully open contact.
- The exponent m converts volume to conductance. Three values bracket the geometry:
  - m = 2.11: fixed footprint (gap ∝ volume) with the measured exponent. **Primary.**
  - m = 0.70: self-similar lens (gap ∝ volume^(1/3)) with the measured exponent.
  - m = 3: fixed footprint with the lubrication exponent. This is the most favourable case.
- The junction backbone keeps the published `G_PJ`. This is an assumption in the model's favour: only the contact slits are gated. One control row sets `G_PJ` to the slit scale as well.
- The effective pocket-to-pocket conductance is rebuilt from the g_i at every evaluation (one 405 × 405 solve, about 5 ms).

**Pressure limit.** The pump works against the pocket pressure p_i plus a shell pressure P_sh:

- One-way pump (primary): q_i = `J_PUMP` · area_i · gate_i · max(0, 1 − (p_i + P_sh)/P_stall).
- Two-way pump: the same without the max, so a pocket above the stall pressure loses water back to the cells.
- P_sh = κ · max(0, W/W₀ − 1), where W is total water and W₀ its starting value.
- P_stall = 8. The pocket pressure law peaks near 2.2 for γ = 2, so every pocket can pump at the start.
- κ = P_stall / (R∞ − 1), which sets the plateau of total water near R∞ times the start. R∞ ∈ {4, 16, 64}, with 16 primary.

**A scale caveat.** The network's water units are not the geometry's units. The 323 starting pockets hold about 1,353 model volumes, against an envelope volume of 11.9. So the shell law is written relative to starting water, and R∞ cannot be mapped onto the observed cavity fraction (9–38% of the envelope). The values of R∞ are a sweep, not a calibration.

## Arms

All conditions run on all seven histories to T = 720, with outcomes read at 36, 360 and 720.

**A. Conditions (deterministic +1% area seed).**

| Label | m | Slit | R∞ | Pump | Note |
|---|---:|---|---:|---|---|
| A0 | none | wide | 16 | one-way | Control: ports fixed at the slit value |
| A1 | 2.11 | wide | 16 | one-way | **Primary** |
| A2 | 2.11 | wide | 64 | one-way | |
| A3 | 3 | wide | 16 | one-way | |
| A4 | 3 | wide | 64 | one-way | Best case |
| A5 | 0.70 | wide | 16 | one-way | |
| A6 | 2.11 | narrow | 16 | one-way | |
| A7 | 2.11 | wide | 4 | one-way | |
| A8 | 2.11 | wide | 16 | two-way | |
| A9 | 3 | wide | 64 | one-way | Control: backbone `G_PJ` also at slit scale |

At the plateau volume, the port conductance relative to `G_PORT` is about 7.5 × 10⁻⁴ (A1), 1.4 × 10⁻² (A2), 8.8 × 10⁻³ (A3) and 0.56 (A4). The previous ladder found no cavity at or below 10⁻¹ within 360 units.

**B. Noise ensemble.** Conditions A4 and A8, with independent Gaussian volume noise (σ = 10⁻²), 16 seeds per history, from `numpy.random.default_rng(20261203 + 1000·history_index + seed)`.

**Size.** 70 condition runs and 224 ensemble runs, each on two clocks. The control condition takes about 7 s per run on both clocks. Conditions with transport will cost more, by an amount the build did not measure.

## Numerics and gates

- `BDF` at 1e-6/1e-8 (coarse) and 1e-8/1e-10 (fine, primary). `LSODA` at 1e-9/1e-11 on history 1307 for arm A.
- Water budget residual below 10⁻⁷ of starting water, counting two-way return flow.
- Coarse and fine largest shares within 0.5 points and the same winner, unless the top two shares differ by less than 1 point (reported as unresolved).
- **Reduction gate.** With m = 0, G_slit = `G_PORT` and P_stall = ∞, the runner must reproduce the published v3 winner and final share to 1e-6 at T = 36 in all seven histories.
- **Construction check.** Total water never exceeds R∞ times the start, and for R∞ ≤ 16 it reaches at least 0.75 R∞ by T = 720. This is a check that the law does what it was built to do. It is reported for every row and is not a forecast or a qualification gate.
- A failed gate marks the affected rows unqualified. No rerun with changed settings. An ensemble with any unqualified row is unqualified, and a forecast that needs it is void.

## Outcomes

For every run, at each read time:
- largest-pocket share and dominance time (the v3 rule: at least 80% share at three consecutive 0.2-unit samples);
- total water relative to the start;
- number of pockets above 0.05 `VSTAR`, and the water they hold outside the largest pocket;
- winner contact, its eccentricity, whether it is buried, and its rank by starting volume;
- the winner's port conductance relative to `G_PORT`.

For the ensembles, per history: fraction of seeds reaching dominance, number of distinct winners, median winner eccentricity and the fraction of winners among the three largest starting volumes.

Descriptive only, not scored: winner eccentricity next to the November onset eccentricities (0.68–0.75).

## Forecasts

Frozen at registration. Dominance means the v3 rule by T = 720 unless stated.

| | Forecast | p | Reasoning |
|---|---|---:|---|
| G1 | A0: no history reaches dominance and the largest share stays below 2% | 0.90 | The shell law adds no transport. |
| G2 | A1 (primary): at most 1 of 7 reaches dominance | 0.85 | Ports reach only about 10⁻³ of the published value at the plateau. |
| G3 | A2, A3, A5, A6 and A7: at most 1 of 7 reaches dominance in every one | 0.65 | All stay below 2 × 10⁻² of the published value. The long plateau gives them time, which is the risk. |
| G4 | A4 (best case): at least 4 of 7 reach dominance | 0.45 | Ports approach the published value, but a draining pocket closes its own port and may trap its water. |
| G5 | A4: at least 20 pockets above 0.05 `VSTAR` remain at T = 720 in at least 5 of 7 | 0.55 | The same trapping argument. |
| G6 | A8 (two-way pump): at most 1 of 7 reaches dominance | 0.70 | The membrane route is all-to-all but slow; I estimate a growth time above 1,000 units. |
| G7 | A9: no history reaches dominance | 0.85 | Open ports feed a backbone that cannot carry the flow. |
| G8 | A4 ensemble: median distinct winners at least 8 of 16 | 0.75 | The previous study found the site set by noise. Void unless at least half the seeds reach dominance in at least 5 histories. |
| G9 | A4 ensemble: median winner eccentricity at least 0.05 below the all-contact median in at least 5 of 7 | 0.60 | The buried-contact bias found before should persist. Same void rule as G8. |

Scoring is by Brier score over the forecasts that are not void. Misses stand as registered.

## What each outcome would mean

- **G2 and G3 hold, G4 fails.** Opening and a pressure limit do not rescue the cavity at the measured conductance for any tested geometry. The network model then has no route to a single cavity without an unmeasured conductance.
- **G4 holds, G2 and G3 hold.** A cavity needs both the steepest opening law and a 64-fold swelling. That states the requirement in numbers that a resolved contact-opening solve could test.
- **G2 or G3 fails.** The long plateau lets slow transport finish. The published horizon, not the conductance, was then the binding limit, and the timing comparison with embryos needs redoing.
- **G6 fails.** A pressure-dependent pump can coarsen pockets through the cells, with no slit transport. This would connect to the e2 observation, where a small pocket gained water that the larger one did not lose.

## Limits

- The opening law is a constitutive assumption with one measured exponent from a rigid slit. No resolved solve of an opening contact exists in the project.
- P_stall and R∞ are not calibrated, and the water units do not map onto the envelope.
- One envelope and seven histories that share it. Uniform tension only.
- Dominance by the 80% rule can fail while one pocket is plainly the largest. The trapped-water outcome is reported for that reason.

## Build record (2 December 2026, 22:45 EST)

- **Runner:** `benchmarks/blastocyst_contact_opening_shell.py`. **Tests:** `tests/test_blastocyst_contact_opening_shell.py`, 16 passing, synthetic networks only.
- **Build checks on the archived embryos**, both on history 1304 only:
  - Reduction gate: same winner as the published v3 row, share difference 3.6 × 10⁻¹⁰, water budget residual 1.8 × 10⁻¹².
  - Timing of the control A0: 2.3 s (coarse) and 5.0 s (fine). The command prints cost only. I have seen no outcome of any condition.
- **Changes from the first draft**, all made before any outcome:
  - The construction check was restated (bound plus 0.75 R∞). The stall point sits below R∞ by the pocket pressure, about 9–12% for R∞ of 16 and 4, so "within 15%" was too tight to be a fair check.
  - A0 is implemented as m = 0, which fixes every port at the slit value.
- **Details the draft left open:**
  - The numerical gates apply at T = 720. Agreement of the two clocks on whether dominance occurred is reported per row but is not a gate.
  - G8 counts distinct largest pockets at T = 720 over all 16 seeds. G9 uses the median eccentricity of those pockets.
  - `LSODA` receives the same analytic Jacobian as `BDF`. The Jacobian is checked against finite differences in the tests.
  - The run stops if the reduction gate fails in any history, and refuses to start twice.
- **Pins at registration:** this protocol, the runner, the network code, the previous study's runner and summary, the v3 summary and the seven checkpoints.
