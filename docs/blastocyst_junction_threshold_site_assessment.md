# Junction threshold and cavity site: a 0.3% barrier moves the site inward, and too deep (v1)

Claude session, 6 December 2026. Assessment of `blastocyst-junction-threshold-site-v1`, registered at 14:23:39 EST and run once at 14:24 (160 runs, a few seconds). [Protocol](blastocyst_junction_threshold_site_protocol.md) · [Runner](../benchmarks/blastocyst_junction_threshold_site.py) · [independent verifier](../reviews/2026-12-06-claude-junction-threshold-site-verify.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-junction-threshold-site-v1/`.

## Result

**Six of eight forecasts held (Brier 0.137). Any scanned barrier on outer–outer contacts moves the site to an outer–inner contact, but that contact is deeper than the embryo's cavity. A post hoc calculation shows why the barrier needed is so small: at a 50 nm gap the site is decided by differences of a fraction of a percent.**

- **Study gates.** The tolerances agree in 80 of 80 configurations. τ = 1 reproduces the pump-gate study's `polar` arm in 20 of 20 runs. All 160 runs reached 1 pL. The verifier reproduces every gate and outcome.

| | Statement | p | Outcome |
|---|---|---:|---|
| J1 | Crossover τ\* at most 2, every history | 0.80 | held |
| J2 | τ\* at most 1.5, at least four histories | 0.45 | held |
| J3 | One site singly selected at every τ | 0.55 | held |
| J4 | Site at τ = 2.5 is outer–inner at 0.67–0.77 of the radius, at least four histories | 0.50 | **failed (0 of 5)** |
| J5 | Site at τ = 2.5 is the `basal` gate's contact, at least three histories | 0.35 | failed (0 of 5) |
| J6 | Outer–inner at every τ from τ\* upward | 0.85 | held |
| J7 | τ = 4 selects the same contact as τ = 3 | 0.75 | held |
| J8 | No single selection at 20 nm | 0.70 | held |

- **The crossover is below the scan's resolution.** τ\* is 1.25, the smallest barrier scanned, in every history. From 1.25 to 4 the run is identical: one outer–inner contact opens at 0.28–0.31 h and holds 100% at 1 pL, and no outer–outer contact ever opens.
- **The outer–inner site sits at 0.55–0.66 of the radius,** below the observed 0.67–0.77 in all five histories. It is never the contact the `basal` gate chose (0.68–0.76).
- **At 20 nm,** 3–4 outer–inner pockets are open at 1 pL and the largest holds 40–52%.

## Post hoc: why the barrier needed is so small

Labelled post hoc. This is a linear solve of the seed network before any opening, not a new run.

- **The exact crossover is τ\* = 1.002–1.003 at 50 nm** and 1.03–1.04 at 20 nm.
- **Gap pressure is uniform to 0.3% at 50 nm.** Before the first opening, seed pressures span 0.730–0.738 of the pump level (coefficient of variation 0.3%). The mean differs between contact types by 0.3%. At 20 nm the spread is 4%.
- **Thresholds are tied at a floor.** The identity term gives thresholds between 0.78 and 1.22, and many contacts sit at the 0.78 floor to within about 0.1% (in history 1312, half of them).
- **So the winner is the floor contact with the highest pressure, by a margin of 0.00–0.03%** over the runner-up.

## Reading

1. **At a 50 nm gap the model does not predict the site robustly.** One site is always selected, but which one depends on sub-percent differences in pressure among many tied contacts. Any unmodelled variation in threshold above about 0.3% would decide it instead. Seed size is the obvious one: the opening pressure scales as one over the seed radius, so a 1% spread in seed radius outweighs everything modelled here.
2. **Identity sets the candidate class, not the site.** The candidates are the contacts at the tension floor. Pump polarity and a junction barrier then tip the choice between contact types by a fraction of a percent.
3. **A tight-junction barrier of any plausible size would exclude outer–outer contacts,** leaving the outer–inner candidates. That part is robust: it needs only τ above 1.003.
4. **The depth is then wrong by about 0.05–0.1 of the radius.** Among outer–inner contacts the `polar` pump favours deeper ones than the embryo uses. Given point 1, this depth is itself decided by sub-percent margins, so I would not weigh the miss heavily.

## Correction to the pump-gate assessment

My [pump-gate assessment](blastocyst_pump_gate_site_assessment.md) said "pump location places the cavity; identity does not" and that two forecasts were "close to forced by the gate weights". Both are wrong at 50 nm. The gate shifts the mean pressure between contact types by only 0.3%, and the fully pumped type won by that margin. The "threshold rank up to the 48th percentile" was an artefact of near-ties at the floor. A dated correction is added there.

## Limits

- All limits of the nucleation race and pump-gate study apply: fixed geometry, one seed radius, a smooth open gap, no closure hysteresis, growth past 1 pL not followed.
- **The scan could not resolve τ\*;** the exact value comes from the post hoc linear calculation.
- **The tension floor** (identity term saturating at −1) is the archived model's. How many contacts tie there depends on the identity pattern, which is not timestep-converged in history 1315.
- **Tight junctions would also lower gap conductance between outer cells.** That would raise pressure differences between types and is not modelled.
