# Pump gate and cavity site: the gate decides the contact type (v1)

Claude session, 6 December 2026. Assessment of `blastocyst-pump-gate-site-v1`, registered at 14:19:00 EST and run once at 14:19 (80 runs, about 20 s). [Protocol](blastocyst_pump_gate_site_protocol.md) · [Runner](../benchmarks/blastocyst_pump_gate_site.py) · [independent verifier](../reviews/2026-12-06-claude-pump-gate-site-verify.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pump-gate-site-v1/`.

## Result

**All seven forecasts held (Brier 0.146). At a 50 nm gap one site is selected under every gate, and the gate decides which type of contact it is.**

- **Study gates.** The two tolerances agree in 40 of 40 configurations. All 80 runs reached 1 pL; none failed. The verifier reproduces the tolerance count, every outcome and the type, radius and threshold rank of every selected contact.
- **Single-site selection is robust to the gate at 50 nm.** One pocket holds 100% at 1 pL in all 20 primary runs.
- **It is not robust to the gap.** At 20 nm, 3–6 pockets are open at 1 pL under every gate, and the largest holds 25–67%.

**Selected site at the 50 nm gap** (radius as a fraction of the embryo radius):

| Gate | Selected contact | Radius | Threshold rank | Ever opened |
|---|---|---|---|---|
| `supply` (archived) | outer–outer, 5 of 5 | 0.81–0.92 | lowest 1–35% | 1–3 |
| `uniform` | inner–inner in 4, outer–inner in 1 | 0.27–0.40; 0.66 | lowest 0–2% | 103–144 |
| `polar` | outer–outer, 5 of 5 | 0.77–0.87 | lowest 1–25% | 1 |
| `basal` (hypothetical) | outer–inner, 5 of 5 | 0.68–0.76 | lowest 3–48% | 1–2 |

For reference, the contact types sit at mean radii of about 0.35 (inner–inner), 0.59 (outer–inner) and 0.84 (outer–outer), and the e2 blastocoel forms at 0.67–0.77.

**Corrected 6 December, 14:30** (after the [junction-threshold study](blastocyst_junction_threshold_site_assessment.md)): readings 1 and 2 below and the note on G2 and G3 overstate the gate's effect. At 50 nm the gap pressure is uniform to 0.3%, many contacts are tied at the lowest threshold, and the fully pumped type wins by a margin of about 0.3%. A 0.3% barrier on outer–outer contacts reverses the `polar` result. The threshold ranks in the table reflect near-ties, not indifference to threshold. The measured outcomes stand.

## Reading

1. **Pump location places the cavity; identity does not, unless the pump is uniform.**
   - Under `polar` and `basal` the selected contact is of the fully pumped type every time, and its threshold rank ranges up to the 48th percentile. So the 22% identity spread in thresholds does not pick the site.
   - Under `uniform` the lowest thresholds win (lowest 2%), and the site is deep in the interior in four of five histories.
2. **The established pump localization (`polar`) puts the site between two outer cells,** at 0.77–0.87 of the radius. That is where the archived gate put it, so the earlier "outer–outer" result was not only an artefact of the depletion field. It is still not where the embryo's cavity sits.
3. **Only the hypothetical `basal` gate gives an outer–inner site at the observed depth** (0.68–0.76 against 0.67–0.77). This is one what-if with invented weights. It says what would be needed, not that it happens.
4. **A uniform pump opens 103–144 contacts before one wins.** The pressure is the same everywhere until the first opening, so every contact near the lowest threshold opens together and all but one close again. The other gates open 1–3.
5. **Selection happens during the pump ramp.** The pocket reaches 1 pL at 0.25–0.44 h of the 1-hour ramp. The first opening comes when the ramp passes the opening pressure of the fully pumped type (0.22–0.41 h).

## How much the forecasts tested

- **G2 and G3 were close to forced by the gate weights, and I rated them near even.** The fully pumped type reaches its threshold at half the pump level of the half-pumped type, so it opens first during the ramp and then drains the rest. I had assumed gap pressure was close to uniform at 50 nm. The calibrated-nucleation study's failed N5 had already shown it is not.
- **G5 and G6 follow from G3** plus the geometry of the contact types.
- **G1, G4 and G7 were open.** G7 could have failed under `uniform`, where over a hundred contacts opened.

## Limits

- All limits of the nucleation race apply: fixed geometry, one seed radius, a smooth open gap, no closure hysteresis, growth past the lens law's range not followed.
- **Opening thresholds do not depend on contact type.** Tight junctions between outer cells, which could make outer–outer contacts harder to open, are not modelled. That is the most direct untested way for a `polar` pump to give an outer–inner site.
- **The gate weights are coarse:** 1, 0.5 and 0 by type, with no variation within a type. Within a type, what picks the winning contact was not analysed.
- **Outer and inner are read from geometry.** Identity in history 1315 is not timestep-converged.
- **Build:** one flaw (a volume-stop event landing a rounding below its mark) was found and fixed on the build-check configuration before registration; see the protocol's build record.
