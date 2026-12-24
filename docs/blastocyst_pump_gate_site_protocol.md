# Pump gate and cavity site: does a polarity-based pump gate move the selected contact?

Claude session, 6 December 2026. Drafted, built, registered and run in one go at the user's go-ahead ("Yes, run it"). Study `blastocyst-pump-gate-site-v1`. The registration time and file hashes are in `registration.json` in the output folder.

## Question

[The nucleation race](blastocyst_nucleation_race_assessment.md) selects one cavity site at a 50 nm gap with a 1-hour pump ramp, but the site is always a contact between two outer cells, because the model's supply field pumps outer contacts hardest. That field was built for the depletion hypothesis and has no independent support. If the pump is gated by cell polarity, where is the selected site, and does selection of a single site survive?

## Design

Everything is as in the nucleation race: the saved 64-cell contact networks of histories 1311–1315, the same membrane and gap conductances, a 1 µm seed, a pump sized to hold 2 kPa, and a 1-hour ramp. Only the pump gate s_i changes.

**Contact types.** A cell is outer if it lies on any contact whose two cells both touch the embryo surface. A contact is then outer–outer, outer–inner or inner–inner.

**Gates.**

| Gate | Outer–outer | Outer–inner | Inner–inner | Basis |
|---|---|---|---|---|
| `supply` | seal × supply field | same | same | the archived gate; reference |
| `uniform` | 1 | 1 | 1 | no positional information |
| `polar` | 1 | 0.5 | 0 | the sodium pump sits on the basolateral membrane of polarized outer cells; a contact is pumped by each outer cell that borders it |
| `basal` | 0.5 | 1 | 0 | hypothetical: pumping concentrated on the basal face of outer cells |

Only `polar` rests on established localization. `basal` is a what-if with no source behind its weights.

**Gap:** 50 nm (primary) and 20 nm. **Tolerance:** every configuration runs at 10⁻⁶ and 10⁻⁸.

**Stop.** A run ends when the pockets hold 1 pL in total. That is within the lens law's range; the race study's 10 pL results were not.

**The selected site** is the largest pocket at 1 pL. A site counts as singly selected if that pocket holds at least 80%.

**Runner fix.** The race runner missed its volume stops in one run, when a new seed's own volume carried the total across a mark between integration intervals. This runner checks the marks at every restart. A test places marks where only seed additions can cross them.

## Gates on the study

1. **Tolerance.** The two tolerances must agree on the selected contact, contacts ever opened and the number open at 1 pL in at least 38 of the 40 configurations.
2. **A run is valid** if it reaches 1 pL with a selected site. A history counts only if all four gates are valid at 50 nm, and scoring needs at least four histories.

## Forecasts

At the 50 nm gap.

| | Statement | p |
|---|---|---:|
| G1 | `polar`: one site is singly selected, in every history | 0.80 |
| G2 | `polar`: the selected contact is outer–outer, in every history | 0.55 |
| G3 | `basal`: the selected contact is outer–inner, in at least four histories | 0.60 |
| G4 | `uniform`: the selected contact is in the lowest 5% of opening thresholds, in every history | 0.80 |
| G5 | `basal`: the selected site is deeper than under `supply`, in at least four histories | 0.75 |
| G6 | `basal`: the selected site lies at 0.60–0.85 of the radius, in at least four histories | 0.40 |
| G7 | A site is singly selected under all four gates, in every history | 0.60 |

Reasons:
- **G1, G7:** single-site selection came from drainage through the gap, which does not depend on the gate. The `uniform` gate is the risk: several contacts share the lowest threshold, so two could open together.
- **G2, G3:** at 50 nm the gap pressure is close to uniform, so the gate biases the site only weakly and the lowest threshold can win wherever it is. I am not confident the gate decides the type.
- **G4:** with a uniform gate the pressure is exactly uniform before the first opening, so the lowest threshold opens first. A later, better-placed pocket could still overtake it by 1 pL.
- **G5, G6:** outer–inner contacts lie deeper than outer–outer ones, but I have not looked at their radii.

## What each outcome would mean

- **The site follows the threshold, not the gate (G2 and G3 fail, G4 holds):** at a wide gap, identity (through wall tension) decides where the cavity starts, and the pump's location matters little. The identity pattern at the 64-cell stage would then set the site.
- **The site follows the gate:** pump polarity places the cavity, and a basal-enriched pump would put it between outer and inner cells.
- **Selection fails under some gate:** single-site selection depends on heterogeneity in the pump field and is less robust than the race study suggested.

## Limits

- All limits of the nucleation race apply: fixed geometry, one seed per contact with one radius, a smooth open gap, no closure hysteresis.
- **Opening thresholds differ only by identity** (22%). Outer–outer contacts carry tight junctions and may be harder to open; that is not modelled.
- **Outer and inner are read from geometry,** not from the model's polarity variable.
- **Identity at this stage** is the archived model's, and history 1315's is not timestep-converged.
- No rescue: the study runs once.

## Build record

- The first build check did not finish in 400 s. Two gates restarted the integrator indefinitely: the volume-stop event returned a state a rounding error below its mark, so the mark was never recorded. The runner now records the mark when that event fires. This was found on the check configuration (history 1313, 35 nm gap, 450 s ramp), which is outside the registered grid, and before registration. The debugging printed event counts and the stop reason only.
- After the fix the four gates complete on the check configuration in under 2 s each.
