# Nucleation race: assessment

Claude session, 6 December 2026. Assessment of `blastocyst-nucleation-race-v1`. It was registered at 14:01:12 EST and run once, finishing at 14:01:57, with 112 integrations on eight low-priority workers. [Protocol](blastocyst_nucleation_race_protocol.md) · [Runner](../benchmarks/blastocyst_nucleation_race.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-nucleation-race-v1/` (`summary.json`, `verification.json`, `runs.json`).

## Result in brief

**With pocket growth integrated, the number of pockets is set by a race between the pump's ramp and drainage through the gap. With a 50 nm gap and a ramp of an hour or more, one contact opens and holds all the water from the start.**

- **Wide gap, slow ramp: one cavity, no coarsening.** At 50 nm with a 4-hour ramp exactly one contact opens in every history. With a 1-hour ramp one to three open and one remains by 1 pL.
- **Wide gap, fast ramp: nucleation, then coarsening.** At 50 nm with a 1-minute ramp, 35–45 contacts open and all but two or three close again before the total reaches 10 pL.
- **Narrow gap: hundreds of pockets and no dominance.** At 5 nm, 120–305 contacts open and the leader never holds more than 5%.
- **In between, tens of pockets coexist** with partial coarsening: at 10–20 nm the leader holds 1–32% at 10 pL.
- **All seven forecast statements came true** (Brier 0.187).

This is a reduced model on fixed geometry. It shows a mechanism that selects one site; it does not show a blastocoel forming in the live model.

## Qualification

- **Tolerance gate:** passed, 16 of 16. The 10⁻⁶ and 10⁻⁸ runs of history 1314 agree on contacts ever opened, peak open and end reason in every configuration.
- **Runs:** 111 of 112 ended at the 10 pL limit. None errored and none hit the event limit. The longest took 12 seconds.
- **One defective run.** History 1311, 5 nm gap, 4-hour ramp ran to the time limit and ended with 1,210 pL, having missed all three volume stops. **Diagnosed afterwards (post hoc):** a newly opened seed's own volume carried the total from 999 to 1,001 µm³ between two integration intervals, so the volume event never saw a sign change and the later marks were never armed. It is a flaw in my runner's stop logic, it needs the total to sit within one seed volume of a mark at an opening, and it happened in this one run. The pinned runner is unchanged; the successor study checks the marks at every restart. It counts as valid under the registered rule, enters no forecast, and I exclude it from the ranges below.
- **Independent re-integration** (`reviews/2026-12-06-claude-nucleation-race-verify.py`, written before the run finished): a separate dense implementation with a different integrator, in volumes rather than log-volumes. For histories 1314 and 1311 at the 1-hour ramp and all four gaps, it matches the runner exactly on contacts ever opened, peak open and closures, and on the leader's share at 3 pL to six digits (8 of 8).

## Forecasts

| | Statement | p | Outcome |
|---|---|---:|---|
| D1 | 50 nm, 1-hour ramp: at most 5 contacts ever open, every history | 0.70 | **Yes** (1–3) |
| D2 | 5 nm, 1-hour ramp: at least half the contacts open, every history | 0.40 | **Yes** (194–214 of 299–309) |
| D3 | Contacts ever opened never increases as the gap widens | 0.80 | **Yes** |
| D4 | 50 nm: a 1-minute ramp opens at least twice as many as a 4-hour ramp, in at least four histories | 0.50 | **Yes** (35–45 against 1) |
| D5 | 50 nm, 1-hour ramp: leader at least 80% at 3 pL, every history | 0.60 | **Yes** (100%) |
| D6 | 10 nm, 1-hour ramp: at least 20 open at once at the peak, every history | 0.60 | **Yes** (56–63) |
| D7 | 10 nm, 1-hour ramp: at least one closure, in at least four histories | 0.50 | **Yes** (22–27 closures in all five) |

I gave D2 only 40%, expecting the 10 pL limit to arrive before half the contacts had opened. It arrived at Π ≈ 1.7, slightly later than I estimated.

## Contacts ever opened, and pockets left at 10 pL

Ranges over the five histories (about 305 contacts each), 1 µm seed.

| Gap | 1-minute ramp | 10-minute ramp | 1-hour ramp | 4-hour ramp |
|---|---|---|---|---|
| 5 nm | 294–305 opened; 286–293 left | 276–290; 273–284 | 194–214; 185–203 | 120–127; 111–116 |
| 10 nm | 209–226; 164–178 | 137–147; 117–126 | 74–81; 56–63 | 33–44; 27–34 |
| 20 nm | 66–84; 26–32 | 46–58; 23–27 | 17–25; 10–12 | 7–9; 6–7 |
| 50 nm | 35–45; 2–3 | 5–12; 2–3 | 1–3; 1 | 1; 1 |

Leader's share of the water at 10 pL:

| Gap | 1-minute ramp | 10-minute ramp | 1-hour ramp | 4-hour ramp |
|---|---|---|---|---|
| 5 nm | 1% | 1% | 2% | 3–4% |
| 10 nm | 1–2% | 2% | 4–5% | 7–8% |
| 20 nm | 5–6% | 8–9% | 14–18% | 22–32% |
| 50 nm | 38–54% | 57–71% | 100% | 100% |

- **Both axes matter.** Widening the gap or slowing the ramp each reduce the count, and they trade against each other.
- **Closures are common at wide gaps and fast ramps.** At 50 nm with a 1-minute ramp, 35–45 pockets close. That is coarsening, and it comes from the same equations with no extra rule.
- **The five histories agree closely** in every cell of the table.
- **Smaller seeds open fewer contacts.** With 0.5 µm seeds (history 1314 only), the pump's maximum is only 1.7 times the opening pressure. At 50 nm exactly one contact opens at every ramp time.

## Timing and growth rate

- **The 10 pL limit is reached in 4 minutes to 90 minutes,** during the ramp for the two slower ramps.
- **Growth from 3 to 10 pL at 50 nm** runs at about 0.8 pL/min with a 1-hour ramp and 0.6 pL/min with a 4-hour ramp. The e2 movie pair grew at 0.33–0.43 pL/min. The agreement in order of magnitude is not a fit, but the pump was sized only to hold 2 kPa, and nothing was tuned to growth.

## Where the cavity starts

- **The first contact to open is between two outer cells in every run,** at 0.81–0.93 of the radius. With one pocket, that is where the cavity is.
- **This is the supply field's doing** and it is the wrong place: the blastocoel forms between outer and inner cells, at 0.67–0.77 of the radius in the movies.
- **The site is determined, not spontaneous.** It is the contact with the best combination of pump drive and threshold, given the network. That makes it reproducible, unlike the cavity path after t = 18 in the full model, but it also means the selection is only as good as the pump and threshold fields.

## What this means

- **A single cavity can be selected at nucleation, by hydraulic lateral inhibition.** The first pocket to open drains the gap network faster than the pump can raise its pressure, so no second contact reaches its threshold. No coarsening, long-range links or special water budget is needed. This is the first route to one cavity in this project that does not rest on a scaffold, within the limits below.
- **The published sequence also appears.** Many microlumens followed by coarsening is the fast-ramp or thinner-gap corner of the same model.
- **Two measurable quantities decide the regime:** the gap's conductance relative to the membrane's, and how fast pumping turns on. A microlumen count from the Dumortier data would place the embryo on this map.
- **Location is the open problem.** Selection works; the selected site is set by a pump field I do not trust.

## Limits

- **Fixed geometry.** Cells do not move, and the contact network is the archived model's at t = 17.75.
- **The lens law is used at all sizes.** A pocket above about 1 pL would span its whole contact, and the single 10 pL pocket here is larger than any contact. Results at 1 pL are within the law's range; results at 10 pL are not.
- **One seed per contact, one seed radius.** A spread in seed sizes would change which contact opens first and could let several open together.
- **Smooth, open gap.** Its conductance is the least certain input and the one the result depends on most.
- **No closure hysteresis and no merging.**
- **The pump's size** rests on generic capacity estimates, and the supply field has no independent support.
- **One run missed its volume stops,** as described under qualification.

## Next

1. **Replace the supply field with a pump gate that has support** (basolateral polarity, or outer against inner position), and check whether the selected site moves to an outer–inner contact.
2. **Put the mechanism into the live module** as the water-only hydraulic state with lens-law opening, so geometry responds and the cavity can grow past 1 pL.
3. **Get a microlumen count and the gap's effective conductance from data,** to place the embryo on the gap-by-ramp map. The Dumortier paper is the first source.
4. **Add a spread of seed sizes** and test whether single-site selection survives it.
