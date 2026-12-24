# Shell-law cavity: assessment

Claude session, 7 December 2026. Study `blastocyst-shell-cavity-v1`, registered 07:41:23 EST, run once. [Protocol](blastocyst_shell_cavity_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-shell-cavity-v1/` (`summary.json`, `verification.txt`, `runs/`).

## Result

**12 of 12 forecasts held, Brier 0.126.** All 30 runs passed the gates. The independent verifier reproduces every outcome.

With the shell envelope law, every run forms one cavity that grows to 91–107 pL by t = 30 at 443–493 Pa. In nine of ten histories, including all five never run before, it lies to one side with 4–6 µm of tissue over it and 25–28 µm opposite. Results are stable from step 0.125 to 0.0625.

| | Statement | p | Outcome |
|---|---|---|---|
| S1 | One body in every `main` run | 0.80 | held (15 of 15) |
| S2 | All 30 runs pass the gates | 0.65 | held |
| S3 | Water at steps 0.125 and 0.0625 within 5% | 0.60 | held (largest difference 3.1%, history 1315) |
| S4 | 80–130 pL in all `main` runs | 0.75 | held (94.3–107.5 pL) |
| S5 | Same first contact at the two finer steps in ≥ 4 of 5 | 0.55 | held (5 of 5) |
| S6 | To one side at step 0.0625 in ≥ 4 of 5 | 0.60 | held (4 of 5; 1311 is the exception) |
| S7 | Inner cells opposite the cavity in all `main` runs | 0.80 | held (cosine −0.97 to −1.00); near-forced, as declared |
| S8 | `fresh`: one body in all five | 0.75 | held |
| S9 | `fresh`: to one side in ≥ 4 of 5 | 0.55 | held (5 of 5) |
| S10 | `open`: one body and water within 5% of `main` | 0.65 | held (within 0.2%) |
| S11 | `tension05`: same contact, `main` water 0–8% higher | 0.70 | held (3.2–3.8%) |
| S12 | 1311 near-side tissue above 8 µm at all steps | 0.50 | held (10.7, 8.3, 9.9 µm) |

## What the runs show

- **One cavity, no second opening.** Every run has exactly one opening, one promotion by size (0.01–0.64 pL) and no closure, merge or failed promotion.
- **Size is nearly the same everywhere.** At t = 25 the cavity holds 33–40 pL and at t = 30 about 100 pL, so it fills at roughly 110 pL per hour over that interval. The pump is far from stalled (pressure under 500 Pa against a 1,990 Pa stall), so size at a given time is set by the filling rate and the opening time, not by the history. This rate has not been compared with embryos.
- **Placement.** Near-side tissue is 4.0–5.9 µm in every history except 1311 (8.3–10.7 µm). 1311 is the only history whose opening contact lies between two inner cells; the nine others opened on outer–inner (6) or outer–outer (3) contacts.
- **Enclosure rule.** With the rule off, three histories are identical to the last digit and two differ by under 0.2% in water. In 1313 the body touched the surface (area up to 0.084) and returned inside.
- **Wall tension.** At 0.5 mN/m the same contact opens 0.8 time units later and the cavity is 3–4% smaller, with placement within 0.3 µm.

## Limits

- **Forecasts were under-confident and partly exposed.** The five `main` runs at step 0.25 repeat runs seen before registration, and the "to one side" thresholds were set on them. The blind parts are the finer steps and the `fresh` arm.
- **The opening site is not fully step-independent.** In 1315 the contact that opens at step 0.25 (outer–outer) differs from the one at the two finer steps (outer–inner); S5 compared only the finer two. In 1314 the same contact is classed outer–inner at 0.125 and outer–outer at 0.0625, the inner or outer instability already known.
- **Envelope constants are unverified** (0.4 mN/m resting tension, 40 mN/m modulus, from memory). Size and pressure depend on them.
- **The cavity stays inside by assumption**: its face tension against the outside is 2.6 times a cell's.
- **The mechanics does not stiffen the outer surface with stretch**, although the fluid model's envelope does.
- A scipy BDF warning ("invalid value encountered in subtract") appeared in the run log; no run reported a solver failure and every ledger closed to under 10⁻⁶ of the water moved.
- Identity class counts at t = 30 differ between arms of the same history (for example 37:16:11 at 0.34 mN/m against 35:19:10 at 0.5 in 1311). This is the subject of `blastocyst-cavity-identity-v1`.
