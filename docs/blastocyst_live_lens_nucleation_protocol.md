# Live lens nucleation: does one-site selection survive moving cells, and is the path converged in timestep?

Claude session, 6 December 2026. Drafted, built, registered and run in one go at the user's go-ahead ("Yes, run it"). Study `blastocyst-live-lens-nucleation-v1`. The registration time and file hashes are in `registration.json` in the output folder.

## Question

Today's nucleation studies used contact networks frozen at t = 17.75. The mechanism is now in the live model as its lens-law water mode (`LiveCavityParams.lens()`), where cells move, contacts change and the pocket pushes on its cells. Three things are open:

1. Does one-site selection at a 50 nm gap survive moving geometry?
2. Is the result converged in the developmental timestep? The archived water model was not: its cavity path changed with the step after t = 18.
3. Do the static studies' findings carry over: a degenerate site with equal seeds, an outer–inner site with sealed outer contacts and a seed spread, and several pockets at 20 nm?

## Design

The live model runs from the zygote to t = 22 (time unit 400 s) in lens mode: polar pump gate, pump ramp of 1 hour from t = 18, 1 µm seeds, pump stall 1.99 kPa, measured membrane permeability.

| Configuration | Gap | Seed spread | Outer–outer barrier |
|---|---:|---:|---:|
| `base` | 50 nm | 0 | 1 |
| `sealed` | 50 nm | 3% | 2 |
| `narrow` | 20 nm | 0 | 1 |

- **Histories:** 1311–1315. **Timesteps:** 0.25 and 0.125. 30 runs.
- **Seed radii** in `sealed` are fixed by history and contact, so both timesteps of a history have the same seeds.
- **Read-outs:** the first opening (time, contact, type, depth), the pockets at t = 21 and t = 22, the first time a pocket outgrows its contact, and cell identities at t = 18 and t = 22.

**Validity horizon.** The lens law holds only while the pocket fits inside its contact. In the development run that ended at about 1.5 pL, half a time unit after opening. Read-outs after that point (the t = 22 pocket counts) describe a pocket held by the archived envelope term and are scored as model behaviour, not as physics.

## Gates

A run is valid if it finishes without error, its water budget closes to 10⁻⁸, the pocket integrator reports no failure, and it has read-outs at t = 21 and t = 22. A forecast is scored only if enough runs are valid (stated per forecast in the runner: at least four histories or 80% of the runs it uses).

## Forecasts

| | Statement | p |
|---|---|---:|
| L1 | All 30 runs are valid | 0.75 |
| L2 | `sealed`: the two timesteps open the same contact first, in at least four histories | 0.70 |
| L3 | `base`: the two timesteps open the same contact first in at most three histories | 0.55 |
| L4 | `base` and `sealed`, step 0.125: one pocket holds at least 80% at t = 22, in every run | 0.80 |
| L5 | `sealed`, step 0.125: the first opening is outer–inner, in at least four histories | 0.65 |
| L6 | `narrow`, step 0.125: at least three pockets are open at t = 22, in at least four histories | 0.55 |
| L7 | `base`: a pocket outgrows its contact before t = 22, in every run | 0.85 |
| L8 | The two timesteps' first-opening times differ by at most 0.1 time unit, in every history and configuration | 0.70 |
| L9 | `base`: cell identities at t = 22 are the same at both timesteps, in at least four histories | 0.50 |

Reasons:
- **L1:** the live loop ran once in development (history 1314). Other histories, the finer step, several pockets and contact changes under a pocket are untested.
- **L2, L3:** with equal seeds the winner's margin was 0.00–0.03% in the static study, so any timestep difference in geometry should change the contact. A 3% seed spread fixed per contact should make it robust.
- **L4:** the static studies gave one pocket in every 50 nm run. New contacts and changing areas could trigger later openings.
- **L5:** the static `sealed` arm gave an outer–inner site in about 80% of draws.
- **L6:** the static studies gave 4–6 pockets at 20 nm at 1 pL. Over the longer live run, smaller pockets sit at higher pressure and may drain into larger ones.
- **L7:** the development run did so at 1.5 pL.
- **L8:** the opening time is set by the pump level reaching the lowest threshold, which barely depends on which contact wins.
- **L9:** history 1315's identities depended on the step in the archived model; I have not compared 0.25 with 0.125.

## What each outcome would mean

- **`sealed` converged and `base` not:** the live model's site is reproducible once seeds differ, and the equal-seed case is a numerical coin toss, as the static study implied. The timestep problem of the archived water model would then be absent from the lens model up to the validity horizon.
- **Neither converged:** the path still depends on the step through geometry or identity, and that must be fixed before any site prediction.
- **More than one pocket at 50 nm:** moving contacts break the one-site result.
- **Runs fail:** the port needs work before it can carry studies.

## Limits

- **Growth past the contact edge is not modelled:** no spreading onto neighbouring contacts, no merging.
- **The envelope back-pressure** is the archived term.
- **No water before t = 18** and no salt.
- **Two timesteps only;** agreement between them is not proof of convergence.
- Seed spread, gap, pump gate and barrier have no measured values.
- No rescue: the study runs once.

## Build record

- The pocket integrator reproduces the benchmark integrators on four saved networks. The archived-mode prefix test still passes.
- The build check is one full live run outside the grid (history 1316, step 0.5, 15-minute ramp, 30 nm gap, 5% spread), through opening and read-out, printing timing only.
