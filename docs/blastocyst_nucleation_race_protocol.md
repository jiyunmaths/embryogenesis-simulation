# Nucleation race: pump ramp against pocket growth on the live contact network

Claude session, 6 December 2026. Drafted, built, registered and run in one go at the user's go-ahead ("Yes, run it"). Study `blastocyst-nucleation-race-v1`. The registration time and file hashes are in `registration.json` in the output folder.

## Question

[The calibrated nucleation study](blastocyst_calibrated_nucleation_assessment.md) found that the number of contacts that open depends on how deep a sink an opened pocket is, and it assumed the sink forms instantly. Here the pocket's growth is integrated. When the pump ramps up over a realistic time, how many contacts open, how many pockets coexist, and does one come to hold most of the water?

## Model

It runs on the previous study's saved contact networks at t = 17.75 (64 cells, histories 1311–1315). Pressures are relative to the cells.

- **Unopened contact i** (a seed of negligible volume): K_i (Π(t) s_i P₀ − p_i) + Σ_j G_ij (p_j − p_i) = 0.
- **Opened pocket o** with volume v_o: its pressure is P_o = θ_o P₀ (v_seed / v_o)^(1/3), a lens growing at fixed contact angle, and
  dv_o/dt = K_o (Π(t) s_o P₀ − P_o) + Σ_j G_oj (p_j − P_o).
- **Opening and closing.** A contact opens, at the seed volume, when p_i reaches θ_i P₀. A pocket closes when its volume falls back to the seed volume.
- **K, G, s and θ** are as in the previous study: measured membrane permeability, a smooth gap of thickness h along each shared edge, seal × supply, and the 22% identity modulation.
- **Seed.** Radius a₀ = 1 µm at 0.5 mN/m and the module's 35° cap angle: P₀ = 574 Pa and a seed volume of about 1 µm³.
- **Pump.** Π rises linearly from zero to its maximum over the ramp time T and then holds. The maximum is the flux that just holds the measured 2 kPa, so Π_max = 3.5 for this seed.
- **No envelope term.** Pressures relative to the cells are unaffected by a uniform back-pressure, so total water is not capped. A run ends when the pockets hold 10 pL in total (about 4% of embryo volume, the limit of validity for fixed geometry) or 4 hours after the ramp ends.

**Scan.** Gap 5, 10, 20 and 50 nm; ramp time 1 minute, 10 minutes, 1 hour and 4 hours; five histories. Two extra sets on history 1314 only: a tighter integrator tolerance (the gate), and a 0.5 µm seed (P₀ = 1,147 Pa, Π_max = 1.7).

**Recorded:** contacts ever opened, the peak number open at once, closures, and at total volumes of 1, 3 and 10 pL the number open, the leader's share, and the number of pockets above a tenth of the leader.

## Gates

1. **Tolerance.** For history 1314, the runs at relative tolerance 10⁻⁶ and 10⁻⁸ must agree on contacts ever opened, peak open and end reason in at least 15 of the 16 configurations. Otherwise nothing is scored.
2. **A run is valid** if it ends by volume, by time, with no opening, or with all pockets closed. Integrator failures and the 6,000-event limit are invalid. A history counts only if all 16 of its primary runs are valid, and scoring needs at least four histories.

## Forecasts

Primary seed, ramp time 1 hour unless stated.

| | Statement | p |
|---|---|---:|
| D1 | 50 nm gap: at most 5 contacts ever open, every history | 0.70 |
| D2 | 5 nm gap: at least half the contacts open, every history | 0.40 |
| D3 | Contacts ever opened never increases as the gap widens, every history | 0.80 |
| D4 | 50 nm gap: a 1-minute ramp opens at least twice as many contacts as a 4-hour ramp, in at least four histories | 0.50 |
| D5 | 50 nm gap: the leader holds at least 80% when the total reaches 3 pL, every history | 0.60 |
| D6 | 10 nm gap: at least 20 pockets are open at once at the peak, every history | 0.60 |
| D7 | 10 nm gap: at least one pocket closes before the end, in at least four histories | 0.50 |

Reasons:
- **D1, D5:** at 50 nm a new pocket can draw on the whole network, roughly 100 µm³/s, so its pressure falls tenfold within seconds. Ramps of minutes to hours are slow against that, which is the instant-sink limit of the previous study.
- **D2:** at 5 nm pockets grow only through their own membranes, but once about a hundred are open they reach 10 pL in roughly a quarter of an hour, before the ramp has passed Π ≈ 1.5. The quasi-static count at that level was about 45%.
- **D4:** a 1-minute ramp is comparable to the growth time, so I am unsure.
- **D6, D7:** at 10 nm coupling and membrane conductance are comparable, so many pockets should coexist and exchange water. Whether small ones drain fully is uncertain.

## What each outcome would mean

- **Few openings at 50 nm at every ramp time:** hydraulic lateral inhibition is robust to the pump's timing, and the conflict with hundreds of observed microlumens has to be resolved by a thinner effective gap or many seeds per contact.
- **Counts rise sharply for fast ramps:** pump timing is a control parameter, and the microlumen count measures it.
- **Many pockets with closures at intermediate gaps:** nucleation followed by coarsening, the published sequence, appears in this model without extra rules.

## Limits

- **Fixed geometry and one-way inputs,** from the archived model at t = 17.75.
- **One seed per contact, one seed radius.**
- **The lens law is used at all volumes,** although a pocket larger than about 1 pL would span its whole contact.
- **Closure has no hysteresis,** and no merging of pockets.
- **The supply field** drives the outer preference, as before.
- No rescue: the study runs once.

## Build record (6 December 2026)

- **Runner:** `benchmarks/blastocyst_nucleation_race.py`. **Tests:** `tests/test_blastocyst_nucleation_race.py`, 6 tests: seed geometry; uncoupled opening times equal to the analytic ramp times; one isolated pocket against direct quadrature; strong coupling inhibits and conserves water; a small pocket drains into a large one and closes; job list, gate and scoring.
- **Loop check:** one configuration outside the registered grid (history 1313 at t = 12, 30 nm gap, 5-minute ramp) ran end to end in under a second. It prints timing only and I looked at no outcome.
- **Not exercised before the run:** the registered configurations, including the 5 nm gap with hundreds of openings.
