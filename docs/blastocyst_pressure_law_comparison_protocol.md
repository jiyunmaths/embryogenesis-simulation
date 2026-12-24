# Does the choice of pocket pressure law decide whether one cavity forms?

**Status: REGISTERED 5 December 2026 by a Claude session, at the user's request ("Yes, register it"). Drafted and built the same evening (build record at the end). Not run; the run needs its own go-ahead. The forecasts P1–P6 below are frozen at the tentative values written in the draft.** Proposed study name: `blastocyst-pressure-law-comparison-v1`.

## Why

Two pressure laws are now in use for the same tissue.

**The old law.** This is `local_pressure` in `archive/study-reviews/2026-12-04-zygote-closed-loop/run.py`, which histories 1311–1315 used from the zygote:

p(v) = 0.25 + 1.5v + A[(v + 0.025)^{−1/3} − 0.025^{−1/3}] + 30·max(Σv − 0.8, 0),

with A = 0.829 (1 + 0.22ρ).

- Small pockets are on the ripening-favourable branch.
- Pockets above v\* ≈ 0.21–0.30 raw units are stabilized by the 1.5v term.
- N equal connected pockets of total water W form a stable state exactly when W/N > v\*. At the simulated W ≈ 0.85, this permits two or three survivors however well they connect.
- See [the saved-trajectory note](../reviews/2026-12-05-claude-saved-trajectory-ripening.md).

**The new law.** This is the continuous shared pressure introduced in `archive/study-reviews/2026-12-05-continuous-hydraulic-wetness`:

P = (1 + 0.22ρ) Λ v/(v + v₀)^{4/3},

with Λ = 41.6 Pa and v₀ the volume of a 5 nm layer over the contact.

- It has no linear compliance term and no envelope term.
- For every pocket that counts as wet, pressure falls with volume, so connected pockets always coarsen towards one.
- It was introduced to remove a numerical instability, and has so far been tested only as a maintenance replay from a state that was already dominant.

No run has compared the two laws from the zygote with everything else held fixed. A cavity formed under the new law could therefore owe its existence to the law choice rather than to anything else in the model. This study asks how much of the outcome the law decides, and which of its terms matter.

## What is fixed

- **Model:** the `zygote-closed-loop` live model, imported unedited and pinned by hash:
  - divisions, signalling, identity-dependent mechanics and native pumping;
  - the native slit exchange;
  - no added films, no persistent-compartment patch, no external donor source, no frozen geometry.
- **Histories:** 1314 and 1315 under the `full` arm, with the registered 10⁻⁴ cue.
- **Clocks:** both established developmental steps, 0.5 (Radau) and 0.25 (BDF), as in the original study.
- **Horizon:** t = 36, the original study's end, as the primary read. The runner accepts an `end` argument; whether t = 48 is feasible will be confirmed at build. If it is, t = 48 is registered as a secondary read before any run.
- **What changes:** only the pressure function. It is swapped in one place, by a patch in my own runner. The same function feeds both water exchange (`hydraulic`) and wall forces on the geometry (`move`), as in the original model. No other parameter changes.

## Arms

| Arm | Pressure function | Tests |
|---|---|---|
| L0 | Old law, unchanged | Reproduction gate: must match the archived `zygote-closed-loop` trajectories |
| L1 | Old law without the 1.5v compliance term | Whether removing the large-pocket stabilization alone gives one cavity |
| L2 | Old law without the envelope term | Whether confinement matters at fixed compliance |
| L3 | New continuous law, with v₀ from each contact's area; converted to model units by dividing by 50 Pa | The law as now used in the replay chain, from the zygote |
| W40 | Old law, envelope threshold 0.8 lowered to 0.4 | Less water during selection (W/2 is below v\* when W is below about 0.42–0.60) |
| W60 | Old law, envelope threshold 0.8 lowered to 0.6 | Intermediate water level |

That gives 6 arms × 2 histories × 2 clocks = **24 runs**. The original study's runs took about 400 s each at the finer step, so the panel should take well under an hour on four workers.

## Readouts

At every 0.5-unit snapshot from t = 18 to the end:

- **Water and pockets:**
  - total water W and the number of wet pockets;
  - the leader's share and volume L = share × W;
  - L relative to that arm's own v\* (computed analytically for L0, L1, L2, W40 and W60; for L3 there is no stabilizing branch above v₀).
- **The coexistence diagnostic:** whether W/N is above that arm's v\*.
- **Connectivity:** wet-pocket merger events after t = 18 and leader changes.
- **Dominance:** the same enclosed pocket holding at least 80% of all water at every snapshot over t = 31–36, the original study's rule. This is the primary outcome.
- **Containment and accounting:** exterior wet crossings, water and salt budget errors, remap losses.
- **Identity:** the 128 endpoint marker labels and daughter-retention outcomes, compared with L0. The law swap is not expected to change fate. A change would mean the pressure law feeds back into identity through mechanics.

## Qualification

- **Reproduction:** L0 must reproduce the archived `zygote-closed-loop` `full` trajectories for 1314 and 1315 at both clocks. If not, stop and report.
- **Accounting:** water and salt budgets closed to the original study's tolerance, and no native slit solver failure.
- **Robustness:** an arm's dominance call counts as robust only if both clocks agree. A disagreement is reported as unresolved, not settled by choosing a clock.
- **Containment:** a run with an exterior wet crossing is reported, and fails the dominance gate.

## Forecasts

These are tentative and will be revised before registration.

| | Forecast | p | Reasoning |
|---|---|---:|---|
| P1 | L3 gives robust dominance (both clocks) in at least one history | 0.40 | The new law never stops coarsening, but 1314's leftovers persist through missing links, which a law change does not fix. 1315 already ends with 4–5 pockets and a leader at 50–60%. |
| P2 | L3 leaves at least four wet pockets in 1314 at both clocks | 0.70 | In 1314 the leftover pockets already sit on the ripening branch under L0 and still persist. |
| P3 | L1 and L3 agree on each run's dominance call in at least 3 of 4 runs | 0.65 | Both remove the large-pocket stabilization. They differ only in small-volume regularization and the envelope term. |
| P4 | L2 (no envelope) ends with more total water and a lower leader share than L0 in both histories at the coarse clock | 0.65 | Without confinement W grows. A larger W/N admits more stable survivors under the old law. |
| P5 | W40 gives robust dominance in at least one history | 0.35 | Lower water puts W/2 below v\*, so two-pocket states become unstable. Connectivity limits still apply. |
| P6 | All 128 endpoint labels and daughter-retention outcomes match L0 in every arm | 0.85 | Earlier work found fates lock before the cavity forms. |

## What each outcome would mean

- **L3 or L1 forms one cavity and L0 does not.** One cavity in this model depends on removing the large-pocket stabilization. Any cavity claim made under the new law then needs independent physical support for dropping the compliance term, such as a measured lumen pressure against volume. Reporting it would mean reporting a constitutive choice, not an emergent result.
- **No arm forms one cavity.** At W ≈ 0.85 in these two histories, the limit is connectivity, not the pressure law. The next target is how pockets link: slit opening, contact turnover, or longer development.
- **W40 forms one cavity and L0 does not.** Selection under a smaller water budget is the route. That matches the synthetic envelope studies and gives a timing prediction that movies can check: coarsening first, inflation second.
- **Labels change in any arm.** The pressure law affects identity through mechanics, and the identity results will need re-checking under whichever law is adopted.

## Limits

- **Two histories, one cue.** This tests the law's influence on two developmental paths, not a population claim.
- **L3 uses the new law without the films, ports or donor source** it was introduced with. That isolates the pressure function, but it is not the full continuous-wetness bundle.
- **The pressure function also drives wall forces,** so geometry differs between arms after t = 18. That is intended: the original model couples them.
- **A cue level of 10⁻⁴ and the native pump are inherited.** Neither is varied here.

## Build notes

- A new runner imports `zygote-closed-loop/run.py` by pinned hash. It replaces `local_pressure` with each arm's function through `unittest.mock.patch`, the same pattern the replay chain uses, and edits no file.
- L3 needs v₀ for each contact. Reuse the `continuous-hydraulic-wetness` definition (A·l²·h_c / water unit with h_c = 5 nm) and check it on one contact against that study's saved values.
- To confirm at build:
  - that L0 reproduces the archive exactly;
  - whether `end = 48` runs past the native schedule without changes;
  - the per-run cost at both clocks.
- Tests: analytic v\* for each old-law arm, the pressure value and slope of each arm on fixed volumes, and the patch reaching both call sites (`hydraulic` and `move`).

## Build record (5 December 2026, about 20:15 EST)

**Code.**
- **Runner:** `benchmarks/blastocyst_pressure_law_comparison.py`.
  - It loads `archive/study-reviews/2026-12-04-zygote-closed-loop/run.py` by path and edits no file.
  - It swaps `local_pressure` with `unittest.mock.patch`. For L3 it also wraps `hydraulic` and `move`, so the new law can read the current contact graph's areas.
- **Tests:** `tests/test_blastocyst_pressure_law_comparison.py`, 9 passing. They cover:
  - my old-law function, which is identical to the archived `local_pressure` on random inputs (checked by executing the archived source text);
  - each arm removing only its own term;
  - analytic v\* as the zero of the slope;
  - the new law's constant against the curvature study's formula, and its peak at 3v₀;
  - the 5 nm layer volume;
  - the dominance rule;
  - scoring on synthetic rows, including unresolved and missing runs;
  - the patch reaching both call sites and being removed afterwards.

**Reproduction gate, run at build.** This is the L0 arm only, to t=36, against archived trajectories whose outcomes were already known:

| History, clock | Snapshots compared | Largest numeric difference | Mismatched fields | Wall time |
|---|---:|---:|---:|---:|
| 1314, 0.5 | all to t=36 | 0.0 | 0 | 184 s |
| 1315, 0.25 | all to t=36 | 0.0 | 0 | 356 s |

My reimplemented old law, applied through the patch, reproduces the archive bit for bit. The registered run repeats this gate for all four history–clock pairs and scores nothing if any fails.

**Changes from the draft, made before any registered outcome:**
- **Horizon.** The runner integrates every run to **t = 48**.
  - The primary window stays t = 31–36. Its readout is identical to a t = 36 run, because the time grid and the dynamics up to 36 do not depend on the end time.
  - A secondary dominance window, t = 43–48, is added. It does not enter any forecast.
  - The model's time grid accepts any end time and divisions stop at 64 cells. I did not run any arm past t = 36, so that I would not see a registered outcome. A run that fails after t = 36 is recorded as unqualified.
- **Original cavity flag.** The model's own `cavity` flag is reported alongside, but it is not scored. It uses the last five units before the end time, so with the end at 48 it refers to t = 43–48.
- **L3 constants.** Λ = 41.608 Pa is taken from the continuous study's `metadata.json` and checked against the curvature formula. v₀ uses the same expression as that study's code (its `run.py`, lines 143–144). I checked it against the formula, not against that study's saved per-contact values, which sit in a pickled object I did not load.
- **P6 scoring.** P6 needs all 20 non-L0 runs qualified. Every other forecast is void if a run it needs is unqualified.

**Cost.** Scaling the gate times to t = 48 gives about 245 s per run at dt 0.5 and about 475 s at dt 0.25. The 24 runs should take about 35–45 minutes on four workers. This depends on load: Codex's `implicit-hydraulic-replay` was running alongside during the build checks.

**What I have seen.** Only the two L0 gate runs to t = 36, which reproduce archived results. No other arm has been run.

**Pins at registration:**
- this protocol and the runner;
- the archived `run.py` and `geometry.py`;
- the demand-driven-cavitation `run.py` it loads;
- `benchmarks/blastocyst_dividing_zygote_cavitation.py` and `embryo/extracellular_amount.py`;
- the four archived `full` branch files used by the gate.
