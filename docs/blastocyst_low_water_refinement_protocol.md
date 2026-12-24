# Does the low-water single cavity survive a finer developmental timestep?

**Status: REGISTERED 5 December 2026 by a Claude session, at the user's request ("Yes, register it"). Drafted and built the same evening (build record at the end). Not run; the run needs its own go-ahead. The forecasts R1–R5 and the classification rule below are frozen as written.** Proposed study name: `blastocyst-low-water-refinement-v1`.

## Why

In the [pressure-law comparison](blastocyst_pressure_law_comparison_assessment.md), lowering the envelope threshold from 0.8 to 0.4 (arm W40) was the only change that produced a single contained cavity. It did so only at one developmental timestep:

| History | dt 0.5 | dt 0.25 |
|---|---|---|
| 1314 | 4 pockets at t=48, leader 58% | **One interior cavity:** 93.9% at t=36, 99.3% at t=48, the only wet pocket from t=42, clearance 0.30 |
| 1315 | 85–90% in one peripheral pocket; clearance falls to the 0.01 limit at t=48 | Same pocket at 99.9%, but it crosses the outer surface |

With two clocks that disagree, the result can't be classed as a mechanism or as an artefact. This study adds finer steps under W40 and asks whether the call converges.

**One confound in the existing clocks.** In the `zygote-closed-loop` model, dt 0.5 uses the Radau chemistry integrator (tolerances 10⁻⁸/10⁻¹⁰) and every other dt uses BDF (10⁻⁹/10⁻¹¹). The hydraulic substep (0.025·dt/0.5), the mechanics step (0.10·dt) and the coupling interval also scale with dt. So the dt 0.5 versus 0.25 disagreement mixes step size with a change of integrator. A ladder of 0.25, 0.125 and 0.0625 stays on BDF throughout, which isolates step size.

## What is fixed

- **Model:** the same as the pressure-law comparison.
  - The archived `zygote-closed-loop` live model is imported unedited.
  - The pocket pressure is the old law with the envelope threshold at 0.4 (W40) or 0.8 (L0), applied through the registered comparison runner's own patch (`benchmarks/blastocyst_pressure_law_comparison.py`, imported unedited and pinned).
- **Histories:** 1314 and 1315 under the `full` arm, with the 10⁻⁴ cue.
- **Horizon:** t = 48. The primary window is t = 31–36 and the secondary window t = 43–48. Dominance uses the registered rule: the same enclosed pocket at ≥ 80% of all water at every snapshot in the window, with clearance ≥ 0.01 and no exterior crossing.
- **Existing runs are reused, not repeated.** The dt 0.5 and 0.25 results for W40 and L0 come from the registered comparison's archived output, and are pinned by hash.

## New runs

| Arm | dt | Histories | Runs |
|---|---|---|---:|
| W40 | 0.125 | 1314, 1315 | 2 |
| W40 | 0.0625 | 1314, 1315 | 2 |
| L0 (control) | 0.125 | 1314, 1315 | 2 |

**Six runs in total.** Scaling from the comparison (about 690 s per run at dt 0.25 under load), each dt 0.125 run should take about 25 minutes and each dt 0.0625 run about 50 minutes. On four workers the panel should finish in under an hour.

## Readouts

For each run, and alongside the archived dt 0.5 and 0.25 results:

- **Dominance** in the primary and secondary windows, with clearance and exterior crossings at each snapshot.
- **The winning contact's identity** (the pair of cell addresses) at t = 36 and t = 48. In 1314 at dt 0.25 it was 111100–111111; in 1315 at both clocks, 001010–001110.
- **Pockets and water:**
  - leader share, wet-pocket count and total water at t = 36 and 48;
  - the first time the leader passes 80%;
  - the maximum share after t = 18.
- **Convergence diagnostics** across the BDF ladder (0.25, 0.125, 0.0625):
  - the difference in leader share at t = 36 and t = 48 between successive steps;
  - whether the winner's identity stays the same.
- **Identity:** the 64 endpoint labels and daughter retention compared with the L0 run at the same dt.

## Classification rule (to be frozen at registration)

**For each history, the W40 cavity is resolved** if the dominance call in the primary window, the winning contact and containment all agree at dt 0.25, 0.125 and 0.0625. The two successive share differences at t = 36 must also be no larger than 5 percentage points each.

**Possible verdicts:**
- **Robust cavity:** resolved and dominant.
- **Robust no cavity:** resolved and not dominant.
- **Unresolved:** anything else.

The dt 0.5 run is reported but does not enter the rule, because it differs in integrator as well as step size.

## Forecasts (tentative, to be revised before registration)

| | Forecast | p | Reasoning |
|---|---|---:|---|
| R1 | W40, 1314, dt 0.125: dominant in the primary window | 0.55 | The finer of the two existing clocks was dominant, and the leader was still gaining (99% by t=48). |
| R2 | W40, 1314, dt 0.0625: dominant in the primary window | 0.50 | As R1, less certain because the path to 64 cells can change with step size. |
| R3 | W40, 1314 classified as a robust cavity (same winner, all three BDF steps dominant, share differences ≤ 5 points) | 0.30 | Earlier developmental runs in this line have repeatedly changed outcome with timestep. |
| R4 | W40, 1315: no contained dominant cavity at either new step | 0.60 | Its winner is a peripheral pocket that sat at or past the outer surface at both existing clocks. |
| R5 | L0 at dt 0.125: no dominance in either history | 0.85 | At normal water, no run in this line has reached 80%. |

## What each outcome would mean

- **1314 is a robust cavity.**
  - A smaller water budget during selection gives one contained interior cavity in this history, independent of step size on the BDF ladder.
  - The next tests would be: more histories; a dt 0.25 Radau control to separate integrator from step; and the timing prediction (coarsening at low total lumen volume, then inflation).
- **1314 is robust with no cavity.** The dt 0.25 cavity was a step-size artefact, and the low-water route is weaker than it looked.
- **Unresolved.** The developmental path is too sensitive to step size to support any cavity claim in this model at this resolution. The next priority becomes finding where the paths diverge: the first wetting order, or the division timing.
- **1315's winner becomes contained at finer steps.** The breach was a coarse-step artefact.

## Limits

- Two histories and one cue.
- The dt 0.5 versus BDF confound is noted, not resolved. A Radau run at dt 0.25 would separate them; it is left out to keep the cost down.
- Step size is refined, but spatial resolution and the contact geometry rules are not.
- A smaller water budget is a modelling choice. The embryo's lumen eventually grows to a large fraction of its volume, so any positive result is about selection before inflation, not about final size.

## Build notes

- A new, small runner imports `benchmarks/blastocyst_pressure_law_comparison.py` (pinned) and calls its `pressure_arm` and `run_one` for the six new jobs. It edits nothing.
- It reads the archived W40 and L0 results at dt 0.5 and 0.25 from the comparison's output folder, pinning every file by hash.
- Before any new run, it checks that the comparison runner still reproduces one archived run exactly: W40, 1314, dt 0.25, to t = 36.
- Tests: the classification rule on synthetic rows, the reuse of archived rows, and the clock assignment (BDF for all new steps).

## Build record (5 December 2026, about 20:08 EST)

**Code.**
- **Runner:** `benchmarks/blastocyst_low_water_refinement.py`. It imports the registered comparison runner `benchmarks/blastocyst_pressure_law_comparison.py` (sha `4fc26126…`, unchanged since that study's registration) and uses its `pressure_arm`, `run_one` and `dominance` functions. It edits no file.
- **Tests:** `tests/test_blastocyst_low_water_refinement.py`, 5 passing. The comparison's 9 tests also still pass. They cover:
  - the classification rule: robust cavity, robust no cavity, and unresolved on a winner change, a share difference over 5 points, a containment change, or a missing run;
  - scoring of R1–R5, including a missing run;
  - the clock assignment: the model uses Radau only at dt = 0.5, and none of the new steps is 0.5;
  - that all eight reused archived results load and give the expected calls (W40, 1314, dt 0.25: dominant, winner 111100–111111, contained; W40, 1315, dt 0.25: not contained);
  - the snapshot comparator.

**Reproduction check, run at build:** W40, 1314, dt 0.25, run to t = 36 through the comparison runner and compared with that study's archived run. Every snapshot matched, with the largest numeric difference 0.0. It took 441 s at a load average of about 13. This reproduces a result already known; I have seen no new outcome.

**Details the draft left open:**
- **Containment** for the classification uses the t = 36 snapshot: no exterior crossing and leader clearance at least 0.01. Dominance already requires the same at every snapshot in the window.
- **The winner** is the set of contact pairs in the leading group at t = 36.
- **R4** is scored as "not dominant at either new step"; dominance includes containment.
- **The registered run** repeats the reproduction check first and starts no new run if it fails. It refuses to run twice.

**Cost.** Scaling from the check: about 20 minutes per run at dt 0.125 and about 40 minutes at dt 0.0625 to t = 48, at the current load. The six runs on four workers should take roughly 45–60 minutes.

**Pins at registration:**
- this protocol and the runner;
- the comparison runner, with that study's `registration.json` and `summary.json`;
- the archived model files: `run.py`, `geometry.py`, the demand-driven-cavitation `run.py`, the shared zygote-cavitation module and the amount-network module;
- the eight reused archived run files.
