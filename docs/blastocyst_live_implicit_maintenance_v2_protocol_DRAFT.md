# (v2) With live 3D geometry and the qualified implicit solver, does 1314's cavity stay above 80% through t=48 at both timesteps?

**Status: DRAFT (v2) by a Claude session, 5 December 2026, at the user's request ("Yes, build v2"). Built the same evening (build record at the end). Not registered, not run. Registering and running each need their own go-ahead.** Proposed study name: `blastocyst-live-implicit-maintenance-v2`.

## Why a v2

- **v1 failed on a bug in my runner.** The study ran once, registered at 22:20:03 EST, and every live run stopped with a recursion error at the first geometry update after the switch. Nothing was scored and no live-geometry outcome was seen. See the [v1 assessment](blastocyst_live_implicit_maintenance_assessment.md).
- **The cause.** I built the continuous-wetness Motion inside the running archived loop. At that point the loop had replaced the model's `move` with the Motion's own method, so the new object stored that patched method as its "original", and `move` called itself.
- **The two changes in v2:**
  - The switch keeps the live Motion's own `original` functions, which it captured before the loop applied its patches.
  - The pre-run check now runs through the first geometry update (`move`, extraction, remap, readout) at dt 0.5 before stopping. It also runs a completion-only smoke test at dt 0.25, which reports no shares.
- **Everything else is v1's protocol unchanged:** design, gate, verdict rule and forecasts M1–M5. v1 saw no outcome, so its forecasts carry over as written. v1's runner and output stay as they are.

The rest of this document is v1's protocol text, with v1's own status and build record left out.


## Why

- **The qualified solver has only run on recorded geometry.** Codex's [repaired implicit replay (v4)](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v4/assessment.md) passed its numerical gates. Across four clock and tolerance replays, the same enclosed cavity stayed above 80% from t = 43 to 48 (minimum 85.42%, endpoint 92.51%). But that replay used prescribed geometry: cell motion, contacts, the outer envelope and the identity inputs were recorded from the dt 0.5 developmental branch and played back. The fluid could not move the cells, and the cells could not respond.
- **The last live runs used the earlier explicit hydraulics.** The [persistent-compartment study](../archive/study-reviews/2026-12-05-persistent-cavity-compartments/assessment.md) ran 1314 live from the zygote at both developmental steps:
  - dt 0.5 passed (85.46%);
  - dt 0.25 failed, with seven wet compartments and a 28.8% leader at t = 48.
- **No run combines the qualified solver with live geometry.** This study does that, at both developmental steps, and asks the user's question directly.
- **A finding from today bears on this.** My [low-water refinement](blastocyst_low_water_refinement_assessment.md) found that in this model the developmental path to t ≈ 40 depends strongly on step size, even between BDF steps of 0.25, 0.125 and 0.0625. A disagreement between dt 0.5 and dt 0.25 here may therefore come from the path before t = 43, not from cavity maintenance.

## Design

**Two stages per developmental step (dt 0.5 and dt 0.25).**

1. **Development to t = 43.**
   - Run the archived persistent-compartment live model from the zygote, unchanged. Its constitutive bundle and explicit hydraulics are imported unedited and pinned.
   - Must reproduce the archived persistent-compartment branch for the same dt at every saved snapshot to t = 43, with numeric differences ≤ 10⁻¹⁰. This is the reproduction gate.
   - Save the full t = 43 state: fluid amounts, films, compartments and identities, routes, source ledgers, cell sites, envelope, and chemistry.
2. **Live maintenance, t = 43 to 48.**
   - From the saved state, switch the hydraulics to the v4 implicit solver and its constitutive bundle: the continuous wetness law, shared pressure, finite ports and films, and the donor source. This is the same switch point and bundle as the v4 replay.
   - Keep geometry live. At each developmental interval (0.5 or 0.25 units), the hydraulic state at the end of the interval feeds the existing mechanics step (`move`: wall traction, envelope growth with water, cell relaxation). Contacts are then re-extracted, liquid is remapped by the persistent-compartment rule, and chemistry is integrated with fluid-dependent capacity.
   - Within each interval, geometry is held fixed, as in the v4 replay's half-unit frames. Only the source of the geometry changes: from recorded to computed.

**Hydraulic clocks.** Each developmental step is run with v4 maximum hydraulic steps of 0.005 and 0.0025, with v4's registered tolerances. That gives 2 developmental steps × 2 hydraulic clocks = **4 live runs**.

**Controls, reused rather than rerun:**
- The v4 prescribed-geometry replay at hydraulic step 0.005, from the same dt 0.5 t = 43 state. This measures what live feedback changes.
- The archived persistent-compartment live branches with explicit hydraulics at both dt.

## The question and its gate (to be frozen at registration)

**For each developmental step:** does the same enclosed compartment (by persistent identity) hold at least 80% of all liquid, films and native slits included? This must hold at every accepted solver state, every 0.005 observation and every geometry boundary from t = 43 to t = 48, with:
- leader clearance at least 0.01 and no wet exterior crossing;
- water, salt and film ledgers closed to v4's gates (10⁻⁹ water and salt, 10⁻¹⁰ film), positivity as in v4, and no native slit rejection.

**A developmental step passes only if both hydraulic clocks pass,** agree on the cavity's identity, and differ by at most 0.1 percentage points in cavity share at every common observation time. v4's 10⁻⁶ full-state gate is not used here, because live geometry lets small hydraulic differences feed back into cell positions. The full-state differences will be reported, not gated.

**The answer to the question:**
- **"Yes at both timesteps"** only if both developmental steps pass.
- **"No"** if either fails, reported per step.
- **"Unresolved"** if the two hydraulic clocks disagree at a step.

## Expected difficulty with dt 0.25

The archived live dt 0.25 branch has no dominant cavity at t = 43. It ends with a 28.8% leader and seven wet compartments. Its t = 43 state therefore has no "same cavity" to maintain. A pass at dt 0.25 would need a single compartment to exceed 80% at t = 43 and hold the whole window. Under the gate as written, that is close to impossible.

I keep dt 0.25 in the design because the user asked for both, and because the result separates two explanations:
- maintenance fails under live coupling;
- the dt 0.25 path never forms the cavity in the first place.

The leader's share, the compartment count and the leader's identity from t = 43 onward will be reported either way.

## Readouts

- **Pass or fail** at each developmental step and hydraulic clock.
- **Cavity behaviour:**
  - minimum and final cavity share;
  - the leader's persistent identity;
  - the cavity's water at t = 43 and t = 48, and its net film and native inflow;
  - the donor water supplied.
- **Live versus prescribed (dt 0.5):**
  - the difference in cavity share from the v4 replay at each common time;
  - the largest displacement of cell sites from the recorded geometry;
  - the change in envelope volume.
- **Coupling diagnostics:** the cavity's pumping and contact area at each interval, and the wall traction it exerts on its supporting cells. This shows whether live geometry acts on the cavity at all; the v4 coupling audit found the area was only 0.027% of its footprint.
- **Full-state differences** between the hydraulic clocks (reported only).
- **Identity:** the 64 endpoint labels and daughter retention, compared with the archived live branch.

## Forecasts (tentative, to be revised before registration)

| | Forecast | p | Reasoning |
|---|---|---:|---|
| M1 | dt 0.5 passes | 0.70 | The prescribed replay passed with a 5-point margin, and the cavity is only weakly coupled to the cells (tiny pumping area, an isolated compartment). |
| M2 | dt 0.25 passes | 0.05 | There is no dominant cavity at t = 43 in that branch. |
| M3 | dt 0.5 live minimum share is within 1 percentage point of the prescribed replay's 85.42% | 0.65 | Weak coupling means live geometry should barely change the hydraulics over 5 units. |
| M4 | The two hydraulic clocks agree (identity and share within 0.1 points) at both developmental steps | 0.70 | v4 agreed to 10⁻⁶ on prescribed geometry. Live feedback adds sensitivity, but only through geometry updated every 0.25–0.5 units. |
| M5 | Endpoint labels and daughter retention match the archived live branches at both steps | 0.85 | Fates lock before the cavity, and every pressure-law arm left labels unchanged. |

## What each outcome would mean

- **Pass at dt 0.5, fail at dt 0.25 (the expected case).** Cavity maintenance survives live coupling. The timestep dependence comes from formation before t = 43, which today's refinement result also points to. The next target is the developmental path, not the solver.
- **Fail at dt 0.5.** Live cell feedback undoes a cavity that the recorded geometry preserved. The prescribed-geometry pass was then an artefact of freezing the tissue.
- **Pass at both.** Unexpected. The dt 0.25 branch would have to form and hold a cavity within the window under the new bundle, which would point to the constitutive switch at t = 43 rather than maintenance. It would need its own check.
- **Hydraulic clocks disagree.** The live coupling is not numerically settled at these steps, and no maintenance claim can be made.

## Limits

- **This is maintenance from t = 43, not formation.** The cavity at dt 0.5 was formed under the earlier law and explicit hydraulics.
- **The donor source is still unlimited.** The cavity-wall and pumping-area proxy is still inherited. There is no explicit lumen wall and no excluded cell volume.
- **Geometry is updated once per developmental interval,** so "live" means coupling every 0.5 or 0.25 units, not continuous coupling.
- **One history.** The developmental-path sensitivity found today means a result at one dt may not carry to a nearby one.
- **The continuous law cannot nucleate pockets from dry contacts** (pressure-law comparison) without its full bundle. Over t = 43–48 that matters only for contacts that are dry at t = 43.

## Build notes and cost

**Engineering (substantial).**
- Imports, all unedited and pinned by hash:
  - the persistent-compartment runner and its predecessors;
  - the v4 replay (`System`, `solve`, its fixtures);
  - the `zygote-closed-loop` mechanics.
- The v4 `System` is built from a recorded geometry frame (contacts, affine, envelope, supply/load, seal, ρ). The live runner must build that frame from the current live state at each interval, using the same fields. It must apply the persistent-compartment remap between intervals, as the live branch does.
- The dt 0.5 t = 43 state can be checked against v4's `common_state.pkl`. The dt 0.25 state has to be captured fresh, behind the reproduction gate.

**Tests:**
- frame construction from a live state matches the recorded frame at t = 43 for dt 0.5;
- one live interval with `move` disabled reproduces the v4 replay's first interval exactly;
- the gate and classification on synthetic trajectories;
- conservation across the geometry update and remap.

**Cost.**
- Each v4 replay took about 2,570 s for t = 43–48 at hydraulic step 0.005. Live mechanics and chemistry add little per interval.
- The development prefix took about 5–9 minutes in the archived live runs.
- Expect about 45–90 minutes per live run, roughly 1.5 hours for the panel on four workers. The 0.0025 clock costs about the same as 0.005, judging by v4's run times.


## Build record (v2, 5 December 2026, about 23:03 EST)

**Code.**
- **Runner:** `benchmarks/blastocyst_live_implicit_maintenance_v2.py` (sha `0806c6742d0e7145…`). It is a copy of the v1 runner with three changes:
  - the switch keeps the live Motion's `original` model functions;
  - the check stops at the start of the second implicit interval, after the first geometry update;
  - a completion-only `smoke` command, also run before the registered jobs at dt 0.25.
- **Pins:** these also cover the v1 runner and the v1 assessment. The v1 runner itself is unchanged.
- **Tests:** `tests/test_blastocyst_live_implicit_maintenance_v2.py`, 7 passing; the 6 v1 tests still pass too. The new test reproduces the v1 failure on toy classes: the model's `move` is patched with the Motion's own method before the switch. It checks that the switched object keeps the unpatched original and that `move` no longer calls itself.

**Build checks:**
- **dt 0.5, hydraulic step 0.005, about 5.5 minutes:**
  - The switched state equalled the v4 checkpoint (time, contact graph, fluid, stress).
  - The first implicit interval matched v4's endpoint to 0.0.
  - The first live geometry update then completed: movement, contact extraction, remap and readout, with one boundary sample recorded.
- **dt 0.25 smoke, about 12 minutes:** the run reached the start of its second implicit interval with the geometry update completed. The smoke test reports completion only. No share, leader or compartment count was printed or saved.

**What I have seen.** Only the known reproduction at dt 0.5 and completion flags. I have seen no live-geometry share at either step.

**Cost.** Unchanged from v1's estimate: about 20–25 minutes per dt 0.5 run and 25–45 minutes per dt 0.25 run. The pre-run check and smoke add about 15 minutes. Expect about 1–1.25 hours on four workers.
