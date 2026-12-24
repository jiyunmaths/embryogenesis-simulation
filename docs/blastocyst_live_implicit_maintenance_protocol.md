# With live 3D geometry and the qualified implicit solver, does 1314's cavity stay above 80% through t=48 at both timesteps?

**Status: REGISTERED 5 December 2026 by a Claude session, at the user's request ("Yes, register it"). Drafted and built the same evening (build record at the end). Not run; the run needs its own go-ahead. The gate, the verdict rule and the forecasts M1–M5 are frozen as written.** Proposed study name: `blastocyst-live-implicit-maintenance-v1`.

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

## Build record (5 December 2026, about 21:20 EST)

**Code.**
- **Runner:** `benchmarks/blastocyst_live_implicit_maintenance.py` (sha `06e864414388f9f4…` at this record).
  - It loads Codex's v4 replay by path, which brings in the continuous-wetness law, the common-state helpers, the persistent-compartment runner and their predecessors. It edits no file.
  - It runs the archived live loop (`persistent.task`) with one subclass of the persistent Motion. Before t = 43 that subclass calls the archived hydraulics unchanged.
  - At the first interval starting at t ≥ 43 it switches the same Motion object to the continuous-wetness Motion. It does this as v4's `setup` does from its pickled checkpoint: construct `law.Motion` with the same arguments, copy the persistent state except the excluded keys, and update the recorder and registry. It then integrates every later interval with v4's `System` and `solve`.
  - Mechanics, contact extraction, the persistent remap, readout and chemistry stay in the archived loop.
- **Tests:** `tests/test_blastocyst_live_implicit_maintenance.py`, 6 passing. They cover:
  - the gate: share, identity, clearance, crossings, film ledger and rejections;
  - agreement between the two hydraulic clocks (the 0.1-point tolerance and identity);
  - the yes / no / unresolved verdicts;
  - the in-place switch on toy classes: persistent state wins, law-only and excluded keys come from the law Motion, back-references are repointed, and the pressure driver is set to the shared pressure;
  - the excluded-key set matching the archived helper's;
  - scoring.

**Build check: dt 0.5, hydraulic max step 0.005, about 5.4 minutes.**
- **The switched state equals the v4 checkpoint.** The live loop ran from the zygote to t = 43 and switched. Time, the full contact-graph pack, fluid amounts and stress were identical to `common_state.pkl`.
- **The first implicit interval is identical.** t = 43–43.5 from the switched object gave a final full state identical to v4's `BDF-0.005-1-48/interval-00.npz` endpoint (largest difference 0.0).
- **So the switch reproduces the v4 replay's starting point exactly.** This shows the dt 0.5 path to t = 43 matches the run that produced the archived checkpoint.
- **What the check did not exercise:** the first live geometry update after the switch (`move`, extraction, remap on the implicit state). The check stops before it. A failure there would show up as a run error in the registered run.
- **An earlier attempt** failed at t = 24 before any implicit step: the archived volume constraint writes diagnostic fixtures into `fixtures/` under the output folder, which I had not created. The runner now creates it. That attempt wrote nothing into any archived folder.

**What I have seen.** Only the reproduction of known states, up to the end of the first implicit interval at dt 0.5. That interval's result is identical to v4's archived one. I have seen no live-geometry outcome and nothing at dt 0.25.

**Changes from the draft, made before any registered outcome:**
- **Reproduction gate.** The registered run checks each completed run's snapshots to t = 43 against the archived live branch for its dt. A run that fails after t = 43 has no branch file, is reported as unqualified, and is excluded from that check. If no run completes, nothing is scored.
- **Boundary samples** after each geometry update are taken right after the archived readout on the new geometry, as v4 did after its readout call.
- **Readouts simplified.** Live-versus-prescribed differences and the coupling diagnostics in the draft are reported from the saved rows and branch files where those hold them. The site-displacement measure against recorded geometry is dropped, because the contacts change identity during development.

**Cost.** The prefix to t = 43 took about 3.7 minutes and one implicit interval about 1.7 minutes, at a load near 4. Each dt 0.5 run should take about 20–25 minutes. The dt 0.25 runs have twice as many intervals, so expect 25–45 minutes each and under an hour for the four runs on four workers.

**Pins at registration:**
- this protocol and the runner;
- v4's `run.py`, `common_state.pkl` and the files from its first interval and summary;
- the continuous-wetness law, the common-state helpers and the persistent-compartment runner;
- the two archived live branch files;
- the shared zygote-cavitation module.
