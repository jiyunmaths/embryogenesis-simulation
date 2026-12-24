# Review of the 6 December updates

Codex review, 6 December 2026, America/New_York. Saved from the preceding review in this chat.

## Scope and overall assessment

Reviewed the consolidated live cavity model, the water-only lens hydraulics, today's completed nucleation and site-selection studies, the developmental timestep assessment, and the pocket-body design draft. Checked source code, protocols, saved run files, registrations and assessments. No simulation parameters or project source files were changed during the review.

Today's strongest progress is a clearer mechanism: **within the model, hydraulic coupling and pump timing control how many pockets open, while seed variation and junction barriers influence where they open.** These remain conditional results, not yet a validated blastocyst model.

The pocket-body hooks were added while the review was in progress. The focused tests were repeated after that change. An unfinished pocket-body implementation is outside this review's validation.

## Findings

### 1. [P1] The lens water-budget check is not independent

In [live_cavity.py:1833](/home/sji/Documents/Programming/Python/embryogenesis-simulation/embryo/live_cavity.py:1833), the reported source equals the resulting volume change:

```python
budget[0] = float(fluid[:, 0].sum()) - before
self.native_budget += budget
```

The outer loop subsequently compares the accumulated budget with the resulting water inventory. This checks bookkeeping and remapping, but cannot independently detect an incorrect hydraulic volume update: the update itself defines the source.

I reproduced this by replacing the hydraulic solver's output with an arbitrary additional 1 pL. The resulting reported water error was still zero, and the added volume was recorded as native production.

Opening also inserts finite seed water in [lens_hydraulics.py:140](/home/sji/Documents/Programming/Python/embryogenesis-simulation/embryo/lens_hydraulics.py:140). In a one-pocket test held exactly at its opening pressure, the pocket acquired 1.02336466 cubic micrometres of seed water while the membrane flux at that seed state was zero. Closure removes the remaining seed volume; the live wrapper separately discards remapped fragments below seed size. These events need explicit water accounting.

**Recommendation:** independently integrate membrane influx and efflux, verify cancellation of internal exchange, and record seed filling, closure, leakage and remap losses separately. Give seed water a declared source or finite reservoir. The current zero residual does not establish hydraulic mass conservation.

### 2. [P2] L7 measures a different observable from the registered question

The [protocol's L7](/home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/blastocyst_live_lens_nucleation_protocol.md:43) asks whether a pocket outgrows its **cell contact**. The [scorer](/home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/blastocyst_live_lens_nucleation.py:125) uses a flag for crossing the **embryo's outer surface**.

The assessment acknowledges the distinction, but still counts L7 as successful. No contact-edge measurement is available to score the intended question.

**Recommendation:** retain the original record, mark the intended L7 question unscored, and label the surface-crossing observation separately. Excluding L7 gives **6/8 forecasts held and Brier 0.2575**, rather than 7/9 and 0.23138889. This is a correction to the observation/scoring interpretation, not a change to the simulation results.

### 3. [P2] The persistence headline overcounts successes

The [assessment's 19/20 statement](/home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/blastocyst_live_lens_nucleation_assessment.md:25) should be **18/20 numerical runs**.

History 1312's sealed configuration loses single-pocket dominance at both timesteps. At t=22, the largest pocket holds 34.37% at dt=0.125 and 45.82% at dt=0.25, with seven and six open pockets, respectively. These are two calculations of one failed history/configuration, not independent biological replicates.

The assessment's fine-timestep forecast count, 9/10 for L4, is consistent with the saved data. The incorrect number is the combined-timestep narrative headline.

## Scientific interpretation and design comments

- **The earlier v4 qualification remains valid for its saved trajectory.** Today's developmental refinement shows that the complete developmental trajectory is not yet a converged prediction. A qualified hydraulic replay does not establish convergence of the geometry and chemistry that generated its input.
- **Correct contact type remains conditional on unmeasured assumptions.** The outer–inner site results depend on junction barriers, inner-gap conductance and seed distributions. The studies provide a useful map of hypotheses; they do not independently validate those inputs.
- **A pocket represented as its own body is an appropriate next representation to test.** It directly addresses the 1312 contact-loss failure. However, [retaining the lens pressure coefficient](/home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/pocket_body_design_DRAFT.md:44) requires a pressure–mechanics consistency check. Pressure continuity at promotion alone is insufficient: hydraulic pressure and mechanical interfacial energy should give consistent work under volume changes.
- **Forbidding body contact with the embryo surface imposes enclosure.** That can be a declared boundary condition, but enclosure under that rule is not an independently emerging result.

## Verification performed

- **59 focused tests passed; 4 optional slow tests were skipped.** The focused suite was repeated after the pocket-body hooks appeared and passed again.
- **An additional slow archived-mode prefix reproduction passed through t=20**, past activation. This was a separate test; the full live cohorts were not rerun for this review.
- **Independent re-scoring matched four completed studies:** live lens nucleation, seed-spread site selection, inner-contact site selection, and developmental timestep convergence. These checks recomputed outcomes from saved data; agreement does not remedy the conservation or observable-definition issues above.
- The reported live-lens runs initially matched their registered source pins. Later pocket-body hooks changed the working-tree module. The reviewed post-hook `embryo/live_cavity.py` SHA-256 was `7a9ba9979036242f342dc2ba9ce937b52720717b006cf852d6bf5d26853189d3`; it remained unchanged through the final check.
- **Identity refinement was still running, with 5/24 results available at the last check.** All five available files were default-clock dt=0.0625 runs. This is a snapshot from the review, not a refreshed status report. No final identity-convergence conclusion was available.

## Recommended priorities

1. Add independent hydraulic water accounting, including seed and closure events.
2. Correct the contact-size observable, L7 scoring interpretation and persistence count.
3. Finish and assess the registered identity timestep refinement using its frozen source.
4. Use history 1312's contact-loss case as the first pocket-body test, with explicit mass, volume and pressure–mechanics consistency checks before expanding the cohort.
