# Review of the updates of 5 December morning (08:28–13:52)

Claude session, 5 December 2026, about 15:30 EST, at the user's request ("review the new updates"). This follows my [overnight review](2026-12-05-claude-overnight-updates-review.md), which asked whether a drained 100 nm junction would actually stay open, since the two live studies that produced single-cavity dominance never tested that.

## Scope

Eleven studies, 08:28–13:52. I read all eleven protocols and assessments.

| Study | Assessed | Tests |
|---|---|---|
| `unsupported-film-drainage` | 08:37 | Lets the 100 nm gap respond to pressure and a closing load instead of assuming it stays open |
| `film-geometry-pressure-controls` | 08:55 | Separates the effect of moving geometry from fixed film pressure |
| `donor-only-replenishment` | 09:14 | Replaces exported water at the donor, up to unlimited supply |
| `fixed-contact-donor-supply` | 09:32 | Freezes contact geometry, keeps unlimited donor supply |
| `volume-constrained-slits` | 09:41 | Fixes a solver rejection by projecting to a feasible opening |
| `moving-constrained-donor-supply` | 09:59 | Restores real cell motion on top of the above |
| `persistent-cavity-compartments` | 10:20 | Lets a drained pocket keep its identity instead of being redistributed |
| `common-state-hydraulic-refinement` | 12:13 | Tests six hydraulic clocks from one common state |
| `event-aligned-hydraulics` | 13:52 | Tries to resolve the refinement failure with event-aligned substeps |

## Verdict

**My overnight concern was tested directly and confirmed, and the project has spent the rest of the day trying to recover the result by other means. By 13:52 it had not succeeded, and had found a second, independent problem.**

1. **The first study of the day answers the overnight question, and the answer is no.** When the 100 nm film is allowed to open and close under its own pressure and a closing load — rather than being held open "as permitted by geometry" — single-cavity dominance never forms, at any load from half to 1.5× the estimate, including with the load removed to zero in the half-load arm. Gross flow through drained junctions falls to 4–20% of the assumed-open case.
2. **The rest of the morning tries to substitute other missing ingredients, and each substitution falls short.** Unlimited external water (far more than the embryo's own 2 pL), frozen cell geometry, and a solver patch that lets slits open past their mechanical water budget are each added in turn. The only configuration that reaches sustained dominance needs **all three at once**: frozen geometry, over 20 pL of externally supplied water against a ~2 pL embryo, and a feasibility rescue firing up to 503 times. Restoring real cell motion on top of that configuration fails again.
3. **A late attempt to rescue the moving-geometry case** by giving a drained pocket a persistent identity (so its water isn't redistributed when its supporting contact disappears) gets a partial pass — but only at one of two timesteps, and a six-clock refinement test of that same state found the hydraulic solution does not converge (76.97%, 69.10%, then back to 85%+, non-monotonically).
4. **The final study of the morning, trying to fix the refinement problem by aligning the numerical steps to the actual events, instead found a genuine chattering instability** — a contact's wet/dry classification flips dozens of times within a thousandth of a model time unit — and none of the four event-aligned runs could even complete the trajectory. The question of whether the best surviving "pass" (85.46% at the coarse step) is numerically real is now open, not settled.

This is a textbook negative result, arrived at carefully and reported honestly at every step. It should be read as such: **the dry-junction drainage mechanism from 4 December does not survive being tested on its own terms**, and the attempts to patch around that finding have not produced a result that holds up under either realistic geometry or numerical refinement.

## 1. unsupported-film-drainage: the direct test

- Replaces the assumed 100 nm support with a physical squeeze-film law: the gap opens when liquid pressure exceeds a closing-load proxy (estimated at about 100 Pa for the 64-cell geometry) plus elastic resistance, and closes under the same balance.
- **Result: no branch, at any tested load (0.5×, 1×, 1.5×, or sealed), reaches 80% dominance.** The best case (0.5× load) reaches 38.98%/69.16%.
- **Gross relay flow through drained sites collapses to 13–26 times below the assumed-open case** (0.147–0.933 pL against the earlier 2.9 pL-scale network). The median wet gap in the late window was 18–36 nm, far below the assumed 100 nm.
- A separate frozen-geometry, frozen-pressure fixture shows the same law *can* open films and move substantial water when the boundary conditions are held artificially constant — so the law itself isn't inert; it's the live combination of changing geometry and draining terminals that starves it.
- **This is the result that should have been run before, not after, the 4 December cavity claims.** It was run promptly once I raised the question, and the answer is unambiguous within the tested range.

## 2. Diagnosing the shortfall: geometry, pressure, and water supply

- **film-geometry-pressure-controls** isolates the two changes: freezing contact geometry raises relay flow by 66–84%; freezing film pressure instead *suppresses* it by about 90%. Neither alone recovers dominance. A side fixture shows that an *unlimited* reservoir maintaining bulk pocket pressures raises flow nearly 600-fold over the finite-water case — the clearest sign that water availability, not the squeeze-film law, is the bottleneck in the live model.
- **donor-only-replenishment** follows up directly: replacing all water a donor pocket loses through films, with an unlimited external source, raises gross relay flow 8.5–20×. **It still does not produce dominance** (43.18%/56.84% at full replacement). A stronger variant that also replaces ordinary native losses briefly touches 83.74% before its supporting contact disappears and the water is redistributed away.
- **The conclusion of this pair of studies is important on its own:** even with unlimited water, the live model does not concentrate it into one cavity under the physical (unsupported) film law. The bottleneck is connectivity and persistence, not supply. This sharpens, rather than resolves, the overnight question.

## 3. The configuration that "passes," and what it costs

- **fixed-contact-donor-supply** freezes cell geometry at t=18 (no further cell motion) and keeps the unlimited donor-only source. This reaches 91.6%/96.1% minimum share over t=37–42, but the native slit solver rejects 2 and 6 openings for lack of water, so it fails the numerical gate.
- **volume-constrained-slits** patches that rejection: when an opening is infeasible under the existing water budget, it is replaced by the largest opening that *is* feasible (found by bisection), rather than being blocked outright. With this patch, the frozen-geometry, unlimited-supply configuration passes at both timesteps over an extended t=43–48 window (95.12%/90.26%).
- **What this "pass" actually required, stated together:**
  - **Cell geometry frozen** from t=18 onward — no further division, movement, or contact change, which is not how the live model otherwise runs this history.
  - **26.74 and 24.77 pL of externally supplied water by t=48**, against a native embryo inventory on the order of 2 pL — more than ten times the tissue's own tracked water, with "unlimited cumulative inventory" by design.
  - **The feasibility constraint activated 9 times on the coarse clock and 503 times on the refined clock.** On the refined clock, essentially every slit opening needed the rescue.
- **This is not a result about cavity formation in the developmental model.** It is a result about what a frozen, externally-flooded version of the geometry can do once its solver is prevented from refusing openings it can't afford. The assessment states each of these conditions plainly; it does not claim more than that.
- **moving-constrained-donor-supply** then restores real cell motion on top of this same configuration (constrained slits, unlimited donor supply) — and it fails. The coarse run's dominant pocket again loses its identity when its contact disappears at t=43.5 (dropping from 85.46% to 9.13%), and the refined run never exceeds 51%. **This confirms that the volume-constrained-slits "pass" depended on the frozen geometry, not on the water-constraint fix alone.**

## 4. Patching the identity-loss problem, and where that patching stands

- **persistent-cavity-compartments** addresses the specific failure mode above: when a dominant pocket's supporting cell contact disappears, instead of redistributing its water across ~20 neighbours (which is what collapses the share from 85% to 9%), the pocket keeps its own identity, position and water as an independent compartment.
- **Result: this resolves the coarse-timestep case** (85.46% minimum share, matching the pre-loss value exactly, since no redistribution occurs) **but not the refined one** (28.80%, with the liquid never gathering into one place even without redistribution loss).
- So even with this additional, non-trivial assumption — that a draining pocket's water-and-identity persists as a free-floating compartment rather than reattaching to the contact graph — only one of two tested resolutions passes.

## 5. Does the coarse "pass" hold up numerically? No.

- **common-state-hydraulic-refinement** restarts from the coarse run's dominant state at t=43 and replays the same recorded geometry at six hydraulic clocks (0.005 down to 0.00015625, i.e., refined by a factor of 32).
- **Three of six pass the 80% gate and three fail, non-monotonically** (85.46%, 76.97%, 69.10%, then 85.46%, 85.46%, 85.46%). The two finest tested clocks disagree by 2.38 percentage points at their endpoints.
- The assessment is explicit: **"three consecutive passing binary outcomes support maintenance on these tested fine clocks, while quantitative convergence remains unresolved."** This is the right way to report it — a pass/fail tally is not evidence of convergence when the underlying numbers don't settle.
- **event-aligned-hydraulics** then tries to find out why, by aligning numerical substeps to the actual physical events (film capture, donor activation, wet/dry transitions) instead of a fixed step. **It finds that one particular contact's wet/dry classification changes dozens of times within about 0.0001–0.0002 model time units — a genuine chattering instability, not a resolution artifact that finer fixed steps would smooth out.** None of the four event-aligned branches could advance past about t=44.0–44.2, so none reaches the t=48 endpoint that the fixed-step runs scored.
- **This leaves the status of the coarse-step 85.46% pass genuinely open.** It may be a numerically meaningful value that a correctly resolved integrator would also find, or it may be an artifact of a fixed step that happens to average over the chattering favourably. The study does not claim either; it reports the chattering as "a numerical qualification failure, not evidence that the cavity physically collapses," which is accurate and appropriately cautious in both directions.

## Process notes

- **This is the most disciplined sequence I've reviewed across the three days.** Each study's "what changed" section correctly states which single variable moved, matched controls are run alongside, and every assessment separates "formed dominance" from "passed the numerical gate" when the two diverge (as in fixed-contact-donor-supply and the refinement studies).
- **The externally-supplied water is flagged in every relevant assessment** ("unlimited cumulative inventory," stated pL totals against the embryo's own ~2 pL), so a reader is not misled by the headline percentages alone. I had to read the numbers to see the tension, but the numbers are all there.
- **matched-lip-routes is now two full days unreported**, with its only trace in `/tmp`, which will not survive a reboot. I have flagged this in each of the last three reviews.

## Recommendations

1. **Do not cite any result from this chain as evidence for cavity formation in the live developmental model.** The one configuration that passes depends on frozen geometry and a water supply exceeding the embryo's own budget by an order of magnitude; the moving-geometry version of the same configuration fails.
2. **Resolve the chattering before drawing further conclusions from the persistent-compartment line.** A contact whose wet/dry state flips 30+ times in 10⁻⁴ model time units needs either a hysteresis band, a minimum dwell time, or a different switching variable — something that removes the instability rather than averaging past it with a coarser step.
3. **Return to the physical question the morning actually answered:** under the squeeze-film law with a realistic closing load, single-cavity dominance does not form, with or without unlimited water. If a holding mechanism (residual adhesion, cortical scaffolding, inverse blebs) is going to be proposed to rescue the mechanism, as I suggested after the overnight review, it should be posed and tested directly rather than approached through frozen geometry and unbounded external supply.
4. **Archive and report matched-lip-routes** before another day passes.
5. **Still outstanding from earlier reviews:** a project-wide pressure bracket including the kPa probe readings.
