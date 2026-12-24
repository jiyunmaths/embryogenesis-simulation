# Can Laplace-pressure ripening at physical curvature select one cavity, given enough development time?

**Status: DRAFT by a Claude session, 5 December 2026, at the user's request ("Test the alternative ripening mechanism at physical curvature"). Not built, not registered, not run. Each of those steps needs its own go-ahead.** Proposed study name: `blastocyst-physical-ripening-v1`.

## Why

My [overnight](reviews/2026-12-05-claude-overnight-updates-review.md) and [morning](reviews/2026-12-05-claude-morning-updates-review.md) reviews found that the dry-junction drainage mechanism (water relayed through an already-drained contact) fails its own direct test: a physically closing 100 nm gap carries almost no water, and every configuration that reached dominance needed frozen cell geometry, an external water supply exceeding the embryo's own budget, or both. That mechanism is set aside here, not revisited.

A separate, independently calibrated mechanism exists in the project's own work and has not been tested on its own terms:

- The physical curvature calibration (`2026-12-04-physical-curvature-dry-junction`) found that the live model's *nominal*, unboosted curvature coefficient (0.829) already matches the Laplace pressure implied by a literature wall tension (0.5 mN/m, bracket 0.2–0.8 mN/m). No boost is needed to be physical.
- The synthetic 12-pocket studies (`2026-12-04-connected-pocket-competition` and its three follow-ups) show that Laplace-pressure ripening — pressure falling with volume near the starting state, so larger pockets drain smaller ones through ordinary wet-to-wet exchange — can concentrate water into one pocket, but **only** with long-range connectivity (all-pairs exchange, or bridges that outlive a drained neighbour) and a curvature ratio of about 9 or more relative to the instability threshold. With only nearest-neighbour exchange, even strong curvature leaves three isolated survivors.
- The live model's own nearest-neighbour baseline (`2026-12-04-live-curvature-cavity`, the "retained local links, 1×" row, and the live "no added strips" rows in the drainage chain) already shows this pattern directly: at native curvature, 13–14 pockets remain wet and the leader holds 28.6–44.5% at t=36. **That run stopped at t=36.** It never asked whether continuing development — further cell division and movement, which can create *new, real* contacts between previously unconnected pockets — eventually reconnects the tissue enough for ripening to finish, the way cell rearrangement is known to reconnect tissue elsewhere in this model (the first new touches in the pocket-merger line).

This study asks that question directly, using only mechanisms already in the live model: native pumping, native pocket pressure (unboosted curvature), and the native contact graph as cells divide and move. It adds no drainage films, no boosted curvature, no external water, and no frozen geometry.

## What is fixed

- **Histories:** 1314 and 1315, the same two already carried through the live curvature and drainage chain, run from the zygote.
- **Curvature:** native, unboosted. No pressure switch at t=18 and no curvature multiplier. This is the project's own calibrated physical value (Section "Physical curvature" above), not a sensitivity.
- **Exchange:** the native contact-graph hydraulic solver only. No added films, no assumed-open dry-junction routes, no persistent-compartment patch for contacts that disappear (water from a lost contact follows the model's own existing remap, as in the unmodified baseline).
- **Water:** the embryo's own tracked inventory only. No external donor source.
- **Horizon:** extend well past the previous t=36 ceiling. Primary horizon **t=90**, matching the tissue-shape-transfer study's convention (about ten hours under the project's unit mapping). Read at t=36, 60 and 90.
- **Restart point:** if the archived `zygote-closed-loop-v1` run saved a restartable state at t=36, continue from it; otherwise rerun from the zygote. Either way, the trajectory through t=36 must reproduce the archived nominal run exactly (matching the verification pattern used throughout this chain).

## What is measured

At each read time, for each history:

- **Largest pocket's share** of total tracked water, and whether it reaches sustained 80% dominance (three consecutive samples, as in the rest of this chain).
- **Number of wet pockets**, and the number of *distinct connected wet components* under the native contact graph (this is the quantity the synthetic theory says should fall to one before dominance, if ripening-by-reconnection is the mechanism).
- **New contacts formed after t=18** between two pockets that were each already above the wet threshold at the time the new contact appears — the literal event the synthetic theory needs (real cell-rearrangement reconnection), separate from any contact gained between a wet and a dry site.
- **The physical curvature ratio for the actual tissue**, computed once from the saved geometry: for the pocket volumes and contact graph at t=18, t=36 and t=60, estimate the Laplace-pressure amplitude from the calibrated wall-tension bracket (0.2–0.8 mN/m, working 0.5) and the instability amplitude A* implied by the *same* pressure law at the tissue's own mean starting volume (the same calculation the connected-pocket-competition study used, applied to this geometry instead of the idealized 12 equal pockets). Report the ratio, not just the raw pressure, so it is comparable to the synthetic thresholds (≈5.4 for three survivors, ≈9.2 for two).

## Qualification

- Water and solute budgets closed to the tolerance used throughout this chain (≤10⁻¹³ model units).
- No exterior wet crossing, no native slit solver failure.
- Both developmental timesteps (0.5 and 0.25) must be run; a result is reported as robust only if both agree on the qualitative outcome (dominance / no dominance, rising / falling component count) at each read time. Disagreement is reported, not resolved by picking one.
- The t=36 state must reproduce the archived nominal trajectory within the tolerances already established for this history (as in every prior study in this chain).

## Forecasts

To be frozen at registration, informed by the synthetic thresholds above but not identical to them (this is a different, non-idealized graph).

| | Forecast | p (tentative) | Reasoning |
|---|---|---:|---|
| R1 | The number of distinct wet connected components falls between t=36 and t=90 in at least one history | 0.70 | Cell division and movement should create some new contacts; whether it creates *enough* is the open question. |
| R2 | Neither history reaches sustained 80% dominance by t=90 | 0.65 | The synthetic nearest-neighbour result and the sheer number of starting pockets (13–14 at t=36) make full reconnection within one more doubling of time unlikely, but the embryo's own geometry is not the idealized icosahedron. |
| R3 | The computed curvature ratio for the live tissue's actual pocket population is below the synthetic two-survivor threshold (≈9.2) at every read time | 0.60 | The calibration matched a *single* Laplace pressure, not the many-pocket ratio, which depends on the tissue's specific volume distribution. |
| R4 | At least one new contact forms after t=18 directly between two pockets that are both already wet at the moment of contact | 0.55 | This is the literal reconnection event the mechanism needs; it has not been checked for in any prior study in this chain. |

These will be revised, not just copied, when the protocol is finalised — the tentative values above are a starting point for discussion, not a commitment.

## What each outcome would mean

- **Dominance by t=90 (R2 fails), with falling component count (R1 holds).** Laplace-pressure ripening through real cell rearrangement, with no auxiliary assumption, would be the first mechanism in this project's shape-objective work to produce a cavity without frozen geometry, external water, or an unsupported drainage law. This would be the headline result of the shape line so far.
- **No dominance, but component count still falling at t=90.** The mechanism is working but slower than the developmental window allows at this cell number; worth extending further or checking whether the real embryo's longer preimplantation window (well beyond 64 cells) gives it more time.
- **No dominance and component count flat or stuck.** Matches the nearest-neighbour synthetic prediction: the live contact graph does not reconnect fast enough, and this specific mechanism is also set aside, leaving the shape objective with no working mechanism from the last four days of work.
- **Curvature ratio computed from the live tissue (R3) is far below threshold.** Even if the single-pocket Laplace calibration is correct, many-pocket ripening may need either a different source of pressure sensitivity or a different connectivity pattern than this tissue provides — worth knowing before further curvature work.

## Limits

- **This still omits lumen-wall deformation and merger**, as every study in this chain has. A "new contact between two wet pockets" is a contact-graph event in the model's existing representation, not a resolved fluid merger.
- **The curvature-ratio calculation is a diagnostic, not a new simulation law.** It reports whether the physical regime is favourable; it does not change the live pressure law.
- **Two histories is not a sample size.** This resolves one specific question about the existing mechanism, not a general claim about blastocyst formation.
- **The restart from `zygote-closed-loop-v1`, if used, inherits whatever that run's own limits were** (fixed envelope, prescribed lumen-wall representation, etc.), which this draft does not re-litigate.

## Build notes

- A new runner should reuse the shared model module (`benchmarks/blastocyst_dividing_zygote_cavitation.py` or whichever module the `zygote-closed-loop` and `live-curvature-cavity` studies import) without editing it, in the same way my `blastocyst_inflow_selection.py` reused the power-network module unedited.
- The curvature-ratio calculation is a short, separate script against saved geometry; it does not require running the live solver.
- To confirm at build: whether a restartable t=36 checkpoint actually exists for `zygote-closed-loop-v1`, and the cost of extending two live histories from t=36 (or from the zygote) to t=90 at both timesteps.
