# The order of post-pulse ligand signals determines which marker state settles

The first 24 hours of the whole-preparation signal could change the final state after the high pulse. After the low pulse, even the first 72 hours of that signal left every target NANOG-dominant when the single-cell signal resumed. In both pulse directions, starting instead with the single-cell signal for 24 hours and supplying the whole-preparation signal for the remaining 1,416 hours gave the single-cell endpoint in every preparation. These are results from the same 40 chemical preparations that supported the [full ligand exchange](withdrawal_ligand_swap_assessment.md).

## What counted as enough?

We tested two questions. Did the target leave the endpoint it would have reached with its own signal? Did it reach the particular endpoint seen when the entire opposite signal was replayed? The distinction matters because a partial exchange sometimes produced a third settled state. Our primary boundary was +48 simulated hours after withdrawal. The opposite segment was replayed at its actual age and the recipient's intracellular state continued through the handoff. Each count is the number of individual targets across the 40 preparations. [Frozen design](withdrawal_ligand_segments_protocol.md)

| Original target and pulse | Original extent of exposure | Endpoint with its own signal | Swap only the first 48 hours | Swap only the part after +48 hours | Swap the entire signal |
|---|---|---|---|---|---|
| NANOG origin, 48-hour high pulse | Single cell | GATA6 | **NANOG, 235/235** | GATA6, 235/235 | Double-positive |
| NANOG origin, 48-hour high pulse | Whole preparation | Double-positive | **GATA6, 235/235** | **NANOG, 235/235** | GATA6 |
| GATA6 origin, 24-hour low pulse | Single cell | NANOG | NANOG, 142/142 | NANOG, 142/142 | GATA6 |
| GATA6 origin, 24-hour low pulse | Whole preparation | GATA6 | **NANOG, 142/142** | **NANOG, 142/142** | NANOG |

Bold entries in the partial-swap columns indicate a settled change from the recipient's uninterrupted signal. A strict marker state requires the dominant marker ≥80% and the opposing marker ≤10% of their reference maxima. Double-positive means both markers are ≥25%. The final class had to persist across the last 25 hourly readings and satisfy the same low-drift criterion as the parent test.

![Final marker state for early-only and late-only signal swaps as the handoff time changes for each pulse direction.](figures/withdrawal_ligand_segments.png)

## How long did the whole-preparation signal need to act?

The table gives the final state when the target first received whole-preparation ligand and then received the matched single-cell ligand for the rest of the follow-up. The starting checkpoints from the two exposure contexts gave the same final classification for each matched target under each of these signal orders. The second checkpoint therefore adds a paired check rather than another independent preparation.

| Whole-preparation ligand through | High pulse, initially NANOG-dominant (235 targets) | Low pulse, initially GATA6-dominant (142 targets) |
|---|---|---|
| +24, +48 or +72 h | All 235 settled NANOG-dominant | All 142 settled NANOG-dominant |
| +96 h | All 235 settled NANOG-dominant | 101 double-positive (34 preparations), 41 NANOG (6 preparations) |
| +120 h | All 235 settled NANOG-dominant | 120 GATA6 (37 preparations), 22 double-positive (3 preparations) |
| +168 h | All 235 settled double-positive | All 142 settled GATA6-dominant |

After the **high pulse**, uninterrupted whole-preparation ligand had previously produced a temporary NANOG return followed by a double-positive endpoint. An early whole-preparation segment ending at any tested split from +24 to +120 hours, followed by single-cell ligand, made that NANOG return last through the final window. This hybrid revealed a NANOG endpoint absent under either uninterrupted signal. Extending the whole-preparation segment to +168 hours produced the full double-positive outcome even though the single-cell signal supplied the rest of the run.

After the **low pulse**, the whole-preparation signal restored GATA6 in some preparations by the +120-hour handoff criterion and in all 40 by the +168-hour criterion. These times are durations of signal sufficient for the subsequent settled state. The decision was scored at +1440 hours. The mixed results at +96 and +120 hours were between preparations. Individual targets within a preparation agreed at each of those boundaries.

For the reverse order, **single-cell signal first and whole-preparation signal afterward**, no tested handoff overturned the usual single-cell endpoint. All 235 high-pulse targets settled GATA6-dominant, and all 142 low-pulse targets settled NANOG-dominant, at each of the six splits. Thus replacing just the early whole-preparation segment with its single-cell counterpart could block the whole-preparation outcome. The same segment has a different effect when paired with a different remainder of the waveform. [Target outcomes and transient returns](../archive/study-reviews/2026-11-25-withdrawal-ligand-segments/targets.csv) · [Matched preparation results](../archive/study-reviews/2026-11-25-withdrawal-ligand-segments/preparations.csv)

## How robust is the timing result?

Both ODE solvers and both formation timesteps gave identical final classes for every common target and schedule. The fine formation timestep included one additional GATA6-origin target. Replacing the sharp splice with a four-hour smooth transition around each boundary also preserved every final class. Some first-return hours differed in the low-pulse cohort under timestep refinement or smoothing. All uninterrupted controls reproduced their archived classifications at all three horizons.

During prescribed replay, the target's intracellular equations depend on the supplied signal and its own state. An independent check integrated the complete 16-cell tissue at the primary split for three targets per pulse direction and all four partial swaps. All hourly target classes agreed with the reduced calculation, and the largest normalized state error was below 4.5 × 10⁻⁹. The audit also reconstructed 9,048 fine-timestep partial-swap endpoint records. These records are repeated interventions on 377 cells nested in 40 preparations.

The +168-hour cutoff was the first of the tested whole-preparation prefixes to reproduce its uninterrupted endpoint in all 40 preparations in both pulse directions. The experiment brackets that change between the tested +120 and +168 cutoffs. It does not determine a minimum exposure, isolate a single feature such as the ligand peak, or establish a commitment time in an embryo. [Numerical assessment](../archive/study-reviews/2026-11-25-withdrawal-ligand-segments/assessment.json) · [Full-tissue audit](../archive/study-reviews/2026-11-25-withdrawal-ligand-segments/audit.json) · [Registration](../archive/study-launches/2026-11-25-withdrawal-ligand-segments/registration.json) · [Data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/withdrawal-ligand-segments-v1/run.json)
