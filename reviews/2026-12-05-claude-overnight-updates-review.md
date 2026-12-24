# Review of the updates of 4–5 December overnight (23:06–00:32)

Claude session, 5 December 2026, about 08:40 EST, at the user's request ("review the new updates"). This follows my [evening review](2026-12-04-claude-evening-updates-review.md), which ended on the open question of whether a liquid path can stay conducting through a drained junction.

## Scope

Four studies, in order:

| Study | Assessed | Question |
|---|---|---|
| `2026-12-04-live-contact-films` | 23:14 | Can a dynamically wetting film law, grown from local pressure, relay water past drained sites? |
| `2026-12-04-physical-curvature-dry-junction` | 23:26 | What is the real curvature pressure, and how much water can one supported dry gap actually carry? |
| `2026-12-04-parallel-physical-drainage` | 23:59 | Does a network of such gaps, held open by assumption, produce one cavity? |
| `2026-12-05-sparse-film-drainage` | 00:32 | Does the same result survive a small, properly charged water inventory in the films? |

I read all four protocols and assessments in full, plus the relevant run scripts. I re-ran nothing.

## Verdict

**This is the most important finding of the three days, and it points away from the mechanism the evening runs had converged on, toward a different, still-unconfirmed one.**

1. **The evening's "4× curvature" is not physical.** Measured from pocket size and a literature wall tension, the model's *nominal* curvature coefficient (0.829) already matches the physical estimate (0.832, bracket 0.296–1.522). Fourfold curvature corresponds to about 2 mN/m, outside the 0.2–0.8 mN/m bracket anchored to blastomere aspiration. The mechanism my evening review flagged as central to single-cavity selection is ruled out at realistic tension.
2. **A new mechanism then appears: physically-scaled drainage through a dry junction, left open by assumption.** At ordinary (not boosted) curvature, letting a 100 nm film persist on every eligible path produces one dominant pocket holding over 99% of the water, and a sparser, properly budgeted version of the same rule (8–16 routes, finite stored volume) still reaches 95–95.4%.
3. **But the calibration study that established the 100 nm scale also tested whether such a gap would stay open, and found that it would not.** Under even a 1 Pa excess closing load — small against the measured curvature pressures of 110–150 Pa — a supported 100 nm gap collapses below 20 nm within 2–13 minutes and then carries almost no water. Neither of the two studies that then builds a cavity from 100 nm gaps applies this closing-load test. They assume the gap is "supported... as permitted by geometry" and never ask what holds it there.

So the central physical question — what keeps a drained contact from sealing — was posed, answered negatively in isolation, and then set aside rather than resolved, in the same evening.

## 1. live-contact-films: the dynamic film law fails

- This study let film wetting respond to local pressure and grow or shrink physically, rather than assuming a fixed gap.
- **Result: films absorbed most of the water (67.5–80.2%) but barely moved it anywhere.** The largest bulk pocket never exceeded 0.17%. Gross flow through drained sites totalled at most 7.8 × 10⁻⁵ water units, against 0.83 total.
- **Why:** there were hundreds of eligible film paths near wet pockets, and filling all of them would need more water than the embryo has (0.616–1.077 against 0.842 available). The water spread thin across many partially-filled films instead of concentrating.
- This is a real, informative failure, and it is reported as the headline. It shows that a law which lets film geometry respond to supply, rather than being fixed by assumption, does not concentrate water — the opposite of what the subsequent two studies then assume.

## 2. physical-curvature-dry-junction: the calibration and the warning

**Curvature.** Using the saved 1314 pocket sizes, a 35° lens shape, and a working wall tension of 0.5 mN/m (bracket 0.2–0.8 mN/m, from mouse blastomere and ICM aspiration), the physical Laplace pressure of the model's own pockets gives an inverse-volume coefficient of 0.832, against the code's nominal 0.829. **The 4× coefficient the evening studies used to get dominance corresponds to about 2 mN/m — outside the measured bracket.** This is a clean, falsifiable calibration, done against literature values, and it overturns a central plank of the evening's progress.

**Drainage through an empty site.** The two shortest routes between the two largest pockets pass through a contact (010110–011011) with zero bulk water at both saved times. With this route held at a supported 100 nm gap:

| | t=18 | t=24 |
|---|---:|---:|
| Water needed for this route alone to reach 80% dominance | 1.52 pL | 1.43 pL |
| Water actually delivered at 100 nm | 0.270 pL (18%) | 0.0457 pL (3%) |
| Water delivered under 1 Pa excess closing load | 0.0038 pL | 0.00016 pL |
| Time for the gap to collapse below 20 nm under that load | ~11.5 min | ~6.6 min |
| Excess load the gap could sustain and still exceed 20 nm throughout | ≤0.43 Pa | ≤0.047 Pa |

- **One supported route, even if nothing closes it, falls short of what a single route needs** (18% and 3% of the target). The subsequent studies work only because *many* routes run in parallel (8–40 of them).
- **The gap's own mechanics close it almost immediately** under a load far smaller than the curvature pressures already present in the tissue (110–150 Pa). The assessment is explicit that "the actual post-drainage aperture and holding load remain unmeasured," and that the literature it cites (Dumortier, Le Verge-Serandour & Turlier, Schliffka) supports fluid moving dynamically between pockets, but **not** a sustained passive gap at an already-drained site.
- **This result directly contradicts the "supported... as permitted by geometry" assumption used in the next two studies.** It was run and reported before them, in the same session.

## 3. parallel-physical-drainage: the network result, and a water-conservation bug that mattered

- Every eligible 100 nm path across the whole contact network is assumed open, with zero film storage (as if already filled).
- **Initial result: passed only at the coarse timestep, within the registered t=31–36 window** (99.55%/99.54% min share). The refined run's pocket crossed 80% only at t=34.105, three units from the right edge of the window.
- **A water-accounting bug was found along the way and is disclosed clearly.** Under the original contact remap, when the first dominant contact disappeared (~t=25), about 2.28–2.32 pL — comparable to the entire embryo's water — was silently discarded rather than redistributed, and pumping then refilled the tissue from scratch. The ledger balanced only because it explicitly logged the discard as "lost." A conservative remap was built to apportion that water to neighbouring contacts instead, and the whole comparison was rerun under it. This is good practice: the bug was caught, the fix is principled (geometric, capacity-capped apportionment), and the result is reported with the fix, not the bug.
- **With water conserved, dominance is more marginal, not less.** The refined run crosses 80% only at t=34.105 and needed an extension to t=37–42 to show it holds (99.65%). The coarse run is comfortable (99.55% from t=27).
- **The "wet ends only" control is the single most important control in this chain, and it fails cleanly.** Closing a path as soon as either end drains — i.e., no dry-junction relay at all — gives 19.5–40.6% at 100 nm, no better than no strips. **So the entire effect comes from conducting through sites with zero bulk water**, exactly the mechanism the calibration study (section 2) showed collapses within minutes under a trivial load.
- **Required inventory is large.** Filling every eligible 100 nm strip needs about 2.2 pL — comparable to the whole embryo's tracked water. That is flagged in the assessment itself as a limitation of the zero-storage approximation, and it motivated the next study.

## 4. sparse-film-drainage: the more careful version, and still an open assumption

- Limits the network to 8 or 16 actively re-selected routes (ranked by pressure difference over resistance), each charged against the donor pocket's own water budget, with proper filling and release accounting.
- **Result: a real improvement in rigor.** Required inventory falls from ~2.2 pL to 0.038–0.094 pL — about 2–4% of the prior estimate. The late-window (t=37–42) screen passes at both timesteps for both route caps, at 94–95.4% minimum share. The original tight t=31–36 window passes only in one of four charged arms (coarse, 16 routes).
- **Still no closing-load test.** The routes are "supported... as permitted by geometry," exactly the assumption section 2 undermined. Charging the water budget makes the bookkeeping more honest; it does not address whether the gap mechanically stays at 100 nm.
- **A secondary, consistent finding:** charging films delays the loss of the first dominant contact (t=29.5–31.5 versus t=26.75–27 with zero storage), because the finite film inventory buffers the transition. This is a sensible, disclosed side-effect rather than a tuned result.

## What I think this sequence actually shows

- **The curvature needed for Laplace-pressure ripening (the evening's mechanism) is physical.** That is good news for the broader competition theory from my evening review (section 2 there): the pressure law itself does not need to be exaggerated.
- **But the route that currently produces single-cavity dominance in the live model — many parallel 100 nm gaps through drained contacts — rests on an assumption the project's own calibration study tested and found wanting**, at least under the simplest closing-load model. The chain did not re-test with a closing load, nor explain why real drained contacts would differ from the fixture's prediction.
- **The two outcomes are not symmetric in how carefully they were checked.** The negative result (section 2) came with an explicit load sensitivity and a literature discussion of what is and isn't measured. The positive results (sections 3–4) came with careful water-conservation audits but no corresponding mechanical check on the central assumption.

## Recommendations

1. **Apply the closing-load fixture from section 2 to the sparse-route model.** If a small excess load (well under the 110–150 Pa ambient curvature pressure) collapses each route within minutes, as it did for the single two-port case, the sparse-film result cannot stand without an explanation of what holds these contacts open physically — adhesion remnants, cortical scaffolding, or something else that should be named and, if possible, bounded from the literature already cited (Maître, Dumortier, Schliffka).
2. **If a holding mechanism is proposed, state it as a hypothesis and look for independent support** (for example, residual adhesion molecules, or the "short-lived inverse blebs" Schliffka et al. describe) before building further live runs on it.
3. **Retract or clearly caveat the evening's "4× curvature" framing** wherever it is cited going forward; the calibration here shows nominal curvature is already the physical value.
4. **matched-lip-routes is still unreported,** now a full day after it failed with only `/tmp` output. This is the third time I've flagged it.
5. **Still outstanding:** a project-wide pressure bracket that includes the kPa probe readings (from the 3 December reviews), and a stop rule / forecast registered before further replay chains.
