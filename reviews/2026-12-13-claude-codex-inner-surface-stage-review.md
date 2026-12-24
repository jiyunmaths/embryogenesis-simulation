# Review of Codex's inner-surface stage replay (inner-surface-stage-v1)

Written 13 December 2026, about 22:35, at the user's request.

| item | file | time |
|---|---|---|
| assessment | `docs/inner_surface_stage_assessment.md` | 21:37 |
| protocol | `docs/inner_surface_stage_protocol.md` | 21:27 |
| replay code | `benchmarks/inner_surface_stage_replay.py` | 20:45 |
| scorer | `benchmarks/inner_surface_stage_score.py` | 21:19 |
| output | `output/benchmarks/inner-surface-stage-v1/` (four runs, `summary.json`) | 21:15–21:37 |

The study replays histories 1313 and 1314 at full and half pump to t = 27 and records, inside every time step,
which update first gives an original inner cell a face on the outside of the embryo.

## Verdict

**Every number I recounted reproduces, and the instrument is sound.** The replays match the archived runs at all
216 steps, so the readings describe the real trajectories.

**The headline needs one qualification that changes what it means.** Codex reports that most original inner
families first lose cover at a cleavage step. That is correct as a location. It does not show that cleavage is what
the cavity changes, because the study has no run without a cavity. I made that comparison from my archived
late-cavity runs (section 2):

- Cleavage exposes the same inner cells with no water at all, and some of those losses also pass Codex's
  "sustained" test.
- Those dry embryos still reach 64 cells with 19 of 24 and 16 of 16 original descendants inside.
- With a cavity, the embryo has about twice as many exposures, many of them outside cleavage steps, and they are
  not made good.

So the cavity does not create the cleavage exposure. It adds exposures and stops the recovery that follows
cleavage in a dry embryo.

## 1. Recount

I recounted from the four raw stage files with my own code, importing nothing from Codex's scorer
(`/tmp/claude-1000/s/496707558058/scratchpad/codex13c/recount.py`).

| quantity | Codex | recount |
|---|---|---|
| first 64 cells, full: water, inside, covered families (1313) | 198.53 pL, 3/24, 0/12 | same |
| first 64 cells, full (1314) | 198.85 pL, 5/16, 2/8 | same |
| families with sustained loss starting by first 64 (1313 / 1314) | 12 / 6 | same |
| their onset: cleavage newborn / cleavage undivided / growth / correction / relaxation (1313) | 8 / 1 / 2 / 0 / 1 | same |
| the same (1314) | 3 / 1 / 1 / 1 / 0 | same |
| first event 1313: cell `10100`, step ending 9.5, 2.386 pL, 0.013 µm² at the growth refit | as stated | same |
| next step 1313: `001010`, `001011`, `01111` with 91.1, 38.2, 107.7 µm² | as stated | same |
| first event 1314: `11111`, step ending 10.125, 18.649 pL, 0.401 µm², 672.5 µm² on the cavity | as stated | same |
| 20 families, first sustained loss by update | 15 cleavage (13 newborn, 2 undivided), 3 growth, 1 correction, 1 relaxation | same |
| exposures present at t = 27 traced back | 62 of 80 begin by first 64; 48 / 18 / 10 / 4 | same |
| no cell inside from (1313 / 1314) | t = 21.125, 100 cells, 323.28 pL / t = 20.75, 96 cells, 313.21 pL | same |
| original descendants lining the cavity with an outside face then | 39 / 28 | same |
| cavity lining of original descendants at first 128 | 10,506 / 7,455 µm², all on exposed cells | same |
| half pump, first 64: inside and covered families | 12/24 and 5; 9/16 and 3 | same |
| half pump, first 128 | 18/48 and 15/32, two covered families each | same |
| paired at first 64: exposed at full only / reverse | 13 (9 + 4) / 0; by update 7 / 3 / 2 / 1 | same |
| paired at first 128 | 33, of which 21 cleavage, 18 begin by first 64 | same |
| end table (t = 27) | 0/48, 21/48, 0/32, 15/32 | same |
| thickness, lower tenth, first 64 full | 6.00, 6.28 µm | same |
| thickness, lower tenth, first 128 full / half | 6.45 / 5.70 and 5.47 / 5.62 µm | same |
| dry anchors agree | faces within 1.7 × 10⁻⁶ µm² | same |
| face-size check (1 and 10 µm²) | 1313 moves to the cleavage step ending 9.625; 1314 stays on `11111` at 10.25 and 10.5 | same |

Not recounted: the "independent recount with the original endpoint lineage scorer" that Codex cites, and the
native water and ligand ledgers (I read the saved pass flags only).

## 2. What the study lacks: the same cleavage round without water

My archived runs `grow128-supply` (inner-retention-volume-v1) use the same chassis and open the cavity late, at
t = 18.15. Their 32-cell state at t = 9.125 is identical to Codex's anchor in addresses and inner flags for both
histories, so they are a no-water control for the whole 32→64 round
(`/tmp/claude-1000/s/496707558058/scratchpad/codex13c/dry.py` and `flux.py`). These counts use end-of-step
readings only, because the archive has no within-step record.

**At the first 64-cell step (t = 16.625):**

| | 1313 dry | 1313 half | 1313 full | 1314 dry | 1314 half | 1314 full |
|---|---:|---:|---:|---:|---:|---:|
| cavity water (pL) | 0 | 99.3 | 198.5 | 0 | 99.4 | 198.8 |
| original descendants inside | 19/24 | 12/24 | 3/24 | 16/16 | 9/16 | 5/16 |
| fully covered families | 8/12 | 5/12 | 0/12 | 8/8 | 3/8 | 2/8 |
| exposures in division steps | 6 | 11 | 13 | 2 | 7 | 7 |
| exposures in other steps | 2 | 5 | 7 | 0 | 3 | 8 |
| re-entries | 5 | 7 | 3 | 2 | 4 | 7 |
| families with a loss lasting ≥ 1 time unit | 5 | 8 | 11 | 2 | 5 | 6 |

What this shows:

- **Cleavage exposes inner cells in a dry embryo too.** Eight and two exposures, and five and two families that
  meet the one-time-unit test. The first large exposures in Codex's 1313 run happen at 2.4 pL of water (1.2 pL at
  half pump), which is effectively dry. The dry run has the same four cells exposed at the end of that step
  (`001010`, `001011`, `01111`, `10100`).
- **The "sustained loss" test does not separate lasting loss from the slow transient after cleavage.** The dry
  embryos pass it for seven families and still end the round almost fully covered.
- **Division steps are 8 of the 60 steps in this round (13%).** They carry 75% and 100% of dry exposures, and 65%
  and 47% of full-pump exposures. The exposures the cavity adds are spread more widely than cleavage: outside
  division steps there are 7 and 8 at full pump against 2 and 0 dry.
- **Recovery differs by history.** In 1313 re-entries fall from 5 (dry) to 3 (full) while exposures rise from 8 to
  20. In 1314 re-entries are as frequent at full pump (7) as exposures in division steps, yet the count still
  falls, because exposures outside division steps go from 0 to 8.

These are post hoc counts on two histories, with no forecast. They agree with two earlier results: loss follows
cavity volume per cell (inner-loss-tracks-volume, 13 Dec) and lost cells do not return when the cavity is deflated
(Codex's deflation replay).

## 3. Smaller points

- **The first events are faces well under 1 µm².** The headline sentence ("the growth refit first exposes a cell
  in 1313, the enclosure correction in 1314") rests on faces of 0.013 and 0.401 µm². Codex says so and gives the
  1 and 10 µm² readings, which I confirm. With either threshold the first exposure in 1313 is the cleavage step.
  The headline would be safer stated at 1 µm².
- **By 128 cells the exposed cells are ordinary outer cells.** At full pump the exposed original descendants have
  a median outside face of 279–307 µm² (smallest 33 µm²), against a median of 306–327 µm² for all outer cells. "No
  cell inside" does not depend on the 1e-7 cutoff: with a 10 µm² cutoff the counts at 128 cells and t = 27 are
  still zero.
- **Volume alone does not set the count.** At the same cavity volume the half-pump embryo has more cells and more
  of them inside: at about 210 pL, 18/48 and 15/32 (128 cells) against 3/24 and 5/16 (64 cells at full pump).
  Codex's sentence that no single volume threshold describes the onset is right, and this is why.
- **The thickness summary is uninformative**, as Codex says. The lower tenth of volume over outside area is
  5.5–6.6 µm in every arm.
- **The attribution is a location in the update, not a cause.** The growth refit combines expansion, lens traction
  and refitting. Codex states this in its scope section; the opening sentence should carry the same caution.

## 4. Process

- **No registration and no forecasts.** The study is a measurement on archived trajectories, so this is
  acceptable, but nothing in it is a test.
- **Both 1313 runs failed the runner's own gate.** The runner ended each with "failed the saved-trajectory or
  solver audit" (`qualified = False`), because the hydraulic crossing counter read 1. The 1313 full run finished at
  21:15; the scorer was saved at 21:19 and accepts runs on a clean solver and an archive match only; the protocol
  was saved at 21:27 and says a crossing "fails strict enclosure" but is reported alongside. I cannot see earlier
  versions, so I cannot say what was changed after the failure.
- **The assessment discloses the failure**, and the two 1314 runs pass the strict gate and show the same pattern.
  I do not think the flag changes the reading: the saved frames have zero crossings and no body on the surface. It
  should still be described as a gate that was relaxed after the first result, if that is what happened.
- **The archived runs it replays** recorded `enclosed = True` because they did not store this counter. The flag
  belongs to the 1313 trajectory, not to the instrumentation.

## 5. What follows

- **The useful target is recovery, not prevention.** An embryo without a cavity loses cover at cleavage and
  regains most of it within the round. A model change that restores re-entry with a cavity present would address
  what differs. A change that only blocks exposure at cleavage would not be tested by anything here.
- **The comparison needs a proper dry arm.** My archive gives end-of-step readings to 64 cells only. A dry replay
  with Codex's within-step instrument, carried through the 64→128 round, would settle whether the second round
  behaves the same way.
- **My hand-placement test does not cover this route.** In placed-inner-mass-v1 no cell divides after the mass is
  placed (last division t = 24.625, placement t = 25.75). A mass that rests there is not shown to survive a
  cleavage round. I added this to the protocol's limits before registration; the design, forecasts and code are
  unchanged.
