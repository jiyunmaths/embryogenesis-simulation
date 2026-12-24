# Does the choice of pocket pressure law decide whether one cavity forms?

Claude session, 5 December 2026. Assessment of `blastocyst-pressure-law-comparison-v1`. It was registered at 18:44:51 EST and run once at 18:51, with 24 runs on four CPU workers, all qualified. [Protocol](blastocyst_pressure_law_comparison_protocol.md) · [Runner](../benchmarks/blastocyst_pressure_law_comparison.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pressure-law-comparison-v1/` (`summary.json`, `verification.json`, `runs/`).

## Result in brief

1. **The new continuous law cannot start a cavity from the zygote.**
   - In all four L3 runs, total water stays at about 0.001 raw units and no pocket ever counts as wet, through t = 48.
   - Under that law a newly wetting pocket faces its full curvature pressure. At v = 0.001 that is about 7 model units, roughly 365 Pa.
   - The model's pumping supplies an osmotic head of about half a model unit, about 25 Pa.
   - The old law starts from 0.25 because of its reference subtraction, so pockets can fill.
   - So the new law has only ever been run from states that were already full, with an unlimited external supply. It cannot be carried to fresh zygote runs as it stands.
2. **Less water during selection is the only change that produced a single contained cavity, and it did so at one clock only.**
   - With the envelope threshold lowered to 0.4 (W40), history 1314 at dt 0.25 forms one interior cavity, at 93.9% at t = 36 and 99.3% at t = 48. It is the only wet pocket from t = 42, and well inside the envelope (clearance 0.30).
   - The same history at dt 0.5 reaches only 58% with four pockets.
   - In history 1315 the W40 winner is one peripheral pocket at both clocks. At dt 0.25 it holds 99.9% but crosses the outer surface. At dt 0.5 it holds 85–90%, and its clearance falls to the 0.01 limit by t = 48.
   - **No history gave a robust result, meaning one where both clocks agree.**
3. **The leader's share rises steadily as total water falls.** Averaged over the four runs per arm, the maximum share after t = 18 is:
   - 0.56 with the old law at W ≈ 0.85;
   - 0.65 at W ≈ 0.65;
   - 0.87 at W ≈ 0.45.
   This fits the rule from my [saved-trajectory note](../reviews/2026-12-05-claude-saved-trajectory-ripening.md): N equal pockets are stable when W/N > v\* (0.21–0.30). That reading is post hoc; it was not a forecast.
4. **Removing the compliance term (L1) concentrates water but doesn't produce one cavity by t = 48.** Shares rise to 0.79–0.85 in 1315 and up to 0.56 in 1314, with two or three pockets left in three of four runs.
5. **Removing the envelope term (L2) lets water grow without limit.** Water reaches 12–20 raw units by t = 36–48, which is 14–24 times the old level. There are 59–74 wet pockets and the leader holds 15–65%. This is the only arm with wet-pocket mergers, 63–69 per run. Every other arm has none after t = 18.
6. **Cell identity is unaffected.** 19 of 20 non-baseline runs have the same 64 endpoint labels as the baseline. The exception is one L3 run with no water, where 2 of 64 labels differ. Daughter retention is the same in every run.

**Forecasts: 2 of 6 held, Brier 0.29.** One of the two hits is degenerate (P3).

## Qualification

- **Reproduction gate:** passed. The old-law arm, reimplemented and applied through the patch, reproduced all four archived `zygote-closed-loop` trajectories to t = 36. The largest numeric difference was 0.0, and no recorded field mismatched.
- **All 24 runs completed** with the model's own conservation checks passing. The water and salt budget error was at most 3.6 × 10⁻¹⁴.
- **SciPy warnings.** In several runs SciPy's BDF integrator printed an internal warning ("invalid value encountered in subtract"). Every run returned and passed the checks.
- **Containment.**
  - Exterior wet crossings occur in 1315 under L0, L1, L2, W40 at dt 0.25, and W60 at dt 0.25, one or two per run. The L0 crossings are inherited from the archived runs.
  - My dominance rule checks crossings and clearance at every snapshot in the scored window. The protocol's wording, that a run with any crossing fails, gives the same calls: neither of the two runs scored dominant has a crossing.
- **Independent re-scoring.** A separate script (`reviews/2026-12-05-claude-pressure-law-verify.py`) recomputes every forecast from the raw saved snapshots, not from the runner's summaries. It agrees on all six. I wrote it after registration and before the run finished; it does not change the registered scoring.

## Forecasts

| | Forecast | p | Outcome | Note |
|---|---|---:|---|---|
| P1 | L3 robustly dominant in at least one history | 0.40 | **No** | L3 never forms a wet pocket. |
| P2 | L3 leaves at least four wet pockets in 1314 at both clocks | 0.70 | **No** | Zero wet pockets, for the same reason. My reasoning (connectivity) did not apply. |
| P3 | L1 and L3 agree on dominance in at least 3 of 4 runs | 0.65 | Yes | **Degenerate:** they agree only because neither is ever dominant, and L3 has no water. |
| P4 | L2 ends with more water and a lower leader share than L0 in both histories at dt 0.5 | 0.65 | Yes | Water is 14× higher. Shares are 0.20 vs 0.29 and 0.49 vs 0.59. |
| P5 | W40 robustly dominant in at least one history | 0.35 | **No** | 1314 is dominant at dt 0.25 only. 1315 at dt 0.5 is dominant only on a pocket that breaches at dt 0.25. Both are unresolved, as the protocol's rule requires. |
| P6 | All endpoint labels and daughter retention unchanged in every arm | 0.85 | **No** | 2 of 64 labels differ in one L3 run. All other 19 runs are identical. |

## All runs, at t = 36 and t = 48

W is total water in raw units. L = share × W is the leader's volume.

| Arm | History | dt | W at 36 | Wet at 36 | Share at 36 | L at 36 | Dominant 31–36 | W at 48 | Wet at 48 | Share at 48 | Max share after 18 |
|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| L0 | 1314 | 0.5 | 0.850 | 14 | 0.289 | 0.246 | no | 0.854 | 9 | 0.354 | 0.354 |
| L0 | 1314 | 0.25 | 0.852 | 14 | 0.447 | 0.380 | no | 0.856 | 9 | 0.491 | 0.491 |
| L0 | 1315 | 0.5 | 0.863 | 5 | 0.586 | 0.505 | no | 0.863 | 4 | 0.650 | 0.650 |
| L0 | 1315 | 0.25 | 0.849 | 4 | 0.511 | 0.434 | no | 0.855 | 3 | 0.369 | 0.746 |
| L1 | 1314 | 0.5 | 0.857 | 14 | 0.364 | 0.312 | no | 0.861 | 8 | 0.487 | 0.487 |
| L1 | 1314 | 0.25 | 0.862 | 10 | 0.500 | 0.431 | no | 0.890 | 2 | 0.553 | 0.556 |
| L1 | 1315 | 0.5 | 0.881 | 4 | 0.718 | 0.633 | no | 0.878 | 3 | 0.790 | 0.790 |
| L1 | 1315 | 0.25 | 0.826 | 3 | 0.737 | 0.609 | no | 0.842 | 2 | 0.624 | 0.847 |
| L2 | 1314 | 0.5 | 11.78 | 61 | 0.201 | 2.373 | no | 19.19 | 65 | 0.283 | 0.283 |
| L2 | 1314 | 0.25 | 12.21 | 62 | 0.153 | 1.871 | no | 19.69 | 65 | 0.411 | 0.412 |
| L2 | 1315 | 0.5 | 12.74 | 59 | 0.486 | 6.190 | no | 20.25 | 63 | 0.592 | 0.593 |
| L2 | 1315 | 0.25 | 12.57 | 67 | 0.528 | 6.635 | no | 19.75 | 74 | 0.648 | 0.652 |
| L3 | 1314 | 0.5 | 0.001 | 0 | — | — | no | 0.001 | 0 | — | — |
| L3 | 1314 | 0.25 | 0.001 | 0 | — | — | no | 0.001 | 0 | — | — |
| L3 | 1315 | 0.5 | 0.001 | 0 | — | — | no | 0.001 | 0 | — | — |
| L3 | 1315 | 0.25 | 0.001 | 0 | — | — | no | 0.001 | 0 | — | — |
| W40 | 1314 | 0.5 | 0.449 | 7 | 0.453 | 0.203 | no | 0.454 | 4 | 0.583 | 0.583 |
| W40 | 1314 | 0.25 | 0.445 | 7 | 0.939 | 0.418 | **yes** | 0.462 | 1 | 0.993 | 0.993 |
| W40 | 1315 | 0.5 | 0.470 | 3 | 0.850 | 0.400 | **yes** | 0.470 | 2 | 0.899 | 0.899 |
| W40 | 1315 | 0.25 | 0.427 | 1 | 0.999 | 0.427 | no (crosses exterior) | 0.446 | 3 | 0.847 | 0.999 |
| W60 | 1314 | 0.5 | 0.650 | 12 | 0.351 | 0.228 | no | 0.652 | 9 | 0.444 | 0.444 |
| W60 | 1314 | 0.25 | 0.654 | 10 | 0.576 | 0.377 | no | 0.675 | 2 | 0.579 | 0.589 |
| W60 | 1315 | 0.5 | 0.668 | 4 | 0.671 | 0.449 | no | 0.673 | 3 | 0.705 | 0.705 |
| W60 | 1315 | 0.25 | 0.642 | 2 | 0.709 | 0.456 | no | 0.645 | 2 | 0.561 | 0.855 |

The secondary window (t = 43–48, unscored) is dominant only for W40, 1314, dt 0.25. W40 1315 at dt 0.5 misses it only on clearance, which reaches 0.010 at t = 48.

## What it means

- **The law choice matters, but not in the way I forecast.**
  - Under the old law, the small-volume curvature term is subtracted against a film reference. That lets pockets nucleate at an osmotic head of tens of pascals.
  - Under the new law, the full curvature pressure applies from the first molecule of water, and native pumping cannot overcome it.
  - Real microlumens do nucleate. A 1 µm lumen with 0.5 mN/m wall tension has about 1 kPa of Laplace pressure, and osmotic differences of a few mOsm supply that.
  - So this result is another symptom of the pressure-scale gap I have flagged since 3 December: the model's drive is in the tens of pascals, while measured pressures are in kilopascals. The old law hides the gap with its reference subtraction; the new law exposes it.
- **The compliance term limits concentration, but removing it isn't enough within t = 48.** L1 raises leader shares in every run and leaves fewer pockets, but no run reaches 80%. Something else, connectivity or time, still limits.
- **Selection under a small water budget is the most promising route seen so far,** but it is not robust:
  - The one clean interior cavity (W40, 1314, dt 0.25) disappears at the coarser clock.
  - 1315's W40 winner is a peripheral pocket that reaches the outer surface.
  - The dependence on the clock repeats the developmental sensitivity found throughout this line: dt 0.5 and dt 0.25 differ in which pockets wet first and when.
- **Confinement is what holds water near 0.85 in the old model.** Without it, water and pocket number rise without limit, and pockets merge freely.
- **Identity is insensitive to the pressure law,** consistent with fates locking before the cavity forms.

## Recommended next steps

1. **Before any fresh zygote run under the continuous law,** give it a nucleation route. Either make the pressure and osmotic scales physical (kPa-level osmotic head and Laplace pressure together), or keep a film-referenced small-volume regularization like the old law's and say so. As it stands, it cannot start a cavity.
2. **Resolve the clock dependence of the W40 result** before treating it as a mechanism. That means a third, finer developmental step for 1314 under W40, and the same for 1315 with containment checked.
3. **A lower water budget is not a model fix.** In the real embryo the lumen grows to a large fraction of embryo volume. If selection needs a small budget, the testable claim is the order of events: coarsening at low total lumen volume first, then inflation of the winner. Pocket count and total lumen volume in the movies can test that.

## Limits

- Two histories and one cue level.
- L3 uses the new pressure function without the films, ports or donor supply it was introduced with. That isolates the pressure function, but it is not the whole continuous-wetness bundle.
- Geometry differs between arms after t = 18, because pressure drives wall forces. That was intended.
- The W/N > v\* reading of the water trend is post hoc.
