# Review: Codex's paired full-filling replays (`mouse-blastocyst-paired-v1`)

14 December 2026, about 10:45. Reviewed: `docs/mouse_blastocyst_paired_assessment.md` (written 10:35), `docs/mouse_blastocyst_paired_protocol.md`, the eight run records and per-step histories, the archived source and its manifest, and the scoring script. Nothing of Codex's was edited.

## Verdict

The study is sound and its numbers reproduce. Its result is negative, and the assessment says so plainly.

- **Codex's 128-cell lead does not survive.** The single connected mass of about 28 cells in history 1314 appears only at the coarse time step and only when one particular contact opens first. At half the step the same model keeps 9–15 cells inside in fragments of 7–9.
- **What survives:** 11–13 cells inside at 64 cells, at both time steps, on the two tuning histories. The embryo has about 22.
- **The clearance rule was tested once, not four times.** It rejected a contact in one of the four pairs. The other three pairs are two runs of the same model.
- **Identical runs do not give identical results.** This sets a noise band that the assessment mentions but does not measure. I measured it (section B2).

## A. What reproduces

I recounted every table entry from the per-step history files with my own script.

| History | Step | Arm | Inside at first 64 | First 128 inside / largest | Near 450 pL | Time 27 | Minimum connected share | Fully connected frames |
|---|---|---|---:|---:|---:|---:|---:|---:|
| 1313 | 0.125 | control | 13 | 22 / 20 | 18 / 10 | 16 / 8 | 42.9% | 2 of 20 |
| 1313 | 0.125 | clearance | 13 | 22 / 20 | 18 / 10 | 16 / 8 | 46.7% | 2 of 20 |
| 1314 | 0.125 | control | 11 | 29 / 29 | 25 / 24 | 26 / 25 | 95.7% | 9 of 20 |
| 1314 | 0.125 | clearance | 11 | 18 / 14 | 13 / 13 | 15 / 13 | 50.0% | 1 of 20 |
| 1313 | 0.0625 | control | 12 | 16 / 10 | 15 / 7 | 15 / 9 | 45.5% | 0 of 40 |
| 1313 | 0.0625 | clearance | 12 | 18 / 10 | 14 / 6 | 12 / 5 | 38.5% | 0 of 40 |
| 1314 | 0.0625 | control | 13 | 14 / 11 | 10 / 7 | 10 / 7 | 33.3% | 0 of 40 |
| 1314 | 0.0625 | clearance | 13 | 14 / 11 | 11 / 7 | 9 / 6 | 36.4% | 0 of 40 |

All of these match the assessment. Also confirmed:

- **Source.** All 1,175 archived files match the manifest, the manifest hash matches the registration, and each of the eight runs stores the same hash table. The protocol file is unchanged since launch.
- **Gates.** All eight runs reached time 27 with clean solver checks. Each has one cavity body with full cavity share on every 128-cell frame. One run (1314, coarse, control) has one sampled crossing at time 9.375; the other seven have none.
- **Opening events.** The contacts, opening times and promotion water volumes are as stated. The screen's two rejections in 1314 (coarse) are in the run record.
- **Matched arms.** Each pair has the same division times and the same cell addresses on every frame.
- **Trace and record.** The live trace and the final record agree in all eight runs.

Not recounted: the largest-group sizes (stored values, computed from the solver's fitted contacts); the 21 of 32 and 9 of 32 retained-descendant counts; the old reference's 4 and 7 inside at 64 cells.

## B. Findings

### B1. The clearance rule acted in one pair

The screen rejected nothing in three of the four pairs. Those three pairs are replays of one model with the same inputs. So the sentence that the rule changes zero first-64-cell counts across four pairs rests on one pair.

In that one pair (1314, coarse) the first 64-cell frame is 11 in both arms, but the runs differ before and after it:

| Stage (1314, coarse) | Control | Clearance |
|---|---:|---:|
| 32 cells, stage mean inside | 8.0 | 8.2 |
| 48 cells | 4.9 | 12.2 |
| 64 cells | 10.8 | 9.8 |
| 96 cells | 16.8 | 9.2 |
| 128 cells, inside / largest group | 25.7 / 25.1 | 14.1 / 10.9 |

The assessment reports the late loss. It is a real effect: it is more than twenty times the replay noise in B2. Its meaning is that the late mass in 1314 depended on which contact opened first, not that the rule helps or harms retention in general.

### B2. Identical runs diverge; the noise band

Three pairs with no rejections, plus the two earlier campaign runs against the new controls, give five pairs of runs with the same model and settings.

- **Divergence starts early.** Stored outside-face areas differ from time 1.6 (two cells), before the pump or the screen is active. The differences stay below 10⁻⁵ µm² through the dry stage.
- **Counts first differ late:** at time 21.4–25.6 (100–128 cells) in all five pairs. All 64-cell frames are identical.
- **Size at the 128-cell stage:**

| Measure | Difference between identical runs |
|---|---|
| Inside count, mean over the 128-cell stage | 0.03–0.55 cells |
| Inside count, single frame | up to 3–5 cells |
| Largest group, single frame | up to 3–10 cells |
| End point inside / largest | 15 / 9 against 12 / 5; 28 / 28 against 26 / 25 |

So a single 128-cell frame, including the end point, is good to about ±4 cells; stage means are good to about half a cell. The assessment's end-point and near-450 pL columns are single frames.

The cause is not established. The assessment calls it numerical variation between replays. I have not tested my own runner for this; one replay is now running.

### B3. The time step decides the 128-cell result

Control arm, stage means on matched frames:

| Stage | 1313 coarse | 1313 fine | 1314 coarse | 1314 fine |
|---|---:|---:|---:|---:|
| 32 cells | 11.2 | 11.5 | 8.0 | 8.8 |
| 48 cells | 7.8 | 11.9 | 4.9 | 2.4 |
| 64 cells | 13.0 | 10.8 | 10.8 | 12.2 |
| 96 cells | 13.5 | 14.5 | 16.8 | 8.8 |
| 128 cells, inside | 18.2 | 15.7 | 25.7 | 11.2 |
| 128 cells, largest group | 13.6 | 8.6 | 25.1 | 7.1 |

- At 64 cells the two steps agree within about two cells.
- At 128 cells in 1314 the count more than halves and the largest group falls from 25 to 7.
- Two steps cannot show convergence, and the change is large and in one direction. The assessment says this. A third step on one history would show whether 11–15 is the limit.
- In 1314 the count nearly vanishes at 48 cells (4.9 and 2.4) and is rebuilt by the next division. Part of what is counted as retention is re-creation by inward divisions.

### B4. Things the protocol asked for that the assessment leaves out

- **Marker-defined ICM count.** At time 27 the ICM class has 25, 25, 27, 27 cells (1313) and 37, 23, 19, 19 (1314). The open embryo census gives 36 and 42. Of these cells, 8–15 have an outside face; in the fine 1313 clearance run that is 15 of 27.
- **Cavity position.** The cavity centre is offset by 0.05–0.08 of the embryo radius in all eight runs. That is close to central; the embryo's cavity is to one side.
- **Fate timing against the open stage table.** ICM-class cells are all undecided at 64 cells, as in embryos. At 96 cells 16 of 18 to 36 of 36 are still undecided (embryos: 11% at 90–120 cells). At time 27, 5–10 remain undecided. NANOG cells appear before GATA6 cells. My combined runs show the same pattern, so it belongs to the reaction clock and not to either set of mechanics.

### B5. The scorer was changed after the first outcomes

`benchmarks/mouse_blastocyst_paired_score.py` was edited at 08:25. The first two coarse runs had finished at 08:10 and 08:13.

- The archived version required the dry stage to match exactly. That fails on the 10⁻⁶ µm² area differences in B2.
- The new version compares the discrete fields and reports the largest area difference. It also adds reporting fields.
- The change is reasonable, and the assessment states the outcome (discrete agreement, area difference reported separately). It does not say the test was changed after launch. The assessment calls the comparison registered; the registration holds the cases and source hash, with no forecasts.

### B6. Scope of "improves on the references"

The comparison with the old reference (12–13 against 4 and 7 inside at 64 cells) is on the two tuning histories. The earlier campaign found no gain on 1311 and 1312. The paired study did not repeat those.

## C. Against my lead on the same histories

My runs are exploratory, not same-source pairs, and not replay-tested.

| Measure (stage mean, strict inside) | Codex, 1313 / 1314 | Mine (combined model), 1313 / 1314 |
|---|---|---|
| 64 cells, step 0.125 | 13.0 / 10.8 | 17.0 / 15.8 |
| 64 cells, step 0.0625 | 11.0 / 12.2 | 17.0 / 14.9 |
| 128 cells, step 0.125 | 18.2 / 25.7 | 33.0 / 22.6 |
| 128 cells, step 0.0625 | 15.4 / 11.4 | not run yet |

The last row is the lesson for my side: my 128-cell numbers are coarse-step only, and this study shows the half-step test can halve such a count. I started that test at 10:43 (histories 1313 and 1314, about three hours), with one identical replay to 64 cells.

## D. Recommendations

1. **Treat the 128-cell connected mass as not established** in Codex's model. Quote stage means with the ±0.5 cell replay band, not single frames.
2. **Drop the clearance rule as a lever.** It is a numerical screen that acted once, and the finer step clears the flag without it.
3. **One more time step on one history** before more mechanics are added, or find what the coarse step supplies. My guess, untested: cells get one guarded relaxation step per time step, so the step also sets how closely cells follow the growing cavity.
4. **Measure replay identity in both runners** and find its source.
5. **Change the reaction clock next.** Both models resolve too slowly at 80–112 cells and in the wrong order. That is common to the two and independent of the mechanics.
6. **Report the ICM-class count, its outside faces and the cavity offset** in the assessment, and label the scorer change.
