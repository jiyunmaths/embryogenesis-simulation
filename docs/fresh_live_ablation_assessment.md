# Live 3D removal reproduces the recorded-geometry recruitment outcomes

All four preselected live removals reached $t=31.5$ with 60 cells.
The same two intermediate mothers in history 1305 replenished the
removed profile in the live and recorded-geometry runs. Both daughters
of each mother had the target profile from birth through $t=31.5$.
Histories 1304 and 1306 reproduced the absence of recruitment in their
matched recorded-geometry runs. Recruitment after physical removal was
therefore demonstrated in one of the three independent histories tested
in this pilot.

## Matched comparisons

- **Live removal.** At the registered time, remove the two target phase
  fields and their marker and ligand amounts. Let the surviving fields
  move, exchange ligand and divide under the original feedback-off
  force law.
- **Recorded-geometry removal.** Remove the same two cells and their
  chemical contents from the reaction and transport system. Use the
  undepleted trajectory's time-varying volumes and surviving contacts.
  This control allows signaling and scheduled division to continue
  while holding the geometry to the recorded course.
- **Undepleted sham.** Follow the same cue and history with all cells
  present. This supplies the comparison profile for each daughter
  and the original profile proportion. The deletion-only column
  excludes the four descendants of the removed mothers from the sham
  counts. It gives the arithmetic baseline for the proportion without
  a chemical response.

A recruitment call required an intermediate mother at removal, both
daughters in the target profile at birth and throughout the audited
steps to $t=31.5$, and at least one sham daughter ending in another
profile. Counts and proportions in the table refer to the depleted
founder lineage. All four runs used a first-cleavage cue of $3\times
10^{-5}$. The cue favored the founder that was later depleted.

| History / founder | Removed at $t$ | Removed addresses | Recruited mother in both removals | Target share, sham | Deletion only | Live and recorded removals |
|---|---:|---|---|---:|---:|---:|
| 1304 / 0 | 19.275 | N-high `00010`, `01010` | None | 24/32 (75.00%) | 20/28 (71.43%) | 20/28 (71.43%) |
| 1305 / 0 | 18.900 | G-high `00110`, `00111` | `00010` | 14/32 (43.75%) | 10/28 (35.71%) | 12/28 (42.86%) |
| 1305 / 0 | 18.900 | N-high `01100`, `01101` | `00101` | 18/32 (56.25%) | 14/28 (50.00%) | 16/28 (57.14%) |
| 1306 / 1 | 21.300 | G-high `10101`, `11000` | None | 4/32 (12.50%) | 0/28 (0.00%) | 0/28 (0.00%) |

The two recruited families brought the target shares to within 0.90
percentage points of the sham. The G-high share stayed slightly below
the sham and the N-high share slightly exceeded it.

## How live geometry affected the comparison

| Removal | Positive endpoint edges absent on recorded geometry | Sum of their conductances | Original removed-core voxels reoccupied at endpoint |
|---|---:|---:|---:|
| 1304 N-high | 19 | 1.72032 | 0.266% |
| 1305 G-high | 2 | 0.01902 | 0% |
| 1305 N-high | 26 | 0.46994 | 2.556% |
| 1306 G-high | 0 | 0 | 0% |

Each edge is a distinct pair of surviving endpoint cells with positive
live conductance and zero conductance on the recorded geometry.
Reoccupation counts original removed-core voxels occupied by a
surviving phase at or above 0.5. Both measures describe the endpoint.
Across the 32 candidate-mother observations, the two removal branches
differed by at most $2.97\times10^{-4}$ in the mean ligand change
relative to sham over the first 0.30 time units, using the finer replay.
For the two recruits, live and recorded changes were +0.10083 and
+0.10102 for the G-high removal, and −0.13607 and −0.13599 for the
N-high removal, respectively.

The same-cell recorded-geometry control already reproduced the
recruitment and proportion shifts after physical excision. This
establishes that the tested mechanical response to removal was
unnecessary for those outcomes. Live remodeling did add contacts in
three cases, including a case with no recruitment. The effect of other
mechanical regimes and of biological injury responses remains open.

## Qualification and scope

Each live branch passed the registered audit through the first
surviving division and completed all 30 surviving mother divisions.
Chemistry replays at 0.001875 and 0.0009375 agreed on candidate
recruitment and both daughter labels at birth and at the endpoint.
The largest ligand-budget residual among the live replays was
$1.08\times10^{-13}$ rounded up. This audit refines chemistry on the
recorded live geometry. The mechanical grid and timestep were held
fixed. Excision is instantaneous and omits debris and injury
responses. The four conditions were preselected from an earlier study,
so their recruitment count is descriptive for this pilot.

[Protocol](fresh_live_ablation_protocol.md) ·
[Source holdout assessment](fresh_depletion_matched_schedule_assessment.md) ·
[Run registration](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-live-ablation-v1/registration.json) ·
[1304 N-high audit](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-live-ablation-v1/h1304/3e-05_favor0-l0-N_high/comparison.json) ·
[1305 G-high audit](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-live-ablation-v1/h1305/3e-05_favor0-l0-G_high/comparison.json) ·
[1305 N-high audit](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-live-ablation-v1/h1305/3e-05_favor0-l0-N_high/comparison.json) ·
[1306 G-high audit](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-live-ablation-v1/h1306/3e-05_favor1-l1-G_high/comparison.json)
