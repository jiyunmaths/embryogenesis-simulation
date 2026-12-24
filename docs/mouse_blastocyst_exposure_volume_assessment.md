# Sustained exposure of original inner lineages during cavity filling

All 12 primary comparisons and four full-filling repeats passed through time 25.625, with 128 cells at the endpoint. The four holds near 199 pL had zero sustained episodes at the 1 µm² cutoff. The 350 pL hold allowed new sustained exposure after the plateau began in three of four comparisons. First onset across all eight full-filling runs fell between approximately 292 and 335 pL and varied across histories, timesteps and repeat runs. [Protocol](mouse_blastocyst_exposure_volume_protocol.md)

## First sustained exposure

An episode requires at least 1 µm² of exterior face area in the same original-lineage descendant for one full model time unit at saved observations. The bracket runs from the sample before onset to the first sample of that episode. The confirmation arrives one unit later. In each full-filling arm below, the first qualifying exposure was visible immediately after the cleavage refit. That refit precedes the step's influx, so the left edge of the bracket records the cavity volume at the beginning of the cut step.

| History | Mechanical step | First onset on full filling | New affected families, full fill / ~199 pL / 350 pL | Families first affected during the 350 pL plateau |
| --- | ---: | --- | --- | ---: |
| 1401 | 0.125 | 292.059–295.524 pL at 92 cells | 4/9 · 0/9 · 4/9 | 1 |
| 1401 | 0.0625 | 333.642–335.375 pL at 104 cells | 3/9 · 0/9 · 2/9 | 1 |
| 1402 | 0.125 | 319.885–323.351 pL at 100 cells | 2/8 · 0/8 · 1/8 | 0 |
| 1402 | 0.0625 | 319.885–321.618 pL at 100 cells | 3/8 · 0/8 · 2/8 | 1 |

The 350 pL arm shares the full-filling path through time 22 and therefore shares earlier exposure opportunities. All three newly affected families during plateau first showed the qualifying face at a cleavage refit. In 1401 at step 0.125, one daughter from a plateau event remained exposed through the endpoint. The other three 350 pL arms had zero endpoint descendants with an exposure continuous over the preceding model time unit.

At the native inside/outside cutoff, two to three families in each 199 pL arm had new one-unit episodes. Their areas fell below the primary requirement during the episode. Using a 10 µm² cutoff, 1401 had a qualifying full-filling event in the same descendant `1000011` at both clocks and in both repeats. Its onset brackets overlapped at 333.643–337.108 and 333.642–335.375 pL. In 1402 the full-filling arms and their repeats had zero episodes at this larger cutoff.

## Coverage at the endpoint

Strict coverage uses the solver's exterior-contact cutoff and counts all descendants of the original 32-cell inner founders. Counts here describe anatomical coverage at one sample. By the end of full filling the cavities held 437.5–447.2 pL.

| History | Mechanical step | Full filling | ~199 pL | 350 pL |
| --- | ---: | ---: | ---: | ---: |
| 1401 | 0.125 | 30/36 | 35/36 | 33/36 |
| 1401 | 0.0625 | 26/36 | 36/36 | 33/36 |
| 1402 | 0.125 | 28/32 | 30/32 | 29/32 |
| 1402 | 0.0625 | 25/32 | 30/32 | 30/32 |

## Repeatability and checks

Both coarse full-filling repeats reproduced the first onset and cell address. Both finer repeats had an earlier qualifying episode than their original run.

| History | Mechanical step | First onset in the full-filling repeat | First exposed descendant |
| --- | ---: | --- | --- |
| 1401 | 0.125 | 292.059–295.524 pL | `1011101` |
| 1401 | 0.0625 | 292.058–293.791 pL | `1011101` |
| 1402 | 0.125 | 319.885–323.351 pL | `1000000` |
| 1402 | 0.0625 | 292.162–293.895 pL | `1011001` |

In 1401, the descendant `1011101` gained exterior area near 294 pL at both timesteps. Its episode in the original finer run lasted 0.6875 time units, while the finer repeat met the one-unit requirement. In 1402, the fine repeat reproduced the episode in `1000000` near 320 pL and added the earlier episode above. The duration and first onset are sensitive to run-to-run variation at fixed settings.

Both timesteps used the same archived 64-cell state within each history. Every hold passed at both the hydraulic and saved geometry observations with maximum drift below 2.23 × 10⁻¹¹ pL. The panel verified that each 350 pL arm reused the corresponding full-filling frames and cleavage snapshots through time 22. An independent reconstruction agreed on the primary and 10 µm² episode scores, plateau checks and checkpoint hashes in all 16 runs. Supplemental workers ran two 1401 branches in parallel. The coordinator's later duplicate dispatches exited at the existing-directory guard. The supplemental runs supplied both qualified results. [Scored results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-exposure-volume-v1/summary.json) · [Independent audit](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-exposure-volume-v1/independent_audit.txt)
