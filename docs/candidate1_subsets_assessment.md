# Two kinetic changes advance the appearance of both marker states

Two of the 18 changes in the earlier circuit switch were sufficient for NANOG-dominant and GATA6-dominant cells to appear together near 24 hours in 27 of 48 fresh preparations. The full switch did so in 2 of the same 48. By 40 hours these counts were 47 and 48. A third change raised early coexistence to 43/48. A different four-change combination gave 48/48 at both times.

## What counted as success?

Each preparation started with 16 coexpressing cells and a shared, evolving ligand. At the scored reading, at least two cells had to be NANOG-high/GATA6-low and at least two others GATA6-high/NANOG-low. Each marker's high and low cutoffs remained at 80% and 10% of its original published upper bound throughout. All arms used the same noise and ERK sensitivity draws within a history. The two readings were 23.64 and 39.82 hours after the sustained kinetic switch, using the inherited 2.3-hour NANOG half-life. The experiment tested population-level marker coexistence. It did not follow divisions or challenge the cells after restoring their original kinetics. [Registered protocol](candidate1_subsets_protocol.md)

## Independent confirmation

| Changes at their original strengths | Mixed near 24 h | Mixed near 40 h | Mixed at both readings | Mixed at every reading between them |
|---|---:|---:|---:|---:|
| Unchanged | 0/48 | 0/48 | 0/48 | 0/48 |
| All 18 | 2/48 | 48/48 | 2/48 | 1/48 |
| `vsn1` | 0/48 | 36/48 | 0/48 | 0/48 |
| `Kin2, vsn1` | 27/48 | 47/48 | 26/48 | 22/48 |
| `Kag2, Kin2, vsn1` | 43/48 | 48/48 | 43/48 | 40/48 |
| `Kaf, Kin2, va, vsn1` | 48/48 | 48/48 | 48/48 | 48/48 |
| Eight changes¹ | 48/48 | 48/48 | 48/48 | 48/48 |

¹ `Kaf, Kag2, Kin2, kdfr, va, vsfr2, vsg2, vsn1`. The final column requires coexistence at every saved sample, about 25 minutes apart. Individual cells could change state between samples or take another cell's place in a group.

![Confirmation counts for the selected kinetic changes, with Wilson intervals across preparations.](figures/candidate1_subsets.png)

The smallest confirmed combination meeting the prespecified frequency targets (at least 24/48 near 24 h and 44/48 near 40 h) was the pair. At the early reading it gained 25 preparations relative to the full switch and lost zero, a paired difference of 52 percentage points (95% paired bootstrap interval 38–67). At the later reading it lost one. The 95% Wilson interval for the pair's early rate spans 42–69%, so the population rate could still be below one half. A 48/48 result has a 95% Wilson lower bound of 93%.

## Which parameters account for early coexistence?

- **The pair acts through two terms controlling NANOG.** Increasing `vsn1` to 1.750 times its original value increases the ERK-inhibited contribution to NANOG production. Lowering `Kin2` to 0.536 times its original value lets GATA6 repress NANOG at a lower GATA6 level. Together they allow opposing cells to reach the marker bands earlier. Alone, neither produced early coexistence in any of the 48 histories. Only `vsn1` alone commonly produced both states near 40 h (36/48).
- **The third change improves early coexistence.** Raising `Kag2` by a factor of 1.251 raises the GATA6 concentration needed for half-maximal self-activation. Adding it to the pair moved the early count from 27 to 43. Removing `Kin2` from the triple left 0/48 early successes, and removing `vsn1` left 7/48. The three-change set produced median counts of seven NANOG-dominant and eight GATA6-dominant cells per preparation near 40 h.
- **The four-change set takes another route.** It keeps the pair, lowers `Kaf` to 0.669 (less NANOG is needed for ligand production), and lowers `va` to 0.560 (slower ERK activation at a given receptor and ligand level). Removing either `Kaf` or `va` from this set eliminated early successes. Removing `Kin2` also eliminated them. Removing `vsn1` left 10/48. All 48 intact four-change preparations kept both groups at every reading between the deadlines, with median counts of three NANOG-dominant and 11.5 GATA6-dominant cells near 40 h. A rule requiring two of each allows this GATA6 skew.
- **Some of the original 18 changes delay coexistence in combination.** Restoring either `Kag1` or `vsg1` alone to its original value while retaining the other 17 raised the early count from 2/48 to 31/48. Both deletions still gave 48/48 by 40 h. Conversely, restoring `Kin2` alone in the full switch took the late count from 48 to zero. These comparisons refer to those specific backgrounds and strengths.

## Contributions of all 18 factors

Each entry gives successful preparations near 24 h and 40 h, in that order, out of the same 48. “Only this change” starts from the unchanged circuit. “Other 17 changes” restores only the named parameter in the full switch.

| Parameter | Multiplier | Only this change (24 h, 40 h) | Other 17 changes (24 h, 40 h) |
|---|---:|---:|---:|
| `Kaf` | 0.669 | 0, 0 | 0, 1 |
| `Kag1` | 1.431 | 0, 0 | 31, 48 |
| `Kag2` | 1.251 | 0, 0 | 0, 1 |
| `Kan` | 0.512 | 0, 0 | 4, 48 |
| `Kig` | 1.284 | 0, 0 | 2, 30 |
| `Kin1` | 0.560 | 0, 1 | 12, 48 |
| `Kin2` | 0.536 | 0, 0 | 0, 0 |
| `kdf` | 1.114 | 0, 0 | 2, 48 |
| `kdfr` | 1.587 | 0, 0 | 9, 48 |
| `va` | 0.560 | 0, 0 | 8, 46 |
| `vin` | 1.523 | 0, 0 | 7, 48 |
| `vsf` | 1.320 | 0, 2 | 0, 46 |
| `vsfr1` | 1.317 | 0, 1 | 0, 48 |
| `vsfr2` | 1.876 | 0, 0 | 0, 43 |
| `vsg1` | 0.702 | 0, 0 | 31, 48 |
| `vsg2` | 1.202 | 0, 1 | 0, 3 |
| `vsn1` | 1.750 | 0, 36 | 0, 18 |
| `vsn2` | 0.998 | 0, 0 | 2, 48 |

## What the test resolves

The early mixed-state outcome can be obtained without changing most of the circuit. Faster appearance and balanced proportions are distinct properties even in this single model. In an additional timing check, none of the selected sets or controls produced even one GATA6-dominant cell at any saved sample through 8 hours (last reading 7.88 h). The earlier experimental timing discrepancy therefore remains. Measuring individual-cell persistence after the switch is withdrawn would address a different question about commitment.

## Selection, numerical checks and records

The discovery run tested 1,150 distinct combinations on 12 histories, including all 18 singles, 153 pairs and 816 triples, and a backward search from the full switch. The larger subsets were sampled along that search. The finalists and their constituent-removal controls were frozen before evaluating 56 arms on 48 fresh histories. Across those 56 arms, at most one history per arm and deadline changed its result when the timestep was halved. The selected sets and both controls had identical individual-history calls at the two timesteps. The original stepper reproduced all selected-arm class calls for the audited history, with maximum absolute marker discrepancy below 3.5 × 10⁻¹³ across all 56 arms. Replaying the archived controls reproduced every marker class on the 24 parent histories at both timesteps. An initial exponent check stopped the first launch before scoring. The corrected implementation uses the original circuit's Hill exponent of three for ERK repression of NANOG. [Amendment](../archive/study-launches/2026-11-24-candidate1-subsets/registration_amendment.md) · [Selection](../archive/study-reviews/2026-11-24-candidate1-subsets/selection.json) · [All confirmation counts](../archive/study-reviews/2026-11-24-candidate1-subsets/confirmation.json) · [Independent stepper and paired comparisons](../archive/study-reviews/2026-11-24-candidate1-subsets/audit.json) · [Cell-count and 8 h checks](../archive/study-reviews/2026-11-24-candidate1-subsets/selected_outcomes.json)

The per-history simulations are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/candidate1-subsets-v1/confirmed/`. The [screen and confirmation code](../benchmarks/stage_response/candidate1_subsets.py), [audit](../benchmarks/stage_response/candidate1_subsets_audit.py) and [figure script](../benchmarks/stage_response/candidate1_subsets_report.py) are included with the project.
