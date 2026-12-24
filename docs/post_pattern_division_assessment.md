# Resolved regulatory profiles persist through the selected division

The registered pilot is complete with numerical acceptance in both conditions.
**Both daughters of the N-high mother and both daughters of the G-high mother
retain their maternal profile at both delayed readouts.** The classifications
agree across all three thresholds and both mechanics timesteps. This is one
reused fresh-origin history (1203), two selected maternal families and four
nested daughters, with no new independent developmental replicate.

[Fixed protocol](post_pattern_division.md) ·
[Production assessment](/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-post-pattern-division/assessment.json) ·
[Review reconstruction](../archive/study-reviews/2026-11-03-post-pattern-division/review.json).

## What was tested

Continue the accepted material-feedback trajectory from t=24 to t=30 without
resetting chemistry, phase corrections, native geometry, inherited capacities
or cumulative budgets. Compare no division with progressive cleavage of stable
N-high lineage `00100` and G-high lineage `00000`, taking 32 cells to 34. Both
conditions use the same N-dependent tension/adhesion and chi=0. Chemical
partition noise is zero; daughter cycles remain disabled.

Both new cleavages finish at t=25.200234375 in the fine run and t=25.2001171875
in the refined run, before the t=27 deadline. The registered first observations
at least one and three units after birth are **t=26.25 and t=28.35**, about 1.05
and 3.15 units after birth. No selected mother is intermediate and no daughter
readout is censored.

| Maternal profile | Daughters retaining profile at the first readout | At the second readout |
| --- | ---: | ---: |
| N-high | 2/2 | 2/2 |
| G-high | 2/2 | 2/2 |

The four daughters also keep their profile at every saved post-birth
observation through t=30, approximately 4.80 units after birth. The no-division
mothers retain their original profiles. Endpoints contain 17 N-high/17 G-high
cells with division, versus 16/16 without it. These counts follow the selected
one-division-per-profile intervention and provide no population-regulation
test or population-level retention rate.

## Continuous expression changes despite retained classifications

Amounts are conservatively partitioned at birth; subsequent concentrations
continue to evolve with chemistry and mechanics. Refined-clock values at the
second readout, t=28.35, illustrate changes hidden by unchanged labels:

| Family and condition | Intracellular N | Intracellular G |
| --- | ---: | ---: |
| N-high, no-division mother | 8.86222 | 0.060381 |
| N-high, daughter `001000` | 9.03654 | 0.056359 |
| N-high, daughter `001001` | 8.95400 | 0.058264 |
| G-high, no-division mother | 0.018239 | 4.35496 |
| G-high, daughter `000000` | 0.015353 | 4.55442 |
| G-high, daughter `000001` | 0.017028 | 4.43825 |

Relative to their birth values, the N-high daughters' N increases by about
1.22% and 2.16%. The G-high daughters' G changes by about -1.01% and +1.58%;
their already low N decreases by about 10.9% and 19.7%. Daughter trajectories
also differ from their matched no-division mothers. These are descriptive
continuous responses to the combined division intervention, not evidence
that a specific stabilizing mechanism has been isolated.

## Numerical acceptance

All four GPU paths, sixteen independent CPU amount references, twenty-four
solver/tolerance comparisons and both saved-data branch audits pass. The
service exits successfully after **5 h 55 min 41 s**, finishing on 3 November
2026 at **02:33:02 EST**. No production failure file is present.

| Check | Largest discrepancy / smallest resolution | Registered limit |
| --- | ---: | ---: |
| Radau/BDF and tolerance comparisons | 9.12e-7 log error | <1e-5 |
| Online versus independent reference | 1.49e-6 log error | <0.001 |
| Selected daughter trajectories across clocks | 4.60e-4 log error | <0.01, with matching labels |
| Whole-history homologous trajectories | 0.0096423 log error | <0.01, with matching labels |
| Per-cell volume error | 2.294% | <5% |
| Minimum equivalent radius | 5.351 voxels | >=4 voxels |

Whole-history maxima include the inherited t=0–24 prefix; the selected-daughter
check covers the post-birth observations. Active-furrow, 34-cell and final
checkpoint/original-force probes pass. Both mothers complete abscission on the
same update within each clock: completed time steps go from 32 to 34 cells.
The conservative birth maps include the intermediate 33-cell state without
elapsed time between the two events.
Connectivity, boundary, positivity, zero-clipping, amount/capacity partition,
chemical substep and cumulative-budget checks also pass. The separate review
checks all 229 pinned files (10.62 GB), reconstructs the four path summaries, matches
the initial physical/chemical states (allowing only the declared due-time
intervention), and independently reconstructs delayed labels and concentrations.
The original production arrays and audits remain unchanged.

## Shape and spatial organization

At t=30 in the refined run, the axis ratio is **1.137594 with division** and
**1.143728 without division**, a decrease of 0.536%. Chemical spatial
correlation excluding sisters is **0.094140 versus 0.092177**, a difference
of 0.001963. The conductance sum rises by about 7.89% with division, but the
number of cells and available contact edges also changes. These descriptive
effects do not establish substantial sorting or a chemically selected new
tissue axis.

## Scientific conclusion and remaining gap

The accepted result is **conditional regulatory-profile retention across one
actual division in a continuing, mechanically evolving tissue**. It closes the
zero-eligible-mother gap in the capped fresh cohort and demonstrates later
retention beyond the birth copy. The surrounding signaling network and
regulatory dynamics remain active throughout; autonomous memory, commitment,
biological identity and multigeneration inheritance are unestablished.

The two mothers were selected after profiles formed, from the numerically
qualified material branch of one history. This experiment does not test
profile formation during ongoing proliferation or generality across histories,
contexts and mechanical conditions. Those questions remain priorities before
scaling to a 32-to-64 cohort. No additional simulation is launched by this review.
