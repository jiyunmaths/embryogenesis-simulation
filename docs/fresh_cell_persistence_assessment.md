# Individual-cell chemical persistence in fresh histories

**Developed patterns mostly retain the same cellwise relative chemical roles during maintenance, but this is not absolute: one cell switches from relatively high to low activity.** This descriptive analysis uses three existing independent histories, four nested mechanical contexts and both source timesteps. It launches no simulation and assigns no fate labels.

[Analysis plan](fresh_cell_persistence.md), [measurements](../archive/study-reviews/2026-10-14-fresh-cell-persistence/results.json), [separate recomputation](../archive/study-reviews/2026-10-14-fresh-cell-persistence/verification.json), [analysis code](../archive/study-reviews/2026-10-14-fresh-cell-persistence/analyze.py).

## Definition and scope

A cell's chemical state is its continuous pair of activator and inhibitor concentrations. Relative activity here means log activator minus the contemporaneous mean log activator across the 16 cells. Positive/negative values indicate above/below the geometric mean, not biological identities or inferred clusters. The primary measurement window is t=78–258; formation from t=18–78 is shown for context. Cell IDs remain unchanged and no division occurs in these saved windows. This analysis does not test inheritance through a new division.

Spearman correlation measures preservation of the ordering of cell activities relative to t=78. A role switch requires passing from one resolved side of the mean to the other, ignoring values within a deadband. All three deadbands (0.05, 0.1, 0.2 log units) give the same switching cell. This diagnostic does not prescribe two fates. Observations are spaced by 0.15 model units, so undetected between-sample events remain possible.

## Results

Fine-clock measurements below are nested comparisons, not twelve independent histories. Counts are the cells with at least one sampled role switch, using the 0.1 deadband. Correlations compare t=258 with t=78. Moran's I measures neighboring similarity weighted by conductance; its negative sign indicates that neighboring cells tend to have contrasting activities.

| History | Context | Final rank correlation | Switching cells | Final Moran's I |
| --- | --- | ---: | --- | ---: |
| 1101 | off | 0.9588 | None | -0.5223 |
| 1101 | tension adhesion | 0.9765 | 26 | -0.4578 |
| 1101 | polarity | 0.9676 | None | -0.4672 |
| 1101 | full | 0.9618 | None | -0.3899 |
| 1102 | off | 0.9706 | None | -0.4957 |
| 1102 | tension adhesion | 0.9706 | None | -0.4331 |
| 1102 | polarity | 0.8941 | None | -0.5147 |
| 1102 | full | 0.8824 | None | -0.4319 |
| 1103 | off | 0.9853 | None | -0.4523 |
| 1103 | tension adhesion | 0.9882 | None | -0.3871 |
| 1103 | polarity | 0.9971 | None | -0.9726 |
| 1103 | full | 0.9882 | None | -0.9709 |

- All three histories retain their sampled relative roles in both polarity-associated contexts and in the feedback-off context. Thus this persistence is not specific to polarity.
- History 1101, tension/adhesion: cell 26 crosses from relatively high to low. The first resolved opposite-side samples occur at t=82.5, 82.8 and 83.1 for the three respective deadbands. These are threshold-dependent sampled detection times, not exact transition times. Both timesteps reproduce them. This is a concrete example of population-level pattern maintenance with an individual-cell role change.
- Final rank correlations range from 0.8824 to 0.9971; the lowest correlation at any maintenance sample is 0.8794. High/low role persistence therefore coexists with changes in ordering within those relative roles.
- Concentrations are not constant. The maximum per-cell two-species log RMS drift from t=78 ranges from 0.465 to 0.737 across the eleven contexts without role switches, and reaches 1.917 in the switching context. This is an unweighted RMS over the two species for each cell, not a claim that both species change by the same factor.
- Conductance-weighted Moran's I is negative throughout all sampled maintenance trajectories; endpoint values range from −0.973 to −0.387. The organization is more consistent with neighboring chemical contrast than broad contiguous high/low domains. This is descriptive spatial association, not a spatial significance test or evidence for a macroscopic axis.

![Cellwise chemical trajectories](../archive/study-reviews/2026-10-14-fresh-cell-persistence/cell-persistence.png)

Rows are cell IDs, sorted separately for each panel by activity at t=78 and then held fixed. **Row adjacency is not spatial adjacency.** The dashed line begins the maintenance analysis. Colors show continuous relative activity; the display scale is clipped at ±3, while all measurements use unclipped values. Early changes before t=78 are visible but excluded from maintenance switch counts.

## Verification

All 48 source histories match the accepted formation/maintenance review hashes before analysis and remain unchanged afterward. The shared t=78 chemistry, geometry, volumes and transport operators agree exactly; all samples have the same unique cell IDs and no active division. Synthetic checks distinguish a population that exchanges roles while retaining contrast from cells with fixed states, check deadband handling and an analytically known spatial statistic.

A separate script, without importing the analysis implementation, recomputes every reported metric from the 24 maintenance histories using alternative rank, drift, spatial-statistic and switch calculations. All match. Both source timesteps have identical minimum/final rank correlations, switch counts and switching IDs. Maximum coarse/fine discrepancy is 3.16e-6 for the reported spatial statistics and 2.15e-5 for per-cell drift. This is a read-only metric verification, not another independent numerical integration or another independent developmental sample.

## What follows

The result supports **persistent cell-associated chemical roles within a maintained network**, with a documented exception. It does not distinguish intracellular memory from continuing reinforcement by neighbors, and does not establish irreversible commitment, differentiation, or autonomous identity. Three histories remain the unit of evidence; nested cells, contexts and clocks do not enlarge that sample.

The next causal test is a matched chemical-state exchange on these fresh-history endpoints: exchange states between contrasting cell contexts, keep the transport network fixed initially, and compare with unexchanged controls and small perturbations. Use a predefined rule across all three histories rather than selecting only the most dramatic cells. Track whether exchanged states return toward the recipient-context control or remain closer to donor states, while documenting whether the exchange conserves chemical amounts when volumes differ. A later moving-geometry version can test the same distinction with mechanical adaptation. This assessment does not launch that test.
