# Guided cleavage with corrected tension from compaction

All 15 runs completed at dt = 0.03125 across histories 1311–1315. The corrected free-surface tension law was active from t = 4.5. Guidance was applied at 8→16, as in the original guided-cleavage experiment. The 16→32 divisions used the reference axis rule in every arm. The three arms shared the same apical patch and inheritance rule. YAP was computed from saved inputs and did not affect the trajectories.

## Exposed YAP-low daughters at 16 cells

| Cleavage rule | Exposed sisters with one YAP-low and one YAP-high | Histories with at least one pair |
| --- | ---: | ---: |
| Unguided | 0/40 | 0/5 |
| Halfway tilt | 28/40 | 5/5 |
| Full alignment | 39/40 | 5/5 |

The totals use continuous-time intervals from the analytical YAP replay. The saved-step counts were 0, 27 and 39, respectively. The archived original-sign guided runs yielded 30/40 for halfway tilt and 34/40 for full alignment.

## Inner cells at 32 cells

| History | Unguided | Halfway tilt | Full alignment | Full alignment with original sign |
| --- | ---: | ---: | ---: | ---: |
| 1311 | 3 | 7 | 4 | 6 |
| 1312 | 4 | 4 | 6 | 5 |
| 1313 | 2 | 6 | 9 | 6 |
| 1314 | 3 | 5 | 7 | 6 |
| 1315 | 3 | 5 | 8 | 5 |
| Histories at or above 8 inner cells | 0/5 | 0/5 | 2/5 | 0/5 |

Full alignment increased the inner-cell count relative to the matched unguided control in all five histories. It met both registered readouts in histories 1313 and 1315. In 1313, seven of the nine endpoint inner cells were born inside during 16→32 and two moved inside afterward. In 1315, all eight were born inside. Across the five full-alignment runs, 29 of 34 endpoint inner cells were already inside at birth. The eight-cell cutoff is the project’s simulation target. The prediction that full alignment would meet it in at least four histories fell short.

The saved pre-compaction cell addresses, polarity, labels and exposure classifications matched the reference archive. That archive stores these readouts for the prefix. The runs reached the registered 32-cell endpoint with no flagged cavity or surface events. Recounting unique pairs and endpoint cell addresses from the 15 run files reproduced the summary, and the registered inputs matched their hashes. The geometry comparison was run at one timestep.

[Protocol](te_icm_compaction_sign_protocol.md) · [Runner](../benchmarks/te_icm_compaction_sign.py) · [Original-sign YAP assessment](te_icm_guided_cleavage_assessment.md)
