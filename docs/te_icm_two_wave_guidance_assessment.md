# Guiding both cleavage waves increases the 32-cell inner population

With the corrected surface tension active from compaction, all five histories reached eight inner cells when cleavage was fully guided at both 8→16 and 16→32. Two of the five met the same target when guidance was applied only at 8→16.

| History | Inner cells with 8→16 guidance | Inner cells with both waves guided | Difference | Inner at birth and still inside with both waves guided |
| --- | ---: | ---: | ---: | ---: |
| 1311 | 4 | 9 | +5 | 9 |
| 1312 | 6 | 8 | +2 | 8 |
| 1313 | 9 | 9 | 0 | 9 |
| 1314 | 7 | 8 | +1 | 7 |
| 1315 | 8 | 10 | +2 | 9 |
| Histories with at least eight inner cells | 2/5 | 5/5 | +3 | |

Adding guidance increased the endpoint count in four histories and tied in 1313. In the two-wave arms, 42 of 44 endpoint inner cells were already inside when born during 16→32. The other two moved inside after birth. Across the same runs, 51 cells were born inside and nine of those were exposed at the endpoint. In the one-wave comparison, 29 of 34 endpoint inner cells were inside at birth. The extra inner cells thus came mainly from birth placement under the guided cleavage rule.

All ten runs completed through t = 9.5 at dt = 0.03125 with no flagged cavity or surface events. The one-wave reruns exactly reproduced the archived birth exposure classifications and endpoint inner-cell identities. For each pair, the saved first-wave divisions and YAP tracks agreed exactly, as did the state arrays checked immediately before the first 16→32 division. The first attempt stopped at a check in the generic cap splitter. The completed runs used the direct area formula for full alignment described in the protocol, which matched the generic splitter on regular test cuts and also handled a flat facet. Recounting birth and endpoint addresses from the saved files reproduced the table.

The eight-cell cutoff is the project’s target. The comparison tests full alignment in these five pre-cavity histories at one timestep.

[Protocol](te_icm_two_wave_guidance_protocol.md) · [Runner](../benchmarks/te_icm_two_wave_guidance.py) · [One-wave assessment](te_icm_compaction_sign_assessment.md)
