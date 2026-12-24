# Earlier-born daughters remain more likely to become exposed and YAP-low at matched age

In histories 1311–1315, all 20 earlier-born target daughters and none of the 20 later-born target daughters crossed below YAP 0.5 while exposed with an exposed YAP-high sister within their first 0.75 model-time units. This held separately at 31.75% and 33.25% inheritance for each of the three birth spacings. Every target remained exposed throughout the age-matched window. At the original spacing the counts also agreed between the two archived timestep levels.

| Gap between birth batches | Earlier-born, first 0.75 after birth | Later-born, first 0.75 after birth | Earlier-born still low during exact 16-cell interval |
| --- | ---: | ---: | ---: |
| 0.375 | 20/20 | 0/20 | 20/20 |
| 0.75 | 20/20 | 0/20 | 20/20 |
| 1.125 | 20/20 | 0/20 | 0/20 |

Table counts are per dose. At the matched age of 0.25, all earlier-born targets were already low and all later-born targets were high. At dt = 0.03125, low YAP began at age 0.177–0.180 at 31.75% and 0.186–0.190 at 33.25%. These onset ranges were identical across gaps, since onset preceded the earliest shifted second division. At the short gap the low interval overlapped the exact-16 stage for 0.396–0.438 time units across both doses. At the original gap the overlap was 0.018–0.063. With the long gap the early daughters recovered before t = 7.125, when the tissue first reached 16 cells.

The mothers in the later batch entered division with more polarity and higher YAP at all three spacings. At dt = 0.03125 their maternal YAP was approximately 0.678–0.680, 0.753–0.754 and 0.813–0.815 as the gap increased. Earlier-batch maternal YAP was approximately 0.593–0.595. The difference in inherited starting states accompanies the age-matched response difference. Changing batch spacing also changes the geometry experienced by the daughters, so this assay does not isolate the separate effects of birth YAP, inherited polarity and post-birth surroundings.

The first long-gap attempt left the next cleavage wave at its original time, which interrupted tracking before the later-born daughters reached the matched age. The corrected runs preserve the reference interval from the second batch to the subsequent wave and stop just before that wave. Four completed short-gap branches were reused byte-for-byte since the corrected future schedule was outside their observation window. The final assessment verifies 20 shifted branches and 20 archived baseline branches, with matched pre-intervention trajectory prefixes in the shifted arms.

[Protocol](te_icm_birth_spacing_protocol.md) · [Runner](../benchmarks/te_icm_birth_spacing.py)
