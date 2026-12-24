# Polarity-guided cleavage produces exposed low-YAP daughters

All twenty guided runs completed in histories 1311–1315 at dt = 0.03125. The pre-intervention snapshots matched the archived native-axis runs exactly. Each arm scored 40 sister pairs, one less-inheriting daughter per division across the five histories, with the same cap definition and area-to-polarity map used in the preceding explicit-patch experiment.

| Cleavage rule | Actual rotation range | Maternal polarity inherited by the less-inheriting daughter | Exposed low/high pairs at exactly 16 cells with patch inheritance | Corresponding equal-inheritance controls |
| --- | ---: | ---: | ---: | ---: |
| Native axis | 0° | 88.5–99.8% | 0/40 | 0/40 |
| Rotate halfway toward the cap normal | 43.0–45.0° | 11.1–38.7% | 30/40 | 0/40 |
| Align with the cap normal | 86.2–90.0° | 0% | 34/40 | 0/40 |

At the halfway tilt every daughter remained exposed. Eighteen of the 20 earlier-born and twelve of the 20 later-born less-inheriting daughters produced a paired low/high interval while the tissue had exactly 16 cells. Those episodes lasted 0.034–0.243 and 0.235–0.459 model-time units, respectively. Two additional earlier-born daughters went low while still outside and recovered before the second batch brought the tissue to 16 cells. Successful exposed events occurred in every history.

Full alignment placed the entire cap on one side of each cleavage plane. In the patch branch 38 of the 40 cap-deprived daughters were exposed at birth, and 33 remained continuously exposed through the endpoint. Of the six pairs without an exposed low/high interval at 16 cells, two cap-deprived daughters were buried at birth, two earlier-born exposed daughters went low and then lost exposure before the tissue reached 16 cells, and two later-born daughters lost exposure before they went low while exposed. The 18 qualifying earlier-born daughters stayed low through the 16-cell endpoint, so their recorded 0.75-unit durations are right-censored. The 16 qualifying later-born daughters had observed intervals of approximately 0.515–0.547 units.

The paired equal-inheritance controls show that tilt alone failed to produce exposed low YAP under this readout. In the same guided geometry rules, splitting the cap changed the polarity inherited by the daughters and enabled the marker split. The imposed rotation strengths and the 50%-area apical cap are model choices. The observed event frequency and downstream fate commitment would require separate validation.

[Protocol](te_icm_guided_cleavage_protocol.md) · [Runner](../benchmarks/te_icm_guided_cleavage.py)
