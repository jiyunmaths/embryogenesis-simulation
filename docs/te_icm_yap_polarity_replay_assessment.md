# Evolving within-step polarity resolves the YAP crossing discrepancy

All 20 earlier-born daughters in histories 1311–1315 showed a positive-duration exposed YAP-low interval at the exact 16-cell stage at both resolutions and both doses. Each had an exposed YAP-high sister during the interval. Replaying the original end-of-step polarity as a constant had yielded only 1/20 positive-duration intervals at 33.25% on the coarser trajectory. The analytic evolving-polarity replay yields 20/20 on that same trajectory.

| Inherited polarity | Duration at dt = 0.03125 | Duration at dt = 0.015625 | Largest paired difference | Maximum paired relative difference |
| --- | ---: | ---: | ---: | ---: |
| 31.75% | 0.04939–0.06261 | 0.05213–0.06531 | 0.00273 | 5.5% |
| 33.25% | 0.01846–0.03181 | 0.02151–0.03482 | 0.00305 | 16.5% |

Durations are in model-time units. Every individual pair met the registered agreement gate of 0.005 model-time units and 20% of the shorter duration. This comparison starts each trajectory at its archived maternal YAP value at division. Giving both resolutions the finer run's maternal YAP as a diagnostic reduced the largest paired duration difference to 0.000147 model-time units. Thus nearly all of the residual timing difference is associated with the inherited initial YAP score in this replay.

At 31.75%, all 20 daughters were low at saved samples on both time grids. At 33.25%, the coarser and finer native grids yielded 1/20 and 20/20 sampled crossings, respectively. Scoring both trajectories on their shared grid yielded only daughter `0001` in history 1314 at 33.25%, because the other daughters' low intervals end before the earliest shared exact-16 observation. All intervals ended before t = 7.5.

The analytic integration and cutoff intervals agreed with an independent numerical integration on exposed-cell cases, including an interval containing a YAP turning point. The largest YAP difference in that check was about 2.1 × 10⁻¹³. The conditional dt = 0.0078125 run was unnecessary under the registered gate. This replay verifies duration agreement for the two doses and the defined starting states. It does not re-estimate the maximum inheritance fraction or rerun maternal YAP before t = 6.

[Protocol](te_icm_yap_polarity_replay_protocol.md) · [Runner](../benchmarks/te_icm_yap_polarity_replay.py)
