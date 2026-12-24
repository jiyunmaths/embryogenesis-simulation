# The two upper-edge inheritance doses at dt = 0.015625

All ten runs reached t = 7.5 and matched their equal-inheritance prefixes before intervention. Both doses preserved the earlier-born daughter addresses and birth times across all five histories. Every earlier-born daughter stayed exposed through the observation window and had recovered above the YAP cutoff by t = 7.5.

| Maternal polarity inherited | Below 0.5 at a saved exact-16 sample | Positive-duration low interval at 16 cells | Duration at 16 cells | Entire low spell while exposed |
| --- | ---: | ---: | ---: | ---: |
| 31.75% | 20/20 | 20/20 | 0.03814–0.05155 | 0.60912–0.62534 |
| 33.25% | 8/20 | 20/20 | 0.00699–0.02056 | 0.56862–0.58524 |

Durations are in model-time units. Each interval began before the tissue reached 16 cells at t = 6.75. At 31.75%, each daughter was low at two or three consecutive exact-16 samples. At 33.25%, eight daughters were low at the first sample, t = 6.765625, and had recovered by the second. The other twelve recovered before the first sample according to the held-polarity exponential YAP interpolation.

## Daughter-level results

The value after each lineage address is the estimated duration below cutoff during the exact-16 stage. An asterisk identifies a daughter with a saved low-YAP sample at 33.25%. All listed daughters had saved low-YAP samples at 31.75%.

| History | 31.75% | 33.25% |
| --- | --- | --- |
| 1311 | `0010` 0.04706, `0110` 0.04215, `1010` 0.04659, `1110` 0.04273 | `0010` 0.01607*, `0110` 0.01123, `1010` 0.01574*, `1110` 0.01187 |
| 1312 | `0100` 0.04397, `0110` 0.03814, `1000` 0.04654, `1101` 0.04110 | `0100` 0.01299, `0110` 0.00699, `1000` 0.01550, `1101` 0.01011 |
| 1313 | `0001` 0.04436, `0010` 0.04768, `0100` 0.04749, `1101` 0.04677 | `0001` 0.01331, `0010` 0.01657*, `0100` 0.01664*, `1101` 0.01575* |
| 1314 | `0001` 0.05155, `0011` 0.04403, `0111` 0.04780, `1010` 0.04699 | `0001` 0.02056*, `0011` 0.01324, `0111` 0.01679*, `1010` 0.01612* |
| 1315 | `0011` 0.04473, `0100` 0.04054, `1000` 0.04570, `1011` 0.04470 | `0011` 0.01362, `0100` 0.00950, `1000` 0.01462, `1011` 0.01375 |

At dt = 0.03125, the same daughters gave 1/20 saved crossings and 20/20 interpolated intervals at 31.75%. At 33.25%, the corresponding counts were 0/20 and 1/20. At 31.75% all 20 finer-step daughters still qualify at t = 6.78125, the first sample shared with the coarser comparison. At 33.25% all crossings end before that common sample, and the estimated within-step intervals also became more prevalent with refinement. Thus timing and near-cutoff counts are still sensitive to resolution. This two-dose audit establishes the result at dt = 0.015625 and leaves the exact limiting inheritance fraction unresolved.

[Protocol](te_icm_apical_edge_refinement_protocol.md)
