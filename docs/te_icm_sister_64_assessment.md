# Position at 32 cells carries most of the forecast to 64 cells

All ten guided-patch runs completed to t = 17.5. Each reproduced the archived marker and position trajectory through the last 32-cell snapshot. All passed the registered lens-status and surface-area checks. The 64-cell endpoint is one model-time unit after the final cleavage at t = 16.5.

| Guidance | 64-cell descendants of the exposed early YAP-low sister | Inside at endpoint | CDX2-low at endpoint | Both inside and CDX2-low at endpoint | Both states at endpoint in the high-YAP sister's lineage |
| --- | ---: | ---: | ---: | ---: | ---: |
| Halfway | 120 | 42 | 38 | 38 | 3/120 |
| Full | 136 | 47 | 43 | 43 | 0/136 |

Among these early-low lineages, 32-cell mothers already inside gave 28 halfway and 36 full-alignment daughters. All 64 daughters retained inside position at every saved frame from the 32-cell forecast through cleavage and the endpoint. Restricting to those 32-cell mothers already both inside and CDX2-low gave 12 halfway and 30 full-alignment daughters. All 42 retained both states throughout. Among the wider set of all mothers that were CDX2-low at 32 cells, 12/12 halfway and 30/48 full-alignment descendants stayed low continuously, with two further full-alignment descendants recovering low CDX2 by the endpoint. Fourteen halfway and eleven full-alignment descendants of outside 32-cell mothers were inside at the endpoint.

## Forecast accuracy across held-out histories

| Guidance | Position snapshot | Endpoint | Position only | Position and early YAP |
| --- | --- | --- | ---: | ---: |
| Halfway | 16 cells | Inside | 0.16192 | 0.15104 |
| Halfway | 16 cells | Inside and CDX2-low | 0.14451 | 0.13486 |
| Full | 16 cells | Inside | 0.12677 | 0.10799 |
| Full | 16 cells | Inside and CDX2-low | 0.11829 | 0.10380 |
| Halfway | 32 cells | Inside | 0.07156 | 0.07075 |
| Halfway | 32 cells | Inside and CDX2-low | 0.04731 | 0.04694 |
| Full | 32 cells | Inside | 0.03598 | 0.03410 |
| Full | 32 cells | Inside and CDX2-low | 0.02457 | 0.02406 |

Lower Brier score is better. Each forecast uses all 320 descendants per guidance strength and holds each of five histories out in turn. At 64 cells all CDX2-low cells were inside, so the joint endpoint and CDX2-low endpoint gave identical prediction scores. Early YAP improved prediction beyond 16-cell position, with a relative error reduction of about 7–15% across the two guidance strengths and endpoints shown. Once 32-cell position was known, the remaining gain was about 1–5% for inside position and about 1–2% for the joint endpoint. Stability is measured over the model window through t = 17.5, with commitment remaining untested.

[Protocol](te_icm_sister_64_protocol.md) · [Runner](../benchmarks/te_icm_sister_64.py)
