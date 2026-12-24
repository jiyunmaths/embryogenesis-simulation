# Early exposed low YAP predicts later CDX2 bias and internalization within the model

All ten live continuations reached t = 9.5 with 32 cells. They reproduced the original sister assignments and YAP tracks exactly through t = 7.5. The paired cohort includes 30 exposed low/high sister pairs with halfway tilt and 34 with full alignment. Each original sister produced two descendants by t = 9.5.

| Guidance | Descendants of early YAP-low sister | CDX2-low at 32 | Inside at 32 | Both CDX2-low and inside | Descendants of paired high-YAP sister, CDX2-low or inside |
| --- | ---: | ---: | ---: | ---: | ---: |
| Halfway | 60 | 6 | 14 | 6 | 0/60 |
| Full | 68 | 24 | 18 | 15 | 0/68 |

Mean descendant CDX2 was lower for the earlier YAP-low lineage in all 64 sister pairs. The pooled means were 0.667 versus 0.909 in the halfway branches and 0.505 versus 0.907 in the full-alignment branches. At the last 16-cell sample, 25/30 halfway and 34/34 fully aligned low-YAP mothers were CDX2-low. At the 32-cell endpoint, both descendants remained CDX2-low in 0/30 and 7/34 families, respectively. At saved samples across the entire continuation, 2/60 halfway and 24/68 fully aligned descendant paths stayed CDX2-low, following the mother before her division and the descendant afterward.

All 30 halfway pairs and 33/34 full-alignment pairs were both outside at the last 16-cell sample. In those equal-position pairs, 14 halfway families and 16 fully aligned families later had a descendant inside from the earlier low-YAP sister. The corresponding high-YAP sisters had zero. The remaining fully aligned low-YAP mother was already inside at the forecast origin, and both of her descendants were inside at the endpoint.

## Prediction with a held-out history

Leave-one-history-out mean squared error on the forecast probabilities is reported below. Smaller Brier scores are better. The forecast includes all 160 descendants per guidance strength, so its denominator is larger than that of the preselected sister-pair comparison.

| Guidance | Endpoint | Position alone | Position and early exposed low YAP | Held-out histories improved |
| --- | --- | ---: | ---: | ---: |
| Halfway | CDX2-low | 0.05340 | 0.05321 | 3/5 |
| Halfway | Inside | 0.10960 | 0.10378 | 4/5 |
| Full | CDX2-low | 0.13608 | 0.11928 | 4/5 |
| Full | Inside | 0.10051 | 0.09157 | 3/5 |

Any inside state during the exact-32 window gave identical scores to final inside position. Adding early YAP improves the aggregate prediction of internalization modestly at both guidance strengths. For CDX2, the improvement is appreciable with full alignment and negligible with halfway tilt, where binary CDX2-low endpoints are rare despite a clear continuous difference between sisters.

The analytic marker update was checked against independent numerical integration, including a polarity rate equal to the CDX2 response rate. This is a within-model prediction across five developmental histories, with guidance strengths analyzed separately. YAP directly drives CDX2 in the readout, so these results test persistence and predictive value of that modeled relationship rather than independent reporter measurements or lineage commitment.

[Protocol](te_icm_sister_followthrough_protocol.md) · [Runner](../benchmarks/te_icm_sister_followthrough.py)
