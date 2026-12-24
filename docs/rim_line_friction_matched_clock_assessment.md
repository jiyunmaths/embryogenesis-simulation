# Matched-clock spatial comparison

The fixed line-friction parameter is still uncalibrated. These are short-horizon, fixed-contact manufactured doublets; no chemistry, transport, division or developmental inference is involved. This numerical follow-up was designed after the earlier observed mesh failure and is not a blinded confirmation. See the [registered protocol](rim_line_friction_matched_clock_protocol.md).

The following table shows the primary shape response S (the relative contact-area change in the distorted doublet minus that in its matched control):

| Surface | 1/2048 | 1/4096 |
| --- | ---: | ---: |
| 16-sector | −5.86724 × 10⁻⁵ | −5.86671 × 10⁻⁵ |
| Exact subdivision of 16-sector | −9.25955 × 10⁻⁵ | −9.25860 × 10⁻⁵ |
| Independent 32-sector | −9.14838 × 10⁻⁵ | −9.14679 × 10⁻⁵ |

All eight new paths reach the horizon with exact requested steps and pass the numerical path and every-frame interface-quality gates; the reused nested paths had previously passed independent audit. Same-mesh time comparisons pass for all three meshes. The signed 16-to-32 difference is −3.28008 × 10⁻⁵ at the finer clock. The nested-minus-16 increment is −3.39189 × 10⁻⁵, or 103.4% of the absolute total; independent-32-minus-nested is +1.11808 × 10⁻⁶, or 3.4% and below the prespecified 25% screening floor. Both classifications, signs and the two decomposition increments are stable over the two matched clocks. The 103.4% is possible because the smaller increment offsets part of the first; it is not a percentage of physical cause.

**The independent-mesh response screen still fails.** The 16-to-32 discrepancy is 55.92% and 55.91% of the smaller response at 1/2048 and 1/4096 respectively, exceeding the unchanged 50% threshold, although the branch area and energy criteria pass. A single mesh pair and timestep comparison do not establish spatial convergence, and comparison across two steps is not a bound on truncation error.

The numerical pattern suggests that much of the observed difference appears when adding degrees of freedom and changing the metric on the identical faceted 16-sector surface. This is a path-dependent decomposition: subdivision also changes effective quadrature/metric, while independently sampled 32-sector geometry also changes triangulation/connectivity. The result cannot uniquely distinguish these mechanisms. Prior mesh and numerical failures remain part of the record, and the friction length has no experimental calibration. Interface and intersection checks cover saved frames only and do not establish collision freedom between frames.

The result is saved at `output/benchmarks/rim-line-friction-matched-clock-v1` on the designated data4 drive. Its `result.json` SHA-256 is `9cb040138da5279149c6360b3952c2c669d061e91a0d8592cf6dc652d15ecfdf`. The [independent saved-frame audit](../archive/study-reviews/2026-11-15-rim-matched-clock/matched-clock-independent-reconciliation.json) reconstructs all 12 trajectories (including the four reused nested paths), 288 accepted steps, clocks, starting states, forces and metric, and all saved-frame quality checks. Its minimum interface quality was 0.6872; all audit checks passed.
