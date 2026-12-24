# Live ERK coupling changes local geometry and feeds back to a few marker calls

**14 December 2026.** Tested both directions in histories 1313 and 1314. Each pair shares the complete state through time 9.25, including the first ERK interval. Both branches evolve their ligand and marker states. Only the source of the continuous NANOG/GATA6 contrast applied to contact tension and hydraulic pressure differs. [Protocol](mouse_blastocyst_erk_bidirectional_protocol.md)

## Marker states change how cells and the cavity are arranged

Feeding the current markers into mechanics changes cavity position and the strictly inside cell census during the 64–89-cell window. Both branches finish with one dominant cavity. The cavity volume and overall envelope axis ratio are nearly identical within each history.

| History | Endpoint cavity volume, reference → live | Largest difference in cavity offset during the window | Endpoint fully inside and connected, reference → live |
|---|---|---|---|
| 1313 | 292.00615 → 292.00616 pL | 10.82% of the envelope radius | 16 → 16 |
| 1314 | 291.95050 → 291.95051 pL | 11.00% of the envelope radius | 25 → 22 |

By time 20, the cavity offset difference falls to 0.025% of the envelope radius in 1313 and 0.80% in 1314. The maximum whole-envelope axis-ratio difference is below 2 × 10⁻¹⁰ and the ratio stays near 1.0024 at the endpoint. The outside-face mask changes in 168 cell-frame observations in 1313 and 121 in 1314, while the model ICM masks agree throughout the stage. Cavity offset measures distance from the envelope center, in envelope radii. Cavity offset and largest inside component are measured just after mechanical movement. The saved cavity volume and anatomical census follow the subsequent remap.

## Geometry feeds back through the ligand that cells read

The mean absolute difference at interval ends in the common ICM cohort is 0.0340 and 0.0230 ligand units in 1313 and 1314. With the same ICM cells scored at the same times, 12 of 696 marker observations change in 1313 and 6 of 668 in 1314. At time 20, four of 30 calls differ in 1313. All four are GATA6-high in the reference-force arm and unresolved in the live-feedback arm. In 1314 all 30 endpoint ICM calls agree.

The reciprocal replays reproduce every donor label using only the donor's ligand curve and the common starting marker, memory and exposure states. The result tests the net geometry-to-ligand-to-marker return. Ligand transport and changes in NANOG-dependent secretion can both contribute downstream of the force intervention. A direct transport effect at matched secretion remains unmeasured.

## The GATA6-high gain under fixed ligand does not carry into the live model

| History | Faster clock with its recorded ligand | ERK with that recorded ligand | ERK with evolving ligand and reference forces | ERK with evolving ligand and live forces |
|---|---:|---:|---:|---:|
| 1313 | 17.34% | 25.13% | 17.72% | 16.86% |
| 1314 | 28.60% | 38.36% | 28.37% | 27.89% |

Entries are the stage-averaged GATA6-high share in each model ICM. The first two columns come from the earlier matched-ligand experiment. The final two columns are the current same-restart comparison. Holding forces to the earlier trace leaves the live GATA6-high share near the original faster-clock value, so the measured mechanical return accounts for only a small part of the missing fixed-input gain. The contextual comparison does not isolate the individual contributions of secretion, transport and signal timing. [Matched-ligand assessment](mouse_blastocyst_hybrid_erk_assessment.md)

## Numerical checks

All four moving runs qualify at step 0.125 and record every ligand interval through time 20. The force tape agrees with the archived marker-derived contrast at every reference step. The prefix, lineage addresses and starting exposure are matched. The four native replays reproduce all 19,776 marker labels with maximum absolute concentration error 6.28 × 10⁻⁶. Radau and DOP853 agree on every label, with maximum normalized disagreement 1.56 × 10⁻⁷. An independent RK45 reconstruction with barycentric ligand interpolation reproduces all cross-replay donor labels. This is a two-history comparison under the existing soft seal and at one mechanical step size.

[Summary](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-erk-bidirectional-v1/summary.json) · [Live runner](../benchmarks/mouse_blastocyst_erk_bidirectional.py) · [Replay scorer](../benchmarks/mouse_blastocyst_erk_bidirectional_score.py)
