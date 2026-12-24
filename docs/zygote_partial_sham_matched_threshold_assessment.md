# Minimum passing pulse strength at fixed extra exposure

**54.687% of sham ligand for 1.521294 model time units** was
the first tested pulse that let all 64 daughters settle G-high
after the return to 45.6% across all archived starts. The handoff
took place at t = 37.521294. At 54.686%, the equal-exposure hold
of 1.521462 units still sent daughter `100011` to N-high in the
fine-mechanics, primary-step reduced start.

The original states on the refined mechanical clock and halved
chemistry step passed at **53.167% for 1.826880 units**. At 53.166%,
the same daughter still settled N-high in that start. The matching
reduced states passed at 53.192%.

| Mechanical clock | Source chemistry step | First passing strength, original state | First passing strength, reduced state |
|---|---|---:|---:|
| Fine | Primary | 54.491% | 54.687% |
| Fine | Halved | 54.625% | 54.675% |
| Refined | Primary | 53.096% | 53.198% |
| Refined | Halved | 53.167% | 53.192% |

All pulses matched the integrated ligand above the 45.6% baseline
delivered by 60% held for 0.96 units. The scan covered 3,001
strengths from 52% to 55%. The two solvers agreed at every strength
for daughter `100011`, with a single transition to G-high in
each archived start. For the other 63 daughters, every scanned
pulse supplied at least as much ligand at each time as an earlier
passing schedule. All 64 daughters were then integrated at the
two adjacent strengths for each start and at the two adjacent
common strengths. At the first common passing dose, they stayed
G-high at all sampled times and settled by t = 125.8713.

The 0.001-percentage-point grid measures the numerical bracket
within a starting-state variant. The spread across archived
starts is much larger. These results apply to the specified
fixed-volume assay in one simulated tissue.

[Protocol](zygote_partial_sham_matched_threshold_protocol.md) ·
[Sweep and full-cohort confirmations](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-matched-threshold-v1/comparison.json)
