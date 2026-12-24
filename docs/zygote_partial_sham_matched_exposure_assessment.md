# Equal extra ligand gives different outcomes at 52% and 55%

Match the extra exposure of the 60% pulse held for 0.96 model
time units, measured above the 45.6% input. Since each daughter uses
its own fixed t = 36 sham concentration, matching
$(0.60-0.456)\times 0.96=0.13824$ in fraction-time units matches
the integrated extra ligand for that daughter. The exact 55% pulse
duration is $1728/1175$ model time units.

| Pulse fraction | Matched duration | Settled G-high after return to 45.6% |
|---|---:|---:|
| 52% | 2.16 | 63/64 |
| 55% | 1.470638 | 64/64 |
| 60% reference | 0.96 | 64/64 |

The marker states and volumes at t = 36 match the
[strength comparison](zygote_partial_sham_pulse_strength_assessment.md).
Both solvers agreed on both mechanical clocks, both source steps
and the original and reduced starts. All daughters stayed G-high
during the pulses at the sampled observations. Daughter `100011`
left G-high after the 52% pulse ended and settled N-high in every
variant. The 55% and 60% pulses sustained G-high at every observed
time through the 200-model-unit post-return window.

Equal integrated exposure produced different marker states at the
return to 45.6%. In the original refined, halved-step start, the
52% pulse ended with `100011` at approximately
$(N,G)=(0.856,1.355)$, which settled N-high. The 55% pulse ended
at $(0.754,1.569)$, which settled G-high. Both states still scored
G-high at the return. In this tissue, the 52% pulse needed 2.70
units to pass in all variants, equivalent to 25% more integrated
extra ligand than the matched reference at the tested resolution.

[Archived comparison](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-matched-exposure-v1/comparison.json)
