# G-high requires ongoing ligand sensing in the cue-selected families

All 32 initially N-high mothers switched to G-high during their individual high-ligand pulses. When sensing stopped at t = 27, all 32 passed through the intermediate band and returned to N-high before division. In the reciprocal experiment, all 32 initially G-high mothers switched to N-high during the pulse and remained there. Both daughters of every targeted mother were N-high at birth and at every saved reading through t = 36.

| Profile before the pulse | At withdrawal | Immediately before division | Families with both daughters retaining the pulse-induced profile through t = 36 |
|---|---|---|---:|
| N-high | 32/32 G-high | 32/32 N-high | 0/32 |
| G-high | 32/32 N-high | 32/32 N-high | 32/32 |

The 32 maternal addresses were each tested in both directions using opposite signs of the first-cleavage cue in one deterministic 120³ tissue. Each arm targeted one family. The mothers pulsed into G-high were still G-high at t = 27.075, first scored intermediate at t = 27.150 and first scored N-high at t = 28.275. These are sampled times. The regular interval is 0.075 time units. Division occurred later, between t = 28.90 and 32.00. An independent read of the saved trajectories found N-high at all 9,516 regular daughter readings per clock. Untreated families retained their matched sham labels at all saved readings.

## What the controls establish

When sensing continued normally or the treated family received its matched untreated ligand trajectory, both induced profiles persisted. Blocking sensing in an **unpulsed** family also produced N-high daughters for every starting profile. Together these comparisons show that either profile can persist for this observation window under the ordinary tissue signal. Complete loss of reception selects N-high regardless of pulse history. [Ordinary sensing](zygote_single_cell_pulse_assessment.md) · [Untreated ligand replay](zygote_sham_ligand_replay_assessment.md)

This direction follows from the equations. With zero sensed ligand, G production stops. Its intracellular amount decays with time constant 0.1. N production reaches its maximum rate per unit volume. These same rules act in the mother and each daughter. They explain why G-high requires continued input here and why N-high retention under the block alone provides no evidence of a separate memory mechanism.

## Numerical verification

The extracellular ligand field continued to evolve in all arms. Its primary balance residual stayed below 4 × 10⁻¹⁴. The ordinary-sensing controls reproduced the archived concentrations at every saved reading. An independent calculation used the exact marker-amount solutions on the measured linear volume segments and the recorded division transfers. The maximum absolute log error was 2.21 × 10⁻⁶ for N and below 3 × 10⁻¹⁴ for G on the two primary clocks. Both mechanical clocks, chemistry-step refinement and geometry thinning agreed on every scored family outcome.

[Protocol](zygote_ligand_sensing_off_protocol.md) · [Per-family records](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-sensing-off-v1/oblique_refined/primary.json) · [Numerical checks](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-sensing-off-v1/comparison.json) · [Experiment code](../benchmarks/stage_response/zygote_ligand_sensing_off.py)
