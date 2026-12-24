# Stronger ligand pulses shorten the hold before returning to 45.6%

Starting from the same t = 36 states, all 64 daughters settled G-high
at the common durations below. At each duration they stayed G-high
at every sampled time during the pulse and after return to 45.6%.
Volume and the reference sham ligand were held at each daughter's
t = 36 values.

| Pulse strength | Minimum hold across all variants | Return time | Minimum for the original refined, halved-step start |
|---|---:|---:|---:|
| 51.012% reference | 13.38 | 49.38 | 3.98 |
| 52% | 2.70 | 38.70 | 2.43 |
| 55% | 1.46 | 37.46 | 1.39 |
| 60% | 0.96 | 36.96 | 0.91 |

Durations and return times are in model time units. The new 60%
pulse required about one fourteenth of the 51.012% reference hold.
On the 0.01-unit search grid, the preceding duration at each new
strength still sent daughter `100011` to N-high in at least one
variant. All other daughters settled G-high in those comparisons.
The same daughter set the threshold at every strength and for
each archived start.

| Daughter | First passing hold at 52% | At 55% | At 60% |
|---|---:|---:|---:|
| `000111` | 0.08–0.09 | 0.05–0.06 | 0.04–0.05 |
| `001110` | 0.39–0.42 | 0.28–0.30 | 0.20–0.21 |
| `100011` | 2.42–2.70 | 1.38–1.46 | 0.91–0.96 |

The stronger pulses push the marker state across the basin
boundary for 45.6% sooner. For the start that set the common
minimum, instantaneous GATA6 accumulation in `100011` at pulse
onset rose from 0.63 concentration units per model time unit at
51.012% to 2.23 at 60%. Initial NANOG change went from +0.15 to
−0.20 over the same strength increase. The time until the last
daughter settled after the start varied with proximity to the
lower-input basin boundary. At the passing holds, the latest
settling times were t = 112.70, 118.46 and 106.81 for 52%, 55%
and 60%, respectively.

DOP853 and BDF agreed on the duration brackets and full-cohort
outcomes for both clocks, both source chemistry steps and both
initial-state reconstructions. The post-pulse follow-up was 200
model time units. The thresholds apply to this simulated tissue
and the tested grid.

[Protocol](zygote_partial_sham_pulse_strength_protocol.md) ·
[Reference at 51.012%](zygote_partial_sham_terminal_duration_assessment.md) ·
[Archived results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-pulse-strength-v1/comparison.json)
