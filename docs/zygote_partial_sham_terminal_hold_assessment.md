# Holding the t = 36 inputs sends three daughters to N-high

All 64 daughters were G-high at $t=36$ in the 45.6% partial-sham
replay. Holding each daughter's sensed ligand and volume at its
own t = 36 values preserved G-high in 61 daughters. The same
three daughters left the band and settled N-high in both
mechanical clocks, both source chemistry steps, and both initial
state reconstructions. Every trajectory met the settling criteria
by $t=104.35$ when assessed out to $t=236$.
[Protocol](zygote_partial_sham_terminal_hold_protocol.md) ·
[Paired results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-terminal-hold-v2/comparison.json)

| Daughter | Cue | Held ligand | First sampled exit from G-high |
|---|---|---:|---:|
| `100011` | Reversed | 2.11326 | 36.70–36.75 |
| `001110` | Positive | 2.11474 | 39.05–39.15 |
| `000111` | Positive | 2.11427 | 42.85–43.35 |

The fourth daughter that lost G-high at 45.5%, `100010`, stayed
G-high in this continuation. The table reports the range over
both solvers and all starts, on the 0.05-unit observation grid.

## What determined the late outcome

The prescribed ligand values ranged from 2.11301 to 2.19616, above
the lower fixed-input fold of 2.088119. Every daughter's fixed-input
circuit therefore had a stable G-high equilibrium, a stable N-high
equilibrium and a saddle. At t = 36 the three eventual switchers
already had more NANOG and less GATA6 than their own saddle. The
61 retainers had less NANOG and more GATA6 than their own saddle.

The concentration equations preserve this ordering relative to the
saddle because the two markers inhibit one another at fixed ligand.
The saddle coordinates lay within the G-high scoring thresholds, so
remaining on its lower-NANOG, higher-GATA6 side kept the 61 retainers
in the G-high band. The three switchers' states could still score
G-high at t = 36 while lying on the N-high side of their respective
saddles. The 45.6% result establishes finite-window retention, and
the terminal hold distinguishes it from settling at fixed input.

The first explicit-solver pass showed small numerical oscillations
in the calculated rates near equilibrium. The tighter rerun used a
0.25-unit maximum step and relative and absolute tolerances of
2 × 10⁻¹¹ and 2 × 10⁻¹³ for both solvers. The original and reduced
starts gave the same daughter identities. DOP853 and BDF differed
by at most 3.6 × 10⁻⁸ in concentration at sampled times. Terminal
marker rates were below 3.4 × 10⁻¹⁴. The daughter count comes from
one simulated tissue.
[Per-daughter equilibria and scores](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-terminal-hold-v2/oblique_refined_half_step.json)
