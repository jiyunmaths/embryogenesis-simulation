# A temporary ligand increase can rescue all 64 daughters

Starting from the unchanged t = 36 states, holding 51.012% of
each daughter's sham ligand for **13.38 model time units** was
the shortest tested common hold that let all 64 settle G-high
after the input returned to 45.6%. Thus the common handoff was
at t = 49.38. At 13.37 units, daughter `100011` in the
fine-mechanics, primary-step reduced replay still settled N-high
and first left the G-high band near t = 65.32.

The original states from the refined mechanical clock and halved
chemistry step needed **3.98 units**. At 3.97 units the same
daughter settled N-high. The matching reduced start needed 4.00
units. Volumes stayed fixed and both fractions referred to each
daughter's own t = 36 sham ligand throughout.

| Daughter | First passing duration across the saved starts |
|---|---:|
| `000111` | 0.09–0.10 |
| `001110` | 0.46–0.49 |
| `100011` | 3.91–13.38 |

DOP853 and BDF agreed on every adjacent duration bracket on the
0.01-unit grid. At the common passing duration, both solvers
confirmed all 64 daughters in the G-high band at all sampled times
during the hold and after withdrawal, across both mechanical clocks,
both source steps and both state reconstructions. The last daughter
settled by t = 123.43. The integrations followed the post-return
trajectories for 200 model time units using the earlier equilibrium
and rate criteria.

The brief dose increase changes the intracellular marker state while
the final input always returns to 45.6%. In the limiting start,
earlier and later handoffs both scored G-high at withdrawal.
The extra 0.01 unit changed the return state from about
$(N,G)=(0.78087,1.43488)$ to $(0.77846,1.43825)$, placing it on
the G-high side of the basin boundary for the lower input.
While receiving 51.012%, the limiting start spent about nine
time units within 0.02 in both marker coordinates of the
high-input saddle. The corresponding original refined start
never entered that neighborhood. This is consistent with the
longer hold needed when the higher dose is close to the threshold
for rescuing the starting state.

An initial confirmation attempt used the three-variable classifier
wrapper on two-variable arrays and stopped before scoring the full
cohort. The corrected run used the same marker bands directly on
NANOG and GATA6. The duration threshold applies to the sampled
states of one simulated tissue.

[Protocol](zygote_partial_sham_terminal_duration_protocol.md) ·
[Duration brackets and confirmations](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-terminal-duration-v2/comparison.json)
