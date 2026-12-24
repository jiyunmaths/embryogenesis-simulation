# Two-variable replay reproduces the 45.5% and 45.6% outcomes

A NANOG–GATA6 circuit driven by the recorded ligand and volume
histories reproduced every mother and daughter outcome in the
partial-sham comparison. At 45.5%, all 32 mothers stayed G-high and
four daughters across three families left the band. At 45.6%, all
32 mothers and 64 daughters stayed G-high through $t=36$. The
result held on both mechanical clocks and both input sampling steps.
[Protocol](zygote_partial_sham_two_variable_protocol.md) ·
[Results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-two-variable-v1/comparison.json)

| Family | Daughter address | First exit at 45.5% | Minimum sensed ligand at 45.5% | Minimum sensed ligand at 45.6% |
|---|---|---:|---:|---:|
| Positive cue, `00011` | `000111` | 35.74 | 2.094485 | 2.099088 |
| Positive cue, `00111` | `001110` | 35.19 | 2.087939 | 2.092528 |
| Reversed cue, `10001` | `100010` | 35.55 | 2.082546 | 2.087123 |
| Reversed cue, `10001` | `100011` | 34.48 | 2.086884 | 2.091470 |

The table uses the refined mechanical clock and halved source
chemistry step. Against the full reference, first exits agreed
within 0.001875 model time units on both halved-step runs and
0.005625 across all four runs. The largest endpoint discrepancy
at the halved step was 0.00186 log units. The raw ligand and
volume knots, withdrawal amounts, and family scores are archived
with each run.
[Refined-clock family records](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-two-variable-v1/oblique_refined/half_step/assessment.json)

## Why the doses differ

For each cell, the replay advances the marker amounts $VN$ and $VG$.
Prescribed ligand $S(t)$ raises GATA6 production and increases
inhibition of NANOG production. Lower NANOG then relieves inhibition
of GATA6. At a fixed volume history, this feedback gives a definite
direction to the dose response. Starting from the same states, 45.6%
can only keep NANOG at or below its 45.5% trajectory and GATA6 at or
above it. Conservative division preserves this ordering. All four
paired runs verified it at every scored step. In daughter `100011`,
for example, the endpoint changed from $N=7.15,\ G=0.044$ at 45.5%
to $N=1.25,\ G=0.855$ at 45.6%.

The isolated circuit loses its G-high equilibrium at fixed ligand
2.088119. The denser input capture resolved brief dips that the
0.075-unit observations missed. Daughter `000111` left G-high at
45.5% while always above that fold in the replay. Daughter `100010`
kept G-high at 45.6% despite a dip below it. Raising the 45.5%
ligand to the fold whenever it fell below preserved the same
four exits and shifted their times by at most 0.062 model time
units. Turning off continuous dilution also preserved all four
exits and delayed them by 0.087–0.1875 units across the four runs.
The cutoff depends on the marker trajectory under sustained input
and the observation window. A fixed-input equilibrium threshold
alone cannot reproduce the outcomes.

This replay accounts for the family outcomes once the ligand
and volume histories are given. The original coupled run supplies
those inputs. The 45.6% result describes retention through
$t=36$ in one simulated tissue.
