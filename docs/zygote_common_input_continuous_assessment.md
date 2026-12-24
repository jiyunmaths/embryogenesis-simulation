# Strong-pulse memory with continuously moving 3D geometry

Both mechanical timesteps reached t = 26.5 in histories 1202 and 1203. All
32 maternal addresses per pulse direction switched at withdrawal. Every
mother kept her switched marker profile until division. Both daughters
kept it at birth, one and three time units after birth, and at t = 26.5.
No mother or daughter recovered her original profile at a scored time.
[Protocol](zygote_common_input_continuous_protocol.md) · [Paired results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-common-input-continuous-v1/comparison.json)

| History | Ligand pulse | Mothers switched at t = 19.8 | Mother and both daughters kept the switch | Families recovered original profile |
|---|---|---:|---:|---:|
| 1202 | 8.0, N-high → G-high | 32/32 | 32/32 | 0/32 |
| 1202 | 0.25, G-high → N-high | 32/32 | 32/32 | 0/32 |
| 1203 | 8.0, N-high → G-high | 32/32 | 32/32 | 0/32 |
| 1203 | 0.25, G-high → N-high | 32/32 | 32/32 | 0/32 |

The two cue signs put both starting profiles at each of the same 32
addresses in each history. All unpulsed controls kept their original
profile. The daughter markers at t = 26.5 differed from the unpulsed
same-profile reference at the same addresses by at most 0.00114 log units
for the induced N-high state and 0.0711 for the induced G-high state.

We kept the 2.5-unit shift of the scheduled divisions from the paused
test and advanced mechanics throughout the pulse and recovery. The first
abscissions occurred at t = 19.90008, after ligand returned to 4.5 at
t = 19.8. The relative change in the contact conductance matrix from the
start to the end of the pulse was 46.1% in history 1202 and 48.5% in
history 1203, measured in the Frobenius norm on the first timestep. The
archived path in each history shares the same mechanics across all cue and
pulse arms because the forces at and after t = 16.2 are independent of N/G.

The original run's final save required an exact match between a mechanics
step and t = 26.5. That time falls inside a fixed mechanics step. The
corrected endpoint path resumed from each t = 25.2 checkpoint, saved the
two adjacent steps, and interpolated the geometry at t = 26.5 for
chemical scoring. Both mechanical timesteps and independent adaptive
integration agreed on every scored label. The maximum discrepancy against
the independent marker reference was 0.000146 log units on the first
timestep and 0.000037 after refinement. The largest ligand-budget
residual was 2.11 × 10⁻¹³.
[History 1202 details](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-common-input-continuous-v1/h1202-refined.json) · [History 1203 details](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-common-input-continuous-v1/h1203-refined.json)
