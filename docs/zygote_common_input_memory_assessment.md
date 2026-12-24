# Cue-selected profiles recover under the same ligand input

In both independent zygote histories, 1202 and 1203, every challenged N-high
or G-high mother passed her original profile to both daughters under the same
perceived ligand input. Both brief pulses substantially changed marker levels.
At withdrawal every mother still classified in her original band. At t = 24,
both daughters in every family were within 0.00917 log units of their matched
unpulsed controls for both markers. This is about a 0.92% maximum relative
marker difference. [Protocol](zygote_common_input_memory_protocol.md) · [Paired results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-common-input-memory-v2/comparison.json)

| History | Pulse ligand | N-high families passing | G-high families passing |
|---|---:|---:|---:|
| 1202 | 2.0 | 32/32 | 32/32 |
| 1202 | 5.8 | 32/32 | 32/32 |
| 1203 | 2.0 | 32/32 | 32/32 |
| 1203 | 5.8 | 32/32 | 32/32 |

Each cue sign produces 16 N-high and 16 G-high mothers. The opposite cue
assigns the other profile to each address. Thus each table entry follows
32 addresses under the cue that generated its starting profile. The two cue
signs, two pulses, mothers and daughters are repeated measurements within
two independent simulation histories.

We replayed the fixed N/G/ligand equations from the single-cell state on
recorded 120³ 3D development, including volumes, conductances and all 63
abscissions per path. Every arm in a history reused the same geometry and
division map. The 32→64 division wave began after material feedback to
mechanics was withdrawn. Every cell received 4.5 from t = 16.2, except for the
common pulse from t = 16.8 to 17.3. Extracellular ligand continued to evolve.
The receptor clamp insulated N/G expression from local secretion and
transport during the test.

At fixed volume and ligand 4.5, the model has two stable equilibria,
`(N, G) ≈ (9.22135, 0.05231)` and `(0.01598, 4.49885)`, with an unstable
equilibrium between them. This gives the circuit a mechanism to store
which state it previously occupied while receiving the same input. The pulse
displaced at least one marker in each mother by 0.252–2.040 absolute log units
relative to her sham at withdrawal. Every mother scored in her original
band before division and both daughters did at birth, one and three units
later, and at t = 24. The comparison supports cell-intrinsic regulatory
memory under a permissive signal after brief perturbations. It complements
the ligand-block experiment, where G-high required ongoing receptor input.
[Ligand-block experiment](zygote_ligand_sensing_off_assessment.md)

## Numerical checks

Both mechanical timesteps and the adaptive DOP853 reference agreed on all
scored labels and family outcomes. The latest replay gave a maximum marker
log discrepancy of 0.000121 against the independent reference, a zero-cue
prefix discrepancy of 0.00000150 against the archived trajectory, and
a ligand-budget residual below 1.07 × 10⁻¹³. The first attempt reached a
reference discrepancy of 0.001794 with coarser geometry sampling and
chemistry steps. The rerun refined both numerical settings and retained
the original protocol and 0.001 tolerance. The four qualified archives
supplied the saved comparison after correcting numeric keys in the summary
writer. [Replay code](../benchmarks/stage_response/zygote_common_input_memory.py)
