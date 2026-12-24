# Strong pulses rewrite the inherited profile at common input

Every challenged mother switched profile at withdrawal. After ligand was
restored to 4.5, every mother and both daughters kept the switched profile
through the recorded 32→64 division wave and the final observation at
t = 26.5. This held in both pulse directions and both independent zygote
histories. [Protocol](zygote_common_input_switch_protocol.md) · [Paired results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-common-input-switch-v1/comparison.json)

| History | Pulse | Switched at withdrawal | Mother and both daughters kept the switch | Family returned to original profile |
|---|---|---:|---:|---:|
| 1202 | 8.0, N-high → G-high | 32/32 | 32/32 | 0/32 |
| 1202 | 0.25, G-high → N-high | 32/32 | 32/32 | 0/32 |
| 1203 | 8.0, N-high → G-high | 32/32 | 32/32 | 0/32 |
| 1203 | 0.25, G-high → N-high | 32/32 | 32/32 | 0/32 |

The mother was scored immediately before division. Both daughters were
scored at birth, at one and three model time units of age, and at t = 26.5.
All same-cue unpulsed families kept their original bands. The cells that
started in the state favored by each pulse also kept that state. The table
counts 32 maternal addresses per direction across the two cue signs in
each history. The addresses and clocks are repeated measurements within
two independent developmental histories.

At t = 26.5 the maximum absolute marker difference from the unpulsed
reciprocal cue at the same daughter address was 0.001135 log units for
the induced N-high state and 0.07103 for the induced G-high state. Thus
the G-high classifications persist while the marker concentrations retain
a measurable difference from the G-high controls.

Together with the [brief-pulse assay](zygote_common_input_memory_assessment.md),
the result supports conditional bistable memory. The same input permits
both profiles. Under the tested brief pulses daughters inherit their
mother's earlier profile. Under the tested longer, stronger pulses they
inherit the new profile. The cue determines the initial assignment and
the intracellular state remains able to change.

The test prescribed a 2.5-unit hold of the 3D geometry during the pulse
in every arm before resuming the saved division wave. Ligand and marker
dynamics continued during the hold. Receptor input was held at 4.5
after withdrawal, leaving the original 6.7-unit follow-up. Both
mechanical clocks and the adaptive marker reference agreed at every
scored milestone. The maximum discrepancy against the reference was
0.000122 log units and the maximum ligand budget residual was 4.33 × 10⁻¹³.
[Replay code](../benchmarks/stage_response/zygote_common_input_memory.py)
