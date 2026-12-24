# Both profiles persist when a single family resumes endogenous sensing

In both independent histories, 1202 and 1203, all 32 mothers switched in
each pulse direction. After withdrawal the mother and both daughters
retained the induced profile through t = 26.5 in every family under each
ligand condition. All same-address untreated controls kept the original
profile at the scored milestones. [Protocol](zygote_single_mother_washout_protocol.md) · [Paired counts](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-mother-washout-v1/comparison.json)

| Sensing after the pulse | N-high → G-high families retained, per history | G-high → N-high families retained, per history |
|---|---:|---:|
| Fixed 4.5 | 32/32 | 32/32 |
| Local ligand from the untreated preparation | 32/32 | 32/32 |
| Native ligand in the pulsed preparation | 32/32 | 32/32 |

Each arm began at withdrawal with the same pulsed molecular amounts. Only
the target mother and later her daughters received the designated sensing
intervention. The other cells continuously sensed their own ligand.
The saved volume and contact trajectories advanced through the pulse and
division wave. Retention was checked before and after division and at every
completed chemistry step through t = 26.5. Neither timestep recorded an
exit from the switched band in any tracked family member.

The replayed and native ligand histories differed. For N-high mothers
pulsed into G-high, the untreated replay spanned 4.44–4.99 and the native
signal spanned 4.10–4.59 across the two histories. For mothers pulsed in
the other direction, the corresponding ranges were 3.94–4.59 and
4.44–4.90. All observed inputs fell in the fixed-volume coexistence range
of the model. At t = 26.5 the largest native-to-replay marker ratio was
1.53, for N in a G-high daughter of address `10110` in history 1203.
The signaling environment thus changed marker levels while preserving
the induced classes in these preparations.

The untreated-replay arm gave the pulsed family and the untreated family
the same local signals at corresponding addresses. Their different
profiles show that intracellular history can carry the switch under an
untreated tissue signal. The native arm shows that the simulated tissue
can supply this support itself over one division. The two cue signs,
families, sensing arms and time steps are repeated measurements within
two histories.

Both mechanical clocks and chemistry steps agreed on every scored
classification. The maximum across-clock endpoint marker difference was
6.84 × 10⁻⁵ log units and the largest ligand-budget residual was
1.08 × 10⁻¹³. [Replay code](../benchmarks/stage_response/zygote_single_mother_washout.py)
