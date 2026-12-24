# Interval-resolved ligand replay in history 1313

The original replay held the preceding interval's last ligand reading constant. In history 1313 that procedure changed 16 of 128 final labels even in the normal-growth replay control. This follow-up keeps the same mechanics and hydraulic timestep (0.0625), ligand and memory equations, intervention window (t = 9.125 to 20), and endpoint (t = 34.5).

1. Repeat the native control and record the weighted extracellular ligand reading from the chemistry solver's dense solution at 65 points per integration interval. Sample the beginning of each interval after its division and geometry updates. Keep separate interval traces so changes at interval boundaries are preserved.
2. Feed the sampled input to the regulatory equations using shape-preserving cubic interpolation at each chemistry solver evaluation. Use the recipient's own intracellular memory and continue evolving its extracellular ligand amounts. Match control and recipient intervals and cell addresses exactly.
3. First replay on the normal-growth control. Run the slowed-growth replay only if the recorded native control and the replay-only control both pass numerical checks and reproduce all 128 final labels from the archived control.
4. In the slowed arm, score the same ten archived NANOG-to-GATA6 daughter endpoints at t = 34.5. Report the number restored to NANOG-high and all new label disagreements. Keep the result specific to history 1313 and this timestep.
