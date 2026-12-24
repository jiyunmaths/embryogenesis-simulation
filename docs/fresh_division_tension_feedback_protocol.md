# Cortical tension feedback during the early division wave

Use histories 1301–1303 and all three cue conditions (zero, positive and
reversed). Match the completed [early-wave experiment](fresh_division_during_formation_assessment.md)
at $t=16.2$, including the birth map, volumes, cue and concentrations.
Keep the 120³ mechanical grid, phase carry, timestep, scheduled division
times, endogenous ligand kinetics and conservative transport. Start all
feedback runs from this common entry before the next ring is due.

Use the continuous NANOG concentration to set each cell's tension,

$$
\gamma_i(t)=\gamma_0\left[1+0.25\,r(t)\tanh\!\left(\log\frac{N_i(t)}{N_*}\right)\right],
$$

where $N_*$ is the original uniform zygote value and $r$ is the existing
smooth ramp from zero to one between $t=16.2$ and $t=16.5$. This is a
bounded sensitivity test. Leave adhesion and polarity-dependent tension
modulation at the feedback-off settings. Use a separate moving tissue
for each cue condition.

Follow each run through $t=23.85$. Compare sustained N-high/G-high
coexistence, onset relative to cytokinesis, division completion, and
profile retention for both daughters of resolved mothers. Record
intermediate-origin families separately. Compare conductances and cell
volumes at common times and lineage addresses when the living address
sets agree. Record tension contrast, shape and ligand budgets. Apply
the existing phase-field and conservative division quality checks.
Report saved-observation daughter retention and flag any shortened
follow-up due to differences in actual birth times. The comparison uses
three independent histories with cue conditions nested within history.

A change in the coupled outcome estimates the effect of this specific
tension law and gain. Attributing it to transport or dilution would
require replaying the chemistry on the paired geometries with those
channels controlled separately.
