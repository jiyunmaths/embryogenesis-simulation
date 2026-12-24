# Replay the partial-ligand cutoff in two variables

Use the 32 N-origin families from the [partial-sham experiment](zygote_partial_sham_ligand_assessment.md).
Start at pulse withdrawal ($t=27$) with each mother's saved NANOG and
GATA6 amounts. Prescribe 45.5% or 45.6% of the matched untreated
cell's ligand concentration and replay the geometry through $t=36$.
Sample the untreated ligand on the chemistry clock of the original
solver. Use the same event geometry and conservative amount transfers.
The two-variable system has no evolving ligand after the input
history is captured.

Integrate the marker amounts with fourth-order Runge–Kutta on linear
interpolants of the input histories. Check both mechanical clocks
with the original and halved chemistry step for input capture.
Compare all 32 mothers and 64 daughters with the corresponding
archived classifications at both doses. Record first exits, endpoint
marker concentrations and the maximum differences in exit times and
endpoint concentrations. Use the original G-high band and score both
sides of every birth along with the intervening trajectory.

For the lower dose, run two counterfactuals. First, raise any
below-fold ligand values to the isolated G-high branch's lower fold.
Second, remove continuous dilution between births while preserving
the recorded concentration change at division. These controls test
whether a static fold crossing or dilution alone accounts for the
observed exits. Interpret passing at the higher dose over the
specified window through $t=36$. Clocks and families are repeated
observations within a single simulated tissue.
