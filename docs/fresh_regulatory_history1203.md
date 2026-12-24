# Third reserved fresh regulatory history

Execute **history 1203**, the final independent history reserved in the
[fresh-zygote design](fresh_regulatory_development.md). The
[completed history-1202 comparison](fresh_regulatory_history1202_assessment.md)
replicates history 1201: all four conditions form regulatory profiles, while
polarity reduces contact conductance without preventing onset. This final
comparison tests replication under the same parameters, not a new mechanism.

## Fixed scope

Run a fresh feedback-off baseline and matched material, polarity and combined
branches, each at dt=0.000234375 and 0.0001171875: **eight GPU trajectories,
32 independent CPU references, one developmental history**. Use the original
mechanical configurations with only their history/seed changed to 1203.
Preserve the intracellular N/G circuit, finite extracellular ligand amounts,
lineage-address random law, homogeneous zygote, zero chemical partition noise,
feedback coefficients, grid 120 cubed, domain half-width 2.24, t=0–24 window,
0.15 observation interval, progressive cleavage and 32-cell cap. No starting
geometry or chemistry is inherited from either earlier history.

Run control, material, polarity and combined in that order. Each branch must
pass both GPU paths, eight independent Radau/BDF references and its saved-data
audit before the next begins. Keep rtol=1e-12/1e-13, atol=1e-14/1e-15 and
maximum reference step 0.0046875. Use one GPU trajectory at a time on the
GTX1080Ti and two fresh single-thread CPU reference workers, with the same
48-GiB coordinator ceiling, zero swap and 12-GiB per-reference address limit.
Keep the qualified PyTorch/custom CUDA backend and every numerical, physical,
conservation, birth, checkpoint and timestep gate unchanged.

## Qualification and interpretation

Before launch, verify that all eight actual grid-120 starts share the matched
history-1203 inputs, while history-specific random states and cycle draws differ
from both 1201 and 1202. Pin these signatures and recheck them in each live
worker. Reuse the historical scientific auditor byte-for-byte. Its baseline
lookup and reported history are parameters. Replay the full accepted
history-1202 polarity audit into a separate validation folder and require
identical results apart from the generation timestamp and auditor source hash.
The scoped JSON writer retains false gates and rejects overwrites.

A numerical failure stops execution without replacing the history, changing
gates or extending the horizon. Absence of formation is a valid outcome if
checks pass. Report continuous chemistry, all three profile thresholds,
formation relative to division, contact conductance, axis ratio and Moran I
with and without sister contacts. Branch effects are descriptive; introduce
no new significance or effect-size floor. Cell-specific trajectory qualification,
biological identity and inheritance remain separate from aggregate acceptance.
Resolved profiles after the division cap do not establish formation during
proliferation or inheritance. The zero eligible inheritance observations in the
first two histories do not justify silently adding divisions to this replication.

This closes the originally reserved cohort if successful. Analyze 1203 on its
own before synthesizing the **three histories**, without counting branches,
clocks, cells or reference solvers as independent replicates. No further history,
parameter sweep, inheritance challenge or manuscript revision is queued by this
coordinator.

All new arrays and checkpoints go to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-h1203`.
The protocol pins the accepted preceding assessment, source files, launch checks
and initial signatures. Earlier attempts and their sources remain unchanged.
