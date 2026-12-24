# Second reserved fresh regulatory history

Execute history **1202**, reserved by the original
[fresh-zygote design](fresh_regulatory_development.md), following the completed
history-1201 mechanical comparison. The first history forms 16 N-high/16 G-high
profiles with and without feedback; polarity reduces conductance without
preventing onset. This stage tests whether those observations repeat in an
independent developmental history. History 1203 is not queued automatically.

## Fixed scope

Run a new feedback-off baseline and the same material, polarity and combined
branches, each at dt=0.000234375 and 0.0001171875: **eight GPU trajectories,
32 CPU references, one independent history**. Change only the history/seed from
1201 to 1202 in the mechanical configurations. Preserve the lineage-address
random law, matched inputs across branches, homogeneous N/G/F start, zero
partition noise, parameter values, grid 120 cubed, domain half-width 2.24,
t=0–24 window, observation interval 0.15, progressive cleavage and 32-cell cap.
No geometry, chemical profile or checkpoint is inherited from history 1201.

Run control, material, polarity and combined in order. Each branch must pass
both GPU paths, eight independent Radau/BDF references and the saved-data audit
before the next begins. References use the accepted rtol=1e-12/1e-13,
atol=1e-14/1e-15 and maximum step 0.0046875. Use one GPU trajectory at a time
on the GTX1080Ti and two fresh single-thread CPU reference processes.
The qualified PyTorch arrays/custom CUDA kernels and all numerical, physical,
conservation, checkpoint, birth, clock and reference gates remain unchanged.

## Execution checks and interpretation

Before launch, check the actual grid-120 starting signatures for every planned
branch/clock, their matching within history 1202 and distinct random inputs
from history 1201. The live worker rechecks those signatures before integration.
Parameterize only the historical auditor's baseline paths and reported history;
retain its scientific functions/assertions. Replay the complete accepted
history-1201 polarity audit and require identical results except generation
time and the auditor source hash. Keep lossless NumPy-scalar JSON output and
reject overwrites or unregistered report destinations. No old artifact changes.

Absence of formation is a valid scientific outcome if checks pass. A failure
stops execution without replacing the history, loosening gates or extending
the horizon. Report continuous chemistry, all three profile thresholds, onset
relative to division, conductance, Moran I with/without sisters and axis ratio.
Compare branch effects at both clocks; no new significance/effect threshold is
introduced. Aggregate acceptance does not qualify individual-cell trajectories,
biological identity or inheritance. Formation after the cap remains separate
from formation during proliferation. Analyze history 1202 separately before
any synthesis with history 1201; numerical repeats are not additional histories.

New output is saved to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-h1202`.
The protocol pins sources, checks and the accepted preceding assessment.
The coordinator retains the 48-GiB memory ceiling and zero swap; CPU reference
children retain their 12-GiB virtual-memory limit. Physics and backend
optimization, extra inheritance challenges and manuscript revision are outside
this bounded stage.
