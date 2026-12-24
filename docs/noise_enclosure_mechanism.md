# Does enclosure act through ongoing noise and the host's ligand input?

Registered 12 November 2026 before new mechanism integrations.
[Fixed protocol](noise_enclosure_mechanism_protocol.json).

**Completed; reviewed 13 November:** [assessment and limits](noise_enclosure_mechanism_assessment.md).
All numerical gates pass. Global noise withdrawal prevents the endpoint response;
host noise versus ligand-history fluctuations remains unresolved.

Reuse the exact 24 starting preparations, sites, original population IDs and
noise scales 300/100 from the qualified
[conditional numerical check](noise_enclosure_numerics_assessment.md). All
branches start at time 100, end at 300 and retain the published source kinetics,
full dynamic ligand secretion/loss/transport and historical clipped noise law.
Run at steps 0.00125 and 0.000625 with the same coupled Brownian paths as the
parent, using two single-thread CPU workers, one per timestep.

Each prepared population has eight branches under both ongoing noise and noise
withdrawal:

| Branch | Host input | Physical preparation |
|---|---|---|
| Untouched | Own actual ligand | Original ring |
| Enclosed | Own actual ligand | N-dominant copy on each side |
| One side | Own actual ligand | One N copy beside; one apart |
| Coactive both sides | Own actual ligand | Coactive copies around host |
| Enclosed self-replay | Natural enclosed reference input | Enclosed |
| One-side self-replay | Natural one-sided reference input | One side |
| Enclosed reads one side | Natural one-sided reference input | Enclosed |
| One side reads enclosed | Natural enclosed reference input | One side |

Only the selected central host's receptor ligand input is overridden. The
reference is the simultaneous natural branch in the **same noise condition**,
evaluated at the old-time Euler state. Donor branches do not receive feedback
from replay branches. Self-replays must agree exactly with their natural
references. The reciprocal input exchanges test prevention and sufficiency
without choosing a new favorable signal strength or trajectory.

Actual ligand F is never clamped or replaced. All compartments keep endogenous
secretion, loss and conservative exchange, including in replay branches. This
is an imposed receptor-input experiment, not a physically calibrated extracellular
ligand treatment. Replacing input can subsequently change host secretion and
the branch's endogenous ligand; that response is part of the coupled system.

Noise withdrawal removes future noise from all G/N/R variables at time 100;
it preserves all inherited stochastic differences. A deterministic response
therefore tests these prepared states, not onset from exact uniform chemistry
or a general loss of linear stability.

Use the original ten-unit window-mean activity bands at 200 and 300. Report
individual host bands, continuous G/N/R/E and actual/input ligand trajectories,
boundary corrections and ligand budgets. A substantial mechanism contrast
requires at least 0.25 difference in the relevant host-loss fraction. Noise
assistance and reciprocal replay contrasts additionally must exceed two paired
population standard errors. Report smaller or mixed effects without redefining
the outcome. Numerical acceptance is separate from whether any mechanism
criterion is met.

Numerical checks require exact common starts/maps, exact self-replay, parent
natural-noise replay within 1e-12, finite physical states, relative ligand-budget
residual <=1e-10, transport-sum residual <=1e-12, and agreement across the two
steps (host-loss/whole-population fractions <=0.125 and mean normalized host G/N
differences <=0.05). An independent saved-array reader reconstructs every
reported decision and verifies artifacts without integrating or importing the
producer's analysis. Saved snapshots cannot reconstruct every unsaved substep.

These remain 24 paired reused stochastic preparations, zero new developmental
histories, and an uncalibrated noise law on a one-dimensional ring. No new
preparation, amplitude, horizon, gene knockout, fit or mechanics run follows
automatically. The matrix stops after the registered two timesteps, including
if numerical acceptance or the proposed mechanism fails.
