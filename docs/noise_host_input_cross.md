# Host expression noise crossed with live reference signal history

Registered 13 November 2026 before new scientific integrations.
[Fixed protocol](noise_host_input_cross_protocol.json).

**Completed; reviewed 13 November:** [assessment and interpretation limits](noise_host_input_cross_assessment.md).
The two conditional off-diagonal responses produce substantial loss of N
dominance, with numerical acceptance and important input-feedback limits.

The preceding study removed future noise from the entire population. It could
not separate host noise from the changed ligand history. This comparison reuses
the same 24 prepared populations, scales 300/100, sites, original random streams
and initial states, with two matched timesteps (0.00125/0.000625).

Run natural enclosed and one-sided references, each with system noise on/off.
Their secretion, ligand loss and conservative exchange remain fully dynamic.
At each Euler substep, a parallel host probe reads the reference host's current
ligand F and evolves G/N/R/E with its own noise flag:

| Reference signal history | Probe host noise on | Probe host noise off |
|---|---|---|
| Noisy natural population | Match noisy reference host | New conditional response |
| Noise-free natural population | New conditional response | Match noise-free reference host |

The probes start from the identical inherited host state and do not feed back
into the reference tissue or ligand. They are conditional response calculations,
not additional secretors or fully coupled replacement cells. Inputs are consumed
live at every solver step; no saved-signal interpolation is introduced. The two
diagonal probes must match their reference hosts exactly, and reference states,
ligand and window means must reproduce the qualified parent within 1e-12.

Pair host Gaussian increments across inputs; the on probe uses the original
host's increments and the off probe multiplies its noise amplitude by zero.
Inherited stochastic differences remain. No new noise family is generated.
Noisy input histories include the reference host's own feedback, not just noise
from neighbors. They can differ from noise-free histories in mean and drift as
well as variance. Interpret a signal-history effect accordingly; it does not
identify a neighbors-only or input-variance mechanism.

Use the original window-mean activity bands at 200/300. Report all four host
bands, continuous profiles and the following paired contrasts: host-noise
effect at fixed input; signal-history effect at fixed host noise; their
interaction; and enclosed versus one-sided responses in each combination.
Resolved contrasts require absolute fraction difference >=0.25 and >2 paired
population standard errors, with the sign retained. Nulls do not fail numerical
acceptance or authorize more conditions.

Numerical gates include exact starts/maps, exact diagonal shams, parent replay,
finite physical states, input mapping, reference ligand conservation and
timestep agreement (readout fractions <=0.125; mean normalized host G/N <=0.05).
Save reference/probe states and input every model-time unit, component boundary
diagnostics and original ten-unit window means. An independent saved-array
reader reconstructs counts, contrasts, gates, snapshots and hashes without
running integrations or importing producer analysis. It cannot reconstruct
every unsaved substep independently.

Two single-thread CPU workers execute the two timesteps. The run stops after
this matrix, including if qualified outcomes are null or numerical gates fail.
These are 24 reused preparation families and zero new developmental histories,
with no kinetics fit, physical noise calibration, growth, division or mechanics.
