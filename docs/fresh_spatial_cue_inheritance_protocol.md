# Does a weak zygote cue produce inherited profiles under endogenous signaling?

Start three independent 120³ developmental histories with seeds 1301,
1302 and 1303 at the established mechanical step 0.000234375. Preserve
the prior feedback-off mechanical law, lineage-specific cycle jitter,
shape-directed cleavage, progressive cytokinesis and phase carry.
Initialize identical mean N/G/ligand in one spherical zygote per
history. Evaluate zero cue and two opposite spatial cues on each shared
mechanical trajectory, using one-way coupling from mechanics to chemistry.

Use the [previous weak patch and mixing law](zygote_cue_mixing_protocol.md).
The Gaussian amplitude is 0.05 of initial mean N, width is 0.20 and the
centers are at x = +0.60 and x = −0.60 in the initial laboratory frame.
Subtract each occupancy-weighted mean. Start each patch at t = 0 and
use mixing index 8. Project the initial zygote occupancy and the two
patches into slices normal to the actual first cleavage. Transport each
patch in cumulative material-volume coordinates until abscission, then
partition its surviving excess using the actual two daughter fields.
The patch directions are chosen before cleavage. No later chemical
perturbation, marker assignment, ligand override or partition noise is
applied. Use slice widths dx/4 and dx/8 to audit projection and the
existing cosine and finite-volume solutions to audit mixing.

Keep the first development cap at 32 cells. Score immediately after the
last initial cleavage and at t = 24. At t = 24 schedule one new division
per maternal address, starting at t = 24.15 with 0.1 spacing and fixed
permutation seed 1301064. Advance mechanics continuously through
t = 31.5. Keep every history and arm in the analysis regardless of profile
formation. Every cell senses its own evolving ligand throughout. Report
N-high, G-high and intermediate counts at both formation anchors, the
fraction of addresses reversed by cue reversal and which first-daughter
lineage inherited excess N. Record the first sampled interval with
both profiles present through the rest of the 32-cell stage.

Use the primary N/G classifier. For each mother, score her profile just
before abscission, each daughter at birth, the first observations at or
after ages one and three, and the final sample. Report stricter retention
at every chemistry step using an independent CPU replay. Count maternal
N-high and G-high families separately. Keep intermediate mothers in a
separate formation outcome because their daughters may resolve later.
Require a formed profile for inheritance eligibility. Report opposite
or intermediate daughter profiles, continuous departures and their times.

Require complete lineage/event maps, positive amounts, valid core and
boundary geometry, conservative transfer and closed ligand budgets.
Compare the two online chemistry substeps and an independent CPU
integration with a halved chemistry step on saved geometry. The three
mechanical seeds supply the independent histories. The numerical tests
hold the mechanical timestep and grid fixed.
