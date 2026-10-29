# Moving mechanics: adhesion, polarity, sorting and tissue shape

## Registered question

Does the candidate identified by the [local force screen](mechanics_shape_screen_assessment.md)
produce lasting spatial organization when chemicals and cells evolve together?
The local derivative is only a selection aid; it cannot answer this question.

Use the accepted feedback-off t=258 endpoints of histories 1101–1103, always
the finer saved source. Each condition starts from the **same source arrays**
in its history. Preserve chemistry, phase carry, chemical corrections,
polarity, target volumes, cell IDs, lineage and random streams. No uniform
chemistry reset, division, supplied fate class, transport change or new
developmental history is introduced. The intervention changes material
coefficients on a mature tissue; it does not reconstruct formation with those
coefficients.

| Condition | Activity–tension contrast c_gamma | Activity–adhesion contrast c_A | Polarity contrast chi |
| --- | ---: | ---: | ---: |
| Passive material control | 0 | 0 | 0 |
| Adhesion only | 0 | 0.9 | 0 |
| Polarity only | 0 | 0 | 0.35 |
| Selected combination | 0 | 0.9 | 0.35 |

Polarity dynamics continue in every condition; the intervention changes its
mechanical action. Chemistry, conservative area/distance transport, mechanics
and volume-induced dilution all evolve. These are 12 nested history–condition
comparisons, each at two integration timesteps, **three independent histories**.

## Solver and staged execution

Use a separately named mature adapter retaining the optimized CUDA geometry
and force kernels, with the original full float64 PyTorch matrix product for
adhesion. The constant-adhesion shortcut is not used. No CUDA source or existing
scientific backend is modified. The adapter retains the complete carry schema
and single-pass lossless checkpoint storage; it rejects division and fate
variables. A new backend tag prevents silent restoration by an incompatible
solver. Its acceptance is restricted to the checks below.

1. **Actual-start prefixes:** for all 24 paths, compare eight steps with both
   the independent CPU reference and original general-adhesion GPU backend.
   Assert exact preservation of initial state arrays after coefficient/clock
   changes. No scientific path starts unless all prefixes pass.
2. **Six-unit physical/numerical screen:** run all paths from t=258 to 264 at
   dt=0.001875 and 0.0009375. Compare each complete same-start pair. Record an
   exact eight-step save/restore replay at its endpoint. Replay probes do not
   advance the saved scientific state. All 12 pairs must pass before extension.
3. **Bounded continuation:** restore each six-unit checkpoint and continue to
   elapsed 60 (t=318). Repeat full-window comparisons and endpoint replay. Stop
   on any numerical or physical failure and retain evidence; do not adjust
   tolerances automatically. Scientific null results are valid outcomes.

Sample every 0.3 model-time units. Save source references and preparation
manifests rather than 24 duplicate initial fields. Store full carry-preserving
checkpoints at elapsed 6 and 60, plus failure states if needed. New files go to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-mechanics`.
Run sequentially on the free GTX1080Ti; avoid concurrent full-grid paths that
compete for its memory. No study starts on the display GPU.

## Numerical and physical gates

At every step: positive finite chemicals, finite fields/corrections, no phase
clipping, maximum relative volume error <5%, minimum radius >=4 voxels, and
dilution amount error <=2e-14. At observations: boundary occupancy <0.01,
each cell connected at phi>=0.5, the contact graph connected, no divisions,
unchanged lineage/targets/random streams, polarity norm <=1+1e-12, and
transport row-sum/volume-conservation residual <=1e-10. With positive chemicals,
the original coefficient law and contrasts below one guarantee positive
tension/adhesion; no exponential replacement or sign-changing extension is used.

Prefix limits: phase and represented-phase differences <=2e-5; chemical-log,
polarity, relative volume and relative transport discrepancies <=1e-5.
Optimized/original-GPU phase, represented phase, chemical log and polarity
discrepancies must each be <=1e-5.

Same-start timestep limits over the whole observation window: chemical log
and polarity <=0.01, relative volume <=0.005, relative transport <=0.01,
represented endpoint phase <=0.02; no ID/parent mismatches. Additional
organization limits: weighted I difference <=0.005, chemical-position moment
difference <=0.0005, axis-ratio relative difference <=0.01, identifiable-axis
angle <=0.5 degrees, no axis-availability mismatches, and at most two sampled
contact-support mismatches. Such mismatches remain reported, even on passing
paths. These gates do not establish spatial convergence.

## Measurements and predeclared screens

Retain the full raw contact matrix, conservative transport, concentrations,
cell centroids, volumes, polarity and tissue covariance at each observation.
Measure I using both **fixed initial log-activator scores** attached to cell
IDs and the evolving scores. Also measure unweighted contact-graph I. A rise
in weighted I alone is contact reweighting, not evidence of rearrangement.

Count gained and lost contacts relative to the initial graph only after their
new status persists for 1.5 units. These are durable contact changes, not
automatically paired T1 transitions. Repeat topology diagnostics at relative
contact cutoffs 0.01, 0.02 and 0.04 without changing the simulated transport.
Record a continuous chemical-position moment and centroids to describe motion
without assigning binary cell identities.

Use elapsed 48–60 as the late window. The **sorting screen** requires fixed-score
weighted I>0 throughout it, at least 0.1 excess over the matched passive control
throughout it, positive fixed-score topology I at all three diagnostic cutoffs,
at least one durable gained and lost contact, and an endpoint upper-tail
permutation p<=0.05 (9,999 fixed-seed permutations). This is a descriptive
within-history organization screen; cells, cutoffs and controls are not
independent replicates. Evolving-score I is reported separately to expose
chemical relabeling. Do not claim general sorting from a single passing history.

The **shape screen** requires late axis ratio>=1.2, a unique long axis with gap
>=0.05 at every late sample, rotation<=15 degrees from the first late axis,
relative late axis-ratio range<=5%, and at least 0.05 axis-ratio excess over
passive throughout the late window. Use the covariance of capped full-field
occupancy, not the covariance of cell centers. Existing anisotropy alone does
not pass the causal shape test. Report axis rotations as unoriented vectors.

The automatic report uses the refined integration clock, while the paired
trajectories remain available for review. Scientific acceptance still requires
assessment of the completed evidence, including threshold sensitivity and
whether any contact discrepancies affect the conclusion. Stop this bounded
study at 60 even if null; do not automatically lengthen or strengthen coupling.
Broader parameter sweeps, a mechanics surrogate and patterned divisions remain
separate decisions.

Configuration: [moving_mechanics_config.json](moving_mechanics_config.json).
Runner: [mechanics_assays.py](../embryo/mechanics_assays.py).
