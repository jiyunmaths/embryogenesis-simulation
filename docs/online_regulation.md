# Online regulatory chemistry during the accepted 16-to-32 window

## Question and scope fixed before execution

Does amount-based N/G/F chemistry, updated while mechanics runs and partitioned
at actual divisions, reproduce the accepted recorded-geometry comparator?
This is one reused history (1101), physical time 258–270, not a new zygote or
an identity claim. Near-uniform and patterned preparations are nested chemical
conditions. Two mechanical clocks and chemistry substeps are numerical repeats.

Keep the optimized GPU inheritance mechanics, PyTorch arrays/matrix operations
and custom CUDA geometry/polarity kernels. Keep the original GM variables so
the legacy trajectory and RNG state can be compared exactly. The new regulatory
amounts are separate and have **no feedback onto mechanics or polarity**.
Do not reinterpret this integration test as a feedback experiment.

## Online state and updates

Use the accepted N/G/F amount equations with E=0.1 V, theta=0.5, alpha=10,
K=0.9, tau_G=tau_F=0.1 and the inherited calibrated exchange coefficient.
Initialize secretion q=E_initial and uptake U=(1-theta)q. Both are carried with
cells; geometry changes do not synthesize them. No chemical partition noise is
added. The extracellular/contact law remains an illustrative proxy.

Maintain float64 Torch arrays for A=V N, B=V G and Q=E F, with compensated
accumulation. Use SSP-RK2 with a positivity substep bound
h max(1,1/tau_G,(theta+U/E+ell² sum(g)/E)/tau_F) <= 0.2.
Every Euler stage and final state must be positive and finite, without clipping.
Accumulate ligand secretion, bulk loss and uptake using the same RK quadrature.

After each mechanical step, advance chemistry using the midpoint of the old
and newly available pre-division geometry. A parallel path uses two half
intervals and their respective interpolated geometry midpoints. These paths
share mechanics. At abscission, integrate to the measured pre-event geometry,
then conservatively partition A/B/Q/q/U using the *realized* daughter volume
fraction. Use the measured post-event graph for subsequent evolution. No future
division fraction, lineage or final-cell lifting map is used by the live update.
Measured post-event volumes may differ from conservative partition by at most
1e-7 relative, the existing replay bound; amounts remain conserved and any tiny
birth-concentration change is reported explicitly.

## Ordered checks and unchanged stopping policy

1. CPU unit checks: compare Torch RHS with the accepted NumPy amount equations;
   test matrix-exponential closed exchange, Radau step refinement, event budgets,
   birth concentrations, carried capacities and invalid inputs.
2. CUDA preflight: CPU/CUDA RHS and a matched update must agree within 1e-11
   relative/absolute scale. Feed the accepted refined-clock, event-resolved
   0.075 geometry to the new kernel, both preparations together, maximum
   interval 0.001875 and its half-interval path. Compare the full saved-knot
   path with the accepted Radau reference: finest maximum log error <0.001.
   This offline preflight may read the old replay; the live adapter does not.
3. Actual GPU mechanics, two clocks 0.001875/0.0009375. Before each full run,
   compare eight same-start steps with and without the attached regulator;
   every original mechanical field, correction, attribute and RNG state must
   agree bitwise. Reload the start. Match all 161 accepted compact observations,
   all 16 division audits and the complete t270 checkpoint exactly. Retain the
   original every-step physical gates. Save compact native-step V/g by active-cell
   epoch, both chemical paths every 0.075 units and both sides of every division;
   do not duplicate large phase-field checkpoints.
4. For each preparation and clock, half-interval versus full-interval chemistry
   must differ by <0.001 max log at common observations and event sides. Against
   the accepted 0.075 continuous replay, the half-interval common-sample error
   must be <0.01. This latter comparison includes geometry sampling error and
   is not a substitute for a same-geometry chemistry reference.
5. Separate CPU saved-data audit: reconstruct V/g from the native-step epochs,
   integrate the concentration equations including dilution with Radau and BDF
   (rtol=1e-9, atol=1e-11, max_step=0.01875), and reconstruct division maps without
   importing the production regulatory kernel. Require solver agreement <1e-5,
   online half-interval agreement with the native-geometry reference <0.001,
   and ligand source-minus-loss residual <1e-8 relative. Compare all saved 0.075
   observations and event sides. Record any tiny actual birth-volume adjustment.
6. Require event molecule and q/U budget error <1e-10 relative, online cumulative
   ligand accounting <1e-10, and birth concentration change <1e-7. Require
   fine/refined mechanical-clock chemistry agreement <0.01 at common observations.
   Report primary N/G profiles and 0.15/0.85, 0.2/0.8, 0.25/0.75 sensitivity,
   but do not identify copied profiles with biological commitment.

Preparation, duration, chemistry and accuracy limits do not change after an
unfavorable result. Geometry failure stops execution. Completed numerical
failures remain in the assessment; they do not trigger automatic finer runs.
All outputs go to the new data4 study directory. The coordinator queues the
separate audit after both mechanical paths finish, then writes the assessment.
No feedback experiment or additional history starts automatically.
