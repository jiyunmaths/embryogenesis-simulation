# Joint-observable transient feasibility: bounded existing-parameter test

Register source, configuration and input hashes before running. This is an
exploratory early-data calibration revision, not a blind validation or new
mechanism. Keep the dynamic shared-ligand equations, alpha=10, K=0.9,
tau_G=tau_F=0.1, fixed cell numbers, hard EPI readout and nine bounded mapping
widths unchanged. No added noise, gene, fate lock, mechanics or late outcome.
The previously unfitted rank observable is now a calibration constraint.

Use the same four early litters on four collection dates: nine measured starting
embryos and 26 experimental endpoint embryos. Starting thresholds and IQRs are
fit only within each training set, as before. Compute the all-litter fit and four
omitted-litter fits. Withheld starting fluorescence can initialize a prediction,
but withheld marker labels, endpoint fractions and correlations cannot select
parameters, widths or thresholds. Previously inspected early data remain
exploratory; the late-stage outcomes stay closed.

## Search and constraints

To expose transients preceding rapid G relaxation, extend the common clock k
downward from the old minimum 0.02: 33 logarithmic points from 0.0002 up to but
excluding 0.02, then 65 logarithmic points from 0.02 through 1. Thus the new
98-point clock grid includes the original 33 clock points. Remaining reception r
uses the sorted unique union of 65 logarithmic points from 0.0001 to 1 and 71
linear points from 0.30 to 1.00. This refines the old selected 0.56–0.75 region
without inferring that a grid value is measured drug potency. Control r=1.
Keep actual exposure hours. Reuse each trajectory across all clock choices.

For every mapping and grid point, save each starting-embryo prediction for both
arms: EPI fraction, raw Spearman rho and rank-qualification flag. Aggregate
embryos equally within litter/arm; do not pool cells. Targets are the original
early fractions and the experimental means already frozen in `joint-marker-v1`.

Require all relevant training profiles to have at least five cells, both
channel ranges/alpha >1e-5, defined raw/collapsed ranks, and raw versus
near-tie-collapsed rho shift <=0.05 (same absolute block span 1e-7*alpha).
Otherwise that grid candidate is ineligible; no profile may be dropped to
improve the fit. Cross-solver rank consistency is checked for selected fits.

Define a training discrepancy score as the maximum over training litters of:
initial-fraction error/0.10; control and treated fraction errors/0.10;
treated-minus-control fraction-effect error/0.10; and each arm's rho error/0.20.
The score <=1 means all practical constraints pass. It is not a likelihood or
confidence statistic. Select the smallest score; break exact ties by the center
of the grid indices, then smaller indices, then ascending N/G width factors.
Use training information only. This minimax objective explicitly prevents a
good average fit from concealing one badly fitted litter.

Report feasible counts separately for fraction constraints, rank constraints,
and their intersection, plus best joint and component discrepancies by mapping.
Rank-only feasibility still requires a qualified model profile. Fraction-only
counts are also reported without rank qualification so the origin of rejection
is visible. Report selected all-data and omitted-litter predictions, grid-boundary
contacts and their early-transient versus old-clock-range location. Failure
is bounded to sampled parameters and fixed observation assumptions, not a proof
over all continuous parameters. No automatic second sweep follows.

## Selected-fit verification and reporting

Four CPU processes, one numerical-library thread each. Use retained adaptive
LSODA with rtol=1e-11, atol=1e-13 and analytical Jacobian, no state clipping.
The accelerated rank calculation must match SciPy average ranks and the prior
near-tie convention before launch. It changes analysis cost, not dynamics.

For each selected full/omitted fit, run all nine starting-embryo populations in
both arms with LSODA, Radau and BDF at 13 sampled times. Require state discrepancy
/alpha <=1e-7, identical hard fractions (1e-8 tolerance), and the registered rank
criteria including solver rho spread <=0.02. Save all reference arrays, including
training and omitted embryos. Verify re-integrated predictions reproduce saved
grid fractions and ranks; preserve failures, never choose a different candidate
after reference results. Distinguish state/fraction acceptance from rank
qualification and scientific accuracy.

Score full training and omitted predictions separately; all original arm/effect
and rho tolerances remain. Report omitted effect MAE against zero, training-mean
and duration-only baselines. For rho compare zero and fixed -1 baselines, and
report unavailable cases explicitly. Do not pool unqualified profiles into
accepted summaries. Re-score exact-row-deduplicated targets without refitting.
Endpoint concentration cuts and measurement noise remain uncalibrated: a fitted
success would be conditional, and a deterministic failure does not identify
the missing biological or observational mechanism.

Stop after this bounded search, selected reference checks, saved-data review and
decision. Do not open late outcomes, change the model or restart backend
qualification automatically.
