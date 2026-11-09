# Synthetic prehistory-to-forecast identifiability test

## Question and scope

Do native-time predivision NANOG/GATA6 observations constrain the full initial
state and observation map sufficiently to forecast two hours ahead? Run a
bounded CPU synthetic test of the unchanged scalar N/G/F circuit. This extends
the [instantaneous observation examples](LIVE_OBSERVATION_CONTRACT.md) by requiring
candidate trajectories to match the complete supplied prehistory.

No experimental arrays, terminal labels, reserved outcomes or ICM eligibility
assignments are used. There are two illustrative transient initial states, not
two experimental embryos. All clocks, gains, backgrounds, bounds and tolerances
are synthetic choices, not measured biological limits or a noise model.

## Fixed forward problem

Retain self reception W=[1], alpha=10, K=0.9 and tau-G=tau-F=0.1, including
evolving ligand F. Initialize N/G/F at t=-2 hours and integrate in physical hours
using ds/dt=k. Use the instantaneous affine observation Y=beta+gain*(N or G).
There is no reporter maturation model, new regulatory interaction, mechanical
change or division jump. At the hypothetical division at zero, daughters inherit
the same concentration and reception; the forecast is therefore a conditional
continuation test, not a validated cytokinesis model.

Two transient truths have N=2, G=0.5 and initial F=0.5 or 4, with k=0.05,
gains 100/200 and backgrounds 20/10. Generate noiseless pre-observations at:

| Schedule | Times, hours relative to forecast boundary | Scalar observations |
| --- | --- | ---: |
| Hourly, aligned | -2, -1, 0 | 6 |
| Hourly, offset | -1.75, -0.75 | 4 |
| Half-hourly, aligned | -2, -1.5, -1, -0.5, 0 | 10 |
| Half-hourly, offset | -1.75, -1.25, -0.75, -0.25 | 8 |

These reproduce native spacing and possible phase on the 15-minute frame grid;
they are representative schedules, not a reconstruction of every observed event.
A quarter-hour, nine-point diagnostic uses known optics only. It tests the
optimizer under richer synthetic sampling; it is not available reporter data.

## Unknowns and parameterization

Compare known optics (four unknowns N0,G0,F0,k) with unknown optics (eight
unknowns, additionally two gains and two backgrounds). All are constant within
the window. Optimize positive state/clock/gain values in log coordinates;
background coordinates are beta/B. B is a fixed median of each reporter's
supplied pre-observations. This invertible row scaling does not remove data
or change the mathematical rank.

Bounds are frozen in the JSON: positive states in the listed ranges, k in
[0.005,0.5], gains in [10,1000], background in [0,0.8*min(pre-intensity)]. Known
optics are fixed at the generating values, an optimistic calibration control.
Changing these synthetic bounds could change compatible ranges.

## Bounded search, fit freeze and forecast

For each of 18 truth/schedule/optics combinations:

1. Include the generating parameters as an explicitly marked **oracle** candidate
   to verify the forward problem, never as evidence of successful inference.
2. Fit eight fixed seeded starts using predata only, with a fixed evaluation
   budget and bounded least squares. Starts include two weak-sensitivity
   directions and six log-perturbations around the truth. This optimistic
   truth-centered search is not a blinded recovery study. Report termination,
   residuals and active bounds; optimizer success alone is not admissibility.
3. For unknown optics, also try 32 fixed alternative state/clock draws. Fit only
   the affine optical coefficients to the predata by linear least squares,
   retaining draws inside all bounds. With two distinct native times this can
   construct exact prehistory matches analytically. With more times it is only
   a bounded search. No future values inform proposal generation or fitting.
4. Write and hash the complete fit ledger **before** computing its forecasts.
   Then continue every candidate to +0.5,+1,+1.5,+2 hours. The fit API receives
   only pre-observations; future prediction errors never select candidates.

For each candidate, evaluate maximum absolute pre-residual divided by B. Keep
two separately declared compatible sets: <=1e-6 (near-exact diagnostic) and
<=0.01 (illustrative one-percent observation budget). The latter is neither an
estimated experimental noise level nor a confidence region. Report candidate
counts with the oracle clearly identified.

For each set, report the min/max searched prediction envelope and maximum
pairwise future difference divided by B. A difference >0.01 is a **witness of
forecast ambiguity within these assumptions**. No witness is a bounded-search
negative, not proof of forecast uniqueness. Record state/clock/gain ranges and
background/B ranges. Report oracle and constant-continuation errors as synthetic
comparators; candidate truth errors are descriptive, not an experimental contest.

## Local sensitivity and controls

Compute the analytic observation Jacobian at the truth from state variational
equations and the autonomous clock identity dx/dlog(k)=(t+2)*k*f(x). Include
algebraic gain/background derivatives. Save singular values and numerical ranks
at relative cutoffs 1e-8 and 1e-6. Rank cannot exceed the smaller of observation
count and parameter count. Six or four observations cannot identify eight
independent local directions; enough observations or full numerical rank alone
does not prove global or practical identifiability. A rank-deficient Jacobian
alone is not a general nonlinear nonidentifiability theorem.

At exact uniform equilibrium, vary k over 0.005/0.05/0.5. The state derivative
vanishes and all fluorescence futures are constant: clock uncertainty need not
imply forecast uncertainty. This is an analytic control, not an inferred fit.

Tests cover sensitivity derivatives against finite differences, prehistory-only
API, exact oracle readouts, two-time affine reconstruction, bounds and fixed
scaling. Independently reconstruct all candidates within the one-percent set
with scalar Radau equations, checking states and baseline-scaled optical values
to 1e-7. Rebuild residuals, compatible sets and forecast envelopes; recheck all
hashes. Production calculations use DOP853 at rtol=1e-10, atol=1e-12.

## Decision and stopping rule

Register code/config/tests and fixed numerical tolerances before the search.
Complete the panel once. Distinguish verified ambiguity witnesses, bounded
negative searches, local sensitivity results and computational failures. Do not
expand seeds, bounds, time windows or tolerances after seeing the outcome.
Use the result to decide which initialization/observation assumptions need
independent constraints or explicit uncertainty before an experimental forecast.
It cannot resolve missing ICM eligibility, prove a biological mechanism, or
qualify the held-out datasets. No empirical fit or GPU run follows automatically.
