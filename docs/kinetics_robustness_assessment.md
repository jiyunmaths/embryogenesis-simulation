# Basal production changes the weak-coupling memory claim

The registered CPU screen passes its numerical checks. **Coexistence at maintained
supply survives small and moderate basal production, but retention at arbitrarily
weak supply does not.** Adding basal activator production makes the low branch
end at finite coupling. The zero-basal result is a property of that kinetic law,
not a general explanation of robust cellular memory.

This is a target-only assay with held neighbors on accepted fresh-origin
endpoints. It uses **three existing histories (1101–1103), zero new histories**.
There are 144 contexts including both source clocks, eight kinetic variants and
2,844 logical trajectories. These are nested interventions;
they are not thousands of independent biological replicates. Neighbors retain
their historical concentrations rather than re-equilibrating under new kinetics.

## What changed and what survived

The table reports the refined source clock only: 24 contexts per history,
72 total. The other source clock agrees. Each context combines mechanical branch,
background preparation and selected target. Full coupling means s=1.

| Basal production rho | Saturation kappa | Two stable states at full coupling | Distinct crossed outcomes | Contexts with a detected fold | Fold coupling range |
| --- | --- | --- | --- | --- | --- |
| 0 | 0 | 72/72 | 72/72 | 0/72 | none detected |
| 0.0001 | 0 | 72/72 | 72/72 | 72/72 | 0.000880883–0.00398399 |
| 0.001 | 0 | 72/72 | 72/72 | 72/72 | 0.00884421–0.040473 |
| 0.01 | 0 | 72/72 | 72/72 | 72/72 | 0.0921901–0.479184 |
| 0.1 | 0 | 0/72 | 0/72 | 0/72 | none detected |
| 0 | 0.1 | 66/72 | 66/72 | 6/72 | 0.903361–0.997215 |
| 0.001 | 0.1 | 68/72 | 68/72 | 72/72 | 0.0088442–0.965361 |
| 0.01 | 0.1 | 71/72 | 71/72 | 72/72 | 0.0921791–0.980177 |


At rho=0.1 without saturation, both historical starts reach the same sole stable
equilibrium in every context. This does not mean all contexts have identical
equilibria. At rho up to 0.01 without saturation, the two crossed starts still
reach distinct stable equilibria at full coupling despite the finite lower
coupling threshold.

Saturation is a separate sensitivity: with kappa=0.1 and rho=0, only
66/72 contexts retain distinct crossed outcomes at
full coupling; 6/72 converge. The scan also detects
upper-coupling root losses in 6 contexts.
Thus saturation does more than regularize the weak-coupling limit. Where a
context has both lower and upper folds, the table counts that context once;
the machine-readable summary records the number and direction of fold points.

## Withdrawal separates attractor loss from rate effects

The preselected first target in each untouched polarity context is tested from
each available stable s=1 equilibrium. Ramps last 0, 1, 10, 100 or 1000 units;
the waiting control holds for 1000 units before abrupt withdrawal. All end at
s=0.01 and share a 960-unit post-withdrawal window.

| History | Fold at rho=0.0001 | Fold at rho=0.001 | Fold at rho=0.01 |
| --- | --- | --- | --- |
| 1101 | 0.0013022 | 0.0130805 | 0.1370985 |
| 1102 | 0.0012904 | 0.0129620 | 0.1358419 |
| 1103 | 0.0017205 | 0.0173242 | 0.1860378 |


For rho=0, the historical rate dependence is reproduced: in histories 1101/1102,
ramps of 10 units or longer retain the low state while abrupt/1-unit withdrawal
and the waiting control switch high; history 1103 retains low throughout. At
rho=0.0001, this classification is retained and the fold lies below s=0.01.
At rho=0.001 and 0.01, **all schedules and both starting branches approach the
single remaining equilibrium in all three selected histories**. Their folds
lie above the final coupling. Slower withdrawal cannot preserve an equilibrium
that has disappeared. The high-start controls are not evidence of low-state
retention; at rho=0.1 a low s=1 equilibrium is absent.

![Low branches and finite folds](../archive/study-reviews/2026-10-26-kinetics-robustness/kinetics-low-branch.png)

## A small calculation explains the change

At weak coupling, the low branch has small activator and inhibitor. With beta
fixed, eliminating inhibitor and retaining the leading terms gives

$$
0\simeq\rho+sp-a+\frac{\beta a^2}{sq}.
$$

The low and intermediate roots meet when this quadratic has zero discriminant:

$$
s_{\mathrm{fold}}\simeq
\frac{4\beta\rho}{q-4\beta p},\qquad q>4\beta p.
$$

Thus a positive basal source produces a finite lower coupling threshold in
these contexts; the threshold tends to zero with rho. This is a leading-order
approximation, not the fold solver used for the reported thresholds. Exact
folds solve the original equilibrium and zero-eigenvalue equations. Saturation
does not change this leading small-a argument, although it changes finite-a
equilibria. At complete isolation and no saturation, the unique positive state
is a=1+rho, b=(1+rho)^2; the zero boundary is excluded.

Across the 72 refined unsaturated contexts, this leading approximation differs
from the exact fold by at most 0.174% at rho=0.0001 and
1.74% at rho=0.001. No coefficient was fitted to the folds.

## Checks and limitations

- Fourteen focused software tests passed before registration. Production used
  DOP853 and Radau, each carrying its own endpoint through schedule boundaries.
  Maximum sampled log disagreement: 3.58e-08
  against 1e-5.
- A separately implemented rational-equation bracketing calculation checked
  164,708 positive roots; maximum log discrepancy
  1.18e-10. Fold residual/zero-eigenvalue error is at most
  1.78e-15. This is a numerical search, not exhaustive
  interval-certified exclusion of additional bifurcations.
- Independent BDF integration checked all withdrawal trajectories plus a
  metadata-selected subset of crossed trajectories (732 total).
  Maximum sampled log discrepancy: 3.58e-08. All saved
  endpoints were separately reclassified; unresolved endpoints: 0.
- Source-clock endpoints and classifications agree; maximum endpoint log error
  1.34e-05 against 0.001. The rho=kappa=0
  reference reproduces historical crossed endpoints and all withdrawal labels,
  with maximum endpoint log difference 5.38e-11.
- Production took 13.22 minutes on four CPU
  workers; the separate audit took 1.92 minutes. No GPU or
  new moving-mechanics simulation was required.

The held neighbors are externally maintained. This screen does not show whether
the complete 16-cell system retains its patterns with basal production, whether
modified kinetics still forms patterns during development, or whether cells
inherit identities. All changes are nondimensional sensitivity choices without
molecular calibration. Historical outcomes remain valid for their original
equations; extrapolation to arbitrary weak-coupling memory is withdrawn.

## Decision and next test

Proceed to **full-network continuation with re-equilibrated chemistry**, using
uniform, inherited-pattern and exchanged-pattern starting branches on the
frozen 16-cell graphs. Use the same parameterized kinetics. Establish where
stable branches and basins differ before adding more transfer/withdrawal assays.
Existing-data predictors, shape, division inheritance and scale remain the next
scientific objectives in the [revised plan](plan.md).

[Nakao & Mikhailov (2010)](https://doi.org/10.1038/nphys1651) provide the network
multistability/hysteresis context. [Ashwin et al. (2012)](https://doi.org/10.1098/rsta.2011.0306)
distinguish attractor loss from rate-dependent tipping without a bifurcation.
Our finite-fold cases are evidence of the former; the old rate dependence alone
is not a full characterization of a rate-induced tipping boundary.

Evidence: [registered protocol](kinetics_robustness.md),
[configuration](kinetics_robustness_config.json),
[separate audit](../archive/study-reviews/2026-10-26-kinetics-robustness/review.json),
[scientific summary](../archive/study-reviews/2026-10-26-kinetics-robustness/science-summary.json).
Raw outputs: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/kinetics-robustness`.
