# Kinetics robustness on frozen fresh endpoints

Registered design, 2026-10-26. This is the first test after the research-priority
reset. It tests sensitivity of the *existing fixed-neighbor assays*, not fresh
development with modified kinetics or full-network bistability.

## Equations and interpretation

For the selected target cell, use

$$
\dot a=\rho+\frac{a^2}{b(1+\kappa a^2)}-(1+sD_a k)a+sp,
\qquad
\dot b=\beta a^2-(\beta+sD_b k)b+sq.
$$

Here $k=-\Delta_{ii}$ is the target's transport exit coefficient,
$p=D_a\sum_{j\ne i}\Delta_{ij}a_j$ and
$q=D_b\sum_{j\ne i}\Delta_{ij}b_j$ are its input rates from held neighbors.
$s$ scales both incoming transport and outgoing transport losses; it does not
scale production or decay. $\rho$ is basal activator production, in the model's
nondimensional concentration/time units. $\kappa$ limits activator autocatalysis;
inhibitor production remains $\beta a^2$. Setting both to zero exactly recovers
the earlier equations. These values are sensitivity parameters, not biological
measurements. No change is made to the live GPU solver or historical protocols.

At equilibrium, $b=(\beta a^2+sq)/(\beta+sD_bk)$. Thus all positive equilibria
can be found from

$$
[\rho+sp-(1+sD_ak)a](\beta a^2+sq)(1+\kappa a^2)
 +(\beta+sD_bk)a^2=0.
$$

This is cubic without saturation and quintic with it. Roots introduced at
$a=0$ by eliminating the denominator are excluded. Equilibria must satisfy the
original rational equations, and stability is determined from the two-species
Jacobian. At $s=0,\kappa=0$, the unique positive equilibrium is
$(a,b)=(1+\rho,(1+\rho)^2)$. This distinguishes an actual isolated state from the
zero-concentration boundary approached by the historical low branch.

## Fixed design and decision rules

- Reuse all 144 accepted contexts: histories 1101–1103, four mechanical branches,
  both source clocks, untouched/exact-swap/amount-conserving-swap surroundings,
  two selected targets. The replication unit remains **three existing histories**.
- Primary unsaturated sweep: $\rho=0,10^{-4},10^{-3},10^{-2},10^{-1}$.
  Optional saturation screen: $\kappa=0.1$ at $\rho=0,10^{-3},10^{-2}$.
  Basal values span 0.01%–10% of the original unit reaction scale. They are not
  chosen to preserve a desired result. Saturation halves autocatalysis at
  $a=\sqrt{10}$; it is a sensitivity screen, not a fitted regulation model.
- Crossed contexts retain the exact two historical chemical starts and neighbor
  concentrations; evolve the target for 960 units under each kinetic variant.
  This isolates changes in target kinetics. The held neighbors have **not**
  re-equilibrated under the new kinetics. Full coupled-network continuation and
  re-equilibrated surroundings remain the next distinct task.
- Scan coupling $s=10^{-8}$ to 1 at 81 logarithmic points, plus exactly zero.
  Locate each detected root-count transition with equilibrium/zero-eigenvalue
  equations; check roots on both sides. This is a numerical fold search, not an
  exhaustive interval-certified exclusion of other folds or Hopf bifurcations.
- Withdrawal repeats the previously selected first target in untouched polarity
  contexts at both clocks: abrupt, linear ramps of 1/10/100/1000 units, and a
  1000-unit wait followed by an abrupt drop, all from $s=1$ to 0.01, then 960 units.
  Start from each stable equilibrium of the *new* kinetics at $s=1$. Record
  absent low branches explicitly; do not invent a second initial equilibrium.
- DOP853 and Radau must agree in sampled log concentrations within $10^{-5}$.
  Endpoints require residual below $10^{-6}$, largest Jacobian real part below
  $-10^{-8}$ and log RMS distance to a stable root below $10^{-4}$. Otherwise
  report unresolved. Distinct crossed endpoints require log RMS separation >0.1;
  convergence requires separation <=$10^{-4}$, with intermediate cases retained.
- Compare source clocks: endpoint log discrepancies <0.001 and outcome agreement;
  near-fold count discrepancies are reported, not silently rounded. Reproduce
  original $\rho=\kappa=0$ crossed endpoints and withdrawal classifications.
- Separate review: bracket roots of the rational equation, validate fold
  residuals/zero eigenvalues, and independently integrate registered withdrawal
  cases with BDF. Keep solver failures visible; do not promote incomplete checks.

If basal production removes the low branch at finite coupling, the historical
claim of persistence under arbitrarily weak positive supply is specific to the
zero-basal kinetics. Stronger-coupling coexistence may survive and should be
reported separately. Withdrawal beyond a fold is a loss of an attractor;
switching while both attractors survive is a different, basin/rate question.

The reusable implementation is [kinetics.py](../embryo/kinetics.py) and
[frozen_assays.py](../embryo/frozen_assays.py), driven by the adjacent JSON config.
New scientific data are written to the user-selected data4 output root.

## Theory guiding the next task

[Nakao & Mikhailov (2010)](https://doi.org/10.1038/nphys1651) show network
activator–inhibitor patterning with multiple coexisting states and hysteresis.
Their result motivates continuation of our **full 32-variable, 16-cell system**;
the target-only polynomial above is not that analysis. Basins and transient
responses do not follow from eigenvalues alone.
[Ashwin et al. (2012)](https://doi.org/10.1098/rsta.2011.0306) distinguish tipping
caused by loss of an attractor from rate-dependent failure to track an attractor.
Apply that distinction before describing a withdrawal result as rate-induced
tipping. Neither paper validates our biological identity interpretation.
