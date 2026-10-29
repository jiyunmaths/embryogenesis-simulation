# Cell removal with extracellular space retained

## Prospective question and fixed scope

Does the population response depend on deleting extracellular space and ligand
along with a cell? Do high/low threshold classifications hide or exaggerate
changes in the continuous expression distribution? This bounded frozen assay
reuses the [completed extracellular study](extracellular_regulation_assessment.md).
It does not run new development or alter the live GPU model.

Reuse every numerically qualified removal pair at both eligible stages in the
parent study: 276 selected removals across thirteen eligible families, nested
in three histories. Twelve families use broader transport with four timing
settings per history; the remaining family is weaker transport in history 1103
with slow signal. Do not invent stages for the eleven ineligible preparations.
The history-1101 extended/slow-G early removal [18,21] remains excluded. Reuse
the exact preparation time, source states, selected IDs, coefficients, transport
calibration, reference sham, 240-unit duration and observation thresholds.

## Three matched removal conditions

1. **Deleted space:** the accepted parent trajectory deletes the two cells and
   their extracellular compartments, incident edges and signal amounts.
2. **Retained space:** remove the cells' N/G variables and secretion, but retain
   all extracellular compartments, capacities, edges and initial signal.
3. **Retained, initially cleared space:** identical to condition 2 except set
   signal to exactly zero in the two vacated compartments at the intervention.
   Signal immediately redistributes thereafter; the vacated sites are not
   clamped and can receive ligand. This is a declared removal of ligand amount,
   not a source-free or zero-concentration boundary throughout the run.

The first contrast changes the extracellular environment and starting ligand
amount together. The second contrast, between retained and cleared conditions,
isolates initial residual ligand at a fixed post-removal dynamical system.
These spaces are abstract compartments. The experiment does not resolve injury,
cell debris, wound closure, changes in permeability, a surrounding bath or
extracellular-space remodeling.

## Living cells and extracellular compartments are separate

There are $n=14$ surviving cells and $m=16$ extracellular sites in the retained
arms. Let $C$ be the $m\times n$ matrix that places each living cell at its
original site: $C_{ki}=1$ only when cell $i$ occupies site $k$. Vacant rows have
no secretion. Each cell reads $S=C^TF$. With $E_k=\eta V_k$ inherited from the
original sixteen-cell preparation and $M_E=\operatorname{diag}(E)$,

$$
\begin{aligned}
\dot N_i&=\frac{\alpha}{1+(S_iG_i/K^2)^2}-N_i,\\
\tau_G\dot G_i&=\frac{S_i}{1+N_i^2}-G_i,\\
\tau_F M_E\dot F&=M_E(CN-F)-\ell^2 K_gF.
\end{aligned}
$$

The gene equations and compartment exchange are the same as the parent model;
only occupancy is generalized. State order is $N[n],G[n],F[m]$. No intracellular
variable is retained for a removed cell. Extracellular degradation continues
in vacant spaces at the original rate. Consequently,

$$
\frac{\mathrm d}{\mathrm dt}\sum_k E_kF_k
=\frac{1}{\tau_F}\left(\sum_i E_{s(i)}N_i-\sum_k E_kF_k\right),
$$

where $s(i)$ is the site of surviving cell $i$. Exchange contributes zero to
this amount balance. In the retained arm, extracellular amount has no jump at
removal. In the cleared arm the jump is exactly minus the initial amount in
the two cleared sites. Intracellular $V_iN_i$ and $V_iG_i$ amounts are removed
in all three conditions. Capacities and exchange are never recalibrated.

At fixed living $N$, the stationary signal is
$F=(I-\ell^2\Delta_E)^{-1}CN$. Retained and cleared arms have the **same steady
equations**; initial signal can affect the path or basin selected. Deleted
space has a different stationary transport environment. Uniform local N/G
reference values still define the registered observational thresholds; with
vacancies they are not an equilibrium of the whole tissue.

## Continuous expression measurements, declared before data analysis

Analyze all 580 parent population pairs (including additions, shams and mixed
interventions), retaining the one numerical exclusion. Then apply identical
measurements to both new removal arms. This uses the existing trajectories
before interpreting the new runs.

For each cell define the two-coordinate profile
$x_i=(\log N_i,\log G_i)$. Every cell has equal statistical weight; gene
coordinates have equal weight and are not fitted or rescaled from the outcomes.
Compare empirical profile distributions using Wasserstein-1 distance with cost

$$
c(x,y)=\sqrt{\frac{(x_N-y_N)^2+(x_G-y_G)^2}{2}}.
$$

This is the minimum average profile displacement over all mass-preserving
matches between the two populations. Integer replication of uniform empirical
masses permits an exact assignment calculation; the saved-data audit checks it
against a separate transport linear program. No clustering, binning or type
threshold enters this distance. The choice of log coordinates, equal weighting
and distributional distance is still an observational convention, not a
definition of biological identity.

The reference is the matched sham's final full population. The no-response
counterfactual keeps each surviving cell's **own** sham-final profile, and in
parent addition cases assigns copies their donor's sham-final profile. Define

$$
\delta d=W_1(\mathrm{counterfactual},\mathrm{sham})
         -W_1(\mathrm{actual},\mathrm{sham}).
$$

Positive $\delta d$ means the expression distribution is closer to the sham
than the no-response counterfactual. It is not complete recovery, restoration
of cell number or proof of composition regulation. Marginal log-N and log-G
distances are reported separately. A cell-matched RMS log response relative to
its own sham trajectory measures how much individual cells change, even when
the population distribution stays similar. Normal early differentiation alone
therefore does not count as recovery.

Call a reduction numerically resolved only if all four solver/source-clock
estimates exceed $10^{-4}$ log-profile units; analogously all four must be below
$-10^{-4}$ for a resolved increase. Otherwise report small/uncertain. This
declared guard resolves a numerical effect, not a biological significance level.
In addition to the original endpoint residual/stability gates, require maximum
gene-log change over the final 24 units below $10^{-3}$ before calling the
continuous endpoint settled. Intermediate profiles can pass these continuous
criteria; they remain intermediate in categorical scoring.

For retained versus cleared space, report peak and endpoint cell-matched gene
log differences at both source clocks and with both solvers. Call endpoints
distinct only when both arms pass numerical and settling requirements and all
four maximum endpoint differences exceed $10^{-3}$. This tests initial-signal
sensitivity on a common network; it is not a global attractor enumeration.

## Verification, exclusions and stopping rules

The shared CPU assay engine uses Radau and BDF, rtol $10^{-10}$ and atol
$10^{-12}$. Retain the original full-path maximum log limits: $10^{-5}$ between
solvers and 0.01 between source clocks, with identical primary categorical
outcomes and endpoint labels. Exact shared zeros at the cleared initial sample
contribute zero discrepancy. All genes are strictly positive; every signal
sample after the initial time must be positive. No concentration floor is added.

Before new arms in each family, replay its first qualified fine-clock deletion
using the rectangular model in the no-vacancy limit. Require both replay paths
to agree with their accepted parent paths within $10^{-5}$; stop that family if
the check fails. Unit tests also compare RHS/Jacobians in the occupied limit,
verify finite-difference derivatives, ligand accounting and zero-signal filling.

The parent data and source files are hashed. The sole inherited numerical
failure stays excluded from matched removal claims; all continuous retrospective
measurements are labeled by the original gate. New failures stay excluded, and
unsettled endpoints remain unresolved. Do not extend horizons, shift stages or
adjust coefficients after viewing results. Report histories as the replication
unit, with nested case counts, stages, intervention classes and missing cases
visible. Three signaling conventions on reused geometry are not new embryos.

The extracellular field still follows contact topology. Even a passing result
does not validate this closure as a measured extracellular geometry or establish
autonomous identity, inheritance, sorting, cavitation or embryo reconstruction.

## Reproduction

[Configuration](retained_space_config.json). The same parameterized adapter is
used; its previous source is preserved under
`archive/study-source-snapshots/2026-10-28-before-retained-space/` and in the
parent output's original source snapshot.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m embryo.frozen_assays prepare --config docs/retained_space_config.json --root /mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/retained-extracellular-space
python -m embryo.frozen_assays run --root /mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/retained-extracellular-space
```

Use a fresh root for reproduction. Completed computations await a separate
saved-data audit before scientific interpretation.
