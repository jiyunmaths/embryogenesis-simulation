# Contact transport: distance-limited versus membrane-limited exchange

This bounded CPU study tests whether the contact transport interpretation
changes chemical formation or maintenance on existing frozen geometries.
It precedes any change to the live CPU/GPU simulation. Use the three accepted
fresh histories **1101–1103**, four nested mechanical contexts and two source
clocks. No new independent history is generated.

## The two physical assumptions

For concentration $c_i$ in volume $V_i$, reciprocal exchange has the form

$$
V_i\dot c_i=\sum_j C_{ij}(c_j-c_i),\qquad C_{ij}=C_{ji}\ge0.
$$

$C$ has dimensions volume/time. The current area/distance rule assumes a
bulk diffusion resistance: $C^D_{ij}=D\widehat A_{ij}/\ell_{ij}$, where
$D$ has dimensions length squared/time and $\ell_{ij}$ is center separation.
Membrane-limited exchange instead uses $C^P_{ij}=P\widehat A_{ij}$, where
effective permeability $P$ has dimensions length/time. This assumes passage
across the contact is rate-limiting, with well-mixed compartments; it does not
resolve extracellular ligand diffusion, membrane channels or two separate
membranes. $P$ is their effective lumped permeability.

Keep the current retained-contact mask and diffuse area estimate. Recover
$\widehat A_{ij}=g^D_{ij}\ell_{ij}$ from recorded conservative conductances
$g^D_{ij}=V_i\Delta_{ij}$ off the diagonal. This exactly reuses the current
area surrogate; it is **not an independent area measurement** and does not
repair its known curved/gapped-interface errors. No external-surface exchange
or new contact cutoff is added.

## One calibration, fixed before outcomes

Let $T_D=-\operatorname{tr}\Delta_D$ for $g^D=\widehat A/\ell$, and
$T_A=-\operatorname{tr}\Delta_A$ for $g^A=\widehat A$. The trace is the sum of
nonzero conservative transport eigenvalues, so $T/(N-1)$ is their mean
relaxation rate (before the species coefficient).

On the **fine-clock feedback-off t=18 reference of each history**, set

$$
\ell_* = \frac{\sum_{h=1101}^{1103}T_{A,h}(18)}
                   {\sum_{h=1101}^{1103}T_{D,h}(18)},\qquad
g^P_{ij}=\frac{\widehat A_{ij}}{\ell_*}.
$$

Then keep the existing species coefficients $D_a=0.02,D_b=0.55$ multiplying
$\Delta_P$. Physically this means $P_a=D_a/\ell_*$ and $P_b=D_b/\ell_*$;
their ratio is unchanged. This matches the pooled initial reference mean
relaxation rate exactly. It does not match every individual graph or mode.
**Do not recalibrate by history, branch, source clock, developmental time or
outcome.** Degree normalization or repeated timescale matching could erase
the effects we are testing. All model quantities remain dimensionless in the
simulation; the dimensional statements identify the constitutive assumptions.
At fixed permeability, changing physical cell size is a different model change
from refining a numerical mesh. This comparison establishes no new continuum
convergence claim.

## Registered comparisons

1. Reconstruct both conservative graphs and frozen-uniform chemical spectra
   at physical t=18,78,258: 24 numerical preparations, three ages and two laws
   give **144 spectral records**. Use the full32-variable Jacobian as a check
   on the mass-weighted graph dispersion relation. Report supported growing
   modes and maximum growth, not just total conductance.
2. At **t=18 and t=258**, evolve both chemicals in all16 cells on each frozen
   graph for **240 elapsed units**, sampling every0.5. Use two initial states:
   the actual inherited state at that age; and a fixed deterministic 0.1%
   log perturbation of uniform chemistry, separately normalized to preserve
   each species' uniform volume-weighted amount. The same perturbation rule
   is used for both laws. The perturbation is not selected by the spectrum.
3. This is **192 logical trajectories**, each computed with Radau and BDF
   at rtol1e-11, atol1e-13. Use four CPU workers and one BLAS thread each.
   Reactions retain the live model's rho=kappa=0,beta=2; do not mix kinetic
   robustness and transport changes in this screen. No mechanics, dilution,
   cleavage, supplied reservoir or additional perturbation sweep.

The t=18 inherited starts test formation from actual small developmental
fluctuations. Near-uniform starts at either age test one specified initiation
probe. Inherited t=258 starts test finite-window retention after a transport
switch. All source geometries were generated under the **old area/distance
law**; these are conditional frozen assays, not membrane-law development.

## Outcomes and gates

Contrast is equal-cell SD(log activator). For thresholds0.05,0.1,0.2, report
first sampled24-unit sustained onset, contrast at elapsed60 and240, and
whether contrast stays above threshold throughout elapsed216–240. Preserve
all low-contrast/nonformation outcomes. A positive frozen growth rate with
no observed formation is a finite-time outcome, not stable uniform chemistry.

Report endpoint maximum absolute ODE residual and the full chemical Jacobian.
Only when residual<1e-6 and maximum growth<-1e-8 may an endpoint be labeled
locally settled. Uniform additionally requires max absolute log distance to
(1,1)<1e-4; a settled pattern requires contrast>0.1. Otherwise retain the
finite-window outcome and mark the steady-state label unresolved/intermediate.
No automatic extension to force settling and no claim to enumerate attractors.

Require finite positive concentrations; graph symmetry, weighted conservation,
row closure and dispersion/full-Jacobian agreement within1e-9 relative scale;
and exact pooled trace matching within1e-12. The two closures must retain the
same edge mask. Verify reconstruction of the original operator.

For each trajectory require maximum sampled Radau/BDF log discrepancy<1e-5,
matching threshold classifications and onset differences<=0.5. Across paired
source clocks require maximum sampled log discrepancy<0.01, matching threshold
classifications and onset differences<=1.0. Snapshot spectra must differ by
less than1% in relative vector norm. A changed outcome **between transport
laws** is a scientific result, not a failure. A disagreement between numerical
methods/clocks is a qualification failure: preserve it, with no automatic
tolerance relaxation, replacement history or unplanned time extension.

Use the existing parameterized frozen-assay entry point. Pin the exact48 compact
histories, accepted review records, configuration and implementation consumed;
no 120-cubed fields are needed. Save new data on data4. A separate implementation
will reconstruct conductances/spectra and repeat fine-clock trajectories before
acceptance. Report histories as units, with contexts/ages/starts nested.

## Decision after the screen

If the screen passes numerical gates, report whether each transport law changes
formation, mature initiation and inherited-pattern retention, and how much
cellwise patterns change. Agreement is scoped robustness, not proof of the
right molecular transport mechanism. Differences identify which claim depends
on the constitutive choice. Then register a small moving comparison using the
qualified optimized GPU backend, keeping the calibration fixed and qualifying
the changed transport update before scientific use. Do not silently replace
the live operator or label the frozen screen as that moving experiment.
