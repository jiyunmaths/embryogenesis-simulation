# Population regulation: chemical persistence is not reliable proportion recovery

**Accepted within the registered frozen-network scope.** In all three existing
histories, selective removal leaves the altered high/low composition in place.
This holds for both zero basal production and rho=0.01. Chemical contrast
persists, but persistence alone does not restore the original population mix.

The [protocol](population_regulation.md) was registered before perturbation
trajectories were examined. It uses mature feedback-off graphs from histories
1101–1103 at t=258, two accepted source clocks, two kinetic settings and a fixed
preintervention activity threshold. There are three histories, not 300
independent embryos. Four selected pairs per intervention class are nested
tests. The baseline high fraction happens to be one-half in all six
history–kinetics families; it was measured, not imposed as a target.

## Outcomes

The table counts restored proportions at the refined source clock. The other
source clock gives the same classifications and individual final labels.

| History | Basal production rho | Remove two high / two low | Add two high | Add two low |
| --- | ---: | --- | --- | --- |
| 1101 | 0 | 0/4 / 0/4 | 2/4 | 0/4 |
| 1101 | 0.01 | 0/4 / 0/4 | 1/4 | 0/4 |
| 1102 | 0 | 0/4 / 0/4 | 0/4 | 0/4 |
| 1102 | 0.01 | 0/4 / 0/4 | 0/4 | 0/4 |
| 1103 | 0 | 0/4 / 0/4 | 0/4 | 0/4 |
| 1103 | 0.01 | 0/4 / 0/4 | 0/4 | 0/4 |

Removing two high cells changes the high fraction from 8/16 to 6/14; it
remains 6/14. Removing two low cells produces 8/14, which also remains.
None of these selected removals causes compensatory class switching.

Adding two high compartments initially gives 10/18 high. In the three restored
history-1101 cases, original cell 17 changes from high to low, producing 9/18.
The added compartments retain their initial high labels. Restoration occurs
for donor pairs [17,25] and [20,25] at rho=0, but only [17,25] at rho=0.01.
Thus a particular original cell can compensate in particular network contexts;
this is not a general size- or composition-regulation mechanism. The other
high-addition cases remain 10/18. Low-addition cases remain 8/18.

All intact controls preserve their composition. Balanced removal controls
also preserve it. Balanced additions preserve it in 22/24 refined-clock
cases. In history 1101, pair [25,26] drifts to 8/18 at rho=0; at rho=0.01 the
same pair remains 9/18 but is **stationarity-unresolved** at the registered
endpoint (maximum absolute RHS 7.996e-6, above 1e-6). Matching a final count is
not sufficient for a recovery claim. Its horizon was not extended.

All paths retain substantial contrast: minimum late-window SD(log a) is
1.3701. The primary classifications agree at deadbands 0.05, 0.1 and 0.2.
Every post-intervention graph remains connected. The fixed threshold prevents
apparent recovery caused solely by recentering the population average.

## Numerical acceptance

The CPU run completed 300 intervention/sham trajectories and twelve baseline
relaxations, each with Radau and BDF: 624 integrations. Six workers took
20.4 seconds; compact outputs occupy about 18.1 MB on data4.

- All six baseline families pass equilibrium, heterogeneity, solver and
  source-clock gates. All 300 subsequent paths pass their numerical gates.
- Maximum solver log-concentration discrepancy: 1.7631e-6, below 1e-5.
- Maximum source-clock discrepancy: 0.009080, below 0.01. The largest difference
  occurs in the rho=0 history-1101 high-addition [20,25] path. This is close to
  the gate; outcome agreement does not justify stronger trajectory-precision
  claims or a convergence order.
- Maximum absolute intervention amount-accounting error: 7.77e-16.
- Twenty-six targeted tests pass. A [separate saved-data audit](../archive/study-reviews/2026-10-28-population-regulation/review.json)
  reconstructs each modified graph, initial state, chemical-amount change,
  endpoint RHS/Jacobian stability, fixed-threshold classifications, individual
  switches and solver/source-clock comparisons without importing the assay
  implementation. It verifies source and array hashes. This is a numerical
  data audit, not an external scientific review.

The execution record remains `completed_pending_review`; this assessment
records subsequent scoped acceptance. One balanced-addition case is scientifically
unresolved despite passing numerical agreement. All arrays and original
protocols remain unchanged.

## Meaning and next decision

The tested mature chemical system has **conditional compensation after some
additions, but no reliable composition recovery across interventions**. This
separates persistent chemical differentiation from population regulation.
Positive basal production does not rescue removal recovery at the tested value.

These are frozen networks with no developmental progenitor state, lineage
gene circuit, mechanics after ablation, or physical transplantation model.
Addition uses the explicitly declared donor-neighborhood graph copies. The
result neither validates embryonic proportion regulation nor refutes it.
Experiments instead find growth-factor-mediated adjustment of progenitor
specification, with stage-dependent limits ([Saiz et al., 2020](https://elifesciences.org/articles/56079)).

The next useful comparison is a minimal signaling-coupled intracellular
regulatory model with an explicit progenitor state, evaluated against these
same population interventions. Define its commitment and regulation outcomes
before calibration. Do this on inexpensive frozen graphs before integrating
it into the moving 3D code; do not extend the present mature-memory grid.

[Machine-readable assessment](population_regulation_assessment.json) ·
[Configuration](population_regulation_config.json) ·
[Execution record](population_regulation_launch.json)
