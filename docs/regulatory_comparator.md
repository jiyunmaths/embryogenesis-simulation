# Intracellular regulation and population compensation: first comparator

Prospective protocol. Ask whether adding a signal-coupled intracellular circuit
changes the distinction between persistent differences and proportion regulation.
Keep three outcomes separate: formation of distinct expression profiles,
retention during an opposing-signal challenge, and compensation after changing
population composition. Do not integrate this model into moving mechanics yet.

## Literature anchor and explicit departures

The molecular circuit in Appendix A1–A3 of
[Saiz et al. (2020)](https://elifesciences.org/articles/56079) motivates the
equations below; alpha=10, K=0.9 and Hill powers m=n=2 are their reduced-model
parameters. Their agent implementation imposes irreversible fate by stopping
the biochemical dynamics beyond thresholds. Our equations remain active.
Thus intermediate states are progenitor-like preparations, not presumed stable
attractors, and commitment is an outcome to test. Their embryo experiments
also identify limits associated with loss of progenitors. Separately,
[Raina et al. (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8602943/) report
FGF4-dependent population proportioning in embryonic stem-cell cultures; those
cultures are not intact embryos.

This is a dimensionless mathematical comparator inspired by EPI/PrE regulation,
not a fitted molecular reconstruction. NANOG-like N, GATA6-like G and a
cell-associated FGF-like signal availability F are new continuous variables.
They do not rename the old activator/inhibitor or assign their high/low labels
to particular lineages.

## Equations and interpretation

For each cell, let S_i=sum_j W_ij F_j be the perceived signal. Use

$$
\dot N_i=\frac{\alpha}{1+(S_iG_i/K^2)^2}-N_i,
\qquad
\tau_G\dot G_i=\frac{S_i}{1+N_i^2}-G_i,
\qquad
\tau_F\dot F_i=N_i-F_i.
$$

N promotes signal production; signal promotes G and cooperates with G to
reduce N. N reduces the G response. These loops couple intracellular mutual
inhibition to inhibition between cells. Protein turnover supplies each negative
linear term. Set tau_G=tau_F=0.1: an explicit, uncalibrated tenfold fast-variable
choice. No parameter is tuned using intervention outcomes. In the fast-variable
limit F=N and G=S/(1+N^2), this reduces algebraically to

$$
\dot N_i=\frac{\alpha(1+N_i^2)^2}
{(1+N_i^2)^2+(\sum_j W_{ij}N_j/K)^4}-N_i.
$$

Run two sensing conventions: (1) contact-weighted reception, with off-diagonal
weights proportional to the inherited conductances, self weight g_ref, and row
normalization; (2) global equal-weight reception W_ij=1/n, a well-mixed reference.
Fix g_ref once to the median positive off-diagonal conductance pooled across
the three refined starting graphs. Keep it fixed under all perturbations and
for both source clocks. An autocrine-only intact control uses W=I.

W is an algebraic **sensing kernel**, not a diffusive flux or a replacement for
the production model's conservative Laplacian. F has production/turnover and
no explicit extracellular transport equation here. Equal exposure averaging,
self sensing, the fast-variable scale and the use of cell-associated volumes
are assumptions. An extracellular ligand field remains a separate extension.

## Formation and stages

Reuse the same feedback-off t=258 graphs from histories 1101–1103, both source
clocks. Reset only the comparator's new variables: N=3 exp(0.01 z_i), with
fixed history-seeded zero-mean z; F=N and G=N/(1+N^2). Initial expression is
near uniform and all cells must satisfy the progenitor-like definition below.
This is differentiation on a mature frozen geometry, not development from a
zygote under the new circuit. Integrate 120 units, sampling every 0.25.

Define x_M=alpha/[1+(2K)^(-4)] and x_* as the positive uniform equilibrium
of the reduced circuit; G_*=x_*/(1+x_*^2). A fixed observational classifier is:

- N-high: N>0.8 x_M and G<G_*.
- G-high: N<0.2 x_M and G>G_*.
- Otherwise intermediate. The specifically **progenitor-like** subset has
  0.2 x_M <= N <= 0.8 x_M and G>=0.5 G_*: both programs remain expressed.

These classifications never enter the ODE. Test threshold sensitivity with
(0.15,0.85) and (0.25,0.75), keeping G_* fixed. Report intermediate counts;
do not force two classes. At t=0 all cells must be progenitor-like. Compute
the full uniform-state Jacobian spectrum before interpreting formation.

Early intervention time is the first refined sampled time with at least two
N-high, two G-high and two progenitor-like cells, provided the coarse source
gives identical classifications there. If absent, report no eligible early
window; do not manufacture progenitors or change the definition. Mature
interventions start at t=120, requiring a stable, fully resolved mixed endpoint
at both clocks. Stability requires max|RHS|<1e-6 and maximum eigenvalue real
part <-1e-8. Cases failing the prerequisite remain visible and are not replaced.

## Population interventions and the counterfactual

Use the existing pair-selection and graph manipulation functions: four fixed-
seed pairs in each class (N-high, G-high, mixed), removing or appending two
compartments. A separate sham starts at each intervention age. Appended cells
copy all three donor variables, volume and the same donor-neighborhood
connections used previously. Rebuild reception from the altered graph; global
reception still includes all cells. Nothing is clamped. This addition convention
is not a physical transplantation or a lineage-restricted donor model.

Integrate 240 units after each perturbation, sample every 0.5, and assess the
last 24. Require stationary, stable, fully resolved and temporally constant
late labels before accepting a composition outcome. The target fraction p0
is the **matched sham's final N-high fraction**, never a preset 50:50 ratio.

Early sham progenitors would differentiate even without an intervention. To
avoid calling that normal differentiation compensation, construct a no-response
counterfactual: surviving cells take their matched sham final labels, and added
copies take the corresponding donor's sham final label. Its N-high fraction is
p_null. Compare |p_null-p0| with the observed |p_final-p0|, including the closest
attainable integer count at the new population size. Report restored, partially
improved, unchanged, worsened, or unresolved. Balanced cases whose null count
already achieves the closest possible fraction are preserved/drifted controls.

Also report cell-by-cell departures from the sham allocation, distinguishing
cells that were progenitor-like at intervention, already resolved originals,
and appended compartments. This distinguishes changed progenitor allocation
from mature switching or changes confined to added cells. Report the actual
immediate counts separately. At mature fully resolved starts this comparison
reduces to the preceding population assay's measurement.

## Operational retention challenge

From each qualified mature state, run a separate 48-unit challenge. Hold
perceived signal at twice the baseline population-mean S for N-high cells and
half that mean for G-high cells, opposing their initial expression program.
Keep every regulatory variable dynamic. Count retained, switched and
intermediate original cells over the last 12 units, with endpoint stability
checked for the clamped-input equations. This finite challenge tests conditional
retention. Passing cannot establish absolute irreversibility, biological
commitment or signal-independent autonomy. No further pulse grid or recovery
study is included in this first test.

## Gates and scope

Use Radau and BDF, rtol=1e-10, atol=1e-12; compare the complete sampled paths
with max absolute log discrepancy <1e-5 and identical primary outcomes/labels.
Require corresponding source-clock paths <0.01 and the same primary outcomes.
Threshold sensitivities are reported, not silently substituted. Check the
analytic Jacobian by finite differences, permutation invariance, the algebraic
fast-variable reduction, exact graph/amount bookkeeping for all three variables,
and no effect of observation thresholds on dynamics. Unresolved cases are
reported without extending their horizons or tuning parameters.

The autocrine-only formation control and global reference delimit signaling
and sensing assumptions. They do not turn this into a calibrated comparison
against the old chemistry: kinetics, signal interpretation and initial states
have changed. Report histories as the independent units; modes, stages,
source clocks, pairs and cells are nested comparisons.

Register source hashes and compact inputs before intervention analysis. Save
all new arrays under data4, run six single-threaded CPU workers, and keep
execution status separate from the saved-data assessment. A positive result
would justify a transport/kinetics sensitivity test; a negative result defines
a failed comparator, not a reason to tune until regulation appears. No moving
GPU runs or changes to the live simulator are authorized by this protocol.
