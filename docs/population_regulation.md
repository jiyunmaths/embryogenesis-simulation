# Frozen population-composition assay

Registered before intervention trajectories are examined. This is the next
inexpensive test after the 16-to-32 inheritance pilot: **does the existing
chemical network compensate for selective loss or addition of high/low
compartments, rather than merely retain chemical differences?**

The motivation is population regulation, not another single-cell memory assay.
Saiz et al. observed that lineage addition or ablation biases the specification
of remaining progenitors in mouse embryos, with declining recovery as the
progenitor pool is depleted ([2020 study](https://elifesciences.org/articles/56079)).
Our mature chemical compartments have no progenitor state, lineage gene network,
or commitment mechanism. This assay tests a mathematical prerequisite, not a
replication of those experiments or a test of TE/ICM specification.

## Inputs and kinetics

- Three existing fresh-origin histories: 1101, 1102, 1103, feedback-off,
  t=258; both accepted source clocks. No new independent histories.
- Use the pinned compact snapshots from the accepted contact-law study. Keep
  the current area/distance conductances; no transport-law comparison here.
- Baseline Gierer–Meinhardt kinetics and one positive-basal alternative:
  rho=0 and rho=0.01, kappa=0, beta=2, D_a=0.02, D_b=0.55. The earlier
  full-network continuation supported patterns at rho=0.01. This is a
  prespecified sensitivity check, not fitting to a desired recovery outcome.
- Relax each inherited chemical state for 240 model-time units on its frozen
  graph at the assigned rho. Require a stable heterogeneous equilibrium
  (maximum absolute RHS <1e-6, largest Jacobian real part <-1e-8,
  SD(log a)>0.1), and agreement between solvers/source clocks. Otherwise stop
  that history–kinetics family as baseline-unresolved; do not extend its run.

## Interventions and controls

Select four distinct unordered pairs without replacement within each class:
two high cells, two low cells, or one of each. Use a fixed random seed and
sorted cell IDs, based on the refined-clock relaxed baseline. Use identical
pair IDs for both source clocks. If a class has fewer than four pairs, use
all available pairs and report the actual denominator. Selection cannot use
intervention outcomes.

For every selected pair, run both interventions below, plus one intact sham
per history–kinetics–clock. Normally this gives 25 trajectories per context,
300 intervention/sham trajectories in total, each solved twice.

1. **Removal:** delete the two compartments and their incident edges. Retain
   all other volumes, concentrations and conductances. Rebuild the diagonal
   of the transport operator; a principal submatrix would incorrectly leak
   chemicals into the deleted cells. Removed chemical amounts leave the system.
2. **Addition:** append two mathematical compartments with the selected donors'
   volumes, concentrations and incident conductances to the original cells.
   The added-to-original block is G[S,:]; its transpose is the reciprocal
   block. There is no edge between the two added compartments and none between
   an added compartment and its own donor (G has zero diagonal). Original
   edges are unchanged. Added chemical amounts enter the system. This explicit
   graph-augmentation convention is **not a geometric packing, transplantation,
   division, or physical size-scaling model**. It is a bounded network test;
   any positive result depends on this attachment convention.

Mixed high/low pairs control for changing the number of compartments without
deliberately selecting one activity class. They do not control every change
in contact topology or chemical amount. No concentrations are clamped, no
external reservoir is supplied, and all remaining/added compartments evolve.
Record connected components, including isolated cells; disconnection caused by
removal is an intervention outcome, not an excuse to discard a case.

## Transport and measurement

Construct G_ij=V_i Delta_ij for i != j, G_ii=0. After intervention,

$$
\Delta_{ij}=G_{ij}/V_i\quad(i\ne j),\qquad
\Delta_{ii}=-\sum_{j\ne i}G_{ij}/V_i.
$$

Check symmetry/nonnegativity of G, Delta 1=0 and V^T Delta=0. Check the
instantaneous amount change against exactly the removed/added chemical amount.
Reaction does not conserve total chemical amount during subsequent integration.

Set the reference c=mean(log a) in the **refined preintervention equilibrium**,
then hold c fixed for both clocks and every perturbation of that history–rho
family. High means log a-c>0.1; low means log a-c<-0.1; otherwise unresolved.
Repeat reporting at deadbands 0.05 and 0.2. Never recenter after removal or
addition. These are operational chemical activity classes, not biological fates.

Integrate for 240 units, sample every unit, and use the last 24 units for
sustained outcomes. The primary target is that family's preintervention high
fraction p0, not an imposed 50:50 composition. Report the immediate perturbed
fraction p+, late high fraction, unresolved fraction, SD(log a), and individual
class changes, separating original cells from added compartments.

For a settled, heterogeneous, fully resolved late population whose individual
labels are constant across the late window, define error e=|p-p0| and report
e_initial-e_final. Where e_initial>0, also report
R=(e_initial-e_final)/e_initial; R<0 means worsening. Account for finite cell
counts: the best attainable error is min_k |k/N-p0|, k=0,...,N. Classify as
restored (best attainable composition), partially improved, unchanged, or
worsened. A balanced/sham case with no initial displacement is classified as
preserved or drifted; do not divide by zero or call it recovery. A case with
unresolved/unstable late states is explicitly unresolved even if its final
count happens to match. Require actual class switching to support compensation;
report whether it occurs in recipients or merely in the added compartments.

## Numerical gates, interpretation and stopping

Use the shared `Network`/`Kinetics` equations in the parameterized frozen-assay
framework, CPU only, six workers and one BLAS thread per worker. Compare Radau
and BDF at rtol=1e-10, atol=1e-12 over all saved times: maximum absolute log
concentration difference <1e-5 and identical primary classifications. Compare
source clocks at the same interventions: maximum log difference <0.01 and
identical primary classifications. Baseline class membership must agree at all
three deadbands. A failed family remains reported and excluded from accepted
inference; no automatic finer method, longer horizon or changed threshold.

Store both solver paths, graph, IDs, amounts, fixed reference, selections,
classifications and hashes under data4. Keep a saved-data review separate from
the execution status. Do not overwrite historical source snapshots; the only
change to the existing entry point is an additive assay-kind dispatcher.

The reporting unit is the **history**; rho, clocks, selected pairs and cells
are nested controls. Report counts and ranges within each history, not a
300-embryo success rate. Recovery restricted to one polarity of perturbation,
one rho, or one attachment rule is conditional compensation. Failure after
stable-baseline checks means this mature chemistry alone does not reliably
restore composition under these interventions; it does not show that a
progenitor/FGF–GRN mechanism cannot do so. A next biological extension would
compare such a mechanism on the same assay, not expand the current memory grid.
