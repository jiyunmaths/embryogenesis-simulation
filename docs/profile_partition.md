# One division perturbs concentrations in already formed profiles

This is a bounded test of **mature-profile partition sensitivity**, not identity
formation during division. The [registration](profile_partition_protocol.json)
fixes the source, mapping, time, methods and gates before execution. The
[earlier draft](profile_partition_pilot_draft.md) is historical planning only.

Reuse all 24 original homogeneous-start/Omega100/shared preparations at parent
time 200, before any challenge. Use the original fine raw G/N/R/E and ligand,
not a challenge endpoint or the new Brownian-bridge replay. Source 190–200 marker
means supply analysis tags, without entering the equations. Twenty of 24 sources
have opposing N/G profiles at that observation; 17/24 was retention across three
earlier observations and is not this study's eligibility denominator. All 24
remain included, with zero new zygote histories or empirical-data fits.

## Three arms, one finite pool

Run undivided, copied-division and partitioned-division continuations for every
preparation with BDF and Radau: **144 trajectories**. Continue for 100 model-time
units without further noise, cue, mechanics, growth or division. Both division
arms use the same daughter capacities 0.45/0.55 per unit-capacity mother. Total
capacity remains 16. These are effective bookkeeping capacities, not calibrated
cell or cytoplasmic FGF volumes; using them to weight intracellular amount
proxies is an explicit assumption.

Copied daughters retain all maternal concentrations/activities. Their G/N/R
amount proxies are therefore inherited in fractions 0.45/0.55. Partitioned
daughters instead receive **equal G/N/R amount proxies in unequal capacities**:

$$
A_{i,j}=V_i x_{i,j},\qquad
x_{i,0,j}=\frac{0.5}{0.45}x_{i,j},\qquad
x_{i,1,j}=\frac{0.5}{0.55}x_{i,j},\qquad
\sum_d V_{i,d}x_{i,d,j}=V_i x_{i,j},
$$

for j=G,N,R. Concentrations change by +11.11% and −9.09%, respectively. This
is an uncalibrated declared perturbation, not measured molecular partitioning.
E is an activity fraction and is copied, without claiming conservation of
an ERK molecule count. G/N/R production bounds normalize all readouts; they
are not physical ceilings on daughter initial concentrations. No upper clipping
or phenotype-specific parameter is introduced.

The ligand state is one scalar total amount Q, with concentration F:

$$
F=\frac{Q}{\sum_i V_i}=\frac{Q}{16},\qquad
\frac{dQ}{dt}=\sum_i V_i q(N_i)-k_F Q.
$$

Every cell retains the unchanged full G/N/R/E circuit and reads F. Secretion
q(N), turnover, ligand and all cell variables remain dynamic. Initial Q and
cumulative production/loss P,D are unchanged across the mapping. Preserve the
original amount reference from the parent's initial ligand—not the current Q—
when checking Q−Q_origin−P+D. New marker quadratures start at zero. Division
neither duplicates ligand nor changes pool capacity to 32.

The copied arm must reproduce the undivided dynamics algebraically: unchanged
cell activities and capacity-weighted secretion give the same shared pool.
The partitioned arm conserves each mother's G/N/R amount proxies but can change
nonlinear total secretion immediately. Record that source change rather than
attributing subsequent responses solely to an isolated intracellular memory.

## Continuous readouts and maternal-family denominators

Integrate continuous G/N quadratures. Form ten-unit means ending at elapsed
50 and 100, with the unchanged strict N/G/coexpressing/Other bands. Other is
a complement, not a fourth fate. Report individual daughter G/N means and
normalized distances from the corresponding undivided mother's means, plus
raw-sample G/N/R/E distances and capacity-weighted family means.

A daughter meets the defined profile-retention criterion only if its source
band is retained and its normalized G/N RMS distance from the matched undivided
mother is at most 0.05 at both readouts. This coordinate threshold is not a
calibrated measure of memory. Report band-only retention separately.

Keep all **16 original maternal families** as fixed within-preparation
denominators. For division arms, report both, one or neither daughter meeting
the criterion; family averages alone must not conceal divergent daughters.
For the opposing-profile readout, count a family as N or G only when every
daughter is in that band. Requiring at least two families of each prevents one
G mother becoming two daughters from creating a spurious new pattern count.
Retained opposing profiles additionally require source eligibility. Preparations
are the units; cells, families, arms and methods are nested observations.
There is no sister/nonrelative matching analysis.

## Qualification and stopping

Retain sampled and accepted solver states, sampled RHS and shared signals.
Require exact source/mapping/counter provenance; per-mother and global capacity/
G/N/R proxy conservation; finite nonnegative states and ligand; E in [0,1];
full ligand-budget balance; and continuous-window reconstruction. Compare
**every copied daughter** with its undivided mother for raw paths and marker
windows, as well as capacity-weighted family means and budgets. Compare BDF
and Radau paths/windows/budgets and all cell/family outcome decisions.
Manufactured tests check off-root Jacobians and copied derivative projection,
including errors that cancel in a family mean or in global amount totals.
An independent reader reconstructs saved rates, gates and outcomes without
producer imports or extra integrations.

Stop after these 144 trajectories. Preserve a failed gate or null effect;
do not alter fractions, timing, source selection, transport or division count
to obtain a desired outcome. Copied chemistry and survival of this perturbation
would establish neither autonomous memory nor a biological inheritance
mechanism. Division during formation remains separate and requires declared
capacity/amount and noise laws; no fresh developmental trajectory is simulated.
