# Contact organization: endpoint weight–chemistry decomposition

Registered on 6 November 2026 before calculating the mixed endpoint metrics.
This is a secondary analysis of accepted saved data, not a new simulation or
a dynamical intervention. Use both existing histories, 1202 and 1203, both
timesteps, and all four feedback-by-division arms without selecting cells.

## Question and fixed inputs

How much of the resolved feedback-by-division interaction in family Moran's I
is associated with changes in contact conductances, and how much with changes
in the family chemical values? Keep the accepted t=24 endpoint, the same 32
entry maternal families and the same original sister-family exclusion mask.
Sum conductances between families. Compute family N by volume-weighting cell
concentrations before taking logarithms. No spatial rematching is permitted.

The chemical-values factor includes changes in daughter-volume averaging;
the weight factor includes conductance construction, contact support and
normalization. Neither is an isolated causal effect of chemistry or mechanics.
Polarity tension contrast is zero in these source comparisons.

## Exact decomposition

Let W0 and x0 be the feedback-OFF family graph and family N vector, and W1
and x1 the corresponding ON quantities. For each division condition compute
all four combinations I00=I(W0,x0), I10=I(W1,x0), I01=I(W0,x1), I11=I(W1,x1).
Recompute the full Moran normalization in every combination:

$$
z_i=\log x_i-\frac{1}{n}\sum_j\log x_j,\qquad
I(W,x)=\frac{n\sum_{ij}W_{ij}z_i z_j}{(\sum_{ij}W_{ij})(\sum_i z_i^2)},\qquad n=32.
$$

Average the two substitution orders:

$$
C_W=\tfrac12[(I_{10}-I_{00})+(I_{11}-I_{01})],\qquad
C_x=\tfrac12[(I_{01}-I_{00})+(I_{11}-I_{10})].
$$

Thus C_W+C_x=I11-I00 exactly, including the nonlinear joint contribution.
Retain that joint contribution, I11-I10-I01+I00, as a diagnostic. The registered
feedback-by-division interaction decomposes as

$$
J_W=C_W^{\rm wave}-C_W^{\rm no\ division},\qquad
J_x=C_x^{\rm wave}-C_x^{\rm no\ division},\qquad J=J_W+J_x.
$$

Report signed absolute contributions first. Signed percentages can exceed
100% when contributions cancel and must not be clipped or called probabilities.

## Shared versus changed modeled contact support

For P=W/sum(W) and Q_ij=n z_i z_j/sum(z squared), I=sum(P Q). The weight
contribution is exactly sum[(P1-P0)(Q1+Q0)/2]. Partition this sum into edges
positive in both graphs, only ON, and only OFF. Count undirected edges once;
sum their metric contributions with the same directed convention as Moran's I.
The three terms must sum to C_W. Use stored positivity support only, without
choosing a new contact cutoff after seeing the results.

Shared-edge contributions include renormalization caused by support changes
elsewhere. Gained/lost modeled edges depend on the source contact law and
cutoff; they are not proof of physical neighbor exchange or cell sorting.
Uniformly scaling every conductance cannot change Moran's I. Changes in total
conductance or chemical contrast alone therefore do not explain this metric.

## Numerical checks and reporting

Reconstruct every accepted endpoint metric and interaction within 1e-12.
Check exact attribution sums within 1e-12 and independently reconstruct the
decomposition from explicit grouped double sums. Pin source assessments,
their declared recovery aliases, histories, entry states, all reference
endpoints and analysis sources. Never modify production data or pinned sources.

For each history, clock and division condition, recompute the decomposition
for all 4-by-4 pairings of accepted ON/OFF CPU reference chemical endpoints on
their unchanged geometries. For each component, take its maximum absolute
reference deviation in each condition, sum the wave and no-division bounds,
then maximize over clocks. Timestep uncertainty is the sum of absolute
fine/refined component differences in those two conditions. Resolve a signed
interaction component only when both clocks agree in sign and both magnitudes
exceed max(0.01, five times the larger uncertainty). Smaller contributions
remain descriptive. Apply the same reporting rule to the support partitions.

This endpoint analysis does not qualify the source's failed individual-cell
trajectories or establish physical sorting, a new axis, biological identity,
polarity necessity or causal mediation during development. Histories are the
replication unit; branches, clocks, families and solvers remain nested.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-organization-decomposition`.
Runner: `archive/study-runs/2026-11-06-contact-organization/run.py`.
No GPU job, parameter sweep or new developmental history is added.
