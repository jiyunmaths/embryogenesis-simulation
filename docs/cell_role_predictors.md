# Which early attributes predict later chemical roles?

This exploratory, read-only analysis uses the accepted fresh-development
histories **1101–1103**, each with four mechanical contexts and two numerical
clocks. There are three independent histories, zero new histories and no new
simulation. The analysis specification is recorded before fitting outcomes.
Earlier results from these histories are already known; this is not a blinded
validation cohort.

## Time ordering and outcomes

Measure predictors at **t=18**, the common post-cleavage start, before sustained
chemical formation. Verify that the equal-cell SD of log activator is below
0.05 at that time in every context. The primary outcome is each cell's mean
relative log activator over **t=54–78**, the last 24 formation units:

$$
y_i=\operatorname{mean}_{t\in[54,78]}
\left[\log a_i(t)-\frac1N\sum_j\log a_j(t)\right].
$$

Repeat the fixed analysis with **t=234–258** as a secondary maintenance outcome.
Retain continuous values. For descriptive classification only, high means
$y_i>0.1$, low means $y_i<-0.1$, and the intervening band is unresolved. Report
0.05 and 0.2 sensitivity bands and the number excluded. These relative roles
are not assigned types, biological identities or discovered clusters. Verify
unchanged cell IDs/parents, absence of division and matching formation/maintenance
boundary data. A sister association is not inheritance through a new division.

## Prespecified attributes

Use the conservative operator actually recorded in the simulation. Reconstruct
$g_{ij}=V_i\Delta_{ij}$ for $i\ne j$; do not substitute a random-walk Laplacian.

| Attribute | Definition and limitation |
| --- | --- |
| Contact degree | Number of positive retained conductances. Depends on the existing contact cutoff. |
| Contact strength | $\log\sum_jg_{ij}$; separates total exchange conductance from volume. |
| Volume | $\log V_i$. |
| Spectral loading | $N\sum_{k\in U}Q_{ik}^2/|U|$, where $Q$ diagonalizes $-M^{1/2}\Delta M^{-1/2}$ and $U$ contains modes with positive chemical growth at the uniform state. This is a sign- and basis-invariant projector diagonal, not the signed pattern or a unique selected mode. |
| Polarity magnitude | $\lVert p_i\rVert$. |
| Radial polarity alignment | Cosine between polarity and the displacement from the volume-weighted tissue centroid. Undefined zero vectors cause an explicit stop. |
| Radial position | Distance from that centroid, a position measurement rather than measured exposure. |
| Exposed-cortex proxy | $\sum s_i f_i/\sum s_i$, with $s_i=\phi_i(1-\phi_i)$ and $f_i=1-\operatorname{clip}(2\sum_{j\ne i}h(\phi_j),0,1)$. Matches the model's shell-weighted definition. |
| Diffuse free-surface area | $\sum |\nabla h(\phi_i)|f_i\,dx^3$, using central interior differences and one-sided box differences. This is an operational diffuse-area estimate, not a qualified sharp-interface area. Use its logarithm in regressions. |

Read the t=18 phase field once per source clock to obtain the two surface
attributes. Do not copy phase-field checkpoints or read later full fields.
Existing small chemistry/geometry histories supply everything else. Initial
relative log activator and inhibitor provide the **chemical baseline**; omitting
them would confuse a geometric association with the initial fluctuations.

One theory-based predictor uses the *initial graph and chemistry only*: evolve
the uniform-state linearization for a fixed **12 model units**,

$$
\delta u(12)=\exp\!\left(12
\begin{bmatrix}I+D_a\Delta&-I\\2\beta I&-\beta I+D_b\Delta\end{bmatrix}
\right)\delta u(0).
$$

Here $\delta u(0)=(a(18)-1,b(18)-1)$. Its activator component is centered across
cells. This frozen-graph linear forecast is a predictor, not a replay of moving
geometry, a nonlinear simulation or proof of a causal mode. No future graph,
onset time, outcome-based eigenvector sign or fitted forecast duration enters it.
The growing subspace includes entire numerically degenerate eigenspaces; stop
if a near-degenerate cluster straddles zero growth.

## Comparisons and units

Fit separately to each outcome window and source clock. Leave one **entire
history** out, training on the other two; all four contexts and sixteen cells
of a history stay together. Center attributes within their own graph without
using outcomes; scale columns using training histories only. Zero-variance
columns are dropped. Use a fixed ridge penalty 0.1, minimizing mean squared
error plus $0.1\lVert w\rVert^2$, with no intercept after centering. No parameter
tuning or search for a preferred predictor set.

Compare: zero (mean-role) prediction; initial two-chemical baseline; each
single attribute alone; baseline plus each individual attribute; the linear
forecast alone; and baseline plus that forecast. Do not fit an omnibus
nine-attribute model to three histories. Report each held-out history's MSE,
$1-\mathrm{SSE}/\mathrm{SST}$ (which can be negative), mean within-context rank
correlation and balanced role-classification accuracy. Report all models,
including failures; exploratory rankings are not independent confirmation.
Contexts have equal weight within history. No cell-level significance tests
or population confidence intervals from three histories.

For sisters, report the mean squared outcome difference between the eight
sister pairs versus all nonsister pairs, each divided by the graph's outcome
variance. Repeat for initial relative log activator. This pairwise descriptor
handles a relationship that cannot be represented by an ordinal parent ID.
It does not isolate ancestry from shared geometry, contact or partition noise.

## Checks and stopping rules

Pin the accepted review records, all 48 consumed compact histories and the
24 initial checkpoints; verify their saved accepted hashes. Hash inputs as
read and preserve derived tables/config/code under the new data4 study root.
Do not rehash unrelated archived simulation evidence.

- Require finite positive chemistry/volumes; graph row closure, weighted
  symmetry and eigenpair reconstruction to relative $10^{-9}$.
- Verify theory-based prediction against a separate modal calculation;
  test projector sign/degenerate-basis invariance and ID permutation behavior.
- Test that held-out outcomes do not alter their own predictions and that
  preprocessing uses training data only.
- Require both clocks to agree on role classifications at all three bands;
  maximum absolute difference in held-out $R^2$ below 0.02 and outcome log
  difference below 0.01. Report any failure without changing gates.
- Independently recompute extracted compact attributes, least-squares
  predictions and reported comparisons. Exposure is checked against a
  separate array formulation. Do not describe this as a new integration.

Report missing attributes or numerical failures explicitly. Even strong
prediction would not establish causal selection, a biological lineage or
generality beyond these three existing histories. After this bounded analysis,
move to the planned transport-interpretation comparison, rather than expanding
another memory or predictor grid.
