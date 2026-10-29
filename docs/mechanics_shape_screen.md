# Mechanics and shape: a local response screen

## Decision and scope

Before investing in a mechanics surrogate or long coupling sweep, determine
which parts of the current mechanical law initially favor contact clustering,
cell rearrangement or elongation. No validated cheap mechanics surrogate exists
in this repository. This first step therefore evaluates the existing discrete
phase-field equations in float64, without integrating a new trajectory. It is
a screening calculation, not a surrogate or a test of persistent shape.

Use the accepted t=258 **feedback-off** endpoints of histories 1101–1103,
at both source clocks. Chemistry remains exactly as developed: no uniform
reset, prescribed identities or assigned high/low fate classes. Activator and
polarity are held fixed while evaluating the mechanical response. Activating a
coefficient is a deliberate intervention on the same geometry; the answer is
conditional on these mature states. Three histories are the experimental units;
the two clocks and parameter combinations are nested calculations.

## Mechanical decomposition

For each cell, retain the current response and original constitutive law:

$$
r_i=\tanh(a_i-1),\qquad
\gamma_i(\mathbf{x})=\gamma_0(1+c_\gamma r_i)
 [1-\chi\mathbf{p}_i\cdot\hat{\mathbf{r}}_i(\mathbf{x})],
\qquad A_{ij}=A_0(1+c_A r_i r_j).
$$

Here $a_i$ is activator concentration, $\mathbf p_i$ is polarity, and the
regularized radial direction uses the existing interface width. Greater
$c_\gamma$ couples activity more strongly to surface tension; $c_A$ changes
attraction according to the activities of both cells; $\chi$ changes the
directional tension contrast. No sign or constitutive-law change is introduced.

At fixed fields and chemical state, the instantaneous phase-field velocity is
exactly a five-term combination:

$$
\dot\phi=F_0+c_\gamma F_\gamma+c_A F_A+
\chi F_p+c_\gamma\chi F_{\gamma p}.
$$

$F_0$ includes constant surface tension, constant adhesion, repulsion and volume
restoring force. The last term matters because polarity multiplies the
activity-dependent tension. Five full-grid evaluations replace 48 repeated
force evaluations per source. This reduction is exact for a force at a fixed
state; it does **not** predict a finite trajectory by linear extrapolation.

Use the independent NumPy/SciPy mechanics reference with no-flux boundaries,
120-cubed source fields, and the same diffuse contact geometry. Forces are
evaluated on the saved visible phase field in float64. Saved carry/correction
arrays are checked but never reset, advanced or written: this calculation does
not restart the GPU integrator. Equivalence of the five-term decomposition is
checked against direct reference-force evaluation on every source.

The registered grid is $c_\gamma\in\{0,0.25,0.6,0.9\}$,
$c_A\in\{0,0.35,0.65,0.9\}$, $\chi\in\{0,0.35,0.7\}$:
48 settings on each of six saved states, 288 evaluations in three histories.
All contrasts remain inside the existing configuration's admissible range.
Check actual minimum attraction and a conservative lower bound for directional
tension for every setting. The all-zero point is the matched passive control.

## Measurements and interpretation

- **Contact clustering:** Moran's I of fixed $\log a_i$, weighted separately by
  conservative conductance and diffuse contact area. Compute its initial value
  and exact directional derivative, including the change in total edge weight.
  A uniform reduction in every edge weight must give zero derivative of I.
  Compare starting I against 9,999 random permutations of the chemical values.
  These are descriptive spatial nulls, not independent histories or causal
  significance tests of the parameter sweep.
- **Cell movement:** retain cell centroid velocities and the derivative of the
  continuous chemical-position moment
  $S=\|\sum_i z_i\mathbf c_i\|/\sqrt{N\sum_i z_i^2}$,
  where $z_i=\log a_i-\overline{\log a}$. Increasing S means chemical values
  become more spatially separated through cell movement, with labels fixed.
  It does not establish neighbor exchange or stable sorting.
- **Tissue shape:** compute the covariance of
  $\min(1,\sum_i h(\phi_i))$, its axis ratio
  $R=\sqrt{\lambda_{\max}/\lambda_{\min}}$, and $\dot R$.
  Record the initial principal axis and eigenvalue gap. A local increase in
  an inherited axis is not emergence or persistence of a new axis.
- **Physical response:** retain per-cell volume rates, changes in contact area
  and conductance, and baseline-subtracted rates. Large initial contraction or
  contact loss can disqualify an apparently favorable long-run candidate.

The chemistry and labels are fixed in this diagnostic. A changing weighted I
can result from changed contact strengths without rearrangement. Actual sorting
requires subsequent neighbor exchanges and sustained spatial organization.

## Registered gates and stopping rules

Sources must match their accepted checkpoint hashes; have 16 cells, no active
division, no fate labels, valid carry arrays; and pass volume error <5%, radius
at least four voxels, boundary occupancy <0.01, connected cells and connected
contact graph. Require positive coefficients across the entire sweep.

On each source, directly evaluate the passive, interior (0.6,0.65,0.35) and
strong (0.9,0.9,0.7) forces. Maximum decomposition error must be <=2e-12.
Check observable derivatives by forward differences at increments 1e-4 and
5e-5. Each error must be <=1e-6 + 0.001 times the absolute predicted derivative;
the cutoff support must remain identical. These are derivative checks, not
finite-time trajectories or timestep qualification. Compare all observable
rates between source clocks with a maximum absolute discrepancy of 5e-5.
Preserve failures and stop before recommending a long run if any gate fails.

Select at most two nonzero settings for follow-up: the largest minimum
baseline-subtracted conductance-I derivative across the three fine-clock
histories, and the largest minimum baseline-subtracted axis-ratio derivative.
If no strictly positive minimum exists, record a null direction and do not
call a weaker suppression a positive response. Use lexicographic parameter
order to break exact ties. Show movement/volume/contact rates alongside any
selection; a selected point is a candidate, not an accepted sorting mechanism.

The next finite-duration experiment must include the passive control, evolving
chemistry/polarity/dilution, both source-independent integration clocks,
neighbor-exchange tracking, retained versus current chemical scores, and late
shape/orientation measurements. A surrogate still needs separate validation;
this screen cannot qualify one. No automatic long-run launch follows a local
positive derivative.

The immutable configuration is [mechanics_shape_screen_config.json](mechanics_shape_screen_config.json).
New compact outputs go to the requested data4 output directory. Historical
production kernels, checkpoint methods and scientific results remain intact.
