# Independent amount-form reference for the online regulatory window

## Question and scope

Does an independently implemented amount reference agree with the stable
native-interval Radau concentration solution and the online GPU chemistry?
The [original audit](online_regulation_review.md) and
[native-boundary follow-up](online_reference_check_review.md) retain their
failures. This is a separate reference-method qualification, not acceptance
of the failed BDF concentration paths or a change to the biological model.

Reuse history 1101, physical time 258–270, its two mechanical clocks, both
near-uniform/patterned preparations and all sixteen divisions. No GPU rerun,
new history, longer window or regulatory feedback to mechanics is introduced.

## Independent equations and integration

Implement the equations anew in NumPy/SciPy, without importing either the
production Torch kernel or the old concentration RHS. With intracellular
amounts A=VN, B=VG and extracellular ligand amount Q=EF, E=eta V:

$$
\begin{aligned}
\dot A_i &= V_i\frac{\alpha}{1+(F_iG_i/K^2)^2}-A_i,\\
\dot B_i &= \frac{V_i F_i/(1+N_i^2)-B_i}{\tau_G},\\
\dot Q_i &= \frac{q_iN_i-\theta Q_i-U_iF_i-\ell^2\sum_j g_{ij}(F_i-F_j)}{\tau_F}.
\end{aligned}
$$

Recover N=A/V, G=B/V, F=Q/E when evaluating reactions and comparisons.
The same production, bulk degradation and cellular uptake integrals accompany
the state. Their difference must account for total ligand change. Amounts
require no explicit volume-derivative dilution term. The native piecewise-linear
V/g fields remain continuous inside a fixed-cell epoch; derivatives may have
kinks, which adaptive solvers must still resolve to the comparison limits.

Run Radau and BDF once per division epoch (seventeen epochs per trajectory),
with analytic Jacobians. Restart only at divisions. Preserve actual measured
daughter fractions and volumes, rebuild transfer matrices independently and
partition A/B/Q/q/U conservatively. Save both sides of divisions and all native
geometry-boundary states. Compare against online observations at their saved
times; do not infer concentration conservation when actual volumes differ.

Run both prescribed tolerance settings for all four clock/preparation cases:
rtol=1e-9 with concentration-equivalent atol=1e-11, and rtol=1e-10 with
concentration-equivalent atol=1e-12. In each epoch, absolute amount tolerances
are that scalar times each compartment's minimum recorded volume (E for Q).
The three cumulative budget coordinates use the scalar absolute tolerance.
This preserves the intended concentration accuracy under a variable change.
Both solvers use max_step=0.01875. Dense output is evaluated at every native
boundary; accepted internal and sampled states must be finite and positive.
No clipping, automatic tolerance ladder or additional feedback run is allowed.

## Tests and unchanged acceptance limits

Before execution, verify the independent analytic Jacobian by finite differences,
the amount/concentration chain rule including dilution, a prescribed moving-
volume comparison, graph exchange conservation and event partitioning. Pin all
new source/test/design files and previous input/reference hashes. Use eight
single-BLAS-thread CPU workers for the eight clock/preparation/tolerance jobs;
each job runs both solvers.

Every case and both tolerance levels must pass:

- Radau/BDF agreement <1e-5 in maximum absolute log concentration at all native
  boundaries and both sides of divisions.
- Amount-reference versus **each of the two saved native-interval Radau
  concentration references** <1e-5 on the same full grid. Those references'
  own tolerance-refinement discrepancy must remain <1e-5.
- Original/tighter tolerance agreement <1e-5 for each new solver, on the full
  grid. Both settings count; no selective acceptance of tighter results.
- Online half-interval chemistry versus each reference <0.001 at all 161 saved
  observations and both sides of all sixteen divisions.
- Ligand budget residual <1e-8, division amount/capacity error <1e-10, birth
  concentration and actual volume-adjustment errors <1e-7, without clipping.
- Retain and verify the original passing mechanics, preflight, online full/half
  step, previous-replay and mechanical-clock checks. Endpoint labels at all
  three thresholds are reported separately from numerical qualification.

A complete pass accepts the **new reference method and this bounded online
integration window**, while preserving the two historical failed audits. A
failure remains reported and stops progress to regulatory feedback. A pass
does not validate extracellular physical transport, identity, autonomous memory,
longer horizons or development from a zygote under regulatory equations.

New outputs:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/online-regulation/amount-reference`.
