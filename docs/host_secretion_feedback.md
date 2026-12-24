# Restore the retained host's secretion feedback

Registered 13 November 2026 before these integrations. Parent input-window
outcomes are known. This is a bounded model-internal transfer test, not a new
developmental cohort or an experimental prediction.
[Protocol](host_secretion_feedback_protocol.json).

## Matched initial tissue and intervention

At t=200 take the parent noise-free reference tissue: all cell G/N/R/E states,
ligand concentrations, alive masks and contact maps. Preserve the original
24 preparation IDs, topologies, scales and separate timestep-specific starts.
Run three deterministic continuations to t=300:

| Branch | Initial host profile | Host ligand source |
|---|---|---|
| Native sham | Original noise-free reference host | Its own evolving N |
| Source replay | Early-only probe G/N/R/E at 200 | Evolving native-sham host N |
| Feedback restored | Same early-only probe G/N/R/E | Its own evolving N |

The two experimental branches match in **every initial cell state, ligand
concentration and contact**. Only their host secretion rule differs. The
native sham is an unmodified reference control; its different host state means
it is not the matched intervention branch. Transfer all four host variables,
not a categorical fate label. No ligand reset or adjustment of neighboring cells.
This is an imposed state transplant, not a claim of natural development.

Every cell continues to read its local ligand and evolves full chemistry.
At each old-time Euler state the ligand equation is

$$
\frac{dF_i}{dt}=q_i-k_{df}F_i+
g\left(F_{\mathrm{left}(i)}+F_{\mathrm{right}(i)}-2F_i\right),
\qquad
q(N)=b+v_{sf}\frac{N^z}{K_{af}^z+N^z}.
$$

Here F is local ligand concentration, q is ligand production, k_df its loss
rate and g the fixed ring exchange coefficient; b, v_sf, K_af and z set basal
production, maximum inducible production, the half-response level and Hill
exponent. These are inherited model units and coefficients. Cell compartments
retain the parent's equal unit volumes. Sources and losses are counted in
the amount balance; conservative neighbor exchange sums to zero.

Only the source-replay host substitutes the native host's simultaneous q(N)
for its own source. Its ligand concentration still evolves dynamically in a
finite tissue. This intervention intentionally decouples secretion from that
host's marker state; it does not clamp F. All other sources use their own N.
The restored branch permits its changed source to alter local ligand, neighbor
chemistry and subsequent production throughout the tissue. All future expression
noise is off; no random numbers or interpolation are required.

## Readouts and qualification

Use original four activity bands on ten-unit host G/N windows ending at 250
and 300. The primary signed contrast is restored minus replay G-dominant
fraction. Also report outside-N fractions, all bands and continuous normalized
G/N, ligand and source values. Resolve categorical contrasts only if absolute
paired mean ≥0.25 and greater than two paired SE. Report null/mixed effects.
G-to-coactive conversion is distinct from recovery of N dominance. Report
endpoint bands among original t=200 parent-window departures, but retain all
24 preparations in primary comparisons. This eligibility window is not the
instantaneous state transplanted at 200.

Require exact starting matches and source mapping, native reference replay and
source-replay host trajectory/window reproduction within 1e-12. The replay
ligand and nonhost environment must match the native sham exactly throughout.
Require finite/nonnegative states, bounded ERK activity, relative ligand-budget
residual ≤1e-10 and transport sum ≤1e-12. Across steps require maximum band/loss
fraction difference ≤0.125, normalized mean host G/N difference ≤0.05 and
identical categorical contrast decisions. Individual band disagreements remain
reported. Passing these gates does not establish exact onset convergence.

Save sampled old-time N/F and used sources so the independent reader can
reconstruct each sampled final ligand update, source replacement and exchange.
Save integrated production/loss and all-step budget/source/environment maxima.
Unsaved extrema remain producer records; the independent reader performs no
reintegration. Manufactured tests must separately verify source-only intervention,
matched starts, propagation through neighbors, balance, parent equivalence,
tamper rejection and complete execution retaining failures.

## Stopping rule and interpretation

One fixed two-timestep comparison, two topologies and both original reference
noise-scale labels. Scales label inherited preparations; this assay is fully
deterministic. No new histories, kinetic fitting, source ramps, time extensions,
mechanics, divisions or switch-time sweeps. A retained profile remains conditional
on the finite surrounding tissue; this is not autonomous identity or inheritance.
Preserve failed numerical gates and separate them from scientific outcomes.

Completed outcome: [assessment and numerical qualification](host_secretion_feedback_assessment.md).
