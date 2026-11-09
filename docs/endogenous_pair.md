# Does an endogenous ligand loop amplify an initial cell difference?

## Question and fixed observable

The [single-cell comparison](published_circuit.md) found stable coexpression
under an externally fixed input. This new test asks whether the same published
intracellular architecture can generate persistent chemical contrast when
cells make and lose their own ligand, and whether contrast forms from the
tested transient difference or under maintained reception bias. This changes
the coupling mechanism, rather than expanding the previous fixed-input
parameter grid.

The observable is the difference between the cells' simulated G/N activities,
normalized by their fixed production bounds. This identity map on model states
requires no antibody-intensity conversion. It is not a biological identity,
marker-class, spatial sorting or experimental prediction test. No fate labels
enter the equations.

## Source, finite pool and exact reduction

Retain the intracellular equations and coefficients of
[De Mot et al. (2016), equations 1–7](https://pmc.ncbi.nlm.nih.gov/articles/PMC4744165/).
The [downloaded author two-cell ODE](https://didier.gonze.web.ulb.be/AUSSOIS2021/demot2cells.ode)
supplies the secretion, loss and reception coefficients. Its N2 equation reads
ERK2 correctly, consistently with the paper. A mismatched ERK index in the
teaching page's displayed listing is not copied; the downloaded equations are
not modified.

Write the intracellular state of cell i as x_i=(G_i,N_i,R_i,E_i). Both cells
receive one evolving mean ligand F, with

$$
\dot F=\frac{p(N_1)+p(N_2)}{2}-k_F F,
\qquad p(N)=0.6\frac{N^4}{5^4+N^4},\qquad k_F=0.0825,
$$

$$
S_1=(1-\gamma)F,\qquad S_2=(1+\gamma)F,\qquad F(0)=0.066.
$$

These are the exact mean of the source's two secretion-compartment equations.
The discarded ligand-difference mode cannot affect either cell through this
mean-coupling convention. Nine physical variables therefore suffice. There is
no free-space diffusion, contact graph, mechanical deformation or division.
The pool is finite and evolving, with endogenous synthesis and degradation;
it is not a closed conserved supply of material or nutrients. Its concentration
is an arbitrary equal-compartment mean, not measured embryonic ligand mass.

Two integral coordinates independently track mean production P and loss D:
F-F(0)-P+D=0. They are excluded from the nine-dimensional stability analysis.
The physical upper bound on F is the larger of its initial value and maximum
production divided by loss, using N's invariant production bound.

## Five conditions, two intracellular arms

[Configuration](endogenous_pair_config.json),
[kinetics](../embryo/tristable.py),
[existing CPU framework](../embryo/frozen_assays.py).

All source preparations have G=N=0, R=2.8 and E=0.25 in both cells.

| Condition | Reception | Initial difference |
| --- | --- | --- |
| Exact symmetry | gamma=0 | None |
| Tiny receptor difference | gamma=0 | R1/R2 differ by opposite relative 1e-6 changes |
| Exchanged receptor difference | gamma=0 | Exact exchange of the preceding cell states |
| Persistent source bias | gamma=+0.03 | None |
| Exchanged source bias | gamma=-0.03 | None |

The receptor perturbation preserves the total initial receptor activity and
is not maintained. Its size is a numerical probe, not a measured noise level.
The two biased conditions maintain different reception coefficients: each
input is 3% from the mean, so the inputs differ by 6% of the mean. This is
imposed context, not spontaneous asymmetry. Cell exchanges are controls, not
independent replicates.

Repeat each condition with published intracellular self-activation and with
both self-activation terms removed. Other parameters remain unchanged. Use the
same four BDF/Radau tolerance variants, duration 100, maximum step 0.25 and 401
observations as the single-cell test. Budget: **40 integrations and 40 one-shot
endpoint root calls**; zero fits, experimental datasets, histories or GPU jobs.
There are no extra root seeds, continuation runs or horizon extensions.

## Contrast, numerical checks and spectral mechanism

Use Gmax=2.202 and Nmax=1.856 to report signed differences
delta_G=(G1-G2)/Gmax and delta_N=(N1-N2)/Nmax. Chemical contrast is the larger
absolute difference. Full cellular contrast also includes R and E, normalized
by 5.6 and 1. Its gain is maximum full contrast divided by its initial value
for the tiny-receptor cases. Exact symmetry has zero initial contrast; no gain
is assigned by division by zero.

Resolved persistent contrast requires both absolute gene differences to exceed
1e-3 with opposite signs throughout the last 20 time units. This is a declared
continuous-effect screen, not a two-fate classifier. Report the underlying
trajectories and endpoint values even when this screen fails. A nearby stable
root and a finite-window contrast are separate findings.

Retain the single-cell path, root, physical-box and Jacobian gates. Compare
the four paths before root polishing; root movement is limited to 0.05 of
coordinate bounds. Sampled and accepted internal states retain all raw values.
Mean-ligand budget error must be at most 1e-9 relative to the larger of F(0),
accumulated production, accumulated loss and 1e-12. Exact-symmetry contrast
must remain below 1e-8; exchanged trajectories, including F, must agree within
1e-7 in normalized coordinates. Finite-time stationarity uses 1e-8 absolute
and relative full RHS limits; polished-root stationarity uses 1e-10. Root
stability requires spectral abscissa below -1e-6. Unstable verified roots are
scientific outcomes, not automatically numerical failures.

At a symmetric equilibrium with gamma=0, let A be the fixed-input four-state
cell Jacobian evaluated at the **endogenous** F. Antisymmetric cell changes
cancel in the mean pool to first order, so their Jacobian is exactly A. The
symmetric block is

$$
J_+=\begin{pmatrix}A&B\\C&-k_F\end{pmatrix},
\qquad B=\partial\dot x/\partial F,
\qquad C=(0,p'(N),0,0).
$$

The eigenvalues of A and J_+ together must match the full nine-dimensional
spectrum to 1e-7. Positive antisymmetric growth would indicate an opportunity
for intrinsic contrast to grow. A stable symmetric endpoint alone cannot
exclude transient growth or finite-amplitude alternatives. No spatial Turing
interpretation follows from this shared-pool model.

## Decision and stopping rule

- If tiny initial differences produce qualified persistent contrast at equal
  reception, report conditional symmetry-breaking capacity at this input and
  preparation, not general biological differentiation.
- If contrast appears only with persistent reception bias, report amplification
  or selection by imposed context. Do not call it spontaneous organization.
- If the trajectories remain unsettled or fail a numerical gate, preserve that
  outcome. Do not change secretion, perturbation size, initial states, solver
  backend or duration after inspecting results.

One fixed report and independent saved-data audit close this test. Marker-rank
repair, irreversible identity, inheritance, spatial organization, shape and
unfitted experimental prediction remain outside its scope. Late Saiz and
reserved reporter outcomes remain closed.

## Result: large contrast appears under maintained sensing bias

The fixed 40-run comparison completed on 9 November 2026 in 36.80 seconds.
All numerical consistency and root-discovery gates pass; an independent
saved-data audit passes 2,773 checks. The following values use tighter Radau trajectories; mirrored
conditions exchange which cell is higher without changing contrast magnitude.

| Intracellular arm | Condition | Largest gene contrast during run | Gene contrast at t=100 | Last-20 opposing-contrast screen |
| --- | --- | ---: | ---: | --- |
| Published | Exact symmetry | 0 | 0 | fails |
| Published | Tiny receptor difference, either orientation | 1.55e-6 | 4.55e-10 | fails |
| Published | Maintained reception bias, either orientation | 0.95325 | 0.95175 | passes |
| No self-activation | Exact symmetry | 0 | 0 | fails |
| No self-activation | Tiny receptor difference, either orientation | 4.15e-7 | numerically zero | fails |
| No self-activation | Maintained reception bias, either orientation | 0.03921 | 2.32e-6 | fails |

The published circuit's normalized cellular contrast briefly reaches 1.552
times its initial value, defined by the receptor seed, then loses the chemical
difference. With maintained sensing bias, both opposing gene differences
remain large in the final window: at least
0.89936 for G and 0.95175 for N in normalized coordinates. Without
self-activation, bias causes a transient response but no contrast above the
declared late criterion. This matched intervention changes intracellular
production and consequently endogenous ligand production; it is not a test
that self-activation alone explains every difference from the older model.

![Finite-pool contrast under initial differences and maintained bias](images/endogenous-pair.png)

Lines show maximum absolute normalized gene contrast, using a symmetric-log
axis that preserves zero. Mirrored curves have the same magnitudes and are
omitted for readability. Shading marks the last 20 units; the dashed line is
the per-channel reference threshold. The actual criterion additionally
requires **both** gene differences to exceed it with opposite signs.

### Mechanistic interpretation and stationarity limits

The symmetric published equilibrium has endogenous F=0.05854575. Its
symmetric and antisymmetric spectral abscissas are -0.09329 and -0.08948,
respectively. The no-self-activation reference has F=0.00624163 and abscissas
-0.08253 and -0.97471. Both uniform states are locally stable. The exact mode
decomposition agrees with the full nine-state spectrum. The sampled tiny
perturbation's brief gain does not contradict this equilibrium stability.

This explains why a stable coexpressing architecture does not automatically
create differences from the tested initial fluctuation: under equal reception,
the shared ligand adds no antisymmetric feedback to first order, and the
intracellular contrast mode is stable at the endogenous equilibrium. A larger
perturbation, continuously driven noise or another coupling is not tested here.

**None of the 40 finite-time endpoints passes strict stationarity.** All 40
nearby polished roots separately pass residual, proximity and local stability
gates. The largest root correction is only 1.07e-4 of coordinate bounds, but
this does not turn the time-100 paths into accepted stationary trajectories.
The biased split is sustained over the declared finite window and has a
verified nearby stable equilibrium under that same bias; no unforced split
equilibrium or post-withdrawal persistence was tested.

Accordingly, the result is **amplification of imposed reception heterogeneity**
in this fixed protocol, not spontaneous symmetry breaking from the tested
one-part-per-million initial receptor difference. It does not prove that a
maintained bias is globally necessary, or that it must remain after a pattern
has formed. Removing the bias after formation is a separate causal question.
There is no new biological identity, spatial transport or shape claim, and
two-cell rank statistics would be uninformative.

### Verification and stopping decision

Maximum pairwise path discrepancies are 4.13e-9 in normalized coordinates
and 2.33e-8 in eligible positive log coordinates. Maximum four-variant root
discrepancy is 7.56e-16; maximum ligand-budget error is 5.48e-15. Exact
symmetry is preserved, and exchanged trajectories agree within 9.84e-15.
The independent reader checks 16,040 saved observations and 80,181 internal
states; literal-source RHS and independent Jacobian checks agree to roundoff.
Its review uses no new integrations or root searches. Sixty-one focused tests
pass, including the previous single-cell and frozen-assay behavior.

Close this formation comparison without expanding the parameter, initial-state
or duration grid. A single cue-withdrawal comparison could distinguish cue
initiation from ongoing cue dependence before any developmental integration;
it is not queued automatically. Production mechanics and GPU code are unchanged.

Artifacts are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/endogenous-pair-v1/`.
The `analysis/` directory contains protocol, compact physical/budget paths,
summary and independent review. The source ODE, receipts, pre-outcome design
and code are frozen under `source/`; the primary PDF is reused from the
preceding published-circuit archive. Paths occupy 7.57 MB. Summary SHA-256:
`b6c0a018f0c7c5e2d2ecc059d72f5e811d9f8d2efb1e64e1ed7673926bd8e898`.

```bash
python -m embryo.frozen_assays prepare --config docs/endogenous_pair_config.json \
  --root /tmp/endogenous-pair-recheck
python -m embryo.frozen_assays run --root /tmp/endogenous-pair-recheck
```
