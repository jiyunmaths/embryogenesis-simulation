# Published intracellular stabilization: one structural test

## Question and source

Can a documented intracellular circuit support a stable coexpressing state
alongside two distinct expression states, without locking a fate? Does that
capacity remain when both self-activation terms are removed?

Use the four-variable network of
[De Mot et al. (2016), equations 1–4 and Fig. 2C](https://pmc.ncbi.nlm.nih.gov/articles/PMC4744165/).
Its variables are GATA6-like activity G, NANOG-like activity N, receptor R and
the active ERK fraction E. It combines self-activation and mutual repression
with signal-dependent regulation. This is a published modeling hypothesis;
its coefficients are not independently measured embryonic reaction rates.

The [author's single-cell implementation](https://didier.gonze.web.ulb.be/AUSSOIS2021/demot1cell.ode)
supplies all 28 coefficients and the fixed extracellular input Fp=0.06.
The paper uses this input for its three-attractor example. The teaching code's
`vi` and `kdf` map to the paper's `vin` and `kdfr` (receptor turnover). The
single-cell model has no ligand-turnover equation; `kdf` here must not be
mistaken for extracellular ligand loss. No two-cell teaching equations are
copied. Parameters and signal are unchanged from the single-cell source.

## Why this test follows the constraint result

Our [previous result](regulatory_constraint_assessment.md) rules out spatial
ligand alone as a remedy for stationary N/G inverse ordering in the current
circuit. It does not identify which new mechanism is needed. This test checks
one additional capacity of an independently published architecture before any
new fit. It does **not** assume that three attractors will explain marker ranks.
Three stable expression states may themselves still be inversely ordered.

The published circuit is a different model, including explicit receptor and
ERK dynamics. Its autoactivation ablation is a matched comparison within that
model, not an isolated comparison with every assumption of our older circuit.
Removing production terms also changes the available production rates. A
positive result cannot establish biological necessity or sufficiency.

## Fixed design, before outcomes

[Configuration](published_circuit_config.json),
[kinetics](../embryo/tristable.py),
[existing CPU assay framework](../embryo/frozen_assays.py).

- One signal: Fp=0.06; no transport, moving geometry, endogenous ligand or
  parameter fit. Signal is externally maintained.
- Two arms: published kinetics and the same kinetics with both G and N
  self-activation production terms removed. Other terms are unchanged.
- Three declared starts, in order G, N, R, E: the author's (0,0,2.8,0.25),
  a G-dominant preparation (2,0.05,2.8,0.25), and an N-dominant preparation
  (0.05,1.8,2.8,0.25). The latter two are numerical basin probes, not measured
  cell profiles or a complete basin survey.
- Fixed duration 100 in source model time, not hours; 401 observations.
  BDF and Radau each run at original (1e-10/1e-12) and tighter
  (1e-12/1e-14) relative/absolute tolerances, with maximum step 0.25.
- One equilibrium solve from each integration endpoint, at tolerance 1e-12
  with at most 200 function evaluations. No extra seeds, replacement starts,
  retries or horizon extensions follow outcomes.

Budget: **24 integrations and 24 endpoint root calls**, zero experimental
datasets, parameter fits, developmental histories or GPU jobs. A single
source-pinned result and independent saved-array audit close this test.

## Numerical and outcome definitions

The physical box has nonnegative G, N and R and E between zero and one.
Their common upper bounds follow from maximum production divided by turnover:
(2.202, 1.856, 5.6, 1). All sampled and accepted internal states must remain
within this box to 1e-12 of each coordinate bound. Tiny signed numerical
values are retained and reported; nothing is clipped. Exact initial zeros are
allowed. The full equations point inward at the box faces.

Compare the four numerical paths before polishing: maximum box-normalized
absolute discrepancy <=1e-7, and maximum positive-part log discrepancy <=1e-5
where both coordinates exceed 1e-8 of their upper bound. This mask is solely
a log-eligibility rule; all raw values remain in the absolute comparison.

Accepted equilibrium candidates must be strictly positive, within the box,
have absolute and relative full RHS residuals at most 1e-10, and have maximum
Jacobian eigenvalue real part below -1e-6. Relative rates use the state's
absolute coordinate with a 1e-12 denominator guard. An independent complex-step
Jacobian check must agree within 1e-8. Candidates may move at most 0.05 of
the coordinate bounds from their source endpoint; this is a discovery-proximity
limit, not evidence of finite-time convergence. Four-variant candidates from
each preparation must agree to 1e-7 in box-normalized coordinates.

Finite-time endpoint stationarity is reported separately, using absolute and
relative RHS limits of 1e-8. A polished root does not turn a nonstationary
100-time-unit endpoint into a stationary trajectory result.

Within each arm, coincident roots differ by at most 1e-7 in maximum normalized
coordinate; distinct roots differ by at least 1e-3. An ambiguous gap is
unresolved. With three distinct stable roots, the coexpressing candidate must
lie strictly between the other two in **both** G and N, separated by at least
1e-3 of each gene's coordinate bound. This is an operational intermediate
expression state, not the antibody assay's double-positive class. Report pair
ordering of the root coordinates separately; three roots are not a cell cohort.

Passing establishes at least three locally stable equilibria found by these
probes. It does not enumerate all attractors, measure their basin sizes,
establish physiological memory or irreversible identity, repair the marker-rank
mismatch, validate the current transport approximation, or predict an unfitted
experimental outcome. Late Saiz and reserved reporter outcomes remain closed.

## Result: structural capacity reproduced, marker-rank problem still open

The fixed comparison completed on 9 November 2026 in 7.28 seconds. All 24
integrations and 24 one-shot equilibrium solves passed their declared numerical
and root-discovery checks. All polished roots have negative full four-variable
Jacobian spectral abscissas. The independent saved-array audit passes.

| Arm / preparation | G at verified root | N at verified root | Largest real eigenvalue | Stationary trajectory endpoint at t=100? |
| --- | ---: | ---: | ---: | --- |
| Published / zero genes | 1.09582 | 1.40541 | -0.09960 | No |
| Published / G-dominant | 1.88701 | 0.12371 | -0.34077 | Yes |
| Published / N-dominant | 0.00323 | 1.84418 | -0.66100 | Yes |
| No autoactivation / all three probes | 0.08888 | 0.79115 | -0.07472 | No, for every probe |

The published arm has **three distinct locally stable roots**, including one
strictly intermediate in both markers. The ablated arm's three probes polish
to **one common nearby stable root**. Other possible attractors were not
exhaustively searched; this is not a global monostability proof. The control
shows that removing the two self-activation terms removes the three-found-state
result in this fixed example. It does not establish that self-activation alone
is sufficient, or that it is biologically necessary.

![N/G trajectories and verified roots at a common input](images/published-circuit.png)

The figure projects the four-variable state onto N/G activities. Lines are
the tighter Radau trajectories; dots are finite-time endpoints and stars are
verified equilibria. Colors identify numerical preparations, not cell types.
Only 8/24 endpoints pass both strict stationarity limits: the two published
dominant preparations across all four variants. The published zero-gene
endpoint's absolute RHS is 3.61e-7, and its root correction is 1.65e-6 of the
coordinate bounds. All twelve ablation endpoints remain transient; the largest
root correction is 0.02861, below the declared 0.05 discovery limit. Root
polishing does not qualify these trajectories as settled by time 100. No horizon
was extended.

### Why this does not yet resolve inverse ordering

All three published roots are still inversely ordered: higher N corresponds
to lower G. For this published parameter set, eliminating ERK from the two
stationary gene equations gives

$$
\frac{G[1+(N/2)^4]-\zeta H(G)}{1.202}
+\frac{N[1+(G/2)^4]-\zeta H(N)}{0.856}=1,
\qquad H(x)=\frac{x^4}{0.55^4+x^4}.
$$

Here $\zeta=1$ retains self-activation and $\zeta=0$ removes it. With
$\zeta=0$, both partial derivatives of the left-hand side are strictly
positive for positive G,N, enforcing a decreasing stationary relation. With
self-activation, subtracting the Hill functions changes that monotonicity
argument. Nevertheless, the actual three roots found here remain inverse,
with negative local slopes of the eliminated relation. A changed architecture
and an additional stable state therefore do not themselves demonstrate richer
stationary marker correlations. No comparison with experimental marker ranks
was fitted or newly scored.

### Verification and stopping decision

Across all variants, maximum absolute and relative root RHS residuals are
8.88e-16 and 1.83e-15. Maximum pairwise trajectory errors are 5.42e-10 in
box-normalized coordinates and 3.04e-9 in eligible positive log coordinates.
Maximum four-variant root discrepancy is 1.31e-15; no physical-box violations
occurred. The independent audit checked 9,624 saved sampled states and 30,727
saved internal states for physical bounds, and independently recomputed
endpoint/root rates, Jacobians and spectra from the literal author equations,
without new integrations or root calls. Its maximum RHS/Jacobian discrepancies
are 8.88e-16/1.33e-15.
The eliminated-locus residual at primary roots is at most 4.44e-16.

Forty-nine focused tests pass, covering the new kinetics, provenance guards,
endpoint/root separation and existing frozen-assay behavior. The test adds no
developmental histories, experimental validation, GPU backend changes or
production-model replacement. The literature already reports tristability;
this is a reproduction and a matched mechanistic control, not a new discovery
of that behavior. Close the fixed structural test. Do not expand the signal,
parameter, start or duration grid, or promote the circuit to full development
on this evidence alone.

Artifacts:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/published-circuit-v1/`.
The `analysis/` directory contains the protocol, compact paths (1.31 MB),
summary and independent review. Author sources and the pre-outcome design are
frozen separately under `source/`, so appending these results does not alter
the registration. Summary SHA-256:
`1679b4f4b838d5d17df82ef586be66334a43652499c936dc0d055fccac46f326`.

Reproduce in a fresh output directory using the project Python environment:

```bash
python -m embryo.frozen_assays prepare --config docs/published_circuit_config.json \
  --root /tmp/published-circuit-recheck
python -m embryo.frozen_assays run --root /tmp/published-circuit-recheck
```
