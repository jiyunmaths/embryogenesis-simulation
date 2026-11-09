# Spatial ligand does not remove the stationary N/G constraint

**Decision:** do not run a spatial-versus-homogenized equilibrium rescue sweep.
For the current intracellular equations, different local signals cannot change
the strictly inverse ordering of stationary N and G. This corrects our previous
recommendation that spatial ligand alone might remove that constraint.

This is a statement about the circuit's mathematics, not evidence that embryos
must have inverse marker ordering. It also does not mean that the circuit lacks
two distinct stable phenotypes, transient rank diversity or collective memory.

## Derivation and meaning

For a positive effective signal $S_i$ received by cell $i$, the frozen-cell
equations are

$$
\dot N_i=\frac{\alpha}{1+(S_iG_i/K^2)^2}-N_i,
\qquad
\tau_G\dot G_i=\frac{S_i}{1+N_i^2}-G_i.
$$

$N_i$ and $G_i$ are dimensionless intracellular regulatory activities. $S_i$ is
the local input; in the saved native full-ligand assay it equals extracellular
ligand concentration $F_i$. $\alpha$ sets maximum N production, $K$ sets the
scale of joint signal/G inhibition of N, and $\tau_G$ is G's response time
relative to N turnover. The selected states use $\alpha=10$, $K=0.9$ and
$\tau_G=0.1$. These coefficients are common to cells. The proof requires the
same effective input in both equations and these reaction terms, without active
growth/dilution. It does not require a shared ligand concentration.

At intracellular equilibrium, the G equation gives
$S_i=G_i(1+N_i^2)$. Substituting this into the N equation eliminates the signal:

$$
G_*(N)=\frac{K(\alpha/N-1)^{1/4}}{\sqrt{1+N^2}},
\qquad 0<N<\alpha.
$$

Its slope has one sign throughout that interval:

$$
\frac{d\log G_*}{dN}
=-\frac{\alpha}{4N(\alpha-N)}-\frac{N}{1+N^2}<0.
$$

Consequently, increasing N necessarily decreases stationary G. Ligand
transport, contact geometry, secretion and uptake select where a cell lies on
the curve; changing them cannot change the curve under these equations. Even
arbitrarily different positive cell-specific inputs obey the same constraint.
Only the two intracellular rates must vanish for this argument; extracellular
stationarity is not needed. Distinct stationary profiles can coexist on this
curve. Exact ties have corresponding tied groups; approximate ties require
numerical qualification before interpreting a measured rank correlation.

## Separating transients from stationary structure

To check saved states without unstable fractional powers near $N=\alpha$, use
the dimensionless polynomial residual

$$
Z=\frac{G^2(1+N^2)}{K^2},\qquad
D=\frac{N}{\alpha}(1+Z^2)-1.
$$

Writing $Y=SG/K^2$, the reaction equations imply the exact transient identity

$$
D=-\frac{\dot N(1+Y^2)}{\alpha}
-\frac{N}{\alpha}
 \frac{\tau_G\dot G\,G(1+N^2)}{K^2}(Z+Y).
$$

The check retains both signed terms. They can cancel, so $D\approx0$ is not a
stationarity test. Rates are evaluated from the equations, not finite
differences between saved times. Full-state absolute and relative RHS limits
remain $10^{-8}$. Identity error is normalized by the larger of one, $|D|$ and
the sum of the absolute contributions, with a predeclared $10^{-10}$ limit.
Curve distance is descriptive and is not used as a stationarity gate.

## Fixed saved-data check

[Runner](../benchmarks/regulatory_constraint.py),
[configuration](../benchmarks/regulatory_constraint_config.json),
[tests](../tests/test_regulatory_constraint.py).

The input set was fixed before scoring N/G ordering: all first-intact quiet
32-cell preparations from histories 1201–1203 under feedback-off development,
both source clocks, and all four saved native full-ligand variants (BDF/Radau,
original/tighter tolerances). Each frozen continuation contains 301 samples
over 44 model-time units, initialized from the actual exported amounts. These
are **three reused histories**, with six preparations and 24 numerical
trajectories nested within them. No new integrations, roots or GPU jobs are
part of this check. The local-nullcline test fixtures are not complete network
equilibria or biological observations.

The check verifies source hashes, native equation coefficients, positive
sampled/internal states, exact native signal identity, amount/concentration
conversion, ligand budgets, solver agreement and independent endpoint
Jacobians/spectra. It reuses the existing rank implementation and qualification:
at least five cells; both channel ranges greater than $10^{-5}\alpha$; solver
rho spread at most 0.02; and a change of at most 0.05 after collapsing values
within $10^{-7}\alpha$. Rho below or equal to -0.95 is only a descriptive
"nearly inverse" threshold. No cells are dropped or jittered.

The parent review remains failed overall. Individual selected native full
integrations passed its numerical checks, but whole-trajectory source-clock
agreement failed for histories 1201 and 1202 (0.04433 and 0.09307 versus 0.01);
history 1203 passed (0.00650). A successful present check cannot promote those
two developmental trajectories or repair unrelated parent-review failures.

## Results and independent check

The corrected saved-data check completed on 9 November 2026 in 4.64 seconds.
All input, accounting, solver and algebraic checks passed. An independent
reader, importing no production equations, reconstructed all 24 trajectories
and checked 372 pins. It reproduced the ranks and full rates and checked its
own analytic Jacobian against complex-step derivatives. No numerical limits
were changed after observing outcomes.

Primary endpoints below use Radau with tighter tolerances. The final rank is
also -1 in every other variant, including after near-tie collapsing.

| History | Source clock | Final N/G rho | Absolute full RHS | Strict stationarity | Developmental source-clock check |
| --- | --- | ---: | ---: | --- | --- |
| 1201 | fine | -1 | 1.194e-8 | fails absolute limit | fails |
| 1201 | refined | -1 | 1.193e-8 | fails absolute limit | fails |
| 1202 | fine | -1 | 6.054e-11 | passes | fails |
| 1202 | refined | -1 | 5.984e-11 | passes | fails |
| 1203 | fine | -1 | 3.401e-9 | passes | passes |
| 1203 | refined | -1 | 3.407e-9 | passes | passes |

Sixteen of 24 solver endpoints pass both strict stationarity limits. History
1201's eight endpoints pass the relative limit (about 2.75e-9) but narrowly
miss the absolute limit; they are finite-time, nearly stationary states, not
accepted equilibria. All endpoint Jacobian abscissas are negative. For 1201
these are instantaneous spectra, not accepted-equilibrium stability evidence.
Do not extend the horizon merely to turn that qualification into a pass.

Ligand remains heterogeneous: primary endpoint log-concentration SD is
0.0381–0.0440, and endpoint minimum/maximum concentrations range from about
3.99 to 4.97 across preparations. Maximum endpoint N/G curve log discrepancy is
2.33e-9, reported descriptively. All 1,806 preparation/time groups pass the
four-variant rank checks. Transients are not exactly constrained to the curve:
primary rho reaches -0.9054 in the least inverse saved sample. There are 1,689
qualified preparation/time samples at or below the descriptive -0.95 threshold.
Neither samples, variants nor cells count as independent histories.

Maximum errors are 1.78e-15 for the signed transient identity, 8.84e-15 for
the ligand budget, 4.10e-9 for pairwise solver log concentrations, and
6.82e-13 for the independent Jacobian derivative check. The compact saved
diagnostics occupy about 2 MB; original trajectories were not duplicated.

The first attempt stopped before scoring its first case because it compared
reconstructed sampled amounts with raw initial amounts using exact equality.
Their difference was a concentration/amount roundtrip (maximum 5.55e-17).
The corrected version requires exact agreement separately for raw internal
initial amounts, sampled initial concentrations and reconstructed sampled
amounts. A synthetic guard rejects one-ULP alterations to each. The failed
registration, original code and corrected registration are all retained;
there was no reintegration or change to scientific gates. Twenty focused
tests pass. The source checkpoint's broader tests passed separately (210).

Artifacts are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/regulatory-constraint-v1/`:
`analysis-v2/summary.json`, `analysis-v2/diagnostics.npz`,
`analysis-v2/registration.json`, `independent_audit.json`, and
`failed_attempt.json`. The source baseline is commit `36d3f91`. The accepted
summary SHA-256 is
`a1cab486d06801a76737edc04b6a500dcdc1e372f1a639e0ab6bf47b640c024a`.

To reproduce from the pinned external inputs in the project Python environment,
use a fresh output directory:

```bash
study=/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/regulatory-constraint-v1
python benchmarks/regulatory_constraint.py --inventory "$study/inputs.json" \
  --config "$study/frozen_config_v2.json" --output /tmp/regulatory-constraint-recheck
```

## Decision boundary

Spatial ligand remains important for context and transient dynamics. It is not
a remedy for stationary N/G ordering in this circuit. The previous cultured
marker discrepancy is not newly scored here, and its observation-noise and
processing qualifications remain. The late experimental targets stay closed.
Do not infer that all transient regimes fail, that all activator–inhibitor
models fail, or that chemical persistence is equivalent to cell identity.

Before changing intracellular kinetics, specify one independently motivated
mechanism and the observation it should explain. Do not compensate by refitting
transport, increasing spatial resolution or launching a new history cohort to
answer this already resolved equilibrium question.
