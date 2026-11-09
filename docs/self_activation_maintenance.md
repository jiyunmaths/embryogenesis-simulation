# Does self-activation maintain the established cue-free difference?

## Fixed question and intervention

The [cue-withdrawal test](endogenous_withdrawal.md) found that an established
opposing N/G split persists after sensing becomes equal. Its no-self-activation
reference started without resolved contrast, so it could not test erasure of
the same established split. This single matched intervention closes that gap.

[Configuration](self_activation_maintenance_config.json),
[existing circuit](../embryo/tristable.py),
[shared restart framework](../embryo/frozen_assays.py).

From each full-circuit, cue-withdrawn raw endpoint at global time 200, fork
identical copies into two continuations: retain self-activation, or remove
both self-activation production terms. Each solver uses its own parent endpoint;
mirrored preparations exchange cell labels. Do not use polished equilibria.
All nine physical coordinates and cumulative ligand production/loss remain
continuous. Sensing remains equal (gamma=0); the original budget origin is
F(0)=0.066. Only the four G/N derivatives may jump at intervention. Receptor,
ERK, ligand and budget derivatives must initially agree to 1e-12, and the intact
branch must replay the parent RHS. There is no imposed fate lock or ligand clamp.
The inherited raw endpoints remain outside strict stationarity; the intact
continuation controls their residual relaxation.

The changed terms are

$$
\dot G\supset\frac{v_{sg2}G^s}{(K_{ag2}^{s}+G^s)[1+(N/K_{ig})^q]},
\qquad
\dot N\supset\frac{v_{sn2}N^v}{(K_{an}^{v}+N^v)[1+(G/K_{in2})^w]}.
$$

These are intracellular positive feedback: current activity increases its own
production. Removing them also reduces production capacity and subsequently
can change endogenous ligand. The intervention therefore tests a contribution
of these model terms; it cannot identify positive feedback independently of
production strength or establish biological necessity.

## Registered budget, outcomes and checks

Two target arms, two mirrors and four original BDF/Radau tolerance variants:
**16 integrations and 16 one-shot endpoint root calls**. Follow for exactly
100 additional model units (global 200--300), 401 observations, maximum step
0.25. No parameter sweep, new initial-state seeds, extensions, fits, histories,
experimental outcomes or GPU jobs are used. The source parameters are those
of the published comparator, not measured embryonic reaction rates.

Every selected source must already have both opposing normalized G/N
differences above 1e-3. Use d_G=(G1-G2)/2.202 and d_N=(N1-N2)/1.856. Retention
requires both absolute differences to exceed 1e-3 with their original opposite signs
throughout the final 20 units. Report continuous per-gene retention ratios and
absolute contrasts alongside this operational screen. Mirrored labels and
solver variants are controls, not independent biological units.

The numerical gates are unchanged: full-state normalized path agreement 1e-7,
eligible positive-log agreement 1e-5, root agreement 1e-7, physical-box tolerance
1e-12, cumulative ligand-budget error 1e-9, mirror agreement 1e-7, and Jacobian
agreement 1e-8. Raw endpoint absolute/relative RHS limits are 1e-8; polished
roots use 1e-10 and may move at most 0.05 of coordinate bounds. Analyze physical
nine-state spectra, excluding budget zeros. Stationarity, root discovery and
finite-window retention remain separate. Preserve failed or unsettled results.

- Loss only after ablation supports a maintenance contribution from these
  production terms at this preparation; it does not isolate which term matters.
- Retention after ablation does not establish their necessity.
- Loss in the intact control or a numerical failure leaves this comparison
  unresolved. Do not rescue it by extending or retuning the study.

Pin accepted parent artifacts and current source before execution, and close
with one report plus an independent saved-array audit. After this control,
close the comparator line. Isolation assays, larger attractor surveys and
integration into development require a new discriminating experimental
observable and observation map. No biological identity, inheritance, shape or
unfitted experimental prediction follows automatically from this test.

## Result: removing self-activation erases the matched established split

The fixed comparison completed on 9 November 2026 in 7.68 seconds. All
16 cases pass numerical consistency and root-discovery checks. An independent
saved-array audit passes **1,666 checks with zero discrepancies**; no further
integrations or roots were used.

Both arms begin with absolute normalized differences 0.890306 for G and
0.946773 for N. Tighter Radau results are shown below; the other numerical
variants and the mirrored orientation give the same retention outcome.

| Continuation from identical established states | Final absolute d_G | Final absolute d_N | Late retained split |
| --- | ---: | ---: | --- |
| Self-activation retained | 0.890306 | 0.946773 | Yes, 8/8 numerical controls |
| Self-activation removed | Numerically zero | Numerically zero | No, 0/8 numerical controls |

The intact arm retains 99.999989% of its initial G difference and 99.999995%
of its N difference. After ablation, the largest primary G residual is about
5.4e-20 in normalized coordinates and the N residual is zero; these values
are numerical equality, not a meaningful reversal of cell roles. Both arms
started with the same resolved split, correcting the previous unmatched-start
limitation. Eight numerical controls per arm are not eight biological replicates.

Ablated continuations lie near a stable uniform equilibrium with G=2.7973e-5,
N=0.855979, receptor=1.032621 and ERK=0.008083 in each cell. The endogenous
ligand is F=0.00624163; the largest physical eigenvalue real part is -0.08253.
The intact arm retains the preceding split equilibrium with F=0.06586332 and
spectral abscissa -0.08644. The ligand concentrations differ as a consequence
of changed chemical production; neither pool was reset or clamped.

**Eight of 16 raw endpoints pass strict stationarity**, all in the intact arm.
All 16 nearby polished roots separately pass residual, proximity and local
stability checks. The ablated raw trajectories have lost contrast but are still
relaxing uniformly. Equality between cells does not imply zero time derivative.
The maximum root correction is 1.14e-4 of coordinate bounds.

Maximum four-variant path discrepancies are 6.63e-10 in normalized coordinates
and 9.63e-9 in eligible positive log coordinates; root discrepancy is 2.02e-16.
Physical and budget mirror discrepancies are 2.27e-13 and 2.17e-14. Global
ligand-budget error is 6.53e-15; follow-up segment budget error is 8.91e-14.
The independent reader verifies 6,416 observations and 16,636 accepted internal
states, source equations, exact matched initial states, the restricted G/N
RHS jump, Jacobians and all outcome flags. Eighty focused tests pass, including
the previous frozen-circuit and cue-withdrawal behavior.

The bounded causal conclusion is that **these intracellular self-activation
production terms contribute to maintenance of the cue-established chemical
split in this model at this preparation**. Removing them erases that split
while the unchanged continuation retains it. This does not distinguish the
feedback architecture from its contribution to total production, identify
which of the two terms is necessary, or establish biological necessity.
Cell-autonomous commitment, inheritance and a validated embryonic readout
remain untested. Production developmental kinetics and mechanics are unchanged.

Close the published comparator line here. A new experiment-facing observable
and observation map are required before fitting, developmental integration
or another mechanistic expansion; do not turn this result into a further
pair-isolation or attractor-survey chain.

Artifacts are saved under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/self-activation-maintenance-v1/`.
Compact paths occupy 1.66 MB. The pre-outcome design, source and tests are frozen;
parent data and published sources are reused by hash. Summary SHA-256:
`aef5061703dc1c1e9e995646559dc09c0f4f96cf4de7415a93850759cbd3bb35`.

```bash
python -m embryo.frozen_assays prepare --config docs/self_activation_maintenance_config.json \
  --root /tmp/self-activation-maintenance-recheck
python -m embryo.frozen_assays run --root /tmp/self-activation-maintenance-recheck
```
