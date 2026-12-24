# Higher ligand-source ramp: assessment

**The stronger uniform source changed the common chemical state, but did not
produce sustained cell-to-cell differences from the tested tiny seeds.** The
full-ligand model returned near its original uniform state after the source was
withdrawn. This is one deterministic, fixed 16-cell chemical experiment, not a
claim about all noise, developmental conditions, or autonomous cell identity.
The full source schedule, kinetics and gates were registered in the
[protocol](identity_high_source_ramp_protocol.json); the model and readouts are
explained in the [method](identity_high_source_ramp.md).

The tested preparation uses unchanged G/N/R/E kinetics and either one finite,
well-mixed ligand pool or local ligand on a fixed ring. The external source
ramps to **0.008 per signal capacity per model-time unit**, holds, and falls to
zero. Production, loss, and local exchange remain dynamic. Identical controls
receive no external source; initial receptor perturbations are +/-0.0001 of
the receptor value, with spatial profiles selected before running. There is no
physical movement, division, experimentally calibrated dose, or imposed cell
identity.

## Ligand and the fixed-input fold reference

For the uniform ramp, both contexts follow the same trajectory to numerical
precision. Ligand values at times 0, 100, 200, 300 and 400 are approximately
**0.058546, 0.086495, 0.096967, 0.058443, and 0.058546**, respectively; the
sampled peak is 0.096967. Time and concentration are model units. The
reference coexpressing single-cell **fixed-input** upper fold is F =
0.0662813505. Both solvers bracket its ligand value between sampled times
**58 and 60** in both contexts; the baseline does not exceed it at the sampled
times. This is a threshold in the actual ligand trajectory, not proof of a
fold crossing by the coupled dynamic state.

At the preceding sample, the state lies about **0.115** in normalized infinity
distance from a converged coexpressing fixed-input root. That exceeds the
predeclared 0.02 neighborhood limit. Thus the fixed-input branch-tracking test
is **inconclusive** and does not establish that the dynamic population
traversed a coexpressing fold. Two-unit sample spacing also limits crossing
time resolution.

## Modes and cell-to-cell response

On the time-varying uniform reference, the sampled shared-pool transverse
instantaneous growth rate first becomes positive at **t=72**, and the uniform
mode at **t=74**. In the ring, the first sampled positive times for the
uniform and all inspected nonuniform modes are **t=74**. At two-unit sampling
resolution, these timings do not establish an ordering for the ring or prove a
population bifurcation. The maximum sampled uniform rate is 0.3652, and the
maxima are 0.3702 for the shared transverse and 0.3673 for the ring's
alternating mode, all in inverse model-time units.

The maximum norm-scaled propagator gains **from the start of the experiment**
are 2.994 for the uniform block (at t=4), 1.777 for the ring alternating block
(at t=2), and 1.0 for the shared transverse block. These norm-dependent gains
are not probabilities or amplification factors for the particular receptor
seeds, and their maxima predate the later sampled positive rates. They do not
establish a sustained pattern.

No one of the 48 deterministic paths met the registered late sustained
anticorrelated G/N contrast criterion. Among the seeded ramp paths, the maximum
normalized G and N ranges were about **3.85e-5 and 3.16e-5** for shared ligand,
and **3.68e-5 and 3.01e-5** for the ring. At t=400, the ramped paths had ranges
at numerical roundoff. Under the shared uniform ramp, mean G/N changed from
approximately **0.960/1.501** at t=0 to **2.101/0.031** at t=200 and returned
to **0.960/1.501** at t=400. These quantities are circuit variables, not
calibrated biological marker levels. This shows a reversible population-wide
response under the tested forcing, not differential identity or autonomous
memory.

## Numerical qualification and provenance

The first 48-case, 40-mode run completed, but **failed** its registered ligand
budget gate: 1.16946e-9 against a 1e-9 limit. Its worst case was the shared,
common-start, ramped BDF path during startup at t=0.009508. A separately
registered [two-path diagnostic](identity_high_source_budget_diagnostic_protocol.json)
reproduced it exactly, and tenfold tighter BDF tolerances reduced that path's
budget error to 1.20776e-10. This diagnostic alone did not qualify the full
panel.

A [separately registered](identity_high_source_ramp_refinement_protocol.json)
full repeat retained the 0.008 schedule, all kinetics, controls, outcomes and
original acceptance thresholds, with BDF and Radau tolerances ten times
tighter. All 48 paths and 40 mode propagators completed in 160 seconds and all
producer checks passed. Maximum relative ligand-budget error was
**1.20776e-10**, and maximum normalized BDF–Radau state difference was
**3.78412e-10**. Independent reconstruction passed nine saved-array checks
and 68 readout checks, including full finite-difference spectra, provenance,
ligand budgets and tiny-seed propagation. The independent full-spectrum error
was at most 2.54e-12. The [paired-panel comparison](../archive/study-reviews/2026-11-16-identity-high-source-ramp/refinement/panel-comparison.json)
found a maximum normalized state difference of 1.56e-9 across the 48 pairs,
and 1.44e-9 absolute difference in gains across 40 pairs. An initial
readout-audit report used an outdated classification label and was retained;
the corrected audit checked the producer's actual labels. The old failed
panel remains failed, and the repeat is post-result numerical qualification,
not an independent blind replication.

The original, diagnostic, and refined arrays reside in distinct subdirectories
of `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/`:
`identity-high-source-ramp-v1`, `identity-high-source-budget-diagnostic-v1`,
and `identity-high-source-ramp-refinement-v1`. No shape mechanics, cytokinesis,
stochastic forcing, larger perturbation, or new zygote history is tested here.
