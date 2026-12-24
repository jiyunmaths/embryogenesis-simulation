# A temporary reception cue: retained with shared ligand, erased on the ring

**Follow-up, 11 November:** when both transport models start from the same
shared-pool cue-established state, both retain the split. The loss below is
specific to the state formed during the local cue history, not a general
inability of local exchange to maintain a split.
[Common-state transport control](common_state_transport_assessment.md).

## Completed result — 11 November 2026

A time-limited reception cue establishes opposing regulatory profiles in both
preparations. After the cue ends, the shared-ligand preparation strengthens and
retains the split through time 100; the local-exchange ring loses it. Identical
intracellular kinetics therefore support different lasting responses to the same
cue protocol under different transport contexts. This is a theoretical result
for one symmetric setting, not experimental cell-identity validation.

The [pre-outcome protocol](regulatory_ligand_pulse_protocol.json) and
[method](regulatory_ligand_pulse.md) were saved before execution. All **64 segment
integrations representing 40 trajectories** completed in **99.1 seconds** on
two single-thread CPU workers. Twenty-four shared prefixes stop at exactly time
10, followed by forty suffixes. No roots, fits, new developmental histories,
mechanics runs or extra scientific integrations were performed. Neither
late experimental outcomes nor reserved reporter outcomes were opened.

## What was changed

All cells start with the same G, N, R, E and ligand values. During time 0–10,
alternating cells read 1.03 or 0.97 times their local/shared ligand concentration.
At time 10, each biased prefix forks into equal reception or maintained bias,
without changing any physical state or cumulative secretion/loss budget. The
opposite cue orientation and unbiased controls are included in both contexts.
All ligand secretion, loss and exchange dynamics remain active throughout.

The cue is an imposed differential-reception proxy, not measured FGF exposure,
random cell heterogeneity or spontaneous symmetry breaking. The ring uses
unit-capacity effective ligand pools and neighbor conductance 0.0825. The shared
preparation has one evolving concentration of total capacity 16. Neither uses
quasi-steady ligand. Only this alternating cue and transport setting were tested.

## Opposing regulatory contrast

Numbers below are across-cell ranges divided by each gene's invariant upper
bound, from tighter Radau with the positive cue orientation. The G/N contrast
criterion requires both ranges above 0.001 and negative centered covariance
throughout time 80–100. Both signs have the same outcomes under rotation.

| Transport | Cue after time 10 | G/N ranges at time 10 | G/N ranges at time 100 | Outcome |
|---|---|---|---|---|
| Local ring | Withdrawn | 0.07164 / 0.03685 | Below numerical resolution | Established split erased |
| Local ring | Maintained | 0.07164 / 0.03685 | 0.05430 / 0.04089 | Sustained under imposed bias |
| Shared pool | Withdrawn | 0.13841 / 0.07327 | 0.89038 / 0.94681 | Established split retained and strengthened |
| Shared pool | Maintained | 0.13841 / 0.07327 | 0.89936 / 0.95175 | Sustained under imposed bias |
| Either | No cue throughout | Zero within resolution | Zero within resolution | No differentiation |

The local withdrawn endpoint ranges are about 1.65e-12/1.51e-12. These lie below
the maximum solver path disagreement, 6.36e-9, and are **not resolved residual
identities**. The corresponding endpoint ligand range is about 2.18e-13.

In the shared withdrawn arm, the reception coefficients and actual ligand
inputs are equal after time 10: the endpoint signal range is exactly zero by
construction. Nevertheless, the finite-amplitude regulatory split remains,
with the same gene-profile orientation as at withdrawal throughout the late
window. This is finite-window retention in a coupled dynamic-pool system.
It does not show independence from ligand, autonomous identity, irreversible
commitment or inheritance through division.

![Full ligand dynamics with a temporary reception cue](images/regulatory-ligand-pulse.png)

Full paths and the SVG are stored on data4; a small PNG is included here.
Yellow marks the imposed pulse; green marks the assessment window. Gene curves
are activities normalized by invariant bounds, not measured fluorescence or
categorical cell types. The positive cue is shown; its negative is a rotation.

## Numerical evidence

Eighty targeted tests pass, including independent source equations, complex-step
Jacobians, unchanged ligand budgets, exact restart/fork continuity, two-cell
reduction, rotation and classification fixtures. All **348 numerical gates**
pass across Radau/BDF at original and tighter tolerances. An independent
saved-array reader imports no assay analysis and reproduces all 348 gates and
primary outcomes in **1,652 passing checks**, without integrating again.

| Diagnostic | Maximum observed | Registered limit |
|---|---:|---:|
| Normalized physical-path discrepancy | 6.36e-9 | 1e-7 |
| Eligible positive-log discrepancy | 3.65e-8 | 1e-5 |
| Relative ligand budget residual, accepted internal states | 5.28e-15 | 1e-9 |
| Relative ligand budget residual, sampled states | 4.91e-15 | 1e-9 |
| Maintained shared-pool replay of accepted two-cell source | 1.05e-9 | 1e-7 |
| Relative cumulative-budget source replay | 4.44e-11 | 1e-7 |
| No-cue symmetry error | 4.44e-16 | 1e-8 |
| Opposite-cue rotation discrepancy | 1.87e-13 | 1e-7 |

No physical-box violations occur. State and both budget entries cross every
fork bitwise unchanged. Source copies and hashes were registered before the
run; the parent model files remain unchanged. Four variants and reversed cues
are numerical/symmetry controls, not independent embryos. In the shared pool,
the two alternating groups reduce exactly to a two-cell preparation: sixteen
cells here do not provide sixteen independent identity decisions.

## What this resolves and what remains

The previous tiny-seed assay showed that the source preparation did not
differentiate from the tested small receptor perturbations. This follow-up
shows that a finite transient cue can leave a large, lasting split in the
shared-pool model, without changing its coefficients. The ring remains
responsive to maintained bias but does not retain the tested short pulse.
An intracellular feedback circuit alone does not determine this outcome:
ligand feedback and transport context must also be specified.

The two transport preparations already differ at time 10. Consequently, this
comparison does **not** separate transport's effect during cue establishment
from its effect after withdrawal. It also does not isolate a particular
intracellular production term as the cause of retention. The small fixed ring
and imposed alternating cue do not establish robustness on irregular growing
graphs, experimentally realistic transport or an emergent fate proportion.

The next discriminating control is to start local and shared transport from
the **same cue-established physical state and ligand concentration** under
equal reception. That would separate a weaker initial split from an inability
to retain the same split. Do not launch a dose/duration sweep, division or
developmental integration automatically from this result. Empirical comparison
still needs a justified observation model and physical time/drug mapping.

## Audit trail

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/regulatory-ligand-pulse-v1/`.

- `registration.json`: fixed design, dependencies, task list and pre-run source hashes.
- `cases/`: 64 segment paths, accepted internal states, budgets and case receipts.
- `result.json`, `completion.json`: complete primary outcomes, 348 numerical gates and hashes.
- `independent_audit.json`: independent reconstruction and acceptance receipt.
- `independent_auditor.py`, `plot.py`, `figures/`: archived audit/figure sources and inspected images.
- `verification.json`, `artifact_manifest.json`: final source/output verification and artifact hashes.

The result SHA-256 is
`318ad76ae71a3fa6588f282da86d56776641a8aabecbcb107fe7653b877c09a0`.
