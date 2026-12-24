# A common starting state survives in both transport models

**Follow-up, 11 November:** crossing the two inherited state blocks shows that
the retained/erased decision follows the intracellular G/N/R/E donor across
both initial ligand donors under the same local transport. Continuing ligand
feedback remains active. [Crossed transfer](ligand_state_transfer_assessment.md).

## Completed result — 11 November 2026

**Local exchange can retain the same cue-established split as the shared pool.**
With identical starting intracellular activities, uniform ligand concentration
and cumulative budgets at time 10, both models preserve opposing G/N profiles
through time 100. Local exchange produces less separation, especially in N,
but does not erase the common starting split. All four numerical variants and
both cue orientations agree on retention.

This changes the interpretation of the [previous short-pulse result](regulatory_ligand_pulse_assessment.md).
The local preparation lost the state created by its own cue history; it does
not generally lose every profile that shared ligand can maintain. Establishing
a profile and retaining a given profile must be separated. Neither result
demonstrates autonomous biological identity.

## Registered contrast

The [protocol](common_state_transport_protocol.json) and
[method](common_state_transport.md) were fixed before execution. Reuse the
accepted shared-pool states at cue withdrawal, time 10, independently for each
source solver variant. Each source experienced either alternating ±3%
reception bias during time 0–10 or no cue. No prefix is rerun.

Each state seeds both transport laws. All G/N/R/E activities and both cumulative
total secretion/loss budgets are preserved exactly. For the local ring, copy
the source's already uniform F into sixteen unit-capacity pools. Total capacity
and ligand amount are preserved; no heterogeneous ligand is averaged away.
The shared branch retains its source state directly. All reception weights
equal one throughout the new continuations. Full ligand dynamics remain active.

The sole intervention after time 10 is transport: finite exchange on the fixed
ring, versus one instantly mixed but dynamically evolving pool. The initial
cell derivatives are identical; mean ligand and budget rates agree to
roundoff. Local secretion can subsequently create different local inputs.

The **24 continuations** (three starts × two transport laws × four variants)
completed in **48.6 seconds**, using two single-thread CPU workers. Each has
361 observations over time 10–100 at spacing 0.25, plus accepted internal
states. The registered `samples=401` field is inherited parent full-window
metadata; this runner determines the post-cue sample count from `start_time`,
`duration` and `observation_interval`. Those explicit times were audited.
No additional scientific integrations, roots, fits, mechanics, developmental
histories or empirical-data scoring were performed.

## Readout and outcome

Opposing contrast means both G and N across-cell ranges, divided by their
invariant upper bounds, exceed 0.001, with negative centered G/N covariance at
every saved observation in time 80–100. Retention also requires a resolved
initial split and preservation of both alternating gene-projection signs.
Activities are not fluorescence measurements, lineage labels or forced types.

| Transport after the common start | G/N ranges at time 10 | G/N ranges at time 100 | Minimum G/N ranges in time 80–100 | Outcome |
|---|---|---|---|---|
| Local ring | 0.13841 / 0.07327 | 0.62712 / 0.37548 | 0.62711 / 0.37547 | Retained |
| Shared pool | 0.13841 / 0.07327 | 0.89038 / 0.94681 | 0.89038 / 0.94681 | Retained |
| Either, no-cue start | Zero within resolution | Zero within resolution | Zero within resolution | Uniform control |

These are tighter-Radau positive-cue values; reversed cues are rotations and
all four variants give the same classifications. The shared continuation
replays its accepted parent suffix **bitwise exactly** on saved observations,
including cumulative budgets. Starting profiles, concentrations and budgets
match exactly between each paired local/shared branch.

![Both transport models retain a common cue-established split](images/common-state-transport.png)

Both rows start with exactly the same chemical state. Gray curves in the upper
left show the accepted earlier local-cue continuation, which starts from a
different state and loses its split. They are context for the follow-up, not a
new replicate. Green shading marks the assessment window. Cell groups refer
to their reception history before time 10, not to current reception differences.

In the local branch, the final ligand range is 0.02195, with mean 0.07423.
The higher-N group has higher local ligand. In the shared branch, ligand is
equal across cells, with final concentration 0.06588. Thus local retention
occurs with continuing heterogeneous ligand inputs, while shared-pool retention
occurs under equal inputs. Neither case removes endogenous ligand signaling.

## Qualification

All **90 targeted tests**, **348 numerical gates** and **1,553 independent
saved-array audit checks** pass. The independent reader uses no assay-analysis
imports or additional integrations and reconstructs all 348 gates and all
24 variant-specific classifications.

| Diagnostic | Maximum observed | Registered limit |
|---|---:|---:|
| Normalized physical-path discrepancy | 6.36e-9 | 1e-7 |
| Eligible positive-log discrepancy | 3.65e-8 | 1e-5 |
| Relative internal-state ligand budget residual | 4.20e-15 | 1e-9 |
| Relative sampled-state ligand budget residual | 3.66e-15 | 1e-9 |
| Shared-source physical/budget replay discrepancies | 0 / 0 | 1e-7 / 1e-7 |
| Opposite-cue rotation discrepancy | 7.42e-15 | 1e-7 |
| No-cue uniformity error | 6.66e-16 | 1e-8 |
| Paired initial field/budget discrepancies | 0 / 0 | 0 / 0 |

There are no physical-box violations. The original time-zero amount and
unreset cumulative budgets are used for conservation checks. All source arrays
and producer files remain unchanged; registered snapshots and source hashes
are archived. Numerical variants and reversed orientations are nested controls,
not independent histories. In this symmetric preparation the shared model
reduces to two cell groups, not sixteen independent fate decisions.

## Interpretation and next decision

The common-state intervention isolates a post-cue transport effect on profile
amplitudes: local exchange reduces the separation relative to the shared pool,
without changing the retained/erased outcome for this starting state. Combined
with the previous experiment, it shows that **the chemical state reached during
cue establishment matters for later retention**. It does not identify which
component of that state is decisive: G/N/R/E priming, local ligand history or
their combination. A larger G/N range alone is not a demonstrated causal
explanation because the other state variables also differ between histories.

Finite-window retention is not proof of an asymptotically stable attractor,
irreversible commitment or autonomous memory. No root or stability search was
performed, no ligand-withdrawal/isolation assay was run, and cells do not move
or divide. The effective-pool transport law remains an uncalibrated model
assumption. No experimental observation map has been repaired by this result.

The next bounded mechanistic choice is a crossed state-transfer control that
separates intracellular priming from inherited ligand context. Do not infer a
critical cue amplitude, change dose/duration, or progress automatically to
growth/division from this single preparation.

## Artifacts

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/common-state-transport-v1/`
contains pre-run registration, source snapshots, 24 NPZ case paths with case
receipts, complete result and completion hashes, independent audit and auditor,
figure source/PNG/SVG, assessment, final verification and artifact manifest.

Result SHA-256:
`b962ad814efb77c3f4bea87510ae436db3533227e24c2529906159d33847e8fd`.
