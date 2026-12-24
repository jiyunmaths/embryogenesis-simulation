# Local instruction rewrites formed profiles without restoring the original allocation

**Complete and numerically qualified in a separately registered accuracy
confirmation.** An opposing receptor cue switches the selected cell in all 24
preparations in each direction. After withdrawal, none returns to its matched
sham profile under the registered recovery rule. Keeping the communicating
population present therefore does not guarantee restoration in this assay.
This is finite-window regulatory plasticity on a fixed compartment network,
not autonomous identity, irreversible commitment or a biological lineage.

## What was tested

Use all 24 reused chemical preparations from the
[qualified local formation study](growing_local_formation_assessment.md), after
its prescribed 16→32 division. At source time 200, keep each inherited source
clock's own raw G/N/R/E/F, secretion/loss counters and original ligand-budget
origin. Neither source clock is selected as truth. These are not new embryo
histories; cells, cue directions, source clocks and solvers are nested repeats.

Before outcomes, select the lowest-index strict G target common to both source
clocks for the low cue, and the lowest-index common strict N target for the
high cue. All 24 preparations are eligible in both directions. The source tags
are observations, not fate-specific reaction equations. Only that target
receives S=0.25F or S=F+0.12 during elapsed 0–50. Withdraw the cue through 150,
with matched sham and maintained-cue controls. Every other cell reads its own
endogenous F. G/N/R/E, local ligand production, turnover and conservative
exchange continue throughout. The receptor cue adds no ligand directly.

The 32 compartments remain on the declared periodic ring, with capacities
0.45/0.55, total capacity 16 and face conductance 0.165. There is no further
division, noise, 3D mechanics, changing contact graph or new zygote development.
See the [method](local_profile_challenge.md),
[original registration](local_profile_challenge_protocol.json) and
[source-only preflight](local_profile_challenge_preflight.json).

## Outcome definitions and complete results

Normalize g=G/2.202 and n=N/1.856. Strict N means n≥0.8 and g≤0.1;
strict G means g≥0.8 and n≤0.1. Coexpressing means both≥0.25; Other is the
complement. Read ten-unit means ending at elapsed 50, 100 and 150.

An effective switch requires the opposite strict band at 50 and both directed
G/N changes greater than 0.1 against matched sham. Recovery additionally
requires a sham that retains the source band at all three readouts, return to
the source band at both 100 and 150, and normalized G/N RMS distance from sham
at most 0.05 at both. Opposite persistence means the effectively switched
target retains the opposite strict band at both later windows.

| Preparation-level observation | Low cue: G→N | High cue: N→G |
|---|---:|---:|
| Eligible targets | 24/24 | 24/24 |
| Effective switch at 50 | 24/24 | 24/24 |
| Stable matched sham | 24/24 | 24/24 |
| Effective switch with stable sham | 24/24 | 24/24 |
| Original profile recovered at both later windows | **0/24** | **0/24** |
| Opposite strict band at both later windows | **24/24** | **16/24** |
| Coexpressing at both later windows | 0/24 | 2/24 |
| Other at both later windows | 0/24 | 6/24 |
| Mixed/unresolved, including coexpressing and Other | 0/24 | 8/24 |
| Maintained cue sustains its effective opposite response | 24/24 | 24/24 |

The table holds separately in both source clocks and both solvers; its primary
robust counts are intersections across the two source clocks. No selected
target-response flag or target-band decision disagrees across sources. There
are no ineffective cues or unstable target shams. All 24 is also the
effective-and-stable-sham conditional denominator in this particular assay.
Coexpressing and Other are subcategories of unresolved, not extra outcomes
to add to it.

The six high-withdrawal Other targets are close to the strict G threshold:
their final fine-source/Radau means have g=0.7908–0.8075 and n=0.1027–0.1182.
They are not six new identities. The two coexpressing profiles remain distinct
continuous intermediate responses. Final target RMS distances from sham are
0.8673–0.9302 after low withdrawal and 0.3418–0.9064 after high withdrawal,
well above 0.05. Thus absent recovery is not just a marginal band-label effect.

![Target G/N readout summaries](images/local-profile-challenge-targets.png)

Lines summarize the registered windows, not the complete sampled time series:
mean±SE across the same 24 preparations, separately for each source clock.
Full one-unit samples and adaptive accepted states remain saved.

## An intact population is not an unchanged chemical environment

The other cells are unforced but respond indirectly through endogenous ligand.
Across registered windows, withdrawal changes the two adjacent neighbors'
normalized G/N RMS by up to 0.3982/0.6400 for low/high cues; RMS across all 31
non-targets reaches 0.1018/0.1626. At the final window, non-target bands differ
from matched sham in 12/24 low-cue preparations and 15/24 high-cue preparations,
with at most one or three changed non-target cells, respectively. These counts
agree between source clocks. Continuous responses can occur without changing
a band. The ligand changes through altered secretion and exchange, despite
the absence of a direct ligand source in the intervention.

![Indirect chemical and endogenous ligand responses](images/local-profile-challenge-network.png)

This supports a persistent response to a temporary local instruction in a
communicating population. It does not separate intracellular reinforcement
from network support for the new state. The
[earlier global-cue experiment](formed_profile_challenge_assessment.md) used
different 16-cell shared-pool endpoints. Its population-wide coexpression and
the present local responses are not a matched causal test of cue localization.

## Target robustness does not establish all-cell selection robustness

Selected-target G/N means differ across source clocks by at most 0.005543.
However, nonselected cell 8 in preparation 11 retains different inherited
profiles between sources. This gives 15 cell-band disagreement entries across
three windows and five arms, with maximum all-cell G/N difference 0.944709.
The same common targets and all preparations were retained throughout.
Agreement of the selected responses therefore does not resolve that cell's
identity selection or establish pathwise convergence of the preceding noisy
formation process. The
[descriptive details](../archive/study-launches/2026-11-14-local-profile-challenge-accuracy/descriptive_details.json)
retain these differences and the intermediate profiles.

![Response flags and distances](images/local-profile-challenge-outcomes.png)

## Numerical failure, bounded confirmation and audit

The original 480-case battery completed in 99.51 s but failed its unchanged
normalized path limit: BDF/Radau maximum 2.227873e-6 exceeded 1e-6. Its 1,935
producer gates and 26,310 independent checks identify the same sole failure.
It occurs in both source clocks of preparation 18 under maintained high cue,
in unchallenged cell 0 during a delayed transition around elapsed 119. All
saved accepted/sample states are finite. The original remains failed and
immutable, with 519 inventoried files plus its manifest. See the
[preserved failure](../archive/study-launches/2026-11-14-local-profile-challenge/failure_assessment.json).

A [post-failure accuracy follow-up](local_profile_challenge_accuracy.md) and
[separate registration](local_profile_challenge_accuracy_protocol.json) repeat
all 480 physical cases with rtol=1e-11, atol=1e-13 instead of 1e-9, 1e-11.
No physical input, observation rule or acceptance limit changes. This avoids
selective replacement of the two offending pairs and does not retrospectively
pass the original study. Original preflight has 31 passing tests; confirmation
preflight has 23 passing tests, with overlapping coverage.

| Refined numerical check | Maximum | Fixed limit |
|---|---:|---:|
| BDF/Radau normalized path difference | 1.03468e-8 | 1e-6 |
| BDF/Radau normalized G/N-window difference | 5.29834e-10 | 1e-6 |
| Relative ligand-budget residual | 5.02484e-14 | 1e-9 |
| Physical-box violation | 0 | 1e-9 |
| Solver categorical disagreements | 0 | 0 |

All **1,935 producer gates, 28,986 independent checks and 1,935 reconstructed
numerical gates pass**. Refined production and summarization take 208.58 s on
four single-thread CPU workers. The independent reader repeats identically;
changing a robust recovery count in a temporary report is specifically rejected.
All 519 original files and its nine provenance pins remain verified.

Maximum old/new path difference is 2.230957e-6, reported rather than accepted
as small; maximum window difference is 3.29994e-8. No old/new band, response,
source-sensitivity or robust-intersection decision changes. Three original and
one refined SciPy BDF internal invalid-subtract warnings remain in the logs.
Their case-linked cause is unresolved; no nonfinite saved physical state or
failed refined accuracy gate is observed. The vectorized RHS and separately
requested analytic sparse Jacobian avoid repeated Jacobian work, and case
readers bound memory. No backend speedup factor is inferred from these two
different-accuracy runs.

See the [machine-readable assessment](../archive/study-launches/2026-11-14-local-profile-challenge-accuracy/assessment_metrics.json)
and [verification receipt](../archive/study-launches/2026-11-14-local-profile-challenge-accuracy/verification.json).
Data roots are data4 output/benchmarks/`local-profile-challenge-v1` (failed)
and `local-profile-challenge-accuracy-v1` (qualified), under the user-selected
`/mnt/data4/Documents/Python/embryogenesis-simulation/output`.

## Decision

Close this fixed challenge and its one numerical confirmation. The model can
form, transmit and sustain differing regulatory profiles, but the tested
effective local instruction rewrites those profiles rather than restoring the
original allocation after withdrawal. This does not demonstrate autonomous
identity or permanent loss of the original state. Do not extend the cue,
retarget cells or prolong this assay to obtain a preferred result. A claim
about localization would require matched local/global instructions on the same
32-cell sources; movement, further division and new developmental histories
remain separate tests.
