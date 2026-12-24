# Partial differentiation forms and persists; full resolution remains rare

Completed 13 November 2026. The registered `progenitor-formation-v1` study passes
**all 51 numerical checks and 688 independent reconstruction/provenance checks**.
Seventeen preflight tests and three additional synthetic readout tests pass.
Four-worker calculation, references and summary took **330.82 seconds**.
[Method](progenitor_formation.md), [fixed protocol](progenitor_formation_protocol.json).

## What the experiment establishes

Starting at the stable coexpressing progenitor, finite initial differences can
produce persistent N-dominant/coexpressing mixtures without ongoing noise.
Stronger tested expression fluctuations can additionally establish opposing N/G
profiles that remain after fluctuations stop. This occurs much more often with
shared ligand than with the two finite local-transport networks.

The result is **conditional formation and retention of regulatory profiles**.
It is not a demonstration of complete two-fate resolution, autonomous cell
identity, physiological noise, development from a zygote or experimental validity.
The model retains a stable coexpressing alternative; it does not reliably remove
that population as a completed two-lineage outcome would require.

## A fixed factorial comparison

All cells obey the same unchanged G/N/R/E equations, with full finite ligand
production, loss and exchange. There are no prescribed identities, receptor
biases, external reservoirs, fate locks, mechanics or divisions.

Cross initial spread alpha=0,0.25,0.75 with fluctuations off, Omega=300,100,
on a shared pool, ring and degree-six circulant. Local total exchange per cell
is matched. The initial G/N/R population means and initial ligand are identical.
No initial cell is in either strict N/G band. Noise ends at time 100; chemistry
and ligand continue without noise through 200. Amplitudes, seeds, kinetics,
readouts and stopping criteria were fixed before the full calculation.

There are **24 new random preparations paired across all 27 conditions**, at
two Brownian-coupled timesteps: 1,296 numerical trajectories plus 36 BDF/Radau
reference integrations. This is not 1,296 independent histories. No new
zygote-derived developmental history or biological sample is generated. The
noise scales and model time remain uncalibrated.

## Opposing profiles persist primarily with shared ligand and stronger noise

An opposing pattern has at least two cells in each strict N- and G-dominant
band, using ten-unit mean expression. A retained pattern is observed in the
same preparation at 100,150,200. This definition allows coexpressing cells;
it does not mean that every cell resolved into N or G.

Retained patterns, out of 24 preparations in each condition:

| Initial alpha | Fluctuations until 100 | Shared pool | Ring | Degree six |
|---:|---|---:|---:|---:|
| 0 | Off | 0 | 0 | 0 |
| 0 | Omega 300 | 0 | 0 | 0 |
| 0 | Omega 100 | **17** | 1 | 0 |
| 0.25 | Off | 0 | 0 | 0 |
| 0.25 | Omega 300 | 0 | 0 | 0 |
| 0.25 | Omega 100 | **19** | 2 | 0 |
| 0.75 | Off | 0 | 0 | 0 |
| 0.75 | Omega 300 | 0 | 0 | 0 |
| 0.75 | Omega 100 | **18** | 5 | 0 |

Every individual retained-pattern flag agrees between timesteps. All three
shared-pool/Omega100 conditions exceed the registered six-of-twenty-four effect
floor. The ring's 5/24 at alpha=0.75 falls just below it; this is not a claim of
zero patterning probability. Zero observed cases on degree six is likewise a
finite-cohort result. The figures show Wilson intervals for all conditions.

At alpha=0, shared versus ring gives a paired retained-pattern difference of
**0.6667 ±0.0983 SE**; shared versus degree six gives **0.7083 ±0.0948 SE**.
Both pass the fixed effect rule (absolute mean at least 0.25 and greater than
two paired SE). These are descriptive, registered effect decisions, not
multiple-comparison-adjusted hypothesis tests. The preparations are paired;
alpha arms, contexts and timestep copies are not extra independent samples.

The shared-pool final opposing-pattern counts at 200 are **20/24,19/24,21/24**
for alpha=0,0.25,0.75. Counts exceed retention in two arms because additional
opposing patterns appear during the noise-free chase. Such cases are delayed
formation from the prior noisy state, not patterns already established at 100.

![Opposing profile retention](images/progenitor-formation-patterns.png)

## Initial heterogeneity can differentiate profiles without producing both opposing bands

With fluctuations off, alpha=0 and 0.25 return to coexpression in all three
contexts. The larger alpha=0.75 perturbation yields N-dominant/coexpressing
mixtures in **24/24 preparations in each context** at 200:

| Context | Mean N-band fraction | Mean coactive fraction | N cells per preparation |
|---|---:|---:|---:|
| Shared pool | 24.5% | 75.5% | 2–6 |
| Ring | 21.4% | 78.6% | 1–5 |
| Degree six | 21.1% | 78.9% | 1–5 |

Thus a zero in the opposing-pattern table does not mean every cell stayed
identical. Finite initial disorder is sufficient for partial regulatory
symmetry breaking in this preparation. It is not evidence for a physiological
heterogeneity amplitude or for two fully specified lineages.

Matching initial gene means does not match nonlinear mean secretion. A saved-
initial-state diagnostic finds mean q(N) **0.686% higher** at alpha=0.25 and
**6.179% higher** at alpha=0.75 than in the uniform arm. This secretion response
is part of the imposed heterogeneity's coupled effect. The study does not
separate intrinsic basin selection from the resulting change in the ligand
source. Ongoing-noise effects similarly include induced mean/covariance changes
and the declared boundary projection, rather than pure variance at fixed signal.

## Coexpressing cells remain a substantial population

At alpha=0.75, Omega100, after the full noise-free chase:

| Context | N band | G band | Coactive | Other |
|---|---:|---:|---:|---:|
| Shared pool | 39.3% | 25.3% | **35.4%** | 0 |
| Ring | 42.7% | 2.9% | **51.3%** | 3.1% |
| Degree six | 36.5% | 0.3% | **63.3%** | 0 |

For the shared-pool/Omega100 arms, 8/24,8/24,5/24 preparations respectively meet
the stricter registered nearly-resolved criterion (at least twelve N/G-band
cells, with both bands represented) at 200. A post-outcome count finds only
**one alpha=0.75 preparation without coactive cells**, and none at the other two
amplitudes. That one preparation has the 8/8 N/G configuration. Do not describe
17–19 retained opposing patterns as 17–19 completely resolved two-fate tissues.

A failed strict G-band readout is not necessarily erasure of G bias. In the
ring's alpha=0.75/Omega100 arm, twelve final Other cells have mean normalized
(g,n)=(0.7940,0.1158), close to but outside the unchanged G cuts (g≥0.8,n≤0.1).
Other is a residual category, not a new fate. Continuous values remain essential.

![All final profile compositions](images/progenitor-formation-composition.png)

## Population persistence and individual-cell persistence are different

In the fixed illustrated alpha=0.75/Omega100 condition, the shared pool retains
all **147/147 N-band and 70/70 G-band cells** from the time-100 window in the
same band at 200. Other and coexpressing cells can resolve later. On the ring,
161/161 N-band but only 10/16 G-band cells keep their band; six G-band cells
become Other. The degree-six preparation has no G-band cells at 100.

These are descriptive cell counts across 24 preparations, not independent
replicates or evidence of autonomous identity. The same tissues continue in
their own signal environments after noise withdrawal. No opposing instruction,
recipient-environment transfer, functional response or division is tested.

![Cell transitions](images/progenitor-formation-transitions.png)

C denotes coactive. Colors show within-row transition fractions, numbers show
cell counts, and an empty row has no observed source cells. The figure condition
was fixed before full outcomes; all conditions' transition matrices are saved.

## Saved-state diagnostics link formation to the prior equilibrium map

These are **post-outcome descriptive checks**, separate from registered effects.
No new roots, parameters, fits or trajectories were added.

All 216 shared-pool endpoints (nine initial-spread/noise arms ×24 paired
preparations) match an already-computed stable state from the qualified
[state-map catalog](identity_state_map_assessment.md), allowing permutation of
equivalent cells. Maximum discrepancy is **2.35e-4**: the maximum component
error scaled by fixed production bounds, combined with ligand error scaled by
the progenitor ligand. Most noisy-arm median discrepancies are about 1e-5.
This is agreement with model-derived alternatives, not an independent biological
prediction or a proof of exhaustive basin coverage.

All shared-pool/Omega100 final ligand values remain within the prior
single-cell coexpressing-branch fold interval **0.057512–0.066281**. Coactive
cells remain in 24/24,24/24,23/24 preparations at the three amplitudes.
This is consistent with the population retaining access to the coexpressing
attractor. It is not proof that signal level alone determines the selected
state: the one fully resolved 8/8 preparation also lies inside this interval.

The useful mechanistic interpretation is **finite perturbations select among
coexisting stable states**. This differs from linear Turing amplification from
the reference progenitor, whose infinitesimal modes are stable. No unique fate
ratio, disappearance of the progenitor state or physiological trigger is derived.

## Numerical qualification and provenance

- All **51 fixed numerical checks pass**; the independent reader reconstructs
  their values/decisions. All **688 independent checks pass**, including parent
  and snapshot hashes, initial RNG/means, selected Brownian increments, sampled
  chemical/ligand updates, window averages, budgets, classifications, confidence
  intervals, cell transitions, paired effects and reference comparisons.
- The exact uniform/no-noise control remains unchanged. Initial gene means agree
  within 8.89e-16; no initial opposing-band cell is present. Shared ligand remains
  spatially uniform exactly, while all local exchanges are conservative.
- Maximum relative ligand-budget residual is **4.92e-13**; maximum transport-sum
  residual is **1.65e-17**. No gene chemistry or ligand source is frozen.
- Fine/coarse mean band fractions differ by at most **0.0026042** (one cell out
  of 384 in a condition); mean normalized G/N differs by at most **0.0009512**.
  Thirteen cell-band entries differ across all sampled readouts, but **no
  retained-preparation flag or registered effect decision differs**. This is
  readout qualification, not exact trajectory/onset-time convergence.
- The full deterministic subset agrees with BDF/Radau within **7.25e-6** in
  normalized raw endpoint components. BDF versus Radau differs by at most
  **6.43e-9**. The predetermined two-preparation subset is not an independent
  reference integration of every stochastic trajectory.
- Worst whole-run projection-hit fraction is **0.5424%** of component update
  opportunities. Maximum whole-run normalized correction rate is **2.204e-4**
  per model-time unit, below the declared limits. Gene activities may exceed
  their deterministic production bounds under the stochastic law; they are
  not capped. Projection statistics and their time normalization remain saved.
- Seventeen preflight tests pass, including complete short execution/independent
  audit and a deliberate summary-corruption check. Three supplementary synthetic
  tests show that population retention can coexist with individual switching,
  late formation is not retention, and a threshold disagreement stays visible.
- Unsaved all-step extrema/projection totals remain producer records checked by
  manufactured tests. The reader independently reconstructs saved updates,
  windows, budgets and reported science; it does not claim to recover every
  unsaved integration step from sparse recordings.

Final read-only audit repeat, file manifest and figure-copy verification are
recorded in `verification.json`. Code snapshots preserve repository-relative
paths. Scientific arrays/producer summaries are unchanged after the calculation.

Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-formation-v1`.

- Result SHA-256: `3705a9d1b0c2d5c67790299f9979f0cdad4e359acceb271594c2fb6c8db12005`.
- Independent audit SHA-256: `1f1a0684aee9f3f7861433809212d5a7e8a774137f6f6d4b0681d1301cc38314`.
- Receipts: `verification.json`, `manifest.json`, `assessment_metrics.json`.
- Sources: `embryo/progenitor_formation.py`, `benchmarks/stage_response/progenitor_formation*.py`.
- Tests: `tests/test_progenitor_formation.py`, `tests/test_progenitor_formation_readouts.py`, and the existing noise/snapshot suites.
- Python 3.12.10, NumPy 2.4.0, SciPy 1.16.3; four CPU workers, one BLAS/OpenMP thread each.

## Decision: close the fluctuation matrix; separate formation from maintenance

Do not increase noise or initial spread until a preferred fate ratio appears.
Do not proceed directly to division or promote strict-band retention to biological
identity. The bounded study establishes partial differentiation and exposes a
strong transport dependence, with an unresolved coexpressing population.

The next decision-relevant test is **one common-state transport crossover**:
take the newly formed shared-pool state at time 100 from the homogeneous-start,
Omega100 arm, retain all 24 preparations and their full G/N/R/E/F, and continue
without noise under shared, ring or degree-six transport. Include a shared
continuation sham. This changes only the post-formation transport context.
It distinguishes inability to form an opposing profile from inability to
maintain that same profile; the current whole-trajectory contrast cannot do so.
Report continuous G/N/R/E displacement and tracked cell profiles alongside
bands, because a G-biased profile can leave a strict band without disappearing.

Register that comparison separately before outcomes. Avoid another noise/source
sweep or a selected one-cell enclosure chain.

A subsequent identity challenge must then use genuinely opposing instructions,
withdrawal and continuous donor/context response measures before division.
The experimental observation map remains unresolved and late/reserved data
remain closed. No follow-up scientific job is launched by this assessment.

**Subsequent comparison:** the [common-donor crossover](progenitor_transport_crossover_assessment.md)
has since completed. It indicates changes in maintenance as well as formation,
but remains provisional because one coarse transient reference-path gate fails.
It does not change this formation study's qualified status.
