# Stable alternatives exist; their formation still needs an explanation

Assessment of the registered `identity-state-map-v1` deterministic study,
13 November 2026. **Complete and qualified:** all 8 registered numerical
checks, 68 independent reconstruction/provenance checks and 394 separate
coverage/pairing checks pass after 29 focused tests. An identical scientific
replay repaired a source-archive filename collision. The failed first attempt
is retained; every scientific root file reproduces exactly. No equations,
parameter values, grids, seeds, stopping criteria or thresholds changed. [Method](identity_state_map.md),
[protocol](identity_state_map_protocol.json).

## What this resolves

The reference regulatory circuit can sustain distinct, self-consistent cell
profiles under endogenous ligand production. It does not require a changed
secretion coefficient or an imposed persistent external reservoir to do so.
However, a uniform coexpressing state is stable at those same coefficients.
The central missing explanation is **access to differentiated states from a
plausible progenitor**, rather than the nonexistence of differentiated states.

This separates existence, formation, maintenance and biological identity.
Stable mathematical profiles are not automatically distinct biological fates,
and the calculation does not show their developmental formation, functional
responses, autonomous memory, daughter inheritance or experimental validity.

## Single-cell states and actual folds

All kinetics remain those of the pinned four-variable comparator. Write
x=(G,N,R,E), with transcription-factor activities G/N, receptor activity R and
ERK activity E. Use fixed production bounds B_G=2.202 and B_N=1.856 to define
g=G/B_G and n=N/B_N. These are model coordinates, not calibrated fluorescence.

At imposed ligand F=0.06, the multistart calculation finds five physical roots:

| Profile | g | n | Full four-variable stability |
|---|---:|---:|---|
| N biased | 0.00147 | 0.99363 | Stable |
| Intermediate | 0.28766 | 0.87851 | Unstable |
| Coexpressing | 0.49765 | 0.75723 | Stable |
| Intermediate | 0.76811 | 0.26781 | Unstable |
| G biased | 0.85695 | 0.06665 | Stable |

The primary and refined seed grids agree on the discovered root set at all
158 declared ligand inputs. They find 294 roots across those inputs; this is a
finite numerical discovery procedure, not proof of exhaustive enumeration.

Four folds pass equilibrium, near-zero-eigenvalue and nondegeneracy checks:

| Branch termination | Ligand F | g at fold | n at fold |
|---|---:|---:|---:|
| Lower end of G-biased branch | 0.0533217456 | 0.76495 | 0.15267 |
| Lower end of coexpressing branch | 0.0575118201 | 0.36204 | 0.85593 |
| Upper end of coexpressing branch | 0.0662813505 | 0.75568 | 0.41710 |
| Upper end of N-biased branch | 0.1031557636 | 0.02688 | 0.95825 |

All 64 declared fold searches converge to these four verified candidates. The
folds delimit discovered branches; no additional fold search was added after
seeing the results.

**A band boundary is not a branch boundary.** The G-biased state exists down to
F≈0.053322, but at its fold it is outside the original strict G-dominant band
(g≥0.8 and n≤0.1). On the saved input grid, that branch first meets both strict
cuts between F=0.055 and 0.056. It can therefore remain a stable, strongly
G-biased state while being labelled Other. The earlier threshold scan's phrase
“G-dominant state down to 0.0533” must be read as G-biased branch retention,
not strict-band membership. The new fold calculation also replaces the coarse
review estimate of the coexpressing window, approximately 0.054–0.068.

## Endogenous ligand does not force a unique composition

In a common finite ligand pool, steady secretion must balance ligand loss:

$$
F^* = \frac{1}{k_F}\sum_j \frac{n_j}{16}\,q(N_j^*).
$$

Here n_j is the number of cells sharing profile j, q(N) is the unchanged
N-dependent production law, and k_F is ligand turnover. Every cell uses the
same intracellular equations. Candidate groups are a numerical representation;
there are no fate-specific parameters or prescribed target fractions.

The reference search finds stable states containing **only two opposing
profiles**, with the following N/G band counts out of sixteen cells:

**7/9, 8/8, 9/7, 10/6, 11/5, 12/4, 13/3 and 14/2.**

These are examples of self-consistent stable allocations, not predicted
frequencies, a regulated ratio, a basin-volume estimate or an exhaustive list.
The common ligand varies with composition; the 8/8 example has F≈0.0658633.
Thus balanced differentiated alternatives exist without changing reference
kinetics, but the equations do not select that balance uniquely.

Four declared sensitivity settings shift the discovered two-profile allocations:

| Coefficients relative to reference | Discovered stable strict N/G counts |
|---|---|
| Reference | 7/9 through 14/2 |
| Half secretion | 14/2, 15/1 |
| Double secretion | 4/12, 5/11, 6/10, 7/9 |
| Half ligand loss | 4/12, 5/11, 6/10, 7/9 |
| Double ligand loss | 14/2, 15/1 |

Secretion and loss are inherited author-code coefficients. The changes are
explicit theoretical perturbations, not fitted improvements or measured
uncertainty. Doubling secretion and halving loss give the same stationary
source/loss ratio; their full dynamics and timescales are not identical.

After merging identical profile groups and redundant group permutations, the
reference search contains 63 discovered stable configurations: one uniform and
62 with multiple profile groups. Many contain coexpressing/Other cells. This
configuration count is a search description, not 63 identities or histories.
All 65 shared-pool dynamic modes are included in stability, including modes
that split cells within a candidate group. Stability of group averages alone
would not justify these statements.

Mixture discovery is **not coverage-complete**: primary/refined seed panels
have different root discoveries in 6/30 reference cases, 14/30 half-source and
14/30 double-loss cases. The two other settings have no such disagreements.
There are also rejected seed solves (20,072 across the single-cell grids and
27,763 across mixture settings). Rejected seeds are retained as unresolved
search attempts, not treated as evidence that roots do not exist. Verified
root existence and stability survive these coverage limits; absence claims do not.

## Why this does not yet explain initiation

The endogenous uniform coexpressing equilibrium is

**F=0.0585457547, g=0.4361481, n=0.8085728.**

It is stable in the shared-pool population and on both local graphs tested:
a sixteen-cell ring and a degree-six circulant with matched total exchange.
Largest growth rates are −0.08948 (shared pool) and −0.09329 (both local graphs),
in inverse model-time units. Infinitesimal differences decay at this equilibrium.

This is a finite-population, full-ligand stability result. It excludes linear
amplification from this particular equilibrium at the reference coefficients;
it does not exclude finite perturbations, noise-driven escape, a transient
outside equilibrium, or development changing the parameters or contacts.
Starting from near-zero G/N, as in the earlier formation assay, is different
from starting at this poised coexpressing state.

A second discovered endogenous uniform root is N biased
(F=0.09947768, g=0.05431, n=0.92447) and unstable. Its spatially uniform mode
already grows (+0.01066), so its instability is **not evidence of diffusion
creating an instability from a stable uniform kinetic state**. The statement
that the coexpressing progenitor is stable must not be generalized to every
uniform root or interpreted as ruling out all patterning mechanisms.

![State map](images/identity-state-map.png)

Panels A/B show saved fixed-input roots, stable/unstable branches and verified
folds. Panel C describes band fractions in discovered stable reference mixtures,
not biological lineage proportions. Panel D compares roots nearest the actual
native/restored endpoints; connecting lines are matched conditions, not trajectories.

![Uniform initiation spectra](images/identity-uniform-modes.png)

## The saved native/restored tissues are near stable network equilibria

All **384 endpoint calculations** have valid nearby roots: 24 reused paired
preparations × two inherited noise-scale labels × two contact contexts × two
branches × two parent timesteps. These are computational conditions, **not 384
independent histories**. No new developmental history is generated.

Each full root includes intracellular variables and finite ligand compartments
on its exact alive-cell graph. Every endpoint root is linearly stable. Maximum
normalized movement from a saved endpoint is 0.003329, below the registered
0.05 locality limit. Primary root residuals are at most 1.12e-15; bounded
least-squares roots agree within 1.54e-10. Maximum real eigenvalues across the
endpoint roots range from −0.12753 to −0.08121. The two parent timestep versions
converge to the same corresponding roots within 1.92e-15.

At the refined parent timestep, native/restored stable roots are separated by
at least 0.05 in normalized G/N somewhere on the same labelled graph in:

| Inherited scale label | Enclosed context | One-sided context |
|---|---:|---:|
| 300 | 15/24 | 0/24 |
| 100 | 14/24 | 1/24 |

The other matched conditions converge to the same root. All counts repeat at
the other timestep. The preparations are reused across this table; do not pool
these columns as independent histories. Different graph relabelings are not
counted as independent identities.

This qualifies the parent study's “candidate coexisting states” as **numerically
verified locally stable equilibria of the same coupled network equations**.
They are not merely slow finite-time remnants. It still does not establish
that a cell can maintain its profile without surrounding ligand supply, that
those states arise naturally in embryos, or that the observed alternatives
have distinct reproducible biological functions.

## Numerical qualification and provenance

The qualified calculation took **354.98 seconds (5.9 minutes)** on four CPU
workers, with BLAS/OpenMP threads limited to one per worker. Exact equilibrium
reduction avoids long integrations; full dynamics still determine stability.
The first attempt took 353.88 seconds. These are two executions of the same
deterministic study, not independent replicates. Python 3.12.10, NumPy 2.4.0
and SciPy 1.16.3 were used.

All 8 registered numerical checks pass. The independent reader imports no
producer model or analysis; it reconstructs physical rates, finite-difference
spectra, all shared-pool mode multiplicities, fold diagnostics, classifications,
parent contact maps and hashes. All **68 checks pass**, as does a read-only
audit repeat. Maximum independently reconstructed normalized residual is
2.18e-11 (including the reference endpoint solver); maximum matched eigenvalue
difference is 1.04e-9. Physical violations, classification disagreements and
mode-count errors are zero. Manufactured tests separately check analytical
Jacobian entries against finite differences.

A separate saved-state reader verifies all declared inputs/cases/endpoints,
coverage reports, canonical group merging, 192 native/restored pairs and 192
timestep correspondences: **394 checks pass**. Canonicalization and provenance
repair tests are included in the **29 passing targeted tests**. Both final
figures were visually inspected and copied unchanged into docs. All **28
manifested files** and live/snapshot/parent hashes match.

The initial attempt passes its numerical checks and 65/66 independent checks;
only its archived model-source check fails. Two files shared a basename, so
the runner overwrote one source snapshot. The repair preserves repository-
relative paths and adds a collision test. It changes no scientific code. The
registration, single-cell, mixture, fold and endpoint files, and all scientific
summary fields are **exactly identical** in the replay. Original result and
failed audit receipts remain intact; both attempts have terminal status.

Qualified output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-state-map-v1-provenance-recovery`.

- Result SHA-256: `75c32b43fcb3919d77050da90c0e6139838cbcdb665a7a6a076d08661b72d3b5`.
- Independent audit SHA-256: `cf7c87644a0ffd1cec5df5576e74eb062ac5559a525ee45d9b4a1c06be93f739`.
- Receipts: `assessment_metrics.json`, `replay_comparison.json`, `verification.json`, `manifest.json`.
- Numerical model: `embryo/identity_state_map.py`.
- Producer/readers: `benchmarks/stage_response/identity_state_map*.py`.

To reproduce on a fresh output path, run the producer with the registered
protocol, then the independent audit and saved-state reader:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m benchmarks.stage_response.identity_state_map --protocol docs/identity_state_map_protocol.json --output /new/output/path
OPENBLAS_NUM_THREADS=1 python -m benchmarks.stage_response.identity_state_map_audit /new/output/path
OPENBLAS_NUM_THREADS=1 python -m benchmarks.stage_response.identity_state_map_verify /new/output/path
```

The source snapshots retain repository-relative module paths. Exact replay
was verified in this environment; it is not a cross-version bitwise guarantee.

## Next scientific decision

Close the enclosure/source-intervention matrix. Do not tune source coefficients
merely to obtain a preferred fraction or promote this state map to a developmental
result. Before division, the next useful comparison is **formation from a
coexpressing progenitor**, separating finite initial heterogeneity, ongoing
fluctuations and the shared/local signal environment at fixed kinetics. A matched
uniform-mean control is needed if the perturbation changes mean expression.
Declare amplitudes, seeds, observation windows and stopping criteria before
running; quantify continuous G/N profiles as well as bands.

Only after a formation mechanism is interpretable should one bounded battery
ask whether those emergent profiles persist, respond reproducibly to a genuinely
opposing cue, and recover after cue removal or adopt the new environment. Growth
and unequal daughter partitioning follow that gate. The experimental observation
map remains unresolved; late/reserved data remain closed. No new formation,
noise, division or mechanics study is launched by this state-map assessment.

## Completed formation follow-up

The separately registered [progenitor study](progenitor_formation_assessment.md)
now tests formation at unchanged kinetics. Finite initial heterogeneity produces
N/coactive mixtures; stronger tested noise with shared ligand produces retained
opposing profiles, while coexpression remains substantial. Saved shared endpoints
match the already-computed stable-state catalog. This strengthens the basin-
selection interpretation without establishing complete lineage resolution or
autonomous identity. The next common-state transport test is described there.
