# Cell number changes formation frequency and population composition

11 November 2026. Protocol: `formation-cell-number-v1`.

**The transport-context difference survives changing cell number from 8 to 32.**
At a weak 3% random reception cue, shared transport forms opposing G/N profiles
in 11/12, 12/12 and 12/12 preparations, versus local transport in 1/12, 2/12 and
6/12. The higher local formation frequency at 32 cells mostly measures the
appearance of one different cell: every formed weak-cue local preparation has
exactly one N-dominant cell. Formation frequency must therefore be read alongside
the continuous profiles and population composition.

**Interpretation updated after the evening review:** a
[saved-data gain-to-state diagnostic](formation_gain_assessment.md) predicts
101/120 shared-pool population counts exactly with the review's approximate
-2.5% gain cut. At 3%, it predicts the observed n8/n16 fractions exactly and
20.05% versus the observed 19.79% at n32. Thus the roughly similar composition
is largely explained by the cue tail, without invoking proportion restoration.
This is post-hoc explanatory agreement, not an independently validated universal
threshold. The next experiment is now the [matched cue-timing test](cue_timing.md),
not the withdrawal-only removal assay suggested at the original assessment.

The [registered method](formation_size.md) and
[protocol](formation_size_protocol.json) fix kinetics, cue generation, windows,
readouts and numerical limits. This study is complete and numerically qualified.

## What was actually compared

Three fixed populations, n=8,16,32, share twelve nested PCG64 random seed families
11001–11012 at nominal Gaussian amplitudes 3% and 10%. Reception gains are
centered separately at each size so their mean remains one. Exactly the same
gains are paired across local/shared transport and BDF/Radau at a given size.
No future cell state is assigned. The finite external heterogeneity is imposed
on 0–10, then withdrawn through 100; formation requires opposing normalized G/N
ranges above 0.001 throughout 80–100. This is finite-cue-triggered formation,
not spontaneous differentiation from an exactly symmetric deterministic state.

Both contexts retain full evolving ligand dynamics. Each cell has capacity one;
the local ring has degree two and conductance 0.0825, while shared pool capacity
is n. This changes the population/domain size, not a fixed-volume spatial grid.
There is no growth, division, moving geometry or 3D shape test in this matrix.

All 300 represented trajectories / 600 segments are evaluated. Only n8/n32 are
new: 200 trajectories / 400 segments. The other 100 trajectories / 200 segments
are hash-verified references to the qualified n16 subset, with no solver override
among these selected conditions. Two single-thread workers complete integration
and producer summarization in 1,019.79 seconds (about 17 minutes).

The replication unit is a **random preparation**, with twelve paired seed families.
Cells and numerical methods are nested. The known n16 outcomes helped select the
two amplitudes; n8/n32 outcomes were unopened at registration. This is not a new
independent developmental cohort or an experimental embryo-size comparison.

## Numerical acceptance and artifact review

All **4,524 numerical gates** and **24,128 independent saved-array checks** pass.
The **103 focused preflight tests** passed before launch; no code changed or
additional integration was needed during this review. Independent analysis
reconstructs each trajectory's bounds, ligand budget, exact fork, cues, formation,
activity-band counts, seed-level summaries and paired size effects. BDF and Radau
agree on every formation and final/late activity-band classification.

| Population | Maximum normalized BDF–Radau path difference | Maximum positive-log difference | Maximum relative ligand-budget residual |
|---:|---:|---:|---:|
| 8 | 1.69e-9 | 1.76e-8 | 6.73e-15 |
| 16 (reused) | 3.60e-8 | 3.98e-7 | 7.75e-15 |
| 32 | 9.25e-9 | 1.05e-7 | 9.52e-15 |

The corresponding limits are 1e-7, 1e-5 and 1e-9. All twelve zero-cue controls
(three sizes, two transports, two methods) remain uniform and unformed.
All primary random trajectories retain their descriptive activity bands
throughout 80–100. This supports the finite late-window readout, not infinite-time
attractor stability.

This review rechecks all **1,273 manifest-listed artifacts**, source and parent
hashes, completion receipts, and the saved numerical/audit status. The automatic
finalizer verified all 300 preparation CSV rows and 5,600 per-cell rows. Both
scientific figures were visually inspected here and copied unchanged into
`docs/images`. The immutable output verification predates this visual review
and still correctly records `plot_visually_inspected=false` at finalization.

## Formation and descriptive composition

BDF is primary; Radau reproduces all classifications. Composition averages every
preparation in the condition, including unformed preparations. N-dominant,
G-dominant, coactive and other are fixed model-activity regions, not inferred
biological lineages or calibrated fluorescence classes.

| Cells | Cue | Context | Formed / 12 | N-dominant % | G-dominant % | Coactive % | Other % |
|---:|---:|---|---:|---:|---:|---:|---:|
| 8 | 3% | Local ring | 1/12 | 1.042 | 0.000 | 98.958 | 0.000 |
| 8 | 3% | Shared pool | 11/12 | 16.667 | 0.000 | 83.333 | 0.000 |
| 8 | 10% | Local ring | 11/12 | 20.833 | 0.000 | 79.167 | 0.000 |
| 8 | 10% | Shared pool | 12/12 | 32.292 | 6.250 | 61.458 | 0.000 |
| 16 | 3% | Local ring | 2/12 | 1.042 | 0.000 | 98.958 | 0.000 |
| 16 | 3% | Shared pool | 12/12 | 18.750 | 0.000 | 81.250 | 0.000 |
| 16 | 10% | Local ring | 12/12 | 26.042 | 0.000 | 73.958 | 0.000 |
| 16 | 10% | Shared pool | 12/12 | 33.854 | 5.729 | 60.417 | 0.000 |
| 32 | 3% | Local ring | 6/12 | 1.562 | 0.000 | 98.438 | 0.000 |
| 32 | 3% | Shared pool | 12/12 | 19.792 | 0.000 | 80.208 | 0.000 |
| 32 | 10% | Local ring | 12/12 | 27.865 | 0.260 | 71.875 | 0.000 |
| 32 | 10% | Shared pool | 12/12 | 38.542 | 1.823 | 59.635 | 0.000 |


![Formation and population composition across sizes](images/formation-size-summary.png)

## Scientific assessment

1. **Shared transport supports weak-cue formation more often at every tested size.**
   In paired preparations at 3%, there are respectively 10, 10 and 6 shared-only
   formation outcomes at n8, n16 and n32, and no local-only outcomes. This extends
   the qualitative n16 transport comparison across a fourfold population range
   without kinetic retuning. It does not establish the same difference on a
   deforming embryonic contact network or under an extracellular transport law.

2. **More frequent local formation does not mean a larger differentiated fraction.**
   At 3%, the formed local preparations contain exactly one N-dominant cell:
   1/8, 1/16 or 1/32 of that preparation. Averaging all preparations gives only
   1.04%, 1.04% and 1.56% N-dominant cells. The remaining cells are coactive.
   Four additional paired families form locally at n32 compared with n16,
   with none changing in the opposite direction. Larger populations also change
   cue extremes, discrete fractions and the local graph; this study does not
   identify which component causes the increase. A max–min range criterion can
   count a single outlying cell as formation, which is why the population
   distribution must accompany the binary result.

3. **A shared-pool minority is approximately similar across sizes at the weak cue,
   but a regulated proportion has not been demonstrated.** Mean N-dominant
   fractions are 16.67%, 18.75% and 19.79%; the rest are coactive. The paired
   mean difference relative to n16 is -2.08 percentage points at n8 and +1.04
   points at n32. No statistical equivalence gate was registered, and these
   twelve families do not prove an invariant set point. In particular, no
   selective removal/addition and restoration experiment has been performed.

4. **Formation and composition respond differently to the stronger cue.**
   At 10%, shared formation is 12/12 at every size and local formation is
   11/12, 12/12 and 12/12. Yet shared N-dominant fractions rise from 32.29% to
   33.85% to 38.54%, and G-dominant fractions are 6.25%, 5.73% and 1.82%.
   The coactive majority remains 61.46%, 60.42% and 59.64%. Individual strong-cue
   draws can yield very different mixtures: one n8 and one n16 shared draw
   contain no coactive cells. Similar formation frequencies therefore cannot
   be interpreted as identical population outcomes or two balanced mature fates.

The Wilson 95% interval for 12/12 is 75.75–100%; for 11/12 it is 64.61–98.51%.
Local 3% intervals are 1.49–35.39%, 4.70–44.80% and 25.38–74.62% at n8,16,32.
Report the observed counts and paired effects rather than treating solver
agreement or the cell count as a larger independent sample.

![All continuous endpoint G/N profiles](images/formation-size-GN.png)

## Limits and next decision

This qualifies a theoretical cell-number comparison of finite-cue-triggered
regulatory differences with evolving ligand. It does **not** validate
cell-autonomous identity, lineage allocation, a continuum limit, growth/inheritance,
proportion restoration or shape symmetry breaking. The mostly coactive population
is central to the result; reducing it to two mature identities would misstate the
model. Mean centering changes the noise variance by the declared factor 1-1/n,
and nested raw prefixes need not produce identical centered gains across sizes.

**Original recommendation, superseded after the evening review and saved-data
diagnostic:** composition perturbation and recovery, initially in
the shared-pool 3% endpoints: selectively remove N-dominant versus coactive cells,
with a matched removal control and an untouched continuation, retain full ligand
dynamics and fixed kinetics, and ask whether surviving cells change state toward
the original mixture or retain the altered one. The design must specify changed
pool capacity, ligand amount bookkeeping, selection/tie rules, a fixed observation
window and a discrete-count-aware recovery criterion before opening outcomes.
Such a test can distinguish active restoration from a mixture selected during
initial formation. This original withdrawal-only recommendation was not launched. The current
next step is matched cue timing; persistent-cue removal remains a later candidate. Growing graphs and
division remain separate later steps.

## Saved evidence

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/formation-cell-number-v1`.

- `result.json`, the three `n*/result.json` files and `independent_audit.json`
  contain every classification, gate, continuous endpoint and paired contrast.
- `preparations.csv` and `cell_profiles.csv` expose all per-preparation and per-cell
  values; `source/`, `registration.json` and `artifact_manifest.json` preserve
  configuration, source and reuse provenance.
- Root result SHA-256:
  `d7f0da8557d8ceb2da799ef31f8c47049a4b0e72bd46d96aef83f06ccb8442fc`.
- Independent audit SHA-256:
  `6330c3622940a851c6109626d43c30f0fdd76f27741ec5ed6a65ddbba2f6c24f`.

No simulation files, producer sources, acceptance limits or saved receipts were
modified by this review. No follow-up simulation was launched.
