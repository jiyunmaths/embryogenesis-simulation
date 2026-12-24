# Neighbor ligand can redirect developing marker profiles

In each of the three fresh histories, the same developing cell
could end up N-high or G-high depending on which neighbor ligand
history it received. The paired recipient intervention kept its
own t = 16.2 state, volume, secretion, uptake and total conductance.
The self replay used the native contact-weighted mean of neighbor
ligand. The crossed replay used that mean from the cell with the
same lineage suffix in the other first-cleavage lineage.

| Independent history | Direct N↔G reversals, zero cue | Positive weak cue | Reversed weak cue |
|---|---:|---:|---:|
| 1301 | 2 | 3 | 2 |
| 1302 | 3 | 4 | 3 |
| 1303 | 2 | 0 | 1 |

These are 20 direct reversals across 288 matched cell comparisons
in the zero and weak cue arms, split evenly between the two
directions. Four additional cells changed between intermediate
and a resolved profile. Each source signal came from its intact,
evolving network. The recipient responded dynamically, including
its own ligand production and uptake. The source neighbors gave
the same input history regardless of the recipient's response.

## What produces a mix of profiles within a lineage

| Intervention from t = 16.2 | Zero and weak cues, 9 conditions | Strong first-cleavage transfer, 6 conditions |
|---|---|---|
| Native exchange | Both lineages contained both profiles in all 9 | Each lineage had a single resolved profile in all 6 |
| Equal exchange across all pairs | Both lineages contained both profiles in all 9 | Same pure lineage assignments as native in all 6 |
| Crossed incoming signal replay | Both lineages contained both profiles in all 9 | Same pure lineage assignments as native in all 6 |
| Exchange removed | All 32 cells intermediate in all 9 | All 32 cells intermediate in all 6 |

Removing intercellular ligand exchange prevented the population
split by t = 24 even with cell-local secretion and uptake intact.
Spreading the same total conductance evenly across pairs preserved
the within-lineage mixture in the zero and weak cue conditions.
It changed 14 individual labels, including six direct N↔G
reversals, relative to native exchange. The comparison preserves
tissue-wide total conductance. The cells' individual conductance
sums can change.

In the strong-transfer conditions the receiving first lineage was
entirely N-high and the other entirely G-high at t = 24. Reversing
the first transfer reversed the full lineage map. Neither pooled
exchange nor the matched crossed input produced a within-lineage
mixture at that dose. Thus ligand exchange is required for formation
in this window, and the incoming history can select some individual
profiles. The tested context changes leave the strong-cue lineage
map intact.

## Numerical and interpretive scope

The 0.001875 and 0.0009375 chemistry steps gave identical labels
in all arms at t = 24. Native replay recovered all archived zero
and weak cue labels. The self replay matched the native markers
and ligand to within 1.69 × 10⁻¹² in log amount over the comparison
window. The worst ligand-budget residual in the full-tissue
branches was 7.11 × 10⁻¹⁴. The assay measures marker profiles during
formation on a shared moving geometry. The [switchback study](fresh_neighbor_signal_switchback_assessment.md)
follows those same cells and their daughters after native signaling
resumes.

[Protocol](fresh_neighbor_signal_formation_protocol.md) ·
[Per-cell and lineage results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-neighbor-signal-formation-v1/comparison.json)
