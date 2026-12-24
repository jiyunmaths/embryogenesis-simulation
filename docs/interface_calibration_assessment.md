# Interface-thickness calibration: a thinner interface restores the small-cell interior

Reviewed 7 November 2026 against the unchanged
[prospective protocol](interface_calibration.md). All **20 paths, ten timestep
pairs and four matched-spacing domain comparisons pass**. Production finished
at 13:53:20 UTC after 3,193.12 seconds, approximately 53 minutes. A fresh
read-only saved-data audit confirms the acceptance result, with no errors or
pending paths and all 310 registered hashes intact.

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/interface-thickness-20261107`.
These deterministic isolated cells are calibration preparations, not additional
developmental histories. No study inputs or numerical gates were changed.

![Phase interiors and residual dynamics across interface widths](figures/interface_calibration_20261107.png)

The plot shows grid-160 fine-clock paths. The shaded interval is the registered
late window, t=1.2–1.5. Force is the independent physical RHS, including mobility,
maximized across visible and carry-reconstructed representations.
[The plotting script and source manifest](../archive/study-reviews/2026-11-07-interface-calibration/figure.py)
retain input and exported-figure hashes.

## Main result

At target radius R=0.2, reducing interface width substantially improves both
the peak phase and the average phase inside the inner half-radius. The result
survives spatial and timestep checks while continuum planar surface energy and
leading interface kinetics remain controlled.

| Width epsilon | epsilon/R | Peak, grid 120 | Peak, grid 160 | Inner-half-radius mean, grid 160 | High-phase core / target volume, grid 160 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.085 | 0.425 | 0.76364 | 0.76451 | 0.70324 | 0 |
| 0.06375 | 0.31875 | 0.90916 | 0.91012 | 0.85134 | 0.00459 |
| 0.0425 | 0.2125 | 0.98820 | 0.98863 | 0.96412 | 0.21356 |

The high-phase core is voxel volume with phase>=0.9 divided by target occupancy
volume. It is an observation, not a prescribed intracellular compartment.
For comparison, the large R=0.4 reference at epsilon=0.085 has epsilon/R=0.2125,
peak 0.99002 and inner-half-radius mean 0.96678 on grid 160.

Thus the small cell with the thinner interface resembles the large-cell
reference at the same interface-to-radius ratio. This strengthens the
interface-to-cell-size explanation for the original interior deficit. It does
not qualify contacts, division or a full developmental trajectory at the
candidate width.

## Numerical and material controls

| Check | Largest observed value | Limit or interpretation |
| --- | ---: | --- |
| Paired-timestep effective field difference | 2.577e-5 | Below 0.01 |
| Paired relative volume difference | 6.404e-8 | Below 0.005 |
| Paired centroid difference / R | 1.261e-12 | Below 0.01 |
| Volume deviation during a path | 1.6864% | Below 5% |
| Boundary occupancy | 9.069e-10 | Below 1e-8 |
| Smallest equivalent radius / voxel width | 5.3270 | Above 4 |
| Clipping | Zero | Required |
| Matched-domain cropped field difference | 5.049e-7 | Below 0.01 |
| Matched-domain relative whole-volume difference | 8.781e-10 | Below 0.005 |

The domain controls retain equal voxel spacing and compare aligned central-half
crops without interpolation. Their maximum phase-peak difference is 1.73e-9;
only approximately 1.60e-12 of the old occupancy lies outside the smaller crop.
Domain truncation is negligible for these tested isolated preparations.

For every width, gamma*epsilon=mobility*epsilon=0.085, with

$$
\sigma=\gamma\epsilon\frac{\sqrt2}{6}=0.02003469213.
$$

The measured discrete planar energy differs from this continuum target by at
most 0.319%. The thin-interface error decreases from 0.319% to 0.180% on grid
refinement. These differences remain reported; matching the continuum formula
does not make a finite-grid energy exactly identical across widths.

## Volume deficit is consistent with finite compressibility

Small-cell volume deficits remain approximately 1.68% across all three widths;
the large reference remains approximately 0.837%. A thinner interface restores
the phase interior without eliminating the volume deficit.

This is consistent with the model's finite volume penalty. For a nearly
spherical interface, balancing leading capillary pressure with the volume
penalty gives

$$
K_V\frac{V_*-V}{V_*}\simeq\frac{2\sigma}{R_{\rm eff}},
\qquad
\frac{V_*-V}{V_*}\simeq\frac{2\sigma}{K_VR_{\rm eff}}.
$$

With K_V=12 and reconstructed endpoint radii, this predicts approximately
1.679% for the small cells and 0.83712% for the large cells, close to the
observations. This is a leading-order consistency check, not a proof that the
entire phase field has equilibrated. A finite volume penalty permits a physical
offset from its target; that offset should not automatically be classified as
a transport or timestep error.

## Equilibrium criterion remains unmet

No path passes the complete registered candidate-equilibrium screen. At the
thin-interface endpoints, the physical RHS is already below 1e-4: approximately
5.53e-5 on grid 120 and 4.66e-5 on grid 160, maximized over both field
representations. However, its maximum over the required full late window is
1.95e-4 and 1.75e-4, respectively. The earlier part of that window therefore
fails the criterion, despite very small late observable drift.

Do not replace the window criterion with an endpoint-only pass, extend this
completed study after seeing its result, or report a proven equilibrium.

## Consequence for the next calibration

Epsilon=0.0425 is a well-supported **candidate** for contact calibration, not a
new production default. A prospective contact assay can include a longer,
predeclared isolated control to assess the full late-window force criterion
alongside the supplied-contact preparations. Keep surface-energy, mobility,
resolution and volume-penalty conventions explicit when choosing interaction
coefficients; the isolated study cannot calibrate adhesion or repulsion.

Full ligand dynamics remains the policy for scientific chemical assays. No
fate, inheritance, sorting or body-axis claim follows from this isolated-cell
calibration, and no new simulation is launched by this assessment.
