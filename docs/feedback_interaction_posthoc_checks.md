# Feedback-by-division interaction: exploratory post hoc checks

**Status: exploratory and unregistered.** These checks were written after the
results were known and only reuse saved data. They add no simulation, no
history and no accepted claim, and they use no numerical acceptance gate. The
registered results stand: [history 1202](division_feedback_assessment.md),
[history 1203](division_feedback_history1203_assessment.md) and the
[endpoint decomposition](contact_organization_decomposition_assessment.md).

**Main observation.** At these endpoints, material feedback mainly changes how
much neighbouring cells touch. It moves cells very little, and it does not
change class allocation, which can already be predicted before the wave begins.

[Scripts, logs and input hashes](../archive/study-reviews/2026-11-06-feedback-interaction-posthoc/manifest.json).

## Scope and terms

J is the registered interaction: the wave-minus-no-division change in
sister-excluded family Moran's I with feedback ON, minus the same change with
feedback OFF. Unless stated otherwise, values use the fine timestep at t=24.

"Same class" and "opposite class" use N above or below N\*=4.2252 at t=24. This
reproduces the registered allocations: 16/16 and 32/32 N-high/G-high in history
1203, and 15/17 and 30/34 in history 1202.

## Cross-check of the registered decomposition

These scripts were written before the registered decomposition appeared in the
repository and share no code with it. They agree at every printed digit, so
this note does not restate that result. The sections below cover questions it
leaves open.

| Interaction component, fine timestep | History 1202 | History 1203 |
| --- | ---: | ---: |
| Contact weights, this note | +0.07942 | +0.06019 |
| Contact weights, registered | +0.07942346 | +0.06019103 |
| Family chemical values, this note | -0.00021 | -0.00037 |
| Family chemical values, registered | -0.00020601 | -0.00036552 |

## Response on existing neighbours

Each row compares ON with OFF on cell-level edges present in both graphs. Since
g=A/d, conductance splits into an area part and a distance part. Most of the
change is area. Medians of the parts need not sum exactly.

| ON relative to OFF | 1202 wave | 1203 wave | 1202 no division | 1203 no division |
| --- | ---: | ---: | ---: | ---: |
| Median conductance, same class | +6.1% | +7.5% | +4.8% | +5.8% |
| Median conductance, opposite class | -5.1% | -6.2% | -4.2% | -4.8% |
| Median area, same class | +5.5% | +6.6% | +4.5% | +5.4% |
| Median area, opposite class | -4.8% | -5.4% | -4.1% | -4.6% |
| Median centre distance, same class | -0.32% | -0.54% | -0.13% | -0.25% |
| Median centre distance, opposite class | +0.36% | +0.70% | +0.07% | +0.23% |
| Median centre shift, % of a diameter | 1.0 | 1.4 | 0.4 | 0.5 |
| Largest centre shift, % of a diameter | 8.7 | 7.7 | 0.9 | 1.7 |
| Cell edges: shared / ON only / OFF only | 375/2/30 | 351/7/16 | 118/5/0 | 110/0/3 |

The cell-level edge changes are larger than the family-level counts in the
registered decomposition, as that document anticipates. These edges depend on
the source contact cutoff, so they are not proof of neighbour exchange.

## Neighbour classes

This is the same-class share among each cell's six nearest non-family cells, by
centre distance. It uses no conductance. The label-shuffled expectation is
about 0.485.

| History | No division, ON / OFF | Wave, ON / OFF | Label-shuffle p for ON, no division / wave |
| --- | ---: | ---: | ---: |
| 1202 | 0.479 / 0.479 | 0.495 / 0.490 | 0.543 / 0.407 |
| 1203 | 0.615 / 0.615 | 0.648 / 0.646 | 0.009 / 0.002 |

Withdrawal barely changes this measure. History 1203 has same-class clustering
and history 1202 does not, whichever feedback state is used.

## Branches run from the zygote

These endpoints compare control (no feedback) and material (feedback) branches
with 32 cells at t=24, using cell-level Moran's I without sister exclusion.

| History | Moran's I, control | Moran's I, material | Shift | Six-neighbour share, both | Class agreement |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1201 | +0.059 | +0.120 | +0.061 | 0.474 | 32/32 |
| 1202 | +0.011 | +0.069 | +0.058 | 0.479 | 32/32 |
| 1203 | +0.197 | +0.260 | +0.063 | 0.615 | 32/32 |

Median centre differences are 0.002–0.003 box units, against a diameter of about
0.505. History 1203's clustering is therefore present without feedback.

These branches are not long exposures to strong feedback. At t=16.2, N spans
about 3.3–5.6 in history 1203, so the response r=tanh(log(N/N\*)) stays within
about ±0.27. Feedback only becomes strong once the classes resolve.

## J under other contact weights

| Contact weight | History 1202 | History 1203 |
| --- | ---: | ---: |
| Registered conductance | +0.0792 | +0.0598 |
| Sharp voxel partition, area/distance, phi≥0.2 | +0.0756 | +0.0572 |
| Conductance, pairs within 1.3 diameters | +0.1041 | +0.1361 |
| Conductance, pairs beyond 1.3 diameters | +0.0503 | -0.0514 |
| Conductance edge present or absent | -0.0290 | +0.0093 |
| Positions only, inverse-square kernel | +0.0138 | +0.0131 |
| Positions only, Gaussian kernel | +0.0275 | +0.0274 |
| Positions only, within 1.5 diameters | +0.0414 | +0.0283 |
| Positions only, within 1.3 diameters | +0.0418 | +0.1673 |

The sign and size survive a contact graph rebuilt from the saved fields, so J
is not specific to the conductance formula. The sign does depend on weighting by
contact amount. Position-only weights give a smaller positive J with smooth
kernels, so a small position contribution cannot be excluded. Hard cutoffs are
unstable. The sharp partition at phi≥0.35 keeps only 11–20 cell edges in each
arm, so it is not used here.

Leaving out any one family keeps J within 0.0597–0.0875 in history 1202 and
0.0551–0.0661 in history 1203.

At these endpoints, peak phi has a median of 0.887–0.888 at 32 cells and
0.725–0.729 at 64 cells. No edge reaches an interface crest, the maximum of
min(phi_i, phi_j), of 0.4 in any arm; a sharp complementary interface would give
0.5. The sharp partition gives a mean of 2.9–3.3 contacts per cell.

## Allocation before the wave

Feedback is withdrawn at the t=16.2 entry, and the first division is due at
t=16.5.

- Entry log N ranks cells by their t=24 class with AUC 1.0000 in all eight arms.
- 0 of 64 wave daughters differ in class from the no-division cell at the same
  address, with feedback ON or OFF.
- Every family has two daughters of the same class.
- Between the classes, the entry log N gap is 0.0033 in history 1202 (1.4242 to
  1.4275) and 0.0629 in history 1203 (1.3558 to 1.4187).

The registered thresholds call these cells intermediate at entry, which remains
correct. However, surviving withdrawal cannot show whether feedback is needed
for allocation, because the outcome is already predictable when feedback is
withdrawn. The branches run from the zygote are more informative on that
question, subject to the limit stated in that section.

## J over time

| Time | 1202 ON wave | 1202 OFF wave | 1202 J | 1203 ON wave | 1203 OFF wave | 1203 J |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 18.60 | -0.063 | -0.073 | -0.0020 | -0.152 | -0.169 | -0.0043 |
| 19.80 | +0.210 | +0.182 | -0.0001 | +0.113 | +0.073 | -0.0029 |
| 20.40 | +0.223 | +0.165 | +0.0227 | +0.159 | +0.105 | +0.0033 |
| 21.60 | +0.158 | +0.064 | +0.0462 | +0.184 | +0.096 | +0.0248 |
| 22.80 | +0.118 | -0.005 | +0.0672 | +0.212 | +0.097 | +0.0454 |
| 24.00 | +0.083 | -0.058 | +0.0792 | +0.232 | +0.096 | +0.0598 |

J stays small until about t=20. It is positive at every record after t=20.7 and
still rising at t=24, so the endpoint value is not a steady state. The same
positive J arises differently: both wave arms fall in history 1202, while the ON
arm rises and the OFF arm stays flat in history 1203.

## Label-shuffling context

Shuffling N across the 32 families, with weights fixed, gives a null SD for J of
0.0208 in history 1202 and 0.0176 in history 1203. Observed J is at z=3.82 and
3.40, with no exceedance in 20,000 shuffles. This is weak support for
organization, because the adhesion law ties weights directly to N.

Of the eight arm values, only history 1203 ON wave stands out from its own null
(p=0.013, before any multiple-comparison correction). History 1202 ON wave has
p=0.149. The two ON no-division baselines differ by 0.230, which exceeds J.

## Flat-interface energetics

This solves a flat two-cell interface at the mean t=24 coefficients:
A_NN≈4.58, A_GG≈5.40, A_NG≈3.10, gamma_N≈1.16 and gamma_G=0.75. Here alpha is the
pair energy divided by the two free-interface energies. It is an idealized
calculation with no curvature, compression or volume constraint.

| Pair | alpha | Overlap W, relative to feedback off | Gap between phi=0.5 contours |
| --- | ---: | ---: | ---: |
| Feedback off, A=4 | 0.99969 | 1.000 | 0.242 |
| N-high / N-high | 0.99943 | 1.249 | 0.218 |
| G-high / G-high | 0.99795 | 1.554 | 0.194 |
| N-high / G-high | 0.99995 | 0.548 | 0.294 |

The adhesion sorting drive, sigma_NG-(sigma_NN+sigma_GG)/2, is 0.21% of one free
interface energy. Tension alone contributes 0.00%. Meanwhile overlap W, the
quantity conductance is built from, changes by -45% to +55%. This suggests why
the contact readout can respond strongly while sorting does not occur. It does
not test that explanation. The overlap changes greatly exceed the measured
median changes in tissue, so only the direction carries over.

The earlier mature comparison used c_A=0.9. Its most extreme coefficients, A=7.6
for a same-sign pair and A=0.4 for an opposite-sign pair at r=±1, give alpha of
0.99431 and 0.99999. The corresponding difference is 1.1% of one free interface
energy. That negative sorting result may therefore share this limit.

## Limits

- All checks are post hoc, with uncorrected comparisons and no pre-set stopping
  rule. Numbers are descriptive.
- Histories remain the replication unit: two for the wave comparison and three
  for the zygote branches. Families, cells and edges are nested.
- Tension and adhesion were withdrawn together, so the tissue data do not
  separate them. The flat-interface split is only a calculation.
- Nothing here varies interface width, grid spacing or the feedback coefficients,
  so sensitivity of J to those choices remains unknown.
- The explanation offered, a local contact response to the adhesion law, is a
  hypothesis. It has not been tested by a dynamical intervention.
- Only the fine timestep is used, except in the label-shuffle log, which reports
  both. Prior individual-cell exclusions still apply.
- These results do not establish sorting, its absence under other parameters,
  biological identity or agreement with experiments.

## Reproduce

CPU only; about two minutes once files are cached. Each log is written by the
script of the same name.

```bash
cd archive/study-reviews/2026-11-06-feedback-interaction-posthoc
```

```bash
for s in label_nulls edge_response time_course planar_energetics zygote_controls sharp_contacts; do nice -n 19 python3 $s.py > $s.log 2>&1; done
```

```bash
nice -n 19 python3 make_manifest.py
```

Inputs are read from `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies`.
`manifest.json` pins all 36 inputs and the local scripts and logs.
