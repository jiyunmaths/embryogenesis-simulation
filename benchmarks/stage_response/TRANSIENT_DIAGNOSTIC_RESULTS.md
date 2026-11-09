# Saved-data diagnostic: a shared clock does not explain the whole mismatch

The completed diagnostic finds a **within-litter conflict in two of four early
litters on the saved parameter grid**. Letting each litter choose its own clock,
drug reception and mapping width does not make all four fit. The selected
trajectories also remain substantially transient: the explanation that G has
already reached its instantaneous equilibrium is too strong. This diagnostic
narrows the problem without identifying its biological cause.

No new integration, kinetic fitting or late-data access was performed. The
[protocol](TRANSIENT_DIAGNOSTIC.md) was pinned before analysis. This is an
exploratory explanation of early calibration failures, not an experimental
prediction or evidence about developmental histories.

## The mismatch persists within two litters

We recomputed each litter's fraction, treatment-effect and marker-correlation
constraints on all nine full-fit mapping grids (119,070 candidates per litter).
The original tolerances and rank screening were retained. Parameters chosen
using each litter's own outcomes are deliberately permissive diagnostic choices;
they have no held-out predictive standing.

| Early litter | Fraction-feasible candidates | Rank-feasible candidates | Joint-feasible candidates | Best joint score |
| --- | ---: | ---: | ---: | ---: |
| 032514_R4 | 22,193 | 18,090 | 0 | 1.5444 |
| 041114_R5 | 4,087 | 1,984 | 14 | 0.6929 |
| 051514_R3 | 3,435 | 34,080 | 0 | 1.0812 |
| 072814_R3P | 2,032 | 12,319 | 198 | 0.3092 |

Acceptance requires score <=1. All four litters can separately satisfy either
class of constraint somewhere on the grid; two cannot satisfy both at once.
Consequently none of these nested relaxations makes all four feasible:

1. One shared clock, reception and mapping.
2. Independent clocks, with shared reception and mapping.
3. Independent clocks and reception, with shared mapping.
4. Independent clocks, reception and mapping for each litter.

Thus another global-clock adjustment is not a sufficient explanation on the
sampled choices. The 051514_R3 minimum is only 8.1% above the normalized limit;
it must not be described as a large or continuous-parameter impossibility.
The 032514_R4 local minimum uses the lower reception boundary (0.0001).
Off-grid points and other observation maps remain untested. Local feasibility
uses the saved LSODA rank screen; these diagnostic local optima have not received
new three-solver trajectory qualification. Source experimental stages follow
the corrected Regime field, not the historical identifier suffix.

## The selected profiles are still transient

For each saved state we calculated the instantaneous G target

$$
q_i(t)=\frac{rF(t)}{1+N_i(t)^2},\qquad \delta_i(t)=G_i(t)-q_i(t).
$$

Here N and G are the model's NANOG-like and GATA6-like activities, F is the
shared dynamic ligand, and r is remaining drug reception (1 in controls).
The imposed relaxation time is tau_G=0.1. Since N and F also change,

$$
\dot\delta_i=-\frac{\delta_i}{\tau_G}-\dot q_i.
$$

An initial deviation decays exponentially only if the target is held fixed.
During the actual simulation, target motion supplies an additional contribution.
The exponential factor below is therefore the homogeneous initial-memory
multiplier, not the fraction of all remaining biological or model memory.

Across the full-fit endpoints:

- End times are 1.73–2.51 G relaxation times. The homogeneous multiplier is
  0.081–0.177, so an initial deviation is not completely erased.
- Maximum per-cell residuals are 0.00785–0.02663 after division by alpha=10.
  These can look small on the full activity scale. Relative to the actual
  within-embryo G range, RMS residuals are **0.086–0.889**: the lag is not
  uniformly negligible for ordering cells.
- Only **4 of 18** embryo/arm endpoints satisfy the descriptive nearly-inverse
  criterion rho<=-0.95. All 18 are rank qualified.
- Algebraically replacing G by q at the same N,F gives rho=-1 in all 18
  endpoints. This changes a litter-mean EPI fraction by as much as 10.80
  percentage points in controls and 4.55 points under treatment.

That replacement is a readout sensitivity calculation, **not** a simulated
fast-G limit: changing G dynamically would also change N and F. It establishes
that lag matters to these readouts, not that slower G would repair the data fit.

## The two observables favor different sampled times

We examined the 13 saved samples along each selected trajectory, with no
interpolation. The primary all-litter fit gives:

| Litter | Sampled times satisfying fraction/effect limits | Sampled times satisfying both rank limits |
| --- | --- | --- |
| 032514_R4 | 0.14429 | 0 through 0.04329 |
| 041114_R5 | None in saved window | 0.16738, 0.18830, 0.20922 |
| 051514_R3 | None in saved window | All 13 samples through 0.20778 |
| 072814_R3P | 0.15584, 0.17315, 0.19046 | 0.03463, 0.05195, 0.06926, 0.08658 |

Times are dimensionless model times. Ranges in the table mean saved samples,
not every continuous time between them. There is no joint-passing saved sample
for any litter on this selected full-fit path. For 032514_R4 and 072814_R3P,
rank agreement is lost before the fraction response becomes acceptable. For
051514_R3, rank agreement persists while the fraction response remains too
inaccurate; that case cannot be explained merely by loss of rank diversity.
The wider-grid results above and these selected time windows answer different
questions; neither should be substituted for the other.

The figure `timing_conflict.png` / `.svg` in the output folder displays these
error windows. All five selected fits were analyzed, with 1,170 saved
embryo/arm/time samples in total. These repeated samples are not independent
experimental units.

## Verification and next decision

Six targeted tests passed, covering nested feasibility, within-litter failure,
frozen-target relaxation, rank exclusion and sampled event brackets. The
analysis reproduced 270 source endpoint readouts across LSODA/Radau/BDF.
Maximum solver discrepancy in the scaled maximum residual was 7.56e-11,
below the declared 1e-7 gate. All 1,170 time samples passed the retained
three-solver rank gates. The independent review reconstructed nine full grids,
all 1,170 primary-solver profile samples, their time aggregation and feasibility
hierarchy, and verified 20 pinned inputs. It did not add numerical integrations.

Close the shared-clock explanation as a sufficient remedy on this grid. The
next useful intervention is a **controlled change in G response time**, retaining
the shared dynamic ligand, observation map, clock and reception at their frozen
full-fit values. Compare the present tau_G=0.1 with a prespecified tau_G=1,
which removes the imposed tenfold separation from the N timescale. Register
this as a mechanistic sensitivity test, not a new successful calibration;
measure both rank and fraction changes, including cases that worsen. Do not
refit all other coefficients to conceal the tradeoff. If improvement warrants
further calibration, it will still require independent kinetic/measurement
constraints and omitted-litter assessment before opening late outcomes.

The current result does not establish that tau_G is wrong in embryos. Common
ligand exposure, the concentration mapping, missing processes and uncalibrated
measurement noise remain alternative explanations. It also does not validate
biological identity, inheritance or tissue shape.

## Reproducibility

Runner: [transient_diagnostic.py](transient_diagnostic.py). Independent review:
[review_transient_diagnostic.py](review_transient_diagnostic.py).

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/transient-diagnostic-v1/`.
Contains `registration.json`, `result.json`, `review.json` and the timing figure.
Analysis runtime was 2.33 seconds, excluding independent review and plotting.

Result SHA256: `0b50f358df3b1a9e3f64d90d9b912cda6cd44cb3cc2b5cfb91a9482bda52543b`.
The completed source search and all its pins remain unchanged. No jobs remain
running for this diagnostic, and late outcomes remain unopened.
