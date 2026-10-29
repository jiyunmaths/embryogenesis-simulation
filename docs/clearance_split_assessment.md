# Extracellular loss versus cell uptake: completed split test

**The model now distinguishes ligand degradation in extracellular space from
uptake associated with living cells. Their relative contribution is not identified
by intact frozen-tissue behavior.** Intermediate splits substantially restrict
the recoveries obtained in the uptake-only limit. The split remains an explicit
model uncertainty; it has not been fitted to embryo data.

## What changed

The [model and experimental evidence](extracellular_clearance.md) define separate
bulk loss, proportional to extracellular ligand amount, and per-cell uptake
capacity, proportional to local concentration. Cell removal deletes its uptake
and secretion but retains the extracellular volume and ligand. The code derives
the aggregate concentration loss from these physical inputs, avoiding double
counting. The live GM/GPU development model and its defaults are unchanged.

For the frozen reference, theta is the extracellular fraction of total loss.
The complementary uptake capacity is (1-theta) times each cell's reference
extracellular capacity. Every intact site has total loss one for every theta,
so the entire intact N/G/F vector field and its Jacobian remain identical.
After removal, living sites still have total loss one, while vacant sites have
loss theta. The previous no-vacant-decay and retained-decay cases are theta=0
and theta=1. This exact degeneracy means that even perfect intact trajectories
cannot select theta within this parameterization.

The published experiments motivate both losses and warn that receptor uptake,
endosomal processing and signaling are not interchangeable. They do not provide
a calibrated fraction for FGF4 in these modeled compartments. Detailed primary
references and the limits of each comparison are in the linked model note.

## Accepted scope

All **108 new paired comparisons**, 216 population paths and nine baseline
replays pass the [registered checks](clearance_split.md). These are nested
interventions in **three existing histories**, 1101–1103, on mature frozen
geometries with broader transport and fast responses. Zero new histories are
added. Earlier source-clock exclusions remain excluded.

Seventy-seven focused tests pass. Three CPU workers completed 450 solver
integrations in **43.4 seconds**, saving 30.6 MB on data4.
The [saved-data audit](../archive/study-reviews/2026-10-28-clearance-split/review.py)
checks all 225 path files, independent RHS/Jacobians, separate bulk and uptake
budgets, matching initial conditions, source clocks, endpoint stability and
categorical/continuous outcomes. Its expression distances use 864 independent
transport linear programs.

Maximum solver log discrepancy: 2.56e-07, below 1e-5;
source-clock discrepancy: 0.000110755, below 0.01;
replay discrepancy: 6.66e-15. The theta=0 and 1 replays recover
the prior full trajectories. All threshold-band outcomes and individual labels
agree across numerical repeats. No tolerance, horizon or pairing was changed.

## Removal outcomes

Each table entry is **categorical / continuous improvements among eight selected
high- or low-profile removals**. The four mixed removals per history are included
in the full audit and show no continuous improvement at the three new mixtures.
These counts are not independent-embryo success rates. The two extremes reuse
previously audited results; the three interior settings are new runs.

| Extracellular fraction theta | History 1101 | History 1102 | History 1103 |
| --- | ---: | ---: | ---: |
| 0.00 (reused) | 4 / 4 | 1 / 1 | 0 / 0 |
| 0.25 | 2 / 2 | 0 / 0 | 0 / 0 |
| 0.50 | 0 / 0 | 0 / 0 | 0 / 0 |
| 0.75 | 0 / 0 | 0 / 1 | 0 / 0 |
| 1.00 (reused) | 0 / 0 | 0 / 0 | 0 / 0 |

In history 1101, only removals [23,28] and [23,29] retain recovery at theta=0.25.
Both improve under all three type-threshold bands and the continuous expression
metric. Their joint-distance reductions are approximately 0.346 and 0.339 log-
expression distance units. None of the selected removals improves at 0.5 or 0.75.
The weaker response is therefore not confined to the pure extracellular-loss
extreme. No unique critical fraction or bifurcation location is inferred.

History 1102's [21,27] case improves continuously at theta=0.75 by approximately
0.001268, above the declared 1e-4 guard and consistent across numerical repeats.
Its categorical outcome is unchanged at every threshold. This small distribution
improvement is not restored composition or a calibrated biological effect.
The same case is continuously farther at 0.25 and 0.5, whereas it restores at
zero. Thus sampled expression recovery is not monotonic in theta. The theorem
that increased clearance lowers stationary signal at fixed secretion does not
imply monotonic self-consistent N/G outcomes.

History 1103 has no improvement at the three new mixtures, consistent with the
previous finding that indirect transport routes alone remove its deleted-space
recoveries. This does not prove absence of recovery at every unsampled fraction,
in early preparations or with slower signaling.

Across the 108 new comparisons, **three** move the settled expression
distribution closer to the sham and **105** move it farther. Two are categorical
restorations; two are categorically unresolved, despite being stationary and
continuously farther. There are 7 threshold-sensitive
classifications. A categorical nonresponse does not imply unchanged expression.

## Consequence for development modeling

Do not choose the uptake-only limit simply because it recovers more cases, or
use theta=0.5 as though it were a physiological estimate. Intact dynamics cannot
resolve the split. Treat it as a stated structural uncertainty until appropriate
extracellular decay and cellular uptake measurements are available.

The next implementation gate is conservative extracellular amount bookkeeping
under changing capacity, remapping and division. The [model note](extracellular_clearance.md#contract-before-moving-development)
now specifies the required amount equation, dilution term, cell-associated
secretion/uptake inheritance, and ligand-conserving transfers. That contract is
not yet a moving-field implementation. A small numerical qualification of those
operations is more informative next than another mature-state memory grid.

[Machine-readable assessment](clearance_split_assessment.json) and
[full audit](../archive/study-reviews/2026-10-28-clearance-split/review.json)
retain all case-level outcomes and provenance.
