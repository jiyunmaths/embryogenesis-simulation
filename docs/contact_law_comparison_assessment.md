# Contact transport comparison: persistence survives, mature initiation changes

**Early pattern formation and inherited-pattern retention survive the change
to membrane-limited transport in all three histories. Mature initiation is
more sensitive: the specified small perturbation forms a sustained pattern
in 2/12 frozen contexts under area/distance exchange and 7/12 under the
matched membrane law.** These contexts are nested within three histories,
not twelve independent samples. All registered numerical gates and the
separate audit pass.

[Design and equations](contact_law_comparison.md),
[configuration](contact_law_comparison_config.json),
[assessment data](contact_law_comparison_assessment.json),
[independent audit](../archive/study-reviews/2026-10-26-contact-law-comparison/review.json).
New data are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-law-comparison`.

## One fixed comparison, not an outcome-dependent rescaling

Both laws use the same measured volumes, retained contacts and inferred areas.
The original conductance is $g^D=\widehat A/\ell$; the alternative is
$g^P=\widehat A/\ell_*$, equivalent to species permeabilities
$P_a=D_a/\ell_*$ and $P_b=D_b/\ell_*$. The reference length is
**0.629231667**, with
$P_a=0.031784796$ and $P_b=0.874081882$ in model units.
It matches the pooled initial feedback-off fine-clock transport trace exactly
(285.421654489 under both laws). The same constant then
applies to every context, source clock and age, without recalibration.

The two species' permeability ratio remains 27.5. Effective permeability has
dimensions length/time; bulk diffusivity has dimensions length²/time. This
comparison distinguishes the assumed contact resistance. It neither calibrates
actual molecular permeability nor validates the diffuse contact area. No live
CPU/GPU default was changed.

## Formation and retention remain possible under both laws

All 16 cells evolve freely on each frozen graph for 240 elapsed units. The table
counts contexts exceeding contrast 0.1 at every sample in the final 24 units.
Counts are identical at sensitivity thresholds 0.05 and 0.2.

| Frozen geometry age | Chemical start | Area/distance | Membrane law |
| --- | --- | ---: | ---: |
| 18 | Inherited | 12/12 | 12/12 |
| 18 | Near-uniform probe | 12/12 | 12/12 |
| 258 | Inherited | 12/12 | 12/12 |
| 258 | Near-uniform probe | 2/12 | 7/12 |

Early inherited starts develop patterns in **3/3 histories under all four
contexts**, for both laws. Every such endpoint meets the declared settled
pattern criteria. The early standard perturbation also forms in all contexts;
two membrane endpoints (history 1101 feedback-off and tension/adhesion) are still
relaxing at elapsed 240, with residuals about 3.4e-6, above the unchanged 1e-6
settling gate. Their persistent finite-window contrast is accepted, but they
are not labeled settled equilibria and the horizon was not extended.

All inherited mature patterns remain above threshold throughout the sampled
window under both laws, and all satisfy the settled-pattern criteria at the
end. Membrane transport lowers their final contrast at every tested mature
context: its final SD spans 1.490–1.676 versus 1.603–1.809 for area/distance.
A descriptive comparison using the previous 0.1-log-unit relative-role deadband
finds no mature inherited cell changing to the resolved opposite role between
the two laws. Concentrations still change; retention does not mean identical
chemical states.

## The mature opportunity to initiate depends on transport

The table uses fine-clock geometries at physical t=258. Onset is elapsed time
after a small amount-preserving uniform-state perturbation, requiring 24
sustained units above contrast 0.1. A dash means no such onset by 240, **not**
proof of a stable uniform state.

| History | Inherited context | Growing modes: distance / membrane | Distance onset | Membrane onset |
| --- | --- | ---: | ---: | ---: |
| 1101 | Feedback off | 1 / 5 | — | 55.0 |
| 1101 | Tension/adhesion | 1 / 5 | — | 58.5 |
| 1101 | Polarity | 0 / 0 | — | — |
| 1101 | Full | 0 / 0 | — | — |
| 1102 | Feedback off | 1 / 5 | — | 68.0 |
| 1102 | Tension/adhesion | 1 / 5 | — | 69.0 |
| 1102 | Polarity | 0 / 0 | — | — |
| 1102 | Full | 0 / 0 | — | — |
| 1103 | Feedback off | 2 / 4 | 78.0 | 36.5 |
| 1103 | Tension/adhesion | 2 / 4 | 85.5 | 37.5 |
| 1103 | Polarity | 0 / 1 | — | 137.5 |
| 1103 | Full | 0 / 1 | — | — |

The key exception is **history 1103**. Under area/distance transport, both
polarity-associated mature graphs have no growing uniform-state mode. Under
membrane transport each has one: maximum growth 0.039094 in polarity-only and
0.010273 in full coupling. The polarity-only probe forms by elapsed 137.5.
The full-coupling probe has contrast only 0.0047 at elapsed 240, below every
formation threshold despite its positive linear growth rate. It remains a
finite-time nonformation result, not a stable uniform endpoint.

Histories 1101/1102 retain linearly stable uniform chemistry in their
polarity/full contexts under both laws, while inherited patterns persist.
Thus the initiation/maintenance distinction survives in those contexts.
However, the claim that **both polarity-associated mature graphs lose every
growing mode in all three histories is specific to the area/distance law**.
This screen narrows the mechanism's robustness rather than erasing the original
scoped result. The old mature-reset cohort is a separate preparation and was
not rerun here.

The four distance-law feedback-off/tension–adhesion probes in histories 1101/1102
also retain positive growing modes yet do not reach the pattern threshold in
240 units. Their endpoints remain unresolved, not stable uniform. Conversely,
history 1102 membrane polarity is linearly stable but has not satisfied the
endpoint settling criteria by 240. Frozen spectra, finite-time formation and
observed equilibration are different measurements and are reported separately.

![Mature spectra and initiation outcomes](../archive/study-reviews/2026-10-26-contact-law-comparison/contact-law-comparison.png)

## Why the laws diverge on older geometry

The matched rule gives an edgewise ratio $g^P/g^D=\ell/\ell_*$. As centers
separate, the area/distance law adds a distance penalty; membrane exchange
retains only the contact-area dependence. The initial per-context trace
differences span −3.2% to +2.3%, with exact pooled reference matching. On the
same t=78 geometries, membrane transport has 15.6–21.9% higher mean modal
relaxation rate; at t=258 the increase is 23.5–30.6%. This shifts the spectrum
and can restore supported chemical growth modes. The mean rate alone does
not establish onset; the dispersion calculation and trajectories do.

Early pattern *membership* is also sensitive. In a descriptive endpoint
comparison, one cell has the resolved opposite relative role under membrane
transport for history 1101 feedback-off and tension/adhesion inherited starts.
For the standardized early perturbation, 10/12 contexts have 1–5 opposite-role
cells between laws. Preserving pattern formation does not preserve which cells
become high. These are nested, threshold-defined comparisons, not biological
identity transitions.

## Numerical evidence and limits

- 24 software tests pass, including unequal-volume conservation, shared-mode
dispersion, identical-law recovery for equal center separations, fixed-
permeability size scaling, amount-preserving perturbations and sustained-onset
classification.
- 144 graph spectra and 192 logical trajectories (384 Radau/BDF integrations)
pass the unchanged source-clock and solver gates. Maximum sampled log error
is 5.24e-07 between solvers (<1e-5) and
0.00129666 between source clocks (<0.01).
- The separate implementation reconstructs conductances and generalized spectra,
all saved outcome classifications and endpoints, then independently integrates
all 96 fine-clock cases with DOP853 and tighter tolerances. Its maximum sampled
log difference is 1.11e-08 (<1e-5).
Graph/spectral/growth reconstruction errors are below 3.7e-14.

The first audit stopped because its source lookup mixed formation and
maintenance t=78 records, whose elapsed-time metadata differ. This
[documented loader correction](../archive/study-reviews/2026-10-26-contact-law-comparison/review-loader-fix.md)
selects the declared stage; no simulation result, criterion or horizon changed.
Production took 94.9s and the completed audit
38.4s on CPU. No full phase fields were read or copied.

These graphs were shaped during development **under the original transport
law**. Switching transport on frozen inherited geometry does not show how
membrane transport changes cleavage, moving polarity/mechanics, or the eventual
geometry. It also does not qualify a continuum limit or actual membrane areas.
The cohort is three histories, with contexts, ages, chemical starts and
numerical repeats nested within each history.

## Next decision

The frozen comparison is complete. Next qualify the membrane transport update
on the existing optimized PyTorch/custom-CUDA backend, retaining the fixed
calibration and separate polarity-alignment graph. Focus the subsequent moving
comparison on **history 1103 polarity**, where the frozen initiation prediction
changes, with matched near-uniform and inherited patterned starts and both
transport laws. Register its horizon, same-start timestep comparison and
CPU/GPU prefix checks before launch. The moving test remains pending; the
current live transport default and previous evidence remain unchanged.
