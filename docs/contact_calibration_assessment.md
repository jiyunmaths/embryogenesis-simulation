# Completed thin-interface contact calibration

Reviewed 2026-11-07. **All 36 synthetic paths completed and passed the independent numerical audit. Stronger attraction favors closer pairs while retaining individual cell interiors, but no doublet passes the registered equilibrium screen.** These are controlled passive preparations, with zero new developmental histories.

The [registered design](contact_calibration.md) remains unchanged. The source data are under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-force-20261107`; the final independent assessment is `review-execution.json`. Numerical acceptance is separate from equilibrium, binding, and biological calibration.

## Execution and provenance

The automatic handoff preserved 26 completed native-reference cases. Two workers with two Numba threads each completed the remaining ten cases and the independent audit in **48.26 minutes**, finishing at **17:00:43 America/New_York**. No case failed, no partial case was resumed, and no completed native case was overwritten.

The review rechecked all 314 original input pins, all 15 qualification input pins, all 144 saved-artifact hashes, the ten successful backend traces, the preserved native-case results, and the final audit hash. All matched. The qualification had 61 core tests and 19 publisher tests, plus two complete 1,600-step reference replays with exactly equal endpoint values, 41 diagnostic records per path, and per-step extrema.

The measured mechanics-only speedups were approximately 6.3–6.8 times with two threads. The complete diagnostic replays were 1.41 and 1.78 times faster under the competing validation workload; they did not write the large replay NPZ artifacts. The 48-minute production tail is an observed batch runtime, not a matched measurement of a universal whole-job speedup. Qualification remains limited to this passive single-cell/doublet panel, not dividing or chemically coupled development. See [the acceleration assessment](passive_numba_speedup.md).

## Numerical outcome

- All 36 path gates and all 18 same-grid timestep comparisons passed.
- Worst timestep-pair effective phase difference: **1.44e-5**, against the registered 0.01 limit.
- Worst relative endpoint-volume difference between timesteps: **4.80e-8**.
- Worst centroid discrepancy divided by the target radius: **1.04e-5**.
- Maximum volume error during any path: **2.022%**, below the 5% limit. Endpoint errors were approximately 1.66–1.71%.
- Clipping was zero; maximum boundary occupancy was **2.55e-18**.
- The two fine-clock grids agreed closely in physical observables: relative volume differences were about 1.3–1.5e-5, and phase-peak differences were at most 5.47e-4. This is a descriptive two-grid comparison, not a measured convergence order.

## What the interaction panel shows

![Fine-clock contact calibration: contour gap, excess pair energy and phase-field force residual.](images/contact-calibration-20261107.png)

The figure uses eight deterministic doublet paths and one matched isolated control. Colors identify interaction branches; solid and dashed lines identify the two preparations. It displays no history ensemble or sampling uncertainty. Reproduce it with [the saved-data plotting script](../archive/study-reviews/2026-11-07-contact-calibration/plot_results.py).

The table uses grid 160, the finer physical timestep, and the registered endpoint $t=3$. Each entry gives **tangent / initially overlapping** preparations. Gaps are between the axial $\phi=0.5$ contours, in model length units; the target radius is $R=0.2$. Excess energy is the pair energy minus twice the matched isolated-cell energy, divided by that isolated-pair reference.

The reported physical force is the maximum absolute phase-field rate, $\max|m\,\delta E/\delta\phi|$, over both visible and carry-reconstructed fields. Its units are phase change per model time; it is not a measured force in newtons.

| Interaction branch | Adhesion $A$ / repulsion $r$ | Final contour gap | Excess pair energy | Largest physical force in the late window |
| --- | ---: | ---: | ---: | ---: |
| Repulsion only | 0 / 3 | 0.04531 / 0.03354 | +0.183% / +0.388% | 0.02066 / 0.04025 |
| Legacy amplitudes | 4 / 3 | 0.04011 / 0.02939 | +0.114% / +0.293% | 0.01702 / 0.03677 |
| Both amplitudes doubled | 8 / 6 | 0.04885 / 0.04024 | +0.136% / +0.322% | 0.02108 / 0.04129 |
| Stronger attraction | 32 / 3 | 0.01467 / 0.01169 | −1.437% / −1.502% | 0.02050 / 0.001254 |

Increasing attraction to $A=32$ brings the cells substantially closer and makes their finite-time energy lower than that of the isolated reference. Doubling both attraction and repulsion does not achieve the same effect: the stronger repulsion offsets attraction and produces wider gaps than the legacy branch in this panel. This comparison does not isolate the effect of changing attraction alone.

Individual interiors survive. Endpoint phase peaks are approximately **0.987–0.989**. In the grid-160 fine doublets, each cell retains one connected $\phi\geq0.9$ core, with no overlap between these high-phase cores. Their volumes are about 20–22% of the target occupancy volume. This thresholded core fraction measures the nearly pure interior; it does not mean that the cells lost 80% of their occupancy volume.

## What remains unproved

Only the **four isolated controls** pass the finite candidate-equilibrium screen. **None of the 32 doublets passes.** All doublets have less than 1% late drift in the monitored observables, but their maximum physical forces exceed the fixed **1e-4** threshold over $t=2.7$–$3.0$. Small visible motion alone therefore does not establish equilibrium.

The strong-attraction overlapping start is the closest candidate: its late force is about **12.5 times** the threshold. The tangent start is still about **205 times** above it and continues approaching. Their endpoint centroid separations differ by **0.120R**, so a common attracting endpoint has not been demonstrated.

No doublet has a resolved endpoint contact-angle proxy. A positive $\phi=0.5$ gap does not by itself disprove diffuse adhesion: the registered rigid-profile interaction has an attractive minimum at positive gap. Conversely, a negative finite-time excess energy does not establish a stable bound state. Neither finding yet supplies a contact-tension law or contact-angle calibration against embryos.

## Next decision

The next focused test should be a **separately registered strong-attraction relaxation and perturbation assay**. Use both preparations, retain the existing force threshold, and ask whether they approach the same separation and energy and return after small compressing or separating perturbations. Keep this completed panel's endpoint and screen failures unchanged.

If stable diffuse binding is confirmed, the next calibration question is whether an interaction law with separately controlled free-surface and cell-contact tensions can reproduce meaningful compaction observables. This passive panel alone supports no new claims about cell identity, sorting, polarity, or embryo-axis formation.
