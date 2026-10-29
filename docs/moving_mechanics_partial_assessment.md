# Moving mechanics: partial assessment and reporting recovery

**The completed comparisons show contact reweighting and persistent chemical
heterogeneity, without demonstrated sorting or additional tissue-axis
formation at the tested settings.** This is a bounded mature-tissue intervention
on three existing histories, not a new developmental cohort or a general
negative result for mechanochemical models.

The study is not fully complete. A JSON serialization error stopped reporting
after the 23rd trajectory reached its endpoint. There were 22 complete reports
and eleven passing full-window timestep pairs. The 23rd endpoint has now been
verified and its report recovered; only history 1103's combined refined path
remains. It resumed from its accepted six-unit checkpoint. See the
[recovery record](moving_mechanics_recovery.md). Original evidence is preserved.

## Scientific result available now

All adhesion-only comparisons have finished at both timesteps:

| History | Passive endpoint I | Adhesion endpoint I | Adhesion axis-ratio excess | Durable gained/lost contacts |
| --- | ---: | ---: | ---: | --- |
| 1101 | -0.5173 | -0.4138 | +0.0039 | 0 / 0 |
| 1102 | -0.4897 | -0.3899 | +0.0071 | 0 / 0 |
| 1103 | -0.4471 | -0.3387 | +0.0036 | 0 / 0 |

Values use the refined clock and the same initial chemical scores attached to
cell IDs. I is conductance-weighted Moran's I: positive values indicate
clustering of similar scores, whereas negative values indicate contrasting
neighbors. Adhesion improves I by about 0.10 relative to passive, but I stays
negative. The unweighted simulated contact graph also retains negative I.
Thus the favorable initial derivative from the local force screen does not
establish sorting over the subsequent sixty units.

The selected adhesion-plus-polarity combination gives final axis-ratio
excesses of **+0.0062 in 1101** and **+0.0037 in 1102**. Its coarser trajectory
in 1103 gives **-0.0016**, pending the refined repeat. All are far below the
registered requirement of at least +0.05 throughout the late window. Polarity
alone adds slight elongation in 1101 and reduces it in 1102/1103. The tissue
is already elongated at the start; persistence of that inherited axis is not
evidence that this intervention generates a new one.

No completed paired comparison passes the sorting or extra-shape screen.
The unpaired history-1103 combined trajectory also fails both screens on its
own saved observations. Its one lost contact connects cell IDs 21 and 28:
the relative overlap crosses below the simulated 0.02 cutoff at elapsed 50.1
and stays below it through sixty. The overlap falls from 0.02957 to 0.01884
of the largest contact. There is no gained contact. This is a durable
threshold-defined loss, not a demonstrated neighbor exchange or sorting event.
Its timestep reproducibility remains pending.

Diagnostic cutoffs 0.01 and 0.04 yield additional contact losses in some
conditions, so an absolute claim of unchanged contact topology would be too
strong. No durable gained contacts appear at these cutoffs in the completed
trajectories, and late topology-based I remains negative. The lack of
demonstrated clustering therefore does not depend only on the primary cutoff.

Chemical spread remains strong: final SD(log activator) is approximately
1.63–1.75 across available endpoints. Total conductance decreases by about
5–6% under passive mechanics, 6–7% with adhesion, 14–15% with polarity, and
15–16% with both. Large communication changes coexist with small gross-shape
changes. These measurements do not independently establish autonomous
identity, inheritance or a molecular differentiation mechanism.

![Completed and provisional trajectories](../archive/study-reviews/2026-10-27-moving-mechanics/partial_results.png)

Solid curves use the refined timestep. The dashed history-1103 combined curve
uses the coarser timestep because its refined endpoint is pending. Gray shading
marks elapsed 48–60; the dotted shape line is the registered +0.05 excess
criterion. [PDF figure](../archive/study-reviews/2026-10-27-moving-mechanics/partial_results.pdf).

## Numerical and evidence review

All eleven completed full-window pairs pass. Maximum chemical-log discrepancy
is **6.29e-6**, relative transport discrepancy **6.51e-6**, and represented
endpoint-phase discrepancy **2.51e-7**. Paired runs have no sampled
contact-support or axis-availability mismatches. These are small relative to
the registered limits; they do not establish spatial convergence.

Available path audits give maximum volume error **1.058%**, minimum radius
**8.51 voxels**, zero clipping, dilution amount error at most **3.33e-16**,
maximum boundary occupancy **3.84e-9**, and maximum transport-conservation
residual **8.88e-16**. All saved chemicals are positive, cells and contact
graphs are connected, and saved cell/parent correspondence is unchanged.

The separate [saved-data calculation](../archive/study-reviews/2026-10-27-moving-mechanics/partial_review.py)
recomputes weighted/unweighted I, position moments, diagnostic contact graphs,
shape ratios, chemical spread, durable-contact counts, endpoint permutation
screens and the registered late-window screens. It also reproduces the four
continuous chemical/geometry errors for every completed timestep pair.
Maximum discrepancy from the saved organization metrics is **6.66e-16**.
The [machine-readable review](../archive/study-reviews/2026-10-27-moving-mechanics/partial_review.json)
records hashes of its consumed observations and reports. It deliberately
reads the preserved original study, which still has 22 reports; the separate
recovery adds the verified 23rd report without altering that evidence.

## Decision

Finish the single remaining registered path and check its full-window pair,
especially the late contact loss. If it agrees, record the selected parameter
point as a negative sorting/additional-shape result over this mature window.
Do not extrapolate the initial favorable response into a long-time claim or
automatically extend the horizon. Inheritance through later divisions remains
the next separate scientific priority. README, manuscript and accepted claims
are not promoted on this partial review.
