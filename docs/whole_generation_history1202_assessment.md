# Whole-generation replication in history 1202: completed assessment

**Regulatory profiles form during a complete 32-to-64 division wave in a
second independent developmental background.** The primary and both secondary
thresholds pass their registered aggregate overlap tests at both timesteps.
Individual-cell trajectory qualification still fails; delayed maternal-profile
retention remains descriptive. No biological cell identity, polarity necessity
or new tissue axis is established.

The [registered protocol](whole_generation_history1202.md) and
[launch record](whole_generation_history1202_launch.json) precede the runs.
The [independent read-only review](../archive/study-reviews/2026-11-05-whole-generation-1202/review.json)
and its [code](../archive/study-reviews/2026-11-05-whole-generation-1202/review.py)
verify 280 pinned files, about 18.12 GB, and independently reconstruct the
formation intervals, classifications, delayed outcomes, native references,
geometry and retained cellwise failures. Production outputs are unchanged.
New data remain on data4 under `output/studies/whole-generation-formation-h1202`.

## Completion and controls

The service completes at **18:01:12 EST on 5 November 2026**, after
**6 h 57 min 24 s** of coordinator runtime. Both new GPU division paths,
eight new independent full-history CPU references, twelve new native solver
comparisons and the branch audit complete. The two accepted no-division paths,
eight references and original-reproduction check are reused by hash. Thus the
matched comparison contains four paths, sixteen references and twenty-four
solver comparisons; these are nested measurements in **one reused history,
1202**. Together with the earlier whole-wave study, two independently generated
histories, 1202 and 1203, now contribute evidence.

Both actual-entry checks pass: original fresh/no-division continuation,
eight-step legacy/memory equality, complete checkpoint/live equality, exact
restart and original-force prefixes. Reuse of inactive two-mother control
metadata follows the explicitly registered normalization; physical state,
chemistry, capacities, corrections, phase carry and RNGs stay exact. Every
scientific division path passes nine serial checkpoint/force probes, including
active furrows and counts40/48/56/64. All counts32–64 are visited. No failure
file is present, and no new simulation is queued.

## Formation continues while the whole tissue divides

All 32 starting mothers divide exactly once. The last new birth occurs at
20.500313 in the fine run and 20.500195 in the refined run, before the fixed
20.7 deadline. Both finish with 64 cells and no active furrows. The schedule is
the same address-to-due-time map used in history1203; it was not realigned to
history1202's later formation.

| Threshold | First sustained coexistence | Confirmation | Births during that interval | Full registered overlap |
| --- | ---: | ---: | ---: | --- |
| Strict, 0.15/0.85 | 18.60 | 19.65 | 11 | Yes |
| **Primary, 0.2/0.8** | **18.30** | **19.35** | **11** | **Yes** |
| Loose, 0.25/0.75 | 17.85 | 18.90 | 10 | Yes |

Onset and confirmation lie within active cytokinesis, and confirmation
precedes the final birth, at every threshold and both clocks. All onset and
confirmation times match the no-division control at the **0.15 observation
resolution**. This supports tolerance of continued cleavage, not a resolved
division-induced acceleration of formation or an exactly zero effect below
the sampling resolution.

Endpoints contain **30 N-high and 34 G-high profiles**, versus 15 and 17
without further division. Every daughter's endpoint class matches its
undivided maternal counterpart at every threshold and both clocks. This is
a doubling of the existing lineage assignments, not a demonstration that
population composition is actively regulated.

## Delayed daughter outcomes and the retained trajectory failure

All 128 scheduled delayed records are available at lags one and three after
birth. At the primary threshold, **24 daughters have a resolved maternal
profile immediately before birth; all 24 retain that profile at both lags**.
The other 40 daughters come from intermediate mothers and are not counted as
successful resolved-profile inheritance. Their intermediate classification
does not imply zero chemical bias.

| Threshold | Eligible daughters at each lag | Retained at each lag | Daughters from intermediate mothers |
| --- | ---: | ---: | ---: |
| Strict | 18 | 18 | 46 |
| Primary | 24 | 24 | 40 |
| Loose | 30 | 30 | 34 |

These readouts agree between clocks, with no censoring or successful-family
selection. They remain **descriptive**, because whole-tissue and all-daughter
trajectory qualification fail. Maximum homologous log disagreement is
**0.00760081**, below 0.01, but four transient categorical disagreements remain:

| Time | Address | Threshold | Fine / refined |
| --- | --- | --- | --- |
| 18.45 | `11100` | Primary | Intermediate / G-high |
| 20.25 | `001110` | Primary | Intermediate / N-high |
| 20.40 | `000100` | Strict | G-high / intermediate |
| 21.45 | `101110` | Loose | G-high / intermediate |

Three involve daughters and one a still-undivided mother. Agreement at the
delayed observations and final endpoint does not repair this full-trajectory
gate. The reused no-division source's separate cellwise failure also remains
failed. Neither passive state partition nor retention in the same surroundings
establishes autonomous memory or irreversible commitment.

## Contact organization increases while the aggregate becomes rounder

At the refined endpoint, axis ratio decreases from **1.24428 to 1.10260**, an
**11.39% reduction**. The ratio approaches one, so this is rounding rather
than emergence of a new anisotropic axis. Chemical contrast remains substantial:
SD(log N) changes from 2.67601 to 2.71019.

Moran I excluding immediate sister contacts rises from **-0.19233 to
+0.16471**. This is evidence of increased chemical correlation across the
weighted contact network. Changing cell number, ancestry and edge weights
complicates its interpretation; it is not by itself causal sorting.

A separately labeled **post hoc family-matched diagnostic** checks that
comparison more strictly. Collapse each daughter pair into its original
mother: volume-weight N within each of the same 32 families, sum conductances
between families and remove within-family edges. Then exclude the same
original maternal sister-family relationships before and after division.
The [saved diagnostic](../archive/study-reviews/2026-11-05-whole-generation-1202/family_context.json)
and [code](../archive/study-reviews/2026-11-05-whole-generation-1202/family_context.py)
use all families without response selection and do not change an acceptance gate.

| History, refined clock | No-division correlation with original sister exclusion | Post-division family correlation with the same exclusion |
| --- | ---: | ---: |
| 1202 | -0.19233 | +0.08275 |
| 1203 | +0.03762 | +0.23160 |

The increase remains at both clocks and in both histories after direct sister
adjacency and changing family count are removed. This supports a contact-
organization change beyond duplicating two like-profile daughters. It does
not isolate chemical feedback from cleavage, packing or passive mechanics.
The diagnostic's first implementation used an exact floating-point symmetry
check on aggregated sums; a 1.11e-16 summation asymmetry required a roundoff
check instead. That initial diagnostic log is preserved. No registered
numerical gate or production array was altered.

## Numerical acceptance

All aggregate physical, event, budget, positivity, connectivity, boundary,
chemical-substep, checkpoint, independent-reference and paired-clock gates
pass. The additional individual-cell category gate remains failed as above.

| Check | Observed maximum/minimum | Registered requirement |
| --- | ---: | ---: |
| New division native solver log error | 1.10e-6 | <1e-5 |
| New division online/reference log error | 2.30e-6 | <0.001 |
| All matched paths, including reused controls: solver log error | 1.85e-6 | <1e-5 |
| All matched paths: online/reference log error | 3.74e-6 | <0.001 |
| Per-cell volume error | 2.734% | <5% |
| Minimum daughter equivalent radius | 5.275 voxels | >=4 voxels |
| Whole-window distribution log error across clocks | 0.002058 | <0.01 |
| Endpoint occupied-field discrepancy | 0.001075 | <0.01 |

The independent review checks every native reference against the actual
geometry and all 63 birth maps, recomputes the twelve new solver comparisons,
reconstructs every delayed daughter record and derives endpoint shape directly
from the saved occupancy field. No protocol, threshold, horizon, mother
selection or numerical limit is retuned.

## What repeats and what to test next

| Existing developmental history | Primary onset / confirmation | Endpoint profiles | Whole wave during formation |
| --- | --- | --- | --- |
| 1203 | 17.55 / 18.60 | 32 N-high / 32 G-high | Yes, all thresholds |
| 1202 | 18.30 / 19.35 | 30 N-high / 34 G-high | Yes, all thresholds |

The supported claim is **formation tolerates a full asynchronous generation
at the tested material-feedback setting**, across two developmental backgrounds.
Timing is unchanged at the recorded resolution; endpoint lineage assignments
match no division; tissue rounding and increased contact correlation repeat.
These are two histories, not a population success rate, unrestricted
proliferation, multigeneration inheritance or biological cell-type validation.
Both experiments use chi=0, so they do not establish a requirement for
polarity-dependent mechanics.

The next decision-relevant control is **feedback-on versus feedback-off during
the division wave, with matched no-division arms**, to separate feedback-driven
organization from cleavage/packing. Polarity contrasts during continued
division remain open. Do not extend the frozen persistence grid or promote
failed individual-cell gates to inheritance acceptance. No follow-up is queued.
