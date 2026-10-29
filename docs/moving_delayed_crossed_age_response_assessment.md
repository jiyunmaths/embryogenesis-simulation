# Moving delayed crossed-age challenge: assessment

**Accepted within the registered moving-geometry scope.** Late-development chemical states retain distinct pulse responses after a 24-unit wait in moving early tissue in all three tested histories. Early-development states placed in late tissue remain unresolved. The result supports retained behavioral differences in a coupled tissue, without establishing memory intrinsic to an individual cell.

[Registered design](moving_delayed_crossed_age_response.md) · [independent audit](../archive/study-reviews/2026-10-26-moving-delayed-crossed-age-response/review.json) · [supplementary checks](../archive/study-reviews/2026-10-26-moving-delayed-crossed-age-response/supplement.json) · [acceptance data](moving_delayed_crossed_age_response_assessment.json)

## What was tested

Use the three existing developmental histories **1101, 1102 and 1103**, selecting the same high-recipient cell and retrospectively identified low/high donors as in the preceding crossed-age experiments. Copy only the target's activator/inhibitor concentrations and numerical correction terms. Compare t78 donor states in t18 recipient environments (late→early), and t18 donor states in t78 environments (early→late). These are ages of the starting snapshots; all recipients already contain 16 cells. Low/high denotes the donor preparation, not a prescribed cell identity.

The complete tissue then evolves without a pulse for 24 model time units. Chemistry, cell geometry, polarity, volumes and contact transport all evolve. At that endpoint, branch into an unpulsed control and equal positive/negative activator-amount challenges lasting six units. Both timesteps use their own complete waiting endpoints. Matched immediate challenges and full frozen-wait counterfactuals use the same dose within each history.

The wait reuses 24 accepted six-unit prefixes and adds 24 eighteen-unit continuations. The 72 delayed paths and 48 matched-dose immediate pulses bring the total to **144 new moving paths**, checked in **72 timestep pairs**. The replication unit is **three existing histories**. Pulse signs, numerical clocks, states and paths are nested comparisons, not independent biological samples.

## What “different responses” means

For each pulse, subtract its own unpulsed continuation in chemical **amount**, accounting for the two trajectories' different evolving volumes. Divide by the absolute activator dose, Q:

$$
\mathbf R_i(t)=\frac{V_i^{\mathrm{pulse}}(t)\mathbf u_i^{\mathrm{pulse}}(t)-V_i^{\mathrm{control}}(t)\mathbf u_i^{\mathrm{control}}(t)}{Q},
\qquad \mathbf u_i=(a_i,b_i)^{\mathsf T}.
$$

Compare these two-component waveforms between high- and low-donor preparations over the six-unit challenge:

$$
E=\left[\frac{1}{2T}\int_0^T\left\|\mathbf R_i^{\mathrm{high}}(t)-\mathbf R_i^{\mathrm{low}}(t)\right\|^2\,dt\right]^{1/2},
\qquad T=6.
$$

E measures a difference in how the preparations respond to a matched perturbation, beyond their unpulsed evolution. It is not a cell-type score. The registered threshold is the larger of 0.01 and five times the RMS contrast discrepancy between timesteps; it equals **0.01 in every comparison**. Both clocks must agree. This is an operational effect threshold, not a statistical confidence interval.

## Results

Ranges in the table span the two pulse signs at the refined timestep, within each history. Frozen values use the full frozen wait and its own endpoint, rather than a numerical companion started from a moving endpoint.

| History | Late→early, immediate moving E | Late→early, delayed frozen E | Late→early, delayed moving E | Early→late after moving wait |
| --- | --- | --- | --- | --- |
| 1101 | 0.55460–0.55490 | 0.36742–0.36746 | **0.41839–0.41843** | Unresolved |
| 1102 | 0.54851–0.54880 | 0.36263–0.36266 | **0.41486–0.41489** | Unresolved |
| 1103 | 0.54420–0.54463 | 0.35725–0.35726 | **0.40509–0.40513** | Unresolved |

![Immediate and delayed responses with moving and frozen geometry](../archive/study-reviews/2026-10-26-moving-delayed-crossed-age-response/moving-delayed-crossed-age-responses.png)

Each color represents one history; circles/squares denote negative/positive pulses. Lines connect matched assay conditions, not a continuous time course. The panels use different vertical scales. Delayed early→late estimates below 1e-5 are censored at that reporting floor; their precise tiny residuals are not interpreted as physical effects. The 0.01 decision threshold is unchanged.

**Late→early responses remain distinct in 3/3 histories, for both pulse signs and both clocks.** The delayed moving differences retain 74.4–75.6% of their matched immediate magnitudes. Waiting attenuates the response contrast but does not erase it over the tested interval. All twelve delayed comparison records agree with their full frozen-reference classifications: six resolved late→early contrasts and six unresolved early→late contrasts. Counts remain nested within three histories.

Early→late differences are already below threshold immediately after transfer (refined E=0.000135–0.001611). Their unresolved delayed result therefore does not demonstrate erasure of an initially resolved behavioral identity. The directional comparison also changes both donor-state age and recipient-environment age.

Delayed moving magnitudes are descriptively 13.4–14.4% larger than their matched frozen-wait counterparts. This compares the entire moving and frozen protocols. It does not isolate a contribution from polarity, target mechanics, neighbor chemistry or transport, and is not a causal percentage decomposition.

**The tissue remodels appreciably during waiting.** As a descriptive endpoint diagnostic, total contact conductance decreases 31.5–34.4% in the late→early preparations across histories and donor states at the refined clock. The transport operator changes 39.5–41.1% in relative Frobenius norm. Maximum relative cell-volume changes are only 0.057–0.068%. Thus the moving result is not simply a frozen network with an advancing clock. Early→late preparations show smaller conductance decreases of 9.7–10.7%. These diagnostics are not additional registered response outcomes or evidence of an emergent tissue axis.

**The surroundings also retain differences.** At the end of the late→early moving waits, target log-concentration RMS separation is 1.66–1.81, and nontarget separation is 1.07–1.23. The latter averages both chemicals over the other fifteen cells without volume weighting. These descriptive values show that the two pulse challenges encounter different current surroundings. In early→late preparations, both target and neighbor separations are below 1e-6; this is near-convergence within the tested window, not proof of an identical equilibrium.

## Numerical acceptance

**All 144 paths and 72 full-window timestep pairs pass the independent saved-data audit.** The two clocks are dt=0.001875 and 0.0009375. All 24 immediate/delayed state-response classifications are reconstructed from saved chemical amounts, including the twelve primary delayed comparisons. The supplemental audit verifies all 120 challenge ancestries and all 24 full frozen-reference comparisons.

| Check | Largest observed discrepancy | Registered limit |
| --- | --- | --- |
| Chemical log-concentration difference between clocks | 0.000355954 | 0.005 |
| Relative cell-volume difference between clocks | 1.37e-08 | 0.005 |
| Relative transport difference between clocks | 5.58e-06 | 0.01 |
| Absolute polarity difference between clocks | 6.42e-06 | 0.01 |
| Dose-normalized response waveform difference between clocks | 2.1e-05 | 0.01 |
| Independent BDF vs local frozen-reference log concentration | 1.71e-10 | 1e-5 |
| Independent BDF vs local frozen-reference normalized waveform | 4.09e-08 | 1e-5 |
| Independent BDF vs full frozen-wait reference normalized waveform | 9.12e-07 | 1e-5 |

There are no unmatched observations or recorded path failures. Maximum recorded physical volume error is 1.152% (limit 5%); minimum radius is 8.511 grid units (limit 4); clipping is zero. Maximum dilution amount error is 4.44e-16 (limit 2e-14). Conservative transport, positive chemistry, unchanged lineage, boundary clearance, complete time grids and the reused six-unit waiting joins pass.

The independent audit verifies source/input/output hashes, all nonchemical source/prepared checkpoint members including phase fields and carry arrays, registered pulse amounts and corrections, and clock-specific endpoint inheritance. It reconstructs every paired comparison and response from saved arrays, and reintegrates local and full-wait frozen references with BDF. It checks the recorded eight-step NumPy/GPU prefixes, exact restores and replay records; it does **not** independently rerun the full moving mechanics. Audit runtime is 48.0 minutes, dominated by checkpoint verification. The completed [integrity phase](../archive/study-reviews/2026-10-26-moving-delayed-crossed-age-response/hash-stage.json) was reused only after confirming unchanged file identities and timestamps; field checks then continued on six threads with the same comparisons and gates.

One common absolute dose per history was fixed from prechallenge amounts, using the smaller of the accepted frozen dose and 9% of the minimum target activator amount across preparations, clocks and initial/post-wait states. The resulting doses equal the frozen-study doses: 4.30414127179645e-5, 4.38415046749772e-5 and 5.85458198516290e-5 for histories 1101–1103 respectively. Immediate responses were computed at these doses; no nonlinear response was rescaled. Chemical copies and pulses are externally accounted interventions, not conservative physical cell exchanges.

The original coordinator stopped after 64 paths because its report lookup compared a five-field key with four values. The separately pinned [reporting-only recovery](moving_delayed_crossed_age_recovery.md) corrected that lookup and reused validated completed data. The original source, protocol and failure evidence remain preserved; no numerical kernel, dose rule, physical parameter or acceptance gate changed. All 144 paths finished on **26 October 2026 at 03:44 EDT**. Execution remains `completed_pending_review`; this assessment records scientific acceptance separately.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response`. Protocol SHA256: `dd80f5a7ebc5b2cff0a02f1f05407b281500d6003570e5bc2dc4dc732acb6a3e`.

## Interpretation and next test

The study now supports a stronger statement than immediate state dependence: **selected late-development chemical preparations retain distinct behavior through a substantial moving wait in early tissue**. The effect is robust to the registered timestep comparison and survives contact-network remodeling in all three tested histories.

This is a maintenance test after a finite state transfer, not a test of starting a pattern from nearly uniform chemistry. It is compatible with the project's distinction between initiation and maintenance: a changing network need not affect the establishment and retention of organization in the same way.

It remains a result about coupled-tissue history dependence. It does not locate memory inside the target, establish autonomous identity or lineage commitment, demonstrate inheritance through later divisions, prove equilibration or indefinite persistence, or establish a polarity-specific cause. These are selected extremes in three known histories from one mechanical branch. The two crossed-age arms also cannot separate a general donor-age effect, environment-age effect and their interaction; the moving design lacks the same-age arms.

This numerical acceptance does not resolve the project's broader spatial-convergence or geometric transport-closure failures, which remain listed in the [README](../README.md#open-failures-and-missing-evidence).

The next distinct test is to **match the current surroundings at challenge time**. Cross the two actual post-wait target states into the same recipient geometry, polarity, volumes and nontarget chemical states, with shams and explicit transfer accounting. Use both low- and high-preparation endpoint environments so the result does not depend on choosing one background. Start with an inexpensive frozen-geometry screen; allow finite neighbor chemistry to evolve and use a separate clamped-neighbor arm if isolating target response from ongoing neighbor feedback. A further wait would again allow surroundings to diverge, so distinguish immediate response information from persistence. This builds on the earlier mature current-context assays using these specific crossed-age endpoints. No new experiment is launched by this review.
