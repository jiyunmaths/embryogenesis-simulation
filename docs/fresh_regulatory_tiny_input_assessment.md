# Tiny chemical input: resolved concentration sensitivity with unchanged endpoint profiles

Reviewed 30 October 2026. **The experiment and both audits are complete.**
A single relative 1e-6 redistribution of N between the first two daughters
causes reproducible changes in continuous chemical measurements in **one fresh
history, 1201, with mechanical feedback off**. The final 16 N-high/16 G-high
split and every endpoint profile assignment remain unchanged. There is no
onset shift that meets the registered reporting criterion. These statements
have different scopes: aggregate sensitivity is resolved, while general
cell-specific trajectory reproducibility and biological identity remain unproven.

[Registered design](fresh_regulatory_tiny_input.md) ·
[Execution recovery](fresh_regulatory_tiny_input_recovery.md) ·
[Independent scientific audit](fresh_regulatory_tiny_input_assessment.json) ·
[Verified summary](../archive/study-reviews/2026-10-30-fresh-regulatory-tiny-input/completed-summary.json)

## Completion and verification

All ten new integrations and six reused baseline references are available.
The six restarted cases and queued audits finished at **15:16:36 EDT**, about
22 minutes after the recovery launch. No study workers remain. These sixteen
records cross two geometry timesteps, two input arms, two solvers and two
tolerances; they are numerical/intervention repeats within one history.

The original saved-array audit verifies 267 files and reconstructs all 31
division maps, the one prescribed impulse, chemical budgets and 223 samples
per reference. The additional recovery audit verifies 277 provenance files,
including preserved results and execution-validation evidence, and checks the
streamed internal-state summaries. This review verifies 103 current protocol,
audit, source and result artifacts, including every consumed result's saved
array hashes. It independently recomputes the continuous effects from all 161
observations at every reference setting and reproduces the registered sensitivity
decisions. Historical large inputs already checked by the complete audits are
not all rehashed a second time.

The recovered fine-geometry workers peak at about **1.15 GiB** resident memory;
refined workers peak at **2.20 GiB**. The service journal reports a 4.2 GiB
aggregate peak and no swap. The original OOM interruption and the first
streaming-only validation are preserved. The accepted adapter's two full
validation trajectories match the old outputs exactly; this is execution
equivalence, not a controlled speedup estimate or a new scientific replicate.

## Numerical gates

| Check | Result | Registered limit |
| --- | ---: | ---: |
| Within-arm, native-knot solver/tolerance comparisons | 24/24 pass; maximum log discrepancy 3.863e-6 | 1e-5 |
| Aggregate comparisons between geometry timesteps | 8/8 pass | All three limits below |
| Maximum log-distribution difference between timesteps | 0.003655 | 0.01 |
| Maximum SD(log N) difference between timesteps | 0.002198 | 0.005 |
| Maximum relative whole-amount difference between timesteps | 0.002842 | 0.005 |
| Maximum recovered internal ligand-budget residual | 1.0295e-13 | 1e-8 |
| Maximum division-amount residual in saved-array audit | 3.940e-16 | 1e-10 |
| Maximum ordinary birth log discontinuity | 1.862e-9 | 1e-7 |
| Prescribed impulse amount-conservation error | 0 at saved precision | 1e-14 |

Positivity, event-volume adjustment, unchanged capacities, sample reconstruction
and applicable zero-input online/reference checks also pass. The perturbation
is intentionally different from baseline chemistry and is not tested against
that baseline as a numerical-accuracy requirement.

## What changes, and what does not

The intervention moves one millionth of the mean daughter N amount from
lineage 1 to lineage 0, once, after the ordinary first birth map. It changes
neither the total N amount nor G, ligand, geometry or later division rules.
Geometry continues to change during the replay. Reuse of the recorded geometry
is valid here because chemical feedback onto mechanics is off; this shortcut
would not test a feedback-enabled intervention.

| Readout | Fine geometry | Refined geometry |
| --- | ---: | ---: |
| Final profiles, zero input and tiny input | 16 N-high / 16 G-high | 16 N-high / 16 G-high |
| Primary coexistence onset, both input arms | t=18.15 | t=18.15 |
| Primary persistence confirmation, both arms | t=19.20 | t=19.20 |
| Final SD(log N), zero input | 2.813926 | 2.815274 |
| Final SD(log N), tiny input | 2.795567 | 2.797149 |
| Largest absolute change in SD(log N) | 0.028614 | 0.028775 |
| Largest log-concentration distribution distance | 0.055802 | 0.055881 |
| Eligible resolved mothers at division | 0 | 0 |

Continuous values in the table use the prespecified tighter Radau reference.
All four settings per geometry are retained in the audit and verified summary.
The distribution measure compares the log concentrations across cells for each
species separately; the reported peak is the maximum Wasserstein distance over
species and observations. It does not track a particular cell's identity.

Both continuous effects pass the fixed 0.01 floor and exceed five times the
combined reference-setting and geometry-timestep uncertainty. For SD effects,
within-timestep variation is 3.42e-8 and between-timestep effect disagreement
is 0.0002391. For distribution effects they are 1.42e-7 and 0.0008732.
Thus the observed aggregate response is distinguishable from the measured
numerical uncertainty at the registered criterion. Its final SD change is
about -0.0181 to -0.0184, so identical endpoint categories conceal changes in
expression levels.

Primary and strict-threshold onset shifts are zero at every reference setting.
The loose threshold gives a reproducible delay of 0.15, from t=17.70 to 17.85,
but this is below the preregistered 0.30 onset-effect floor. **No onset shift is
resolved under that criterion**; this is not proof of exact timing equivalence
between observations or for other perturbations.

Every endpoint lineage has the same profile in all sixteen records, at all
three thresholds. Transient assignment changes do not agree completely between
geometry timesteps: strict/primary/loose counts are 26/22/20 cell-time entries
on the fine geometry and 23/24/22 on the refined geometry. Each set agrees across
solvers and tolerances within its geometry. These are descriptive cell-time
entries, not independent observations or resolved cell-switching rates.

## Interpretation and next decision

The supported conclusion is **amplification of a tiny initial chemical bias
into a measurable aggregate chemical response, with unchanged final expression
categories for this history and this intervention**. It does not establish
that numerical noise caused the baseline pattern, that all small inputs would
preserve the same cells, or that the model has autonomous biological identities.
The earlier cell-specific trajectory limitation remains explicit despite the
matching endpoint assignments.

All resolved profiles form after the last division near t=15.35. There are no
eligible resolved mothers, so this assay adds no inheritance evidence or
demonstration of resolved profile formation during continuing proliferation.
Mechanical feedback is off, so it also supplies no new polarity-causality,
sorting or tissue-axis evidence.

Close this bounded input assay without a dose sweep, longer horizon or another
accuracy ladder. The next registered scientific step is to complete the matched
material-only, polarity-only and combined branches for history 1201, with both
mechanical timesteps and the same numerical gates. Feedback-enabled branches
require live chemistry/mechanics coupling, not replay of the feedback-off
geometry. Then assess the reserved independent histories 1202 and 1203. Keep
formation after the division cap separate from formation during proliferation;
inheritance needs a separately declared overlap of division with resolved
maternal profiles. No new simulation is launched by this review.
