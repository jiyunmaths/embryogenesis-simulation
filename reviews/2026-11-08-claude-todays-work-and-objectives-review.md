# Review of today's work against the project's objectives

Claude (Sonnet 5.5), 2026-11-08, about 17:30–17:50 EST. Exploratory and
unregistered. It adds no claim and no gate.

**Scope.** Everything that changed in the repository and on data4 on 8 November,
from 07:47 to 17:32: nine junction-mechanics studies, then the new
`benchmarks/stage_response/` work (preparation, early calibration, observation
bridge, bounded response fit). The yardstick is the README and plan: three
separate outcomes (chemical organization, cell identity, shape), the underlying
question of what follows from an activator–inhibitor system coupled to
deformable cells, and, since late morning, an experimental prediction excluded
from fitting.

**What I used.** Today's notebook entries and assessments, the benchmark
documents, the saved `result.json` of the 17:31 run, my own arithmetic on that
file, the assessment written about that run at 17:34 (I read it after doing
my arithmetic; the figures agree), and the four benchmark test files (24 tests
pass at low priority in 6 seconds). I did not open any held-out (evaluation)
outcome, and I did not rerun any fit.

## Verdict

Today was two different days.

**The morning (07:47–11:34)** was the last stretch of a mechanics line: nine
registered studies on a fourth-phase effect in a moving three-phase junction.
It ended well, with an explicit stop ("close this bounded sequence", no further
correction sweep), but it did not move any of the three outcomes. The things
that block developmental integration of the new mechanics (the contact-area
estimator, multicell tensions) were not touched.

**The afternoon (11:40–17:32)** is the first time the project has pointed its
model at a measured outcome that was kept out of fitting, with baselines, a
pinned source and a procedural data split. It has produced two clean failures
in about six minutes of compute. That is useful, and it is the right kind of
work for the identity outcome. But the target is the inherited Nanog/Gata6
circuit with no mechanics and no Gierer–Meinhardt chemistry, so neither result,
pass or fail, says anything about the thesis in the plan's first paragraph.

The best decisions of the day were the 11:34 stop and the 11:40 pivot. The most
useful result is the 17:32 failure. It was assessed and recorded within three
minutes, and it points at the endpoint observation rule at least as much as at
the circuit.

## What the day was

| Time (EST) | Work | Compute | Objective it serves |
| --- | --- | ---: | --- |
| 07:47–08:12 | Moving junction, 8 paths | 20 m 43 s | Shape (prerequisite) |
| 08:27–08:58 | Saved-field diagnostics, four-phase barrier, ternary correction plus precision audit | 0.8 s, 8.4 s, 8.6 s, 0.2 s | Shape (prerequisite) |
| 09:01–09:39 | Moving ternary: failed preflight, stable-arithmetic recovery, 8 paths | 32 m 04 s | Shape (prerequisite) |
| 10:56–11:34 | Local reseeding, fixed-profile refinement, defect recovery | 224 s, 1.3 s, 440 s | Shape (prerequisite) |
| 11:40–11:44 | Stage-response benchmark prepared, structural check | seconds | Identity |
| 15:36–15:48 | Early calibration v1 (rejected) | 308 s | Identity |
| 16:42–16:44 | Observation bridge (passes) | 0.08 s | Identity (measurement) |
| 17:30–17:32 | Bounded early response fit (fails) | 72 s | Identity |
| 17:34–17:35 | Assessment, notebook, README and plan updated | none | Identity |

The junction block used about 64 minutes of compute across 3 h 47 min of wall
clock. Four of its nine studies computed in under ten seconds. The benchmark
block used about 6.5 minutes of compute. Nothing ran on the GPU, no
developmental history was added, and nothing was committed (582 untracked or
modified entries; last commit 29 October).

## Alignment with the objectives

| Outcome or aim | Today's contribution | Alignment |
| --- | --- | --- |
| Chemical organization (reached, conditionally) | None | Not touched |
| Cell identity (not reached) | Benchmark targets the documented mismatch that embryos lose responsiveness with stage while the model does not; two rejected fits; one passing measurement test | **Strong in design.** Narrow in scope: ICM-only, inherited circuit |
| Shape symmetry breaking (not reached) | Junction studies localized the fourth-phase weakness to the starting profile and showed that smoothing it removes recurrence over 0.1 time units | **Weak.** Mechanics prerequisite, but the integration blockers (contact estimator, multicell) were not addressed |
| The coupling (chemistry changes mechanics, mechanics reshapes contacts) | None: the junction line has no chemistry, the benchmark has no mechanics | **Not touched; separation widened** |
| An experimental prediction excluded from fitting | Built and exercised through the early-calibration stage; late data closed | **The day's main progress** |

Against my two reviews earlier today: the afternoon follows recommendations 1
(name a target and a scorecard) and 4 (a stop rule) in timing and in substance.
I cannot tell whether the reviews influenced it; the notebook attributes the
benchmark to the user's request. Recommendations 2 (one integrated model), 3
(finish the Gierer–Meinhardt line) and 5 (commit and tag) did not move.
Recommendation 6 (calibrate time and length) was attempted and the data did not
identify it (below).

## What held up

- **The stop.** The defect-recovery assessment closes the sequence and rules out
  "another correction sweep merely to obtain a pass". That is the discipline
  the morning lacked in its first eight studies.
- **A measured target with the right shape.** Mouse ICM EPI fraction after MEK
  inhibition by stage, from a public dataset, with a pinned commit, hashed
  source, calibration litters separated from evaluation litters, shared
  collection dates excluded, actual exposure duration kept, and a
  duration-only baseline declared in advance because stage and exposure
  covary.
- **Candid labelling.** "Retrospective out-of-fit prediction, never prospective
  discovery"; the separation is procedural, not blinding; the primary
  evaluation has two collection dates, so even a pass is pilot evidence.
- **Failure handling.** The v1 rejection is kept, the design flaws found after
  it (starting states mapped above N=alpha, a soft readout capped at 0.778) are
  marked post hoc, and v2 was frozen before fitting. The result file records
  `heldout_outcomes_opened: false` and `late_evaluation_allowed: false`.
- **A structural result worth keeping.** With signal at zero the model's N
  relaxes to alpha and G decays at rate 1/tau_G whatever the starting profile.
  The existing circuit has no commitment, so it cannot reproduce the stage-
  dependent loss of response except through exposure time. That is a precise
  statement of why the identity outcome is not reached.

## The 17:32 result

Raw `result.json`, bounded conditional early fit, all nine mapping widths,
33×33 grid, four omitted-litter folds. Numerical checks pass. Every scientific
gate fails.

| Litter (corrected stage) | Start EPI, observed | Control, predicted / observed | PD0325901, predicted / observed | Effect, predicted / observed | Effect error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 032514_R4 (R3, 64–90 cells) | 0.279 | 0.555 / 0.400 | 0.573 / 0.561 | 0.018 / 0.161 | −0.143 |
| 041114_R5 (R5, 32–64) | 0.100 | 0.531 / 0.286 | 0.744 / 0.974 | 0.213 / 0.688 | −0.476 |
| 051514_R3 (R3) | 0.024 | 0.367 / 0.509 | 0.960 / 0.740 | 0.592 / 0.231 | +0.361 |
| 072814_R3P (R5) | 0.125 | 0.460 / 0.419 | 0.784 / 0.815 | 0.324 / 0.396 | −0.072 |

Omitted-litter predictions, mean absolute treatment-effect error, in
percentage points:

| Predictor | Error |
| --- | ---: |
| Duration-only baseline | **13.8** |
| Constant response (other three litters) | 23.1 |
| This fit | 26.3 |
| Zero response | 36.9 |

By arm (my arithmetic on the same file, leave-one-litter-out constant from the
other three litters): the fit's control-arm error is 14.6 points against 8.0
for a constant; its treated-arm error is 12.3 against 16.3. So the model
predicts the treated endpoint a little better than a constant does and the
control endpoint worse.

The full-data fit selects rate 0.376 model units per hour and remaining
reception 0.75. Its largest training errors are 13.7 points for an arm and 26.9
points for an effect (041114_R5). Near-optimal candidates reach the upper rate
bound of 1.0 in four of the five fits, so the clock is not identified. The
bounded fit is also worse than the rejected v1 (cross-validated effect error
14.9 points). That is consistent with v1 having benefited from the starting
states above alpha that the bridge now excludes, though I did not test that
reading.

The assessment adds what my arithmetic did not reach. Raising the endpoint N
cut by 10% changes the fitted treated fraction in 041114_R5 from 0.84 to 0.29
(54.4 points), because 4 of 10 and 11 of 16 modelled cells in its two starting-
embryo trajectories sit just above the cut with low G. Separately, none of the
9,801 full-data grid candidates meets every limit (best worst-case discrepancy
21.05 points). So the misfit is entangled with a readout that turns a continuum
of model states into a binary marker class. I think this is the most useful
single diagnostic of the day.

## Concerns

1. **The next step is the third move of the failure into the measurement
   model.** After v1 the fix was the starting-state mapping; after the bridge it
   was the readout and its ceiling; after v2 the assessment proposes examining
   the cultured endpoint rule. Each is justified by evidence in hand
   (unreachable states, a 0.778 ceiling, a 54-point threshold jump). Together
   they mean the measurement model can absorb nearly any misfit, and with four
   litters and no concentration measurements, dynamics and measurement mapping
   are confounded at the endpoint. The assessment already rules out wider
   parameter sweeps. I would add a stop rule for the observation side too. Each
   iteration takes about a minute, so the risk is accumulating specification
   freedom, not compute.
2. **The per-litter gate is tighter than the data can resolve.** The declared
   limit is 10 points on each arm and on the effect. The calibration litters
   themselves differ by 29 points in effect within R5 (0.688 against 0.396),
   by 7 within R3 (0.161 against 0.231), and by 22 points in control endpoint
   (0.286 to 0.509). Four litters cannot separate a model error from litter
   noise at that tolerance, and the evaluation split has three litters on two
   dates. The README says inconclusive is a possible outcome, which is right,
   but I would add a noise floor to the report.
3. **The starting fraction does not order the endpoints.** The four litters'
   starting EPI fractions (0.024, 0.100, 0.125, 0.279) and their control
   endpoints (0.509, 0.286, 0.419, 0.400) are ranked almost oppositely. With
   n=4 this is descriptive only, but it means the model's main input (the
   starting profile) carries little information about the control endpoint in
   this dataset, and that a constant predicts the control arm better than the
   circuit. Failure of the control arm may say more about the data than about
   the circuit. The assessment's endpoint-threshold finding is a second,
   non-exclusive explanation.
4. **The bridge gate was easy.** The labels are the authors' automated
   classification (`Identity.km`) of the same two channels the rule uses, so
   a threshold pair reproducing them is nearly guaranteed. The assessment says
   this plainly ("agreement with that measurement procedure, not independent
   evidence of fate"); the README summary line reads more like progress than
   it is. The test does show the thresholds are stable across litters.
5. **A negative result is almost predetermined for late stages.** The model
   has no commitment, and calibration already fails early, so opening the late
   set could add little. The project's own rule says calibration failure means
   stop before evaluating late data. I agree and would hold to it.
6. **Neither strand tests the thesis.** Both strands of the day sit on one side
   of the coupling. A benchmark pass would validate an inherited circuit and a
   fitted clock; a fail would reject the same. Neither changes what the
   Gierer–Meinhardt or mechanics results mean.
7. **Provenance.** Ten days, 582 entries and every file of the benchmark are
   untracked. The benchmark is small, pinned and self-contained, so it is the
   cheapest thing to commit first.

## Recommendations

1. Keep the late set closed, and do the endpoint-rule assessment that the
   notes propose, since the 54-point jump makes it the best-supported next
   step. Put a stop rule on it now: one registered study, with a statement
   beforehand of which outcome would leave the kinetics rejected and which
   would leave this dataset unable to decide.
2. Separate dynamics from measurement where the data allow. One option is to
   let the control arm carry the endpoint rule and score only the treated-minus-
   control effect, which is the benchmark's primary outcome anyway. If the
   effect still cannot be fitted, accept "the ported circuit does not describe
   early response" as the identity-row result, and consider one documented
   stabilization mechanism without a fate lock.
3. Add a leave-one-litter-out constant baseline for each arm and a
   between-litter noise statement before the next run, so a fail can be read as
   model or noise.
4. Hold the junction line. The defect-recovery assessment already points to a
   consequence scorecard; the blocker it should address is the contact
   estimator (+33% area error, 64.7% retained across a one-width gap), not
   another phase correction.
5. Decide how the benchmark reconnects to the thesis. Commitment in embryos is
   position-dependent, so the natural next integration is to give the N/G
   circuit an inner/outer signal, which is also the first step toward the
   integrated model from the earlier review.
6. Commit and tag the benchmark and the day's studies.

## Limits

- I read the raw result first and the 17:34 assessment second; its numbers match
  mine. I did not repeat the Radau and BDF comparison, the independent review
  or the post hoc endpoint-threshold diagnostic that it reports.
- My per-arm figures are descriptive arithmetic on four litters, not an
  inference. They are on calibration data only.
- I did not read the Saiz et al. 2016 paper again today. The stage
  dependence and the label pipeline are as the project describes them.
- The timeline comes from file times and the notebook. There is no file
  activity between 11:44 and 15:36; that may be design work, not idle time.
- Other sessions edit this repository while I review; files changed after about
  17:35 are not reflected.

## Reproducibility

Per-arm figures come from `output/benchmarks/saiz2016-stage-response/bounded-response-v1/result.json`
on data4 (`cv_comparisons`, `baselines`, `fits`). The arithmetic script is in my
scratch directory, not the repository. The test run was

```
nice -n 19 python -m pytest -q tests/test_experimental_prediction_benchmark.py \
  tests/test_stage_response_calibration.py tests/test_observation_bridge.py \
  tests/test_bounded_response.py
```
