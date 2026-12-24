# Review of the enclosure mechanism chain (12–13 November)

Reviewer: Claude session, 13 November 2026.

## Forecast for `noise-input-window-v1`, written before I opened its results

Written at 19:21 EST on 13 November. The run had finished a few minutes
earlier, so this is not a prospective registration; I had not opened its
result, arrays, figure or assessment when I wrote it.
It follows from the threshold finding in section 1 below.

Hosts outside the N-dominant band at time 300, enclosed topology:

| Schedule | Ω=300 | Ω=100 |
|---|---:|---:|
| Early-only | 13 to 17 of 24 | 10 to 14 of 24 |
| Late-only | 0 to 5 of 24 | 0 to 2 of 24 |

Reasoning: a noise-free host leaves when the noisy input stays above about
0.1032 for long enough; in the parent run that happens before time 200 in 15
and 14 preparations. Once G-dominant the host stays so at the noise-free input
(hysteresis). After time 200 the noisy input is mostly the low post-departure
input (about 0.06), which cannot push a fresh host over the threshold.
One-sided: at most 2 of 24 in any schedule.

Outcome (opened afterwards): early-only 17 and 14 (inside both ranges, at the
top); late-only 8 and 1 (Ω=300 above my range, Ω=100 inside); one-sided at
most 2. My late-only reasoning was wrong at Ω=300: 14 donors had not yet left
by time 200, so the noisy input was still near the threshold there. All 8
late-only losers come from those 14 preparations.

## Scope

Five studies run after `noise-ring-enclosure-v1`, all on the same 24 prepared
populations: `noise-enclosure-numerics-v1`, `noise-enclosure-mechanism-v1`,
`noise-host-input-cross-v1`, `noise-transition-timing-v1` (saved data only)
and `noise-input-window-v1` (finished during this review; I checked its counts
and gates; its written assessment appeared at 19:23 and I only skimmed it).

I read the protocols, method notes, assessments and the numerics and crossover
producers, recounted the main tables from the saved arrays with my own scripts,
and ran the five new test files (52 pass). I changed no project file other
than this review. Scratch scripts are in the session scratchpad.

## Verdict

The numbers are right and the write-ups are careful about what replay probes
can and cannot show. The main gap is one missing fact that reorganises the
interpretation of all four mechanism studies: **the enclosed host sits within
about 0.05% of a deterministic switching threshold in ligand input.** With
that fact, most of the chain's results follow from a single picture, and two
statements in the assessments need rewording.

## 1. The enclosed host is at the edge of a fold (new, scratch calculation)

Holding the ligand input S constant and integrating the single-cell equations
from an enclosed host's starting state (Euler, step 0.02, to time 20,000):

| Constant input | Final state |
|---|---|
| ≤ 0.10315 | N-dominant (N/B 0.96) |
| ≥ 0.103175 | G-dominant (N/B 0.015, G/B 0.96) |

Saved inputs in the noise-free reference populations, times 251–300:

| Host context | Input | Distance below threshold |
|---|---:|---:|
| Enclosed | 0.10312 (both sizes) | 0.03 to 0.06% |
| One side | 0.0944 | 8.5% |

The noise-free enclosed population is stationary (input drift about 3e-11 per
time unit over 280–300), so "no deterministic switching" is not a horizon
artefact. It is, however, true by a margin of a few parts in ten thousand.

Consequences:

- **"Depends on ongoing noise"** (mechanism study) is correct for these exact
  parameters, but any small change in conductance, ligand loss, secretion or
  neighbour state could move the enclosed input across the threshold and make
  the loss deterministic. The statement should carry that qualifier.
- **The "signal-history route"** (crossover) is largely a mean shift across
  this threshold, not a fluctuation effect. Before the first departure, the
  noisy enclosed input averages 0.1050 (Ω=300) and 0.1049 (Ω=100), about 1.7%
  above the threshold; at time 125, 19 of 24 noisy inputs at Ω=300 are above
  it. Preparations whose input is above threshold throughout lose the
  noise-free probe by time 147; those with roughly a third of samples above
  lose it late or not at all. The assessment says histories differ "in mean
  and drift"; the sharper statement is that the mean is on the other side of
  a deterministic threshold.
- **One-sided resistance** is the 8.5% margin.
- **Strong dependence on system size** in the parent study is what a near-zero
  barrier predicts.
- **Probes go G-dominant while coupled hosts go coactive** because a probe's
  input does not fall when it switches. After a donor departs, the input falls
  to about 0.061 within 15–40 time units.

Limits of this calculation: one starting state, Euler only, threshold bracket
of 2.5e-5, not registered, and I have not determined why the coupled state
sits so close to the fold (the host's own secretion feedback is a candidate).
It should be repeated properly before being cited.

## 2. Timing analysis: the censored cases are informative

I reproduce the primary table exactly (finest step): probe first 12 and 12,
donor first 0 and 0, one tie at Ω=100. But the "censored" rows are not
neutral:

| Enclosed, finest step | Ω=300 | Ω=100 |
|---|---:|---:|
| Both depart, probe first | 12 | 12 |
| Both depart, same sample | 0 | 1 |
| Only the donor departs | 5 | 10 |
| Only the probe departs | 7 | 1 |

Once a donor departs, the input the probe reads drops about 40% below the
threshold, so a probe that has not yet left almost cannot leave afterwards.
"Donor before probe: 0/24" is therefore close to forced by the design. The
donor-only cases are the cases where the donor went first. A fairer summary is
probe first or only in 19 and 13, donor first or only in 5 and 10.

What survives: a noise-free probe often leaves before its donor has left, so
the response is not just downstream of the donor's exit. What does not: the
0/24 reverse count and the median leads (42 and 35 units), which are
conditioned on the probe leaving at all.

The marker-sensitivity caveats in the assessment are appropriate and I have
nothing to add to them.

## 3. Numerics check

- Brownian bridge is correct: halves and quarters sum to the parent increment
  with unit variance (checked algebraically in `bridge`).
- The step-h run reproduces my `noise-ring-enclosure-v1` window means for the
  24 selected populations with zero difference; the selection rule gives the
  same 24 IDs when I apply it independently.
- 17/24 and 23/24 recounted for all four executions; controls all zero.
- The limits (0.125 in fractions) are loose, but observed disagreement is
  zero, so nothing rests on them.
- As the assessment says, this qualifies the response from fixed starts, not
  formation. Given section 1, timestep convergence of a near-threshold escape
  rate was the right thing to worry about, and it holds here.

## 4. Noise withdrawal and input replay

Counts recounted (17/0/0/17 and 23/0/0/23 with noise; all zero without). The
assessment already states that exact transfer under replay follows from the
update rule and is a control, not a discovery. I agree. The only addition is
the threshold qualifier in section 1.

## 5. Crossover

All 16 counts and all four band mixtures recounted from `h4-probe.npz`.
The assessment's caution about probe G-dominant fractions is right. Two
wording points:

- "Distinct routes" suggests two mechanisms. Section 1 suggests one: crossing
  the same fold, either by host fluctuations at a sub-threshold input or by an
  input whose mean is above threshold.
- At Ω=300 host noise does not add to the noisy input (17 against 19). In the
  paired event data the noise-free probe leaves earlier than the noisy donor
  under the same input far more often than the reverse. I do not have an
  explanation and did not test one.

## 6. Input-window study (counts only)

Gates pass; both steps give identical counts; I recounted nothing beyond
reading `result.json` and the saved host codes. Post hoc, against the
threshold: all 8 late-only losers at Ω=300 have at least 21 of 100 post-200
samples above 0.10316; 13 of 16 non-losers have 14 or fewer, but three have
26 to 30, so time above threshold does not separate them cleanly. Early-only
gains 3 hosts between 200 and 300 at Ω=300 under the noise-free input, which
is what a host already in transit does when the chase input is itself at the
edge of the fold. "Retained response" here is hysteresis of a bistable cell.

## 7. Process

- Registration before outcomes, preserved gates and independent readers are
  all in place. Five studies on the same 24 preparations add no replication,
  and each assessment says so.
- The chain went five steps of replay design before a constant-input scan
  that takes seconds. A deterministic check of where the fixed points are
  should come before the next stochastic intervention.
- `docs/current_state.md` items 23–27 are present; item 27 was being written
  while I reviewed.

## Suggested next step (not launched)

A registered, noise-free calculation: the single-cell fold in input, and the
steady enclosed and one-sided inputs, as conductance and the number of
N-dominant neighbours vary (ring degree 2, then 3–6 neighbours on a simple
graph). This says whether the enclosure effect is a tuned coincidence at
conductance 0.0825 or a robust consequence of N-dominant cells raising each
other's input, and it bears directly on what "enclosed" means in an embryo.

## Later note, same evening: correction to section 1

The registered scan `enclosure-fold-v1` (`docs/enclosure_fold_assessment.md`)
confirms the threshold (0.103155) and the 0.055% margin, but corrects one
consequence I drew. I wrote that a small change in conductance could make the
loss deterministic. It does not: without noise the ring host is not lost at
any conductance from 0.25 to 2.0 times the reference. The coupled host passes
the one-cell threshold smoothly, apparently held by its own secretion
feedback. "Depends on ongoing noise" therefore needs no fragility qualifier
for conductance. The points about the signal-history route being a mean shift
above the one-cell threshold, and about probes lacking feedback, stand and are
strengthened.
