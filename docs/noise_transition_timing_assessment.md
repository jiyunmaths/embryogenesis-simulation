# Early input differences precede many transitions; the large late input decline follows donor departure

Completed 13 November 2026. This **exploratory saved-data analysis** uses no new
integrations, histories, parameter fits or signal interpolation. All **17,924
independent reconstruction checks** pass. The calculation took **0.74 seconds**;
auditing and rendering took additional time. Ten manufactured tests passed
before execution. [Fixed method](noise_transition_timing.md),
[protocol](noise_transition_timing_protocol.json).

## Question and timing definition

The crossover showed that a noise-free host can respond to a noisy reference
input. That input also contains the donor host's own state/secretion feedback.
We therefore asked whether the response follows the donor's transition or can
begin earlier.

Retain the same 24 preparations, both original timesteps, scales 300/100 and
enclosed/one-sided contexts. Primary departure is the first run of five
consecutive saved observations outside the N-dominant band. Input/profile
markers require sustained 5% changes; registered sensitivities use 2.5%/10%
markers or three/ten observations. Original endpoint bands and kinetics are
unchanged. Every event has a run-start interval and a later confirmation time.

Saved cadence is one model-time unit. For ordering, take the union of each
event's intervals across the two timesteps. Count an order only when both
events are observed at both steps with nonoverlapping intervals. Censored and
inconsistent cases stay in the denominator of 24. This is not substep timing,
permanent commitment, or an independent prospective mechanism prediction.

## Main result: conditional probes often depart before their donors

| Enclosed-context primary comparison | Ω=300 | Ω=100 |
|---|---:|---:|
| Noise-free probe departs before noisy donor | 12/24 | 12/24 |
| Donor departs before probe | 0/24 | 0/24 |
| Timing intervals overlap | 0/24 | 1/24 |
| One or both events censored | 12/24 | 11/24 |
| Median probe lead among jointly observed pairs | 42 units, 12 pairs | 35 units, 13 pairs |

Thus the conditional probe response cannot generally be described as merely
following the donor's completed departure from N dominance. The replay can
produce a sustained probe response before that donor band event. However, the
donor can change its molecular state and secretion before crossing this band
boundary; this does not rule out earlier feedback contributions to the input.

The direction is relatively stable under the fixed sensitivities. At scale 300
all five settings retain 12 probe-before-donor pairs and no reverse pairs.
At 100 they retain 11–12 probe-before-donor pairs, at most one reverse pair and
one overlap; remaining cases stay censored. The median lag depends on dwell
choice, so it is not a universal response time.

The primary analysis observes 14 sustained noise-free-probe departures at scale
100, while the registered endpoint assay has 13 hosts outside N dominance.
Original population 6 departs and returns to the N band by the final saved
sample. First sustained departure and late endpoint classification answer
different questions; the earlier endpoint result is not revised.

## Input divergence is often early, but marker-sensitive

With the primary 5% marker, noisy versus noise-free input divergence precedes
donor departure in **16/24** preparations at scale 300 and **22/24** at 100.
The reverse occurs in one case at each scale; seven and one are censored.
Median donor lags among jointly observed pairs are 51 and 43 model-time units.

The input marker precedes noise-free probe departure in 15/24 and 14/24 cases;
the reverse occurs in four and zero, with five and ten censored. This does not
support assigning one common input threshold to every probe response.

At a 10% marker, input-before-donor counts fall to 9/24 and 16/24, while reverse
counts rise to eight and seven. At scale 300 the input-versus-probe ordering
changes from 15 input-first / 4 probe-first at 5% to 4 / 13 at 10%. The smaller
2.5% marker generally occurs earlier. A marker is a descriptive landmark,
not an identified receptor threshold or the first causal signal change.

Ordering between the donor's 5%-normalized G/N profile divergence and input
divergence is also sensitive to marker/dwell choices. Neither observable can
be assigned a universal microscopic precedence from these saved samples.

![Timing and sensitivity](images/noise-transition-timing.png)

The stacked bars retain all 24 cases. A/B labels identify each comparison;
gray cases are censored rather than evidence for either order. The different
marker settings reuse the same preparations and add no replication.

## The late decline is associated with the donor's state/secretion change

The noisy input's sustained fall below its own starting level occurs **after
donor N-band departure in all 17/17 jointly observed pairs at scale 300 and
23/23 at 100**, with no reversed pairs. Seven and one remaining preparations
are censored. The median delay from donor departure to this input-drop marker
is ten and eight model-time units. The direction holds across all five fixed
marker/dwell settings.

This late drop is distinct from the early divergence of noisy and noise-free
input histories. Both can occur in the same trajectory.

Ten saved samples immediately before and ten beginning at donor departure give
the following means, using the 17 and 23 preparations with complete windows:

| Quantity, noisy reference host | Ω=300 before → after | Ω=100 before → after |
|---|---|---|
| Ligand input | 0.10237 → 0.08930 | 0.10306 → 0.08936 |
| Host secretion rate | 0.00814 → 0.00464 | 0.00910 → 0.00378 |
| Net neighbor exchange rate | -0.000567 → +0.000977 | -0.000682 → +0.000973 |

Rates are evaluated from the pinned model equations at saved states. They are
not integrated flux estimates or measured physical rates. Secretion decreases
with N by the imposed source law; net exchange becomes inward and partially
offsets that local source decline. Matched noise-free reference input and
secretion change comparatively little over the same absolute windows.

A secretion-drop marker can precede N-band exit because N activity begins to
change before the categorical band boundary. This reinforces why a band event
cannot be treated as the first molecular change. The rate balance and temporal
association support a secretion-feedback interpretation of the late decline,
but do not replace a secretion intervention.

![Fixed original population 0](images/noise-transition-timing-trace.png)

The trace was selected by smallest original ID before timing calculation.
It is illustrative, not the whole cohort: its scale-100 noise-free probe does
not depart, although other preparations do. All event records remain exported.

## Verification and limits

Endpoint agreement does not imply convergence of first-passage times. Six
observed primary event times differ between timesteps, by up to nine model-time
units; primary event presence agrees throughout. Across all sensitivity settings,
one event-presence disagreement occurs and the largest observed timing difference
is 44 units (a one-sided secretion marker). The joint interval unions retain
these discrepancies. This analysis does not qualify exact onset times to the
one-unit sampling cadence.

The result contains **960 per-case timing records**, **3,360 joint-step order
records** and every registered sensitivity, with matched phase summaries.
Independent plain-loop reconstruction checks all events, interval unions,
summaries, instantaneous source/exchange calculations, CSV exports and hashes.
It imports no producer analysis and performs no integration.

All **15 new manifested files**, pinned parent hashes and live/snapshot analysis
sources match. A read-only audit rerun again passes all 17,924 checks. Both
figures were visually inspected and copied unchanged into this document.
Automatic receipts retain their earlier false visual-review flag; parent arrays,
classifications and scientific receipts are unchanged.

These are 24 paired reused stochastic preparations and zero new developmental
histories. Noise, time and activity units remain uncalibrated. Timing thresholds
were fixed before this analysis, but parent outcomes were already known. The
analysis establishes descriptive orderings, not a pure ligand-variance effect,
neighbors-only mechanism, biological lineage transition or autonomous identity.

## Next decision

Close this timing analysis. The evidence favors distinguishing **early input
differences** from **later donor-secretion feedback**, rather than treating the
entire replay as either an initiating cause or a downstream consequence.
A bounded early-only versus late-only input replay, with full-history and
noise-free controls, would now test which portion is sufficient for a retained
conditional response. Its switch rule and signal handling must be registered
before integration. No such simulation is launched by this analysis.

Subsequent follow-up, 13 November: the authorized
[fixed-midpoint input-window study is complete](noise_input_window_assessment.md).
Equal-duration first-half input leaves a response after noise-free replacement
in many deterministic probes. This remains conditional because probes cannot
change their reference ligand supply; it is not autonomous tissue memory.

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-transition-timing-v1`.

- Result SHA-256: `44dd5851fe686f8fa1bb59e8037044cf069c5be08eeec433fc2fe57eaae46fd2`.
- Independent audit SHA-256: `6c17ad9b4e4775ced895ccc7f61059f53af9a899594fe7a44213536aa7c63b88`.
- Sources: `benchmarks/stage_response/noise_transition_timing*.py`.
- Tests: `tests/test_noise_transition_timing.py`.
