# First-half input can leave a response after replacement by noise-free input

Completed 13 November 2026. All **19 numerical gates and 1,751 independent
reconstruction checks pass**. The two-worker study took **413.59 seconds
(6.9 minutes)** before final audit/rendering. All 21 focused preflight tests
passed. [Fixed method](noise_input_window.md),
[protocol](noise_input_window_protocol.json).

## Intervention and scope

All four host probes have G/N/R expression noise off. They share the original
host state at t=100, and read the noisy or noise-free live reference-host ligand
at every Euler substep. Reference tissues retain full ligand production,
degradation and conservative exchange; probes cannot alter those tissues.
Here noise-free means withdrawal of future reference noise from the same
stochastic t=100 preparation, not development from a noise-free zygote.

Full-noisy and noise-free controls never switch. Early-only reads noisy input
over 100–200 and noise-free input over 200–300. Late-only reverses that order.
The switch at 200 gives both restricted schedules 100 units of noisy input.
It does not reset probe state or interpolate the signal. This fixed midpoint
is not a boundary between all pre-transition and post-transition donor input.

The analysis reuses the same **24 paired stochastic preparation families**,
two topologies, noise scales 300/100 and original timesteps. These schedules
add zero independent developmental histories. Parent outcomes and exploratory
timing were known before registration; this is a bounded model-internal test.

## Enclosed hosts: early exposure leaves a retained conditional response

Counts outside the original N-dominant band, using the original ten-unit
G/N-window definition:

| Reference-input schedule | Ω=300 at 200 | Ω=300 at 300 | Ω=100 at 200 | Ω=100 at 300 |
|---|---:|---:|---:|---:|
| Full noisy | 14/24 | 19/24 | 14/24 | 13/24 |
| Noise-free throughout | 0/24 | 0/24 | 0/24 | 0/24 |
| Early-only, 100–200 | 14/24 | **17/24** | 14/24 | **14/24** |
| Late-only, 200–300 | 0/24 | **8/24** | 0/24 | **1/24** |

At t=200 the early-only probes exactly match full-noisy controls; late-only
probes exactly match noise-free controls. This holds at every pre-switch
integration step, not only at the readout.

All 14 enclosed early-only probes outside N dominance at the switch are also
outside at the final readout at each scale. Three additional scale-300 probes
leave the band by the final readout despite replacement of the noisy input.
The scale-300 early-only endpoint has 17 G-dominant and seven N-dominant probes;
the scale-100 endpoint has 14 of each. Thus these endpoint departures are
G-dominant profiles, rather than the mostly coactive profiles in natural noisy
coupled hosts. This is agreement at two windowed readouts, not a claim of
uninterrupted band occupancy, permanent commitment or a new biological identity.

The early-only endpoint follows 100 units of noise-free continuation input.
Continued access to the noisy reference history after 200 is therefore not
necessary for those retained conditional responses. The late-only endpoint
is still on exposure; it does not measure persistence after late withdrawal.

## Paired comparisons retain the mixed and null results

At t=300, finest-step enclosed loss-fraction differences:

| Contrast | Ω=300 mean ± paired SE | Resolved? | Ω=100 mean ± paired SE | Resolved? |
|---|---:|---|---:|---|
| Early-only minus noise-free | +0.7083 ± 0.0948 | Yes | +0.5833 ± 0.1028 | Yes |
| Late-only minus noise-free | +0.3333 ± 0.0983 | Yes | +0.0417 ± 0.0417 | No |
| Early-only minus late-only | +0.3750 ± 0.1320 | Yes | +0.5417 ± 0.1039 | Yes |
| Early-only minus full noisy | -0.0833 ± 0.0576 | No | +0.0417 ± 0.0417 | No |
| Late-only minus full noisy | -0.4583 ± 0.1039 | Yes | -0.5000 ± 0.1043 | Yes |

The fixed descriptive rule requires absolute mean ≥0.25 and greater than two
paired SE. These flags are not hypothesis-test p-values. Early-only versus
full-noisy being unresolved does not establish equivalence: at scale 300 two
full-noisy responders are absent after early-only exposure; at 100 early-only
has one additional responder. Early versus late also differs by individual
preparation: at scale 300 eleven respond only to early and two only to late;
at 100 thirteen respond only to early and none only to late.

All scale-300 one-sided probes remain N-dominant. At scale 100 their losses
at 300 are 2/24 full-noisy, 0/24 noise-free, 1/24 early-only and 1/24 late-only;
none of the registered one-sided contrasts is resolved. Retain this small
response rather than calling the one-sided control perfectly insensitive.

![Equal-duration input windows](images/noise-input-window.png)

All 24 preparations remain in each denominator. Top panels are immediately
before any replacement update; bottom panels are 100 units later. The figure
shows the finest step; both steps give identical individual activity-band
codes at both readouts. Scales and schedules are paired, not extra replicates.

## What the result explains and what it does not

The first half of the realized noisy signal history can establish a conditional
G-dominant response that is still present after replacement by the corresponding
noise-free continuation. Early and late histories are not interchangeable even
with equal exposure durations. The assay identifies a first-half influence
that can outlast that input; it does not locate that influence before or after
the donor's own transition.

It does **not** identify a pure noise-variance mechanism. Histories differ in
mean, drift and excursions, and include donor secretion feedback. The host's
state at 200 differs between schedules, so this comparison cannot isolate
ligand timing independently of accumulated intracellular state. The reference
host can already change before the midpoint or its categorical departure.

Most importantly, the noise-free reference host continues its own N-dependent
secretion. A G-dominant probe does not reduce that reference secretion. The
continued ligand environment can support its profile, and reinstating the
probe's own ligand feedback could change the outcome. Do not transfer these
conditional-probe counts to fully coupled tissue, infer autonomous memory or
claim natural cell-type proportions, inheritance, mechanics or 3D development.
Noise and time units remain uncalibrated; no new experimental validation.

## Numerical and provenance evidence

- All finite/nonnegative state and bounded-activity gates pass.
- Parent reference and full-history/noise-free deterministic probe replay
  discrepancies are exactly zero. Initial states/maps, all-step pre-switch
  shams and saved input selection are exact. The switch preserves host state.
- Maximum relative reference ligand-budget residual is **1.18e-12** and
  conservative transport-sum residual **1.82e-17**, below their fixed limits.
- Both timesteps give identical individual bands and resolved-contrast flags
  at 200 and 300. Fraction differences are zero; maximum normalized mean G/N
  difference is **0.0023364**, below 0.05. No exact-onset claim is made.
- The independent reader imports no producer analysis and performs no new
  integration. It reconstructs maps, switch semantics, saved controls, activity
  bands, signed contrasts, gates, sampled budgets and hashes. Unsaved substep
  extrema remain producer records, covered separately by manufactured tests.
- All **25 manifested files**, parent and live/snapshot source hashes match.
  A read-only audit rerun again passes all 1,751 checks. There is no failure
  record. The figure was visually inspected and copied unchanged into docs.
  Immutable receipts retain their earlier false visual-review flag.

## Next decision

Close this fixed window matrix without a switch-time sweep. The unresolved
transfer question is whether persistence survives **restoring host-to-ligand
feedback**. The next candidate is a matched control initialized from the same
probe profile and local ligand state, comparing continued reference replay
with restored host secretion and full coupled ligand dynamics. Its tissue
initialization and source matching need registration before integration.
Simply withdrawing noise in a natural host at 200 would address a related
question, but its earlier host noise and chemical state differ from these
probes; it would not isolate feedback restoration. No follow-up is launched
here.

Subsequent follow-up, 13 November: the authorized
[matched secretion-feedback test is complete](host_secretion_feedback_assessment.md).
Restoring the host source eliminates the strict G-band label but leaves a
graded G-high/N-low state in all original enclosed responders. The original
conditional result remains valid; its categorical profile does not transfer
unchanged to the fully coupled source law. Other does not define a new identity.

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-input-window-v1`.

- Result SHA-256: `386d37d016beb07524d519e29a6ea84700316c29f60708081fa7115f24e98f0e`.
- Independent audit SHA-256: `f980307a18ef1deadd00d98bce6f9d441f4a5710f300cbdb415b7b12d6a9dfd3`.
- Sources: `benchmarks/stage_response/noise_input_window*.py`.
- Tests: `tests/test_noise_input_window.py` and the preceding crossover suite.
