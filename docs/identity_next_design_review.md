# Design review: locate regulatory memory, divide an established state, and reverse instruction

This review was written before production outcomes for the next bounded battery,
14 November 2026. It recommends three complementary comparisons using the
qualified `independent-growing-identity-v1` cohort. It does not report a new
result, change kinetic coefficients, or authorize an outcome-dependent dose,
target, source subset or observation horizon.

The source supplies 24 independent simulated chemical preparations, two
contexts (shared and local ligand), and two inherited integration clocks. Its
growing arms already contain 64 compartments at time 150. Preparations are the
sampling units; cells, descendants, solvers, clocks and the two contexts are
nested or matched conditions. These are not independent embryos or new zygote
histories.

## Why these are the next comparisons

The preceding study establishes a selected G-to-N response in both growing
contexts, with N present at 150, 175 and 200 and substantial new N production.
Returning receptor gain to one does not restore the same ligand history as the
G sham: altered N can alter secretion and the surrounding signal. Persistence
therefore remains a property of a coupled cell-signaling system until the
received inputs are matched explicitly.

The previous second division occurred at 125, before formal N verification at
150. A later birth is needed to ask whether an already established N profile
survives division. Finally, the latest growing assay instructed only G-to-N;
the reciprocal direction must be challenged in the same formation framework
before interpreting this as symmetric plasticity.

## 1. Cross the intracellular starting state with its received ligand history

Use all 24 preparations in each growing context and both source clocks. Fork
the exact whole-population sham and pulse states at 150. They have the same
capacities, compartment indices, geometry and ancestry, but different chemical
states and potentially different physical ligand fields. Cross each start
with each of two donor histories: the natural continuation of that
preparation's sham source and the natural continuation of its pulse source.
Thus the four arms are sham-state/sham-history, sham-state/pulse-history,
pulse-state/sham-history and pulse-state/pulse-history.

Implement the donor and recipient as a joint one-way system during 150–200.
The donor obeys the unchanged full endogenous equations, including its own
receptor input, secretion, turnover and conservative exchange. Each recipient
receives the corresponding donor compartment's instantaneous physical ligand
as receptor input. The recipient's own physical ligand, gene states, secretion,
transport and all inherited counters still evolve. No ligand is overwritten,
washed, added to a hidden reservoir or transferred across different capacities.
The donor cannot read the recipient. This avoids interpolation of sparsely
saved donor trajectories and preserves a physical endogenous donor history.

For the two diagonal arms, exact source copies plus the same equations imply
self replay: donor and recipient should reproduce the corresponding natural
continuation within the registered numerical tolerance. Verify this against
the held 150–200 source paths, not just against another implementation of the
new wrapper. Also verify the structural derivative: recipient intracellular
rates have zero derivative with respect to recipient physical ligand when
the donor input is imposed, and all donor derivatives with respect to
recipient coordinates are zero.

Use the original challenge-parent identities and all their current target
descendants. Under each fixed donor history, compare the G-sham and N-pulse
recipient starts at the original late observation windows, 175 and 200. Retain
the strict bands, normalized continuous distances and counter-subtracted new
dominant-marker production. A regenerated G/N distinction under an identical
received history supports conditional intracellular storage. Convergence of
both starts to a history-selected profile supports input-dependent selection.
Persistence under one history but not the other indicates conditional
hysteresis. Mixed or nonsettled responses stay unresolved.

The donor input is spatially indexed: every corresponding receiver gets the
same input across the state comparison, but different receiver indices need
not receive the same input. Do not call this a spatially uniform common
garden, ligand-independent autonomy, isolated autocrine survival or proof that
all memory in the natural tissue is intracellular. Whole-population source
differences cannot affect a recipient cell through its neighbors once every
receptor input is supplied one way from the donor; the mathematical
decoupling must be checked rather than merely asserted.

There are 24 preparations × two contexts × two source clocks × four crossed
arms × two solvers = **768 joint donor/recipient paths**. These are 768
computational conditions, not 768 independent histories. The predetermined
forecast is that some switched N profiles can persist under the G-sham input,
because the unchanged circuit has verified multistable fixed-input regimes.
It is not a guarantee: the exact donor history and new source states may leave
that regime. No new signal amplitude or constant common input is to be chosen
after those outcomes.

The [source-only forecast receipt](identity_next_forecast_precheck.json),
computed before new outcomes without integration or root search, finds that
every accepted 150–200 donor ligand knot in the selected target channels lies
between the previously verified G-biased lower fold (0.0533217456) and N-biased
upper fold (0.1031557636). Across both clocks and both solvers, shared-sham
inputs span 0.0592397–0.0664327, shared-pulse 0.0616396–0.0694500,
local-sham 0.0574426–0.0730676, and local-pulse 0.0809234–0.0992845.
Each range contains 96 computational source paths from the same 24
preparations. These are accepted-knot ranges, not continuous-time extrema or
strict-band boundaries. They strengthen the pre-outcome expectation of
conditional dual retention; such an outcome would locate storage under
permissive input, rather than discover signal-independent autonomy.

## 2. Divide after N has been established

Use fixed preparation IDs **0–5**, chosen before new continuation outcomes,
in both growing contexts. From time 200 continue both the original verified
N-pulse state and its same-index G-sham state. For each, compare an undivided
natural continuation, a whole-population birth at 225 with natural reception,
and that same birth with one-way reception from a matched undivided natural
donor. After birth each daughter reads its corresponding maternal donor
channel. This third arm holds the received input history fixed while the
recipient divides, separating division under a fixed history from the change
in received signal caused by birth-dependent transport and secretion.
Observe the ten-unit windows ending 225, 250 and 300. The 225 window lies
entirely before birth and must be interpreted as a pre-event observation;
state, capacities and stock measurements immediately after the event are
stored separately.

No opposing instruction is applied in this comparison; receptor input is
natural in the first two arms and supplied by the matched endogenous donor
in the replayed-birth control. The birth maps 64 compartments to 128 using the
same conservative concentration-copy rule: daughter capacities are 0.45 and
0.55 of maternal capacity, concentrations and ERK activity are copied, and
all amount origins, production/loss/exchange counters and signed earlier
stochastic offsets partition in those fractions. Total capacity remains 16.
The local transport graph is rebuilt from the declared material-ring law;
the shared arm retains volume-weighted finite pooling.

Track every descendant of the original selected current challenge parent,
including the two established target cells already present at 200 and their
four descendants after 225. Require the original N profile before birth,
late daughter N retention and counter-subtracted newly produced N after
birth. Report continuous daughter–mother and divided–undivided differences,
sister dispersion and G-sham behavior alongside the binary criteria. A failed
225 profile remains in the fixed six-preparation denominator; do not replace
the preparation or redefine eligibility using the prebirth outcome.

The source's helper stores division paths in fixed-width `U2`, which is
sufficient for its two births but would truncate a third lineage bit. The
new wrapper must widen the path representation dynamically and test unique
three-bit lineage paths. Do not change the held source helper or silently
lose lineage fields. The original 16-cell ancestor, current challenge parent
and immediately preceding mother are distinct identifiers.

There are six preparations × two contexts × two source clocks × two source
states × three count/input arms × two solvers = **288 paths**, each split at 225.
The same six preparations occur in both contexts; this is not an independent
twelve-preparation cohort. The forecast is that regenerated N often survives
this conservative birth, but this is conditional state inheritance under
ongoing population signaling. Concentration copying imposes the immediate
daughter state; persistence after new production and the changed transport
environment is the nontrivial outcome. This is not asymmetric molecular
partition, mechanical cytokinesis or a calibrated biological lineage.

## 3. Use the already qualified reciprocal N-to-G cue

Return to the original time-100 growing prefixes for all 24 preparations in
each context. Select the lowest current cell index that is strict N in both
90 and 100 windows at both inherited clocks. This is a new prefix-only target
rule, independent of the old G target and independent of any response to the
new cue. No eligible N target means an empty cue mask and an explicit
ineligible outcome in the all-24 denominator, never a replacement target.

For that current cell and its later descendants, compare natural reception
with **S = F + 0.12 during 100 ≤ t < 150**, followed by natural S = F until
200. All other cells always read their own natural F. Retain the birth at
125, full endogenous ligand dynamics, unchanged kinetics and the same
observation windows ending 150, 175 and 200. The offset is an imposed
receptor instruction, not ligand added to the physical amount budget.

This offset and 50-unit exposure are taken unchanged from the qualified
`local-profile-challenge-accuracy-v1` experiment, where local opposing
instructions were effective in both directions in all 24 reused
preparations. Its independent state map places the fixed-input N-branch fold
at approximately 0.1031557636; physical F ≥ 0 makes the high input at least
0.12. That motivates the candidate but does not guarantee switching in a
different growing preparation. It is neither an experimentally calibrated
dose nor a newly optimized reciprocal gain. No post-outcome increase is
permitted.

Mirror the original G-to-N causal criterion: every selected descendant must
be strict G at 150 while its matched sham remains N, with the required signed
normalized G increase, N decrease and profile displacement. Recovery requires
return to N at 175 and 200 with the registered proximity and regeneration
conditions; persistent rewriting requires regenerated G at both later
windows and stable N shams. Opposite-band responses with failed shams are
reported separately from cue-caused switching. Empty targets, ineffective
instructions, C/Other profiles and source-sensitive outcomes remain visible.

There are 24 preparations × two contexts × two source clocks × two cue arms
× two solvers = **384 paths**. Sham paths can be reused only if exact source,
equations, physical histories and new target-independent observations match;
target metadata must still identify the newly selected N family correctly.
The earlier fixed-ring result predicts that an effective high cue can produce
G, with less consistent late G retention than the low cue's N retention.
That prediction is qualitative and must not become an acceptance condition.

## Shared qualification and interpretation gates

- Preserve both raw inherited source clocks separately, both BDF/Radau
  solvers and the qualified source tolerances. Never average source states.
- Bind source files, source manifest, old qualification records, full
  augmented checkpoints, capacities, lineage metadata and the new frozen
  protocol by hashes before production.
- Retain the original G/N normalization and strict bands, ten-unit window
  integrals, signed displacement rules, full-state proximity checks and
  actual-stock regeneration accounting. Subtract inherited production
  counters; a small post-switch stock alone must not make regeneration pass.
- Check conservative division and budgets, natural-versus-imposed reception,
  all accepted/sampled state finiteness, independent rate/Jacobian probes,
  exact event boundaries, and window reconstruction. Solve comparisons
  require zero categorical disagreement; source-clock decision disagreement
  remains explicit rather than being hidden by aggregate agreement.
- The replay certificate is a new numerical requirement: independently
  reconstruct the donor→receiver block structure and the two diagonal
  self-replay conditions. The receiver's physical F is not its supplied S.
- Use a saved-data reader independent of producer summary code. Deliberately
  falsify exact reported outcome counts in private copies and verify that
  the audit rejects them. Preserve the original output and all parents.
- Keep all-24 yields for comparisons 1 and 3 and all-six yields for
  comparison 2, plus explicit conditional denominators. Do not pool contexts,
  clocks, directions or descendants as independent observations.
- Stop after these fixed comparisons. A numerical failure calls for a
  declared method correction and qualification, not a scientific rescue.
  Scientific nulls, source sensitivity and ineffective instructions are
  valid results. No extra model, dose, duration or seed is added to obtain
  autonomous identity.

These comparisons address regulatory memory, state inheritance and
bidirectional rewriting. They do not by themselves complete experimental
prediction or reintroduce moving 3D tissue. An experimentally reserved
observable still needs its measurement and timescale mapping; 3D integration
still depends on qualified mechanics and contact transport. Those priorities
can receive explicit readiness assessments in the same work session without
being relabelled as completed experiments.

## Held evidence used to choose the comparisons

- [Independent growing-cohort assessment](independent_growing_identity_assessment.md):
  source qualification, selected-state persistence and current limitations.
- [Original growing challenge](growing_identity_challenge.md):
  unchanged targets, bands, conservative births and response accounting.
- [Local profile challenge](local_profile_challenge.md) and
  [qualified result](local_profile_challenge_assessment.md): fixed high offset,
  fixed duration and reciprocal efficacy in the older fixed-ring preparation.
- [State-map assessment](identity_state_map_assessment.md): verified fixed-input
  folds and stable alternatives, with bounded-search coverage limits.
- [Intrinsic-memory method](intrinsic_memory.md) and
  [division-memory assessment](division_memory_assessment.md): distinction
  between conditional intracellular storage, closed-cell survival, finite
  division retention and biological identity.
