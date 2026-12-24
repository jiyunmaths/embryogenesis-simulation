# Bounded item 3: local instruction during ongoing division

**Design proposal, 2026-11-14. Not registered and not a scientific result.**
No new integration was used to write this proposal. Previously qualified source
files and study roots remain unchanged. Root decisions incorporated here are:
new matched prefixes using the current fresh maternal/temporal seeds; a target
that is one current cell at time 100; only the first cleavage is stochastic.

## Question and claim boundary

Can a strict G profile that formed during a noisy 16-to-32 expansion be driven
into strict N by a local reception pulse, inherited across the next cleavage,
and then recover G or maintain N after the pulse is withdrawn? Shared ligand
and an undivided population provide matched comparators. This asks about a
regulatory profile on a changing conservative compartment ring. It does not
simulate physical cell movement, mechanical cytokinesis, new zygote histories,
or experimentally calibrated cell identity.

The newly qualified restoration result motivates this step without replacing
its controls: restoration supported four of eight challenged G-family returns
with and without a second birth, whereas maintained rewiring supported none.
The proposed experiment instead applies an actual opposing instruction during
division. Its pulse must produce strict N; loss of G alone is not instruction.

## Fixed experiment

Use all 24 existing preparation IDs in four batches of six. Copy the entire
fixed kinetics, initial GNRE, initial physical ligand, and initial-preparation
provenance from the qualified fresh parent. No parameter, initial state, dose,
duration, or target is selected from new outcomes.

Eight scientific arms are the Cartesian product:

- ligand context: `shared`, `local`;
- population: `undivided`, `growing`;
- reception: `sham`, `pulse`.

Run four new noisy prefixes, one per context/population combination. Every
prefix uses both paired clocks, h = 0.000625 and 2h = 0.00125. Maternal PCG64
seeds are 20261114101 through 20261114104; their temporal-bridge seeds are
20261114201 through 20261114204, preserving the current fresh cohort. Declare
new independent branch seeds 20261114601 through 20261114604 and branch
temporal-bridge seeds 20261114701 through 20261114704. Freeze them before
production. Old growing-local seeds 2026112301/4301 belong to another cohort;
its arrays must never be matched to current preparations by ID alone.

Both context arms receive identical underlying draws, with the same maternal
draws in growing and undivided arms. Branch draws exist only after time 50 and
through time 100. There is no RNG consumption after 100. Stop every prefix at
100, retain its full unwashed state, and fork sham/pulse from that exact state.

Growing arms divide at 50 and 125. Daughter capacities are 0.45/0.55 times the
parent capacity. Concentrations of G, N, R, E, and physical F are copied at
each birth. Amounts and cumulative amount counters split in the capacity
fractions. Total capacity stays 16; final counts are 16 or 64. This is an
increased compartment count, not continuous tissue growth. In particular,
this differs from the earlier mature-memory equal-GNR-amount partition.

The pulse changes reception only: S_i = 0.25 F_i in the selected current cell
and its future descendants, from 100 inclusive until 150 exclusive. Elsewhere
and in all shams S_i = F_i. Physical ligand retains full endogenous production,
loss, and shared pooling or conservative local transport throughout. The
pulse neither adds ligand nor resets physical chemistry.

Adaptive BDF and Radau suffixes start independently from each clock's exact
time-100 checkpoint, with rtol 1e-11 and atol 1e-13. Each path contains smooth
phases 100-125, 125-150, and 150-200. There are 8 x 24 x 2 clocks x 2 solvers =
768 suffix paths (2304 smooth segments), not 768 independent preparations.
Run at most four single-threaded workers under the existing 8-GiB cap.

## Exact event ordering

1. Finish the EM update ending at 50, save the left state, then perform the
   first birth. No branch draw is consumed before or at that birth. Subsequent
   stochastic updates use daughter capacities and the remeshed graph.
2. Finish the final noisy update ending at 100 with natural reception. Save the
   90-100 window, full augmented checkpoint, budgets, lineage, and noise-stream
   receipt. Stop all noise. Freeze targets from prefix information only. Fork
   the sham and pulse; pulse activation changes S only.
3. Integrate to 125 left. Save the pre-birth state. Divide growing populations
   by concentration copying and counter/origin splitting; undivided paths use
   an identity boundary. A target's two new daughters inherit its pulse mask.
4. Integrate to 150 left. The 140-150 window measures actual cue efficacy.
   Withdraw the reception pulse at 150 right without a state/counter reset.
5. Observe 165-175 and 190-200 windows. These are respectively 25 and 50 units
   after withdrawal. Never interpolate a discontinuous event inside one step.

## Target selection and analysis units

For each preparation and each of the four context/population prefixes, choose
the lowest **current cell index at 100** that is strict G in both 80-90 and
90-100 GN windows in **both** h and 2h prefixes. Record every candidate and the
selection table before integrating any pulse outcome. A selected growing cell
has an original-16 ancestor and one first-birth sibling. That sibling is not
pulsed. Only the selected cell and its time-125 daughters are targeted.

Keep `challenge_parent_index` (the index at 100) distinct from `ancestor`
(original-16 ancestry), current index, and the two-event path. A preparation
with no eligible target remains in every unconditional denominator; its pulse
mask is empty and its pulse/sham paths must coincide. There is no fallback
target or stronger dose. Sham stability and actual pulse response never decide
inclusion. The source-clock-specific suffix has the same target index selected
from the intersection of the two prefix clocks.

The independent unit is a preparation, n = 24. Cells, daughters, clocks, and
solvers are not additional replicates. Conditional prefix-eligible yields use
their explicit preparation denominators; zero eligible means unestimable, not
evidence of absence. Actual-switch-conditioned summaries are descriptive only.

Context/population arms can form different risk sets or select different cells.
Their all-24 formation-to-response yields are comparable protocol yields;
conditional responses are not a pure context or division effect. A secondary
same-original-ancestor intersection can be reported, but cannot silently
replace the primary target and may be empty. Do not add a second target to
each preparation in this pilot.

## Readouts and exact response definitions

Use unchanged normalized bands with B = (2.202, 1.856, 5.6, 1): strict N has
N/B_N >= 0.8 and G/B_G <= 0.1; strict G reverses these. Coactive has both
normalized G and N >= 0.25; everything else is Other. Windows use cumulative
GN quadratures; all instantaneous GNRE observations are saved separately and
never called GNRE window means.

Report opposing formation at 90 and 100 from capacity fractions, requiring
strict-N and strict-G capacities each >= 2 of total 16 at each window. This
formation-to-challenge gate is reported separately from target eligibility:
a selected G cell alone does not establish population differentiation. Keep
raw counts, all four band fractions, within-family dispersion, and individual
clock mismatches. Report formation-to-late response across all 24 preparations
as the conjunction of the formation gate and the response below.

For selected targets, save these nested-but-distinct flags:

- `opposite_instruction_150`: every target descendant is strict N in 140-150,
  and relative to its lineage-matched sham has normalized Delta G <= -0.01
  and Delta N >= 0.01 and GN RMS displacement >= 0.01 in that window. The
  matching sham descendants must all remain strict G at 150. If both arms
  become N, report response or acceleration rather than cue-caused switching.
  Directional changes are checked separately; unsigned displacement alone is
  insufficient. This is an outcome gate, never an inclusion filter.
- `original_band_recovery`: every target descendant is strict G at both late
  windows. This flag alone does not require earlier cue efficacy; its
  conjunction with `opposite_instruction_150` is actual recovery after a
  verified switch, rather than retained G during an ineffective cue.
- `return_to_sham`: original-band recovery, the matching sham also strict G
  in both late windows, and maximum over descendants and late times of
  normalized **instantaneous** GNRE RMS distance to that sham <= 0.01.
  Sham failure is an outcome, never a retrospective exclusion.
- `regenerated_return`: opposite instruction, return to sham, and each target
  descendant produces new G after withdrawal amount >= 10 times the maximum
  of its allocated original G amount at 100 and its actual G amount at 150.
  Also require post-125 G production >= 10 times its actual 125-plus G stock.
  The original-100 origin avoids a trivial ratio caused by very small G stock
  immediately after the opposing pulse. Save new production after 125 and
  after 150 and ratios to corresponding stocks; zero denominators have no
  invented finite fold ratio. Pre-withdrawal production alone is not evidence
  of post-withdrawal regeneration.
- `persistent_instruction`: opposite instruction, every target descendant
  strict N at both late windows, and corresponding post-withdrawal N
  production >= 10 times the maximum of its actual N amount at 150 and its
  allocated original N amount at 100, plus post-125 N production >= 10 times
  its actual 125-plus N stock. The matching sham must remain G at both late
  windows. Report bare persistent N and regeneration separately as well.
- `mixed_or_unresolved`: split sisters, coactivation, Other, an ineffective
  pulse, loss of the sham reference, or neither late profile. Publish the
  component flags and trajectories rather than only this aggregate label.

The primary evidence is recovery versus persistent instruction with the fixed
cue in each arm, including all-24 conjunction yields. Do not use a post-cue
effective subset for causal cross-arm contrasts. If effect decisions are
requested, retain the already-used preparation-paired absolute mean >= 0.25
and > 2 paired SE rule for all-24 binary protocol-yield contrasts, with exact
clock/solver decision agreement. Publish estimates/SE even when unresolved;
their absence is not equivalence.

Reserve **context alignment** for secondary local-only analysis. Freeze the
immediate external current-cell neighbor indices at 100, excluding the target's
original ancestor/sisters. Track those particular cells' challenge-parent
descendants after 125, not every cell of their original families. A growing
target generally has one external neighbor because its other neighbor is its
excluded first-birth sister. Require the measured external set to support
strict N in both pre-cue and both late windows, without redefining it. Save
distances of target instantaneous GNRE to the capacity-weighted external profile
and to the sham, with a >= 0.01 RMS closeness advantage. Changed neighbors give
context change. Shared pooling is a collective comparator, not a unique local
neighborhood. Even this stronger measured alignment does not establish causal
adoption: internal instruction memory remains unseparated from neighbor support.
A persistent N profile must not be called autonomous biological identity.

## New kernel and artifact interface

Suggested new names (no changes to qualified modules):

- `embryo/growing_identity_challenge.py`: physical equations, birth mapping,
  augmented-state layout, suffix solver, checkpoint validation.
- `embryo/growing_identity_prefix.py`: compiled EM prefix and exact
  maternal/temporal/spatial Brownian pairing.
- `benchmarks/stage_response/growing_identity_challenge.py`: runner, targets,
  observations, qualification and case plan.
- `benchmarks/stage_response/growing_identity_challenge_audit.py`: independent
  physics/readout audit; separate tests, precheck and figures.

Public API:

```python
simulate_prefix(cfg, initial, batch, progress=None) -> dict
# all four context/population combinations, both clocks, through 100;
# sampled prefix arrays plus complete accepted checkpoints and budgets

select_targets(cfg, prefixes) -> dict
# deterministic candidate masks/selected current indices, no suffix input

Equations(cfg, meta, context, target_parent, pulse_active)
# .rhs(t,y), .jacobian(t,y), .signal(y), .flow(y)

divide_concentrations(cfg, y, meta) -> (y_after, meta_after)
# pure mapping, no RNG, no counter reset

solve_case(cfg, checkpoint, task, *, probe=False) -> (dict, dict)
# task={source_clock, pi, context, population, cue, solver, key}
# plus target_parent index, -1 for no target
# checkpoint={state, accepted_state, meta, GN90, GN100}

produce_stage(cfg, root, initial, progress=None) -> dict
# flat cfg with explicit limits/references, no global registration writes

audit(root) -> dict
# independently reconstructed physics, targets, observations and decisions
```

Keep the existing 16n augmented ordering to make audits explicit:
`X(4n), F(n), GN_integral(2n), GNR_P(3n), GNR_D(3n), F_P(n),
F_D(n), F_T(n)`. Counters are **amounts**; GN quadratures are
concentration-time integrals. Save signed GNR stochastic amounts `W` and
projection amounts `C` in metadata, with initial amount origins and the same
conservative birth mapping. Prefix budget is V*GNR = initial + P-D+W+C;
ligand budget is V*F = initial + P-D+T. E is an activity fraction, not an
asserted molecular amount; record its box-projection diagnostics explicitly.

Local transport uses the declared conservative ring, widths V, face area one,
g_ij = D/((V_i+V_j)/2), D = 0.0825. In the shared arm F remains common and
qbar = sum(V_i*q_i)/16. If per-cell F_P records actual q_i, then shared pool
redistribution must appear in F_T with rate V_i*(qbar-q_i), whose sum is zero;
otherwise a per-cell conservation claim would be false. Physical F and
perceived S must always be distinct output arrays.

Meta includes capacities, original ancestry, path, challenge-parent mapping,
initial gene/ligand amount origins, signed W/C, prefix projection counts by
capacity class, and amount/counter baselines at 100, 125-plus, and 150. At a
birth repeat concentrations/GN integrals and split all amount origins,
counters, W/C and production baselines by 0.45/0.55. Do not duplicate an
inherited amount counter or assume an endpoint is a resumable checkpoint.

Prefix files retain initial/sampled/event augmented states, selected EM
old-state/update/draw witnesses, draw counters/seeds, finite-state maxima and
budget maxima over **every** EM step. ODE case files retain all accepted
augmented states, dense public samples, event left/right arrays, explicit
natural/perceived signals, window endpoints/quadratures, and solver receipt.
Window values and targets must be reconstructible independently, without
linear replay of 1-unit saved input. Sham/pulse checkpoint arrays are exactly
equal. No-target pulse identity is an explicit validation.

## Qualification before interpretation

Freeze code, protocol, source hashes, initial/parent provenance and the full
target rule before new outcome production. A target table may be computed
from registered prefixes before suffix execution; freeze its hash as a
prefix-only receipt and publish all excluded/no-target IDs. No changing dose,
clock, noise or targets after this receipt.

Mandatory gates, copied from prior limits where applicable:

- Independent cell RHS <= 1e-10, analytic Jacobian error <= 1e-6; finite
  sampled and accepted augmented states, physical-box error <= 1e-9.
- Exact prefix fork/no-target identity, event metadata/copy equality; relative
  event conservation <= 1e-12 and gene/ligand budgets <= 1e-9. The pool/local
  signed exchange sums must be zero to 1e-12 relative error.
- At birth50, prove orthogonal daughter draw rotation and capacity-weighted
  maternal-noise aggregation; show this linear rotation commutes with the
  fine/coarse temporal bridge. Use one maternal and one branch stream only.
- Verify exact RNG scheduling through100, no draws afterwards, unchanged
  natural reception in prefixes, pulse inheritance at125 and withdrawal150.
- Audit the 16/32/64 conductances and capacities, graph symmetry/nullspace,
  finite-volume conservation, and explicit-prefix CFL <= 1. No 64-cell noisy
  stability claim is needed because that graph begins after noise stops.
- Report projection hits and normalized corrections globally, noise-only,
  pre/post50 and in each .45/.55 capacity class. Apply the inherited bounds
  .05 hit fraction and .005 normalized correction to the noisy prefix, with
  actual class denominators. Do not dilute noisy projection rates with a long
  projection-free adaptive chase. Second-generation classes have no EM noise.
- Noise-free uniform initialization must stay uniform through both copying
  births and shared/local pooling; compare piecewise BDF/Radau and the prefix
  stepper. Generic manufactured nonuniform cases verify remeshing and budgets.
- Prefix paired band-fraction and normalized mean-GN errors <= .03, opposing
  fraction difference <= .125; list every individual stochastic mismatch.
  Aggregate acceptance never implies identical stochastic cells.
- Adaptive BDF/Radau full path/window differences <= 1e-6, independent window
  reconstruction <= 1e-11, and no solver disagreement in registered decisions.
  For challenge/recovery classification, report individual source-clock
  disagreement and require clock agreement for a qualified per-preparation
  response claim. Do not infer it from aggregate prefix convergence.
- An independent saved-data audit must reconstruct physics, conservative
  events, counters, target selection, all readouts and full denominators.
  Its falsification test changes a genuine reported formation count and a
  genuine robust-response count, and must reject both exact paths while the
  untouched inventory remains identical.

This bounded experiment stops at 200 and the one fixed direction/dose. Too few
eligible cells, ineffective instruction, mixed daughters or failed numerical
gates are informative unresolved outcomes. Fresh independent cohorts belong
to the subsequent milestone after this comparison is interpretable.
