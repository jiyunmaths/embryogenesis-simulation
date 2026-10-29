# Lab notebook

This is the entry point for **dated run status, interim observations, execution decisions and operational history**. The [README](../README.md) presents the model, supported claims and open failures. The [results ledger](results_ledger.md) preserves its separately audited claim snapshot; a notebook entry does not promote a result to scientific acceptance.

## Entries

Regulatory checkpoint serialization recovery launched, 29 October 14:27:25
America/New_York: [recovery note](regulatory_checkpoint_recovery.md),
[launch metadata](regulatory_checkpoint_recovery_launch.json).
The original attempt stopped at t258, before any new step or checkpoint. The
only mismatched observation key was ancestry: Python tuples versus saved JSON
lists. Actual GPU initial-state values were otherwise identical. The recovery
wrapper converts only ancestry pairs to lists before the unchanged exact
comparison. A regression test confirms that reordered ancestry and a one-ULP
scalar difference still fail. All original source files, protocol and failure
evidence are preserved; the checkpoint implementation and numerical method did
not change. Thirty-eight focused tests plus the new regression test pass.

Recovery PID 2018034 writes to
`output/studies/regulatory-checkpoint/serialization-recovery` on data4. Its 140
pins include the original attempt. Protocol SHA256:
`96f6ecab24009ee3cfb1623e4199d4ca83300e8db650ed26c323d427a454a68e`.
The same four paths and twenty-four checkpoints remain pending, with an initial
75–90 minute forecast from the recovery launch. No scientific horizon, tolerance,
source preparation or response-test scope changed.

At 14:29:45 the first fine-clock control replay reached elapsed 1.725/12 with
four completed divisions. Save/restore points at 0.15, 0.6, 1.2 and 1.275 all
pass immediate byte equality and sixteen-step continuation equality, including
active rings and the first abscission. Accepted observation reproduction also
passes so far. The 32-cell and full-window checks remain pending.

Regulatory checkpoint qualification launched, 29 October 14:23:59 America/New_York:
[registered method](regulatory_checkpoint.md), [launch metadata](regulatory_checkpoint_launch.json).
PID 2017333 replays four accepted history-1101 paths: batched control and
combined-feedback patterned preparation, each at two clocks. Six save/restore
points per path span the feedback ramp, active cleavage, first abscission,
32-cell continuation and the complete t270 endpoint. Every nonfinal restart
must remain byte-identical to the uninterrupted path for sixteen steps. The
full replay must also reproduce accepted observations, events, native geometry
and endpoint phase/carry fields exactly. This is restart qualification and
endpoint production, not another scientific history or an extended horizon.

The new opt-in adapter inherits the accepted step and division methods unchanged;
all previously pinned sources remain intact. Thirty-eight focused tests pass,
including corruption/missing-state rejection and conservative division after
restore. A preliminary actual-GPU combined-feedback ramp checkpoint matches
uninterrupted mechanics and regulatory amounts/corrections exactly through eight
steps. Full path qualification is pending. The schema retains both chemistry
paths, all corrections and budgets, initial ligand, inherited capacities,
random streams, active rings and recorded geometry/events.

Protocol SHA256: `2a308213eb855a26362879c0b0db78bda8dff1e0f8038b67d997a3e1ae27862e`;
124 pinned inputs/sources. Durable outputs are on data4 under
`output/studies/regulatory-checkpoint`. Initial estimate 75–90 minutes, conditional
on equality/physical checks and storage throughput. The
[daughter-response protocol](daughter_response_draft.md) is a planning draft;
it retains reciprocal recipient contexts, native-copy shams and a distinct
matched no-division preparation. No daughter-response assay is launched by
this coordinator.

Regulatory-mechanics comparison completed and reviewed, 29 October:
[saved-data review](regulatory_mechanics_review.md),
[numeric evidence and hashes](regulatory_mechanics_review.json).
The coordinator finished at 13:23 America/New_York after 3 h 31 min. All twelve
GPU paths, six timestep pairs and sixty-four independent reference trajectories
pass. The review verifies 246 registered pins and 463 consumed hashes and
recomputes all saved organization scores exactly. Maximum Radau/BDF discrepancy
is 8.42e-7; reference tolerance discrepancy 7.85e-7; online/reference discrepancy
9.19e-6; coupled-clock log-concentration discrepancy 0.007180, below 0.01.
No observations or divisions are excluded.

Every branch reaches 32 cells. Endpoint labels agree cellwise across branches,
clocks, reference solvers and all three thresholds: near-uniform starts produce
16 N-high/16 G-high cells; patterned starts retain 32/32 maternal profiles,
giving 18/14 daughters. Regulatory material feedback increases family Moran I
by 0.066–0.083 compared with its matched control, including after sister edges
are removed. Fixed maternal-score effects also persist, supporting a real
contact-network effect. Family I remains negative; exploratory contact-support
analysis finds only limited edge changes. All branches become less elongated,
from axis ratio 1.43124 to 1.35696–1.36669. Polarity reduces endpoint conductance
by about 7% without preventing formation in this regulatory comparison.

Scoped numerical acceptance does not establish autonomous identity, tissue
sorting, a new axis or generality beyond reused history 1101. No new simulation
was launched during review. Next: regulatory checkpoint equivalence, followed
by a registered post-division response/common-context test; preserve the existing
bounded horizon and avoid an automatic stronger-coupling sweep.

Regulatory-mechanics factorial comparison launched, 29 October 09:52 America/New_York:
[design](regulatory_mechanics.md), [launch record](regulatory_mechanics_launch.json).
PID 1980043 starts actual-state and active-cleavage preflights before twelve
sequential GPU paths (six timestep pairs), all in reused history 1101 from
physical time 258 to 270. Cross N-dependent tension/adhesion (0 or 0.25/0.35)
with polarity contrast (0 or 0.35), using near-uniform and patterned chemical
starts. Uncoupled preparations share geometry; coupled preparations drive
separate paths. Polarity's chemical drive is fixed to one in every branch.
This is an explicit phenomenological coupling, not a fitted biological law.

Twenty-four focused CPU tests pass; two pre-existing opt-in CUDA unit tests
were skipped. The actual-state combined-patterned refined prefix matches the
original general force implementation exactly in visible phase, chemistry
and polarity; effective-phase discrepancy is 1.11e-16. A saved-data smoke test
of the independent amount audit passes, including Radau/BDF agreement 6.30e-8.
All registered preflights passed at 09:54:37: all 24 original-force probes
matched visible phase, regulatory chemistry and polarity exactly; maximum
effective-phase difference was 1.11e-16. Both clocks' initial/active passive
comparisons reproduced all nonpolarity states exactly. Perturbing legacy GM
left the combined branch's geometry, polarity and regulatory chemistry exact.
The first fine-clock control is running, reaching elapsed 0.85125/12 at
09:55:09 with the recorded physical and source-reproduction checks passing.
After each clock pair, eight CPU workers run independent amount references at
two tolerances. Any physical or numerical gate failure stops the queue; lack
of a scientific effect or delayed cleavage is retained as an outcome.

Protocol SHA256: `dd6c533ed4cb887f7b2f6e065dc1f208eefdfd2e4506754430178a2c1734c606`.
Outputs are under `output/studies/regulatory-mechanics` on data4. Initial
forecast is 3–4 hours, conditional on throughput and gates. No new scientific
claim or independent history is accepted at launch; this short intervention
cannot establish durable sorting, autonomous identity or a developmental axis.

Independent amount reference accepted, 29 October 08:47 America/New_York:
[protocol](online_amount_reference.md), [assessment](online_amount_reference_assessment.md),
[interpretation](online_amount_reference_review.md),
[execution recovery](online_amount_reference_recovery.md).
The first eight-worker attempt stopped in the refined-clock division-map
consistency check: direct calculation of the second daughter fraction differed
by 2.22e-16 from the saved complementary convention. Four fine-clock cases had
completed. All original outputs and failure logs are retained. The corrected
independent reconstruction computes the first fraction and its complement,
and now requires exact equality with the recorded map. No scientific limit,
equation, preparation or horizon changed. Twelve focused tests pass.

The recovery (PID 1972996) ran eight workers from 08:46 to 08:47, completing
all calculations and assessment in 55.1 seconds. It verifies 236 pinned files
and saves arrays under `online-regulation/amount-reference-recovery` on data4.
All eight cases and sixteen solver trajectories pass; maximum Radau/BDF
discrepancy is 3.61e-7, amount/concentration discrepancy 2.97e-7 and tolerance
refinement 2.66e-7, against 1e-5. Online chemistry differs by at most 6.88e-6
against 0.001; ligand accounting residual is 8.50e-15. Final classifications
agree cellwise across every solver/tolerance/threshold: near-uniform 16/16,
patterned 18/14 with 32/32 maternal profiles retained. Recovery changes against
the four completed original cases are at most 2.24e-7 in log amount.

This accepts the bounded history-1101 online window under the new reference
method, while keeping both prior completed audit failures intact. It supports
a reference-integration explanation for the numerical discrepancy; no GPU
mechanics or chemistry was changed or rerun. No feedback experiment is queued.
The next proposed scientific comparison adds a declared regulatory-to-mechanics
coupling with matched one-way controls and separately identified polarity effects.

Native-geometry CPU reference check completed, 29 October 07:11 America/New_York:
[protocol](online_reference_check.md), [assessment](online_reference_check_assessment.md),
[interpretation](online_reference_check_review.md).
Eight workers ran both preparations and mechanical clocks at two registered
tolerances, with Radau and BDF stopping at every native geometry boundary.
Six focused tests passed before launch. The coordinator (PID 1961938) ran from
07:09 to 07:11, completing calculation and assessment in 108.4 seconds. All
outputs are under `online-regulation/native-knot-reference` on data4; 161 pinned
source/input/reference hashes were verified. Original studies are unchanged.

All eight cases finished, but overall acceptance remains failed. Near-uniform
Radau/BDF discrepancies at original tolerance are 1.62e-5/3.26e-5; tighter
comparisons pass at 1.77e-6/3.32e-6. Radau tolerance sensitivity is below 7e-10;
BDF's near-uniform tolerance differences, 1.44e-5/2.93e-5, exceed the unchanged
1e-5 gate. All patterned comparisons, all sixteen conservation/event/online
agreement checks and all endpoint label comparisons pass. Maximum ligand
residual is 1.04e-11; maximum online-reference error is 3.28e-5. The observations
support a reference-integration explanation but do not prove a unique error
mechanism. SciPy's two difference-workspace warnings remain in the log.

No automatic finer run or feedback experiment was launched. The next proposed
check uses an independent amount reference within division epochs against the
stable knot-resolved Radau concentration path, avoiding dilution discontinuities
and thousands of BDF restarts. There is no need to rerun GPU mechanics.

Online regulatory integration completion reviewed, 29 October:
[review](online_regulation_review.md),
[original assessment](online_regulation_assessment.md),
[saved-data diagnostics](../archive/study-reviews/2026-10-28-online-regulation/diagnostics.json).
The pipeline completed on 28 October at 23:35 America/New_York: 32.1 minutes
for both live mechanical clocks, followed by a 53.1-second independent audit.
Both paths reproduce all 161 observations, sixteen division audits and complete
mechanical endpoints exactly. Online conservation, positivity and full/half
chemistry-step checks pass. There was no execution failure.

Overall scientific/numerical qualification remains failed: near-uniform
Radau–BDF discrepancies are 3.79e-5/8.50e-5, exceeding the registered 1e-5 gate.
Patterned branches pass all gates. A read-only diagnostic verifies 153 pinned
hashes and actual parent/daughter labels: patterned-start retention is 32/32
at the endpoint across both clocks, four numerical paths and all thresholds.
Near-uniform final labels agree cellwise at 16/16 but remain descriptive under
the failed trajectory gate. Both near-uniform discrepancies peak in cell 61's
G at elapsed 8.4; this does not identify the error's origin. Native volume-slope
knots crossed by the adaptive reference solvers are a candidate for a CPU-only
follow-up, not an established explanation. No gates or original sources were
changed, no GPU rerun is needed for that check, and no next test was launched.
This is one reused history with one-way geometry-to-regulation coupling.

Online regulatory integration registered and launched, 28 October 23:02
America/New_York: [protocol](online_regulation.md),
[configuration](online_regulation_config.json),
[launch record](online_regulation_launch.json).
The same history-1101 16-to-32 window now carries N/G/F amounts in float64
PyTorch while unchanged optimized CUDA mechanics produces geometry. Near-uniform
and patterned preparations, each with full/half chemistry-geometry updates,
share one mechanical trajectory per source clock. Realized division events
partition amounts and secretion/uptake capacities; no future daughter data
enter the live update. This is a one-way integration test, without regulatory
feedback onto mechanics, new histories or new identity claims.

The focused suite passes 116 tests; two opt-in CUDA component tests are skipped.
The actual CUDA preflight completes the accepted twelve-unit recorded path,
including all sixteen divisions, in 118.2 seconds. CPU/CUDA kernel discrepancy
is 1.78e-15. Full-step replay errors are 2.39e-5/2.25e-5; half-step errors are
6.85e-6/6.46e-6, below the registered 0.001 gate. Event amount error is 3.44e-16
and cumulative ligand accounting error 3.24e-16. The live stage is permitted
only after this preflight and still requires actual unchanged-mechanics checks.

Coordinator PID 1915214 uses the designated GTX 1080 Ti. New output is
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/online-regulation`.
It runs both mechanical clocks, saves compact native-step geometry, and queues
a separate Radau/BDF concentration/dilution audit and assessment. Original
checkpoints and prior studies are unchanged. No feedback experiment is queued;
live numerical acceptance remains pending. Source/input hashes and limits are
registered before execution. The experimental checkpoint writer is disabled
until a format that includes regulatory amounts/corrections is implemented.
The actual fine-clock eight-step comparison passes bitwise. At the first
minute, two realized divisions and nineteen common geometry observations match
the accepted trajectory; ligand-budget error is 3.13e-16. The early remaining
estimate is roughly 40–55 minutes including both clocks and the independent
audit, subject to the later 32-cell rate. This verifies startup, not completion.

Dense division-geometry refinement reviewed after CPU recovery, 28 October:
[assessment](extracellular_geometry_refinement_assessment.md),
[recovery protocol](extracellular_geometry_recovery.md),
[independent audit](../archive/study-reviews/2026-10-28-extracellular-geometry-refinement/review-recovery.json).
Both GPU paths finished in 26.7 minutes and reproduce all 82 original compact
observations, all 32 division audits and both complete endpoints exactly.
The queued CPU stage stopped in the stride-four diagnostics: slope-form
interpolation of a vanishing edge produced -8.67e-19 at its exact zero endpoint.
Ten cases completed in that attempt; all original files and failure logs remain.

Convex endpoint interpolation repairs that cancellation without conductance
clipping or equation changes. The regression test uses the actual failing edge;
110 tests pass, with two opt-in CUDA component tests skipped. All twelve CPU
jobs were regenerated under `chemistry-recovery` on data4 in 177.0 seconds;
the unchanged independent audit completed in 281.6 seconds. No GPU rerun or
duplicate full-field checkpoints were needed. Maximum change against the ten
previously completed cases is 7.94e-12 in log concentration. The recovery pins
the old attempt, corrected source and all unchanged scientific settings.

All registered checks pass. Maximum finest midpoint error is 7.90e-5;
0.075/0.15 snapshot discrepancies are 0.00514 and 0.00377. Independent
concentration error is 3.27e-8, event amount error 6.13e-16, continuous ligand
budget residual 3.25e-14, and frozen-equivalence error 1.20e-10. The coarser
0.15/0.3 discrepancies remain 0.0190/0.0111; measured event graphs at fixed
0.3 spacing change the near-uniform trajectory by 0.171 log units. Preserve
the original sparse-replay failure and the distinction between numerical
accuracy and physical extracellular closure.

In the one reused history, all 32 patterned-start daughters retain their initial
maternal profile class over twelve units, consistently across clocks and profile
thresholds. Near-uniform moving starts yield 16 N-high/16 G-high profiles.
Division-only controls yield 18/14 at primary thresholds, with two intermediates
under the stricter classification. Expression amplitudes still differ under
moving geometry. This is prescribed-geometry regulatory replay, not autonomous
identity or a new developmental history. Next is online amount-based chemistry
against this bounded reference before a declared feedback intervention. No new
scientific simulation was launched during this review; all review jobs are done.

Dense division-geometry refinement registered and launched, 28 October 20:49
America/New_York: [protocol](extracellular_geometry_refinement.md),
[configuration](extracellular_geometry_refinement_config.json),
[launch record](extracellular_geometry_refinement_launch.json).
Restore the accepted zero-noise history-1101 starts on their original two clocks,
record compact geometry every 0.075 units and both sides of all divisions,
and require exact old-observation/event/endpoint reproduction. The observer
uses unchanged optimized GPU mechanics, PyTorch arrays and custom CUDA kernels.
It does not write duplicate full-field checkpoints. New data stay on data4.

The initial registration stopped on the historical frozen CPU dispatcher's hash;
the first launcher consequently exited before simulation because no protocol
existed. The launch/log are retained. The archived and current digest/write
helper functions have identical syntax trees, and all GPU numerical sources
match. Registration now pins that narrowly documented helper exception and
the archived helper file. No physical or numerical gate changed. The successful
launch uses `geometry-run-registered.log` and collector PID 1900234.

The focused suite passes 108 tests; two opt-in CUDA component tests were skipped.
The actual GPU observer-versus-original eight-step comparison passes bitwise,
and the first eight division audits and common observations reproduce exactly.
Full-path/end-state reproduction is pending. After both clocks pass, the queued
CPU stage will run twelve jobs: moving/division-only references, finer midpoint
steps 0.01875/0.009375/0.0046875, and 0.075/0.15/0.3 snapshot comparisons with
measured event graphs. Independent concentration/budget review and a final
assessment follow automatically. Starting states, clearance split, horizon,
limits and the single-history scope remain fixed. The prior failed study stays
failed; no new scientific acceptance at launch.

Recorded 16-to-32 regulatory replay, 28 October 20:21–20:24 America/New_York:
[design](extracellular_geometry_replay.md),
[launch](extracellular_geometry_replay_launch.json),
[assessment and numerical figure](extracellular_geometry_replay_assessment.md),
[independent audit](../archive/study-reviews/2026-10-28-extracellular-geometry-replay/review.json).
One reused history (1101), first twelve units of the accepted zero-noise pilot;
two mechanics clocks, near-uniform/patterned chemical starts, moving/division-only
controls, and 0.3/0.6 snapshot-spacing references. Four CPU workers completed
ten jobs and 56 solver paths in 112.6 seconds; the separate concentration/budget
audit took 69.6 seconds. Ninety-five focused tests pass. Compact data occupy
12.0 MB on data4; no new GPU run, full-field copy or developmental history.

Conservation, independent concentration integration and frozen-control equivalence
pass. Maximum event molecule error is 5.15e-16; independent concentration error
2.14e-8; division-only versus frozen-16 error 2.40e-10. Selected source arrays
match their original review hashes. Parent regulatory exclusions remain excluded;
only qualified formation preparations were reused. Preparation explicitly accepts
the parent's partial scope, not all of its earlier perturbation cases.

The moving replay is **not qualified**. Patterned-start finest-step errors are
0.001213/0.001321 against 0.001; snapshot downsampling differences are
0.08834 (near-uniform) and 0.03264 (patterned) against 0.01. Original mechanics-clock
comparisons pass. All failed checks are retained; no tolerance, horizon, source
selection or timestep was changed after registration. Observed final profiles
remain descriptive. Next is denser compact geometry through division, including
event conductances, and separately finer chemical-geometry stepping before
coupling the circuit back to mechanics. All jobs are complete; no follow-up was
launched. Protocol SHA-256 starts `58a841583f63`; full provenance is in the report.

Extracellular amount bookkeeping qualified, 28 October 20:09–20:12
America/New_York: [registered design](extracellular_amount.md),
[launch record](extracellular_amount_launch.json),
[assessment](extracellular_amount_assessment.md),
[independent saved-data review](../archive/study-reviews/2026-10-28-extracellular-amount/review.json).
The reusable CPU kernel stores V*N, V*G and E*F, with cell-associated secretion
and uptake carried separately. Ninety focused tests pass. Fifty-four selected
frozen paths (27 source-clock pairs within histories 1101–1103) reproduce the
accepted frozen model over its full 240-unit horizon; maximum log discrepancy
is 1.27e-9. There are no new developmental histories.

Prescribed expansion, contraction, graph changes, remapping and unequal division
pass the analytical and independently implemented concentration references.
Closed ligand drift is 1.48e-15; event-budget error is 1.62e-16. Geometry-step
halving gives error ratios 3.94/3.98/4.00, with finest max-log error 2.39e-5
below 0.001. The coarsest step exceeds that absolute target and is not accepted
as a developmental timestep. The separate audit checks all 91 array files,
including event records, source/input hashes, profile labels and amount budgets.

The initial analytical reference generator used a direct matrix RHS. A separately
registered supplement calls the new kernel itself under those same conditions;
all four cases pass. One audit assertion was corrected to reproduce the exact
2.78e-17 amount/concentration arithmetic roundtrip at an event. No simulation
output or registered scientific gate changed; [review notes](../archive/study-reviews/2026-10-28-extracellular-amount/review_notes.md)
retain both corrections. Main run: 28.9 seconds with three CPU workers;
supplement: 6.3 seconds; output: 4.36 MB on data4. Protocol SHA-256 starts
`5746a7a49e37`; supplement protocol starts `3aa790b51d32`; full hashes are in
the assessment. All jobs for this qualification are complete. The next bounded
task is an existing-geometry replay with explicit extracellular capacities,
routes and division maps, a frozen control and clock refinement. Physical
extracellular reconstruction and coupled 3D development remain unqualified;
the live GPU model and prior clearance uncertainty are unchanged.

Separate extracellular degradation and cell uptake, 28 October 19:43–19:44
America/New_York; saved-data audit complete 19:44: [physical model and primary
experimental evidence](extracellular_clearance.md), [design](clearance_split.md),
[launch](clearance_split_launch.json), [assessment](clearance_split_assessment.md).
Three CPU workers completed 450 integrations in 43.4 seconds. All 108 new paired
comparisons and nine replays pass, along with 77 focused tests. The audit checks
225 saved paths, split loss budgets and 864 independent expression-distance LPs.
The first audit invocation preceded final summary creation; it ran successfully
after the worker process finished, without changing or rerunning the simulations.

The split is unidentifiable from intact frozen trajectories because their
vector fields are identical by construction. Intermediate extracellular fractions
0.25/0.5/0.75 leave 2/0/0 categorical recoveries in history 1101 and none in
1102/1103; one small continuous improvement remains in 1102 at 0.75. Three
continuous improvements and 105 movements farther occur across the new nested
cases. The relative loss contributions are not calibrated to embryos. Data
occupy 30.6 MB on data4. No GPU/default changes or new histories were made.
The study is complete; no further job was launched. Next is a small numerical
qualification of extracellular amount updates and secretion/uptake inheritance
under capacity changes, remapping and division, before moving integration.
Protocol SHA256 `f26edf656e77d9d19e4484e563ad1b53082337c7a18bf4326433e9b23564e2f0`.

Extracellular clearance versus transport routes, 28 October 19:30–19:31
America/New_York; audit complete 19:32: [design](extracellular_mechanism.md),
[launch](extracellular_mechanism_launch.json),
[assessment](extracellular_mechanism_assessment.md). Three CPU workers completed
36 matched mature removals with zero vacant decay and reduced-route controls,
three deletion replays and 294 integrations in 39.6 seconds. All 72 new paired
comparisons pass; the independent saved-data reconstruction checks 147 paths,
576 expression-distance LPs and 552 static operator comparisons. Sixty-one
focused tests pass. No GPU code, biological default, horizon or threshold changed.
A pre-registration attempt stopped on a reference-hash dictionary lookup; merging
the two reviewed array catalogs fixed it before a protocol or simulation was
created. No failed scientific comparison was retried or requalified.

Removing only vacant-site decay restores four selective mature recoveries in
history 1101; preserving indirect routes alone removes two in history 1103.
History 1102 gains one categorically resolved recovery where deletion already
showed continuous improvement with an unresolved profile. Zero-decay full and
reduced networks reach the same occupied-cell endpoint in all 36 contexts,
despite different transients. The controls use the fast-response setting only.
Data occupy 22.0 MB on data4; no new histories were generated. The study is
complete and no follow-up job was launched. Next: separate extracellular
clearance from cell-associated uptake and define changes to extracellular
capacity/routes before integration into moving development.
Protocol SHA256 `9e82d77d4f1bdfe9daa702ab9e48aba6ac17b8e5bd8f62cbdb9b5a85f0099535`.

Retained extracellular space, 28 October 18:24–18:27 America/New_York;
audit complete 18:29: [design](retained_space.md),
[launch](retained_space_launch.json), [assessment](retained_space_assessment.md).
Six CPU workers completed 276 matched removals with retained/initially cleared
space, thirteen baseline replays and 2,234 integrations in 194.5 seconds.
Fifty-three focused tests and the separate audit pass all 552 new paired
comparisons. The audit verifies 1,117 new path files and solves 9,056 independent
transport linear programs for the continuous expression metric. Its initial
default-precision LP comparison failed; tightening the independent optimizer
passes the unchanged assertion, with all simulation outputs/gates preserved
([precision note](../archive/study-reviews/2026-10-28-retained-space/audit_precision_note.md)).
The parent exclusion remains excluded. Broader-transport mature recovery
disappears when space remains; early recovery is conditional. Continuous
measurements reveal altered profiles behind unchanged high/low counts.
Residual ligand changes locally stable endpoints in eight early contexts,
two nested in history 1101 and six in 1102; 268 comparisons share their endpoint.
The new arrays/reports occupy 160.4 MB on data4, with no GPU changes or new
histories. No job remains active and no follow-up is launched. Next: a bounded
transport-balance analysis separating retained degradation capacity from
exchange-route changes before moving development.
Protocol SHA256 `7d5677b6a15d16c686ed3848735aa8aa7da8c53fcce490f10cd1185beb3bace5`.

Finite extracellular signaling, 28 October 17:57–18:01 America/New_York:
[protocol](extracellular_regulation.md), [launch](extracellular_regulation_launch.json),
[partial scoped assessment](extracellular_regulation_assessment.md). Six CPU
workers completed 24 families in 203.5 seconds: three existing frozen histories,
two transport ranges and four regulator/signal timing settings. Forty targeted
tests pass. The separate audit reconstructs all 1,324 saved path files and
accepts 579/580 population pairs; history-1101 extended/slow-regulator early
removal [18,21] exceeds the source-clock trajectory gate and remains excluded.
All formation/autocrine/sham numerical comparisons pass. Broader transport
supports some early composition improvement in every history and timing
setting, with selected mature recovery in histories 1101 and 1103. Eleven of
twelve weaker-transport families are stage/reference-ineligible despite chemical
heterogeneity. Of 42 unresolved primary cases, 41 have stable intermediate
profiles and one is also nonstationary; 94 cases change classification under
alternate thresholds. Output occupies 217.8 MB on data4; 2,544 solver integrations,
no GPU changes, no new histories and no job remains active. Next: retain the
extracellular space/ligand during removal and examine continuous profiles before
moving integration. No follow-up launched.
Protocol SHA256 `43e00f4544b4cf482c8775b46ea00255342788b98da94e7ecca797a4e13eca02`.

Regulatory comparator, 28 October 17:32–17:34 America/New_York:
[protocol](regulatory_comparator.md), [launch](regulatory_comparator_launch.json),
[partial scoped assessment](regulatory_comparator_assessment.md). Six CPU workers
completed the continuously active N/G/F comparator in 62.7 seconds: 516 population
paths plus formation, autocrine and challenge controls, 1,104 solver integrations.
Three existing mature graphs, contact/global reception and early/mature stages;
no new developmental histories or live-GPU changes. Thirty-six targeted tests and
a separate saved-data consistency audit pass. Five of six families pass all
numerical gates; one history-1101 mature contact addition [26,29] exceeds the
source-clock log gate (0.013788 > 0.01) and remains excluded. A separate
history-1102 endpoint is scientifically unsettled; two classifications depend
on stricter observational thresholds. Global reception shows some early
compensation in all three histories and no mature selective recovery. Contact
reception is heterogeneous, including mature switching. Opposing input switches
all N-high profiles. New arrays occupy 57.6 MB on data4. The next scientific
comparison is explicit conservative extracellular signaling/fast-timescale
sensitivity; no follow-up run was launched.
Protocol SHA256 `df73d44f981134b7f08bc01552bc95a858c315d790e7b95970bcdc72efc1fe6f`.

Population-regulation assay, 28 October 17:10–17:11 America/New_York:
[design](population_regulation.md), [launch](population_regulation_launch.json),
[scoped assessment](population_regulation_assessment.md). Three existing
histories, both source clocks and rho=0/0.01; 300 intervention/sham paths plus
12 baseline paths, each solved by Radau and BDF. Six CPU workers finished in
20.4 seconds; 18.1 MB stored on data4. Twenty-six targeted tests and separate
saved-data audit pass. All selected high/low removals preserve the displaced
composition; only specific high-addition cases in history 1101 restore it.
One balanced-addition case remains stationarity-unresolved. Chemical contrast
persists throughout. No new independent histories or biological identity claim;
next: an explicit progenitor/regulatory-model comparator on the same assay.
Protocol SHA256 `f74bbcdb0ca65adf53d9c6c772744dfa1d89edbe0a0d1b83955d5d8513d2e617`.
The original execution status is retained; acceptance is recorded separately.

Inheritance pilot launch check, 28 October 10:40 America/New_York: the first
zero-noise path has reached 32 cells by elapsed 3.6, with sixteen completed
divisions and connected daughters. Maximum event chemical-amount jump is
2.22e-16 and occupancy-volume jump is 1.20e-10. Initial and live-furrow
CPU/original-GPU comparisons and exact eight-step restart checks pass.
Maximum volume error so far is 1.843%, with no clipping. These are interim
execution checks; postdivision reference, paired clocks and long-window
inheritance conclusions remain pending.

| Entry date | Record | How to read it |
| --- | --- | --- |
| 2026-10-28, completed16:47 America/New_York | [16-to-32 inheritance assessment](inheritance_pilot_assessment.md), [saved-data audit](../archive/study-reviews/2026-10-28-inheritance-pilot/review.json) | All six paths, three short and three full-window timestep pairs pass in one existing feedback-off history1101. Separate62s audit verifies hashes, twelve raw-field checkpoints, ancestry/event amounts, paired errors, role counts and independent BDF frozen continuations. No-division retains16/16roles; dividing zero/standard-noise arms retain20/32, switch11 and leave1unresolved at0.1. At0.2, retention15/32 with9unresolved. Frozen postdivision controls retain19/32. Chemical contrast persists; partition noise changes transients but converges to the same endpoint. Six mothers retain both daughters, eight one, two neither. Coordinator6h13m31s; no computing time remains and no new job launched. Scoped chemical-role result, no biological identity or population inheritance rate. |
| 2026-10-28, 10:34 America/New_York | [16-to-32 inheritance pilot](inheritance_pilot.md), [launch](inheritance_pilot_launch.json), [log](../archive/study-launches/2026-10-28-inheritance-pilot/run.log) | Registered and launched one existing feedback-off history1101 at t258, with no-division, zero-partition-noise and standard-partition-noise controls at two timesteps. Exactly one imposed, staggered generation; original progressive cleavage and full120³ fields retained. All short12-unit gates precede extension to60; actual-state CPU/original-GPU probes and restart checks at initial/live-furrow/postdivision states. Automatic assessment compares source/predivision mother roles, late daughters, matched unrelated cells, permutation nulls and evolving versus frozen postdivision contexts.25 focused tests pass; numerical and scientific acceptance pending. Data4 output, dedicated GTX1080Ti; other jobs retained. No new independent history or biological identity claim. |
| 2026-10-28 | [Moving mechanics completed and assessed](moving_mechanics_assessment.md), [acceptance](moving_mechanics_assessment.json) | All 24 paths, twelve short pairs and twelve full-window pairs pass in three existing histories. Separate review verifies hashes, every final phase field, paired errors and scientific screens. No tested intervention passes sorting or extra-shape criteria; adhesion raises weighted I but it remains negative, and maximum final axis-ratio excess is 0.0071 versus 0.05 required. History1103 combined loses contact 21–28 at elapsed 50.1 at both clocks, without a gained contact. Chemistry remains heterogeneous. Original reporting failure retained; recovery finished 27 October 23:59:47 EDT. Scoped mature-backend comparison accepted; next priority is a 16-to-32 inheritance pilot. No next experiment launched. |
| 2026-10-27, 23:22 America/New_York | [Moving-mechanics partial assessment](moving_mechanics_partial_assessment.md), [reporting recovery](moving_mechanics_recovery.md), [launch](moving_mechanics_recovery_launch.json) | Original job stopped at 21:32 after its 23rd endpoint: NumPy contact indices were not JSON serializable. Two reporting conversions and a regression assertion pass 27 tests; numerical solver and gates unchanged. All 22 completed endpoint/history hashes checked; saved 23rd endpoint and exact replay verified. Original evidence retained, only final refined combined path resumed in separate recovery folder. Eleven full pairs pass; all-history adhesion comparisons show less-negative I but no sorting or qualifying extra axis. History1103 combined coarser path loses one threshold-defined contact; refined confirmation pending. Saved-observation metrics independently reproduce at roundoff. Approximate finish midnight EDT; no full-study acceptance yet. |
| 2026-10-27, 17:00 America/New_York | [Moving-mechanics interim review](lab_notebook/2026-10-27-moving-mechanics-interim-170000.md), [snapshot](lab_notebook/2026-10-27-moving-mechanics-interim-170000.json) | 13/24 full paths and 6/12 full-window pairs pass; all start and six-unit checks passed. History 1101 completes all conditions: adhesion makes weighted Moran's I less negative, but no durable neighbor changes or qualifying extra axis appear. History 1102 repeats this adhesion result; its remaining controls and history 1103 remain incomplete. Saved-observation metrics independently reproduce at roundoff. Active refined polarity path is at 36/60; approximately five hours remain, central finish 22:00 EDT (conditional 21:45–22:30). Interim evidence only; no new accepted claim. |
| 2026-10-27, 08:54 America/New_York | [Moving mechanics protocol](moving_mechanics.md), [launch record](moving_mechanics_launch.json), [log](../archive/study-launches/2026-10-27-moving-mechanics/run.log) | Launched three mature feedback-off histories with retained chemistry: passive, adhesion-only c_A=0.9, polarity-only chi=0.35 and their combination; c_gamma=0 throughout. Two same-start integration clocks give 24 paths. All actual-start CPU/original-GPU prefixes must pass, then all twelve six-unit pairs, before extension to 60 elapsed units. The separately tagged adapter keeps optimized spatial kernels and restores general PyTorch matrix adhesion; no existing CUDA/production sources changed. 27 focused tests pass; scientific/numerical acceptance is pending. Track original/current chemical scores, durable contacts, cutoff-sensitive topology, tissue covariance and persistent axes. Sources/code/config are pinned and numerical source snapshots retained. Data go to data4; no duplicate initial field checkpoints. |
| 2026-10-27 | [Mechanics/shape screen](mechanics_shape_screen_assessment.md), [registered design](mechanics_shape_screen.md), [saved-result audit](../archive/study-reviews/2026-10-27-mechanics-shape-screen/review.json) | Completed 288 local force-response evaluations in 190.6 s on CPU: 48 settings, three feedback-off histories at t=258, both source clocks. No new trajectories or surrogate. All source/derivative/positivity/clock gates pass; 12 focused tests pass. Adhesion raises contact-weight I in all histories; strong tension raises I but gives a large initial volume response and mixed shape effects. Registered selection gives c_gamma=0, c_A=0.9, chi=0.35 as the preferred modest-volume moving candidate, with positive but small elongation rates in all three histories. Separate audit checks hashes, raw-field shape covariance, saved-rate metrics and all clock comparisons. About 0.76 MB saved on data4. Next: bounded moving controls with variable adhesion, neighbor exchanges and persistent-axis measurements; the current constant-adhesion optimization is not eligible unchanged. No long job launched. |
| 2026-10-27 | [Moving contact-law assessment](moving_contact_law_assessment.md), [separate audit](../archive/study-reviews/2026-10-27-moving-contact-law/review.json), [figure](../archive/study-reviews/2026-10-27-moving-contact-law/moving-contact-law.png) | All 8 paths and 4 timestep pairs pass in one selected history (1103); finished 03:30 EDT after 15.79 h. Both moving near-uniform preparations fail to form under either law, while inherited patterns persist through 240 (refined final contrast 1.664 membrane, 1.810 distance). Membrane probe loses its last growing mode at elapsed 40.5, before frozen onset 137.5; inherited membrane loses it at 49.5 while retaining contrast. Probe conductance declines 30.8%/34.1% for membrane/distance; axis ratios decline only about 1%. Independent saved-data audit checks all histories/spectra/outcomes, hashes, ancestry and 24 raw-field checkpoint reconstructions; maximum transport discrepancy 6.67e-7, chemical timestep discrepancy 1.07e-6. Original pre-step reporting failure and the audit's summary-index lookup correction retained; no scientific gates changed. One mature conditional preparation, no new histories, no independent full-mechanics rerun or isolated passive/polarity mechanism. README and priorities updated; next is mechanics/shape, no new job launched. |
| 2026-10-26T19:11:32-04:00 | [Moving contact-law interim](lab_notebook/2026-10-26-moving-contact-law-interim-231132.json) | 3/8 paths complete; membrane inherited refined near200/240; about47.2% of prescribed steps complete, designated GPU active. Membrane near-uniform probes fail to form at both clocks: peak SD(log activator)0.000866, final about5.5e-9. Last supported growing mode disappears at elapsed40.5 and remains absent, versus frozen onset137.5; conductance falls30.8%. The inherited pattern persists through240 in the completed fine path (final SD1.664), and remains strong in the refined continuation. Completed initiation pair passes; inherited partial chemical-log discrepancy<9e-7. No clipping, volume error<=1.053%; independent compact spectra/conservation checks pass. Distance controls unstarted. Remaining estimate8.4h, range7.5–9.5h, finish October27 about03:33EDT (02:42–04:42), excluding final review. One selected mature history; full assessment and separation of passive/polarity/dilution mechanisms pending. |
| 2026-10-26 | [Moving contact-law reporting recovery](moving_contact_law_recovery.md), [saved-state audit](../archive/study-reviews/2026-10-26-moving-contact-law/startup_review.json), [relaunch](moving_contact_law_recovery.json) | All8 actual-start CPU/GPU prefixes and exact restarts pass; maximum chemical-log error1.55e-8 and transport error4.04e-7. Original coordinator stopped before its first step because its report omitted the volume_projection_max accumulator. Original failure/protocol/source retained. Separate one-field reporting adapter,2 regression tests, exact unchanged failure-checkpoint proof, and independent saved-preparation audit pass. Relaunched15:42UTC in a new data4 recovery directory, reusing qualified states without copies. Same8 paths,240-unit horizon, two clocks and numerical gates; full-window results/review pending. |
| 2026-10-26 | [Moving contact-law design](moving_contact_law.md), [configuration](moving_contact_law_config.json), [launch](moving_contact_law_launch.json) | History1103 polarity at t258; membrane/distance laws crossed with uniform-probe/inherited starts; identical source at dt0.001875/0.0009375,240 elapsed units. Eight paths, one selected history, no new histories. Fixed reference length0.6292316671875782. New parameterized moving runner and transport-only adapter inherit the optimized mechanical step unchanged and keep the separate polarity graph. Forty-five focused tests pass. Launched15:32UTC with all eight CPU/GPU prefixes and exact restart checks gating long runs; source/calibration/backend hashes registered. Data4 outputs; scientific acceptance and full-window review pending. |
| 2026-10-26 | [Frozen contact-law comparison accepted](contact_law_comparison_assessment.md), [design](contact_law_comparison.md), [independent audit](../archive/study-reviews/2026-10-26-contact-law-comparison/review.json) | Three fresh histories, four nested contexts, two source clocks; one pooled initial trace calibration, reference length0.629231667. All144 spectra,192 paired Radau/BDF trajectories and96 independent DOP853 repeats pass. Both laws support early formation and mature retention in12/12 refined contexts. Mature near-uniform probes form in2/12 distance-law versus7/12 membrane contexts by240. History1103 polarity/full regain growing modes; polarity forms by137.5, full remains below threshold despite positive growth. Two early membrane probes remain relaxing at240; no extensions. The first audit's duplicate t78 log lookup was corrected without changing results/gates, with original audit code retained. Production94.9s, completed audit38.4s, no full-field reads/copies. Current live law unchanged; next qualify targeted moving comparison on the optimized backend. |
| 2026-10-26 | [Early cell-role predictors completed](cell_role_predictors_assessment.md), [fixed analysis specification](cell_role_predictors.md), [separate audit](../archive/study-reviews/2026-10-26-cell-role-predictors/review.json) | Reused three fresh histories, four contexts and both clocks. Predictors at t18; outcomes t54–78 and t234–258; whole-history held-out fits. Nine single geometry/polarity/spectral attributes have amplitude R² near zero. A scaled initial-chemistry/full-graph forecast has formation R²0.338/0.377/0.384 and balanced role accuracy92.3%/100%/78.1% for histories1101/1102/1103. Initial chemistry alone is better in amplitude R² for1101; no scalar attribute consistently improves it across all histories. Sisters grow more dissimilar; compensating daughter noise is an existing confound, not identity inheritance. Seven tests and independent reconstruction of264 fitted comparisons pass; all role classifications agree between clocks. About138s CPU analysis/audit, no new simulations, no full-field copies. Derived data on data4. README/plan updated; next is transport interpretation, not another predictor grid. |
| 2026-10-26 | [Full-network continuation accepted](network_continuation_assessment.md), [weak-coupling argument](network_weak_coupling.md), [exception confirmation](network_continuation_confirmation.md) | All192 traces,96 arclength pairs,48 source-clock pairs and72 Radau/BDF integration checks pass. Both native/exchanged patterns persist at rho=0.01 in12/12 refined contexts. Finite folds occur on every tracked branch; at rho=0.001,s=0.01 all native starts become uniform, while exchanged starts reach alternative stable patterns in history1102 off and history1103 off/tension-adhesion. All3 exceptions pass coarse-source replay and12 signed perturbation returns. Three existing histories, zero new histories. CPU continuation42.7s, main audit170.4s, confirmation23.5s. Proof for a fixed finite graph rules out nonuniform positive steady states at sufficiently weak coupling with positive basal production; does not exclude oscillations or supply a numerical threshold. README/model/plan updated. Next: existing-data predictors of chemical roles. |
| 2026-10-26 | [Full-network continuation design](network_continuation.md), [configuration](network_continuation_config.json) | CPU-only study registered on data4: 24 accepted graphs, native/exchanged pattern families, basal-production and global-coupling slices, two arclength steps (192 traces). All 32 chemical variables free. Uniform branches use the new equilibrium. Sixteen software tests pass; one graph used for an operational continuation pilot after recording the design, before registration. Four workers. Old fixed-context implementation preserved in source snapshots. No GPU or new histories; completion and independent numerical acceptance pending. |
| 2026-10-26 | [Kinetics robustness accepted](kinetics_robustness_assessment.md), [separate numerical audit](../archive/study-reviews/2026-10-26-kinetics-robustness/review.json) | Eight variants, 144 held-neighbor contexts, 2844 CPU trajectories within three existing fresh histories. Basal production creates finite low-branch folds; at rho=0.001, all selected withdrawal schedules reach the single remaining state at 1% coupling in 3/3 histories. At full coupling unsaturated rho<=0.01 retains two crossed outcomes in 72/72 refined contexts; rho=0.1 gives one. Saturation alone retains 66/72. All endpoint/root/source-clock/baseline checks pass; 164708 bracketed roots and 732 BDF trajectories audited. Fourteen focused tests passed. Original live GPU equations unchanged; new arrays on data4. README claims revised; next full-network continuation and re-equilibrated neighbors. |
| 2026-10-26 | [Research priority reset](plan.md), [kinetics screen](kinetics_robustness.md), [frozen historical plan](lab_notebook/2026-10-26-historical-implementation-plan.md) | User redirects effort from repeated memory characterization toward kinetics, full-network theory, cell-selection predictors, shape, inheritance and scale. Registered 8 kinetic variants across 144 existing fixed contexts; four CPU workers, data4 outputs, no GPU run. Original source/model studies preserved. README reduced to five core claims, led by fresh-origin histories; prior README/plan/ledger/notebook snapshots retained in archive/study-document-snapshots/2026-10-26-before-kinetics-priority-reset. Study completion and numerical/scientific acceptance remain separate. |
| 2026-10-26T09:41:57.590731-04:00 | [Moving delayed crossed-age assessment](moving_delayed_crossed_age_response_assessment.md), [acceptance data](moving_delayed_crossed_age_response_assessment.json), [independent audit](../archive/study-reviews/2026-10-26-moving-delayed-crossed-age-response/review.json) | All144 new paths,72 timestep pairs and24 response comparisons accepted within three existing histories. Completed October26 03:44EDT after the preserved reporting-only recovery. Late→early delayed responses remain resolved in3/3 histories for both signs/clocks (RMS0.40509–0.41843; threshold0.01), retaining74.4–75.6% of matched immediate magnitudes. Early→late unresolved in3/3. Saved-array/BDF audit, nonchemical checkpoint inheritance and dose accounting pass. Maximum chemical clock error0.000356; waveform error2.10e-5. Supports coupled-tissue history dependence; matched current surroundings are the next test. README science row updated; ledger snapshot and manuscript unchanged. No new experiment launched. |
| 2026-10-25T20:32:02.239548-04:00 | [Moving delayed crossed-age reporting recovery](moving_delayed_crossed_age_recovery.md), [partial assessment](moving_delayed_crossed_age_response_partial_assessment.json), [relaunch](moving_delayed_crossed_age_response_relaunch.json) | Original coordinator stopped October25 15:33EDT after64/144 paths with a report-lookup StopIteration: five-field key compared with four values. Original source/protocol/failure retained. Separate one-field reporting fix;61 tests pass. Independent partial audit verifies64 completed paths,32 timestep pairs and eight history1101 comparisons. History1101 late→early delayed responses remain resolved (RMS0.41839–0.41843, both signs); early→late unresolved. All three waits complete, but histories1102/1103 responses pending. Resume PID1405866 at20:31EDT, remaining80 paths; estimate5.5–7h (October26 02:02–03:32EDT), final audit afterward. New log recovery-run.log; no full-study acceptance. |
| 2026-10-25T14:53:38.273426-04:00 | [Moving delayed crossed-age interim](lab_notebook/2026-10-25-moving-delayed-crossed-age-interim-145338.json) | 56/144 new paths complete; all 24 waits complete; 28 paired-clock checks pass. Saved-array reconstruction of history 1101 delayed challenges: late→early resolved for both signs/clocks (RMS 0.4184); early→late unresolved. History 1102/1103 challenges pending. All three histories retain late→early unpulsed separation and nearly converge early→late. Common doses equal the accepted frozen doses. GPU active; remaining estimate 6.1 h, range 5.5–7 h; final independent audit excluded. Interim only; no protocol changes or scientific acceptance. |
| 2026-10-25T12:02:41.981517-04:00 | [Moving delayed crossed-age interim](lab_notebook/2026-10-25-moving-delayed-crossed-age-interim-120241.json) | 21/24 wait tails complete (21/144 total new paths); 10 full-wait clock pairs pass, no recorded failure. Late→early target chemistry remains separated after 24 units in all three histories (refined log-RMS 1.66–1.81); early→late nearly converges in histories 1101/1102, with 1103 pending. Neighbor states also differ. Pulse challenges have not started, so retained response behavior is not yet established. GPU active. Remaining central estimate 9.1 h, range 8–11 h; final independent audit excluded. No new scientific acceptance or protocol change. |
| 2026-10-25T08:35:17.612012-04:00 | [Moving delayed crossed-age study launched](moving_delayed_crossed_age_response_launch.json), [registered design](moving_delayed_crossed_age_response.md) | Three existing histories, high recipient, late→early and early→late transfers. Reuse 24 accepted six-unit unpulsed prefixes; continue 18 units before six-unit challenges. 144 new optimized-GPU paths: 24 wait tails, 72 delayed paths, 48 matched-dose immediate pulses. Register common safe doses after all waits and before challenges; recompute frozen references at those doses. Paired clocks and inherited numerical/physical gates unchanged. 57 targeted tests pass. Input hashes and the first eight-step NumPy/GPU check, exact restore and reused-prefix junction pass; continuation is advancing. Full-window paired-clock checks and final independent review remain pending. PID 1315245; data4. Initial estimate 12–16 h (October 25 20:35 to October 26 00:35 EDT). No new scientific result accepted. |
| 2026-10-25T00:31:51.901551-04:00 | [Delayed crossed-age challenge accepted](delayed_crossed_age_response_assessment.md), [audit](../archive/study-reviews/2026-10-25-delayed-crossed-age-response/review.json) | Three existing histories; high recipient; frozen geometry, evolving finite neighbors. After 24-unit wait, late→early state responses remain resolved in 3/3 histories for both signs (RMS 0.357–0.367); early→late remains unresolved. Early→early contrasts become resolved in 3/3, indicating divergence during the wait. 72 delayed trajectories and 48 matched-dose immediate pulses pass DOP853/Radau and independently implemented BDF audit of all waits/challenges and 108 classifications; 29 tests pass. Maximum BDF response error 9.55e-7 <1e-5. Original-dose failure and common-dose amendment preserved. Production 21 s, audit 10 s, data ~5.23 MB. Coupled-tissue history dependence, not cell-intrinsic memory. Next: moving wait-and-challenge confirmation; no GPU job launched. |
| 2026-10-25T00:28:08-04:00 | [Delayed crossed-age screen launched](delayed_crossed_age_response_launch.json), [design](delayed_crossed_age_response.md) | Reuse 24 accepted frozen waits, then challenge after24 units for six units. Three existing histories, high recipient, all four age combinations and both signs. 72 new delayed paths plus48 new matched-dose immediate pulses;24 immediate controls reused. Common doses calibrated with a9% margin after the documented precheck failure; no history-specific wait tuning. 29 software tests pass. CPU DOP853/Radau, solver-specific full waiting endpoints; independent BDF wait+challenge audit required. Data4 outputs; no moving/GPU simulation launched. |
| 2026-10-25T00:26:20-04:00 | [Delayed-dose precheck and amendment](delayed_crossed_age_response_dose_amendment.json) | The original-dose preparation stopped before registration or challenge execution: former pulses equal82.9%–90.9% of the most depleted post-wait target amounts, exceeding10%. Initial design/code and failure preserved. Keep the24-unit wait; choose one common per-history dose from all post-wait preparations and both solvers, using9% of the minimum amount for numerical margin. Recompute immediate signed responses at the same smaller doses; do not rescale historical nonlinear responses. |
| 2026-10-24T21:12:12-04:00 | [Moving crossed-age confirmation accepted](moving_crossed_age_response_assessment.md) | All72 new paths,36 timestep pairs and54 classifications pass separate saved-data/checkpoint/amount and independent BDF review;26 software tests pass. Three existing histories, high-recipient position, both pulse signs, elapsed0–6. Late states in early moving environments resolve in3/3 histories (RMS0.542–0.556); early states in late environments remain unresolved in3/3 (RMS0.000135–0.001619). Environment modulation remains resolved. Reuse72 same-age moving prefixes. Completed23October23:43EDT; coordinator5h3m28s, audit15m30s. Immediate state-dependent behavior with context modulation, not durable identity. Next: cheap delayed crossed-age challenge before further moving runs; no new simulation launched. |
| 2026-10-23T18:40:07-04:00 | [Moving crossed-age confirmation launched](moving_crossed_age_response_launch.json), [registered design](moving_crossed_age_response.md) | Three existing histories, high-recipient position, both cross-age state/environment exchanges and pulse signs, elapsed0–6. 72 new optimized-GPU paths, paired clocks; reuse72 accepted same-age moving prefixes. 26 targeted tests pass. Each path retains CPU-prefix, exact-replay, physical/conservation and timestep gates. PID1092561; outputs on data4; initial estimate5–8hours. Tests whether the frozen state contribution survives evolving mechanics; no new history, durable-identity claim or scientific acceptance at launch. Resume preserves interrupted paths and cannot bypass recorded numerical failures. |
| 2026-10-23T18:33:40.819298-04:00 | [Crossed-age response screen accepted](crossed_age_response_assessment.md) | 72 new cross-age and 72 reused same-age frozen paths pass DOP853/Radau and independent BDF review; 216 classifications. Late states resolve in early environments (12/12 early contrasts); early states in late environments do not (0/12). Environmental modulation and age interaction remain resolved. Three histories, fixed geometry/evolving neighbors, immediate state-copy challenge. 82 s production, 26 s review, ~12.34 MB; no GPU run. Supports a bounded chemical-state contribution, not autonomy or a moving cross-age result. No automatic timing-grid expansion or new run. |
| 2026-10-23T18:31:09.489910-04:00 | [Crossed-age decision screen launched](crossed_age_response.md) | After project review, separate target state age (t18/t78) from bundled environment age before further 3D work. Reuse 72 accepted frozen paths; 72 new cross-age chemical paths, evolving finite neighbors, fixed geometry, matched prior doses and selected IDs. 20 targeted tests pass; DOP853/Radau plus independent BDF review required. Three existing histories, 216 nested contrasts, no GPU run or automatic expansion. Small arrays on data4; numerical kernel unchanged. |
| 2026-10-23T16:18:09.836634-04:00 | [Developmental response timing accepted](development_response_timing_assessment.md) | All 144 paths, 72 timestep pairs and 48 classifications pass independent checkpoint/hash/BDF and response audit. Three existing histories. t18 first-six-unit effects resolve only in history 1102 high recipient (both signs); t78 resolves both positions/signs in all three histories. All t18 full-window effects resolve, so later amplification must not be called starting-state identity. Same cells/doses as accepted t258. Completed 23 October 06:25 EDT after preserved termination/relaunch; recorded stage time 32 h 36 min. No exact onset, autonomy or polarity-specific causal claim. Next: limited intermediate snapshots; no new simulation launched. |
| 2026-10-22T22:01:28.061297-04:00 | [Developmental timing study relaunched](development_response_timing_relaunch.json) | User reported termination; old PID absent, GPU idle, no recorded numerical failure. Retain 106 complete paths (t18:72, t78:34). Preserve interrupted t78 h1102 low-recipient/high-state positive fine path at elapsed6 under data4 interrupted/20261022T220129; rerun this path from original preparation, then finish 38 paths. Pinned inputs/backend verified; completed metadata/evidence availability checked and paired gates recomputed; full final audit remains pending. First new eight-step CPU/GPU and exact-restore check passes. PID 969413; unchanged solver/protocol; expected remaining 8–10 h, approximately 23 October 06:00–08:00 EDT. |
| 2026-10-22T19:19:09.998473-04:00 | [Developmental response timing interim](lab_notebook/2026-10-22-development-response-interim-191909.json) | 101/144 paths and 50/72 timestep pairs pass recorded gates. t18 stage complete: early 0–6 state effects resolve only in history 1102 high recipient (both signs; 2/12 contrasts); all 12 resolve over 0–24, so differences can grow during the assay. t78 history 1101 resolves both positions/signs in both windows; histories 1102/1103 incomplete. Max recorded waveform clock error 0.00711 <0.01. Active GPU; approximately 9.5 h remaining, central finish 23 October 04:50 EDT, conditional range 03:25–06:15. No final acceptance or new run. |
| 2026-10-21T20:18:47.201408-04:00 | [Developmental response timing launched](development_response_timing.md), [launch record](development_response_timing_launch.json) | Archived t18/t78 polarity states in histories 1101–1103, fixed t78-selected IDs, identical per-history doses to accepted t258 assay. 144 moving paths, both recipient positions/states/signs/clocks, 24-unit challenges. 25 targeted checks and first actual-start eight-step CPU/GPU/exact-restore check pass; first moving path advancing. Optimized numerical kernel unchanged, single-pass storage. Serial stages fail closed; separate actual-start CPU/GPU and replay checks. PID 833438; data4 outputs; initial 36–48 h estimate. Earlier selection is retrospective, no onset-time or identity result accepted at launch. |
| 2026-10-21T19:21:56.546456-04:00 | [Native developmental responses accepted](native_development_response_assessment.md), [audit](../archive/study-reviews/2026-10-21-native-development-response/review.json) | 72 paths, 36 timestep pairs and 24 registered contrasts pass independent saved-data/BDF review. Three existing histories; untouched t258 states selected by t78 extrema, both recipient positions and pulse signs. Early state-effect RMS 0.490–0.545; waveform clock error 6.7e-05. Exploratory high-state context effects 0.187–0.220; a small late state effect persists in history 1103 low position. Runtime 20 h 3 min. Context-dependent native chemical phenotype, not autonomy, onset timing or polarity-specific causality. Numerical source and coordinator status unchanged; no new simulation launched. |
| 2026-10-19T09:36:01.093872-04:00 | [Single-pass checkpoint optimization accepted](checkpoint_io_assessment.md) | Identified five repeated compressed writes in legacy optimized checkpoint stack. Opt-in storage-only subclass inherits numerical step/restore unchanged; default DEFLATE level 1. Two real checkpoint cases: ~71–73 s to ~9 s, ~1% larger files; all fields bitwise identical and every format/API passes exact eight-step replay. 22 targeted tests pass. Data4 artifacts. Prefer new writer in future supported runners; no old runner/source transition, no numerical scope expansion and no long job launched. |
| 2026-10-19T09:11:00.793255-04:00 | [Optimized delayed qualification accepted](optimized_delayed_qualification_assessment.md), [audit](../archive/study-reviews/2026-10-19-optimized-delayed-qualification/review.json) | 32 paths, 16 timestep pairs, eight outcome records pass independent saved-data/BDF review. Histories 1101/1103, low context, both states/clocks/signs, t330–378. Max backend response error 6.982e-6 <1e-5. Runtime 10 h 58 min; path times ~2.1% longer than historical original counterparts (not controlled timing). Step-only speed gain does not establish total-run gain. Scoped optimized use accepted; no default change or new job. |
| 2026-10-18T19:21:30.064670-04:00 | [Optimized moving delayed qualification launched](optimized_delayed_qualification_launch.json), [design](optimized_delayed_qualification.md) | 32 paths, histories 1101/1103, low context, both target states/clocks and control/±pulse continuations from optimized moving-wait endpoints. Compare full trajectories, endpoint phase and normalized response against reviewed original outputs. 25 targeted tests pass. PID 329621; protocol SHA256 `c35734ebc7f6ef87f2f12546b5384d97d45180b95ca4ebc111e627243f4b1d5a`. Data4 outputs; initial 10–14 h estimate. Numerical qualification only; separate final review required before scope extension. |
| 2026-10-18T19:14:15.236186-04:00 | [Optimized mature rebenchmark completed](optimized_rebenchmark_assessment.md) | User renewed optimized-backend preference. Six current cases, 18 timed pairs, three histories/both clocks; 17 regression tests pass. Median case step speedup 1.334×; numerical differences negligible and all six exact-restart checks pass. Checkpoint writing remains substantial. Short-window only; next full wait/challenge qualification against saved original references. No long job launched; old stop record retained. |
| 2026-10-18T18:33:07.994055-04:00 | [Moving delayed-challenge response accepted](moving_delayed_response_assessment.md), [independent audit](../archive/study-reviews/2026-10-18-moving-delayed-response/review.json) | All 96 paths, 48 timestep pairs and 60 response contrasts pass saved-data/BDF audit. Three histories retain state-dependent responses after moving wait; primary separations 0.504–0.533 in both contexts/signs. Context/interaction effects below threshold, not proven absent. Runtime 33 h 26 min. Next: match current neighbor context to separate target-state storage from collective support. No new job launched. |
| 2026-10-18T16:39:25.562015-04:00 | [Moving delayed-challenge interim](lab_notebook/2026-10-18-moving-delayed-interim-163925.json) | 93/96 paths and 46/48 timestep pairs pass. Histories 1101/1102 fully compared; history 1103 low-context state contrast also resolves for both signs/windows. High-context final pulses pending. GPU active; 45–65 min estimated remaining, central finish October 18 17:30 EDT. Final independent review pending. |
| 2026-10-18T07:55:44.860636-04:00 | [Moving delayed-challenge interim](lab_notebook/2026-10-18-moving-delayed-interim-075544.json) | 69/96 paths and 34/48 timestep pairs pass. Histories 1101/1102 completed: state effects resolve in both contexts/signs/windows; context and interaction effects below registered threshold. History 1103 underway. Recent-throughput estimate 9.0 h remaining; allow 8–10 h. No independent final acceptance yet. |
| 2026-10-17T15:54:02.342728-04:00 | [Moving delayed-challenge interim](lab_notebook/2026-10-17-moving-delayed-interim-155402.json) | 24/96 paths and 12/48 timestep pairs pass. History 1101 low-context delayed state contrast resolves for both signs; full high-context comparison and histories 1102/1103 pending. GPU active; central remaining estimate 23.1 h, approximately 22–26 h allowing throughput variation. No full acceptance or protocol changes. |
| 2026-10-17T08:07:22.898942-04:00 | [Moving transfer–wait–challenge launched](moving_delayed_response_launch.json), [design](moving_delayed_response.md) | Original GPU; 96 new paths: 24 moving waits followed by 72 control/signed-dose continuations, three existing histories and both clocks. Transfer t330, moving wait to t354, challenge to t378. Fixed equal doses; paired gates and CPU-prefix/exact-restart checks. 23 targeted tests pass. PID 59283; protocol SHA256 `f93d889b63ecb65d7a49281b01f139a951618aa636b888804f76f7931d37b428`. Data4 outputs; initial estimate 28–36 h. Numerical/scientific acceptance pending; no autonomy claim. |
| 2026-10-17T07:59:01.020534-04:00 | [Delayed crossed-state response accepted](delayed_state_response_assessment.md), [design](delayed_state_response.md) | Fixed 24-unit wait, unchanged equal doses, 36 new frozen-geometry continuations; 22 targeted tests and independent BDF relaxation+challenge audit pass. State contrasts resolve in all three histories and both contexts; context/interaction contrasts below 0.01, with history 1101 high-state context 0.009989 near cutoff. Retained coupled-system behavior, not autonomous cell memory. All new arrays on data4. Next: moving transfer and moving wait before delayed challenge on original GPU. No active job from this stage. |
| 2026-10-17T07:54:41.436324-04:00 | [Crossed state/context frozen response accepted](crossed_state_response_assessment.md), [design](crossed_state_response.md) | 36 trajectories across three existing histories; 18 tests and independent BDF audit pass. State effects resolve in both common starting contexts in all three histories. High-state context and interaction effects resolve in 1101/1102, just below primary threshold in 1103; low-state context effects unresolved. Finite neighbors evolve; geometry frozen; pulse immediate after externally accounted concentration transfer. Data4 outputs. Next: preregistered delayed challenge, then original-GPU moving transfer. No active job remains from this stage. |
| 2026-10-17T07:52:15.863189-04:00 | [Moving equal-amount response accepted](moving_equal_amount_response_assessment.md) | All 24 new paths and 12 timestep pairs pass; separate saved-data/BDF audit passes. Three existing histories retain different low/high responses to equal absolute doses for both signs, in moving/frozen arms and both windows. Primary moving RMS separation 0.506–0.532; maximum waveform clock error 1.728e-5; moving/frozen waveform difference <=0.001282. Runtime 7 h 33 min; data4 outputs retained. Supports state-and-context-dependent behavior, not cell-autonomous identity. Next: crossed chemical-state/context response assay. No new job launched. |
| 2026-10-16T23:54:52.617942-04:00 | [Moving equal-amount response launched on data4](moving_equal_amount_response_data4_launch.json), [design](moving_equal_amount_response.md) | User selected data4 after data2 failure. Frozen prerequisite recomputed from intact old-drive inputs: 30 trajectories and independent BDF audit pass, same maximum errors as prior audit; prior acceptance archived. 29 targeted tests pass. Original GPU, 24 new paths, 12 verified controls reused, three existing histories, both clocks, ±10% common reference amounts. PID 16703; protocol SHA256 `454dab01cee0ca6efdf03cb25264bd12f76ee930e319a62d058d4b9ac027059a`. Initial estimate 7–9 hours. Numerical and scientific acceptance pending. No historical data moved or deleted. |
| 2026-10-16T23:44:12-04:00 | [Moving equal-amount launch blocked](moving_equal_amount_response_launch.json), [design](moving_equal_amount_response.md) | 29 tests pass; 24 original-GPU paths planned with 12 reviewed controls reused. No job launched: /mnt/data2 returned errno 5; ext4 shutdown, journal abort and offline device recorded. Code/design retained locally. No repair, remount or fallback path attempted. Reverify frozen input evidence after drive recovery before registration. |
| 2026-10-16T23:38:13-04:00 | [Equal-amount frozen response accepted](equal_amount_state_response_assessment.md) | New data root /mnt/data2/Documents/Python/embryogenesis-simulation/output. Thirty frozen trajectories across three histories; DOP853/Radau plus separate BDF audit pass. Same absolute signed doses retain low/high response differences at both sizes/signs and both windows; primary distances 0.506–0.532. This removes unequal amount as the sole explanation, not baseline/context dependence. Twelve tests pass. No moving run launched; original GPU remains selected for future scientific runs. |
| 2026-10-16T23:00:57-04:00 | [Moving-state response reviewed](moving_state_response_assessment.md) | Original GPU solver: all 36 paths and 18 timestep pairs pass, plus saved-data/BDF audit. Three histories show low/high response differences to both fractional pulse signs in moving/frozen arms. Primary RMS distances 0.522–0.552; waveform timestep error <=2.97e-6. Equal fractions deliver unequal amounts (high/low ~39,39,1174), so next priority is matched-amount stimulation. Completed 2026-10-16T21:34:02-04:00, runtime 11h20m. No new run, identity claim or optimized-backend adoption. |
| 2026-10-16T13:35:09-04:00 | [Moving-state response interim](lab_notebook/2026-10-16-moving-state-response-interim-133509.json) | 10/36 paths and 5/18 timestep pairs pass. History 1101 negative pulse: low/high normalized responses differ in moving/frozen arms, RMS distance ~0.552 over 0–6; matched clock waveform discrepancy 1.78e-6. Other histories and positive-pulse comparison pending. About 8.0 hours remain; central completion 2026-10-16 21:32 EDT. Original GPU backend; no final acceptance. |
| 2026-10-16T10:13:48.463162-04:00 | [Moving persistent-state response launched](moving_state_response.md) | Original WithdrawalGpu, 36 paths across three existing histories: intact t330 low/high endpoints, control and ±10% activator pulses, both clocks, 24-unit horizon. Each clock starts from the same refined endpoint. Matched moving/frozen responses; primary 0–6 and secondary 0–24 windows, additional waveform refinement gate. 15 tests pass. PID 1426540; [status](../output/studies/moving-state-response/status.json), protocol SHA256 `dd5c747df7d395a4574891f591329c930cde07429a0acda7385e3242d54647eb`. Initial estimate 10–14 hours; no identity claim or acceptance yet. |
| 2026-10-16T10:11:36.105996-04:00 | [Optimized long qualification stopped by user](../output/studies/optimized-long-qualification/status.json) | Coordinator 1425277 terminated as requested. 0/12 complete; first path reached elapsed 4.2/72. Partial outputs preserved; no long-backend acceptance. Continue scientific tests with original GPU solver. |
| 2026-10-16T10:07:46.667421-04:00 | [Selected long optimized qualification launched](optimized_long_qualification.md) | Twelve 72-unit optimized paths: history 1101 abrupt/ramp and history 1103 abrupt, low/high, both clocks. Compare reviewed original trajectories with unchanged gates and matched late outcomes; two existing histories, no new biological replication. 21 targeted tests pass. PID 1425277; [status](../output/studies/optimized-long-qualification/status.json); protocol SHA256 `1fa1c06c63d45699cc68ee2ed299f0ca2f611e1dd66ab4a25a451d9e84b20339`. Initial estimate 8–10 hours. Separate review required; no default switch. |
| 2026-10-16T09:53:14-04:00 | [Opt-in optimized backend integrated](optimized_mature_backend.md) | Versioned OptimizedWithdrawalGpu, constant-adhesion/16-cell/no-division guards and source/binary checkpoint provenance. Four 200-step integrated/archive comparisons match exactly, CPU prefixes and exact restarts pass, 27 regression tests pass. Original step unchanged; legacy restore now rejects optimized checkpoints. Previous original bytes preserved against accepted hash. No default switch or new science job; existing six-unit scope retained. |
| 2026-10-16T09:36:29-04:00 | [Production-GPU optimization reviewed](production_speed_validation_assessment.md) | Eight six-unit paths and saved-data audit pass in two histories at both clocks. Checked steps 44.97 → 34.00 ms (1.323×; 24.4% time saved); full paths 1.111–1.174×. Maximum backend chemical log error 1.30e-9; timestep error remains 0.001900. Exact restarts and CPU prefixes pass. Scoped mature constant-adhesion acceptance only; no production integration or new study launched. |
| 2026-10-16T08:04:05.881998-04:00 | [Production-GPU speed qualification launched](production_speed_validation.md) | Eight six-unit paths: histories 1101/1102 abrupt-low, original/candidate backends, dt=0.001875/0.0009375. Actual-start CPU reference, exact restarts, trajectory and timestep gates precede three paired timing trials. Four comparison smoke checks pass. PID 1393786; [status](../archive/benchmarks/2026-10-16-production-validation/status.json). Original solver unchanged; no automatic adoption. Approximately 45–75 minutes initially, subject to CPU checks/I/O; update from observed progress. |
| 2026-10-16T08:00:56-04:00 | [Long moving-neighbor withdrawal reviewed](fresh_moving_neighbors_long_assessment.md) | All 36 paths, 18 timestep pairs and independent saved-data/BDF audit pass; three existing histories. Intact and gradual withdrawal retain target separation in 3/3 histories; abrupt withdrawal causes target convergence in 1101/1102, retains separation in 1103. Moving/frozen classifications agree at both clocks. Completed 2026-10-16T06:12:20-04:00, runtime 29h42m. Finite-window mature intervention with 1% residual coupling, not autonomous identity. Next: full-window optimized-backend validation on the now-free production GPU; no job launched. |
| 2026-10-15T19:22:41-04:00 | [Long moving-neighbor interim snapshot](lab_notebook/2026-10-15-moving-neighbors-long-interim-192241.json) | 23/36 paths and 11/18 timestep pairs complete; all recorded checks pass. History 1102 now matches 1101 for intact separation and abrupt target convergence in moving/frozen arms at both clocks. Its ramp comparison remains pending; history 1103 has not started. Active refined ramp-low at 5.85/72. About 10.9 hours remain, central finish 16 October 06:15 EDT (roughly 05:30–07:30 conditional range). No final scientific acceptance. |
| 2026-10-15T14:05:19-04:00 | [Mechanics and geometry speed benchmark](spatial_speed_benchmark.md) | Isolated spare-GPU prototype: 66.73 → 50.47 ms per step, 1.322× speedup. Three paired trials and short checks in histories 1102/1103 pass; exact restart checks pass. Visible fields agree, effective carry differs by at most 3.33e-16. Production study continues unchanged (16/36 paths); full-window and production-GPU qualification remain required. |
| 2026-10-15T13:46:55-04:00 | [Isolated adhesion speed benchmarks](adhesion_speed_benchmark.md) | Spare GTX 1080; production GTX 1080 Ti study continues unchanged. Plain PyTorch full-step speedup 1.014×; fused CUDA 1.071×. Three paired short trials each retain existing numerical checks; visible fields and chemistry match, effective carry differs at roundoff. One checkpoint only; no scientific backend qualification or full-study speedup claim. |
| 2026-10-15T13:16:19-04:00 | [Long moving-neighbor interim snapshot](lab_notebook/2026-10-15-moving-neighbors-long-interim-131619.json) | 15/36 paths, 7/18 timestep pairs pass. All schedules complete for history 1101: intact and gradual withdrawal retain late separation; abrupt withdrawal yields target convergence, for moving/frozen arms at both clocks. Active history 1102 abrupt-low refined near elapsed 40.05/72. Roughly 17 hours remain; central completion 16 October 06:15 EDT, conditional on speed/gates. No final acceptance. |
| 2026-10-15T07:02:07-04:00 | [Long moving-neighbor interim snapshot](lab_notebook/2026-10-15-moving-neighbors-long-interim-070207.json) | 7/36 paths and 3/18 paired comparisons complete, all recorded gates pass. History 1101 abrupt preparations converge at the target in moving and frozen arms at both clocks; tissue remains patterned. Intact fine path retains separation, refined path near completion; ramp and other histories pending. About 23 hours remain; central finish 16 October around 06:10 EDT (22–25-hour range conditional on speed/gates). No new scientific acceptance. |
| 2026-10-15T00:30:33-04:00 | [Full moving/frozen withdrawal experiment launched](fresh_moving_neighbors_long.md) | Three existing histories, 36 moving paths at dt=0.001875/0.0009375, identical fine prepared starts, low/high states and intact/abrupt/ramp schedules. Common 72-unit horizon gives 62 units after ramp completion; final 24-unit outcomes are separation/convergence/unresolved, requiring timestep agreement. Fourteen software checks pass. Process 1105778; [status](../output/studies/fresh-moving-neighbors-long/status.json), [protocol](../output/studies/fresh-moving-neighbors-long/protocol.json) SHA256 `5dff00bb05ab245bd5f7e98a62340de60997f458e289a4162ef3811752777215`. Initial estimate 24–32 hours, to be updated from completed pairs. Actual-start reference checks, exact restarts and full-window gates remain mandatory. No new identity or persistence claim; manuscript/ledger unchanged. |
| 2026-10-15T00:20:27-04:00 | [Abrupt-withdrawal refinement accepted](fresh_moving_neighbors_refinement_assessment.md) | Histories 1101/1102 both pass identical-state dt=0.001875/0.0009375 comparisons. Maximum log errors 0.001896/0.001900, below 0.005; independent saved-array and BDF review passes. Rapid excursions persist. Runtime 16m16s, completed 15 October at 00:16:50 EDT. Six-unit scope only; no convergence-order or identity claim. Next: separately register complete withdrawal plus 60-unit follow-up with paired clocks. No follow-up launched. |
| 2026-10-15T00:00:41-04:00 | [Moving-neighbor abrupt-transition refinement launched](fresh_moving_neighbors_refinement.md) | Two existing histories (1101/1102), low-prepared abrupt 1% withdrawal, same accepted fine prepared states, dt=0.0009375 for six units. Ten software checks pass. Actual-start NumPy/GPU prefix and exact restart precede paired comparison with dt=0.001875; chemical tolerance tightened to 0.005 and improvement required. Process 1099752; [status](../output/studies/fresh-moving-neighbors-refinement/status.json), [protocol](../output/studies/fresh-moving-neighbors-refinement/protocol.json) SHA256 `6acfa187c157c933b670aa13b420a3932d036abb58e6f546b9423a434fc489fc`. About 15–20 minutes anticipated from prior timings, subject to gates and I/O. Separate review before longer experiment; no new scientific claim. |
| 2026-10-14T23:55:42-04:00 | [Moving-neighbor qualification completed and reviewed](fresh_moving_neighbors_qualification_assessment.md) | All 36 paths and 18 timestep pairs pass in three histories. Independent saved-data/BDF review passes; largest chemical timestep error 0.00719 against 0.01. Intact and incomplete-ramp states remain separated; abrupt low preparations in 1101/1102 undergo a large excursion while 1103 remains low. Six-unit scope only; ten-unit ramp incomplete. Runtime 3h03m, completed 14 October at 23:31:38 EDT. Next: complete withdrawal and matched follow-up, with finer checks of abrupt transitions. No follow-up launched; manuscript, ledger and README claims unchanged. |
| 2026-10-14T20:29:03-04:00 | [Moving-neighbor numerical qualification launched](fresh_moving_neighbors_qualification.md) | Three histories, 36 paths, six-unit windows, low/high starts and intact/abrupt/ten-unit ramp schedules. Eight-step actual-start NumPy/GPU checks, exact restart, inherited physical and timestep gates, matched frozen controls. Process 1069117 on the qualified GPU. [Live status](../output/studies/fresh-moving-neighbors-qualification/status.json); [protocol](../output/studies/fresh-moving-neighbors-qualification/protocol.json), SHA256 `158daca3aa17542abdbfdcffa7da49434ae0360ab8a405461563da4f94a9d48f`. Eight transport/schedule tests passed. Qualification only: no long persistence claim and no automatic longer launch. Ledger and manuscript unchanged. |
| 2026-10-14 | [Finite evolving-neighbor assay completed](fresh_finite_neighbors_assessment.md) | All 108 finite-network trajectories and three source-clock pairs pass; independent BDF/conservation review agrees. Two target preparations remain distinct in 6/9 schedules in 1101/1102 and 9/9 in 1103; no concentration clamp. Qualitative withdrawal descriptors match clamped controls, concentrations differ. Production 49.8 s, review 30.6 s. Next: separately registered moving-geometry checks; no follow-up launched. Manuscript and ledger unchanged. |
| 2026-10-14 | [Withdrawal-duration/strength map completed](fresh_withdrawal_map_assessment.md) | All 504 trajectories and three source-clock pairs pass; independent segmented BDF review agrees. Stronger withdrawal requires longer sampled ramps in 1101/1102; exact thresholds are not inferred. High controls remain high, no unresolved cases. Next: finite evolving support in the fresh cohort; no follow-up launched. Manuscript and ledger unchanged. |
| 2026-10-14 | [Withdrawal-rate assay completed](fresh_withdrawal_rate_assessment.md) | All 72 trajectories and three source-clock pairs pass; independent segmented BDF review agrees. Histories 1101/1102 lose low under immediate/1-unit withdrawal but retain it for 10–1,000-unit ramps. Long waiting before abrupt withdrawal does not rescue. History 1103 always retains low; high controls stay high. Production 34.7 s, review 16.3 s. Next: rate/strength switching map; no follow-up launched. |
| 2026-10-14 | [Coupling continuation completed](fresh_coupling_continuation_assessment.md) | Scan of 144 fixed contexts; 128,880 roots independently checked; all 60 preselected withdrawal/local-return trajectories pass BDF. No positive fold detected; singular zero limit. Abrupt 1% withdrawal loses low state in 1101/1102 spot checks although the low equilibrium remains stable; 1103 retains it. Production 47.5 s, review 34.0 s, serial-execution deviation documented. Next: matched abrupt/gradual withdrawal; no follow-up launched. |
| 2026-10-14 | [Crossed state/context assay completed](fresh_crossed_context_assessment.md) | All 288 trajectories / 144 fixed contexts pass; two starts reach different stable roots in every context across three histories. Independent BDF and bracketed equilibrium enumeration agree. Both source clocks pass. Production 37.7 s; review 18.9 s. Conditional chemical memory under maintained supply, not autonomy. Next: transport-coupling continuation toward isolation; no follow-up launched. |
| 2026-10-14 | [Clamped-neighbor response completed](fresh_clamped_neighbors_assessment.md) | All 432 new target-only trajectories pass DOP853/Radau and separate BDF review; twelve source-timestep pairs agree. Donor-nearer labels persist in all selected exchanges across three histories while continuous responses change. Fixed baseline supply remains, so autonomy is untested. Production 38.9 s, review 27.9 s. Next: cross initial target chemistry with fixed donor/recipient context; no follow-up launched. |
| 2026-10-14 | [Fresh-history post-exchange response](fresh_cell_response_assessment.md) | All 360 trajectories and twelve timestep pairs pass; separate BDF review reruns all 360. Selected exchanged responses are donor-nearer for both pulse signs, swap methods and windows in all three histories/four contexts. Relative similarity is not donor equivalence. Production 48.2 s; review 29.9 s. Next: intact versus clamped-neighbor response with matched baseline states. No follow-up launched; manuscript and ledger unchanged. |
| 2026-10-14 | [Fresh-history state exchange completed](fresh_cell_exchange_assessment.md) | All 24 graphs / 144 trajectories completed; three histories, four contexts, two clocks, six arms. Both swapped cells are donor-nearer in every selected pair under exact and conservative swaps; all controls and paired classifications pass. Separate BDF review of 72 control/exchange paths passes. Production 37.0 s, review 10.3 s. No autonomous identity claim. Next: matched post-exchange response assay; no follow-up launched. |
| 2026-10-14 | [Fresh-history cellwise persistence](fresh_cell_persistence_assessment.md) | Read-only analysis of 48 qualified histories; 24 maintenance paths separately recomputed. Relative roles persist in all polarity/full/off contexts across three histories; one high-to-low switch (cell 26, history 1101 tension/adhesion) agrees across clocks and deadbands. Concentrations drift; neighboring activities contrast. No new simulation. Next: matched endpoint chemical-state/context exchange with explicit amount accounting. Manuscript and ledger unchanged. |
| 2026-10-14 | [Completed fresh-history endpoint coexistence](fresh_zygote_endpoint_coexistence_assessment.md), [independent BDF review](../archive/study-reviews/2026-10-14-fresh-zygote-endpoint-coexistence/independent_review.json) | All 24 endpoint contexts and 120 chemical trials reviewed within three histories; all 12 source-timestep classifications agree. Polarity/full support local uniform/patterned coexistence in 3/3 histories. Feedback off supports initiation and maintenance in 3/3. Tension/adhesion histories 1101/1102 remain unresolved near uniform at 960 units; history 1103 initiates. Execution 43.4 seconds; independent third-solver review 41.7 seconds. Next: individual-cell state persistence and spatial organization from saved trajectories. Parent records, manuscript and ledger unchanged; no further job launched. |
| 2026-10-14 | [Completed fresh-history maintenance assessment](fresh_zygote_maintenance_assessment.md), [independent saved-array review](../archive/study-reviews/2026-10-14-fresh-zygote-maintenance/independent_review.json) | All 24 paths and 12 timestep comparisons accepted within three histories. Contrast is retained in all contexts; polarity/full networks lose growing uniform modes in 3/3 histories without erasing developed differences. All 144 checkpoint states and 288,024 dense graphs reconstructed. Next: separately registered frozen-endpoint coexistence, then cellwise behavior. No new job launched; production provisional records, manuscript and ledger unchanged. |
| 2026-10-13, observed at 21:00:29 America/New_York | [Third maintenance interim](lab_notebook/2026-10-14-fresh-maintenance-interim-010029.md) | 19/24 paths and 9/12 pairs complete; recorded checks pass. History 1103 feedback-off now paired; tension/adhesion fine at 64.3%. All completed paths retain patterns. About 5–7 hours remain, central October 14 02:05 local. Final review pending. |
| 2026-10-13, observed at17:55:00 America/New_York | [Second fresh-history maintenance interim](lab_notebook/2026-10-13-fresh-maintenance-interim-215500.md), [data snapshot](lab_notebook/2026-10-13-fresh-maintenance-interim-215500.json) | Seventeen of24 paths and eight of12 pairs complete, all recorded gates passing. Histories1101/1102 retain patterns under all four contexts through240 total units; polarity/full patterns persist after sampled growing modes vanish. History1103 feedback-off fine active at t89.55. About8–10hours remain, central14October02:04local. Final independent review pending; scientific documents/jobs unchanged. |
| 2026-10-13, observed at06:15:01 America/New_York | [Fresh-history maintenance interim](lab_notebook/2026-10-13-fresh-maintenance-interim-101501.md), [data snapshot](lab_notebook/2026-10-13-fresh-maintenance-interim-101501.json) | Six of24 paths and three of12 pairs complete, all recorded gates pass; only history1101 contributes completed comparisons. All three completed contexts retain patterns through240 total units. Polarity context reaches zero frozen-uniform growing modes at physical t133.95 but retains contrast to258. Full-feedback coarse active at t221.55. Approximately20–23hours remain, central14October02:03local; final review pending. No scientific documents or jobs changed. |
| 2026-10-12, launched at22:45:30 America/New_York; verified at22:50:12 | [Fresh-history long-maintenance launch](fresh_zygote_maintenance_launch.md), [registered design](fresh_zygote_maintenance.md), [launch verification](../archive/study-launches/2026-10-13-fresh-zygote-maintenance/launch-verification.json) | Continue all24 accepted t78 endpoints for180 further units through t258, totaling240 units since t18. Three existing histories, four inherited contexts, two clocks; zero new independent histories. All100 software checks and the independent68-source/602-input/432-array audit pass. First actual-start NumPy/GPU prefix and exact replay pass; production at t84.45 with physical gates passing. Estimated28–32hours from launch if gates pass. Each pair must pass unchanged gates; no automatic downstream assays or scientific acceptance. |
| 2026-10-12, completed at21:34:45 America/New_York; independently reviewed13October UTC | [Completed inherited-development formation assessment](fresh_zygote_formation_assessment.md), [assessment data](fresh_zygote_formation_assessment.json), [independent saved-array audit](../archive/study-reviews/2026-10-13-fresh-zygote-formation/independent_review.json) | All24 paths and twelve complete timestep pairs pass unchanged gates. Independent reconstruction checks9,624 regular observations,96,024 dense graphs,144 full checkpoints/native fields and432 inherited start arrays. Sustained formation and late persistence occur in3/3 histories under all four contexts at all three thresholds. Polarity delays onset but is not required; final contrast effects vary by history. Conductances fall41–51%, endpoint growing modes4–6. Maximum field/spectral errors0.01891%/0.10018%; five support mismatches retained. Execution10hours5minutes; GPU idle. Next: separately registered240-total-unit maintenance, then endpoint/behavior assays. Original production provisional records, failures, manuscript and ledger retained. |
| 2026-10-12, observed at18:43:55 America/New_York | [Second fresh-history formation interim assessment](lab_notebook/2026-10-12-fresh-formation-interim-224355.md), [data snapshot](lab_notebook/2026-10-12-fresh-formation-interim-224355.json) | Seventeen of24 paths and eight of12 timestep pairs complete, all recorded gates passing. Histories1101/1102 form sustained differences in all four contexts at both clocks, including feedback off. Polarity-associated onset delays0.45–0.60 units; conductances decline42–51% while endpoint graphs retain4–5 growing chemical modes. Two isolated support mismatches remain within unchanged gates. History1103 feedback-off fine is active at t=40.2. Estimated2¾–3½ hours remaining, central21:35 local; final review separate. Three existing histories, two fully compared; cohort provisional. |
| 2026-10-12, observed at15:28:30 America/New_York | [Fresh-history formation interim assessment](lab_notebook/2026-10-12-fresh-formation-interim-192830.md), [data snapshot](lab_notebook/2026-10-12-fresh-formation-interim-192830.json) | Nine of24 paths and four of12 timestep pairs complete; all recorded gates pass. History1101 forms sustained differences in all four contexts, including feedback off, with polarity-associated onset delayed0.45 units. Contact conductances fall43–51% but endpoint graphs retain4–5 growing chemical modes. One40/41-edge mismatch remains within unchanged spectral/transport gates. History1102 feedback-off fine is active at t=52.8. Estimated6–7 hours remaining, around21:30–22:30 local; final independent review separate. Three existing histories, one fully compared so far; no scientific acceptance or maintenance extension. |
| 2026-10-12, launched at 11:29:21 America/New_York | [Inherited fresh-history formation launch](fresh_zygote_formation_launch.md), [registered design](fresh_zygote_formation.md), [independent pre-launch audit](../archive/study-launches/2026-10-12-fresh-zygote-formation/prelaunch-audit.json) | Twenty-four full t=18–78 continuations at dt=0.00375/0.001875, nested within three existing histories and four mechanical contexts. Actual developmental chemistry/geometry and compensation retained; only the declared step horizon changes. All82 software checks pass; independent audit verifies63 source pins,523 input pins and432 inherited arrays. Process675358 running; first actual-start CPU/GPU prefix passes, and production reaches t=20.85 with physical gates passing at11:32:38. Formation uses primary contrast0.1 plus0.05/0.2 sensitivity and complete24-unit sustained windows. Provisional15–18 hours if gates pass; update after first full pair. No240-unit extension or accepted scientific claim. |
| 2026-10-12, completed at 10:42:55 America/New_York | [Completed mature-timestep assessment](fresh_zygote_mature_clock_fix_assessment.md), [assessment data](fresh_zygote_mature_clock_fix_assessment.json), [independent saved-array audit](../archive/study-reviews/2026-10-12-fresh-zygote-mature/independent_review.json) | All 24 continuations and twelve timestep pairs pass, within three existing histories. Independent reconstruction of 72 checkpoint states/density fields and 9,624 dense graphs accepts dt=0.00375/0.001875 over physical t=18–24. Maximum density/spectral discrepancies are 0.000738%/0.000981%; every recorded physical and restart gate passes. Chemical contrast grows 4.98–5.78-fold in every branch, including feedback off, while conductances decline 9.56–12.86%; endpoint graphs retain 8–9 growing chemical modes. About 2 hours 8 minutes of execution. Next is the separately gated 60-unit formation test; no new simulation launched. Original failures, production provisional fields, ledger and manuscript retained. |
| 2026-10-12, observed at10:35 America/New_York | [Mature-timestep interim assessment](lab_notebook/2026-10-12-mature-timestep-interim-143510.md), [data snapshot](lab_notebook/2026-10-12-mature-timestep-interim-143510.json) | Twenty-two of24 continuations and11 of12 comparisons complete, all recorded gates pass. Largest dense spectral difference0.000981%, density-field difference0.000738% against unchanged1% gates; no between-clock topology mismatches. Last history1103 full-feedback coarse run active at t=21; fine pending. Chemical log-contrast grows4.98–5.78-fold over six units, still no persistence or identity claim. Estimated8–12 minutes remaining, conditional on gates; independent review separate. |
| 2026-10-12, relaunched at 08:34 America/New_York | [Corrected mature-timestep qualification launch](fresh_zygote_mature_clock_fix_launch.md), [registered scheduler correction](fresh_zygote_mature_clock_fix.md), [independent pre-launch audit](../archive/study-launches/2026-10-12-fresh-zygote-mature-clock-fix/prelaunch-audit.json) | Twenty-four continuations of the actual twelve t=18 endpoints through t=24 at dt=0.00375/0.001875, within three existing histories. Sixty-six software checks passed, including the real coordinator-loop initial-checkpoint/restart regression. Original failed scheduling attempt retained; 24 unchanged start files and one qualified prefix reused with pinned provenance. Process656696 running; first trajectory reached t=20.1 at08:35:58 with physical gates passing. Provisional2–3 hours if gates pass; refine estimate after the first pair. No new histories, model changes or long scientific extension. |
| 2026-10-12, initial mature attempt stopped at physical t=18 | [Mature-clock scheduling stop assessment](fresh_zygote_mature_qualification_assessment.md), [data assessment](fresh_zygote_mature_qualification_assessment.json), [separate scheduler-fix registration](fresh_zygote_mature_clock_fix.md) | First actual-start CPU/GPU prefix passed, but initial checkpoint scheduling called the positive-duration resolver with elapsed zero. No six-unit trajectory advanced and no comparison completed. Original attempt, sources, status and evidence retained. The correction accepts step zero only in the coordinator, aliases unchanged starts and retains all physics, integrators and thresholds. |
| 2026-10-12, launched at 08:19 America/New_York | [Fresh-history mature-timestep qualification launch](fresh_zygote_mature_qualification_launch.md), [registered design](fresh_zygote_mature_qualification.md), [independent pre-launch audit](../archive/study-launches/2026-10-12-fresh-zygote-mature-qualification/prelaunch-audit.json) | Twenty-four six-unit numerical continuations from the twelve actual t=18 developmental endpoints, comparing dt=0.00375 and 0.001875 in all four contexts within three existing histories. Zero new histories, no chemistry reset or feedback switch. Fifty-eight software checks and the independent inheritance audit passed. Process 654752 launched; initial integrity verification precedes actual-start CPU/GPU prefixes. Stop on any failure; acceptance requires independent post-run review. No 60/240-unit science launched. |
| 2026-10-12, completed at 04:43 America/New_York | [Finer matched-control completed assessment](fresh_zygote_control_completion_assessment.md), [data assessment](fresh_zygote_control_completion_assessment.json), [independent saved-array review](../archive/study-reviews/2026-10-12-fresh-zygote-controls/independent_review.json) | Six new history-1103 paths complete in 5 hours 40 minutes. All three new control pairs pass unchanged gates; dense spectral maxima are 0.537%, 0.341% and 0.287%. Together with accepted feedback-off refinement and independently reconstructed earlier pairs, all twelve preparations across three fresh histories have scoped numerical support through t=18. Different refinement ladders remain explicit, and the original failed pilot remains failed. Endpoints remain near uniform; next is mature-timestep qualification on actual endpoints, then separately gated long formation/maintenance. No new simulation launched. |
| 2026-10-11, launched at 23:03 America/New_York | [History-1103 finer matched-control launch](fresh_zygote_control_completion_launch.md), [frozen design](fresh_zygote_control_completion.md), [launch verification](../archive/study-launches/2026-10-12-fresh-zygote-control-completion/launch-verification.json) | Six new numerical paths: tension/adhesion, polarity and full coupling, each at dt=0.000234375 and 0.0001171875 through t=18. Two accepted feedback-off references reused read-only; zero new independent histories. Fifty software checks and the independent frozen-start audit passed. First actual-start prefix passed and production is running on the dedicated GTX 1080 Ti. Estimated total 6–8 hours if gates pass; stop on any failure. Original failed pilot retained. No long scientific continuation launched. |
| 2026-10-11, completed at 21:10 America/New_York; independently reviewed 2026-10-12 UTC | [History-1103 completed timestep-refinement assessment](fresh_zygote_time_refinement_assessment.md), [data assessment](fresh_zygote_time_refinement_assessment.json), [independent saved-array review](../archive/study-reviews/2026-10-12-fresh-zygote-time-refinement/independent_review.json) | The dt=0.000234375/0.0001171875 feedback-off pair passes every inherited gate: maximum dense spectral discrepancy 0.4936%, density-field discrepancy 0.1007%. Completed t=18 with sixteen cells and fifteen abscissions in 76.5 minutes. One new numerical path, zero new independent histories. Original failure retained; full cohort remains unqualified. Next: six separately registered finer matched-control paths for history 1103. No new simulation launched. |
| 2026-10-11, launched at 19:53 America/New_York | [History-1103 timestep-refinement launch](fresh_zygote_time_refinement_launch.md), [frozen diagnostic design](fresh_zygote_time_refinement.md) | One new full zygote repeat at dt=0.0001171875 versus the immutable saved dt=0.000234375 reference. Zero new independent histories. Gates/model unchanged; original failed cohort retained. Actual-start prefix passed; independent post-run review is required. |
| 2026-10-11 | [Fresh-zygote pilot launch](fresh_zygote_pilot_launch.md), [frozen design](fresh_zygote_pilot.md) | Three registered independent histories with matched mechanical controls and developmental timesteps. The longer scientific window is separately gated. |
| 2026-10-11, stopped at 17:34 America/New_York | [Fresh-zygote stopped-design assessment](fresh_zygote_pilot_assessment.md), [data assessment](fresh_zygote_pilot_assessment.json), [saved-evidence audit](../archive/study-reviews/2026-10-11-fresh-zygote-stopped/independent_review.json) | Eighteen paths complete; eight of nine pairs pass. History 1103 feedback-off fails the 1% dense spectral gate at t=11.43; six controls remain unexecuted. The cohort is unqualified. Further full-start timestep refinement takes priority over long continuations. |
| 2026-10-11, 11:47 America/New_York | [Fresh-zygote interim assessment](fresh_zygote_pilot_interim.md), [data snapshot](fresh_zygote_pilot_interim.json) | Six paths and three pairs completed at that observation time; all pass their recorded gates. This is a saved interim observation, not live progress or final acceptance. |
| 2026-10-11, 16:13 America/New_York | [Fresh-zygote interim assessment](lab_notebook/2026-10-11-fresh-zygote-interim-161352.md), [data snapshot](lab_notebook/2026-10-11-fresh-zygote-interim-161352.json) | Fifteen paths and seven pairs complete; recorded numerical gates pass. About 4–5 hours of developmental computation remain. The final historical-document check needs explicit reconciliation of authorized manuscript edits. |
| 2026-10-11 | [Matched-development completed assessment](development_control_qualification_assessment.md) | Scoped numerical acceptance on one analytic preparation; zero new independent scientific histories. |
| 2026-10-11, import date | [Status history moved from the README](lab_notebook/2026-10-11-readme-status-history.md) | Original reports, engineering updates and superseded next steps retained as historical text. Import date is not the event date of every paragraph. |
| 2026-10-11 | [README consolidation record](../archive/study-document-snapshots/2026-10-11-before-readme-notebook-consolidation/migration.json) | Verbatim original README and transfer inventory; no scientific result is altered by the reorganization. |

Earlier execution dates, launches, failures and completed reviews remain in the [run-record catalog](lab_notebook/run_records.md). Reports remain at their recorded paths so source/evidence hashes and protocol references remain reproducible. The catalog is a navigation aid, not an acceptance list.

## Live progress

Latest completed assessment: **October 14** — [finite evolving neighbors](fresh_finite_neighbors_assessment.md) is complete and independently reviewed. Distinct stable outcomes and conditional withdrawal retention survive without clamped neighbor concentrations in the selected contexts. Next: matched moving-geometry checks with qualified GPU/timestep gates. No follow-up was launched. Earlier observations below are retained as dated history.

At the **13October17:55:00 America/New_York interim**, the [long-maintenance study](lab_notebook/2026-10-13-fresh-maintenance-interim-215500.md) has completed17/24 paths and8/12 paired comparisons, all with passing recorded gates. Histories1101/1102 are fully compared in all four contexts; established patterns persist even after polarity/full snapshots lose growing uniform-state modes. History1103 feedback-off fine is active at t89.55, maintenance elapsed11.55. About8–10hours remain, central completion14October02:04local, conditional on speed and gates. [Live status](../output/studies/fresh-zygote-maintenance/status.json), [active fine progress](../output/studies/fresh-zygote-maintenance/h1103_off_fine/gpu-progress.json). The rest of history1103 and final independent review remain pending. Earlier dated entries retain their original observation times.

At the **13October06:15:01 America/New_York interim**, the [fresh-history long-maintenance study](lab_notebook/2026-10-13-fresh-maintenance-interim-101501.md) has completed six of24 paths and three of12 full comparisons, all passing their recorded gates. Completed history1101 contexts (feedback off, tension/adhesion, polarity) retain contrast throughout the full240-total-unit trajectory. The polarity context persists after its sampled frozen-uniform growing modes reach zero; no endpoint stability or identity claim follows. Full-feedback coarse is at physical t221.55, maintenance elapsed143.55. Approximately20–23hours remain, central completion14October02:03local, conditional on speed/gates. [Live coordinator status](../output/studies/fresh-zygote-maintenance/status.json) and [active coarse progress](../output/studies/fresh-zygote-maintenance/h1101_full_coarse/gpu-progress.json). Other histories and final independent review remain pending. Earlier launch/interim paragraphs retain their original observation times.

The [fresh-history long-maintenance continuation](fresh_zygote_maintenance_launch.md) is running, launched12October at22:45:30 America/New_York. It carries the24 accepted formation endpoints from physical t78 to258, giving240 total elapsed units since t18, with three existing histories and all four contexts at both mature clocks. At22:50:12, the first feedback-off coarse path had reached t84.45 (maintenance elapsed6.45); its actual-start NumPy/GPU prefix and exact replay passed, and all recorded physical checks passed. No complete path/pair is finished at this observation. The [coordinator status](../output/studies/fresh-zygote-maintenance/status.json), [first path progress](../output/studies/fresh-zygote-maintenance/h1101_off_coarse/gpu-progress.json), [protocol](../output/studies/fresh-zygote-maintenance/protocol.json) and [log](../archive/study-launches/2026-10-13-fresh-zygote-maintenance/run.log) are live records. Provisional estimate28–32hours from launch if gates pass; update after the first full pair. Numerical/scientific acceptance requires a separate completed review. No endpoint/identity assay is started by this coordinator.

The [inherited fresh-history formation pilot](fresh_zygote_formation_launch.md) is complete. Its [independent completed assessment](fresh_zygote_formation_assessment.md) accepts all twelve full-horizon comparisons at dt=0.00375/0.001875, physical t=18–78. Three existing independent histories form sustained differences under all four inherited mechanical contexts, including feedback off; these are chemical patterns, not qualified biological identities. The coordinator finished12October at21:34:45 America/New_York after10hours5minutes, consistent with the revised forecast, and the dedicated GPU was idle at that completed review. The [coordinator status](../output/studies/fresh-zygote-formation/status.json), [frozen protocol](../output/studies/fresh-zygote-formation/protocol.json) and [log](../archive/study-launches/2026-10-12-fresh-zygote-formation/run.log) remain original execution records, including provisional/pending-review fields and the name of the last case. Acceptance is recorded separately. The earlier interim entries retain their original observation times. The240-total-unit maintenance continuation is the next separately registered test; this review launches no simulation. README claims reflect the scoped result; manuscript and results-ledger snapshots remain unchanged.

The [corrected mature-timestep qualification](fresh_zygote_mature_clock_fix_launch.md) is complete, and its [independent assessment accepts all twelve short mature-clock comparisons](fresh_zygote_mature_clock_fix_assessment.md). All actual endpoints reach t=24 at both clocks; no longer simulation is launched by the review. The [coordinator status](../output/studies/fresh-zygote-mature-clock-fix/status.json), [frozen protocol](../output/studies/fresh-zygote-mature-clock-fix/protocol.json), [first trajectory progress](../output/studies/fresh-zygote-mature-clock-fix/h1101_off_coarse/gpu-progress.json) and [log](../archive/study-launches/2026-10-12-fresh-zygote-mature-clock-fix/run.log) remain original execution records, including provisional/pending-review fields; the separate assessment records acceptance. The initial [attempt](fresh_zygote_mature_qualification_assessment.md) remains failed at elapsed zero on a scheduling error, despite a passing actual-start CPU/GPU prefix; its source, status and evidence remain intact. The correction preserved audited starts, physics and thresholds. Long scientific continuations remain separately gated.

The [history-1103 finer matched-control completion](fresh_zygote_control_completion_launch.md) is complete, and its [independent assessment accepts the registered finer control comparisons](fresh_zygote_control_completion_assessment.md). All twelve combined history–branch preparations now have scoped numerical support through t=18 under their declared timestep ladders. The [coordinator status](../output/studies/fresh-zygote-control-completion/status.json), [frozen protocol](../output/studies/fresh-zygote-control-completion/protocol.json), [first trajectory progress](../output/studies/fresh-zygote-control-completion/h1103_tension_adhesion_development_half/gpu-progress.json) and [run log](../archive/study-launches/2026-10-12-fresh-zygote-control-completion/run.log) remain original execution records, including their provisional/pending-review fields. That assessment did not launch a new simulation; the next qualification is registered separately above.

The preceding [history-1103 full-start timestep refinement](fresh_zygote_time_refinement_launch.md) is complete, and its [independent assessment accepts the finer feedback-off pair](fresh_zygote_time_refinement_assessment.md) within the registered short developmental window. Its [coordinator status](../output/studies/fresh-zygote-time-refinement/status.json), [trajectory progress](../output/studies/fresh-zygote-time-refinement/h1103_off_development_quarter/gpu-progress.json) and [run log](../archive/study-launches/2026-10-11-fresh-zygote-time-refinement/run.log) remain original execution records; their provisional/pending-review fields are not rewritten. The two accepted paths are reused read-only by the new study.

For the fresh-zygote study, local live records are:

The developmental coordinator has stopped on the recorded numerical gate. See the [stopped-design assessment](fresh_zygote_pilot_assessment.md) for the retained failure and next diagnostic; the earlier interim entries are dated observations, not the current state.

- [Coordinator status](../output/studies/fresh-zygote-pilot/status.json).
- [Frozen protocol](../output/studies/fresh-zygote-pilot/protocol.json).
- [Process metadata](../archive/study-launches/2026-10-11-fresh-zygote-pilot/process-launch.json) and [execution log](../archive/study-launches/2026-10-11-fresh-zygote-pilot/run.log).
- Per-trajectory `gpu-progress.json`, followed by immutable result and paired-comparison records.

Large study outputs are local artifacts on the data drive; they are not required to browse the public documentation. [Storage layout](output_storage.md).

## Recording future work

1. Add a dated entry or link to a dated launch/interim/assessment record. Include the observation time and timezone; preserve older entries.
2. Record the question, preparation, history IDs, interventions, protocol path/hash, numerical gates and decision. Count histories separately from nested branches, cells and repeats.
3. Separate execution status, numerical acceptance and scientific interpretation. Record failed or uninformative comparisons and unresolved conditions explicitly.
4. Put runtimes, completion forecasts, process/storage notes and interim values here. A running or completed job is not a new README claim.
5. After required checks and review, update the README only if the model, a supported claim or an open failure changes. Curating the hashed ledger/manuscript is a separate evidence update; do not rewrite recorded scientific inputs for editorial consistency.

## 19 October 2026 — matched current-context challenge launched

At 09:41 America/New_York, launched the [current-context response study](current_context_response.md) on the production GTX1080Ti (PID 438660). Two histories, 1101 and 1103; two retained target states, unpulsed/negative/positive matched doses, and two clocks: 24 paths. Both target preparations inherit the same low-state current recipient geometry, polarity and neighbor chemistry at t=354. Follow to t=378. This tests response under matched initial surroundings; it does not establish autonomous identity.

Uses the benchmarked single-pass level-1 checkpoint writer and unchanged optimized numerical backend. All 18 targeted tests passed before registration. Protocol SHA256: `ec44636f79c30dd895a477da66aacc9214c5b054fdf5080df5b509f703ab9b28`. Results are on data4 under `output/studies/current-context-response`; [launch metadata](current_context_response_launch.json). Initial estimate 6–8 hours, conditional on numerical gates; no scientific outcome accepted at launch.

## 19 October 2026 — matched current-context response reviewed

[Accepted scoped assessment](current_context_response_assessment.md): all 24 paths / 12 paired-clock comparisons / eight registered response classifications pass a separate saved-data and independent BDF audit. Both histories 1101 and 1103 retain distinct baseline chemical states and distinct early dose responses after matching their current starting surroundings. Response contrast is concentrated before elapsed 6; baseline state separation persists to elapsed 24. No autonomous-identity claim. Coordinator 5 h 34 min; review 157 s. Twelve unchanged sham histories/chemistry arrays match earlier optimized runs exactly; historical summed runtime is 27% shorter. Next: reciprocal common high-state environment, then history 1102. No new simulation launched.

## 19 October 2026 — reciprocal current-context response launched

At 16:00 America/New_York, launched the [reciprocal experiment](reciprocal_current_context_response.md): both retained states now share the current surroundings of the high-state wait endpoint. Same histories 1101/1103, donor states, absolute doses and clocks as the accepted low-recipient test. The high state is the sham and the low state is transplanted; 24 paths from t=354 to378. Uses the unchanged optimized numerical backend and single-pass writer. Sixteen targeted tests passed. PID 486770; protocol SHA256 `a732f4720e4e725442561e1c23af185cee6a325b7bd64c0b03fc381fd9092baf`. [Launch metadata](reciprocal_current_context_response_launch.json). Outputs on data4 under `output/studies/reciprocal-current-context-response`. Initial estimate 5.5–7 hours, conditional on gates. No new scientific outcome accepted at launch.

## 19 October 2026 — reciprocal current-context response reviewed

[Scoped acceptance](reciprocal_current_context_response_assessment.md): all 24 paths, 12 paired-clock comparisons and eight registered effects pass separate saved-data/BDF review. Both histories 1101/1103 retain distinct early state responses in the common high-state surroundings, consistent with the prior low-state recipient test. Early RMS is 0.5296–0.5307 and 0.5040–0.5041, respectively. Exploratory cross-environment analysis finds a smaller high-state context effect in history 1101 (~0.0264), but not above the effect floor in history 1103 (~0.0071). Baseline states remain distinct through 24 units; pulse-response contrast is mainly early. Twelve high-state sham histories/chemical arrays exactly match prior optimized paths. Coordinator 5 h 58 min; audit 471.8 s. Next priority: history 1102 in both matched environments with appropriate optimized-preparation validation. No new simulation launched.

## 19 October 2026 — history 1102 both current environments launched

At 22:32 America/New_York, launched [history1102-current-context](history1102_current_context.md), PID 534277. Four optimized waiting replays (t330–354, two states/two clocks) compare to accepted original-backend references before automatically proceeding to 24 matched-current-context controls/challenges (low/high current environments, both states/signs/clocks, t354–378). Unchanged sham challenges also retain full-window backend and normalized-waveform comparisons. Uses single-pass optimized checkpoints; all 18 targeted tests passed. Protocol SHA256 `b703a291a6b5cb067a4800f77330c85e3e3bad20594a1a94de816bd8f517a0ab`. [Launch metadata](history1102_current_context_launch.json). Outputs on data4 under `output/studies/history1102-current-context`. Initial forecast 7–9 hours conditional on all gates. One additional existing history; no new scientific result accepted at launch.

## 20 October 2026 — history1102 current-context cohort completion reviewed

[Scoped acceptance](history1102_current_context_assessment.md): all 28 paths (four waiting validations plus 24 scientific paths), 14 clock pairs, 16 original-backend comparisons and eight registered outcomes pass separate saved-data/BDF review. History1102 agrees with1101/1103: state-dependent early responses persist in both tested common current environments. Refined early RMS is0.5360–0.5372 in low surroundings and0.5296–0.5307 in high surroundings, above0.01. Exploratory high-state context modulation (~0.0248) is resolved, as in1101; late single-pulse contrast is small while baseline states remain distinct. Coordinator6h21min; audit668.5s. Three existing histories now complete this cohort; no autonomy/identity claim and no new simulation launched.

## 20 October 2026 — native developmental-state response launched

At22:38 America/New_York, launched [native-development-response](native_development_response.md), PID673370:72 paths in the existing polarity branches of histories1101–1103. Select min/max activator IDs at t78 and use their actual untouched t258 states, without equilibrium preparation or withdrawal conditioning. Selected low/high IDs:1101=23/24,1102=26/21,1103=26/15. Two recipient positions, two native donor states, control/±equal absolute amounts, paired continuation clocks. Native-state shams and cross-cell copies continue to t282 with moving mechanics. Source-wrapper ZIP member CRCs/sizes match every native member; only neutral scale-one schedule metadata is added. Nineteen tests pass. Uses optimized GPU/single-pass checkpoint writer and per-path prefix/replay/physical/timestep gates. Protocol SHA256 `47308b4f9eb8fb5a40dd2393aa77af7cfda883b9c3ff62ddbcbac700347a10a6`. [Launch record](native_development_response_launch.json). Outputs on data4; initial estimate18–24hours. Retrospective selection from known histories, extreme cells and one mechanical branch: no onset-time, prevalence, autonomy or polarity-necessity claim. No result accepted at launch.

## 21 October 2026 09:22 America/New_York — native-development interim

[Saved interim](lab_notebook/2026-10-21-native-development-interim-092210.json):35/72 paths and17/36 clock pairs complete, all recorded gates pass. History1101 completes both recipient contexts; eight registered response records are resolved, early RMS0.529 in low surroundings and0.497 in high surroundings, with normalized waveform clock errors <=3.315e-6. History1102 low-recipient final refined pulse is active at18.3/24; history1103 not started. Unpulsed history1101 states remain separated, but concentrations depend strongly on recipient position. No completed independent review and no cohort-wide native-development claim yet. GPU/process healthy. Remaining estimate approximately11hours, central completion around20:30 on21October, provisional range19:30–21:30 if throughput and gates remain similar. No new job launched or numerical source changed.
