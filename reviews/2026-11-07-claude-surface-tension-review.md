# Review: recovery assay and the independent-tension prototype

Claude (Opus 5.5), 2026-11-07, about 23:10–23:30 EST. This review covers four
studies completed since my calibration review that afternoon:

- [contact recovery](../docs/contact_recovery_assessment.md), with its
  [audit correction](../docs/contact_recovery_audit_recovery.md)
- [axisymmetric surface/contact-tension screen](../docs/surface_contact_tension_assessment.md)
- [full-3D audit](../docs/surface_contact_3d_assessment.md)
- [Cartesian mesh refinement](../docs/surface_contact_mesh_assessment.md)

The doublet-calibration study registered during this review is discussed in
section 1. It was still running when I finished.

I read the protocols, configs, assessments, the solver
(`embryo/surface_contact_screen.py`), and parts of the 3D module. I remeasured
saved fields. I also ran small scratch checks with the project's own solver,
unchanged:

- continuing the 1x path;
- varying the interface width;
- a junction-exclusion test of the angle estimator;
- a medium-invasion test;
- a forecast for the running calibration.

They are exploratory and unregistered, and are listed at the end.

## Main assessment

This round answers the main mechanical question from my last two reviews.
Raising the old adhesion amplitude couldn't produce embryo-like compaction.
A model with separately set free-surface and contact tensions can, while keeping
cells distinct. It reproduces the sharp-interface force balance (Young–Dupré)
within about 2° at 2x and 4x. That result survives full 3D, one imposed
non-axisymmetric distortion, and a second Cartesian mesh. The numerical work is
excellent and the claims are carefully limited.

What this establishes is **verification**: the solver gets the right answer for a
problem whose answer is known. It isn't calibration or biological validation.
For two identical cells the angle follows from the tension ratio, so matching it
shows the code is correct, not that the biology is captured. The prototype's
value will be decided by what comes next. Three things will decide it:

- whether its tension parameterization can express what sorting and polarity need
  (it can't yet, see section 2);
- whether it works for more than two cells and through division;
- whether developmental conclusions survive moving onto it.

The project shouldn't spend more effort on doublets.

## What holds up

**The recovery assay matched my forecast.** The forecast came from my scratch
axisymmetric solver, written before the registered results existed. It agrees
with the registered 3D assay to the displayed digits:

| Quantity | My forecast (axisymmetric) | Registered result |
| --- | ---: | ---: |
| Contraction: tangent compress / separate | 79.1% / 74.2% | 79.1% / 74.2% |
| Contraction: overlap compress / separate | 79.4% / 74.6% | 79.4% / 74.6% |
| Largest rate after perturbation, t=20.4–21 | 7.0e-3 to 9.6e-3 | 0.0070–0.0096 |
| Tangent undisturbed rate at t=21 | 8.10e-4 | 8.03e-4 to 8.07e-4 |
| Overlap source passes force screen at t=15 | yes (7.2e-5) | yes |
| Common state: fails at t=15, passes at t=21 | .0022 / .0006 length units | .00247 / .00073 |

Two things follow. The registered window was too short to show full recovery,
as forecast; my run says the perturbed paths re-enter the separation limits near
t≈26–27.5. Second, a cheap axisymmetric solver predicts registered doublet
results essentially exactly. The tension screen is also axisymmetric, and the
3D audit matched it (angle within 0.16°). Doublet studies can be designed and
forecast in minutes before anything is registered.

Not extending the assay after seeing the result was the right call. The
radius-audit correction is legitimate. It compared float32 occupancy with
float64-plus-carry occupancy, a 5e-9 voxel difference against a 4-voxel safety
limit. The failed audit is kept byte-for-byte.

**The tension prototype is well built.**

- The energy is a clean multiphase-field form with an explicit medium phase and
  projection onto the simplex.
- For a binary interface, σ_ij = (k_i+k_j)·ε√2/6 holds exactly. I checked the
  derivation; their planar checks give 0.18% energy error and a third-phase
  fraction of 4e-6.
- With k_cell=1.5 and k_m=2f−1.5: α=0.75/f, giving 82.8°, 136.0° and 158.4°.
  I confirmed these.
- I reran the cap fit with junction exclusions of 2ε to 5ε. The angle moves by
  at most 0.4°, so the estimator isn't contaminated by the diffuse junction.
  Fitting the medium contour instead of the cell contour gives the same angle.
- In the sharp limit, separation and angle are linked through cell volume.
  The measured separations agree with sharp truncated-sphere geometry within
  about 0.04R at ε/R=.2125, and within 0.008R at ε/R=.1. The difference
  shrinks as the interface narrows.

**The 3D audit and mesh check are convincing as code verification.** Fields
match the revolved axisymmetric solution to 3.4e-3, and the angle to 0.16°. The
mesh change moves the angle by 0.033°. CUDA matches NumPy to 3e-16. Restarts are
exact. The 3D and mesh studies needed no recovery adapters.

**The scoping is good.** No document claims an axis, sorting or identity. The
assessments say the 1x baseline also recovers the distortion, so recovery isn't
attributed to the stronger tension.

## 1. Matching Young's law verifies the solver; it doesn't calibrate it

For a symmetric doublet the cap angle is set by α=σcc/(2σcm). The model takes
that ratio as input, so reproducing the angle tests the numerics.

That is valuable, but it also means "calibrate tension ratios against measured
doublet geometry", the plan's next step, has one free number and one target.
It will fit, and the fit won't tell you anything new. It is also partly circular
with the experiments. In this literature, contact tension is usually inferred
from measured surface tension and the contact angle through the same force
balance. Firmin et al. 2024, for example, measure surface tension by
micropipette aspiration.

**Update during this review.** Another session registered and launched
[`doublet_calibration`](../docs/doublet_calibration.md) at 23:11–23:17. It uses
Firmin's primary source workbooks and states the circularity itself ("angle
agreement is a constitutive calibration, not independent validation").

- Its target, the median of embryo-level α values, is 0.3389. This gives
  f=2.2132 and a sharp-interface angle of 140.38°.
- The measured median external angle is 139.29°.
- These primary numbers replace the secondary-source 80°→150° range I used
  before.
- Embryo-level tension changes from first to last session are 2.8× (free
  surface) and 1.49× (contact). So contact tension also rises in these data, not
  only free-surface tension. The tension screen's "fixed contact tension" framing
  is a simplification of that.

**I forecast the calibration with the axisymmetric solver** before reading any
of its case outputs (`e4_forecast.py`):

| | Angle at t=30 | Separation / R | Rate at t=27 |
| --- | ---: | ---: | ---: |
| My forecast, spacing .014 | 141.59° | 1.20523 | 6.0e-6 |
| My forecast, spacing .0105, both clocks | 141.62° | 1.20519 | 5.6e-6 |
| Registered 3D, spacing .014, both clocks (completed) | 141.69° | 1.20478 | — (1.7e-6 at t=30) |
| Registered 3D, spacing .0105, coarse clock (completed) | 141.69° | 1.20490 | — (1.6e-6 at t=30) |

The last refined path was still running when I finished. I expect it to match,
stationary and passing every mechanical gate. That puts the model about 1.3°
above the sharp prediction and about 2.4° above the measured median
angle. That is well inside the 8° tolerance. It is still a constitutive
consistency check: a pass will add little beyond what the audits have already
shown.

Targets that could fail are multicellular:

- packing of 4 and 8 cells;
- the fraction of each cell's surface that is free;
- the distribution of contact areas, and how it changes during compaction;
- which cells end up inside at 16 cells.

These depend on the tension law *and* on the representation, junction behavior
and division. A doublet can't exercise any of those.

## 2. One coefficient per phase can't express the tensions sorting needs

Each phase has one weight k_i, and every interface tension is a sum,
σ_ij=(k_i+k_j)S. With N cells that gives N+1 parameters for N(N+1)/2 interface
types. The constraint has consequences:

- **Heterotypic tension is always the mean of the homotypic ones.**
  σ_AB=(σ_AA+σ_BB)/2 exactly, so there is no differential-adhesion drive for
  sorting. The energy reduces to Σ_i k_i·(total surface area of phase i). Any
  sorting would come only from shape effects of per-cell area penalties.
- **Every pair of cells has the same adhesion work.**
  W_ij=σ_im+σ_jm−σ_ij=2k_m·S, whatever the cell types. Adhesion can't differ
  between cell pairs.
- **One cell can never fully spread over another.** The spreading coefficient
  is σ_Bm−σ_Am−σ_AB=−2k_A·S, always negative.
- **Free-surface tension can't change independently of contact tension within
  a cell.** In mouse, cells that inherit the apical domain are less contractile
  and stay outside; more contractile cells are internalized (Maître et al.,
  Nature 2016; Samarage et al., Dev Cell 2015). Here, a cell with a softer free
  surface must also have softer contacts, by the same amount.

None of this matters for two identical cells, which is all that was tested.
But it rules out item 7 (sorting) and any polarity-dependent mechanics in the
current form. Fix it before the multicell work, not after. Use a pairwise
tension matrix: a multiphase-field form with interface terms for each pair, plus
a higher-order term that keeps third phases out of binary interfaces. Then test
an **asymmetric** doublet against the Neumann triangle. That is the first
non-trivial check of a pairwise law. Once implemented, it runs in minutes in the
axisymmetric solver.

## 3. The 1x baseline is slow, not unsettled, and sits 6.5° off Young

The assessment calls 1x unsettled: it fails the stationarity screen and the
common-state screen. That is correct for the registered window, but the history
shows something more specific. **The two preparations are on the same
trajectory, offset by 15 time units.** The tangent state at t=27 is 84.28° with
separation 1.5645R. The cap state at t=12 is identical to four digits. The same
holds at t=24 vs t=9 and at t=30 vs t=15.

I continued the saved t=30 cap field (grid .0105, fine clock) with the
project's own `advance`:

| t | Angle | Separation / R | Largest projected rate |
| ---: | ---: | ---: | ---: |
| 30 (saved, remeasured) | 88.755° | 1.5389 | 5.2e-4 |
| 45 | 89.255° | 1.5360 | 8.8e-5 (passes 1e-4) |
| 60 | 89.339° | 1.5355 | 1.5e-5 |
| 77 | 89.353° | 1.5354 | 2.0e-6 |

1x settles at **89.35°**, 6.5° above the Young value of 82.82°. That is inside
the registered 8° tolerance, but well outside the 0.9–1.8° at 4x and 2x. It
matters because low gains are where earlier, less compacted stages sit, and that
is where the model maps tensions to angles worst.

**Effect of interface width** (cap preparation, run to a projected rate of
2e-6; ε/dx is about 4 throughout):

| ε / R | 1x angle (offset) | 2x angle (offset) | 4x angle (offset) | Pure-core fraction at 2x |
| ---: | ---: | ---: | ---: | ---: |
| .2125 (production) | 89.35° (+6.53) | 137.71° (+1.76) | 157.49° (−0.90) | 0.19 |
| .15 | 88.66° (+5.84) | 138.09° (+2.14) | 158.59° (+0.21) | 0.37 |
| .10 | 87.55° (+4.73) | 137.85° (+1.89) | 158.93° (+0.55) | 0.55 |

At 1x the offset is mostly a width effect. Going from ε/R=.2125 to .10 removes
1.8° of the 6.5°. A straight-line extrapolation leaves about 2.5–3° at zero
width. At 2x and 4x the offset stays within about ±2° at every width and doesn't
trend cleanly to zero. That points to a floor of 1–2° from the estimator and
discretization; the project's own estimator test allows 2°.

I also checked whether the medium phase invades a flat cell–cell interface at low
gain (f=0.8–1, `e5_ghost.py`). It doesn't: a seeded medium decays, though more
slowly as f falls. So the model has no third-phase instability at pre-compaction
ratios down to α≈0.94.

Two practical points:

- **Use a measured f→angle table at the production width for calibration.**
  The sharp formula is off by 6.5° at low compaction.
- **At the production width, only about 19% of a cell is "pure" (u≥0.9).**
  The rest is diffuse interface. That matters once chemistry is coupled through
  contact regions. It argues for a thinner interface in developmental runs, but
  the cost rises steeply. At fixed mobility, interfaces move at about m·k·ε²·κ:
  my ε/R=.1 runs needed about 4× longer model time to settle. Halving ε costs
  well over an order of magnitude.

Model time also depends on ε and mobility. Nothing here is calibrated to embryo
time yet. One timescale needs fixing before any developmental rate comparison:
for example, the doublet relaxation time against a measured compaction duration.

## 4. The elliptic challenge couldn't discriminate

Both 1x and 2x recover the 8% stretch, with contraction above 99.98%. The
assessment says this itself. For identical cells under gradient flow, recovery
from a small symmetric mode is expected. I wouldn't add more doublet
perturbations. The informative stability questions are multicellular:

- T1 neighbor exchanges;
- fourfold junctions;
- whether a 4-cell aggregate prefers tetrahedral or planar packing.

## 5. Two mechanical models now coexist

The developmental results all rest on the old overlap/attraction law: whole-wave
formation, the feedback-by-division contact correlation, rounding, moving-cue
plasticity. My exploratory finding was that the old law's stable angle tops out
near 91° and cells merge above that. It hasn't been confirmed in 3D. The
registered panel never equilibrated a doublet, and the recovery assay showed the
A=32 pair is still settling at t=21.

The new calibration preflight adds a second reason for caution. Developmental
exchange uses the shell-overlap estimator, Â=6√2·W/ε
([live transport](../docs/live_transport.md)). In the manufactured fixtures it:

- overstates a radius-0.2 circular contact by **33%**;
- keeps **65%** of its zero-gap value when the cells are a full interface width
  apart.

The old contact panel ended with φ=0.5 gaps of 0.28–1.15 interface widths
(.0117–.0489 / .0425). So in the old model, "contact" weights partly measure
proximity, not contact. The preflight used the new representation's profiles.
The old fields have the same logistic tails, so I expect the same direction,
but the exact percentages haven't been measured on old-model fields. This bears
directly on the [decomposition result](../docs/contact_organization_decomposition_assessment.md),
which attributes the feedback-by-division association mainly to normalized
contact weights.

The plan says not to promote the prototype yet, which is right. But it doesn't
say what happens to the old-law shape and contact results. I'd add one sentence
to README and the plan: shape, contact-weight and rounding results are
conditional on the old mechanics. Which of them survive the new mechanics is
the key integration test (step 5 below).

## 6. Workflow: two of four studies needed post hoc report repairs

- Recovery: a float32/float64 radius comparison in the audit.
- Tension screen: a NumPy bool that couldn't be written to JSON.

Neither changed physics, and both were handled transparently. Both are the kind
of failure an end-to-end dry run catches. Before launch, run the complete
coordinator → worker → report → audit chain on a tiny grid with one or two
steps. The 3D and mesh studies ran clean, so this may already be improving.

## What I'd do next, in order

1. **Make the mechanics decision explicit.** Label old-law shape and contact
   results as conditional. Record that further work on doublet compaction uses
   the new representation. This is a documentation change only.
2. **Replace the additive k_i with a pairwise tension matrix** before any
   multicell or sorting work. Verify an asymmetric doublet against the Neumann
   triangle, plus planar and triple-junction checks. Once implemented, these
   checks run in minutes in the axisymmetric code.
3. **Measure the f→angle table at the production width.** Include f between
   about 0.8 and 1.2, where pre-compaction targets sit. The running calibration
   maps α to f with the sharp formula. That costs only about 1.3° at f=2.21, but
   about 6.5° at f=1. Any stage-resolved calibration using early-session ratios
   needs the measured table.
   Also decide which contact estimator transport will use. The preflight shows
   none passes the sharp-contact gates, so a choice is needed. This is the
   calibration's real decision point, more than the angle.
4. **Build the N-cell version, storing only the few phases present in each
   voxel.** Test 4- and 8-cell aggregates against an independent sharp-interface
   minimizer such as Surface Evolver, then against embryo observables. Add zona
   confinement or state that it's absent; it constrains 4–8-cell packing in vivo.
   The 3-phase GPU code runs at about 1.7 ms per step on 90×90×120 and 4.2 ms on
   120×120×160. These are upper bounds that include the audits. A dense
   33-phase field would be about 11× that, plus a sort per voxel. Active-phase
   storage keeps it close to the 3-phase cost.
5. **Add division in the simplex representation and recalibrate contact
   transport** using the diffuse cell–cell region. Then rerun one existing
   whole-wave history under the new mechanics, with the old-law run as the
   matched comparison. That single comparison tells you which developmental
   conclusions are robust to the mechanics.
6. **Calibrate time** with one timescale before comparing rates with embryos.

**Still open from earlier reviews:**

- the experimental-target scorecard;
- intrinsic noise;
- item 5 (regulatory behavior against targets).

None was touched this round. The scorecard would make step 4's targets explicit
before results arrive.

**On acceleration:** the axisymmetric solver reproduced both the registered
recovery assay and the 3D audit essentially exactly. Use it to forecast and size
every doublet or axisymmetric study before registration. Reserve 3D GPU time for
questions that need symmetry breaking or many cells.

## Supporting numbers and scripts

**Scratch scripts and logs** are in
`/tmp/claude-1000/-home-sji-Documents-Programming-Python-embryogenesis-simulation/d6da5ff6-ed77-4658-8b36-c0887dfa4697/scratchpad/review5/`.
They aren't copied into the repo. All use `embryo/surface_contact_screen.py`
unchanged, at nice 19 with 2 Numba threads.

- `e1_width.py` / `e1.log`: 1x continuation, and the width series at 2x and 4x
  (208 s).
- `e2_cutoff.py`: cap-fit sensitivity to the junction exclusion distance.
- `e3_width1x.py` / `e3.log`: width series at 1x (227 s).
- `e4_forecast.py` / `e4.log`: forecast for the running doublet calibration
  (f=2.213187).
- `e5_ghost.py`: medium invasion test on a flat cell–cell interface.
- The width runs use the cap preparation. Time steps are half the 2D explicit
  limit, capped at .0009375. Each run stops at a projected rate of 2e-6.

**Cap-fit exclusion sensitivity** (saved t=30 tangent fields, grid .0105, fine
clock):

| Exclusion distance | 2ε | 3ε | 4ε | 5ε |
| --- | ---: | ---: | ---: | ---: |
| 2x angle | 137.71° | 137.71° | 137.77° | 137.88° |
| 4x angle | 157.49° | 157.56° | 157.66° | 157.81° |

**Sharp truncated-sphere separations**, equal volumes, separation / R:

| Angle | 82.8° | 89.4° | 136.0° | 158.4° | 180° |
| --- | ---: | ---: | ---: | ---: | ---: |
| Separation / R | 1.598 | 1.549 | 1.213 | 1.070 | 0.945 |

**My earlier recovery forecast** is in `review4/d22_recovery.py` and `d22.log`,
in the same scratch folder.

**Sources:**

- Firmin et al., "Mechanics of human embryo compaction", Nature (2024).
- Maître et al., "Asymmetric division of contractile domains couples cell
  positioning and fate specification", Nature (2016).
- Samarage et al., "Cortical tension allocates the first inner cells of the
  mammalian embryo", Dev Cell (2015).
- My previous review used an 80°→150° human range from an author interview on
  The Node. The primary-workbook numbers in `docs/doublet_calibration_inputs.md`
  supersede it: median last-session angle 139.29°, α=0.339.
