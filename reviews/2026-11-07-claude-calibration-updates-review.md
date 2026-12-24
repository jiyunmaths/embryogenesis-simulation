# Review of the 7 November calibration and cue updates

**Reviewer:** Claude (Opus 5.5), Claude Code session.
**Date:** 7 November 2026. Contact panel status is as of 13:21 EST.
**Scope:** the CPU follow-up, mechanical calibration, interface calibration,
moving identity cue study and the running contact panel, checked against
[my previous review](2026-11-06-claude-biological-verification-and-acceleration.md).

**Status of this document.** This is an exploratory, unregistered review. It adds
no accepted claim and no numerical gate. My analyses are post hoc and use my own
axisymmetric 2D solver and contact-angle estimator, or a frozen cell graph.
Registered results stay as the assessments report them. I changed nothing in the
repository except adding this file, and I used no GPU.

## Main assessment

**The updates went after the right problems, and the reported numbers hold up.
The biggest risk is now adhesion.** My exploratory runs suggest that tuning
adhesion and repulsion tops out near 91° before the cells abruptly merge, well
short of the roughly 150° reported for embryos. The running contact panel can't
reveal this, because it stops too early and has no angle readout. Several headline
results also have simpler explanations than the assessments give, and the wet-lab
gaps are mostly unchanged.

## What holds up

- **Reproduction:** 196 focused tests pass, and the endpoint tables match saved
  outputs.
- **Small-cell interior:** thinning the interface restores it, as
  [the interface assessment](../docs/interface_calibration_assessment.md) found.
  The true equilibrium peak at R=.2, ε=.085 is .7246 (force 5e-9 at t=25), which
  matches the 64-cell embryo median of .727. Cell size relative to interface width
  therefore explains the low interior.
- **Isolated cells:** the running panel's four finished cells now pass the force
  screen that the interface study missed. The largest late-window force on the
  fine clock is 9.4e-6 on grid 120 and 1.9e-5 on grid 160.
- **Method:** working CPU-first, supplying real contacts and keeping the 1.273e-6
  solver failure visible were all sound. The static well depths in the contact
  panel also agree in order with my relaxed values: 1.26e-4, 2.5e-4 and .0762
  against 1.8e-4, 3.4e-4 and .0825.

## 1. The contact panel can't answer the compaction question

[The panel](../docs/contact_calibration.md) has three limits:

- **Too short:** it stops at t=3, but even its strongest branch needs t≈15–60 to
  settle.
- **Too weak:** the other three branches have almost no adhesion and are still
  separating at t=60. Their flat-interface compaction parameter α=γcc/2γcm is
  .9997–1.0000, where 1 means no compaction.
- **No readout:** it doesn't report a contact angle, though the saved endpoints
  would allow a fit afterwards.

Forecast for grid 160 at t=3, written before these paths finished:

| Branch (A, r) | Gap, tangent / overlap | Force, tangent / overlap | Longer run |
| --- | --- | --- | --- |
| repulsion_only (0, 3) | +.0451 / +.0333 | 2.06e-2 / 3.9e-2 | Keeps separating |
| legacy (4, 3) | +.0399 / +.0292 | 1.7e-2 / 3.56e-2 | Keeps separating |
| area_scaled (8, 6) | +.0486 / +.0401 | 2.09e-2 / 4.02e-2 | Keeps separating |
| stronger (32, 3) | +.0146 / +.0116 | 2.03e-2 / 1.07e-3 | Settles at about 56° |

**Forecast check so far.** Four of the 16 forecast paths have finished, all in the
no-adhesion branch. The tangent preparation gave gap .04531 and force .02064, and
the overlap preparation gave gap .03354 and force .03906, on both clocks. The
adhesive branches remain untested, and those are the ones that matter most.

The panel was at 14 of 36 paths with no failures. I estimate about 6 more hours,
which replaces my earlier guess of 15 hours in total. I would let it finish,
because it tests the fast solver across all four branches.

## 2. Adhesion tuning appears capped, and then cells merge

These runs use ε=.0425, γ=2, r=3, R=.2. The angle is 2·acos(α_geom), where α_geom
comes from a circle fit to the free φ=.5 surface. Bound states reach force below
1e-6 from both tangent and overlap starts.

| A | Outcome | Angle | Centre separation / 2R |
| --- | --- | --- | ---: |
| 16 | No contact | – | .998 |
| 32 | Bound | 56° | .860 |
| 40 | Bound | 74° | .773 |
| 44 | Bound | 84° | .696 |
| 46 | Bound | 91° | .615 |
| 47 | Merge at about t=37–45 | – | – |
| 48 | Merge at about t=18–20 | – | – |

- **The merge threshold is robust in 2D:** it stays between A=46 and 47 at spacings
  .0187, .014 and .0093.
- **3D support is partial:** 3D runs at A=40 and A=48 track the 2D solver to t=6,
  within about .0009 in separation, which is close to their starting offset. They
  stopped before any merging, so merging itself hasn't been seen in 3D. At t=6 the
  A=48 overlap pair had reached separation/2R=.617 and was still closing.
- **Force screens can miss merging:** at A=40, r=1.5 the merged cells have force
  6e-7 and about 2% volume loss. Their centres coincide and the peak is .56. Any
  later study needs an explicit merging check.
- **Thinner interfaces help only partly:** ε=.02125 reaches about 100–107°, but
  force was still about 3e-4 at t=25 and separation/2R was already near .56–.59,
  so these may not be stable.
- **The flat-interface limit is about 112–113°:** this is the converged value at
  r/γ=1.5 and .75. The r=0 value of 122° hit the iteration cap and is less reliable.
- **Limits:** the solver is axisymmetric, covers two cells only and can't see
  off-axis instabilities.

The roughly 150° target comes from a secondary source, and I couldn't confirm it in
a primary one. Even so, the gap looks structural. Firmin et al. report that human
compaction comes mainly from contractile tension at the free surface, so I would
test contact-dependent tension next.

## 3. The moving cue result is mostly plain relaxation

A seconds-long ODE reproduces the primary numbers from the 30 GB
[moving study](../docs/moving_identity_cue_assessment.md). It uses a frozen graph
from t≈15.3, the state at t≈24, and a cue held at S=7.47 for 3 units.

| Readout | Moving study, no division | Frozen ODE |
| --- | ---: | ---: |
| Target/other N ratio at withdrawal | 167–335 | 268 |
| Cue score z at withdrawal | 4.489–4.784 | 4.514–4.798 |
| Late mean z | .268–.454 | .280–.495 |
| Primary label recovered, 3 units after withdrawal | 16/16 | 14/16 |
| Strict label recovered, 3 units after withdrawal | 12/16 | 13/16 |

- **"Incomplete recovery" is a short window:** in the frozen model, z falls to
  about .02–.10 by 5 units after withdrawal and to .006 or less by 10. By 40 units
  the log N difference is 2e-9.
- **Recovery follows retained state, not graph position:** swapping N and G between
  cells at withdrawal gives chance agreement (10–20 of 32, against 32 of 32 in the
  control). Erasing the difference gives 12–16 of 32.
- **Memory is short:** after exposures up to about 8 units, cells recover the native
  pattern (32 of 32). By 12 units the result is at or near chance (13–19 of 32),
  because N decays at rate 1 and nothing commits a cell. This answers the
  assessment's open question, on frozen geometry only.
- **The 167–335× retention figure** follows largely from a 3-unit exposure against
  rate-1 decay.

## 4. Full versus quasi-steady ligand is a small dose shift

The quasi-steady secretion-off arm matches the full model started with no ligand,
to within about 2e-10, with identical labels. The matched-initialization control
proposed in [the follow-up assessment](../docs/review_followup_assessment.md) is
therefore unnecessary for this arm.

Counts are N-high/G-high, with inherited ligand first and no ligand second:

| Held offset | History 1201 | History 1202 | History 1203 |
| ---: | --- | --- | --- |
| 3.75 | 24/8, 32/0 | 31/1, 32/0 | 28/4, 32/0 |
| 4 | 6/26, 28/4 | 6/26, 32/0 | 7/25, 30/2 |
| 4.25 | 0/32, 12/20 | 0/32, 7/25 | 0/32, 10/22 |

- **Size of the effect:** the stock shifts the dose by about .25 within a transition
  about .75 wide, and offset 4 happens to fall inside it. All three histories are
  32/0 at 3.5 or below and 0/32 at 4.75 or above.
- **Biological meaning:** a germline null has no inherited stock, so the no-stock
  arm is arguably closer to one. Keeping full dynamics is reasonable, but it doesn't
  fix the steep response.

## 5. Two assessment claims need adjusting

- **Early pulses aren't still repatterning.** I ran them to t=150 (residual about
  5e-13). The label differences from native are permanent. They affect 3/3, 10/12
  and 5/3 cells (high input/blockade) in histories 1201–1203. Labels settle by
  t=20–44. One history 1201 blockade cell changes after t=20, which is why the
  assessment's count there is 4 rather than 3.
- **The 13/33 source-clock pass rate overstates the failures.** Native, late
  high-input and late block arms share the same pre-pulse maximum (.044, .093 and
  .0065 by history), so one failure counts three times. Endpoint errors are mostly
  about 1e-4, except the near-critical 1203 arm and the unsettled early arms. The
  g_half arm in history 1202 reaches .403 at t=17.4 but ends at 7.5e-5. A single
  global time shift doesn't remove it, so most of the rest is cell-specific
  switching time.

## Corrections to my earlier review

- "The same cells return at every stage" is wrong for early pulses.
- "All-or-none between doses 4 and 5" came from using integer doses. The real
  transition is narrow but has intermediate outcomes.
- I called the cue response reversible, but the more precise description is memory
  limited by decay.

## Still open

**Biology.** These remain unaddressed:

- circuit refit
- noise
- commitment
- BlastoSPIM comparison
- wet-lab scorecard

The phenotype screen is also acute, not germline. These results still disagree with
the experiments covered in my earlier review:

- Fgf4+/− at 32/32 N-high
- Gata6+/− at about 88–91% N-high
- the steep dose response
- every cell able to flip at every age
- G-high appearing first
- no adhesion at legacy coefficients

**Scaling.**

- At fixed ε=.085, the peak drops below .5 at about 128 cells, and cells fully melt
  by about 350. Fixed ε therefore can't scale much beyond the current embryo.
- A thinner ε on a global grid means about 8× the voxels. Per-cell boxes of about
  59³ would need about 13M voxels across 64 cells, against 110M today. This is an
  estimate.
- At t=30, 64-cell tissue extends well past half-box 1.12 (φ>.5 reaches 1.51), so
  the small box only works once compaction does.
- Recalibrated contacts change the conductance kernels, so pattern formation has to
  be rechecked.

**Documentation.**

- [README](../README.md), [plan](../docs/plan.md) and
  [ledger](../docs/results_ledger.md) haven't changed since 6 November and mention
  none of these studies.
- The plan still names the cue challenge as next, while the assessments say
  mechanical calibration is the priority.
- The [notebook](../docs/lab_notebook.md) has launch entries but no results for the
  follow-up, mechanical or interface studies.
- G8 is still stale.

## What I would do next

1. **Choose coefficients with the 2D solver.** Let the panel finish, compare it with
   the forecast and fit angles from its saved endpoints. Then register a longer stage
   to about t=60 with an angle readout and a merging check.
2. **Test contact-dependent tension in 2D first.** Each run takes seconds, against
   about 11–50 minutes for a 3D path on the panel's grids, and this decides whether
   the energy form needs to change.
3. **Add commitment and refit the circuit against wet-lab targets.** Add germline
   arms to the phenotype screen, because this is where the biological disagreement
   sits.
4. **Recheck patterning under new contacts.** This is cheap on a frozen graph.
5. **Build per-cell boxes before running a thin ε on whole embryos.**
6. **Report numerical and scientific status per arm in future panels.** One 1.27e-6
   solver gap shouldn't decide acceptance of a whole 528-integration panel when every
   label agrees. Keep the existing failure as recorded.
7. **Bring the README, plan, ledger and notebook up to date.**

## Supporting numbers

**Flat-interface α at ε=.0425, γ=2.** The table gives α and angle. The next step up
in A/γ gave mixing rather than a contact.

| r/γ | A/γ=16 | 24 | 32 | 36 | 40 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .75 | .8801 (57°) | .7787 (78°) | .6465 (99°) | .5501 (113°) | mixing |
| 1.5 | .9175 (47°) | .8339 (67°) | .7263 (87°) | .6578 (98°) | .5622 (112°) |
| 3 | .9564 (34°) | .8970 (53°) | .8184 (70°) | .7705 (79°) | .7144 (89°) |

The panel's four branches relax to α=.99996 (repulsion_only), .99982 (legacy),
.99966 (area_scaled) and .91751 (stronger). Rescaling A and r with γ leaves α
unchanged.

**Isolated-cell peaks at equilibrium.**

| Case | Peak |
| --- | ---: |
| R=.2, ε=.085 | .72458 |
| R=.2, ε=.06375 | .90742 |
| R=.2, ε=.0425 | .98827 |
| R=.4, ε=.085 | .98848 |
| R=.1, ε=.0425 | .71729 |
| R=.1, ε=.085 | .035 at t=100, melting |

**Grid series.** At t=1.5, peaks of .75770, .76116, .76364 and .76451 at dx=.0373,
.028, .01867 and .014 fit .76563−5.689dx², with residuals of at most 2.4e-6. This
is second-order behaviour across the combined studies, although the assessments
decline to claim an order.

**Solver check at legacy coefficients.** Across six doublets at ε=.085, the 2D gap
differs from the saved 3D gap by at most .0015. Force values near thresholds are
less reliable in 2D: 2.9e-4 at t=1.5 against 5.5e-5 in 3D for ε=.0425.

## Scripts and logs

The scripts and logs were not copied into the repository. They are at
`/tmp/claude-1000/-home-sji-Documents-Programming-Python-embryogenesis-simulation/d6da5ff6-ed77-4658-8b36-c0887dfa4697/scratchpad/review4/`,
which is temporary and may be cleared. All the scripts have logs there.

## Sources

- [Firmin et al., "Mechanics of human embryo compaction", Nature (2024)](https://www.nature.com/articles/s41586-024-07351-x.pdf)
- [The Node, author interview (secondary source for the 80° to 150° range)](https://thenode.biologists.com/when-a-medical-doctor-steps-into-a-developmental-biology-lab-to-study-the-mechanics-of-human-embryo-development/research/)
