# Minimum inhibition exposure under strong NANOG self-activation: DRAFT protocol

> **Superseded by registration, 21 November 2026:** `docs/exposure_threshold_protocol.json`, with runner
> `benchmarks/stage_response/exposure_threshold.py`. The open choices were taken at their defaults: partial axis
> included, bisection to 0.01, one arm. The registered protocol holds the exact rule, forecast and smoke-run
> disclosures; this draft is kept as the design record.

Claude session, 21 November 2026. Draft (now registered; see above). Proposed version name
`exposure-threshold-v1`. This follows `ligand-rescaled-self-activation-v1`
(`docs/ligand_rescaled_self_activation_assessment.md`), suggested question 1.

## Why this study

In ligand-rescaled-self-activation-v1 (qualified), strong NANOG self-activation (vsn2 × 3, ligand range-rescaled,
pool 1.04 × published) gave the late-embryo plasticity direction in every arm:
- complete ERK inhibition turned every G-high cell N-high, and the conversion persisted after release (p_GN = 1);
- excess ligand converted no N-high cell.

But **every tested duration converted fully, including the shortest (d = 5)**. Embryos need a minimum exposure:
- 8 h of FGF/ERK inhibition from E3.25, or 4 h just before E3.75, converts the ICM to Epi;
- shorter exposures allow PrE to recover (Bessonnard et al. 2017, doi:10.1038/s41598-017-12120-0).

Questions:
1. Is there a minimum inhibition duration below 5 units?
2. Does partial inhibition (an incomplete drug effect) give partial or no conversion?

## Code issue found while drafting (must be fixed in the runner)

The base runner samples each segment at `np.arange(t0, t1 + 1e-9, 5)`. For a challenge shorter than 5 units the
sample list does not reach t1, so the next segment starts from the state at t0. **The challenge would be silently
skipped.** Checked: (600, 600.5) and (600, 602) both sample only t = 600.

The runner must therefore add each segment's end time to its sample list. For segments whose length is a multiple of
5 the sample list is unchanged, so replication of d = 5 paths stays exact. A test must show that a d = 0.5 challenge
moves the state.

## Arm

- **g1_n3_L only:** Kag2 = 0.55, vsn2 = 3, Kaf = 10.388. ligand-rescaled-self-activation-v1 showed no g effect at
  n = 3 (N identical to about 1e-14 across g).
- Same 16-cell shared pool, published receptor law, starting states (identity-window-withdrawal-v1 abrupt-sham
  endpoints, 4 per solver), boxes, 600-unit relaxation, 600-unit follow-up, and integrators.

## Design

**Primary, complete inhibition (ERK activation × 0):**
- grid d ∈ {0.25, 0.5, 1, 1.5, 2, 3, 4, 5};
- d = 5 is the replication anchor.

**Secondary, partial inhibition (ERK activation × s):**
- s ∈ {0.5, 0.25} at d ∈ {5, 20, 100};
- in the published-style model, "inhibition" with s > 0 still leaves some ERK signalling.

**Sham:** one per start and solver, for denominators.

**Paths:** 4 starts × (1 sham + 8 complete + 6 partial) × 2 solvers = **120**.

**Threshold refinement (rule fixed in advance):**
- For each start, if the grid brackets a change in p_GN (some d with p_GN = 0 and a larger d with p_GN = 1), bisect d
  inside the bracket to a width ≤ 0.01, using BDF.
- Rerun the two final bracket ends with Radau.
- At most 8 bisection steps per start, so at most 4 × (8 + 2) = 40 extra paths.

**Readouts (per start and pooled; denominators as before):**
- c_GN(d) and p_GN(d) for every complete and partial arm;
- the bracketed threshold d* per start;
- G, N, R, E and box for every cell at challenge end and follow-up end;
- pool at challenge end and follow-up end;
- box constancy over the last 100 units of follow-up.

**Expectation stated in advance:** in a shared pool with no space and no noise, cells in the same box at the start
are exchangeable and in identical states. In receptor-split runs the G-high cells of a start had identical G to the
printed precision. **Conversion within one start is therefore expected to be all-or-none.** Pooled fractions between
0 and 1 can only come from the two compositions (8:8 and 5:11) having different thresholds. Graded conversion of
individual cells, as in embryos, would need cell heterogeneity, which this model lacks. That is a test for a later,
noisy study.

## Interpretation, fixed before outcomes

1. **Finite minimum exposure.** For some start, the grid has a d with p_GN = 0 below a d with p_GN = 1. Report d* per
   start and its ratio to the GATA6 decay time 1/kdg = 1. The model has a minimum exposure; its value in model units
   is not calibrated to hours.
2. **No threshold within the grid.** p_GN(0.25) = 1 in every start. Conversion is effectively instantaneous at
   complete inhibition, which departs qualitatively from the embryo.
3. **Composition-dependent threshold.** The d* brackets of the 8:8 and 5:11 starts do not overlap. Report the
   difference; the threshold depends on population composition through the shared pool.
4. **Partial dose.** Report p_GN at s = 0.5 and 0.25 for each d.
   - p_GN = 0 at every d for some s: incomplete inhibition never converts, whatever the duration.
   - p_GN = 1 at some s < 1: conversion only needs ERK below a level, not abolished.
5. **Reversion.** Any start where c_GN(d) = 1 but p_GN(d) = 0: cells cross to N-high during the pulse but return
   after release. This is the embryo-like "too short" outcome.

## Gates

- BDF/Radau normalised path ≤ 1e-6 (own bounds), 0 box disagreements, ligand budget ≤ 1e-9 and physical slack ≤ 1e-9,
  over all grid and refinement paths.
- **Replication:** the sham and d = 5 complete-inhibition paths match ligand-rescaled-self-activation-v1 g1_n3_L to
  ≤ 1e-8 normalised state (16 paths).
- **Sampling test:** a unit test shows that segment ends are sampled and that d = 0.5 inhibition changes the
  challenge-end state.

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| replication gate passes | 0.95 |
| interpretation 1: a finite minimum exposure exists within the grid for some start | 0.65 |
| interpretation 2: p_GN(0.25) = 1 in every start | 0.15 |
| interpretation 3: 8:8 and 5:11 thresholds do not overlap | 0.55 |
| some grid d shows reversion (c_GN = 1, p_GN = 0) in some start | 0.55 |
| every start converts all-or-none at every grid d | 0.95 |
| partial inhibition s = 0.5 converts no G-high cell at any d | 0.45 |
| partial inhibition s = 0.25 converts all G-high cells by d = 100 | 0.50 |
| all numerical gates pass | 0.85 |

## Runner plan (not written)

- A wrapper over `benchmarks/stage_response/ligand_rescaled_self_activation.py`, installing its arm routing.
- Override `B.integrate` to add segment ends to the sample list (the fix above), and `B.part_b_tasks` to the 120-task
  grid.
- A small `run_b` variant for partial ERK scale: the base hard-codes ERK scale 0 for 'inhibit'. Add a challenge name
  such as `inhibit_s0.5` mapped to ERK scale 0.5.
- Bisection runs in the main process after the grid, from the saved grid results.
- Smoke run: d ∈ {0.5, 5} and sham with 10-unit clocks; print gates only.

## Resources

- About 120 grid paths plus up to 40 refinement paths, × about 5 s per path / 2 workers ≈ 7 min. Bisection is
  sequential per start (about 8 steps per start, up to 4 starts in parallel on 2 workers): a few extra minutes.
- 2 workers, nice 19, single-threaded BLAS, 6 GiB per worker, external hard wall 3600 s, no GPU.
- New output directory `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/exposure-threshold-v1`.
- Pins generated after the draft is final, including the 16 ligand-rescaled replication files.

## Limits

- Uncalibrated time. d* in model units cannot be compared with hours without an observation map and a clock.
- One arm; no noise, space, division or stage. All-or-none conversion within a start is a structural property of a
  noise-free shared pool, not a finding.
- The partial-inhibition scale is a modelling choice, not a measured drug dose-response.

## Open choices before registration

1. Include the partial-inhibition axis (adds 48 paths), or keep this study to durations only?
2. Bisect to 0.01, or report grid brackets only?
3. Also run g0.8_n3_L as a second arm? ligand-rescaled v1 showed no g effect at n = 3, so it would mainly be a
   robustness check (adds about 120 paths).
