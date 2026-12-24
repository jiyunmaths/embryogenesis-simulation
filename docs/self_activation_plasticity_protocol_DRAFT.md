# Self-activation strength and the direction of plasticity: DRAFT protocol

> **Superseded by registration, 21 November 2026:** `docs/self_activation_plasticity_protocol.json`, with runner
> `benchmarks/stage_response/self_activation_plasticity.py`. The open choices were taken at their defaults: 3×3 grid,
> no ligand-rescaled control arms, R_GN ≥ 0.5. The registered protocol holds the exact rule definitions; this draft is
> kept as the design record.

Claude session, 21 November 2026. Draft (now registered; see above). Proposed version name
`self-activation-plasticity-v1`. This is the registered next step of `receptor-split-plasticity-v1-corrected`
(rule 2: "no variant gives A(d) > 0; next test G autoactivation strength"), sharpened by that study's post hoc
analysis.

## Why this study

`docs/receptor_split_plasticity_corrected_assessment.md` found, post hoc, that the published De Mot circuit in a
16-cell shared pool:

- converts cells **both ways** while a challenge lasts (complete ERK inhibition turns every G-high cell N-high by
  d = 20; excess ligand turns N-high cells G-high by d = 20–100);
- then **erases** the pattern after release: after any challenge of 20 units or more, every cell falls into one
  uniform coexpressing state (G 0.960, N 1.501) that exists at zero external source.

Embryos differ in two ways:
- converted cells persist after inhibitor washout once exposure is long enough (Bessonnard et al. 2017,
  doi:10.1038/s41598-017-12120-0);
- late reversals go PrE→Epi only (Xenopoulos et al. 2015, doi:10.1016/j.celrep.2015.02.010).

In this circuit, the ERK-independent part of each cell's state is the pair of direct self-activation terms, GATA6→GATA6
and NANOG→NANOG (Bessonnard et al. 2014, doi:10.1242/dev.109678; De Mot et al. 2016, doi:10.1016/j.bpj.2015.12.020).
Earlier project work only removed both terms, which erases every split (`docs/self_activation_maintenance.md`,
`docs/intrinsic_memory_assessment.md`). No study has varied their strength.

For the literature direction, the circuit would need:
1. the two-state pattern maintained at zero external source;
2. inhibition converting G-high cells to N-high, **and the converted cells staying N-high after release**;
3. excess ligand not converting N-high cells, or the conversion reverting after release;
4. no uniform coexpressing attractor that captures the population after release.

Requirement 2 needs a population of N-high cells that is stable on its own pool at zero source, both as a whole
population and against cells drifting apart.

## Parameterisation

- **G strength g:** the GATA6 self-activation threshold is set to Kag2 = 0.55/g; g > 1 is stronger. The maximum
  rate vsg2 is kept, because lowering it would move the G upper bound (vsg1+vsg2)/kdg below the registered G-high box
  (G ≥ 1.8).
- **N strength n:** the NANOG self-activation maximum rate is set to vsn2 = 1.0·n. Threshold scaling does not work
  for N: at the N-high state (N ≈ 1.72) the Hill term is already saturated, and the design-stage map below is flat in
  the N threshold over 0.55/4 to 0.55/1. Raising vsn2 raises the N upper bound and leaves both boxes reachable.
- **Side effect:** larger n also raises N-dependent ligand production. At n = 3 the zero-source all-N-high pool sits
  at F 0.87, against 0.10 at n = 1. Any n effect is therefore a joint self-activation and ligand-output effect.

**Variants:** g ∈ {0.7, 0.8, 1.0} × n ∈ {1, 2, 3}, 9 arms. g = 1, n = 1 is the published circuit and doubles as a
replication arm.

## Design-stage disclosures (computed before drafting)

Uniform equilibria of the 16-cell shared pool at zero external source. These come from multi-start Newton (300
random starts per arm), so the list is not guaranteed complete. Notation: U/u means stable/unstable as a whole
population (5×5 uniform-mode Jacobian); S/s means stable/unstable to cells drifting apart (single-cell Jacobian at
fixed ligand).

| g \ n | n = 1 | n = 2 | n = 3 |
|---|---|---|---|
| 0.7 | N-high (0.12, 1.72) us | coexp (0.69, 2.05) US | N-high (0.18, 3.04) US |
| 0.8 | N-high (0.12, 1.72) us | coexp (0.94, 1.98) US | N-high (0.18, 3.04) US |
| 1.0 | coexp (0.96, 1.50) US; mid (0.42, 1.60) us; N-high (0.12, 1.72) us | coexp (1.06, 1.94) US | N-high (0.18, 3.04) US |

Other design-stage results:
- With the N threshold scaled, g ∈ {0.5, 0.7} has the unstable all-N-high state only, and g ∈ {0.9, 1.0, 1.2} keeps
  the stable coexpressing state. The N threshold has no visible effect.
- At n = 1.5 there is one coexpressing state, unstable to cells drifting apart for g = 0.7 and stable for g = 1.0.
- Under excess 0.008 (n = 1, g ∈ {0.8, 1.0, 1.25}), an all-G-high uniform state (G 2.09–2.10, N 0.03) is stable as
  a whole population and to cells drifting apart.

What this implies before any dynamics:
- Weakening G self-activation (g ≤ 0.8 at n = 1) removes the coexpressing trap. However, the only uniform state left
  is an all-N-high state that is unstable as a whole population and to cells drifting apart, so a fully converted
  population should re-split after release rather than stay N-high.
- Only n = 3 gives a stable all-N-high population at zero source, and then G strength makes no difference to the
  uniform states.
- n = 2 creates a new N-rich coexpressing trap.

So requirement 2 is uniform-state-feasible only at n = 3, and requirement 4 fails at n = 2 and at the published g.
Whether the pattern itself survives in each arm is unknown; that is what the dynamics test.

## Part A: uniform-state map (descriptive; not scored)

For each arm, under three conditions (zero source; complete ERK inhibition; excess 0.008):
- uniform equilibria from 2000 seeded multi-start Newton solves, deduplicated at 1e-6;
- whole-population and drift-apart eigenvalues;
- box labels.

Reported as a map with a stated completeness caveat. Window or fold claims would need fold-aware continuation, which
is out of scope here.

## Part B: plasticity assay (primary)

- **Unchanged from receptor-split-plasticity-v1-corrected:**
  - starting states: the 4 identity-window-withdrawal-v1 abrupt-sham endpoints per solver, counters reset;
  - boxes: G-high G ≥ 1.80 and N ≤ 0.20; N-high N ≥ 1.60 and G ≤ 0.20;
  - schedule: relax 600, then a challenge from 600 for d ∈ {5, 20, 100} (inhibit, excess 0.008 or excess_double
    0.016), then 600 units of follow-up; sham continues to 1300;
  - integrators: BDF and Radau, rtol 1e-10, atol 1e-12, max_step 1, sampled every 5.
- **Paths:** 9 arms × 4 starts × (1 sham + 9 challenges) × 2 solvers = **720**.

**Primary readouts** (BDF primary; denominators are cells in the box at both start and relaxation end on the sham):
- maintenance: G-high and N-high kept through relaxation, pooled over starts;
- conversion at challenge end: c_GN(d) under inhibition and c_NG(d) under excess (also c_NG_double);
- persistence at follow-up end: p_GN(d), p_NG(d) and p_NG_double(d), as registered before;
- **retention ratio** R_GN(d) = p_GN(d)/c_GN(d), defined when c_GN(d) > 0;
- A(d) = p_GN(d) − p_NG(d), as before;
- **erasure:** the fraction of challenge paths whose 16 cells end within 1e-3 of each other in G and N;
- **recovery:** the fraction of challenge paths in which every cell is back in its start box at follow-up end;
- also reported: every cell's G, N, R, E and box at start, relaxation end, challenge end and follow-up end; ligand;
  and box constancy over the last 100 units.

## Interpretation, fixed before outcomes

1. **Literature direction reproduced.** Some arm keeps both boxes in at least 90% of cells through relaxation and has
   A(d) > 0 with R_GN(d) ≥ 0.5 for some d. Self-activation balance can supply the late asymmetry; adopt that arm for
   timing work, subject to the ligand side effect when n > 1.
2. **Persistence without asymmetry.** Some maintaining arm has R_GN ≥ 0.5 but also p_NG ≥ p_GN at every d. Strong N
   self-activation makes conversions stick in both directions, which matches the early, not the late, embryo.
3. **Regulative recovery.** In an arm with g < 1, long challenges end with a re-formed two-box pattern (erasure 0 and
   recovery below 1) instead of the uniform state. Report this as population-level regeneration, which is relevant to
   the ablation-recovery literature (Saiz et al. 2020, doi:10.7554/eLife.56079). It is not plasticity in the
   literature direction.
4. **No arm maintains the pattern and gives A > 0.** Self-activation strength, within this circuit, is not enough.
   The next candidates are state-dependent responsiveness (only coexpressing cells respond; Saiz et al. 2016,
   doi:10.1038/ncomms13463) or a slow consolidation variable. Either is a model change, not a parameter change.
5. Any arm that keeps fewer than half of either box through relaxation is reported as a maintenance failure, and its
   plasticity metrics are not interpreted (as in receptor-split).

## Numerical gates

As in receptor-split-plasticity-v1-corrected, with these additions:
- the solver-path and physical-box normalisation use **each arm's own** upper bounds and ligand bound (the N bound
  changes with n);
- **replication:** the published arm reproduces the receptor-split corrected published paths to ≤ 1e-8 normalised
  state;
- Part A: every reported equilibrium has residual ≤ 1e-10.

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| published arm reproduces receptor-split corrected (gate) | 0.97 |
| at least one n = 3 arm keeps both boxes in ≥ 90% of cells through relaxation | 0.45 |
| every g < 1, n = 1 arm keeps G-high in ≥ 90% of cells | 0.35 |
| some arm satisfies interpretation 1 (literature direction) | 0.20 |
| some arm satisfies interpretation 2 (persistence without asymmetry) | 0.35 |
| some g < 1 arm shows regulative recovery after d = 100 inhibition | 0.45 |
| every n = 2 arm erases after d = 100 inhibition | 0.60 |
| all numerical gates pass | 0.85 |

## Runner plan (not written)

- Reuse `benchmarks/stage_response/receptor_split_plasticity.py` through a wrapper, as the corrected study did.
  Each arm is `ReceptorVariantCircuit(modified parameters, 1., reference, True, True, erk_scale)`; with both receptor
  feedbacks on it is the published law at the modified parameters, so the reference is unused.
- Override `assess_b` normalisation for per-arm bounds, and add the new readouts.
- Part A is a new, small function.
- Smoke run: the published arm and one n = 3 arm with 10-unit clocks; print gates only.

## Resources

- About 720 × 7 s / 2 workers ≈ 45 min (receptor-split corrected averaged 7.0 s per path, max 15.8 s). n = 3 arms
  may be stiffer.
- 2 workers, nice 19, single-threaded BLAS, 6 GiB per worker, external hard wall 7200 s, no GPU.
- New output directory `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/self-activation-plasticity-v1`.
- Pins generated by `benchmarks/pin_imports.py` after the draft is finalised.

## Limits

- Uncalibrated units. One 16-cell shared pool; two compositions; no division, mechanics, noise or stage.
- Self-activation strength is set by hand, not inferred. n changes ligand output as well as self-activation.
- The design-stage map is not a complete enumeration of equilibria.
- The literature direction is a late-stage property, and this model has no stage variable. A > 0 would be necessary
  for the late picture, not evidence about timing.

## Open choices before registration

1. **Grid:** 3×3 as drafted, or add g = 1.25 (at n = 1 the design stage shows it keeps the stable coexpressing state, like g = 1)?
2. **Ligand side effect:** add control arms at n = 3 with N-dependent ligand production rescaled to the published
   pool level, which would separate self-activation from ligand output? One per g value adds 3 arms (240 paths).
3. **Persistence criterion:** is R_GN ≥ 0.5 the right threshold for "conversion sticks"?
