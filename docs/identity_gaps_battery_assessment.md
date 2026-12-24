# Marker ordering and population repair: assessment of identity-gaps-battery-v1

Claude session, 22 November 2026.

- **Protocol:** `docs/identity_gaps_battery_protocol.json`, registered before the run. The user asked for as many tests as possible "in one go"; I took that as the go-ahead to register and run without separate approvals, and the protocol says so.
- **Runner:** `benchmarks/stage_response/identity_gaps_battery.py`, which reuses the qualified heterogeneity-noise-corrected-v1 configuration without editing any pinned runner. Tests: `tests/test_identity_gaps_battery.py`.
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-gaps-battery-v1`.

**Run:** one run, 22 Nov 09:18–09:44 (1,556 s wall), at nice 19 on 4 workers with no GPU. It covered 1,198 deterministic paths and 6 noise jobs, with no failures and no skipped paths.

**Pins:** `archive/study-launches/2026-11-22-identity-gaps-battery/registration_pins.json` (31 files). They were checked before launch and after completion, and were unchanged.

**Scoring:** the script was written before the run and is kept in the session scratchpad.

**Smoke runs and pre-registration changes:** two smoke runs printed gate values only. They led to two gate-definition fixes and one assessment bug fix before registration, all listed in the protocol.

**Post hoc work:** sections marked POST HOC were written after the outcomes had been seen. They do not change any registered verdict.

**Scope:** this battery addresses gap 2 (inverse NANOG/GATA6 ordering and coexpression) and gap 4 (population repair). The other gaps need new data, a clock calibration, model extensions or 3D runs, and are not tested here.

## Verdict

**T1, T3 and T4 qualified. T2 did not:** its tie-sensitivity gate gave 0.095 against a limit of 0.05, in 3 snapshots at t = 10, all in 5:11.

**Interpretation: 11 of 15 items held.** Taking parts into account:

- **T1:** 3 of 4 held, all on a qualified part. T1g's consistency item failed on its box clause, which I mis-specified. The ρ part held exactly.
- **T2:** 1 of 2 held, but T2 is not qualified, so both items are descriptive only.
- **T3:** 4 of 6 held. The two failures (partial conversion and set point) come from nominal compositions that I mis-specified for heterogeneous populations.
- **T4/T5:** both held.

**Brier 0.188 over 19 items, or 0.165 without the three consistency items.** The largest penalties came from T1g (0.90), the T2 gate (0.81) and T2b (0.49). All three involve consistency or gate items, not the scientific predictions. Over the 12 informative items, the Brier score is 0.147.

## Gates

| Part | Gate | Value | Limit | Pass |
|---|---|---:|---:|:-:|
| T1 | BDF/Radau path, 72 pairs | 4.1e-9 | 1e-6 | yes |
| T1 | box disagreements | 0 | 0 | yes |
| T1 | ligand budget | 3.4e-13 | 1e-9 | yes |
| T1 | physical slack (vs max(upper bound, start)) | 0 | 1e-9 | yes |
| T1 | end rate at t = 600 | 2.5e-7 | 1e-6 | yes |
| T1 | tie sensitivity | 0.0037 | 0.05 | yes |
| T2 | path, 8 pairs / boxes / budget / slack | 3.2e-11 / 0 / 1.3e-13 / 0 | as T1 | yes |
| T2 | tie sensitivity at t ≤ 10 | **0.095** | 0.05 | **no** |
| T3 | BDF/Radau path, 105 pairs | 2.6e-9 | 1e-6 | yes |
| T3 | box disagreements / budget / slack | 0 / 8.4e-12 / 0 | | yes |
| T3 | boxes unchanged 1700–1800; end rate | yes; 1.1e-15 | ; 1e-4 | yes |
| T3 | CV 0 shams relax to 8:8 and 5:11 | yes | | yes |
| T4 | fine vs coarse mean ρ | max gap 0.0092 | 0.05 | yes |
| T4 | clips from values ≥ 0.01; E clips | 0; 0 | 0 | yes |

The T2 gate failed because, at t = 10, G in N-high cells sits near 1e-4. Within-cluster differences in those tiny values then fall between the 1e-9 and 1e-6 relative tie tolerances. Because T2 is not qualified, its curve below is descriptive.

## Gap 2: what kind of variation weakens the inverse ordering?

Reference: early Saiz litters, already used adaptively. Litter/arm means range from −0.728 to −0.393; individual embryos from −0.830 to −0.287.

Cluster bound is the expected ρ when cells are ordered between box clusters but in random order within each cluster. It is −0.753 for 8:8 and −0.647 for 5:11.

### T1: deterministic per-cell variation (t = 600, 16 populations each)

| Source | CV | 8:8 mean ρ [min, max] | 5:11 mean ρ [min, max] |
|---|---:|---|---|
| ERK gain | 0.05 / 0.10 / 0.20 | −1 exactly in all 48 | −1 exactly in all 48 |
| capacity (vsg, vsn together) | 0.05 / 0.10 | −1 exactly | −1 exactly |
| capacity | 0.20 | −1 exactly | −0.9998 [−1, −0.997] |
| two-axis (vsg, vsn independent) | 0.05 | −0.980 [−0.994, −0.959] | −0.987 [−0.997, −0.965] |
| two-axis | 0.10 | −0.982 [−1, −0.959] | −0.988 [−0.997, −0.968] |
| two-axis | 0.20 | −0.978 [−0.994, −0.929] | −0.985 [−1, −0.965] |

ρ did not change between t = 300 and t = 600 in any population.

| Item | Result | Holds |
|---|---|:-:|
| T1g (consistency): ρ = −1 and boxes kept in every gain population | ρ = −1 in 96/96; boxes kept in 62/96 | **no** |
| T1c: capacity mean ρ ≤ −0.95 at every CV, both starts | min mean −0.9998 | yes |
| T1x: two-axis mean ρ ≤ −0.95 at CV 0.05 and 0.10, both starts | max mean −0.980 | yes |

**POST HOC on T1g.** Every box change was a low-gain G-high cell converting to N-high during relaxation, mostly in 8:8. Over the 16 populations at each CV:

- **CV 0.05:** 2 cells.
- **CV 0.10:** 1–2 cells in every population.
- **CV 0.20:** up to 6 cells in a population.

The single-cell fold predicts this: 8:8 cells with gain below about 0.85 sit under u_f. heterogeneity-noise-corrected-v1 had already shown it, so I should not have put box retention into a consistency item. The monotone-ordering part of T1g held without exception.

### T4 and T5: noise

| Source | 8:8 mean ρ | 5:11 mean ρ |
|---|---:|---:|
| intrinsic noise ω 1000, t = 600 | −0.774 | −0.640 |
| intrinsic noise ω 300, t = 600 | −0.793 | −0.676 |
| intrinsic noise ω 100, t = 600 | −0.745 | −0.655 |
| linear-noise prediction (any ω) | −0.783 | −0.657 |
| measurement noise CV 0.05 / 0.10 / 0.20 / 0.40 | −0.747 / −0.753 / −0.755 / −0.746 | −0.645 / −0.636 / −0.643 / −0.658 |
| cluster bound | −0.753 | −0.647 |

Per-population standard deviation of ρ under measurement noise: 0.06–0.07 for 8:8 and 0.10–0.11 for 5:11. At ω 100, the 8:8 composition drifted in 9 of 16 populations by t = 600.

| Item | Result | Holds |
|---|---|:-:|
| T4n: ω 300 within 0.08 of the linear-noise prediction, both starts | gaps 0.010, 0.019 | yes |
| T5m (consistency): measurement CV 0.10 within 0.02 of the bound | gaps 0.0003, 0.011 | yes |
| T1band88: no 8:8 candidate inside the litter band | closest is −0.753 (measurement) | yes |
| T1band511: 5:11 noise ω 300 and measurement 0.10 inside the band | −0.676 and −0.636 | yes |

### T2: transients (not qualified, descriptive)

These are identical cells after independent 10% perturbations.

| t | 0 | 0.5 | 1 | 2 | 5 | 10 | 20 | 50 | ≥ 100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8:8 mean ρ | −0.776 | −0.882 | −0.909 | −0.930 | −0.950 | −0.960 | −0.936 | −1 | −1 |
| 5:11 mean ρ | −0.683 | −0.819 | −0.853 | −0.864 | −0.891 | −0.913 | −0.823 | −1 | −1 |

- **T2a holds:** ρ at t = 0 is within 0.05 of the bound.
- **T2b fails:** 5:11 first reaches −0.95 only at t = 50.

The dip at t = 20 is not explained. One possibility is that cells of one cluster cross each other while the parent relaxes from the published circuit into the arm. With the tie gate failed, I would not interpret the details.

### POST HOC: what gap 2 now looks like

1. **Deterministic variation cannot weaken the ordering, within this circuit.**
   - ERK gain gives exactly −1, as monotonicity forces.
   - Capacity also gives −1: it moves the dominant and repressed regulators in opposite directions in both clusters.
   - Even independent G-side and N-side capacity gives only −0.98 to −0.99, because the repressed regulator follows the dominant one.
   - This matches the design-stage linear analysis. The reduced assay's G = rF/(1+N²) rigidity is a general feature of deterministic mutual repression, not of that reduction.
2. **Variation that does not follow the dominant regulator weakens ordering only down to the cluster bound.** That includes intrinsic or measurement noise, and the cluster bound depends only on composition.
   - For a two-cluster population of N-high fraction f and size n, the bound is −3f(1−f)·n²/(n²−1). That is about −0.75 at 50:50 and −0.72 at 40:60.
   - Reaching the least negative litter mean (−0.39) would need f below about 0.16 or above 0.84.
3. **The data already show the same structure.** The completed coexpression-observation-v1 study split each early embryo's all-ICM ρ into a between-author-class component and a within-class component, using the same global ranks.
   - **Balanced endpoint embryos:** the between-class component is −0.58 to −0.76 and the within-class component is −0.23 to +0.16, mostly within ±0.1.
   - **EPI-dominated treated embryos:** the between-class component is only −0.03 to −0.26, and a within-class component of −0.20 to −0.46 carries most of ρ.

   So observed ρ is mostly set by class composition, with little within-class ordering. That is what a model population produces when within-cluster order is randomised by noise. The battery's noise and measurement values sit at the cluster bound, as the data's balanced embryos do. The earlier joint-marker failure (model −1) reflects noiseless ties, plus compositions that were not matched, more than a rigid circuit.

   **What remains unexplained:** within-EPI ordering that is partly inverse in EPI-dominated embryos, and the 65% double-positive class in starting littermates. Author classes use the same marker channels, so the decomposition is descriptive.

   > **Corrections (22 Nov, same day, written while drafting the follow-up).**
   >
   > 1. **Intermediate cells do not add positive covariance.** An earlier version of this point said that coexpressing or intermediate cells would. That is wrong for cells at intermediate levels of both markers, such as the published circuit's coexpressing state (G 0.96, N 1.50). Such cells rank between the lineages on the same inverse diagonal and make ρ more negative: with 16 cells, 6 G-high, 4 intermediate and 6 N-high gives −0.88, against −0.71 for the two-cluster bound at 6:10.
   > 2. **The data do not require positive within-lineage covariation.** A second version said that it was required. That compared litter means against a 50:50 bound. The existing decomposition shows instead that between-class composition accounts for most of the observed ρ.
4. **One remaining question:** whether measurement noise in the real data is large enough to randomise within-lineage order. That needs an imaging-noise calibration, which the project does not have.

## Gap 4: does the population repair its composition?

T3 compares end boxes of kept original cells with the matched sham (same draw) at t = 1800. f_N_end is the N-high fraction among all cells present. Fold fraction is 0.4216.

| Operation (nominal f after) | CV 0: outcome | CV 0.10: partial pops, mean f_N_end | CV 0.20: partial pops, mean f_N_end |
|---|---|---|---|
| 8:8 remove N 1 (0.467) | no change | 0/16, 0.563 | 0/16, 0.629 |
| 8:8 remove N 2 (0.429) | no change | 5/16, 0.576 | 0/16, 0.603 |
| 8:8 remove N 3 (0.385) | all 8 G→N (f 1.0) | 5/16, 0.577 | 1/16, 0.577 |
| 8:8 remove N 4 (0.333) | all 8 G→N (f 1.0) | 7/16, 0.599 | 4/16, 0.573 |
| 8:8 add G 4 (0.400) | all 8 G→N (f 1.0) | 7/16, 0.528 | 2/16, 0.531 |
| 8:8 add G 8 (0.333) | all 8 G→N (f 1.0) | 14/16, 0.620 | 9/16, 0.529 |
| 5:11 remove N 4 / 6 (0.583 / 0.500) | no change | 0/16 / 6/16, 0.583 / 0.538 | 2/16 / 11/16, 0.604 / 0.581 |
| 5:11 remove N 8 (0.375) | all 5 G→N (f 1.0) | 16/16, 0.578 | 16/16, 0.570 |
| 5:11 add G 4 (0.550) | no change | 0/16, 0.550 | 4/16, 0.569 |
| 5:11 add G 12 (0.393) | all 5 G→N (f 1.0) | 16/16, 0.516 | 16/16, 0.493 |
| remove G (any), add N (any) | no change | 0 changes | 0 changes (264 populations in all) |

No kept cell converted from N-high to G-high in any of the 693 BDF populations.

| Item | Result | Holds |
|---|---|:-:|
| T3a: identical cells all-or-none at the fold fraction | as predicted at every scored k | yes |
| T3b: ≥ 75% partial conversion, heterogeneous below-fold removals | 49/96 (51%) | **no** |
| T3s: ≥ 75% end with f_N in [0.40, 0.60] | 59/96 (61%) | **no** |
| T3c: G removal changes nothing | 0 changes | yes |
| T3d: N addition changes nothing | 0 changes | yes |
| T3e: identical-cell G addition below the fold converts all G-high | yes | yes |

### POST HOC: why T3b and T3s failed, and what gap 4 now looks like

**T3b and T3s failed because I used the nominal composition for heterogeneous populations.** In 8:8, the heterogeneous shams had already lost low-gain G-high cells during relaxation: sham G-high counts were 5–8 at CV 0.10 and 5–7 at CV 0.20. Their sham N-high fractions were already 0.59 and 0.65, above the fold fraction. Removing one to four N-high cells often did not bring them below it.

In 5:11, no cells were lost during relaxation. There, every below-fold perturbation (remove 8 N, add 12 G) gave partial conversion in 64 of 64 heterogeneous populations, ending at f_N 0.49–0.58. The failure is a statement about my nominal fractions, not about the model's repair.

The pattern across all operations:

1. **Repair is one-directional and fold-limited.**
   - **What triggers it:** the N-high fraction is pushed below about 0.42, by losing N-high cells or adding G-high cells.
   - **What the population does:** pool ligand falls, low-gain G-high cells convert, and conversion stops once the pool recovers.
   - **Where it ends:** f_N of about 0.5–0.6. This is above the fold fraction because conversions overshoot, as in the race of heterogeneity-noise-corrected-v1.
   - **The other direction:** losing G-high cells, or adding N-high cells, changes nothing in 264 of 264 populations. N-high is absorbing at vsn2 × 3, so no cell ever moves N→G.
2. **Heterogeneity is what makes repair graded.** With identical cells the same perturbation overshoots to an all-N-high population.
   - The population repairs itself, then, only because cells differ in gain.
   - That echoes the experimental finding that progenitors, not committed cells, make the compensating choices.
3. **This is a qualitative mismatch with Saiz et al.** They report compensation toward the deficient lineage in both directions, after ablation and after adding lineage-restricted cells. This arm reproduces only replenishing Epi-like cells from PrE-like cells.
   - Reproducing both directions needs either uncommitted progenitors, which this arm lacks (it has no coexpressing steady state), or an N-high state that a high pool can destabilise.
   - Neither is present in the qualified arms tested so far.

## Forecast

| Item | p | Outcome | (p − o)² |
|---|---:|:-:|---:|
| T1g gain exact inverse (consistency) | 0.95 | 0 | 0.9025 |
| T1c capacity inverse | 0.80 | 1 | 0.0400 |
| T1x two-axis inverse | 0.70 | 1 | 0.0900 |
| T2a start at cluster bound (consistency) | 0.85 | 1 | 0.0225 |
| T2b inverse within 10 | 0.70 | 0 | 0.4900 |
| T4n noise matches linear-noise prediction | 0.55 | 1 | 0.2025 |
| T5m measurement at bound (consistency) | 0.95 | 1 | 0.0025 |
| T1band88 none in band | 0.75 | 1 | 0.0625 |
| T1band511 noise and measurement in band | 0.70 | 1 | 0.0900 |
| T3a identical all-or-none at fold | 0.80 | 1 | 0.0400 |
| T3b heterogeneous partial | 0.60 | 0 | 0.3600 |
| T3s set point 0.40–0.60 | 0.55 | 0 | 0.3025 |
| T3c G removal no change | 0.85 | 1 | 0.0225 |
| T3d N addition no change | 0.85 | 1 | 0.0225 |
| T3e G addition converts (identical) | 0.80 | 1 | 0.0400 |
| T1 gates | 0.90 | 1 | 0.0100 |
| T2 gates | 0.90 | 0 | 0.8100 |
| T3 gates | 0.80 | 1 | 0.0400 |
| T4 gates | 0.85 | 1 | 0.0225 |
| **Brier** | | | **0.188** (0.165 without consistency items) |

## What this establishes

Within the qualified g1_n3_L shared-pool arm:

1. **Inverse ordering survives deterministic variation.** Exact or near-exact inverse NANOG/GATA6 ordering survives every deterministic per-cell variation tested: ERK gain, transcriptional capacity, and independent G-side and N-side capacity, each with CV up to 0.2.
2. **Noise brings ordering only to the cluster bound.** Intrinsic and measurement noise bring it to the composition-set bound and no further. The bound is −0.75 for 8:8 and −0.65 for 5:11, and the linear-noise approximation predicts the intrinsic-noise values to within 0.02.
3. **Repair is one-directional and needs heterogeneity.** The population replenishes Epi-like cells to an N-high fraction of about 0.5–0.6 after the fraction drops below the fold. It never replenishes PrE-like cells and never responds to added Epi-like cells. With identical cells, the same perturbation overshoots to all Epi-like.

## Limits

- **Model scope:**
  - 16 cells, a shared pool, no space and no receptor uptake;
  - one arm, with no coexpressing steady state;
  - noise is chemical-Langevin with zero clipping;
  - measurement noise is multiplicative and uncalibrated.
- **Mis-specified items:** T1g, T3b and T3s were mis-specified by me. The post hoc readings above explain them and do not replace the verdicts.
- **T2 not qualified:** its numbers are descriptive.
- **Literature comparisons are qualitative:** the Saiz comparison and the post hoc cluster-bound argument are qualitative.
- **No held-out data used:** no held-out Saiz data, reserved NG-1/3 arrays or quarantined NG-6 were used.
- **Lesson for next time:** state scored compositions from the relaxed sham, not the nominal start, whenever heterogeneity can convert cells during relaxation.
