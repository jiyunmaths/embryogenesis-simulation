# Population repair with coexpressing progenitors: assessment of progenitor-repair-v1

Claude session, 22 November 2026.

- **Protocol:** `docs/progenitor_repair_protocol.json`, registered before the run. The draft and its registration changes are in `docs/progenitor_repair_protocol_DRAFT.md`.
- **Runner:** `benchmarks/stage_response/progenitor_repair.py`. Tests: `tests/test_progenitor_repair.py`.
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-repair-v1`.

**Run:** one run, 22 Nov 11:08–11:33 (1,488 s wall), at nice 19 on 4 workers with no GPU. It covered 1,716 paths with no failures. 143 paths were skipped as registered, because a class had too few cells.

**Pins:** `archive/study-launches/2026-11-22-progenitor-repair/registration_pins.json` (33 files). They were checked before launch and after completion, and were unchanged.

**Scoring:** the script was written before the smoke run and is kept in the session scratchpad.

**Post hoc work:** sections marked POST HOC were written after the outcomes had been seen. They do not change any registered verdict.

## Verdict

**Qualified.** Every numerical gate passed.

**Interpretation: 2 of 7 items held.**
- **Held:** R5 (symmetry, consistency) and R6 (graded responses with heterogeneity).
- **Failed:** R1 and R2 (two-directional response at k = 2, identical arm), R3 (committed cells safe when the pool rises), R4 (restoration at k = 2) and R7 (G cells overshoot to N).

**Brier 0.291 over 8 items, or 0.331 without R5.** This is my worst forecast in the series. I based the forecasts on frozen-state pool estimates, and those leave out the progenitors' own ligand feedback. The POST HOC section explains this.

## Gates

| Gate | Value | Limit | Pass |
|---|---:|---:|:-:|
| BDF/Radau max normalised difference, 121 pairs | 8.8e-8 | 1e-6 | yes |
| end-band disagreements | 0 | 0 | yes |
| ligand budget | 2.5e-12 | 1e-9 | yes |
| physical slack | 0 | 1e-9 | yes |
| end rate | 1.9e-9 | 1e-6 | yes |
| bands unchanged over the last 100 units | all paths | all | yes |
| shams keep their operation-time bands | all | all | yes |
| complete (skipped paths count) | yes | – | yes |

## Results

f_N = N band/(N band + G band). The second column gives the f_N means for sham → just after the operation → end. Fates are counts of kept original cells, compared with each one's matched sham.

### Identical arm

| Operation | f_N sham → after → end | Coactive switches | Committed changes |
|---|---|---|---:|
| remove G 2 (60 pops) | 0.603 → 0.755 → 0.689 | C→G 76 (21/59 pops) | 0 |
| remove G 4 (42) | 0.562 → 0.868 → 0.548 | C→G 176 (all) | 0 |
| add N 2 (72) | 0.655 → 0.711 → 0.672 | C→G 76 (21/71) | 0 |
| add N 4 (72) | 0.655 → 0.750 → 0.596 | C→G 294 | 0 |
| remove N 2 (72) | 0.655 → 0.571 → 0.572 | C→N 2 (2/71) | 0 |
| remove N 4 (72) | 0.655 → 0.408 → 0.556 | C→N 78 | **G→C 73** |
| add G 2 (66) | 0.624 → 0.515 → 0.516 | C→N 2 (2/65) | 0 |
| add G 4 (66) | 0.624 → 0.439 → 0.480 | C→N 30 | **G→C 24** |
| remove C 2 / 4 (68 / 61) | 0.665 → 0.642; 0.683 → 0.596 | C→G 34; 88 | 0 |

### Heterogeneous arm (ERK gain CV 0.10)

| Operation | f_N sham → after → end | Coactive switches | Committed changes |
|---|---|---|---:|
| remove G 2 (72) | 0.567 → 0.678 → 0.596 | C→G 91 | 0 |
| remove G 4 (69) | 0.562 → 0.832 → 0.621 | C→G 173 | **N→G 7** |
| add N 2 (72) | 0.567 → 0.627 → 0.574 | C→G 85 | 0 |
| add N 4 (72) | 0.567 → 0.671 → 0.589 | C→G 154 | 0 |
| remove N 2 (72) | 0.567 → 0.485 → 0.537 | C→N 66, C→G 10 | 18 (G→N 5, G→C 7, G→O 6) |
| remove N 4 (72) | 0.567 → 0.361 → 0.544 | C→N 145, C→G 20 | 70 (G→N 33, G→C 32, G→O 5) |
| add G 2 (72) | 0.567 → 0.488 → 0.522 | C→N 58, C→G 10 | 14 |
| add G 4 (72) | 0.567 → 0.429 → 0.500 | C→N 106, C→G 9 | 41 |
| remove C 2 / 4 (53 / 31) | 0.580 → 0.555; 0.604 → 0.574 | C→G 21; 14 | 0 |

No N→G change occurred in the identical arm.

| Item | Result | Holds |
|---|---|:-:|
| R1: ≥ 75% respond correctly to remove G 2 and, separately, to remove N 2 (identical) | 21/59 (36%) and 2/71 (3%) | **no** |
| R2: same for add N 2 and add G 2 | 21/71 (30%) and 2/65 (3%) | **no** |
| R3: no committed change after remove G, add N or remove C | 7 changes in 744 populations (N→G, hetero remove G 4) | **no** |
| R4: restoration at k = 2, identical, ≥ 75% | 31/270 (11%) | **no** |
| R5 (consistency): coactive cells of a population end in one band, identical | 651/651 | yes |
| R6: partial switching with heterogeneity, ≥ 50% | 82/106 (77%) | yes |
| R7: remove N 4 sends ≥ 1 G cell to N in ≥ 50% | 0/66; G cells fell to coactive instead | **no** |

### Part O: ordering with coactive cells (descriptive)

These are the 66 identical-arm shams that contain both N- and G-band cells.

| Quantity | Value |
|---|---:|
| mean ρ under measurement noise (CV 0.10) | −0.839 |
| mean cluster bound over N, G and coactive classes | −0.843 |
| mean two-class bound over N/G cells only | −0.681 |
| populations with ρ below the N/G-only bound | 65/66 |

This confirms the correction made earlier today. The model's coactive cells (G 1.26, N 1.26) sit between the lineages in both markers, so they make ρ more negative. In early littermates, which are 65% double-positive by author class, the between-class components were positive or weakly negative (coexpression-observation-v1). The model's coactive state is therefore not a good match for the experimental double-positive class.

## POST HOC: what happened

### 1. Progenitors buffer the pool

My frozen-state estimate put the pool below the coactive window (0.0576) after removing two N cells, in every population. In the identical arm, the pool's minimum stayed at a median of 0.0582: inside the window.

The reason is that coactive cells kept their band but moved along their branch. Their N rose by a mean of 0.18, which raised their ligand output, because production is steep in N. The same happened after adding two G cells (N +0.16).

Upward pushes were also absorbed: after removing two G cells or adding two N cells, coactive N fell by about 0.20 and the pool's maximum stayed at 0.0657, below the window's upper edge of 0.0662. Only the 21 populations already closest to that edge switched.

So progenitors absorb small composition changes by adjusting their own ligand output, without changing band. They switch only when the push exceeds that buffering.

### 2. Beyond the buffer, compensation runs in both directions

At k = 4 in the identical arm, mean f_N moved back toward the sham in all four directions:

| Operation | Shift away from sham | Distance left at end |
|---|---:|---:|
| remove G 4 | +0.31 | 0.01 |
| remove N 4 | −0.25 | 0.10 |
| add N 4 | +0.10 | 0.06 (crossed past the sham) |
| add G 4 | −0.19 | 0.14 |

The PrE direction (losing G, or adding N) is restored almost completely, by coactive cells becoming G-band. The Epi direction is restored only partly, and at a cost: committed G cells fall back into the coactive state (73 and 24 cells). They do not convert to N, which is why R7 failed. A large Epi-side loss therefore pulls committed PrE-like cells back into the progenitor pool. That is a form of de-commitment, not lineage conversion.

### 3. With heterogeneity, compensation is graded and two-directional even at k = 2

- **Responses at k = 2:** in the heterogeneous arm, all four operations moved f_N back toward the sham. That covers the 66 C→N switches after removing two N cells, against 2 in the identical arm.
- **Partial switching:** most populations showed it (R6, 77%), because the fold edge differs from cell to cell. The cells closest to it switch first.
- **The cost:** some committed cells also respond. There are 18 and 14 committed changes at k = 2 on the Epi side, and 7 N→G changes after a large G loss.

R1 to R4 scored only the identical arm, so this does not change their verdicts.

### 4. What gap 4 now looks like

| Arm | Composition repair |
|---|---|
| g1_n3_L, no progenitors (identical-gaps battery) | one direction only, Epi |
| published circuit with progenitors, identical cells | buffers small changes; repairs large PrE-side losses; partly repairs large Epi-side losses by de-committing PrE-like cells |
| published circuit with progenitors, heterogeneous cells | graded, two-directional repair at k = 2, with some committed-cell changes |

This is qualitatively closer to Saiz et al. (compensation toward the deficient lineage in both directions). In this model, it needs progenitors and cell-to-cell heterogeneity.

The coactive state that makes this possible sits between the lineages in both markers, and so does not reproduce the experimental double-positive class (Part O). These two findings pull in different directions. Whatever the real progenitor state is, it should lie at lineage-high levels of both markers while keeping the buffering and switching behaviour shown here.

> **Correction (22 Nov, same day, written while drafting `docs/high_both_progenitor_protocol_DRAFT.md`).** Part O's last sentence and the last paragraph of point 4 overstated the mismatch.
>
> - **The early DP cells sit in the same order as the model's coactive state.** Starting-littermate DP cells sit slightly below lineage-high in both markers, in the same order as the model's coactive state. Under a unit-slope log map they are at 0.79 (NANOG) and 0.68 (GATA6) of the lineage-high medians, against the model's 0.68 and 0.67. Under the project's anchor map the figures differ, so "high in both" is undefined until the measurement map is fixed.
> - **The positive between-class components I cited do not locate the DP state.** They come from small embryos dominated by DP cells, where that term is small by construction.
> - **The map-independent difference is overlap.** Real DP cells interleave with lineage-high cells in each marker (P = 0.63 for NANOG, 0.74 for GATA6), while the model's coactive cells do not.
> - **Reparameterising cannot fix this.** A state at lineage-high levels of both markers cannot come from new parameters for this circuit: the best found is about 0.73 of both, and 0.78 with mutual repression removed. It needs an ERK-independent input to both genes.
>
> The draft gives the numbers.

### 5. Why the forecasts were poor

R1–R4 and R7 rested on frozen-state pool estimates. Freezing the coactive cells' states removes the very feedback that matters. The lesson for next time: when progenitor production depends on the pool, compute design-stage forecasts from at least one simulated perturbation, not from a frozen estimate.

## Forecast

| Item | p | Outcome | (p − o)² |
|---|---:|:-:|---:|
| R1 two-directional removal | 0.65 | 0 | 0.4225 |
| R2 two-directional addition | 0.65 | 0 | 0.4225 |
| R3 committed safe when pool rises | 0.80 | 0 | 0.6400 |
| R4 restoration (k = 2) | 0.60 | 0 | 0.3600 |
| R5 symmetry (consistency) | 0.90 | 1 | 0.0100 |
| R6 graded with heterogeneity | 0.50 | 1 | 0.2500 |
| R7 overshoot into committed | 0.45 | 0 | 0.2025 |
| gates | 0.85 | 1 | 0.0225 |
| **Brier** | | | **0.291** (0.331 without R5) |

## What this establishes

Within the published circuit, on a 16-cell shared pool, starting from noise-formed progenitor populations:

1. **Coactive progenitors buffer small composition changes.** They shift their own ligand output instead of switching band.
2. **Large losses or additions are compensated in both directions.** Large PrE-side losses are compensated almost fully, by progenitors becoming PrE-like. Large Epi-side losses are compensated partly, and they also pull committed PrE-like cells back into the progenitor state.
3. **With ERK-gain heterogeneity, small perturbations already give graded, two-directional compensation.** It comes with occasional committed-cell changes.
4. **The model's coactive state makes N/G rank correlation more negative.** It is unlike the experimental double-positive class.

## Limits

- **Model scope:** 16 cells, a shared pool, no space or division; the published circuit only; one gain CV.
- **Starting states:** the endpoints are noise-formed preparations, not developmental histories.
- **Skipped paths:** 143 paths were skipped for small classes. Mostly these are G-band removals and additions in populations with few G cells, so the G-side items have fewer evaluable populations.
- **Literature comparison:** the Saiz comparison is qualitative.
- **No held-out data used:** no held-out Saiz data, reserved NG-1/3 arrays or quarantined NG-6.
