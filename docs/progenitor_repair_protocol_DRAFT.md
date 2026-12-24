# Draft: population repair with coexpressing progenitors (progenitor-repair-v1)

> **Superseded (22 Nov):** registered as `docs/progenitor_repair_protocol.json`. That file lists the changes made between this draft and registration. Running needs a separate go-ahead.

**Status at drafting: DRAFT, not registered, nothing run.** Claude session, 22 November 2026. Registering and running each need a separate go-ahead.

## Question

identity-gaps-battery-v1 found that, in the g1_n3_L arm, population repair runs in one direction only.
- It replenishes Epi-like (N-high) cells.
- It never replenishes PrE-like (G-high) cells.
- It never responds to added Epi-like cells.

That arm has no uncommitted cells. Saiz et al. report compensation toward the deficient lineage in both directions, and attribute it to progenitors that have not yet chosen.

**The question:** in the published De Mot circuit, which keeps a stable coexpressing progenitor state, do progenitors restore composition in both directions after cells are removed or added?

A secondary part asks how those coexpressing cells affect NANOG/GATA6 rank correlation.

## Why this preparation

The qualified progenitor-formation-v1 endpoints (shared pool, Ω 100, all three initial spreads, t = 200, fine step) are 72 populations of 16 cells each.
- **Composition:** 441 N-band, 271 G-band and 440 coactive cells in total.
- **Stability:** all 216 shared-pool endpoints of that study match stable states of the qualified state map within 2.35e-4.
- **Coactive cells present:** 71 of the 72 populations have at least one.

**Model:** the published circuit with the fresh-identity parameters, ligand Kaf 5, kdf 0.0825, vsf 0.6, basal 0, on a 16-cell shared pool. Bands are the progenitor-formation bands: N band n ≥ 0.8 and g ≤ 0.1; G band g ≥ 0.8 and n ≤ 0.1; coactive g and n ≥ 0.25; Other otherwise. Here g = G/2.202 and n = N/1.856.

## Design-stage analysis

Computed on 22 Nov from the saved endpoints and the single-cell circuit. These are model properties and inputs, not outcomes of this study.

| Quantity | Value |
|---|---|
| endpoint pool F | 0.0603–0.0662 |
| class means (G, N) | N band (0.004, 1.844); G band (1.917, 0.108); coactive (1.264, 1.261) |
| production q = vsf·hill(N; 5, 4) | N band 0.0109; coactive 0.0025; G band 0 |
| single-cell stability at fixed F | G band F ≥ 0.0534; N band F ≤ 0.103; coactive 0.0576 ≤ F ≤ 0.0662 |

The endpoints therefore sit inside the coactive window, near its upper edge.

The table below gives the pool level after each operation, holding cell states frozen (F = mean q/kdf), over populations where the operation is possible.

| Operation | k = 2: F range (min / median / max) | k = 4: F range | Leaves the coactive window |
|---|---|---|---|
| remove G band | 0.069 / 0.071 / 0.076 | 0.080 / 0.082 / 0.088 | above, in every population |
| remove N band | 0.050 / 0.052 / 0.057 | 0.036 / 0.038 / 0.044 | below, in every population |
| remove coactive | 0.063 / 0.066 / 0.071 | 0.066 / 0.071 / 0.080 | above in 30/68 (k = 2) and 58/61 (k = 4) |
| add N band | 0.068 / 0.070 / 0.074 | 0.075 / 0.076 / 0.079 | above, in every population |
| add G band | 0.054 / 0.055 / 0.059 | 0.048 / 0.049 / 0.053 | below in 64/65 and 65/65 |

**Expected mechanism.** Leaving the window upward should send coactive cells to the G band, replenishing PrE-like cells after G loss or N addition. Leaving it downward should send them to the N band, replenishing Epi-like cells after N loss or G addition.

**Feedback after switching.** Coactive cells that become N-band raise production about fourfold. Coactive cells that become G-band stop producing. Either way the pool moves back toward the window.

**Risks to committed cells.**
- Removing four N-band cells, or adding four G-band cells, puts the frozen-state pool below the G-band limit (0.0534). Committed G cells may then also convert, unless progenitor switching restores the pool first.
- No operation reaches the N-band limit (0.103).

**Symmetry.** Within one endpoint, cells of a class are at the same state up to integration error. Without heterogeneity, the coactive cells of a population should therefore switch all together or not at all.

## Design

### Part R: repair

- **Starting states:** the 72 endpoints, fine-step arrays, Ω 100, shared pool, t = 200, all three spreads. They are read from the progenitor-formation-v1 batch files, which are pinned.
- **Arms:**
  - **identical:** cells exactly as saved;
  - **heterogeneous:** each cell's ERK activation is scaled by a lognormal gain (CV 0.10, mean 1, one fresh draw per population), followed by a 600-unit relaxation before the operation.
- **Operations at the operation time:** sham, remove G 2/4, remove N 2/4, remove coactive 2/4, add N 2/4, add G 2/4.
  - Removal takes the lowest-index cells of the class, using band labels at the operation time.
  - Added cells copy the class mean state, at gain 1.
  - If a class is too small, the path is recorded as skipped and excluded from the items.
- **Follow-up:** deterministic BDF for 600 units, rtol 1e-12, atol 1e-14, max step 1. Radau runs on populations 0–5 in both arms. Production and loss integrals are carried for the ligand budget.
- **Size:** 72 × 11 × 2 = 1,584 BDF paths plus about 130 Radau paths. The smoke rate suggests about 1 h on 4 workers at nice 19.

### Part O: rank correlation with coactive cells (descriptive)

- **Readouts:** for each sham endpoint, the Spearman ρ of G and N; the cluster bound with three classes (N, G, coactive); and the two-class bound that ignores coactive cells (their N/G-band composition only).
- **Measurement noise:** independent multiplicative lognormal noise, CV 0.10, 256 replicates.
- **Prediction from the class means:** coactive cells lie between the lineages in both markers, so they should make ρ more negative than the two-class bound.
- **Contrast with the data:** early starting littermates are 65% double-positive by author class, and their between-class components are positive or weakly negative. That data decomposition has already been seen (coexpression-observation-v1), so this contrast is descriptive, not a test.

## Readouts

- **Kept original cells:** band at the end of follow-up versus the matched sham's end band (same population, arm and draw).
- **Coactive fates:** the number of kept sham-coactive cells that end in the G band, the N band, or stay coactive.
- **Committed changes:** kept sham-N or sham-G cells that change band.
- **Lineage share:** f_N = N band/(N band + G band) among all cells present, measured at the end, right after the operation, and in the sham.
- **Pool:** trajectory and minimum/maximum.
- **Timing:** time to the last band change.

## Proposed items and forecasts

| Item | Rule | p |
|---|---|---:|
| R1 two-directional removal | In ≥ 75% of evaluable identical-arm populations, remove G 2 sends ≥ 1 kept coactive cell to the G band and none to the N band; and remove N 2 sends ≥ 1 to the N band and none to the G band | 0.65 |
| R2 two-directional addition | Same rule for add N 2 (coactive → G band) and add G 2 (coactive → N band) | 0.65 |
| R3 committed cells safe when the pool rises | No kept committed cell changes band after remove G, add N or remove coactive, any k, both arms | 0.80 |
| R4 restoration | For k = 2 operations in the identical arm, \|f_N,end − f_N,sham\| < \|f_N,after − f_N,sham\| in ≥ 75% of evaluable populations | 0.60 |
| R5 symmetry (consistency) | Identical arm: within every population, kept sham-coactive cells all end in the same band | 0.90 |
| R6 graded with heterogeneity | Heterogeneous arm, remove G 2 and remove N 2: partial coactive switching (some switch, some stay) in ≥ 50% of evaluable populations | 0.50 |
| R7 overshoot into committed cells | Identical arm, remove N 4: ≥ 1 kept G-band cell converts in ≥ 50% of evaluable populations | 0.45 |
| Part R gates pass | | 0.85 |

R5 is a consistency item, reported apart from the others.

**What the outcomes would mean, fixed in advance:**
- **If R1 and R2 hold:** the circuit reproduces the qualitative Saiz result in both directions, but only through progenitors. That would narrow gap 4 to "repair requires uncommitted cells", which g1_n3_L lacks.
- **If R4 fails while R1 and R2 hold:** progenitors respond in the right direction but overshoot, because identical cells switch together.
- **If R7 holds:** large losses on the N side also cost committed G cells.

## Gates (proposed)

- all paths complete or recorded as skipped;
- BDF/Radau max normalised state difference ≤ 1e-6, with 0 band disagreements at the end;
- ligand budget ≤ 1e-9;
- physical slack ≤ 1e-9 against max(upper bound, starting value);
- end rate ≤ 1e-6;
- bands unchanged over the last 100 units of every path;
- every sham keeps its starting bands;
- the endpoints read back match the progenitor-formation-v1 arrays exactly, both timestep levels read and the fine level used.

## Disclosures

- Designed after identity-gaps-battery-v1 and after re-reading coexpression-observation-v1. While drafting, I corrected that battery's post hoc reading of gap 2, twice, in its assessment.
- The design-stage table above used saved, qualified endpoints of a completed study.
- I chose the k values knowing which side of the window each operation lands on. The informative parts are the dynamics after switching, restoration versus overshoot, and committed-cell safety.
- I have seen the early-litter decomposition used in Part O's contrast.
- Lesson from the battery applied: scored compositions come from the operation-time bands and matched shams, not nominal values.

## Limits

- 16 cells, a shared pool, no space, no division;
- the published circuit only; its plasticity was shown to erase to uniform coexpression after strong challenges;
- one gain CV;
- the endpoints are noise-formed preparations, not developmental histories;
- the Saiz comparison is qualitative;
- no held-out Saiz data, reserved NG-1/3 arrays or quarantined NG-6.

## Before registration

The remaining steps are:
1. Write the runner, reusing the battery's Pool and helpers with the published cell.
2. Write the tests and the scoring script.
3. Do a smoke run that prints gate values only.
4. Pin the files: the progenitor-formation-v1 batch files and registration, the state-map provenance and the protocol JSON.
