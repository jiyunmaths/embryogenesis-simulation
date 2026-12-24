# Draft: a high-both progenitor state (high-both-progenitor-v1)

> **Superseded (22 Nov):** registered as `docs/high_both_progenitor_protocol.json`, which is the governing text. That file lists the changes made between this draft and registration. Running needs a separate go-ahead.

**Status at drafting: DRAFT, not registered, nothing run.** Claude session, 22 November 2026, written after progenitor-repair-v1. Registering and running each need a separate go-ahead.

## Why this draft changed its own premise

progenitor-repair-v1 ended with a post hoc suggestion: the real progenitor state might sit at lineage-high levels of both markers, unlike the model's coactive state, which I described as lying between the lineages. Before designing a test, I checked that premise against data the project has already seen and against the circuit. It holds only in part.

### 1. The early double-positive cells are not far above the model's coactive state

The data are the starting littermates (sp, 9 embryos, 190 ICM cells) already opened in coexpression-observation-v1. They use author k-means classes (`Identity.km`) and corrected log channels (NANOG `CH5.ebLogCor`, GATA6 `CH4.ebLogCor`). This summary of class levels is new, computed on 22 Nov for this draft.

| Class | Cells | NANOG median [IQR] | GATA6 median [IQR] |
|---|---:|---|---|
| EPI | 25 | 5.69 [5.31, 6.43] | 3.14 [2.81, 3.25] |
| PRE | 44 | 1.66 [0.60, 3.22] | 5.33 [5.13, 5.52] |
| DP | 118 | 5.45 [4.94, 5.88] | 4.95 [4.38, 5.25] |

How DP cells compare with the other classes:
- **Against the high class in each marker, they overlap:** P(EPI NANOG > DP NANOG) = 0.63, and P(PRE GATA6 > DP GATA6) = 0.74.
- **Against the low class, they are fully separated:** both probabilities are 1.00.
- **Spread:** within-class SD is 0.65 (NANOG) and 0.60 (GATA6) log units.
- **Within embryos, the gap is not consistent:** the EPI−DP NANOG gap ranges from −1.60 to +1.01, and in two embryos DP cells are higher in NANOG than EPI cells.

DP cells therefore sit slightly below lineage-high in both markers, which is the same ordering as the model's coactive state. How far below depends on the measurement map, which the project has not identified (coexpression-observation-v1 marks it as blocked):
- **Unit-slope log map:** DP medians are 0.79 (NANOG) and 0.68 (GATA6) of the lineage-high medians. The published coactive state is 0.68 and 0.67 of the published lineage states at the same F.
- **The project's anchor map** (`benchmarks/stage_response/calibrate.py`): the same gaps become about 0.85 and 0.34. On that map the model's GATA6 would need to be lower, not higher.

So "high in both" is not a defined target until the map is fixed.

### 2. The ordering evidence I cited was weaker than I said

The early embryos with positive or near-zero between-class components (+0.36, +0.33, +0.10, −0.01) are small and dominated by DP cells: 10, 16, 11 and 27 cells, with one class making up 80–96%. With one dominant class, the between-class term is small by construction. It does not say where the DP state lies.

The corrected reading: the clearest map-independent difference between data and model is **overlap**. Real DP cells interleave with lineage-high cells in each marker, while the model's coactive cells, under small measurement noise, do not. Whether that needs a different state or only more spread is open.

### 3. In this circuit, no state is high in both at a shared pool level

Single-cell stable states at fixed F, published circuit with the fresh-identity parameters, scanned on 22 Nov:
- **Script:** `highboth_scan.py`, `highboth_ceiling.py` and `highboth_drive.py` in the session scratchpad; they will be copied into the runner directory and pinned at registration.
- **Ratio** = coactive level ÷ the matching lineage-high state at the same F.

| Variant | Coactive window in F | Best joint ratio min(N, G) |
|---|---|---:|
| published | 0.0580–0.0660 | 0.65 |
| Kig, Kin2 × 1.25 | 0.0460–0.0820 | 0.73 |
| Kig, Kin2 × 1.5 | 0.0360–0.1045 | 0.70 |
| Kig, Kin2 × 2 | all F scanned (0.030–0.140) | 0.72 |
| Kin2 × 1.5 | 0.0590–0.1070 | 0.70 |
| Kin1 × 1.5, Kig and Kin2 × 1.25 | 0.0490–0.1100 | 0.55 |
| Kan × 0.85 | 0.0580–0.0710 | 0.66 |
| mutual repression removed (Kig, Kin2 → ∞) | – | 0.78 ceiling |

What the scan shows:
- **No variant puts a stable state above about 0.78 of both lineage-high levels at once.** ERK raises GATA6 and lowers NANOG, so one ERK level cannot hold both ERK-dependent terms high. Every stable state found was ordered: N band > coactive > G band in NANOG, and the reverse in GATA6.
- **Weakening repression costs commitment.** Symmetric weakening widens the coactive window. At 2× it covers every F scanned, so progenitors would never need to choose.
- **Reparameterising does not help.** Weakening GATA6's repression of NANOG raised coactive GATA6, not NANOG, because the window moves to higher F, where ERK holds NANOG down.

**A state that really is high in both needs a new architectural element: an input that drives both genes independently of ERK.** In the same scan, I added a drive vA to both production terms:
- **Inside the mutual-repression factors:** the drive strengthens the toggle and gives no high-both state.
- **Outside them (unrepressed):** at vA = 1 there is one stable state, at 0.91–1.07 of both lineage-high levels for F 0.060–0.065.

As the drive fades, that state slides continuously into the published coactive state. Lineage states appear only once the drive is below about 0.1–0.2 (release scan at F 0.060, 0.0625 and 0.065).

Biologically, an FGF-independent input to both genes fits reports that early GATA6 and NANOG expression does not need FGF4, while their later restriction does (Kang et al. 2013). The model element is phenomenological; no molecule is identified.

## Questions

1. **Spread (S):** with the existing coactive state, does cell-to-cell heterogeneity alone make coactive cells overlap lineage-high cells in rank? If not, how much measurement spread would, and does the low-class separation survive it?
2. **High-both (H):** with an unrepressed shared drive that fades over time:
   - does a high-both phase coexist with committed cells?
   - do populations still resolve into both lineages?
   - is the resolved composition sensitive to losses during the decision?

The design-stage release scan predicts that, if release is synchronous, high-both cells and committed cells never coexist. Lineage states appear only after the high-both state has already become the ordinary coactive state. The data show DP, EPI and PRE together at the starting point (65%, 13% and 19% by equal-litter means). The informative contrast is therefore **synchronous versus asynchronous release**.

## Design

### Part S: spread with the existing state (saved states only)

- **Input:** the sham end states of progenitor-repair-v1, both arms (72 identical, 72 heterogeneous with ERK gain CV 0.10). They are read from that study's pinned output. No new integration.
- **Map-independent readouts** (latent values, no measurement noise):
  - AUC of N band over coactive on N;
  - AUC of G band over coactive on G;
  - AUC of coactive over the low class in each marker;
  - per population, then pooled.
- **Map-dependent readouts:** the same AUCs under independent multiplicative lognormal noise. Log-SD 0.1, 0.3 and 0.6, 256 replicates, applied after each of two maps: the unit-slope map and the anchor map. These are reported, not scored, because the noise and map are unidentified.

### Part H: unrepressed shared drive

- **Model:**
  - published circuit plus vA·A_i(t), added to GATA6 and NANOG production outside the repression factors;
  - vA = 1, chosen so the drive puts the state at lineage-high levels. It is set from the published lineage states, not fitted to data;
  - A_i(t) = exp(−t/τ_i).
- **Population:** 16 cells on a shared pool (Kaf 5, kdf 0.0825, vsf 0.6), with intrinsic noise at Ω 100, using the progenitor-formation-v1 noise model and paired fine/coarse steps.
- **Start:** every cell at the A = 1 high-both fixed point, with the pool at its matching value.
- **Arms:**
  - **sync:** τ_i = τ for all cells;
  - **async:** τ_i = τ·exp(σz_i), with σ chosen for a CV of 0.30;
  - **gain:** synchronous release with ERK gain CV 0.10, as in progenitor-repair-v1;
  - **abrupt:** A ≡ 0 from the high-both start (control).
- **Release times:** τ ∈ {50, 200}.
- **Horizon:** t_end = τ_max·ln 1000 + 600, where τ_max is the slowest cell's τ_i.
- **Size:** 24 noise histories per arm and τ. Per-cell noise streams are seeded by (history, cell id), so kept cells see the same noise in sham and treated runs.
- **Perturbation (async and gain arms):** at t_op, the first sample with ≥ 2 N-band cells, ≥ 2 G-band cells and ≥ 4 uncommitted (HB or coactive) cells, remove 2 N-band cells in one copy and 2 G-band cells in another. A sham continues alongside. If t_op never occurs, the path is recorded as skipped.
- **Classes:**
  - the progenitor-formation bands (N, G, coactive, Other);
  - plus HB: G ≥ 0.8 × 1.918 and N ≥ 0.8 × 1.844, the published lineage-high states at F 0.0625, checked before the other bands.

## Proposed items and forecasts

These forecasts are provisional. The progenitor-repair-v1 lesson applies: they will be revised after the deterministic pilot (see "Before registration") and fixed at registration.

| Item | Rule | p (draft) | p (registered) |
|---|---|---:|---:|
| S1 latent separation | Latent AUC(N band > coactive on N) and AUC(G band > coactive on G) ≥ 0.99 in every population with all three classes, both arms | 0.85 | 0.85 |
| H1 HB robust to noise | Sync arm: ≥ 75% of cells HB at A = 0.6, in every population | 0.85 | 0.05 |
| H2 ordering in the HB phase | Sync arm at A = 0.7: Spearman ρ (measurement CV 0.10) > −0.5 in ≥ 75% of populations | 0.55 | 0.40 |
| H3 coexistence with wide release | At the first sample with ≥ 2 N-band and ≥ 2 G-band cells, ≥ 2 HB cells remain: in ≥ 50% of wide populations and < 10% of sync populations | 0.45 (async version) | 0.25 |
| H3b coexistence with modest asynchrony | Same indicator, async CV 0.30: ≥ 50% | – | 0.03 |
| H4 both lineages form | At the end, ≥ 1 N-band and ≥ 1 G-band cell in ≥ 75% of shams, each of sync, async, wide and gain | 0.55 | 0.75 |
| H5 compensation, async | Among cells uncommitted at t_op, remove N 2 gives more N-band end cells than the matched sham, and remove G 2 more G-band end cells, each in ≥ 75% of evaluable histories | 0.40 | 0.40 |
| H6 compensation, wide | Same rule, wide arm | – | 0.35 |
| gates pass | | 0.80 | 0.85 |

The registered rules, with exact sample times and seeds, are in the protocol JSON.

**What the outcomes would mean, fixed in advance:**
- **S1 holds:** heterogeneity alone does not create the data's overlap. Reproducing it needs either a different state or measurement spread, which the project cannot identify yet.
- **H3 holds:** a high-both phase can sit beside committed cells only if cells leave it at different times. That would make asynchronous release a model prediction worth checking against the timing literature.
- **H5 holds:** compensation can happen at the high-both-to-lineage decision itself, not only in the published coactive window.
- **H4 fails:** the drive pre-phase breaks lineage formation, for example by sending every cell to one fate on release.

## Gates (proposed)

- all paths complete or recorded as skipped;
- fine/coarse paired-step agreement in end classes, to the progenitor-formation-v1 standard;
- ligand budget ≤ 1e-9;
- physical slack ≤ 1e-9 against max(upper bound, starting value);
- classes unchanged over the last 100 units of every path;
- shams keep their t_op classes for kept cells;
- the A = 1 start state is a stable fixed point to 1e-10.

## Before registration

1. **Write the runner:** the drive term, the arms and per-cell noise streams, reusing the progenitor-formation-v1 noise integrator and the progenitor-repair loaders. Then write the tests and the scoring script.
2. **Precheck:** a single-cell continuation in A over the endpoint F range, giving the release point and confirming the release scan.
3. **Deterministic pilot:** one population per arm with noise off, plus one noisy history per arm. It is used only to revise forecasts and to check that t_op occurs; outputs are kept and labelled design-stage.
4. **Smoke run** that prints gate values only, then pins.

## Build status (22 Nov, after "Yes, build it")

### Code

- **Runner:** `benchmarks/stage_response/high_both_progenitor.py`, with modes `precheck`, `pilot`, `smoke` and `run`. The `run` mode refuses to start without `docs/high_both_progenitor_protocol.json`.
- **Tests:** `tests/test_high_both_progenitor.py`, 9 tests, all passing. They cover:
  - with the drive off, the terms equal the published `cell_terms` exactly;
  - the drive sits outside the repression factors;
  - HB takes priority over the published bands;
  - the start state is stable and in the HB class;
  - per-history noise streams do not depend on how the batch is composed;
  - a noise-off step matches the drift;
  - removed cells leave the pool and are frozen.
- **Scoring script:** `score_high_both.py` in the session scratchpad. It was written before the pilot.

### Implementation choices to carry into the protocol

- **Batching:** each (arm, τ, operation) is integrated as one batch of 24 histories. Removed cells are masked out of the pool and frozen. Every operation run is a full replay from t = 0, with the same per-(history, cell) noise streams as its sham.
  - **New gate, replay identity:** each treated run must equal its sham exactly at every sample before t_op.
- **Noise and horizon:** noise stops for each history at its own ⌈τ_max·ln 1000⌉, where τ_max is that population's slowest cell. All histories in a batch end at the batch's common horizon: the largest noise stop plus 600 units. So every history gets at least 600 deterministic units.
  - Abrupt arm: noise for 346 units (that is, 50·ln 1000).
- **Classes:** read from instantaneous states at every unit sample.
  - HB reference levels are computed in code from the published states at F 0.0625: N band NANOG 1.8436, G band GATA6 1.9252 (the draft quoted 1.918, read off a coarser scan grid).
- **Ligand budget limit:** 1e-10, as in progenitor-formation-v1.
- **Deterministic references:** sync τ 50, sync τ 200, async τ 50 and gain τ 50, all history 0 and noise off. Each compares fine and coarse Euler against BDF (limit 2e-3), and BDF against Radau (limit 1e-6).
- **Part S anchor map:** fixed as per-marker log-linear slopes. They match the starting-littermate k-means EPI/PRE medians to the published lineage states at F 0.0625, so data log-noise σ corresponds to model log-noise σ × slope.
- **Throughput:** about 0.49 s per model unit for a 24-history batch. The full run is about 27,000 batch-units, roughly 3.7 CPU hours, or about 1 hour on 4 workers.

### Precheck: the pool-coupled homogeneous branch

The branch was followed as A falls from 1 to 0 (gain 1, 16 identical cells):

| A | F | G | N | Class |
|---:|---:|---:|---:|---|
| 1.0 | 0.0681 | 2.201 | 1.559 | HB |
| 0.5 | 0.0622 | 1.625 | 1.524 | HB |
| 0.4 | 0.0618 | 1.509 | 1.521 | C |
| 0.0 | 0.0586 | 0.960 | 1.501 | C (the published coexpressing equilibrium) |

- **Stability:** the branch stays stable throughout, for both the homogeneous mode and the cell-to-cell (antisymmetric) modes. The largest real parts are −0.060 and −0.065, both at A = 0.5.
- **Release point:** with the pool coupled, HB gives way to C between A = 0.5 and 0.4. That is earlier than the fixed-F release scan suggested.
- **No deterministic symmetry breaking:** without noise or heterogeneity, the population slides from HB into the coexpressing equilibrium and never breaks symmetry. Commitment in Part H must therefore come from noise or heterogeneity, as in progenitor-formation-v1.
- **One stable state throughout:** the branch passes the fixed-F tristable region without losing stability. In this circuit the lineage states appear only away from the homogeneous branch.

### Design-stage pilot (history 999, which is not in the registered set)

**Run:** one noisy history per arm and τ, plus noise-off async and gain runs, on 22 Nov. All gates passed:
- ligand budget 7.8e-13;
- projection hit fraction 0.0056;
- replay identity exact;
- fine and coarse end classes identical.

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/high-both-progenitor-design-pilot`. Summary script: `pilot_summary.py` in the session scratchpad.

| Arm, τ | HB fraction at A = 0.6 | ρ at A = 0.7 | First lineage cell | First 2N + 2G (HB then) | End classes |
|---|---:|---:|---:|---|---|
| abrupt | – | – | t 12 | t 41 (0) | 8 N, 8 G |
| sync 50 | 0.19 | −0.33 | t 99 | t 230 (0) | 6 N, 4 G, 6 C |
| sync 200 | 0.19 | −0.46 | t 366 | t 614 (0) | 7 N, 8 G, 1 C |
| async 50 | 0.12 | −0.33 | t 85 | t 337 (0) | 7 N, 8 G, 1 C |
| async 200 | 0.25 | −0.50 | t 355 | t 626 (0) | 8 N, 8 G |
| gain 50 | 0.19 | −0.74 | t 94 | t 105 (0) | 8 N, 8 G |
| gain 200 | 0.12 | −0.81 | t 294 | t 389 (0) | 8 N, 8 G |
| async 50, noise off | 0.69 | +0.06 | never | never | 16 C |
| async 200, noise off | 0.81 | +0.05 | never | never | 16 C |
| gain 50, noise off | 0.19 | −0.75 | t 104 | t 137 (0) | 6 N, 5 G, 5 C |
| gain 200, noise off | 0.19 | −0.77 | t 372 | t 469 (0) | 6 N, 5 G, 5 C |

**What the pilot shows:**

1. **The HB phase is marginal in NANOG.** In a pool-coupled population, NANOG settles near 0.83 of the lineage-high level for any drive strength: vA 1, 1.5 and 2 all give 0.83–0.87 once A ≤ 0.6. A NANOG-high population raises the ligand pool, which raises ERK, which lowers NANOG. The 0.8 cutoff therefore sits just under the branch, and small fluctuations move cells out of HB. This makes H1 very unlikely.
2. **Committed cells appear long after the HB phase ends.** Leaving the coactive state is noise-driven and takes 100 to 600 units. With release spread at CV 0.30, every HB cell has already become coactive before any lineage cell appears. This makes H3 very unlikely.
3. **Lineages form in every noisy arm**, and in the gain arm even without noise. Asynchronous release alone, without noise, never breaks symmetry. This supports H4.
4. **t_op occurs in the async and gain arms**, so H5 can be evaluated.
5. **Ordering:** ρ at A = 0.7 is −0.33 to −0.50 in the sync and async arms (cells are mostly coactive by then) and −0.74 to −0.81 with gain heterogeneity. Noise-off async is near 0.

### Smoke runs

Histories 0 and 1, τ 50 and abrupt, all operations, plus the sync τ 50 reference. Only gate values were printed, and outputs were deleted. Histories 0 and 1 are shared with the registered set.

**Smoke 1:**
- **Numerical gates all passed:**
  - budget 1.4e-13;
  - projection hits 0.0034;
  - reference endpoint 1.5e-5 (EM against BDF);
  - solver difference 1.3e-8;
  - replay identity exact.
- **One batch failed:** the abrupt arm's zero drive had the wrong shape for batches with more than one history. The pilot ran one history per batch and missed it. Fixed (`np.zeros_like`) and covered by a test.

**Smoke 2 (after the fix):** all 9 tasks completed with no failures, and every gate passed:
- budget 9.0e-13;
- projection hits 0.0040;
- reference endpoint 1.5e-5;
- solver difference 1.3e-8;
- replay identity exact.

It took 522 s wall and 1,608 CPU s. The proposed noise-end comparison, added to the runner afterwards and checked on the smoke rows (gate value only), gave a band-fraction difference of 0 and no t_op mismatch between levels. In the pilot, the pathwise fine/coarse difference in G or N was ≤ 0.09, apart from one transient of 1.8 in async τ 200 while a cell switched.

**Smoke 3 (final design, including the wide arm):** all 12 tasks completed with no failures, and all 13 gates passed:
- budget 9.0e-13;
- projection hits 0.0040;
- reference endpoint 1.5e-5;
- solver difference 1.3e-8;
- noise-end band difference 0;
- t_op level mismatch 0;
- replay identity exact.

The item and Part S code ran, and its values were discarded unseen. It took 729 s wall.

**Weakness of the fine/coarse gate.** End states are stable equilibria, and Euler equilibria do not depend on the step, so end-state agreement only checks that both levels reach the same equilibria (smoke 1: 0 band difference, 1e-14 in mean G,N). Proposed addition: also compare the levels at the end of the noise phase and at t_op (class fractions within 0.03), where the step size matters.

### Design decisions (resolved by the user: "Keep 0.8, add wide arm")

- **D1, the HB cutoff.** Keep 0.8 of the lineage-high levels, which makes H1 an expected failure that documents the marginal NANOG level. Or lower it to 0.7 for both markers; that is a post-pilot threshold change and would be disclosed. Recommendation: keep 0.8 and report NANOG's level on the branch as a continuous readout. The structural finding is the 0.83 cap itself.
- **D2, release spread.** Keep CV 0.30, which makes H3 an expected failure and shows that modest asynchrony cannot produce coexistence. Or add a wide-spread async arm, for example release delays spread over the 100–600-unit commitment time, to ask how much asynchrony coexistence needs. That roughly doubles the async cost (about +1 hour). Recommendation: add the wide arm, because it turns H3 from a near-certain failure into an informative question.

**Resolved:** the HB cutoff stays at 0.8, with NANOG and GATA6 levels in the HB phase reported continuously. A **wide** arm was added: τ_i = τ, and release delays s_i ~ U(0, 600) with A_i = exp(−max(t − s_i, 0)/τ). It takes the three operations, and its noise stops at max(s_i + τ ln 1000).
- **H3** now compares wide with sync; the CV 0.30 version is kept as **H3b**.
- **H6** applies the H5 compensation rule to the wide arm.
- A descriptive readout records whether ≥ 2 HB cells ever coexist with ≥ 2 committed cells, and which lineage commits first.

### Wide-arm pilot (history 999)

**Run:** shams at τ 50 and 200. Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/high-both-progenitor-design-pilot-wide`.

- **τ 50:**
  - **counts:** 10 HB cells and 3 G-band cells at t 300; 2 HB, 1 N and 3 G at t 500.
  - **H3 indicator:** at the first 2N + 2G sample (t 501), 2 HB cells remained, so it holds.
  - **end:** 7 N, 7 G, 2 C.
- **τ 200:** HB cells lasted until about t 500, but the first lineage cell appeared only at t 573. No HB cells remained at the first 2N + 2G sample (t 933). End: 8 N, 8 G.
- **Which lineage first:** while HB cells were present, the first committed cells were G-band (PrE-like). The HB count also rose from 5 to 10 between t 100 and 200 as released cells left the pool.

Forecast consequence: H3 is plausible at τ 50 but unlikely at τ 200, so pooled over τ it falls below the 50% threshold more often than not.

## Disclosures

- Designed right after progenitor-repair-v1. Its post hoc point about a high-both state prompted this draft, and the design-stage checks above partly withdraw that point. I am adding a correction to that assessment.
- The class-level table and AUCs are a new summary of already-seen starting-littermate data. The DP, EPI and PRE fractions quoted were reported by coexpression-observation-v1. H2 and H3 are not blind tests against data.
- vA was chosen from the design-stage scan. The async CV 0.30 and τ values are design choices, not fitted.
- Another session wrote `docs/progenitor_repair_recovery.md` and `docs/progenitor_repair_scoring_amendment.md` during and after the progenitor-repair-v1 run. I have read them and not edited them.

## Limits

- **The drive is phenomenological:** it is one shared input with exponential fading; no molecule is identified.
- **Model scope:** 16 cells, a mean-field pool, no space or division. In vivo the DP-to-lineage transition happens across divisions from about 32 to over 100 cells.
- **The high-both target is defined relative to the published lineage states, not to data.** That is because the measurement map is unidentified.
- **Starting states:** every population starts in the high-both state, which is a preparation, not a developmental history.
- **No held-out data used:** no held-out Saiz data, reserved NG-1/3 arrays or quarantined NG-6.
