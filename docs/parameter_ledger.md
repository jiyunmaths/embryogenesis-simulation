# Parameter ledger and untuned tests

Written 16 December 2026 (Claude) at the user's request. It answers one question: which settings of
the confirmed configuration were fixed independently of the embryo results we compare against, and
what tests remain that the model was never tuned on.

Scope: the configuration confirmed by `coupled-lead-confirmation-v1` (`k2/layer_combo` in
`benchmarks/explore_retention.py`) on top of the frozen reference (`embryo/reference_model.py`).
Values were read from the code on this date. The position gate (`benchmarks/explore_gate.py`) is
exploratory and listed separately at the end.

## Summary

- About 20 values were chosen by looking at the same embryo results the model is scored on.
- Those results amount to about 20 independent numbers.
- Five settings are measured or derived independently of our targets.
- Until 17 December no held-out embryo data had been used. That morning Codex's contest opened and scored the late Saiz litters; the frozen configuration scored at the level of a no-effect forecast, inside the noise (audit: `reviews/2026-12-17-claude-late-meki-contest-audit.md`). Of five comparisons the model was not, or only partly, tuned on, it fails four.

A match between this configuration and its tuning targets is therefore not evidence for the
mechanisms in it. Evidence has to come from the tests in the second half of this document.

## 1. Settings fixed independently of our targets

| Setting | Value | Source |
|---|---|---|
| Embryo dry radius | 40 µm | embryo size |
| Time unit | 5,760 s (1.6 h) | 12 h per cell doubling, 32 to 64 cells (constants check, 8 Dec) |
| Membrane water permeability | 0.9e-6 µm/s/Pa | measured embryo value at 37 °C |
| Pump stall pressure | 1,990 Pa | derived: salt flux / (bath concentration × permeability) |
| Pump start | t = 9.125 (32 cells) | embryo cavity starts near 32 cells |
| Division schedule to 128 cells | fixed plan | cell numbers by stage; an input, not a result |
| Apolar / polarised surface tension | ratio 1.5 (k = 0.725) | Maître 2016. **Replaced** in the confirmed configuration, see section 2 |

## 2. Settings chosen against the embryo results we score

| Setting | Value | Chosen against | Chosen on |
|---|---|---|---|
| Pump capacity | 4.813 µm³/s (17.3 pL/h) | embryo cavity growth rate | inflow-limit-v1 |
| Intercellular gap and pump ramp | 50 nm, 1 h | one cavity, not many | nucleation-race-v1 |
| Commitment memory: strength, threshold, spread | 3, 1, 1.5 | four open Saiz inhibitor litters | commitment-graded-v1 (w15 was the best variant) |
| Commitment time | 0.5 (reference: 8) | the two late-block litters | search batch `c2`, histories 1313, 1314 |
| Reaction clock and slow-zone width | 3, 0.4 | open Saiz stage table (share undecided by stage) | batch `t1`, 1313, 1314 |
| Signal gain switch: size and time | × 1.15 from t = 16 | stage table and control balance | batches `g1`, `k1`, 1313, 1314 |
| Unequal inheritance: size and start | 5% from 32 cells | clonal fates (lineage tracing) | batch `t3` onward, 1313, 1314 |
| Outside tension of apolar cells | k = 1.5 from pump start | inside count at 64 cells (Niwayama, about 22) | batches `b1`–`c2` |
| Polarity lock for inner-class cells | on | same | same |
| Hard enclosure rule off, soft seal | seal × 100 | same, plus a closed cavity | batches `b4`–`g2` |
| Shape relaxation steps per time step | 4 (model: 1) | same; also needed for layering | batches `b5`–`b9` |
| Division-orientation strength | 0.8 (chassis: 1000) | inside count at 32 and 64 cells | batch `b7` |
| Inner-inner contact tension | × 0.5 | a compact mass, not a sheet | batch `b8` |
| Cavity-face tension of NANOG-high cells | × 3 | NANOG deep, GATA6 lining | batch `b9` |

The relaxation count is nominally numerical, but it changes results (layering needs 4), so it is
counted here.

## 3. Structural choices and constants set by hand, not against the scored results

These were not fitted to the scored numbers, but they were not measured either.

- Network form and constants (`REG_CFG`: alpha 10, K 0.9, gene and ligand times 0.1): inherited from
  the October model. Origin not re-traced in this pass.
- Commitment memory acting on GATA6 only; a GATA6-only memory is doubtful against the literature
  (constants check, 8 Dec).
- TE/ICM switch: rates 0.5 and 1.5, half-points 0.5 and 0.2, call threshold 0.4 (design document).
- Polarity and sealing constants (0.85, 0.08, 0.80, 0.65, 0.08) from the October model.
- Radial division rounds 8→16 and 16→32; unequal polarity inheritance.
- Envelope shell law: tension 0.4 mN/m (unverified), area modulus 40 mN/m; wall tension 0.34 mN/m.
- Cavity as a ligand compartment with no decay, no direct secretion or sensing (user decision, 7 Dec).
- Seed radius 1 µm with 3% spread; body promotion at 0.8 of contact radius.
- Baseline tensions: cell-cell 0.70, cell wall 1.00, cavity wall 2.60.

## 4. Random inputs

| Input | Size | Note |
|---|---|---|
| First-cleavage cue | 1e-4 | the one zygote fluctuation of the identity strategy |
| Seed-radius spread between contacts | 3% | decides the cavity site |
| Commitment-time spread between cells | log-normal 1.5 | imposed per cell, not derived |
| Unequal inheritance at division | 5% per division | per-cell draw; in tension with the identity strategy; user decision open |

## 5. The targets and how independent they still are

| Embryo result | Independent numbers | Used to choose | Status on new histories |
|---|---|---|---|
| Saiz stage table (open embryos) | 8 | clock, gain switch, inheritance draw | within 10 points at every stage |
| Four open inhibitor litters | 4 | commitment settings, commitment time | error 9.9 points (noise floor about 7) |
| Inside count at 32 and 64 cells (Niwayama) | 2 | tension, lock, seal, relaxation, orientation | 13.5–17.5 strictly inside at 64, below 18 |
| Cavity volume at E4.0 (Ryan) | 1 | pump capacity | 475–486 pL, inside 335–525 by construction |
| One cavity | 1 | gap, pump ramp | one cavity |
| Cavity to one side of the mass | 1 | soft seal, cohesion | cosine −0.87 to −1.0 |
| NANOG deep, GATA6 lining | 1 | cavity-face tension rule | holds; built in by the rule |
| Inner-mass size at 128 cells | 1 | same mechanics settings | 25–40 inside |

Every row was used for tuning. The confirmation on 1501–1505 shows these fits repeat on new simulated
histories. It does not test them against new embryo results.

## 6. Untuned or partly tuned comparisons already met

| Embryo result | Tuned on it? | Model |
|---|---|---|
| Blocking the signal from early stages gives all NANOG | partly (two of the four calibration litters are early blocks) | passes (every inner-class cell converts) |
| Fates are not clonal by the first-cleavage founder | partly (inheritance draw) | fails in 4 of 5 histories (K7) |
| Inhibition enlarges the inner mass in the open litters | no | fails: strictly inside falls by about 5 (post hoc) |
| A smaller cavity weakens the primitive-endoderm marker (Ryan 2019) | no | fails: sign reversed (lumen-sign-v1; Codex 16 Dec, audited) |
| Many small lumina that coarsen into one | no | fails: one pocket from the first observation |

## 7. Untuned tests still available, in order of value

Published results in rows 2–6 are quoted from memory except where marked. Each must be checked
against its paper before a test is registered.

| # | Test | Embryo result | What the model needs | Blind? |
|---|---|---|---|---|
| 1 | Late Saiz litters (90–120 and >120 cells) | opened and scored 17 Dec by Codex's contest (one history; effect error 6.2 points against 7.9 for a no-effect forecast); no longer blind | runs past t = 27 with later block windows; no new setting | numbers yes; direction for >120 cells was disclosed by the paper's text |
| 2 | Half dose of the signal (Fgf4 heterozygote) and of GATA6 (Gata6 heterozygote) | fewer or delayed primitive-endoderm cells | **run 17–18 Dec (`half-dose-v1`, 12 of 17, Brier 0.164): half Fgf4 fails (no GATA6-high cell in 5 of 5 histories, the knockout phenotype); half Gata6 passes (a third of the share kept, primitive endoderm 5–7 units later).** `docs/half_dose_assessment.md` | no |
| 3 | Removing or adding cells of one fate (Saiz 2020) | the remaining cells restore the proportions | remove or relabel cells at a set time | no |
| 4 | Isolated inner mass (immunosurgery) | primitive endoderm forms on the outside without a cavity (checked today: Bohuslavová 2026) | remove outer-class cells and the cavity; new subclass, no fit | no |
| 5 | Half- and double-size embryos | lineage proportions hold | change the starting volume or cell number | no |
| 6 | Cavity manipulations (checked today: Ryan 2019) | deflation lowers the primitive-endoderm marker only; pump inhibitor lowers both; signal placed in the cavity raises both | deflation routine; a route for cavity signal | no |
| 7 | Added signal by stage (FGF4 addition and release) | embryo data closed | forecast exists on the reference model (no stage dependence) | yes; opening it is the user's decision |

Test 1 is the only fully out-of-sample check on numbers and can be spent once. Tests 2–5 cost no
parameters and can be run before it, so that the configuration is frozen with its failures known.

## 8. Model-side checks that need no embryo data

- **Ablation.** Remove each section 2 setting in turn from the confirmed configuration and record
  which section 5 rows are lost. A setting that buys one row is a fit to that row. Known so far: the
  cavity-face rule buys only layering; relaxation 4 is needed for layering and the inside count.
- **Robustness.** Change each section 2 value by ±20%. A match that is lost is fine-tuned. Known so
  far: clock tuning fitted the two tuning histories to 4.5 points and three others to 9.8.
- **Margins.** For any reported response, give the smallest input change that alters an end label in
  each history (audit of 16 Dec: 0.01 units in 1313, above 0.5 in 1311).
- **Baselines.** Report the zero-parameter baseline beside every fit. Inhibitor litters: exposure-hours
  rule 13.8, frozen reference 7.2, confirmed configuration 9.9, noise floor about 7.
- **Step convergence.** `coupled-lead-step-convergence-v1` finished 17 December: 14 of 17, half step
  converged for shape and timing; the coarse step is unreliable in two of five histories.

## 9. Rule for new settings (accepted by the user, 17 December 2026)

The confirmed configuration is frozen: the settings of `k2/layer_combo` listed above, run at the
half step (0.0625), which `coupled-lead-step-convergence-v1` showed to be the converged step.

A new setting is accepted only if its value comes from an independent measurement, or if it explains
at least two results it was not chosen against.

What this means in practice:

- No further tuning screens against the results in section 5.
- The untuned tests in section 7 run on the frozen configuration with no value changed. A test may
  add the machinery it needs (removing cells, halving a rate, withdrawing cavity fluid); it may not
  add a value chosen to make the test pass.
- Failures are recorded as failures of the frozen configuration.
- The exploratory additions in section 10 wait. To be adopted, each must meet the rule.

## 10. Exploratory additions not in the confirmed configuration

| Setting | Value | Chosen against |
|---|---|---|
| Position gate strength | 30 | no NANOG/GATA6 labels in outer-class cells |
| Secretion factor | 3 | both fates present in the inner class |
| Clock and zone with the gate | 6, 0.25 | stage table, histories 1313, 1314 (4.5 points; 9.8 on three others) |

These would add three more fitted values. Under the rule in section 9 they wait. The last run
(`p7`, 17 December) shows the gate coexists with the layering mechanics on the two tuning histories
at the coarse step; that is a lead, not a result.
