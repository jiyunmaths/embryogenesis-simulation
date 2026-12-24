# Fate-timing screen: what keeps fates unsettled until the cavity opens?

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "Yes, design it"). Study `fate-timing-screen-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fate-timing-screen-v1/`.

All arms run with shape feedback on (moving cells, cavity body, shell envelope), following the user's instruction of 7 December.

## Question

In [`coupled-objectives-scorecard-v1`](coupled_objectives_scorecard_assessment.md) fates settled at t = 11.6–16.1 and the cavity opened at t = 19.8–20.0 in all ten histories, so no cavity-to-identity link can matter. Which change to the model makes fates settle at or after the first opening while still ending with two fates?

This is a screen of candidates, one at a time. It does not test whether late-settling fates are plastic in the sense of responding to a perturbation; that needs its own study.

## Candidates

The scorecard study showed the two fates come from the first-cleavage cue amplified through ligand exchange between cells (no exchange: every cell stays undecided). The candidates slow or postpone that amplification.

| Arm | Change | Idea |
|---|---|---|
| `base` | none (cue 10⁻⁴) | reference |
| `cue_weak` | cue 10⁻⁶ | a smaller seed takes longer to amplify |
| `cue_none` | cue 0 | only cleavage asymmetries seed the split |
| `exchange_03` | cell–cell ligand exchange × 0.3 | weaker coupling amplifies more slowly |
| `exchange_01` | × 0.1 | as above |
| `slow_genes` | gene time constant × 10 | slower gene response |
| `seal_gate` | cells exchange ligand only once the outer junction ring is continuous | amplification cannot start before sealing |
| `leak` | before sealing, each cell site loses ligand to the medium in proportion to its free outer surface (decay × up to 11) | secreted ligand escapes an unsealed embryo |

New model options, all neutral by default: `gene_time_scale`, `ligand_exchange_gate`, `ligand_leak` in `embryo/live_cavity.py`. In this model the seal completes at about t = 7 (16 cells; measured on history 1316 before registration), so `seal_gate` and `leak` act only before then. The pump start is an imposed clock, not tied to the seal. Bringing the cavity forward instead is not tested here (see the build record).

Design: live model in lens mode with pocket bodies, shell envelope, wall tension 0.34 mN/m, cavity ligand compartment with no decay, 50 nm gap, 3% seed spread, step 0.125, zygote to t = 30, histories 1311–1315. 40 runs.

## Measures (each run)

- **Settled:** earliest time from which at least 90% of the 64 cells present at t = 30, traced through their ancestors, always carry their t = 30 class. A run that ends all undecided is "settled" from the start and has no two fates.
- **Opened:** time of the first pocket opening.
- **Late:** settled at or after opened.
- **Two fates:** at least 8 NANOG-high and 8 GATA6-high cells at t = 30.
- **Success:** late and two fates.

## What was seen before registration

- `base` in these five histories (scorecard study, to t = 42): settled at 11.75, 12.375, 12.0, 11.625, 15.125; opened at 19.8–20.0; counts 32:32 except 24:40 in 1312.
- With ligand well mixed fates settled at t = 10.5; with no exchange all cells stayed undecided.
- November work, different model versions: a zero-cue founder bias outweighed a cue of 1.8 × 10⁻⁶.
- The seal variable over time in history 1316 (an input, not an outcome).
- A plumbing check (history 1316, step 0.5, all arms) reporting only whether runs finished.

## Gates

A run is complete if it finishes at t = 30 (including the model's ligand and water conservation checks) with a clean solver, the independent water ledger closed to 10⁻⁵, envelope error below 10⁻⁹ and no body on the surface. A forecast is scored only if every run it uses is complete; T1 is about completion itself.

## Forecasts

| | Statement | p |
|---|---|---|
| T1 | All 40 runs are complete | 0.80 |
| T2 | `base`: two fates, settled before opening, in all 5 (repeats) | 0.90 |
| T3 | `cue_weak` settles at least 0.5 later than `base` in at least 4 of 5 | 0.65 |
| T4 | `cue_none`: none of the 5 is late | 0.70 |
| T5 | `exchange_03` settles later than `base` in at least 4 of 5 | 0.70 |
| T6 | `exchange_01`: two fates in at most 1 of 5 | 0.55 |
| T7 | `slow_genes`: two fates in none of the 5 | 0.70 |
| T8 | `seal_gate` settles later than `base` in all 5 | 0.80 |
| T9 | `seal_gate`: success in at least 3 of 5 | 0.25 |
| T10 | `leak`: success in at least 3 of 5 | 0.30 |
| T12 | None of the seven arms other than `base` has success in at least 4 of 5 | 0.60 |

Reasons:

- **T3, T4:** amplification is roughly exponential, so a hundredfold smaller cue should cost a fixed delay; but cleavage asymmetries seed the split anyway, which caps the delay well short of the eight units needed.
- **T5, T6:** with no exchange nothing splits, so weaker exchange should slow the split, and somewhere it should fail to finish by t = 30. I do not know where; 0.1 is a guess.
- **T7:** a tenfold slower gene response should stretch a ten-unit process past the end of the run.
- **T8–T10:** postponing the start of amplification from t = 1.5 to t ≈ 7 should delay settling, but by then cells differ in size and position, which seeds the split faster than the cue did. I expect settling around t = 14–18, short of 20. Under `leak`, early ligand should be low enough to make every cell NANOG-high before sealing, and I am unsure what follows.
- **T12:** my overall expectation is that no single slowing knob both delays settling past t = 20 and still completes two fates by t = 30.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/fate_timing_screen.py`. An independent verifier, `reviews/2026-12-07-claude-fate-timing-screen-verify.py`, written and pinned before registration and checked against the scorer on three made-up tables, recomputes every outcome and prints, for every run, the settling and opening times and the numbers of NANOG-high, GATA6-high and undecided cells at t = 8, 12, 16, 20 and 24.

## Limits known in advance

- Five histories, one step, one value per candidate (two for exchange): a screen, not a calibration.
- "Settled late" is not "plastic". `slow_genes` in particular can be late simply by being unfinished.
- The factors (0.3, 0.1, 10, leak 10) are illustrative, not measured.
- Runs stop at t = 30, so an arm that would split later is counted as not giving two fates.
- Model time is not calibrated to embryo time for the gene network.

## Build record

Filled in below at registration.

- 7 December, about 16:40 EST: three neutral options added to `embryo/live_cavity.py` and `embryo/pocket_body.py` (`gene_time_scale`, `ligand_exchange_gate`, `ligand_leak`).
- **An arm was dropped before registration.** The draft had a ninth arm, `early_pump` (pump from t = 10, so the cavity opens before fates settle), with three forecasts. In the first build check it crashed at t = 12.5 with an indexing error at the first cell division after a pocket body existed: the body code has never supported division. That is a missing feature, not an outcome, and no result of that arm was seen beyond the crash. Supporting a cavity that grows while cells divide is a model extension that needs its own build and tests, so the arm and its forecasts were removed and T1 was raised from 0.45 to 0.80 (the low value was for that arm). The other eight arms finished in that check.
- About 16:55 EST: second build check passed (`check`: history 1316 at step 0.5 to t = 30 in all eight arms; all finished and every forecast could be scored; 219 s; no outcome printed). Reference tests of the live model and cavity-ligand tests: 20 passed with the slow and full flags (archived run still reproduced exactly). Scoring tests 4 passed; the verifier matched the scorer on three made-up tables.
