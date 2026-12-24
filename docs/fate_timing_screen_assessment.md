# Fate-timing screen: assessment

Claude session, 7 December 2026. Study `fate-timing-screen-v1`, [protocol](fate_timing_screen_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fate-timing-screen-v1/` (`summary.json`, `verification.txt`, `runs/`). Shape feedback was on in every arm.

## Result

**No single change keeps fates unsettled until the cavity opens in most histories. Settling moved from t ≈ 12 to at most t ≈ 16–19 in the typical history; the cavity opens at t ≈ 19.8. Every arm still ended with two fates.**

- All 40 runs complete. Only 6 of 11 forecasts on the right side, Brier 0.254, which is no better than guessing 50% throughout. The independent verifier matches.

| Arm | Settled at (5 histories) | Settled at or after opening | Two fates at t = 30 |
|---|---|---|---|
| `base` | 11.6, 11.8, 12.0, 12.4, 15.1 | 0 of 5 | 5 |
| `cue_weak` (10⁻⁶) | 11.0, 11.0, 11.4, 13.9, 16.3 | 0 | 5 |
| `cue_none` | 11.0, 11.1, 11.4, 14.0, 15.4 | 0 | 5 |
| `exchange_03` | 10.8, 10.9, 11.1, 13.1, 14.4 | 0 | 5 |
| `exchange_01` | 14.3, 15.5, 15.6, 16.0, 17.6 | 0 | 5 |
| `slow_genes` (× 10) | 18.9, 19.0, 19.3, 24.8, 25.1 | 2 | 5 |
| `seal_gate` | 11.5, 11.9, 11.9, then 26.8 and 28.4 (see below) | 2 (artefact) | 5 |
| `leak` | 15.5, 15.6, 16.1, 16.5, 16.8 | 0 | 5 |

First opening is at t = 19.72–20.00 in every run.

## Forecasts

| | Statement | p | Outcome |
|---|---|---|---|
| T1 | All 40 runs complete | 0.80 | true |
| T2 | `base` repeats (two fates, settled before opening) | 0.90 | true |
| T3 | `cue_weak` settles ≥ 0.5 later in ≥ 4 of 5 | 0.65 | **false** (2 of 5; earlier in 3) |
| T4 | `cue_none`: none late | 0.70 | true |
| T5 | `exchange_03` settles later in ≥ 4 of 5 | 0.70 | **false** (2 of 5) |
| T6 | `exchange_01`: two fates in ≤ 1 of 5 | 0.55 | **false** (5 of 5) |
| T7 | `slow_genes`: two fates in none | 0.70 | **false** (5 of 5) |
| T8 | `seal_gate` settles later in all 5 | 0.80 | **false** (3 of 5) |
| T9 | `seal_gate`: success in ≥ 3 of 5 | 0.25 | false, as the lower-probability side forecast |
| T10 | `leak`: success in ≥ 3 of 5 | 0.30 | false, as forecast |
| T12 | No arm succeeds in ≥ 4 of 5 | 0.60 | true |

My picture of what sets the timing was wrong in most particulars; the next section says how.

## What the runs show

- **The first-cleavage cue is not what times the split, and often not what decides it.** A hundredfold weaker cue and no cue at all give the same result as each other in every history. In 1313 and 1314 they also give the same 64 fates as the default cue; in 1315, 4 cells differ; in 1311 and 1312, 26–46 cells differ and the counts change. So in three of five histories cleavage asymmetries, not the cue, choose the fates.
- **Fates appear in a fixed window, not after a fixed amplification time.** Every arm has all cells undecided at t = 8. In the default model most cells are classed by t = 12. The slowest arms (`leak`, `exchange_01`) are classed by t = 16–20. This looks tied to the 32- to 64-cell period rather than to growth from a small seed.
- **Slowing the genes tenfold delays settling by only 7–13 time units**, and three of five histories settle at t ≈ 19, just before the opening. At the opening, 1311 and 1312 still have 50 and 24 undecided cells. All five end with two fates, which I did not expect.
- **Weaker exchange delays only when it is ten times weaker**, and by 2–5 units.
- **Leak before sealing keeps every cell undecided to t = 12** (not NANOG-high, as I expected), then the split completes by t ≈ 16.

## The seal-gate arm: an artefact that points at something

In 1311 and 1315 the `seal_gate` arm matches `base` through t = 24 (32:32, settled near t = 12) and then has 32 and 36 cells back in the undecided class at t = 30. The scorer counts that as "settled late" and so as success; it is not what the measure was meant to catch.

The likely cause, not checked because the seal variable is not stored in the run files: the seal measure drops when the growing cavity changes the outer ring of contacts, the gate then shuts off ligand exchange, and cells revert. If so, it shows that **settled fates here are held by continuing ligand exchange and are lost within a few time units when it stops**. That is a kind of plasticity the settling-time measure cannot see.

## What this means

- Settling time is the wrong lever. It can be pushed to the opening only by making everything slow, and "not yet settled" is not what embryos show; they show cells that still respond to a changed signal.
- The useful next measurement is direct: change the signal at and after the opening (exchange off, ligand raised or lowered for a time) and count which cells change and whether they return. The published inhibitor and ligand-addition time courses are the comparison.
- Bringing the cavity forward needs the cavity-body code to support cell division; it was dropped from this study for that reason.

## Limits

- Five histories, one step, one value per candidate; `slow_genes` at × 20 would probably pass the registered measure without being more plastic.
- The 90% settling measure treats a late return to undecided as late settling.
- The seal-drop explanation is unverified.
- Model time for the gene network is not calibrated to embryo time.
