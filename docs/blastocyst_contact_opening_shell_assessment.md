# Contact opening and a pressure limit on the 64-cell power network: assessment

Claude session, 2 December 2026, 23:25 EST. Study `blastocyst-contact-opening-shell-v1`.

- **Protocol:** `docs/blastocyst_contact_opening_shell_protocol.md` (sha `b4502d74…`), registered 22:50 with 13 pinned inputs.
- **Runner:** `benchmarks/blastocyst_contact_opening_shell.py` (sha `ca3a223a…`).
- **Outputs:** `output/benchmarks/blastocyst-contact-opening-shell-v1/` (`summary.json`, `arm_a.json`, `arm_b.json`, `reduction_gate.json`).
- **Run:** once, 22:52–23:24, CPU only, 5 workers (another session was using 7 cores), 33 minutes. Nothing was rerun or changed after launch.

## Result in brief

- **With the measured opening exponent, no cavity forms.** In the primary condition every pocket keeps an equal share of the water for 720 time units, 20 times the published horizon.
- **One condition produces a dominant pocket, and it was not the one I called the best case.** A cubic opening law with a 16-fold water limit gives a pocket holding 92% of the water in 6 of 7 histories. It takes 372–556 time units, 10–15 times the published horizon.
- **That dominant pocket is not a single cavity.** All of the other 320 or so pockets stay open, each at about 1.25 times its starting volume.
- **The water limit matters as much as the opening law.** The same cubic law with a 64-fold limit reaches only 30–45% by the end. A lower limit stalls the losers' pumps sooner. This reading is post hoc.
- **The winner is the largest starting pocket.** In the noise ensemble it was among the three largest starting volumes in 111 of 112 runs.
- **Forecasts:** 5 of 7 scored forecasts held, Brier 0.139. Two (G8, G9) are void because the ensemble condition never reached dominance.

## Qualification

| Check | Outcome |
|---|---|
| Reduction gate (opening and stall off, published v3 result) | 7/7 histories: same winner, share difference ≤ 9.3e-7 |
| Arm A, 70 rows: water budget, clock agreement, same winner | 70/70 qualified |
| Independent LSODA clock on h1307, 10 rows | 10/10 |
| Arm B, 224 rows | 224/224 qualified |
| Coarse and fine clocks agree on whether dominance occurred | 70/70 |
| Construction check: water never exceeds the limit | 70/70 |
| Construction check: water reaches 0.75 of the limit (limits 4 and 16) | 49/49 |

## Arm A: the ten conditions

Values at T = 720 over the seven histories, with the registered +1% contact-area seed. "Port" is the winner's port conductance relative to the published value.

| | Exponent | Slit | Water limit | Histories dominant | Largest share | Total water | Winner's port |
|---|---:|---|---:|---:|---:|---:|---:|
| A0 control | none | wide | 16 | 0 | 0.003 | 14.5 | 2.2e-6 |
| A1 primary | 2.11 | wide | 16 | 0 | 0.003–0.004 | 14.5 | 7.7e-4 |
| A2 | 2.11 | wide | 64 | 0 | 0.041–0.091 | 59.8 | 1 (capped) |
| A3 | 3 | wide | 16 | 6 | 0.917 (0.679 in h1302) | 15.1 | 1 (capped) |
| A4 "best case" | 3 | wide | 64 | 0 | 0.298–0.445 | 54–55 | 1 (capped) |
| A5 | 0.70 | wide | 16 | 0 | 0.003 | 14.5 | 1.4e-5 |
| A6 | 2.11 | narrow | 16 | 0 | 0.003 | 14.5 | 1.5e-4 |
| A7 | 2.11 | wide | 4 | 0 | 0.003 | 3.5 | 3.6e-5 |
| A8 two-way pump | 2.11 | wide | 16 | 0 | 0.003–0.004 | 14.5 | 7.7e-4 |
| A9 backbone at slit scale | 3 | wide | 64 | 0 | 0.060–0.084 | 59.4 | 1 (capped) |

- **Nothing happens within the published horizon.** At T = 36 the largest share is 0.003 in all 70 rows.
- **A3 dominance times** are 372, 373, 374, 375, 481 and 556. History 1302 is at 0.68 and still rising at T = 720.
- **A3 ends at the same share (0.917) in all six.** The other pockets drain through ports that close as they empty, so they all approach the same slowly falling volume. The 80% rule is met, but no pocket falls below 0.05 of the reference volume in any condition.
- **A2 and A4 are still moving at T = 720.** A4 rises from 0.21–0.35 at T = 360 to 0.30–0.45. A2 rises from 0.003 to 0.04–0.09. Their fate beyond the horizon is not known.
- **A9 separates without transport.** With the backbone closed, the largest pocket still reaches 6–8%, about 20 times an equal share. The only route is the pump: a larger pocket has lower pressure and keeps pumping after the others stall. This reading is post hoc.
- **The two-way pump does nothing in 720 units**, as I estimated.

## Arm B: noise ensembles

16 noise draws per history.

| Condition | Runs reaching dominance | Largest share | Distinct largest pockets of 16 | Largest pocket in top 3 starting volumes |
|---|---:|---:|---:|---:|
| A4 | 0/112 | 0.27–0.65 (medians 0.34–0.41) | 14–16 | 111/112 |
| A8 | 0/112 | 0.003–0.004 | 15–16 | 112/112 |

- **Starting size decides more strongly than before.** At the published conductance without opening, the winner was among the top three in 47–69% of runs. With opening it is essentially always.
- **The site is still arbitrary.** Nearly every draw gives a different largest pocket.
- **The depth bias is weaker and mixed.** The median eccentricity of the largest pocket in A4 is 0.59–0.77 against 0.69–0.70 for all contacts. It is lower by at least 0.05 in four histories and higher in one. G9 is void, so this is descriptive.
- **Under the area seed the largest pocket is peripheral** (eccentricity 0.73–0.85 in A3), because the seed favours the largest contact, which is an exposed one. That resembles the November onset positions (0.68–0.75), but it reflects the seed and not a preference of the model.

## Forecast scoring

| | Forecast | p | Outcome |
|---|---|---:|---|
| G1 | A0: no dominance, largest share below 2% | 0.90 | Held |
| G2 | A1: at most 1/7 dominant | 0.85 | Held (0/7) |
| G3 | A2, A3, A5, A6, A7: at most 1/7 dominant in each | 0.65 | Failed (A3: 6/7) |
| G4 | A4: at least 4/7 dominant | 0.45 | Failed (0/7) |
| G5 | A4: at least 20 pockets remain open in at least 5/7 | 0.55 | Held (all pockets remain, 7/7) |
| G6 | A8: at most 1/7 dominant | 0.70 | Held (0/7) |
| G7 | A9: no dominance | 0.85 | Held |
| G8 | A4 ensemble: median distinct winners at least 8 | 0.75 | Void (no seed reached dominance). Descriptively 15. |
| G9 | A4 ensemble: winners at least 0.05 more central in at least 5/7 | 0.60 | Void. Descriptively 4/7. |

Brier score over the seven scored forecasts: 0.139. The misses stand as registered.

**What I got wrong.** I ranked conditions by port conductance at the plateau, so I expected the 64-fold limit to help and the 16-fold limit to fail. The order is the reverse. I missed that a lower limit stalls the losing pockets' pumps earlier, and that this, not conductance alone, lets one pocket pull ahead. G5 held, but for a broader reason than I gave: pockets are trapped in every condition, not only in A4.

## What this means for the shape objective

- **At the measured conductance and the measured opening exponent, the model still has no route to a cavity.** Raising the exponent to 3 is needed, and no measurement in the project supports that value. The one direct measurement gives 2.11.
- **Even the successful condition is slow and incomplete.** It needs 10–15 times the published horizon and leaves every other pocket open. Closing the losers would need a mechanism the model lacks, such as contacts resealing below a volume threshold.
- **Pump stall is a selection mechanism in its own right.** A9 shows pockets separating with no transport at all. This is the first variant here in which a pocket's own inflow, not exchange between pockets, drives the inequality. That is the kind of rule the e2 overtaking event calls for, though here it favours the larger pocket and e2 showed the smaller one winning.
- **Position remains unexplained.** The largest starting pocket wins. The model adds no preference of its own beyond what the seed supplies.

## Limits

- The opening law is an assumed form with one measured exponent from a rigid slit. The stall pressure and water limits are not calibrated, and the network's water units do not map onto the envelope.
- A2 and A4 had not settled at T = 720.
- One envelope, seven histories that share it, uniform tension, noise in starting volumes only.
- The pump-selection reading, the A9 observation and the self-similar drainage explanation were not registered and are post hoc.
