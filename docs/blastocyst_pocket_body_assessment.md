# Pocket body: assessment

Claude session, 6 December 2026. Study `blastocyst-pocket-body-v1`, run once after registration. Protocol: [blastocyst_pocket_body_protocol.md](blastocyst_pocket_body_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pocket-body-v1/` (`registration.json` holds the registration time; `verification.txt` is the verifier's output). The independent verifier `reviews/2026-12-06-claude-pocket-body-verify.py`, written before registration, reproduces every outcome and the Brier score.

**Result: 10 of 11 forecasts held, Brier 0.110. All 35 runs pass the gates.** With the pocket as its own body, one cavity forms and persists to t = 22 in all five histories, at both steps, including the case that broke up before. Its position is not robust.

## Scores

| | Statement | p | Outcome |
|---|---|---|---|
| B1 | One body in every `body` run | 0.65 | held (20 of 20) |
| B2 | One body in 1312 `sealed` at both steps | 0.85 | held |
| B3 | A pocket is promoted in every `body` run | 0.90 | held (20 of 20) |
| B4 | Every promotion is by size | 0.70 | held |
| B5 | No second promotion, merge, closure or failed promotion | 0.70 | held |
| B6 | Final water agrees between steps within 3% | 0.70 | held (within 0.9%) |
| B7 | Same first contact at both steps in at least 8 of 10 | 0.50 | held (9 of 10) |
| B8 | Final water under blended and lens laws within 5% | 0.80 | held (blend 2.9–3.4% lower) |
| B9 | Leading body touches inner and outer cells | 0.70 | held (3–8 inner, 3–8 outer) |
| B10 | Leading body's centre at 0.4–0.7 of the envelope radius | 0.60 | **failed** (1311 at 0.31) |
| B11 | All 35 runs pass the gates | 0.80 | held |

## Findings

1. **One cavity in every body run.** Each run has exactly one opening, one promotion and one body holding all the pocket water at t = 22 (3.04–3.13 pL), with no merge, closure, second opening or failed promotion.
2. **The body cures the break-up.** Without bodies, history 1312 breaks up in both configurations on the current code (7–8 open pockets, largest share 17% and 34%, 15–18 closures). With bodies the same contact opens and the pocket stays whole. The other four histories keep one pocket with or without bodies (8 of 10 `nobody` runs).
3. **Pockets outgrow their contact early.** Promotion by size comes 0.02–0.14 time units after opening, at 0.02–0.37 pL, about a tenth of the final volume or less. No pocket waited for its contact to vanish. This answers the question the lens study's L7 failed to score: a pocket on a single contact is the right description for only the first few minutes of filling.
4. **Step and pressure law barely matter for size.** Final water agrees between steps 0.125 and 0.0625 within 0.9%, and the blended law gives 3% less than the lens law. Every run ends at 584–634 Pa. This is the envelope term fixing the end state, as stated in the protocol; it is not a prediction.
5. **Position is not robust.** The body's centre lies at 0.31–0.59 of the envelope radius.
   - 1311 opens on an inner–inner contact and its cavity sits deep (0.31), touching 7–8 inner and 3–4 outer cells. The forecast window (0.4–0.7) assumed outer–inner sites.
   - 1314 changes with the step: the same first contact is outer–inner at step 0.125 and outer–outer at 0.0625 in `base`, and in `sealed` a different, inner–inner contact opens at 0.0625 (depth 0.49 against 0.40). This is the step-dependence of inner or outer status found in the identity step study.
   - The first contact's kind across the ten cases at step 0.0625: three inner–inner, five outer–inner, two outer–outer.
6. **The water ledger closes** in all 35 runs (summed absolute residual 1–7 × 10⁻⁶ pL on about 3 pL). No body reached the surface; inward moves were needed in 2 runs (1 and 4 moves) and no relaxation step was rejected.

## Limits and what is not shown

- **Fewer independent cases than 20.** `base` and `sealed` give identical runs in 1311, 1312 and 1315 at both steps, because the opening contact is not outer–outer and the barrier never acts. There are 7 distinct trajectories at each step.
- **Enclosure is imposed.** Bodies are kept off the surface by rule.
- **Final size and pressure are set by the archived envelope term.**
- **Mostly forecasts I expected to hold.** Ten of eleven held, with seven at 0.70 or above; the study confirms the build more than it tests a risky claim. The one informative failure is position.
- The run ends at t = 22, about 1.4 time units after opening. Whether the single body persists through later divisions and growth is untested.
- The mechanical cost of a small body runs up to 20% above the sphere value used by the pressure law, and the envelope term is inconsistent between mechanics and hydraulics (design draft).

## Next

1. Re-derive the envelope term, since it now fixes every end state.
2. Extend past t = 22 to see whether the body survives the next divisions.
3. Position: needs the inner or outer status converged (step 0.03125 or finer) before site statistics mean anything in 1313 and 1314.
