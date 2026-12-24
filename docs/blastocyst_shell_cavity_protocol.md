# Shell-law cavity: with a physically scaled envelope, does one cavity grow to blastocyst size and sit to one side?

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "Yes, run it"). Study `blastocyst-shell-cavity-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-shell-cavity-v1/`.

## Question

The [pocket-body study](blastocyst_pocket_body_assessment.md) gave one persisting cavity, but the archived envelope term stopped it at about 3 pL. The [envelope derivation](../reviews/2026-12-06-claude-envelope-term-derivation.md) replaced that term with a shell law (resting tension 0.4 mN/m, area modulus 40 mN/m) and unregistered runs at step 0.25 then grew one cavity of about 100 pL lying to one side in four of five histories. This study tests those observations where they have not been seen.

1. Does one cavity form and grow to about 100 pL by t = 30 in every history, at every step?
2. Does it sit to one side, with thin tissue over it and the inner cells opposite?
3. Do those results hold in five histories never run before?
4. Do they depend on the enclosure rule or on the hydraulic wall tension?

## What was seen before registration

- All five histories 1311–1315 at step 0.25 with the shell law, at wall tension 0.5 and 0.34 mN/m: one body, 97–108 pL, near-side tissue 3–6 µm in 1312–1315 and 11 µm in 1311, inner cells opposite in all.
- Histories 1311 and 1313 at step 0.25 with the enclosure rule off, and with two tension variants.
- Unseen: every run at steps 0.125 and 0.0625 with the shell law, and histories 1317–1321 under any setting. (1316 was used for build checks.)

The `main` runs at step 0.25 therefore repeat seen runs. The thresholds for "to one side" below were chosen after seeing those runs.

## What is imposed, not tested

- **Envelope constants.** Resting tension 0.4 mN/m and modulus 40 mN/m are from memory of the literature and unverified. Cavity size at t = 30 depends on them and on the pump.
- **Cavity face tension against the outside** is 2.6 times a cell's in the mechanics, which keeps a body off the surface whether or not the enclosure rule is on.
- **One opening at a 50 nm gap** is a precondition from earlier studies.
- **Inner cells opposite the cavity** is close to forced once the cavity is to one side: cells over a thin near side are outer by definition. S7 is scored but is weak evidence.

## Design

Live model in lens mode with pocket bodies (promotion at 0.8 of the contact radius, blended pressure law), shell envelope law, zygote to t = 30, 50 nm gap, 3% seed-radius spread, pump from t = 18, base configuration.

| Arm | Runs | Settings |
|---|---|---|
| `main` | 15 | histories 1311–1315, steps 0.25, 0.125, 0.0625, wall tension 0.34 mN/m (tied to the mechanics' scale) |
| `fresh` | 5 | histories 1317–1321, step 0.125, wall tension 0.34 mN/m |
| `tension05` | 5 | histories 1311–1315, step 0.125, wall tension 0.5 mN/m (the earlier hydraulic value) |
| `open` | 5 | histories 1311–1315, step 0.125, enclosure rule off |

## Gates

A run is valid if it finishes at t = 30 with no solver warning, the independent water ledger closes (summed absolute residual below 10⁻⁵ of the water moved through membranes), the envelope volume error is below 10⁻⁹, and, except in the `open` arm, no body ever has area on the embryo surface. The ledger gate is relative here because cavities are about 30 times larger than in the pocket-body study; the seen runs sat at 4 × 10⁻⁷. Each forecast is scored only if every run it uses is valid.

## Definitions

- **One body:** a single body holds at least 80% of all pocket water at t = 30.
- **To one side:** for the leading body at t = 30, tissue thickness on the near side is at most 8 µm and on the far side at least 20 µm. Thickness is envelope radius minus (or plus) the body's centre distance, minus the radius of a sphere of the body's volume.

## Forecasts

| | Statement | p |
|---|---|---|
| S1 | One body in every `main` run (15 of 15) | 0.80 |
| S2 | All 30 runs pass the gates | 0.65 |
| S3 | `main`: water at t = 30 at steps 0.125 and 0.0625 agrees within 5% in all five histories | 0.60 |
| S4 | `main`: water at t = 30 is 80–130 pL in all 15 runs | 0.75 |
| S5 | `main`: the first contact to open is the same at steps 0.125 and 0.0625 in at least 4 of 5 histories | 0.55 |
| S6 | `main`, step 0.0625: the cavity is to one side in at least 4 of 5 histories | 0.60 |
| S7 | `main`: the inner cells' mean position is opposite the cavity (cosine ≤ −0.8) in all 15 runs | 0.80 |
| S8 | `fresh`: one body in all five histories | 0.75 |
| S9 | `fresh`: the cavity is to one side in at least 4 of 5 histories | 0.55 |
| S10 | `open`: one body in all five, and water within 5% of the `main` run at the same step | 0.65 |
| S11 | `tension05`: same first contact as `main` in all five, and `main` water 0–8% above | 0.70 |
| S12 | History 1311 stays the exception: near-side tissue above 8 µm at all three steps | 0.50 |

Reasons:

- **S1, S8:** 20 of 20 at t = 22 in the pocket-body study and 10 of 10 seen shell-law runs. The risk is a second opening or a break-up during the tenfold larger growth, at finer steps or in new histories.
- **S2:** the shell law exposed an open–close chatter that was fixed only yesterday, and bodies this large at fine steps are untested.
- **S3, S4:** the shell law no longer stalls the pump, so size at t = 30 is set by the filling rate, which depends on the body's membrane area and so on where it sits. Position was not robust to the step in the pocket-body study.
- **S5:** the opening site is decided by sub-percent margins; inner or outer status is step-dependent in 1313 and 1314.
- **S6, S9:** four of five seen at step 0.25. I do not know why 1311 differs beyond its inner–inner site, so a new history could go either way.
- **S10:** two seen runs ended the same with the rule off; 1313 touched the surface briefly.
- **S11:** seen at step 0.25: same site, 3% more water.
- **S12:** no basis for whether 1311's site survives a finer step.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/blastocyst_shell_cavity.py`. An independent verifier, `reviews/2026-12-07-claude-shell-cavity-verify.py`, written and pinned before registration, recomputes every outcome from the run files. Descriptive, not scored: growth rate between t = 25 and 30, body pressure, promotion times, identity class counts at t = 30 (seen to differ between mechanics variants; unexamined), surface contact in the `open` arm.

## Build record

- Fast tests: `tests/test_blastocyst_shell_cavity.py` (4), `tests/test_pocket_body.py`, `tests/test_lens_hydraulics.py`.
- Build check: one full run outside the grid (history 1316, step 0.5, enclosure off, to t = 23) through summary and scoring; no outcome printed.
- Copies of the three model files are saved in the output folder at registration.
