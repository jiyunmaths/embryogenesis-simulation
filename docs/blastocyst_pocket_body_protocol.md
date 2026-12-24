# Pocket body: does a pocket represented as its own body give one persisting enclosed cavity?

Claude session, 6 December 2026. Drafted, built, registered and run in one go (user: "Yes, run it"). Study `blastocyst-pocket-body-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pocket-body-v1/`.

## Question

In the [live lens study](blastocyst_live_lens_nucleation_assessment.md) a pocket was a volume on one cell contact. History 1312 `sealed` broke up when that contact vanished, and the study could not measure whether pockets outgrow their contact. The pocket body ([design](pocket_body_design_DRAFT.md), `embryo/pocket_body.py`) promotes a pocket to an extra compartment of the geometry once its radius reaches 0.8 of its contact's radius, or when its contact is lost.

1. Does one cavity form and persist to t = 22 in every history?
2. Do pockets outgrow their contact, and how?
3. Is the result stable to the step and to the body's pressure law?
4. Where does the cavity sit?

## What is imposed, not tested

- **Enclosure.** A body is not allowed on the embryo surface (it is moved inward). A cavity that stays inside is therefore not a result.
- **Final size.** The archived envelope term sets the pressure at which filling stops. Cavity size at t = 22 is not a prediction.
- **One opening at 50 nm.** Established earlier; here it is a precondition.
- Development runs at step 0.25 on histories 1312 and 1314 were seen before registration (one body in each; listed in the design draft). Histories 1311, 1313 and 1315 with bodies, and every run at steps 0.125 and 0.0625, are unseen.

## Design

Live model in lens mode, zygote to t = 22, 50 nm gap, 3% seed-radius spread, pump from t = 18. Histories 1311–1315.

| Arm | Runs | Settings |
|---|---|---|
| `body` | 20 | configurations `base` and `sealed` (outer–outer barrier × 2), steps 0.125 and 0.0625, blended pressure law |
| `lenslaw` | 5 | `sealed`, step 0.125, bodies with the old lens pressure law |
| `nobody` | 10 | `base` and `sealed`, step 0.125, no bodies (the lens model, rerun on the current code for comparison; descriptive) |

## Gates

A run is valid if it finishes at t = 22 with no solver warning, the independent water ledger closes (summed absolute residual below 10⁻⁴ pL), the envelope volume error is below 10⁻⁹, and no body ever has area on the embryo surface. Each forecast is scored only if every run it uses is valid.

## Forecasts

"One body" means a single body holds at least 80% of all pocket water at t = 22.

| | Statement | p |
|---|---|---|
| B1 | One body in every `body` run (20 of 20) | 0.65 |
| B2 | One body in 1312 `sealed` at both steps (the case that broke up) | 0.85 |
| B3 | A pocket is promoted before t = 22 in every `body` run (pockets outgrow their contact) | 0.90 |
| B4 | Every promotion is by size; none by contact loss | 0.70 |
| B5 | No `body` run has a second promotion, a merge, a closure or a failed promotion | 0.70 |
| B6 | Final water at steps 0.125 and 0.0625 agrees within 3% in all ten cases | 0.70 |
| B7 | The first contact to open is the same at both steps in at least 8 of 10 cases | 0.50 |
| B8 | `sealed`, step 0.125: final water under the blended and lens laws agrees within 5% in all five histories | 0.80 |
| B9 | In every `body` run the leading body at t = 22 touches at least one inner and one outer cell | 0.70 |
| B10 | In every `body` run the leading body's centre lies at 0.4–0.7 of the envelope radius | 0.60 |
| B11 | All 35 runs pass the gates | 0.80 |

Reasons:

- **B1, B2:** the 1312 `sealed` case held as one body at step 0.25. The risk is a second opening after promotion at a finer step or in an unseen history.
- **B3, B4:** in development runs promotion by size came at 0.4 pL, well before the contact was lost; even with a very large size threshold the shrinking contact triggered size promotion first.
- **B5:** nothing in the 50 nm development runs produced a second body.
- **B6, B8:** the envelope term fixes the end pressure, so final water should be insensitive (3% between laws at step 0.25).
- **B7:** in the lens study the first contact agreed between steps in 4 of 5 histories with a 3% spread; identity and inner or outer status are now known to be step-dependent in 1313–1315. I have no strong basis.
- **B9, B10:** opening sites sat at a median radius of 0.6 in static networks, and the two development bodies were at 0.47 and 0.53 touching both kinds of cell.
- **B11:** bodies near the surface produced rejected steps before the inward-move fix; the fix is new.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/blastocyst_pocket_body.py`. An independent verifier, written before outcomes are read, recomputes every outcome from the run files. Descriptive, not scored: promotion times and volumes, number of cells touched, the body's pressure and roundness over time, and the `nobody` arm's count of single-pocket runs.

## Build record

Filled in at registration: see the end of this file.

- Fast tests: `tests/test_blastocyst_pocket_body.py` (4), `tests/test_pocket_body.py`, `tests/test_lens_hydraulics.py`, `tests/test_live_cavity.py`: all pass.
- Build check: one full run outside the grid (history 1316, step 0.5, to t = 21.5) through summary and scoring; no outcome printed. Whether it promoted a body was not inspected; the promotion, contact-loss and merge paths were exercised in the development runs listed in the design draft.
- Verifier `reviews/2026-12-06-claude-pocket-body-verify.py` written before registration.
- Copies of the three model files are saved in the output folder at registration.
