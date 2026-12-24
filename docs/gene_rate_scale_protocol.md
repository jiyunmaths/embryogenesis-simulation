# gene-rate-scale-v1: protocol and pre-registration

Claude session, 19 December 2026. Registered before any outcome was computed.
Runner `benchmarks/gene_rate_scale_study.py`; verifier
`reviews/2026-12-19-claude-gene-rate-scale-verify.py`; tests
`tests/test_gene_rate_scale_study.py` and `tests/test_gene_rate_scale.py`.
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/gene-rate-scale-v1/`.

## The change, and why it is not tuning

Saiz et al. 2020 Appendix 1 non-dimensionalise the circuit with time in units of
1/delta_n, so **one model unit is the NANOG time constant**. NANOG's protein half-life
is **2.3 h**, measured by cycloheximide chase in mouse ES cells (Abranches, Bekman &
Henrique 2013, PLoS ONE 8(3):e59928, Fig 3A), giving 2.3/ln2 = 3.32 h per unit. The
model's cleavage schedule puts one unit at 1.6 h. So the circuit runs

    FACTOR = 1.6 / 3.32 = 0.4822

too fast relative to the division clock. `gene_rate_scale` multiplies the
intracellular N and G rates by that factor. It does **not** touch the clock, the
cleavage schedule, extracellular secretion/decay/uptake/exchange, or any
hours-calibrated window — the Saiz late-MEK windows stay at 20.0 h and 15.0 h.

The factor is arithmetic from one published measurement and one published
non-dimensionalisation. Nothing in it was chosen against any outcome of this project.
Desk work: `reviews/2026-12-19-claude-nanog-gata6-rates/result.md`.

**Not changed, and why:** `tau_g` stays at 0.1. No GATA6 protein half-life has been
measured in ES cells, XEN cells, primitive endoderm or embryos, so changing the
GATA6/NANOG ratio would be tuning with a citation attached. The commitment memory also
stays as frozen: it is calibrated in hours and the measurement says nothing about it.

## Arms and runs

| arm | `gene_rate_scale` | dose | runs |
|---|---|---|---|
| `base` | 1.0 (frozen) | — | 5 |
| `slow` | 0.4822 | — | 5 |
| `slow_gata6_half` | 0.4822 | `gata6_dose` 0.5 | 5 |

Histories 1501-1505, `dt` 0.0625, end t = 27, frozen configuration otherwise
(`coupled_lead_confirmation.CONFIG` + `MODEL`, gain 1.15 from t = 16). The dose arm
uses `half_dose.DoseCavity` unchanged. `base` is both the control and the regression
guard on the three files edited to add the option.

## Cheap prediction, made before the runs

Differential-mode escape eigenvalue at gain 1.15 falls from **+1.222** to **+0.589**
(exactly x FACTOR; the F column vanishes in that mode, so scaling the genes alone gives
the same eigenvalue as scaling all three rates). The **dose cliff does not move**: it
sits at gain x dose = 0.6941 at every factor, so the dose calibration is untouched.
Stage duration scales as 1/lambda, so the resolving phase should stretch by **2.07x**.

This does not decide the 3D outcome: in 3D the fates are also shaped by division
dilution, commitment memory, the cavity and the actual exposure history, and the grid
overstated the dose response about threefold in `erk-spread-v1`. The retrodiction of
`fate-timing-screen-v1`'s `slow_genes` arm (predicted 2.11x, measured medians
12.00 -> 19.30) supports the scaling but shares its one assumption.

**Power.** Each history has roughly 38-46 ICM cells at 64 cells, so a per-history share
carries a standard error near 7-8 points and the five-history arms separate a shift of
about 10 points or more. A "4 of 5" outcome is weak evidence on its own (p = 0.19 under
a coin) and is read as such below.

## Readings

- `settle`: the later of the two half-times — the first time from 32 cells at which the
  ICM share of NANOG-high, and of GATA6-high, each reaches half its final value
  (`half_dose.half_time`).
- `shares64`: EPI / PrE / unresolved percentages of ICM cells on the last row with
  64-89 cells. Open Saiz table for that stage: **17.0 / 35.0 / 47.9**.
- cavity water (pL) and the cavity-to-centre cosine; `first_open`.
- the end-state per-cell label map.

## Forecasts

| | statement | p |
|---|---|---|
| G1 | All 15 runs complete and clean | 0.80 |
| G2 | `base` settling times lie inside the archived frozen-control range (regression guard) | 0.90 |
| G3 | `slow` settles later than `base` in >= 4 of 5 histories | 0.85 |
| G4 | median(`slow` settle) - median(`base` settle) >= 4.0 units | 0.70 |
| G5 | `slow` ends with both fates present in all 5 | 0.85 |
| G6 | `slow` PrE share at 64-89 cells is closer to 35.0 than `base` in >= 3 of 5 | 0.45 |
| G7 | Cavity water in 335-525 pL in all 5 `slow` runs | 0.80 |
| G8 | Cavity cosine <= -0.9 in all 5 `slow` runs | 0.85 |
| G9 | `slow_gata6_half` keeps GATA6-high cells (kept >= 0.25) in >= 4 of 5 | 0.70 |
| G10 | Unresolved ICM share at 64-89 cells higher under `slow` than `base` in all 5 | 0.80 |
| G11 | No `slow` run settles at or after its first cavity opening | 0.55 |
| G12 | End-state fate map differs from `base` by >= 1 ICM cell in all 5 | 0.90 |

## Reading rule, fixed in advance

The change is **adopted** only if G2 holds (no regression), G5, G7 and G8 hold (nothing
calibrated is broken), and G3 holds (the predicted direction). G4 tests the predicted
size; failing G4 while passing G3 means the mechanism works but the scaling argument
is wrong, which is reported as such and not rescued. G9 failing means the one existing
untuned pass is lost, which blocks adoption whatever else holds.

G11 is deliberately close to even: the prediction puts `slow` settling at t ~ 19.3
against a first opening near t ~ 19.7, so this is a genuine coin-flip on the model, not
a safe forecast.

## Out of scope, and named as such

The Saiz stage-response benchmark (the late-MEK windows) is **not** run here. The
measured change leaves those windows at 20.0 h and 15.0 h by construction, but whether
the model still reproduces the stage response with slowed genes is an open empirical
question and needs that benchmark separately. Nothing here should be read as evidence
about it.
