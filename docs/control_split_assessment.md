# Control split (`control-split-v1`): assessment

Registered 9 Dec 2026 07:12 EST, finished about 07:46 EST. Qualified: 50 of 50 runs complete. Independent
verifier matches `summary.json`. Forecasts: 7 of 10 on the right side, Brier 0.169. Forecasts were informed by
a declared one-history pilot and are not blind.
Protocol `docs/control_split_protocol.md`; runner `benchmarks/control_split.py`; verifier
`reviews/2026-12-09-claude-control-split-verify.py`.

Couplings on in every run: moving cells, lens-law water, cavity as a pocket body with the shell envelope,
cavity ligand compartment without decay, w15 commitment. Energy gradient on the GTX 1080 Ti (declared).

## Result

The model's even split is a plateau, not a tuned value. NANOG-high stays at 32 of 64 for sensing gains from
1.0 to 1.15 and for changed ligand exchange or cue, because whole founder clones take one fate. Outside the
plateau the split moves smoothly with gain, by cells changing fate inside clones. At gain 1.30 it is 0.42–0.44
in all five histories, which is where embryo controls sit (0.41 mean, 0.43 pooled).

| Variant | NANOG-high of 64 by history (1311–1315) | Mean fraction | Founders with one fate (of 4) | Fates settled at t |
|---|---|---|---|---|
| gain 0.70 | 64, 64, 64, 64, 64 | 1.000 | 4, 4, 4, 4, 4 | 21.5–23.3 |
| gain 0.85 | 43, 38, 34, 40, 40 | 0.609 | 1, 3, 3, 3, 3 | 17.5–25.4 |
| gain 0.925 | 34, 36, 32, 35, 32 | 0.528 | 0, 2, 4, 3, 4 | 11.9–19.0 |
| base (1.00) | 32, 32, 30, 32, 32 | 0.494 | 4, 4, 3, 4, 4 | 9.9–16.4 |
| gain 1.075 | 32, 32, 32, 32, 29 | 0.491 | 4, 4, 4, 4, 3 | 8.8–17.0 |
| gain 1.15 | 32, 32, 32, 32, 32 | 0.500 | 4, 4, 4, 4, 4 | 8.1–12.3 |
| gain 1.30 | 27, 28, 28, 28, 27 | 0.431 | 2, 3, 3, 2, 2 | 16.9–23.5 |
| gain 1.50 | 23, 16, 16, 24, 22 | 0.316 | 2, 4, 4, 2, 3 | 9.0–22.4 |
| exchange × 3 | 32, 32, 32, 32, 32 | 0.500 | 4, 4, 4, 4, 2 | 9.1–20.8 |
| cue 0 | 32, 32, 32, 32, 32 | 0.500 | 4, 4, 4, 4, 4 | 10.3–15.5 |

## What the numbers show

1. **The 32 : 32 split is clonal.** In the plateau, each 4-cell founder's 16 descendants share a fate in almost
   every run. The split is exactly one half because two founders go each way, not because ligand balance
   regulates it. Embryos are regulative, so this is a structural mismatch even where the number agrees.
2. **The plateau is wide on the high-gain side and narrow on the low side.** Gain 1.15 changes nothing; gain
   0.925 already adds 2–4 NANOG cells in three histories and mixes fates inside founders.
3. **Outside the plateau the split is graded, not stepped.** Counts such as 27, 28, 34, 38 and 43 are not
   multiples of 8 (C9 false: 57% of runs, forecast needed 80%). The pilot's step from 32 to 24 at gain 1.15 was
   a feature of the coarse step and one history; at the production step gain 1.15 stays at 32 in all five
   (C5 false).
4. **Gain 1.30 gives the embryo-like split with little spread.** 27–28 NANOG-high cells in every history, with
   founders no longer pure. Its fates also settle late, at t = 16.9–23.5, against 9.9–16.4 at base; the cavity
   opens near t = 20. This timing shift is post hoc and was not a forecast.
5. **Ligand exchange and the cue do not move the split.** Both leave 32 in every history; they change which
   founders go which way.
6. **Below gain 0.85 the tissue loses GATA6 entirely.** At 0.70 all cells are NANOG-high in every history,
   after staying undecided until t = 21.5–23.3.
7. **The GPU runs reproduce the CPU runs.** End labels of the base variant equal the commitment-graded-v1 w15
   controls cell by cell in all five histories (C2).
8. **Inner cells.** At base, 27 of 63 inner cells over the five histories are NANOG-high (0.43); at gain 1.30,
   26 of 63 (0.41). Counts are 10–15 inner cells per run, too few to separate variants.

## Forecasts

| | Statement | Probability | Outcome |
|---|---|---|---|
| C1 | All 50 runs complete | 0.85 | true |
| C2 | base equals the CPU runs cell by cell in all five histories | 0.85 | true |
| C3 | Fraction does not rise with gain | 0.60 | true (g115 0.500 against g1075 0.491 is inside the 0.01 tolerance) |
| C4 | Exchange × 3 and cue 0 within 0.05 of base | 0.70 | true (0.500, 0.500 against 0.494) |
| C5 | Gain 1.15 fraction in 0.33–0.45 | 0.50 | false (0.500) |
| C6 | Some gain gives 0.38–0.48 with every history in 0.30–0.55 | 0.45 | true (gain 1.30) |
| C7 | Gain 0.70 all NANOG in at least four histories | 0.65 | true (five) |
| C8 | No undecided cell at t = 34.5 | 0.70 | true |
| C9 | NANOG-high count a multiple of 8 in at least 80% of runs with gain ≥ 0.85 | 0.45 | false (20 of 35) |
| C10 | Gain 1.50 at least 0.05 below gain 1.15 | 0.35 | true (0.316 against 0.500) |

## Limits

- No treated arm: this study does not say whether gain 1.30 keeps the graded stage response. Even if run, the
  four calibration litters could not rank it against w15 (noise floor about 7 points; see
  `reviews/2026-12-09-claude-benchmark-noise-floor.md`).
- The gain is a uniform sensitivity factor with no claimed biological route. Choosing 1.30 because it matches
  0.43 would be a fit to one number.
- The model scores all 64 cells; embryos are scored on ICM cells. No run has undecided cells at the end,
  whereas embryo controls keep about 4–9%.
- Division stops at 64 cells. Five histories per variant.
