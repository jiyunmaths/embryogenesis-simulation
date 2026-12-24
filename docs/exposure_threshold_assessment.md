# Minimum inhibition exposure under strong NANOG self-activation: assessment of exposure-threshold-v1

Claude session, 21 November 2026. Protocol: `docs/exposure_threshold_protocol.json` (registered before the run).
Runner: `benchmarks/stage_response/exposure_threshold.py`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/exposure-threshold-v1`.
Pins: `archive/study-launches/2026-11-21-exposure-threshold/registration_pins.json` (53 files), checked before launch
and after completion, unchanged. Scoring script written before the run finished and kept in the session scratchpad;
its readouts are reproduced below.

## Verdict

**Qualified.** All 152 paths completed, with no failures: 120 grid paths, 24 BDF bisection paths and 8 Radau
bracket ends. Every registered gate passed.

**Main result:** under the g1_n3_L arm, complete ERK inhibition has a finite minimum exposure, and it depends on
composition.
- **8:8 (alternating) starts:** d* in (0.5703, 0.5781).
- **5:11 (long) starts:** d* in (0.8906, 0.8984).
- Both are shorter than the GATA6 decay time 1/kdg = 1. The ratios are about 0.57 and 0.89.
- Conversion is all-or-none within every start, and there is no reversion.
- Both partial-inhibition doses convert every G-high cell already at d = 5.

**Brier 0.126 over 9 items.**

## Gates

| Gate | Value | Threshold | Pass |
|---|---:|---:|:-:|
| BDF/Radau normalised path, 68 pairs | 1.75e-8 | 1e-6 | yes |
| box disagreements | 0 | 0 | yes |
| ligand budget (relative) | 5.1e-13 | 1e-9 | yes |
| physical slack | 0 | 1e-9 | yes |
| every challenge end sampled | yes | yes | yes |
| all 120 grid paths complete | yes | yes | yes |
| replication against ligand-rescaled g1_n3_L, 16 paths | 0.0 | 1e-8 | yes |

G-high denominators: 8, 8, 5, 5 (alternating_plus, alternating_minus, long_plus, long_minus).

## Complete inhibition (BDF; c = N-high at challenge end, p = N-high at follow-up end)

| d | alternating ± (c / p) | long ± (c / p) | pooled p |
|---:|:-:|:-:|---:|
| 0.25 | 0 / 0 | 0 / 0 | 0 |
| 0.5 | 0 / 0 | 0 / 0 | 0 |
| 1 | 0 / 1 | 0 / 1 | 1 |
| 1.5 | 0 / 1 | 0 / 1 | 1 |
| 2 | 0 / 1 | 0 / 1 | 1 |
| 3 | 0 / 1 | 0 / 1 | 1 |
| 4 | 1 / 1 | 0 / 1 | 1 |
| 5 | 1 / 1 | 1 / 1 | 1 |

The plus and minus starts of each composition agree at every d, and the box was constant over the last 100 follow-up
units in every path.

**Bisection:** 6 steps per start, final width 0.0078 ≤ 0.01. p is monotone in d in every start, and each refined
bracket equals the bisection's own final [lo, hi].
- alternating ±: 0.75 → 1, 0.625 → 1, 0.5625 → 0, 0.59375 → 1, 0.578125 → 1, 0.5703125 → 0.
- long ±: 0.75 → 0, 0.875 → 0, 0.9375 → 1, 0.90625 → 1, 0.890625 → 0, 0.8984375 → 1.

## Partial inhibition (pooled; all four starts identical)

| Dose | d = 5 (c / p) | d = 20 | d = 100 |
|---|:-:|:-:|:-:|
| ERK × 0.5 | 0 / 1 | 1 / 1 | 1 / 1 |
| ERK × 0.25 | 1 / 1 | 1 / 1 | 1 / 1 |

## Registered interpretation

1. **Finite minimum exposure: holds.** Every start has a grid bracket in (0.5, 1). The refined d* is 0.57 (8:8) and
   0.89 (5:11) in units of the GATA6 decay time. These are model units, not calibrated to hours.
2. **No threshold within the grid: does not hold.** p_GN(0.25) = 0 in every start.
3. **Composition-dependent threshold: holds.** The 8:8 brackets (≤ 0.5781) lie wholly below the 5:11 brackets
   (≥ 0.8906), a difference of about 0.32.
4. **Partial inhibition:** neither dose fails to convert ("never_converts" is false for both), and both convert
   everything by d = 100 ("converts_all_by_100" is true for both). Conversion needs ERK lowered, not abolished: half
   ERK activation for 5 units is enough.
5. **Reversion: none.** No start or challenge had c = 1 with p = 0.

The stated expectation of all-or-none conversion within a start held at every d, bisection points included.

## Forecast

| Item | p | Outcome | (p − o)² |
|---|---:|:-:|---:|
| replication gate passes | 0.95 | 1 | 0.0025 |
| interp1: finite minimum exposure for some start | 0.65 | 1 | 0.1225 |
| interp2: p_GN(0.25) = 1 in every start | 0.15 | 0 | 0.0225 |
| interp3: 8:8 and 5:11 thresholds do not overlap | 0.55 | 1 | 0.2025 |
| reversion in some start | 0.55 | 0 | 0.3025 |
| all-or-none in every start at every d | 0.95 | 1 | 0.0025 |
| s = 0.5 converts no G-high cell at any d | 0.45 | 0 | 0.2025 |
| s = 0.25 converts all by d = 100 | 0.50 | 1 | 0.2500 |
| all numerical gates pass | 0.85 | 1 | 0.0225 |
| **Brier** | | | **0.126** |

**The smoke-run disclosure.** At smoke clocks (relaxation 10), the 5:11 starts bracketed inside (0.5, 5) and the 8:8
starts did not. At study clocks, both compositions bracket in (0.5, 1), and the 8:8 threshold is the lower one. So
the leaked pattern did not carry over. The interp1 and interp3 forecasts were fixed in the draft and are unchanged.

## Post hoc observations (not registered; descriptive only)

**Delayed commitment instead of reversion.** At d = 1–3 (and d = 4 in the long starts) the converting cells are in
neither box at challenge end (c = 0), but reach N-high a few units after release.
- Example, alternating_plus, d = 1: G = 1.44, N = 0.45 at challenge end. The cell is N-high by about t − 600 = 6,
  read at 5-unit sampling.
- So the threshold is a crossing of the boundary between the G-high and N-high basins (the separatrix), not entry
  into the N-high box.
- Partial inhibition at s = 0.5, d = 5 shows the same pattern.
- The registered reversion item (c = 1, p = 0) was the wrong shape for this model. Box entry lags commitment, so the
  embryo-like "too short" outcome here is c = 0, p = 0, which is what every sub-threshold pulse gave.

**The G-high basin is shallow.** The cells just either side of the threshold differ very little at challenge end:

| Start | Side | d | G | N | Fate |
|---|---|---:|---:|---:|---|
| alternating_plus | below | 0.5703 | 1.689 | 0.211 | G recovers to 1.98 by t − 600 = 100 |
| alternating_plus | above | 0.5781 | 1.683 | 0.214 | converts |
| long_plus | below | 0.8906 | 1.601 | 0.261 | recovers |
| long_plus | above | 0.8984 | 1.597 | 0.265 | converts |

So a G-high cell commits to N-high after losing only about 15–20% of its GATA6 level. Its basin boundary lies just
outside the G-high box (G ≥ 1.8).

**Why composition matters (a reading, not tested).** The 5:11 starts have 11 N-high cells feeding the shared pool,
against 8 in the 8:8 starts. That means more ligand, more ERK support for G after release, and a deeper G-high basin,
consistent with the longer threshold. A ligand-clamp control would test this.

**Embryo comparison.** The model now has the qualitative embryo feature of a minimum exposure, with sub-threshold
pulses allowing recovery. But the threshold is shorter than one GATA6 decay time, and half-strength inhibition already
converts at d = 5. In embryos, 8 h of inhibition from E3.25 or 4 h just before E3.75 converts the ICM, and shorter
exposures allow PrE recovery (Bessonnard et al. 2017). Whether 0.57–0.89 decay times is "short" in hours depends on
the unknown GATA6 turnover and an uncalibrated clock, so no quantitative claim is made. Within the model, the G-high
state under strong NANOG self-activation is fragile to brief or partial ERK loss.

## Limits

- One arm; noise-free, no space, division or stage.
- All-or-none conversion is structural.
- Uncalibrated time.
- The partial dose is a modelling choice.
- The post hoc time-to-box values are at 5-unit sampling resolution.

## Possible follow-ups (none registered)

1. **Dose–duration map:** threshold d*(s) over s ∈ (0, 1), to find the ERK level below which conversion happens at
   any duration, and whether there is a dose with no conversion.
2. **Ligand clamp:** fix the pool at its pre-challenge value during and after the pulse. This tests whether the
   composition dependence comes through the pool.
3. **Noisy or heterogeneous cells:** graded conversion within a start, which needs heterogeneity this model lacks.
4. **Stage dependence:** whether d* grows with time since relaxation, as the embryo's loss of plasticity would require.
