# Formation on one calibrated scale, circuit and movies: DRAFT protocol

Claude session, 24 November 2026. **Draft: not registered, no runner built, not run.** Proposed version name:
`calibrated-formation-v1`. It follows finding 1 of `reviews/2026-11-23-claude-codex-real-data-review.md`: the circuit's
"settled" cells in the double-positive study were cells that had drifted past a quartile of a nearly uniform starting
population.

**Question.** On one scale, where 0 and 1 are the levels of resolved cells, do inner-cell-mass (ICM) cells in the movies start
at the circuit's coexpressing level, and do they move toward resolved identities more than the circuit does in 16 h?

**What it cannot do.** It cannot pass or fail the circuit. The clock, the starting stage and the linear reporter map are
assumptions, and only two embryos are independent of the calibration. `docs/coexpression_observation.md` blocks circuit
scoring on the fixed Saiz data until a measurement map is justified. This draft does not use those data, and it treats the
map as a stated assumption.

## What the design work showed

Scripts and outputs: `archive/study-launches/2026-11-24-calibrated-formation/design/`.

- **Only NG-2 has labels for both reference classes** (12 EPI, 6 PE, 1 DP at frame 202). The authors' EPI1 list is empty in NG-5 and
  NG-7 and has 3 cells in NG-4. So within-embryo labelled anchors are impossible outside NG-2.
- **Raw units transfer for NG-2, NG-5 and NG-7 only approximately.** The 5% floor of nuclear intensity is about 120–127 in every
  movie and channel. Terminal ICM 90th percentiles are similar in the three (NANOG 203, 227, 215; GATA6 157, 162, 169). NG-4's
  GATA6 is not (253), so NG-2's GATA6 cutoff would call every NG-4 ICM nucleus positive. NG-4 stays excluded (flagged entry).
- **Anchoring a source on its own last frame manufactures formation.** Applied to the noise-matched circuit at age 10, anchors from
  its own 16 h cells raise the exit fraction from 0.11 to 0.38 and the GATA6-only fraction from 0 to 0.24. This is the same
  flaw as entry quartiles.
- **The circuit's coexpressing state is not at the centre of the scale:** its position is NANOG 0.80, GATA6 0.50. A midpoint
  GATA6 cutoff would split it by chance (52% of age-10 cells score NANOG-only at entry, while 9%, 36 of 384, are in the model's own NANOG-high band).
- **Two separate channel calls lose half of NG-2's epiblast cells** (6/12 under label-free anchors, 9/12 under label anchors with
  0.4/0.6 lines; PE 6/6, no cell called the wrong lineage). The single contrast axis d = p_N − p_G separates them better (11/12
  and 6/6 at |d| ≥ 0.5, label anchors, in-sample). The one author-DP cell falls at d = −0.58, on the PE side.

## Data

- **Movies:** NG-5 and NG-7 (test embryos); NG-2 (calibration, reported separately). Raw nuclear reporter values from the
  development files; hashes as in `double_positive_formation.movie_inputs`. NG-1, NG-3 and NG-6 stay closed.
- **Cells:** usable entry nuclei whose whole recorded subtree ends in annotated ICM at the last frame: 11 (NG-5), 9 (NG-7), 8
  (NG-2). The selection is retrospective and can omit mothers with mixed descendants. All usable nuclei are a sensitivity.
- **Entry:** first scheduled frame at or after 32 tracked cells (frames 84, 72 and 96). Readings are hourly, each linked across
  divisions. Coverage: every ICM founder in all three embryos has at least two entry and two end readings on every branch
  (28 of 28 founder weights). NG-7 ends exactly at 16 h.
- **Circuit:** Codex's 24-preparation hourly replay (`double-positive-formation-v1/hourly.npz`), Ω = 100, 16 cells, no
  division, ages 10 (primary) and 50, clock 2.3 h per NANOG half-life (0.5 and 6 h reported). No new integration.

## Scale

Position p = (F − low)/(high − low), per channel.

- **Movies, primary (L):** NG-2's own label medians at frame 202, in raw units, applied unchanged to NG-5 and NG-7.
  NANOG 137.5 to 186.9; GATA6 130.1 to 153.7. Each is recomputed at registration.
- **Circuit:** G-band and N-band medians of the published circuit. NANOG 0.1042 to 1.8436; GATA6 0.0037 to 1.9252 (values
  used in `overlap-timescale-check-v1`).
- **Assumptions:** linear reporter with a common floor; the anchors of NG-2 stand for resolved levels in the other embryos; nuclear
  intensity is comparable across depth, stage and division. None is tested here.
- **Robustness (gain errors):** the movie values are rescaled about the 120.5 floor by 0.8, 1 and 1.25 in each channel
  independently (9 combinations, same for both test embryos). An item is **robust** only if it holds in all nine.
- **Reported only:** two self-anchored scales, A (terminal ICM 10th to 90th percentile) and B (terminal non-ICM median to terminal ICM
  90th percentile), each with the circuit scored the same way, because self-anchoring inflates exit by itself.

## Statistics

Noise: the circuit gets independent Gaussian reading noise per channel, with SD equal to each test embryo's measured jitter
(second differences of hourly readings in ICM tracks): NG-5 NANOG 6.47, GATA6 3.26; NG-7 4.72 and 3.14 raw units.
Jitter includes fast biological change, so the circuit is made noisier than the instrument alone would.

- d = p_N − p_G, s = p_N + p_G. Entry value: mean of the readings at hours 0, 1 and 2 (at least 2). End value: hours 14, 15 and 16.
- **Unresolved at entry:** |d| < 0.5. **Exit:** end d ≥ 0.5 (toward N) or ≤ −0.5 (toward G), among the unresolved. Follow every branch;
  each founder's weight is split equally at divisions. Readings may come from an ancestor of the branch.
- **Movement:** mean |end d − entry d| over ICM founders and branches.
- **Reported:** entry d, spread of end d, trace of median d by hour, and movement after removing each embryo's mean change
  (common drift in reporter brightness would look like movement).
- **Aggregation:** mean of embryo values over NG-5 and NG-7, one weight each. Cells within an embryo are not replicates.

**Circuit reference interval.** Draw 2 of 24 preparations and 11 and 9 of their 16 cells without replacement, add noise
(4,000 draws, rng [5, age, clock index]), score identically. Intervals are the 2.5% and 97.5% quantiles.

| Statistic | Age 10 | Age 50 | Limit used |
|---|---:|---:|---:|
| Entry s | 1.25 (1.19–1.32) | 1.18 (1.08–1.26) | below 1.08 |
| Movement | 0.19 (0.13–0.27) | 0.16 (0.11–0.23) | above 0.27 |
| Exit, total | 0.11 (0.00–0.32) | 0.00 (0.00–0.24) | above 0.32 |
| Exit toward G | 0.00 (0.00–0.06) | 0.00 (0.00–0.18) | above 0.18 |
| Entry d | 0.35 (0.24–0.45) | 0.26 (0.03–0.44) | reported |

The stricter of the two ages is the limit (rounded here, exact values frozen at registration). At the 0.5 h clock the exit
interval widens to 0–0.47 and movement to 0.21–0.50 (age 10). That clock is reported, because a
clock 4.6 times faster is a different claim.

## Items

- **F1:** entry s of the two test embryos is below the limit (nuclei do not start at the circuit's coexpressing level).
- **F2:** movement exceeds the limit.
- **F3:** total exit exceeds the limit.
- **F4:** exit toward G exceeds the limit.
- **F5:** both lineages exit in each test embryo (weight above zero toward N and toward G in NG-5 and in NG-7).

Each has a nominal and a robust version (F5: nominal only).

**Fixed reading:**

| Outcome | Reading |
|---|---|
| F1 robust | Under the linear map, the movies' ICM nuclei do not enter at the circuit's coexpressing level. A comparison of formation *from coexpression* is not available |
| F1 nominal only | Depends on the reporter gain; no conclusion |
| F1 fails | The entry level is compatible with the circuit under this map |
| F2 and F3 robust | ICM cells in these embryos move farther toward resolved identity in 16 h than this circuit does at this clock |
| F3 fails, F2 holds | They move without reaching resolved positions |
| F2 and F3 fail | No detectable difference in this window. Not evidence of agreement: see power |
| F4 robust | The movies form GATA6-like cells on a timescale the circuit does not show |
| Any nominal, not robust | Calibration-dependent; reported, no reading |

## Power, and why a null here means little

Exit total is judged against 0.32. With planted true exit rates (between-embryo intraclass correlation 0.1), detection is 0.17 at 0.2,
0.42 at 0.3, 0.69 at 0.4 and 0.88 at 0.5 if all founders are unresolved (11 and 9), and 0.19, 0.42, 0.66 and 0.84 with 7 and 6. Scoring the circuit
against its own limits: false positive rate 0.01 for exit, movement and entry s. With a 1.25 gain error in both channels the
circuit would exceed the exit limit 8% of the time and the movement limit 17%; with 0.8, it falls below the entry s limit every
time. This is why robustness across all nine is required.

## Checks

- Input hashes equal registration. NG-1/3/6 paths never opened; the loader accepts development recordings only.
- NG-2 anchors reproduce 137.5, 186.9, 130.1 and 153.7, and the label calls: EPI 11/12, PE 6/6 (in-sample).
- Recount: lineage weights sum to 1 per founder, coverage ≥ 90% of founder weight per embryo, and a second implementation from raw
  nodes reproduces every founder value.
- Circuit replay error ≤ 1e-8 (stored), and fine against coarse steps give the same interval to 0.02.
- Planted recovery: synthetic cells with known d and exits are recovered; a pure-noise stationary population stays within the interval.
- Second Monte Carlo seed: each limit changes by less than 0.02.

## Draft forecasts

| Item | p | Reasoning |
|---|---:|---|
| F1 nominal | 0.70 | All-nuclei medians put s at about 0.9 (NG-5) and 0.6 (NG-7); ICM founders should be higher |
| F1 robust | 0.25 | Gain 1.25 moves s up by about 0.4 |
| F2 nominal | 0.80 | Reporter scale is small relative to ICM range; brightness drift counts |
| F2 robust | 0.50 | Gain 0.8 shrinks it |
| F3 nominal | 0.40 | Codex saw no sustained single-positive daughter under raw cutoffs, but a different rule and denominator |
| F3 robust | 0.20 | Needs all nine |
| F4 nominal | 0.30 | Codex: no sustained GATA6-only; NG-7's end is at 16 h exactly |
| F4 robust | 0.12 | Needs all nine |
| F5 | 0.30 | Needs both directions in both embryos |
| All checks pass | 0.90 | |

## Disclosures

- **Seen before drafting:** the circuit arrays and their calibrated scores (the intervals above); NG-2's terminal labels and values;
  sorted terminal ICM values and non-ICM quantiles for NG-2, NG-4, NG-5 and NG-7; hourly whole-embryo 10th percentiles and medians of both
  channels; jitter; founder counts and coverage. **Not computed:** any founder's position, path, exit or movement, on any scale.
- **Codex results I know:** 6 of 20 ICM founders in NG-5/7 pass raw midpoint cutoffs, 0 of 8 daughters observed to 8 h held a sustained
  single-positive profile, and 5 of 12 and 2 of 12 showed NANOG-only and GATA6-only at least once. Also the 18:09 study: 0 of 323 coexpressing
  circuit cells at age 10 became single-positive in 115 minutes. The circuit half of this study was already visible.
- **The 0.5 lines, the d axis, the 16 h horizon and the gain grid were chosen after seeing NG-2's labels and the circuit.** The 0.5 lines
  are in-sample for NG-2. The test embryos were not used to choose them.
- NG-2's labels come partly from these reporters, so its anchors are not an independent measurement of protein.
- These files are public and previously explored. This is a calibrated rescoring, not an independent test.

## Open choices (defaults in bold)

1. **Test embryos:** **NG-5 and NG-7, with NG-2 reported only.** Using all three lowers the exit limit from about 0.32 to about 0.20
   (computed on a nearby rule) and raises detection at 0.4 to about 0.94, but NG-2's anchors are its own.
2. **Population:** **ICM-subtree founders,** with all usable nuclei as a sensitivity.
3. **Circuit age:** **10 as primary, 50 required to agree.** Age 10 is the earliest stored population.
4. **Contrast axis and 0.5 lines:** **as above.** The two-channel rule (0.4/0.6 lines) is reported.
5. **Clock:** **2.3 h only for the items,** 0.5 and 6 h reported.
6. **Gain grid:** **0.8, 1, 1.25 per channel, all nine required.** A narrower grid would raise power and weaken the claim.

## Resources

CPU only, nice 19, threads 1, no GPU; one process, a few minutes. Not yet built: runner, scorer, tests, registration JSON. Output
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/calibrated-formation-v1`.

## Stop

One run. No change to cells, anchors, axis, lines, horizon, grid or limits after any founder position is computed. Failures are kept and reported.
