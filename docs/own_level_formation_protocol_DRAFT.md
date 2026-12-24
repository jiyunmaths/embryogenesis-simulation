# Per-embryo reference levels, both markers scored: DRAFT protocol

Claude session, 24 November 2026. **Superseded by registration: `own_level_formation_check_protocol.json`** (not run; `own_level_formation_check_build_notes.md`). Kept as the design record. Proposed version name:
`own-level-formation-check-v1`. It follows `docs/calibrated_formation_check_assessment.md`: NG-2's levels did not fit NG-5 and NG-7, and the
contrast axis counted cells with both markers high as exits. The earlier scale is not reused.

**Questions.**
- **Part A:** does an embryo's own last two hours contain cells of both resolved classes, so that it supplies its own reference levels?
- **Part B:** over the 16 h from entry, does each cell lose one marker, or do its markers rise?
- **Part C (only where A passes):** do founders start as coexpressing cells on their own embryo's levels?

**What it cannot do.** It does not pass or fail the circuit and gives no formation rate. Two embryos carry Part B. Nothing here is blind.

## Why not simply anchor each embryo on itself

- **Labels do not exist.** Only NG-2 has EPI and PE labels. Any per-embryo level has to come from a label-free rule.
- **An embryo may hold no resolved cells.** Part A therefore tests that first, and an embryo that fails supplies no levels.
- **Anchoring on the scored frame manufactures exits** (circuit 0.11 to 0.38 earlier). So exits are never scored on an embryo's own levels.
  Part B uses each cell's own entry value instead, and Part C scores entry only.

## What the design work showed

Scripts and outputs: `archive/study-launches/2026-11-24-fold-change-formation/design/`.

- **The label-free rule recovers NG-2's labels.** It puts 12 of 12 EPI cells and 6 of 6 PE cells on the right side at all three floors (the DP cell falls
  on the PE side). This is in-sample: NG-2 chose the approach.
- **NG-2's classes separate late.** Applied to single frames, the rule fails at 0 to 16 h after entry and passes at 20, 24 and 26 h. The
  16 h window used so far ends before NG-2's own cells separate. Early frames have only 8 to 13 cells, so a fail there is weak evidence. NG-7's movie ends at 16 h, so it may hold no resolved levels.
- **NG-2's founders do not enter as coexpressing cells.** On its own label levels their entry GATA6 position is at most 0.21 (median −0.11)
  and NANOG's median is 0.26. Over 16 h, 0.81 of eligible weight raises GATA6 only, 0 loses GATA6 only and 0.12 loses NANOG only
  (nominal settings). Eight founders, one embryo.
- **The circuit does the opposite.** At age 10 a median of 0.15 of eligible cells loses GATA6 only, and none raises both markers.

## Codex's study, read before this draft was finalised

Codex ran `docs/joint_marker_followup_protocol.md` at 20:37–20:38 while I was drafting. It keeps NG-2's scale and requires both markers (0.6/0.4).
No forecast below was changed after reading it.

- Both NG-5 cells that qualified at hour 16 lost the profile at hour 17, and NG-7's seven qualifying cells have no later readings.
- NG-4's three EPI-1 cells score both-high on NG-2's scale. That supports the claim that raw levels do not transfer between movies.
- It notes that NG-5 and NG-7 have no labelled reference populations, and I agree. **Part A's label-free rule does not fix this.** Its only labelled
  check is NG-2 in-sample. If A3 passes, the side of NG-4's three EPI-1 cells is reported as a small out-of-sample look.
- It does not ask whether an embryo's own cells separate, or use gain-free changes, so Parts A and B are not repeats.

## Data

- **Part A:** NG-4, NG-5 and NG-7 (scored), NG-2 (positive control, not scored). Terminal annotated ICM cells, mean of unflagged joint
  readings in the last 8 frames along each cell's unbranched track. Counts: NG-2 19, NG-4 23, NG-5 23, NG-7 21. NG-5 and NG-7 have
  only 2 scheduled readings per cell. NG-4's flagged frames (75–125) are outside its last two hours.
- **Part B:** NG-5 and NG-7 ICM-subtree founders (11 and 9), entry as before, entry = hours 0–2, end = hours 14–16, at least 2 readings each.
  The other usable founders (21 and 24) are a control for common brightness change. NG-2 is reported only.
- **Circuit:** the saved 24-preparation replay, ages 10 and 50, 2.3 h per half-life (0.5 and 6 h reported). No integration.
- NG-1, NG-3 and NG-6 stay closed.

## Measurement

x = F − floor, per embryo and channel. Floor = 5% quantile of that movie's unflagged nuclear values (NG-5 122.2, 125.2; NG-7 121.8, 124.8;
NANOG, GATA6), shifted by **−4, 0 and +4** raw units. Reading SE = jitter SD / √(readings), and values below one SE are set to one SE. A constant
gain per embryo and channel cancels in every statistic below. An offset or a gain that changes over time does not, hence the floor grid and the controls.

**Part A rule.** Split the cells in two by 2-means on standardised log x_N minus standardised log x_G. The embryo **supplies levels** if, at all three floors:
each group has at least 3 cells, the low/high ratio of group medians is at most 0.5 in both channels in opposite directions, and each gap is at
least 3 SE. Levels are the group medians.
- Ratio limits use 0.5 because NG-2's are 0.27 and 0.28 (0.31 and 0.36 at the worst floor).
- **Passing means separated opposite extremes, not discrete classes.** A graded anticorrelated continuum (rho −0.9, SD 0.6) passes 68–72% of the time,
  independent spreads (SD 0.5) 6–9%, uniform coexpression 0–0.3% and true classes (low = 0.25, 25–50% minority) 91–100%. True classes with low = 0.45 pass 51–58%.
- The circuit passes in 0% (age 10) and 15% (age 50) of preparations at the 2.3 h clock.

**Part B rule.** Per branch, fold = end/entry in each marker. Eligible: both entry values at least 3 SE above the floor (nominal weight 10.0 and 9.0;
9.0 and 9.0 at floor +4; 11.0 and 9.0 at −4). With factor f = **1.5 and 2**, up means fold ≥ f and down means fold ≤ 1/f.

| Class | NANOG | GATA6 | Reading |
|---|---|---|---|
| Co-rise | up | up | coexpression increases |
| Loss toward NANOG | not down | down | GATA6 lost |
| Loss toward GATA6 | down | not down | NANOG lost |
| GATA6-only rise | not up | up | GATA6 appears |

Weights, splits at divisions and the mean over the two embryos are as in the earlier run. **Circuit limits** (97.5% quantile, 2 preparations, 11 and 9 cells,
noise at each embryo's relative jitter, stricter age; design values, recomputed at registration):

| Class | f = 1.5 | f = 2 | Line used |
|---|---:|---:|---|
| Co-rise | 0.00 | 0.00 | above 0.25 (declared: the circuit never co-rises, so its limit is trivial) |
| Loss toward NANOG | 0.32 | 0.23 | above the circuit limit |
| Loss toward GATA6 | 0.24 | 0.17 | above the circuit limit |
| GATA6-only rise | 0.18 | 0.06 | above the larger of the limit and 0.25 |

**Nominal** = floor 0, f = 1.5. **Robust** = all six settings (3 floors × 2 factors). A shared gain change of 1.5 alone makes
0.25 of stationary cells look co-rising at f = 1.5 (97.5%: 0.45) and none at f = 2, which is why both factors are required.

**Part C rule.** For an embryo that passes A, position = (x − low)/(high − low) on its own levels. A founder enters coexpressing if both entry positions are at
least 0.25. Reported circuit values (entry level at least 0.25 of its high level): 0.85 at age 10 and 0.59 at age 50. This assumes constant gain from entry to the
last frames. NG-4 has no usable entry frame and cannot enter C.

## Items

- **A1, A2, A3:** NG-5, NG-7, NG-4 supplies levels.
- **B1:** co-rise above 0.25. **B2:** loss toward NANOG. **B3:** loss toward GATA6. **B4:** GATA6-only rise. Each nominal and robust.
- **B5 (nominal):** co-rise weight of ICM founders exceeds that of the other founders in both test embryos.
- **C1:** in every test embryo that passes A, less than 0.5 of founder weight enters coexpressing. Unavailable, and not scored, if none passes.

**Fixed reading:**

| Outcome | Reading |
|---|---|
| A fails in both test embryos | These movies contain no measurable resolved levels. They cannot show formation of resolved identities, whatever Part B finds |
| A passes in one or both | Those embryos supply levels. This is not proof of discrete types |
| B1 robust, B5 holds | Both markers rise in more cells than shared brightness explains. Rising coexpression is then a better explanation of the earlier ending than NG-2's levels being wrong for these embryos |
| B1 fails or B5 fails | Co-rise not established |
| B2 or B3 robust | Cells lose a marker more than this circuit does, in that direction |
| B4 robust | GATA6 appears where the circuit does not raise it |
| B2 and B3 fail | No detectable loss within 16 h. Not evidence against later loss |
| C1 holds | Those embryos' founders are not coexpressing at entry, so formation *from coexpression* is not observable there |
| C1 fails | At least half enter coexpressing in some passing embryo |
| Any nominal, not robust | Floor- or factor-dependent; reported, no reading |

## Power

Two embryos (10 and 9 eligible founders, intraclass correlation 0.1). Detection at true rates 0.2, 0.3, 0.4, 0.5: line 0.25 (B1, B4) 0.34, 0.64, 0.85,
0.95; B3 0.35, 0.64, 0.85, 0.95; B2 (line 0.32) 0.17, 0.41, 0.67, 0.86. These are nominal; robust detection is lower. A null means little.

## Checks

- Input hashes equal registration. NG-1, NG-3 and NG-6 are never opened. Founder counts 11 and 9, coverage at least 90%, weights sum to 1.
- NG-2 positive control: Part A passes at all floors, with EPI 12/12 and PE 6/6 on the right sides.
- Independent recount of every branch from the raw table; a second implementation of the Part A split, the fold classes and C.
- Planted recovery: known classes and levels are recovered; a stationary population exceeds no Part B line in more than 5% of draws. Part A false-pass
  rate for uniform coexpression at each embryo's noise at most 2%.
- Circuit replay error at most 1e-8; limits stable to 0.02 (coarse step and a second seed).

## Draft forecasts

| Item | p | Reasoning |
|---|---:|---|
| A1 NG-5 | 0.06 | Nearly every terminal ICM cell has GATA6 far above the floor (seen) |
| A2 NG-7 | 0.40 | Wide spreads in both markers, but the movie ends at 16 h |
| A3 NG-4 | 0.25 | Its GATA6 marginal low/high ratio is borderline (seen) |
| B1 nominal / robust | 0.55 / 0.12 | Means rose about 1.4 to 1.7-fold (implied by the earlier numbers); f = 2 is harsh |
| B2 nominal / robust | 0.05 / 0.02 | GATA6 rose on average |
| B3 nominal / robust | 0.08 / 0.03 | NANOG rose on average |
| B4 nominal / robust | 0.35 / 0.12 | NG-2 did this; NANOG rises too in NG-5/7, which moves cells to co-rise |
| B5 nominal | 0.45 | The other founders' NANOG falls in NG-7; GATA6 unclear |
| C1 (given any test embryo passes A) | 0.75 | NG-7's entry GATA6 is near its floor |
| All checks pass | 0.88 | |

## Disclosures

- **Seen in NG-5/7:** the earlier run's positions, mean rises and post hoc both-high fractions; sorted terminal ICM marginals per marker; entry levels above the floor and
  their eligible counts. **Not computed:** any per-cell fold change, the joint terminal split, or any Part A result for NG-4, NG-5 or NG-7.
- **So B1 nominal is largely foregone:** the earlier mean rises (NANOG +0.56 and +0.48, GATA6 +0.36 and +0.31) already imply mean rises of about 1.4 to 1.7-fold. What is new is whether
  it survives the floor, the larger factor and the other-founder control, and whether cells lose a marker.
- NG-2 chose the rule, its thresholds and the co-rise/loss classes; its scores are design values. NG-2's labels come partly from these reporters.
- **Limits:** B5's control is biased against co-rise, because the other founders' markers fall biologically (outer cells), so it can miss shared drift that
  they mask. Loss can be hidden if the reporter proteins outlive the endogenous ones; I have not verified their lifetimes. The floor is a 5% quantile, not a measured
  camera offset. ICM selection is retrospective.
- The same public movies have been explored repeatedly. This is a calibrated rescoring.

## Open choices (defaults in bold)

1. **Part A ratio limit:** **0.5.** At 0.4 NG-2 still passes, but true classes with low = 0.45 pass 9% of the time instead of 51% (50% minority, noise 0.12).
2. **Window:** **16 h, to match the saved circuit.** NG-2 separates after 16 h, so a longer movie window is the right test of formation, but only NG-2 (26 h) and NG-5 (23 h)
   have it and the circuit replay does not. Movie-only numbers to the last frame are reported.
3. **Population:** **ICM-subtree founders.**
4. **B1 line:** **0.25, declared.** The circuit limit is zero.
5. **Reserved NG-1:** **closed.** It is the likeliest source of resolved levels in a longer movie, but opening it is your decision and is not proposed here.

## Resources

CPU only, nice 19, threads 1, one process, about a minute. Runner `benchmarks/stage_response/own_level_formation_check.py`, scorer and tests are built; the registration JSON is not. Output
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/own-level-formation-check-v1`.

## Stop

One run. No change to cells, floors, rule, ratios, factors, lines or window after any NG-4/5/7 value is computed. Failures are kept and reported.
