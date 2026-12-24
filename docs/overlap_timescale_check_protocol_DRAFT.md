# Like-for-like overlap and time-scale check: DRAFT protocol

> **Superseded by registration, 23 November 2026:** `docs/overlap_timescale_check_protocol.json`, after the user's
> "Yes, register both" (Part A as an attainability test, Part B, all defaults). Forecasts unchanged. Kept as the design
> record.

Claude session, 23 November 2026. **Draft: runner and tests built, not registered, not run.** Proposed version name:
`overlap-timescale-check-v1`. It follows `high-both-progenitor-v1`, requalified by `high-both-requalify-v1`, and the
correction in `docs/high_both_progenitor_assessment.md`.

- **Part A:** is the overlap of double-positive (DP) cells with lineage-high cells in the starting data a reason to
  prefer a high-both state over the ordinary coactive state?
- **Part B:** could the saved commitment times fit the embryo's decision window?

No integration. Both parts read saved files, and neither is blind (see Disclosures).

## Constraints inherited from earlier work

- `docs/coexpression_observation.md` blocks scoring circuits against these data until the measurement map is
  justified, and bars a noise-rescue sweep. **Part A therefore cannot pass or fail a circuit.** It asks which noise
  each latent state would need, and whether that noise agrees with a statistic not used to choose it. No noise value
  is adopted, and the map stays an assumption. Whether this respects the stop rule is open choice 1.
- No fluorescence clusters are refitted and no author cluster centres are imported (benchmark README).
- Only the nine starting littermates are used (190 ICM cells, four litters). Late Saiz outcomes, NG-1/3 arrays and
  NG-6 stay closed.
- The published model's time unit is arbitrary. The repo's older 4-hours-per-unit assumption is not used.

## Part A: overlap after the same classification

**Why the earlier comparison was unfair.** Data cells were classified after measurement noise. Model cells were
classified before noise was added. v1's S1 result (latent AUC 1.0) was also close to forced by the class
definitions.

**Same rule on both sides.** A cell is high in a marker if its log signal exceeds a fixed cut: NANOG 3.68, GATA6
4.24 (midpoints of the starting EPI and PRE medians). The quadrants give EPI, PRE, DP and DN. Data cells are
relabelled with this rule. Author-label results are reported next to it, not scored.

**Latent states** (cells drawn with replacement; saved files only):
- **M0, coactive:** N-band, G-band and coactive (C) cells from progenitor-repair-v1 sham ends, heterogeneous-gain arm.
- **M1, high-both:** HB-class cells of the high-both sync arm, both tau, fine level, at sample ceil(tau ln(1/0.6)).
  Lineage cells from that arm's sham ends. HB selection truncates low NANOG, which favours M1; all cells at that
  sample are reported as a sensitivity.
- **Mixture:** for each of the nine embryos, its author-label counts, with EPI to N band, PRE to G band and DP to C
  (M0) or HB (M1). The three DN cells are dropped. Labels are used as if they were latent composition, which is an
  approximation.

**Map to fluorescence:** signal = background + gain x concentration, then independent lognormal noise of SD s_N, s_G
(data-log units). Gain and background match the EPI and PRE medians in each marker, with background not below zero.
- **GATA6:** gain 95.4, background 22.7.
- **NANOG:** the two-point fit needs a negative background (-12), because the data's EPI/PRE contrast (about 56-fold)
  exceeds the model's (about 18-fold). Background is set to 0 and the gain matches the EPI median (160.5 from rounded medians; recomputed exactly at registration). The model's
  low-NANOG class is then brighter than the data's, so **no statistic that depends on low NANOG is scored.**
- **Sensitivity, reported only:** the log-linear anchor map used in Part S.

**Grid:** s_N and s_G each from 0 to 1.2 in steps of 0.05, with 200 synthetic datasets per value, rng
[20261126, 1, model, index].

**Statistics:**
- **Used to choose noise:** AUC(EPI > DP on NANOG) for s_N; AUC(PRE > DP on GATA6) for s_G.
- **Held back as the check:** SD of log NANOG and of log GATA6 within DP cells.
- **Reported:** class fractions, other within-class SDs, per-embryo Spearman rho.

Because classes depend on both markers, the joint (s_N, s_G) grid is evaluated (625 pairs per model).

**Interval for the data:** 95% percentile interval from 2,000 embryo bootstraps within litter, widened to include all
leave-one-litter-out values. With four litters this is descriptive, not a calibrated confidence interval.

**Attainability:** a pair *matches* if its mean AUCs both lie in the data intervals. A model *attains* if some
matching pair also has both DP SDs inside their intervals.

**Items:**
- **A1:** M0 attains.
- **A2:** M1 attains.
- **A3:** exactly one of them attains.

**Fixed reading:**

| Outcome | Reading |
|---|---|
| M0 attains, M1 does not | Overlap is no reason to add a high-both drive |
| Both attain | Overlap cannot distinguish the states |
| M1 attains, M0 does not | The overlap motivation survives, under this map |
| Neither attains | Map or noise law inadequate; no conclusion about the state |

## Part B: commitment time against the decision window

**Statistic.** For each arm and tau in high-both-requalify-v1 (fine level, shams: abrupt, sync, async, wide, gain), take
the mean over histories of the fraction of cells coexpressing (C or HB). D is the model time between its first sample
at or below 0.77 and its first at or below 0.10. If it never reaches 0.10, D is infinite. Counting O cells as
coexpressing is a sensitivity. D excludes waiting time before commitment starts, so it favours the model.

**Reference.** Bessonnard et al. 2017 report that coexpressing ICM cells fell from 77% to 10% in 8 h of vehicle-control
culture from E3.25 (Results and Fig. 2, counted by hand). I use 8 h, and 24 h as a generous bound of my own. These are
marker-positivity fractions, not the model's bands. *Dropped after checking the paper:* the earlier draft also gave a
72.4% to 9.3% fall in embryos over 12 h. The 72.4% is the control arm of an FGF4 experiment, the text does not say which
arm the 9.3% is, and it never states 12 h.

**Conversion.** kdg = kdn = 1, so one unit is one protein lifetime: half-life / ln 2. This holds only if kd means
protein loss; the published model uses arbitrary time units. Declared half-lives:
- **2.3 h (primary):** NANOG protein in mouse ES cell lines after cycloheximide (Abranches et al. 2013, Results). The text
  gives no uncertainty, and I could not read its figure. The 1.8 h value is the VNP reporter, not NANOG.
- **0.5 h and 6 h:** bounds chosen here. They are not measurements of mouse ICM cells.
- **GATA6:** no verified value. A search summary of Nakagawa et al. 1997 gives about 6 to 7 h in a gastric system; the
  publisher page refused access, so it is unverified. If GATA6 outlives NANOG, the model's kdg = kdn is wrong, and the
  model would be slower still.

| Half-life | 8 h | 24 h |
|---|---:|---:|
| 0.5 h | 11.1 units | 33.3 |
| 2.3 h | 2.4 | 7.2 |
| 6 h | 0.9 | 2.8 |

**Items:**
- **B1:** some arm has D within 8 h at half-life 2.3 h (2.4 units).
- **B2:** some arm has D within 24 h at half-life 0.5 h (33.3 units).

**Reported, not scored:** D and the longest feasible half-life per arm (ln 2 x window / D), plus the leading
eigenvalues of the homogeneous and antisymmetric modes at A = 0.

**Fixed reading:** B2 failing means the published kinetics, at Omega = 100 and these release schedules, commit too
slowly under the lifetime reading of kd. It does not reject the circuit. Because the homogeneous state is stable
without noise or heterogeneity, commitment in the sync arm is noise-driven, so its time depends on the uncalibrated
Omega. Testing other Omega values needs new runs and is out of scope.

## Checks (both parts)

- Input SHA-256 values match registration; row and cell counts as expected (190 cells, 9 embryos, 4 litters; 504
  sham and treated rows).
- AUC equals a brute-force pair count, and the classifier equals an independent implementation (both tested).
- At least 80% of data bootstrap replicates are available for every statistic.
- Zero noise reproduces latent labels under the cuts. Any pair with fewer than 10 cells in a scored class is
  unavailable, not zero.
- Monte Carlo: a second seed gives the same A1 and A2.
- D recomputed from raw class arrays by a separate function.

## Draft forecasts

| Item | p | Reasoning |
|---|---:|---|
| A1 M0 attains | 0.45 | Ignoring class truncation, its median gaps need s about 0.8 (NANOG) and 0.4 (GATA6); DP SDs are 0.65 and 0.60 |
| A2 M1 attains | 0.10 | Its small GATA6 gap needs s about 0.07, far below 0.60 |
| A3 exactly one attains | 0.45 | Mostly the A1-only case |
| B1 | 0.01 | Times already seen |
| B2 | 0.07 | Times already seen; D itself not computed |
| all checks pass | 0.90 | |

## Disclosures

- **Part A:** I have seen the starting data's class counts, medians and SDs, the author-label AUCs (0.63, 0.74) and
  Part S. While drafting I computed the map constants and the rough noise values in the table above, from medians and
  model states only. Relabelled data statistics and synthetic statistics have not been computed.
- **Part B:** I have seen median first-commitment times (87 to 620 units) and first 2N+2G times (115 to 989). A negative
  result is close to foregone. Its use is to state the gap in hours under declared lifetimes.
- **Literature:** read through subagents, not by me directly. Bessonnard 2017's 8 h statement and Abranches 2013's 2.3 h
  were confirmed against the papers' text (Abranches' 2014 correction changes no value). Human NANOG (120 min) and GATA6
  could not be verified, because those pages refused access; the 120 min value was removed.
- **Build:** smoke runs read the real inputs at reduced size and printed only check results and time (all passed, twice).
  Nothing was written. A test found a rounding bug at exact 10% fractions in the duration, fixed before any outcome.
- **Kim-Yip 2025:** the same subagent returned published statements, including that fate assignment was 87% accurate
  6 h after the mean 32/64 division and 100% by 9 h. That cohort covers reserved NG-1/3 and quarantined NG-6, extending
  the exposure already recorded. No arrays were opened, and these values are not used here.

## Open choices (defaults in bold)

1. **Stop rule:** **run Part A as an attainability test that scores no circuit**, or drop it until the measurement
   map is justified.
2. **Literature:** **register with 2.3 h and the 8 h window**, the two values confirmed in the papers' text. Alternatively,
   you supply the GATA6 paper, and its value is added before registration.
3. **NANOG background:** **0.** A free background would be negative.
4. **Check statistic:** **within-DP SDs.** Adding EPI and PRE SDs would be stricter, but these differ from DP's (GATA6
   0.33 against 0.60), so one SD per marker would probably fail for every model.
5. **Scope:** **both parts in one protocol**, scored separately.

## Resources

CPU only, nice 19, threads 1, no GPU; about 4 minutes, one process. Runner
`benchmarks/stage_response/overlap_timescale_check.py`; tests `tests/test_overlap_timescale_check.py` (14). Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/overlap-timescale-check-v1`.

## Sources

- Bessonnard et al. 2017: https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930
- Abranches et al. 2013: https://pmc.ncbi.nlm.nih.gov/articles/PMC3602340 (correction:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4065114/)
- De Mot et al. 2016 (arbitrary time units): https://pmc.ncbi.nlm.nih.gov/articles/PMC4744165
- Nakagawa et al. 1997 (unverified): https://febs.onlinelibrary.wiley.com/doi/10.1016/S0014-5793%2897%2900443-2

## Stop

One run. No change to cuts, map, grid, intervals, half-lives or windows after any outcome.
