# Can the circuit commit within the decision window? DRAFT protocol

Claude session, 23 November 2026. **Design record. Registered 24 November as `commitment_speed_protocol.json`; not run when registered** (`commitment_speed_build_notes.md` records a gate change; where they differ, the JSON and the runner decide). Proposed version name:
`commitment-speed-v1`. It follows `overlap-timescale-check-v1` (`docs/overlap_timescale_check_assessment.md`): under the
lifetime reading of kd (one unit is half-life / ln 2, so 3.3 h at NANOG's 2.3 h), the fastest saved arm took 122 units
for coexpressing cells to fall from 77% to 10%. The target is **2.4 units for 8 h, or 7.2 units for 24 h**. (My earlier
"about 30 units" was the generous 0.5 h half-life bound, not the 2.3 h one.)

## What the design-stage work showed

Scripts and outputs: `archive/study-launches/2026-11-23-commitment-speed/design/`. Pilots use seeds outside the planned
study. Two-fold means a factor between 0.5 and 2.

- **At the published state nothing is unstable.** The coexpressing state's slowest mode decays at 0.09 per unit.
- **Single changes.** Of 20 parameters swept one at a time (factors 0.5 to 2), the antisymmetric mode grows for Kin2
  x0.5 (0.48 per unit), Kin2 x0.7 (0.12), vsn1 x2 (0.05), Kan x2 (0.05), kdn x0.7 (0.02), and marginally Kag1 x1.2 and
  vsn2 x0.7 (below 0.01). For both Kin2 factors the homogeneous mode grows too (0.31 and 0.02), so the whole population
  can move together.
- **Joint changes.** Of 2,500 random draws over 18 parameters, 766 gave a root inside the coexpressing band. Of those, 22
  had a growing antisymmetric and a stable homogeneous mode, the fastest at 0.17 per unit. Another 1,670 draws lost the
  root being followed, which may itself mark a destabilised state, so this is not a full search.
- **More noise alone is not enough.** After abrupt release (6 histories), Omega 30 committed every cell with both lineages in
  6 of 6, but D was 30 units, far above 7.2. Omega 10 and 3 gave D of 22 and 14 but left 26% and 35% of cells coexpressing,
  with both lineages in only 4 and 2 of 6. Lower Omega also means fewer molecules.
- **A kinetic switch works in the pilot.** Starting at the published coexpressing state and changing parameters at t = 0,
  over 8 pilot histories without intrinsic noise:

| Switch | Gain CV 0.1: D | T10 | both lineages | mean N, G, C, other | 5% state spread: D, both lineages |
|---|---:|---:|---:|---|---|
| none (published) | never | never | 8/8 | 5.1, 2.5, 8.4, 0 | never, 0/8 |
| Kin2 x0.85 | never | never | 8/8 | 6.6, 7.8, 1.6, 0 | never, 0/8 |
| Kin2 x0.7 | 18.5 | 27.3 | 8/8 | 7.8, 8.2, 0, 0 | 11.3, 8/8 |
| Kin2 x0.5 | 1.75 | 4.5 | 8/8 | 11.1, 4.9, 0, 0 | 0.5, **0/8** (all N) |
| Kin2 x0.4 | 0.25 | 2.3 | 8/8 | 10.5, 5.5, 0, 0 | 0.25, 0/8 (all "other") |
| candidate 1 (18 factors) | 3.75 | 8.0 | 8/8 | 5.0, 11.0, 0, 0 | 4.25, 8/8 |
| candidate 5 (18 factors) | 8.25 | 10.5 | 8/8 | 5.1, 10.9, 0, 0 | 14.3, 6/8 |
| vsn1 x2 | 10.3 | 12.8 | 8/8 | 4.5, 11.5, 0, 0 | 151, 8/8 |

D is the time from 77% to 10% coexpressing; T10 is the time from the switch. "None" is the same protocol with no switch.

**Two traps in these pilots.**
1. **D can be short for the wrong reason.** Identical cells that all leave the coexpressing class together give a short D
   even when nothing is decided (Kin2 x0.4 with 5% spread ends with every cell unclassified). The study therefore
   scores **committed** cells (N or G class), not merely lost coexpression.
2. **Fates may be read from the cell's ERK gain.** With Kin2 x0.5, small random state differences send every cell to N.
   Both lineages appear only when ERK gain varies between cells. Earlier reviews found the same for random cues: the
   outcome was a per-cell gain threshold. The study tests this directly (S6).

## Hypothesis

Starting from the published resting state, a sustained change in kinetics (for example a two-fold drop in Kin2) removes the
stable coexpressing state. Cells then commit within the observed window, and both lineages form. **Biological status: phenomenological.** No
molecule is identified for a drop in Kin2 (GATA6's half-maximal level for repressing NANOG) or for candidate 1.

## Design

- **Circuit and start:** published parameters, A = 0, 16-cell shared pool, all cells at the published coexpressing state
  (0.960, 1.501, F 0.0585). At t = 0 the kinetics switch abruptly and stay switched.
- **Kinetics arms:** none (control); Kin2 x0.7; Kin2 x0.5; vsn1 x2; candidate 1 (frozen factors in the design folder,
  chosen as the second-fastest of 22 and the fastest with both lineages under 5% spread, so subject to selection).
- **Variation arms:** (a) intrinsic noise only (Omega 100), identical gains; (b) noise plus ERK gain lognormal CV 0.10;
  (c) gain CV 0.10 without noise.
- **Ramp check:** Kin2 x0.5 and candidate 1, variation (b), with the factors changed linearly over 5 units.
- **Revert:** Kin2 x0.5 and candidate 1, variation (b); at t = 60 noise stops and the published kinetics return
  (240 further units).
- **Size:** 24 fresh histories per arm, rng [20261128, stream, history, cell]. 15 main batches (5 x 3), 2 ramp and 2
  revert. The high-both-progenitor noise law and paired fine/coarse steps are used. Noise runs to t = 60; noise-off tail
  to t = 300.
- **Classes:** N, G, coactive and other, from the **published** bounds in every arm, so the measurement does not change
  with the kinetics. (The pilot used each arm's own bounds; it must be repeated only as part of the registered run.)
- **Committed fraction** C(t): mean over cells and histories of N or G. **Dc** is the time from C = 0.23 to 0.90.
  **T90** is the time from the switch to 0.90. These mirror the 77% to 10% statistic but count only committed cells.

## Items (variation b unless stated; hours at 2.3 h half-life)

- **S1:** Kin2 x0.5 has Dc ≤ 2.4 units (8 h).
- **S2:** Kin2 x0.5 has Dc ≤ 7.2 units (24 h).
- **S3:** Kin2 x0.5 has T90 ≤ 7.2 units.
- **S4:** Kin2 x0.5 forms both lineages (≥ 2 N and ≥ 2 G at the end) in ≥ 90% of histories.
- **S5:** under noise only (variation a), Kin2 x0.5 forms both lineages in ≥ 75% of histories.
- **S6:** fate follows gain: in Kin2 x0.5, the mean within-history AUC that G-cell gain exceeds N-cell gain is ≥ 0.90.
- **S7:** composition: N share of committed cells is 0.25 to 0.75 in ≥ 75% of histories (Kin2 x0.5).
- **S8:** order: the median first-N time is earlier than the median first-G time in ≥ 75% of histories (Kin2 x0.5). Bessonnard
  2017 reports Epi progenitors rising in the first 4 h of culture and PrE progenitors mainly in the last 4 h.
- **S9:** memory: after the published kinetics return, ≥ 95% of committed cells keep their class to t = 300 (Kin2 x0.5).
- **S10:** control: no-switch Dc is infinite or > 30 units under (b).

**Fixed reading.** S2 and S4 holding: a kinetic change can reach the 24-h window while keeping both lineages; S1 adds the
8-h window. S6 holding: the two-lineage result is mainly a readout of pre-set gain, so commitment timing is addressed but
symmetry breaking is not. S5 holding instead: noise suffices without pre-set gain. S9 failing: the switch must persist. None
of this identifies a molecule or tests the embryo.

## Checks

Registered noise-study gates: budget, projection, fine/coarse agreement in end fractions and at noise end, constant last
100 samples (over the last 100 of the noise-off tail), deterministic references versus BDF and Radau (rtol 1e-12, the value
that fixed `high-both-progenitor-v1`), start residual ≤ 1e-10. Per-arm reference cases include a gain arm, since that
case failed before. Input hashes and replay identity where arms share a prefix.

## Draft forecasts (after the pilots; pilots had no intrinsic noise)

| Item | p | Reasoning |
|---|---:|---|
| S1 | 0.35 | Pilot D 1.75, but Dc is stricter and noise adds spread |
| S2 | 0.70 | Pilot T10 4.5 units; Dc should stay below 7.2 |
| S3 | 0.75 | Pilot T10 4.5 |
| S4 | 0.80 | 8/8 in the pilot |
| S5 | 0.25 | 5% spread gave 0/8; noise may resemble it |
| S6 | 0.70 | Both lineages appear only with gain variation |
| S7 | 0.35 | Pilot N share about 0.69 on average |
| S8 | 0.50 | Not measured |
| S9 | 0.45 | Not measured; the published state is bistable only in a window |
| S10 | 0.90 | Control seen: never, over 8 histories without noise |
| checks pass | 0.85 | |

## Disclosures

- All pilots above, and the scan, were seen before drafting. Forecasts are informed by them.
- Candidate 1 is one of 22 selected from 2,500 random draws for speed. A result for it alone would not show that such
  changes are common.
- D in earlier sessions came from coexpression loss only; this study changes the statistic. The switch arms are not
  comparable one-to-one with Part B of the previous study.
- Time conversion assumes kdg = kdn is a protein loss rate. GATA6's half-life is unverified.
- Not used: late Saiz data, NG-1/3 arrays, NG-6. Kim-Yip 2025 timing text is in this session's memory and not used.

## Open choices (defaults in bold)

1. **Switch form:** **abrupt, with a 5-unit ramp check.** A ramp-only design is slower to separate from the kinetic effect.
2. **Arms:** **the five above.** Adding candidate 5 or a dose of Kin2 would add batches.
3. **Gain CV 0.10** as in earlier studies. Is any higher value wanted? (0.1 is the value the earlier work used.)
4. **Seeds/history count:** **24 histories.** More would narrow S5 to S9.
5. **Statistic:** **committed fraction (N or G),** not coexpression loss.

## Resources (expected)

CPU only, nice 19, 4 workers, threads 1, no GPU. About 19 batches, 300 units each; the earlier study's 0.49 s per unit
per batch gives roughly 45 min CPU, about 15 min wall on 4 workers, plus references. Timeout 2 h. Output
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-speed-v1`.

## Stop

One run. No change to arms, classes, statistics, thresholds or checks after any outcome.
