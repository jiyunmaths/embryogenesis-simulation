# noise-gain-map-v1: assessment

Run 24 November 2026, 23:19:35–23:50:44 (1,868 s; 4 workers, nice 19, no GPU), after the user's "Yes, run it". Protocol: `docs/noise_gain_map_protocol.json`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-gain-map-v1/`; score and post hoc logs in `noise-gain-map-v1-logs/`. Scored with the pinned scorer. One run. All 43 pins matched before and
after, and the result carries the registered protocol hash (`6a561979…`).

## Verdict: UNQUALIFIED. One of the checks failed, so no item counts

**Failed check:** `constant_tail` (classes unchanged over the last 101 samples). Every other check passed, including the replay (bitwise), the null (|S| ≤ 0.042 at CV 0, limit 0.08), fine/coarse (0.003 to 0.007, limit 0.03) and the references.

**Cause (post hoc):** three cells in three Kin2 x0.5 batches (Omega 100 CV 0.10; 400, 0.10; 400, 0.20) leave the N class for G at t = 208 to 290, long after the noise stopped, in both timesteps. They are high-gain cells (gain 1.075–1.096).
Noise is off by then, so the change is deterministic, and both timesteps show it at nearly the same times. At t = 200 the three cells already had GATA6 at 3 to 6% of its bound, against at most 2.1% for any N cell in Kin2 x0.5 at t = 300. The gate did what it was for: 300 units is too
short for these cells. Feasibility covered two Kin2 x0.5 batches, (25, 0.20) and (400, 0), and none of these three.

## What was observed (does not count)

| Item | Observed | Line | Outcome | Forecast |
|---|---|---|---|---:|
| I1: vsn1 x2 S | 0.523 | ≥ 0.50 | yes | 0.80 |
| I2: Kin2 x0.5 S | 0.460 | ≤ 0.35 | no | 0.75 |
| I3: none above Kin2 x0.5 | 0.683 against 0.460 | greater | yes | 0.80 |
| I4: CV 0.05, all ≤ 0.50 | none 0.505 | ≤ 0.50 | no | 0.60 |
| I5: depends on CV·√Omega | 3 of 3 kinetics | ≥ 2 | yes | 0.40 |
| I6: Kin2 x0.5 both, CV 0 | 92%, 100%, 100% | ≥ 75% | yes | 0.50 |
| I7: vsn1 x2 both, CV 0, Omega 400 | 100% | ≥ 75% | yes | 0.80 |
| I8: none both, CV 0, Omega 400 | 0% | ≤ 25% | yes | 0.85 |
| I9: V ≤ 0.5 | 0.107, 0.472, 0.088 | ≤ 0.5 | yes | 0.50 |
| I10: S rises with Omega | yes, all three | – | yes | 0.90 |
| checks | constant tail fails | – | no | 0.88 |

Brier 0.246 over 11 entries, near chance, and it contains the failed-check entry (0.77). The coarse level gives the same verdicts. Recomputed with the class at t = 200, before the three swaps, every item keeps its outcome and S changes by at most 0.004. At t = 60 I4 holds and
I9 fails, and the collapse is 2 of 3. This shows the items do not hang on the swaps; it does not qualify the run.

## Post hoc reading

Scripts: `archive/study-launches/2026-11-24-noise-gain-map/posthoc_checks.py` and `posthoc_checks2.py`.

1. **S rises with CV·√Omega in all three kinetics** (Spearman 0.975 over nine points each). At equal CV·√Omega the spread is 0.01 to 0.11. The bootstrap over gain vectors was run at four points only (90% half-widths about 0.04 to 0.09), so a small remaining dependence is not excluded. S is about 0.5 at CV·√Omega near 0.5 (none) and 1 (the other two), 0.68 to 0.85 at 2, and 0.82 to 0.92 at 4.
2. **Two lines are within noise of their value.** I1 (0.523; bootstrap 90% 0.44–0.61) and I4 (0.505; 0.46–0.55) cannot be separated from their limits by six gain vectors. I2 misses clearly (0.42–0.50 against 0.35).
3. **My forecast of a strong difference between kinetics was wrong.** I predicted Kin2 x0.5 chance-dominated and vsn1 x2 gain-dominated. They are 0.46 and 0.52, with none highest at 0.68. The heuristic (latent score, noise-free pattern equals gain ranking) over-read the commitment-speed-v1 correlations.
4. **The same cell count is steadier than binomial, but not fully fixed.** At CV > 0 the ratio V is 0.06 to 0.14 for none and vsn1 x2 and 0.13 to 0.53 for Kin2 x0.5. At CV 0 it is 0.09 to 0.33 (none), 0.15 to 0.17 (vsn1 x2) and 0.36 to 0.67 (Kin2 x0.5). Kin2 x0.5 is the least regulated.
5. **Noise without gain spread breaks symmetry in the switched kinetics at every noise strength tested; the published circuit needs strong noise** (both lineages 100% at Omega 25, 50% at 100, 0% at 400).
6. **The class of a cell can change long after noise stops.** The three late swaps show a slow route from N to G in Kin2 x0.5 (a ghost of the lost state is the likely reason; not tested). Its "98% kept" in commitment-speed-v1 is for a return to published kinetics, not for staying switched.
7. **S is not AUC.** At Omega 25 and CV 0.10, gain AUC is 0.84 to 0.88 but S is 0.28 to 0.41. Gain can rank the cells well while chance still decides a lot.

## What this changes (provisional, because unqualified)

- **Whether chance or pre-set gain decides is largely a matter of one number, CV·√Omega, within each kinetics.** It is mixed around 0.5 to 1. The data-based floor for Omega (18 to 43) with a 10% gain spread gives 0.4 to 0.66, so chance to mixed for the switched kinetics; but neither number is measured for embryos.
- **The kinetic route matters less than I forecast.** The published circuit is the most gain-driven of the three; the two switched kinetics are close to each other.
- **The study cannot be repaired by relaxing the gate.** A repeat with a longer tail would be a new registration.

## Limits

Unqualified. Two-way ANOVA with six gain vectors and eight replicates has a visible error (about ± 0.04 to 0.09 in S at the four points bootstrapped). Shared noise and gain streams make batches dependent. Fixed gain for life; no division or geometry.
