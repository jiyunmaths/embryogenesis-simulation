# Noise-gain map with a settled tail: DRAFT protocol

Claude session, 25 November 2026. **Design record. Registered 25 November as `noise_gain_settled_protocol.json`; not run when registered** (where they differ, the JSON and the runner decide; build record: `noise_gain_settled_build_notes.md`). Version name `noise-gain-settled-v1`.
It follows `noise-gain-map-v1` (`noise_gain_map_assessment.md`), which failed one check.

## Why, and what it can show

**The failure.** v1 required every cell's class to stay constant over the last 101 samples (t = 200 to 300). Three cells changed class at t = 208 to 290, so no item counts.

**The fix is a longer run and a stricter check.** Classes are read at t = 600 instead of 300. The old check stays as written, and a new one asks that each history is actually at rest. No limit is loosened and no cell or batch is exempted.

**Two parts, judged separately.**
- **Part A** repeats v1 on its own seed, extended to t = 600. It must reproduce v1 bitwise up to t = 300. It is **not blind**: all v1 outcomes are known, so it can only qualify those numbers.
- **Part B** is the same design on a fresh seed. It is an independent sample of gains and noise, but not a blind test of the circuit, because v1 was seen first. All item forecasts are for Part B.

## What was checked before this draft (pilot seed 20261206 and v1's saved classes only)

Scripts and outputs: `archive/study-launches/2026-11-25-noise-gain-tail/design/`. The pilot computed no S, V, both-lineage or N-share value.

- **Everything settles.** In all 36 pilot batches, all 1,728 histories reached a stable rest state at both timesteps (Euler noise phase to t = 60, then BDF to t = 3000). The last class change was at t = 243. The slowest decay rate at rest was 0.018 per unit.
- **v1's check would have failed on the pilot seed too.** Five of 36 batches had a class change after t = 200: none (400, 0.05) and (400, 0.10), Kin2 x0.5 (25, 0.05) and (400, 0.10), and vsn1 x2 (25, 0.05), the last at the coarse step only. So the problem is **not specific to Kin2 x0.5**, as v1's assessment
  could be read to say. My 0.88 for "every check passes" was overconfident: the feasibility batches were chosen for numerical difficulty, not for slow settling, and only seven of 36 were integrated.
- **Late changes thin out.** Fine-level cells whose last change is after t = 100, 150, 200, 250, v1 and pilot together: 166, 28, 8, 1 (of 55,296). An exponential fits that: about 3 to 8 times fewer per 50 units, so far below one event after t = 500. A ghost-like power law, 1/(t − 60)² scaled to the first count, would predict about 7 after t = 250; one was seen. Small counts,
  so a fat tail is not excluded.
- **At t = 600 the state is still.** In the seven slowest batches the largest normalised rate is 3e-8 (4e-7 at t = 450), and every class equals the class at t = 3000.

## Design (identical to v1 unless stated)

- Circuit, kinetics (none, Kin2 x0.5, vsn1 x2), Omega (25, 100, 400), gain CV (0, 0.05, 0.10, 0.20), 48 histories = 6 gain vectors x 8 replicates, noise law, integrator and paired timesteps, class bounds, S and V: unchanged.
- **Noise to t = 60, noise-off Euler tail to t = 600** (was 300). Sampled every unit after t = 60.
- **Fate = class at t = 600.**
- **Seeds:** Part A 20261205 (v1's); Part B 20261210 (unused). Pilot 20261206.
- **Batches:** 36 per part, 72 in all.
- **After t = 600:** each history is continued from its fine and coarse end state with BDF (rtol 1e-10, atol 1e-12) to t = 3000, as a check only. It sets no fate.
- **Runner:** a new module that imports v1's runner unchanged (that file is pinned). It changes the run length and adds the checks below.

## Items (Part B, S and V at t = 600, fine level)

Wording, lines and edges are v1's. v1's observed values are listed because they set the forecasts.

| Item | Rule | v1 observed | Forecast |
|---|---|---:|---:|
| I1 | vsn1 x2, Omega 100, CV 0.10: S ≥ 0.50 | 0.523 | 0.60 |
| I2 | Kin2 x0.5, Omega 100, CV 0.10: S ≤ 0.35 | 0.460 | 0.03 |
| I3 | At the same point, none has larger S than Kin2 x0.5 | 0.683 against 0.460 | 0.97 |
| I4 | Omega 100, CV 0.05: S ≤ 0.50 in all three | 0.505 worst | 0.45 |
| I5 | S range ≤ 0.15 in every diagonal, in ≥ 2 of 3 kinetics | 3 of 3 | 0.88 |
| I6 | Kin2 x0.5, CV 0: both lineages in ≥ 75% at every Omega | 92, 100, 100% | 0.97 |
| I7 | vsn1 x2, CV 0, Omega 400: both in ≥ 75% | 100% | 0.98 |
| I8 | none, CV 0, Omega 400: both in ≤ 25% | 0% | 0.98 |
| I9 | Omega 100, CV 0.10: V ≤ 0.5 in all three | 0.472 worst | 0.55 |
| I10 | CV 0.10: S at Omega 400 exceeds S at Omega 25 in all three | yes | 0.97 |
| A checks | every Part A check passes | – | 0.93 |
| B checks | every Part B check passes | – | 0.86 |

I1, I4 and I9 are near even because v1's values sit inside their own sampling error: bootstrap 90% 0.44–0.61 for I1 and 0.46–0.55 for I4. For I9 a bootstrap made for this draft gives 0.21–0.80, so six vectors barely constrain it. Forecasts use v1's value, its standard error and the same error for the new sample. **A low Brier here is not a success**: I2, I3, I6, I7, I8 and I10 are nearly predetermined.

## Fixed readings

- **Part A qualified:** v1's outcomes count as "qualified by requalification, not blind", read at t = 600. An item that differs from v1's t = 300 outcome is reported as a difference, and the t = 600 one counts.
- **Part B qualified:** its ten items count, as a fresh sample of the same design.
- **Item with the same outcome in A and B:** "replicated". **Different outcome:** "not resolved by six gain vectors"; no claim, and the line stays where it is.
- **Only one part qualified:** its items count alone, and nothing is said about replication.
- **Neither qualified:** nothing counts. There is **no second extension of the tail**: if either part has a class change in its last 101 samples or a history not at rest, that is reported as a result about this circuit, and the line of work stops.
- v1's readings of S (≥ 0.65 gain decides; ≤ 0.35 chance decides; otherwise mixed) and of I5, I6–I8 and I9 carry over word for word. No statement about the embryo.

**Reported only:** the pooled 12-vector S with a bootstrap over vectors; A against B at every point; last-change times; the share of fates that differ between t = 300 and 600; all of v1's reported quantities.

## Checks (each part)

- **All of v1's**, with the same limits: inputs, completeness, start, budget, projection, **constant last 101 samples (now t = 500 to 600)**, fine/coarse end (t = 600) and t = 60 (0.03), references (to t = 600), null share ±0.08, replicate gains, shared normals, replay of commitment-speed-v1, two implementations of S.
- **New, rest (both levels, every history):** largest normalised rate at t = 600 ≤ 1e-6; largest real part of the Jacobian ≤ −0.001; BDF completes. The pilot's worst were 3e-8 and −0.018.
- **New, final class:** the class of every cell at BDF t = 3000 equals its class at t = 600.
- **Part A only, prefix:** saved classes and levels up to t = 300, and row values at t = 60, are bitwise equal to v1's saved files (SHA-256 recorded at registration). This guards against a changed runner or input.
- **Part B only:** seed 20261210 gains and normals differ from Part A's; none of its trajectories exist at registration.

Part A and Part B have separate verdicts. A reference, replay or input failure fails both.

## Open choices (defaults in bold)

1. **Both parts.** Part A alone costs half as much but would only relabel known numbers. Part B alone is the more informative half, but then v1 stays unqualified.
2. **T = 600.** 450 would pass on the pilot (rate 4e-7, no change after 243) but leaves less room for a rare late cell. 1,500 gives more margin at roughly twice the cost.
3. **Same 6 vectors x 8 replicates.** 12 vectors would resolve I1 and I4 better. It is a different design, with no like-for-like repeat, so it is not the default.
4. **No change to the item lines.** Moving I4 to 0.55 or I1 to 0.45 after seeing 0.505 and 0.523 would be a rescue.
5. **Feasibility at build** would integrate the seven slowest pilot batches to t = 600 on the Euler path gate values only. They are none (100, 0.10), (100, 0.20), (400, 0.05); Kin2 x0.5 (25, 0.05), (400, 0.10); vsn1 x2 (25, 0), (25, 0.05).

## Disclosures

- v1's item outcomes, and the post hoc readings of them, were seen first. The t = 600 value and the rest limits were set from the pilot seed and from v1's class-change times, not from any fate statistic on the fresh seed.
- The new checks are additions. The constant-tail wording is unchanged, but it now applies to a later window, so it is a different check from the one that failed.
- The Part A prefix check means Part A should equal v1 unless a class changes after t = 300.
- The pilot's class changes were measured on a BDF tail. Euler and BDF agree to 1e-12 at the end states in v1's references, but that is not the same as agreement on every late change time.
- v1's assessment reads as if late changes were a Kin2 x0.5 property. They are not.
- Not used: late Saiz data, NG-1/3 arrays, NG-6, embryo movies. Simulation only, nothing calibrated.

## Resources (estimate)

CPU only, nice 19, 4 workers, one thread each, no GPU. 72 batches at 320 to 550 s each (measured on the pilot seed, partly under load): about 100 to 165 minutes. Timeout 5 h. Check the load before launch. Output `.../output/benchmarks/noise-gain-settled-v1`.

## Stop

One run. No change to seed, length, items or limits after any outcome. No further extension, whatever the result.
