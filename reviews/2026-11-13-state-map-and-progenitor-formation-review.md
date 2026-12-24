# Review: coupled state map, and the progenitor formation study before its results

13 November 2026, Claude session. Covers `identity-state-map-v1` (finished) and
`progenitor-formation-v1` (registered 23:04, launched 23:11 by another
session). I changed none of their files and ran none of their producers.

## Forecast for `progenitor-formation-v1`

Written at 23:16, while the run was in progress and before I opened anything in its
output folder. It rests on the state map and on a scratch run of one cell at a
frozen ligand level, which is not the registered coupled study.

Scratch numbers behind it (one cell, ligand held fixed, noise for 100 units,
then 100 without; 3,000 cells per row):

| Noise scale | Ligand | N band | G band | Coactive |
|---:|---:|---:|---:|---:|
| 300 | 0.0585 (progenitor) | 66% | 0% | 34% |
| 300 | 0.0602 (3 N cells) | 9% | 0% | 91% |
| 300 | 0.0618 (5 N cells) | 0.4% | 0% | 99.6% |
| 300 | 0.0646 (7 N cells) | 0% | 21% | 79% |
| 100 | 0.0585 | 91% | 0.1% | 9% |
| 100 | 0.0602 | 64% | 0.6% | 35% |
| 100 | 0.0618 | 28% | 9% | 64% |
| 100 | 0.0646 | 2% | 69% | 28% |

With the registered initial profiles and frozen ligand, no noise: at spread 0.25
all 384 cells return to coactive; at spread 0.75, 100 of 384 go to the N band
(2 to 6 per preparation) and none to the G band.

Forecast, retained opposing pattern (at least two N-band and two G-band cells
at 100, 150 and 200), out of 24:

| Arm | Shared pool | Ring | Degree six |
|---|---:|---:|---:|
| No noise, spread 0, 0.25 | 0 | 0 | 0 |
| No noise, spread 0.75 | 0 | 0 | 0 |
| Noise 300, spread 0 or 0.25 | 0–2 | 0–2 | 0–2 |
| Noise 300, spread 0.75 | 0–6 | 0–2 | 0–3 |
| Noise 100, any spread | 10–20 | 0–3 | 2–12 |

Other expectations:

- N-band cells appear in nearly every noisy preparation and in every
  spread-0.75 preparation: about 3–5 per preparation at noise 300 and 5–8 at
  noise 100 in the shared pool. The pattern criterion will not count these.
- Initial spread alone gives no resolved effect. The resolved effects are noise
  100 against no noise, and shared against ring at noise 100.
- "Nearly resolved" (12 of 16 cells in the N or G band) in at most 6 of 24 in
  any arm.
- The ring and degree-six rows are the least certain; I have no direct
  calculation for them.

## Forecast against the raw result

Added 23:17. The run finished at 23:16 and passes its own numerical checks. I
counted from the saved window means in the four batch files, before any
assessment by the other session existed. Both timesteps give the same counts.

Retained opposing pattern, out of 24 (shared / ring / degree six):

| Arm | Forecast | Result | Met |
|---|---|---|---|
| No noise, any spread | 0 / 0 / 0 | 0 / 0 / 0 | yes |
| Noise 300, spread 0 | 0–2 each | 0 / 0 / 0 | yes |
| Noise 300, spread 0.25 | 0–2 each | 0 / 0 / 0 | yes |
| Noise 300, spread 0.75 | 0–6 / 0–2 / 0–3 | 0 / 0 / 0 | yes |
| Noise 100, spread 0 | 10–20 / 0–3 / 2–12 | 17 / 1 / 0 | degree six missed |
| Noise 100, spread 0.25 | 10–20 / 0–3 / 2–12 | 19 / 2 / 0 | degree six missed |
| Noise 100, spread 0.75 | 10–20 / 0–3 / 2–12 | 18 / 5 / 0 | ring and degree six missed |

Four of 27 cells missed, all on the local graphs at noise 100, where I said I
had no calculation. Degree six behaves like the ring or more strictly, not
like a diluted shared pool as I assumed.

Mean cells per preparation at time 200 (shared / ring / degree six):

| Arm | N band | G band |
|---|---|---|
| Noise 300, spread 0 | 3.25 / 1.00 / 0.88 | 0 / 0 / 0 |
| Noise 100, spread 0 | 6.12 / 6.58 / 5.17 | 3.71 / 0.25 / 0 |
| No noise, spread 0.75 | 3.92 / 3.42 / 3.38 | 0 / 0 / 0 |
| Noise 300, spread 0.75 | 4.46 / 3.79 / 3.46 | 0 / 0 / 0 |
| Noise 100, spread 0.75 | 6.29 / 6.83 / 5.88 | 4.04 / 0.46 / 0.04 |

Other expectations: N-band counts in the shared pool (3–5 at noise 300, 5–8 at
noise 100) met; N cells in every spread-0.75 preparation met (minimum 2);
nearly resolved at most 6 of 24 met (5, 5, 2 in the shared pool, 0 elsewhere).

What this means for reading the result:

- The pattern count is zero in 21 of 27 arms, yet N-band cells form in every
  noisy or spread-0.75 preparation. The zero is a statement about G-band cells.
- G-band cells appear almost only in the shared pool at the larger noise, once
  six or so cells are N. That is the upper end of the coactive branch from the
  state map, reached through the shared ligand.
- The outcome was predictable from the state map plus a one-cell calculation.
  The study confirms the map; it does not add a formation mechanism beyond
  "noise large enough to cross a 1.8% margin, then a 13% one".
- The noise scale that decides between the two outcomes is still uncalibrated.

## Verdict on the state map

The numbers hold. The study is a clean answer to the question it asked. Its
most useful number is missing from the assessment: the progenitor state sits
1.8% above the ligand level at which coexpression is lost.

## What I recomputed

All with my own scratch code on the older kinetics module, not the new solver.

| Claim | Their value | Mine |
|---|---|---|
| Five roots at ligand 0.06, three stable | table in assessment | same to five decimals |
| Uniform coexpressing root | 0.0585457547 | 0.0585457547 |
| Its largest growth rate, shared / ring / degree six | −0.08948 / −0.09329 / −0.09329 | same |
| N and G branch ends | 0.1031558, 0.0533217 | 0.1031552–0.1031561, 0.0533221 (my earlier scan) |
| N/G two-profile ligand levels, 7/9 to 12/4 | 0.05788 … 0.09464 | same to five decimals |
| N/coactive mixtures, 1 to 7 N cells | 0.05901 … 0.06457 | same |
| Native/restored separated pairs | 15, 0, 14, 1 of 24 | recounted, same at both steps |
| Stability of 8/8, 14/2, 13/3 and four near-marginal three-profile states | stable | all return after perturbation (time integration) |

One extra "root" in my search had ERK activity above 1 and is not physical.
22 tests pass (state map, verifier, snapshot, progenitor formation).

## Points on the state map

1. **The progenitor is close to a fold.** The uniform coexpressing root is at
   ligand 0.058546. The coexpressing branch ends at 0.057512 below (1.8% away,
   toward N) and 0.066281 above (13.2% away, toward G). "Stable" is true for
   infinitesimal perturbations and says little about finite noise: one cell at
   that frozen ligand level leaves for the N band in 66% of cases within 100
   time units at noise scale 300 (table above).
2. **This fold is the earlier "gain cut".** The formation-gain diagnostic found
   that cells with reception gain below about −2.5% become N-high. A 1.8% drop
   in effective ligand crosses this fold; ligand rising as cells convert would
   push the cut a little deeper. My inference, not tested.
3. **The N count is self-limiting, and that explains the old compositions.**
   Each N cell raises the shared ligand: 1 to 7 N cells give 0.0590 to 0.0646.
   An eighth cannot coexist with a coactive remainder, because the ligand would
   pass 0.0663. G cells need the ligand near that upper end, so they appear only
   when many cells are N. This matches the earlier 17–20% N-high with a coactive
   majority, and G cells only at the stronger cue.
4. **The strict N/G list is complete for that family, not just a search hit.**
   The N count needed rises steadily with ligand. 6/10 would need ligand below
   the G branch end and 15/1 above the N branch end.
5. **The unstable uniform N-biased root is a single-cell saddle.** Its N level
   (0.924 of the bound) is below the N branch end (0.958), so it is the
   intermediate root. No uniform root exists on the stable N branch: sixteen
   N cells would make ligand of 0.114 or more, above the branch end at 0.1032.
   The assessment quotes its uniform-mode growth (+0.0107); the saved result
   also has +0.115 in the shared pool and +0.059 on the ring.
6. **Several three-profile states are marginal.** For example 2 N, 5 G and 9
   coactive sits at ligand 0.0575144, 0.005% above the fold, with growth rate
   −0.0068. They are roots, but not robust ones.
7. Coverage limits and the repaired source snapshot are disclosed accurately.
   The replay's source files match the first attempt apart from the snapshot
   change.

## Points on the formation design (raised before results)

1. **The outcome will mostly measure the noise scale.** The 1.8% margin and the
   uncalibrated noise scale set the answer, as the 0.05% margin did in the
   enclosure studies. Nothing in the design varies the margin.
2. **The pattern criterion misses the expected main outcome.** N-band minority
   with a coactive majority is the likely result in most arms, and it scores as
   "no pattern". The N-band count per preparation should be read as a main
   result alongside the pattern count. The protocol already reports it.
3. **The spread scale is an extreme, not a typical value.** Each gene is scaled
   so one cell per preparation sits at the full spread; G, N and R are drawn
   independently, so a G-up, N-down cell arises only by chance.
4. **Equal mean expression is not equal mean secretion.** Secretion goes as the
   fourth power of N, so spread 0.75 raises the initial source by a few percent.
   The effect on ligand is short-lived and small next to the 1.8% margin, but
   it is not zero.
5. The step pairing, window averaging, ligand budget and noise switch in
   `embryo/progenitor_formation.py` read correctly.

## Corrections to my earlier comments file

My scratch estimate of the coactive window (0.054–0.068) was too wide; the
verified branch runs 0.05751–0.06628. My "G state above 0.0533" is the G-biased
branch, which enters the strict G band only above about 0.0555.
