# Is the memory loss after a tissue-wide pulse real, or forced by leaving the noise off? DRAFT protocol

Claude session, 25 November 2026. **Design record. Registered 25 November as `noisy_pulse_protocol.json`; not run when registered** (where they differ, the JSON and the runner decide; build record: `noisy_pulse_build_notes.md`). Version name `noisy-pulse-v1`. Follows Codex's
`fresh_feedback_pulse`, `fresh_reverse_pulse`, `single_nanog_pulse` and `single_gata6_pulse` studies, which have no noise after formation and cells with equal ERK sensitivity.

## Question

Codex's 40 preparations form both groups. After a 48 h high-ligand pulse to the whole tissue, all 640 cells end double-positive; after a 24 h low pulse, all 142 GATA6-origin cells return; a pulse to one cell flips it
lastingly. Do these three results hold when the noise that formed the groups stays on?

## Checked before this draft

Scripts and outputs: `archive/study-launches/2026-11-25-noisy-pulse/design/`. The outcomes of Codex's four noise-free studies are known, so this is not blind to them.

- **After 48 h high, the tissue is one state.** Within-tissue ranges at withdrawal are at most 0.0003 (GATA6), 0.0003 (NANOG), 0.003 (receptor), 0.001 (ERK) of the bounds; after 72 h, 5e-6. Cells are equal and the dynamics
  deterministic, so nothing but these residues can separate them again. The all-double-positive ending is therefore **close to forced by the setup**.
- **After 24 h low, the residues are large and follow origin**: receptor 0.23 (GATA6 origin) against 0.11 (NANOG origin) of the bound, GATA6 0.026 against 0.000.
- **Size against noise** (difference of origin means over sqrt(level/Omega), a Poisson-scale yardstick, not a solved noise level): high pulse at most 0.06 at Omega 100 and 0.13 at 400; low pulse 2.4 (GATA6) and 6.1 (receptor) at 100, twice that at 400.
  So the high-pulse memory is almost surely lost with noise on, and the low-pulse return is an open question.
- **After 24 h high** the NANOG-origin cells are still distinct (NANOG 0.21 against 0.007), but end double-positive too. The 24 h case is not tested here.
- **Numerics on pilot seed 20261211** (120 histories, 6 arms, Omega 100 and 400, 10 preparations each; gate values only, no fates): the pilot's kernel agreed with Codex's on one test, but the build found it was not bitwise equal in general (see the build notes); every history settles (last class change at most 11 units after noise stops;
  rates at the end 2e-13); fine/coarse class fractions identical in all 12 conditions (the two levels differ by about 2e-4 of the bounds, so they are separate runs); budget 3e-12; projection at most 6e-4 of updates.

## Design

- **Start:** the fine-clock time-200 checkpoints and origin tags of Codex's 40 qualifying intact preparations (235 NANOG, 142 GATA6; hashes pinned). Both timesteps start from the same checkpoint.
- **Model:** Codex's intact-feedback update, parameters, pool and timesteps (0.000625 and paired 0.00125). Only two additions: perceived ligand per cell, and noise strength as an argument.
- **Arms**

| Arm | Exposure, from the checkpoint | Cells exposed |
|---|---|---|
| sham | none, 48 h | – |
| high48 | perceived ligand 0.200, 48 h | all 16 |
| low24 | perceived ligand 0, 24 h | all 16 |
| one_high48 | 0.200, 48 h | one NANOG-origin cell, chosen by registered rule |
| one_low24 | 0, 24 h | one GATA6-origin cell, same rule |
| fresh | none, 48 h, all cells at the homogeneous start | – |

- **Noise:** on from the start of exposure to 200 units after withdrawal (663 h), then off to 600 units. Omega 100 (as in formation) and 400. Five independent replicates per preparation, shared across arms. The single target is the lowest-index tag of its class (a fixed rule, not a choice by outcome).
- **Also:** the same arms with noise off, as an anchor to Codex's endpoints.
- **Fate** = class at t = 600 after withdrawal, fine level, with the published bands. Seed **20261212**. Size: 6 arms x 2 Omega x 40 x 5 = 2,400 noisy histories, plus 240 noise-off.

**Readouts.** `R` = share of histories with at least 2 NANOG and 2 GATA6 cells at the end. `M` (memory) = among tagged cells, P(end NANOG | NANOG origin) − P(end NANOG | GATA6 origin) for the high pulse, and the same with GATA6 for the low pulse; replicates averaged within a preparation, preparations
weighted equally, with a bootstrap over preparations. `K` = share of the tagged cells of a class that end in it, replicates averaged and preparations weighted equally.

## Items (fine level; Omega 100 unless stated)

| Item | Rule | Forecast |
|---|---|---:|
| K1 | high48: R ≥ 0.50 (Codex, noise off: 0 of 40) | 0.75 |
| K2 | high48 against fresh: R differs by ≤ 0.15 | 0.65 |
| K3 | high48: absolute M ≤ 0.10 | 0.93 |
| K4 | low24: M ≥ 0.50 (noise off: 1.00) | 0.35 |
| K5 | low24, Omega 400: M ≥ 0.50 | 0.60 |
| K6 | sham: K ≥ 0.80 for NANOG origins and for GATA6 origins | 0.35 |
| K7 | One-cell targets end in the pulsed class no more than 0.10 below the sham's K for that class, both directions | 0.60 |
| K8 | Target in the pulsed class, one cell minus whole tissue ≥ 0.30, both directions | 0.45 |
| K9 | high48, Omega 400: R ≤ 0.25 | 0.60 |
| checks | every check below passes | 0.85 |

K3 is nearly predetermined. K4, K6, K7 and K8 are guesses: no noisy fate has been looked at. Lines include their edges.

## Fixed readings

- **K1 holds, and K2 holds:** the tissue-wide high pulse does not remove the ability to form both groups; it returns the tissue to the start and formation repeats. "All cells end double-positive" then describes noise-free cells, and should not be read as a tissue losing its memory of *how to form* groups.
- **K1 fails:** Codex's reading stands with noise at this strength, whatever its cause.
- **K3 holds:** the original labels are lost. **K4 holds:** the low-pulse return is origin memory that survives noise at Omega 100. **K4 fails, K5 holds:** it survives only weak noise. **Both fail:** the noise-free 142 of 142 is not evidence of memory in a noisy tissue.
- **K7 holds:** a flipped cell is as stable as a native one, so the state, not the history, carries the memory. **K8 holds:** exposure of the whole tissue, not of the cell, decides the outcome, with noise on. If either fails, no claim beyond the observed fraction.
- **K6 fails:** unpulsed groups themselves do not last under this noise for 663 h, and K7 is judged only relative to the sham, as written.
- **K9 fails:** the weak-noise limit is not approached at Omega 400. No statement about embryos, calibrated Omega or lineage commitment.
- **Any check fails:** unqualified; outcomes reported and do not count.

**Reported only:** R, K, M at t = 60 and 200 after withdrawal and at Omega 400 for every arm; counts of double-positive tissue; coarse verdicts; class series saved; time of first return to two groups.

## Checks

- **inputs:** hashes of the checkpoints and Codex's archived outputs equal, else the run refuses (code is covered by the registration pins); **complete:** every history present.
- **kernel:** bitwise equal to Codex's `advance` (Omega 100, live pool, 64 steps, off-equilibrium state), and a cue equal to the pool reproduces the live-pool tissue.
- **anchor:** noise off, the final classes equal Codex's at +1440 h for sham, high48, low24, one_high48 and one_low24 in all 40 preparations (for the one-cell arms, the target Codex used).
- **noise-off fresh:** cells stay identical. **budget** ≤ 1e-10; **projection** fraction ≤ 0.05.
- **settled:** classes constant over the last 101 samples, both levels; largest normalised rate at t = 600 ≤ 1e-6; largest Jacobian real part ≤ −0.001; class at BDF t = 3000 equals class at t = 600, fine level.
- **fine/coarse:** class fractions at t = 600 within 0.03 in every arm and Omega.
- **streams:** replicates differ and arms share the first draws (that the two timesteps use the same draws is a unit test).
- **memory null:** M for shuffled origins within preparations has mean within 0.03 of zero for high48 and low24 at both Omega (1,000 shuffles).
- **two implementations** of R, M and K agree to 1e-12.

## Open choices (defaults in bold)

1. **Codex's 40 checkpoints**, so the noise-off anchor is exact, over a fresh cohort. A fresh cohort would be independent, but loses the anchor and selects on forming again.
2. **Noise to +200, then quiet to +600.** The fresh groups qualified at 100 to 200 units; the post-pulse tissue needs about 90 units to return to double-positive first.
3. **Omega 100 and 400.** 25 would exceed the data-based bound mentioned in noise-gain-map-v1.
4. **One target per preparation and direction** (80 in all, x 5 replicates). Testing every tag, as Codex did, costs about five times as much.
5. **No gain spread.** Codex's cells are equal. Adding it would change the question to one the noise-gain studies already address.

## Disclosures

- Codex's outcomes and the withdrawal spread were seen first, so K3 is largely foregone, and K4/K5 were set knowing the residual difference is 2 to 12 noise yardsticks.
- The yardstick ignores feedback and the 200 units of noise that follow; it does not predict a fate.
- The forecasts for K1, K2, K9 lean on Codex's 40 of 48 and on noise-gain-map-v1's unqualified 100, 50, 0% (Omega 25, 100, 400; 60 units of noise, its own 16-cell tissue; the CV 0 points of the published circuit).
- I have repeatedly set forecasts from a statistic that meant something else. M is checked against a shuffled null, and R is compared with an explicit fresh control.
- 40 preparations from one cohort, five replicates each, shared noise across arms; preparations are the unit. Not used: late Saiz data, NG-1/3 arrays, NG-6, embryo movies. Simulation only.

## Resources (estimate)

CPU, nice 19, 4 workers, no GPU. About 1.3 s per history on the pilot (two timesteps) plus the checks: about 10 to 30 minutes. Timeout 3 h. Output `.../output/benchmarks/noisy-pulse-v1`. Check the load first; runs alongside other jobs only if they leave room.

## Stop

One run. No change to seed, arms, Omega, items, limits or forecasts after registration. Failures kept. If another session has already created the output folder, score that run only on a matching protocol hash.
