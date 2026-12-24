# self-activation-plasticity-v1: assessment

Claude session, 21 November 2026. Protocol: `docs/self_activation_plasticity_protocol.json`.
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/self-activation-plasticity-v1`.

## Status: not qualified (solver gates failed in three of nine arms)

- Launched once as registered (2 workers, nice 19, single-threaded BLAS, `timeout 7200`). Wall time 44 min.
- All 720 paths completed, with no failures. Pins (117 files) were checked before launch and after completion: 0
  changed.

| Gate | Value | Limit | Pass |
|---|---:|---:|---|
| all paths | 720/720 | 720 | yes |
| solver path (per-arm normalised) | 0.939 | 1e-6 | **no** |
| BDF/Radau box disagreements | 224 | 0 | **no** |
| ligand budget | 4.8e-12 | 1e-9 | yes |
| physical box slack | 3.7e-15 | 1e-9 | yes |
| published replication (80 paths) | 0.0 | 1e-8 | yes |
| Part A residual | ≤ 1e-10 | 1e-10 | yes |

Under the registered rules the study does not qualify, and the interpretation rules are not applied as conclusions.
Everything below the forecast is reported as data plus labelled post hoc analysis. Nothing is re-run or rescued.

## Where the solvers disagree (post hoc localisation)

54 of 360 BDF/Radau pairs exceed 1e-6. All of them are in three arms:

| Arm | Failing pairs | Box disagreements | Where it starts |
|---|---:|---:|---|
| g0.8_n1 | 20 | 86 | follow-up after d = 100 (and some d = 20) challenges, t ≈ 1040–1075, i.e. 340–375 units after release |
| g0.7_n1 | 18 | 74 | same |
| g1_n2 | 16 | 64 | relaxation, from t ≈ 395 (sham paths included) |

The other six arms agree to at most 1.1e-8, with 0 box disagreements: g0.7_n2, g0.8_n2, g0.7_n3, g0.8_n3, g1_n3
and g1_n1 (published).

**Mechanism.**
- In g0.7_n1 and g0.8_n1, the only zero-source uniform state is all-N-high (G 0.12, N 1.72), and it is unstable both
  as a whole population and to cells drifting apart (Part A). After a long challenge the population ends up close to
  uniform and then splits again on its own. Which cells regain G is seeded by rounding error, so the two solvers
  choose different splits. Example, g0.8_n1, long_plus, inhibit 100: BDF ends with 5 G-high cells, Radau with 0.
- g1_n2 relaxation passes near unstable states (Part A at n = 2 has an N-rich coexpressing attractor), with the same
  solver-dependent outcome.

## Registered readouts (BDF; reported but not qualified)

| Arm | G kept | N kept | c_GN(5/20/100) | p_GN(5/20/100) | c_NG(100) | p_NG(100) | A(5/20/100) | Solver gate (arm) |
|---|---:|---:|---|---|---:|---:|---|---|
| g0.7_n1 | 26/26 | 38/38 | 1 / 1 / 1 | 0 / 0 / 0.19 | 1.00 | 0.32 | 0 / 0 / −0.12 | fails |
| g0.8_n1 | 26/26 | 38/38 | 0.62 / 1 / 1 | 0 / 0 / 0.81 | 1.00 | 0.21 | 0 / 0 / 0.60 | fails |
| g1_n1 | 26/26 | 38/38 | 0 / 1 / 1 | 0 / 0 / 0 | 1.00 | 0 | 0 / 0 / 0 | passes |
| g0.7_n2 | 26/26 | 0/38 | 1 / 1 / 1 | 0 / 0 / 0 | — | — | — | passes |
| g0.8_n2 | 26/26 | 0/38 | 1 / 1 / 1 | 0 / 0 / 0 | — | — | — | passes |
| g1_n2 | 26/26 | 2/38 | 1 / 1 / 1 | 0 / 0 / 0 | 0 | 0 | 0 / 0 / 0 | fails |
| g0.7_n3 | 26/26 | 38/38 | 1 / 1 / 1 | 1 / 1 / 1 | 0 | 0 | 1 / 1 / 1 | passes |
| g0.8_n3 | 26/26 | 38/38 | 1 / 1 / 1 | 1 / 1 / 1 | 0 | 0 | 1 / 1 / 1 | passes |
| g1_n3 | 26/26 | 38/38 | 1 / 1 / 1 | 1 / 1 / 1 | 0 | 0 | 1 / 1 / 1 | passes |

- **Interpretation flags as computed:**
  - interp1 (literature direction): g0.7_n3, g0.8_n3, g1_n3 and g0.8_n1;
  - interp3 (regulative recovery): g0.8_n1 only;
  - interp2 (persistence without asymmetry): none;
  - maintenance failure: g0.7_n2, g0.8_n2 and g1_n2.
- **Reliability of the flags:** the g0.8_n1 flags rest on solver-dependent splits and carry no weight. The n = 3
  flags rest on arms that pass every gate at arm level, but the arm-level split is post hoc.
- **g1_n1 replicates receptor-split-plasticity-v1-corrected exactly** (difference 0.0 on all 80 paths).

## Forecast (registered items, scored as recorded)

| Item | p | Outcome | Brier |
|---|---:|---|---:|
| published replication gate passes | 0.97 | yes | 0.001 |
| at least one n = 3 arm maintains ≥ 90% of both boxes | 0.45 | yes | 0.303 |
| every g < 1, n = 1 arm keeps G-high ≥ 90% | 0.35 | yes | 0.423 |
| some arm satisfies interp1 | 0.20 | yes | 0.640 |
| some arm satisfies interp2 | 0.35 | no | 0.123 |
| some arm satisfies interp3 | 0.45 | yes (solver-dependent arm only) | 0.303 |
| every n = 2 arm erases all four d = 100 inhibition paths | 0.60 | yes | 0.160 |
| all numerical gates pass | 0.85 | no | 0.723 |

Mean Brier 0.334 over 8 items, my worst on this line of work. The interp1 outcome is "yes" even without g0.8_n1,
since all three n = 3 arms satisfy it. The interp3 outcome depends only on g0.8_n1, so it is not a reliable "yes".

## Post hoc reading of the solver-robust arms (exploratory)

**n = 3 (strong NANOG self-activation), all three g values alike:**
- **Maintenance:** the relaxed pattern has G-high cells at G 2.15–2.17 / N 0.01, N-high cells at G 0.16 / N 3.08,
  and pooled ligand 0.46. That ligand is about 7× the published pattern's level, the side effect disclosed at
  registration.
- **Inhibition:** **5 units** turn every cell N-high (G ≤ 0.09). After release, all 16 cells settle in the stable
  uniform all-N-high state (G 0.18, N 3.04, F 0.87) and stay there. PrE-like cells are lost permanently after any
  tested inhibition length.
- **Excess ligand:** double dose for 100 units converts no N-high cell (N stays above 3.0), and the original pattern
  returns after follow-up.
- **Direction:** this is the direction of the late-embryo literature. Inhibition converts to Epi and the conversion
  persists after washout (Bessonnard et al. 2017); Epi cells are refractory to FGF (Xenopoulos et al. 2015).
- **Where it departs from the embryo:**
  - In embryos, conversion needs a minimum exposure (4–8 h, stage-dependent), while here the shortest tested pulse
    is already irreversible.
  - The persistence comes from the whole population falling into a single uniform N-high attractor. It is not a
    cell-autonomous memory in the cells that converted.
  - The effect is confounded with a 7- to 9-fold rise in N-driven ligand output.

**g1_n1 (published):** reproduces the earlier result: conversion during the challenge, then erasure to the uniform
coexpressing state.

**n = 2 arms:** N-high cells are lost during relaxation, into the N-rich coexpressing attractor that Part A
predicted. The g = 0.7 and 0.8 arms are solver-robust maintenance failures.

**g < 1, n = 1 arms:** the pattern is maintained. Short and medium challenges are absorbed (recovery 1 up to d = 20).
After d = 100, the population re-splits from an unstable near-uniform state, so the outcome is a draw seeded by
rounding error, not a deterministic readout. Characterising it needs a deliberate, seeded small perturbation and a
distribution over seeds.

## Part A (descriptive)

| Condition | n = 1 | n = 2 | n = 3 |
|---|---|---|---|
| zero source | g ≤ 0.8: only an all-N-high state, unstable as a population and to drift; g = 1: stable coexpressing state plus two unstable states | a stable N-rich coexpressing state (G 0.69–1.06, N 1.94–2.05) | a stable all-N-high state (G 0.18, N 3.04, F 0.87) |
| inhibition | stable all-N-high, N 1.848 | stable all-N-high, N 2.853 | stable all-N-high, N 3.855 |
| excess | stable all-G-high | stable all-G-high, an unstable state, and a coexpressing state that is stable at g = 0.7, unstable to drift at g = 1 and unstable at g = 0.8 | stable all-G-high, an unstable state, and a stable all-N-high state |

So at n = 3 under excess ligand, all-G-high and all-N-high populations are both stable. That bistability is why
N-high cells resist excess ligand.

## What follows

1. The registered study did not qualify. No conclusion from interpretation rules 1–5 is adopted.
2. Post hoc, the solver-robust n = 3 arms show that strong NANOG self-activation is enough, in this circuit, to give
   the literature direction (irreversible conversion to N-high, and N-high refractory to ligand). However, that
   comes with a 7–9× ligand confound and an all-or-nothing response to the shortest pulse.
3. A follow-up would need, each registered separately:
   - **ligand-rescaled n = 3 control arms** (the open choice declined at registration), to separate self-activation
     from ligand output;
   - **a seeded-perturbation replicate of the g < 1, n = 1 arms**, so that the post-release re-split becomes a
     distribution over seeds rather than a rounding-error draw, with solver agreement assessed in distribution;
   - **intermediate n (for example 2.5)** or a dose-duration grid, to look for a minimum exposure before conversion
     becomes irreversible, as in embryos.

## Limits

- Uncalibrated units; one 16-cell shared pool; two compositions; no division, mechanics, noise or stage.
- The arm-level gate split is post hoc.
- Part A is not a complete enumeration.
