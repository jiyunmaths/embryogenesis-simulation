# ligand-rescaled-self-activation-v1: assessment

Claude session, 21 November 2026. Protocol: `docs/ligand_rescaled_self_activation_protocol.json`.
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/ligand-rescaled-self-activation-v1`.

## Status: qualified

- Launched once as registered (2 workers, nice 19, single-threaded BLAS, `timeout 3600`). Wall time 13 min.
- All 320 paths completed, with no failures. Pins (121 files) were checked before launch and after completion: 0
  changed.

| Arm | Paths | Solver path | Box disagreements | Budget | Slack | Qualified |
|---|---:|---:|---:|---:|---:|---|
| g0.7_n3_L | 80 | 3.7e-10 | 0 | 2.5e-12 | 5.6e-16 | yes |
| g0.8_n3_L | 80 | 3.7e-10 | 0 | 3.3e-12 | 4.3e-16 | yes |
| g1_n3_L | 80 | 3.7e-10 | 0 | 1.0e-12 | 5.8e-16 | yes |
| g1_n3 (replication) | 80 | 7.3e-10 | 0 | 4.8e-12 | 1.3e-15 | yes |

- Replication: g1_n3 matches self-activation-plasticity-v1 g1_n3 on all 80 paths (difference 0.0).
- Part A residuals pass.

## Registered results

**Pool at relaxation end** (mean of four BDF sham paths):

| | Pool | Ratio to published |
|---|---:|---:|
| published reference (receptor-split corrected) | 0.0771 | — |
| each rescaled arm | 0.0802 | 1.04 |
| g1_n3 (unscaled) | 0.534 | 6.9 |

**Part B: identical in all three rescaled arms and in the unscaled replication arm**, to the reported precision:

| Readout | d = 5 | d = 20 | d = 100 |
|---|---:|---:|---:|
| G-high kept / N-high kept through relaxation | 26/26, 38/38 | | |
| c_GN = p_GN (R_GN = 1) | 1 | 1 | 1 |
| c_NG, p_NG, c_NG_double, p_NG_double | 0 | 0 | 0 |
| A | 1 | 1 | 1 |
| erasure after inhibition | 1 | 1 | 1 |
| recovery after excess / excess_double | 1 | 1 | 1 |

**Part A (rescaled arms):**
- zero source: one all-N-high state (G 0.001, N 3.849, F 0.135), stable as a population and to drift;
- inhibition: all-N-high (N 3.855, F 0.135), stable;
- excess: all-G-high (stable), an intermediate (unstable) and all-N-high (N 3.823, F 0.228, stable).

These match the design-stage map.

## Registered interpretation

- **Rule 1 holds in all three rescaled arms ("self-activation, not ligand").** Each qualifies, maintains both boxes,
  has A(d) = 1 with R_GN(d) = 1 at every d, and runs at a pool 1.04 times the published level. In this circuit, the
  late-embryo direction seen in the n = 3 arms comes from strong NANOG self-activation, not from the extra ligand:
  - ERK inhibition converts PrE-like cells to Epi-like cells, and the conversion persists after release;
  - Epi-like cells are refractory to excess ligand.
- **Rule 2 does not hold:** maintenance did not need the ligand.
- **Rule 3 does not hold:** no maintaining arm lost the direction.
- **Rule 4, exposure (descriptive):** p_GN(5) = 1 in every rule-1 arm. The shortest tested pulse is already
  irreversible.
- **Rule 5:** no differences across g.

## Forecast

| Item | p | Outcome | Brier |
|---|---:|---|---:|
| replication gate passes | 0.97 | yes | 0.001 |
| every rescaled arm qualifies | 0.80 | yes | 0.040 |
| at least one rescaled arm maintains ≥ 90% of both boxes | 0.50 | yes | 0.250 |
| some rescaled arm satisfies rule 1 | 0.45 | yes | 0.303 |
| every rescaled arm keeps fewer than half of G-high | 0.30 | no | 0.090 |
| p_GN(5) = 1 in every rule-1 arm | 0.60 | yes | 0.160 |
| all three rescaled arms give identical flags | 0.75 | yes | 0.063 |

Mean Brier 0.129 over 7 items. I underrated how robust the n = 3 behaviour would be to the ligand rescaling.

## Post hoc detail (exploratory)

Example arm g1_n3_L; the other rescaled arms are numerically identical in N to about 1e-14.

- **Relaxed pattern:**
  - alternating starts: G-high cells at G 1.98 / N 0.08, N-high cells at G 0.00 / N 3.85, pool 0.068;
  - long starts: G-high cells at G 2.09 / N 0.03, pool 0.093.
- **Inhibition, d = 5:** by the end of the pulse, G-high cells have G ≤ 0.08 and N ≥ 3.75. After release, all 16 cells
  settle at G 0.001 / N 3.849 with pool 0.135, which is the stable zero-source all-N-high state from Part A. Boxes are
  constant over the last 100 units.
- **Excess, double dose, d = 100:** during the challenge, G-high cells rise to G 2.16 while N-high cells stay above
  N 3.78 (pool up to 0.28). After release, every cell returns to its own relaxed level.
- **Mechanism, read from Part A:**
  - At n = 3, an all-N-high population is self-consistent even at a published-like pool, because N-high cells keep
    their own NANOG up regardless of ERK.
  - Under excess ligand, all-G-high and all-N-high populations are both stable, so existing N-high cells stay put
    while G-high cells stay G-high.
  - Inhibition pushes every G-high cell across into the N-high basin. On release the population is all-N-high, and
    that state is stable, so it stays.

## What this does and does not show

**Shows, within this model:**
- strong NANOG self-activation (vsn2 × 3) is enough for the late-embryo plasticity direction (irreversible PrE→Epi
  conversion under ERK inhibition, and Epi refractory to FGF);
- it does so at a published-like ligand pool;
- it holds independently of GATA6 self-activation strength over g = 0.7–1.0.

**Does not show:**
- **A minimum exposure.** Embryos need roughly 4–8 h of inhibition, depending on stage (Bessonnard et al. 2017).
  Here 5 units already converts every cell; no shorter pulse was tested.
- **Cell-autonomous memory.** Persistence is a population property: the whole pool lands in one uniform all-N-high
  attractor. The model has not been tested on whether a single converted cell among G-high neighbours would stay
  N-high.
- **Timing or stage.** There is no stage variable. The embryo's asymmetry is a late property, while this circuit has
  it from the start at n = 3. The early embryo, where FGF4 can convert cells to PrE (Yamanaka et al. 2010), is not
  represented.
- **Calibration.** vsn2 × 3 is a hand-set strength. It raises N to about 3.85, roughly twice the published N range.
  The boxes are absolute thresholds and still apply, but N levels are not comparable to any measurement.

## Suggested next questions (none registered)

1. **Exposure threshold:** inhibition durations below 5 (for example 0.5, 1, 2, 3, 4) in g1_n3_L. Is there a minimum
   exposure, and is conversion partial near it?
2. **Cell autonomy:** inhibit a subset of cells only (per-cell ERK scale) and test whether converted cells stay N-high
   among unconverted neighbours.
3. **Graded strength:** n between 1.5 and 3, to find where irreversibility appears, and whether there is a range with
   a finite minimum exposure.

## Limits

- Uncalibrated units; one 16-cell shared pool; four starting profiles but two compositions; no division, mechanics,
  noise or stage.
- The rescaling is one principled choice, not a measured FGF4–NANOG relation.
- Part A is not a complete enumeration.
