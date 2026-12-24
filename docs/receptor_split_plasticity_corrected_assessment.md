# receptor-split-plasticity-v1-corrected: assessment

Claude session, 21 November 2026. Protocol: `docs/receptor_split_plasticity_corrected_protocol.json` (inherits
`docs/receptor_split_plasticity_protocol.json`). v1 failure: `docs/receptor_split_plasticity_assessment.md`.
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/receptor-split-plasticity-v1-corrected`.

## Status: qualified

- Launched once as registered: 2 workers, nice 19, single-threaded BLAS, `timeout 3600`.
- All 320 Part B paths and 24 dynamic-confirmation paths completed, with no failures.
- Pins (33 files) were checked before launch and after completion: 0 changed.

| Gate | Value | Limit |
|---|---:|---:|
| solver path (normalised) | 1.12e-8 | 1e-6 |
| BDF/Radau box disagreements | 0 | 0 |
| ligand budget (relative) | 2.27e-12 | 1e-9 |
| physical box slack | 1.7e-15 | 1e-9 |
| continuation residual | 8.9e-14 | 1e-10 |
| branch continuity (max adjacent state change) | 0.039 | 0.05 |

## Registered results

### Part A (uniform branch through the reference)

Every variant has exactly one recorded fold, upward, and no downward fold, so the branch reaches source 0. The
determinant sign is −1 throughout.

| Variant | Window found by the registered grid | Fold | Max differing rate |
|---|---|---:|---:|
| published | 0.0051237–0.0052028 (5 points) | 0.0052149 | 0.071 |
| fgfr1_constant | 0.0053853–0.0054057 (1 point) | 0.0054104 | 0.044 |
| fgfr2_constant | 0.0051608–0.0052195 (2 points) | 0.0052277 | 0.040 |
| constant | none | 0.0054277 | — |

Dynamic confirmation at each window midpoint gives the same result for both solvers and all four seed profiles.
Contrast grows at a fitted rate of 0.027–0.029, and every path ends in 2 distinct cell states:
- **published and fgfr2_constant:** a G-high/coexpressing split. alternating profiles end 8:8 and long profiles end
  5:11 (G-high : unresolved), so the proportion follows the seed, as in identity-window-hold-v1.
- **fgfr1_constant:** no box membership. G stays at 1.69–1.72 in every cell, while N splits into 0.24 vs 0.71 (or
  0.68). This is an N-level split within one G-dominant population, not two cell types.

### Part B (BDF primary; Radau identical in every box)

**Maintenance through 600 units of relaxation**, pooled over four starts (26 G-high and 38 N-high cells at the start):

| Variant | G-high kept | N-high kept | Relaxed state |
|---|---:|---:|---|
| published | 26/26 | 38/38 | pattern kept |
| fgfr1_constant | 0/26 | 16/38 | G-high cells become G 1.58 / N 0.91 (coexpressing) |
| fgfr2_constant | 0/26 | 0/38 | all cells uniform, G 1.01 / N 1.47 |
| constant | 0/26 | 0/38 | all cells uniform, G 1.07 / N 1.43 |

**Plasticity (published only; the other three have no G-high denominator):**

| d | p_GN | p_NG | p_NG_double | A |
|---:|---:|---:|---:|---:|
| 5 | 0 | 0 | 0 | 0 |
| 20 | 0 | 0 | 0 | 0 |
| 100 | 0 | 0 | 0 | 0 |

- For fgfr1_constant, p_NG = p_NG_double = 0 at every d, so A is undefined.
- For fgfr2_constant and constant, A is undefined.
- Boxes are constant over the last 100 units of every follow-up.

## Registered interpretation

- **Rule 4 applies to fgfr1_constant, fgfr2_constant and constant.** Each keeps fewer than half of at least one
  original box through relaxation. The two-state profile depends on both receptor feedbacks: fixing either term at
  its reference value destroys G-high maintenance. Their A(d) is not interpreted.
- **Rule 2 applies formally.** No variant gives A(d) > 0, so the registered next step is to test G autoactivation
  strength. However, only one variant (published) could be interpreted, so the evidence that "the lock is not in the
  receptor law" is weak. The post hoc analysis below shows that published A = 0 is not a lock.
- Rules 1 and 3 do not apply.

## Forecast

| Item | p | Outcome | Brier |
|---|---:|---|---:|
| fgfr1_constant keeps both boxes in at least 90% of cells | 0.40 | no | 0.160 |
| published p_GN(100) ≥ 0.5 | 0.40 | no (0) | 0.160 |
| published A > 0 for some d | 0.35 | no | 0.123 |
| fgfr1_constant A > 0 for some d, if scorable | 0.50 | not scorable | — |
| fgfr1_constant p_GN(100) above published | 0.55 | not scorable (no denominator) | — |
| every variant keeps G-high cells under inhibition, d = 5 | 0.70 | yes | 0.090 |
| all numerical gates pass | 0.85 | yes | 0.023 |

Mean Brier over the 5 scorable items is 0.111. The d = 5 item is true for published (26/26 back in the G-high box
after follow-up) but vacuous for the other three variants, which have no G-high cells left after relaxation. The
outcome "G-high" was read at the end of follow-up, the protocol's endpoint for box readouts.

## Post hoc analysis (not registered; exploratory)

### 1. Published A = 0 means erasure, not a lock

Pooled cell counts for the published law, read at challenge end and at follow-up end:

| Challenge | d | G-high → N-high at challenge end | N-high → G-high at challenge end | At follow-up end |
|---|---:|---:|---:|---|
| inhibit | 5 | 0/26 | 0/38 | original pattern back |
| inhibit | 20 | 26/26 | 0/38 (stay N-high) | all 64 cells unresolved |
| inhibit | 100 | 26/26 | 0/38 | all 64 cells unresolved |
| excess | 5 | 0/26 | 0/38 | original pattern back |
| excess | 20 | 0/26 | 22/38 | all 64 cells unresolved |
| excess | 100 | 0/26 | 38/38 | all 64 cells unresolved |
| excess_double | 5 | 0/26 | 0/38 | both long (5:11) starts erased, both alternating starts back |
| excess_double | 20 | 0/26 | 38/38 | all 64 cells unresolved |
| excess_double | 100 | 0/26 | 38/38 | all 64 cells unresolved |

- Every "unresolved" end state in all 26 erased published paths is one uniform coexpressing state, G 0.960 /
  N 1.501, with ligand 0.0585.
- **Both directions can be converted while the challenge lasts.** Complete inhibition turns every G-high cell N-high
  by d = 20; excess ligand turns N-high cells G-high, with more cells at longer duration or higher dose.
- **No conversion survives release.** After any challenge of 20 units or more, the whole population falls into the
  uniform coexpressing attractor, which also exists at zero external source. The patterned withdrawal endpoint and
  this uniform state coexist, and a strong enough challenge moves the population from one basin to the other.
- **This contradicts the experimental picture in two ways.** In embryos, cells converted by inhibition stay Epi after
  washout (Bessonnard et al. 2017), and Epi→PrE conversion does not occur (Xenopoulos et al. 2015). The published
  circuit has neither irreversibility nor asymmetry: it converts either way and then forgets.

### 2. Every variant has a window; "has a window" was a grid artefact

Scanning the tracked branch in 1e-7 steps over the last 6e-5 below each fold:

| Variant | Window (fine scan) | Width | Gap from upper edge to fold |
|---|---|---:|---:|
| published | ends at 0.0052029 | 7.9e-5 | 1.2e-5 |
| fgfr1_constant | 0.0053853–0.0054058 | 2.0e-5 | 4.6e-6 |
| fgfr2_constant | 0.0051609–0.0052195 | 5.9e-5 | 8.2e-6 |
| constant | 0.0054055–0.0054247 | 1.9e-5 | 3.0e-6 |

- The fgfr1_constant and constant windows are narrower than the 2.5e-5 grid step, so detecting them depended on
  where the grid points fell:
  - the corrected grid (multiples of 2.5e-5) has a point inside the fgfr1_constant window but none inside the
    constant window;
  - v1's offset grid did the reverse; it missed fgfr1_constant by 3e-7.
- The two registered "has a window" forecast items therefore measured grid placement, not biology. v1's provisional
  "fgfr1_constant: no window" was wrong (the v1 assessment now carries a correction note).
- The design premise that the window depends on the NANOG-repressed receptor term is also wrong:
  - it was based on one eigenvalue at source 0.00516, where fgfr1_constant's rate is −0.208;
  - removing either feedback moves the fold and narrows the window, but every receptor law keeps a fold-adjacent
    symmetry-breaking window;
  - every window ends 3e-6 to 1.2e-5 below the fold, a distance of 0.06–0.23% of the source.

## What follows

1. Within this circuit, receptor wiring is not the missing ingredient for experimental-direction plasticity:
   - the published law converts both ways and then erases the pattern;
   - the literature-motivated FGFR1-constant law cannot maintain G-high cells at all.
2. The registered next step, a test of G autoactivation strength, stands. The post hoc result sharpens what it must
   deliver:
   - a G-high state that collapses under inhibition into an N-high state which survives release;
   - an N-high state that does not convert under excess ligand.

   That needs an N-high state that is stable on its own at zero source, and the uniform coexpressing attractor must not
   capture the population after release.
3. Window and fold claims for this circuit should come from fold-aware fine scans or pseudo-arclength continuation,
   not fixed grids.

## Limits

- Uncalibrated units. One 16-cell shared pool. Four starting profiles but two compositions.
- No division, mechanics, noise or stage.
- The post hoc tables reuse the saved readouts. Nothing was re-run or changed after the outcomes.
