# Cavity sensing: assessment

Claude session, 7 December 2026. Study `blastocyst-cavity-sensing-v1`, [protocol](blastocyst_cavity_sensing_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-sensing-v1/` (`summary.json`, `verification.txt`, `runs/`). Shape feedback was on in every arm (moving cells, cavity body, shell envelope).

## Result

**Letting cells read the cavity directly changes no fate when the cells also take up what they read. Only the unphysical no-uptake case begins to move cells, in 2 of 5 histories, and then only from NANOG-high to undecided by t = 42.**

- All 30 runs complete. 9 of 10 forecasts on the right side, Brier 0.141. The independent verifier matches.
- The cavity is the same in every arm (206–226 pL at t = 42): reading it does not feed back on shape.

| Arm | Enrichment at t = 42 | Highest level any cell reads | Cells changed (per history) |
|---|---|---|---|
| `plain` | 1.00–1.01 | – | 0, 0, 0, 0, 0 |
| `even` | 1.00–1.01 | – | 0, 0, 0, 0, 0 |
| `face_only` | 0.98–0.99 | – | 0, 0, 0, 0, 0 |
| `apical` (with uptake) | 1.03–1.20 | 4.0–4.9 | 0, 0, 0, 0, 0 |
| `apical_no_uptake` | 1.21–1.39 | 4.7–5.3 | 0, 0, 10, 12, 0 |

## Forecasts

| | Statement | p | Outcome |
|---|---|---|---|
| D1 | All 30 runs complete | 0.75 | true |
| D2 | `plain` changes no cell | 0.90 | true |
| D3 | `even` ≤ 2 cells in every history | 0.75 | true (0) |
| D4 | `face_only` ≤ 2 cells in every history | 0.65 | true (0) |
| D5 | `apical_no_uptake` enrichment ≥ 1.2 in every history | 0.65 | true (1.21–1.39) |
| D6 | `apical_no_uptake` changes ≥ 3 cells in ≥ 4 of 5 | 0.55 | **false** (2 of 5) |
| D7 | Every changed cell faces the cavity and was NANOG-high | 0.50 | true (22 of 22) |
| D8 | `apical` enrichment below `apical_no_uptake` | 0.85 | true |
| D9 | `apical` ≤ 2 cells in every history | 0.50 | true (0) |
| D10 | GATA6-high over-represented at the cavity in ≥ 4 of 5 | 0.45 | false (2 of 5), as the lower-probability side forecast |

## What the runs show

- **Uptake costs the cavity about 0.15–0.2 of enrichment.** With directed secretion and slow exchange the cavity reaches 1.21–1.39 times its neighbours without uptake and 1.03–1.20 with it.
- **The changes that do occur are the expected direction but incomplete.** All 22 changed cells face the cavity, were NANOG-high, and are undecided at t = 42; none is GATA6-high yet. Their NANOG has fallen to 0.70–0.76 of its no-cavity value at the lowest.
- **Not enriching, reading alone does nothing.** `even` and `face_only` leave readings within 2% of the cells' own level.

## Post hoc (not registered)

- The two histories with changes (1313, 1314) are the two where some cell read above about 5.2 from t = 30 onward; the first cells left the NANOG-high class at t = 39.6 and 37.6. The other three reached 4.7–5.2 only near the end. This matches the upper edge of the one-cell bistable window (5.17), crossed slowly.
- In 1313 and 1314 the highest reading stops rising after t = 36 (5.30 → 5.22–5.27), consistent with converting cells secreting less. Whether the conversion completes or stalls was not run.
- With uptake, the highest reading is still rising slowly in three histories at t = 42 (for example 4.71 → 4.89 in 1314) and flat or falling in two. It is 6–23% short of 5.17.
- In every arm the GATA6-high share of the cells facing the cavity is high at t = 24 (0.65–0.94, against 0.33–0.54 elsewhere) and washes out as the cavity comes to face 41–48 of the 64 cells. The early excess is set where the cavity opens, not by signalling. The coupled-objectives scorecard study tests that.

## What this means

- The model has no route by which a physically consistent cavity (cells take up what they read) changes fates within the time run. The cavity → identity link is absent with present ingredients; it appears only as an upper bound.
- The margin is not large: the resting level (about 4.55) sits 14% below the upper edge. A cavity ligand that is not consumed by the reading cells (for example a second, cavity-specific signal), or cells nearer the edge, would give conversion of facing NANOG-high cells, which is the direction reported for embryos (from memory, unverified).

## Limits

- One step (0.125); runs stop at t = 42 with conversion under way in two histories.
- κ = 5, σ = 5 and exchange × 0.1 are illustrative.
- By t = 42 the cavity faces two thirds or more of all cells, so "facing" barely discriminates; the model has no outer layer separating the cavity from most of the inner cells.
- Envelope constants and filling rate are unverified.
