# NANOG and GATA6 timing in saved blastocyst histories

The faster adaptive clock advances sustained coexistence of the two profiles from **104–120 to 64–80 total cells** across the five coarse-step hybrid histories. In the faster runs, NANOG-high first persists at **56–60 cells** and GATA6-high at **64–72 cells**. The faster clock still favours NANOG-high earlier than the open mouse reference does, and the inferred fraction expressing both markers depends strongly on the threshold.

## Recount and definitions

Recounted 25 completed trajectories on 14 December. These include the original hybrid clock (`m1`, fourfold slowdown near balance, five coarse histories through time 27), its late and early fine replays (`m1f`, two histories through time 27, and `m1h`, five through time 17), the faster hybrid clock (`m2`, threefold slowdown with a narrower zone near balance, five coarse histories through time 27), and all eight paired blastocyst replays. The fourfold and threefold coarse hybrid batches use the same recorded mechanics settings. The saved artifacts do not establish exact source replay equivalence across those exploratory batches. Time here is in model units.

- **Strictly inside** uses the saved anatomical coverage mask. **Model ICM** uses the saved ICM class and can include exposed cells.
- **First persistent profile** is the first sample with at least one selected cell maintaining its saved high label for one model time unit. Follow all descendants by their binary lineage addresses if the cell divides during that window. The audit checks parent-to-daughter addresses on every transition. This short persistence readout follows marker state even if cells subsequently change compartment.
- **Sustained coexistence** is the first frame at which each high profile accounts for at least 10% of the selected population at every saved sample through the next model time unit. Stage means average samples within a history and then weight histories equally.

## When the profiles separate

Numbers give the total cell count at the first sustained event among strictly inside cells. The short fine runs end before any persistent high profile appears.

| Saved configuration | Step | Histories | First NANOG-high | First GATA6-high | Sustained coexistence |
|---|---:|---:|---:|---:|---:|
| Original hybrid clock | 0.125 | 5 | 80–92 | 104–116 | 104–120 |
| Original hybrid clock, full fine runs | 0.0625 | 2 | 76–84 | 104 | 104 |
| Faster hybrid clock | 0.125 | 5 | 56–60 | 64–72 | 64–80 |
| Paired control | 0.125 | 2 | 88–100 | 100–112 | 112 |
| Paired control | 0.0625 | 2 | 92–116 | 100–112 | 116–128 |
| Paired clearance | 0.125 | 2 | 84–100 | 96–112 | 108–112 |
| Paired clearance | 0.0625 | 2 | 92–116 | 100–112 | 116–128 |

The five faster-clock coexistence times are 19.0, 17.375, 17.0, 16.75 and 17.5 for histories 1311–1315. Their model-ICM coexistence range is also 64–80 cells. In the fine paired 1314 control and clearance runs, GATA6-high persists inside at 100 cells and NANOG-high inside at 116 cells. In the same records, the model ICM class contains the first persistent NANOG-high cell at 84 cells. Which profile appears first therefore depends on the sampled compartment in this history.

Four of five faster-clock histories maintain both labels in at least 10% of the strict-inside cells by 68 cells. In history 1311 sustained coexistence begins at 80 cells. For the first persistent NANOG-high lineage in histories 1312 and 1315, the one-unit window includes division and both daughters retain the profile. No first persistent GATA6-high lineage divides during its one-unit window.

## Mean marker counts by stage

Entries give NANOG-high / GATA6-high / unresolved. The intervals include their lower endpoint. The 120+ column covers all subsequent saved stages through time 27.

| Configuration | Compartment | 32–63 | 64–89 | 90–119 | 120+ |
|---|---|---:|---:|---:|---:|
| Original hybrid, coarse | Inside | 0 / 0 / 12.3 | 0.2 / 0 / 18.2 | 5.7 / 0.9 / 16.2 | 10.1 / 9.6 / 8.7 |
| Original hybrid, coarse | Model ICM | 0 / 0 / 12.3 | 0.5 / 0 / 22.9 | 8.3 / 1.3 / 22.4 | 15.7 / 12.8 / 10.9 |
| Original hybrid, full fine | Inside | 0 / 0 / 11.9 | 0.6 / 0 / 13.7 | 3.9 / 1.4 / 14.2 | 9.5 / 10.9 / 10.3 |
| Original hybrid, full fine | Model ICM | 0 / 0 / 13.8 | 1.7 / 0 / 23.7 | 9.4 / 2.6 / 24.0 | 16.0 / 13.5 / 13.6 |
| Faster hybrid | Inside | 0.2 / 0 / 12.3 | 6.2 / 3.7 / 8.0 | 9.5 / 9.9 / 3.6 | 12.3 / 13.4 / 1.6 |
| Faster hybrid | Model ICM | 0.3 / 0 / 12.1 | 8.7 / 4.6 / 10.0 | 13.5 / 13.8 / 4.3 | 18.9 / 17.8 / 1.8 |

The faster hybrid gives **36.5% NANOG-high, 18.5% GATA6-high and 45.0% unresolved** in the 64–89 model ICM class. At 90–119 cells those fractions are **42.6%, 43.3% and 14.1%**. The open mouse reference instead has about **17% NANOG-dominant and 35% GATA6-dominant** at 64–90 cells, and about **38% and 50%** at 90–120 cells. The earlier imbalance remains reversed in the faster model. [Mouse census and marker targets](mouse_blastocyst_targets.md)

Unresolved labels pool cases the classifier cannot call. A separate coexpression proxy requires both normalized levels to exceed a threshold. In faster hybrid model ICM cells the proxy is **25.4% or 3.0%** at 64–89 cells at the 0.75 and 1.0 thresholds respectively, and **10.6% or 0.0%** at 90–119 cells. The experimental double-positive fractions are 46.7% and 10.7% in those bins. These thresholds use normalized simulated levels with no calibration to the two staining channels, so agreement at one threshold provides limited evidence for matching double-positive timing. Hybrid marker levels were saved to three decimals. The pinned paired replays store threshold counts directly. [Mouse census and marker targets](mouse_blastocyst_targets.md)

Reproduce the full per-history tables with `python -m benchmarks.mouse_blastocyst_marker_timing`. The script reads the saved histories and reports counts, fractions, onset times and the addresses of the first persistent lineages. [Scorer](../benchmarks/mouse_blastocyst_marker_timing.py)
