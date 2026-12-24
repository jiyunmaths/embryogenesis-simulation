# CPU results for the coexpressing circuit with dynamic FGF4

The fixed Bessonnard–De Mot reconstruction formed sustained double-positive states and both marker profiles at its native full dose. At the same receptor gain, half secretion produced a shorter double-positive passage and no GATA6-dominant cells in any of the twenty primary histories, even through the extended endpoint.

The [protocol](coexpressing_circuit_dynamic_fgf4_protocol.md) compares full, half and zero FGF4 production with the same initial FGF4 stock. Each cell produces FGF4 in response to its current NANOG level. The local ligand decays and cells read the current ligand of themselves and four neighbors. The scoring rule requires both markers to exceed fixed floors for double positivity. Each endpoint profile requires a positive marker and tenfold dominance over the other marker. A grid counts as mixed when at least two cells of each profile persist for the final five circuit units.

| Panel | FGF4 production | Median longest interval with a double-positive majority | Grids with both persistent profiles at t=100 | At t=200 |
| --- | ---: | ---: | ---: | ---: |
| Native gain and fixed sensitivity variation | Full | 24.15 | 20/20 | 20/20 |
| Native gain and fixed sensitivity variation | Half | 10.60 | 0/20 | 0/20 |
| Native gain and fixed sensitivity variation | Zero | 8.95 | 0/20 | 0/20 |
| Native gain and one initial 0.1% ligand fluctuation | Full | 85.50 | 20/20 | 20/20 |
| Native gain and one initial 0.1% ligand fluctuation | Half | 10.70 | 0/20 | 0/20 |
| Gain 1.5 and fixed sensitivity variation | Full | 16.10 | 20/20 | 20/20 |
| Gain 1.5 and fixed sensitivity variation | Half | 6.95 | 11/20 | 20/20 |

The native full-dose range was 20.2–32.9 units. All twenty histories passed the 15-unit duration screen. At half dose, every history reached a double-positive majority, and its duration was 9.7–12.0 units. All twenty fell short of the duration screen. Counting double positives with 15% or 25% marker floors preserved this result. A CPU recount of every sampled time at native half dose confirmed zero GATA6-dominant cells through t=200. The native zero-production control transiently coexpressed both markers while its initial ligand stock decayed. These durations are in the reconstruction's own circuit units. A conversion to intact-embryo time requires separate calibration.

With one small initial fluctuation at full dose, all grids passed a much longer coexpression stage and then formed both profiles. The exactly uniform full-dose control stayed uniformly double-positive through t=200 in both solvers. At half dose, the single-fluctuation and exactly uniform controls ended uniformly NANOG-dominant. Separately, at the previously scanned gain of 1.5, half dose reached both profiles in every grid by t=200. Its double-positive majority lasted only 6.8–7.2 units. This gain comparison shows a trade-off within the reconstruction.

At native gain and t=100, the median of the grid-mean ligand readouts was 0.06983 at full dose and 0.06929 at half dose, despite their different compositions. The perturbation halves secretion capacity. Actual production and ligand readouts also depend on the evolving NANOG states. The comparable endpoint ligand values leave room for different exposure histories during formation.

All 142 trajectories passed the physical-state and ligand inventory checks. LSODA and Radau passed all 16 paired audit comparisons. Their largest sampled state discrepancy was 5.93e-7 and the largest normalized ligand inventory residual was 9.25e-9. Timelines were scored at intervals of 0.1 unit. The test uses a fixed 25-cell grid with neighbor-averaged reception. Transfer to growing tissue and to measured embryo marker durations remains unverified.

Output directory: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coexpressing-circuit-dynamic-fgf4-v1/`. It contains the pinned registration, per-history summary and sampled trajectories for the audited histories.
