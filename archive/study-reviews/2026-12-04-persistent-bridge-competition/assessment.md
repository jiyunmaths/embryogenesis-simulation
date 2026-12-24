# Persistent local bridges restore competition after pockets drain

At the strong curvature setting from the previous study, **a single pocket can capture the fluid using only local paths**. The path network has nearest-neighbor edges. Water can reach distant pockets through intermediate junctions after the intermediate pockets have drained. When all those paths close as pockets empty, no tested conductance produced dominance. A weaker persistent connection can work given more time.

![Seed counts for the conductance and persistence sweep, with example time courses](persistent_bridges.png)

The left panel uses the 12 matched seeds at curvature ratio 10. On the right, the three traces use the same initial fluctuation. The horizontal line indicates the 80% criterion and the vertical line the primary deadline at time 300.

## Which connections were sufficient?

The reported successes meet the three-observation rule and hold dominance over the last ten samples. Conductance is relative to the normalized direct network. Every row began with the same apertures for a given initial conductance.

| Fraction of bridge conductance retained when a pocket drains | Lowest tested initial conductance with 12/12 dominant by time 300 | Additional result |
|---:|---:|---|
| 0% | None through 3 | No dominant seed at any tested conductance |
| 1% | None through 3 | 9/12 at conductance 3 |
| 10% | 1 | 8/12 at 0.3 |
| 100% | 0.3 | 11/12 at 0.1 and 8/12 at 0.03 |

With fully persistent bridges, all 12 seeds at conductance 0.3 ended with a single wet pocket. They crossed the dominance criterion between times **23 and 113**. At weaker conductance 0.01, the fraction rose from **1/12 at time 300 to 12/12 at time 3000**, and all surviving fluid ultimately sat in one pocket within that window. Even conductance 0.003 reached dominance in **10/12** by time 3000. The paired closing-bridge controls at 0.003, 0.01 and 0.03 still had three isolated pools in **36/36** extended runs. Their largest pockets held **39.6–45.7%** of retained water.

Like the earlier closed experiment, the outcome also depended on the pressure law. At curvature ratio 4 and fully persistent bridges, every run kept three connected wet pockets and no pocket reached 80%, even with conductance 3. At curvature ratio 16, fully persistent bridges at conductance 0.03 already gave a single survivor in all 12 seeds. Strong local connections can overcome separation between surviving pockets. Coexistence can persist while the pockets remain connected when the pressure feedback itself is weaker.

At curvature ratio 10, conductance 0.3 and fully persistent bridges, the eventual winner was the initial leader in **5/12** seeds. The surviving direction depends on how the initial volume differences interact with the local flow network. The candidate radius was supplied by the prior synthetic study.

## What the comparison holds fixed

Both bridge arms share the original pressure law, initial volumes, osmolyte concentration, local edge layout and direct exchange. They differ in how much of the bridge conductance survives when volume near the edge drops below 0.02. Pressure at an intermediate junction follows conservation of incoming and outgoing water. The junction can carry water to a third contact without refilling the pocket at its own site. The bridge has negligible storage, and the closed calculation holds total water fixed. [Governing equations](method.md)

The initial symmetry check exposed a tiny residual from solving for absolute junction pressures. We switched to pressure relative to a common reference and reran the full panel. Exactly equal pocket volumes now yield identically zero flow. The corrected uniform controls stayed exactly uniform. No-bridge runs reproduced the previous nearest-neighbor result. A three-junction series check gave the predicted flow of 1/3 in model units past an empty middle pocket and zero when both links to it closed.

All **566** cases completed. Six tighter, independent BDF solves reproduced dominance timing and endpoint classifications. Leading-share differences were below 6.4 × 10⁻⁹. The maximum mass error was below 1.2 × 10⁻¹¹ for water and 1.7 × 10⁻¹¹ for osmolyte, using the invariant equal concentration. Sampled junction imbalances were below 5.3 × 10⁻¹⁴.

This test shows how local paths can complete coarsening without imposing a direct connection between every pair of pockets. The bridge persistence and strong curvature are model assumptions. The test does not determine actual slit widths or whether the connections stay open under ongoing pumping or moving walls. It uses a synthetic geometry with no image inputs.

[Registered design](protocol.md) · [Model equations](method.md) · [All endpoint scores](scores.csv) · [Dynamics and source hashes](results.json) · [Verification](verification.json)

Run `python run.py`, `python verify.py`, and `python figure.py` with the project scientific Python environment and one OpenBLAS thread per worker.
