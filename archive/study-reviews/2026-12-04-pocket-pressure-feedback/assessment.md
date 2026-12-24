# Stronger curvature and longer-range drainage jointly select one pocket

In history 1314, a fourfold curvature term raised the final leading pocket share from **32.5% to 53.7%** with retained local drainage. In the all-pairs transport control, the same pressure law produced a single winner holding **99.9%** of the water throughout t=31–36 at both hydraulic settings. The all-pairs control at nominal curvature left three pockets sharing the water almost equally. Neither retained local links nor ideal connectivity at the nominal pressure law produced single-pocket dominance.

| Added transport | Curvature multiplier | Last substep with a wet-to-wet bridge | Wet pockets at t=36 | Leading individual share at t=36 | Minimum leading individual share during t=31–36 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Retained local links | 1× | 35.495–35.498 | 6 | 32.5% | 30.6% |
| Retained local links | 2× | 30.665–30.675 | 4 | 39.3% | 36.9–37.0% |
| Retained local links | 4× | 24.040–24.055 | 3 | 53.7% | 47.5% |
| Ideal all-pairs links | 1× | Through the endpoint | 3 | 34.3% | 34.3% |
| Ideal all-pairs links | 4× | 29.330–29.348 | 1 | 99.9% | 99.9% |

The all-pairs 4× winner was the same pocket on both settings, at contact 010110–100000. It first exceeded 80% between the samples at t=28 and t=28.5, and its share never fell below 99.88% during the final five time units. There were no exterior crossings or physical neck failures. The all-pairs links are ideal hydraulic connections with no geometric neck or stored water. The result establishes a single-pocket winner in a counterfactual exchange network. No run passed the geometrically resolved persistent merger criterion.

## What limits local coarsening

The nominal law has a nonmonotone local pressure–volume curve. A small volume transfer at fixed total water and marker bias probes the sum of the two local slopes. A positive sum means the recipient's pressure rises relative to the donor and tends to reverse the exchange. The audit uses the post-floor slopes, setting them to zero where the pressure floor is active. This is a local flux sign and does not include bath, solute or geometry responses.

On the original retained local graph, the largest lobe had a positive local slope by t=30. On the finer setting its free volume was 0.259 and its slope was +0.025, but the remaining hydraulic link joined two different lobes, with slopes −1.921 and −0.652. Every hydraulically linked pair had a nonpositive restoring slope sum after t=18. The final six lobes were disconnected. The nominal run therefore provides evidence of lost connectivity rather than a restoring pairwise pressure balance among the late connected lobes. At 4× curvature, stronger early redistribution left fewer survivors, and the last local wet-to-wet flow path closed earlier, at about t=24.

The all-pairs nominal control maintained exchange while the surviving lobes grew into the positive-slope regime. At t=35.5 the three largest volumes were about 0.268, 0.296 and 0.297 model water units at either setting. All three pressure slopes were positive, from about +0.084 to +0.249, and their pressures differed by less than 0.005 model pressure units. This is consistent with the model stabilizing a state with three nearly equal survivors when drainage remains available. The 4× control changed the curvature feedback and selected one winner instead.

## Scope and checks

The ten replays used the same saved 0.5-step geometry, cell inputs and active pumping. In each modified arm the additional curvature term started at t=18 and was zero at each pocket's restart volume. Anchors persisted for surviving contacts. The original total-volume confinement and pressure floor stayed active. The nominal and modified trajectories matched through the restart, and the nominal retained controls reproduced the previous replay exactly on their shared outputs. The all-pairs control distributes 0.08 added conductance per wet terminal across its eligible neighbors. Its links and effective row sums can differ from those of the local graph. The curvature multipliers, per-contact restart anchors and ideal links are sensitivity assumptions without physical calibration.

Analytic derivatives matched finite differences to within 4.8×10⁻⁹ across the restart tests. Maximum replay water and solute balance errors were below 6.0×10⁻¹⁵ and 4.9×10⁻¹⁵, respectively. The last hydraulic connection times and endpoint outcomes agreed across substeps 0.005 and 0.0025 with their paired slit resolutions. No retained local condition met the registered gate for a live developmental rerun.

The figure uses the finer hydraulic setting. Short marks at the bottom of the left panel indicate when the final retained local wet-to-wet link was available.

[Protocol](protocol.md) · [Audited results](summary.json) · [Pressure checks](pressure_checks.json) · [Trajectory figure](pressure_feedback.png)
