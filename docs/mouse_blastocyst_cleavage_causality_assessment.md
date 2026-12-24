# Cleavage exposure in the original inner cell lineages

The native cleavage fit exposed previously covered cells at the instant of division. The local placement rule prevented all newly exposed cells in the two studied cohorts at both cuts and timesteps. The longer coverage gains were mixed. Each test began from a qualified time-9.5 state, ran with full pumping through time 11, and reproduced its archived same-clock control. [Protocol](mouse_blastocyst_cleavage_causality_protocol.md)

## Exposure at the cut

- **1313.** The undivided dry inner cell `01111` contacted a dividing mother at the checkpoint. It acquired an exterior face at the native time-9.5 refit. It remained covered throughout the pump-on delay and acquired an exterior face as soon as the cut was made at 9.75, at both timesteps. The local split kept it covered through the window. This establishes an exposure caused by the cleavage update in this history.
- **1314.** The first native refit exposed both daughters of `10111`, which was inside at the checkpoint and outside the original dry cohort. In the delayed arm the mother itself reached the surface by time 9.625, before its delayed division. Local placement spared both daughters at the instant of the first cut, then they became exposed by 9.5625. At the second native refit, the dry inside families `10100` and `11111` both lost coverage at both timesteps. The delayed second cut exposed both at 0.0625 and `10100` at 0.03125. Local placement spared both dry families at the second refit. The second-cut histories already differ because of the earlier intervention.

Starting daughters at one eighth of their native separation reduced the first cut's normalized change in contact area from **10.89% to 1.01%** in 1313 and **9.36% to 0.78%** in 1314 at both timesteps. At the second cut the native range was 4.59–15.82% and the local range was 0.50–0.83%. Contacts are collapsed back onto the original maternal addresses and sister interfaces are excluded from these comparisons. Local fits retain every thresholded interface except for one loss and one gain at the first 1314 cut. No fit moved the cavity through the enclosure correction. Undivided generator positions, cavity water, maternal target volume and chemical amounts were conserved at each cut.

## Coverage through two wet cuts

Families counted as continuously covered have all living descendants inside at every saved sample and immediate cut fit. These counts include the original dry 32-cell inside cohort. All arms end at 40 total cells.

| History | Timestep | Dry families covered continuously, native / delayed / local | Dry-cohort descendants inside at time 11, native / delayed / local |
|---|---:|---:|---:|
| 1313 | 0.0625 | 5 / 5 / 6 of 12 | 8 / 8 / 7 of 13 |
| 1313 | 0.03125 | 5 / 4 / 6 of 12 | 8 / 8 / 7 of 13 |
| 1314 | 0.0625 | 3 / 3 / 4 of 8 | 5 / 5 / 6 of 11 |
| 1314 | 0.03125 | 3 / 3 / 3 of 8 | 5 / 4 / 5 of 11 |

The checkpoint-covered cohort ends with one extra inside descendant in the local arm in three of four comparisons and the same count in the remaining one. A family can recover coverage later or be replaced in the overall inside census by another family. The continuous and endpoint scores capture those distinct outcomes.

## Audit and scope

All 12 branches pass the water, ligand, fitted volume and sampled containment checks. Paired cavity volumes at the same age agree to within 10⁻¹² pL. The native branches reproduce all saved cell addresses, coverage masks and marker calls in the archived continuations. The recorded checkpoint digest matches for both clocks within each history. The independently written scorer reproduces the exposure counts from the raw cell addresses and exterior faces. Its diagnostic code changed between launch and the final audit. The simulation-source hashes match their launch records.

The intervention changes daughter placement in an instantaneous power-cell split and keeps the same later mechanics and polarity inheritance rule. The results establish the immediate mechanism in the simulated window, with mixed effects on durable coverage. The data are in `mouse-blastocyst-cleavage-causality-v1` on the project data drive. [Independent scorer](../benchmarks/mouse_blastocyst_cleavage_causality_score.py)
