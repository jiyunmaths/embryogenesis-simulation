# Can exposed inner lineages re-enter after cavity deflation?

The experiment follows the same original inner-cell addresses in radial histories 1311 and 1313 at timesteps 0.125 and 0.0625, with 64 cells throughout the intervention. The primary cohort was interior during original filling near 270 pL and exposed in both fresh arms near 448 pL. The arms begin at t = 34.5. The deflation arm withdraws water and its share of well-mixed cavity ligand, lands at 270 pL at t = 40.875, and holds through t = 47.25. The control holds near 448 pL over the same ages. Geometry, ligand exchange and gene regulation evolve in both arms.

Re-entry requires fully interior positions at consecutive samples spanning at least one model time unit. The primary readout also requires the interior spell to continue through the common endpoint. Transient and unconfirmed re-entries are reported separately.

## Original lineages that recovered coverage

All members of the primary cohort were interior at the archived first crossing of 270 pL, at t = 28.125 and 271.33–271.48 pL. They were all exposed at the start of the new arms.

| History | Timestep | Tracked lineages | Sustained through endpoint after deflation | Sustained through endpoint at 448 pL | Total cells inside, original 270 pL → deflated endpoint |
|---|---:|---:|---:|---:|---:|
| 1311 | 0.125 | 5 | 0 | 0 | 9 → 1 |
| 1311 | 0.0625 | 7 | 3 | 0 | 10 → 9 |
| 1313 | 0.125 | 7 | 2 | 0 | 11 → 6 |
| 1313 | 0.0625 | 4 | 0 | 0 | 7 → 4 |

In coarse 1311, `001101` re-entered at t = 40.375 and 283.57 pL, then became exposed again after t = 44.5 on the fixed-volume plateau. In fine 1311, `000000`, `010001`, and `100011` recovered during shrinkage and stayed inside, with starts at 432.46, 381.71, and 322.21 pL respectively. In coarse 1313, `001100` recovered at 427.20 pL and `000011` recovered at 270 pL after the plateau began. Fine 1313 showed no sustained reversal in this cohort.

The broader set of original inner lineages exposed at 448 pL included cells that were already exposed at the original 270 pL crossing. Its durable re-entry counts after deflation were 0/17, 6/18, 3/18, and 2/20 in table order. The corresponding 448 pL controls had zero durable re-entries. In fine 1313, both durable re-entries belonged to this broader cohort. The count of interior cells can therefore rise without reconstructing the earlier group.

Returning to 270 pL permitted durable recovery for some lineages and left most of the original coverage unrestored over the 6.375-unit plateau. Recovery of a particular lineage did not reproduce at both timesteps within either history. The results show path dependence in the coupled model over the tested interval. The deflated tissue is older than the archived expanding tissue and evolves under the declared removal of water and cavity ligand.

## State matching and water and ligand accounting

All four reported pairs passed the numerical, enclosure, matching, and plateau checks. The original fine 1311 pair had a 0.20 µm maximum starting centroid difference, beyond the 0.05 µm gate. The repeat drain matched the completed original high-volume control to 0.00000145 µm and reproduced the same three durable re-entries as the first drain. We used that completed control for the qualified comparison. The full repeat drain and the rejected pair are saved. The redundant repeat control was stopped after the completed control was qualified.

The four drained runs reached 270 pL at t = 40.875. Maximum plateau error across the reported arms was 2.1 × 10⁻¹¹ pL. Whole-system water residual was below 2 × 10⁻¹² pL after counting withdrawal and native losses. Each drain exported 178.07–178.21 pL of water and 6.96–7.03 model ligand amount units. The independent recount verified the scheduled exports, the proportional ligand accounting and the lineage events. At the endpoints, cavity pressure was about 970–971 Pa after deflation and 1363 Pa under the high-volume hold.

[Protocol](inner_expulsion_deflation_protocol.md) · [Runner](../benchmarks/inner_expulsion_deflation.py) · [Scorer](../benchmarks/inner_expulsion_deflation_score.py)

The saved runs and registered inputs are under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/inner-expulsion-deflation-v1/`. `qualified-summary.json` contains the four qualified comparisons and identifies the two source runs used for fine 1311.
