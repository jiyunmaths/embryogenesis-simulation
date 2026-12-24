# Paths along shared contacts suffice for single-pocket dominance in the replay

**Four shared edges was the shortest tested route length that sustained a single dominant pocket** in history 1314 at fourfold curvature. Paths up to three edges left the largest pocket below 63% at t=36. Allowing paths of up to four edges kept the same pocket above 85% from t=31 through t=36 at both hydraulic settings. A separate model with resistance on each shared edge also reached about 99.9% at both settings. All of those links followed finite shared contacts in the saved geometry.

| Routing in history 1314 at 4× curvature | Leading pocket at t=36 | Minimum leading share over t=31–36 | Wet pockets at t=36 |
| --- | ---: | ---: | ---: |
| At most 1 edge | 47.6% | 41.8% | 3 |
| At most 2 edges | 57.9–58.0% | 53.9% | 2 |
| At most 3 edges | 62.7–62.8% | 55.3% | 2 |
| At most 4 edges | 91.8–92.1% | 85.5–85.7% | 2 |
| At most 6 edges | 99.9% | 99.9% | 1 |
| Unlimited shared-edge reach | 99.9% | 99.9% | 1 |
| Shared-edge resistance at conductance 0.008 | 99.9% | 99.9% | 1 |
| Shared-edge resistance at conductance 0.08 | 99.9% | 99.9% | 1 |

The four-edge model directed about 42% of its gross added transfer after t=18 between pairs at the four-edge limit. The winning contact was 010110–100000 at both settings and under both shared-resistance conditions. The unlimited shared-edge model exactly reproduced the earlier unconstrained all-pairs run. This means that the contact scaffold could support every effective terminal connection used by that ideal replay under the adopted clearance rule.

The hop screen uses independent ideal terminal links. At a fixed number of wet terminals, longer reach can open more paths at the same per-pair conductance. Four edges is a threshold for this model and conductance choice. The series check uses one fixed conductance law per finite shared edge and solves for pressure across shared dry junctions. It accounts for how resistance accumulates along paths and how paths can share segments.

## Transfer to a second developmental history

At the weaker shared-edge conductance of 0.008, nominal curvature left history 1314 with three approximately equal pockets and a 34.3% leading share. Fourfold curvature changed that outcome to one pocket. This reproduces the pressure dependence using only the shared-edge graph.

In history 1315, the same weak shared-edge model ended at 57.6% with nominal curvature and **99.7% with fourfold curvature**. The 4× winner was contact 101010–101011 at both settings and held at least 99.69% throughout t=31–36. It stayed inside the envelope in that window, with minimum clearance of 0.252 radii. A prior exterior crossing around t=23–24 caused this history to fail the global enclosure gate at both settings. Neither pressure branch in 1315 had a recorded exterior crossing in the geometry snapshots through t=18.

## Scope and numerical checks

The 24 replays used prescribed moving 3D geometry and native pumping. Links after t=18 had to follow finite shared contacts with adequate modeled endpoint clearance. This allows the hypothesis that a dry intermediate site supports a persistent, negligible-storage liquid path, even before the site was ever wetted. It is an optimistic hydraulic model. It does not verify continuous fluid-filled slits, gap sizes, or material parameters along the route. Fourfold curvature was a pressure-matched sensitivity run, and the clearance is a proxy on a saved geometry. The physical merger score stayed false in all runs.

The ideal control reproduced the preceding pressure study exactly. Each 4× history-1314 branch reproduced the matched prefix and restart anchors. Both history-transfer comparisons matched through the restart. Analytic chain and parallel-route tests recovered the expected series and parallel conductances and excluded routes through blocked nodes. The maximum water and osmolyte conservation residuals were 6.0×10⁻¹⁵ and 1.2×10⁻¹⁴ in model units. No physical neck reconstruction failure occurred.

[Protocol](protocol.md) · [Verified outcomes](summary.json) · [Route checks](route_checks.json) · [Trajectory figure](drainage_reach.png)
