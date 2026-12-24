# Fixed contact geometry and donor replenishment in history 1314

**Replacing film export alone remained insufficient with fixed geometry. The stronger donor-maintenance rule produced persistent enclosed dominance at both timesteps, with native slit rejections that prevent full qualification.** The minimum shares over t=37–42 were 91.62% and 96.13% in the stronger pair. All results count the film water, and all pocket pressures evolve.

## Comparison

At t=18 the cell positions, contact faces, adjacency and outer enclosure are held fixed. Fluid and signaling continue to evolve. Pocket pressure depends on actual pocket volume, film height follows the pressure and load law, and every filled film is charged against the water ledger. The primary supply replaces all realized net film export in active donors. The stronger supply also covers concurrent net native water loss from those donors. Net receivers receive zero direct replacement on that step. The supply is external and unlimited in cumulative inventory. [Protocol](protocol.md)

The four runs repeat the two previous moving-contact supply laws at developmental steps 0.5 and 0.25 and hydraulic steps 0.005 and 0.0025. Existing fixed-contact runs without supply provide the reference. The late cavity criterion requires the same contained bulk pocket to hold at least 80% of all water at every hydraulic sample from t=37 to 42. The denominator includes water held in films. The earlier t=31–36 window is also scored. [Prior moving-contact results](../2026-12-05-donor-only-replenishment/assessment.md)

## Matched outcome

The table reports the minimum single-pocket share over t=37–42. Persistent dominance requires the same pocket and the enclosure criterion at every hydraulic sample.

| Supply rule | Moving contacts, coarse / refined | Fixed contacts, coarse / refined |
| --- | ---: | ---: |
| Replace film export | 40.09% / 52.37% | 36.10% / 60.87% |
| Replace film export and concurrent native losses | 18.28% / 26.16% | **91.62% / 96.13%** |

The primary fixed-contact runs ended at 37.12% and 67.25%, with 16 and 4 wet pockets. They had zero native slit rejections. Their result shows that preventing contact disappearance with the primary supply rule does not guarantee dominance within the tested window. Contact motion affected the two clocks differently in that comparison.

The stronger pair held the same enclosed pocket above 80% for the entire late window. At t=42 those pockets held 2.134 and 2.274 pL. The coarse run retained four wet pockets including the leader, and the refined run retained one. Native slit reconstruction rejected two and six candidate slits, respectively, because the shared neck required more water than its pockets could provide. The registered full gate excludes these events. Both runs therefore pass the share-and-enclosure criterion and fail full qualification. They had no exterior wet crossing. [Audited summaries](summary.json) · [Figure](fixed_contact_donor_supply.png)

## Flow and external supply

The primary fixed-contact runs transferred 2.241 and 3.542 pL gross through drained sites and took in 3.045 and 4.926 pL of external supply. The stronger pair transferred 2.791 and 13.171 pL and took in 5.325 and 18.267 pL of external supply. Integrated native water flux was a net loss of 2.996 and 15.873 pL in the stronger pair. Final water was about 2.33 and 2.37 pL. The source is unlimited, so cumulative flow can exceed the final water inventory.

Direct external additions to the final leaders were only 0.060 and 0.096 pL in the stronger pair. Net added-film transfer into the final leader was 0.431 pL at the coarse clock and −0.021 pL at the refined clock. Other modeled fluxes contribute to each pocket's growth. The large gross relay flow alone cannot attribute all of the winning pocket's volume to drainage. The precise collection mechanism and timestep dependence remain open.

Every new branch reproduced its corresponding untreated trajectory through t=18. The contact geometry hash remained constant for all post-treatment observations, and there was no post-treatment liquid reassignment from disappeared contacts. Film charging and returns, external water and salt, and the native bath flux closed their separate ledgers to below $1.8\times10^{-13}$ model units. The study covers one history and prescribed donor supply with unlimited inventory, using the uncalibrated contact-load law of the preceding experiments. [Protocol](protocol.md) · [Audit](audit.py)
