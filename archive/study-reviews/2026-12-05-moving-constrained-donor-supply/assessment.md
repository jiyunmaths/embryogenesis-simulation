# Moving contacts with water-constrained slits and strong donor supply

**Neither moving-geometry run sustained a dominant enclosed cavity through t=43–48.** Both completed with the water-constrained slit solver passing, zero native slit rejections and zero wet exterior crossings. The coarse run formed a temporarily dominant enclosed pocket whose supporting contact disappeared at t=43.5. The refined run remained below 51% throughout the measured trajectory.

The fixed-contact runs formed persistent enclosed dominance at both clocks after the volume constraint replaced permanent rejection of native slits. This test restores the original cell motion, contact extraction and changing outer envelope while keeping the qualified water constraint, nominal closing load, evolving film pressures and water accounting, and the strong donor-only source. [Fixed-contact result](../2026-12-05-volume-constrained-slits/assessment.md)

The two branches use history 1314 from its zygote to t=48, at developmental steps of 0.5 and 0.25 with hydraulic steps of 0.005 and 0.0025. The late gate requires the same enclosed pocket above 80% of all modeled liquid through t=43–48, zero native slit rejections and no wet exterior crossing. The denominator includes water in films. The earlier t=37–42 window is also scored. The external source replaces current donor film export and concurrent native losses and has unlimited cumulative inventory. [Protocol](protocol.md)

In the coarse branch, one pocket exceeded 80% throughout t=37–42 with the slit solver passing. Its contact disappeared at t=43.5. At that remap the code apportioned 0.748 model water units, about 2.00 pL, among 20 adjacent contacts, with only 10.5% assigned to the largest recipient. The leading share fell from 85.46% at t=43 to 9.13% at t=43.5. It recovered to 43.82% in a different contact by t=48. There were no native slit rejections or wet exterior crossings in the coarse branch.

A liquid pocket is represented by a cell-contact address in this model. When that address disappears, the conservative remap disperses its water to surviving contacts. The loss of a continuous leading pocket at that event is therefore sensitive to this representation and remap law. A separate liquid region that can outlive its supporting cell contact remains unmodeled. These runs can assess the present coupled solver and its topology rule. They cannot establish that a biological cavity would physically break apart during the same cell rearrangement.

## Outcome through t=48

| Metric | Moving coarse step 0.5 | Moving refined step 0.25 |
| --- | ---: | ---: |
| Minimum dominant share t=43–48 | 9.13% | 40.79% |
| Dominant share at t=48 | 43.82% | 47.44% |
| Wet pockets at t=48 | 21 | 4 |
| Native slit rejections | 0 | 0 |
| Exterior wet crossings | 0 | 0 |
| Water constraints activated | 39 | 201 |
| Gross exchange through drained junctions | 4.896 pL | 3.742 pL |
| External donor water supplied | 9.571 pL | 10.977 pL |

The fixed-contact controls held minimum shares of 95.12% and 90.26% in the same late window. The coarse moving run passed t=37–42 with at least 82.55% in one enclosed pocket. The refined moving run did not pass that earlier window and reached a maximum of 50.39% across its recorded hydraulic trajectory. Its two major contact losses at t=30.5 and t=34.5 redistributed approximately 0.50 and 0.75 pL to neighboring contacts. Those episodes occurred before the final window, and no single large pocket emerged subsequently. [Audited summaries](summary.json) · [Trajectory figure](moving_constrained_donor_supply.png)

Both runs conserved water and salt with separate native and external source ledgers. They retained film volumes in the water inventory and reconstructed native slit storage to better than $3\times10^{-12}$ model units when the constraint activated. Eight failed requests were saved with their actual live contact geometry. Each reproduced its original infeasibility and then closed its water budget with a smaller lift. Bisection at depths 12 and 20 agreed within the coarser factor bracket. The moving geometry hashes changed across 61 and 121 post-treatment observations, while each matched fixed control had one geometry.

The native slit water-budget rejection has therefore been resolved for this moving test. The remaining loss of persistent dominance depends on the coupled contact evolution and the rule attaching each liquid pocket to a contact. The prescribed external donor source and uncalibrated closure law remain additional assumptions, and the result covers one developmental history. [Protocol](protocol.md) · [Independent audit](audit.py)
