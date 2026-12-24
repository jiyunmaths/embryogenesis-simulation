# Parallel drainage at physically estimated curvature in history 1314

**Supported 100 nm paths through drained junctions produced one persistent enclosed cavity in both extended runs.** The original t=31–36 screen passed only at the coarse timestep. With six more time units and water conserved at disappearing contacts, the same pocket held at least 99.55% at the coarse timestep and 99.65% at the refined timestep from t=37 to t=42. Both matched controls that sealed strips when their endpoints drained remained multicavity.

## What was tested

The live 3D simulation starts from the same zygote in every arm and keeps endogenous signaling, identity-dependent mechanics, fluid pumping, native slit exchange and tissue movement active. From t=18, added strips on eligible enclosed shared contacts receive a supported gap of 20, 50 or 100 nm. The strip flow uses 1 mPa·s water viscosity and terminal Laplace pressures from 35° pockets at the working 0.5 mN/m wall tension and 40 µm dry embryo radius. The native absolute pressure law continues to determine membrane flux and tissue loading. Each hydraulic network solve accounts for series resistance, parallel routes and shared bottlenecks. The 100 nm wet-end control closes any added strip whose endpoint drains below the bulk wet threshold. [Protocol](protocol.md)

A cavity qualifies when the same bulk pocket holds at least 80% of all tracked liquid from t=31 through t=36, with envelope clearance of at least 0.01 in normalized coordinates and no wet-pocket crossing. The two live settings use developmental steps of 0.5 and 0.25 and hydraulic steps of 0.005 and 0.0025. The score counts each bulk pocket separately even when thin strips connect them.

## Why the water remap was repeated

Under the archived contact remap, the 100 nm arms passed the final-window criterion with 98.64% and 98.63% single-pocket shares. Before the window, the first dominant contact vanished around t=25. The archived remap counted approximately 2.28 and 2.32 pL as discarded liquid across the coarse and refined trajectories, an amount comparable to the entire pocket-water inventory. Pumping then refilled the tissue. The 50 nm refined run had a similar reset around t=34. The archived water-balance check passes because it explicitly counts discarded liquid. [Archived-remap results](branches)

The follow-up apportions contents from disappearing contacts to enclosed adjacent contacts in a sealed-domain sensitivity. The weights depend on contact area and distance. A geometric capacity caps each recipient. The original contact mapping persists whenever the same contact or a descendant contact is available. This test keeps water and dissolved solute in the model during a contact disappearance. [Conservative-remap protocol](remap-protocol.md)

## Registered t=31–36 result with conserved water

| Condition | Largest pocket at t=36, coarse / refined | Minimum share over t=31–36, coarse / refined | Persistent at both timesteps? |
| --- | ---: | ---: | --- |
| No added strips | 28.55% / 44.53% | 24.78% / 41.87% | No |
| 20 nm, full paths | 29.79% / 53.12% | 25.40% / 48.38% | No |
| 50 nm, full paths | 84.75% / 33.13% | 65.35% / 13.57% | No |
| 100 nm, full paths | 99.55% / 99.65% | 99.54% / 52.58% | Coarse only |
| 100 nm, wet ends only | 22.38% / 40.55% | 19.53% / 38.95% | No |

At 100 nm, the coarse and refined runs reallocated 2.277 and 2.289 pL from disappearing contacts after t=18. The two dominant-pocket events each put the water into more than 20 adjacent contacts, with 17.0% and 13.5% assigned to the largest recipient respectively. The coarse network brought one pocket above 80% by the t=27 sample. Two pockets held nearly equal shares after the strongest refined reallocation, and one took over later. The refined run crossed 80% at t=34.105 and retained it for the remaining 1.895 time units. Full-path flow made 1.91 and 1.95 pL of cumulative net additions to the final winning contacts. The no-strip controls and both 100 nm wet-end controls retained several wet pockets. The retained runs had zero exterior crossings and conserved water and solute through all post-treatment remaps. [Branch data and audit](summary.json)

## Frozen pressure and film inventory

In the frozen pressure screen, 20 nm fell short at both saved geometries and 100 nm cleared the initial capacity target at both. At t=24 the largest pocket had zero direct wet-to-wet flow, even at 100 nm. Parallel routes through intermediate contacts whose recorded bulk volumes were zero still exceeded the frozen capacity target. The thin inventory of eight such routes was about 0.038–0.049 pL. Filling all eligible 100 nm strips would require about 2.2 pL. The live hydraulic model assumes the supported strips are already filled and uses a zero-storage approximation for their water. [Frozen analysis](capacity.md)

## Extended persistence from t=37 to t=42

| 100 nm condition | Developmental step | Minimum share over t=37–42 | Largest pocket at t=42 | Wet pockets at t=42 |
| --- | ---: | ---: | ---: | ---: |
| Full paths through drained junctions | 0.5 | 99.55% | 99.56% | 1 |
| Full paths through drained junctions | 0.25 | 99.65% | 99.65% | 1 |
| Wet ends only | 0.5 | 22.96% | 25.67% | 9 |
| Wet ends only | 0.25 | 40.78% | 41.47% | 6 |

The extensions reproduced the original developmental trajectories exactly through t=36. The final cavities held 2.25 and 2.30 pL. The coarse winning contact was `011011–100000` and the refined winning contact was `111100–111101`. The first sampled time of uninterrupted dominance through t=42 was t=27 in the coarse run and t=34.105 in the refined run. This establishes cavity formation and late persistence at both tested resolutions in history 1314. The formation time and winning contact depend on resolution. [Extended protocol](extension-protocol.md) · [Numerical results](summary.json) · [Figure](parallel_drainage.png)

The 100 nm conclusion is conditional on continued mechanical support and liquid continuity through drained junctions. The zero-storage approximation lets the area of the offered network exceed the area that could stay liquid-filled within the observed water budget. The frozen sparse-route calculation shows how a much smaller inventory can have high initial throughput, and its persistence in live geometry remains open. Water and solute balance errors were below $9\times10^{-15}$ model units across the late-window panel. [Audit code](audit.py)
