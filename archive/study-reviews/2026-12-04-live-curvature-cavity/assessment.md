# Fourfold curvature leaves four separate pockets in live 3D

**History 1314 failed the persistent enclosed-cavity test at both timesteps.** Fourfold curvature with active pumping reduced the number of wet pockets to four at t=36. The largest held **44.5%** of the water at the 0.5 coupling step and **34.3%** at the 0.25 step. The required share was at least 80% throughout t=31–36. No exterior crossing or failed neck was recorded in either live run.

| Coupling step and chemistry solver | Nominal final wet pockets and leading share | 4× final wet pockets and leading share | 4× leading share during t=31–36 | Peak simultaneous physical slits | Longest physical route between wet pockets |
| --- | --- | --- | --- | ---: | ---: |
| 0.5 / Radau | 13 and 28.6% | 4 and 44.5% | 42.3–44.5% | 2 | 1 edge |
| 0.25 / BDF | 14 and 44.5% | 4 and 34.3% | 34.3–38.1% | 1 | 1 edge |

Final wet pockets were hydraulically separate in every 4× run. At the coarser clock two qualified slits between wet pockets overlapped for 0.035 model time units and joined separate pairs. Counting finite, water-filled necks connected to lobes below the wet-volume cutoff increased the measured overlap to 1.125 units. It still yielded no connected group of three sites and no simultaneous inflow and outflow through a below-cutoff site. The longest qualifying wet-to-wet passage lasted 1.14 and 1.46 model time units at the two clocks. The same early pair carried measurable flow on both clocks, and the coarser clock also produced two additional measurable pairs. The finer clock's final leading contact differed from the coarser clock's leading contact.

Stronger curvature reduced compartment count at both settings. Its effect on dominance was clock-sensitive. It increased the leading share on the 0.5 clock and decreased it on the 0.25 clock. The 0.5 and 0.25 configurations also refine the slit discretization and change the chemistry solver. Their agreement is on the absence of multihop drainage and persistent cavity formation.

## Comparison with the replay

The weaker shared-resistance replay held about 99.9% of the water in one pocket with the same fourfold pressure perturbation and continuous pumping. That result assumed negligible-volume liquid pathways on the shared contact graph, allowing dry junctions to relay water. In the live runs, each channel had to acquire a finite, enclosed aperture and hold its own water. Neither live run formed a route longer than a single edge. This separates the availability of a geometrical contact scaffold from the formation of a continuous drainage path under the current slit mechanics.

## Matched state and checks

Both runs began from one cell with live signaling, identity-dependent forces, cell divisions, mechanics and native pumps. The pressure switch started at the first hydraulic step of t=18, after the saved pre-switch state. The pressure change was exactly zero at that step, and the additional curvature was anchored on the current free volume for each contact. The same pressure fed both the fluid and shape evolution. The branches reproduced their archived nominal controls exactly through t=18, and all 128 paired endpoint marker labels and the tracked daughter-retention outcomes agreed. The full solver reached 64 cells in both runs.

The wet threshold, width, area, clearance and tail definitions were retained. An independent reconstruction of slit episodes recovered the simultaneous opening counts and maximum group size. The chain fixture verified that the secondary readout detects a four-edge route and stops counting it when an intervening slit violates clearance. Maximum water and osmolyte budget errors were below 1.9×10⁻¹⁵ and 3.2×10⁻¹⁵, respectively, with geometric remap losses recorded separately. Maximum storage and ligand errors were 2.8×10⁻¹⁷ and 2.1×10⁻¹². The constitutive law and fourfold curvature remain model sensitivities. The widest qualifying slits had area-averaged gaps up to 0.81 times the assumed flow length, which limits the thin-slit transfer rates' physical precision.

[Protocol](protocol.md) · [Verified results](summary.json) · [Checks](preflight.json) · [Trajectory figure](live_curvature.png)
