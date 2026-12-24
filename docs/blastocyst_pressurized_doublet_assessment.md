# Does pressure open a lasting route between two pockets?

**In the moving doublet, strong pressure opened a route between the two ports. The route closed during unloading and carried too little water to select a dominant pocket.** Even with the same pressure held to the end, the larger pocket gained only about 0.00071 percentage points of retained water. [Frozen protocol](blastocyst_pressurized_doublet_protocol.md) · [Result files](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pressurized-doublet-v1/summary.json)

## Opening, flow and release

The outer contact rim and the inner boundary of the debonded region both moved under surface-energy and pressure forces. The same pressure acted symmetrically on the two inward cell surfaces. The dry starting patch had a radius of 0.20, and the outlet ring was at radius 0.45. Water could travel between ports only if the lens extended beyond the outlet and maintained a positive gap. The volumes in the last column describe flow toward the larger of two competing pockets. The range comes from the two saved directions of the size bias.

| Pressure drive | Largest debonded radius | Peak minimum gap | Time connected | Water received by the larger pocket |
|---|---:|---:|---:|---:|
| Sham, 0 | 0.200 | 0 | 0 | 0 |
| Low pulse, 4 | 0.372 | 0 | 0 | 0 |
| Short pulse, 12 | 0.624 | 0.03236 | 2.60 | $1.03$–$1.05\times10^{-5}$ |
| Long pulse, 12 | 0.660 | 0.03243 | 9.58 | $4.61$–$4.68\times10^{-5}$ |
| Held load, 12 | 0.660 | 0.03243 | 34.69 through the endpoint | $1.74$–$1.76\times10^{-4}$ |

The low pulse made a small lens that stopped short of the outlet. Both strong pulses opened the path at $t=1.310$. The short pulse closed at $t=3.909$ as the drive fell to zero at $t=4$. The long pulse closed at $t=10.891$, just before the drive reached zero at $t=11$. At full unloading the debonded radius was still 0.467 and 0.509, respectively, but the fluid depth was zero. The bond boundary continued returning toward the dry starting patch afterward. This difference between the radius of the debonded area and its gap matters when interpreting a contact image. [Loading, aperture and integrated conductance](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pressurized-doublet-v1/loading_and_release.png)

The strong pulses had almost the same peak aperture. The longer pulse supplied **4.46 times as much integrated conductance**, and the same increase in water transfer to the accuracy shown here. For the two saved survivor states the required integrated conductance to reach 80% was 21.09–21.17. Holding pressure to $t=36$ supplied only 0.001685, about **0.008% of that requirement**. The two directions identify the effect on this pair of starting states. They share one underlying contact-network fixture.

## What the calculation constrains

This is a three-dimensional spherical-cap doublet with three mechanical coordinates and a thin-film flow calculation in the resulting curved gap. The weak work of separating the bond, pressure-loader compliance, fluid viscosity and mobilities were chosen in dimensionless model units. At the peak aperture the effective pressure in the lens was about 2.10 even though the drive was 12, because the loading apparatus relaxed as the lens filled. Exchange between the two saved pockets was a one-way diagnostic driven by their Laplace pressure difference. The diagnostic did not feed its pressure back into the opening. The largest gap along the conducting route was up to 0.24 times the radial path length, and the steepest wall slope was 0.153. The thin-film law therefore gives a model estimate for this dynamic fixture. This experiment establishes a separation between opening and substantial transfer for the chosen geometry and coefficients. The size of the gap and the rate of reattachment in a mouse embryo remain uncalibrated. [Doublet implementation](../benchmarks/blastocyst_pressurized_doublet.py)

All **61 registered numerical checks passed**, including pulse closure under timestep refinement, pressure work versus dissipation, volume conservation and mesh-volume agreement. The peak cell-centroid displacement was about 0.0049 in the short and long pulses, and the finest closed-surface volume differed from the analytic value by at most 0.088%. An independent readback of the saved time series reproduced integrated conductance within $6.0\times10^{-7}$ relative and pressure work within $6.2\times10^{-5}$ relative. The fine-grid source also includes both closed cell meshes at entry, peak opening and the endpoint of each arm. [Readback](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pressurized-doublet-v1/independent_readback.json) · [Output directory](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pressurized-doublet-v1)
